/*
 * Fused kernels for the s-step CG (sStepCv2, inner_dscg_v2), double precision.
 *
 *  psi_cuda_d_sstep_gram    local part of the Gram data in one pass over the
 *                           vectors, [P Z r]^T [Q r], returned in the layout
 *                           of temp_fa(s, 2*s+2) (see psb_d_cuda_sstep_mod)
 *  psi_cuda_d_sstep_upd2    Z = Z + P*beta and Q = Q + V*beta, one launch
 *  psi_cuda_d_sstep_upd2x   the same plus x = x + P*alpha, with P read once
 *  psi_cuda_d_sstep_r       r = r - V*alpha (x is then updated by upd2x)
 *  psi_cuda_d_sstep_xr      x = x + P*alpha and r = r - V*alpha, one launch
 *
 * All vectors are MultiVectDevice structures (column major, pitch_). The
 * number of columns s is limited to SSTEP_MAX_S, the caller falls back to the
 * generic path for larger s. The Gram reduction is deterministic (fixed
 * order, no atomics).
 */
#include <cuda_runtime.h>
#include "core.h"

/* Same layout as struct MultiVectDevice in vectordev.h, which is a C header
 * (no C++ guards, C99 complex.h) and is not included here. */
struct MultiVectDevice
{
  int count_;
  int size_;
  int pitch_;
  void *v_;
};

extern "C" spgpuHandle_t psb_cudaGetHandle();

#define SSTEP_MAX_S          16
#define GRAM_TILE_ROWS       64                    /* rows per shared memory tile          */
#define GRAM_TILE_LD         (GRAM_TILE_ROWS + 1)  /* padded leading dimension of the tile */
#define GRAM_THREADS         256
#define UPDATE_THREADS       256
#define GRAM_MAX_COLUMNS     (3 * SSTEP_MAX_S + 2) /* [P Z r] and [Q r] */

/* Device pointers to the columns read by the Gram kernel, left block first */
struct sstepColumns {
  const double *column[GRAM_MAX_COLUMNS];
};

/* Coefficients passed by value to the update kernels */
struct sstepCoefficients {
  double matrix[SSTEP_MAX_S * SSTEP_MAX_S];  /* beta (s x s, column major) */
  double vector[SSTEP_MAX_S];                /* alpha                      */
};

/* ------------------------------------------------------------------------ */
/* Gram G(l, j) = L_l . R_j with L = [P Z r] (2s+1 columns), R = [Q r]      */
/* (s+1 columns)                                                            */
/* ------------------------------------------------------------------------ */

/* At least 3 resident blocks per SM for s <= 12, 2 above (register cap, no
 * large spills). The grid is sized on the blocks actually resident, see
 * gram_grid_size. */
template<int S>
__global__ void __launch_bounds__(GRAM_THREADS, (S <= 12) ? 3 : 2)
sstep_gram_kernel(int num_rows, sstepColumns columns, double *block_partials)
{
  const int num_left_columns  = 2 * S + 1;
  const int num_right_columns = S + 1;
  const int num_columns       = num_left_columns + num_right_columns;
  const int num_row_groups    = GRAM_THREADS / num_left_columns;
  /* Tile loads per thread, all issued together into registers, and the next
   * tile is loaded while the current one is processed */
  const int loads_per_thread  = (num_columns * GRAM_TILE_ROWS + GRAM_THREADS - 1) / GRAM_THREADS;

  __shared__ double tile[GRAM_MAX_COLUMNS * GRAM_TILE_LD];

  const int  thread_id   = threadIdx.x;
  const int  left_column = thread_id % num_left_columns;
  const int  row_group   = thread_id / num_left_columns;
  const bool is_active   = (row_group < num_row_groups);
  const int  grid_stride = gridDim.x * GRAM_TILE_ROWS;

  double  prefetched[loads_per_thread];
  double  dot_accumulator[num_right_columns];
  double *reduction_buffer;
  double  left_value, block_sum;
  int     tile_first_row, next_tile_first_row;
  int     load, tile_element, tile_column, tile_row;
  int     right_column, group;

#pragma unroll
  for (right_column = 0; right_column < num_right_columns; right_column++)
    dot_accumulator[right_column] = 0.0;

  tile_first_row = blockIdx.x * GRAM_TILE_ROWS;
#pragma unroll
  for (load = 0; load < loads_per_thread; load++) {
    tile_element = thread_id + load * GRAM_THREADS;
    tile_column  = tile_element / GRAM_TILE_ROWS;
    tile_row     = tile_element - tile_column * GRAM_TILE_ROWS;
    prefetched[load] = (tile_element < num_columns * GRAM_TILE_ROWS && tile_first_row + tile_row < num_rows)
                         ? __ldg(columns.column[tile_column] + tile_first_row + tile_row) : 0.0;
  }
  for (; tile_first_row < num_rows; tile_first_row += grid_stride) {
    __syncthreads();
#pragma unroll
    for (load = 0; load < loads_per_thread; load++) {
      tile_element = thread_id + load * GRAM_THREADS;
      tile_column  = tile_element / GRAM_TILE_ROWS;
      tile_row     = tile_element - tile_column * GRAM_TILE_ROWS;
      if (tile_element < num_columns * GRAM_TILE_ROWS) tile[tile_column * GRAM_TILE_LD + tile_row] = prefetched[load];
    }
    __syncthreads();
    next_tile_first_row = tile_first_row + grid_stride;
    if (next_tile_first_row < num_rows) {
#pragma unroll
      for (load = 0; load < loads_per_thread; load++) {
        tile_element = thread_id + load * GRAM_THREADS;
        tile_column  = tile_element / GRAM_TILE_ROWS;
        tile_row     = tile_element - tile_column * GRAM_TILE_ROWS;
        prefetched[load] = (tile_element < num_columns * GRAM_TILE_ROWS && next_tile_first_row + tile_row < num_rows)
                             ? __ldg(columns.column[tile_column] + next_tile_first_row + tile_row) : 0.0;
      }
    }
    if (is_active) {
      for (tile_row = row_group; tile_row < GRAM_TILE_ROWS; tile_row += num_row_groups) {
        left_value = tile[left_column * GRAM_TILE_LD + tile_row];
#pragma unroll
        for (right_column = 0; right_column < num_right_columns; right_column++)
          dot_accumulator[right_column] = fma(left_value,
                                              tile[(num_left_columns + right_column) * GRAM_TILE_LD + tile_row],
                                              dot_accumulator[right_column]);
      }
    }
  }

  /* Block reduction over the row groups, one right column at a time */
  reduction_buffer = tile;
#pragma unroll
  for (right_column = 0; right_column < num_right_columns; right_column++) {
    __syncthreads();
    reduction_buffer[thread_id] = is_active ? dot_accumulator[right_column] : 0.0;
    __syncthreads();
    if (thread_id < num_left_columns) {
      block_sum = 0.0;
      for (group = 0; group < num_row_groups; group++) block_sum += reduction_buffer[group * num_left_columns + thread_id];
      block_partials[(size_t) blockIdx.x * num_left_columns * num_right_columns
                     + right_column * num_left_columns + thread_id] = block_sum;
    }
  }
}

/* Sum of the block partials in fixed order, written in the temp_fa layout */
__global__ void sstep_gram_final(int s, int num_blocks, const double *block_partials, double *gram_result)
{
  const int num_left_columns  = 2 * s + 1;
  const int num_right_columns = s + 1;
  const int result_ld         = s;   /* temp_fa(s, 2*s+2) */
  int    output_index, left_column, right_column, block;
  int    result_row, result_column;
  double block_sum;

  output_index = blockIdx.x * blockDim.x + threadIdx.x;
  if (output_index >= num_left_columns * num_right_columns) return;
  left_column  = output_index % num_left_columns;
  right_column = output_index / num_left_columns;
  block_sum = 0.0;
  for (block = 0; block < num_blocks; block++)
    block_sum += block_partials[(size_t) block * num_left_columns * num_right_columns + output_index];

  result_row    = -1;
  result_column = -1;
  if (left_column < s && right_column < s) {                  /* P_i . Q_j */
    result_row = left_column;          result_column = right_column;
  } else if (left_column >= s && left_column < 2 * s) {
    if (right_column < s) {                                   /* Z_i . Q_j */
      result_row = left_column - s;    result_column = s + right_column;
    } else {                                                  /* Z_i . r   */
      result_row = left_column - s;    result_column = 2 * s;
    }
  } else if (left_column == 2 * s && right_column == s) {     /* r . r     */
    result_row = 0;                    result_column = 2 * s + 1;
  }
  if (result_row >= 0) gram_result[result_column * result_ld + result_row] = block_sum;
}

static double *gram_block_partials      = NULL;
static double *gram_device_result       = NULL;
static size_t  gram_block_partials_size = 0;
static int     gram_num_sms             = 0;
static int     gram_max_blocks          = 0;   /* upper bound, sizes the partials */

/* One wave, number of SMs times the resident blocks of the kernel for S */
template<int S>
static int gram_grid_size(int num_rows)
{
  static int resident_blocks_per_sm = 0;
  int device, wave_blocks, needed_blocks;

  if (gram_num_sms == 0) {
    cudaGetDevice(&device);
    cudaDeviceGetAttribute(&gram_num_sms, cudaDevAttrMultiProcessorCount, device);
    gram_max_blocks = 8 * gram_num_sms;
  }
  if (resident_blocks_per_sm == 0) {
    cudaOccupancyMaxActiveBlocksPerMultiprocessor(&resident_blocks_per_sm, sstep_gram_kernel<S>, GRAM_THREADS, 0);
    if (resident_blocks_per_sm < 1) resident_blocks_per_sm = 1;
    if (resident_blocks_per_sm > 8) resident_blocks_per_sm = 8;
  }
  wave_blocks   = resident_blocks_per_sm * gram_num_sms;
  needed_blocks = (num_rows + GRAM_TILE_ROWS - 1) / GRAM_TILE_ROWS;
  if (needed_blocks < 1) needed_blocks = 1;
  return (needed_blocks < wave_blocks) ? needed_blocks : wave_blocks;
}

/* Template dispatch on s, an unsupported s returns -1 from the caller */
#define SSTEP_DISPATCH(S_VALUE, CALL)                                    \
  switch (S_VALUE) {                                                     \
  case 1: CALL(1); break;   case 2: CALL(2); break;                      \
  case 3: CALL(3); break;   case 4: CALL(4); break;                      \
  case 5: CALL(5); break;   case 6: CALL(6); break;                      \
  case 7: CALL(7); break;   case 8: CALL(8); break;                      \
  case 9: CALL(9); break;   case 10: CALL(10); break;                    \
  case 11: CALL(11); break; case 12: CALL(12); break;                    \
  case 13: CALL(13); break; case 14: CALL(14); break;                    \
  case 15: CALL(15); break; case 16: CALL(16); break;                     \
  default: return -1;                                                    \
  }

static inline double *multivect_column(void *multivect, int column)
{
  struct MultiVectDevice *device_multivect = (struct MultiVectDevice *) multivect;

  return (double *) device_multivect->v_ + (size_t) device_multivect->pitch_ * column;
}

static inline int multivect_fits(void *multivect, int num_columns, int num_rows)
{
  struct MultiVectDevice *device_multivect = (struct MultiVectDevice *) multivect;

  return (device_multivect != NULL) && (device_multivect->count_ >= num_columns)
         && (device_multivect->size_ >= num_rows);
}

extern "C" {

/* gram_host is a host array, temp_fa(s, 2*s+2), entries not listed in
 * sstep_gram_final are zeroed */
int psi_cuda_d_sstep_gram(void *P, void *Z, void *r, void *Q, int s, int num_rows, double *gram_host)
{
  cudaStream_t stream;
  sstepColumns columns;
  cudaError_t  status;
  size_t partials_size;
  int    num_left_columns, num_right_columns, num_result_entries;
  int    grid_size, column_count, column;

  if (s < 1 || s > SSTEP_MAX_S) return -1;
  if (!multivect_fits(P, s, num_rows) || !multivect_fits(Z, s, num_rows)
      || !multivect_fits(Q, s, num_rows) || !multivect_fits(r, 1, num_rows)) return -1;
  stream = psb_cudaGetHandle()->currentStream;

  num_left_columns   = 2 * s + 1;
  num_right_columns  = s + 1;
  num_result_entries = s * (2 * s + 2);
  grid_size = 1;
#define GRID_CALL(S) grid_size = gram_grid_size<S>(num_rows)
  SSTEP_DISPATCH(s, GRID_CALL)
#undef GRID_CALL
  partials_size = (size_t) gram_max_blocks * num_left_columns * num_right_columns;
  if (partials_size > gram_block_partials_size) {
    if (gram_block_partials) cudaFree(gram_block_partials);
    if (gram_device_result)  cudaFree(gram_device_result);
    if (cudaMalloc((void **) &gram_block_partials, partials_size * sizeof(double)) != cudaSuccess) return -2;
    if (cudaMalloc((void **) &gram_device_result,
                   (size_t) SSTEP_MAX_S * (2 * SSTEP_MAX_S + 2) * sizeof(double)) != cudaSuccess)
      return -2;
    gram_block_partials_size = partials_size;
  }

  column_count = 0;
  for (column = 0; column < s; column++) columns.column[column_count++] = multivect_column(P, column);
  for (column = 0; column < s; column++) columns.column[column_count++] = multivect_column(Z, column);
  columns.column[column_count++] = multivect_column(r, 0);
  for (column = 0; column < s; column++) columns.column[column_count++] = multivect_column(Q, column);
  columns.column[column_count++] = multivect_column(r, 0);

  cudaMemsetAsync(gram_device_result, 0, num_result_entries * sizeof(double), stream);
#define GRAM_CALL(S) sstep_gram_kernel<S><<<grid_size, GRAM_THREADS, 0, stream>>>(num_rows, columns, gram_block_partials)
  SSTEP_DISPATCH(s, GRAM_CALL)
#undef GRAM_CALL
  sstep_gram_final<<<(num_left_columns * num_right_columns + 255) / 256, 256, 0, stream>>>(
      s, grid_size, gram_block_partials, gram_device_result);
  cudaMemcpyAsync(gram_host, gram_device_result, num_result_entries * sizeof(double),
                  cudaMemcpyDeviceToHost, stream);
  status = cudaStreamSynchronize(stream);
  return (status == cudaSuccess) ? 0 : (int) status;
}

} /* extern "C" */

/* ------------------------------------------------------------------------ */
/* Updates                                                                  */
/* ------------------------------------------------------------------------ */

/* blockIdx.y = 0 does Z += P*beta, blockIdx.y = 1 does Q += V*beta (beta is
 * s x s, column major). With x_vector not null the blockIdx.y = 0 half also
 * does x_vector += P*alpha while P is in registers (the deferred x update of
 * the s-step CG). */
template<int S>
__global__ void sstep_upd2_kernel(int num_rows,
                                  const double *__restrict__ P, int ld_p,
                                  double *__restrict__ Z, int ld_z,
                                  const double *__restrict__ V, int ld_v,
                                  double *__restrict__ Q, int ld_q,
                                  double *__restrict__ x_vector, sstepCoefficients coefficients)
{
  const double *__restrict__ source;
  double *__restrict__ target;
  size_t ld_source, ld_target;
  double source_row[S], target_row[S];
  double x_value;
  int    row, column, k;

  row = blockIdx.x * blockDim.x + threadIdx.x;
  if (row >= num_rows) return;
  source    = (blockIdx.y == 0) ? P : V;
  target    = (blockIdx.y == 0) ? Z : Q;
  ld_source = (blockIdx.y == 0) ? ld_p : ld_v;
  ld_target = (blockIdx.y == 0) ? ld_z : ld_q;
  /* All 2*S loads first, so that they are in flight together */
#pragma unroll
  for (k = 0; k < S; k++) source_row[k] = __ldg(source + k * ld_source + row);
#pragma unroll
  for (column = 0; column < S; column++) target_row[column] = target[column * ld_target + row];
#pragma unroll
  for (column = 0; column < S; column++) {
#pragma unroll
    for (k = 0; k < S; k++)
      target_row[column] = fma(source_row[k], coefficients.matrix[column * S + k], target_row[column]);
  }
#pragma unroll
  for (column = 0; column < S; column++) target[column * ld_target + row] = target_row[column];
  if ((x_vector != NULL) && (blockIdx.y == 0)) {
    x_value = x_vector[row];
#pragma unroll
    for (k = 0; k < S; k++) x_value = fma(source_row[k], coefficients.vector[k], x_value);
    x_vector[row] = x_value;
  }
}

/* x += P*alpha, r -= V*alpha */
template<int S>
__global__ void sstep_xr_kernel(int num_rows,
                                const double *__restrict__ P, int ld_p,
                                const double *__restrict__ V, int ld_v,
                                double *__restrict__ x, double *__restrict__ r,
                                sstepCoefficients coefficients)
{
  double p_row[S], v_row[S];
  double x_value, r_value;
  int    row, k;

  row = blockIdx.x * blockDim.x + threadIdx.x;
  if (row >= num_rows) return;
  x_value = x[row];
  r_value = r[row];
#pragma unroll
  for (k = 0; k < S; k++) {
    p_row[k] = __ldg(P + (size_t) k * ld_p + row);
    v_row[k] = __ldg(V + (size_t) k * ld_v + row);
  }
#pragma unroll
  for (k = 0; k < S; k++) {
    x_value = fma(p_row[k], coefficients.vector[k], x_value);
    r_value = fma(-v_row[k], coefficients.vector[k], r_value);
  }
  x[row] = x_value;
  r[row] = r_value;
}

/* r -= V*alpha */
template<int S>
__global__ void sstep_r_kernel(int num_rows, const double *__restrict__ V, int ld_v,
                               double *__restrict__ r, sstepCoefficients coefficients)
{
  double v_row[S];
  double r_value;
  int    row, k;

  row = blockIdx.x * blockDim.x + threadIdx.x;
  if (row >= num_rows) return;
  r_value = r[row];
#pragma unroll
  for (k = 0; k < S; k++) v_row[k] = __ldg(V + (size_t) k * ld_v + row);
#pragma unroll
  for (k = 0; k < S; k++) r_value = fma(-v_row[k], coefficients.vector[k], r_value);
  r[row] = r_value;
}

extern "C" {

/* Z = Z + P*beta, Q = Q + V*beta and, with x not null, x = x + P*alpha.
 * beta is a host array (s, s) column major, alpha a host array (s) */
int psi_cuda_d_sstep_upd2x(void *P, void *Z, void *V, void *Q, const double *beta,
                           void *x, const double *alpha, int s, int num_rows)
{
  struct MultiVectDevice *device_P, *device_Z, *device_V, *device_Q;
  sstepCoefficients coefficients;
  cudaStream_t stream;
  cudaError_t  status;
  double *x_column;
  dim3    grid;
  int     k;

  if (s < 1 || s > SSTEP_MAX_S) return -1;
  if (!multivect_fits(P, s, num_rows) || !multivect_fits(Z, s, num_rows)
      || !multivect_fits(V, s, num_rows) || !multivect_fits(Q, s, num_rows)) return -1;
  if ((x != NULL) && !multivect_fits(x, 1, num_rows)) return -1;
  if (num_rows <= 0) return 0;
  stream = psb_cudaGetHandle()->currentStream;
  for (k = 0; k < s * s; k++) coefficients.matrix[k] = beta[k];
  for (k = 0; k < s; k++) coefficients.vector[k] = (x != NULL) ? alpha[k] : 0.0;
  x_column = (x != NULL) ? multivect_column(x, 0) : NULL;
  device_P = (struct MultiVectDevice *) P;
  device_Z = (struct MultiVectDevice *) Z;
  device_V = (struct MultiVectDevice *) V;
  device_Q = (struct MultiVectDevice *) Q;
  grid = dim3((num_rows + UPDATE_THREADS - 1) / UPDATE_THREADS, 2);
#define UPD_CALL(S) sstep_upd2_kernel<S><<<grid, UPDATE_THREADS, 0, stream>>>(num_rows,        \
      (const double *) device_P->v_, device_P->pitch_, (double *) device_Z->v_, device_Z->pitch_, \
      (const double *) device_V->v_, device_V->pitch_, (double *) device_Q->v_, device_Q->pitch_, \
      x_column, coefficients)
  SSTEP_DISPATCH(s, UPD_CALL)
#undef UPD_CALL
  status = cudaGetLastError();
  return (status == cudaSuccess) ? 0 : (int) status;
}

/* Z = Z + P*beta, Q = Q + V*beta */
int psi_cuda_d_sstep_upd2(void *P, void *Z, void *V, void *Q, const double *beta, int s, int num_rows)
{
  return psi_cuda_d_sstep_upd2x(P, Z, V, Q, beta, NULL, NULL, s, num_rows);
}

/* r = r - V*alpha, alpha is a host array (s) */
int psi_cuda_d_sstep_r(void *V, const double *alpha, void *r, int s, int num_rows)
{
  struct MultiVectDevice *device_V;
  sstepCoefficients coefficients;
  cudaStream_t stream;
  cudaError_t  status;
  int grid_size, k;

  if (s < 1 || s > SSTEP_MAX_S) return -1;
  if (!multivect_fits(V, s, num_rows) || !multivect_fits(r, 1, num_rows)) return -1;
  if (num_rows <= 0) return 0;
  stream = psb_cudaGetHandle()->currentStream;
  for (k = 0; k < s; k++) coefficients.vector[k] = alpha[k];
  device_V  = (struct MultiVectDevice *) V;
  grid_size = (num_rows + UPDATE_THREADS - 1) / UPDATE_THREADS;
#define R_CALL(S) sstep_r_kernel<S><<<grid_size, UPDATE_THREADS, 0, stream>>>(num_rows,          \
      (const double *) device_V->v_, device_V->pitch_, (double *) multivect_column(r, 0), coefficients)
  SSTEP_DISPATCH(s, R_CALL)
#undef R_CALL
  status = cudaGetLastError();
  return (status == cudaSuccess) ? 0 : (int) status;
}

/* x = x + P*alpha, r = r - V*alpha, alpha is a host array (s) */
int psi_cuda_d_sstep_xr(void *P, void *V, const double *alpha, void *x, void *r, int s, int num_rows)
{
  struct MultiVectDevice *device_P, *device_V;
  sstepCoefficients coefficients;
  cudaStream_t stream;
  cudaError_t  status;
  int grid_size, k;

  if (s < 1 || s > SSTEP_MAX_S) return -1;
  if (!multivect_fits(P, s, num_rows) || !multivect_fits(V, s, num_rows)
      || !multivect_fits(x, 1, num_rows) || !multivect_fits(r, 1, num_rows)) return -1;
  if (num_rows <= 0) return 0;
  stream = psb_cudaGetHandle()->currentStream;
  for (k = 0; k < s; k++) coefficients.vector[k] = alpha[k];
  device_P  = (struct MultiVectDevice *) P;
  device_V  = (struct MultiVectDevice *) V;
  grid_size = (num_rows + UPDATE_THREADS - 1) / UPDATE_THREADS;
#define XR_CALL(S) sstep_xr_kernel<S><<<grid_size, UPDATE_THREADS, 0, stream>>>(num_rows,        \
      (const double *) device_P->v_, device_P->pitch_, (const double *) device_V->v_, device_V->pitch_, \
      (double *) multivect_column(x, 0), (double *) multivect_column(r, 0), coefficients)
  SSTEP_DISPATCH(s, XR_CALL)
#undef XR_CALL
  status = cudaGetLastError();
  return (status == cudaSuccess) ? 0 : (int) status;
}

} /* extern "C" */
