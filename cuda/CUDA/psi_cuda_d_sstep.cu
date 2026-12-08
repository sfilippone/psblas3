/*
 * Fused kernels for the s-step CG (sStepCv2, inner_dscg_v2), double precision.
 *
 *  psi_cuda_d_sstep_gram : local part of the Gram data in one pass over the
 *                          vectors: [P Z r]^T [Q r], returned in the layout
 *                          of temp_fa(s, 2*s+2) (see psb_d_cuda_sstep_mod).
 *  psi_cuda_d_sstep_upd2 : Z = Z + P*beta and Q = Q + V*beta, one launch.
 *  psi_cuda_d_sstep_upd2x: the same plus x = x + P*alpha, with P read once.
 *  psi_cuda_d_sstep_r    : r = r - V*alpha (x is then updated by upd2x).
 *  psi_cuda_d_sstep_xr   : x = x + P*alpha and r = r - V*alpha, one launch.
 *
 * All vectors are MultiVectDevice structures (column major, pitch_). The
 * number of columns s is limited to SSTEP_MAXS; the caller falls back to the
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

#define SSTEP_MAXS    16
#define GRAM_TR       64            /* rows per shared-memory tile          */
#define GRAM_LD       (GRAM_TR + 1) /* padded leading dimension of the tile */
#define GRAM_THREADS  256
#define UPD_THREADS   256

struct sstepCols {
  const double *c[3 * SSTEP_MAXS + 2];
};

struct sstepCoef {
  double c[SSTEP_MAXS * SSTEP_MAXS];   /* beta (s x s, col major) or alpha */
  double a[SSTEP_MAXS];                /* alpha for the x update in upd2  */
};

/* ------------------------------------------------------------------------ */
/* Gram: G(l, j) = L_l . R_j, L = [P Z r] (nL = 2s+1), R = [Q r] (nR = s+1) */
/* ------------------------------------------------------------------------ */

/* at least 3 resident blocks per SM for s <= 12, 2 above (register cap, no
 * large spills); the grid is sized on the
 * blocks actually resident, see gram_grid */
template<int S>
__global__ void __launch_bounds__(GRAM_THREADS, (S <= 12) ? 3 : 2)
sstep_gram_kernel(int nr, sstepCols cols, double *part)
{
  const int nL = 2 * S + 1;
  const int nR = S + 1;
  const int nC = nL + nR;
  const int G  = GRAM_THREADS / nL;   /* row groups per block */

  __shared__ double sh[(3 * SSTEP_MAXS + 2) * GRAM_LD];

  const int t = threadIdx.x;
  const int l = t % nL;
  const int g = t / nL;
  const bool active = (g < G);

  /* Tile loads per thread: all issued together (unrolled, into registers),
   * and the next tile is loaded while the current one is processed. */
  const int NLD = (nC * GRAM_TR + GRAM_THREADS - 1) / GRAM_THREADS;
  double v[NLD];

  double acc[nR];
#pragma unroll
  for (int j = 0; j < nR; j++) acc[j] = 0.0;

  const int stride = gridDim.x * GRAM_TR;
  int row0 = blockIdx.x * GRAM_TR;
#pragma unroll
  for (int u = 0; u < NLD; u++) {
    int idx = t + u * GRAM_THREADS;
    int c = idx / GRAM_TR, i = idx - (idx / GRAM_TR) * GRAM_TR;
    v[u] = (idx < nC * GRAM_TR && row0 + i < nr) ? __ldg(cols.c[c] + row0 + i) : 0.0;
  }
  for (; row0 < nr; row0 += stride) {
    __syncthreads();
#pragma unroll
    for (int u = 0; u < NLD; u++) {
      int idx = t + u * GRAM_THREADS;
      int c = idx / GRAM_TR, i = idx - (idx / GRAM_TR) * GRAM_TR;
      if (idx < nC * GRAM_TR) sh[c * GRAM_LD + i] = v[u];
    }
    __syncthreads();
    int next = row0 + stride;
    if (next < nr) {
#pragma unroll
      for (int u = 0; u < NLD; u++) {
        int idx = t + u * GRAM_THREADS;
        int c = idx / GRAM_TR, i = idx - (idx / GRAM_TR) * GRAM_TR;
        v[u] = (idx < nC * GRAM_TR && next + i < nr) ? __ldg(cols.c[c] + next + i) : 0.0;
      }
    }
    if (active) {
      for (int i = g; i < GRAM_TR; i += G) {
        double a = sh[l * GRAM_LD + i];
#pragma unroll
        for (int j = 0; j < nR; j++)
          acc[j] = fma(a, sh[(nL + j) * GRAM_LD + i], acc[j]);
      }
    }
  }

  /* Block reduction over the row groups, one right column at a time. */
  double *red = sh;
#pragma unroll
  for (int j = 0; j < nR; j++) {
    __syncthreads();
    red[t] = active ? acc[j] : 0.0;
    __syncthreads();
    if (t < nL) {
      double sum = 0.0;
      for (int k = 0; k < G; k++) sum += red[k * nL + t];
      part[(size_t)blockIdx.x * nL * nR + j * nL + t] = sum;
    }
  }
}

/* Sum of the block partials in fixed order, written in the temp_fa layout. */
__global__ void sstep_gram_final(int s, int nblocks, const double *part, double *res)
{
  const int nL = 2 * s + 1;
  const int nR = s + 1;
  const int ld = s;                      /* temp_fa(s, 2*s+2) */
  int o = blockIdx.x * blockDim.x + threadIdx.x;
  if (o >= nL * nR) return;
  int l = o % nL;
  int j = o / nL;
  double sum = 0.0;
  for (int b = 0; b < nblocks; b++) sum += part[(size_t)b * nL * nR + o];

  int ri = -1, rj = -1;
  if (l < s && j < s)              { ri = l;     rj = j;         } /* P_i . Q_j */
  else if (l >= s && l < 2*s) {
    if (j < s)                     { ri = l - s; rj = s + j;     } /* Z_i . Q_j */
    else                           { ri = l - s; rj = 2 * s;     } /* Z_i . r   */
  } else if (l == 2*s && j == s)   { ri = 0;     rj = 2 * s + 1; } /* r . r     */
  if (ri >= 0) res[rj * ld + ri] = sum;
}

static double *gram_part = NULL;
static double *gram_res  = NULL;
static size_t  gram_part_size = 0;
static int     gram_nsm = 0;
static int     gram_maxblocks = 0;   /* upper bound, sizes the partials */

/* One wave: number of SMs times the resident blocks of the kernel for S */
template<int S>
static int gram_grid(int nr)
{
  static int resident = 0;
  if (gram_nsm == 0) {
    int dev;
    cudaGetDevice(&dev);
    cudaDeviceGetAttribute(&gram_nsm, cudaDevAttrMultiProcessorCount, dev);
    gram_maxblocks = 8 * gram_nsm;
  }
  if (resident == 0) {
    cudaOccupancyMaxActiveBlocksPerMultiprocessor(&resident, sstep_gram_kernel<S>, GRAM_THREADS, 0);
    if (resident < 1) resident = 1;
    if (resident > 8) resident = 8;
  }
  int nb = resident * gram_nsm;
  int need = (nr + GRAM_TR - 1) / GRAM_TR;
  return (need < nb) ? (need > 0 ? need : 1) : nb;
}

#define SSTEP_DISPATCH(S_, CALL)                                         \
  switch (S_) {                                                          \
  case 1: CALL(1); break;   case 2: CALL(2); break;                      \
  case 3: CALL(3); break;   case 4: CALL(4); break;                      \
  case 5: CALL(5); break;   case 6: CALL(6); break;                      \
  case 7: CALL(7); break;   case 8: CALL(8); break;                      \
  case 9: CALL(9); break;   case 10: CALL(10); break;                    \
  case 11: CALL(11); break; case 12: CALL(12); break;                    \
  case 13: CALL(13); break; case 14: CALL(14); break;                    \
  case 15: CALL(15); break; case 16: CALL(16); break;                    \
  default: return -1;                                                    \
  }

static inline double *mv_col(void *mv, int j)
{
  struct MultiVectDevice *d = (struct MultiVectDevice *) mv;
  return (double *) d->v_ + (size_t) d->pitch_ * j;
}

static inline int mv_ok(void *mv, int ncols, int nr)
{
  struct MultiVectDevice *d = (struct MultiVectDevice *) mv;
  return (d != NULL) && (d->count_ >= ncols) && (d->size_ >= nr);
}

extern "C" {

/* res: host array, temp_fa(s, 2*s+2); entries not listed above are zeroed. */
int psi_cuda_d_sstep_gram(void *P, void *Z, void *r, void *Q, int s, int nr, double *res)
{
  if (s < 1 || s > SSTEP_MAXS) return -1;
  if (!mv_ok(P, s, nr) || !mv_ok(Z, s, nr) || !mv_ok(Q, s, nr) || !mv_ok(r, 1, nr)) return -1;
  cudaStream_t stream = psb_cudaGetHandle()->currentStream;

  int nL = 2 * s + 1, nR = s + 1;
  int nres = s * (2 * s + 2);
  int grid = 1;
#define GRID_CALL(S) grid = gram_grid<S>(nr)
  SSTEP_DISPATCH(s, GRID_CALL)
#undef GRID_CALL
  size_t psize = (size_t) gram_maxblocks * nL * nR;
  if (psize > gram_part_size) {
    if (gram_part) cudaFree(gram_part);
    if (gram_res)  cudaFree(gram_res);
    if (cudaMalloc((void **) &gram_part, psize * sizeof(double)) != cudaSuccess) return -2;
    if (cudaMalloc((void **) &gram_res,
                   (size_t) SSTEP_MAXS * (2 * SSTEP_MAXS + 2) * sizeof(double)) != cudaSuccess)
      return -2;
    gram_part_size = psize;
  }

  sstepCols cols;
  int c = 0;
  for (int j = 0; j < s; j++) cols.c[c++] = mv_col(P, j);
  for (int j = 0; j < s; j++) cols.c[c++] = mv_col(Z, j);
  cols.c[c++] = mv_col(r, 0);
  for (int j = 0; j < s; j++) cols.c[c++] = mv_col(Q, j);
  cols.c[c++] = mv_col(r, 0);

  cudaMemsetAsync(gram_res, 0, nres * sizeof(double), stream);
#define GRAM_CALL(S) sstep_gram_kernel<S><<<grid, GRAM_THREADS, 0, stream>>>(nr, cols, gram_part)
  SSTEP_DISPATCH(s, GRAM_CALL)
#undef GRAM_CALL
  int nout = nL * nR;
  sstep_gram_final<<<(nout + 255) / 256, 256, 0, stream>>>(s, grid, gram_part, gram_res);
  cudaMemcpyAsync(res, gram_res, nres * sizeof(double), cudaMemcpyDeviceToHost, stream);
  cudaError_t err = cudaStreamSynchronize(stream);
  return (err == cudaSuccess) ? 0 : (int) err;
}

} /* extern "C" */

/* ------------------------------------------------------------------------ */
/* Updates                                                                  */
/* ------------------------------------------------------------------------ */

/* blockIdx.y = 0: Y1 += X1*C, blockIdx.y = 1: Y2 += X2*C (C is s x s, col
 * major). With XV not null, also XV += X1*a in the blockIdx.y = 0 half, while
 * X1 is in registers (the deferred x += P*alpha of the s-step CG). */
template<int S>
__global__ void sstep_upd2_kernel(int nr, const double *__restrict__ X1, int ldx1,
                                  double *__restrict__ Y1, int ldy1,
                                  const double *__restrict__ X2, int ldx2,
                                  double *__restrict__ Y2, int ldy2,
                                  double *__restrict__ XV, sstepCoef C)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nr) return;
  const double *__restrict__ X = (blockIdx.y == 0) ? X1 : X2;
  double *__restrict__ Y       = (blockIdx.y == 0) ? Y1 : Y2;
  size_t ldx = (blockIdx.y == 0) ? ldx1 : ldx2;
  size_t ldy = (blockIdx.y == 0) ? ldy1 : ldy2;
  /* all 2*S loads first, so that they are in flight together */
  double a[S], y[S];
#pragma unroll
  for (int k = 0; k < S; k++) a[k] = __ldg(X + k * ldx + i);
#pragma unroll
  for (int j = 0; j < S; j++) y[j] = Y[j * ldy + i];
#pragma unroll
  for (int j = 0; j < S; j++) {
#pragma unroll
    for (int k = 0; k < S; k++) y[j] = fma(a[k], C.c[j * S + k], y[j]);
  }
#pragma unroll
  for (int j = 0; j < S; j++) Y[j * ldy + i] = y[j];
  if ((XV != NULL) && (blockIdx.y == 0)) {
    double xi = XV[i];
#pragma unroll
    for (int k = 0; k < S; k++) xi = fma(a[k], C.a[k], xi);
    XV[i] = xi;
  }
}

/* x += P*alpha, r -= V*alpha */
template<int S>
__global__ void sstep_xr_kernel(int nr, const double *__restrict__ P, int ldp,
                                const double *__restrict__ V, int ldv,
                                double *__restrict__ x, double *__restrict__ r, sstepCoef A)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nr) return;
  double xi = x[i], ri = r[i];
  double p[S], w[S];
#pragma unroll
  for (int k = 0; k < S; k++) {
    p[k] = __ldg(P + (size_t) k * ldp + i);
    w[k] = __ldg(V + (size_t) k * ldv + i);
  }
#pragma unroll
  for (int k = 0; k < S; k++) {
    xi = fma(p[k], A.c[k], xi);
    ri = fma(-w[k], A.c[k], ri);
  }
  x[i] = xi;
  r[i] = ri;
}

/* r -= V*alpha */
template<int S>
__global__ void sstep_r_kernel(int nr, const double *__restrict__ V, int ldv,
                               double *__restrict__ r, sstepCoef A)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nr) return;
  double ri = r[i];
  double w[S];
#pragma unroll
  for (int k = 0; k < S; k++) w[k] = __ldg(V + (size_t) k * ldv + i);
#pragma unroll
  for (int k = 0; k < S; k++) ri = fma(-w[k], A.c[k], ri);
  r[i] = ri;
}

extern "C" {

/* Z = Z + P*beta, Q = Q + V*beta and, with x not null, x = x + P*alpha;
 * beta host array (s, s) col major, alpha host array (s) */
int psi_cuda_d_sstep_upd2x(void *P, void *Z, void *V, void *Q, const double *beta,
                           void *x, const double *alpha, int s, int nr)
{
  if (s < 1 || s > SSTEP_MAXS) return -1;
  if (!mv_ok(P, s, nr) || !mv_ok(Z, s, nr) || !mv_ok(V, s, nr) || !mv_ok(Q, s, nr)) return -1;
  if ((x != NULL) && !mv_ok(x, 1, nr)) return -1;
  if (nr <= 0) return 0;
  cudaStream_t stream = psb_cudaGetHandle()->currentStream;
  sstepCoef C;
  for (int k = 0; k < s * s; k++) C.c[k] = beta[k];
  for (int k = 0; k < s; k++) C.a[k] = (x != NULL) ? alpha[k] : 0.0;
  double *xv = (x != NULL) ? mv_col(x, 0) : NULL;
  struct MultiVectDevice *dP = (struct MultiVectDevice *) P, *dZ = (struct MultiVectDevice *) Z;
  struct MultiVectDevice *dV = (struct MultiVectDevice *) V, *dQ = (struct MultiVectDevice *) Q;
  dim3 grid((nr + UPD_THREADS - 1) / UPD_THREADS, 2);
#define UPD_CALL(S) sstep_upd2_kernel<S><<<grid, UPD_THREADS, 0, stream>>>(nr,             \
      (const double *) dP->v_, dP->pitch_, (double *) dZ->v_, dZ->pitch_,                   \
      (const double *) dV->v_, dV->pitch_, (double *) dQ->v_, dQ->pitch_, xv, C)
  SSTEP_DISPATCH(s, UPD_CALL)
#undef UPD_CALL
  cudaError_t err = cudaGetLastError();
  return (err == cudaSuccess) ? 0 : (int) err;
}

/* Z = Z + P*beta, Q = Q + V*beta */
int psi_cuda_d_sstep_upd2(void *P, void *Z, void *V, void *Q, const double *beta, int s, int nr)
{
  return psi_cuda_d_sstep_upd2x(P, Z, V, Q, beta, NULL, NULL, s, nr);
}

/* r = r - V*alpha; alpha host array (s) */
int psi_cuda_d_sstep_r(void *V, const double *alpha, void *r, int s, int nr)
{
  if (s < 1 || s > SSTEP_MAXS) return -1;
  if (!mv_ok(V, s, nr) || !mv_ok(r, 1, nr)) return -1;
  if (nr <= 0) return 0;
  cudaStream_t stream = psb_cudaGetHandle()->currentStream;
  sstepCoef A;
  for (int k = 0; k < s; k++) A.c[k] = alpha[k];
  struct MultiVectDevice *dV = (struct MultiVectDevice *) V;
  int grid = (nr + UPD_THREADS - 1) / UPD_THREADS;
#define R_CALL(S) sstep_r_kernel<S><<<grid, UPD_THREADS, 0, stream>>>(nr,                   \
      (const double *) dV->v_, dV->pitch_, (double *) mv_col(r, 0), A)
  SSTEP_DISPATCH(s, R_CALL)
#undef R_CALL
  cudaError_t err = cudaGetLastError();
  return (err == cudaSuccess) ? 0 : (int) err;
}

/* x = x + P*alpha, r = r - V*alpha; alpha host array (s) */
int psi_cuda_d_sstep_xr(void *P, void *V, const double *alpha, void *x, void *r, int s, int nr)
{
  if (s < 1 || s > SSTEP_MAXS) return -1;
  if (!mv_ok(P, s, nr) || !mv_ok(V, s, nr) || !mv_ok(x, 1, nr) || !mv_ok(r, 1, nr)) return -1;
  if (nr <= 0) return 0;
  cudaStream_t stream = psb_cudaGetHandle()->currentStream;
  sstepCoef A;
  for (int k = 0; k < s; k++) A.c[k] = alpha[k];
  struct MultiVectDevice *dP = (struct MultiVectDevice *) P, *dV = (struct MultiVectDevice *) V;
  int grid = (nr + UPD_THREADS - 1) / UPD_THREADS;
#define XR_CALL(S) sstep_xr_kernel<S><<<grid, UPD_THREADS, 0, stream>>>(nr,                 \
      (const double *) dP->v_, dP->pitch_, (const double *) dV->v_, dV->pitch_,             \
      (double *) mv_col(x, 0), (double *) mv_col(r, 0), A)
  SSTEP_DISPATCH(s, XR_CALL)
#undef XR_CALL
  cudaError_t err = cudaGetLastError();
  return (err == cudaSuccess) ? 0 : (int) err;
}

} /* extern "C" */
