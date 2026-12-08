/*
 * Entrywise vector operations on the device, double precision complex.
 *
 *  psi_cuda_z_add_scaled_sum      y = y + d*(x + w) in one pass, a Jacobi sweep
 *                                 y = y + D^-1 (b - A y) with w = -A y and d = D^-1
 *  psi_cuda_z_add_scaled_sum_col  the same on columns, column column_y of y and column_x of x
 *                                 are columns of multivectors, d and w are vectors
 *
 * The arguments are MultiVectDevice structures. For d and w, and for x and y in
 * psi_cuda_z_add_scaled_sum, only their first column is used.
 */
#include <cuda_runtime.h>
#include <cuComplex.h>
#include "core.h"

/* Same layout as struct MultiVectDevice in vectordev.h (a C header, not
 * included here, see psi_cuda_d_sstep.cu). */
struct MultiVectDevice
{
  int count_;
  int size_;
  int pitch_;
  void *v_;
};

extern "C" spgpuHandle_t psb_cudaGetHandle();

#define VECTOR_OPS_THREADS 256

__global__ void add_scaled_sum_kernel(int num_rows, const cuDoubleComplex *__restrict__ d,
                                      const cuDoubleComplex *__restrict__ x, const cuDoubleComplex *__restrict__ w,
                                      cuDoubleComplex *__restrict__ y)
{
  int row;

  row = blockIdx.x * blockDim.x + threadIdx.x;
  if (row < num_rows) y[row] = cuCfma(d[row], cuCadd(x[row], w[row]), y[row]);
}

/* Launch on the current stream, the pointers are the device entries */
static int launch_add_scaled_sum(int num_rows, const cuDoubleComplex *d, const cuDoubleComplex *x,
                                 const cuDoubleComplex *w, cuDoubleComplex *y)
{
  cudaStream_t stream;
  cudaError_t  status;
  int grid_size;

  stream    = psb_cudaGetHandle()->currentStream;
  grid_size = (num_rows + VECTOR_OPS_THREADS - 1) / VECTOR_OPS_THREADS;
  add_scaled_sum_kernel<<<grid_size, VECTOR_OPS_THREADS, 0, stream>>>(num_rows, d, x, w, y);
  status = cudaGetLastError();
  return (status == cudaSuccess) ? 0 : (int) status;
}

extern "C"
int psi_cuda_z_add_scaled_sum(int num_rows, void *d, void *x, void *w, void *y)
{
  struct MultiVectDevice *device_d, *device_x, *device_w, *device_y;

  device_d = (struct MultiVectDevice *) d;
  device_x = (struct MultiVectDevice *) x;
  device_w = (struct MultiVectDevice *) w;
  device_y = (struct MultiVectDevice *) y;
  if (!device_d || !device_x || !device_w || !device_y) return -1;
  if (device_d->size_ < num_rows || device_x->size_ < num_rows
      || device_w->size_ < num_rows || device_y->size_ < num_rows) return -1;
  if (num_rows <= 0) return 0;
  return launch_add_scaled_sum(num_rows, (const cuDoubleComplex *) device_d->v_,
                               (const cuDoubleComplex *) device_x->v_, (const cuDoubleComplex *) device_w->v_,
                               (cuDoubleComplex *) device_y->v_);
}

/* The columns are counted from 1, as in Fortran */
extern "C"
int psi_cuda_z_add_scaled_sum_col(int num_rows, void *d, void *x, int column_x,
                                  void *w, void *y, int column_y)
{
  struct MultiVectDevice *device_d, *device_x, *device_w, *device_y;
  const cuDoubleComplex *x_column;
  cuDoubleComplex *y_column;

  device_d = (struct MultiVectDevice *) d;
  device_x = (struct MultiVectDevice *) x;
  device_w = (struct MultiVectDevice *) w;
  device_y = (struct MultiVectDevice *) y;
  if (!device_d || !device_x || !device_w || !device_y) return -1;
  if (device_d->size_ < num_rows || device_x->size_ < num_rows
      || device_w->size_ < num_rows || device_y->size_ < num_rows) return -1;
  if (column_x < 1 || column_x > device_x->count_
      || column_y < 1 || column_y > device_y->count_) return -1;
  if (num_rows <= 0) return 0;
  x_column = (const cuDoubleComplex *) device_x->v_ + (size_t) device_x->pitch_ * (column_x - 1);
  y_column = (cuDoubleComplex *) device_y->v_ + (size_t) device_y->pitch_ * (column_y - 1);
  return launch_add_scaled_sum(num_rows, (const cuDoubleComplex *) device_d->v_, x_column,
                               (const cuDoubleComplex *) device_w->v_, y_column);
}
