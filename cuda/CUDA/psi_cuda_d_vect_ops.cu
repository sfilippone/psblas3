/*
 * Entrywise vector operations on the device, double precision.
 *
 *  psi_cuda_d_add_scaled_sum   y = y + d*(x + w) in one pass, a Jacobi sweep
 *                      y = y + D^-1 (b - A y) with w = -A y and d = D^-1
 *
 * The vectors are MultiVectDevice structures, only their first column is used.
 */
#include <cuda_runtime.h>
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

__global__ void add_scaled_sum_kernel(int num_rows, const double *__restrict__ d, const double *__restrict__ x,
                              const double *__restrict__ w, double *__restrict__ y)
{
  int row;

  row = blockIdx.x * blockDim.x + threadIdx.x;
  if (row < num_rows) y[row] = fma(d[row], x[row] + w[row], y[row]);
}

extern "C"
int psi_cuda_d_add_scaled_sum(int num_rows, void *d, void *x, void *w, void *y)
{
  struct MultiVectDevice *device_d, *device_x, *device_w, *device_y;
  cudaStream_t stream;
  cudaError_t  status;
  int grid_size;

  device_d = (struct MultiVectDevice *) d;
  device_x = (struct MultiVectDevice *) x;
  device_w = (struct MultiVectDevice *) w;
  device_y = (struct MultiVectDevice *) y;
  if (!device_d || !device_x || !device_w || !device_y) return -1;
  if (device_d->size_ < num_rows || device_x->size_ < num_rows
      || device_w->size_ < num_rows || device_y->size_ < num_rows) return -1;
  if (num_rows <= 0) return 0;
  stream    = psb_cudaGetHandle()->currentStream;
  grid_size = (num_rows + VECTOR_OPS_THREADS - 1) / VECTOR_OPS_THREADS;
  add_scaled_sum_kernel<<<grid_size, VECTOR_OPS_THREADS, 0, stream>>>(num_rows,
      (const double *) device_d->v_, (const double *) device_x->v_,
      (const double *) device_w->v_, (double *) device_y->v_);
  status = cudaGetLastError();
  return (status == cudaSuccess) ? 0 : (int) status;
}
