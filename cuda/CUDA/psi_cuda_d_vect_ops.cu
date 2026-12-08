/*
 * Entrywise vector operations on the device, double precision.
 *
 *  psi_cuda_d_addmlt : y = y + d*(x + w), one pass (a Jacobi sweep
 *                      y = y + D^-1 (b - A y) with w = -A y and d = D^-1).
 *
 * The vectors are MultiVectDevice structures; only their first column is used.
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

#define VOPS_THREADS 256

__global__ void addmlt_kernel(int n, const double *__restrict__ d, const double *__restrict__ x,
                              const double *__restrict__ w, double *__restrict__ y)
{
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) y[i] = fma(d[i], x[i] + w[i], y[i]);
}

extern "C"
int psi_cuda_d_addmlt(int n, void *d, void *x, void *w, void *y)
{
  struct MultiVectDevice *dd = (struct MultiVectDevice *) d, *dx = (struct MultiVectDevice *) x;
  struct MultiVectDevice *dw = (struct MultiVectDevice *) w, *dy = (struct MultiVectDevice *) y;
  if (!dd || !dx || !dw || !dy) return -1;
  if (dd->size_ < n || dx->size_ < n || dw->size_ < n || dy->size_ < n) return -1;
  if (n <= 0) return 0;
  cudaStream_t stream = psb_cudaGetHandle()->currentStream;
  addmlt_kernel<<<(n + VOPS_THREADS - 1) / VOPS_THREADS, VOPS_THREADS, 0, stream>>>(n,
      (const double *) dd->v_, (const double *) dx->v_, (const double *) dw->v_, (double *) dy->v_);
  cudaError_t err = cudaGetLastError();
  return (err == cudaSuccess) ? 0 : (int) err;
}
