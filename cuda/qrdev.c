#include "psb_config.h"
#include "vectordev.h"
#include "spgpu/vector.h"
#include <cusolverDn.h>
#if !defined(PSB_SERIAL_MPI)
#include <mpi.h>
#endif
#include <limits.h>

/* Arithmetic-specific library calls. Pointer arguments carry one of the four
 * PSBLAS floating-point formats; MPI moves them without dereferencing them. */
struct qr_ops {
  size_t size;
  cusolverStatus_t (*factor_size)(cusolverDnHandle_t, int, int, void *, int *);
  cusolverStatus_t (*factor)(cusolverDnHandle_t, int, int, void *, void *, void *, int, int *);
  cusolverStatus_t (*form_size)(cusolverDnHandle_t, int, int, void *, void *, int *);
  cusolverStatus_t (*form)(cusolverDnHandle_t, int, int, void *, void *, void *, int, int *);
  cublasStatus_t (*merge)(cublasHandle_t, int, void *, void *, int *);
  cublasStatus_t (*multiply)(cublasHandle_t, int, int, const void *, const void *, void *);
  cublasStatus_t (*trsm)(cublasHandle_t, int, int, const void *, void *, int);
  void (*gather)(spgpuHandle_t, void *, int, const int *, const void *);
  void (*scatter)(spgpuHandle_t, void *, int, const int *, const void *);
};

#define QR_OPS(P, T, FORM, ONE, ZERO) \
static cusolverStatus_t P##_factor_size(cusolverDnHandle_t h, int m, int n, void *a, int *l) \
{ return cusolverDn##P##geqrf_bufferSize(h,m,n,a,m,l); } \
static cusolverStatus_t P##_factor(cusolverDnHandle_t h, int m, int n, void *a, void *t, \
                                   void *w, int l, int *info) \
{ return cusolverDn##P##geqrf(h,m,n,a,m,t,w,l,info); } \
static cusolverStatus_t P##_form_size(cusolverDnHandle_t h, int m, int n, void *a, void *t, int *l) \
{ return cusolverDn##P##FORM##_bufferSize(h,m,n,n,a,m,t,l); } \
static cusolverStatus_t P##_form(cusolverDnHandle_t h, int m, int n, void *a, void *t, \
                                 void *w, int l, int *info) \
{ return cusolverDn##P##FORM(h,m,n,n,a,m,t,w,l,info); } \
static cublasStatus_t P##_merge(cublasHandle_t h, int n, void *a, void *t, int *info) \
{ return cublas##P##geqrfBatched(h,2*n,n,a,2*n,t,info,1); } \
static cublasStatus_t P##_multiply(cublasHandle_t h, int m, int n, const void *a, const void *b, void *c) \
{ \
  const T one = ONE, zero = ZERO; \
  return cublas##P##gemm(h,CUBLAS_OP_N,CUBLAS_OP_N,m,n,n,&one,a,m,b,n,&zero,c,m); \
} \
static cublasStatus_t P##_trsm(cublasHandle_t h, int m, int n, const void *t, void *x, int ldx) \
{ \
  const T one = ONE; \
  return cublas##P##trsm(h,CUBLAS_SIDE_RIGHT,CUBLAS_FILL_MODE_UPPER,CUBLAS_OP_N, \
                         CUBLAS_DIAG_NON_UNIT,m,n,&one,t,n,x,ldx); \
} \
static void P##_gather(spgpuHandle_t h, void *y, int n, const int *i, const void *x) \
{ spgpu##P##gath(h,y,n,i,1,x); } \
static void P##_scatter(spgpuHandle_t h, void *y, int n, const int *i, const void *x) \
{ spgpu##P##scat(h,y,n,x,i,1,ZERO); } \
static const struct qr_ops P##_ops = {sizeof(T), P##_factor_size, P##_factor, P##_form_size, P##_form, \
                                     P##_merge, P##_multiply, P##_trsm, P##_gather, P##_scatter};

QR_OPS(S, float, orgqr, 1.0f, 0.0f)
QR_OPS(D, double, orgqr, 1.0, 0.0)
QR_OPS(C, cuComplex, ungqr, make_cuComplex(1,0), make_cuComplex(0,0))
QR_OPS(Z, cuDoubleComplex, ungqr, make_cuDoubleComplex(1,0), make_cuDoubleComplex(0,0))

static const struct qr_ops *const ops[] = {NULL, &S_ops, &D_ops, &C_ops, &Z_ops};

/* Cholesky QR only transfers the small triangular factor to the device. */
int trsmMultiVecDevice(void *input, int nr, int n, int element_type, const void *host_t)
{
  struct MultiVectDevice *x = input;
  cudaStream_t stream;
  void *t = NULL;
  int status = SPGPU_SUCCESS;

  if (!x || !host_t || nr < 0 || nr > x->size_ || n < 1 || n > x->count_ || n > INT_MAX/n ||
      element_type < SPGPU_TYPE_FLOAT || element_type > SPGPU_TYPE_COMPLEX_DOUBLE)
    return SPGPU_UNSPECIFIED;
  if (nr == 0) return SPGPU_SUCCESS;

  cublasHandle_t blas = psb_cudaGetCublasHandle();
  if (!blas || cublasGetStream(blas,&stream) != CUBLAS_STATUS_SUCCESS) return SPGPU_UNSPECIFIED;
  size_t bytes = (size_t)n*n*ops[element_type]->size;
  if (cudaMalloc(&t,bytes) != cudaSuccess) return SPGPU_OUTOFMEMORY;
  if (cudaMemcpyAsync(t,host_t,bytes,cudaMemcpyHostToDevice,stream) != cudaSuccess ||
      ops[element_type]->trsm(blas,nr,n,t,x->v_,x->pitch_) != CUBLAS_STATUS_SUCCESS ||
      cudaStreamSynchronize(stream) != cudaSuccess)
    status = SPGPU_UNSPECIFIED;
  cudaFree(t);
  return status;
}

struct qr_work {
  const struct qr_ops *ops;
  cudaStream_t stream;
  cublasHandle_t blas;
  cusolverDnHandle_t solver;
  void *scratch;
  int *device_info;
  int lwork;
};

static int copy_columns(struct qr_work *w, void *dst, int ldd, const void *src, int lds,
                        int rows, int cols, enum cudaMemcpyKind direction)
{
  size_t s = w->ops->size;
  if (rows == 0) return 1;
  return cudaMemcpy2DAsync(dst, ldd*s, src, lds*s, rows*s, cols, direction, w->stream) == cudaSuccess;
}

static int extract_r(struct qr_work *w, void *r, const void *a, int m, int n)
{
  size_t s = w->ops->size;
  if (cudaMemsetAsync(r, 0, (size_t)n*n*s, w->stream) != cudaSuccess) return 0;
  for (int j = 0; j < n; ++j)
    if (cudaMemcpyAsync((char *)r + (size_t)j*n*s, (const char *)a + (size_t)j*m*s,
                        (j+1)*s, cudaMemcpyDeviceToDevice, w->stream) != cudaSuccess) return 0;
  return 1;
}

static int reserve_work(struct qr_work *w, int lwork)
{
  if (lwork <= w->lwork) return 1;
  if (w->scratch) cudaFree(w->scratch);
  w->scratch = NULL;
  w->lwork = 0;
  if (cudaMalloc(&w->scratch, (size_t)lwork*w->ops->size) != cudaSuccess) return 0;
  w->lwork = lwork;
  return 1;
}

static int solver_ok(struct qr_work *w)
{
  int info;
  return cudaMemcpyAsync(&info, w->device_info, sizeof(info), cudaMemcpyDeviceToHost, w->stream) == cudaSuccess &&
         cudaStreamSynchronize(w->stream) == cudaSuccess && info == 0;
}

static int form_q(struct qr_work *w, int m, int n, void *a, void *tau)
{
  int lwork;
  return w->ops->form_size(w->solver,m,n,a,tau,&lwork) == CUSOLVER_STATUS_SUCCESS &&
         reserve_work(w,lwork) &&
         w->ops->form(w->solver,m,n,a,tau,w->scratch,w->lwork,w->device_info) == CUSOLVER_STATUS_SUCCESS &&
         solver_ok(w);
}

/* The usual case is a contiguous owned prefix. Other distributions use the
 * same indexed gather as CUDA halo exchange. */
static int pack_rows(struct qr_work *w, spgpuHandle_t handle, void *a, int m, int n,
                     const struct MultiVectDevice *x, int nr, const int *rows, int *indices)
{
  size_t s = w->ops->size;
  int consecutive = 1;
  for (int i = 0; i < nr; ++i) {
    if (rows[i] < 1 || rows[i] > x->size_) return 0;
    if (i > 0 && rows[i] - rows[i-1] != 1) consecutive = 0;
  }
  if (nr < m && cudaMemset2DAsync((char *)a+nr*s,m*s,0,(m-nr)*s,n,w->stream) != cudaSuccess) return 0;
  if (consecutive)
    return copy_columns(w,a,m,(const char *)x->v_+(rows[0]-1)*s,x->pitch_,nr,n,cudaMemcpyDeviceToDevice);
  if (cudaMemcpyAsync(indices,rows,(size_t)nr*sizeof(*indices),cudaMemcpyHostToDevice,w->stream) != cudaSuccess) return 0;
  for (int j = 0; j < n; ++j)
    w->ops->gather(handle,(char *)a+(size_t)j*m*s,nr,indices,(const char *)x->v_+(size_t)j*x->pitch_*s);
  return cudaPeekAtLastError() == cudaSuccess;
}

#if !defined(PSB_SERIAL_MPI)
static int stage_status(MPI_Comm comm, int local)
{
  int result;
  return MPI_Allreduce(&local,&result,1,MPI_INT,MPI_MAX,comm) == MPI_SUCCESS ? result : SPGPU_UNSPECIFIED;
}
#endif

/* Tree exchanges use device buffers. The Fortran interface returns R on
 * the host on every rank, so broadcast it there after the factorization. */
int qrMultiVecDevice(void *input, void *output, const int *rows, int nr, int n, int nc,
                     int element_type, int replicated, int fcomm, int root, void *host_r,
                     const int *left_rows)
{
  const struct MultiVectDevice *x = input;
  struct MultiVectDevice *q = output;
  struct qr_work w = {0};
  spgpuHandle_t handle = psb_cudaGetHandle();
  int rank = 0, np = 1, levels = 0, merge_count = 0, status = SPGPU_SUCCESS;
  int m = nr > n ? nr : n, lwork = 0;
  void *a = NULL, *tau = NULL, *r = NULL, *recv = NULL, *coeff = NULL, *product = NULL;
  void *merge_q = NULL, *matrix_ptr = NULL, *tau_ptr = NULL;
  int *indices = NULL;
#if !defined(PSB_SERIAL_MPI)
  MPI_Comm comm;
  MPI_Datatype datatype;
  const MPI_Datatype types[] = {MPI_DATATYPE_NULL, MPI_FLOAT, MPI_DOUBLE, MPI_C_FLOAT_COMPLEX, MPI_C_DOUBLE_COMPLEX};
  if (MPI_Comm_dup(MPI_Comm_f2c((MPI_Fint)fcomm), &comm) != MPI_SUCCESS) return SPGPU_UNSPECIFIED;
  MPI_Comm_rank(comm,&rank);
  MPI_Comm_size(comm,&np);
#endif

  if (!handle || !x || !q || element_type < SPGPU_TYPE_FLOAT || element_type > SPGPU_TYPE_COMPLEX_DOUBLE ||
      nr < 0 || n < 1 || n > INT_MAX/n || n > INT_MAX/2 || nc < nr || nc > x->size_ ||
      q->size_ < x->size_ || n > x->count_ || n > q->count_) {
    status = SPGPU_UNSPECIFIED;
  }
  const unsigned int me = (unsigned int)((rank + (long long)np - root) % np);
  for (unsigned int stride = 1; stride < (unsigned int)np; stride <<= 1) {
    ++levels;
    if ((me & (2*stride-1)) == 0 && (me ^ stride) < (unsigned int)np) ++merge_count;
  }

#if !defined(PSB_SERIAL_MPI)
  status = stage_status(comm,status);
#endif
  if (status != SPGPU_SUCCESS) goto done;

  w.ops = ops[element_type];
  w.stream = spgpuGetStream(handle);
  const size_t s = w.ops->size, block = (size_t)n*n*s;
#if !defined(PSB_SERIAL_MPI)
  datatype = types[element_type];
#endif
  if (cusolverDnCreate(&w.solver) != CUSOLVER_STATUS_SUCCESS ||
      cusolverDnSetStream(w.solver,w.stream) != CUSOLVER_STATUS_SUCCESS ||
      cublasCreate(&w.blas) != CUBLAS_STATUS_SUCCESS ||
      cublasSetStream(w.blas,w.stream) != CUBLAS_STATUS_SUCCESS) status = SPGPU_UNSPECIFIED;
  if (status == SPGPU_SUCCESS &&
      (cudaMalloc(&r,block) != cudaSuccess || cudaMalloc(&coeff,block) != cudaSuccess ||
       cudaMalloc((void **)&w.device_info,sizeof(int)) != cudaSuccess ||
       (nr > 0 && (cudaMalloc(&a,(size_t)m*n*s) != cudaSuccess ||
                   cudaMalloc((void **)&indices,nr*sizeof(int)) != cudaSuccess)) ||
       ((nr > 0 || merge_count > 0) && cudaMalloc(&tau,n*s) != cudaSuccess) ||
       (np > 1 && cudaMalloc(&recv,block) != cudaSuccess) ||
       (merge_count > 0 && (cudaMalloc(&merge_q,2*block*merge_count) != cudaSuccess ||
                           cudaMalloc(&matrix_ptr,sizeof(void *)) != cudaSuccess ||
                           cudaMalloc(&tau_ptr,sizeof(void *)) != cudaSuccess)) ||
       ((nr > 0 || merge_count > 0) && cudaMalloc(&product,(size_t)(m > 2*n ? m : 2*n)*n*s) != cudaSuccess)))
    status = SPGPU_OUTOFMEMORY;

  if (status == SPGPU_SUCCESS && cudaMemsetAsync(r,0,block,w.stream) != cudaSuccess) status = SPGPU_UNSPECIFIED;
  if (status == SPGPU_SUCCESS && nr > 0 &&
      (!pack_rows(&w,handle,a,m,n,x,nr,rows,indices) ||
       w.ops->factor_size(w.solver,m,n,a,&lwork) != CUSOLVER_STATUS_SUCCESS || !reserve_work(&w,lwork) ||
       w.ops->factor(w.solver,m,n,a,tau,w.scratch,w.lwork,w.device_info) != CUSOLVER_STATUS_SUCCESS ||
       !solver_ok(&w) || !extract_r(&w,r,a,m,n) || !form_q(&w,m,n,a,tau))) status = SPGPU_UNSPECIFIED;
  if (status == SPGPU_SUCCESS && merge_count > 0 &&
      cudaMemcpyAsync(tau_ptr,&tau,sizeof(tau),cudaMemcpyHostToDevice,w.stream) != cudaSuccess)
    status = SPGPU_UNSPECIFIED;
  if (status == SPGPU_SUCCESS && cudaStreamSynchronize(w.stream) != cudaSuccess) status = SPGPU_UNSPECIFIED;
#if !defined(PSB_SERIAL_MPI)
  status = stage_status(comm,status);
#endif
  if (status != SPGPU_SUCCESS) goto done;

#if !defined(PSB_SERIAL_MPI)
  /* The upward tree keeps one explicit thin Q per merge on the receiving GPU. */
  int saved = 0;
  for (int level = 0; level < levels; ++level) {
    unsigned int stride = 1U << level, peer = me ^ stride;
    if (me & stride) {
      int dest = (peer + (long long)root) % np;
      if (MPI_Send(r,n*n,datatype,dest,0,comm) != MPI_SUCCESS) status = SPGPU_UNSPECIFIED;
      break;
    }
    if (peer >= (unsigned int)np) continue;
    int from = (peer + (long long)root) % np;
    if (MPI_Recv(recv,n*n,datatype,from,0,comm,MPI_STATUS_IGNORE) != MPI_SUCCESS) status = SPGPU_UNSPECIFIED;
    void *stack = (char *)merge_q + 2*block*saved++;
    int info;
    /* For short left subtrees put the right factor ahead of any padding. */
    const int h = left_rows[level];
    if (status == SPGPU_SUCCESS &&
        (!copy_columns(&w,stack,2*n,r,n,h,n,cudaMemcpyDeviceToDevice) ||
         !copy_columns(&w,(char *)stack+h*s,2*n,recv,n,n,n,cudaMemcpyDeviceToDevice) ||
         (h < n && cudaMemset2DAsync((char *)stack+(h+n)*s,2*n*s,0,(n-h)*s,n,w.stream) != cudaSuccess) ||
         cudaMemcpyAsync(matrix_ptr,&stack,sizeof(stack),cudaMemcpyHostToDevice,w.stream) != cudaSuccess ||
         w.ops->merge(w.blas,n,matrix_ptr,tau_ptr,&info) != CUBLAS_STATUS_SUCCESS || info != 0 ||
         !extract_r(&w,r,stack,2*n,n) || !form_q(&w,2*n,n,stack,tau))) status = SPGPU_UNSPECIFIED;
    if (cudaStreamSynchronize(w.stream) != cudaSuccess) status = SPGPU_UNSPECIFIED;
  }
  status = stage_status(comm,status);
  if (status != SPGPU_SUCCESS) goto done;
#endif

  /* Start with I on the root. The initial weights contain only small host
   * metadata; all subsequent weights and products stay on the device. */
  if (rank == root && status == SPGPU_SUCCESS) {
    void *identity = calloc(1,block);
    if (!identity) status = SPGPU_OUTOFMEMORY;
    if (identity) {
      for (int j = 0; j < n; ++j) {
        size_t k = (size_t)j*(n+1)*s;
        if (element_type == SPGPU_TYPE_FLOAT || element_type == SPGPU_TYPE_COMPLEX_FLOAT)
          *(float *)((char *)identity+k) = 1;
        else
          *(double *)((char *)identity+k) = 1;
      }
      if (cudaMemcpy(coeff,identity,block,cudaMemcpyHostToDevice) != cudaSuccess) status = SPGPU_UNSPECIFIED;
      free(identity);
    }
  }

#if !defined(PSB_SERIAL_MPI)
  status = stage_status(comm,status);
  if (status != SPGPU_SUCCESS) goto done;
  for (int level = levels - 1; level >= 0; --level) {
    unsigned int stride = 1U << level, peer = me ^ stride;
    if ((me & (stride-1)) || peer >= (unsigned int)np) continue;
    int partner = (peer + (long long)root) % np;
    if (me & stride) {
      if (MPI_Recv(coeff,n*n,datatype,partner,1,comm,MPI_STATUS_IGNORE) != MPI_SUCCESS)
        status = SPGPU_UNSPECIFIED;
    } else {
      const void *stack = (const char *)merge_q + 2*block*--saved;
      const int h = left_rows[level];
      if (status == SPGPU_SUCCESS &&
          (w.ops->multiply(w.blas,2*n,n,stack,coeff,product) != CUBLAS_STATUS_SUCCESS ||
           !copy_columns(&w,coeff,n,product,2*n,h,n,cudaMemcpyDeviceToDevice) ||
           (h < n && cudaMemset2DAsync((char *)coeff+h*s,n*s,0,(n-h)*s,n,w.stream) != cudaSuccess) ||
           !copy_columns(&w,recv,n,(char *)product+h*s,2*n,n,n,cudaMemcpyDeviceToDevice)))
        status = SPGPU_UNSPECIFIED;
      if (cudaStreamSynchronize(w.stream) != cudaSuccess) status = SPGPU_UNSPECIFIED;
      if (MPI_Send(recv,n*n,datatype,partner,1,comm) != MPI_SUCCESS) status = SPGPU_UNSPECIFIED;
    }
  }
#endif

  if (status == SPGPU_SUCCESS && nc > 0 && cudaMemset2DAsync(q->v_,q->pitch_*s,0,nc*s,n,w.stream) != cudaSuccess)
    status = SPGPU_UNSPECIFIED;
  if (status == SPGPU_SUCCESS && x->size_ > nc &&
      !copy_columns(&w,(char *)q->v_+nc*s,q->pitch_,(const char *)x->v_+nc*s,x->pitch_,
                    x->size_-nc,n,cudaMemcpyDeviceToDevice)) status = SPGPU_UNSPECIFIED;
  if (status == SPGPU_SUCCESS && nr > 0) {
    if (w.ops->multiply(w.blas,m,n,a,coeff,product) != CUBLAS_STATUS_SUCCESS) status = SPGPU_UNSPECIFIED;
    if (status == SPGPU_SUCCESS && rows[nr-1] == nr) {
      if (!copy_columns(&w,q->v_,q->pitch_,product,m,nr,n,cudaMemcpyDeviceToDevice)) status = SPGPU_UNSPECIFIED;
    } else if (status == SPGPU_SUCCESS) {
      if (cudaMemcpyAsync(indices,rows,(size_t)nr*sizeof(*indices),cudaMemcpyHostToDevice,w.stream) != cudaSuccess)
        status = SPGPU_UNSPECIFIED;
      for (int j = 0; j < n && status == SPGPU_SUCCESS; ++j)
        w.ops->scatter(handle,(char *)q->v_+(size_t)j*q->pitch_*s,nr,indices,(const char *)product+(size_t)j*m*s);
      if (cudaPeekAtLastError() != cudaSuccess) status = SPGPU_UNSPECIFIED;
    }
  }
  /* Only the root has the final R. Some CUDA-aware MPI transports accept
   * device buffers for point-to-point calls but fail in MPI_Bcast. */
  if (rank == root && status == SPGPU_SUCCESS &&
      cudaMemcpyAsync(host_r,r,block,cudaMemcpyDeviceToHost,w.stream) != cudaSuccess)
    status = SPGPU_UNSPECIFIED;
  if (cudaStreamSynchronize(w.stream) != cudaSuccess) status = SPGPU_UNSPECIFIED;
#if !defined(PSB_SERIAL_MPI)
  status = stage_status(comm,status);
  if (status != SPGPU_SUCCESS) goto done;
  if (np > 1 && MPI_Bcast(host_r,n*n,datatype,root,comm) != MPI_SUCCESS) status = SPGPU_UNSPECIFIED;
  if (replicated && np > 1)
    for (int j = 0; j < n; ++j)
      if (MPI_Bcast((char *)q->v_+(size_t)j*q->pitch_*s,nc,datatype,root,comm) != MPI_SUCCESS)
        status = SPGPU_UNSPECIFIED;
#endif

done:
  if (w.solver) cusolverDnDestroy(w.solver);
  if (w.blas) cublasDestroy(w.blas);
  cudaFree(w.device_info);
  cudaFree(w.scratch);
  cudaFree(a);
  cudaFree(tau);
  cudaFree(r);
  cudaFree(recv);
  cudaFree(coeff);
  cudaFree(product);
  cudaFree(merge_q);
  cudaFree(matrix_ptr);
  cudaFree(tau_ptr);
  cudaFree(indices);
#if !defined(PSB_SERIAL_MPI)
  MPI_Comm_free(&comm);
#endif
  return status;
}
