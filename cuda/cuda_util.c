  /*             Parallel Sparse BLAS   GPU plugin  */
  /*   (C) Copyright 2013 */

  /*                      Salvatore Filippone */
  /*                      Alessandro Fanfarillo */
 
  /* Redistribution and use in source and binary forms, with or without */
  /* modification, are permitted provided that the following conditions */
  /* are met: */
  /*   1. Redistributions of source code must retain the above copyright */
  /*      notice, this list of conditions and the following disclaimer. */
  /*   2. Redistributions in binary form must reproduce the above copyright */
  /*      notice, this list of conditions, and the following disclaimer in the */
  /*      documentation and/or other materials provided with the distribution. */
  /*   3. The name of the PSBLAS group or the names of its contributors may */
  /*      not be used to endorse or promote products derived from this */
  /*      software without specific prior written permission. */
 
  /* THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS */
  /* ``AS IS'' AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED */
  /* TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR */
  /* PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE PSBLAS GROUP OR ITS CONTRIBUTORS */
  /* BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR */
  /* CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF */
  /* SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS */
  /* INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN */
  /* CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) */
  /* ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE */
  /* POSSIBILITY OF SUCH DAMAGE. */
 
  

#include "cuda_util.h"
#if !defined(PSB_SERIAL_MPI)
#include <mpi.h>
#endif

static int hasUVA=-1;
static struct cudaDeviceProp *prop=NULL;
static spgpuHandle_t psb_cuda_handle = NULL;
static cublasHandle_t psb_cublas_handle = NULL;
#if PSB_CUDA_VERSION >= 13000
static int memoryClockRate=-1;
#endif
#if defined(TRACK_CUDA_MALLOC)
static int64_t total_cuda_mem = 0;
#endif

int allocRemoteBuffer(void** buffer, size_t count)
{
  cudaError_t err = cudaMalloc(buffer, (size_t) count);
#if defined(TRACK_CUDA_MALLOC)
  total_cuda_mem += count;
  fprintf(stderr,"Tracking CUDA allocRemoteBuffer for %ld bytes total  %ld  address %p\n",
	  count, total_cuda_mem, *buffer);
#endif
    
  if (err == cudaSuccess)
    {
      return SPGPU_SUCCESS;
    }
  else
    { 
      fprintf(stderr,"CUDA allocRemoteBuffer for %ld bytes Error: %s \n",
	      count, cudaGetErrorString(err));
      if(err == cudaErrorMemoryAllocation)
	return SPGPU_OUTOFMEMORY;
      else
	return SPGPU_UNSPECIFIED;
    }
}

int hostRegisterMapped(void *pointer, size_t size) 
{
  cudaError_t err = cudaHostRegister(pointer, size, cudaHostRegisterMapped);

 if (err == cudaSuccess)
    {
      return SPGPU_SUCCESS;
    }
  else
    { 
      fprintf(stderr,"CUDA hostRegisterMapped Error: %s\n", cudaGetErrorString(err));
      if(err == cudaErrorMemoryAllocation)
	return SPGPU_OUTOFMEMORY;
      else
	return SPGPU_UNSPECIFIED;
    }
}

int getDevicePointer(void **d_p, void * h_p)
{
  cudaError_t err = cudaHostGetDevicePointer(d_p,h_p,0);

 if (err == cudaSuccess)
    {
      return SPGPU_SUCCESS;
    }
  else
    { 
      fprintf(stderr,"CUDA getDevicePointer Error: %s\n", cudaGetErrorString(err));
      if(err == cudaErrorMemoryAllocation)
	return SPGPU_OUTOFMEMORY;
      else
	return SPGPU_UNSPECIFIED;
    }
}

int registerMappedMemory(void *buffer, void **dp, size_t size)
{
  //cudaError_t err = cudaHostAlloc(buffer,size,cudaHostAllocMapped);
  cudaError_t err = cudaHostRegister(buffer, size, cudaHostRegisterMapped);
  if (err == cudaSuccess) err = cudaHostGetDevicePointer(dp,buffer,0);

  if (err == cudaSuccess)
    {
      err = cudaHostGetDevicePointer(dp,buffer,0);
      if (err == cudaSuccess)
	{
	  return SPGPU_SUCCESS;
	}
      else
	{
	  fprintf(stderr,"CUDA registerMappedMemory Error: %s\n", cudaGetErrorString(err));
	  return SPGPU_UNSPECIFIED;
	}
    }
  else
    { 
      fprintf(stderr,"CUDA registerMappedMemory Error: %s\n", cudaGetErrorString(err));
      if(err == cudaErrorMemoryAllocation)
	return SPGPU_OUTOFMEMORY;
      else
	return SPGPU_UNSPECIFIED;
    }
}

int allocMappedMemory(void **buffer, void **dp, size_t size)
{
  cudaError_t err = cudaHostAlloc(buffer,size,cudaHostAllocMapped);
  if (err == 0) err = cudaHostGetDevicePointer(dp,*buffer,0);

  if (err == cudaSuccess)
    {
      return SPGPU_SUCCESS;
    }
  else
    { 
      fprintf(stderr,"CUDA allocMappedMemory Error: %s\n", cudaGetErrorString(err));
      if(err == cudaErrorMemoryAllocation)
	return SPGPU_OUTOFMEMORY;
      else
	return SPGPU_UNSPECIFIED;
    }
}

int unregisterMappedMemory(void *buffer)
{
  //cudaError_t err = cudaHostAlloc(buffer,size,cudaHostAllocMapped);
  cudaError_t err = cudaHostUnregister(buffer);

  if (err == cudaSuccess)
    {
      return SPGPU_SUCCESS;
    }
  else
    { 
      fprintf(stderr,"CUDA unregisterMappedMemory Error: %s\n", cudaGetErrorString(err));
      if(err == cudaErrorMemoryAllocation)
	return SPGPU_OUTOFMEMORY;
      else
	return SPGPU_UNSPECIFIED;
    }
}

int writeRemoteBuffer(void* hostSrc, void* buffer, size_t count)
{
  cudaError_t err = cudaMemcpy(buffer, hostSrc, count, cudaMemcpyHostToDevice);

  if (err == cudaSuccess)
    return SPGPU_SUCCESS;	
  else {
    fprintf(stderr,"CUDA Error writeRemoteBuffer: %s  %p %p %ld\n", 
	    cudaGetErrorString(err),buffer, hostSrc, count);
    return SPGPU_UNSPECIFIED;
  }
}

int readRemoteBuffer(void* hostDest, void* buffer, size_t count)
{

  
  cudaError_t err1;
  cudaError_t err;
#if 0 
  {
    err1      =cudaGetLastError();
    fprintf(stderr,"CUDA Error prior to readRemoteBuffer: %s %d\n", 
	  cudaGetErrorString(err1),err1);
  }
  
#endif
  err = cudaMemcpy(hostDest, buffer, count, cudaMemcpyDeviceToHost);

  if (err == cudaSuccess)
    return SPGPU_SUCCESS;	
  else {
    fprintf(stderr,"CUDA Error readRemoteBuffer: %s %p  %p %ld %d\n", 
	    cudaGetErrorString(err),hostDest,buffer,count,err);
    return SPGPU_UNSPECIFIED;
  }
}

int writeRemoteBuffer2D(void* hostSrc, size_t hostPitch, void* buffer, size_t devicePitch,
                        size_t width, size_t height)
{
  cudaError_t err = cudaMemcpy2D(buffer, devicePitch, hostSrc, hostPitch,
                                 width, height, cudaMemcpyHostToDevice);

  if (err == cudaSuccess)
    return SPGPU_SUCCESS;
  else {
    fprintf(stderr,"CUDA Error writeRemoteBuffer2D: %s\n", cudaGetErrorString(err));
    return SPGPU_UNSPECIFIED;
  }
}

int readRemoteBuffer2D(void* hostDest, size_t hostPitch, void* buffer, size_t devicePitch,
                       size_t width, size_t height)
{
  cudaError_t err = cudaMemcpy2D(hostDest, hostPitch, buffer, devicePitch,
                                 width, height, cudaMemcpyDeviceToHost);

  if (err == cudaSuccess)
    return SPGPU_SUCCESS;
  else {
    fprintf(stderr,"CUDA Error readRemoteBuffer2D: %s\n", cudaGetErrorString(err));
    return SPGPU_UNSPECIFIED;
  }
}

int freeRemoteBuffer(void* buffer)
{
  cudaError_t err = cudaFree(buffer);
  if (err == cudaSuccess)
    return SPGPU_SUCCESS;	
  else {
    fprintf(stderr,"CUDA Error freeRemoteBuffer: %s  %p\n", cudaGetErrorString(err),buffer);
    return SPGPU_UNSPECIFIED;
  }
}

int gpuInit(int dev)
{

  int count,err;  
  
  if ((err=cudaSetDeviceFlags(cudaDeviceMapHost))!=cudaSuccess) 
    fprintf(stderr,"Error On SetDeviceFlags: %d '%s'\n",err,cudaGetErrorString(err));
  if ((prop=(struct cudaDeviceProp *) malloc(sizeof(struct cudaDeviceProp)))==NULL) {
    fprintf(stderr,"CUDA Error gpuInit3: not malloced prop\n");
    return SPGPU_UNSPECIFIED;
  }
  err = setDevice(dev);
  if (err != cudaSuccess) {
    fprintf(stderr,"CUDA Error gpuInit2: %s\n", cudaGetErrorString(err));
    return SPGPU_UNSPECIFIED;
  }
  if (!psb_cublas_handle)
    psb_cudaCreateCublasHandle();
  hasUVA=getDeviceHasUVA();
  FcusparseCreate();
  return err;
  
}

void gpuClose()
{
  //Free CFIBuffer
  resetCFIstaticBuffers();

  cudaStream_t st1, st2;
  if (! psb_cuda_handle)
    st1=spgpuGetStream(psb_cuda_handle);
  if (! psb_cublas_handle)
    cublasGetStream(psb_cublas_handle,&st2);
  FcusparseDestroy();
  psb_cudaDestroyHandle();
  if (st1 != st2) 
    psb_cudaDestroyCublasHandle();
  free(prop);
  prop=NULL;
  hasUVA=-1;
}


int setDevice(int dev)
{
  int count,err,idev;
  
  err = cudaGetDeviceCount(&count);
  if (err != cudaSuccess) {
    fprintf(stderr,"CUDA Error setDevice: %s\n", cudaGetErrorString(err));
    return SPGPU_UNSPECIFIED;
  }
  
  if ((0<=dev)&&(dev<count))
    idev = dev;
  else
    idev = 0;
  err = cudaSetDevice(idev);
  if (err != cudaSuccess) {
    fprintf(stderr,"CUDA Error gpuInit2: %s\n", cudaGetErrorString(err));
    return SPGPU_UNSPECIFIED;
  }
  err = cudaGetDeviceProperties(prop,idev);
  if (err != cudaSuccess) {
    fprintf(stderr,"CUDA Error gpuInit4: %s\n", cudaGetErrorString(err));
    return SPGPU_UNSPECIFIED;
  }
  
  return SPGPU_SUCCESS;
}

int getDevice()
{ int count;
  
  cudaGetDevice(&count);     
  return(count);
}

int getDeviceHasUVA()
{ int count=0;
  if (prop!=NULL) 
    count = prop->unifiedAddressing;
  return(count);
}

int getGPUMultiProcessors()
{ int count=0;
  if (prop!=NULL) 
    count = prop->multiProcessorCount;
  return(count);
}


int getGPUMemoryBusWidth()
{ int count=0;
#if PSB_CUDA_VERSION >= 5000
  if (prop!=NULL) 
    count = prop->memoryBusWidth;
#endif
  return(count);
}

#if PSB_CUDA_VERSION >= 13000
int getGPUMemoryClockRate(int dev)
#else
int getGPUMemoryClockRate()
#endif
{ int count=0;
#if PSB_CUDA_VERSION >= 5000
#if PSB_CUDA_VERSION >= 13000
  cudaDeviceGetAttribute(&memoryClockRate,
			 cudaDevAttrMemoryClockRate, dev);
  count = memoryClockRate;
#else
  if (prop!=NULL) 
    count = prop->memoryClockRate;
#endif
#endif
  return(count);
}

int getGPUWarpSize()
{ int count=0;
  if (prop!=NULL) 
    count = prop->warpSize;
  return(count);
}
int getGPUMaxThreadsPerBlock()
{ int count=0;
  if (prop!=NULL) 
    count = prop->maxThreadsPerBlock;
  return(count);
}
int getGPUMaxThreadsPerMP()
{ int count=0;
  if (prop!=NULL) 
    count = prop->maxThreadsPerMultiProcessor;
  return(count);
}
int getGPUMaxRegistersPerBlock()
{ int count=0;
  if (prop!=NULL) 
    count = prop->regsPerBlock;
  return(count);
}

void cpyGPUNameString(char *cstring)
{
  *cstring='\0';
  if (prop!=NULL) 
    strcpy(cstring,prop->name);

}

int DeviceHasUVA()
{ 
  return(hasUVA == 1);
}
  

int getDeviceCount()
{ int count;
  cudaError_t err;
  err = cudaGetDeviceCount(&count);
  if (err != cudaSuccess) {
    fprintf(stderr,"CUDA Error getDeviceCount: %s\n", cudaGetErrorString(err));
    return SPGPU_UNSPECIFIED;
  }
  return(count);
}

void cudaSync()
{
  cudaError_t err;
  err = cudaDeviceSynchronize();
#if 0
  if (err == cudaSuccess)
    return SPGPU_SUCCESS;	
  else {
    fprintf(stderr,"CUDA Error cudaSync: %s\n", cudaGetErrorString(err));
    return SPGPU_UNSPECIFIED;
  }
#else
  if (err != cudaSuccess) {
    fprintf(stderr,"CUDA Error cudaSync: %s\n", cudaGetErrorString(err));
  }
  return ;
#endif
}

void cudaReset()
{
  cudaError_t err;
  err = cudaDeviceReset();
#if 0
  if (err != cudaSuccess) {
    fprintf(stderr,"CUDA Error Reset: %s\n", cudaGetErrorString(err));
    return SPGPU_UNSPECIFIED;
  }
#else
  if (err != cudaSuccess) {
    fprintf(stderr,"CUDA Error Reset: %s\n", cudaGetErrorString(err));
  }
  return ;
#endif
}


spgpuHandle_t psb_cudaGetHandle()
{
  return psb_cuda_handle;
}

void psb_cudaCreateHandle()
{
  if (!psb_cuda_handle)
    spgpuCreate(&psb_cuda_handle, getDevice());
  
}

void psb_cudaDestroyHandle()
{
  if (!psb_cuda_handle)
    spgpuDestroy(psb_cuda_handle);
  psb_cuda_handle = NULL; 
}

cudaStream_t psb_cudaGetStream()
{
  return spgpuGetStream(psb_cuda_handle);
}

void  psb_cudaSetStream(cudaStream_t stream)
{
  spgpuSetStream(psb_cuda_handle, stream);
  return ;
}



cublasHandle_t psb_cudaGetCublasHandle()
{
  if (!psb_cublas_handle)
    psb_cudaCreateCublasHandle();
  return psb_cublas_handle;
}
void psb_cudaCreateCublasHandle()
{  if (!psb_cublas_handle)
    cublasCreate(&psb_cublas_handle);
}
void psb_cudaDestroyCublasHandle()
{
  if (!psb_cublas_handle)
    cublasDestroy(psb_cublas_handle);
  psb_cublas_handle=NULL;
}

/* Simple memory tools */ 

int allocateInt(void **d_int, int n)
{
  return allocRemoteBuffer((void **)(d_int), n*sizeof(int));
}

int writeInt(void *d_int, int* h_int, int n)
{
  int i,j;
  int *di;
  i = writeRemoteBuffer((void*)h_int, (void*)d_int, n*sizeof(int));
  return i;
}

int readInt(void* d_int, int* h_int, int n)
{ int i;
  i = readRemoteBuffer((void *) h_int, (void *) d_int, n*sizeof(int));
  //cudaSync();
  return(i);
}

int writeIntFirst(int first, void *d_int, int* h_int, int n, int IndexBase)
{
  int i,j;
  int *di=(int *) d_int;
  di = &(di[first-IndexBase]);
  i = writeRemoteBuffer((void*)h_int, (void*)di, n*sizeof(int));
  return i;
}

int readIntFirst(int first,void* d_int, int* h_int, int n, int IndexBase)
{ int i;
  int *di=(int *) d_int;
  di = &(di[first-IndexBase]);
  i = readRemoteBuffer((void *) h_int, (void *) di, n*sizeof(int));
  //cudaSync();
  return(i);
}

int allocateMultiInt(void **d_int, int m, int n)
{
  return allocRemoteBuffer((void **)(d_int), m*n*sizeof(int));
}

int writeMultiInt(void *d_int, int* h_int, int m, int n)
{
  int i,j;
  int *di;
  i = writeRemoteBuffer((void*)h_int, (void*)d_int, m*n*sizeof(int));
  return i;
}

int readMultiInt(void* d_int, int* h_int, int m, int n)
{ int i;
  i = readRemoteBuffer((void *) h_int, (void *) d_int, m*n*sizeof(int));
  //cudaSync();
  return(i);
}

void freeInt(void *d_int)
{
  //printf("Before freeInt\n");
  freeRemoteBuffer(d_int);
}




int allocateFloat(void **d_float, int n)
{
  return allocRemoteBuffer((void **)(d_float), n*sizeof(float));
}

int writeFloat(void *d_float, float* h_float, int n)
{
  int i;

  i = writeRemoteBuffer((void*)h_float, (void*)d_float, n*sizeof(float));

  return i;
}

int readFloat(void* d_float, float* h_float, int n)
{ int i;
  i = readRemoteBuffer((void *) h_float, (void *) d_float, n*sizeof(float));

  return(i);
}

int writeFloatFirst(int df, void *d_float, float* h_float, int n, int IndexBase)
{
  int i;

  float *dv=(float *) d_float;
  dv = &dv[df-IndexBase];
  i = writeRemoteBuffer((void*)h_float, (void*)dv, n*sizeof(float));

  return i;
}

int readFloatFirst(int df, void* d_float, float* h_float, int n, int IndexBase)
{ int i;
  float *dv=(float *) d_float;
  dv = &dv[df-IndexBase];    
  //fprintf(stderr,"readFloatFirst: %d %p %p %p %d \n",df,d_float,dv,h_float,n);
  i = readRemoteBuffer((void *) h_float, (void *) dv, n*sizeof(float));

  return(i);
}


int allocateMultiFloat(void **d_float, int m, int n)
{
  return allocRemoteBuffer((void **)(d_float), m*n*sizeof(float));
}

int writeMultiFloat(void *d_float, float* h_float, int m, int n)
{
  int i,j;
  i = writeRemoteBuffer((void*)h_float, (void*)d_float, m*n*sizeof(float));
  return i;
}

int readMultiFloat(void* d_float, float* h_float, int m, int n)
{ int i;
  i = readRemoteBuffer((void *) h_float, (void *) d_float, m*n*sizeof(float));
  //cudaSync();
  return(i);
}

void freeFloat(void *d_float)
{
  freeRemoteBuffer(d_float);
}



int allocateDouble(void **d_double, int n)
{
  return allocRemoteBuffer((void **)(d_double), n*sizeof(double));
}

int writeDouble(void *d_double, double* h_double, int n)
{
  int i;

  i = writeRemoteBuffer((void*)h_double, (void*)d_double, n*sizeof(double));

  return i;
}

int readDouble(void* d_double, double* h_double, int n)
{ int i;
  i = readRemoteBuffer((void *) h_double, (void *) d_double, n*sizeof(double));

  return(i);
}

int writeDoubleFirst(int df, void *d_double, double* h_double, int n, int IndexBase)
{
  int i;

  double *dv=(double *) d_double;
  dv = &dv[df-IndexBase];
  i = writeRemoteBuffer((void*)h_double, (void*)dv, n*sizeof(double));

  return i;
}

/*
 * Copy N elements of ELSIZE bytes inside a device buffer, from 1-based
 * position SRC to DST, queued on the PSBLAS stream (exchange of a process
 * with itself when the halo buffer lives in device memory). Type-agnostic.
 */
int copyDeviceRange(void *d_buf, int dst, int src, int n, int elsize)
{
  cudaError_t err;
  char *dv = (char *) d_buf;
  if (n <= 0) return(SPGPU_SUCCESS);
  err = cudaMemcpyAsync((void *) (dv + ((size_t) (dst-1))*elsize),
                        (void *) (dv + ((size_t) (src-1))*elsize),
                        ((size_t) n)*elsize, cudaMemcpyDeviceToDevice,
                        psb_cudaGetHandle()->currentStream);
  if (err != cudaSuccess) {
    fprintf(stderr,"CUDA Error copyDeviceRange: %s\n",cudaGetErrorString(err));
    return(SPGPU_UNSPECIFIED);
  }
  return(SPGPU_SUCCESS);
}

/*
 * Per-process shared device buffer for the halo exchange with CUDA-aware
 * MPI. Every vector exchanging its halo on the device uses this buffer, so
 * the CUDA IPC handle of a peer's buffer is opened by the MPI library once,
 * not once per vector. Held by one exchange at a time (acquire/release);
 * grown to the request rounded up to 1 MB (never shrinks, freed at
 * psb_cuda_exit). psi_c_cuda_ipc_warmup allocates 8 MB at init and every
 * vector assembly (psb_geasb) reserves the size of its halo, so the buffer
 * reaches its final size during the setup, not inside a solve (a
 * reallocation makes the peers open a new IPC handle). If the allocation
 * fails the exchange falls back to the host buffers.
 *   acquire: 0 = ok (*buf set), 1 = busy, 2 = allocation failed
 */
static void   *psb_comm_buf      = NULL;
static size_t  psb_comm_buf_sz   = 0;
static int     psb_comm_buf_busy = 0;   /* atomic: taken by one exchange */

int psi_c_cuda_comm_buf_acquire(size_t nbytes, void **buf)
{
  int expected = 0;
  *buf = NULL;
  /* Atomic test-and-set: with several threads exchanging halos at the same
   * time, one gets the buffer, the others use the host buffers. Pointer and
   * size are changed only by the holder. */
  if (!__atomic_compare_exchange_n(&psb_comm_buf_busy, &expected, 1, 0,
                                   __ATOMIC_ACQUIRE, __ATOMIC_RELAXED))
    return(1);
  if (nbytes > psb_comm_buf_sz) {
    /* exact request rounded up to 1 MB: bounded waste, no doubling */
    const size_t mb = ((size_t) 1) << 20;
    size_t sz = ((nbytes + mb - 1) / mb) * mb;
    if (sz == 0) sz = mb;
    if (psb_comm_buf != NULL) cudaFree(psb_comm_buf);
    psb_comm_buf = NULL;
    psb_comm_buf_sz = 0;
    if (cudaMalloc(&psb_comm_buf, sz) != cudaSuccess) {
      cudaGetLastError();
      psb_comm_buf = NULL;
      __atomic_store_n(&psb_comm_buf_busy, 0, __ATOMIC_RELEASE);
      return(2);
    }
    psb_comm_buf_sz = sz;
    {
      /* PSB_CUDA_COMM_BUF_VERBOSE=1: report every (re)allocation */
      static int verbose = -1;
      static int nalloc = 0;
      if (verbose < 0) {
        const char *ev = getenv("PSB_CUDA_COMM_BUF_VERBOSE");
        verbose = (ev != NULL) && (atoi(ev) > 0);
      }
      nalloc++;
      if (verbose)
	fprintf(stderr,
		"PSBLAS CUDA comm buffer: allocation %d, %zu bytes (request %zu)\n",
		nalloc, sz, nbytes);
    }
  }
  *buf = psb_comm_buf;
  return(0);
}

/*
 * Warm-up of the device-to-device paths between the GPUs of the same node,
 * called by psb_cuda_init when the halo exchange runs on device buffers.
 * The first CUDA IPC transfer towards a peer GPU is expensive (tens of ms)
 * and its cost grows with the memory already allocated on the device; at
 * init time the device is almost empty. Every rank exchanges a message with
 * every other rank of its node through the shared communication buffer.
 * PSB_CUDA_IPC_WARMUP=0 disables it. Collective on FCOMM (the communicator
 * of the PSBLAS context, Fortran handle).
 * Returns the time in ms (max over the processes), -1 if not done.
 */
#define PSB_IPC_WARMUP_BYTES (4u << 20)
double psi_c_cuda_ipc_warmup(int fcomm)
{
#if defined(PSB_SERIAL_MPI)
  return((double)-1.0);
#else
  MPI_Comm node, comm = MPI_Comm_f2c((MPI_Fint) fcomm);
  int nrank, nsize, s, ok = 1, allok = 0, doit = 1;
  double t0, t = 0.0, tmax = -1.0;
  void *buf = NULL;
  const char *ev = getenv("PSB_CUDA_IPC_WARMUP");

  if (comm == MPI_COMM_NULL) return(-1.0);
  if ((ev != NULL) && (atoi(ev) == 0)) doit = 0;
  MPI_Allreduce(MPI_IN_PLACE, &doit, 1, MPI_INT, MPI_MIN, comm);
  if (!doit) return(-1.0);
  if (MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node)
      != MPI_SUCCESS) return(-1.0);
  MPI_Comm_set_errhandler(node, MPI_ERRORS_RETURN);
  MPI_Comm_rank(node, &nrank);
  MPI_Comm_size(node, &nsize);
  if (psi_c_cuda_comm_buf_acquire(2 * (size_t) PSB_IPC_WARMUP_BYTES, &buf) != 0) ok = 0;
  MPI_Barrier(comm);
  t0 = MPI_Wtime();
  for (s = 1; (s < nsize) && ok; s++) {
    int to = (nrank + s) % nsize, from = (nrank - s + nsize) % nsize;
    if (MPI_Sendrecv(buf, PSB_IPC_WARMUP_BYTES, MPI_BYTE, to, 4721,
                     (char *) buf + PSB_IPC_WARMUP_BYTES,
		     PSB_IPC_WARMUP_BYTES, MPI_BYTE, from, 4721,
                     node, MPI_STATUS_IGNORE) != MPI_SUCCESS) ok = 0;
  }
  cudaDeviceSynchronize();
  t = (MPI_Wtime() - t0) * 1e3;
  if (buf != NULL) psi_c_cuda_comm_buf_release();
  MPI_Comm_free(&node);
  MPI_Allreduce(&ok, &allok, 1, MPI_INT, MPI_MIN, comm);
  MPI_Allreduce(&t, &tmax, 1, MPI_DOUBLE, MPI_MAX, comm);
  return(allok ? tmax : -1.0);
#endif
}

/* Grow the shared buffer to at least NBYTES (if not held by an exchange) */
int psi_c_cuda_comm_buf_reserve(size_t nbytes)
{
  void *b;
  int r = psi_c_cuda_comm_buf_acquire(nbytes, &b);
  if (r == 0) psi_c_cuda_comm_buf_release();
  return(r);
}

/* Halo warm-up at vector assembly: exchange the halo once with neighbours
 * never contacted before (see psb_geasb), so that the first contact between
 * GPUs of different nodes is paid in the setup and not in the first solve.
 * On by default with the CUDA-aware exchange, PSB_CUDA_HALO_WARMUP=0
 * disables it. Same decision on every process of FCOMM (collective). */
int psi_c_cuda_halo_warmup_mode(int fcomm)
{
#if defined(PSB_SERIAL_MPI)
  return(0);
#else
  MPI_Comm comm = MPI_Comm_f2c((MPI_Fint) fcomm);
  const char *ev = getenv("PSB_CUDA_HALO_WARMUP");
  int on = ((ev != NULL) && (atoi(ev) <= 0)) ? 0 : 1, allon = 0;
  if (comm == MPI_COMM_NULL) return(0);
  if (MPI_Allreduce(&on, &allon, 1, MPI_INT, MPI_MIN, comm) != MPI_SUCCESS) return(0);
  return(allon);
#endif
}

void psi_c_cuda_comm_buf_release(void)
{
  __atomic_store_n(&psb_comm_buf_busy, 0, __ATOMIC_RELEASE);
}

void psi_c_cuda_comm_buf_free(void)
{
  if (psb_comm_buf != NULL) cudaFree(psb_comm_buf);
  psb_comm_buf = NULL;
  psb_comm_buf_sz = 0;
  psb_comm_buf_busy = 0;
}

int readDoubleFirst(int df, void* d_double, double* h_double, int n, int IndexBase)
{ int i;
  double *dv=(double *) d_double;
  dv = &dv[df-IndexBase];    
  //fprintf(stderr,"readDoubleFirst: %d %p %p %p %d \n",df,d_double,dv,h_double,n);
  i = readRemoteBuffer((void *) h_double, (void *) dv, n*sizeof(double));

  return(i);
}

int allocateMultiDouble(void **d_double, int m, int n)
{
  return allocRemoteBuffer((void **)(d_double), m*n*sizeof(double));
}

int writeMultiDouble(void *d_double, double* h_double, int m, int n)
{
  int i,j;
  i = writeRemoteBuffer((void*)h_double, (void*)d_double, m*n*sizeof(double));
  return i;
}

int readMultiDouble(void* d_double, double* h_double, int m, int n)
{ int i;
  i = readRemoteBuffer((void *) h_double, (void *) d_double, m*n*sizeof(double));
  //cudaSync();
  return(i);
}

void freeDouble(void *d_double)
{
  freeRemoteBuffer(d_double);
}



int allocateFloatComplex(void **d_FloatComplex, int n)
{
  return allocRemoteBuffer((void **)(d_FloatComplex), n*sizeof(cuFloatComplex));
}

int writeFloatComplex(void *d_FloatComplex, cuFloatComplex* h_FloatComplex, int n)
{
  int i;

  i = writeRemoteBuffer((void*)h_FloatComplex, (void*)d_FloatComplex, n*sizeof(cuFloatComplex));

  return i;
}

int readFloatComplex(void* d_FloatComplex, cuFloatComplex* h_FloatComplex, int n)
{ int i;
  i = readRemoteBuffer((void *) h_FloatComplex, (void *) d_FloatComplex, n*sizeof(cuFloatComplex));

  return(i);
}

int allocateMultiFloatComplex(void **d_FloatComplex, int m, int n)
{
  return allocRemoteBuffer((void **)(d_FloatComplex), m*n*sizeof(cuFloatComplex));
}

int writeMultiFloatComplex(void *d_FloatComplex, cuFloatComplex* h_FloatComplex, int m, int n)
{
  int i,j;
  i = writeRemoteBuffer((void*)h_FloatComplex, (void*)d_FloatComplex, m*n*sizeof(cuFloatComplex));
  return i;
}

int readMultiFloatComplex(void* d_FloatComplex, cuFloatComplex* h_FloatComplex, int m, int n)
{ int i;
  i = readRemoteBuffer((void *) h_FloatComplex, (void *) d_FloatComplex, m*n*sizeof(cuFloatComplex));
  //cudaSync();
  return(i);
}

int writeFloatComplexFirst(int df, void *d_floatComplex,
			   cuFloatComplex* h_floatComplex, int n, int IndexBase)
{
  int i;
  
  cuFloatComplex *dv=(cuFloatComplex *) d_floatComplex;
  dv = &dv[df-IndexBase];
  i = writeRemoteBuffer((void*)h_floatComplex, (void*)dv, n*sizeof(cuFloatComplex));

  return i;
}

int readFloatComplexFirst(int df, void* d_floatComplex, cuFloatComplex* h_floatComplex,
			  int n, int IndexBase)
{ int i;
  cuFloatComplex *dv=(cuFloatComplex *) d_floatComplex;
  dv = &dv[df-IndexBase];    
  i = readRemoteBuffer((void *) h_floatComplex, (void *) dv, n*sizeof(cuFloatComplex));

  return(i);
}

void freeFloatComplex(void *d_FloatComplex)
{
  freeRemoteBuffer(d_FloatComplex);
}




int allocateDoubleComplex(void **d_DoubleComplex, int n)
{
  return allocRemoteBuffer((void **)(d_DoubleComplex), n*sizeof(cuDoubleComplex));
}

int writeDoubleComplex(void *d_DoubleComplex, cuDoubleComplex* h_DoubleComplex, int n)
{
  int i;

  i = writeRemoteBuffer((void*)h_DoubleComplex, (void*)d_DoubleComplex, n*sizeof(cuDoubleComplex));

  return i;
}

int readDoubleComplex(void* d_DoubleComplex, cuDoubleComplex* h_DoubleComplex, int n)
{ int i;
  i = readRemoteBuffer((void *) h_DoubleComplex, (void *) d_DoubleComplex, n*sizeof(cuDoubleComplex));

  return(i);
}

int writeDoubleComplexFirst(int df, void *d_doubleComplex,
			   cuDoubleComplex* h_doubleComplex, int n, int IndexBase)
{
  int i;
  
  cuDoubleComplex *dv=(cuDoubleComplex *) d_doubleComplex;
  dv = &dv[df-IndexBase];
  i = writeRemoteBuffer((void*)h_doubleComplex, (void*)dv, n*sizeof(cuDoubleComplex));

  return i;
}

int readDoubleComplexFirst(int df, void* d_doubleComplex, cuDoubleComplex* h_doubleComplex,
			  int n, int IndexBase)
{ int i;
  cuDoubleComplex *dv=(cuDoubleComplex *) d_doubleComplex;
  dv = &dv[df-IndexBase];    
  i = readRemoteBuffer((void *) h_doubleComplex, (void *) dv, n*sizeof(cuDoubleComplex));

  return(i);
}

int allocateMultiDoubleComplex(void **d_DoubleComplex, int m, int n)
{
  return allocRemoteBuffer((void **)(d_DoubleComplex), m*n*sizeof(cuDoubleComplex));
}

int writeMultiDoubleComplex(void *d_DoubleComplex, cuDoubleComplex* h_DoubleComplex, int m, int n)
{
  int i,j;
  i = writeRemoteBuffer((void*)h_DoubleComplex, (void*)d_DoubleComplex, m*n*sizeof(cuDoubleComplex));
  return i;
}

int readMultiDoubleComplex(void* d_DoubleComplex, cuDoubleComplex* h_DoubleComplex, int m, int n)
{ int i;
  i = readRemoteBuffer((void *) h_DoubleComplex, (void *) d_DoubleComplex, m*n*sizeof(cuDoubleComplex));
  //cudaSync();
  return(i);
}

void freeDoubleComplex(void *d_DoubleComplex)
{
  freeRemoteBuffer(d_DoubleComplex);
}



double etime() 
{
  struct timeval tt;
  struct timezone tz;
  double temp;
  if (gettimeofday(&tt,&tz) != 0) {
    fprintf(stderr,"Fatal error for gettimeofday ??? \n");
    exit(-1);
  }
  temp = ((double)tt.tv_sec) + ((double)tt.tv_usec)*1.0e-6;
  return(temp);
}



/*
 * Self test of CUDA-aware MPI, run by psb_cuda_init before enabling the halo
 * exchange on device buffers. Every rank sends a device buffer to the next
 * rank of a ring and receives one from the previous (a short message and a
 * large one, i.e. both eager and rendezvous protocols; with several ranks per
 * node both intra-node and inter-node pairs are exercised), then checks the
 * data. MPI errors are returned (MPI_ERRORS_RETURN on a private duplicate
 * communicator) instead of aborting. Returns 1 only if it worked on every rank.
 * Collective: every rank must call it; WANT=0 on any rank means no test and
 * no device-buffer exchange anywhere (consistent decision across ranks).
 */
#define PSB_AWARE_TEST_N 16384

/* Set when device buffers have been handed to MPI (self test attempted) */
static int psb_mpi_saw_device = 0;

/*
 * Device reset at psb_cuda_exit. When MPI has handled device buffers, the
 * CUDA-aware transports (UCX cuda_copy/cuda_ipc) own streams and events in
 * the primary context of the device and destroy them in MPI_Finalize:
 * resetting the device before that makes every one of those calls fail
 * ("context is destroyed" warnings). All PSBLAS resources are released by
 * psb_cuda_exit before this call; only the destruction of the context is
 * moved after MPI_Finalize (atexit) when MPI is still active. Otherwise
 * (host-buffer exchange, or MPI already finalized) the reset is immediate,
 * as before.
 */
static int psb_reset_verbose(void)
{
  const char *ev = getenv("PSB_CUDA_COMM_BUF_VERBOSE");
  return (ev != NULL && atoi(ev) > 0);
}

static void psb_cuda_deferred_reset(void)
{
  cudaError_t err = cudaDeviceReset();
  /* At process exit the runtime may already be unloading: nothing to do */
  if (psb_reset_verbose())
    fprintf(stderr, "PSBLAS CUDA: device reset after MPI_Finalize: %s\n",
            cudaGetErrorString(err));
}

void psi_c_cuda_reset(void)
{
  static int registered = 0;
  int init = 0, fin = 0;

#if !defined(PSB_SERIAL_MPI)
  if (psb_mpi_saw_device) {
    MPI_Initialized(&init);
    if (init) MPI_Finalized(&fin);
    if (init && !fin) {
      cudaDeviceSynchronize();
      if (!registered) registered = (atexit(psb_cuda_deferred_reset) == 0);
      if (registered) {
        if (psb_reset_verbose())
          fprintf(stderr, "PSBLAS CUDA: device reset deferred after MPI_Finalize\n");
        return;
      }
    }
  }
#endif
  cudaReset();
}

int psi_c_cuda_aware_selftest(int want, int fcomm)
{
#if defined(PSB_SERIAL_MPI)
  return(0);
#else
  MPI_Comm comm, ucomm = MPI_Comm_f2c((MPI_Fint) fcomm);
  int rank, np, left, right, ok = 1, allok = 0, allwant = 0, k, i;
  int sizes[2] = {1, PSB_AWARE_TEST_N};
  double *d = NULL, *h = NULL;

  if (ucomm == MPI_COMM_NULL) return 0;
  if (MPI_Comm_dup(ucomm, &comm) != MPI_SUCCESS) return 0;
  MPI_Comm_set_errhandler(comm, MPI_ERRORS_RETURN);
  if (MPI_Allreduce(&want, &allwant, 1, MPI_INT, MPI_MIN, comm) != MPI_SUCCESS) allwant = 0;
  if (!allwant) { MPI_Comm_free(&comm); return 0; }
  /* From here on MPI (UCX) handles device memory: see psi_c_cuda_reset */
  psb_mpi_saw_device = 1;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &np);
  right = (rank + 1) % np;
  left  = (rank - 1 + np) % np;

  h = (double *) malloc(2 * PSB_AWARE_TEST_N * sizeof(double));
  if (h == NULL) ok = 0;
  if (ok && cudaMalloc((void **) &d, 2 * PSB_AWARE_TEST_N * sizeof(double)) != cudaSuccess) {
    d = NULL; ok = 0;
  }
  for (k = 0; k < 2 && ok; k++) {
    int n = sizes[k];
    for (i = 0; i < n; i++) { h[i] = rank + 1 + k; h[n + i] = -1.0; }
    if (cudaMemcpy(d, h, 2 * n * sizeof(double), cudaMemcpyHostToDevice) != cudaSuccess) { ok = 0; break; }
    if (MPI_Sendrecv(d, n, MPI_DOUBLE, right, 4711 + k, d + n, n, MPI_DOUBLE, left, 4711 + k,
                     comm, MPI_STATUS_IGNORE) != MPI_SUCCESS) { ok = 0; break; }
    if (cudaMemcpy(h, d, 2 * n * sizeof(double), cudaMemcpyDeviceToHost) != cudaSuccess) { ok = 0; break; }
    for (i = 0; i < n; i++)
      if (h[n + i] != (double) (left + 1 + k)) { ok = 0; break; }
  }
  if (d != NULL) cudaFree(d);
  if (h != NULL) free(h);
  if (MPI_Allreduce(&ok, &allok, 1, MPI_INT, MPI_MIN, comm) != MPI_SUCCESS) allok = 0;
  MPI_Comm_free(&comm);
  return allok;
#endif
}
