/*
 * spGPU - Sparse matrices on GPU library.
 * 
 * Copyright (C) 2010 - 2012 
 *     Davide Barbieri - University of Rome Tor Vergata
 *
 */

#include "stdio.h"
#include "cudalang.h"
#include "cudadebug.h"
#include "cuComplex.h"


#include "core.h"

extern "C"
{
#include "vector.h"
}


//#define USE_CUBLAS

#define BLOCK_SIZE 512

//#define ASSUME_LOCK_SYNC_PARALLELISM

static __device__ cuDoubleComplex ddotReductionResult[128];

__global__ void spgpuZdot_kern(int n, cuDoubleComplex* x, cuDoubleComplex* y)
{
	__shared__ cuDoubleComplex sSum[BLOCK_SIZE];

	cuDoubleComplex res = make_cuDoubleComplex(0.0, 0.0);

	cuDoubleComplex* lastX = x + n;

	x += threadIdx.x + blockIdx.x*BLOCK_SIZE;
	y += threadIdx.x + blockIdx.x*BLOCK_SIZE;

	int blockOffset = gridDim.x*BLOCK_SIZE;

	while (x < lastX)
    {
		res = cuCfma(cuConj(x[0]), y[0], res);
		
		x += blockOffset;
		y += blockOffset;

	}

	if (threadIdx.x >= 32)
		sSum[threadIdx.x] = res;

	__syncthreads();


	// Start reduction!

	if (threadIdx.x < 32) 
	{
		for (int i=1; i<BLOCK_SIZE/32; ++i)
		{
			res = cuCadd(res, sSum[i*32 + threadIdx.x]);
		}

	//useless (because inter-warp)
#ifndef	ASSUME_LOCK_SYNC_PARALLELISM
	}
	__syncthreads(); 

	if (threadIdx.x < 32) 
	{
#endif	

		cuDoubleComplex* vsSum = sSum;
		vsSum[threadIdx.x] = res;

		if (threadIdx.x < 16) vsSum[threadIdx.x] = cuCadd(vsSum[threadIdx.x], vsSum[threadIdx.x + 16]);
		__syncthreads();
		if (threadIdx.x < 8) vsSum[threadIdx.x] = cuCadd(vsSum[threadIdx.x], vsSum[threadIdx.x + 8]);
		__syncthreads();
		if (threadIdx.x < 4) vsSum[threadIdx.x] = cuCadd(vsSum[threadIdx.x], vsSum[threadIdx.x + 4]);
		__syncthreads();
		if (threadIdx.x < 2) vsSum[threadIdx.x] = cuCadd(vsSum[threadIdx.x], vsSum[threadIdx.x + 2]);
		__syncthreads();
		if (threadIdx.x == 0)
		ddotReductionResult[blockIdx.x] = cuCadd(vsSum[0], vsSum[1]);

	}
}

cuDoubleComplex spgpuZdot(spgpuHandle_t handle, int n, __device cuDoubleComplex* a, __device cuDoubleComplex* b)
{
#ifdef USE_CUBLAS
	cuDoubleComplex res;
	cublasDdot(n,x,1,y,1,&res);
	cudaDeviceSynchronize();
	
	return res;
#else
	cuDoubleComplex res = make_cuDoubleComplex(0.0, 0.0);

#if 0 	
	int device;
	cudaGetDevice(&device);
	struct cudaDeviceProp prop;
	cudaGetDeviceProperties(&prop,device);	

	int blocks = min(128, min(prop.multiProcessorCount, (n+BLOCK_SIZE-1)/BLOCK_SIZE));
#else
	int blocks = min(128, min(handle->multiProcessorCount, (n+BLOCK_SIZE-1)/BLOCK_SIZE));
#endif
	
	cuDoubleComplex tRes[128];

	spgpuZdot_kern<<<blocks, BLOCK_SIZE, 0, handle->currentStream>>>(n, a, b);
	cudaMemcpyFromSymbol(tRes, ddotReductionResult,blocks*sizeof(cuDoubleComplex));

	for (int i=0; i<blocks; ++i)
	{
		res = cuCadd(res, tRes[i]);
	}

	cudaCheckError("CUDA error on ddot");
	
	return res;
#endif
}

void spgpuZmdot(spgpuHandle_t handle, cuDoubleComplex* y, int n, __device cuDoubleComplex* a, __device cuDoubleComplex* b, int count, int pitch)
{
	for (int i=0; i<count; ++i)
	{
		y[i] = spgpuZdot(handle, n, a, b);
		a += pitch;
		b += pitch;
	}
}

static __device__ __forceinline__ cuDoubleComplex zdot3_fma(cuDoubleComplex a, cuDoubleComplex b, cuDoubleComplex c)
{ return cuCfma(cuConj(a), b, c); }


/*
 * Fused local dot products sharing the first operand, as spgpuDdot3:
 *   res[k] = sum_i conj y_k[i] * x[i], k = 1, 2, 3 (y3 may be NULL).
 * One kernel launch and one device->host transfer instead of two or three.
 */
#define DOT3_BLOCK_SIZE 256
#define DOT3_MAX_BLOCKS 128

static __device__ cuDoubleComplex Zdot3ReductionResult[3*DOT3_MAX_BLOCKS];

__global__ void spgpuZdot3_kern(int n, const cuDoubleComplex* __restrict__ x,
				const cuDoubleComplex* __restrict__ y1,
				const cuDoubleComplex* __restrict__ y2,
				const cuDoubleComplex* __restrict__ y3)
{
	__shared__ cuDoubleComplex s1[DOT3_BLOCK_SIZE];
	__shared__ cuDoubleComplex s2[DOT3_BLOCK_SIZE];
	__shared__ cuDoubleComplex s3[DOT3_BLOCK_SIZE];

	cuDoubleComplex a1 = make_cuDoubleComplex(0.0, 0.0), a2 = make_cuDoubleComplex(0.0, 0.0), a3 = make_cuDoubleComplex(0.0, 0.0);
	int tid = threadIdx.x;
	int stride = gridDim.x*DOT3_BLOCK_SIZE;

	if (y3 != NULL) {
		for (int i = tid + blockIdx.x*DOT3_BLOCK_SIZE; i < n; i += stride) {
			cuDoubleComplex xi = x[i];
			a1 = zdot3_fma(y1[i], xi, a1);
			a2 = zdot3_fma(y2[i], xi, a2);
			a3 = zdot3_fma(y3[i], xi, a3);
		}
	} else {
		for (int i = tid + blockIdx.x*DOT3_BLOCK_SIZE; i < n; i += stride) {
			cuDoubleComplex xi = x[i];
			a1 = zdot3_fma(y1[i], xi, a1);
			a2 = zdot3_fma(y2[i], xi, a2);
		}
	}
	s1[tid] = a1;
	s2[tid] = a2;
	s3[tid] = a3;
	__syncthreads();

	for (int s = DOT3_BLOCK_SIZE/2; s > 0; s >>= 1) {
		if (tid < s) {
			s1[tid] = cuCadd(s1[tid], s1[tid + s]);
			s2[tid] = cuCadd(s2[tid], s2[tid + s]);
			s3[tid] = cuCadd(s3[tid], s3[tid + s]);
		}
		__syncthreads();
	}

	if (tid == 0) {
		Zdot3ReductionResult[3*blockIdx.x]   = s1[0];
		Zdot3ReductionResult[3*blockIdx.x+1] = s2[0];
		Zdot3ReductionResult[3*blockIdx.x+2] = s3[0];
	}
}

void spgpuZdot3(spgpuHandle_t handle, cuDoubleComplex* res, int n,
		__device cuDoubleComplex* x, __device cuDoubleComplex* y1,
		__device cuDoubleComplex* y2, __device cuDoubleComplex* y3)
{
	res[0] = make_cuDoubleComplex(0.0, 0.0);
	res[1] = make_cuDoubleComplex(0.0, 0.0);
	res[2] = make_cuDoubleComplex(0.0, 0.0);
	if (n <= 0) return;

	int blocks = min(DOT3_MAX_BLOCKS,
			 min(2*handle->multiProcessorCount,
			     (n+DOT3_BLOCK_SIZE-1)/DOT3_BLOCK_SIZE));
	cuDoubleComplex tRes[3*DOT3_MAX_BLOCKS];

	spgpuZdot3_kern<<<blocks, DOT3_BLOCK_SIZE, 0, handle->currentStream>>>(n, x, y1, y2, y3);
	cudaMemcpyFromSymbol(tRes, Zdot3ReductionResult, 3*blocks*sizeof(cuDoubleComplex));

	for (int i = 0; i < blocks; ++i) {
		res[0] = cuCadd(res[0], tRes[3*i]);
		res[1] = cuCadd(res[1], tRes[3*i+1]);
		res[2] = cuCadd(res[2], tRes[3*i+2]);
	}

	cudaCheckError("CUDA error on zdot3");
}
