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

#define BLOCK_SIZE 320
//#define BLOCK_SIZE 512

//#define ASSUME_LOCK_SYNC_PARALLELISM


static __device__ cuFloatComplex sdotReductionResult[128];

__global__ void spgpuCdot_kern(int n, cuFloatComplex* x, cuFloatComplex* y)
{
	__shared__ cuFloatComplex sSum[BLOCK_SIZE];

	cuFloatComplex res = make_cuFloatComplex(0.0f, 0.0f);

	cuFloatComplex* lastX = x + n;

	x += threadIdx.x + blockIdx.x*BLOCK_SIZE;
	y += threadIdx.x + blockIdx.x*BLOCK_SIZE;

	int blockOffset = gridDim.x*BLOCK_SIZE;

	int numSteps = (lastX - x + blockOffset - 1)/blockOffset;

	// prefetching
	for (int j = 0; j < numSteps / 2; j++)
    {
		cuFloatComplex x1 = x[0]; x += blockOffset;
		cuFloatComplex y1 = y[0]; y += blockOffset;
		cuFloatComplex x2 = x[0]; x += blockOffset;
		cuFloatComplex y2 = y[0]; y += blockOffset;

		res = cuCfmaf(cuConjf(x1), y1, res);
		res = cuCfmaf(cuConjf(x2), y2, res);

	}

	if (numSteps % 2)
	{
		res = cuCfmaf(cuConjf(*x), *y, res);
	}

	if (threadIdx.x >= 32)
		sSum[threadIdx.x] = res;

	__syncthreads();


	// Start reduction!

	if (threadIdx.x < 32) 
	{
		for (int i=1; i<BLOCK_SIZE/32; ++i)
		{
			res = cuCaddf(res, sSum[i*32 + threadIdx.x]);
		}

	//useless (because inter-warp)
#ifndef	ASSUME_LOCK_SYNC_PARALLELISM
	}
	__syncthreads(); 

	if (threadIdx.x < 32) 
	{
#endif	

		cuFloatComplex* vsSum = sSum;
		vsSum[threadIdx.x] = res;

		if (threadIdx.x < 16) vsSum[threadIdx.x] = cuCaddf(vsSum[threadIdx.x], vsSum[threadIdx.x + 16]);
		__syncthreads();
		if (threadIdx.x < 8) vsSum[threadIdx.x] = cuCaddf(vsSum[threadIdx.x], vsSum[threadIdx.x + 8]);
		__syncthreads();
		if (threadIdx.x < 4) vsSum[threadIdx.x] = cuCaddf(vsSum[threadIdx.x], vsSum[threadIdx.x + 4]);
		__syncthreads();
		if (threadIdx.x < 2) vsSum[threadIdx.x] = cuCaddf(vsSum[threadIdx.x], vsSum[threadIdx.x + 2]);
		__syncthreads();
		if (threadIdx.x == 0)
			sdotReductionResult[blockIdx.x] = cuCaddf(vsSum[0], vsSum[1]);
	}
}

cuFloatComplex spgpuCdot(spgpuHandle_t handle, int n, __device cuFloatComplex* a, __device cuFloatComplex* b)
{

#ifdef USE_CUBLAS
	cuFloatComplex res;
	cublasSdot(n,x,1,y,1,&res);
	cudaDeviceSynchronize();
	
	return res;
#else
	cuFloatComplex res = make_cuFloatComplex(0.0f, 0.0f);

#if 0 	
	int device;
	cudaGetDevice(&device);
	struct cudaDeviceProp prop;
	cudaGetDeviceProperties(&prop,device);	

	int blocks = min(128, min(prop.multiProcessorCount, (n+BLOCK_SIZE-1)/BLOCK_SIZE));
#else
	int blocks = min(128, min(handle->multiProcessorCount, (n+BLOCK_SIZE-1)/BLOCK_SIZE));
#endif

	
	cuFloatComplex tRes[128];

	spgpuCdot_kern<<<blocks, (BLOCK_SIZE), 0, handle->currentStream>>>(n, a, b);
	cudaMemcpyFromSymbol(tRes, sdotReductionResult, blocks*sizeof(cuFloatComplex));

	for (int i=0; i<blocks; ++i)
	{
		res = cuCaddf(res, tRes[i]);
	}

	cudaCheckError("CUDA error on sdot (blocks: %i, regs per block: %i)\n", blocks, prop.regsPerBlock);
	
	return res;
#endif
}

void spgpuCmdot(spgpuHandle_t handle, cuFloatComplex* y, int n, __device cuFloatComplex* a, __device cuFloatComplex* b, int count, int pitch)
{
	for (int i=0; i<count; ++i)
	{
		y[i] = spgpuCdot(handle, n, a, b);
		a += pitch;
		b += pitch;
	}
}

static __device__ __forceinline__ cuFloatComplex cdot3_fma(cuFloatComplex a, cuFloatComplex b, cuFloatComplex c)
{ return cuCfmaf(cuConjf(a), b, c); }


/*
 * Fused local dot products sharing the first operand, as spgpuDdot3:
 *   res[k] = sum_i conj y_k[i] * x[i], k = 1, 2, 3 (y3 may be NULL).
 * One kernel launch and one device->host transfer instead of two or three.
 */
#define DOT3_BLOCK_SIZE 256
#define DOT3_MAX_BLOCKS 128

static __device__ cuFloatComplex Cdot3ReductionResult[3*DOT3_MAX_BLOCKS];

__global__ void spgpuCdot3_kern(int n, const cuFloatComplex* __restrict__ x,
				const cuFloatComplex* __restrict__ y1,
				const cuFloatComplex* __restrict__ y2,
				const cuFloatComplex* __restrict__ y3)
{
	__shared__ cuFloatComplex s1[DOT3_BLOCK_SIZE];
	__shared__ cuFloatComplex s2[DOT3_BLOCK_SIZE];
	__shared__ cuFloatComplex s3[DOT3_BLOCK_SIZE];

	cuFloatComplex a1 = make_cuFloatComplex(0.0f, 0.0f), a2 = make_cuFloatComplex(0.0f, 0.0f), a3 = make_cuFloatComplex(0.0f, 0.0f);
	int tid = threadIdx.x;
	int stride = gridDim.x*DOT3_BLOCK_SIZE;

	if (y3 != NULL) {
		for (int i = tid + blockIdx.x*DOT3_BLOCK_SIZE; i < n; i += stride) {
			cuFloatComplex xi = x[i];
			a1 = cdot3_fma(y1[i], xi, a1);
			a2 = cdot3_fma(y2[i], xi, a2);
			a3 = cdot3_fma(y3[i], xi, a3);
		}
	} else {
		for (int i = tid + blockIdx.x*DOT3_BLOCK_SIZE; i < n; i += stride) {
			cuFloatComplex xi = x[i];
			a1 = cdot3_fma(y1[i], xi, a1);
			a2 = cdot3_fma(y2[i], xi, a2);
		}
	}
	s1[tid] = a1;
	s2[tid] = a2;
	s3[tid] = a3;
	__syncthreads();

	for (int s = DOT3_BLOCK_SIZE/2; s > 0; s >>= 1) {
		if (tid < s) {
			s1[tid] = cuCaddf(s1[tid], s1[tid + s]);
			s2[tid] = cuCaddf(s2[tid], s2[tid + s]);
			s3[tid] = cuCaddf(s3[tid], s3[tid + s]);
		}
		__syncthreads();
	}

	if (tid == 0) {
		Cdot3ReductionResult[3*blockIdx.x]   = s1[0];
		Cdot3ReductionResult[3*blockIdx.x+1] = s2[0];
		Cdot3ReductionResult[3*blockIdx.x+2] = s3[0];
	}
}

void spgpuCdot3(spgpuHandle_t handle, cuFloatComplex* res, int n,
		__device cuFloatComplex* x, __device cuFloatComplex* y1,
		__device cuFloatComplex* y2, __device cuFloatComplex* y3)
{
	res[0] = make_cuFloatComplex(0.0f, 0.0f);
	res[1] = make_cuFloatComplex(0.0f, 0.0f);
	res[2] = make_cuFloatComplex(0.0f, 0.0f);
	if (n <= 0) return;

	int blocks = min(DOT3_MAX_BLOCKS,
			 min(2*handle->multiProcessorCount,
			     (n+DOT3_BLOCK_SIZE-1)/DOT3_BLOCK_SIZE));
	cuFloatComplex tRes[3*DOT3_MAX_BLOCKS];

	spgpuCdot3_kern<<<blocks, DOT3_BLOCK_SIZE, 0, handle->currentStream>>>(n, x, y1, y2, y3);
	cudaMemcpyFromSymbol(tRes, Cdot3ReductionResult, 3*blocks*sizeof(cuFloatComplex));

	for (int i = 0; i < blocks; ++i) {
		res[0] = cuCaddf(res[0], tRes[3*i]);
		res[1] = cuCaddf(res[1], tRes[3*i+1]);
		res[2] = cuCaddf(res[2], tRes[3*i+2]);
	}

	cudaCheckError("CUDA error on cdot3");
}
