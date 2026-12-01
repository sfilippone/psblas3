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
#include "core.h"

extern "C"
{
#include "vector.h"
}

//#define USE_CUBLAS

#ifdef USE_CUBLAS
#include "cublas.h"
#endif

#define BLOCK_SIZE 320
//#define BLOCK_SIZE 512

//#define ASSUME_LOCK_SYNC_PARALLELISM

#ifndef USE_CUBLAS
static __device__ float sdotReductionResult[128];
#endif

__global__ void spgpuSdot_kern(int n, float* x, float* y)
{
	__shared__ float sSum[BLOCK_SIZE];

	float res = 0;

	float* lastX = x + n;

	x += threadIdx.x + blockIdx.x*BLOCK_SIZE;
	y += threadIdx.x + blockIdx.x*BLOCK_SIZE;

	int blockOffset = gridDim.x*BLOCK_SIZE;

	int numSteps = (lastX - x + blockOffset - 1)/blockOffset;

	// prefetching
	for (int j = 0; j < numSteps / 2; j++)
    {
		float x1 = x[0]; x += blockOffset;
		float y1 = y[0]; y += blockOffset;
		float x2 = x[0]; x += blockOffset;
		float y2 = y[0]; y += blockOffset;

		res = PREC_FADD(res, PREC_FMUL(x1,y1));
		res = PREC_FADD(res, PREC_FMUL(x2,y2));

	}

	if (numSteps % 2)
	{
		res = PREC_FADD(res, PREC_FMUL(*x,*y));
	}

	if (threadIdx.x >= 32)
		sSum[threadIdx.x] = res;

	__syncthreads();


	// Start reduction!

	if (threadIdx.x < 32) 
	{
		for (int i=1; i<BLOCK_SIZE/32; ++i)
		{
			res += sSum[i*32 + threadIdx.x];
		}

	//useless (because inter-warp)
#ifndef	ASSUME_LOCK_SYNC_PARALLELISM
	}
	__syncthreads(); 

	if (threadIdx.x < 32) 
	{
#endif	

#ifdef ASSUME_LOCK_SYNC_PARALLELISM
		volatile float* vsSum = sSum;
		vsSum[threadIdx.x] = res;

		if (threadIdx.x < 16) vsSum[threadIdx.x] += vsSum[threadIdx.x + 16];
		if (threadIdx.x < 8) vsSum[threadIdx.x] += vsSum[threadIdx.x + 8];
		if (threadIdx.x < 4) vsSum[threadIdx.x] += vsSum[threadIdx.x + 4];
		if (threadIdx.x < 2) vsSum[threadIdx.x] += vsSum[threadIdx.x + 2];
		if (threadIdx.x == 0)
			sdotReductionResult[blockIdx.x] = vsSum[0] + vsSum[1];

#else
		float* vsSum = sSum;
		vsSum[threadIdx.x] = res;

		if (threadIdx.x < 16) vsSum[threadIdx.x] += vsSum[threadIdx.x + 16];
		__syncthreads();
		if (threadIdx.x < 8) vsSum[threadIdx.x] += vsSum[threadIdx.x + 8];
		__syncthreads();
		if (threadIdx.x < 4) vsSum[threadIdx.x] += vsSum[threadIdx.x + 4];
		__syncthreads();
		if (threadIdx.x < 2) vsSum[threadIdx.x] += vsSum[threadIdx.x + 2];
		__syncthreads();
		if (threadIdx.x == 0)
		sdotReductionResult[blockIdx.x] = vsSum[0] + vsSum[1];
#endif
	}
}

float spgpuSdot(spgpuHandle_t handle, int n, __device float* a, __device float* b)
{

#ifdef USE_CUBLAS
	float res;
	cublasSdot(n,a,1,b,1,&res);
	cudaDeviceSynchronize();
	
	return res;
#else
	float res = 0;

#if 0 	
	int device;
	cudaGetDevice(&device);
	struct cudaDeviceProp prop;
	cudaGetDeviceProperties(&prop,device);	

	int blocks = min(128, min(prop.multiProcessorCount, (n+BLOCK_SIZE-1)/BLOCK_SIZE));
#else
	int blocks = min(128, min(handle->multiProcessorCount, (n+BLOCK_SIZE-1)/BLOCK_SIZE));
#endif
	
	float tRes[128];
	spgpuSdot_kern<<<blocks, (BLOCK_SIZE), 0, handle->currentStream>>>(n, a, b);
	cudaMemcpyFromSymbol(tRes, sdotReductionResult, blocks*sizeof(float));

	for (int i=0; i<blocks; ++i)
	{
		res += tRes[i];
	}

	cudaCheckError("CUDA error on sdot (blocks: %i, regs per block: %i)\n", blocks, prop.regsPerBlock);
	
	return res;
#endif
}

void spgpuSmdot(spgpuHandle_t handle, float* y, int n, __device float* a, __device float* b, int count, int pitch)
{
	for (int i=0; i<count; ++i)
	{
		y[i] = spgpuSdot(handle, n, a, b);
		a += pitch;
		b += pitch;
	}
}

static __device__ __forceinline__ float sdot3_fma(float a, float b, float c)
{ return PREC_FADD(c, PREC_FMUL(a, b)); }


/*
 * Fused local dot products sharing the first operand, as spgpuDdot3:
 *   res[k] = sum_i y_k[i] * x[i], k = 1, 2, 3 (y3 may be NULL).
 * One kernel launch and one device->host transfer instead of two or three.
 */
#define DOT3_BLOCK_SIZE 256
#define DOT3_MAX_BLOCKS 128

static __device__ float Sdot3ReductionResult[3*DOT3_MAX_BLOCKS];

__global__ void spgpuSdot3_kern(int n, const float* __restrict__ x,
				const float* __restrict__ y1,
				const float* __restrict__ y2,
				const float* __restrict__ y3)
{
	__shared__ float s1[DOT3_BLOCK_SIZE];
	__shared__ float s2[DOT3_BLOCK_SIZE];
	__shared__ float s3[DOT3_BLOCK_SIZE];

	float a1 = 0.0f, a2 = 0.0f, a3 = 0.0f;
	int tid = threadIdx.x;
	int stride = gridDim.x*DOT3_BLOCK_SIZE;

	if (y3 != NULL) {
		for (int i = tid + blockIdx.x*DOT3_BLOCK_SIZE; i < n; i += stride) {
			float xi = x[i];
			a1 = sdot3_fma(y1[i], xi, a1);
			a2 = sdot3_fma(y2[i], xi, a2);
			a3 = sdot3_fma(y3[i], xi, a3);
		}
	} else {
		for (int i = tid + blockIdx.x*DOT3_BLOCK_SIZE; i < n; i += stride) {
			float xi = x[i];
			a1 = sdot3_fma(y1[i], xi, a1);
			a2 = sdot3_fma(y2[i], xi, a2);
		}
	}
	s1[tid] = a1;
	s2[tid] = a2;
	s3[tid] = a3;
	__syncthreads();

	for (int s = DOT3_BLOCK_SIZE/2; s > 0; s >>= 1) {
		if (tid < s) {
			s1[tid] = PREC_FADD(s1[tid], s1[tid + s]);
			s2[tid] = PREC_FADD(s2[tid], s2[tid + s]);
			s3[tid] = PREC_FADD(s3[tid], s3[tid + s]);
		}
		__syncthreads();
	}

	if (tid == 0) {
		Sdot3ReductionResult[3*blockIdx.x]   = s1[0];
		Sdot3ReductionResult[3*blockIdx.x+1] = s2[0];
		Sdot3ReductionResult[3*blockIdx.x+2] = s3[0];
	}
}

void spgpuSdot3(spgpuHandle_t handle, float* res, int n,
		__device float* x, __device float* y1,
		__device float* y2, __device float* y3)
{
	res[0] = 0.0f;
	res[1] = 0.0f;
	res[2] = 0.0f;
	if (n <= 0) return;

	int blocks = min(DOT3_MAX_BLOCKS,
			 min(2*handle->multiProcessorCount,
			     (n+DOT3_BLOCK_SIZE-1)/DOT3_BLOCK_SIZE));
	float tRes[3*DOT3_MAX_BLOCKS];

	spgpuSdot3_kern<<<blocks, DOT3_BLOCK_SIZE, 0, handle->currentStream>>>(n, x, y1, y2, y3);
	cudaMemcpyFromSymbol(tRes, Sdot3ReductionResult, 3*blocks*sizeof(float));

	for (int i = 0; i < blocks; ++i) {
		res[0] += tRes[3*i];
		res[1] += tRes[3*i+1];
		res[2] += tRes[3*i+2];
	}

	cudaCheckError("CUDA error on sdot3");
}
