#define PRE_CONCAT(A, B) A ## B
#define CONCAT(A, B) PRE_CONCAT(A, B)

#include "cudadebug.h"
#include "cudalang.h"
#include <cuda_runtime.h>
#include "core.h"
#include "cublas_v2.h"
#include "mathbase.cuh"
extern "C"
{
	#include "vector.h"
}

#undef GEN_SPGPU_FUNC_NAME
#define GEN_SPGPU_FUNC_NAME(x) CONCAT(CONCAT(spgpu,x), mlt)

#undef GEN_SPGPU_KERN_NAME
#define GEN_SPGPU_KERN_NAME(x, type) CONCAT(CONCAT(CONCAT(CONCAT(spgpu, x), mlt), type), _krn)

#define BLOCK_SIZE 512
#define USE_CUBLAS 1

template<typename T>
static __device__ __forceinline__ T mlt_input(T v, bool) { return v; }
static __device__ __forceinline__ cuFloatComplex mlt_input(cuFloatComplex v, bool conjugate)
{
	return conjugate ? cuConjf(v) : v;
}
static __device__ __forceinline__ cuDoubleComplex mlt_input(cuDoubleComplex v, bool conjugate)
{
	return conjugate ? cuConj(v) : v;
}

// A preconditioner may overwrite uninitialized scratch space when beta is zero.
static __device__ __forceinline__ void mlt_store(VALUE_TYPE &z, VALUE_TYPE product, VALUE_TYPE beta)
{
	z = CONCAT(VALUE_TYPE, _isZero)(beta) ? product :
	    CONCAT(VALUE_TYPE, _add)(product, CONCAT(VALUE_TYPE, _mul)(beta, z));
}

__global__ void GEN_SPGPU_KERN_NAME(TYPE_SYMBOL, pwise)(int n, VALUE_TYPE* z, VALUE_TYPE alpha, VALUE_TYPE* x, VALUE_TYPE* y, VALUE_TYPE beta, int count, int pitchX, int pitchY, int pitchZ, bool conjgX, bool conjgY)
{
	const size_t gridSize = blockDim.x * gridDim.x;
	size_t id = threadIdx.x + BLOCK_SIZE * blockIdx.x;

	for(; id < n; id += gridSize)
	{
		size_t baseX = 0, baseY = 0, baseZ = 0;
		for(int idx = 0; idx < count; ++idx)
		{
			VALUE_TYPE xy = CONCAT(VALUE_TYPE, _mul)(mlt_input(x[baseX + id], conjgX), mlt_input(y[baseY + id], conjgY));
			mlt_store(z[baseZ + id], CONCAT(VALUE_TYPE, _mul)(alpha, xy), beta);
			baseX += pitchX;
			baseY += pitchY;
			baseZ += pitchZ;
		}
	}
}

__global__ void GEN_SPGPU_KERN_NAME(TYPE_SYMBOL, dscal)(int n, VALUE_TYPE* z, VALUE_TYPE alpha, VALUE_TYPE* x, VALUE_TYPE* y, VALUE_TYPE beta, int count, int pitchY, int pitchZ, bool conjgX, bool conjgY)
{
	const size_t gridSize = blockDim.x * gridDim.x;
	size_t id = threadIdx.x + BLOCK_SIZE * blockIdx.x;

	for(; id < n; id += gridSize)
	{
		VALUE_TYPE ax = CONCAT(VALUE_TYPE, _mul)(alpha, mlt_input(x[id], conjgX));
		size_t baseY = 0, baseZ = 0;
		for(int idx = 0; idx < count; ++idx)
		{
			VALUE_TYPE axy = CONCAT(VALUE_TYPE, _mul)(ax, mlt_input(y[baseY + id], conjgY));
			mlt_store(z[baseZ + id], axy, beta);
			baseY += pitchY;
			baseZ += pitchZ;
		}
	}
}

__global__ void GEN_SPGPU_KERN_NAME(TYPE_SYMBOL, bcast)(int n, VALUE_TYPE* z, VALUE_TYPE alpha, VALUE_TYPE* x, VALUE_TYPE* y, VALUE_TYPE beta, int count, int pitchZ, bool conjgX, bool conjgY)
{
	const size_t gridSize = blockDim.x * gridDim.x;
	size_t id = threadIdx.x + BLOCK_SIZE * blockIdx.x;

	for(; id < n; id += gridSize)
	{
		VALUE_TYPE xy = CONCAT(VALUE_TYPE, _mul)(mlt_input(x[id], conjgX), mlt_input(y[id], conjgY));
		VALUE_TYPE axy = CONCAT(VALUE_TYPE, _mul)(alpha, xy);
		size_t baseZ = 0;
		for(int idx = 0; idx < count; ++idx)
		{
			mlt_store(z[baseZ + id], axy, beta);
			baseZ += pitchZ;
		}
	}
}

void GEN_SPGPU_FUNC_NAME(TYPE_SYMBOL)(spgpuHandle_t handle,  __device VALUE_TYPE* z, int countZ, int pitchZ, int n, VALUE_TYPE alpha, __device VALUE_TYPE* x, int countX, int pitchX, 
										__device VALUE_TYPE* y, int countY, int pitchY, VALUE_TYPE beta, bool conjgX, bool conjgY)
{
	dim3 block(BLOCK_SIZE);
	int num_mp         = getGPUMultiProcessors();
	int max_threads_mp = getGPUMaxThreadsPerMP();
	int num_blocks_mp  = max_threads_mp/BLOCK_SIZE;
	int num_blocks     = num_blocks_mp * num_mp;
	dim3 grid(num_blocks);

	//TODO: if alpha = 0 call dscal

	if((countZ == countY) && (countY == countX))
		GEN_SPGPU_KERN_NAME(TYPE_SYMBOL, pwise)<<<grid, block, 0, handle->currentStream>>>(n, z, alpha, x, y, beta, countZ, pitchX, pitchY, pitchZ, conjgX, conjgY);
	else if((countZ == countY) && (countY != countX))
		GEN_SPGPU_KERN_NAME(TYPE_SYMBOL, dscal)<<<grid, block, 0, handle->currentStream>>>(n, z, alpha, x, y, beta, countZ, pitchY, pitchZ, conjgX, conjgY);
	else if((countZ != countY) && (countY == countX))
		GEN_SPGPU_KERN_NAME(TYPE_SYMBOL, bcast)<<<grid, block, 0, handle->currentStream>>>(n, z, alpha, x, y, beta, countZ, pitchZ, conjgX, conjgY);
	else
		return;
}
