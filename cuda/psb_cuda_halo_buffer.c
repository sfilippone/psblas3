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

/*
 * Device buffer that the halo exchange passes to a CUDA-aware MPI.
 *
 * There is one buffer for each process, shared by all the vectors, so that MPI
 * sets up the communication with the other processes once and not for every
 * vector. It never shrinks, and it is freed by psb_cuda_exit.
 */

#include <stdio.h>
#include <stdlib.h>
#include "cuda_util.h"

/** \brief The buffer of this process. */
static struct {
  void   *dev_ptr;      /**< device address, NULL if not allocated */
  size_t  bytes;        /**< size */
  int     in_use;       /**< 1 while an exchange is using it */
  int     allocations;  /**< how many times it has been allocated */
} halo_buffer = {NULL, 0, 0, 0};

/**
 * \brief Is the debug output about the buffer enabled?
 * \return 1 if the environment variable PSB_CUDA_COMM_BUF_VERBOSE is > 0
 */
int psi_c_cuda_comm_buf_verbose(void)
{
  const char *verbose_env = getenv("PSB_CUDA_COMM_BUF_VERBOSE");

  return (verbose_env != NULL) && (atoi(verbose_env) > 0);
}

/**
 * \brief Replace the device buffer with a larger one. The old content is lost.
 *
 * \param n_bytes  size in bytes
 * \return 1 if the new buffer was allocated, 0 if the device memory is full
 *         (there is no buffer in this case)
 */
static int allocate_device_halo_buffer(size_t n_bytes)
{
  /* Free first, there may be no room for both */
  psi_c_cuda_comm_buf_free();

  if (cudaMalloc(&halo_buffer.dev_ptr, n_bytes) != cudaSuccess) {
    cudaGetLastError();   /* clear the error, the host buffers will be used */
    halo_buffer.dev_ptr = NULL;
    return 0;
  }
  halo_buffer.bytes = n_bytes;
  halo_buffer.allocations++;

  if (psi_c_cuda_comm_buf_verbose())
    fprintf(stderr, "PSBLAS CUDA comm buffer: allocation %d, %zu bytes\n",
            halo_buffer.allocations, n_bytes);
  return 1;
}

/**
 * \brief Take the buffer for a halo exchange, making it larger if needed.
 *
 * An exchange can be split in two phases, send and receive, and another vector
 * may start its own exchange between them. The second one does not get the
 * buffer and goes through the host.
 *
 * \param n_bytes  size in bytes of the data sent and received by the
 *                 exchange (number of entries times size of one entry)
 * \param dev_buff device address of the buffer, NULL if it was not taken
 * \return 0 if the buffer was taken, 1 if it is in use, 2 if the device memory
 *         is full. The caller must use the host buffers in the last two cases
 */
int psi_c_cuda_comm_buf_acquire(size_t n_bytes, void **dev_buff)
{
  *dev_buff = NULL;
  if (halo_buffer.in_use) return 1;
  if ((n_bytes > halo_buffer.bytes) && !allocate_device_halo_buffer(n_bytes)) return 2;

  halo_buffer.in_use = 1;
  *dev_buff = halo_buffer.dev_ptr;
  return 0;
}

/** \brief Give back the buffer at the end of a halo exchange. */
void psi_c_cuda_comm_buf_release(void)
{
  halo_buffer.in_use  = 0;
}

/**
 * \brief Make the buffer large enough for a later exchange.
 *
 * Called by psb_geasb, so that the buffer does not grow inside a solve.
 *
 * \param n_bytes  size in bytes of the data that a halo exchange of the
 *                 vector being assembled will send and receive (number of
 *                 entries of the halo list times size of one entry)
 * \return 1 if a new buffer was allocated, 0 otherwise
 */
int psi_c_cuda_comm_buf_reserve(size_t n_bytes)
{
  if (halo_buffer.in_use || (n_bytes <= halo_buffer.bytes)) return 0;
  return allocate_device_halo_buffer(n_bytes);
}

/** \brief Free the buffer. */
void psi_c_cuda_comm_buf_free(void)
{
  if (halo_buffer.dev_ptr != NULL) cudaFree(halo_buffer.dev_ptr);
  halo_buffer.dev_ptr = NULL;
  halo_buffer.bytes   = 0;
  halo_buffer.in_use  = 0;
}

/**
 * \brief Has this process ever had a buffer to pass to MPI?
 *
 * Still true after psi_c_cuda_comm_buf_free. See psi_c_cuda_reset.
 */
int psi_c_cuda_comm_buf_was_used(void)
{
  return (halo_buffer.allocations > 0);
}
