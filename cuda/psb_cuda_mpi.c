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
 * What the CUDA plugin needs to know about MPI: whether device buffers can be
 * passed to it, and which processes share a node.
 */

#include <stdlib.h>
#include <strings.h>
#include "psb_config.h"
#include "cuda_util.h"

#if defined(PSB_SERIAL_MPI)

/* No MPI library, using a single process, so nothing to exchange */
int psi_c_mpi_cuda_query(void) { return 0; }
int psi_c_cuda_aware_mpi(void) { return 0; }
int psi_c_node_local_rank(int fortran_comm) { return 0; }

#else

#include <mpi.h>

/*
 * Extension of Open MPI (>= 2.0) and MPICH, not in the MPI standard. Declared
 * "weak" because other MPI libraries may not have it: PSBLAS can be linked
 * anyway, and the address of the function is NULL.
 */
extern int MPIX_Query_cuda_support(void) __attribute__((weak));

/**
 * \brief Does the MPI library declare CUDA support?
 *
 * Asked at run time: the MPI library in use may not be the one PSBLAS was
 * compiled with, and its CUDA support may be active or not.
 *
 * \return 1 yes, 0 no, -1 unknown (this MPI library cannot be asked)
 */
int psi_c_mpi_cuda_query(void)
{
  if (MPIX_Query_cuda_support == NULL) return -1;
  return (MPIX_Query_cuda_support() ? 1 : 0);
}

/**
 * \brief Should the halo exchange pass device buffers to MPI?
 *
 * The user decides, with the environment variable PSB_CUDA_AWARE:
 *   0, off, no    never
 *   1, on, yes    always, whatever MPI declares
 *   auto          only if MPI declares CUDA support
 * If it is not set (or has another value) the default is the one chosen at
 * configure time with --with-cuda-aware-mpi, auto unless psb_config.h defines
 * PSB_CUDA_AWARE_MPI_FORCE (always) or PSB_CUDA_AWARE_MPI_NO (never).
 *
 * \return 0  no, use host buffers
 *         1  yes, MPI declares CUDA support
 *         2  yes, forced by the user but not confirmed by MPI, if MPI is not
 *            CUDA-aware the program will crash
 */
int psi_c_cuda_aware_mpi(void)
{
  const char *cuda_aware_env = getenv("PSB_CUDA_AWARE");
#if defined(PSB_CUDA_AWARE_MPI_FORCE)
  int use_device = 1;
  int forced     = 1;
#elif defined(PSB_CUDA_AWARE_MPI_NO)
  int use_device = 0;
  int forced     = 0;
#else
  int use_device = 1;
  int forced     = 0;
#endif

  if (cuda_aware_env != NULL) {
    if (!strcasecmp(cuda_aware_env, "0") ||
        !strcasecmp(cuda_aware_env, "off") ||
        !strcasecmp(cuda_aware_env, "no")) {
      use_device = 0;
    }
    if (!strcasecmp(cuda_aware_env, "1") ||
        !strcasecmp(cuda_aware_env, "on") ||
        !strcasecmp(cuda_aware_env, "yes")) {
      use_device = 1;
      forced     = 1;
    }
    if (!strcasecmp(cuda_aware_env, "auto")) {
      use_device = 1;
      forced     = 0;
    }
  }

  if (!use_device) return 0;
  if (psi_c_mpi_cuda_query() == 1) return 1;
  return (forced ? 2 : 0);
}

/**
 * \brief Rank of this process among the processes of the same node.
 *
 * Used by psb_cuda_init to spread the processes of a node over its devices.
 * Collective on the communicator.
 *
 * \param fortran_comm  communicator, as Fortran handle
 * \return local rank, from 0; 0 also if MPI is not initialized or on error
 */
int psi_c_node_local_rank(int fortran_comm)
{
  MPI_Comm node, comm;
  int rank = 0, init = 0;
  MPI_Initialized(&init);
  if (!init) return 0;
  comm = MPI_Comm_f2c((MPI_Fint) fortran_comm);
  if (comm == MPI_COMM_NULL) return 0;
  if (MPI_Comm_split_type(comm, MPI_COMM_TYPE_SHARED, 0,
                          MPI_INFO_NULL, &node) != MPI_SUCCESS) return 0;
  MPI_Comm_rank(node, &rank);
  MPI_Comm_free(&node);
  return rank;
}

#endif
