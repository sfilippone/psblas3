#include <stdlib.h>
#include <stdint.h>

#if defined(PSB_SERIAL_MPI)

int psi_c_buf_isend(void *buf, int first, int count, int dtype, int tsize, 
		    int dest, int tag, int fcomm, int *req)
{
  return(0);
}

int psi_c_buf_irecv(void *buf, int first, int count, int dtype, int tsize, 
		    int dest, int tag, int fcomm, int *req)
{
  return(0);
}

#else

#include <mpi.h>

// WARNING: Should it handle the case where first index is 0-based?

int psi_c_buf_isend(void *buf, int first, int count, int dtype, int tsize, 
		    int dest, int tag, int fcomm, int *req)
{
  MPI_Comm comm;
  MPI_Request request;
  MPI_Datatype datatype;

  int ret;

  comm = MPI_Comm_f2c(fcomm);
  datatype = MPI_Type_f2c(dtype);
  ret = MPI_Isend(&( ((int8_t *)buf)[tsize*(first-1)]),  count,  datatype,  dest,
		  tag, comm, &request);
  *req = MPI_Request_c2f(request);
  return(ret);
}

int psi_c_buf_irecv(void *buf, int first, int count, int dtype, int tsize, 
		    int dest, int tag, int fcomm, int *req)
{
  MPI_Comm comm;
  MPI_Request request;
  MPI_Datatype datatype;

  int ret;

  comm = MPI_Comm_f2c(fcomm);
  datatype = MPI_Type_f2c(dtype);
  ret = MPI_Irecv(&( ((int8_t *)buf)[tsize*(first-1)]),  count,  datatype,  dest,
		  tag, comm, &request);
  *req = MPI_Request_c2f(request);
  return(ret);
}

#endif
