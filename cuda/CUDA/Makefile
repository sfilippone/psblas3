TOPDIR=../..
include $(TOPDIR)/Make.inc
#
# Libraries used
#
PSBLIBDIR=$(PSBLASDIR)/lib/
PSBINCDIR=$(PSBLASDIR)/include
LIBDIR=$(TOPDIR)/lib
INCDIR=$(TOPDIR)/include
PSBLAS_LIB= -L$(PSBLIBDIR)  -lpsb_util  -lpsb_base
#-lpsb_util -lpsb_krylov -lpsb_prec -lpsb_base 
LDLIBS=$(PSBLDLIBS)
#
# Compilers and such
#
#CCOPT= -g
FINCLUDES=$(FMFLAG).   $(FMFLAG)$(INCDIR)  $(FMFLAG)$(PSBINCDIR) $(FIFLAG).
CINCLUDES=$(SPGPU_INCLUDES) $(CUDA_INCLUDES) -I.. -I$(INCDIR)
LIBNAME=libpsb_cuda.a


CUDAOBJS=psi_cuda_c_CopyCooToElg.o psi_cuda_c_CopyCooToHlg.o \
psi_cuda_d_CopyCooToElg.o psi_cuda_d_CopyCooToHlg.o \
psi_cuda_s_CopyCooToElg.o psi_cuda_s_CopyCooToHlg.o \
psi_cuda_z_CopyCooToElg.o psi_cuda_z_CopyCooToHlg.o \
psi_cuda_s_sstep.o psi_cuda_d_sstep.o psi_cuda_c_sstep.o psi_cuda_z_sstep.o \
psi_cuda_s_vect_ops.o psi_cuda_d_vect_ops.o psi_cuda_c_vect_ops.o psi_cuda_z_vect_ops.o



objs: $(CUDAOBJS)

lib: objs
	$(AR) ../$(LIBNAME) $(CUDAOBJS)

$(filter-out psi_cuda_%_sstep.o psi_cuda_%_vect_ops.o,$(CUDAOBJS)): psi_cuda_common.cuh psi_cuda_CopyCooToElg.cuh psi_cuda_CopyCooToHlg.cuh

psi_cuda_s_sstep.o psi_cuda_d_sstep.o psi_cuda_c_sstep.o psi_cuda_z_sstep.o: psi_cuda_sstep.cuh

clean:
	/bin/rm -f $(CUDAOBJS)
