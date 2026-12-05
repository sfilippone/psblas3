TOP=../..
include $(TOP)/Make.inc
#
# Libraries used
#
UP=..
LIBDIR=$(TOP)/lib
INCDIR=$(TOP)/include
MODDIR=$(TOP)/modules
LIBNAME=libpsb_cuda.a

OBJS=coo.o core.o dia.o ell.o hdia.o hell.o 
CU_INCLUDES=-I$(INCDIR) $(CUDA_INCLUDES)
CXXINCLUDES=$(SPGPU_INCLUDES) $(CU_INCLUDES) -I$(INCDIR)
CINCLUDES=$(SPGPU_INCLUDES) $(CU_INCLUDES) -I$(INCDIR)

all: incl objs

objs: incl $(OBJS) iobjs

lib: objs iobjs ilib
	$(AR) ../$(LIBNAME) $(OBJS)
#	/bin/cp -p $(LIBNAME) $(LIBDIR)

iobjs:
	$(MAKE) -C kernels objs
ilib:
	$(MAKE) -C kernels lib

incl:
	/bin/cp -p *.h $(INCDIR)

clean: iclean
	/bin/rm -fr $(OBJS) $(LIBNAME)
iclean:
	$(MAKE) -C kernels clean 
