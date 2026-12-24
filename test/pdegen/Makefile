INSTALLDIR=../..
INCDIR=$(INSTALLDIR)/include
MODDIR=$(INSTALLDIR)/modules/
include $(INCDIR)/Make.inc.psblas
#
# Libraries used
LIBDIR=$(INSTALLDIR)/lib
# BLASLIBDIR=/opt/share/sdk/intel/nvidia_hpc_sdk/Linux_x86_64/24.3/compilers/lib
# GKLIBDIR=/home/jalmerol/GKlib/build/Linux-x86_64
# LPSB_CUDA already includes the extension archive in CUDA builds.
PSBLAS_LIB= -L$(LIBDIR) -lpsb_util -lpsb_linsolve -lpsb_prec $(if $(LPSB_CUDA),$(LPSB_CUDA),-lpsb_ext) -lpsb_base
LDLIBS= $(if $(LPSB_CUDA),$(CUDA_LIBS) -lstdc++) $(PSBLDLIBS)
#
# Compilers and such
#
CCOPT= -g
FINCLUDES=$(FMFLAG)$(MODDIR) $(FMFLAG).
FDEFINES += $(FCUDEFINES)

EXEDIR=./runs
BLOCK_SAMPLES=psb_d_pde3d_block psb_s_pde3d_block psb_d_pde2d_block psb_s_pde2d_block

all: runsd psb_d_pde3d psb_s_pde3d psb_d_pde2d psb_s_pde2d $(BLOCK_SAMPLES)

runsd:
	(if test ! -d runs ; then mkdir runs; fi)

$(BLOCK_SAMPLES): %: %.o | runsd
	$(FLINK) $< -o $@ $(PSBLAS_LIB) $(LDLIBS)
	/bin/mv $@ $(EXEDIR)

psb_d_pde3d: psb_d_pde3d.o 
	$(FLINK)  psb_d_pde3d.o -o psb_d_pde3d $(PSBLAS_LIB) $(LDLIBS)
	/bin/mv psb_d_pde3d $(EXEDIR)

psb_s_pde3d: psb_s_pde3d.o 
	$(FLINK) psb_s_pde3d.o  -o psb_s_pde3d $(PSBLAS_LIB) $(LDLIBS)
	/bin/mv psb_s_pde3d $(EXEDIR)

psb_d_pde2d: psb_d_pde2d.o 
	$(FLINK)  psb_d_pde2d.o -o psb_d_pde2d $(PSBLAS_LIB) $(LDLIBS)
	/bin/mv psb_d_pde2d $(EXEDIR)


psb_s_pde2d: psb_s_pde2d.o 
	$(FLINK) psb_s_pde2d.o  -o psb_s_pde2d $(PSBLAS_LIB) $(LDLIBS)
	/bin/mv psb_s_pde2d $(EXEDIR)

clean: 
	/bin/rm -f psb_d_pde3d.o psb_d_oacc_pde3d.o psb_s_pde3d.o  psb_d_pde2d.o psb_s_pde2d.o *$(.mod) \
	$(EXEDIR)/psb_d_pde3d $(EXEDIR)/psb_s_pde3d $(EXEDIR)/psb_d_pde2d $(EXEDIR)/psb_s_pde2d \
	$(BLOCK_SAMPLES:=.o) $(addprefix $(EXEDIR)/,$(BLOCK_SAMPLES))
verycleanlib: 
	(cd ../..; make veryclean)
lib:
	(cd ../../; make library)



