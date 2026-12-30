#
# Libraries used
#
INSTALLDIR=../..
INCDIR=$(INSTALLDIR)/include/
MODDIR=$(INSTALLDIR)/modules/
include $(INCDIR)/Make.inc.psblas
LIBDIR=$(INSTALLDIR)/lib/
PSBLAS_LIB= -L$(LIBDIR) -lpsb_util -lpsb_linsolve -lpsb_prec $(LPSB_CUDA) -lpsb_base
LDLIBS=$(if $(LPSB_CUDA),$(CUDA_LIBS) -lstdc++) $(PSBLDLIBS)

FINCLUDES=$(FMFLAG)$(MODDIR) $(FMFLAG).
FDEFINES += $(FCUDEFINES)


DTOBJS=d_file_spmv.o
STOBJS=s_file_spmv.o
DPGOBJS=pdgenspmv.o
DVECOBJS=vecoperation.o
DQROBJS=d_allreduceqr.o
MVOBJS=psb_multivector_test.o
EXEDIR=./runs

all: runsd pdgenspmv d_allreduceqr psb_multivector_test
#d_file_spmv s_file_spmv pdgenspmv vecoperation

runsd:
	(if test ! -d runs ; then mkdir runs; fi)

d_file_spmv: $(DTOBJS)
	$(FLINK) $(LOPT) $(DTOBJS) -o d_file_spmv $(PSBLAS_LIB) $(LDLIBS)
	/bin/mv d_file_spmv $(EXEDIR)

pdgenspmv: $(DPGOBJS)
	$(FLINK) $(LOPT) $(DPGOBJS) -o pdgenspmv $(PSBLAS_LIB) $(LDLIBS)
	/bin/mv pdgenspmv $(EXEDIR)


s_file_spmv: $(STOBJS)
	$(FLINK) $(LOPT) $(STOBJS) -o s_file_spmv $(PSBLAS_LIB) $(LDLIBS)
	/bin/mv s_file_spmv $(EXEDIR)

vecoperation: $(DVECOBJS)
	$(FLINK) $(LOPT) $(DVECOBJS) -o vecoperation $(PSBLAS_LIB) $(LDLIBS)
	/bin/mv vecoperation $(EXEDIR)

d_allreduceqr: $(DQROBJS)
	$(FLINK) $(LOPT) $(DQROBJS) -o d_allreduceqr $(PSBLAS_LIB) $(LDLIBS)
	/bin/mv d_allreduceqr $(EXEDIR)

psb_multivector_test: $(MVOBJS)
	$(FLINK) $(LOPT) $(MVOBJS) -o psb_multivector_test $(PSBLAS_LIB) $(LDLIBS)
	/bin/mv psb_multivector_test $(EXEDIR)

clean:
	/bin/rm -f $(DPGOBJS) $(DTOBJS) $(STOBJS) $(DVECOBJS) $(DQROBJS) $(MVOBJS)
	/bin/rm -f $(EXEDIR)/d_allreduceqr $(EXEDIR)/psb_multivector_test

lib:
	(cd ../../; make library)
verycleanlib:
	(cd ../../; make veryclean)
