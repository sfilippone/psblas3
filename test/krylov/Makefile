INSTALLDIR?=../..
INCDIR=$(INSTALLDIR)/include
MODDIR=$(INSTALLDIR)/modules
include $(INCDIR)/Make.inc.psblas

# Libraries used
LIBDIR=$(INSTALLDIR)/lib
PSBLAS_LIB=-L$(LIBDIR) -lpsb_krylov -lpsb_linsolve -lpsb_prec -lpsb_base
LDLIBS=$(PSBLDLIBS)
FINCLUDES=$(FMFLAG)$(MODDIR) $(FMFLAG).

EXEDIR=./runs
SAMPLES=psb_slyapunov_sample psb_dlyapunov_sample psb_clyapunov_sample psb_zlyapunov_sample
EXES=$(addprefix $(EXEDIR)/,$(SAMPLES))
MPIRUN?=mpirun
MPI_NP?=2

.PHONY: all $(SAMPLES) check clean
all: $(SAMPLES)

$(EXEDIR):
	mkdir -p $@

$(SAMPLES): %: $(EXEDIR)/%

$(EXES): $(EXEDIR)/%: %.o | $(EXEDIR)
	$(FLINK) $(LOPT) $< -o $(@F) $(PSBLAS_LIB) $(LDLIBS)
	/bin/mv $(@F) $(EXEDIR)

check: all
	@set -e; cd $(EXEDIR); for sample in $(SAMPLES); do \
	  $(MPIRUN) -n $(MPI_NP) ./$$sample psb_lyapunov2d.inp; \
	  $(MPIRUN) -n $(MPI_NP) ./$$sample psb_lyapunov3d.inp; \
	done

clean:
	$(RM) $(EXES) $(SAMPLES:=.o)
