INSTALLDIR?=../..
INCDIR=$(INSTALLDIR)/include
MODDIR=$(INSTALLDIR)/modules
include $(INCDIR)/Make.inc.psblas

# Libraries used
LIBDIR=$(INSTALLDIR)/lib
PSBLAS_LIB=-L$(LIBDIR) -lpsb_krylov -lpsb_util -lpsb_linsolve -lpsb_prec $(if $(LPSB_CUDA),$(LPSB_CUDA),-lpsb_ext) -lpsb_base
LDLIBS=$(if $(LPSB_CUDA),$(CUDA_LIBS) -lstdc++) $(PSBLDLIBS)
FINCLUDES=$(FMFLAG)$(MODDIR) $(FMFLAG).
FDEFINES += $(FCUDEFINES)

EXEDIR=./runs
SAMPLE_KINDS=lyapunov lyapunov_block sylvester sylvester_block
ARITHMETICS=s d c z
SAMPLES=$(foreach kind,$(SAMPLE_KINDS),$(foreach arith,$(ARITHMETICS),psb_$(arith)$(kind)_sample))
EXES=$(addprefix $(EXEDIR)/,$(SAMPLES))
MPIRUN?=mpirun
MPI_NP?=2

.PHONY: all $(SAMPLES) check clean
all: $(SAMPLES)

$(EXEDIR):
	mkdir -p $@

$(SAMPLES): %: $(EXEDIR)/%

# Older installs may still contain the corresponding unpreprocessed .f90 files.
$(SAMPLES:%=%.o): %.o: %.F90 $(MODDIR)/psb_krylov_mod$(.mod) $(MODDIR)/psb_mex_mod$(.mod)
	$(FC) $(FCFLAGS) $(FINCLUDES) $(FDEFINES) -c $< -o $@

$(EXES): $(EXEDIR)/%: %.o $(LIBDIR)/libpsb_krylov.a $(LIBDIR)/$(METHDLIBNAME) | $(EXEDIR)
	$(FLINK) $(LOPT) $< -o $(@F) $(PSBLAS_LIB) $(LDLIBS)
	/bin/mv $(@F) $(EXEDIR)

check: all
	@set -e; cd $(EXEDIR); for kind in $(SAMPLE_KINDS); do \
	  for arith in $(ARITHMETICS); do \
	    $(MPIRUN) -n $(MPI_NP) ./psb_$${arith}$${kind}_sample psb_$${kind}2d.inp; \
	    $(MPIRUN) -n $(MPI_NP) ./psb_$${arith}$${kind}_sample psb_$${kind}3d.inp; \
	  done; \
	done

clean:
	$(RM) $(EXES) $(SAMPLES:=.o)
