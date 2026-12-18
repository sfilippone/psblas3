include ../Make.inc

LIBDIR=../lib
MODDIR=../modules
LIBNAME=libpsb_krylov.a
FINCLUDES=$(FMFLAG). $(FMFLAG)$(MODDIR)

TYPED_OBJS=psb_skrylov_mod.o psb_dkrylov_mod.o psb_ckrylov_mod.o psb_zkrylov_mod.o
MEX_OBJS=$(TYPED_OBJS:%krylov_mod.o=%mex_mod.o)
MODOBJS=$(TYPED_OBJS) $(MEX_OBJS) psb_mex_mod.o psb_krylov_mod.o
IMPL_OBJS=$(TYPED_OBJS:%_mod.o=impl/%_impl.o) $(MEX_OBJS:%_mod.o=impl/%_impl.o)
OBJS=$(MODOBJS) $(IMPL_OBJS)
LOCAL_MODS=$(MODOBJS:.o=$(.mod))

.PHONY: objs mods lib clean veryclean
objs: mods $(IMPL_OBJS)

mods: $(MODOBJS)
	$(INSTALL) -p $(CPUPDFLAG) $(LOCAL_MODS) $(MODDIR)

lib: objs
	$(AR) $(LIBNAME) $(OBJS)
	$(RANLIB) $(LIBNAME)
	/bin/cp -p $(CPUPDFLAG) $(LIBNAME) $(LIBDIR)

$(OBJS): $(MODDIR)/$(METHDMODNAME)$(.mod)
psb_krylov_mod.o: $(TYPED_OBJS) psb_mex_mod.o
psb_mex_mod.o: $(MEX_OBJS)
$(MEX_OBJS): %mex_mod.o: %krylov_mod.o
$(IMPL_OBJS): impl/%_impl.o: %_mod.o

clean:
	$(RM) $(OBJS) $(LOCAL_MODS) *krylov*.smod *mex*.smod

veryclean: clean
	$(RM) $(LIBNAME)
