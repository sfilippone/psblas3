include ../Make.inc

LIBDIR=../lib
MODDIR=../modules
LIBNAME=libpsb_krylov.a
FINCLUDES=$(FMFLAG). $(FMFLAG)$(MODDIR)

TYPED_OBJS=psb_skrylov_mod.o psb_dkrylov_mod.o psb_ckrylov_mod.o psb_zkrylov_mod.o
MEX_OBJS=$(TYPED_OBJS:%krylov_mod.o=%mex_mod.o)
MODOBJS=$(TYPED_OBJS) $(MEX_OBJS) psb_mex_mod.o psb_krylov_mod.o
IMPL_OBJS=$(TYPED_OBJS:%_mod.o=impl/%_impl.o) $(MEX_OBJS:%_mod.o=impl/%_impl.o)
BLOCK_OBJS=$(TYPED_OBJS:%krylov_mod.o=impl/%blockkrylov_impl.o)
EXTENDED_OBJS=$(TYPED_OBJS:%krylov_mod.o=impl/%extended_krylov_impl.o)
EXTENDED_BLOCK_OBJS=$(TYPED_OBJS:%krylov_mod.o=impl/%extended_blockkrylov_impl.o)
BLOCK_MEX_OBJS=$(MEX_OBJS:%mex_mod.o=impl/%blockmex_impl.o)
EXTENDED_MEX_OBJS=$(MEX_OBJS:%mex_mod.o=impl/%extended_mex_impl.o)
BLOCKEXTENDED_MEX_OBJS=$(MEX_OBJS:%mex_mod.o=impl/%blockextended_mex_impl.o)
OBJS=$(MODOBJS) $(IMPL_OBJS) $(BLOCK_OBJS) $(EXTENDED_OBJS) $(EXTENDED_BLOCK_OBJS) \
     $(BLOCK_MEX_OBJS) $(EXTENDED_MEX_OBJS) $(BLOCKEXTENDED_MEX_OBJS)
LOCAL_MODS=$(MODOBJS:.o=$(.mod))

.PHONY: objs mods lib clean veryclean
objs: mods $(IMPL_OBJS) $(BLOCK_OBJS) $(EXTENDED_OBJS) $(EXTENDED_BLOCK_OBJS) \
      $(BLOCK_MEX_OBJS) $(EXTENDED_MEX_OBJS) $(BLOCKEXTENDED_MEX_OBJS)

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
$(BLOCK_OBJS): impl/%blockkrylov_impl.o: %krylov_mod.o
$(EXTENDED_OBJS): impl/%extended_krylov_impl.o: %krylov_mod.o
$(EXTENDED_BLOCK_OBJS): impl/%extended_blockkrylov_impl.o: %krylov_mod.o
$(BLOCK_MEX_OBJS): impl/%blockmex_impl.o: %mex_mod.o
$(EXTENDED_MEX_OBJS): impl/%extended_mex_impl.o: %mex_mod.o
$(BLOCKEXTENDED_MEX_OBJS): impl/%blockextended_mex_impl.o: %mex_mod.o

clean:
	$(RM) $(OBJS) $(LOCAL_MODS) *krylov*.smod *mex*.smod

veryclean: clean
	$(RM) $(LIBNAME)
