include ../Make.inc
#
# Libraries used
#
LIBDIR=../lib
INCDIR=../include
MODDIR=../modules
#
# Compilers and such
#
#CCOPT= -g
FINCLUDES=$(FMFLAG). $(FMFLAG)$(INCDIR) $(FMFLAG)$(MODDIR) $(FIFLAG). 
CINCLUDES=
LIBNAME=libpsb_ext.a


MODOBJS=psb_d_ell_mat_mod.o psb_d_hll_mat_mod.o \
	psb_s_hll_mat_mod.o psb_s_ell_mat_mod.o \
	psb_c_hll_mat_mod.o psb_c_ell_mat_mod.o \
	psb_z_hll_mat_mod.o psb_z_ell_mat_mod.o \
	psb_d_dia_mat_mod.o psb_d_hdia_mat_mod.o \
	psb_s_dia_mat_mod.o psb_s_hdia_mat_mod.o \
	psb_c_dia_mat_mod.o psb_c_hdia_mat_mod.o \
	psb_z_dia_mat_mod.o psb_z_hdia_mat_mod.o \
	psb_s_dns_mat_mod.o psb_d_dns_mat_mod.o \
	psb_c_dns_mat_mod.o psb_z_dns_mat_mod.o \
	psi_ext_util_mod.o psi_i_ext_util_mod.o \
	psi_s_ext_util_mod.o psi_c_ext_util_mod.o \
	psi_d_ext_util_mod.o psi_z_ext_util_mod.o \
	psb_ext_mod.o

COBJS= 

OBJS=$(COBJS) $(MODOBJS)

lib: objs ilib 
	$(AR) $(LIBNAME) $(OBJS)
	/bin/cp -p $(LIBNAME) $(LIBDIR)
   
objs: mods $(OBJS) iobjs

# The modules are installed only when an object is newer than MODSTAMP: a
# second make of objs does not rewrite the .mod files while others read them
MODSTAMP=$(MODDIR)/.psb_ext_mods

mods: $(MODSTAMP)

$(MODSTAMP): $(MODOBJS)
	/bin/cp -p *$(.mod) $(MODDIR)
	touch $@



psb_ext_mod.o: psb_s_dia_mat_mod.o   psb_d_dia_mat_mod.o  \
	psb_c_dia_mat_mod.o   psb_z_dia_mat_mod.o  \
        psb_d_ell_mat_mod.o psb_d_hll_mat_mod.o  \
	psb_s_hll_mat_mod.o psb_s_ell_mat_mod.o \
	psb_c_hll_mat_mod.o psb_c_ell_mat_mod.o \
	psb_z_hll_mat_mod.o psb_z_ell_mat_mod.o \
	psb_s_hdia_mat_mod.o psb_d_hdia_mat_mod.o \
	psb_c_hdia_mat_mod.o psb_z_hdia_mat_mod.o \
	psb_s_dns_mat_mod.o psb_d_dns_mat_mod.o \
	psb_c_dns_mat_mod.o psb_z_dns_mat_mod.o 

#	psb_d_rsb_mat_mod.o psb_d_hdia_mat_mod.o 
psi_ext_util_mod.o: psi_i_ext_util_mod.o \
	psi_s_ext_util_mod.o psi_c_ext_util_mod.o \
	psi_d_ext_util_mod.o psi_z_ext_util_mod.o 

psb_s_dia_mat_mod.o psb_c_dia_mat_mod.o psb_d_dia_mat_mod.o psb_z_dia_mat_mod.o: psi_ext_util_mod.o
psb_s_hdia_mat_mod.o psb_c_hdia_mat_mod.o psb_d_hdia_mat_mod.o psb_z_hdia_mat_mod.o: psi_ext_util_mod.o
psb_s_hll_mat_mod.o psb_c_hll_mat_mod.o psb_d_hll_mat_mod.o psb_z_hll_mat_mod.o: psi_ext_util_mod.o

ilib: objs
	$(MAKE) -C impl lib LIBNAME=$(LIBNAME)

iobjs: mods
	$(MAKE) -C impl objs 

clean: cclean iclean
	/bin/rm -f  $(MODOBJS) *$(.mod) *.a $(MODSTAMP)

cclean: 
	/bin/rm -f  $(COBJS) 
iclean:
	$(MAKE) -C impl clean

veryclean: clean 
	/bin/rm -f $(HERE)/$(LIBNAME) $(LIBMOD) *$(.mod)




