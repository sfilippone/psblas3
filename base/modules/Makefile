include ../../Make.inc

BASIC_MODS= psb_const_mod.o psb_cbind_const_mod.o psb_error_mod.o psb_realloc_mod.o \
        auxil/psb_string_mod.o \
	auxil/psb_m_realloc_mod.o \
	auxil/psb_e_realloc_mod.o \
	auxil/psb_s_realloc_mod.o \
	auxil/psb_d_realloc_mod.o \
	auxil/psb_c_realloc_mod.o \
	auxil/psb_z_realloc_mod.o

COMMINT= penv/psi_penv_mod.o \
	 penv/psi_p2p_mod.o penv/psi_buf_p2p.o penv/psi_m_p2p_mod.o penv/psi_i2_p2p_mod.o \
	 penv/psi_e_p2p_mod.o \
	 penv/psi_s_p2p_mod.o \
	 penv/psi_d_p2p_mod.o \
	 penv/psi_c_p2p_mod.o \
	 penv/psi_z_p2p_mod.o \
	 penv/psi_collective_mod.o \
	 penv/psi_i2_collective_mod.o \
	 penv/psi_e_collective_mod.o \
	 penv/psi_m_collective_mod.o \
	 penv/psi_s_collective_mod.o \
	 penv/psi_d_collective_mod.o \
	 penv/psi_c_collective_mod.o \
	 penv/psi_z_collective_mod.o

SERIAL_MODS=serial/psb_s_serial_mod.o serial/psb_d_serial_mod.o \
	serial/psb_c_serial_mod.o serial/psb_z_serial_mod.o \
	serial/psb_serial_mod.o \
	comm/comm_schemes/psb_comm_schemes_mod.o \
	comm/comm_schemes/psb_comm_baseline_mod.o \
	comm/comm_schemes/psb_comm_neighbor_impl_mod.o \
	comm/comm_schemes/psb_comm_rma_mod.o \
	comm/comm_schemes/psb_comm_factory_mod.o \
	serial/psb_i2_base_vect_mod.o serial/psb_i2_vect_mod.o\
	serial/psb_i_base_vect_mod.o serial/psb_i_vect_mod.o\
	serial/psb_l_base_vect_mod.o serial/psb_l_vect_mod.o\
	serial/psb_i2_base_vect_mod.o serial/psb_i2_vect_mod.o\
	serial/psb_d_base_vect_mod.o serial/psb_d_vect_mod.o\
	serial/psb_s_base_vect_mod.o serial/psb_s_vect_mod.o\
	serial/psb_c_base_vect_mod.o serial/psb_c_vect_mod.o\
	serial/psb_z_base_vect_mod.o serial/psb_z_vect_mod.o\
	serial/psb_vect_mod.o \
	auxil/psi_serial_mod.o \
	auxil/psi_i2_serial_mod.o auxil/psi_m_serial_mod.o auxil/psi_e_serial_mod.o \
	auxil/psi_s_serial_mod.o auxil/psi_d_serial_mod.o \
	auxil/psi_c_serial_mod.o auxil/psi_z_serial_mod.o \
	psi_mod.o psi_i2_mod.o psi_i_mod.o psi_l_mod.o psi_s_mod.o psi_d_mod.o psi_c_mod.o psi_z_mod.o\
	auxil/psb_ip_reord_mod.o\
	auxil/psi_acx_mod.o auxil/psi_alcx_mod.o auxil/psi_lcx_mod.o  \
	auxil/psb_i2_ip_reord_mod.o  \
	auxil/psb_m_ip_reord_mod.o auxil/psb_e_ip_reord_mod.o \
	auxil/psb_s_ip_reord_mod.o auxil/psb_d_ip_reord_mod.o \
	auxil/psb_c_ip_reord_mod.o auxil/psb_z_ip_reord_mod.o \
	auxil/psb_i2_hsort_mod.o auxil/psb_i2_isort_mod.o \
	auxil/psb_i2_msort_mod.o auxil/psb_i2_qsort_mod.o \
	auxil/psb_m_hsort_mod.o auxil/psb_m_isort_mod.o \
	auxil/psb_m_msort_mod.o auxil/psb_m_qsort_mod.o \
	auxil/psb_e_hsort_mod.o auxil/psb_e_isort_mod.o \
	auxil/psb_e_msort_mod.o auxil/psb_e_qsort_mod.o \
	auxil/psb_s_hsort_mod.o auxil/psb_s_isort_mod.o \
	auxil/psb_s_msort_mod.o auxil/psb_s_qsort_mod.o \
	auxil/psb_d_hsort_mod.o auxil/psb_d_isort_mod.o \
	auxil/psb_d_msort_mod.o auxil/psb_d_qsort_mod.o \
	auxil/psb_c_hsort_mod.o auxil/psb_c_isort_mod.o \
	auxil/psb_c_msort_mod.o auxil/psb_c_qsort_mod.o \
	auxil/psb_z_hsort_mod.o auxil/psb_z_isort_mod.o \
	auxil/psb_z_msort_mod.o auxil/psb_z_qsort_mod.o \
	auxil/psb_i2_hsort_x_mod.o \
	auxil/psb_i_hsort_x_mod.o \
	auxil/psb_l_hsort_x_mod.o \
	auxil/psb_s_hsort_x_mod.o \
	auxil/psb_d_hsort_x_mod.o \
	auxil/psb_c_hsort_x_mod.o \
	auxil/psb_z_hsort_x_mod.o \
	auxil/psb_s_rb_idx_tree_mod.o \
	auxil/psb_d_rb_idx_tree_mod.o \
	auxil/psb_c_rb_idx_tree_mod.o \
	auxil/psb_z_rb_idx_tree_mod.o \
	auxil/psb_rb_idx_tree_mod.o \
	serial/psb_base_mat_mod.o   serial/psb_mat_mod.o\
	serial/psb_s_base_mat_mod.o serial/psb_s_csr_mat_mod.o serial/psb_s_csc_mat_mod.o serial/psb_s_mat_mod.o \
	serial/psb_d_base_mat_mod.o serial/psb_d_csr_mat_mod.o serial/psb_d_csc_mat_mod.o serial/psb_d_mat_mod.o \
	serial/psb_c_base_mat_mod.o serial/psb_c_csr_mat_mod.o serial/psb_c_csc_mat_mod.o serial/psb_c_mat_mod.o \
	serial/psb_z_base_mat_mod.o serial/psb_z_csr_mat_mod.o serial/psb_z_csc_mat_mod.o serial/psb_z_mat_mod.o \
	serial/psb_s_nest_mat_mod.o serial/psb_s_nest_base_mat_mod.o \
	serial/psb_d_nest_mat_mod.o serial/psb_d_nest_base_mat_mod.o \
	serial/psb_c_nest_mat_mod.o serial/psb_c_nest_base_mat_mod.o \
	serial/psb_z_nest_mat_mod.o serial/psb_z_nest_base_mat_mod.o
#\
#	serial/psb_ls_csr_mat_mod.o serial/psb_ld_csr_mat_mod.o serial/psb_lc_csr_mat_mod.o serial/psb_lz_csr_mat_mod.o 
#\
#	serial/psb_ld_base_mat_mod.o  serial/psb_lbase_mat_mod.o serial/psb_ld_csc_mat_mod.o serial/psb_ld_csr_mat_mod.o

UTIL_MODS = desc/psb_desc_const_mod.o desc/psb_indx_map_mod.o\
        desc/psb_gen_block_map_mod.o desc/psb_list_map_mod.o desc/psb_repl_map_mod.o\
        desc/psb_glist_map_mod.o desc/psb_hash_map_mod.o desc/psb_hashval.o \
	desc/psb_desc_mod.o desc/psb_desc_nest_mod.o auxil/psb_sort_mod.o \
	tools/psb_cd_tools_mod.o \
	tools/psb_cd_nest_tools_mod.o \
	tools/psb_i_tools_mod.o tools/psb_l_tools_mod.o \
	tools/psb_s_tools_mod.o tools/psb_d_tools_mod.o\
	tools/psb_s_nest_tools_mod.o tools/psb_d_nest_tools_mod.o \
	tools/psb_c_nest_tools_mod.o tools/psb_z_nest_tools_mod.o \
	tools/psb_s_nest_builder_mod.o tools/psb_d_nest_builder_mod.o \
	tools/psb_c_nest_builder_mod.o tools/psb_z_nest_builder_mod.o \
	tools/psb_c_tools_mod.o tools/psb_z_tools_mod.o \
	tools/psb_i2_tools_a_mod.o tools/psb_m_tools_a_mod.o tools/psb_e_tools_a_mod.o \
	tools/psb_s_tools_a_mod.o tools/psb_d_tools_a_mod.o\
	tools/psb_c_tools_a_mod.o tools/psb_z_tools_a_mod.o \
	tools/psb_tools_mod.o \
	psb_penv_mod.o $(COMMINT) psb_error_impl.o  psb_timers_mod.o \
	comm/psb_base_linmap_mod.o comm/psb_linmap_mod.o \
	comm/psb_s_linmap_mod.o comm/psb_d_linmap_mod.o \
	comm/psb_c_linmap_mod.o comm/psb_z_linmap_mod.o \
	comm/psb_comm_mod.o \
	comm/psb_neighbor_topology_mod.o \
	comm/psb_i_comm_mod.o comm/psb_l_comm_mod.o \
	comm/psb_s_comm_mod.o comm/psb_d_comm_mod.o\
	comm/psb_c_comm_mod.o comm/psb_z_comm_mod.o \
	comm/psb_i2_comm_a_mod.o \
	comm/psb_m_comm_a_mod.o comm/psb_e_comm_a_mod.o \
	comm/psb_s_comm_a_mod.o comm/psb_d_comm_a_mod.o\
	comm/psb_c_comm_a_mod.o comm/psb_z_comm_a_mod.o \
	comm/psi_e_comm_a_mod.o comm/psi_m_comm_a_mod.o \
	comm/psi_i2_comm_a_mod.o comm/psi_i2_comm_v_mod.o  \
	comm/psi_s_comm_a_mod.o comm/psi_d_comm_a_mod.o \
	comm/psi_c_comm_a_mod.o comm/psi_z_comm_a_mod.o \
	comm/psi_i_comm_v_mod.o comm/psi_l_comm_v_mod.o \
	comm/psi_s_comm_v_mod.o comm/psi_d_comm_v_mod.o \
	comm/psi_c_comm_v_mod.o comm/psi_z_comm_v_mod.o \
	psblas/psb_s_psblas_mod.o psblas/psb_c_psblas_mod.o \
	psblas/psb_d_psblas_mod.o psblas/psb_z_psblas_mod.o \
	psblas/psb_psblas_mod.o \
	psb_check_mod.o desc/psb_hash_mod.o



MODULES=$(BASIC_MODS) $(SERIAL_MODS) $(UTIL_MODS)
OBJS = error.o psb_base_mod.o psb_s_nest_mod.o psb_d_nest_mod.o psb_c_nest_mod.o psb_z_nest_mod.o $(EXTRA_COBJS) cutil.o 
MODDIR=../../modules
INCDIR=../../include
LIBDIR=../
CINCLUDES=-I. 
FINCLUDES=$(FMFLAG)$(LIBDIR) $(FMFLAG). $(FIFLAG).


# The modules are installed only when an object is newer than MODSTAMP: a
# second make of objs does not rewrite the .mod files while others read them
MODSTAMP=$(MODDIR)/.psb_base_mods

objs:  $(MODSTAMP)

$(MODSTAMP): $(MODULES) $(OBJS) $(MPFOBJS) psb_config.h psb_types.h
	$(INSTALL) -p $(CPUPDFLAG) *$(.mod) $(MODDIR)
	$(INSTALL) -p $(CPUPDFLAG) psb_config.h psb_types.h $(INCDIR)
	touch $@

lib: objs  $(LIBDIR)/$(LIBNAME) 

$(LIBDIR)/$(LIBNAME): objs
	$(AR) $(LIBDIR)/$(LIBNAME) $(MODULES) $(OBJS) $(MPFOBJS)
	$(RANLIB) $(LIBDIR)/$(LIBNAME)

$(OBJS): $(MODULES)
psb_error_mod.o: psb_const_mod.o 
psb_realloc_mod.o \
	auxil/psb_i2_realloc_mod.o \
	auxil/psb_m_realloc_mod.o \
	auxil/psb_e_realloc_mod.o \
	auxil/psb_s_realloc_mod.o \
	auxil/psb_d_realloc_mod.o \
	auxil/psb_c_realloc_mod.o \
	auxil/psb_z_realloc_mod.o:   psb_error_mod.o
$(UTIL_MODS): $(BASIC_MODS)

penv/psi_collective_mod.o penv/psi_p2p_mod.o: penv/psi_penv_mod.o	

psb_realloc_mod.o: auxil/psb_m_realloc_mod.o \
	auxil/psb_e_realloc_mod.o \
	auxil/psb_i2_realloc_mod.o \
	auxil/psb_s_realloc_mod.o \
	auxil/psb_d_realloc_mod.o \
	auxil/psb_c_realloc_mod.o \
	auxil/psb_z_realloc_mod.o

penv/psi_p2p_mod.o:  penv/psi_i2_p2p_mod.o \
	penv/psi_m_p2p_mod.o \
	penv/psi_e_p2p_mod.o \
	penv/psi_s_p2p_mod.o \
	penv/psi_d_p2p_mod.o \
	penv/psi_c_p2p_mod.o \
	penv/psi_z_p2p_mod.o
penv/psi_collective_mod.o: penv/psi_i2_collective_mod.o \
	penv/psi_e_collective_mod.o \
	penv/psi_m_collective_mod.o \
	penv/psi_s_collective_mod.o \
	penv/psi_d_collective_mod.o \
	penv/psi_c_collective_mod.o \
	penv/psi_z_collective_mod.o 

penv/psi_i2_p2p_mod.o penv/psi_m_p2p_mod.o penv/psi_e_p2p_mod.o  penv/psi_s_p2p_mod.o \
penv/psi_d_p2p_mod.o penv/psi_c_p2p_mod.o  penv/psi_z_p2p_mod.o: penv/psi_penv_mod.o 

penv/psi_i2_collective_mod.o  penv/psi_e_collective_mod.o  penv/psi_m_collective_mod.o penv/psi_s_collective_mod.o \
penv/psi_d_collective_mod.o  penv/psi_c_collective_mod.o penv/psi_z_collective_mod.o: penv/psi_penv_mod.o \
	penv/psi_m_p2p_mod.o penv/psi_e_p2p_mod.o  penv/psi_s_p2p_mod.o \
	penv/psi_d_p2p_mod.o penv/psi_c_p2p_mod.o  penv/psi_z_p2p_mod.o


auxil/psi_acx_mod.o auxil/psi_alcx_mod.o auxil/psi_lcx_mod.o \
auxil/psb_string_mod.o auxil/psb_i2_realloc_mod.o auxil/psb_m_realloc_mod.o auxil/psb_e_realloc_mod.o \
auxil/psb_s_realloc_mod.o \
auxil/psb_d_realloc_mod.o auxil/psb_c_realloc_mod.o auxil/psb_z_realloc_mod.o \
desc/psb_desc_const_mod.o penv/psi_penv_mod.o: psb_const_mod.o

comm/comm_schemes/psb_comm_schemes_mod.o: psb_const_mod.o

comm/comm_schemes/psb_comm_baseline_mod.o: comm/comm_schemes/psb_comm_schemes_mod.o

comm/comm_schemes/psb_comm_neighbor_impl_mod.o: psb_const_mod.o desc/psb_desc_const_mod.o comm/comm_schemes/psb_comm_schemes_mod.o

comm/comm_schemes/psb_comm_rma_mod.o: comm/comm_schemes/psb_comm_schemes_mod.o psb_const_mod.o desc/psb_desc_const_mod.o

comm/comm_schemes/psb_comm_factory_mod.o: comm/comm_schemes/psb_comm_schemes_mod.o comm/comm_schemes/psb_comm_baseline_mod.o comm/comm_schemes/psb_comm_neighbor_impl_mod.o comm/comm_schemes/psb_comm_rma_mod.o

comm/psb_neighbor_topology_mod.o: psb_const_mod.o desc/psb_desc_const_mod.o

desc/psb_indx_map_mod.o desc/psb_hash_mod.o: psb_realloc_mod.o psb_const_mod.o  desc/psb_desc_const_mod.o
auxil/psb_i_sort_mod.o auxil/psb_s_sort_mod.o auxil/psb_d_sort_mod.o auxil/psb_c_sort_mod.o auxil/psb_z_sort_mod.o \
auxil/psb_ip_reord_mod.o auxil/psi_serial_mod.o auxil/psb_sort_mod.o: $(BASIC_MODS)


auxil/psb_sort_mod.o: 	auxil/psb_m_hsort_mod.o auxil/psb_m_isort_mod.o \
	auxil/psb_m_msort_mod.o auxil/psb_m_qsort_mod.o \
	auxil/psb_e_hsort_mod.o auxil/psb_e_isort_mod.o \
	auxil/psb_e_msort_mod.o auxil/psb_e_qsort_mod.o \
	auxil/psb_i2_hsort_mod.o auxil/psb_i2_isort_mod.o \
	auxil/psb_i2_msort_mod.o auxil/psb_i2_qsort_mod.o \
	auxil/psb_s_hsort_mod.o auxil/psb_s_isort_mod.o \
	auxil/psb_s_msort_mod.o auxil/psb_s_qsort_mod.o \
	auxil/psb_d_hsort_mod.o auxil/psb_d_isort_mod.o \
	auxil/psb_d_msort_mod.o auxil/psb_d_qsort_mod.o \
	auxil/psb_c_hsort_mod.o auxil/psb_c_isort_mod.o \
	auxil/psb_c_msort_mod.o auxil/psb_c_qsort_mod.o \
	auxil/psb_z_hsort_mod.o auxil/psb_z_isort_mod.o \
	auxil/psb_z_msort_mod.o auxil/psb_z_qsort_mod.o \
	auxil/psb_i2_hsort_x_mod.o \
	auxil/psb_i_hsort_x_mod.o \
	auxil/psb_l_hsort_x_mod.o \
	auxil/psb_s_hsort_x_mod.o \
	auxil/psb_d_hsort_x_mod.o \
	auxil/psb_c_hsort_x_mod.o \
	auxil/psb_z_hsort_x_mod.o \
	auxil/psb_ip_reord_mod.o \
	auxil/psi_serial_mod.o

auxil/psb_m_hsort_mod.o auxil/psb_m_isort_mod.o \
auxil/psb_m_msort_mod.o auxil/psb_m_qsort_mod.o \
auxil/psb_e_hsort_mod.o auxil/psb_e_isort_mod.o \
auxil/psb_e_msort_mod.o auxil/psb_e_qsort_mod.o \
auxil/psb_i2_hsort_mod.o auxil/psb_i2_isort_mod.o \
auxil/psb_i2_msort_mod.o auxil/psb_i2_qsort_mod.o \
auxil/psb_s_hsort_mod.o auxil/psb_s_isort_mod.o \
auxil/psb_s_msort_mod.o auxil/psb_s_qsort_mod.o \
auxil/psb_d_hsort_mod.o auxil/psb_d_isort_mod.o \
auxil/psb_d_msort_mod.o auxil/psb_d_qsort_mod.o \
auxil/psb_c_hsort_mod.o auxil/psb_c_isort_mod.o \
auxil/psb_c_msort_mod.o auxil/psb_c_qsort_mod.o \
auxil/psb_z_hsort_mod.o auxil/psb_z_isort_mod.o \
auxil/psb_z_msort_mod.o auxil/psb_z_qsort_mod.o \
auxil/psb_i2_hsort_x_mod.o \
auxil/psb_i_hsort_x_mod.o \
auxil/psb_l_hsort_x_mod.o \
auxil/psb_s_hsort_x_mod.o \
auxil/psb_d_hsort_x_mod.o \
auxil/psb_c_hsort_x_mod.o \
auxil/psb_z_hsort_x_mod.o \
auxil/psb_i2_ip_reord_mod.o auxil/psb_m_ip_reord_mod.o auxil/psb_e_ip_reord_mod.o \
auxil/psb_s_ip_reord_mod.o auxil/psb_d_ip_reord_mod.o \
auxil/psb_c_ip_reord_mod.o auxil/psb_z_ip_reord_mod.o  : psb_realloc_mod.o  psb_const_mod.o

auxil/psb_i2_hsort_x_mod.o: auxil/psb_m_hsort_mod.o auxil/psb_e_hsort_mod.o auxil/psb_i2_hsort_mod.o
auxil/psb_i_hsort_x_mod.o: auxil/psb_m_hsort_mod.o auxil/psb_e_hsort_mod.o auxil/psb_i2_hsort_mod.o
auxil/psb_l_hsort_x_mod.o: auxil/psb_m_hsort_mod.o auxil/psb_e_hsort_mod.o auxil/psb_i2_hsort_mod.o
auxil/psb_s_hsort_x_mod.o: auxil/psb_s_hsort_mod.o
auxil/psb_d_hsort_x_mod.o: auxil/psb_d_hsort_mod.o
auxil/psb_c_hsort_x_mod.o: auxil/psb_c_hsort_mod.o
auxil/psb_z_hsort_x_mod.o: auxil/psb_z_hsort_mod.o 

auxil/psi_serial_mod.o:  auxil/psi_i2_serial_mod.o auxil/psi_m_serial_mod.o auxil/psi_e_serial_mod.o \
	auxil/psi_s_serial_mod.o auxil/psi_d_serial_mod.o\
	auxil/psi_c_serial_mod.o auxil/psi_z_serial_mod.o \
	auxil/psi_acx_mod.o auxil/psi_alcx_mod.o auxil/psi_lcx_mod.o 

auxil/psi_i2_serial_mod.o auxil/psi_m_serial_mod.o auxil/psi_e_serial_mod.o auxil/psi_s_serial_mod.o auxil/psi_d_serial_mod.o auxil/psi_c_serial_mod.o auxil/psi_z_serial_mod.o: psb_const_mod.o

auxil/psb_ip_reord_mod.o:  auxil/psb_i2_ip_reord_mod.o auxil/psb_m_ip_reord_mod.o auxil/psb_e_ip_reord_mod.o \
	auxil/psb_s_ip_reord_mod.o auxil/psb_d_ip_reord_mod.o \
	auxil/psb_c_ip_reord_mod.o auxil/psb_z_ip_reord_mod.o 

#serial/psb_ld_base_mat_mod.o:  serial/psb_lbase_mat_mod.o
#serial/psb_ld_csc_mat_mod.o serial/psb_ld_csr_mat_mod.o: serial/psb_ld_base_mat_mod.o 

serial/psb_base_mat_mod.o: auxil/psi_serial_mod.o
serial/psb_s_base_mat_mod.o serial/psb_d_base_mat_mod.o serial/psb_c_base_mat_mod.o serial/psb_z_base_mat_mod.o: serial/psb_base_mat_mod.o
#serial/psb_ld_base_mat_mod.o: serial/psb_base_mat_mod.o
serial/psb_s_base_mat_mod.o: serial/psb_s_base_vect_mod.o
serial/psb_d_base_mat_mod.o: serial/psb_d_base_vect_mod.o 
#serial/psb_ld_base_mat_mod.o: serial/psb_d_base_vect_mod.o 
serial/psb_c_base_mat_mod.o: serial/psb_c_base_vect_mod.o
serial/psb_z_base_mat_mod.o: serial/psb_z_base_vect_mod.o
serial/psb_i2_base_vect_mod.o: serial/psb_i_base_vect_mod.o comm/comm_schemes/psb_comm_schemes_mod.o comm/comm_schemes/psb_comm_factory_mod.o
serial/psb_l_base_vect_mod.o: serial/psb_i_base_vect_mod.o comm/comm_schemes/psb_comm_schemes_mod.o comm/comm_schemes/psb_comm_factory_mod.o
serial/psb_d_base_vect_mod.o serial/psb_c_base_vect_mod.o serial/psb_s_base_vect_mod.o serial/psb_z_base_vect_mod.o: serial/psb_i_base_vect_mod.o serial/psb_l_base_vect_mod.o comm/comm_schemes/psb_comm_neighbor_impl_mod.o comm/comm_schemes/psb_comm_schemes_mod.o comm/comm_schemes/psb_comm_factory_mod.o
serial/psb_i_base_vect_mod.o serial/psb_l_base_vect_mod.o serial/psb_c_base_vect_mod.o serial/psb_s_base_vect_mod.o serial/psb_d_base_vect_mod.o serial/psb_z_base_vect_mod.o: auxil/psi_serial_mod.o psb_realloc_mod.o comm/comm_schemes/psb_comm_neighbor_impl_mod.o \
	comm/psb_neighbor_topology_mod.o comm/comm_schemes/psb_comm_schemes_mod.o comm/comm_schemes/psb_comm_factory_mod.o comm/comm_schemes/psb_comm_schemes_mod.o comm/comm_schemes/psb_comm_factory_mod.o
serial/psb_s_mat_mod.o: serial/psb_s_base_mat_mod.o serial/psb_s_csr_mat_mod.o serial/psb_s_csc_mat_mod.o serial/psb_s_vect_mod.o \
	 serial/psb_i_vect_mod.o serial/psb_l_vect_mod.o
serial/psb_d_mat_mod.o: serial/psb_d_base_mat_mod.o serial/psb_d_csr_mat_mod.o serial/psb_d_csc_mat_mod.o serial/psb_d_vect_mod.o \
	 serial/psb_i_vect_mod.o serial/psb_l_vect_mod.o
serial/psb_c_mat_mod.o: serial/psb_c_base_mat_mod.o serial/psb_c_csr_mat_mod.o serial/psb_c_csc_mat_mod.o serial/psb_c_vect_mod.o \
	 serial/psb_i_vect_mod.o serial/psb_l_vect_mod.o
serial/psb_z_mat_mod.o: serial/psb_z_base_mat_mod.o serial/psb_z_csr_mat_mod.o serial/psb_z_csc_mat_mod.o serial/psb_z_vect_mod.o \
	 serial/psb_i_vect_mod.o serial/psb_l_vect_mod.o
serial/psb_s_csc_mat_mod.o serial/psb_s_csr_mat_mod.o serial/psb_ls_csr_mat_mod.o: serial/psb_s_base_mat_mod.o 
serial/psb_d_csc_mat_mod.o serial/psb_d_csr_mat_mod.o serial/psb_ld_csr_mat_mod.o: serial/psb_d_base_mat_mod.o 
serial/psb_c_csc_mat_mod.o serial/psb_c_csr_mat_mod.o serial/psb_lc_csr_mat_mod.o: serial/psb_c_base_mat_mod.o 
serial/psb_z_csc_mat_mod.o serial/psb_z_csr_mat_mod.o serial/psb_lz_csr_mat_mod.o: serial/psb_z_base_mat_mod.o

serial/psb_mat_mod.o: serial/psb_vect_mod.o serial/psb_s_mat_mod.o serial/psb_d_mat_mod.o serial/psb_c_mat_mod.o serial/psb_z_mat_mod.o
serial/psb_serial_mod.o: serial/psb_s_serial_mod.o serial/psb_d_serial_mod.o serial/psb_c_serial_mod.o serial/psb_z_serial_mod.o  auxil/psi_serial_mod.o
serial/psb_i_vect_mod.o: serial/psb_i_base_vect_mod.o
serial/psb_i2_vect_mod.o: serial/psb_i2_base_vect_mod.o serial/psb_i_vect_mod.o
serial/psb_l_vect_mod.o: serial/psb_l_base_vect_mod.o serial/psb_i_vect_mod.o 
serial/psb_s_vect_mod.o: serial/psb_s_base_vect_mod.o serial/psb_i_vect_mod.o
serial/psb_d_vect_mod.o: serial/psb_d_base_vect_mod.o serial/psb_i_vect_mod.o
serial/psb_c_vect_mod.o: serial/psb_c_base_vect_mod.o serial/psb_i_vect_mod.o
serial/psb_z_vect_mod.o: serial/psb_z_base_vect_mod.o serial/psb_i_vect_mod.o
serial/psb_s_serial_mod.o serial/psb_d_serial_mod.o serial/psb_c_serial_mod.o serial/psb_z_serial_mod.o: serial/psb_mat_mod.o auxil/psb_string_mod.o auxil/psb_sort_mod.o auxil/psi_serial_mod.o
serial/psb_vect_mod.o: serial/psb_i2_vect_mod.o  serial/psb_i_vect_mod.o serial/psb_l_vect_mod.o serial/psb_d_vect_mod.o serial/psb_s_vect_mod.o serial/psb_c_vect_mod.o serial/psb_z_vect_mod.o

auxil/psb_s_rb_idx_tree_mod.o: serial/psb_s_csr_mat_mod.o psb_realloc_mod.o
auxil/psb_d_rb_idx_tree_mod.o: serial/psb_d_csr_mat_mod.o psb_realloc_mod.o
auxil/psb_c_rb_idx_tree_mod.o: serial/psb_c_csr_mat_mod.o psb_realloc_mod.o
auxil/psb_z_rb_idx_tree_mod.o: serial/psb_z_csr_mat_mod.o psb_realloc_mod.o
auxil/psb_rb_idx_tree_mod.o: auxil/psb_s_rb_idx_tree_mod.o auxil/psb_d_rb_idx_tree_mod.o auxil/psb_c_rb_idx_tree_mod.o auxil/psb_z_rb_idx_tree_mod.o

error.o psb_realloc_mod.o: psb_error_mod.o 
psb_error_impl.o: psb_penv_mod.o
psb_timers_mod.o: psb_penv_mod.o psb_const_mod.o psb_realloc_mod.o psb_error_mod.o

psb_spmat_type.o: auxil/psb_string_mod.o auxil/psb_sort_mod.o

desc/psb_desc_mod.o: psb_penv_mod.o psb_realloc_mod.o\
	  desc/psb_hash_mod.o desc/psb_hash_map_mod.o desc/psb_list_map_mod.o \
	  desc/psb_repl_map_mod.o desc/psb_gen_block_map_mod.o desc/psb_desc_const_mod.o\
	  desc/psb_indx_map_mod.o serial/psb_i_vect_mod.o

psi_i2_mod.o: desc/psb_desc_mod.o serial/psb_i2_vect_mod.o comm/psi_e_comm_a_mod.o \
	comm/psi_m_comm_a_mod.o comm/psi_i_comm_v_mod.o comm/psi_i2_comm_a_mod.o  comm/psi_i2_comm_v_mod.o 
psi_i_mod.o: desc/psb_desc_mod.o serial/psb_i_vect_mod.o comm/psi_e_comm_a_mod.o \
	comm/psi_m_comm_a_mod.o comm/psi_i_comm_v_mod.o comm/psi_i2_comm_a_mod.o  comm/psi_i2_comm_v_mod.o 
psi_l_mod.o: desc/psb_desc_mod.o serial/psb_l_vect_mod.o comm/psi_e_comm_a_mod.o \
	comm/psi_m_comm_a_mod.o comm/psi_l_comm_v_mod.o comm/psi_i2_comm_a_mod.o  comm/psi_i2_comm_v_mod.o 
psi_s_mod.o: desc/psb_desc_mod.o serial/psb_s_vect_mod.o comm/psi_s_comm_a_mod.o \
	comm/psi_s_comm_v_mod.o
psi_d_mod.o: desc/psb_desc_mod.o serial/psb_d_vect_mod.o comm/psi_d_comm_a_mod.o \
	comm/psi_d_comm_v_mod.o
psi_c_mod.o: desc/psb_desc_mod.o serial/psb_c_vect_mod.o comm/psi_c_comm_a_mod.o \
	comm/psi_c_comm_v_mod.o
psi_z_mod.o: desc/psb_desc_mod.o serial/psb_z_vect_mod.o comm/psi_z_comm_a_mod.o \
	comm/psi_z_comm_v_mod.o
psi_mod.o: psb_penv_mod.o desc/psb_desc_mod.o auxil/psi_serial_mod.o serial/psb_serial_mod.o\
	psi_i2_mod.o psi_i_mod.o psi_l_mod.o psi_s_mod.o psi_d_mod.o psi_c_mod.o psi_z_mod.o

desc/psb_indx_map_mod.o: desc/psb_desc_const_mod.o psb_error_mod.o psb_penv_mod.o psb_realloc_mod.o auxil/psb_sort_mod.o
desc/psb_hash_map_mod.o desc/psb_list_map_mod.o desc/psb_repl_map_mod.o desc/psb_gen_block_map_mod.o:\
    desc/psb_indx_map_mod.o desc/psb_desc_const_mod.o  \
    auxil/psb_sort_mod.o psb_penv_mod.o 
desc/psb_glist_map_mod.o: desc/psb_list_map_mod.o
desc/psb_hash_map_mod.o: desc/psb_hash_mod.o auxil/psb_sort_mod.o psb_timers_mod.o
desc/psb_gen_block_map_mod.o: desc/psb_hash_mod.o
desc/psb_hash_mod.o: psb_cbind_const_mod.o
psb_cbind_const_mod.o: psb_const_mod.o
psb_check_mod.o: desc/psb_desc_mod.o

comm/psb_linmap_mod.o: comm/psb_s_linmap_mod.o comm/psb_d_linmap_mod.o comm/psb_c_linmap_mod.o comm/psb_z_linmap_mod.o 
comm/psb_s_linmap_mod.o: comm/psb_base_linmap_mod.o serial/psb_s_mat_mod.o serial/psb_s_vect_mod.o
comm/psb_d_linmap_mod.o: comm/psb_base_linmap_mod.o serial/psb_d_mat_mod.o serial/psb_d_vect_mod.o
comm/psb_c_linmap_mod.o: comm/psb_base_linmap_mod.o serial/psb_c_mat_mod.o serial/psb_c_vect_mod.o
comm/psb_z_linmap_mod.o: comm/psb_base_linmap_mod.o serial/psb_z_mat_mod.o serial/psb_z_vect_mod.o
comm/psb_base_linmap_mod.o: desc/psb_desc_mod.o serial/psb_serial_mod.o comm/psb_comm_mod.o 
comm/psb_comm_mod.o: desc/psb_desc_mod.o serial/psb_mat_mod.o 
comm/psb_comm_mod.o: comm/psb_i2_comm_mod.o comm/psb_i_comm_mod.o  comm/psb_l_comm_mod.o \
	comm/psb_s_comm_mod.o comm/psb_d_comm_mod.o \
	comm/psb_c_comm_mod.o comm/psb_z_comm_mod.o \
	comm/psb_i2_comm_a_mod.o \
	comm/psb_m_comm_a_mod.o comm/psb_e_comm_a_mod.o \
	comm/psb_s_comm_a_mod.o comm/psb_d_comm_a_mod.o\
	comm/psb_c_comm_a_mod.o comm/psb_z_comm_a_mod.o 

comm/psb_i2_comm_a_mod.o comm/psb_m_comm_a_mod.o comm/psb_e_comm_a_mod.o \
comm/psb_s_comm_a_mod.o comm/psb_d_comm_a_mod.o\
comm/psb_c_comm_a_mod.o comm/psb_z_comm_a_mod.o:  desc/psb_desc_mod.o

comm/psb_i2_comm_mod.o: serial/psb_i2_vect_mod.o desc/psb_desc_mod.o
comm/psb_i_comm_mod.o: serial/psb_i_vect_mod.o desc/psb_desc_mod.o	
comm/psb_l_comm_mod.o: serial/psb_l_vect_mod.o desc/psb_desc_mod.o	
comm/psb_s_comm_mod.o: serial/psb_s_vect_mod.o desc/psb_desc_mod.o serial/psb_mat_mod.o 
comm/psb_d_comm_mod.o: serial/psb_d_vect_mod.o desc/psb_desc_mod.o serial/psb_mat_mod.o 
comm/psb_c_comm_mod.o: serial/psb_c_vect_mod.o desc/psb_desc_mod.o serial/psb_mat_mod.o 
comm/psb_z_comm_mod.o: serial/psb_z_vect_mod.o desc/psb_desc_mod.o serial/psb_mat_mod.o 

comm/psi_i2_comm_v_mod.o:  serial/psb_i2_vect_mod.o comm/psi_i2_comm_a_mod.o \
	comm/psi_m_comm_a_mod.o 
comm/psi_i_comm_v_mod.o:  serial/psb_i_vect_mod.o comm/psi_e_comm_a_mod.o \
	comm/psi_m_comm_a_mod.o 
comm/psi_l_comm_v_mod.o:  serial/psb_l_vect_mod.o comm/psi_e_comm_a_mod.o \
	comm/psi_m_comm_a_mod.o 
comm/psi_s_comm_v_mod.o:  serial/psb_s_vect_mod.o comm/psi_s_comm_a_mod.o 
comm/psi_d_comm_v_mod.o:  serial/psb_d_vect_mod.o comm/psi_d_comm_a_mod.o 
comm/psi_c_comm_v_mod.o:  serial/psb_c_vect_mod.o comm/psi_c_comm_a_mod.o 
comm/psi_z_comm_v_mod.o:  serial/psb_z_vect_mod.o comm/psi_z_comm_a_mod.o 

comm/psi_e_comm_a_mod.o comm/psi_m_comm_a_mod.o comm/psi_i2_comm_a_mod.o \
comm/psi_s_comm_a_mod.o comm/psi_d_comm_a_mod.o \
comm/psi_c_comm_a_mod.o comm/psi_z_comm_a_mod.o:  desc/psb_desc_mod.o

tools/psb_tools_mod.o: tools/psb_cd_tools_mod.o tools/psb_s_tools_mod.o  tools/psb_d_tools_mod.o\
	tools/psb_cd_nest_tools_mod.o \
	tools/psb_s_nest_tools_mod.o tools/psb_d_nest_tools_mod.o \
	tools/psb_c_nest_tools_mod.o tools/psb_z_nest_tools_mod.o \
	tools/psb_i_tools_mod.o tools/psb_l_tools_mod.o \
	tools/psb_c_tools_mod.o  tools/psb_z_tools_mod.o \
	tools/psb_i2_tools_a_mod.o tools/psb_m_tools_a_mod.o tools/psb_e_tools_a_mod.o \
	tools/psb_s_tools_a_mod.o tools/psb_d_tools_a_mod.o\
	tools/psb_c_tools_a_mod.o tools/psb_z_tools_a_mod.o 

tools/psb_cd_nest_tools_mod.o: tools/psb_cd_nest_tools_mod.F90 tools/psb_cd_tools_mod.o desc/psb_desc_nest_mod.o
	$(FC) $(FCOPT) $(FINCLUDES) $(FDEFINES) -c tools/psb_cd_nest_tools_mod.F90 -o tools/psb_cd_nest_tools_mod.o

tools/psb_d_nest_tools_mod.o: tools/psb_d_nest_tools_mod.F90 tools/psb_d_tools_mod.o \
	desc/psb_desc_nest_mod.o serial/psb_d_nest_mat_mod.o
	$(FC) $(FCOPT) $(FINCLUDES) $(FDEFINES) -c tools/psb_d_nest_tools_mod.F90 -o tools/psb_d_nest_tools_mod.o

tools/psb_d_nest_builder_mod.o: tools/psb_d_nest_builder_mod.F90 tools/psb_cd_tools_mod.o \
	tools/psb_cd_nest_tools_mod.o \
	tools/psb_s_nest_tools_mod.o tools/psb_d_nest_tools_mod.o \
	tools/psb_c_nest_tools_mod.o tools/psb_z_nest_tools_mod.o \
	serial/psb_d_nest_base_mat_mod.o serial/psb_d_nest_mat_mod.o desc/psb_desc_nest_mod.o
	$(FC) $(FCOPT) $(FINCLUDES) $(FDEFINES) -c tools/psb_d_nest_builder_mod.F90 -o tools/psb_d_nest_builder_mod.o

tools/psb_s_nest_tools_mod.o: tools/psb_s_nest_tools_mod.F90 tools/psb_s_tools_mod.o \
	desc/psb_desc_nest_mod.o serial/psb_s_nest_mat_mod.o
	$(FC) $(FCOPT) $(FINCLUDES) $(FDEFINES) -c tools/psb_s_nest_tools_mod.F90 -o tools/psb_s_nest_tools_mod.o

tools/psb_s_nest_builder_mod.o: tools/psb_s_nest_builder_mod.F90 tools/psb_cd_tools_mod.o \
	tools/psb_cd_nest_tools_mod.o tools/psb_s_nest_tools_mod.o \
	serial/psb_s_nest_base_mat_mod.o serial/psb_s_nest_mat_mod.o desc/psb_desc_nest_mod.o
	$(FC) $(FCOPT) $(FINCLUDES) $(FDEFINES) -c tools/psb_s_nest_builder_mod.F90 -o tools/psb_s_nest_builder_mod.o

tools/psb_c_nest_tools_mod.o: tools/psb_c_nest_tools_mod.F90 tools/psb_c_tools_mod.o \
	desc/psb_desc_nest_mod.o serial/psb_c_nest_mat_mod.o
	$(FC) $(FCOPT) $(FINCLUDES) $(FDEFINES) -c tools/psb_c_nest_tools_mod.F90 -o tools/psb_c_nest_tools_mod.o

tools/psb_c_nest_builder_mod.o: tools/psb_c_nest_builder_mod.F90 tools/psb_cd_tools_mod.o \
	tools/psb_cd_nest_tools_mod.o tools/psb_c_nest_tools_mod.o \
	serial/psb_c_nest_base_mat_mod.o serial/psb_c_nest_mat_mod.o desc/psb_desc_nest_mod.o
	$(FC) $(FCOPT) $(FINCLUDES) $(FDEFINES) -c tools/psb_c_nest_builder_mod.F90 -o tools/psb_c_nest_builder_mod.o

tools/psb_z_nest_tools_mod.o: tools/psb_z_nest_tools_mod.F90 tools/psb_z_tools_mod.o \
	desc/psb_desc_nest_mod.o serial/psb_z_nest_mat_mod.o
	$(FC) $(FCOPT) $(FINCLUDES) $(FDEFINES) -c tools/psb_z_nest_tools_mod.F90 -o tools/psb_z_nest_tools_mod.o

tools/psb_z_nest_builder_mod.o: tools/psb_z_nest_builder_mod.F90 tools/psb_cd_tools_mod.o \
	tools/psb_cd_nest_tools_mod.o tools/psb_z_nest_tools_mod.o \
	serial/psb_z_nest_base_mat_mod.o serial/psb_z_nest_mat_mod.o desc/psb_desc_nest_mod.o
	$(FC) $(FCOPT) $(FINCLUDES) $(FDEFINES) -c tools/psb_z_nest_builder_mod.F90 -o tools/psb_z_nest_builder_mod.o

tools/psb_cd_tools_mod.o tools/psb_i_tools_mod.o tools/psb_l_tools_mod.o \
tools/psb_s_tools_mod.o tools/psb_d_tools_mod.o \
tools/psb_c_tools_mod.o tools/psb_z_tools_mod.o	\
tools/psb_i2_tools_a_mod.o tools/psb_m_tools_a_mod.o tools/psb_e_tools_a_mod.o \
tools/psb_s_tools_a_mod.o tools/psb_d_tools_a_mod.o\
tools/psb_c_tools_a_mod.o tools/psb_z_tools_a_mod.o: desc/psb_desc_mod.o psi_mod.o  serial/psb_mat_mod.o

tools/psb_i_tools_mod.o: serial/psb_i_vect_mod.o tools/psb_m_tools_a_mod.o tools/psb_e_tools_a_mod.o
tools/psb_l_tools_mod.o: serial/psb_l_vect_mod.o  tools/psb_m_tools_a_mod.o tools/psb_e_tools_a_mod.o	
tools/psb_s_tools_mod.o: serial/psb_s_vect_mod.o comm/psb_s_linmap_mod.o 
tools/psb_d_tools_mod.o: serial/psb_d_vect_mod.o comm/psb_d_linmap_mod.o 
tools/psb_c_tools_mod.o: serial/psb_c_vect_mod.o comm/psb_c_linmap_mod.o 
tools/psb_z_tools_mod.o: serial/psb_z_vect_mod.o comm/psb_z_linmap_mod.o 

psblas/psb_s_psblas_mod.o: serial/psb_s_vect_mod.o serial/psb_s_mat_mod.o
psblas/psb_d_psblas_mod.o: serial/psb_d_vect_mod.o serial/psb_d_mat_mod.o
psblas/psb_c_psblas_mod.o: serial/psb_c_vect_mod.o serial/psb_c_mat_mod.o
psblas/psb_z_psblas_mod.o: serial/psb_z_vect_mod.o serial/psb_z_mat_mod.o
psblas/psb_psblas_mod.o: psblas/psb_s_psblas_mod.o psblas/psb_c_psblas_mod.o  psblas/psb_d_psblas_mod.o psblas/psb_z_psblas_mod.o
psblas/psb_s_psblas_mod.o psblas/psb_c_psblas_mod.o psblas/psb_d_psblas_mod.o psblas/psb_z_psblas_mod.o: serial/psb_mat_mod.o desc/psb_desc_mod.o

# --- nested mat/desc dependencies (MATNEST) ---
serial/psb_s_nest_mat_mod.o: serial/psb_s_mat_mod.o
serial/psb_s_nest_base_mat_mod.o: serial/psb_s_nest_mat_mod.o desc/psb_desc_nest_mod.o serial/psb_s_base_mat_mod.o serial/psb_s_mat_mod.o desc/psb_desc_mod.o \
	serial/psb_i_vect_mod.o serial/psb_s_base_vect_mod.o
psb_s_nest_mod.o: \
	desc/psb_desc_nest_mod.o \
	serial/psb_s_nest_mat_mod.o \
	serial/psb_s_nest_base_mat_mod.o \
	tools/psb_cd_nest_tools_mod.o \
	tools/psb_s_nest_tools_mod.o \
	tools/psb_s_nest_builder_mod.o
serial/psb_c_nest_mat_mod.o: serial/psb_c_mat_mod.o
serial/psb_c_nest_base_mat_mod.o: serial/psb_c_nest_mat_mod.o desc/psb_desc_nest_mod.o serial/psb_c_base_mat_mod.o serial/psb_c_mat_mod.o desc/psb_desc_mod.o \
	serial/psb_i_vect_mod.o serial/psb_c_base_vect_mod.o
psb_c_nest_mod.o: \
	desc/psb_desc_nest_mod.o \
	serial/psb_c_nest_mat_mod.o \
	serial/psb_c_nest_base_mat_mod.o \
	tools/psb_cd_nest_tools_mod.o \
	tools/psb_c_nest_tools_mod.o \
	tools/psb_c_nest_builder_mod.o
serial/psb_z_nest_mat_mod.o: serial/psb_z_mat_mod.o
serial/psb_z_nest_base_mat_mod.o: serial/psb_z_nest_mat_mod.o desc/psb_desc_nest_mod.o serial/psb_z_base_mat_mod.o serial/psb_z_mat_mod.o desc/psb_desc_mod.o \
	serial/psb_i_vect_mod.o serial/psb_z_base_vect_mod.o
psb_z_nest_mod.o: \
	desc/psb_desc_nest_mod.o \
	serial/psb_z_nest_mat_mod.o \
	serial/psb_z_nest_base_mat_mod.o \
	tools/psb_cd_nest_tools_mod.o \
	tools/psb_z_nest_tools_mod.o \
	tools/psb_z_nest_builder_mod.o
desc/psb_desc_nest_mod.o: desc/psb_desc_mod.o
serial/psb_d_nest_mat_mod.o: serial/psb_d_mat_mod.o
serial/psb_d_nest_base_mat_mod.o: serial/psb_d_nest_mat_mod.o desc/psb_desc_nest_mod.o serial/psb_d_base_mat_mod.o serial/psb_d_mat_mod.o desc/psb_desc_mod.o \
	serial/psb_i_vect_mod.o serial/psb_d_base_vect_mod.o
psb_d_nest_mod.o: \
	desc/psb_desc_nest_mod.o \
	serial/psb_d_nest_mat_mod.o \
	serial/psb_d_nest_base_mat_mod.o \
	tools/psb_cd_nest_tools_mod.o \
	tools/psb_d_nest_tools_mod.o \
	tools/psb_d_nest_builder_mod.o

psb_base_mod.o: $(MODULES)

penv/psi_penv_mod.o: penv/psi_penv_mod.F90 psb_const_mod.o serial/psb_vect_mod.o serial/psb_mat_mod.o desc/psb_desc_const_mod.o
	$(FC)   $(FINCLUDES) $(FDEFINES) $(FCOPT) $(EXTRA_OPT) -c $< -o $@

psb_penv_mod.o: psb_penv_mod.F90 $(COMMINT) $(BASIC_MODS)
	$(FC)   $(FINCLUDES) $(FDEFINES) $(FCOPT) $(EXTRA_OPT) -c $< -o $@

#penv/psi_comm_buffers_mod.o: penv/psi_comm_buffers_mod.F90 $(BASIC_MODS)
#	$(FC)   $(FINCLUDES) $(FDEFINES) $(FCOPT) $(EXTRA_OPT) -c $< -o $@

penv/psi_p2p_mod.o: penv/psi_p2p_mod.F90 $(BASIC_MODS) 
	$(FC)   $(FINCLUDES) $(FDEFINES) $(FCOPT) $(EXTRA_OPT) -c $< -o $@

penv/psi_collective_mod.o: penv/psi_collective_mod.F90 $(BASIC_MODS)
	$(FC)   $(FINCLUDES) $(FDEFINES) $(FCOPT) $(EXTRA_OPT) -c $< -o $@

clean:
	/bin/rm -f $(MODULES) $(OBJS) $(MPFOBJS) *$(.mod) *.smod $(MODSTAMP)

veryclean: clean
	/bin/rm -f *.h
