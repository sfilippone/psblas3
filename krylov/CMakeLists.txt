add_library(krylov STATIC
  psb_skrylov_mod.f90
  psb_dkrylov_mod.f90
  psb_ckrylov_mod.f90
  psb_zkrylov_mod.f90
  psb_krylov_mod.f90
  impl/psb_skrylov_impl.f90
  impl/psb_dkrylov_impl.f90
  impl/psb_ckrylov_impl.f90
  impl/psb_zkrylov_impl.f90
  impl/psb_sblockkrylov_impl.f90
  impl/psb_dblockkrylov_impl.f90
  impl/psb_cblockkrylov_impl.f90
  impl/psb_zblockkrylov_impl.f90
  impl/psb_sextended_krylov_impl.f90
  impl/psb_dextended_krylov_impl.f90
  impl/psb_cextended_krylov_impl.f90
  impl/psb_zextended_krylov_impl.f90
  impl/psb_sextended_blockkrylov_impl.f90
  impl/psb_dextended_blockkrylov_impl.f90
  impl/psb_cextended_blockkrylov_impl.f90
  impl/psb_zextended_blockkrylov_impl.f90
  psb_smex_mod.f90
  psb_dmex_mod.f90
  psb_cmex_mod.f90
  psb_zmex_mod.f90
  psb_mex_mod.f90
  impl/psb_smex_impl.f90
  impl/psb_dmex_impl.f90
  impl/psb_cmex_impl.f90
  impl/psb_zmex_impl.f90
  impl/psb_sblockmex_impl.f90
  impl/psb_dblockmex_impl.f90
  impl/psb_cblockmex_impl.f90
  impl/psb_zblockmex_impl.f90
  impl/psb_sextended_mex_impl.f90
  impl/psb_dextended_mex_impl.f90
  impl/psb_cextended_mex_impl.f90
  impl/psb_zextended_mex_impl.f90
  impl/psb_sblockextended_mex_impl.f90
  impl/psb_dblockextended_mex_impl.f90
  impl/psb_cblockextended_mex_impl.f90
  impl/psb_zblockextended_mex_impl.f90
)
set_target_properties(krylov PROPERTIES
  OUTPUT_NAME psb_krylov
  POSITION_INDEPENDENT_CODE TRUE
)
target_link_libraries(krylov PUBLIC linsolve)

# Make the linsolve library available before Krylov compilation starts.
add_custom_target(krylov_linsolve_archive DEPENDS "$<TARGET_FILE:linsolve>")
add_dependencies(krylov_linsolve_archive linsolve)
add_dependencies(krylov krylov_linsolve_archive)
