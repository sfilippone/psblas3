cmake_minimum_required(VERSION 3.11)
project(psb_lyapunov_samples LANGUAGES Fortran)

find_package(MPI REQUIRED COMPONENTS Fortran)
find_package(psblas CONFIG REQUIRED HINTS "${PSBLAS_INSTALL_DIR}")

enable_testing()

set(EXEDIR "${CMAKE_CURRENT_BINARY_DIR}/runs")
file(MAKE_DIRECTORY "${EXEDIR}")
foreach(kind IN ITEMS lyapunov lyapunov_block)
  foreach(d IN ITEMS 2 3)
    configure_file("runs/psb_${kind}${d}d.inp" "${EXEDIR}/psb_${kind}${d}d.inp" COPYONLY)
  endforeach()
  foreach(arith IN ITEMS s d c z)
    set(sample "psb_${arith}${kind}_sample")
    add_executable(${sample} "${sample}.f90")
    target_link_libraries(${sample} PRIVATE psblas::krylov MPI::MPI_Fortran)
    set_target_properties(${sample} PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${EXEDIR}")
    foreach(d IN ITEMS 2 3)
      add_test(NAME "${sample}_${d}d"
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
          $<TARGET_FILE:${sample}> ${MPIEXEC_POSTFLAGS}
          "psb_${kind}${d}d.inp")
      set_tests_properties("${sample}_${d}d" PROPERTIES WORKING_DIRECTORY "${EXEDIR}")
    endforeach()
  endforeach()
endforeach()
