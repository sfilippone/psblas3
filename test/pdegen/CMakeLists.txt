cmake_minimum_required(VERSION 3.10)
project(pargen Fortran)

# Check for the installation path for psblas
if(NOT DEFINED PSBLAS_INSTALL_DIR)
    message(FATAL_ERROR "Please specify the path to the psblas installation directory using -DPSBLAS_INSTALL_DIR=<path>")
endif()

# Set the include and library directories based on the provided path
set(INSTALLDIR "${PSBLAS_INSTALL_DIR}")
set(INCDIR "${INSTALLDIR}/include")
set(MODDIR "${INSTALLDIR}/modules")
set(LIBDIR "${INSTALLDIR}/lib")

# CUDA toolkit discovery can look up Threads while loading psblas.
include(CheckLanguage)
check_language(CXX)
if(CMAKE_CXX_COMPILER)
    enable_language(CXX)
endif()
find_package(MPI REQUIRED COMPONENTS Fortran)
find_package(psblas REQUIRED PATHS ${INSTALLDIR})

# Optional directory of external libraries needed at link time
# (e.g. -DEXTLIBDIR=<path>); empty by default
set(EXTLIBDIR "" CACHE PATH "Optional directory of external libraries needed at link time")
if(EXTLIBDIR)
  link_directories(${EXTLIBDIR})
endif()

# Include directories for the Fortran compiler
include_directories(${INCDIR} ${MODDIR})

# Define executable directory
set(EXEDIR "${CMAKE_CURRENT_SOURCE_DIR}/runs")

# Ensure the executable directory exists
file(MAKE_DIRECTORY ${EXEDIR})

# Build the scalar and block drivers in both real precisions
foreach(target psb_d_pde3d psb_s_pde3d psb_d_pde2d psb_s_pde2d
               psb_d_pde3d_block psb_s_pde3d_block psb_d_pde2d_block psb_s_pde2d_block)
    add_executable(${target} ${target}.F90)
    target_link_libraries(${target} PRIVATE psblas::util psblas::linsolve psblas::prec psblas::ext psblas::base MPI::MPI_Fortran)
    if(TARGET psblas::cuda)
        target_compile_definitions(${target} PRIVATE PSB_HAVE_CUDA)
        target_link_libraries(${target} PRIVATE psblas::cuda)
    endif()
    set_target_properties(${target} PROPERTIES LINKER_LANGUAGE Fortran RUNTIME_OUTPUT_DIRECTORY ${EXEDIR})
endforeach()

