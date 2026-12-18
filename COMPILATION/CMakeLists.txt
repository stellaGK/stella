
############################################################
#  Create the internal library <libstella>
############################################################

cmake_minimum_required(VERSION 3.16)
# The project itself is Fortran-only. C is enabled by the blocks that need it:
# the LAPACK block below (CMake's FindBLAS requires C/CXX to detect Intel MKL)
# and the NetCDF block (its HDF5 dependency needs a C compiler for the
# capability test). With the default NetCDF+LAPACK build a C compiler is
# therefore required at configure time.
project(stella
  VERSION 0.3
  LANGUAGES Fortran)

# Cmake files
set(CMAKE_MODULE_PATH
"${CMAKE_SOURCE_DIR}/COMPILATION/cmake" 
${CMAKE_MODULE_PATH})

# Sets default build type to RelWithDebInfo
include(BuildType)

############################################################
#  Create some options for the compilation
############################################################

# Build options
option(STELLA_ENABLE_FFT "Enable FFTs" ON)
option(STELLA_ENABLE_NETCDF "Enable NetCDF" ON)
# Link against the GVEC library so a GVEC state file can be read directly,
# without the gvec_to_stella.py pre-processing step. OFF by default so stella
# still builds anywhere GVEC is not installed; the netCDF path is unaffected.
option(STELLA_ENABLE_GVEC "Enable direct reading of GVEC state files" OFF)
set(GVEC_ROOT "" CACHE PATH "Path to a GVEC build directory containing lib/libGVEC.a and include/")
option(STELLA_ENABLE_DOUBLE "Promotes precisions of real and complex to double" ON)
option(STELLA_ENABLE_PETSC "Enable PETSc" OFF)
option(STELLA_ENABLE_OPENMP "Enable OpenMP" ON)
option(STELLA_ENABLE_PLASMA "Use the PLASMA linear algebra library for the LU routines, see COMPILATION/cmake/StellaPlasma.cmake" ON)
option(STELLA_ENABLE_NESMIK "Build region_timer against the nesmik profiling library (https://gitlab.pm.bsc.es/beppp/nesmik), found via $NESMIK_HOME" OFF)

# Options for utils internal library
option(STELLA_ENABLE_LOCAL_SPFUNC "Enable local special functions" OFF)
option(STELLA_ENABLE_NAGLIB "Use the NAG library" OFF)
option(STELLA_ENABLE_POSIX "Enable POSIX functions for command line functionality" OFF)
option(STELLA_ENABLE_RANDOM_MT "Enable Mersenne-Twister rng (not recommended)" OFF)
option(STELLA_ENABLE_F200X "Enable use of F2003/F2008 functionality" ON)

# Options for testing
option(STELLA_ENABLE_TESTS "Enable pFUnit-based tests" OFF)
option(STELLA_DOWNLOAD_PFUNIT "Download and compile pFUnit at configure time" ON)
option(STELLA_UPDATE_GIT_SUBMODULES "Check submodules are up-to-date during build" ON)

############################################################
# Define the source files for stella
############################################################

# Sources that don't need preprocessing
set(STELLA_SOURCES_f90
  ../STELLA_CODE/init_stella.f90
  ../STELLA_CODE/arrays/arrays.f90
  ../STELLA_CODE/arrays/arrays_distribution_function.f90
  ../STELLA_CODE/arrays/arrays_fields.f90
  ../STELLA_CODE/arrays/arrays_gyro_averages.f90
  ../STELLA_CODE/arrays/initialise_arrays.f90
  ../STELLA_CODE/arrays/initialise_distribution_function.f90
  ../STELLA_CODE/calculations/calculations_add_explicit_terms.f90
  ../STELLA_CODE/calculations/calculations_checksum.f90
  ../STELLA_CODE/calculations/calculations_finite_differences.f90
  ../STELLA_CODE/calculations/calculations_gyro_averages.f90
  ../STELLA_CODE/calculations/calculations_kxky_derivatives.f90
  ../STELLA_CODE/calculations/calculations_kxky.f90
  ../STELLA_CODE/calculations/calculations_timestep.f90
  ../STELLA_CODE/calculations/calculations_tofrom_ghf.f90
  ../STELLA_CODE/calculations/calculations_transforms.f90
  ../STELLA_CODE/calculations/calculations_velocity_integrals.f90
  ../STELLA_CODE/calculations/calculations_volume_averages.f90
  ../STELLA_CODE/diagnostics/diagnostics_distribution.f90
  ../STELLA_CODE/diagnostics/diagnostics_fluxes_fluxtube.f90
  ../STELLA_CODE/diagnostics/diagnostics_fluxes_fullfluxsurface.f90 
  ../STELLA_CODE/diagnostics/diagnostics_fluxes_radialvariation.f90
  ../STELLA_CODE/diagnostics/diagnostics_fluxes.f90
  ../STELLA_CODE/diagnostics/diagnostics_stresses.f90
  ../STELLA_CODE/diagnostics/diagnostics_moments.f90
  ../STELLA_CODE/diagnostics/diagnostics_omega.f90
  ../STELLA_CODE/diagnostics/diagnostics_potential.f90
  ../STELLA_CODE/diagnostics/diagnostics_write_radial_grid.f90
  ../STELLA_CODE/diagnostics/diagnostics.f90
  ../STELLA_CODE/dissipation/collisions_dougherty.f90
  ../STELLA_CODE/dissipation/collisions_fokkerplanck.f90
  ../STELLA_CODE/dissipation/dissipation_and_collisions.f90
  ../STELLA_CODE/dissipation/dissipation_hyper.f90
  ../STELLA_CODE/geometry/geometry_inputprofiles_interface.f90
  ../STELLA_CODE/geometry/geometry_miller.f90
  ../STELLA_CODE/geometry/geometry_vmec_read_netCDF_file.f90
  ../STELLA_CODE/geometry/geometry_vmec.f90
  ../STELLA_CODE/geometry/geometry_gvec.f90
  ../STELLA_CODE/geometry/geometry_zpinch.f90
  ../STELLA_CODE/geometry/geometry_slab.f90
  ../STELLA_CODE/geometry/geometry.f90
  ../STELLA_CODE/grids/grids_extended_zgrid.f90
  ../STELLA_CODE/grids/grids_kxky.f90
  ../STELLA_CODE/grids/grids_species.f90
  ../STELLA_CODE/grids/grids_species_from_euterpe.f90
  ../STELLA_CODE/grids/grids_time.f90
  ../STELLA_CODE/grids/grids_velocity.f90
  ../STELLA_CODE/grids/grids_z.f90
  ../STELLA_CODE/field_equations/field_equations.f90
  ../STELLA_CODE/field_equations/field_equations_collisions.f90
  ../STELLA_CODE/field_equations/field_equations_electromagnetic.f90
  ../STELLA_CODE/field_equations/field_equations_fluxtube.f90
  ../STELLA_CODE/field_equations/field_equations_fullfluxsurface.f90
  ../STELLA_CODE/gyrokinetic_equation/gk_drive.f90
  ../STELLA_CODE/gyrokinetic_equation/gk_ffs_solve.f90
  ../STELLA_CODE/gyrokinetic_equation/gk_flow_shear.f90
  ../STELLA_CODE/gyrokinetic_equation/gk_implicit_terms.f90
  ../STELLA_CODE/gyrokinetic_equation/gk_magnetic_drift.f90
  ../STELLA_CODE/gyrokinetic_equation/gk_mirror.f90
  ../STELLA_CODE/gyrokinetic_equation/gk_ExB_nonlinearity.f90
  ../STELLA_CODE/gyrokinetic_equation/gk_parallel_nonlinearity.f90
  ../STELLA_CODE/gyrokinetic_equation/gk_parallel_streaming.f90
  ../STELLA_CODE/gyrokinetic_equation/gyrokinetic_equation_explicit.f90
  ../STELLA_CODE/gyrokinetic_equation/gyrokinetic_equation_implicit.f90
  ../STELLA_CODE/gyrokinetic_equation/gyrokinetic_equation_initialisation.f90
  ../STELLA_CODE/neoclassical/neoclassical_terms.f90
  ../STELLA_CODE/parameters/debug_flags.f90
  ../STELLA_CODE/parameters/parameters_diagnostics.f90
  ../STELLA_CODE/parameters/parameters_multibox.f90
  ../STELLA_CODE/parameters/parameters_numerical.f90
  ../STELLA_CODE/parameters/parameters_physics.f90
  ../STELLA_CODE/parallelisation/redistribute.f90
  ../STELLA_CODE/parallelisation/initialise_redistribute.f90
  ../STELLA_CODE/parallelisation/common_types.f90
  ../STELLA_CODE/parallelisation/parallelisation_layouts.f90
  ../STELLA_CODE/parallelisation/timers.f90
  ../STELLA_CODE/radial_variation/multibox.f90
  ../STELLA_CODE/radial_variation/gk_radial_variation.f90
  ../STELLA_CODE/read_namelists_from_input_file/namelist_debug.f90
  ../STELLA_CODE/read_namelists_from_input_file/namelist_diagnostics.f90
  ../STELLA_CODE/read_namelists_from_input_file/namelist_dissipation.f90
  ../STELLA_CODE/read_namelists_from_input_file/namelist_flow_shear.f90
  ../STELLA_CODE/read_namelists_from_input_file/namelist_geometry.f90
  ../STELLA_CODE/read_namelists_from_input_file/namelist_initialise_distribution_function.f90
  ../STELLA_CODE/read_namelists_from_input_file/namelist_kxky_grid.f90
  ../STELLA_CODE/read_namelists_from_input_file/namelist_neoclassical_input.f90
  ../STELLA_CODE/read_namelists_from_input_file/namelist_numerical_parameters.f90
  ../STELLA_CODE/read_namelists_from_input_file/namelist_parallelisation.f90
  ../STELLA_CODE/read_namelists_from_input_file/namelist_physics_parameters.f90
  ../STELLA_CODE/read_namelists_from_input_file/namelist_radial_variation.f90
  ../STELLA_CODE/read_namelists_from_input_file/namelist_species.f90
  ../STELLA_CODE/read_namelists_from_input_file/namelist_velocity_grids.f90
  ../STELLA_CODE/read_namelists_from_input_file/namelist_z_grid.f90
  ../STELLA_CODE/utils/define.inc
)

# Sources that _do_ need preprocessing (because they have MPI flags, ...)
set(STELLA_SOURCES_fpp
  ../STELLA_CODE/diagnostics/write_diagnostics_to_netcdf.fpp
  ../STELLA_CODE/diagnostics/save_stella_for_restart.fpp
  ../STELLA_CODE/diagnostics/save_stella_for_restart_parallel_netcdf.fpp
  ../STELLA_CODE/gyrokinetic_equation/response_matrix.fpp
  ../STELLA_CODE/field_equations/field_equations_radialvariation.fpp
  ../STELLA_CODE/radial_variation/gk_sources.fpp
  ../STELLA_CODE/neoclassical/sfincs_interface.fpp
  ../STELLA_CODE/geometry/geometry_gvec_read_netCDF_file.fpp
  ../STELLA_CODE/geometry/geometry_gvec_evaluate.fpp
)

set_source_files_properties(${STELLA_SOURCES_fpp} PROPERTIES
  Fortran_PREPROCESS ON
  )

# Internal library <libstella> that we can link tests against
add_library(libstella OBJECT
  ${STELLA_SOURCES_f90}
  ${STELLA_SOURCES_fpp}
  )

# Location of built and installed .mod files
set(libstella_module_directory ${CMAKE_CURRENT_BINARY_DIR}/mod)
set(libstella_module_install_directory "${CMAKE_INSTALL_INCLUDEDIR}" CACHE STRING
  "Fortran module installation directory")

# Make sure all source files are compiled in free-format
set_target_properties(libstella PROPERTIES
  Fortran_FORMAT FREE
  Fortran_MODULE_DIRECTORY ${libstella_module_directory}
  )

# Specifies include directories to use when compiling a given target
target_include_directories(libstella PUBLIC
  $<BUILD_INTERFACE:${libstella_module_directory}>
  $<INSTALL_INTERFACE:${libstella_module_install_directory}>
  )

# Don't worry about line length
target_compile_options(libstella PRIVATE
  $<$<Fortran_COMPILER_ID:GNU>:-ffree-line-length-none>
  )

# Main executable
add_executable(stella
  ../STELLA_CODE/stella.f90
  )

# Use <libstella> when linking the <stella> target
target_link_libraries(stella PRIVATE libstella)

# The include.inc file is located in EXTERNALS/utils/
include_directories("${CMAKE_SOURCE_DIR}/STELLA_CODE/utils")

# When target `stella` is built, a symlink will be created
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
add_custom_command(TARGET stella POST_BUILD
    COMMAND echo Create symbolic link to stella in the directory above COMPILATION/build_cmake
    COMMAND ${CMAKE_COMMAND} -E create_symlink ${CMAKE_CURRENT_BINARY_DIR}/stella ${CMAKE_CURRENT_BINARY_DIR}/../../stella
    DEPENDS stella
    VERBATIM ON
)
add_custom_command(TARGET stella POST_BUILD
    COMMAND echo Create symbolic link to stella in the directory above COMPILATION
    COMMAND ${CMAKE_COMMAND} -E create_symlink ${CMAKE_CURRENT_BINARY_DIR}/stella ${CMAKE_CURRENT_BINARY_DIR}/../../../stella
    DEPENDS stella
    VERBATIM ON
)

############################################################
# Dependencies and build options
############################################################

# Adapted from https://cliutils.gitlab.io/modern-cmake/chapters/projects/submodule.html
# Update submodules as needed
if(STELLA_UPDATE_GIT_SUBMODULES)
  find_package(Git QUIET)
  if(GIT_FOUND AND EXISTS "${PROJECT_SOURCE_DIR}/.git")
    message(STATUS "Submodule update")
    execute_process(COMMAND ${GIT_EXECUTABLE} -c submodule.recurse=false submodule update --init --recursive
      WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
      RESULT_VARIABLE GIT_SUBMOD_RESULT)
    if(NOT GIT_SUBMOD_RESULT EQUAL "0")
      message(FATAL_ERROR "git submodule update --init failed with ${GIT_SUBMOD_RESULT}, please checkout submodules")
    endif()
  endif()
endif()

# This might not be entirely sensible, but helps CMake to find the
# correct MPI, workaround for https://gitlab.kitware.com/cmake/cmake/issues/18895
find_program(MPIEXEC_EXECUTABLE NAMES mpiexec mpirun)
find_package(MPI REQUIRED)
target_link_libraries(libstella PUBLIC MPI::MPI_Fortran)
target_compile_definitions(libstella PUBLIC MPI)

############################################################
# Toggle the options defined at the start of this script
############################################################

# LAPACK is always needed, for the LU routines (utils/linear_solve and utils/banded_lu)
if (NOT CMAKE_SYSTEM_NAME STREQUAL "CrayLinuxEnvironment")
  # CMake's FindBLAS requires C/CXX to detect Intel MKL.
  enable_language(C)
  find_package(LAPACK REQUIRED)
  target_link_libraries(libstella PUBLIC "${LAPACK_LIBRARIES}")
endif()
target_compile_definitions(libstella PUBLIC LAPACK)

if (STELLA_ENABLE_PLASMA)
  include(StellaPlasma)
  target_link_libraries(libstella PUBLIC ${STELLA_PLASMA_LIBRARIES})
  target_compile_definitions(libstella PUBLIC PLASMA)
endif()

if (STELLA_ENABLE_FFT)
  if (STELLA_ENABLE_DOUBLE)
    set(_fftw_component DOUBLE_LIB)
    set(_fftw_lib FFTW::Double)
  else()
    set(_fftw_component FLOAT_LIB)
    set(_fftw_lib FFTW::Float)
  endif()
  find_package(FFTW REQUIRED COMPONENTS ${_fftw_component})
  target_link_libraries(libstella PUBLIC ${_fftw_lib})
  target_compile_definitions(libstella PUBLIC FFT=_FFTW3_)
else()
  message(WARNING "STELLA_ENABLE_FFT is off -- Be sure that nonlinear run makes no sense")
endif()

if (STELLA_ENABLE_NETCDF)

  # As the netcdf installed in the Mac GitHub runners itself depends on HDF5
  # and HDF5 needs to check for the existence of threads, we need to enable a basic systems language like C/C++
  # These lines are only needed for Mac systems on Github since January 2025
  # For some reason CMake could not find the hdf5 libraries anymore after a Github update
  enable_language(C)
  find_package(netCDFFortran REQUIRED)
  add_subdirectory(../EXTERNALS/neasyf ${CMAKE_CURRENT_BINARY_DIR}/EXTERNALS/neasyf)
  target_link_libraries(libstella PUBLIC netCDF::netcdff neasyf::neasyf)
  target_compile_definitions(libstella PUBLIC NETCDF=_DEFAULT_)
endif()

if (STELLA_ENABLE_GVEC)
  # GVEC must have been built with -DCOMPILE_GVEC_TO_GENE=ON, which adds the
  # gyrokinetic interface (MODgvec_gvec_to_gene) to libGVEC.
  if (NOT GVEC_ROOT)
    message(FATAL_ERROR
      "STELLA_ENABLE_GVEC=ON requires -DGVEC_ROOT=<gvec build dir> "
      "(the directory holding lib/libGVEC.a and include/).")
  endif()
  find_library(GVEC_LIBRARY NAMES GVEC gvec HINTS ${GVEC_ROOT}/lib REQUIRED)
  if (NOT EXISTS ${GVEC_ROOT}/include/modgvec_gvec_to_gene.mod)
    message(FATAL_ERROR
      "${GVEC_ROOT}/include/modgvec_gvec_to_gene.mod not found -- rebuild GVEC "
      "with -DCOMPILE_GVEC_TO_GENE=ON.")
  endif()
  find_package(BLAS REQUIRED)
  find_package(LAPACK REQUIRED)
  # Only the Fortran component: GVEC is built with OpenMP, but requiring the C
  # component fails on macOS where Apple clang ships without it.
  find_package(OpenMP REQUIRED COMPONENTS Fortran)
  target_include_directories(libstella PUBLIC ${GVEC_ROOT}/include)
  target_link_libraries(libstella PUBLIC ${GVEC_LIBRARY} ${LAPACK_LIBRARIES}
                        ${BLAS_LIBRARIES} OpenMP::OpenMP_Fortran ${CMAKE_DL_LIBS})
  target_compile_definitions(libstella PUBLIC GVEC=_DEFAULT_)
  message(STATUS "  GVEC direct reading    : ON (${GVEC_LIBRARY})")
endif()

if (STELLA_ENABLE_DOUBLE)
  target_compile_options(libstella PUBLIC
    $<$<Fortran_COMPILER_ID:GNU>:
      -fdefault-real-8 -fdefault-double-8 >
    $<$<Fortran_COMPILER_ID:Intel>:
      -r8 >
    $<$<Fortran_COMPILER_ID:IntelLLVM>:
      -r8 >
    $<$<Fortran_COMPILER_ID:Cray>:
      -s real64 >
    )
  set(STELLA_DEFAULT_REAL_KIND "double")
else()
  set(STELLA_DEFAULT_REAL_KIND "single")
  target_compile_definitions(libstella PUBLIC SINGLE_PRECISION)
endif()

if (STELLA_ENABLE_F200X)
  target_compile_definitions(libstella PUBLIC ISO_C_BINDING)
endif()

if (STELLA_ENABLE_PETSC)
  find_package(PETSc REQUIRED)
  target_link_libraries(libstella PUBLIC PETSc::PETSc)
endif()

if (STELLA_ENABLE_OPENMP)
  find_package(OpenMP REQUIRED Fortran)
  target_link_libraries(libstella PUBLIC OpenMP::OpenMP_Fortran)
  target_compile_definitions(libstella PUBLIC USE_OPENMP)
endif()

# Link the <git_version> program
add_subdirectory(../EXTERNALS/git_version ${CMAKE_CURRENT_BINARY_DIR}/EXTERNALS/git_version)
target_link_libraries(libstella PUBLIC fortran_git::fortran_git)

# Ensure FCOMPILER is set
target_compile_definitions(libstella PRIVATE
  $<$<Fortran_COMPILER_ID:GNU>:FCOMPILER=_GFORTRAN_>
  $<$<Fortran_COMPILER_ID:Intel>:FCOMPILER=_INTEL_>
  $<$<Fortran_COMPILER_ID:IntelLLVM>:FCOMPILER=_INTEL_>
  $<$<Fortran_COMPILER_ID:Cray>:FCOMPILER=_CRAY_>
  )


############################################################
# Add some extra flags for Debug configs
############################################################

target_compile_options(libstella PRIVATE
  $<$<CONFIG:Debug>:
    $<$<Fortran_COMPILER_ID:GNU>:
      -g -Wall -fimplicit-none -fbounds-check >
    $<$<Fortran_COMPILER_ID:Intel>:
      -g -implicitnone -warn all -nogen-interfaces -CB -traceback >
    $<$<Fortran_COMPILER_ID:IntelLLVM>:
      -g -warn all -CB -traceback >
    $<$<Fortran_COMPILER_ID:Cray>:
      -g -Rb >
    >
  )

############################################################
# Internal libraries: <stella_utils> and <mini_libstell>
############################################################

add_subdirectory(../STELLA_CODE/utils ${CMAKE_CURRENT_BINARY_DIR}/STELLA_CODE/utils)
add_subdirectory(../EXTERNALS/mini_libstell ${CMAKE_CURRENT_BINARY_DIR}/EXTERNALS/mini_libstell)

enable_language(C)

if (STELLA_ENABLE_NESMIK)
  if (NOT NESMIK_HOME)
    if (DEFINED ENV{NESMIK_HOME})
      set(NESMIK_HOME "$ENV{NESMIK_HOME}")
    else()
      message(FATAL_ERROR "STELLA_ENABLE_NESMIK is ON but NESMIK_HOME is not set; point it at your nesmik install prefix")
    endif()
  endif()
  # nesmik ships its own CMake package config (<prefix>/lib/cmake/nesmik),
  # which provides the imported target nesmik::nesmik. CMake automatically
  # rpaths its absolute IMPORTED_LOCATION into anything that links it, so
  # running `stella` doesn't require LD_LIBRARY_PATH to be set.
  find_package(nesmik REQUIRED CONFIG PATHS "${NESMIK_HOME}" NO_DEFAULT_PATH)
endif()

add_subdirectory(../STELLA_CODE/region_timer ${CMAKE_CURRENT_BINARY_DIR}/STELLA_CODE/region_timer)

target_link_libraries(libstella PUBLIC mini_libstell stella_utils region_timer)

############################################################
#                          Tests                           #
############################################################
# Compile with the following lines to run the automated tests 
#   >>  cmake . -B build -DSTELLA_ENABLE_TESTS=on
#   >>  cmake --build build -j1 --target check
# Note that the automated python tests are not working with 
# cmake. If we change the folder name back from "automated_
# stella_tests" to "integrated" then cmake does try to run 
# the tests but it will fail with the error:
#     Start 3: stella_integrated_tests
#     1/1 Test #3: stella_integrated_tests .......***Failed  
#     no such file or directory
# Since the tests are running fine with make, we will not 
# spend any time to fix this right now.
############################################################

# If -DSTELLA_ENABLE_TESTS=on we need to compile the tests as well 
if (STELLA_ENABLE_TESTS)

  # For the fortran tests, we need to download the pFUnit module
  if (STELLA_DOWNLOAD_PFUNIT)
    message(STATUS "Downloading pFUnit...")
    include(FetchContent)
    set(STELLA_DOWNLOAD_PFUNIT_URL "https://github.com/Goddard-Fortran-Ecosystem/pFUnit"
      CACHE STRING "URL of pFUnit repository")
    set(STELLA_PFUNIT_LOCATION "${STELLA_DOWNLOAD_PFUNIT_URL}")
    FetchContent_Declare(
      pfunit
      GIT_REPOSITORY ${STELLA_DOWNLOAD_PFUNIT_URL}
      GIT_TAG        main
      )
    set(SKIP_OPENMP YES CACHE BOOL "" FORCE)
    # Workaround for bug in current main at time of commit
    set(BUILD_SHARED ${BUILD_SHARED_LIBS})
    if (NOT CMAKE_Fortran_FLAGS)
      if (CMAKE_Fortran_COMPILER_ID STREQUAL GNU)
        # Workaround for an issue in pFUnit: preprocessor macro
        # expansion of the current source directory, which may
        # truncate the line
        set(CMAKE_Fortran_FLAGS "-ffree-line-length-none" CACHE STRING "" FORCE)
        message(STATUS "Setting CMAKE_Fortran_FLAGS = ${CMAKE_Fortran_FLAGS}")
      endif()
    endif()
    FetchContent_MakeAvailable(pfunit)
  else()
    find_package(PFUNIT REQUIRED)
    set(STELLA_PFUNIT_LOCATION "${PFUNIT_ROOT}")
  endif()
  
  # Include the fortran tests
  include(CTest)
  enable_testing()
  include(GKfunctions)
  set(STELLA_CTEST_CASES)
  stella_add_standard_tests(TEST_NAMES
    simple
    utils_convert
    utils_linear_solve
    utils_banded_lu
    )
  add_custom_target(run-automated-fortran-tests-with-cmake
    COMMAND ctest --output-on-failure -R unit
    DEPENDS ${STELLA_CTEST_CASES}
    )

  # With --target check we run both the fortran and python tests
  add_custom_target(check
    DEPENDS
    run-automated-fortran-tests-with-cmake
    )
else()
  set(STELLA_PFUNIT_LOCATION "Not used")
endif()

# Enforce the standard 
if (CMAKE_Fortran_COMPILER_ID STREQUAL "Intel" OR CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM")
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -std08")
else()
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -std=f2008")
endif()

############################################################
# Configure summary

# The optimisation and/or debug flags are in the CMAKE_Fortran_FLAGS*
# variables. We need both the common flags as well as those for the
# build type actually being used. Note: this might behave weirdly on
# Windows. Might need to expand CMAKE_CONFIGURATION_TYPES instead?
############################################################

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE_UPPER "DEBUG")
else()
  string(TOUPPER "${CMAKE_BUILD_TYPE}" CMAKE_BUILD_TYPE_UPPER)
endif()
string(JOIN " " STELLA_COMPILE_BUILD_FLAGS
  "${CMAKE_Fortran_FLAGS}"
  "${CMAKE_Fortran_FLAGS_${CMAKE_BUILD_TYPE_UPPER}}"
  )

message("
   ---------------------------------
     stella Configuration Summary
   ---------------------------------

   FFTW support             : ${STELLA_ENABLE_FFT}
   NetCDF support           : ${STELLA_ENABLE_NETCDF}
   GVEC direct reading      : ${STELLA_ENABLE_GVEC}
   Default real kind        : ${STELLA_DEFAULT_REAL_KIND}
   POSIX support            : ${STELLA_ENABLE_POSIX}
   OpenMP                   : ${STELLA_ENABLE_OPENMP}
   Nesmik support           : ${STELLA_ENABLE_NESMIK}
   Use F2003/8 intrinsics   : ${STELLA_ENABLE_F200X}
   Compilation flags        : ${STELLA_COMPILE_BUILD_FLAGS}
   Build type               : ${CMAKE_BUILD_TYPE}
   Compiler                 : ${CMAKE_Fortran_COMPILER}
")

