########################
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
########################
cmake_minimum_required( VERSION 3.27 )
project( OpenFUSIONToolkit LANGUAGES NONE VERSION "26.12" )
set( OFT_VER_SUFFIX "" CACHE INTERNAL "Version suffix" )
set( OFT_PYPI_VER_SUFFIX "" CACHE INTERNAL "Version suffix for PYPI (needs to be pep440)" )
list( APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_LIST_DIR}/cmake" )

option(OFT_BUILD_TESTS "Build tests?" OFF)
option(OFT_BUILD_EXAMPLES "Build Examples?" OFF)
option(OFT_USE_MPI "Build with MPI support?" OFF)
option(OFT_MPI_HEADER "Use MPI header interface instead of F08?" OFF)
option(OFT_HDF5_HL "Search for and link with HDF5 HL interface?" OFF)
option(OFT_UMFPACK_LONG "Use 64-bit integer (umfpack_dl_*) UMFPACK interface?" OFF)
option(OFT_USE_OpenMP "Build with OpenMP support?" ON)
option(OFT_USE_LTO "Build with link time optimization (Release builds only)?" ON)
option(OFT_DEBUG_STACK "Build with internal debugging stack?" OFF)
option(OFT_DEBUG_CHECK "Build with compiler runtime debug checks (Debug builds only)?" ON)
option(OFT_DEBUG_SANITIZER "Build with address sanitization checks (Debug builds only)?" OFF)
option(OFT_PROFILING "Build with internal profiling enabled?" OFF)
option(OFT_BUILD_PYTHON "Build Python wrappers?" ON)
option(OFT_BUILD_DOCS "Build documentation?" OFF)
option(OFT_DOCS_ONLY "Build documentation only?" OFF)
option(OFT_PACKAGE_BUILD "Perform a destributable package?" OFF)
option(OFT_PACKAGE_NIGHTLY "Perform a nightly build and include git hash in package filename?" ON)
option(OFT_PACKAGE_PYTHON "Setup Python packaging?" ON)
option(OFT_COVERAGE "Build with code coverage information?" OFF)
option(OFT_EXECSTACK "Allow executable stack in shared libraries/executables?" OFF)
option(OFT_TOKAMAKER_LEGACY "UNSUPPORTED: Build legacy TokaMaker executables?" OFF)
option(OFT_THINCURR_LEGACY "UNSUPPORTED: Build legacy ThinCurr executables?" OFF)
option(OFT_PY_KERNEL "Python kernel name to use for testing examples" "python3")
set(OFT_MPI_PLEN "4" CACHE STRING "Size of strings for MPI processor index")
set(OFT_PATH_SLEN "200" CACHE STRING "Size of path strings")
set(OFT_ERROR_SLEN "200" CACHE STRING "Size of error strings")
set(OFT_SLEN "80" CACHE STRING "General string length")
set(OFT_LAPACK_LIBRARIES "" CACHE STRING "BLAS/LAPACK libraries to link (skips search with FindLAPACK if set)")
set(OFT_HDF5_WAIT "30" CACHE STRING "Wait time (s) for HDF5 file creation")
set(OFT_GPU_BACKEND "none" CACHE STRING "GPU offload backend (none, or shadow to debug device transfers without a GPU)")
set_property(CACHE OFT_GPU_BACKEND PROPERTY STRINGS none shadow)

# Internal variables
set(OFT_SHARED_LIBS CACHE INTERNAL "package_shared_libs")
set(OFT_PYTHON_BINS CACHE INTERNAL "package_python_binaries")
if(OFT_PACKAGE_BUILD AND OFT_PACKAGE_NIGHTLY)
  execute_process(
    COMMAND git describe --tags --abbrev=0
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    OUTPUT_VARIABLE GIT_LAST_TAG
    OUTPUT_STRIP_TRAILING_WHITESPACE)
  execute_process(
    COMMAND git rev-list ${GIT_LAST_TAG}..HEAD --count
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    OUTPUT_VARIABLE GIT_COMMIT_COUNT
    OUTPUT_STRIP_TRAILING_WHITESPACE)
  set( OFT_PYPI_VER_SUFFIX ".dev${GIT_COMMIT_COUNT}" CACHE INTERNAL "Version suffix for PYPI (needs to be pep440)" FORCE )
  execute_process(
    COMMAND git rev-parse --short HEAD
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    OUTPUT_VARIABLE GIT_REV_HASH
    OUTPUT_STRIP_TRAILING_WHITESPACE)
  set( OFT_VER_SUFFIX "-${GIT_REV_HASH}" CACHE INTERNAL "Version suffix" )
endif()

if(OFT_PACKAGE_BUILD AND OFT_PACKAGE_PYTHON)
  if(APPLE AND (NOT DEFINED CMAKE_OSX_DEPLOYMENT_TARGET))
    message( FATAL_ERROR "Python package build on macOS requires the MACOSX_DEPLOYMENT_TARGET environment variable to be set" )
  endif()
  set(Python3_FIND_VIRTUALENV ONLY)
endif()
find_package(Python3 COMPONENTS Interpreter REQUIRED)

########################
# Build documentation
########################
if(OFT_BUILD_DOCS)
  find_package(Doxygen REQUIRED)

  file(REMOVE_RECURSE ${CMAKE_CURRENT_SOURCE_DIR}/docs/generated)
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/docs/generated)
  configure_file(${CMAKE_CURRENT_SOURCE_DIR}/docs/Doxyfile.in ${CMAKE_CURRENT_BINARY_DIR}/Doxyfile @ONLY)
  configure_file(${CMAKE_CURRENT_SOURCE_DIR}/docs/mainpage.in ${CMAKE_CURRENT_SOURCE_DIR}/docs/generated/mainpage.md @ONLY)

  add_custom_target( build_ex_docs
    COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/utilities/generate_doc.py
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    COMMENT "Building documentation from examples"
    VERBATIM 
  )

  add_custom_target( docs ALL
    COMMAND ${DOXYGEN_EXECUTABLE} ${DOXYGEN_OUT}
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    COMMENT "Generating documentation with Doxygen"
    VERBATIM
  )
  add_dependencies(docs build_ex_docs)
  file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/doc/Documentation.html"
    "<meta http-equiv=\"REFRESH\" content=\"0;URL=html/index.html\">"
  )

  install(DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/doc"
    DESTINATION .
    COMPONENT docs
  )

  if(OFT_DOCS_ONLY)
    return()
  endif()
endif()

########################
# Compiler and flag setup
########################
enable_language( C )
enable_language( CXX )
enable_language( Fortran )
# Flag checks
if(OFT_DEBUG_SANITIZER AND APPLE)
  message( FATAL_ERROR "Memory sanitization not supported on macOS" )
endif()
if(OFT_DEBUG_CHECK AND OFT_DEBUG_SANITIZER)
  message( FATAL_ERROR "Cannot enable both compiler checks and address sanitization together" )
endif()
# Set flags based on compiler
if ("${CMAKE_Fortran_COMPILER_ID}" MATCHES "Intel")
  if (NOT ("${CMAKE_C_COMPILER_ID}" MATCHES "Intel"))
    message( FATAL_ERROR "Fortran and C compilers must be from the same vendor" )
  endif()
  if (NOT ("${CMAKE_CXX_COMPILER_ID}" MATCHES "Intel"))
    message( FATAL_ERROR "Fortran and C++ compilers must be from the same vendor" )
  endif()
  if(OFT_COVERAGE)
    message( FATAL_ERROR "Coverage only supported with GCC compilers" )
  endif()
  if( "${CMAKE_CXX_COMPILER_ID}" MATCHES "IntelLLVM" )
    set( CMAKE_C_FLAGS_DEBUG "-g -Og" )
  else()
    set( CMAKE_C_FLAGS_DEBUG "-g -O0" )
  endif()
  set( CMAKE_CXX_FLAGS_DEBUG ${CMAKE_C_FLAGS_DEBUG} )
  set( CMAKE_Fortran_FLAGS_DEBUG ${CMAKE_C_FLAGS_DEBUG} )
  set( CMAKE_C_FLAGS_RELEASE "" )
  set( CMAKE_CXX_FLAGS_RELEASE ${CMAKE_C_FLAGS_RELEASE} )
  set( CMAKE_Fortran_FLAGS_RELEASE ${CMAKE_C_FLAGS_RELEASE} )
  if( "${CMAKE_CXX_COMPILER_ID}" MATCHES "IntelLLVM" )
    if(NOT OFT_PACKAGE_BUILD)
      if(OFT_DEBUG_CHECK)
        set( CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG} -check bounds,contiguous,pointers,shape,stack" )
      elseif(OFT_DEBUG_SANITIZER)
        set( CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG} -fsanitize=address" )
      endif()
    endif()
  else()
    if(NOT OFT_PACKAGE_BUILD)
      if(OFT_DEBUG_CHECK)
        set( CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG} -check bounds,pointers,shape,uninit" )
      elseif(OFT_DEBUG_SANITIZER)
        message( FATAL_ERROR "Address sanitization not supported with classic intel compilers" )
      endif()
    endif()
  endif()
  # Needed for new oneAPI Intel compilers
  if( "${CMAKE_CXX_COMPILER_ID}" MATCHES "IntelLLVM" )
    set( EXT_LIBS "-lstdc++" )
    if( OFT_USE_LTO )
      set( CMAKE_EXE_LINKER_FLAGS_RELEASE "${CMAKE_EXE_LINKER_FLAGS_RELEASE} -fuse-ld=lld")
      set( CMAKE_SHARED_LINKER_FLAGS_RELEASE "${CMAKE_SHARED_LINKER_FLAGS_RELEASE} -fuse-ld=lld")
    endif()
  endif()
elseif("${CMAKE_Fortran_COMPILER_ID}" MATCHES "GNU")
  if (NOT ("${CMAKE_C_COMPILER_ID}" MATCHES "GNU"))
    message( FATAL_ERROR "Fortran and C compilers must be from the same vendor" )
  endif()
  if (NOT ("${CMAKE_CXX_COMPILER_ID}" MATCHES "GNU"))
    message( FATAL_ERROR "Fortran and C++ compilers must be from the same vendor" )
  endif()
  if(OFT_COVERAGE)
    set( CMAKE_C_FLAGS_DEBUG "-g -Og -fno-omit-frame-pointer -Wuninitialized --coverage -fprofile-update=atomic" ) # -fprofile-arcs -ftest-coverage
    set( CMAKE_C_FLAGS_RELEASE ${CMAKE_C_FLAGS_DEBUG} )
    add_definitions( -DOFT_COVERAGE )
    set(CMAKE_C_OUTPUT_EXTENSION_REPLACE ON)
    set(CMAKE_CXX_OUTPUT_EXTENSION_REPLACE ON)
    set(CMAKE_Fortran_OUTPUT_EXTENSION_REPLACE ON)
  else()
    set( CMAKE_C_FLAGS_DEBUG "-g -Og -fno-omit-frame-pointer -Wuninitialized" )
    set( CMAKE_C_FLAGS_RELEASE "-O2" )
  endif()
  # Disable executable stack (default)
  if( NOT OFT_EXECSTACK )
    set( CMAKE_C_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG} -Werror=trampolines" )
    set( CMAKE_C_FLAGS_RELEASE "${CMAKE_C_FLAGS_RELEASE} -Werror=trampolines")
    if(UNIX AND NOT APPLE)
      add_link_options("-Wl,-z,noexecstack")
    endif()
  endif()
  set( CMAKE_CXX_FLAGS_DEBUG ${CMAKE_C_FLAGS_DEBUG} )
  set( CMAKE_CXX_FLAGS_RELEASE ${CMAKE_C_FLAGS_RELEASE} )
  set( CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_C_FLAGS_DEBUG} -Werror=line-truncation -Wconversion" )
  set( CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_C_FLAGS_RELEASE} -Werror=line-truncation -Wconversion" )
  if(NOT OFT_PACKAGE_BUILD)
    if(OFT_DEBUG_CHECK)
      set( CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG} -fcheck=all,no-array-temps" )
    elseif(OFT_DEBUG_SANITIZER)
      set( CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG} -fsanitize=address" )
    endif()
  endif()
  set( CMAKE_Fortran_FLAGS "-ffree-line-length-none ${CMAKE_Fortran_FLAGS}" )
  if(CMAKE_CXX_COMPILER_VERSION VERSION_GREATER_EQUAL 10)
    set( CMAKE_Fortran_FLAGS "-fallow-argument-mismatch ${CMAKE_Fortran_FLAGS}" )
  endif()
elseif("${CMAKE_Fortran_COMPILER_ID}" MATCHES "NVHPC")
  if(NOT ("${CMAKE_C_COMPILER_ID}" MATCHES "NVHPC"))
    message( FATAL_ERROR "Fortran and C compilers must be from the same vendor" )
  endif()
  if(NOT ("${CMAKE_CXX_COMPILER_ID}" MATCHES "NVHPC"))
    message( FATAL_ERROR "Fortran and C++ compilers must be from the same vendor" )
  endif()
  if(OFT_COVERAGE)
    message( FATAL_ERROR "Coverage only supported with GCC compilers" )
  endif()
  if(OFT_PACKAGE_BUILD)
    message( FATAL_ERROR "Packaging not supported with Nvidia compilers" )
  endif()
  set( CMAKE_C_FLAGS_DEBUG "-g -O0 -Minform=warn -fno-omit-frame-pointer -traceback" )
  set( CMAKE_C_FLAGS_RELEASE "-O3" )
  set( CMAKE_CXX_FLAGS_DEBUG ${CMAKE_C_FLAGS_DEBUG} )
  set( CMAKE_CXX_FLAGS_RELEASE ${CMAKE_C_FLAGS_RELEASE} )
  set( CMAKE_Fortran_FLAGS_DEBUG ${CMAKE_C_FLAGS_DEBUG} )
  if(NOT OFT_PACKAGE_BUILD)
    if(OFT_DEBUG_CHECK)
      set( CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG} -Mbounds -Mchkptr -Mchkstk" )
    elseif(OFT_DEBUG_SANITIZER)
      message( FATAL_ERROR "Address sanitization not supported with Nvidia compilers" )
    endif()
  endif()
  set( CMAKE_Fortran_FLAGS_RELEASE "${CMAKE_C_FLAGS_RELEASE}" )
elseif("${CMAKE_Fortran_COMPILER_ID}" MATCHES "LLVMFlang")
  if(NOT ("${CMAKE_C_COMPILER_ID}" MATCHES "Clang"))
    message( FATAL_ERROR "Fortran and C compilers must be from the same vendor" )
  endif()
  if(NOT ("${CMAKE_CXX_COMPILER_ID}" MATCHES "Clang"))
    message( FATAL_ERROR "Fortran and C++ compilers must be from the same vendor" )
  endif()
  if(OFT_COVERAGE)
    message( FATAL_ERROR "Coverage only supported with GCC compilers" )
  endif()
  if(OFT_PACKAGE_BUILD)
    message( FATAL_ERROR "Packaging not supported with LLVM compilers" )
  endif()
  # OpenMP atomic updates of COMPLEX(8) values call libatomic, which LLVM Flang does not link by default
  if(OFT_USE_OpenMP AND NOT APPLE)
    set( CMAKE_Fortran_STANDARD_LIBRARIES "${CMAKE_Fortran_STANDARD_LIBRARIES} -latomic" )
  endif()
  set( CMAKE_C_FLAGS_DEBUG "-g -Og -fno-omit-frame-pointer" )
  set( CMAKE_C_FLAGS_RELEASE "-O3" )
  set( CMAKE_CXX_FLAGS_DEBUG ${CMAKE_C_FLAGS_DEBUG} )
  set( CMAKE_CXX_FLAGS_RELEASE ${CMAKE_C_FLAGS_RELEASE} )
  set( CMAKE_Fortran_FLAGS_DEBUG ${CMAKE_C_FLAGS_DEBUG} )
  set( CMAKE_Fortran_FLAGS_RELEASE ${CMAKE_C_FLAGS_RELEASE} )
  if(NOT OFT_PACKAGE_BUILD)
    if(OFT_DEBUG_CHECK)
      # set( CMAKE_Fortran_FLAGS_DEBUG "${CMAKE_Fortran_FLAGS_DEBUG}" )
    elseif(OFT_DEBUG_SANITIZER)
      message( FATAL_ERROR "Address sanitization not supported with Nvidia compilers" )
    endif()
  endif()
endif()
# Internal profiling
if( OFT_PROFILING )
  add_definitions( -DOFT_STACK -DOFT_PROFILE )
endif()
# Internal debugging stack
if( OFT_DEBUG_STACK )
  add_definitions( -DOFT_STACK )
endif()
# Internal consistency checks (Debug builds only, eg. shared vector values after release_local)
if( CMAKE_BUILD_TYPE STREQUAL "Debug" )
  add_definitions( -DOFT_DEBUG )
endif()
# GPU offload
if( OFT_GPU_BACKEND STREQUAL "shadow" )
  if( OFT_PACKAGE_BUILD )
    message( FATAL_ERROR "OFT_GPU_BACKEND=shadow is for debugging only and cannot be packaged" )
  endif()
  add_definitions( -DOFT_GPU )
  message( STATUS "GPU offload: shadow backend (debugging without a GPU)" )
elseif( NOT OFT_GPU_BACKEND STREQUAL "none" )
  message( FATAL_ERROR "Unknown OFT_GPU_BACKEND \"${OFT_GPU_BACKEND}\", available backends are: none, shadow" )
endif()
# OpenMP
find_package( OpenMP )
# set( EXT_LIBS "${OpenMP_Fortran_LIBRARIES}")
if( OFT_USE_OpenMP )
  set( CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} ${OpenMP_Fortran_FLAGS}" )
  set( CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}" )
  set( CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}" )
else()
  set( EXT_LIBS "${OpenMP_Fortran_LIBRARIES}")
endif()
# Use fPIC when building shared library
if(OFT_BUILD_PYTHON)
  set(CMAKE_POSITION_INDEPENDENT_CODE ON)
endif()
# Always use build runtime paths for install (overriden by script when packaging)
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/bin)

########################
# Required library detection and setup
########################
# MPI
if( OFT_USE_MPI )
  find_package( MPI COMPONENTS C Fortran REQUIRED )
  set( CMAKE_Fortran_COMPILER ${MPI_Fortran_COMPILER} )
  set( CMAKE_C_COMPILER ${MPI_C_COMPILER} )
  add_definitions( -DHAVE_MPI )
endif()
# BLAS/LAPACK
if( OFT_LAPACK_LIBRARIES )
  # Explicitly specified libraries (eg. macOS Accelerate shim from build_libs.py)
  set( LAPACK_LIBRARIES ${OFT_LAPACK_LIBRARIES} )
  message( STATUS "Using specified BLAS/LAPACK libraries: ${LAPACK_LIBRARIES}" )
else()
  find_package( LAPACK REQUIRED )
endif()
list(REMOVE_DUPLICATES LAPACK_LIBRARIES) # Sometimes BLAS and LAPACK are in the same library
set( EXT_LIBS ${LAPACK_LIBRARIES} ${EXT_LIBS} )
if( BLA_VENDOR MATCHES "^Intel" )
  add_definitions( -DHAVE_MKL )
endif()
# Libxml2
find_package( LibXml2 REQUIRED )
include_directories( ${LIBXML2_INCLUDE_DIR} )
set( EXT_LIBS LibXml2::LibXml2 ${EXT_LIBS} )
# find_package( Iconv )
# if(Iconv_FOUND)
#   set( EXT_LIBS Iconv::Iconv ${EXT_LIBS} )
# endif()
# HDF5
if( OFT_HDF5_HL )
  find_package( HDF5 COMPONENTS C Fortran HL REQUIRED )
  set( OFT_HDF5_LIBS ${HDF5_HL_LIBRARIES} ${HDF5_LIBRARIES} )
else()
  find_package( HDF5 COMPONENTS C Fortran REQUIRED )
  set( OFT_HDF5_LIBS ${HDF5_LIBRARIES} )
endif()
include_directories( ${HDF5_INCLUDE_DIRS} )
if( DEFINED HDF5_C_LIBRARY_z )
  set( OFT_HDF5_LIBS ${OFT_HDF5_LIBS} ${HDF5_C_LIBRARY_z} )
endif()
list(REVERSE OFT_HDF5_LIBS)
list(REMOVE_DUPLICATES OFT_HDF5_LIBS) # HDF5 often provides several duplicates
list(REVERSE OFT_HDF5_LIBS)
set( EXT_LIBS ${OFT_HDF5_LIBS} ${EXT_LIBS} )
if( HDF5_IS_PARALLEL )
  if( MPI_FOUND )
    add_definitions( -DHAVE_PHDF5 )
  else()
    message( FATAL_ERROR "Parallel HDF5 found, but MPI not available" )
  endif()
endif()
if( HDF5_VERSION VERSION_GREATER_EQUAL "1.14.3" ) # Fortran H5Pset_file_space_strategy_f added in v1.14.3
  add_definitions( -DOFT_HDF5_FS_TRACK )
endif()
# PETSc
set( OFT_MPI_F08_USED FALSE )
if( OFT_PETSc_ROOT ) # Only search if PETSc root is specified
  find_package( OFT_PETSc )
  if( OFT_PETSc_MPI_F08)
    if( NOT MPI_Fortran_HAVE_F08_MODULE )
      message( FATAL_ERROR "PETSc built with MPI F08 module, but mpi_f08 not found by CMAKE!" )
    endif()
    add_definitions( -DOFT_MPI_F08 )
    set( OFT_MPI_F08_USED TRUE )
    if( OFT_MPI_HEADER )
      message(WARNING "Header-based MPI interface requested, but PETSc requires Fortran 2008 interface" )
    else()
      message(STATUS "MPI Fortran 2008 interface used for PETSc, using for OFT as well")
    endif()
  else()
    if( NOT OFT_MPI_HEADER )
      if( OFT_PETSc_VER_MAJOR EQUAL 3 AND OFT_PETSc_VER_MINOR LESS 25 )
        message(WARNING "Fortran 2008 MPI interface requested, but PETSc < 3.25 does not support mpi_f08, using header-based interface" )
      else()
        message(WARNING "Fortran 2008 MPI interface requested, but PETSc was built without mpi_f08 (configure PETSc with --with-mpi-ftn-module=mpi_f08), using header-based interface" )
      endif()
    else()
      message(STATUS "MPI header-based interface used for PETSc, using for OFT as well")
    endif()
  endif()
else()
  if( OFT_USE_MPI )
    if( MPI_Fortran_HAVE_F08_MODULE )
      if( NOT OFT_MPI_HEADER )
        add_definitions( -DOFT_MPI_F08 )
        set( OFT_MPI_F08_USED TRUE )
        message(STATUS "MPI Fortran 2008 interface found")
      else()
        message(STATUS "Using header-based MPI interface")
      endif()
    else()
      if( OFT_MPI_HEADER )
        message(STATUS "Using header-based MPI interface")
      else()
        message(STATUS "MPI Fortran 2008 interface not found! Falling back to header-based")
      endif()
    endif()
  endif()
endif()
# Enable IPO for release builds (not including coverage)
if(OFT_USE_LTO)
  if(CMAKE_BUILD_TYPE STREQUAL "Release" AND NOT OFT_COVERAGE)
    if( OFT_USE_MPI AND (NOT OFT_MPI_F08_USED) )
      # The header-based MPI interfaces ("mpif.h" and the "mpi" module) add COMMON blocks to every
      # object that uses them. With LTO, GNU ld then pulls those objects out of OFT's static libraries
      # without resolving their dependencies, causing undefined references (eg. in tests/base/test_xml)
      message( WARNING "Link-Time Optimization is not supported with the header-based MPI interface, skipping" )
    else()
      include(CheckIPOSupported)
      check_ipo_supported(RESULT ipo_supported)
      if(ipo_supported)
        set(CMAKE_INTERPROCEDURAL_OPTIMIZATION_RELEASE ON)
        message( STATUS "Using Link-Time Optimization" )
      else()
        message( FATAL_ERROR "Link-Time Optimization is not supported on this platform" )
      endif()
    endif()
  else()
    message( WARNING "Link-Time Optimization only supported for Release builds, skipping" )
  endif()
endif()
if( NOT OFT_PETSc_FOUND )
  # METIS
  find_package( OFT_METIS REQUIRED )
  include_directories( ${OFT_METIS_INCLUDE_DIRS} )
  set( EXT_LIBS ${OFT_METIS_LIBRARIES} ${EXT_LIBS} )
endif()

########################
# Optional library detection and setup
########################
# ARPACK
if( OFT_ARPACK_ROOT )
  if( OFT_USE_MPI )
    find_package( OFT_ARPACK COMPONENTS MPI )
  else()
    find_package( OFT_ARPACK )
  endif()
endif()
if ( OFT_ARPACK_FOUND )
  set( EXT_LIBS ${OFT_ARPACK_LIBRARIES} ${EXT_LIBS} )
  add_definitions( -DHAVE_ARPACK )
endif()
# PETSc
if( OFT_PETSc_FOUND )
  add_definitions( -DHAVE_PETSC )
  add_definitions( -DPETSC_VERSION_MAJOR=${OFT_PETSc_VER_MAJOR} )
  add_definitions( -DPETSC_VERSION_MINOR=${OFT_PETSc_VER_MINOR} )
  include_directories( ${OFT_PETSc_INCLUDE_DIRS} )
  set( EXT_LIBS ${OFT_PETSc_LIBRARIES} ${EXT_LIBS} )
else() # Check for packages also provided by PETSc
  if( OFT_SUPERLU_ROOT )
    find_package( OFT_SUPERLU )
  endif()
  if( OFT_SUPERLU_DIST_ROOT )
    find_package( OFT_SUPERLU_DIST )
  endif()
  if( OFT_UMFPACK_ROOT )
    find_package( OFT_UMFPACK )
  endif()
endif()
# SuperLU
if( OFT_SUPERLU_FOUND )
  add_definitions( -DHAVE_SUPERLU )
  if( OFT_SUPERLU_VER_MAJOR GREATER 4 )
    add_definitions( -DSUPERLU_VER_MAJOR=${OFT_SUPERLU_VER_MAJOR} )
  endif()
  if( NOT OFT_PETSc_FOUND )
    include_directories( ${OFT_SUPERLU_INCLUDE_DIRS} )
    set( EXT_LIBS ${OFT_SUPERLU_LIBRARIES} ${EXT_LIBS} )
  endif()
  if( EXISTS "${OFT_SUPERLU_INCLUDE_DIRS}/slu_sdefs.h" )
    include( CheckCSourceCompiles )
    set( CMAKE_REQUIRED_INCLUDES ${OFT_SUPERLU_INCLUDE_DIRS} )
    set( CMAKE_REQUIRED_LIBRARIES ${OFT_SUPERLU_LIBRARIES} ${EXT_LIBS} )
    if( UNIX )
      list( APPEND CMAKE_REQUIRED_LIBRARIES m ) # Needed by static libraries, not implied by every C compiler
    endif()
    check_c_source_compiles( "
      #include \"slu_sdefs.h\"
      int main(void) {
        volatile void *p1 = (void *)sgstrf;
        volatile void *p2 = (void *)sgstrs;
        volatile void *p3 = (void *)sCreate_CompCol_Matrix;
        return (p1 && p2 && p3) ? 0 : 1;
      }
    " OFT_SUPERLU_SINGLE )
    unset( CMAKE_REQUIRED_INCLUDES )
    unset( CMAKE_REQUIRED_LIBRARIES )
    if( OFT_SUPERLU_SINGLE )
      add_definitions( -DHAVE_SUPERLU_SINGLE )
      message( STATUS "SuperLU single precision (FP32) enabled" )
    endif()
  endif()
endif()
# SuperLU-DIST
if( OFT_SUPERLU_DIST_FOUND )
  add_definitions( -DHAVE_SUPERLU_DIST )
  if( NOT OFT_PETSc_FOUND )
    include_directories( ${OFT_SUPERLU_DIST_INCLUDE_DIRS} )
    set( EXT_LIBS ${OFT_SUPERLU_DIST_LIBRARIES} ${EXT_LIBS} )
  endif()
  if( EXISTS "${OFT_SUPERLU_DIST_INCLUDE_DIRS}/superlu_sdefs.h" )
    include( CheckCSourceCompiles )
    set( CMAKE_REQUIRED_INCLUDES ${OFT_SUPERLU_DIST_INCLUDE_DIRS} )
    if( OFT_PETSc_FOUND )
      list( APPEND CMAKE_REQUIRED_INCLUDES ${OFT_PETSc_INCLUDE_DIRS} )
    endif()
    if( OFT_USE_MPI )
      list( APPEND CMAKE_REQUIRED_INCLUDES ${MPI_C_INCLUDE_DIRS} )
    endif()
    set( CMAKE_REQUIRED_LIBRARIES ${OFT_SUPERLU_DIST_LIBRARIES} ${EXT_LIBS} )
    if( OFT_USE_MPI )
      list( APPEND CMAKE_REQUIRED_LIBRARIES ${MPI_C_LIBRARIES} )
    endif()
    if( UNIX )
      list( APPEND CMAKE_REQUIRED_LIBRARIES m ) # Needed by static libraries, not implied by every C compiler
    endif()
    check_c_source_compiles( "
      #include \"superlu_sdefs.h\"
      int main(void) {
        volatile void *p1 = (void *)psgssvx;
        volatile void *p2 = (void *)psgssvx_ABglobal;
        volatile void *p3 = (void *)sScalePermstructInit;
        volatile void *p4 = (void *)sLUstructInit;
        return (p1 && p2 && p3 && p4) ? 0 : 1;
      }
    " OFT_SUPERLU_DIST_SINGLE )
    unset( CMAKE_REQUIRED_INCLUDES )
    unset( CMAKE_REQUIRED_LIBRARIES )
    if( OFT_SUPERLU_DIST_SINGLE )
      add_definitions( -DHAVE_SUPERLU_DIST_SINGLE )
      message( STATUS "SuperLU-DIST single precision (FP32) enabled" )
    endif()
  endif()
endif()
# UMFPACK
if( OFT_UMFPACK_FOUND )
  add_definitions( -DHAVE_UMFPACK )
  if( OFT_UMFPACK_LONG )
    add_definitions( -DOFT_UMFPACK_LONG )
    message( STATUS "Using 64-bit integer UMFPACK interface (umfpack_dl)" )
  endif()
  # Always needed, as PETSc may install SuiteSparse headers in a subdirectory (eg. "include/suitesparse")
  include_directories( ${OFT_UMFPACK_INCLUDE_DIRS} )
  if( NOT OFT_PETSc_FOUND )
    set( EXT_LIBS ${OFT_UMFPACK_LIBRARIES} ${EXT_LIBS} )
  endif()
endif()
# MUMPS
if( OFT_MUMPS_FOUND )
  add_definitions( -DHAVE_MUMPS )
endif()
# STRUMPACK (not provided by PETSc)
if( OFT_STRUMPACK_ROOT )
  find_package( OFT_STRUMPACK )
endif()
if( OFT_STRUMPACK_FOUND )
  add_definitions( -DHAVE_STRUMPACK )
  if( OFT_STRUMPACK_MPI )
    add_definitions( -DHAVE_STRUMPACK_MPI )
  endif()
  include_directories( ${OFT_STRUMPACK_INCLUDE_DIRS} )
  # C++ runtime is already linked by CMake as OFT contains C++ sources
  set( EXT_LIBS ${OFT_STRUMPACK_LIBRARIES} ${EXT_LIBS} )
endif()

########################
# Setup component libraries
########################
# Setup component flags
if( OFT_TOKAMAKER_LEGACY )
  message( FATAL_ERROR "Legacy TokaMaker functionality is no longer available." )
endif()
if( OFT_THINCURR_LEGACY )
  message( FATAL_ERROR "Legacy ThinCurr functionality is no longer available." )
endif()
# Include files
add_subdirectory( include )
include_directories( ${CMAKE_BINARY_DIR}/include )
# 3rd party libraries
add_subdirectory( ext_libs )
add_dependencies( oftext oftheaders )
include_directories( ${CMAKE_BINARY_DIR}/ext_libs )
# Base runtime
add_subdirectory( base )
add_dependencies( oftbase oftext )
include_directories( ${CMAKE_BINARY_DIR}/base )
# Grid
add_subdirectory( grid )
add_dependencies( oftgrid oftbase )
include_directories( ${CMAKE_BINARY_DIR}/grid )
# Linear algebra
add_subdirectory( lin_alg )
add_dependencies( oftla oftgrid )
include_directories( ${CMAKE_BINARY_DIR}/lin_alg )
# Finite elements
add_subdirectory( fem )
add_dependencies( oftfem oftla )
include_directories( ${CMAKE_BINARY_DIR}/fem )
# Physics
add_subdirectory( physics )
add_dependencies( oftphysics oftfem )
include_directories( ${CMAKE_BINARY_DIR}/physics )
set( OFT_LIBS oftphysics oftfem oftla oftgrid oftbase oftext )
# Utilities
add_subdirectory( utilities )
# Build master lib for packaging to reduce size
if(OFT_PACKAGE_BUILD)
  if (Python3_VERSION_MAJOR VERSION_LESS 3)
    message( FATAL_ERROR "Python 3 required for packaging" )
  endif()
  if(UNIX AND NOT APPLE)
    find_program(READELF_EXE NAMES readelf)
    if( NOT READELF_EXE )
      message( FATAL_ERROR "readelf utility not found but required for packaging" )
    endif()
    find_program(PATCHELF_EXE NAMES patchelf)
    if( NOT PATCHELF_EXE )
      message( FATAL_ERROR "patchelf utility not found but required for packaging" )
    endif()
  endif()
  file(WRITE null.c "")
  add_library( oft SHARED null.c )
  set_target_properties( oft PROPERTIES LINKER_LANGUAGE Fortran )
  set( EXT_STATIC_LIBS "" )
  set( EXT_SHARED_LIBS "" )
  foreach(LIB IN LISTS EXT_LIBS)
    if( LIB MATCHES ".a$" )
      set( EXT_STATIC_LIBS ${LIB} ${EXT_STATIC_LIBS} )
      #message(STATUS "Static: ${LIB}")
    else()
      set( EXT_SHARED_LIBS ${LIB} ${EXT_SHARED_LIBS} )
      #message(STATUS "Shared: ${LIB}")
    endif()
  endforeach()
  if (WIN32)
    target_link_libraries( oft PRIVATE ${OFT_LIBS} ${EXT_STATIC_LIBS} )
    set_target_properties( oft PROPERTIES
        LINK_FLAGS "/WHOLEARCHIVE"
    )
  elseif (APPLE)
    foreach(LIB IN LISTS OFT_LIBS EXT_STATIC_LIBS)
      target_link_libraries( oft PRIVATE "-Wl,-force_load" ${LIB} )
    endforeach()
    target_link_libraries( oft PRIVATE ${EXT_SHARED_LIBS} )
    set( EXT_SHARED_LIBS "" )
  else ()
    target_link_libraries( oft PRIVATE "-Wl,-whole-archive" ${OFT_LIBS} ${EXT_STATIC_LIBS} "-Wl,-no-whole-archive" )
    # set_target_properties(oft PROPERTIES
    #     LINK_FLAGS "-Wl,--allow-multiple-definition"
    # )
  endif ()
  install(
    TARGETS oft
    DESTINATION bin
    COMPONENT app
  )
  set( OFT_SHARED_LIBS oft ${OFT_SHARED_LIBS} CACHE INTERNAL "package_shared_libs" )
  set( OFT_LIBS oft )
  set( EXT_LIBS ${EXT_SHARED_LIBS} )
endif()

########################
# Python interface
########################
if( OFT_BUILD_PYTHON )
  # Helper function
  function(oft_add_shared)
    set(OBJS ${ARGV})
    list(POP_FRONT OBJS)
    add_library( ${ARGV0} SHARED ${OBJS} )
    set_target_properties( ${ARGV0} PROPERTIES LINKER_LANGUAGE Fortran )
    target_link_libraries( ${ARGV0} ${OFT_LIBS} ${EXT_LIBS} )
    install(TARGETS ${ARGV0}
      DESTINATION bin
      COMPONENT app)
    set(OFT_SHARED_LIBS ${ARGV0} ${OFT_SHARED_LIBS} CACHE INTERNAL "package_shared_libs")
  endfunction(oft_add_shared)
  # Library directories
  add_subdirectory( python )
endif()

########################
# Build executables
########################
# Helper function
function(oft_add_exe)
  string( REPLACE ".F90" "" name ${ARGV0} )
  add_executable( ${name} ${ARGV0} )
  set_target_properties( ${name} PROPERTIES LINKER_LANGUAGE Fortran )
  target_link_libraries( ${name} ${OFT_LIBS} ${EXT_LIBS} )
  install(TARGETS ${name} COMPONENT app)
endfunction()
# Example directories
add_subdirectory( examples )
# Testing
if( OFT_BUILD_TESTS )
  if( NOT OFT_BUILD_PYTHON )
    message( FATAL_ERROR "Python interface must be built to run tests" )
  endif()
  add_subdirectory( tests )
endif()
# Binary directories
add_subdirectory( bin )

########################
# Packaging
########################
if(OFT_PACKAGE_BUILD)
  include(InstallRequiredSystemLibraries)
  set(CPACK_STRIP_FILES      ON)
  set(CPACK_PACKAGE_NAME     ${CMAKE_PROJECT_NAME} )
  set(CPACK_PACKAGE_VERSION  ${CMAKE_PROJECT_VERSION}${OFT_VER_SUFFIX})
  set(CPACK_PACKAGE_CONTACT  "Chris Hansen")
  set(CPACK_PACKAGE_VENDOR   "Chris Hansen")
  set(CPACK_PACKAGE_DESCRIPTION_SUMMARY "Open FUSION Toolkit for plasma equilibrium and dynamic simulation.")
  set(CPACK_PACKAGE_DESCRIPTION ${CPACK_PACKAGE_DESCRIPTION_SUMMARY})

  set(CPACK_RESOURCE_FILE_LICENSE     ${CMAKE_CURRENT_SOURCE_DIR}/../LICENSE)
  set(CPACK_RESOURCE_FILE_README      ${CMAKE_CURRENT_SOURCE_DIR}/../README.md)

  if(APPLE)
    set(CPACK_SYSTEM_NAME   "MacOS" )
    set(CPACK_GENERATOR     "productbuild" )
    set(CPACK_PACKAGING_INSTALL_PREFIX "/Applications/OpenFUSIONToolkit")
    configure_file(${CMAKE_CURRENT_SOURCE_DIR}/cmake/fix_signatures.sh.in ${CMAKE_CURRENT_BINARY_DIR}/fix_signatures.sh @ONLY)
    set(CPACK_POSTFLIGHT_APP_SCRIPT ${CMAKE_CURRENT_BINARY_DIR}/fix_signatures.sh)
    configure_file(${CMAKE_CURRENT_SOURCE_DIR}/../LICENSE ${CMAKE_CURRENT_BINARY_DIR}/LICENSE.txt COPYONLY)
    configure_file(${CMAKE_CURRENT_SOURCE_DIR}/../README.md ${CMAKE_CURRENT_BINARY_DIR}/README.txt COPYONLY)
    set(CPACK_RESOURCE_FILE_WELCOME     ${CMAKE_CURRENT_SOURCE_DIR}/cmake/MACOS_WELCOME.txt)
    set(CPACK_RESOURCE_FILE_LICENSE     ${CMAKE_CURRENT_BINARY_DIR}/LICENSE.txt)
    set(CPACK_RESOURCE_FILE_README      ${CMAKE_CURRENT_BINARY_DIR}/README.txt)
  elseif(UNIX AND NOT APPLE)
    set(CPACK_SYSTEM_NAME   "Linux" )
    set(CPACK_GENERATOR       "TGZ" )
    configure_file(${CMAKE_CURRENT_SOURCE_DIR}/../LICENSE ${CMAKE_CURRENT_BINARY_DIR}/LICENSE COPYONLY)
    configure_file(${CMAKE_CURRENT_SOURCE_DIR}/../README.md ${CMAKE_CURRENT_BINARY_DIR}/README.md COPYONLY)
  endif()
  set(CPACK_PACKAGE_FILE_NAME OpenFUSIONToolkit_v${CPACK_PACKAGE_VERSION}-${CPACK_SYSTEM_NAME}-${CMAKE_Fortran_COMPILER_ID}-${CMAKE_HOST_SYSTEM_PROCESSOR})

  if( OFT_PACKAGE_PYTHON )
    if(APPLE)
      string(REPLACE "." "_" PYPI_OSX_VERSION ${CMAKE_OSX_DEPLOYMENT_TARGET})
      set(OFT_PYPACKAGE_PLATFORM macosx_${PYPI_OSX_VERSION}_${CMAKE_HOST_SYSTEM_PROCESSOR})
    elseif(UNIX AND NOT APPLE)
      execute_process(
        COMMAND ldd --version
        COMMAND head -n 1
        OUTPUT_VARIABLE LDD_OUTPUT
        RESULT_VARIABLE LDD_RESULT
      )
      if(NOT LDD_RESULT EQUAL 0)
        message(FATAL_ERROR "Failed to get LIBC version. ldd command exited with code: ${LDD_RESULT}")
      else()
        string(REGEX MATCH "([0-9]+\.[0-9]+)[ \t\r\n]*$" dummy "${LDD_OUTPUT}")
        string(REGEX REPLACE "[\.]" "_" LDD_VERSION_US "${CMAKE_MATCH_1}")
        message(STATUS "Detected LIBC version: ${LDD_VERSION_US}")
      endif()
      # set(OFT_PYPACKAGE_PLATFORM manylinux2014_${CMAKE_HOST_SYSTEM_PROCESSOR}) # CentOS 7, Ubuntu 20.04
      set(OFT_PYPACKAGE_PLATFORM manylinux_${LDD_VERSION_US}_${CMAKE_HOST_SYSTEM_PROCESSOR}) # Generic tag format based on LIBC
    endif()
    message(STATUS "Computed PYPI tag: ${OFT_PYPACKAGE_PLATFORM}")
    configure_file( python/pyproject.toml.in ${CMAKE_CURRENT_BINARY_DIR}/python/pyproject.toml @ONLY )
    install( FILES ${CMAKE_CURRENT_BINARY_DIR}/python/pyproject.toml DESTINATION python COMPONENT app )
    configure_file( python/make_package.sh.in ${CMAKE_CURRENT_BINARY_DIR}/python/make_package.sh @ONLY )
    install( FILES ${CMAKE_CURRENT_BINARY_DIR}/python/make_package.sh DESTINATION python COMPONENT app )
  endif()

  include(CPack)
  cpack_add_component( app REQUIRED )
  cpack_add_component( docs )
  cpack_add_component( examples )
endif()
