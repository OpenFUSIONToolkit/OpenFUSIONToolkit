# FindOFT_STRUMPACK.cmake
#
# Finds the STRUMPACK library for use with the Open FUSION Toolkit
# as installed by version "8.0+" of STRUMPACK. Builds with HIP support
# (AMD GPUs) are accepted, in which case the ROCm libraries that STRUMPACK
# uses are also located (using `ROCM_PATH` if set) and linked. These builds can
# also use MAGMA, which is located using `OFT_MAGMA_ROOT` if set. Builds for
# other GPUs are not accepted. Builds with MPI support (distributed factorization)
# are accepted when OFT is built with MPI, in which case ScaLAPACK is
# also located (using `OFT_SCALAPACK_ROOT` if set) and linked.
#
# Only the STRUMPACK library itself (with ScaLAPACK for MPI builds and
# ROCm libraries for HIP builds) is linked, relying on OFT's own MPI, OpenMP, METIS, and BLAS/LAPACK. Builds
# that require other third party libraries (eg. ZFP, SCOTCH) are rejected.
# The CMake package installed by STRUMPACK is not used as it re-enables
# languages, which conflicts with OFT's use of the MPI compiler wrappers.
#
# This will define the following variables
#
#    OFT_STRUMPACK_FOUND
#    OFT_STRUMPACK_MPI (STRUMPACK built with MPI support)
#    OFT_STRUMPACK_HIP (STRUMPACK built with HIP support)
#    OFT_STRUMPACK_MAGMA (STRUMPACK built with HIP and MAGMA support)
#    OFT_STRUMPACK_INCLUDE_DIRS
#    OFT_STRUMPACK_LIBRARIES
#
# Author: Chris Hansen

find_library(STRUMPACK_LIBRARY
  NAMES strumpack
)

find_path(STRUMPACK_INCLUDE_DIR
  NAMES StrumpackSparseSolver.hpp
)

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(OFT_STRUMPACK
  REQUIRED_VARS
    STRUMPACK_INCLUDE_DIR
    STRUMPACK_LIBRARY
)

if(OFT_STRUMPACK_FOUND)
  set(OFT_STRUMPACK_INCLUDE_DIRS ${STRUMPACK_INCLUDE_DIR})
  set(OFT_STRUMPACK_LIBRARIES ${STRUMPACK_LIBRARY})
  set(OFT_STRUMPACK_MPI FALSE)
  set(OFT_STRUMPACK_HIP FALSE)
  set(OFT_STRUMPACK_MAGMA FALSE)
  # Check for unsupported features and dependencies not linked by OFT
  if(EXISTS "${STRUMPACK_INCLUDE_DIR}/StrumpackConfig.h")
    file(READ "${STRUMPACK_INCLUDE_DIR}/StrumpackConfig.h" config_file)
    if(config_file MATCHES "\n#define STRUMPACK_USE_MPI[ \n]")
      if(NOT OFT_USE_MPI)
        message( FATAL_ERROR "STRUMPACK built with MPI support, which requires OFT_USE_MPI" )
      endif()
      find_library(SCALAPACK_LIBRARY
        NAMES scalapack scalapack-openmpi scalapack-mpich
        HINTS ${OFT_SCALAPACK_ROOT}
        PATH_SUFFIXES lib lib64
      )
      if(NOT SCALAPACK_LIBRARY)
        message( FATAL_ERROR "STRUMPACK built with MPI support, but ScaLAPACK was not found (set OFT_SCALAPACK_ROOT)" )
      endif()
      set(OFT_STRUMPACK_MPI TRUE)
      list(APPEND OFT_STRUMPACK_LIBRARIES ${SCALAPACK_LIBRARY})
    endif()
    if(config_file MATCHES "\n#define STRUMPACK_USE_HIP[ \n]")
      set(OFT_STRUMPACK_HIP TRUE)
      if(config_file MATCHES "\n#define STRUMPACK_USE_MAGMA[ \n]")
        find_library(MAGMA_LIBRARY
          NAMES magma
          HINTS ${OFT_MAGMA_ROOT}
          PATH_SUFFIXES lib lib64
        )
        if(NOT MAGMA_LIBRARY)
          message( FATAL_ERROR "STRUMPACK built with MAGMA support, but MAGMA was not found (set OFT_MAGMA_ROOT)" )
        endif()
        set(OFT_STRUMPACK_MAGMA TRUE)
        list(APPEND OFT_STRUMPACK_LIBRARIES ${MAGMA_LIBRARY})
      endif()
      # Libraries used by STRUMPACK (also for LU factorizations of its dense blocks), not called by OFT
      foreach(lib rocsolver hipblas hipsparse rocblas amdhip64)
        find_library(ROCM_${lib}_LIBRARY ${lib} HINTS ${OFT_ROCM_HINTS} $ENV{ROCM_PATH} /opt/rocm PATH_SUFFIXES lib)
        if(NOT ROCM_${lib}_LIBRARY)
          message( FATAL_ERROR "STRUMPACK built with HIP support, but the ROCm library \"${lib}\" was not found (set ROCM_PATH)" )
        endif()
        list(APPEND OFT_STRUMPACK_LIBRARIES ${ROCM_${lib}_LIBRARY})
      endforeach()
      if(NOT OFT_GPU_BACKEND STREQUAL "amd")
        message( STATUS "STRUMPACK built with HIP support, but only the CPU is used without OFT_GPU_BACKEND=amd" )
      elseif(NOT OFT_STRUMPACK_MAGMA)
        message( STATUS "STRUMPACK built with HIP support, but solves use the CPU without MAGMA" )
      endif()
    endif()
    foreach(feature CUDA SYCL)
      if(config_file MATCHES "\n#define STRUMPACK_USE_${feature}[ \n]")
        message( FATAL_ERROR "STRUMPACK built with ${feature} support, which is not supported by OFT" )
      endif()
    endforeach()
    foreach(feature SCOTCH PTSCOTCH PARMETIS ZFP SZ3 BPACK SLATE_SCALAPACK COMBBLAS KBLAS PAPI MATLAB)
      if(config_file MATCHES "\n#define STRUMPACK_USE_${feature}[ \n]")
        message( FATAL_ERROR "STRUMPACK built with ${feature} support, which is not supported by OFT" )
      endif()
    endforeach()
    if((config_file MATCHES "\n#define STRUMPACK_USE_OPENMP[ \n]") AND (NOT OFT_USE_OpenMP))
      message( FATAL_ERROR "STRUMPACK built with OpenMP support, which requires OFT_USE_OpenMP" )
    endif()
  else()
    message( STATUS "Found STRUMPACK but could not find \"StrumpackConfig.h\" to check configuration" )
  endif()
endif()
