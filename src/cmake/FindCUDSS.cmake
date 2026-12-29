# FindCUDSS.cmake
#
# Finds the NVIDIA cuDSS library (version 1.0 or later) and the CUDA runtime
# for use with the Open FUSION Toolkit. Set `OFT_CUDSS_ROOT` to the folder
# containing cuDSS's "include" and "lib" folders. The CUDA toolkit is located
# from `CUDAToolkit_ROOT` or the `nvcc` on the current path, and must have the
# same major version as the cuDSS build (cuDSS is released for each separately).
#
# cuDSS needs cuBLAS and NVRTC from the same toolkit, which are linked explicitly so
# that they are found at run time. The NVIDIA HPC SDK keeps cuBLAS in its own folder.
#
# This will define the following variables
#
#    CUDSS_FOUND
#    CUDSS_VERSION
#    CUDSS_INCLUDE_DIRS (cuDSS and CUDA runtime)
#    CUDSS_LIBRARIES (cuDSS, cuBLAS, NVRTC, and CUDA runtime)
#
# Author: Chris Hansen

find_package(CUDAToolkit QUIET)

find_path(CUDSS_INCLUDE_DIR
  NAMES cudss.h
  HINTS ${OFT_CUDSS_ROOT}
  PATH_SUFFIXES include
)

# Some packages install one folder per major version of CUDA
find_library(CUDSS_LIBRARY
  NAMES cudss
  HINTS ${OFT_CUDSS_ROOT}
  PATH_SUFFIXES lib lib64 lib/${CUDAToolkit_VERSION_MAJOR} libcudss/${CUDAToolkit_VERSION_MAJOR}
)

foreach(lib cublas nvrtc)
  find_library(CUDSS_${lib}_LIBRARY
    NAMES ${lib}
    HINTS
      ${CUDAToolkit_LIBRARY_DIR}
      ${CUDAToolkit_LIBRARY_DIR}/../../../math_libs/${CUDAToolkit_VERSION_MAJOR}.${CUDAToolkit_VERSION_MINOR}/lib64
  )
endforeach()

if(CUDSS_INCLUDE_DIR)
  file(STRINGS "${CUDSS_INCLUDE_DIR}/cudss.h" cudss_defines REGEX "#define[ \t]+CUDSS_(VERSION_)?(MAJOR|MINOR|PATCH)")
  foreach(part MAJOR MINOR PATCH)
    if(cudss_defines MATCHES "CUDSS_(VERSION_)?${part}[ \t]+([0-9]+)")
      set(cudss_${part} ${CMAKE_MATCH_2})
    endif()
  endforeach()
  if(DEFINED cudss_MAJOR AND DEFINED cudss_MINOR AND DEFINED cudss_PATCH)
    set(CUDSS_VERSION "${cudss_MAJOR}.${cudss_MINOR}.${cudss_PATCH}")
  endif()
endif()

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(CUDSS
  REQUIRED_VARS
    CUDSS_LIBRARY
    CUDSS_INCLUDE_DIR
    CUDAToolkit_INCLUDE_DIRS
    CUDA_cudart_LIBRARY
    CUDSS_cublas_LIBRARY
    CUDSS_nvrtc_LIBRARY
  VERSION_VAR CUDSS_VERSION
)

if(CUDSS_FOUND)
  set(CUDSS_INCLUDE_DIRS ${CUDSS_INCLUDE_DIR} ${CUDAToolkit_INCLUDE_DIRS})
  # cuBLAS and NVRTC are only used by cuDSS, so the linker would drop them by default
  set(CUDSS_LIBRARIES ${CUDSS_LIBRARY} "-Wl,--push-state,--no-as-needed" ${CUDSS_cublas_LIBRARY}
    ${CUDSS_nvrtc_LIBRARY} "-Wl,--pop-state" ${CUDA_cudart_LIBRARY})
endif()
