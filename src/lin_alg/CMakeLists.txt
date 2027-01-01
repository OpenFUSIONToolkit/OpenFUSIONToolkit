set( LA_OBJS
  lin_alg_base.F90
  native_kernels.F90
  native_kernels_dev.F90
  gpu_lib.F90
  native_la.F90
  native_overlap.F90
  petsc_la.F90
  deriv_matrices.F90
)
set( SOLVER_OBJS
  solver_base.F90
  native_solvers.F90
  petsc_solvers.F90
  superlu_bridge.c
  superlu_s_bridge.c
  superlu_dist_bridge.c
  superlu_dist_s_bridge.c
  umfpack_bridge.c
  strumpack_bridge.cxx
  mkl_bridge.c
  cudss_bridge.c
  oft_arpack.F90
  oft_lu.F90
)
set( MGMT_OBJS
  lin_alg_utils.F90
  solver_utils.F90
)

# GPU backend (library interface)
if( OFT_GPU_BACKEND STREQUAL "nvidia" )
  list( APPEND SOLVER_OBJS gpu_nvidia_bridge.c )
elseif( OFT_GPU_BACKEND STREQUAL "amd" )
  list( APPEND SOLVER_OBJS gpu_amd_bridge.c )
  # ROCm headers are only used by this file
  set_source_files_properties( gpu_amd_bridge.c PROPERTIES
    INCLUDE_DIRECTORIES "${ROCM_INCLUDE_DIR}" COMPILE_DEFINITIONS "__HIP_PLATFORM_AMD__" )
endif()

add_library( oftla
  ${LA_OBJS}
  ${SOLVER_OBJS}
  ${MGMT_OBJS}
)

# STRUMPACK C++ interface requires C++17
if( OFT_STRUMPACK_FOUND )
  target_compile_features( oftla PRIVATE cxx_std_17 )
  # C++ sources are not compiled with the MPI compiler wrappers
  if( OFT_STRUMPACK_MPI )
    target_include_directories( oftla PRIVATE ${MPI_C_INCLUDE_DIRS} )
  endif()
endif()

# CUDA headers are only used by the cuDSS interface
if( OFT_USE_CUDSS )
  set_source_files_properties( cudss_bridge.c PROPERTIES INCLUDE_DIRECTORIES "${CUDSS_INCLUDE_DIRS}" )
endif()
