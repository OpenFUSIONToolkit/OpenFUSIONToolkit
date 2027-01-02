!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file oft_device.F90
!
!> Device copies of host arrays for GPU offload, and their kernels
!------------------------------------------------------------------------------
!> Device kernels of @ref oft_device
!!
!! @warning Modules with `target` regions must not use @ref oft_base, directly or through other
!! modules. With NVHPC (26.5, 26.9 and 26.11) every target region fails to compile ("No device symbol for
!! address reference") if a module used by the host module has `threadprivate` variables, even
!! when they are private or excluded with `ONLY`. Keep kernels in their own modules, which only
!! use @ref oft_local. Other `target` directives (eg. `target update`) are not affected.
!!
!! @warning Complex scalars that are used in a `target` region but set outside of it must be in a
!! `map(to: )` clause. With NVHPC (same versions) their values are wrong if they are `firstprivate`,
!! which is also the default, without any message.
!!
!! @ingroup doxy_oft_base
!------------------------------------------------------------------------------
MODULE oft_device_kernels
USE oft_local, ONLY: i4, i8
IMPLICIT NONE
PRIVATE
PUBLIC oft_dk_fill_stale
CONTAINS
!------------------------------------------------------------------------------
!> Set all entries of an array on the device to -1
!------------------------------------------------------------------------------
SUBROUTINE oft_dk_fill_stale(n,words)
INTEGER(i8), INTENT(in) :: n !< Number of entries
INTEGER(i4), INTENT(inout) :: words(n) !< Array, must have a device copy
INTEGER(i8) :: i
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(alloc: words)
#endif
DO i=1,n
  words(i)=-1
END DO
END SUBROUTINE oft_dk_fill_stale
END MODULE oft_device_kernels
!------------------------------------------------------------------------------
!> Device copies of host arrays for GPU offload
!!
!! `map` clauses do not copy an array that is already on the device, even if its values
!! changed on the host, so arrays that stay there between kernels need a record of which
!! copy is current. An @ref oft_dev_array holds that record for one contiguous host array.
!!
!! This module is for types that own arrays (eg. native vectors and matrices), not for the
!! code that uses them. Each function of such a type that reads or changes the array makes
!! the calls below, so its callers do not have to know where the data is. Kernels that only
!! use temporary or host data need `map` clauses, but not this module.
!!
!! Data is only moved when a stale copy is needed:
!!
!! | Event | Call |
!! |-------|------|
!! | Host array is about to be read (or partly written) | @ref oft_dev_to_host before |
!! | Host array was written | @ref oft_dev_host_changed after |
!! | Device kernel is about to read (or partly write) | @ref oft_dev_to_device before |
!! | Device kernel wrote | @ref oft_dev_device_changed after |
!!
!! A kernel that sets every entry does not need @ref oft_dev_to_device. All of these calls
!! do nothing for an array without a device copy, so callers do not have to check for one.
!!
!! The backend is chosen when OFT is built (`OFT_GPU_BACKEND`):
!! - `none`: Device copies are never created.
!! - `nvidia`: OpenMP offload with the NVIDIA HPC SDK.
!! - `amd`: OpenMP offload with the ROCm compilers.
!! - `shadow`: For debugging without a GPU. The device copy is a second host array.
!!
!! With `OFT_GPU_FILL_STALE` (always on for `shadow`) stale copies are filled with NaN (-1 for
!! integers), so a missing call from the table above changes results instead of going
!! unnoticed.
!!
!! Backends that run on a GPU manage device memory with OpenMP directives in this
!! module (`target enter data`, `target update` and `target exit data`). The C interface in
!! `oft_device_bridge.h` is only for backends without OpenMP offload, such as `shadow`.
!!
!! @note Several OpenMP threads may make the same call for one array at the same time, eg.
!! when they all read it or add to different entries on the host. Changing an array on the
!! host and on the device at the same time is not allowed.
!!
!! @authors Chris Hansen
!! @date December 2026
!! @ingroup doxy_oft_base
!--------------------------------------------------------------------------------
MODULE oft_device
USE, INTRINSIC :: iso_c_binding, ONLY: c_ptr, c_int, c_int8_t, c_size_t, c_null_ptr, c_loc, c_associated, &
  c_f_pointer
USE oft_base
USE oft_device_kernels, ONLY: oft_dk_fill_stale
IMPLICIT NONE
#include "local.h"
PRIVATE
#ifdef OFT_GPU_FILL_STALE
LOGICAL, PARAMETER, PUBLIC :: oft_dev_fill_stale = .TRUE. !< Fill out-of-date copies with NaN (-1 for integers)?
#else
LOGICAL, PARAMETER, PUBLIC :: oft_dev_fill_stale = .FALSE. !< Fill out-of-date copies with NaN (-1 for integers)?
#endif
!------------------------------------------------------------------------------
!> Device copy of a contiguous host array
!!
!! Embed by value in the object that owns the host array. Copies of that object (eg. from
!! `ALLOCATE(...,source=)`) do not own the device copy. They are treated as having none by
!! @ref oft_dev_create, @ref oft_dev_delete and @ref oft_dev_reset, one of which must be
!! called before any other use. This also holds if the original no longer exists. Call
!! @ref oft_dev_to_host on the original before copying host values.
!!
!! Copies are detected from the address of this object, so it must stay at one address while
!! it has a device copy. Use it as a component of an object with the `TARGET` or `POINTER`
!! attribute, or as a variable with the `TARGET` attribute. As a copy may be placed at the
!! address of a deleted original, each device copy also has a unique number that is only
!! valid until it is removed.
!------------------------------------------------------------------------------
TYPE, PUBLIC :: oft_dev_array
  LOGICAL :: enabled = .FALSE. !< Array has a device copy
  LOGICAL :: host_valid = .TRUE. !< Host copy is current
  LOGICAL :: dev_valid = .FALSE. !< Device copy is current
  INTEGER(c_size_t) :: nbytes = 0 !< Size of array in bytes
  TYPE(c_ptr) :: host = c_null_ptr !< Address of host copy
  TYPE(c_ptr) :: dev = c_null_ptr !< Address to use in kernels (host address with OpenMP offload, as `map` clauses translate it)
  TYPE(c_ptr) :: owner = c_null_ptr !< Address of the object that created the device copy (detects copies)
  INTEGER(i8) :: id = 0 !< Unique number of the device copy (detects copies that outlive the original)
END TYPE oft_dev_array
!------------------------------------------------------------------------------
!> Counts of device transfers and memory
!------------------------------------------------------------------------------
TYPE, PUBLIC :: oft_dev_counts
  INTEGER(i8) :: nupload = 0 !< Number of host to device transfers
  INTEGER(i8) :: ndownload = 0 !< Number of device to host transfers
  INTEGER(i8) :: bytes_upload = 0 !< Bytes moved from host to device
  INTEGER(i8) :: bytes_download = 0 !< Bytes moved from device to host
  INTEGER(i8) :: bytes_alloc = 0 !< Device memory currently allocated in bytes
END TYPE oft_dev_counts
TYPE(oft_dev_counts), PUBLIC, PROTECTED :: oft_dev_stats !< Transfers since the last @ref oft_dev_reset_stats, and current memory
!------------------------------------------------------------------------------
!> Create the device copy of a host array
!!
!! Values are not moved until they are needed. Does nothing unless offload is enabled
!! (`oft_env%use_gpu`). The device copy must be removed with @ref oft_dev_delete before the
!! host array is deallocated or moved.
!!
!! The address of the host array is kept, so it must be a contiguous pointer or target.
!! Host memory can only have one device copy: arrays that are shared between objects need
!! one @ref oft_dev_array, stored with the owner of the array.
!------------------------------------------------------------------------------
INTERFACE oft_dev_create
  MODULE PROCEDURE dev_create_i1
  MODULE PROCEDURE dev_create_i4
  MODULE PROCEDURE dev_create_i8
  MODULE PROCEDURE dev_create_r4
  MODULE PROCEDURE dev_create_r8
  MODULE PROCEDURE dev_create_c4
  MODULE PROCEDURE dev_create_c8
END INTERFACE oft_dev_create
!------------------------------------------------------------------------------
!> Get the array to pass to device kernels
!!
!! Only valid for arrays with a device copy. Does not move data.
!------------------------------------------------------------------------------
INTERFACE oft_dev_get
  MODULE PROCEDURE dev_get_i1
  MODULE PROCEDURE dev_get_i4
  MODULE PROCEDURE dev_get_i8
  MODULE PROCEDURE dev_get_r4
  MODULE PROCEDURE dev_get_r8
  MODULE PROCEDURE dev_get_c4
  MODULE PROCEDURE dev_get_c8
END INTERFACE oft_dev_get
#if defined(OFT_GPU) && !defined(OFT_GPU_OFFLOAD)
!---Interface for backends without OpenMP offload, see "oft_device_bridge.h"
INTERFACE
!------------------------------------------------------------------------------
!> Allocate device memory
!------------------------------------------------------------------------------
  FUNCTION oft_dev_alloc_c(host,nbytes) RESULT(dev) BIND(C)
    IMPORT c_ptr, c_size_t
    TYPE(c_ptr), VALUE, INTENT(in) :: host !< Address of host copy
    INTEGER(c_size_t), VALUE, INTENT(in) :: nbytes !< Size in bytes
    TYPE(c_ptr) :: dev !< Address of device copy (null on failure)
  END FUNCTION oft_dev_alloc_c
!------------------------------------------------------------------------------
!> Free device memory
!------------------------------------------------------------------------------
  SUBROUTINE oft_dev_free_c(host,dev) BIND(C)
    IMPORT c_ptr
    TYPE(c_ptr), VALUE, INTENT(in) :: host !< Address of host copy
    TYPE(c_ptr), VALUE, INTENT(in) :: dev !< Address of device copy
  END SUBROUTINE oft_dev_free_c
!------------------------------------------------------------------------------
!> Copy from host to device
!------------------------------------------------------------------------------
  FUNCTION oft_dev_upload_c(dev,host,nbytes) RESULT(ierr) BIND(C)
    IMPORT c_ptr, c_size_t, c_int
    TYPE(c_ptr), VALUE, INTENT(in) :: dev !< Address of device copy
    TYPE(c_ptr), VALUE, INTENT(in) :: host !< Address of host copy
    INTEGER(c_size_t), VALUE, INTENT(in) :: nbytes !< Size in bytes
    INTEGER(c_int) :: ierr !< Error flag
  END FUNCTION oft_dev_upload_c
!------------------------------------------------------------------------------
!> Copy from device to host
!------------------------------------------------------------------------------
  FUNCTION oft_dev_download_c(host,dev,nbytes) RESULT(ierr) BIND(C)
    IMPORT c_ptr, c_size_t, c_int
    TYPE(c_ptr), VALUE, INTENT(in) :: host !< Address of host copy
    TYPE(c_ptr), VALUE, INTENT(in) :: dev !< Address of device copy
    INTEGER(c_size_t), VALUE, INTENT(in) :: nbytes !< Size in bytes
    INTEGER(c_int) :: ierr !< Error flag
  END FUNCTION oft_dev_download_c
END INTERFACE
#endif
#ifdef OFT_GPU_NVIDIA
INTERFACE
!------------------------------------------------------------------------------
!> Return unused memory held by the NVHPC runtime to the GPU
!------------------------------------------------------------------------------
  SUBROUTINE acc_clear_freelists() BIND(C,NAME="acc_clear_freelists")
  END SUBROUTINE acc_clear_freelists
END INTERFACE
!> Arrays with at least this size in bytes are returned to the GPU when they are freed
INTEGER(c_size_t), PARAMETER :: dev_return_size = 67108864_c_size_t
#endif
REAL(r8), TARGET :: dev_empty(1) = 0.d0 !< Address used for arrays without entries
INTEGER(i8) :: dev_last_id = 0 !< Last number given to a device copy
INTEGER(i4) :: dev_nlive = 0 !< Number of existing device copies
INTEGER(i8), ALLOCATABLE :: dev_live_ids(:) !< Numbers of existing device copies, in increasing order [>=dev_nlive]
PUBLIC oft_dev_create, oft_dev_delete, oft_dev_reset, oft_dev_get, oft_dev_use, oft_dev_use_vec, oft_dev_current, oft_dev_to_device, &
  oft_dev_to_host, oft_dev_device_changed, oft_dev_host_changed, oft_dev_reset_stats
CONTAINS
!------------------------------------------------------------------------------
!> Should work with a matrix of a given size be offloaded?
!!
!! See @ref oft_dev_use_vec for vector operations, which are only faster on a GPU for larger sizes.
!------------------------------------------------------------------------------
FUNCTION oft_dev_use(n) RESULT(use_dev)
INTEGER(i4), INTENT(in) :: n !< Problem size (eg. number of rows)
LOGICAL :: use_dev !< Offload is enabled and `n` is at least `oft_env%gpu_min_size`
use_dev=oft_env%use_gpu.AND.(n>=oft_env%gpu_min_size)
END FUNCTION oft_dev_use
!------------------------------------------------------------------------------
!> Should operations on vectors of a given size be offloaded?
!------------------------------------------------------------------------------
FUNCTION oft_dev_use_vec(n) RESULT(use_dev)
INTEGER(i4), INTENT(in) :: n !< Number of local entries
LOGICAL :: use_dev !< Offload is enabled and `n` is at least `oft_env%gpu_min_vec_size`
use_dev=oft_env%use_gpu.AND.(n>=oft_env%gpu_min_vec_size)
END FUNCTION oft_dev_use_vec
#ifdef OFT_GPU
!------------------------------------------------------------------------------
!> Get an array as 4-byte integers, to move or fill it without knowing its type
!!
!! The size of all supported types is a multiple of 4 bytes.
!------------------------------------------------------------------------------
SUBROUTINE dev_words(ptr,nbytes,words)
TYPE(c_ptr), INTENT(in) :: ptr !< Address of array
INTEGER(c_size_t), INTENT(in) :: nbytes !< Size of array in bytes
INTEGER(i4), POINTER, CONTIGUOUS, INTENT(out) :: words(:) !< Array as integers
CALL C_F_POINTER(ptr,words,[nbytes/4_c_size_t])
END SUBROUTINE dev_words
!------------------------------------------------------------------------------
!> Allocate device memory for a host array, without copying values
!------------------------------------------------------------------------------
SUBROUTINE dev_mem_alloc(self)
TYPE(oft_dev_array), INTENT(inout) :: self !< Device array (`host` and `nbytes` must be set)
#ifdef OFT_GPU_OFFLOAD
INTEGER(i4), POINTER, CONTIGUOUS :: words(:)
CALL dev_words(self%host,self%nbytes,words)
CALL dev_map_alloc(SIZE(words,KIND=i8),words)
self%dev=self%host
#else
self%dev=oft_dev_alloc_c(self%host,self%nbytes)
IF(.NOT.C_ASSOCIATED(self%dev))CALL oft_abort('Device memory allocation failed','oft_dev_create',__FILE__)
#endif
END SUBROUTINE dev_mem_alloc
!------------------------------------------------------------------------------
!> Free the device memory of a host array
!!
!! The NVHPC runtime (26.5 to 26.11) keeps freed memory for its own later use, where cuDSS, cuSOLVER and
!! other libraries cannot allocate it. Its environment variables do not change this, so
!! memory of large arrays is returned explicitly, which takes about 20 ms. Small arrays (eg. vectors)
!! are left to the runtime, as they are created and deleted often.
!------------------------------------------------------------------------------
SUBROUTINE dev_mem_free(self)
TYPE(oft_dev_array), INTENT(in) :: self !< Device array
#ifdef OFT_GPU_OFFLOAD
INTEGER(i4), POINTER, CONTIGUOUS :: words(:)
CALL dev_words(self%host,self%nbytes,words)
CALL dev_map_delete(SIZE(words,KIND=i8),words)
#ifdef OFT_GPU_NVIDIA
IF(self%nbytes>=dev_return_size)THEN
  !$omp critical (oft_dev_update)
  CALL acc_clear_freelists()
  !$omp end critical (oft_dev_update)
END IF
#endif
#else
CALL oft_dev_free_c(self%host,self%dev)
#endif
END SUBROUTINE dev_mem_free
!------------------------------------------------------------------------------
!> Copy an array from host to device
!------------------------------------------------------------------------------
SUBROUTINE dev_mem_upload(self)
TYPE(oft_dev_array), INTENT(in) :: self !< Device array
#ifdef OFT_GPU_OFFLOAD
INTEGER(i4), POINTER, CONTIGUOUS :: words(:)
CALL dev_words(self%host,self%nbytes,words)
CALL dev_map_update_to(SIZE(words,KIND=i8),words)
#else
IF(oft_dev_upload_c(self%dev,self%host,self%nbytes)/=0)CALL oft_abort( &
  'Transfer to device failed','oft_dev_to_device',__FILE__)
#endif
END SUBROUTINE dev_mem_upload
!------------------------------------------------------------------------------
!> Copy an array from device to host
!------------------------------------------------------------------------------
SUBROUTINE dev_mem_download(self)
TYPE(oft_dev_array), INTENT(in) :: self !< Device array
#ifdef OFT_GPU_OFFLOAD
INTEGER(i4), POINTER, CONTIGUOUS :: words(:)
CALL dev_words(self%host,self%nbytes,words)
CALL dev_map_update_from(SIZE(words,KIND=i8),words)
#else
IF(oft_dev_download_c(self%host,self%dev,self%nbytes)/=0)CALL oft_abort( &
  'Transfer from device failed','oft_dev_to_host',__FILE__)
#endif
END SUBROUTINE dev_mem_download
!------------------------------------------------------------------------------
!> Overwrite a stale copy, so that later use is noticed (only with `OFT_GPU_FILL_STALE`)
!!
!! All bits are set, which is NaN for real and complex values and -1 for integers.
!------------------------------------------------------------------------------
SUBROUTINE dev_mem_fill(self,on_device)
TYPE(oft_dev_array), INTENT(in) :: self !< Device array
LOGICAL, INTENT(in) :: on_device !< Fill the device copy, instead of the host copy?
INTEGER(i4), POINTER, CONTIGUOUS :: words(:)
IF((.NOT.oft_dev_fill_stale).OR.(self%nbytes<=0))RETURN
IF(on_device)THEN
  CALL dev_words(self%dev,self%nbytes,words)
  CALL oft_dk_fill_stale(SIZE(words,KIND=i8),words)
ELSE
  CALL dev_words(self%host,self%nbytes,words)
  words=-1
END IF
END SUBROUTINE dev_mem_fill
#ifdef OFT_GPU_OFFLOAD
!------------------------------------------------------------------------------
!> Allocate device memory for a plain array
!------------------------------------------------------------------------------
SUBROUTINE dev_map_alloc(n,words)
INTEGER(i8), INTENT(in) :: n !< Number of entries
INTEGER(i4), INTENT(inout) :: words(n) !< Host array
!$omp target enter data map(alloc: words)
END SUBROUTINE dev_map_alloc
!------------------------------------------------------------------------------
!> Free device memory of a plain array
!------------------------------------------------------------------------------
SUBROUTINE dev_map_delete(n,words)
INTEGER(i8), INTENT(in) :: n !< Number of entries
INTEGER(i4), INTENT(inout) :: words(n) !< Host array
!$omp target exit data map(delete: words)
END SUBROUTINE dev_map_delete
!------------------------------------------------------------------------------
!> Copy a plain array to the device
!------------------------------------------------------------------------------
SUBROUTINE dev_map_update_to(n,words)
INTEGER(i8), INTENT(in) :: n !< Number of entries
INTEGER(i4), INTENT(in) :: words(n) !< Host array
!$omp target update to(words)
END SUBROUTINE dev_map_update_to
!------------------------------------------------------------------------------
!> Copy a plain array from the device
!------------------------------------------------------------------------------
SUBROUTINE dev_map_update_from(n,words)
INTEGER(i8), INTENT(in) :: n !< Number of entries
INTEGER(i4), INTENT(inout) :: words(n) !< Host array
!$omp target update from(words)
END SUBROUTINE dev_map_update_from
#endif
#endif
!------------------------------------------------------------------------------
!> Create the device copy of a host array from its address and size
!------------------------------------------------------------------------------
SUBROUTINE dev_create(self,host,nbytes)
TYPE(oft_dev_array), TARGET, INTENT(inout) :: self !< Device array
TYPE(c_ptr), INTENT(in) :: host !< Address of host array
INTEGER(c_size_t), INTENT(in) :: nbytes !< Size of host array in bytes
#ifdef OFT_GPU
IF(dev_exists(self))CALL oft_abort('Array already has a device copy','oft_dev_create',__FILE__)
self%nbytes=nbytes
self%host=host
IF(nbytes>0)THEN
  CALL dev_mem_alloc(self)
  CALL dev_mem_fill(self,.TRUE.)
ELSE ! Local parts of distributed arrays may be empty
  self%dev=C_LOC(dev_empty)
END IF
self%host_valid=.TRUE.
self%dev_valid=.FALSE.
self%owner=C_LOC(self)
self%enabled=.TRUE.
CALL dev_register(self%id)
!$omp atomic
oft_dev_stats%bytes_alloc=oft_dev_stats%bytes_alloc+INT(nbytes,i8)
#endif
END SUBROUTINE dev_create
!------------------------------------------------------------------------------
!> Create the device copy of an array of 1-byte integers
!!
!! The size of the array must be a multiple of 4 (see @ref dev_words), so it may have to be
!! allocated with unused entries at the end.
!------------------------------------------------------------------------------
SUBROUTINE dev_create_i1(self,host)
TYPE(oft_dev_array), TARGET, INTENT(inout) :: self !< Device array
INTEGER(c_int8_t), POINTER, CONTIGUOUS, INTENT(in) :: host(:) !< Host array
IF(.NOT.oft_env%use_gpu)RETURN
IF(.NOT.ASSOCIATED(host))CALL oft_abort('Host array is not allocated','oft_dev_create',__FILE__)
IF(MOD(SIZE(host,KIND=i8),4_i8)/=0)CALL oft_abort('Size of 1-byte array is not a multiple of 4', &
  'oft_dev_create',__FILE__)
IF(SIZE(host,KIND=i8)>0)THEN
  CALL dev_create(self,C_LOC(host),SIZE(host,KIND=c_size_t))
ELSE
  CALL dev_create(self,C_LOC(dev_empty),0_c_size_t)
END IF
END SUBROUTINE dev_create_i1
!------------------------------------------------------------------------------
!> Create the device copy of an integer array
!------------------------------------------------------------------------------
SUBROUTINE dev_create_i4(self,host)
TYPE(oft_dev_array), TARGET, INTENT(inout) :: self !< Device array
INTEGER(i4), POINTER, CONTIGUOUS, INTENT(in) :: host(:) !< Host array
IF(.NOT.oft_env%use_gpu)RETURN
IF(.NOT.ASSOCIATED(host))CALL oft_abort('Host array is not allocated','oft_dev_create',__FILE__)
IF(SIZE(host,KIND=i8)>0)THEN
  CALL dev_create(self,C_LOC(host),SIZE(host,KIND=c_size_t)*4_c_size_t)
ELSE
  CALL dev_create(self,C_LOC(dev_empty),0_c_size_t)
END IF
END SUBROUTINE dev_create_i4
!------------------------------------------------------------------------------
!> Create the device copy of an 8-byte integer array
!------------------------------------------------------------------------------
SUBROUTINE dev_create_i8(self,host)
TYPE(oft_dev_array), TARGET, INTENT(inout) :: self !< Device array
INTEGER(i8), POINTER, CONTIGUOUS, INTENT(in) :: host(:) !< Host array
IF(.NOT.oft_env%use_gpu)RETURN
IF(.NOT.ASSOCIATED(host))CALL oft_abort('Host array is not allocated','oft_dev_create',__FILE__)
IF(SIZE(host,KIND=i8)>0)THEN
  CALL dev_create(self,C_LOC(host),SIZE(host,KIND=c_size_t)*8_c_size_t)
ELSE
  CALL dev_create(self,C_LOC(dev_empty),0_c_size_t)
END IF
END SUBROUTINE dev_create_i8
!------------------------------------------------------------------------------
!> Create the device copy of a single-precision real array
!------------------------------------------------------------------------------
SUBROUTINE dev_create_r4(self,host)
TYPE(oft_dev_array), TARGET, INTENT(inout) :: self !< Device array
REAL(r4), POINTER, CONTIGUOUS, INTENT(in) :: host(:) !< Host array
IF(.NOT.oft_env%use_gpu)RETURN
IF(.NOT.ASSOCIATED(host))CALL oft_abort('Host array is not allocated','oft_dev_create',__FILE__)
IF(SIZE(host,KIND=i8)>0)THEN
  CALL dev_create(self,C_LOC(host),SIZE(host,KIND=c_size_t)*4_c_size_t)
ELSE
  CALL dev_create(self,C_LOC(dev_empty),0_c_size_t)
END IF
END SUBROUTINE dev_create_r4
!------------------------------------------------------------------------------
!> Create the device copy of a real array
!------------------------------------------------------------------------------
SUBROUTINE dev_create_r8(self,host)
TYPE(oft_dev_array), TARGET, INTENT(inout) :: self !< Device array
REAL(r8), POINTER, CONTIGUOUS, INTENT(in) :: host(:) !< Host array
IF(.NOT.oft_env%use_gpu)RETURN
IF(.NOT.ASSOCIATED(host))CALL oft_abort('Host array is not allocated','oft_dev_create',__FILE__)
IF(SIZE(host,KIND=i8)>0)THEN
  CALL dev_create(self,C_LOC(host),SIZE(host,KIND=c_size_t)*8_c_size_t)
ELSE
  CALL dev_create(self,C_LOC(dev_empty),0_c_size_t)
END IF
END SUBROUTINE dev_create_r8
!------------------------------------------------------------------------------
!> Create the device copy of a single-precision complex array
!------------------------------------------------------------------------------
SUBROUTINE dev_create_c4(self,host)
TYPE(oft_dev_array), TARGET, INTENT(inout) :: self !< Device array
COMPLEX(c4), POINTER, CONTIGUOUS, INTENT(in) :: host(:) !< Host array
IF(.NOT.oft_env%use_gpu)RETURN
IF(.NOT.ASSOCIATED(host))CALL oft_abort('Host array is not allocated','oft_dev_create',__FILE__)
IF(SIZE(host,KIND=i8)>0)THEN
  CALL dev_create(self,C_LOC(host),SIZE(host,KIND=c_size_t)*8_c_size_t)
ELSE
  CALL dev_create(self,C_LOC(dev_empty),0_c_size_t)
END IF
END SUBROUTINE dev_create_c4
!------------------------------------------------------------------------------
!> Create the device copy of a complex array
!------------------------------------------------------------------------------
SUBROUTINE dev_create_c8(self,host)
TYPE(oft_dev_array), TARGET, INTENT(inout) :: self !< Device array
COMPLEX(c8), POINTER, CONTIGUOUS, INTENT(in) :: host(:) !< Host array
IF(.NOT.oft_env%use_gpu)RETURN
IF(.NOT.ASSOCIATED(host))CALL oft_abort('Host array is not allocated','oft_dev_create',__FILE__)
IF(SIZE(host,KIND=i8)>0)THEN
  CALL dev_create(self,C_LOC(host),SIZE(host,KIND=c_size_t)*16_c_size_t)
ELSE
  CALL dev_create(self,C_LOC(dev_empty),0_c_size_t)
END IF
END SUBROUTINE dev_create_c8
!------------------------------------------------------------------------------
!> Remove the device copy of an array
!!
!! Values are not moved. Call @ref oft_dev_to_host first if the host array is still needed.
!! On a copy of the object that created the device copy this only resets the copy.
!------------------------------------------------------------------------------
SUBROUTINE oft_dev_delete(self)
TYPE(oft_dev_array), TARGET, INTENT(inout) :: self !< Device array
#ifdef OFT_GPU
IF(dev_exists(self))THEN
  CALL dev_unregister(self%id)
  IF(self%nbytes>0)CALL dev_mem_free(self)
  !$omp atomic
  oft_dev_stats%bytes_alloc=oft_dev_stats%bytes_alloc-INT(self%nbytes,i8)
END IF
#endif
CALL dev_clear(self)
END SUBROUTINE oft_dev_delete
!------------------------------------------------------------------------------
!> Reset a copied object to one without a device copy, which stays with the original
!------------------------------------------------------------------------------
SUBROUTINE oft_dev_reset(self)
TYPE(oft_dev_array), TARGET, INTENT(inout) :: self !< Device array
IF(dev_exists(self))CALL oft_abort('Only copies can be reset, use "oft_dev_delete"','oft_dev_reset',__FILE__)
CALL dev_clear(self)
END SUBROUTINE oft_dev_reset
!------------------------------------------------------------------------------
!> Set all fields to their values for an array without a device copy
!------------------------------------------------------------------------------
SUBROUTINE dev_clear(self)
TYPE(oft_dev_array), INTENT(inout) :: self !< Device array
self%enabled=.FALSE.
self%host_valid=.TRUE.
self%dev_valid=.FALSE.
self%nbytes=0
self%host=c_null_ptr
self%dev=c_null_ptr
self%owner=c_null_ptr
self%id=0
END SUBROUTINE dev_clear
!------------------------------------------------------------------------------
!> Give a new device copy a unique number and record that it exists
!------------------------------------------------------------------------------
SUBROUTINE dev_register(id)
INTEGER(i8), INTENT(out) :: id !< Number of the device copy
INTEGER(i8), ALLOCATABLE :: tmp(:)
!$omp critical (oft_dev_ids)
IF(.NOT.ALLOCATED(dev_live_ids))ALLOCATE(dev_live_ids(64))
IF(dev_nlive==SIZE(dev_live_ids))THEN
  ALLOCATE(tmp(2*dev_nlive))
  tmp(1:dev_nlive)=dev_live_ids
  CALL MOVE_ALLOC(tmp,dev_live_ids)
END IF
dev_last_id=dev_last_id+1
id=dev_last_id
dev_nlive=dev_nlive+1
dev_live_ids(dev_nlive)=id
!$omp end critical (oft_dev_ids)
END SUBROUTINE dev_register
!------------------------------------------------------------------------------
!> Record that a device copy was removed
!------------------------------------------------------------------------------
SUBROUTINE dev_unregister(id)
INTEGER(i8), INTENT(in) :: id !< Number of the device copy
INTEGER(i4) :: i,k
!$omp critical (oft_dev_ids)
k=dev_find_id(id)
IF(k>0)THEN
  DO i=k+1,dev_nlive
    dev_live_ids(i-1)=dev_live_ids(i)
  END DO
  dev_nlive=dev_nlive-1
END IF
!$omp end critical (oft_dev_ids)
END SUBROUTINE dev_unregister
!------------------------------------------------------------------------------
!> Find the number of a device copy in the list of existing ones (binary search)
!!
!! @note Must be called inside the critical section `oft_dev_ids`
!------------------------------------------------------------------------------
FUNCTION dev_find_id(id) RESULT(k)
INTEGER(i8), INTENT(in) :: id !< Number of the device copy
INTEGER(i4) :: k !< Position in `dev_live_ids` (0 if the device copy does not exist)
INTEGER(i4) :: k1,k2
k1=1
k2=dev_nlive
DO WHILE(k1<=k2)
  k=(k1+k2)/2
  IF(dev_live_ids(k)==id)RETURN
  IF(dev_live_ids(k)<id)THEN
    k1=k+1
  ELSE
    k2=k-1
  END IF
END DO
k=0
END FUNCTION dev_find_id
!------------------------------------------------------------------------------
!> Does this object own a device copy that still exists?
!!
!! Unlike @ref dev_owned this also detects a copy that was placed at the address of a deleted
!! original. Used when device copies are created or removed.
!------------------------------------------------------------------------------
FUNCTION dev_exists(self) RESULT(exists)
TYPE(oft_dev_array), TARGET, INTENT(in) :: self !< Device array
LOGICAL :: exists !< Device copy exists and was created through `self`
exists=dev_owned(self)
IF(exists)THEN
  !$omp critical (oft_dev_ids)
  exists=dev_find_id(self%id)>0
  !$omp end critical (oft_dev_ids)
END IF
END FUNCTION dev_exists
!------------------------------------------------------------------------------
!> Does this object own a device copy, instead of being a copy of one that does?
!------------------------------------------------------------------------------
FUNCTION dev_owned(self) RESULT(owned)
TYPE(oft_dev_array), TARGET, INTENT(in) :: self !< Device array
LOGICAL :: owned !< Device copy exists and was created through `self`
owned=self%enabled
IF(owned)owned=C_ASSOCIATED(self%owner,C_LOC(self))
END FUNCTION dev_owned
!------------------------------------------------------------------------------
!> Stop if a device array is a copy that does not own its device memory
!------------------------------------------------------------------------------
SUBROUTINE dev_check_owner(self,sname)
TYPE(oft_dev_array), TARGET, INTENT(in) :: self !< Device array
CHARACTER(LEN=*), INTENT(in) :: sname !< Name of calling subroutine
IF(.NOT.dev_owned(self))CALL oft_abort( &
  'Object with a device array was copied without calling "oft_dev_reset"',sname,__FILE__)
END SUBROUTINE dev_check_owner
!------------------------------------------------------------------------------
!> Get the state of both copies
!------------------------------------------------------------------------------
SUBROUTINE dev_get_state(self,host_valid,dev_valid)
TYPE(oft_dev_array), INTENT(in) :: self !< Device array
LOGICAL, INTENT(out) :: host_valid !< Host copy is current
LOGICAL, INTENT(out) :: dev_valid !< Device copy is current
!$omp atomic read seq_cst
host_valid=self%host_valid
!$omp atomic read seq_cst
dev_valid=self%dev_valid
END SUBROUTINE dev_get_state
!------------------------------------------------------------------------------
!> Find out which copies of an array are current, eg. to choose where to use it
!!
!! Arrays without a device copy are only current on the host. At least one copy is always
!! current.
!------------------------------------------------------------------------------
SUBROUTINE oft_dev_current(self,on_host,on_device)
TYPE(oft_dev_array), INTENT(in) :: self !< Device array
LOGICAL, INTENT(out) :: on_host !< Host copy is current
LOGICAL, INTENT(out) :: on_device !< Device copy exists and is current
on_host=.TRUE.
on_device=.FALSE.
IF(self%enabled)CALL dev_get_state(self,on_host,on_device)
END SUBROUTINE oft_dev_current
!------------------------------------------------------------------------------
!> Make the device copy current
!------------------------------------------------------------------------------
SUBROUTINE oft_dev_to_device(self)
TYPE(oft_dev_array), TARGET, INTENT(inout) :: self !< Device array
LOGICAL :: host_valid,dev_valid
IF(.NOT.self%enabled)RETURN
#ifdef OFT_GPU
CALL dev_check_owner(self,'oft_dev_to_device')
CALL dev_get_state(self,host_valid,dev_valid)
IF(dev_valid)RETURN
!$omp critical (oft_dev_update)
!---Another thread may have finished the transfer
CALL dev_get_state(self,host_valid,dev_valid)
IF(.NOT.dev_valid)THEN
  IF(self%nbytes>0)THEN
    CALL dev_mem_upload(self)
    oft_dev_stats%nupload=oft_dev_stats%nupload+1
    oft_dev_stats%bytes_upload=oft_dev_stats%bytes_upload+INT(self%nbytes,i8)
  END IF
  !$omp atomic write seq_cst
  self%dev_valid=.TRUE.
END IF
!$omp end critical (oft_dev_update)
#endif
END SUBROUTINE oft_dev_to_device
!------------------------------------------------------------------------------
!> Make the host copy current
!------------------------------------------------------------------------------
SUBROUTINE oft_dev_to_host(self)
TYPE(oft_dev_array), TARGET, INTENT(inout) :: self !< Device array
LOGICAL :: host_valid,dev_valid
IF(.NOT.self%enabled)RETURN
#ifdef OFT_GPU
CALL dev_check_owner(self,'oft_dev_to_host')
CALL dev_get_state(self,host_valid,dev_valid)
IF(host_valid)RETURN
!$omp critical (oft_dev_update)
!---Another thread may have finished the transfer
CALL dev_get_state(self,host_valid,dev_valid)
IF(.NOT.host_valid)THEN
  IF(self%nbytes>0)THEN
    CALL dev_mem_download(self)
    oft_dev_stats%ndownload=oft_dev_stats%ndownload+1
    oft_dev_stats%bytes_download=oft_dev_stats%bytes_download+INT(self%nbytes,i8)
  END IF
  !$omp atomic write seq_cst
  self%host_valid=.TRUE.
END IF
!$omp end critical (oft_dev_update)
#endif
END SUBROUTINE oft_dev_to_host
!------------------------------------------------------------------------------
!> Record that a kernel changed the device copy, which makes the host copy stale
!!
!! Returns at once if the host copy is already stale.
!------------------------------------------------------------------------------
SUBROUTINE oft_dev_device_changed(self)
TYPE(oft_dev_array), TARGET, INTENT(inout) :: self !< Device array
LOGICAL :: host_valid,dev_valid
IF(.NOT.self%enabled)RETURN
#ifdef OFT_GPU
CALL dev_check_owner(self,'oft_dev_device_changed')
CALL dev_get_state(self,host_valid,dev_valid)
IF(dev_valid.AND.(.NOT.host_valid))RETURN
!$omp critical (oft_dev_update)
CALL dev_get_state(self,host_valid,dev_valid)
!$omp atomic write seq_cst
self%dev_valid=.TRUE.
!$omp atomic write seq_cst
self%host_valid=.FALSE.
IF(host_valid)CALL dev_mem_fill(self,.FALSE.)
!$omp end critical (oft_dev_update)
#endif
END SUBROUTINE oft_dev_device_changed
!------------------------------------------------------------------------------
!> Record that the host copy was changed, which makes the device copy stale
!!
!! Returns at once if the device copy is already stale, so it may be called for each of many
!! small changes (eg. matrix assembly by several threads).
!------------------------------------------------------------------------------
SUBROUTINE oft_dev_host_changed(self)
TYPE(oft_dev_array), TARGET, INTENT(inout) :: self !< Device array
LOGICAL :: host_valid,dev_valid
IF(.NOT.self%enabled)RETURN
#ifdef OFT_GPU
CALL dev_check_owner(self,'oft_dev_host_changed')
CALL dev_get_state(self,host_valid,dev_valid)
IF(host_valid.AND.(.NOT.dev_valid))RETURN
!$omp critical (oft_dev_update)
CALL dev_get_state(self,host_valid,dev_valid)
!$omp atomic write seq_cst
self%host_valid=.TRUE.
!$omp atomic write seq_cst
self%dev_valid=.FALSE.
IF(dev_valid)CALL dev_mem_fill(self,.TRUE.)
!$omp end critical (oft_dev_update)
#endif
END SUBROUTINE oft_dev_host_changed
!------------------------------------------------------------------------------
!> Get the address of the array to pass to device kernels
!------------------------------------------------------------------------------
FUNCTION dev_kernel_ptr(self) RESULT(ptr)
TYPE(oft_dev_array), TARGET, INTENT(in) :: self !< Device array
TYPE(c_ptr) :: ptr !< Address to use in kernels
IF(.NOT.self%enabled)CALL oft_abort('Array has no device copy','oft_dev_get',__FILE__)
CALL dev_check_owner(self,'oft_dev_get')
ptr=self%dev
END FUNCTION dev_kernel_ptr
!------------------------------------------------------------------------------
!> Get array of 1-byte integers to pass to device kernels
!------------------------------------------------------------------------------
SUBROUTINE dev_get_i1(self,array)
TYPE(oft_dev_array), TARGET, INTENT(in) :: self !< Device array
INTEGER(c_int8_t), POINTER, CONTIGUOUS, INTENT(out) :: array(:) !< Array for use in kernels
CALL C_F_POINTER(dev_kernel_ptr(self),array,[self%nbytes])
END SUBROUTINE dev_get_i1
!------------------------------------------------------------------------------
!> Get integer array to pass to device kernels
!------------------------------------------------------------------------------
SUBROUTINE dev_get_i4(self,array)
TYPE(oft_dev_array), TARGET, INTENT(in) :: self !< Device array
INTEGER(i4), POINTER, CONTIGUOUS, INTENT(out) :: array(:) !< Array for use in kernels
CALL C_F_POINTER(dev_kernel_ptr(self),array,[self%nbytes/4_c_size_t])
END SUBROUTINE dev_get_i4
!------------------------------------------------------------------------------
!> Get 8-byte integer array to pass to device kernels
!------------------------------------------------------------------------------
SUBROUTINE dev_get_i8(self,array)
TYPE(oft_dev_array), TARGET, INTENT(in) :: self !< Device array
INTEGER(i8), POINTER, CONTIGUOUS, INTENT(out) :: array(:) !< Array for use in kernels
CALL C_F_POINTER(dev_kernel_ptr(self),array,[self%nbytes/8_c_size_t])
END SUBROUTINE dev_get_i8
!------------------------------------------------------------------------------
!> Get single-precision real array to pass to device kernels
!------------------------------------------------------------------------------
SUBROUTINE dev_get_r4(self,array)
TYPE(oft_dev_array), TARGET, INTENT(in) :: self !< Device array
REAL(r4), POINTER, CONTIGUOUS, INTENT(out) :: array(:) !< Array for use in kernels
CALL C_F_POINTER(dev_kernel_ptr(self),array,[self%nbytes/4_c_size_t])
END SUBROUTINE dev_get_r4
!------------------------------------------------------------------------------
!> Get real array to pass to device kernels
!------------------------------------------------------------------------------
SUBROUTINE dev_get_r8(self,array)
TYPE(oft_dev_array), TARGET, INTENT(in) :: self !< Device array
REAL(r8), POINTER, CONTIGUOUS, INTENT(out) :: array(:) !< Array for use in kernels
CALL C_F_POINTER(dev_kernel_ptr(self),array,[self%nbytes/8_c_size_t])
END SUBROUTINE dev_get_r8
!------------------------------------------------------------------------------
!> Get single-precision complex array to pass to device kernels
!------------------------------------------------------------------------------
SUBROUTINE dev_get_c4(self,array)
TYPE(oft_dev_array), TARGET, INTENT(in) :: self !< Device array
COMPLEX(c4), POINTER, CONTIGUOUS, INTENT(out) :: array(:) !< Array for use in kernels
CALL C_F_POINTER(dev_kernel_ptr(self),array,[self%nbytes/8_c_size_t])
END SUBROUTINE dev_get_c4
!------------------------------------------------------------------------------
!> Get complex array to pass to device kernels
!------------------------------------------------------------------------------
SUBROUTINE dev_get_c8(self,array)
TYPE(oft_dev_array), TARGET, INTENT(in) :: self !< Device array
COMPLEX(c8), POINTER, CONTIGUOUS, INTENT(out) :: array(:) !< Array for use in kernels
CALL C_F_POINTER(dev_kernel_ptr(self),array,[self%nbytes/16_c_size_t])
END SUBROUTINE dev_get_c8
!------------------------------------------------------------------------------
!> Reset transfer counts (allocated memory is kept)
!------------------------------------------------------------------------------
SUBROUTINE oft_dev_reset_stats()
oft_dev_stats%nupload=0
oft_dev_stats%ndownload=0
oft_dev_stats%bytes_upload=0
oft_dev_stats%bytes_download=0
END SUBROUTINE oft_dev_reset_stats
END MODULE oft_device
