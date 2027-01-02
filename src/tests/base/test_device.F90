!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file test_device.F90
!
!> Regression tests for device copies of host arrays (@ref oft_device)
!!
!! Mixes host access and device kernels in different orders and checks values, which
!! copies are current, and the number of transfers. Kernels are written as in the rest of
!! OFT: OpenMP loops on explicit-shape array arguments, which are target regions only with
!! backends that use OpenMP offload (`OFT_GPU_OFFLOAD`). Target regions that run on the CPU
!! instead can hang with GCC on macOS. Results are checked in test_device.py.
!!
!! @date December 2026
!! @ingroup testing
!--------------------------------------------------------------------------------
! Kernels are in their own module, as target regions must not see oft_base (see oft_device_kernels)
MODULE test_device_kernels
USE oft_local
IMPLICIT NONE
CONTAINS
! x = a*x
SUBROUTINE k_scale(n,a,x)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: a
REAL(r8), INTENT(inout) :: x(n)
INTEGER(i4) :: i
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(tofrom: x)
#else
!$omp parallel do
#endif
DO i=1,n
  x(i)=a*x(i)
END DO
END SUBROUTINE k_scale
! y = a*x
SUBROUTINE k_copy(n,a,x,y)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: a
REAL(r8), INTENT(in) :: x(n)
REAL(r8), INTENT(out) :: y(n)
INTEGER(i4) :: i
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: x) map(from: y)
#else
!$omp parallel do
#endif
DO i=1,n
  y(i)=a*x(i)
END DO
END SUBROUTINE k_copy
! z(ind) = a*z(ind) (complex scalars must be mapped, see oft_device_kernels)
SUBROUTINE k_scale_ind(n,a,ind,z)
INTEGER(i4), INTENT(in) :: n
COMPLEX(c8), INTENT(in) :: a
INTEGER(i4), INTENT(in) :: ind(n)
COMPLEX(c8), INTENT(inout) :: z(n)
INTEGER(i4) :: i
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: a,ind) map(tofrom: z)
#else
!$omp parallel do
#endif
DO i=1,n
  z(ind(i))=a*z(ind(i))
END DO
END SUBROUTINE k_scale_ind
! z(ind) = -z(ind), with 8-byte integers and single-precision complex values
SUBROUTINE k_negate_ind(n,ind,z)
INTEGER(i4), INTENT(in) :: n
INTEGER(i8), INTENT(in) :: ind(n)
COMPLEX(c4), INTENT(inout) :: z(n)
INTEGER(i4) :: i
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: ind) map(tofrom: z)
#else
!$omp parallel do
#endif
DO i=1,n
  z(ind(i))=-z(ind(i))
END DO
END SUBROUTINE k_negate_ind
END MODULE test_device_kernels

MODULE test_device_helpers
USE oft_base
USE oft_device
USE test_device_kernels
IMPLICIT NONE
#include "local.h"
INTEGER(i4) :: nfail = 0 ! Number of failed checks
INTEGER(i4) :: ncheck = 0 ! Number of checks
! Object with a host array and its device copy
TYPE :: test_obj
  REAL(r8), POINTER, CONTIGUOUS :: v(:) => NULL()
  TYPE(oft_dev_array) :: dev
END TYPE test_obj
CONTAINS
! Count a check and report it if it failed
SUBROUTINE check(passed,msg)
LOGICAL, INTENT(in) :: passed
CHARACTER(LEN=*), INTENT(in) :: msg
ncheck=ncheck+1
IF(passed)RETURN
nfail=nfail+1
WRITE(*,'(2A)')'FAILED: ',msg
END SUBROUTINE check
! Check number of uploads and downloads since the last call
SUBROUTINE check_transfers(nup,ndown,msg)
INTEGER(i4), INTENT(in) :: nup,ndown
CHARACTER(LEN=*), INTENT(in) :: msg
CALL check((oft_dev_stats%nupload==nup).AND.(oft_dev_stats%ndownload==ndown),msg)
CALL oft_dev_reset_stats
END SUBROUTINE check_transfers
! Does an array hold only the values that mark stale data? Compares bits, as compilers may assume there are no NaNs
FUNCTION is_stale(x) RESULT(stale)
REAL(r8), INTENT(in) :: x(:)
LOGICAL :: stale
stale=ALL(TRANSFER(x,[0_i8])==-1_i8)
END FUNCTION is_stale
! Offload is disabled: no device copies, and all calls leave the host array alone
SUBROUTINE test_disabled
REAL(r8), POINTER, CONTIGUOUS :: v(:)
TYPE(oft_dev_array), TARGET :: dev
ALLOCATE(v(10)); v=1.d0
CALL check(.NOT.(oft_dev_use(1000000).OR.oft_dev_use_vec(1000000)),'offload used while disabled')
CALL oft_dev_create(dev,v)
CALL check(.NOT.dev%enabled,'device copy created while disabled')
CALL oft_dev_to_device(dev)
CALL oft_dev_device_changed(dev)
CALL oft_dev_to_host(dev)
CALL oft_dev_host_changed(dev)
CALL check(ALL(v==1.d0),'values changed while disabled')
CALL oft_dev_delete(dev)
CALL check_transfers(0,0,'transfers while disabled')
CALL check(oft_dev_stats%bytes_alloc==0,'memory allocated while disabled')
DEALLOCATE(v)
END SUBROUTINE test_disabled
! Host and device access to real arrays
SUBROUTINE test_coherence
INTEGER(i4), PARAMETER :: n = 5000
REAL(r8), POINTER, CONTIGUOUS :: x(:),y(:),xd(:),yd(:)
TYPE(oft_dev_array), TARGET :: xdev,ydev
CALL check(oft_dev_use(oft_env%gpu_min_size),'size at the limit is not offloaded')
CALL check(.NOT.oft_dev_use(oft_env%gpu_min_size-1),'size below the limit is offloaded')
CALL check((oft_env%gpu_min_size==100).AND.(oft_env%gpu_min_vec_size==200),'size limits of the input file')
CALL check(oft_dev_use_vec(200).AND.(.NOT.oft_dev_use_vec(199)),'size limit of vectors')
ALLOCATE(x(n),y(n)); x=1.d0; y=-1.d0
CALL oft_dev_create(xdev,x)
CALL oft_dev_create(ydev,y)
CALL check(xdev%enabled.AND.ydev%enabled,'device copies not created')
CALL check(oft_dev_stats%bytes_alloc==16*n,'allocated memory')
CALL check(xdev%host_valid.AND.(.NOT.xdev%dev_valid),'initial state')
CALL oft_dev_get(xdev,xd)
CALL oft_dev_get(ydev,yd)
CALL check((SIZE(xd)==n).AND.(SIZE(yd)==n),'size of kernel arrays')
CALL check_transfers(0,0,'transfers before use')
! Read-write kernel, repeated: one upload, and no download until the host needs values
CALL oft_dev_to_device(xdev)
CALL k_scale(n,2.d0,xd)
CALL oft_dev_device_changed(xdev)
CALL oft_dev_to_device(xdev)
CALL k_scale(n,3.d0,xd)
CALL oft_dev_device_changed(xdev)
CALL check(xdev%dev_valid.AND.(.NOT.xdev%host_valid),'state after kernels')
CALL check_transfers(1,0,'transfers for repeated kernels')
CALL oft_dev_to_host(xdev)
CALL check(ALL(x==6.d0),'host values after kernels')
CALL check(xdev%dev_valid.AND.xdev%host_valid,'state after download')
CALL oft_dev_to_host(xdev)
CALL oft_dev_to_device(xdev)
CALL check_transfers(0,1,'transfers when both copies are current')
CALL check(oft_dev_stats%bytes_download==0,'reset of transfer counts')
! Kernel that sets every entry: no upload of the output
CALL k_copy(n,0.5d0,xd,yd)
CALL oft_dev_device_changed(ydev)
CALL check_transfers(0,0,'transfers for a write-only kernel')
CALL oft_dev_to_host(ydev)
CALL check(ALL(y==3.d0),'host values after a write-only kernel')
CALL check(oft_dev_stats%bytes_download==8*n,'bytes downloaded')
CALL check_transfers(0,1,'transfers to read the output')
! Host changes part of the array after a kernel changed all of it
CALL k_scale(n,2.d0,xd)
CALL oft_dev_device_changed(xdev)
CALL oft_dev_to_host(xdev)
x(1:n/2)=x(1:n/2)+1.d0
CALL oft_dev_host_changed(xdev)
CALL check(xdev%host_valid.AND.(.NOT.xdev%dev_valid),'state after host change')
CALL oft_dev_to_device(xdev)
CALL k_copy(n,1.d0,xd,yd)
CALL oft_dev_device_changed(ydev)
CALL oft_dev_to_host(ydev)
CALL check(ALL(y(1:n/2)==13.d0).AND.ALL(y(n/2+1:n)==12.d0),'values after host and device changes')
CALL check_transfers(1,2,'transfers for host and device changes')
! Host sets every entry: no download
CALL k_scale(n,2.d0,xd)
CALL oft_dev_device_changed(xdev)
x=7.d0
CALL oft_dev_host_changed(xdev)
CALL check_transfers(0,0,'transfers for a write-only host change')
CALL oft_dev_to_device(xdev)
CALL k_scale(n,2.d0,xd)
CALL oft_dev_device_changed(xdev)
CALL oft_dev_to_host(xdev)
CALL check(ALL(x==14.d0),'values after a write-only host change')
! Removal, and reuse of the same object
CALL oft_dev_delete(xdev)
CALL oft_dev_delete(ydev)
CALL oft_dev_delete(ydev) ! Must be harmless
CALL check(.NOT.xdev%enabled,'device copy not removed')
CALL check(oft_dev_stats%bytes_alloc==0,'device memory not freed')
CALL check(ALL(x==14.d0),'host values after removal')
CALL oft_dev_create(xdev,x)
CALL oft_dev_to_device(xdev)
CALL oft_dev_get(xdev,xd)
CALL k_copy(n,1.d0,xd,y)
CALL check(ALL(y==14.d0),'values after creating the device copy again')
CALL oft_dev_delete(xdev)
CALL oft_dev_reset_stats
DEALLOCATE(x,y)
END SUBROUTINE test_coherence
! Complex and integer arrays, and arrays without entries
SUBROUTINE test_types
INTEGER(i4), PARAMETER :: n = 100
INTEGER(i4) :: i
INTEGER(i4), POINTER, CONTIGUOUS :: ind(:),indd(:)
INTEGER(i8), POINTER, CONTIGUOUS :: ind8(:),ind8d(:)
COMPLEX(c4), POINTER, CONTIGUOUS :: z4(:),z4d(:)
COMPLEX(c8), POINTER, CONTIGUOUS :: z(:),zd(:)
REAL(r8), POINTER, CONTIGUOUS :: e(:),ed(:)
TYPE(oft_dev_array), TARGET :: idev,zdev,edev
ALLOCATE(ind(n),z(n))
ind=[(n+1-i,i=1,n)]
z=[(CMPLX(i,-i,c8),i=1,n)]
CALL oft_dev_create(idev,ind)
CALL oft_dev_create(zdev,z)
CALL check(oft_dev_stats%bytes_alloc==20*n,'memory for integer and complex arrays')
CALL oft_dev_to_device(idev)
CALL oft_dev_to_device(zdev)
CALL oft_dev_get(idev,indd)
CALL oft_dev_get(zdev,zd)
CALL k_scale_ind(n,(0.d0,1.d0),indd,zd)
CALL oft_dev_device_changed(zdev)
CALL oft_dev_to_host(zdev)
CALL check(ALL(z==[(CMPLX(i,i,c8),i=1,n)]),'complex values')
CALL check(ALL(ind==[(n+1-i,i=1,n)]),'integer values')
CALL check_transfers(2,1,'transfers for integer and complex arrays')
CALL oft_dev_delete(idev)
CALL oft_dev_delete(zdev)
DEALLOCATE(ind,z)
ALLOCATE(ind8(n),z4(n))
ind8=[(INT(n+1-i,i8),i=1,n)]
z4=[(CMPLX(i,-i,c4),i=1,n)]
CALL oft_dev_create(idev,ind8)
CALL oft_dev_create(zdev,z4)
CALL check(oft_dev_stats%bytes_alloc==16*n,'memory for 8-byte integer and single-precision complex arrays')
CALL oft_dev_to_device(idev)
CALL oft_dev_to_device(zdev)
CALL oft_dev_get(idev,ind8d)
CALL oft_dev_get(zdev,z4d)
CALL check((SIZE(ind8d)==n).AND.(SIZE(z4d)==n),'size of 8-byte integer and single-precision complex arrays')
CALL k_negate_ind(n,ind8d,z4d)
CALL oft_dev_device_changed(zdev)
CALL oft_dev_to_host(zdev)
CALL check(ALL(z4==[(CMPLX(-i,i,c4),i=1,n)]),'single-precision complex values')
CALL check_transfers(2,1,'transfers for 8-byte integer and single-precision complex arrays')
CALL oft_dev_delete(idev)
CALL oft_dev_delete(zdev)
DEALLOCATE(ind8,z4)
ALLOCATE(e(0))
CALL oft_dev_create(edev,e)
CALL oft_dev_to_device(edev)
CALL oft_dev_get(edev,ed)
CALL check(edev%enabled.AND.(SIZE(ed)==0),'array without entries')
CALL oft_dev_device_changed(edev)
CALL oft_dev_to_host(edev)
CALL check_transfers(0,0,'transfers for an array without entries')
CALL oft_dev_delete(edev)
DEALLOCATE(e)
END SUBROUTINE test_types
! Copies of an object do not own its device copy
SUBROUTINE test_copy
INTEGER(i4), PARAMETER :: n = 50
REAL(r8), POINTER, CONTIGUOUS :: vd(:)
CLASS(test_obj), ALLOCATABLE, TARGET :: a,b,c
ALLOCATE(a)
ALLOCATE(a%v(n)); a%v=1.d0
CALL oft_dev_create(a%dev,a%v)
CALL oft_dev_to_device(a%dev)
ALLOCATE(b,source=a)
CALL oft_dev_reset(b%dev)
CALL check(.NOT.b%dev%enabled,'reset of a copied object')
CALL check(a%dev%enabled,'original after reset of its copy')
! Creation and removal treat a copy that was not reset the same way
ALLOCATE(c,source=a)
CALL oft_dev_delete(c%dev)
CALL check(.NOT.c%dev%enabled,'removal from a copied object')
DEALLOCATE(c)
ALLOCATE(c,source=a)
ALLOCATE(c%v(n)); c%v=7.d0
CALL oft_dev_create(c%dev,c%v)
CALL oft_dev_to_device(c%dev)
CALL oft_dev_get(c%dev,vd)
CALL k_scale(n,2.d0,vd)
CALL oft_dev_device_changed(c%dev)
CALL oft_dev_to_host(c%dev)
CALL check(ALL(c%v==14.d0),'values of a copy with its own device copy')
CALL oft_dev_delete(c%dev)
DEALLOCATE(c%v)
DEALLOCATE(c)
CALL check(oft_dev_stats%bytes_alloc==8*n,'memory of the original after removal of its copies')
ALLOCATE(b%v(n)); b%v=5.d0
CALL oft_dev_create(b%dev,b%v)
CALL oft_dev_to_device(b%dev)
CALL oft_dev_get(b%dev,vd)
CALL k_scale(n,2.d0,vd)
CALL oft_dev_device_changed(b%dev)
CALL oft_dev_get(a%dev,vd)
CALL k_scale(n,3.d0,vd)
CALL oft_dev_device_changed(a%dev)
CALL oft_dev_to_host(a%dev)
CALL oft_dev_to_host(b%dev)
CALL check(ALL(a%v==3.d0).AND.ALL(b%v==10.d0),'values of original and copy')
CALL oft_dev_delete(a%dev)
CALL oft_dev_delete(b%dev)
CALL check(oft_dev_stats%bytes_alloc==0,'memory of original and copy not freed')
DEALLOCATE(a%v,b%v)
DEALLOCATE(a,b)
CALL test_copy_outlives
CALL oft_dev_reset_stats
END SUBROUTINE test_copy
! A copy placed at the address of an original whose device copy was removed does not own it
SUBROUTINE test_copy_outlives
INTEGER(i4), PARAMETER :: n = 50
REAL(r8), POINTER, CONTIGUOUS :: v(:),w(:)
TYPE(oft_dev_array), TARGET :: dev,other
TYPE(oft_dev_array) :: saved
ALLOCATE(v(n),w(n)); v=1.d0; w=2.d0
CALL oft_dev_create(other,w)
CALL oft_dev_create(dev,v)
saved=dev
CALL oft_dev_delete(dev)
! Removal and reset only clear the copy
dev=saved
CALL oft_dev_delete(dev)
CALL check(.NOT.dev%enabled,'removal from a copy that outlived the original')
dev=saved
CALL oft_dev_reset(dev)
CALL check(.NOT.dev%enabled,'reset of a copy that outlived the original')
CALL check(oft_dev_stats%bytes_alloc==8*n,'memory after removal from a copy that outlived the original')
! A new device copy can be created
dev=saved
CALL oft_dev_create(dev,v)
CALL oft_dev_to_device(dev)
CALL oft_dev_device_changed(dev)
CALL oft_dev_to_host(dev)
CALL check(ALL(v==1.d0),'values of a copy that outlived the original')
CALL oft_dev_delete(other)
CALL oft_dev_delete(dev)
CALL check(oft_dev_stats%bytes_alloc==0,'memory of a copy that outlived the original not freed')
DEALLOCATE(v,w)
END SUBROUTINE test_copy_outlives
! Threads work on their own arrays at the same time
SUBROUTINE test_threads
INTEGER(i4), PARAMETER :: n = 200, m = 64
INTEGER(i4) :: i
LOGICAL :: passed
passed=.TRUE.
!$omp parallel do reduction(.AND.:passed) schedule(static,1)
DO i=1,m
  passed=passed.AND.thread_cycle(n,i)
END DO
CALL check(passed,'values with several threads')
CALL check(oft_dev_stats%bytes_alloc==0,'memory with several threads')
CALL check_transfers(m,m,'transfers with several threads')
END SUBROUTINE test_threads
! Create, use and remove one device copy
FUNCTION thread_cycle(n,i) RESULT(passed)
INTEGER(i4), INTENT(in) :: n,i
LOGICAL :: passed
REAL(r8), POINTER, CONTIGUOUS :: v(:),vd(:)
TYPE(oft_dev_array), TARGET :: dev
ALLOCATE(v(n)); v=REAL(i,r8)
CALL oft_dev_create(dev,v)
CALL oft_dev_to_device(dev)
CALL oft_dev_get(dev,vd)
CALL k_scale(n,2.d0,vd)
CALL oft_dev_device_changed(dev)
CALL oft_dev_to_host(dev)
passed=ALL(v==2.d0*i)
CALL oft_dev_delete(dev)
DEALLOCATE(v)
END FUNCTION thread_cycle
! Filling stale copies must make missing calls visible
SUBROUTINE test_stale
INTEGER(i4), PARAMETER :: n = 20
INTEGER(i4), POINTER, CONTIGUOUS :: ind(:)
REAL(r8), POINTER, CONTIGUOUS :: v(:),vd(:),res(:)
TYPE(oft_dev_array), TARGET :: dev,idev
ALLOCATE(v(n),res(n),ind(n)); v=1.d0; ind=1
CALL oft_dev_create(dev,v)
CALL oft_dev_create(idev,ind)
CALL oft_dev_get(dev,vd)
CALL k_copy(n,1.d0,vd,res)
CALL check(is_stale(res),'missing first upload not detected')
CALL oft_dev_to_device(dev)
v=2.d0
CALL oft_dev_host_changed(dev)
CALL k_copy(n,1.d0,vd,res)
CALL check(is_stale(res),'missing upload after host change not detected')
CALL oft_dev_to_device(dev)
CALL k_scale(n,2.d0,vd)
CALL oft_dev_device_changed(dev)
CALL check(is_stale(v),'missing download not detected')
CALL oft_dev_to_host(dev)
CALL check(ALL(v==4.d0),'values after a late download')
CALL oft_dev_device_changed(idev)
CALL check(ALL(ind==-1),'missing download of integers not detected')
CALL oft_dev_delete(dev)
CALL oft_dev_delete(idev)
CALL oft_dev_reset_stats
DEALLOCATE(v,res,ind)
END SUBROUTINE test_stale
! Misuse that must stop the run
SUBROUTINE test_misuse(test_id)
INTEGER(i4), INTENT(in) :: test_id
REAL(r8), POINTER, CONTIGUOUS :: vd(:)
CLASS(test_obj), ALLOCATABLE, TARGET :: a,b
ALLOCATE(a)
ALLOCATE(a%v(10)); a%v=1.d0
IF(test_id==5)CALL oft_dev_get(a%dev,vd) ! No device copy
NULLIFY(vd)
IF(test_id==6)CALL oft_dev_create(a%dev,vd) ! No host array
CALL oft_dev_create(a%dev,a%v)
IF(test_id==4)CALL oft_dev_create(a%dev,a%v) ! Created twice
IF(test_id==7)CALL oft_dev_reset(a%dev) ! Not a copy
ALLOCATE(b,source=a)
IF(test_id==8)CALL oft_dev_get(b%dev,vd) ! Copy was not reset
CALL oft_dev_to_device(b%dev) ! Copy was not reset
END SUBROUTINE test_misuse
END MODULE test_device_helpers

PROGRAM test_device
USE test_device_helpers
IMPLICIT NONE
INTEGER(i4) :: io_unit,ierr
INTEGER(i4) :: test_id = 1
NAMELIST/test_device_options/test_id
CALL oft_init
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,test_device_options,IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr/=0)CALL oft_abort('Error reading "test_device_options"','test_device',__FILE__)
SELECT CASE(test_id)
CASE(1) ! Offload disabled
  CALL test_disabled
CASE(2) ! Offload enabled
  CALL test_coherence
  CALL test_types
  CALL test_copy
  CALL test_threads
  IF(oft_dev_fill_stale)CALL test_stale
CASE(3:8)
  CALL test_misuse(test_id)
CASE(9) ! Offload requested without a backend, which must have stopped in oft_init
  WRITE(*,*)'SKIP TEST'
END SELECT
OPEN(NEWUNIT=io_unit,FILE='device.results')
WRITE(io_unit,*)nfail,ncheck
CLOSE(io_unit)
CALL oft_finalize
END PROGRAM test_device
