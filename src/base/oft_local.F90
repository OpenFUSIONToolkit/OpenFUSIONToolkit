!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file oft_local.F90
!
!> @brief Machine and compiler specific settings.
!!
!! Machine and compiler specific settings and global constants.
!!
!! @author Chris Hansen
!! @date June 2010
!! @ingroup doxy_oft_base
!--------------------------------------------------------------------------------
MODULE oft_local
USE, INTRINSIC :: iso_c_binding, only: c_int, c_ptr, c_long
USE, INTRINSIC :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_nan
#ifdef __INTEL_COMPILER
USE ifport ! Intel fortran portability library
#endif
IMPLICIT NONE
!---Local types sizes
INTEGER, PARAMETER :: i4=SELECTED_INT_KIND(9)           !< 4-Byte integer spec
INTEGER, PARAMETER :: i8=SELECTED_INT_KIND(18)          !< 8-Byte integer spec
INTEGER, PARAMETER :: r4=SELECTED_REAL_KIND(6,37)       !< Single precision float spec (4 Bytes)
INTEGER, PARAMETER :: r8=SELECTED_REAL_KIND(13,307)     !< Double precision float spec (8 Bytes)
INTEGER, PARAMETER :: r10=SELECTED_REAL_KIND(18,4900)   !< Extended precision float spec (10 or 16 Bytes depending on platform)
INTEGER, PARAMETER :: c4=r4                             !< Single precision complex spec (4 Bytes)
INTEGER, PARAMETER :: c8=r8                             !< Double precision complex spec (8 Bytes)
REAL(r8), PARAMETER :: pi=3.141592653589793238462643_r8 !< \f$ \pi \f$
!> Number of entries per chunk in deterministic threaded vector reductions (dot products, sums, norms)
!!
!! A partial result is computed for each chunk of `oft_red_chunk` consecutive entries,
!! whichever thread handles it, and the partials are then added in chunk order. The result
!! is therefore bitwise identical for any number of threads, and equal to the serial result.
!! Must not depend on the number of threads.
INTEGER(i4), PARAMETER :: oft_red_chunk=2048
!> Number of chunk partials held in a fixed-size local buffer by deterministic reductions
!! (longer arrays allocate their partials)
INTEGER(i4), PARAMETER :: oft_red_nbuf=64
!---------------------------------------------------------------------------------
! Define PETSc address type
! - This is the integer value of the C memory pointer to a given object
! and replaces Vec, Mat, IS, etc. I use this instead of the preprocessed
! definitions to keep documentation clean and make the real types obvious.
!---------------------------------------------------------------------------------
#ifdef HAVE_PETSC
#include "petscconf.h"
#if (PETSC_SIZEOF_VOID_P == 8)
INTEGER, PARAMETER :: petsc_addr=i8 !< Size of address pointer (32 or 64) bits
#else
INTEGER, PARAMETER :: petsc_addr=i4
#endif
#else
INTEGER, PARAMETER :: petsc_addr=i4
#endif
INTERFACE
!------------------------------------------------------------------------------
!> Interface to C sleep function
!------------------------------------------------------------------------------
  FUNCTION oft_sleep(seconds)  BIND(C,name="sleep")
    IMPORT c_int
    INTEGER(c_int) :: oft_sleep !< Error code on return
    INTEGER(c_int), INTENT(in), VALUE :: seconds !< Length of time to pause in seconds
  END FUNCTION oft_sleep
!------------------------------------------------------------------------------
!> Simple in-memory hashing function for dataset checksumming
!------------------------------------------------------------------------------
  FUNCTION oft_simple_hash_c(key,length,starting_value)  BIND(C)
    IMPORT c_int, c_long, c_ptr
    INTEGER(c_int) :: oft_simple_hash_c !< Hash of data
    TYPE(c_ptr), VALUE, INTENT(in) :: key !< Location of data
    INTEGER(c_long), VALUE, INTENT(in) :: length !< Length of data to hash in bytes
    INTEGER(c_int), VALUE, INTENT(in) :: starting_value !< Starting value for the hash
  END FUNCTION oft_simple_hash_c
END INTERFACE
!------------------------------------------------------------------------------
!> One dimensional integer set
!------------------------------------------------------------------------------
TYPE :: oft_1d_int
  INTEGER(i4) :: n = 0 !< Number of values in set
  INTEGER(i4), POINTER, DIMENSION(:) :: v => NULL() !< Values
END TYPE oft_1d_int
!------------------------------------------------------------------------------
!> One dimensional real set
!------------------------------------------------------------------------------
TYPE :: oft_1d_real
  INTEGER(i4) :: n = 0 !< Number of values in set
  REAL(r8), POINTER, DIMENSION(:) :: v => NULL() !< Values
END TYPE oft_1d_real
!------------------------------------------------------------------------------
!> One dimensional complex set
!------------------------------------------------------------------------------
TYPE :: oft_1d_comp
  INTEGER(i4) :: n = 0 !< Number of values in set
  COMPLEX(c8), POINTER, DIMENSION(:) :: v => NULL() !< Values
END TYPE oft_1d_comp
!------------------------------------------------------------------------------
!> Generate inverse of sparse indexing
!------------------------------------------------------------------------------
INTERFACE get_inverse_map
  MODULE PROCEDURE get_inverse_map_i4
  MODULE PROCEDURE get_inverse_map_i8
END INTERFACE get_inverse_map
!
ABSTRACT INTERFACE
!------------------------------------------------------------------------------
!> Generic interface for 1D function
!------------------------------------------------------------------------------
  FUNCTION oft_1d_func(x) result(f)
    IMPORT r8
    REAL(r8), INTENT(in) :: x !< Parameter 1
    REAL(r8) :: f !< Function value
  END FUNCTION oft_1d_func
!------------------------------------------------------------------------------
!> Generic interface for 2D function
!------------------------------------------------------------------------------
  FUNCTION oft_2d_func(x,y) result(f)
    IMPORT r8
    REAL(r8), INTENT(in) :: x !< Parameter 1
    REAL(r8), INTENT(in) :: y !< Parameter 2
    REAL(r8) :: f !< Function value
  END FUNCTION oft_2d_func
!------------------------------------------------------------------------------
!> Generic interface for function of position
!------------------------------------------------------------------------------
  FUNCTION oft_poss_func(pt) result(val)
  IMPORT r8
  REAL(r8), INTENT(in) :: pt(3) !< Location to evaluate function
  REAL(r8) :: val !< Value of function
  END FUNCTION oft_poss_func
END INTERFACE
!---------------------------------------------------------------------------------
!> Simple timer class
!---------------------------------------------------------------------------------
TYPE :: oft_timer
  INTEGER(i8) :: count = 0 !< Integer value of system clock at last call
  INTEGER(i8) :: crate = 0 !< Integer value of system clock rate
CONTAINS
  !> Start or reset timer
  procedure :: tick => oft_timer_start
  !> Set elapsed time since tick/tock
  procedure :: tock => oft_timer_elapsed
  !> Get elapsed time since tick/tock in integer counts
  procedure :: int_tock => oft_timer_intelapsed
  !> Check if time since tick/tock exceeds a limit
  procedure :: timeout => oft_timer_timeout
END TYPE oft_timer
PRIVATE oft_timer_start, oft_timer_elapsed, oft_timer_intelapsed, oft_timer_timeout
CONTAINS
!------------------------------------------------------------------------------
!> Simple in-memory hashing function for dataset checksumming
!------------------------------------------------------------------------------
FUNCTION oft_simple_hash(key,length,starting_value) RESULT(data_hash)
TYPE(c_ptr), INTENT(in) :: key !< Location of data
INTEGER(c_long), INTENT(in) :: length !< Length of data to hash in bytes
INTEGER(c_int), OPTIONAL, INTENT(in) :: starting_value !< Starting value for the hash
INTEGER(c_int) :: data_hash !< Hash of data
IF(PRESENT(starting_value))THEN
  data_hash=oft_simple_hash_c(key,length,starting_value)
ELSE
  data_hash=oft_simple_hash_c(key,length,0)
END IF
END FUNCTION oft_simple_hash
!---------------------------------------------------------------------------------
!> Returns the corresponding lowercase letter, if `c` is an uppercase
!! ASCII character, otherwise `c` itself.
!!
!! Reproduced from the [Fortran stdlib](https://stdlib.fortran-lang.org/index.html)
!---------------------------------------------------------------------------------
ELEMENTAL FUNCTION char_to_lower(c) result(t)
CHARACTER(len=1), INTENT(in) :: c !< Input character
CHARACTER(len=1) :: t !< Lowercase version
INTEGER(i4), PARAMETER :: wp=iachar('a')-iachar('A')
INTEGER(i4), PARAMETER :: BA=iachar('A')
INTEGER(i4), PARAMETER :: BZ=iachar('Z')
INTEGER(i4) :: k
k = ichar(c)
IF(k>=BA.and.k<=BZ)k = k + wp
t = char(k)
END FUNCTION char_to_lower
!---------------------------------------------------------------------------------
!> Converts a string to all lowercase characters
!---------------------------------------------------------------------------------
SUBROUTINE string_to_lower(c)
CHARACTER(len=*), INTENT(inout) :: c !< Input/output string
INTEGER(i4) :: i
DO i=1,LEN(c)
  c(i:i)=char_to_lower(c(i:i))
END DO
END SUBROUTINE string_to_lower
!---------------------------------------------------------------------------------
!> Returns the corresponding uppercase letter, if `c` is an lowercase
!! ASCII character, otherwise `c` itself.
!!
!! Reproduced from the [Fortran stdlib](https://stdlib.fortran-lang.org/index.html)
!---------------------------------------------------------------------------------
ELEMENTAL FUNCTION char_to_upper(c) result(t)
CHARACTER(len=1), INTENT(in) :: c !< Input character
CHARACTER(len=1) :: t !< Uppercase version
INTEGER(i4), PARAMETER :: wp=iachar('A')-iachar('a')
INTEGER(i4), PARAMETER :: BA=iachar('a')
INTEGER(i4), PARAMETER :: BZ=iachar('z')
INTEGER(i4) :: k
k = ichar(c)
IF(k>=BA.and.k<=BZ)k = k + wp
t = char(k)
END FUNCTION char_to_upper
!---------------------------------------------------------------------------------
!> Converts a string to all uppercase characters
!---------------------------------------------------------------------------------
SUBROUTINE string_to_upper(c)
CHARACTER(len=*), INTENT(inout) :: c !< Input/output string
INTEGER(i4) :: i
DO i=1,LEN(c)
  c(i:i)=char_to_upper(c(i:i))
END DO
END SUBROUTINE string_to_upper
!---------------------------------------------------------------------------------
!> Start or reset timer
!---------------------------------------------------------------------------------
SUBROUTINE oft_timer_start(self)
CLASS(oft_timer), INTENT(inout) :: self !< Calling timer class
INTEGER(i8) :: cmax
CALL system_clock(self%count,self%crate,cmax)
END SUBROUTINE oft_timer_start
!---------------------------------------------------------------------------------
!> Set elapsed time since last tick/tock
!---------------------------------------------------------------------------------
FUNCTION oft_timer_elapsed(self) RESULT(time)
CLASS(oft_timer), INTENT(inout) :: self !< Calling timer class
REAL(r8) :: time !< Time since last tick/tock
INTEGER(i8) :: countnew,crate,cmax,dt
CALL system_clock(countnew,crate,cmax)
dt=countnew-self%count
IF(dt<0)dt=dt+cmax
time=dt/REAL(crate,8)
self%count=countnew
END FUNCTION oft_timer_elapsed
!---------------------------------------------------------------------------------
!> Get elapsed time since last tick/tock in integer counts
!---------------------------------------------------------------------------------
FUNCTION oft_timer_intelapsed(self) result(dt)
CLASS(oft_timer), INTENT(inout) :: self !< Calling timer class
INTEGER(i8) :: dt !< Number of integer counts since last tick/tock
INTEGER(i8) :: countnew,crate,cmax
CALL system_clock(countnew,crate,cmax)
dt=countnew-self%count
IF(dt<0)dt=dt+cmax
self%count=countnew
END FUNCTION oft_timer_intelapsed
!---------------------------------------------------------------------------------
!> Check if time since last tick/tock exceeds a limit
!---------------------------------------------------------------------------------
FUNCTION oft_timer_timeout(self,timeout) result(test)
CLASS(oft_timer), INTENT(inout) :: self !< Calling timer class
REAL(r8), INTENT(in) :: timeout !< Length of timeout (seconds)
INTEGER(i8) :: countnew,crate,cmax,dt
REAL(r8) :: time
LOGICAL :: test
CALL system_clock(countnew,crate,cmax)
dt=countnew-self%count
IF(dt<0)dt=dt+cmax
time=dt/REAL(crate,8)
test=(time>timeout)
END FUNCTION oft_timer_timeout
!---------------------------------------------------------------------------------
!> Get current system time in integer counts
!---------------------------------------------------------------------------------
FUNCTION oft_time_i8() RESULT(time)
INTEGER(i8) :: time !< System time in integer counts
INTEGER(i8) :: crate,cmax
CALL system_clock(time,crate,cmax)
END FUNCTION oft_time_i8
!---------------------------------------------------------------------------------
!> Get difference between timestamps, including wrapping
!---------------------------------------------------------------------------------
FUNCTION oft_time_diff(timein) RESULT(dt)
INTEGER(i8), intent(in) :: timein !< Previous time in integer counts
INTEGER(i8) :: timenew,crate,cmax,dt
CALL system_clock(timenew,crate,cmax)
dt=timenew-timein
IF(dt<0)dt=dt+cmax
END FUNCTION oft_time_diff
!---------------------------------------------------------------------------------
!> Skip comment lines in open file
!---------------------------------------------------------------------------------
function skip_comment_lines(io_unit) result(status)
integer(i4), intent(in) :: io_unit !< I/O unit to advance
integer(i4) :: status !< IOSTAT from last read or -1 if io_unit is not open
integer(i4) :: i
logical :: io_open
CHARACTER(LEN=1) :: test_char
INQUIRE(unit=io_unit,opened=io_open)
IF(io_open)THEN
  status=0
  DO WHILE(status==0)
    READ(io_unit,"(A1)",IOSTAT=status,ERR=800)test_char
    BACKSPACE(io_unit,IOSTAT=status,ERR=800)
    IF(test_char=="#")THEN
      READ(io_unit,*,IOSTAT=status,ERR=800)
    ELSE
      RETURN
    END IF
  END DO
ELSE
  status=-1
END IF
800 RETURN
end function skip_comment_lines
!---------------------------------------------------------------------------------
!> integer(i4) implementation of \ref oft_local::get_inverse_map
!---------------------------------------------------------------------------------
subroutine get_inverse_map_i4(map,n1,imap,n2)
integer(i4), intent(in) :: n1 !< Length of forward map
integer(i4), intent(in) :: n2 !< Length of inverse map (n2<=MAX(map))
integer(i4), intent(inout) :: map(n1) !< Forward map [n1]
integer(i4), intent(inout) :: imap(n2) !< Inverse map [n2]
integer(i4) :: i
! if(size(imap)/=n2)call oft_abort('Invalid array size','get_inverse_map_i4',__FILE__)
imap=0
!$omp parallel do
do i=1,n1
  imap(map(i))=i
end do
end subroutine get_inverse_map_i4
!---------------------------------------------------------------------------------
!> integer(i8) implementation of \ref oft_local::get_inverse_map
!---------------------------------------------------------------------------------
subroutine get_inverse_map_i8(map,n1,imap,n2)
integer(i4), intent(in) :: n1 !< Length of forward map
integer(i8), intent(in) :: n2 !< Length of inverse map (n2<=MAX(map))
integer(i8), intent(inout) :: map(n1) !< Forward map [n1]
integer(i4), intent(inout) :: imap(n2) !< Inverse map [n2]
integer(i4) :: i
! if(size(imap)/=n2)call oft_abort('Invalid array size','get_inverse_map_i8',__FILE__)
imap=0
!$omp parallel do
do i=1,n1
  imap(map(i))=i
end do
end subroutine get_inverse_map_i8
!---------------------------------------------------------------------------------
!> Compute the cross product of two 3 dimensional vectors
!---------------------------------------------------------------------------------
PURE FUNCTION cross_product(a,b) RESULT(c)
REAL(r8), INTENT(in) :: a(3) !< Vector 1 [3]
REAL(r8), INTENT(in) :: b(3) !< Vector 2 [3]
REAL(r8) :: c(3) !< \f$ a \times b \f$ [3]
INTEGER(i4), PARAMETER :: i2(3)=[2,3,1],i3(3)=[3,1,2]
c=a(i2)*b(i3)-a(i3)*b(i2)
END FUNCTION cross_product
!---------------------------------------------------------------------------------
!> Compute the 2-norm of an array
!---------------------------------------------------------------------------------
PURE FUNCTION magnitude(a) RESULT(c)
REAL(r8), INTENT(in) :: a(:) !< Array
REAL(r8) :: c !< \f$ \sum_i a^2_i \f$
c=SQRT(SUM(a**2))
END FUNCTION magnitude
!---------------------------------------------------------------------------------
!> Clamp negative round-off in a quantity that should be non-negative (eg. a
!! self dot-product before `SQRT`) to zero
!!
!! NaN is returned unchanged, unlike `MAX(x,0.d0)` whose result for a NaN argument
!! is processor dependent, so that failures still propagate to error checks.
!---------------------------------------------------------------------------------
ELEMENTAL FUNCTION clamp_nonneg(x) RESULT(y)
REAL(r8), INTENT(in) :: x !< Input value
REAL(r8) :: y !< `MAX(x,0)`, or `x` if it is NaN
IF(ieee_is_nan(x))THEN
  y=x
ELSE
  y=MAX(x,0.d0)
END IF
END FUNCTION clamp_nonneg
!---------------------------------------------------------------------------------
!> Compute the 2-norm of an array
!---------------------------------------------------------------------------------
PURE FUNCTION time_to_string(a) RESULT(c)
REAL(r8), INTENT(in) :: a !< Array
CHARACTER(LEN=13) :: c !< \f$ \sum_i a^2_i \f$
INTEGER(4) :: hours,minutes,seconds
hours = FLOOR(a/3600.d0)
minutes = FLOOR((a-hours*3600.d0)/60.d0)
seconds = FLOOR((a-hours*3600.d0-minutes*60.d0))
IF(hours>0)THEN
  WRITE(c,'(I4,A,I2,A,I2,A)')hours,'h ',minutes,'m ',seconds,'s'
ELSE IF(minutes>0)THEN
  WRITE(c,'(I2,A,I2,A,6X)')minutes,'m ',seconds,'s'
ELSE
  WRITE(c,'(I2,A,10X)')seconds,'s'
END IF
END FUNCTION time_to_string
END MODULE oft_local
