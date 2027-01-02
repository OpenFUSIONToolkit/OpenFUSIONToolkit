!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file test_gpu_lib.F90
!
!> Regression tests for dense factorizations with GPU libraries
!!
!! Results are checked in test_gpu_lib.py. The tests are in test_gpu_lib_ops.inc, which is
!! used for real and complex values.
!!
!! @date December 2026
!! @ingroup testing
!--------------------------------------------------------------------------------
MODULE test_gpu_lib_real
USE oft_base
USE oft_device
USE oft_gpu_lib
#define VT REAL(r8)
#define PREFIX 'real '
#include "test_gpu_lib_ops.inc"
#undef VT
#undef PREFIX
END MODULE test_gpu_lib_real
MODULE test_gpu_lib_complex
USE oft_base
USE oft_device
USE oft_gpu_lib
#define TEST_COMPLEX
#define VT COMPLEX(c8)
#define PREFIX 'complex '
#include "test_gpu_lib_ops.inc"
END MODULE test_gpu_lib_complex

PROGRAM test_gpu_lib
USE oft_base
USE test_gpu_lib_real, ONLY: test_real => test_factor, nfail_r => nfail, ncheck_r => ncheck
USE test_gpu_lib_complex, ONLY: test_complex => test_factor, nfail_c => nfail, ncheck_c => ncheck
IMPLICIT NONE
INTEGER(i4) :: io_unit
CALL oft_init
CALL test_real(1)
CALL test_real(150)
CALL test_complex(1)
CALL test_complex(150)
OPEN(NEWUNIT=io_unit,FILE='gpu_lib.results')
WRITE(io_unit,*)nfail_r+nfail_c,ncheck_r+ncheck_c
CLOSE(io_unit)
CALL oft_finalize
END PROGRAM test_gpu_lib
