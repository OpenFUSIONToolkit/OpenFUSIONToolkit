!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file test_thin_wall_eigs.F90
!
!> Regression test for the direct L/R eigenvalue solver (@ref thin_wall_solvers::lr_eigenmodes_direct
!! "lr_eigenmodes_direct") on a small analytic problem: R is the tridiagonal (-1,2,-1) matrix and L its inverse.
!! Results are checked in test_ThinCurr_direct.py.
!!
!! @date December 2026
!! @ingroup testing
!------------------------------------------------------------------------------
PROGRAM test_thin_wall_eigs
USE oft_base
USE thin_wall, ONLY: tw_type
USE thin_wall_solvers, ONLY: lr_eigenmodes_direct
IMPLICIT NONE
INTEGER(i4), PARAMETER :: n = 50 ! Problem size
INTEGER(i4) :: i,j,k,ierr,io_unit
REAL(r8), ALLOCATABLE :: eig_rval(:),eig_ival(:),eig_vec(:,:)
TYPE(tw_type) :: tw_obj
INTEGER(i4) :: neigs = 4
LOGICAL :: indefinite = .FALSE.
NAMELIST/test_eigs_options/neigs,indefinite
CALL oft_init
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,test_eigs_options,IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr/=0)CALL oft_abort('Error reading "test_eigs_options"','test_thin_wall_eigs',__FILE__)
!---Build matrices
tw_obj%nelems=n
ALLOCATE(tw_obj%Lmat(n,n),tw_obj%Rmat)
DO i=1,n
  DO j=1,n
    tw_obj%Lmat(j,i)=REAL(MIN(i,j)*(n+1-MAX(i,j)),r8)/REAL(n+1,r8)
  END DO
END DO
tw_obj%Rmat%nr=n
ALLOCATE(tw_obj%Rmat%kr(n+1),tw_obj%Rmat%lc(3*n-2),tw_obj%Rmat%M(3*n-2))
k=0
DO i=1,n
  tw_obj%Rmat%kr(i)=k+1
  DO j=MAX(1,i-1),MIN(n,i+1)
    k=k+1
    tw_obj%Rmat%lc(k)=j
    tw_obj%Rmat%M(k)=MERGE(2.d0,-1.d0,i==j)
    IF(indefinite.AND.(i==n).AND.(j==n))tw_obj%Rmat%M(k)=-1.d0
  END DO
END DO
tw_obj%Rmat%kr(n+1)=k+1
!---Write real and imaginary parts and eigenvector of each mode
ALLOCATE(eig_rval(neigs),eig_ival(neigs),eig_vec(n,neigs))
eig_ival=1.d0
CALL lr_eigenmodes_direct(tw_obj,neigs,eig_rval,eig_vec,eig_ival)
OPEN(NEWUNIT=io_unit,FILE='thin_wall_eigs.results')
DO i=1,neigs
  WRITE(io_unit,'(100ES24.15)')eig_rval(i),eig_ival(i),eig_vec(:,i)
END DO
CLOSE(io_unit)
CALL oft_finalize
END PROGRAM test_thin_wall_eigs
