!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file oft_gs_util.F90
!
!> Grad-Shafranov utility subroutines for TokaMaker
!!
!! @authors Chris Hansen
!! @date September 2017
!! @ingroup doxy_oft_physics
!------------------------------------------------------------------------------
MODULE oft_gs_util
USE, INTRINSIC :: iso_c_binding, ONLY: C_LOC
USE oft_base
USE spline_mod
USE oft_io, ONLY: hdf5_create_file, hdf5_create_group, hdf5_write, hdf5_read, &
  hdf5_field_get_sizes, hdf5_field_exist, hdf5_file, hdf5_open_file, hdf5_close_file
USE oft_mesh_type, ONLY: oft_bmesh, bmesh_findcell
USE oft_la_base, ONLY: oft_vector
USE oft_solver_base, ONLY: oft_solver
USE oft_solver_utils, ONLY: create_cg_solver, create_diag_pre
USE oft_lag_basis, ONLY: oft_blag_geval
USE oft_blag_operators, ONLY: oft_blag_project, oft_lag_brinterp, oft_lag_bginterp, &
  oft_blag_vproject
USE tracing_2d, ONLY: active_tracer, tracinginv_fs, set_tracer
USE mhd_utils, ONLY: mu0
USE oft_gs, ONLY: gs_factory, flux_func, gs_dflux, gs_itor_nl, gs_test_bounds, gs_b_interp, &
  gsinv_interp, gs_psi2r, gs_psi2pt, gs_epsilon, gs_update_bounds, gs_bcrosskappa, qprof_backend, gs_fpol, gs_ffprim_pprime, &
  gs_trace_tol, gs_plasma_cell_quad, gs_plasma_rule_setup
USE oft_gs_contour, ONLY: gs_rays_contour
USE oft_gs_profiles
USE grad_shaf_prof_phys, ONLY: jphi_flux_func
USE grad_shaf_bootstrap, ONLY: jphi_bs_flux_func
IMPLICIT NONE
#include "local.h"
!
CLASS(gs_factory), POINTER :: gs_fit => NULL()
CLASS(flux_func), POINTER :: ff_fit => NULL()
REAL(8), POINTER, DIMENSION(:,:) :: tmpprof => NULL()
CONTAINS
!---------------------------------------------------------------------------------
!> Create flux function object from profile name
!---------------------------------------------------------------------------------
SUBROUTINE gs_profile_alloc(profType,F)
CHARACTER(LEN=*), INTENT(in) :: profType !< Profile type
CLASS(flux_func), POINTER, INTENT(out) :: F !< Flux function object
!---
SELECT CASE(TRIM(profType))
  CASE("zero")
    ALLOCATE(zero_flux_func::F)
  CASE("flat")
    ALLOCATE(flat_flux_func::F)
  CASE("poly")
    ALLOCATE(poly_flux_func::F)
  CASE("linterp")
    ALLOCATE(linterp_flux_func::F)
  CASE("mlinterp")
    ALLOCATE(mlinterp_flux_func::F)
  CASE("jphi-linterp")
    ALLOCATE(jphi_flux_func::F)
  CASE("jphi-split-bootstrap")
    ALLOCATE(jphi_bs_flux_func::F)
  CASE("wesson")
    ALLOCATE(wesson_flux_func::F)
  CASE DEFAULT
    CALL oft_abort('Invalid profile type.','gs_profile_load',__FILE__)
END SELECT
END SUBROUTINE gs_profile_alloc
!---------------------------------------------------------------------------------
!> Wrap a loaded flux function if it was saved on toroidal flux (HDF5 `COORD`, default psi_n)
!---------------------------------------------------------------------------------
SUBROUTINE gs_profile_load_coord(F,filename,path,handle)
CLASS(flux_func), POINTER, INTENT(inout) :: F !< Flux function object
CHARACTER(LEN=*), INTENT(in) :: filename !< HDF5 file
CHARACTER(LEN=*), INTENT(in) :: path !< Profile group path
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open handle for `filename` (optional)
INTEGER(i4) :: coord
coord=0
IF(hdf5_field_exist(filename,path//'/COORD',handle=handle))CALL hdf5_read(coord,filename,path//'/COORD',handle=handle)
CALL torflux_wrap(F,coord)
END SUBROUTINE gs_profile_load_coord
!---------------------------------------------------------------------------------
!> Create flux function object from definition file
!---------------------------------------------------------------------------------
SUBROUTINE gs_profile_load(filename,F)
CHARACTER(LEN=*), INTENT(in) :: filename !< File storing function definition
CLASS(flux_func), POINTER, INTENT(out) :: F !< Flux function object
INTEGER(4) :: io_unit
! !---
! REAL(8) :: alpha,beta,sep
! REAL(8), ALLOCATABLE, DIMENSION(:) :: cofs,yvals
! INTEGER(4) :: ncofs,npsi,io_unit
! LOGICAL :: zero_grad
CHARACTER(LEN=32) :: profType,coordType
CHARACTER(LEN=128) :: line
INTEGER(i4) :: ios
!---First line: "<type> [coord]"
OPEN(NEWUNIT=io_unit,FILE=TRIM(filename))
READ(io_unit,'(A)')line
coordType='psi_n'
READ(line,*,IOSTAT=ios)profType,coordType
IF(ios/=0)THEN
  READ(line,*)profType
  coordType='psi_n'
END IF
CALL gs_profile_alloc(profType,F)
CALL F%load(io_unit)
CLOSE(io_unit)
SELECT CASE(TRIM(coordType))
  CASE("psi_n")
  CASE("phi_n_deriv")
    CALL torflux_wrap(F,1)
  CASE("phi_n_val")
    CALL torflux_wrap(F,2)
  CASE DEFAULT
    CALL oft_abort('Invalid profile coordinate "'//TRIM(coordType)//'"','gs_profile_load',__FILE__)
END SELECT
! !---
! SELECT CASE(TRIM(profType))
!   CASE("zero")
!     ALLOCATE(zero_flux_func::F)
!   CASE("flat")
!     ALLOCATE(flat_flux_func::F)
!     ! CALL create_flat_f(F)
!   CASE("linear")
!     CALL oft_abort('"linear" profile no longer supported.','gs_profile_load',__FILE__)
!   CASE("poly")
!     ALLOCATE(poly_flux_func::F)
!     ! READ(io_unit,*)ncofs,zero_grad
!     ! ALLOCATE(cofs(ncofs))
!     ! READ(io_unit,*)cofs
!     ! CALL create_poly_ff(F,ncofs,cofs,zero_grad)
!     ! DEALLOCATE(cofs)
!   CASE("linterp")
!     ALLOCATE(linterp_flux_func::F)
!     ! READ(io_unit,*)ncofs,alpha
!     ! ALLOCATE(cofs(ncofs),yvals(ncofs))
!     ! READ(io_unit,*)cofs
!     ! READ(io_unit,*)yvals
!     ! CALL create_linterp_ff(F,ncofs,cofs,yvals,alpha)
!     ! DEALLOCATE(cofs,yvals)
!   CASE("jphi-linterp")
!     ALLOCATE(jphi_flux_func::F)
!     ! READ(io_unit,*)ncofs,alpha
!     ! ALLOCATE(cofs(ncofs),yvals(ncofs))
!     ! READ(io_unit,*)cofs
!     ! READ(io_unit,*)yvals
!     ! CALL create_jphi_ff(F,ncofs,cofs,yvals,alpha)
!     ! DEALLOCATE(cofs,yvals)
!   CASE("idcd")
!     CALL oft_abort('"idcd" profile no longer supported.','gs_profile_load',__FILE__)
!   CASE("step-slant")
!     CALL oft_abort('"step-slant" profile no longer supported.','gs_profile_load',__FILE__)
!   CASE("wesson")
!     ALLOCATE(wesson_flux_func::F)
!     ! READ(io_unit,*)ncofs
!     ! READ(io_unit,*)beta
!     ! CALL create_wesson_ff(F,ncofs,beta)
!   CASE DEFAULT
!     CALL oft_abort('Invalid profile type.','gs_profile_load',__FILE__)
! END SELECT
! CLOSE(io_unit)
END SUBROUTINE gs_profile_load
!---------------------------------------------------------------------------------
!> Save flux function object to definition file
!!
!! @param[in] filename File to store function definition
!! @param[in] f Flux function object
!---------------------------------------------------------------------------------
SUBROUTINE gs_profile_save(filename,F)
CHARACTER(LEN=*), INTENT(in) :: filename !< File to store function definition
CLASS(flux_func), POINTER, INTENT(in) :: F !< Flux function object
INTEGER(4) :: io_unit
OPEN(NEWUNIT=io_unit,FILE=TRIM(filename))
! !---
! SELECT TYPE(this=>F)
!   TYPE IS(zero_flux_func)
!     WRITE(io_unit,*)"zero"
!   TYPE IS(flat_flux_func)
!     WRITE(io_unit,*)"flat"
!   TYPE IS(poly_flux_func)
!     WRITE(io_unit,*)"poly"
!     ! IF(this%zero_grad)THEN
!     !   WRITE(io_unit,*)this%deg+1,this%zero_grad
!     !   WRITE(io_unit,*)1.d0,this%cofs
!     ! ELSE
!     !   WRITE(io_unit,*)this%deg,this%zero_grad
!     !   WRITE(io_unit,*)this%cofs
!     ! END IF
!   TYPE IS(linterp_flux_func)
!     WRITE(io_unit,*)"linterp"
!     ! WRITE(io_unit,*)this%npsi,this%y0
!     ! WRITE(io_unit,*)this%x
!     ! WRITE(io_unit,*)this%yp
!   TYPE IS(jphi_flux_func)
!     WRITE(io_unit,*)"jphi-linterp"
!     ! WRITE(io_unit,*)this%npsi,this%y0
!     ! WRITE(io_unit,*)this%x
!     ! WRITE(io_unit,*)this%jphi
!   TYPE IS(wesson_flux_func)
!     WRITE(io_unit,*)"wesson"
!     ! WRITE(io_unit,*)this%ndofs
!     ! WRITE(io_unit,*)this%gamma
!   CLASS DEFAULT
!     CALL oft_abort('Invalid profile type.','gs_profile_save',__FILE__)
! END SELECT
CALL F%save(io_unit)
CLOSE(io_unit)
END SUBROUTINE gs_profile_save
!------------------------------------------------------------------------------
!> Compute various global quantities for Grad-Shafranov equilibrium
!------------------------------------------------------------------------------
subroutine gs_comp_globals(self,itor,centroid,vol,pvol,dflux,tflux,bp_vol)
class(gs_equil), intent(inout) :: self !< G-S object
real(8), intent(out) :: itor !< Toroidal current
real(8), intent(out) :: centroid(2) !< Current centroid [2]
real(8), intent(out) :: vol !< Plasma volume
real(8), intent(out) :: pvol !< \f$ \int P dV \f$
real(8), intent(out) :: dflux !< Diamagnetic flux
real(8), intent(out) :: tflux !< Contained toroidal flux
real(8), intent(out) :: bp_vol !< \f$ \int B_p^2 dV \f$
type(oft_lag_brinterp) :: psi_eval,bcross_kappa_fun
type(oft_lag_bginterp) :: psi_geval
real(8) :: itor_loc,goptmp(3,3),v,psitmp(1),gpsitmp(3),fpsi
real(8) :: pt(3),curr_cent(2),Btor,Bpol(2),pani(2),bcross_kappa(1)
REAL(r8), ALLOCATABLE, TARGET :: cut_pts(:,:),cut_wts(:)
REAL(r8), POINTER, DIMENSION(:,:) :: qpts
REAL(r8), POINTER, DIMENSION(:) :: qwts
integer(4) :: i,m
INTEGER(i4) :: nq,ncut_max,rule
LOGICAL :: clipped
class(oft_bmesh), pointer :: smesh
type(gs_factory), pointer :: device
!---
device=>self%device
smesh=>device%mesh
psi_eval%u=>self%psi
CALL psi_eval%setup(device%fe_rep)
CALL psi_geval%shared_setup(psi_eval)
IF(ASSOCIATED(self%P_ani))THEN
  CALL self%psi%new(bcross_kappa_fun%u)
  CALL gs_bcrosskappa(self,bcross_kappa_fun%u)
  CALL bcross_kappa_fun%setup(device%fe_rep)
ELSE
  NULLIFY(bcross_kappa_fun%u)
END IF
!---
itor = 0.d0
centroid = 0.d0
pvol = 0.d0
vol = 0.d0
dflux = 0.d0
tflux = 0.d0
bp_vol = 0.d0
CALL gs_plasma_rule_setup(self,rule,ncut_max,clipped)
!$omp parallel private(m,goptmp,v,psitmp,gpsitmp,pt,itor_loc,fpsi,Btor,Bpol,bcross_kappa,pani,cut_pts,cut_wts,qpts,qwts,nq) &
!$omp reduction(+:itor) reduction(+:centroid) reduction(+:pvol) reduction(+:vol) reduction(+:dflux) &
!$omp reduction(+:tflux) reduction(+:bp_vol)
allocate(cut_pts(3,ncut_max),cut_wts(ncut_max)) ! Empty without cut cells
!$omp do
do i=1,smesh%nc
  IF(smesh%reg(i)/=1)CYCLE
  CALL gs_plasma_cell_quad(self,i,rule,psi_eval%vals,cut_pts,cut_wts,nq,qpts,qwts)
  do m=1,nq
    call smesh%jacobian(i,qpts(:,m),goptmp,v)
    call psi_eval%interp(i,qpts(:,m),goptmp,psitmp)
    IF(clipped)psitmp(1)=MAX(psitmp(1),self%plasma_bounds(1))
    IF(psitmp(1)<self%plasma_bounds(1))CYCLE
    pt=smesh%log2phys(i,qpts(:,m))
    !---Compute Magnetic Field
    IF(clipped.OR.gs_test_bounds(self,pt))THEN
      fpsi=self%I%F(psitmp(1))
      IF(self%mode==0)THEN
        itor_loc = self%I%Fp(psitmp(1))*((self%ffp_scale**2)*fpsi+self%ffp_scale*self%I%f_offset)/(pt(1)+gs_epsilon)
      ELSE
        itor_loc = 0.5d0*self%ffp_scale*self%I%Fp(psitmp(1))/(pt(1)+gs_epsilon)
      END IF
      ! Handle anisotropic pressure
      IF(ASSOCIATED(self%P_ani))THEN
        CALL self%P_ani%interp(i,qpts(:,m),goptmp,pani)
        CALL bcross_kappa_fun%interp(i,qpts(:,m),goptmp,bcross_kappa)
        itor_loc = itor_loc + self%p_scale*pt(1)*(self%P%fp(psitmp(1))*pani(2)+self%P%f(psitmp(1))*(pani(1)-pani(2))*bcross_kappa(1))
      ELSE
        itor_loc = itor_loc + self%p_scale*pt(1)*self%P%Fp(psitmp(1))
      END IF
      itor = itor + itor_loc*v*qwts(m)
      centroid = centroid + itor_loc*pt(1:2)*v*qwts(m)
      pvol = pvol + (self%p_scale*self%P%F(psitmp(1)))*v*qwts(m)*pt(1)
      vol = vol + v*qwts(m)*pt(1)
      !---Compute total toroidal Field
      IF(self%mode==0)THEN
        Btor = (self%ffp_scale*fpsi + self%I%f_offset)/(pt(1)+gs_epsilon)
      ELSE
        Btor = (SIGN(1.d0,self%I%f_offset)*SQRT(self%ffp_scale*fpsi + self%I%f_offset**2))/(pt(1)+gs_epsilon)
      END IF
      tflux = tflux + Btor*v*qwts(m)
      !---Compute internal inductance
      call psi_geval%interp(i,qpts(:,m),goptmp,gpsitmp)
      Bpol = [gpsitmp(1),gpsitmp(2)]/(pt(1)+gs_epsilon)
      bp_vol = bp_vol + SUM(Bpol**2)*v*qwts(m)*pt(1)
      !---Compute differential toroidal Field
      IF(self%mode==0)THEN
        Btor = self%ffp_scale*fpsi/pt(1)
      ELSE
        Btor = (SIGN(1.d0,self%I%f_offset)*SQRT(self%ffp_scale*fpsi + self%I%f_offset**2) &
        - self%I%f_offset)/pt(1)
      END IF
      dflux = dflux + Btor*v*qwts(m)
    END IF
  end do
end do
deallocate(cut_pts,cut_wts)
!$omp end parallel
centroid = centroid/itor
bp_vol=2*pi*bp_vol
!
itor=itor*self%psiscale
pvol=pvol*self%psiscale*self%psiscale
bp_vol=bp_vol*self%psiscale*self%psiscale
dflux=dflux*self%psiscale
tflux=tflux*self%psiscale
IF(ASSOCIATED(bcross_kappa_fun%u))THEN
  CALL bcross_kappa_fun%u%delete
  DEALLOCATE(bcross_kappa_fun%u)
  CALL bcross_kappa_fun%delete
END IF
CALL psi_eval%delete
CALL psi_geval%delete
end subroutine gs_comp_globals
!------------------------------------------------------------------------------
!> Fraction of each cell's area counted by the plasma integrals (for testing and diagnostics)
!!
!! Uses the rule in effect (setting `lcfs_rule`, see @ref oft_gs::gs_plasma_rule_setup "gs_plasma_rule_setup"):
!! with cut cells the sum of the cell's cut-cell weights (exactly the area fraction of its plasma part, as the
!! weights of every clipped polygon sum to its area), with the point test the sum of the weights of the cell's
!! quadrature points that pass @ref oft_gs::gs_test_bounds "gs_test_bounds" with \f$ \psi > \psi_{LCFS} \f$.
!! Cells outside the plasma region get zero. Fractions are of the cell's area in logical coordinates.
!------------------------------------------------------------------------------
SUBROUTINE gs_plasma_cell_fraction(self,frac)
CLASS(gs_equil), INTENT(inout) :: self !< G-S object
REAL(r8), INTENT(out) :: frac(:) !< Plasma fraction of each cell [nc]
TYPE(oft_lag_brinterp) :: psi_eval
REAL(r8) :: goptmp(3,3),v,psitmp(1),pt(3)
REAL(r8), ALLOCATABLE, TARGET :: cut_pts(:,:),cut_wts(:)
REAL(r8), POINTER, DIMENSION(:,:) :: qpts
REAL(r8), POINTER, DIMENSION(:) :: qwts
INTEGER(i4) :: i,m,nq,ncut_max,rule
LOGICAL :: clipped
CLASS(oft_bmesh), POINTER :: smesh
smesh=>self%device%mesh
IF(SIZE(frac)/=smesh%nc)CALL oft_abort('Wrong size of "frac"','gs_plasma_cell_fraction',__FILE__)
psi_eval%u=>self%psi
CALL psi_eval%setup(self%device%fe_rep)
CALL gs_plasma_rule_setup(self,rule,ncut_max,clipped)
ALLOCATE(cut_pts(3,ncut_max),cut_wts(ncut_max))
frac=0.d0
DO i=1,smesh%nc
  IF(smesh%reg(i)/=1)CYCLE
  CALL gs_plasma_cell_quad(self,i,rule,psi_eval%vals,cut_pts,cut_wts,nq,qpts,qwts)
  DO m=1,nq
    IF(.NOT.clipped)THEN
      CALL smesh%jacobian(i,qpts(:,m),goptmp,v)
      CALL psi_eval%interp(i,qpts(:,m),goptmp,psitmp)
      pt=smesh%log2phys(i,qpts(:,m))
      IF((psitmp(1)<=self%plasma_bounds(1)).OR.(.NOT.gs_test_bounds(self,pt)))CYCLE
    END IF
    frac(i)=frac(i)+qwts(m)
  END DO
END DO
DEALLOCATE(cut_pts,cut_wts)
CALL psi_eval%delete
END SUBROUTINE gs_plasma_cell_fraction
!------------------------------------------------------------------------------
!> Compute plasma loop voltage
!------------------------------------------------------------------------------
subroutine gs_calc_vloop(self,vloop)
class(gs_equil), intent(inout) :: self !< G-S object
real(8), intent(out) :: vloop !< loop voltage
type(oft_lag_brinterp), target :: psi_eval
type(oft_lag_bginterp), target :: psi_geval
real(8) :: itor_loc ! local toroidal current in integration
real(8) :: itor ! toroidal current
real(8) :: I_NI ! non-inductive F*F'
real(8) :: eta_jsq ! eta*j_NI**2
real(8) :: goptmp(3,3)
real(8) :: v ! volume
real(8) :: pt(3) ! radial coordinate
real(8) :: psitmp(1) ! magnetic flux coordinate
REAL(r8), ALLOCATABLE, TARGET :: cut_pts(:,:),cut_wts(:)
REAL(r8), POINTER, DIMENSION(:,:) :: qpts
REAL(r8), POINTER, DIMENSION(:) :: qwts
integer(4) :: i,m
INTEGER(i4) :: nq,ncut_max,rule
LOGICAL :: clipped
class(oft_bmesh), pointer :: smesh
type(gs_factory), pointer :: device
!---
device=>self%device
smesh=>device%mesh
CALL self%eta%update(self) ! Make sure eta is up to date with current equilibrium
IF(ASSOCIATED(self%I_NI))CALL self%I_NI%update(self) ! Make sure I_NI is up to date with current equilibrium
psi_eval%u=>self%psi
CALL psi_eval%setup(device%fe_rep)
CALL psi_geval%shared_setup(psi_eval)
!---
eta_jsq = 0.d0
I_NI = 0.d0
itor = 0.d0
vloop = 0.d0
CALL gs_plasma_rule_setup(self,rule,ncut_max,clipped)
ALLOCATE(cut_pts(3,ncut_max),cut_wts(ncut_max)) ! Empty without cut cells
!!$omp parallel do private(m,goptmp,v,psitmp,gpsitmp,pt,itor_loc) &
!!$omp reduction(+:itor) reduction(+:vol) &
do i=1,smesh%nc
  IF(smesh%reg(i)/=1)CYCLE
  CALL gs_plasma_cell_quad(self,i,rule,psi_eval%vals,cut_pts,cut_wts,nq,qpts,qwts)
  do m=1,nq
    call smesh%jacobian(i,qpts(:,m),goptmp,v)
    call psi_eval%interp(i,qpts(:,m),goptmp,psitmp)
    IF(clipped)psitmp(1)=MAX(psitmp(1),self%plasma_bounds(1))
    IF(psitmp(1)<self%plasma_bounds(1))CYCLE
    pt=smesh%log2phys(i,qpts(:,m))
    !---Compute toroidal current itor, and eta*j^2 eta_jsq (numerator of Vloop integral)
    IF(clipped.OR.gs_test_bounds(self,pt))THEN
      IF(ASSOCIATED(self%I_NI))I_NI=self%I_NI%Fp(psitmp(1))
      IF(self%mode==0)THEN
        itor_loc = (self%p_scale*pt(1)*self%P%Fp(psitmp(1)) &
          + self%I%Fp(psitmp(1))*((self%ffp_scale**2)*self%I%f(psitmp(1))+self%ffp_scale*self%I%f_offset - I_NI)/(pt(1)+gs_epsilon))
      ELSE
        itor_loc = (self%p_scale*pt(1)*self%P%Fp(psitmp(1)) &
          + (0.5d0*self%ffp_scale*self%I%Fp(psitmp(1)) - I_NI)/(pt(1)+gs_epsilon))
      END IF
      eta_jsq = eta_jsq + (itor_loc**2)*v*qwts(m)*pt(1)*self%eta%fp(psitmp(1))
      itor = itor + itor_loc*v*qwts(m)
    END IF
  end do
end do
DEALLOCATE(cut_pts,cut_wts)
eta_jsq=eta_jsq*(2*pi/(mu0*mu0))
itor=itor/mu0
!---Vloop = integral(eta_jsq) / itor
vloop=self%psiscale*(eta_jsq/itor)
!
CALL psi_eval%delete
CALL psi_geval%delete
end subroutine gs_calc_vloop
!------------------------------------------------------------------------------
!> Needs Docs
!------------------------------------------------------------------------------
subroutine gs_save_tokamaker(self,filename)
class(gs_equil), intent(inout) :: self
character(LEN=*), intent(in) :: filename
real(r8), pointer :: vals_tmp(:)
integer(4) :: hash_tmp,io_unit
logical :: pm_save
TYPE(hdf5_file) :: fh
IF(ASSOCIATED(self%P_ani))CALL oft_abort('Anisotropic pressure profiles not currently supported in tokamaker save.','gs_save_tokamaker',__FILE__)
!---Create file and write all data while open
CALL hdf5_open_file(fh,filename,create=.TRUE.)
! CALL hdf5_create_group(filename,'mesh')
! CALL hdf5_write(self%device%fe_rep%mesh%r,filename,'mesh/R')
! CALL hdf5_write(self%device%fe_rep%mesh%lc,filename,'mesh/LC')
CALL hdf5_create_group(filename,'tokamaker',handle=fh)
CALL hdf5_write(self%device%fe_rep%order,filename,'tokamaker/FE_ORDER',handle=fh)
hash_tmp = oft_simple_hash(C_LOC(self%device%mesh%lc),INT(4*3*self%device%mesh%nc,8))
CALL hdf5_write(hash_tmp,filename,'tokamaker/LC_HASH',handle=fh)
hash_tmp = oft_simple_hash(C_LOC(self%device%mesh%reg),INT(4*self%device%mesh%nc,8))
CALL hdf5_write(hash_tmp,filename,'tokamaker/REG_HASH',handle=fh)
CALL hdf5_write(self%device%ncoils,filename,'tokamaker/NCOILS',handle=fh)
!---
NULLIFY(vals_tmp)
CALL self%psi%get_local(vals_tmp)
CALL hdf5_write(vals_tmp,filename,'tokamaker/PSI',handle=fh)
DEALLOCATE(vals_tmp)
CALL hdf5_write(self%coil_currs,filename,'tokamaker/COIL_CURRENTS',handle=fh)
!---
CALL hdf5_write(self%ffp_scale,filename,'tokamaker/FFP_SCALE',handle=fh)
CALL hdf5_write(self%I%f_offset,filename,'tokamaker/F0',handle=fh)
CALL hdf5_create_group(filename,'tokamaker/FFP_PROFILE',handle=fh)
CALL self%I%save(filename,'tokamaker/FFP_PROFILE',handle=fh)
CALL hdf5_write(self%p_scale,filename,'tokamaker/P_SCALE',handle=fh)
CALL hdf5_create_group(filename,'tokamaker/PP_PROFILE',handle=fh)
CALL self%P%save(filename,'tokamaker/PP_PROFILE',handle=fh)
IF(ASSOCIATED(self%I_NI))THEN
  CALL hdf5_create_group(filename,'tokamaker/NI_PROFILE',handle=fh)
  CALL self%I_NI%save(filename,'tokamaker/NI_PROFILE',handle=fh)
END IF
IF(ASSOCIATED(self%eta))THEN
  CALL hdf5_create_group(filename,'tokamaker/ETA_PROFILE',handle=fh)
  CALL self%eta%save(filename,'tokamaker/ETA_PROFILE',handle=fh)
END IF
!---Save kinetic profiles (Te, Ti, ne, ni, Zeff, jphi_fixed, jphi_saw) if set
IF(ASSOCIATED(self%Te))THEN
  CALL hdf5_create_group(filename,'tokamaker/TE_PROFILE',handle=fh)
  CALL self%Te%save(filename,'tokamaker/TE_PROFILE',handle=fh)
END IF
IF(ASSOCIATED(self%Ti))THEN
  CALL hdf5_create_group(filename,'tokamaker/TI_PROFILE',handle=fh)
  CALL self%Ti%save(filename,'tokamaker/TI_PROFILE',handle=fh)
END IF
IF(ASSOCIATED(self%ne))THEN
  CALL hdf5_create_group(filename,'tokamaker/NE_PROFILE',handle=fh)
  CALL self%ne%save(filename,'tokamaker/NE_PROFILE',handle=fh)
END IF
IF(ASSOCIATED(self%ni))THEN
  CALL hdf5_create_group(filename,'tokamaker/NI_DENS_PROFILE',handle=fh)
  CALL self%ni%save(filename,'tokamaker/NI_DENS_PROFILE',handle=fh)
END IF
IF(ASSOCIATED(self%Zeff))THEN
  CALL hdf5_create_group(filename,'tokamaker/ZEFF_PROFILE',handle=fh)
  CALL self%Zeff%save(filename,'tokamaker/ZEFF_PROFILE',handle=fh)
END IF
IF(ASSOCIATED(self%jphi_fixed))THEN
  CALL hdf5_create_group(filename,'tokamaker/JPHI_FIXED_PROFILE',handle=fh)
  CALL self%jphi_fixed%save(filename,'tokamaker/JPHI_FIXED_PROFILE',handle=fh)
END IF
IF(ASSOCIATED(self%jphi_saw))THEN
  CALL hdf5_create_group(filename,'tokamaker/JPHI_SAW_PROFILE',handle=fh)
  CALL self%jphi_saw%save(filename,'tokamaker/JPHI_SAW_PROFILE',handle=fh)
END IF
! IF(ASSOCIATED(self%P_ani))THEN
!   CALL hdf5_create_group(filename,'tokamaker/P_ANI')
!   CALL self%P_ani%save(filename,'tokamaker/P_ANI')
! END IF
!---
CALL hdf5_write(self%plasma_bounds,filename,'tokamaker/PSI_BOUNDS',handle=fh)
CALL hdf5_write(self%o_point,filename,'tokamaker/O_POINT',handle=fh)
CALL hdf5_write(self%lim_point,filename,'tokamaker/LIM_POINT',handle=fh)
CALL hdf5_write(self%diverted,filename,'tokamaker/DIVERTED',handle=fh)
!---
IF(self%Ip_target>0.d0)CALL hdf5_write(self%Ip_target,filename,'tokamaker/IP_TARGET',handle=fh)
IF(self%Ip_ratio_target>-1.d98)CALL hdf5_write(self%Ip_ratio_target,filename,'tokamaker/IP_RATIO_TARGET',handle=fh)
IF(self%R0_target>0.d0)CALL hdf5_write(self%R0_target,filename,'tokamaker/R0_TARGET',handle=fh)
IF(self%Z0_target>-1.d98)CALL hdf5_write(self%Z0_target,filename,'tokamaker/Z0_TARGET',handle=fh)
IF(self%pax_target>0.d0)CALL hdf5_write(self%pax_target,filename,'tokamaker/PAX_TARGET',handle=fh)
IF(self%estore_target>0.d0)CALL hdf5_write(self%estore_target,filename,'tokamaker/ESTORE_TARGET',handle=fh)
IF(self%dflux_target>-1.d98)CALL hdf5_write(self%dflux_target,filename,'tokamaker/DFLUX_TARGET',handle=fh)
IF(self%isoflux_ntargets>0)CALL hdf5_write(self%isoflux_targets,filename,'tokamaker/ISOFLUX_TARGETS',handle=fh)
IF(self%flux_ntargets>0)CALL hdf5_write(self%flux_targets,filename,'tokamaker/FLUX_TARGETS',handle=fh)
IF(self%saddle_ntargets>0)CALL hdf5_write(self%saddle_targets,filename,'tokamaker/SADDLE_TARGETS',handle=fh)
IF(self%mirnov_ntargets>0)CALL hdf5_write(self%mirnov_targets,filename,'tokamaker/MIRNOV_TARGETS',handle=fh)
CALL hdf5_close_file(fh)
end subroutine gs_save_tokamaker
!------------------------------------------------------------------------------
!> Load TokaMaker equilibrium from a file created by \ref oft_gs_util::gs_save_tokamaker
!!
!! The file is opened once and all data is read through the same handle.
!------------------------------------------------------------------------------
SUBROUTINE gs_load_tokamaker(self,filename,error_string)
CLASS(gs_equil), INTENT(inout) :: self !< G-S object
CHARACTER(LEN=*), INTENT(in) :: filename !< Name of file to load
CHARACTER(LEN=OFT_ERROR_SLEN), INTENT(out) :: error_string !< Error message (empty on success)
TYPE(hdf5_file) :: fh
LOGICAL :: success
error_string=''
CALL hdf5_open_file(fh,filename,readonly=.TRUE.,success=success)
IF(.NOT.success)THEN
  error_string='Failed to open file.'
  RETURN
END IF
CALL gs_load_tokamaker_fh(self,filename,error_string,fh)
CALL hdf5_close_file(fh)
END SUBROUTINE gs_load_tokamaker
!------------------------------------------------------------------------------
!> Load TokaMaker equilibrium using an open file handle (see \ref oft_gs_util::gs_load_tokamaker)
!------------------------------------------------------------------------------
SUBROUTINE gs_load_tokamaker_fh(self,filename,error_string,fh)
CLASS(gs_equil), INTENT(inout) :: self !< G-S object
CHARACTER(LEN=*), INTENT(in) :: filename !< Name of file to load
CHARACTER(LEN=OFT_ERROR_SLEN), INTENT(out) :: error_string !< Error message (empty on success)
TYPE(hdf5_file), INTENT(in) :: fh !< Open handle for `filename`
integer(4) :: hash_tmp,hash_in,io_unit,int_tmp,ndims
integer(i4), allocatable :: dim_sizes(:)
REAL(r8) :: pt_tmp(2),scale_tmp,diff_val
real(r8), pointer :: vals_tmp(:)
logical :: success,pm_save,logical_tmp,restored
CLASS(flux_func), POINTER :: I_base
CHARACTER(LEN=:), ALLOCATABLE :: profType
error_string=''
! CALL hdf5_write(self%device%fe_rep%mesh%r,filename,'mesh/R')
! CALL hdf5_write(self%device%fe_rep%mesh%lc,filename,'mesh/LC')
!---Check compatibility of mesh and FE representation
CALL hdf5_read(int_tmp,filename,'tokamaker/FE_ORDER',success=success,handle=fh)
IF(.NOT.success)THEN
  error_string='Failed to read FE order.'
  RETURN
END IF
IF(int_tmp/=self%device%fe_rep%order)THEN
  error_string='FE order of equilibrium does not match current device.'
  RETURN
END IF
hash_tmp = oft_simple_hash(C_LOC(self%device%mesh%lc),INT(4*3*self%device%mesh%nc,8))
CALL hdf5_read(hash_in,filename,'tokamaker/LC_HASH',success=success,handle=fh)
IF(.NOT.success)THEN
  error_string='Failed to read cell list hash.'
  RETURN
END IF
IF(hash_tmp/=hash_in)THEN
  error_string='Cell list hash for equilibrium does not match current device.'
  RETURN
END IF
hash_tmp = oft_simple_hash(C_LOC(self%device%mesh%reg),INT(4*self%device%mesh%nc,8))
CALL hdf5_read(hash_in,filename,'tokamaker/REG_HASH',success=success,handle=fh)
IF(.NOT.success)THEN
  error_string='Failed to read region hash.'
  RETURN
END IF
IF(hash_tmp/=hash_in)THEN
  error_string='Region hash for equilibrium does not match current device.'
  RETURN
END IF
CALL hdf5_read(int_tmp,filename,'tokamaker/NCOILS',success=success,handle=fh)
IF(.NOT.success)THEN
  error_string='Failed to read number of coils.'
  RETURN
END IF
IF(int_tmp/=self%device%ncoils)THEN
  error_string='Number of coils for equilibrium does not match current device.'
  RETURN
END IF
!---Load psi and update bounds
NULLIFY(vals_tmp)
CALL self%psi%get_local(vals_tmp)
CALL hdf5_read(vals_tmp,filename,'tokamaker/PSI',success=success,handle=fh)
IF(.NOT.success)THEN
  error_string='Failed to read PSI values.'
  RETURN
END IF
CALL self%psi%restore_local(vals_tmp)
DEALLOCATE(vals_tmp)
CALL hdf5_read(self%coil_currs,filename,'tokamaker/COIL_CURRENTS',success=success,handle=fh)
IF(.NOT.success)THEN
  error_string='Failed to read coil currents.'
  RETURN
END IF
CALL gs_update_bounds(self)
!---Load kinetic profiles (Te, Ti, ne, ni, Zeff, jphi_fixed, jphi_saw) before flux functions so they are
!   available when flux function update() calls (e.g. jphi_bs_update) are made below
IF(hdf5_field_exist(filename,'tokamaker/TE_PROFILE',handle=fh))THEN
  CALL hdf5_read(profType,filename,'tokamaker/TE_PROFILE/TYPE',success=success,handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to read Te profile type.'
    RETURN
  END IF
  IF(ASSOCIATED(self%Te))THEN
    CALL self%Te%delete()
    DEALLOCATE(self%Te)
  END IF
  CALL gs_profile_alloc(profType,self%Te)
  DEALLOCATE(profType)
  CALL self%Te%load(filename,'tokamaker/TE_PROFILE',success=success,handle=fh)
  CALL gs_profile_load_coord(self%Te,filename,'tokamaker/TE_PROFILE',handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to load Te profile.'
    RETURN
  END IF
END IF
IF(hdf5_field_exist(filename,'tokamaker/TI_PROFILE',handle=fh))THEN
  CALL hdf5_read(profType,filename,'tokamaker/TI_PROFILE/TYPE',success=success,handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to read Ti profile type.'
    RETURN
  END IF
  IF(ASSOCIATED(self%Ti))THEN
    CALL self%Ti%delete()
    DEALLOCATE(self%Ti)
  END IF
  CALL gs_profile_alloc(profType,self%Ti)
  DEALLOCATE(profType)
  CALL self%Ti%load(filename,'tokamaker/TI_PROFILE',success=success,handle=fh)
  CALL gs_profile_load_coord(self%Ti,filename,'tokamaker/TI_PROFILE',handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to load Ti profile.'
    RETURN
  END IF
END IF
IF(hdf5_field_exist(filename,'tokamaker/NE_PROFILE',handle=fh))THEN
  CALL hdf5_read(profType,filename,'tokamaker/NE_PROFILE/TYPE',success=success,handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to read ne profile type.'
    RETURN
  END IF
  IF(ASSOCIATED(self%ne))THEN
    CALL self%ne%delete()
    DEALLOCATE(self%ne)
  END IF
  CALL gs_profile_alloc(profType,self%ne)
  DEALLOCATE(profType)
  CALL self%ne%load(filename,'tokamaker/NE_PROFILE',success=success,handle=fh)
  CALL gs_profile_load_coord(self%ne,filename,'tokamaker/NE_PROFILE',handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to load ne profile.'
    RETURN
  END IF
END IF
IF(hdf5_field_exist(filename,'tokamaker/NI_DENS_PROFILE',handle=fh))THEN
  CALL hdf5_read(profType,filename,'tokamaker/NI_DENS_PROFILE/TYPE',success=success,handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to read ni profile type.'
    RETURN
  END IF
  IF(ASSOCIATED(self%ni))THEN
    CALL self%ni%delete()
    DEALLOCATE(self%ni)
  END IF
  CALL gs_profile_alloc(profType,self%ni)
  DEALLOCATE(profType)
  CALL self%ni%load(filename,'tokamaker/NI_DENS_PROFILE',success=success,handle=fh)
  CALL gs_profile_load_coord(self%ni,filename,'tokamaker/NI_DENS_PROFILE',handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to load ni profile.'
    RETURN
  END IF
END IF
IF(hdf5_field_exist(filename,'tokamaker/ZEFF_PROFILE',handle=fh))THEN
  CALL hdf5_read(profType,filename,'tokamaker/ZEFF_PROFILE/TYPE',success=success,handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to read Zeff profile type.'
    RETURN
  END IF
  IF(ASSOCIATED(self%Zeff))THEN
    CALL self%Zeff%delete()
    DEALLOCATE(self%Zeff)
  END IF
  CALL gs_profile_alloc(profType,self%Zeff)
  DEALLOCATE(profType)
  CALL self%Zeff%load(filename,'tokamaker/ZEFF_PROFILE',success=success,handle=fh)
  CALL gs_profile_load_coord(self%Zeff,filename,'tokamaker/ZEFF_PROFILE',handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to load Zeff profile.'
    RETURN
  END IF
END IF
IF(hdf5_field_exist(filename,'tokamaker/JPHI_FIXED_PROFILE',handle=fh))THEN
  CALL hdf5_read(profType,filename,'tokamaker/JPHI_FIXED_PROFILE/TYPE',success=success,handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to read jphi_fixed profile type.'
    RETURN
  END IF
  IF(ASSOCIATED(self%jphi_fixed))THEN
    CALL self%jphi_fixed%delete()
    DEALLOCATE(self%jphi_fixed)
  END IF
  CALL gs_profile_alloc(profType,self%jphi_fixed)
  DEALLOCATE(profType)
  CALL self%jphi_fixed%load(filename,'tokamaker/JPHI_FIXED_PROFILE',success=success,handle=fh)
  CALL gs_profile_load_coord(self%jphi_fixed,filename,'tokamaker/JPHI_FIXED_PROFILE',handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to load jphi_fixed profile.'
    RETURN
  END IF
END IF
IF(hdf5_field_exist(filename,'tokamaker/JPHI_SAW_PROFILE',handle=fh))THEN
  CALL hdf5_read(profType,filename,'tokamaker/JPHI_SAW_PROFILE/TYPE',success=success,handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to read jphi_saw profile type.'
    RETURN
  END IF
  IF(ASSOCIATED(self%jphi_saw))THEN
    CALL self%jphi_saw%delete()
    DEALLOCATE(self%jphi_saw)
  END IF
  CALL gs_profile_alloc(profType,self%jphi_saw)
  DEALLOCATE(profType)
  CALL self%jphi_saw%load(filename,'tokamaker/JPHI_SAW_PROFILE',success=success,handle=fh)
  CALL gs_profile_load_coord(self%jphi_saw,filename,'tokamaker/JPHI_SAW_PROFILE',handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to load jphi_saw profile.'
    RETURN
  END IF
END IF
!---Load flux functions
CALL hdf5_read(self%ffp_scale,filename,'tokamaker/FFP_SCALE',success=success,handle=fh)
IF(.NOT.success)THEN
  error_string="Failed to read F*F' scale."
  RETURN
END IF
CALL hdf5_read(profType,filename,'tokamaker/FFP_PROFILE/TYPE',success=success,handle=fh)
IF(.NOT.success)THEN
  error_string="Failed to read F*F' profile type."
  RETURN
END IF
IF(ASSOCIATED(self%I))THEN
  CALL self%I%delete()
  DEALLOCATE(self%I)
END IF
CALL gs_profile_alloc(profType,self%I)
DEALLOCATE(profType)
CALL self%I%load(filename,'tokamaker/FFP_PROFILE',success=success,handle=fh)
CALL gs_profile_load_coord(self%I,filename,'tokamaker/FFP_PROFILE',handle=fh)
IF(.NOT.success)THEN
  error_string="Failed to load F*F' profile."
  RETURN
END IF
CALL hdf5_read(self%I%f_offset,filename,'tokamaker/F0',success=success,handle=fh)
IF(.NOT.success)THEN
  error_string='Failed to read F0 values.'
  RETURN
END IF
CALL hdf5_read(self%p_scale,filename,'tokamaker/P_SCALE',success=success,handle=fh)
IF(.NOT.success)THEN
  error_string='Failed to read P scale.'
  RETURN
END IF
CALL hdf5_read(profType,filename,'tokamaker/PP_PROFILE/TYPE',success=success,handle=fh)
IF(.NOT.success)THEN
  error_string="Failed to read P' profile type."
  RETURN
END IF
IF(ASSOCIATED(self%P))THEN
  CALL self%P%delete()
  DEALLOCATE(self%P)
END IF
CALL gs_profile_alloc(profType,self%P)
DEALLOCATE(profType)
CALL self%P%load(filename,'tokamaker/PP_PROFILE',success=success,handle=fh)
CALL gs_profile_load_coord(self%P,filename,'tokamaker/PP_PROFILE',handle=fh)
IF(.NOT.success)THEN
  error_string="Failed to load P' profile."
  RETURN
END IF
IF(hdf5_field_exist(filename,'tokamaker/NI_PROFILE',handle=fh))THEN
  CALL hdf5_read(profType,filename,'tokamaker/NI_PROFILE/TYPE',success=success,handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to read non-inductive current profile type.'
    RETURN
  END IF
  IF(ASSOCIATED(self%I_NI))THEN
    CALL self%I_NI%delete()
    DEALLOCATE(self%I_NI)
  END IF
  CALL gs_profile_alloc(profType,self%I_NI)
  DEALLOCATE(profType)
  CALL self%I_NI%load(filename,'tokamaker/NI_PROFILE',success=success,handle=fh)
  CALL gs_profile_load_coord(self%I_NI,filename,'tokamaker/NI_PROFILE',handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to load non-inductive current profile.'
    RETURN
  END IF
END IF
IF(hdf5_field_exist(filename,'tokamaker/ETA_PROFILE',handle=fh))THEN
  CALL hdf5_read(profType,filename,'tokamaker/ETA_PROFILE/TYPE',success=success,handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to read ETA profile type.'
    RETURN
  END IF
  IF(ASSOCIATED(self%eta))THEN
    CALL self%eta%delete()
    DEALLOCATE(self%eta)
  END IF
  CALL gs_profile_alloc(profType,self%eta)
  DEALLOCATE(profType)
  CALL self%eta%load(filename,'tokamaker/ETA_PROFILE',success=success,handle=fh)
  CALL gs_profile_load_coord(self%eta,filename,'tokamaker/ETA_PROFILE',handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to load ETA profile.'
    RETURN
  END IF
END IF
! IF(hdf5_field_exist(filename,'tokamaker/P_ANI'))THEN
!   CALL hdf5_read(profType,filename,'tokamaker/P_ANI/TYPE',success=success)
!   IF(.NOT.success)GOTO 100
!   IF(ASSOCIATED(self%P_ani))THEN
!     CALL self%P_ani%delete()
!     DEALLOCATE(self%P_ani)
!   END IF
!   CALL gs_ani_alloc(profType,self%P_ani)
!   DEALLOCATE(profType)
!   CALL self%P_ani%load(filename,'tokamaker/P_ANI',success=success)
!   IF(.NOT.success)GOTO 100
!   CALL self%P_ani%update(self)
! END IF
!---Check consistency of values and warn if they differ beyond expected numerical differences
CALL hdf5_read(pt_tmp,filename,'tokamaker/PSI_BOUNDS',success=success,handle=fh)
IF(.NOT.success)THEN
  error_string='Failed to read PSI bounds.'
  RETURN
END IF
diff_val=ABS(pt_tmp(2)-pt_tmp(1))*1.d-2
IF(ANY(ABS(pt_tmp-self%plasma_bounds)>diff_val))THEN
  CALL oft_warn('Plasma bounds in equilibrium file do not match recomputed values.')
END IF
CALL hdf5_read(pt_tmp,filename,'tokamaker/O_POINT',success=success,handle=fh)
IF(.NOT.success)THEN
  error_string='Failed to read O-point.'
  RETURN
END IF
diff_val=self%device%mesh%hrms
IF(SQRT(SUM((pt_tmp-self%o_point)**2))>diff_val)THEN
  CALL oft_warn('O-point in equilibrium file does not match recomputed location.')
END IF
CALL hdf5_read(pt_tmp,filename,'tokamaker/LIM_POINT',success=success,handle=fh)
IF(.NOT.success)THEN
  error_string='Failed to read Limiting point.'
  RETURN
END IF
diff_val=self%device%mesh%hrms
IF(SQRT(SUM((pt_tmp-self%lim_point)**2))>diff_val)THEN
  CALL oft_warn('Limiting point in equilibrium file does not match recomputed location.')
END IF
CALL hdf5_read(logical_tmp,filename,'tokamaker/DIVERTED',success=success,handle=fh)
IF(.NOT.success)THEN
  error_string='Failed to read Diverted status.'
  RETURN
END IF
IF(logical_tmp.NEQV.self%diverted)THEN
  CALL oft_warn('Diverted status in equilibrium file does not match recomputed value.')
END IF
!---Load targets and coil currents
IF(hdf5_field_exist(filename,'tokamaker/IP_TARGET',handle=fh))THEN
  CALL hdf5_read(self%Ip_target,filename,'tokamaker/IP_TARGET',success=success,handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to read Ip target.'
    RETURN
  END IF
END IF
IF(hdf5_field_exist(filename,'tokamaker/IP_RATIO_TARGET',handle=fh))THEN
  CALL hdf5_read(self%Ip_ratio_target,filename,'tokamaker/IP_RATIO_TARGET',success=success,handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to read Ip ratio target.'
    RETURN
  END IF
END IF
IF(hdf5_field_exist(filename,'tokamaker/R0_TARGET',handle=fh))THEN
  CALL hdf5_read(self%R0_target,filename,'tokamaker/R0_TARGET',success=success,handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to read R0 target.'
    RETURN
  END IF
END IF
IF(hdf5_field_exist(filename,'tokamaker/Z0_TARGET',handle=fh))THEN
  CALL hdf5_read(self%Z0_target,filename,'tokamaker/Z0_TARGET',success=success,handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to read Z0 target.'
    RETURN
  END IF
END IF
IF(hdf5_field_exist(filename,'tokamaker/PAX_TARGET',handle=fh))THEN
  CALL hdf5_read(self%pax_target,filename,'tokamaker/PAX_TARGET',success=success,handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to read P axis target.'
    RETURN
  END IF
END IF
IF(hdf5_field_exist(filename,'tokamaker/ESTORE_TARGET',handle=fh))THEN
  CALL hdf5_read(self%estore_target,filename,'tokamaker/ESTORE_TARGET',success=success,handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to read stored energy target.'
    RETURN
  END IF
END IF
IF(hdf5_field_exist(filename,'tokamaker/DFLUX_TARGET',handle=fh))THEN
  CALL hdf5_read(self%dflux_target,filename,'tokamaker/DFLUX_TARGET',success=success,handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to read dflux target.'
    RETURN
  END IF
END IF
IF(hdf5_field_exist(filename,'tokamaker/ISOFLUX_TARGETS',handle=fh))THEN
  CALL hdf5_field_get_sizes(filename,'tokamaker/ISOFLUX_TARGETS',ndims,dim_sizes,handle=fh)
  IF(dim_sizes(1)/=5)CALL oft_abort('Invalid first dimension for isoflux targets', 'gs_load_tokamaker', __FILE__)
  self%isoflux_ntargets=dim_sizes(2)
  IF(ASSOCIATED(self%isoflux_targets))DEALLOCATE(self%isoflux_targets)
  ALLOCATE(self%isoflux_targets(5,self%isoflux_ntargets))
  DEALLOCATE(dim_sizes)
  CALL hdf5_read(self%isoflux_targets,filename,'tokamaker/ISOFLUX_TARGETS',success=success,handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to read isoflux targets.'
    RETURN
  END IF
END IF
IF(hdf5_field_exist(filename,'tokamaker/FLUX_TARGETS',handle=fh))THEN
  CALL hdf5_field_get_sizes(filename,'tokamaker/FLUX_TARGETS',ndims,dim_sizes,handle=fh)
  IF(dim_sizes(1)/=4)CALL oft_abort('Invalid first dimension for flux targets', 'gs_load_tokamaker', __FILE__)
  self%flux_ntargets=dim_sizes(2)
  IF(ASSOCIATED(self%flux_targets))DEALLOCATE(self%flux_targets)
  ALLOCATE(self%flux_targets(4,self%flux_ntargets))
  DEALLOCATE(dim_sizes)
  CALL hdf5_read(self%flux_targets,filename,'tokamaker/FLUX_TARGETS',success=success,handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to read flux targets.'
    RETURN
  END IF
END IF
IF(hdf5_field_exist(filename,'tokamaker/SADDLE_TARGETS',handle=fh))THEN
  CALL hdf5_field_get_sizes(filename,'tokamaker/SADDLE_TARGETS',ndims,dim_sizes,handle=fh)
  IF(dim_sizes(1)/=3)CALL oft_abort('Invalid first dimension for saddle targets', 'gs_load_tokamaker', __FILE__)
  self%saddle_ntargets=dim_sizes(2)
  IF(ASSOCIATED(self%saddle_targets))DEALLOCATE(self%saddle_targets)
  ALLOCATE(self%saddle_targets(3,self%saddle_ntargets))
  DEALLOCATE(dim_sizes)
  CALL hdf5_read(self%saddle_targets,filename,'tokamaker/SADDLE_TARGETS',success=success,handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to read saddle targets.'
    RETURN
  END IF
END IF
IF(hdf5_field_exist(filename,'tokamaker/MIRNOV_TARGETS',handle=fh))THEN
  CALL hdf5_field_get_sizes(filename,'tokamaker/MIRNOV_TARGETS',ndims,dim_sizes,handle=fh)
  IF(dim_sizes(1)/=6)CALL oft_abort('Invalid first dimension for mirnov targets', 'gs_load_tokamaker', __FILE__)
  self%mirnov_ntargets=dim_sizes(2)
  IF(ASSOCIATED(self%mirnov_targets))DEALLOCATE(self%mirnov_targets)
  ALLOCATE(self%mirnov_targets(6,self%mirnov_ntargets))
  DEALLOCATE(dim_sizes)
  CALL hdf5_read(self%mirnov_targets,filename,'tokamaker/MIRNOV_TARGETS',success=success,handle=fh)
  IF(.NOT.success)THEN
    error_string='Failed to read mirnov targets.'
    RETURN
  END IF
END IF
!---Update all flux functions now that all fields (F0, targets, kinetics) are loaded; a bootstrap
!   F*F' restored from the file is kept as saved (an update would recompute it); the flux map
!   settles from identity, not from one copied with an earlier equilibrium
IF(ASSOCIATED(self%torflux))CALL self%torflux%delete()
CALL torflux_setup(self,resettle=.TRUE.)
IF(ASSOCIATED(self%torflux))CALL self%torflux%update(self)
restored=.FALSE.
I_base=>torflux_unwrap(self%I)
SELECT TYPE(I=>I_base)
  TYPE IS(jphi_bs_flux_func)
    restored=I%ffp_restored
END SELECT
IF(restored)THEN
  CALL torflux_set_bounds(self%I,self%plasma_bounds)
ELSE
  CALL self%I%update(self)
END IF
CALL self%P%update(self)
IF(ASSOCIATED(self%I_NI))CALL self%I_NI%update(self)
IF(ASSOCIATED(self%eta))CALL self%eta%update(self)
END SUBROUTINE gs_load_tokamaker_fh
!---------------------------------------------------------------------------
!> Flux surfaces and profiles of an inverse equilibrium, as written by @ref gs_save_ifile
!!
!! Surfaces at polar angles about the O-point from the contour quadrature (tracer as fallback): uniform
!! \f$ 2\pi(k-1)/(n_\theta-1) \f$ (@p theta_mode = 0, default) or adaptive (@p theta_mode = 1, see below),
!! counter-clockwise from +R, with the periodic point repeated (`k=ntheta`). Either way each point is found on its
!! flux surface of the FE solution. The first flux point is the O-point. Flux points: see @ref ifile_psi_nodes, or
!! @p psi_nodes if present.
!!
!! Adaptive sampling (@p theta_mode = 1) needs no X-point and no shape information: the outermost surface of the file
!! is found at `MAX(4096,2(ntheta-1))` uniform polar angles and @ref ifile_adapt_theta places its points by
!! equidistributing arc length plus the turning angle of the surface and the variation of \f$ \ln|\nabla\psi| \f$
!! along it (weight @p adapt_wt). Their polar angles are then used on every surface, so that
!! the lines of constant poloidal index are rays from the O-point and vary smoothly from surface to surface (angles
!! chosen surface by surface do not, and spoil codes that interpolate across surfaces). Since the outermost surface is
!! the one closest to any X-point, it sets the packing the whole file needs. The reference surface comes from the
!! contour method only (there is no field-line tracer path): with `qprof_backend` /= 0 or without the plasma bounds of a
!! solved equilibrium the call fails before anything is written.
!---------------------------------------------------------------------------
subroutine gs_ifile_surfaces(gseq,npsi,ntheta,psi_pad,cout,rout,zout,bounds,pack_lcfs,axis_pack,error_str, &
  theta_mode,psi_nodes,adapt_wt)
class(gs_equil), intent(inout) :: gseq !< G-S object
integer(4), intent(in) :: npsi !< Number of points in flux coordinate
integer(4), intent(in) :: ntheta !< Number of points in poloidal coordinate (including the periodic point)
REAL(8), intent(in) :: psi_pad !< Padding at LCFS in normalized units
REAL(8), intent(out) :: cout(npsi,6) !< psi, F, p, q, F*dF/dpsi and dp/dpsi on the flux points
REAL(8), intent(out) :: rout(ntheta,npsi) !< R of each surface at each angle
REAL(8), intent(out) :: zout(ntheta,npsi) !< Z of each surface at each angle
REAL(8), intent(out) :: bounds(2) !< [psi_axis, psi_LCFS], unpadded
LOGICAL, OPTIONAL, INTENT(in) :: pack_lcfs !< Use quadratic packing toward LCFS?
REAL(8), OPTIONAL, INTENT(in) :: axis_pack !< Normalized flux of the innermost surface of a geometric axis zone (<= 0: none)
CHARACTER(LEN=OFT_ERROR_SLEN), OPTIONAL, INTENT(out) :: error_str !< Error message (empty on success)
INTEGER(i4), OPTIONAL, INTENT(in) :: theta_mode !< Poloidal sampling: 0 (default) uniform polar angle, 1 adaptive
!< (see @ref ifile_adapt_theta)
REAL(r8), OPTIONAL, INTENT(in) :: psi_nodes(npsi) !< Explicit flux points in normalized flux (0 = axis first, strictly
!< increasing, last < 1); overrides @p psi_pad, @p pack_lcfs and @p axis_pack
REAL(r8), OPTIONAL, INTENT(in) :: adapt_wt !< Adaptive sampling: weight \f$ c \ge 0 \f$ of the shape terms (default 0.5)
INTEGER(i4), PARAMETER :: adapt_nsurf = 8 !< Adaptive sampling: outermost surfaces tried for the reference surface
type(gsinv_interp), pointer :: field
type(oft_lag_brinterp) :: psi_int
TYPE(oft_lag_bginterp) :: psi_geval
real(8) :: gop(3,3),psi_surf(1),pt_last(3)
real(8) :: raxis,zaxis,f(3),pt(3),rmax,x1,x2,xr,xa
real(8), allocatable :: ptout(:,:)
REAL(r8), ALLOCATABLE :: psi_q(:),rzc(:,:,:),qf(:),un(:),th(:)
real(8), parameter :: tol=1.d-10
REAL(r8) :: pad,awt
REAL(r8), ALLOCATABLE :: rz1(:,:,:),qf1(:)
INTEGER(i4) :: j,k,cell,ierr,tmode,m1,i0,i1
LOGICAL :: do_pack,cc_done(npsi)
LOGICAL, ALLOCATABLE :: ok1(:)
CHARACTER(LEN=OFT_ERROR_SLEN) :: err_msg
TYPE(spline_type) :: rz
type(gs_factory), pointer :: device
device=>gseq%device
!---
IF(PRESENT(error_str))error_str=""
do_pack=.FALSE.
IF(PRESENT(pack_lcfs))do_pack=pack_lcfs
tmode=0; awt=0.5d0
IF(PRESENT(theta_mode))tmode=theta_mode
IF(PRESENT(adapt_wt))awt=adapt_wt
pad=psi_pad
!---Check options
err_msg=""
IF((tmode<0).OR.(tmode>1))THEN
  err_msg="theta_mode must be 0 (uniform) or 1 (adaptive)"
ELSE IF((tmode==1).AND.(.NOT.(awt>=0.d0)))THEN
  err_msg="adaptive sampling needs adapt_wt >= 0"
ELSE IF((tmode==1).AND.(ntheta<3))THEN
  err_msg="adaptive sampling needs ntheta >= 3"
ELSE IF((tmode==1).AND.((qprof_backend/=0).OR.(.NOT.(gseq%plasma_bounds(1)>-1.d98))))THEN
  err_msg="theta_sampling='adaptive' requires the contour method (qprof_backend=0) and the plasma bounds of a " &
    //"solved equilibrium; it has no field-line tracer path"
ELSE IF(PRESENT(psi_nodes))THEN
  IF(npsi<3)THEN
    err_msg="psi_nodes needs at least 3 nodes"
  ELSE IF(psi_nodes(1)/=0.d0)THEN
    err_msg="psi_nodes(1) must be 0 (the magnetic axis)"
  ELSE IF(ANY(psi_nodes(2:npsi)-psi_nodes(1:npsi-1)<=0.d0))THEN
    err_msg="psi_nodes must be strictly increasing"
  ELSE IF(.NOT.(psi_nodes(npsi)<1.d0))THEN
    err_msg="psi_nodes must end inside the LCFS (last node < 1)"
  END IF
END IF
IF(err_msg/="")THEN
  IF(PRESENT(error_str))THEN
    error_str=err_msg
    RETURN
  END IF
  CALL oft_abort(TRIM(err_msg),'gs_ifile_surfaces',__FILE__)
END IF
!---Flux points
ALLOCATE(un(npsi))
IF(PRESENT(psi_nodes))THEN
  !---Padding at the last node; un is the fraction of the padded axis-to-LCFS flux left to the last node
  pad=1.d0-psi_nodes(npsi)
  un=(1.d0-psi_nodes-pad)/(1.d0-pad)
  un(1)=1.d0; un(npsi)=0.d0
ELSE
  xa=0.d0
  IF(PRESENT(axis_pack))xa=axis_pack/(1.d0-psi_pad)
  CALL ifile_psi_nodes(npsi,do_pack,xa,un,ierr)
  IF(ierr/=0)THEN
    DEALLOCATE(un)
    IF(PRESENT(error_str))THEN
      error_str="axis_pack must be below the LCFS and leave npsi room for the axis zone"
    RETURN
    END IF
    CALL oft_abort('Invalid axis_pack','gs_ifile_surfaces',__FILE__)
  END IF
END IF
!---
raxis=gseq%o_point(1)
zaxis=gseq%o_point(2)
x1=0.d0; x2=1.d0
IF(gseq%plasma_bounds(1)>-1.d98)THEN
  x1=gseq%plasma_bounds(1); x2=gseq%plasma_bounds(2)
END IF
bounds=[x2,x1]
!
xr = (x2-x1)
x1 = x1 + xr*pad
xr = (x2-x1)
!
psi_int%u=>gseq%psi
CALL psi_int%setup(device%fe_rep)
!---Adaptive sampling: angles from the outermost surface (first one the contour accepts, among the last adapt_nsurf),
!---then used on every surface
IF(tmode==1)THEN
  m1=MAX(4096,2*(ntheta-1))
  i0=MAX(2,npsi-adapt_nsurf+1)
  ALLOCATE(psi_q(npsi-i0+1),rz1(2,m1,npsi-i0+1),qf1(npsi-i0+1),ok1(npsi-i0+1))
  psi_q=(xr*un(i0:npsi)+x1-gseq%plasma_bounds(1))/(gseq%plasma_bounds(2)-gseq%plasma_bounds(1))
  ok1=.FALSE.
  IF((qprof_backend==0).AND.(gseq%plasma_bounds(1)>-1.d98))CALL gs_rays_contour(gseq,npsi-i0+1,psi_q,m1,rz1,qf1,ok1)
  i1=0
  DO k=npsi-i0+1,1,-1
    IF(ok1(k))THEN
      i1=k; EXIT
    END IF
  END DO
  IF(i1>0)THEN
    CALL psi_geval%shared_setup(psi_int)
    ALLOCATE(th(ntheta-1))
    CALL ifile_adapt_surface(device%mesh,psi_geval,m1,rz1(:,:,i1),awt,ntheta-1,th)
    CALL psi_geval%delete()
    IF(oft_debug_print(1))WRITE(*,'(2A,ES11.3,A,F10.6)')oft_indent,'Adaptive sampling: weight = ',awt, &
      ', reference surface (contour flux coordinate) ',psi_q(i1)
  END IF
  DEALLOCATE(psi_q,rz1,qf1,ok1)
  IF(i1==0)THEN
    CALL psi_int%delete()
    DEALLOCATE(un)
    err_msg="theta_sampling='adaptive' found no reference surface: the contour method accepted none of the outermost " &
      //"surfaces (no field-line tracer path)"
    IF(PRESENT(error_str))THEN
      error_str=err_msg
    RETURN
    END IF
    CALL oft_abort(TRIM(err_msg),'gs_ifile_surfaces',__FILE__)
  END IF
END IF
!---Find Rmax along Zaxis
rmax=raxis
cell=0
DO j=1,100
  IF(device%dipole_mode.OR.device%mirror_mode)THEN
    pt=[raxis*j/REAL(100,8),0.d0,0.d0]
  ELSE
    pt=[(device%rmax-raxis)*j/REAL(100,8)+raxis,zaxis,0.d0]
  END IF
  CALL bmesh_findcell(device%mesh,cell,pt,f)
  IF( (MAXVAL(f)>1.d0+tol) .OR. (MINVAL(f)<-tol) )EXIT
  CALL psi_int%interp(cell,f,gop,psi_surf)
  IF(device%dipole_mode.OR.device%mirror_mode)THEN
    IF(psi_surf(1)>x1)EXIT
  ELSE
    IF(psi_surf(1)<x1)EXIT
  END IF
  rmax=pt(1)
END DO
pt_last=[(.9d0*rmax+.1d0*raxis),zaxis,0.d0]
!---
IF(oft_debug_print(1))THEN
  WRITE(*,'(2A)')oft_indent,'Axis Position:'
  CALL oft_increase_indent
  WRITE(*,'(2A,ES11.3)')oft_indent,'R    = ',raxis
  WRITE(*,'(2A,ES11.3)')oft_indent,'Z    = ',zaxis
  WRITE(*,'(2A,ES11.3)')oft_indent,'Rmax = ',rmax
  CALL oft_decrease_indent
END IF
!---Surface flux, F, pressure and their derivatives
do j=2,npsi
  cout(j,1) = xr*un(j) + x1
  cout(j,2)=gs_fpol(gseq,cout(j,1))
  cout(j,3)=gseq%p_scale*gseq%P%f(cout(j,1))/mu0
  cout(j,5:6)=gs_ffprim_pprime(gseq,cout(j,1))
end do
DEALLOCATE(un)
!---Surfaces at uniform polar angle from the contour quadrature (exact on the FE surface);
!---the field-line tracer below is the deprecated method and the fallback for the surfaces it rejects
cc_done=.FALSE.
IF((qprof_backend==0).AND.(gseq%plasma_bounds(1)>-1.d98))THEN
  ALLOCATE(psi_q(npsi-1),rzc(2,ntheta-1,npsi-1),qf(npsi-1))
  psi_q=(cout(2:npsi,1)-gseq%plasma_bounds(1))/(gseq%plasma_bounds(2)-gseq%plasma_bounds(1))
  IF(tmode==1)THEN
    CALL gs_rays_contour(gseq,npsi-1,psi_q,ntheta-1,rzc,qf,cc_done(2:npsi),ang=th)
  ELSE
    CALL gs_rays_contour(gseq,npsi-1,psi_q,ntheta-1,rzc,qf,cc_done(2:npsi))
  END IF
  DO j=2,npsi
    IF(.NOT.cc_done(j))CYCLE
    rout(1:ntheta-1,j)=rzc(1,:,j-1); rout(ntheta,j)=rzc(1,1,j-1)
    zout(1:ntheta-1,j)=rzc(2,:,j-1); zout(ntheta,j)=rzc(2,1,j-1)
    cout(j,4)=cout(j,2)*qf(j-1)
  END DO
  DEALLOCATE(psi_q,rzc,qf)
END IF
!---Trace
IF(.NOT.ALL(cc_done(2:npsi)))THEN
call set_tracer(device%trace_type)
!$omp parallel private(j,psi_surf,pt,ptout,field,rz,gop) firstprivate(pt_last)
ALLOCATE(field)
field%u=>gseq%psi
CALL field%setup(device%fe_rep)
active_tracer%neq=3
active_tracer%B=>field
active_tracer%maxsteps=8e4
active_tracer%raxis=raxis
active_tracer%zaxis=zaxis
active_tracer%inv=.TRUE.
ALLOCATE(ptout(3,active_tracer%maxsteps+1))
!$omp do schedule(dynamic,1)
do j=2,npsi
  IF(cc_done(j))CYCLE
  IF(PRESENT(error_str))THEN
    IF(error_str/="")CYCLE
  END IF
  !---------------------------------------------------------------------------
  ! Trace contour
  !---------------------------------------------------------------------------
  psi_surf = cout(j,1)
  IF(ABS((psi_surf(1)-x1)/xr)<0.02d0)THEN ! Use higher tracing tolerance near the LCFS
    active_tracer%tol=gs_trace_tol(device,1.d-8,1.d-10)
  ELSE
    active_tracer%tol=gs_trace_tol(device,1.d-6,1.d-8)
  END IF
  pt=pt_last
  !$omp critical
  CALL gs_psi2r(gseq,psi_surf(1),pt,psi_int=psi_int)
  !$omp end critical
  CALL tracinginv_fs(device%mesh,pt,ptout)
  pt_last=pt
  !---Exit if trace fails
  IF(active_tracer%status/=1)THEN
    IF(PRESENT(error_str))THEN
      !$omp critical
      WRITE(error_str,"(A,F10.4)")"Tracing failed at psi = ",1.d0-psi_surf
      !$omp end critical
      CYCLE
    ELSE
      call oft_abort('Trace did not complete.','gs_ifile_surfaces',__FILE__)
    END IF
  END IF
  !---------------------------------------------------------------------------
  ! Perform cubic spline interpolation
  !---------------------------------------------------------------------------
  !---Allocate spline
  CALL spline_alloc(rz,active_tracer%nsteps,2)
  !---Setup Spline
  rz%xs(0:active_tracer%nsteps) = ptout(1,1:active_tracer%nsteps+1)/ptout(1,active_tracer%nsteps+1)
  rz%fs(0:active_tracer%nsteps,1) = ptout(2,1:active_tracer%nsteps+1)
  rz%fs(0:active_tracer%nsteps,2) = ptout(3,1:active_tracer%nsteps+1)
  CALL spline_fit(rz,"periodic")
  !---Resample trace
  IF(tmode==1)THEN
    DO k=0,ntheta-2
      CALL spline_eval(rz,th(k+1)/(2.d0*pi),0)
      rout(k+1,j)=rz%f(1)
      zout(k+1,j)=rz%f(2)
    END DO
    rout(ntheta,j)=rout(1,j)
    zout(ntheta,j)=zout(1,j)
  ELSE
    DO k=0,ntheta-1
      CALL spline_eval(rz,k/REAL(ntheta-1,8),0)
      rout(k+1,j)=rz%f(1)
      zout(k+1,j)=rz%f(2)
    END DO
  END IF
  !---Destroy Spline
  CALL spline_dealloc(rz)
  cout(j,4)=cout(j,2)*active_tracer%v(3)/(2*pi) ! Safety Factor (q)
end do
CALL active_tracer%delete
CALL field%delete
DEALLOCATE(ptout,field)
!$omp end parallel
END IF
CALL psi_int%delete()
IF(ALLOCATED(th))DEALLOCATE(th)
IF(PRESENT(error_str))THEN
  IF(error_str/="")RETURN
END IF
!---Information for O-point
rout(:,1)=raxis
zout(:,1)=zaxis
cout(1,1)=x2
cout(1,2)=gs_fpol(gseq,x2)
cout(1,3)=gseq%p_scale*gseq%P%f(x2)/mu0
cout(1,5:6)=gs_ffprim_pprime(gseq,x2)
cout(1,4)=(cout(3,4)-cout(2,4))*(x2-cout(2,1))/(cout(3,1)-cout(2,1)) + cout(2,4)
end subroutine gs_ifile_surfaces
!---------------------------------------------------------------------------
!> Save an inverse-equilibrium (flux-coordinate) file, Fortran unformatted
!!
!! Surfaces and profiles from @ref gs_ifile_surfaces. Records (r8, or r4 if @p single_prec):
!! 1. npsi, ntheta (i4)
!! 2-5. psi, F, p, q on the npsi flux points
!! 6-7. R(ntheta,npsi), Z(ntheta,npsi)
!! 8-9. F*dF/dpsi, dp/dpsi (only if @p profile_derivs)
!! 10. [psi_axis, psi_LCFS], unpadded (only if @p psi_bounds)
!! Flux points: see @ref ifile_psi_nodes, or @p psi_nodes if present; poloidal sampling: see @ref gs_ifile_surfaces.
!---------------------------------------------------------------------------
subroutine gs_save_ifile(gseq,filename,npsi,ntheta,psi_pad,lcfs_press,pack_lcfs,single_prec,profile_derivs,psi_bounds,error_str, &
  axis_pack,theta_mode,psi_nodes,adapt_wt)
class(gs_equil), intent(inout) :: gseq !< G-S object
CHARACTER(LEN=OFT_PATH_SLEN), intent(in) :: filename !< Output filename
integer(4), intent(in) :: npsi !< Number of points in flux coordinate
integer(4), intent(in) :: ntheta !< Number of points in poloidal coordinate
REAL(8), intent(in) :: psi_pad !< Padding at LCFS in normalized units
REAL(8), optional, intent(in) :: lcfs_press !< LCFS pressure
LOGICAL, OPTIONAL, INTENT(in) :: pack_lcfs !< Use quadratic packing toward LCFS?
LOGICAL, OPTIONAL, INTENT(in) :: single_prec !< Save file with single precision fields?
LOGICAL, OPTIONAL, INTENT(in) :: profile_derivs !< Append F*dF/dpsi and dp/dpsi records? (extends the format)
LOGICAL, OPTIONAL, INTENT(in) :: psi_bounds !< Append the unpadded [psi_axis, psi_LCFS] record? (extends the format)
CHARACTER(LEN=OFT_ERROR_SLEN), OPTIONAL, INTENT(out) :: error_str !< Error message (empty on success)
REAL(8), OPTIONAL, INTENT(in) :: axis_pack !< Normalized flux of the innermost surface of a geometric axis zone (<= 0: none)
INTEGER(i4), OPTIONAL, INTENT(in) :: theta_mode !< Poloidal sampling: 0 (default) uniform polar angle, 1 adaptive
!< (see @ref ifile_adapt_theta)
REAL(r8), OPTIONAL, INTENT(in) :: psi_nodes(npsi) !< Explicit flux points in normalized flux (0 = axis first, strictly
!< increasing, last < 1); overrides @p psi_pad, @p pack_lcfs and @p axis_pack
REAL(r8), OPTIONAL, INTENT(in) :: adapt_wt !< Adaptive sampling: weight \f$ c \ge 0 \f$ of the shape terms (default 0.5)
real(8) :: bounds(2)
real(8), allocatable :: rout(:,:),zout(:,:),cout(:,:)
integer(4) :: j,io_unit
LOGICAL :: save_single,save_derivs,save_bounds
!---
IF(PRESENT(error_str))error_str=""
WRITE(*,'(3A)')oft_indent,'Saving iFile: ',TRIM(filename)
CALL oft_increase_indent
save_single=.FALSE.
save_derivs=.FALSE.
save_bounds=.FALSE.
IF(PRESENT(single_prec))save_single=single_prec
IF(PRESENT(profile_derivs))save_derivs=profile_derivs
IF(PRESENT(psi_bounds))save_bounds=psi_bounds
ALLOCATE(cout(npsi,6))
ALLOCATE(rout(ntheta,npsi))
ALLOCATE(zout(ntheta,npsi))
CALL gs_ifile_surfaces(gseq,npsi,ntheta,psi_pad,cout,rout,zout,bounds,pack_lcfs=pack_lcfs,axis_pack=axis_pack, &
  error_str=error_str,theta_mode=theta_mode,psi_nodes=psi_nodes,adapt_wt=adapt_wt)
IF(PRESENT(error_str))THEN
  IF(error_str/="")THEN
    DEALLOCATE(cout,rout,zout)
    CALL oft_decrease_indent
    RETURN
  END IF
END IF
!---Add LCFS pressure if specified
IF(PRESENT(lcfs_press))cout(:,3)=cout(:,3)+lcfs_press
!---------------------------------------------------------------------------
! Create output file
!---------------------------------------------------------------------------
OPEN(NEWUNIT=io_unit,FILE=TRIM(filename),FORM='UNFORMATTED')
!---------------------------------------------------------------------------
! Write array lengths
!---------------------------------------------------------------------------
WRITE(io_unit)INT(npsi,4),INT(ntheta,4)
!---------------------------------------------------------------------------
! Write out flux surface quantities
!
! cout(:,1) -> psi(0:npsi)
! cout(:,2) -> f(0:npsi)
! cout(:,3) -> p(0:npsi)
! cout(:,4) -> q(0:npsi)
!---------------------------------------------------------------------------
DO j=1,4
  IF(save_single)THEN
    WRITE(io_unit)REAL(cout(:,j),4)
  ELSE
    WRITE(io_unit)cout(:,j)
  END IF
END DO
!---------------------------------------------------------------------------
! Write out inverse representation
!
! rout -> r(0:ntheta,0:npsi)
! zout -> z(0:ntheta,0:npsi)
!---------------------------------------------------------------------------
IF(save_single)THEN
  WRITE(io_unit)REAL(rout,4)
  WRITE(io_unit)REAL(zout,4)
ELSE
  WRITE(io_unit)rout
  WRITE(io_unit)zout
END IF
!---------------------------------------------------------------------------
! Optional records (after the original ones; readers tell them apart by length)
!
! cout(:,5) -> F*dF/dpsi(0:npsi)
! cout(:,6) -> dp/dpsi(0:npsi)
! bounds -> [psi_axis, psi_LCFS] (unpadded)
!---------------------------------------------------------------------------
IF(save_derivs)THEN
  DO j=5,6
    IF(save_single)THEN
      WRITE(io_unit)REAL(cout(:,j),4)
    ELSE
      WRITE(io_unit)cout(:,j)
    END IF
  END DO
END IF
IF(save_bounds)THEN
  IF(save_single)THEN
    WRITE(io_unit)REAL(bounds,4)
  ELSE
    WRITE(io_unit)bounds
  END IF
END IF
!---------------------------------------------------------------------------
! Close output file
!---------------------------------------------------------------------------
CLOSE(io_unit)
!---
IF(oft_debug_print(1))THEN
  WRITE(*,'(2A,2ES11.3)')oft_indent,'Psi  = ',cout(npsi,1),cout(1,1)
  WRITE(*,'(2A,F7.2)')oft_indent,'Qmin = ',MINVAL(cout(:,4))
  WRITE(*,'(2A,F7.2)')oft_indent,'Qmax = ',MAXVAL(cout(:,4))
  ! WRITE(*,'(2A)')oft_indent,'Done'
END IF
CALL oft_decrease_indent
!---
DEALLOCATE(cout,rout,zout)
end subroutine gs_save_ifile
!------------------------------------------------------------------------------
!> i-file flux points, as the fraction of the padded axis-to-LCFS flux left to the LCFS (`u(1)=1` is the axis)
!!
!! A surface at fraction \f$ x \f$ from the axis has \f$ u=1-x \f$. Without an axis zone (`xa=0`)
!! \f$ x_j=f(s_j) \f$, \f$ s_j=(j-1)/(n_\psi-1) \f$, with \f$ f(s)=1-(1-s)^2 \f$ if `pack`, else \f$ f(s)=s \f$.
!! With one, surfaces sit at unit steps of \f$ C(s)=m s+\ln[f\,(x_a+f_1)/(x_a(f+f_1))]/\ln 1.5 \f$ from
!! \f$ f=x_a \f$ to \f$ f=1 \f$ (\f$ f_1=f(s_2) \f$): the spacing grows by about 1.5 per surface while \f$ f \ll f_1 \f$
!! and follows \f$ f \f$ beyond. The zone takes \f$ \ln[(x_a+f_1)/(x_a(1+f_1))]/\ln 1.5 \f$ of the surfaces.
!------------------------------------------------------------------------------
SUBROUTINE ifile_psi_nodes(npsi,pack,xa,u,ierr)
INTEGER(i4), INTENT(in) :: npsi !< Number of flux points
LOGICAL, INTENT(in) :: pack !< Quadratic packing toward the LCFS?
REAL(r8), INTENT(in) :: xa !< Innermost surface of the axis zone, as a fraction from the axis (<= 0: no zone)
REAL(r8), INTENT(out) :: u(npsi) !< Flux points (1 at the axis, 0 at the padded LCFS)
INTEGER(i4), INTENT(out) :: ierr !< 1 if the axis zone does not fit
REAL(r8), PARAMETER :: lr=LOG(1.5d0)
REAL(r8) :: s,f1,sa,m,lo,hi
INTEGER(i4) :: j,k
ierr=0
u(1)=1.d0
IF(xa<=0.d0)THEN
  DO j=2,npsi
    s=(j-1)/REAL(npsi-1,r8)
    IF(pack)THEN
      u(j)=(1.d0-s)**2
    ELSE
      u(j)=1.d0-s
    END IF
  END DO
  RETURN
END IF
IF(xa>=1.d0)THEN
  ierr=1
  RETURN
END IF
f1=pfun(1.d0/REAL(npsi-1,r8))
sa=xa
IF(pack)sa=1.d0-SQRT(1.d0-xa)
m=(npsi-2-LOG((xa+f1)/(xa*(1.d0+f1)))/lr)/(1.d0-sa)
IF(m<=0.d0)THEN
  ierr=1
  RETURN
END IF
!---Bisection for C(s)=C(sa)+j-2
DO j=2,npsi-1
  lo=sa; hi=1.d0
  DO k=1,100
    s=0.5d0*(lo+hi)
    IF(m*s+LOG(pfun(s)*(xa+f1)/(xa*(pfun(s)+f1)))/lr<m*sa+(j-2))THEN
      lo=s
    ELSE
      hi=s
    END IF
  END DO
  u(j)=1.d0-pfun(s)
END DO
u(npsi)=0.d0
CONTAINS
!> Packing \f$ f(s) \f$
PURE FUNCTION pfun(s) RESULT(f)
REAL(r8), INTENT(in) :: s
REAL(r8) :: f
f=s
IF(pack)f=1.d0-(1.d0-s)**2
END FUNCTION pfun
END SUBROUTINE ifile_psi_nodes
!------------------------------------------------------------------------------
!> Adaptive i-file polar angles of one closed flux surface, from its points at uniform polar angle
!!
!! Point density per unit arc length
!! \f$ \rho \propto 1/L + c\,(|\kappa| + |d\ln|\nabla\psi|/dl|)/(\Theta + \Lambda) \f$, with \f$ L \f$ the length of
!! the surface, \f$ \kappa \f$ its curvature, \f$ \Theta = \oint |\kappa|\,dl \f$ its total turning angle and
!! \f$ \Lambda = \oint |d\ln|\nabla\psi|| \f$: arc length is equidistributed together with the two things the
!! integrand \f$ dl/(R|\nabla\psi|) \f$ of \f$ q \f$ varies with along the surface, its direction and \f$ |\nabla\psi| \f$,
!! so that a share \f$ c/(1+c) \f$ of the points follows them. Near an X-point at distance \f$ \delta \f$ from the
!! surface, \f$ |\nabla\psi| \f$ grows linearly with the distance from the X-point and the surface turns within
!! \f$ \delta \f$ of its closest point, so the points are graded there like \f$ \delta\sinh u \f$ (the spacing grows
!! with the distance from the closest point), which resolves the peak of the integrand of width \f$ \delta \f$ at a
!! cost that grows only like \f$ \ln(L/\delta) \f$. No X-point information is used, so the same rule applies to
!! diverted, double-null and limited plasmas and to any shape; for a smooth surface it adds a mild shape-following
!! share of points. @ref gs_save_ifile applies it to the outermost surface and uses the same angles on all surfaces.
!!
!! Discrete form over the `m` input points: chord lengths, turning angles between neighbouring chords and differences
!! of \f$ \ln|\nabla\psi| \f$ between neighbouring points give the cumulative density \f$ W \f$ at each point; the
!! angles where \f$ W \f$ reaches \f$ (k-1)/n \f$ of its total come from a periodic cubic spline of
!! \f$ \theta - 2\pi W/W_{tot} \f$ in \f$ W \f$ (linear interpolation of \f$ \theta(W) \f$ if the spline is not monotone
!! or breaks the spacing floor). \f$ \theta_1 = 0 \f$, and the angles increase strictly in \f$ [0,2\pi) \f$.
!!
!! Safeguards for extreme input (a reference surface very close to an X-point, a large @p c): \f$ |\nabla\psi| \f$ is
!! floored at `gm_floor` = \f$10^{-6}\f$ of its mean over the surface before the logarithm (an X-point on the surface
!! would give \f$ \ln 0 \f$), and the weight of each input chord is capped so that no angle spacing falls below
!! `dth_floor` = 0.005 of the uniform spacing \f$ 2\pi/n \f$ (at most 200 times finer than uniform).
!! Neither binds in normal use: on the ITER test and DIII-D-like equilibria the smallest spacing is 0.04 of uniform for
!! the default @p c = 0.5 with the reference surface at normalized flux 0.9999, and 0.0074 for @p c = 2 at 0.99999 with
!! \f$ n \f$ up to 4096; the smallest \f$ |\nabla\psi| \f$ is \f$ 4\times 10^{-3} \f$ of the mean at 0.99999. When a
!! floor does not bind the angles are exactly those of the rule.
!------------------------------------------------------------------------------
SUBROUTINE ifile_adapt_theta(m,rz,gm,c,n,th)
INTEGER(i4), INTENT(in) :: m !< Number of input points
REAL(r8), INTENT(in) :: rz(2,m) !< Input points (R,Z) at polar angles \f$ 2\pi(j-1)/m \f$ about the O-point
REAL(r8), INTENT(in) :: gm(m) !< \f$ |\nabla\psi| \f$ at the input points
REAL(r8), INTENT(in) :: c !< Weight \f$ c \ge 0 \f$ of the shape terms
INTEGER(i4), INTENT(in) :: n !< Number of angles (the periodic end point is not included)
REAL(r8), INTENT(out) :: th(n) !< Angles [rad]
REAL(r8), PARAMETER :: dth_floor = 5.d-3 !< Smallest angle spacing, as a fraction of the uniform spacing \f$ 2\pi/n \f$
REAL(r8), PARAMETER :: gm_floor = 1.d-6 !< Floor of \f$ |\nabla\psi| \f$, as a fraction of its mean over the surface
REAL(r8), ALLOCATABLE :: ds(:),phi(:),tau(:),e(:),w(:),a(:),lgm(:)
REAL(r8) :: ltot,etot,wtot,tgt,cap,capn,su,gmin
INTEGER(i4) :: j,jp,jm,k,ncap
LOGICAL :: mono
TYPE(spline_type) :: sp
ALLOCATE(ds(m),phi(m),tau(m),e(m),w(0:m),lgm(m))
gmin=gm_floor*SUM(gm)/REAL(m,r8) ! ln|grad psi| with |grad psi| floored (an X-point on the surface gives |grad psi| -> 0)
DO j=1,m
  lgm(j)=LOG(MAX(gm(j),gmin))
END DO
DO j=1,m
  jp=MOD(j,m)+1
  ds(j)=SQRT((rz(1,jp)-rz(1,j))**2+(rz(2,jp)-rz(2,j))**2)
  phi(j)=ATAN2(rz(2,jp)-rz(2,j),rz(1,jp)-rz(1,j))
END DO
DO j=1,m ! Turning angle at point j, between chords j-1 and j
  jm=MOD(j-2+m,m)+1
  tau(j)=ABS(ATAN2(SIN(phi(j)-phi(jm)),COS(phi(j)-phi(jm))))
END DO
DO j=1,m ! Chord j: half the turning at each end and the change of ln|grad psi|
  jp=MOD(j,m)+1
  e(j)=0.5d0*(tau(j)+tau(jp))+ABS(lgm(jp)-lgm(j))
END DO
ltot=SUM(ds); etot=SUM(e)
w(0)=0.d0
DO j=1,m
  w(j)=w(j-1)+ds(j)/ltot
  IF(etot>0.d0)w(j)=w(j)+c*e(j)/etot
END DO
wtot=w(m)
!---Spacing floor: the weight of an input chord (polar angle 2 pi/m) is capped at W_tot/(dth_floor m), with W_tot the
!---capped total (exact fixed point: the capped set only grows as the cap falls), so that no output spacing within a chord
!---is below dth_floor 2 pi/n. Not applied (w unchanged) when no chord reaches the cap.
ALLOCATE(a(m))
DO j=1,m
  a(j)=w(j)-w(j-1)
END DO
cap=wtot/(dth_floor*REAL(m,r8))
IF(ANY(a>cap))THEN
  DO
    ncap=COUNT(a>cap)
    su=SUM(a,MASK=(a<=cap))
    capn=su/(dth_floor*REAL(m,r8)-REAL(ncap,r8))
    IF(COUNT(a>capn)==ncap)EXIT
    cap=capn
  END DO
  DO j=1,m
    w(j)=w(j-1)+MIN(a(j),capn)
  END DO
  wtot=w(m)
END IF
DEALLOCATE(a)
!---theta - 2 pi W/W_tot is periodic in W: cubic spline, evaluated at the equidistributed levels
CALL spline_alloc(sp,m,1)
sp%xs(0:m)=w
DO j=0,m-1
  sp%fs(j,1)=2.d0*pi*(REAL(j,r8)/REAL(m,r8)-w(j)/wtot)
END DO
sp%fs(m,1)=sp%fs(0,1)
CALL spline_fit(sp,"periodic")
th(1)=0.d0
DO k=2,n
  tgt=wtot*REAL(k-1,r8)/REAL(n,r8)
  CALL spline_eval(sp,tgt,0)
  th(k)=sp%f(1)+2.d0*pi*REAL(k-1,r8)/REAL(n,r8)
END DO
CALL spline_dealloc(sp)
tgt=dth_floor*2.d0*pi/REAL(n,r8) ! The spline must also keep the spacing floor
mono=(2.d0*pi-th(n)>=tgt)
DO k=2,n
  mono=mono.AND.(th(k)-th(k-1)>=tgt)
END DO
IF(.NOT.mono)THEN ! Linear interpolation of theta(W) (monotone, keeps the floor)
  j=1
  DO k=2,n
    tgt=wtot*REAL(k-1,r8)/REAL(n,r8)
    DO WHILE(w(j)<tgt)
      j=j+1
    END DO
    th(k)=2.d0*pi*(REAL(j-1,r8)+(tgt-w(j-1))/(w(j)-w(j-1)))/REAL(m,r8)
  END DO
END IF
DEALLOCATE(ds,phi,tau,e,w,lgm)
END SUBROUTINE ifile_adapt_theta
!------------------------------------------------------------------------------
!> Adaptive angles (@ref ifile_adapt_theta) of a surface given by points at uniform polar angle on it, with
!! \f$ |\nabla\psi| \f$ from the FE solution at the points
!------------------------------------------------------------------------------
SUBROUTINE ifile_adapt_surface(mesh,geval,m,rz,c,n,th)
CLASS(oft_bmesh), INTENT(inout) :: mesh !< Mesh
TYPE(oft_lag_bginterp), INTENT(inout) :: geval !< Gradient interpolator of psi
INTEGER(i4), INTENT(in) :: m !< Number of input points
REAL(r8), INTENT(in) :: rz(2,m) !< Input points (R,Z) at polar angles \f$ 2\pi(j-1)/m \f$ about the O-point
REAL(r8), INTENT(in) :: c !< Weight of the shape terms
INTEGER(i4), INTENT(in) :: n !< Number of angles
REAL(r8), INTENT(out) :: th(n) !< Angles [rad]
REAL(r8), ALLOCATABLE :: gm(:)
REAL(r8) :: pt(3),f(3),gop(3,3),v,gv(3)
INTEGER(i4) :: j,cell
ALLOCATE(gm(m))
cell=0
DO j=1,m
  pt=[rz(1,j),rz(2,j),0.d0]
  CALL bmesh_findcell(mesh,cell,pt,f)
  CALL mesh%jacobian(cell,f,gop,v)
  CALL geval%interp(cell,f,gop,gv)
  gm(j)=SQRT(gv(1)**2+gv(2)**2)
END DO
CALL ifile_adapt_theta(m,rz,gm,c,n,th)
DEALLOCATE(gm)
END SUBROUTINE ifile_adapt_surface
!---------------------------------------------------------------------------
!> Save equilibrium to General Atomics gEQDSK file
!------------------------------------------------------------------------------
subroutine gs_save_eqdsk(gseq,filename,nr,nz,rbounds,zbounds,run_info,limiter_file,psi_pad,rcentr_in,trunc_eq,lcfs_press,cocos,error_str)
class(gs_equil), intent(inout) :: gseq !< Equilibrium to save
CHARACTER(LEN=OFT_PATH_SLEN), intent(in) :: filename !< Outpute filename
integer(4), intent(in) :: nr !< Number of radial points for flux/psi grid
integer(4), intent(in) :: nz !< Number of vertical points for flux grid
real(8), intent(in) :: rbounds(2) !< Radial extents for flux grid
real(8), intent(in) :: zbounds(2) !< Radial extents for flux grid
CHARACTER(LEN=40), intent(in) :: run_info !< Run information string [40]
CHARACTER(LEN=OFT_PATH_SLEN), intent(in) :: limiter_file !< Path to limiter file
REAL(8), intent(in) :: psi_pad !< Padding at LCFS in normalized units
REAL(8), optional, intent(in) :: rcentr_in !< Value to use for RCENTR (otherwise geometric center is used)
LOGICAL, OPTIONAL, INTENT(in) :: trunc_eq !< Truncate equilibrium at psi_pad
REAL(8), optional, intent(in) :: lcfs_press !< LCFS pressure
INTEGER, OPTIONAL, INTENT(in) :: cocos
CHARACTER(LEN=OFT_ERROR_SLEN), OPTIONAL, INTENT(out) :: error_str
!
real(8) :: psi_surf,rmax,x1,x2,raxis,zaxis,xr,psi_trace
real(8) :: pt(3),pt_last(3),f(3),psi_tmp(1),gop(3,3)
type(oft_lag_brinterp) :: psi_int
real(8), pointer :: ptout(:,:),rout(:),zout(:)
real(8), parameter :: tol=1.d-10
integer(4) :: i,j,k,cell,io_unit,lim_max
type(gsinv_interp), pointer :: field
TYPE(spline_type) :: rz
type(gs_factory), pointer :: device
!---
INTEGER(4) :: nlim
REAL(8), ALLOCATABLE, DIMENSION(:) :: rlim,zlim
CHARACTER(LEN=48) :: eqdsk_case
INTEGER(4) :: idum
REAL(8) :: rdim,zdim,rleft,zmid,rcentr,bcentr,itor,xdum,rHFS,rLFS,zHFS,fpp(2)
REAL(8), ALLOCATABLE, DIMENSION(:) :: fpol,pres,ffprim,pprime,qpsi,ftrace,psi_q,qf
REAL(8), ALLOCATABLE, DIMENSION(:,:) :: psirz
REAL(8), ALLOCATABLE, DIMENSION(:,:,:) :: rzc
LOGICAL :: do_truncate,cc_done(nr)
!---
device=>gseq%device
IF(PRESENT(error_str))error_str=""
WRITE(*,'(3A)')oft_indent,'Saving gEQDSK: ',TRIM(filename)
CALL oft_increase_indent
!---
ALLOCATE(fpol(nr),pres(nr),ffprim(nr),pprime(nr),qpsi(nr))
ALLOCATE(psirz(nr,nz))
!---
raxis=gseq%o_point(1)
zaxis=gseq%o_point(2)
x1=0.d0; x2=1.d0
IF(gseq%plasma_bounds(1)>-1.d98)THEN
  x1=gseq%plasma_bounds(1); x2=gseq%plasma_bounds(2)
END IF
do_truncate=.TRUE.
IF(PRESENT(trunc_eq))do_truncate=trunc_eq
xr = (x2-x1)
IF(do_truncate)THEN
  x1 = x1 + xr*psi_pad
  xr = (x2-x1)
END IF
psi_int%u=>gseq%psi
CALL psi_int%setup(device%fe_rep)
!---Find Rmax along Zaxis
rmax=raxis
cell=0
DO j=1,100
  IF(device%dipole_mode)THEN
    pt=[raxis*j/REAL(100,8),0.d0,0.d0]
  ELSE
    pt=[(device%rmax-raxis)*j/REAL(100,8)+raxis,zaxis,0.d0]
  END IF
  CALL bmesh_findcell(device%mesh,cell,pt,f)
  IF( (MAXVAL(f)>1.d0+tol) .OR. (MINVAL(f)<-tol) )EXIT
  CALL psi_int%interp(cell,f,gop,psi_tmp)
  IF(device%dipole_mode.OR.device%mirror_mode)THEN
    IF(psi_tmp(1)>x1)EXIT
  ELSE
    IF(psi_tmp(1)<x1)EXIT
  END IF
  rmax=pt(1)
END DO
pt_last=[(.1d0*rmax+.9d0*raxis),zaxis,0.d0]
!---
IF(oft_debug_print(1))THEN
  WRITE(*,'(2A)')oft_indent,'Axis Position:'
  CALL oft_increase_indent
  WRITE(*,'(2A,ES11.3)')oft_indent,'R    = ',raxis
  WRITE(*,'(2A,ES11.3)')oft_indent,'Z    = ',zaxis
  WRITE(*,'(2A,ES11.3)')oft_indent,'Rmax = ',rmax
  CALL oft_decrease_indent
END IF
ALLOCATE(rout(nr))
ALLOCATE(zout(nr))
!---Flux functions on each surface; q is evaluated on the traced surface `psi_trace`
ALLOCATE(ftrace(nr),psi_q(nr))
do j=1,nr
  psi_surf = x2 - xr*((j-1)/REAL(nr-1,8))
  psi_trace = psi_surf
  IF((.NOT.do_truncate).AND.((psi_trace-x1)/xr<psi_pad))psi_trace = x1 + xr*psi_pad
  psi_q(j)=psi_trace
  ftrace(j)=gs_fpol(gseq,psi_trace)
  fpol(j)=gs_fpol(gseq,psi_surf)
  fpp=gs_ffprim_pprime(gseq,psi_surf)
  ffprim(j)=fpp(1); pprime(j)=fpp(2)
  pres(j)=gseq%p_scale*gseq%P%f(psi_surf)/mu0
end do
!---q and the boundary contour (uniform polar angle) from the contour quadrature (exact on the
!---FE surface); the field-line tracer below is the deprecated method and the fallback for the
!---surfaces it rejects (not closed and star-shaped about the O-point)
cc_done=.FALSE.; cc_done(1)=.TRUE.
IF((qprof_backend==0).AND.(gseq%plasma_bounds(1)>-1.d98))THEN
  ALLOCATE(rzc(2,nr-1,nr-1),qf(nr-1))
  psi_q=(psi_q-gseq%plasma_bounds(1))/(gseq%plasma_bounds(2)-gseq%plasma_bounds(1))
  CALL gs_rays_contour(gseq,nr-1,psi_q(2:nr),nr-1,rzc,qf,cc_done(2:nr))
  WHERE(cc_done(2:nr))qpsi(2:nr)=ftrace(2:nr)*qf
  IF(cc_done(nr))THEN
    rout(1:nr-1)=rzc(1,:,nr-1); rout(nr)=rzc(1,1,nr-1)
    zout(1:nr-1)=rzc(2,:,nr-1); zout(nr)=rzc(2,1,nr-1)
  END IF
  DEALLOCATE(rzc,qf)
END IF
!---Trace
IF(.NOT.ALL(cc_done))THEN
call set_tracer(device%trace_type)
!$omp parallel private(j,psi_surf,psi_trace,pt,ptout,field) firstprivate(pt_last)
ALLOCATE(field)
field%u=>gseq%psi
CALL field%setup(device%fe_rep)
active_tracer%neq=3
active_tracer%B=>field
active_tracer%maxsteps=8e4
active_tracer%raxis=raxis
active_tracer%zaxis=zaxis
active_tracer%inv=.TRUE.
!$omp do schedule(dynamic,1)
do j=1,nr
  IF(cc_done(j))CYCLE
  IF(PRESENT(error_str))THEN
    IF(error_str/="")CYCLE
  END IF
  !------------------------------------------------------------------------------
  ! Trace contour
  !------------------------------------------------------------------------------
  psi_surf = x2 - xr*((j-1)/REAL(nr-1,8))
  psi_trace = psi_surf
  IF((.NOT.do_truncate).AND.((psi_trace-x1)/xr<psi_pad))psi_trace = x1 + xr*psi_pad
  IF((psi_trace-x1)/xr<0.02d0)THEN ! Use higher tracing tolerance near the LCFS
    active_tracer%tol=gs_trace_tol(device,1.d-8,1.d-10)
  ELSE
    active_tracer%tol=gs_trace_tol(device,1.d-6,1.d-8)
  END IF
  IF(j>1)THEN
    pt=pt_last
    !$omp critical
    CALL gs_psi2r(gseq,psi_trace,pt,psi_int=psi_int)
    !$omp end critical
    IF(j==nr)THEN
      ALLOCATE(ptout(3,active_tracer%maxsteps+1))
      CALL tracinginv_fs(device%mesh,pt(1:2),ptout)
    ELSE
      CALL tracinginv_fs(device%mesh,pt(1:2))
    END IF
    pt_last=pt
    !---Exit if trace fails
    IF(active_tracer%status/=1)THEN
      IF(PRESENT(error_str))THEN
        !$omp critical
        WRITE(error_str,"(A,F10.4)")"Tracing failed at psi = ",1.d0-(psi_trace-x1)/xr
        !$omp end critical
        CYCLE
      ELSE
        call oft_abort('Trace did not complete.','gs_save_eqdsk',__FILE__)
      END IF
    END IF
  END IF
  IF(j==nr)THEN
    ! !---Get midplane extents
    ! rLFS=ptout(2,1)
    ! zHFS=1.d99
    ! DO k=2,active_tracer%nsteps+1
    !   IF(ABS(ptout(3,k)-zaxis)<zHFS)THEN
    !     zHFS=ABS(ptout(3,k)-zaxis)
    !     rHFS=ptout(2,k)
    !   END IF
    ! END DO
    !------------------------------------------------------------------------------
    ! Perform Cubic Spline Interpolation
    !------------------------------------------------------------------------------
    !---Allocate spline
    CALL spline_alloc(rz,active_tracer%nsteps,2)
    !---Setup Spline
    rz%xs(0:active_tracer%nsteps) = ptout(1,1:active_tracer%nsteps+1)/ptout(1,active_tracer%nsteps+1)
    rz%fs(0:active_tracer%nsteps,1) = ptout(2,1:active_tracer%nsteps+1)
    rz%fs(0:active_tracer%nsteps,2) = ptout(3,1:active_tracer%nsteps+1)
    CALL spline_fit(rz,"periodic")
    !---Resample trace
    DO k=0,nr-1
      CALL spline_eval(rz,k/REAL(nr-1,8),0)
      rout(k+1)=rz%f(1)
      zout(k+1)=rz%f(2)
    END DO
    !---Destroy Spline
    CALL spline_dealloc(rz)
    DEALLOCATE(ptout)
  END IF
  !---Safety Factor (q)
  IF(j>1)qpsi(j)=ftrace(j)*active_tracer%v(3)/(2*pi)
end do
CALL active_tracer%delete
CALL field%delete()
DEALLOCATE(field)
!$omp end parallel
END IF
DEALLOCATE(ftrace,psi_q)
IF(PRESENT(error_str))THEN
  IF(error_str/="")THEN
    DEALLOCATE(rout,zout)
    DEALLOCATE(fpol,pres,ffprim,pprime,qpsi,psirz)
    RETURN
  END IF
END IF
IF(PRESENT(lcfs_press))pres=pres+lcfs_press
!---Extrapolate q on axis
f(1) = x2
f(2) = x2 - xr*(1.d0/REAL(nr-1,8))
f(3) = x2 - xr*(2.d0/REAL(nr-1,8))
qpsi(1) = (qpsi(3)-qpsi(2))*(f(1)-f(2))/(f(3)-f(2)) + qpsi(2)
!---Extrapolate to LCFS
IF(.NOT.do_truncate)THEN
  DO i=1,nr
    pt=[rout(i),zout(i),0.d0]
    pt_last(1:2)=pt(1:2)-gseq%o_point
    pt_last=pt_last/SQRT(SUM(pt_last(1:2)**2))
    CALL gs_psi2pt(gseq,x1,pt,gseq%o_point,pt_last)
    rout(i)=pt(1)
    zout(i)=pt(2)
  END DO
END IF
!---Sample flux grid
rdim = rbounds(2)-rbounds(1)
zdim = zbounds(2)-zbounds(1)
DO i=1,nr
  cell=0
  pt(1) = (i-1)*rdim/REAL(nr-1,8) + rbounds(1)
  DO j=1,nz
    pt(2) = (j-1)*zdim/REAL(nz-1,8) + zbounds(1)
    call bmesh_findcell(device%mesh,cell,pt,f)
    call psi_int%interp(cell,f,gop,psi_tmp)
    psirz(i,j)=psi_tmp(1)
  END DO
END DO
CALL psi_int%delete()
!------------------------------------------------------------------------------
! Create output file
!------------------------------------------------------------------------------
WRITE(eqdsk_case,'(A,1X,A)')'tMaker:',run_info
rleft = rbounds(1)
zmid = (zbounds(2)+zbounds(1))/2.d0
IF(PRESENT(rcentr_in))THEN
  rcentr = rcentr_in
ELSE
  rcentr = (MAXVAL(rout)+MINVAL(rout))/2.d0 !raxis
END IF
bcentr = gseq%I%f_offset/rcentr
CALL gs_itor_nl(gseq,itor)
itor = itor/mu0
idum = 0 ! dummy variable
xdum = 0.d0 ! dummy variable
! Read or set limiting contour
IF(TRIM(limiter_file)=='')THEN
  IF(device%lim_nloops>1)THEN
    IF(nlim/=device%nlim_con+1)CALL oft_warn("Multiply-connected plasma region detected: Using largest boundary loop as limiter")
    nlim=0
    DO i=1,device%lim_nloops
      IF(device%lim_ptr(i+1)-device%lim_ptr(i)>nlim)THEN
        nlim=device%lim_ptr(i+1)-device%lim_ptr(i)
        lim_max=i
      END IF
    END DO
  ELSE
    lim_max=1
  END IF
  nlim=device%lim_ptr(lim_max+1)-device%lim_ptr(lim_max)+1
  ALLOCATE(rlim(nlim),zlim(nlim))
  DO i=device%lim_ptr(lim_max),device%lim_ptr(lim_max+1)-1
    rlim(i-device%lim_ptr(lim_max)+1)=device%mesh%r(1,device%lim_con(i))
    zlim(i-device%lim_ptr(lim_max)+1)=device%mesh%r(2,device%lim_con(i))
  END DO
  rlim(nlim)=rlim(1)
  zlim(nlim)=zlim(1)
  ! rlim=[rbounds(1),rbounds(1),rbounds(2),rbounds(2),rbounds(1)]
  ! zlim=[zbounds(1),zbounds(2),zbounds(2),zbounds(1),zbounds(1)]
ELSE
  WRITE(*,*)'  Limiter file: "',TRIM(limiter_file),'"'
  OPEN(NEWUNIT=io_unit,FILE=TRIM(limiter_file))
  READ(io_unit,*)nlim
  ALLOCATE(rlim(nlim),zlim(nlim))
  DO i=1,nlim
    READ(io_unit,*)rlim(i),zlim(i)
  END DO
  CLOSE(io_unit)
END IF
! COCOS transform
IF(PRESENT(cocos))THEN
  IF(cocos == 2)THEN
    WRITE(*,*) 'Using COCOS=2...'
    ffprim = -ffprim
    pprime = -pprime
    psirz = -psirz
    ! fpol = -fpol
    ! bcentr = -bcentr
    ! itor = -itor
    x1 = -x1
    x2 = -x2
  ELSE IF(cocos /= 7)THEN
    CALL oft_abort('Invalid COCOS version.','gs_save_eqdsk',__FILE__)
  END IF
END IF
! Write out gEQDSK file
2000 format(a48,3i4)
2020 format(5e16.9)
2022 format(2i5)
OPEN(NEWUNIT=io_unit,FILE=TRIM(filename))
WRITE (io_unit,2000) eqdsk_case,0,nr,nz
WRITE (io_unit,2020) eqdsk_val([rdim,zdim,rcentr,rleft,zmid])
WRITE (io_unit,2020) eqdsk_val([raxis,zaxis,x2,x1,bcentr])
WRITE (io_unit,2020) eqdsk_val([itor,x2,xdum,raxis,xdum])
WRITE (io_unit,2020) eqdsk_val([zaxis,xdum,x1,xdum,xdum])
WRITE (io_unit,2020) (eqdsk_val(fpol(i)),i=1,nr)
WRITE (io_unit,2020) (eqdsk_val(pres(i)),i=1,nr)
WRITE (io_unit,2020) (eqdsk_val(ffprim(i)),i=1,nr)
WRITE (io_unit,2020) (eqdsk_val(pprime(i)),i=1,nr)
WRITE (io_unit,2020) ((eqdsk_val(psirz(i,j)),i=1,nr),j=1,nz)
WRITE (io_unit,2020) (eqdsk_val(qpsi(i)),i=1,nr)
WRITE (io_unit,2022) nr,nlim
WRITE (io_unit,2020) (eqdsk_val([rout(i),zout(i)]),i=1,nr)
WRITE (io_unit,2020) (eqdsk_val([rlim(i),zlim(i)]),i=1,nlim)
CLOSE (io_unit)
!---
IF(oft_debug_print(1))THEN
  WRITE(*,'(2A,2ES11.3)')oft_indent,'Psi  = ',x1,x2
  WRITE(*,'(2A,ES11.3)')oft_indent,'Qmin = ',MINVAL(qpsi)
  WRITE(*,'(2A,ES11.3)')oft_indent,'Qmax = ',MAXVAL(qpsi)
END IF
CALL oft_decrease_indent
!---
DEALLOCATE(rout,zout,rlim,zlim)
DEALLOCATE(fpol,pres,ffprim,pprime,qpsi,psirz)
CONTAINS
!> Flush |x| < 1E-99 to zero so (5e16.9) keeps a 2-digit exponent
ELEMENTAL FUNCTION eqdsk_val(x) RESULT(y)
REAL(8), INTENT(in) :: x
REAL(8) :: y
y=x
IF(ABS(y)<1.d-99)y=0.d0
END FUNCTION eqdsk_val
end subroutine gs_save_eqdsk
END MODULE oft_gs_util
