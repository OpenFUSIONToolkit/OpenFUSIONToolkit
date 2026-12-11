!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file tracing.F90
!
!> 2D tracing implementation for Open FUSION Toolkit (OFT)
!!
!! @authors Chris Hansen
!! @date Feburary 2012
!! @ingroup doxy_oft_physics
!---------------------------------------------------------------------------------
module tracing_2d
USE oft_base
USE oft_mesh_type, ONLY: oft_bmesh, bmesh_findcell
USE oft_la_base, ONLY: oft_vector
USE fem_utils, ONLY: bfem_interp
USE oft_lag_basis, ONLY: oft_blag_eval, oft_blag_geval
implicit none
!---------------------------------------------------------------------------------
!> Abstract tracer class for 2D grids
!---------------------------------------------------------------------------------
type, abstract :: tracer
  integer :: neq = 2 !< Number of ODE equations to advance
  logical :: initialized = .FALSE. !< Has tracer been initialized
  logical :: inv = .FALSE. !< Perform tracing in inverse coordinates?
  real(r8) :: dir = 1.d0 !< Sign applied to the ODE right-hand side (`1`: forward, `-1`: backward; physical coordinates only)
  integer(i4) :: maxsteps = 1e6 !< Maximum number of timesteps
  integer(i4) :: nsteps = 0 !< Number of timesteps taken
  integer(i4) :: cell = 0 !< Current cell containing tracer
  integer(i4) :: status = 0 !< Status of tracer
  real(r8) :: tol = 1.d-4 !< Tolerance for ODE solver
  real(r8) :: t = 0.d0 !< Current time
  real(r8) :: dt = 0.d0 !< Timestep (for fixed step methods)
  real(r8) :: tmax = 0.d0 !< Maximum time for integration
  real(r8) :: y(2) = 0.d0 !< Position in real coordinates (eg. X,Y)
  real(r8) :: dy(2) = 0.d0 !< Change in position in real coordinates (eg. X,Y)
  real(r8) :: f(3) = 0.d0 !< Logical position in cell
  real(r8) :: gop(3,3) = 0.d0 !< Gradients of the logical coordinates at the last field evaluation
  real(r8) :: raxis = 0.d0 !< Radial location of axis for inverse coordinates
  real(r8) :: zaxis = 0.d0 !< Vertical location of axis for inverse coordinates
  real(r8), pointer :: v(:) => NULL() !< Current ODE solution vector
  real(r8), pointer :: dv(:) => NULL() !< ODE right-hand side at the last evaluation
  class(bfem_interp), pointer :: B => NULL() !< Interpolation object for field evaluation
  class(oft_bmesh), pointer :: mesh => NULL()
contains
  !> Setup tracer and initialize ODE solver
  procedure(tracer_setup), deferred :: setup
  !> Take one step of the ODE solver
  procedure(tracer_step), deferred :: step
  !> Destroy tracer and deallocate internal storage
  procedure(tracer_step), deferred :: delete
end type tracer
!
abstract interface
!---------------------------------------------------------------------------------
!> Interface definition for \ref tracer::setup
!---------------------------------------------------------------------------------
   subroutine tracer_setup(self,y,cell)
      import tracer
      class(tracer), intent(inout) :: self !< Tracer object
      real(8), intent(in) :: y(2) !< Initial position in physical coordinates
      integer(4), optional, intent(in) :: cell !< Starting guess for cell
   end subroutine tracer_setup
!---------------------------------------------------------------------------------
!> Interface definition for \ref tracer::step and \ref tracer::delete
!---------------------------------------------------------------------------------
   subroutine tracer_step(self)
      import tracer
      class(tracer), intent(inout) :: self !< Tracer object
   end subroutine tracer_step
end interface
!---------------------------------------------------------------------------------
!> Tracer implementation using LSODE as the ODE solver
!---------------------------------------------------------------------------------
type, extends(tracer) :: tracer_lsode
  integer :: lrw = 0 !< Size of LSODE floating point work array
  integer :: liw = 0 !< Size of LSODE integer work array
  integer :: itask = 0 !< Task identifier for LSODE
  integer :: istate = 0 !< Internal state for LSODE
  integer, pointer, dimension(:) :: iwork => NULL() !< LSODE integer work array
  real(r8), pointer, dimension(:) :: rwork => NULL() !< LSODE floating point work array
contains
  procedure :: setup => trace_setup_lsode
  procedure :: step => trace_advance_lsode
  procedure :: delete => trace_delete_lsode
end type tracer_lsode
!---------------------------------------------------------------------------------
!> Tracer implementation using an embedded explicit Runge-Kutta method (Bogacki-Shampine 3(2))
!!
!! The field interpolated from a finite element representation is only piecewise smooth,
!! with jumps in the field or its derivatives at cell boundaries. Steps are therefore
!! limited to end just past the (linearly extrapolated) exit point of the current cell, so
!! that each step integrates a smooth right-hand side. This one-step method keeps no
!! history across cell boundaries, so its error estimate remains reliable and the step
!! size is set by the tolerance instead of by repeated crossings.
!---------------------------------------------------------------------------------
type, extends(tracer) :: tracer_rk
  real(r8) :: h = 0.d0 !< Step size for the next step
  real(r8), pointer, dimension(:,:) :: k => NULL() !< Stage derivatives [neq,4]
contains
  procedure :: setup => trace_setup_rk
  procedure :: step => trace_advance_rk
  procedure :: delete => trace_delete_rk
end type tracer_rk
!---------------------------------------------------------------------------------
!> Tracer implementation using a simple forward Euler method as the ODE solver
!---------------------------------------------------------------------------------
type, extends(tracer) :: tracer_euler
  real(r8), pointer :: dv_last(:) => NULL() !< ODE LHS at last step (for error estimation)
contains
  procedure :: setup => trace_setup_euler
  procedure :: step => trace_advance_euler
  procedure :: delete => trace_delete_euler
end type tracer_euler
!---------------------------------------------------------------------------------
!> Abstract interpolation class for inverse mappings
!---------------------------------------------------------------------------------
type, abstract, extends(bfem_interp) :: cylinv_interp
  real(r8) :: rho = 0.d0 !< Radial position
  real(r8) :: t = 0.d0 !< Poloidal angle
  real(r8) :: eps = 1.d-8 !< Epsilon for 1/rho singularity
end type cylinv_interp
class(tracer), pointer :: active_tracer => NULL() !< Current tracer for thread (OpenMP)
!$omp threadprivate(active_tracer)
!---Bogacki-Shampine 3(2) Runge-Kutta method (FSAL), shared with the 3D tracer in @ref tracing
REAL(r8), PARAMETER :: bs32_c2 = 0.5d0 !< Time of stage 2, also its coefficient \f$ a_{21} \f$
REAL(r8), PARAMETER :: bs32_c3 = 0.75d0 !< Time of stage 3, also its coefficient \f$ a_{32} \f$ (\f$ a_{31}=0 \f$)
REAL(r8), PARAMETER :: bs32_b(3) = (/2.d0/9.d0, 1.d0/3.d0, 4.d0/9.d0/) !< Weights of stages 1-3 for the 3rd order solution
REAL(r8), PARAMETER :: bs32_e(4) = (/-5.d0/72.d0, 1.d0/12.d0, 1.d0/9.d0, -1.d0/8.d0/) !< Weights of stages 1-4 for
!! the error estimate (difference between the 3rd and 2nd order solutions)
! integer(4), parameter, private :: nlocpts = 2e4
contains
!------------------------------------------------------------------------------
!> Allocate tracer for current thread
!!
!! Available types:
!! - `1`: Adams method using LSODE
!! - `2`: Forward Euler
!! - `3`: Bogacki-Shampine 3(2) Runge-Kutta method with steps limited at cell boundaries
!------------------------------------------------------------------------------
subroutine set_tracer(type)
integer(i4), intent(in) :: type !< Desired type (see above)
!$omp parallel
if(associated(active_tracer))then
  call active_tracer%delete
  deallocate(active_tracer)
end if
select case(type)
  case(1)
    allocate(tracer_lsode::active_tracer)
    active_tracer%status=0
  case(2)
    allocate(tracer_euler::active_tracer)
    active_tracer%status=0
  case(3)
    allocate(tracer_rk::active_tracer)
    active_tracer%status=0
  case default
    call oft_abort('Invalid tracer type.','set_tracer',__FILE__)
end select
!$omp end parallel
end subroutine set_tracer
!------------------------------------------------------------------------------
!> Trace field line for one flux surface transit in inverse coordinates
!------------------------------------------------------------------------------
subroutine tracinginv_fs(mesh,pt,ptout,vout)
class(oft_bmesh), target, intent(in) :: mesh !< Mesh for tracing
real(8), intent(in) :: pt(2) !< Starting point [2]
real(8), optional, intent(inout) :: ptout(:,:) !< Points on surface [3,:]
real(8), optional, intent(inout) :: vout(:,:) !< Leading ODE RHS components at the last evaluation of each step [:,maxsteps]
real(8) :: z,tp,yp(2)
integer(4) :: ncross,nstall
!---
IF(present(ptout))THEN
  ptout(2:3,1)=pt
  ptout(1,1)=0.d0
END IF
!---
ncross=0
nstall=0
active_tracer%mesh=>mesh
call active_tracer%setup(pt)
z=pt(2)
active_tracer%status=0
do while(active_tracer%nsteps<active_tracer%maxsteps)
    yp=active_tracer%y
    tp=active_tracer%t
    call active_tracer%step
    if(active_tracer%status<0)exit
    if(active_tracer%cell==0)then
      active_tracer%status=-2
      exit
    end if
    IF(present(ptout))THEN
      ptout(2:3,active_tracer%nsteps+1)=active_tracer%y
      ptout(1,active_tracer%nsteps+1)=active_tracer%t
    END IF
    IF(present(vout))vout(:,active_tracer%nsteps)=active_tracer%dv(1:SIZE(vout,1))
    if(active_tracer%t>=2.d0*pi)then
        active_tracer%status=1
        exit
    end if
    !---Stop if the trace stalls; single short steps are allowed, as steps limited at cell
    !---boundaries can be very short where the trace passes close to a vertex
    if(active_tracer%t-tp<active_tracer%tol*1.d-4)then
      nstall=nstall+1
      if(nstall>=10)then
        active_tracer%status=-5
        exit
      end if
    else
      nstall=0
    end if
end do
IF(active_tracer%nsteps>=active_tracer%maxsteps)active_tracer%status=-1
end subroutine tracinginv_fs
!------------------------------------------------------------------------------
!> Trace field line in physical coordinates until it leaves a mesh region
!!
!! Starting from `pt`, which must lie in a cell of region `reg`, the ODE defined by the
!! active tracer's interpolator is advanced in physical coordinates (`inv=.FALSE.`), where
!! the first two components of the right-hand side give the rate of change of the
!! position. The trace ends successfully when it leaves region `reg`, either into a cell of
!! another region or across the boundary of the mesh. The exit point is found by bisection
!! on a straight line between the last point in the region and the first point outside it,
!! and is stored as the last point of the trace. Other ODE components at the exit point are
!! linearly interpolated. If a step fails (eg. the solver steps over the boundary of the mesh)
!! or the trace stalls, the trace ends at the boundary if a short straight-line extension of
!! the last point leaves the region; otherwise the solver is restarted from the last point,
!! which approaches the boundary with a small initial step.
!!
!! Status on exit (`active_tracer%status`):
!! - `1`: Trace left region `reg` (success)
!! - `-1`: Maximum number of steps (`active_tracer%maxsteps`) reached
!! - `-2`: Trace left the mesh, or stalled, away from the boundary of region `reg` (or the solution
!! is no longer finite)
!! - `-3`: Starting point is not in region `reg`
!------------------------------------------------------------------------------
SUBROUTINE tracing_fs(mesh,pt,reg,direction,ptout,npts)
CLASS(oft_bmesh), TARGET, INTENT(in) :: mesh !< Mesh for tracing
REAL(r8), INTENT(in) :: pt(2) !< Starting point [2]
INTEGER(i4), INTENT(in) :: reg !< Region to trace in
INTEGER(i4), INTENT(in) :: direction !< Direction of tracing (`1`: along the field, `-1`: against the field)
REAL(r8), OPTIONAL, INTENT(inout) :: ptout(:,:) !< Path parameter and ODE solution at each point [1+neq,maxsteps+2]
!! (only the leading `SIZE(ptout,1)-1` components of the solution are stored)
INTEGER(i4), OPTIONAL, INTENT(out) :: npts !< Number of points stored in `ptout`
INTEGER(i4) :: i,np,nv,nstall,nrestart,nsteps,cell,celltmp
INTEGER(i4), PARAMETER :: maxrestart=50 !< Maximum number of solver restarts after failed steps
REAL(r8) :: tp,frac,hcell,dist,ynew(2),yprobe(2)
REAL(r8), ALLOCATABLE, DIMENSION(:) :: vp,dvp
LOGICAL :: step_ok,inside
!---
np=0
nv=0
IF(PRESENT(ptout))THEN
  nv=MIN(active_tracer%neq,SIZE(ptout,1)-1)
  IF(SIZE(ptout,2)<active_tracer%maxsteps+2)CALL oft_abort('Output array too small for "maxsteps"', &
    'tracing_fs',__FILE__)
END IF
!---Check starting point
cell=0
IF(.NOT.tracing_in_region(mesh,cell,pt,reg))THEN
  active_tracer%status=-3
  IF(PRESENT(npts))npts=0
  RETURN
END IF
!---Setup tracer
active_tracer%inv=.FALSE.
active_tracer%dir=REAL(SIGN(1_i4,direction),r8)
active_tracer%mesh=>mesh
CALL active_tracer%setup(pt,cell)
active_tracer%tmax=1.d30 ! No limit on the path parameter
active_tracer%status=0
ALLOCATE(vp(active_tracer%neq),dvp(active_tracer%neq))
IF(PRESENT(ptout))CALL store_point(active_tracer%t,active_tracer%v)
!---Trace until the field line leaves the region
nstall=0
nrestart=0
DO WHILE(active_tracer%nsteps<active_tracer%maxsteps)
  vp=active_tracer%v
  dvp=active_tracer%dv
  tp=active_tracer%t
  CALL active_tracer%step
  !---Stop if the solution is no longer finite (eg. a vanishing field)
  IF((.NOT.(ABS(active_tracer%t)<HUGE(1.d0))).OR.(.NOT.ALL(ABS(active_tracer%v)<HUGE(1.d0))))THEN
    active_tracer%status=-2
    EXIT
  END IF
  step_ok=(active_tracer%status>=0).AND.(active_tracer%cell/=0)
  IF(step_ok)THEN
    !---Check if the trace has left the region
    ynew=active_tracer%v(1:2)
    celltmp=active_tracer%cell
    IF(ALL(active_tracer%y==ynew))THEN ! Cell is known if the field was last evaluated at the new point
      inside=tracing_in_region(mesh,celltmp,ynew,reg,active_tracer%f)
    ELSE
      inside=tracing_in_region(mesh,celltmp,ynew,reg)
    END IF
    IF(.NOT.inside)THEN
      frac=tracing_region_bisect(mesh,vp(1:2),ynew,reg)
      active_tracer%t=tp+frac*(active_tracer%t-tp)
      active_tracer%v=vp+frac*(active_tracer%v-vp)
      IF(PRESENT(ptout))CALL store_point(active_tracer%t,active_tracer%v)
      active_tracer%status=1
      EXIT
    END IF
    IF(PRESENT(ptout))CALL store_point(active_tracer%t,active_tracer%v)
    !---Single short steps are allowed, as steps limited at cell boundaries can be very short
    !---where the trace passes close to a vertex (or in space, where the field vanishes)
    IF((active_tracer%t-tp<active_tracer%tol*1.d-4).OR.(ALL(ynew==vp(1:2))))THEN
      nstall=nstall+1
    ELSE
      nstall=0
    END IF
    IF(nstall<10)CYCLE
    !---Trace stalled, handle as a failed step from the current point
    vp=active_tracer%v
    dvp=active_tracer%dv
    tp=active_tracer%t
  END IF
  !---Step failed (eg. left the mesh) or stalled: check if the last point lies on the boundary
  !---of the region, with the trace heading out of it
  IF(SUM(dvp(1:2)**2)>0.d0)THEN
    celltmp=0
    CALL bmesh_findcell(mesh,celltmp,vp(1:2))
    hcell=0.d0
    IF(celltmp>0)THEN
      DO i=2,3
        hcell=MAX(hcell,SQRT(SUM((mesh%r(1:2,mesh%lc(i,celltmp))-mesh%r(1:2,mesh%lc(1,celltmp)))**2)))
      END DO
    END IF
    dist=1.d-2*hcell
    yprobe=vp(1:2)+dist*dvp(1:2)/SQRT(SUM(dvp(1:2)**2))
    celltmp=0
    IF((hcell>0.d0).AND.(.NOT.tracing_in_region(mesh,celltmp,yprobe,reg)))THEN
      frac=tracing_region_bisect(mesh,vp(1:2),yprobe,reg)
      active_tracer%t=tp+frac*dist/SQRT(SUM(dvp(1:2)**2))
      active_tracer%v=vp+(active_tracer%t-tp)*dvp
      IF(PRESENT(ptout))CALL store_point(active_tracer%t,active_tracer%v)
      active_tracer%status=1
      EXIT
    END IF
  END IF
  !---Not at the boundary: restart the ODE solver from the last point, which takes a small
  !---initial step (approaches the boundary of the mesh if the solver steps over it)
  IF(nrestart<maxrestart)THEN
    nrestart=nrestart+1
    nsteps=active_tracer%nsteps
    celltmp=0
    IF(.NOT.tracing_in_region(mesh,celltmp,vp(1:2),reg))celltmp=0
    CALL active_tracer%setup(vp(1:2),celltmp)
    active_tracer%tmax=1.d30
    active_tracer%t=tp
    active_tracer%v=vp
    active_tracer%dv=dvp
    active_tracer%nsteps=nsteps
    active_tracer%status=0
    nstall=0
    CYCLE
  END IF
  active_tracer%status=-2
  EXIT
END DO
IF((active_tracer%status==0).AND.(active_tracer%nsteps>=active_tracer%maxsteps))active_tracer%status=-1
active_tracer%dir=1.d0
DEALLOCATE(vp,dvp)
IF(PRESENT(npts))npts=np
CONTAINS
!> Append a point to the output array
SUBROUTINE store_point(t,v)
REAL(r8), INTENT(in) :: t !< Path parameter
REAL(r8), INTENT(in) :: v(:) !< ODE solution
np=np+1
ptout(1,np)=t
ptout(2:nv+1,np)=v(1:nv)
END SUBROUTINE store_point
END SUBROUTINE tracing_fs
!------------------------------------------------------------------------------
!> Test if a point lies in a cell of a given mesh region
!------------------------------------------------------------------------------
FUNCTION tracing_in_region(mesh,cell,pt,reg,fcell) RESULT(inside)
CLASS(oft_bmesh), INTENT(in) :: mesh !< Mesh to search
INTEGER(i4), INTENT(inout) :: cell !< Guess for cell (input); Cell containing point, `0` if not found (output)
REAL(r8), INTENT(in) :: pt(2) !< Location to test [2]
INTEGER(i4), INTENT(in) :: reg !< Mesh region
REAL(r8), OPTIONAL, INTENT(in) :: fcell(3) !< Logical coordinates of `pt` in `cell`, if already known
!! (the cell is only searched for if `pt` is not inside `cell`)
LOGICAL :: inside !< Is point in region `reg`?
REAL(r8) :: f(3)
REAL(r8), PARAMETER :: tol=1.d-8
inside=.FALSE.
IF(PRESENT(fcell).AND.(cell>0))THEN
  IF((MAXVAL(fcell)<=1.d0+tol).AND.(MINVAL(fcell)>=-tol))THEN
    inside=(mesh%reg(cell)==reg)
    RETURN
  END IF
END IF
CALL bmesh_findcell(mesh,cell,pt,f)
IF(cell==0)RETURN
IF((MAXVAL(f)>1.d0+tol).OR.(MINVAL(f)<-tol))THEN ! Outside the mesh
  cell=0
  RETURN
END IF
inside=(mesh%reg(cell)==reg)
END FUNCTION tracing_in_region
!------------------------------------------------------------------------------
!> Locate where a straight line from a point inside a mesh region to a point outside it
!! leaves the region, by bisection
!------------------------------------------------------------------------------
FUNCTION tracing_region_bisect(mesh,pa,pb,reg) RESULT(frac)
CLASS(oft_bmesh), INTENT(in) :: mesh !< Mesh to search
REAL(r8), INTENT(in) :: pa(2) !< Point inside region `reg` [2]
REAL(r8), INTENT(in) :: pb(2) !< Point outside region `reg` [2]
INTEGER(i4), INTENT(in) :: reg !< Mesh region
REAL(r8) :: frac !< Fraction of the distance from `pa` to `pb` where the line leaves the region
INTEGER(i4) :: i,cell
REAL(r8) :: fa,fb
fa=0.d0
fb=1.d0
cell=0
DO i=1,60
  frac=(fa+fb)/2.d0
  IF(tracing_in_region(mesh,cell,pa+frac*(pb-pa),reg))THEN
    fa=frac
  ELSE
    fb=frac
  END IF
  IF(fb-fa<1.d-12)EXIT
END DO
frac=(fa+fb)/2.d0
END FUNCTION tracing_region_bisect
!------------------------------------------------------------------------------
!> Trace field line and save path to file
!------------------------------------------------------------------------------
subroutine tracing_line(pt,filename)
real(r8), intent(in) :: pt(2) !< Starting point
character(LEN=*), intent(in) :: filename !< Output filename
integer(i4) :: io_unit
open(NEWUNIT=io_unit,FILE=TRIM(filename))
call active_tracer%setup(pt)
do while(active_tracer%nsteps<active_tracer%maxsteps)
    call active_tracer%step
    if(active_tracer%cell==0)exit
    write(io_unit,*)active_tracer%y
end do
close(io_unit)
end subroutine tracing_line
!------------------------------------------------------------------------------
!> Evaluate B-field for tracing using LSODE (called by LSODE)
!------------------------------------------------------------------------------
subroutine tracing_eval_B(neq,t,y,ydot)
integer, intent(in) :: neq !< Number of total ODE eqns (from LSODE)
real(r8), intent(in) :: t !< Current time (from LSODE)
real(r8), intent(in) :: y(neq) !< State vector at current time (from LSODE)
real(r8), intent(out) :: ydot(neq) !< dy/dt vector
real(r8) :: goptmp(3,3),pttmp(3),v,fmin,fmax,tol=1.d-4
active_tracer%y=y(1:2)
active_tracer%v=y
ydot=active_tracer%dv
if(active_tracer%cell==0)return
pttmp=[active_tracer%y(1),active_tracer%y(2),0.d0]
call bmesh_findcell(active_tracer%mesh,active_tracer%cell,pttmp,active_tracer%f)
if(active_tracer%cell==0)return
fmin=minval(active_tracer%f)
fmax=maxval(active_tracer%f)
call active_tracer%mesh%jacobian(active_tracer%cell,active_tracer%f,goptmp,v)
active_tracer%gop=goptmp
call active_tracer%B%interp(active_tracer%cell,active_tracer%f,goptmp,ydot)
IF(active_tracer%dir<0.d0)ydot=-ydot
active_tracer%dy=ydot(1:2)
active_tracer%dv=ydot
if(.NOT.(( fmax<=1.d0+tol ).AND.( fmin>=-tol )))active_tracer%cell=0
end subroutine tracing_eval_B
!------------------------------------------------------------------------------
!> Evaluate B-field for tracing in inverse coordinates using LSODE (called by LSODE)
!------------------------------------------------------------------------------
subroutine tracing_eval_Binv(neq,t,y,ydot)
integer, intent(in) :: neq !< Number of total ODE eqns (from LSODE)
real(r8), intent(in) :: t !< Current time (from LSODE)
real(r8), intent(in) :: y(neq) !< State vector at current time (from LSODE)
real(r8), intent(out) :: ydot(neq) !< dy/dt vector
real(r8) :: goptmp(3,3),v,fmin,fmax,tol=1.d-4
real(r8) :: rho,s,c,pttmp(3)
!---
rho=y(1)
s=sin(t)
c=cos(t)
!---
active_tracer%y(1)=active_tracer%raxis+rho*c
active_tracer%y(2)=active_tracer%zaxis+rho*s
active_tracer%v=y
ydot=active_tracer%dv
if(active_tracer%cell==0)return
pttmp=[active_tracer%y(1),active_tracer%y(2),0.d0]
call bmesh_findcell(active_tracer%mesh,active_tracer%cell,pttmp,active_tracer%f)
if(active_tracer%cell==0)return
fmin=minval(active_tracer%f)
fmax=maxval(active_tracer%f)
!---
call active_tracer%mesh%jacobian(active_tracer%cell,active_tracer%f,goptmp,v)
active_tracer%gop=goptmp
!---
SELECT TYPE(this=>active_tracer%B)
CLASS IS(cylinv_interp)
  this%rho=rho
  this%t=t
  call this%interp(active_tracer%cell,active_tracer%f,goptmp,ydot)
CLASS DEFAULT
  CALL oft_abort('Tracer interpolator must be of type "cylinv_interp"', &
    "tracing_eval_Binv",__FILE__)
END SELECT
! active_tracer%dy=ydot(1:2) ! \todo Update to give B in physical coordinates
active_tracer%dv=ydot
if(.NOT.(( fmax<=1.d0+tol ).AND.( fmin>=-tol )))active_tracer%cell=0
end subroutine tracing_eval_Binv
!------------------------------------------------------------------------------
!> Initialize tracer using LSODE
!------------------------------------------------------------------------------
subroutine trace_setup_lsode(self,y,cell)
class(tracer_lsode), intent(inout) :: self !< LSODE tracer object
real(8), intent(in) :: y(2) !< Initial position
integer(4), optional, intent(in) :: cell !< Guess for starting cell
real(8) :: pttmp(3)
if(self%neq<=0)call oft_abort('Invalid number of equations.','trace_setup_lsode',__FILE__)
!---
self%istate=1
self%itask=2
!---
self%lrw=20+16*self%neq
self%liw=20
IF(.NOT.self%initialized)THEN
  allocate(self%rwork(self%lrw))
  allocate(self%iwork(self%liw))
  allocate(self%v(self%neq))
  allocate(self%dv(self%neq))
END IF
self%rwork=0.d0
self%iwork=0
self%v=0.d0
self%dv=0.d0
!---
self%t=0.d0
self%tmax=2.d0*pi
self%nsteps=0
!---Find starting point
self%cell=0
if(present(cell))self%cell=cell
IF(self%inv)THEN
  self%v(1)=y(1)-self%raxis
  self%v(2)=0.d0
  self%rwork(1)=2.d0*pi
  self%itask=5
ELSE
  self%v(1:2)=y
END IF
!---
self%y=y
self%dy=0.d0
pttmp=[self%y(1),self%y(2),0.d0]
call bmesh_findcell(self%mesh,self%cell,pttmp,self%f)
self%initialized=.TRUE.
self%status=0
end subroutine trace_setup_lsode
!------------------------------------------------------------------------------
!> Advance the tracer one step using LSODE
!------------------------------------------------------------------------------
subroutine trace_advance_lsode(self)
class(tracer_lsode), intent(inout) :: self !< LSODE tracer object
IF(self%inv)THEN
  call dlsode(tracing_eval_Binv,self%neq,self%v,self%t,self%tmax,1,self%tol, &
    self%tol,self%itask,self%istate,0,self%rwork,self%lrw,self%iwork,self%liw, &
    tracing_eval_Binv,10)
ELSE
  call dlsode(tracing_eval_B,self%neq,self%v,self%t,self%tmax,1,self%tol, &
    self%tol,self%itask,self%istate,0,self%rwork,self%lrw,self%iwork,self%liw, &
    tracing_eval_B,10)
END IF
self%nsteps=self%nsteps+1
IF(self%istate<0)self%status=-4
end subroutine trace_advance_lsode
!------------------------------------------------------------------------------
!> Destroy LSODE tracer and deallocate internal storage
!------------------------------------------------------------------------------
subroutine trace_delete_lsode(self)
class(tracer_lsode), intent(inout) :: self !< LSODE tracer object
self%nsteps=0
self%initialized=.FALSE.
IF(ASSOCIATED(self%rwork))deallocate(self%rwork)
IF(ASSOCIATED(self%iwork))deallocate(self%iwork)
IF(ASSOCIATED(self%v))deallocate(self%v)
IF(ASSOCIATED(self%dv))deallocate(self%dv)
end subroutine trace_delete_lsode
!------------------------------------------------------------------------------
!> Initialize simple forward Euler tracer
!------------------------------------------------------------------------------
subroutine trace_setup_euler(self,y,cell)
class(tracer_euler), intent(inout) :: self !< Tracer object
real(8), intent(in) :: y(2) !< Initial position
integer(4), optional, intent(in) :: cell !< Guess for starting cell
real(8) :: pttmp(3)
if(self%neq<=0)call oft_abort('Invalid number of equations.','trace_setup_euler',__FILE__)
!---
IF(.NOT.self%initialized)THEN
  allocate(self%v(self%neq))
  allocate(self%dv(self%neq))
  allocate(self%dv_last(self%neq))
END IF
self%v=0.d0
self%dv=0.d0
self%dv_last=0.d0
!---
self%t=0.d0
self%tmax=2.d0*pi
self%dt=self%tmax/1.d4
self%nsteps=0
!---Find starting point
self%cell=0
if(present(cell))self%cell=cell
IF(self%inv)THEN
  self%v(1)=y(1)-self%raxis
  self%v(2)=0.d0
ELSE
  self%v(1:2)=y
END IF
!---
self%y=y
self%dy=0.d0
pttmp=[self%y(1),self%y(2),0.d0]
call bmesh_findcell(self%mesh,self%cell,pttmp,self%f)
self%initialized=.TRUE.
self%status=0
end subroutine trace_setup_euler
!------------------------------------------------------------------------------
!> Advance the tracer one step using a forward Euler method with adaptive timestep control
!------------------------------------------------------------------------------
subroutine trace_advance_euler(self)
class(tracer_euler), intent(inout) :: self !< Tracer object
self%dv_last=self%dv
IF(self%inv)THEN
  CALL tracing_eval_Binv(self%neq,self%t,self%v,self%dv)
ELSE
  CALL tracing_eval_B(self%neq,self%t,self%v,self%dv)
END IF
IF(self%t>0.d0)THEN ! Approximate error over last step and update timestep
  self%dv_last=self%dt*(self%dv - self%dv_last)/2.d0 ! LTE = h^2 * y'' / 2 = h^2 * (yd_1 - yd_0)/(2*h)
  self%dt=MIN(self%tol/SQRT(SUM(self%dv_last**2)),2.d0*self%dt)
  IF(self%t+self%dt>self%tmax)self%dt=self%tmax-self%t ! Don't overshoot target time
END IF
self%v=self%v+self%dt*self%dv
self%t=self%t+self%dt
self%nsteps=self%nsteps+1
end subroutine trace_advance_euler
!------------------------------------------------------------------------------
!> Destroy Euler tracer and deallocate internal storage
!------------------------------------------------------------------------------
subroutine trace_delete_euler(self)
class(tracer_euler), intent(inout) :: self !< Tracer object
self%nsteps=0
self%initialized=.FALSE.
IF(ASSOCIATED(self%v))deallocate(self%v)
IF(ASSOCIATED(self%dv))deallocate(self%dv)
IF(ASSOCIATED(self%dv_last))deallocate(self%dv_last)
end subroutine trace_delete_euler
!------------------------------------------------------------------------------
!> Step size factor for an embedded 3(2) Runge-Kutta method
!!
!! Standard controller \f$ 0.9 \, err^{-1/3} \f$, limited to [0.2,`facmax`]. Used both to
!! grow accepted steps and to shrink rejected ones (`facmax=1`).
!------------------------------------------------------------------------------
PURE FUNCTION rk_step_factor(err,facmax) RESULT(fac)
REAL(r8), INTENT(in) :: err !< Scaled error estimate of the step
REAL(r8), INTENT(in) :: facmax !< Maximum factor
REAL(r8) :: fac !< Factor for the next step size
IF(err<1.d-10)THEN
  fac=facmax
ELSE
  fac=MIN(facmax,MAX(0.2d0,0.9d0*err**(-1.d0/3.d0)))
END IF
END FUNCTION rk_step_factor
!------------------------------------------------------------------------------
!> Size of the explicit Euler step used to probe the solution for the initial step size
!!
!! First part of the initial step size selection in Hairer, Norsett and Wanner (Solving
!! ODEs I, Sec. II.4), see \ref tracing_2d::rk_initial_step "rk_initial_step".
!------------------------------------------------------------------------------
PURE FUNCTION rk_probe_step(d0,d1) RESULT(h0)
REAL(r8), INTENT(in) :: d0 !< Scaled RMS norm of the solution
REAL(r8), INTENT(in) :: d1 !< Scaled RMS norm of the right-hand side
REAL(r8) :: h0 !< Probe step size
IF((d0<1.d-5).OR.(d1<1.d-5))THEN
  h0=1.d-6
ELSE
  h0=1.d-2*d0/d1
END IF
END FUNCTION rk_probe_step
!------------------------------------------------------------------------------
!> Initial step size of a 3rd order method from an explicit Euler probe step
!!
!! Second part of the initial step size selection in Hairer, Norsett and Wanner (Solving
!! ODEs I, Sec. II.4), using the estimated second derivative of the solution.
!------------------------------------------------------------------------------
PURE FUNCTION rk_initial_step(h0,d1,d2) RESULT(h)
REAL(r8), INTENT(in) :: h0 !< Probe step size (from \ref tracing_2d::rk_probe_step "rk_probe_step")
REAL(r8), INTENT(in) :: d1 !< Scaled RMS norm of the right-hand side
REAL(r8), INTENT(in) :: d2 !< Scaled RMS norm of the change in the right-hand side over the probe step, divided by `h0`
REAL(r8) :: h !< Initial step size
IF(MAX(d1,d2)<=1.d-15)THEN
  h=MAX(1.d-6,h0*1.d-3)
ELSE
  h=(1.d-2/MAX(d1,d2))**(1.d0/4.d0)
END IF
h=MIN(1.d2*h0,h)
END FUNCTION rk_initial_step
!------------------------------------------------------------------------------
!> Evaluate the tracing ODE right-hand side for the RK tracer
!!
!! Also updates the tracer's current cell, logical position and field.
!!
!! @note The evaluation routines work on the thread's `active_tracer`, so `self` must be
!! that tracer.
!------------------------------------------------------------------------------
SUBROUTINE trace_rk_eval(self,t,y,ydot)
CLASS(tracer_rk), TARGET, INTENT(inout) :: self !< RK tracer object
REAL(r8), INTENT(in) :: t !< Time (or poloidal angle for inverse coordinates)
REAL(r8), INTENT(in) :: y(:) !< State vector [neq]
REAL(r8), INTENT(out) :: ydot(:) !< ODE right-hand side [neq]
REAL(r8) :: ytmp(self%neq)
IF(.NOT.ASSOCIATED(active_tracer,self))CALL oft_abort('Tracer is not the active tracer for this thread', &
  'trace_rk_eval',__FILE__)
ytmp=y ! Copy as the evaluation routines overwrite `self%v`
IF(self%inv)THEN
  CALL tracing_eval_Binv(self%neq,t,ytmp,ydot)
ELSE
  CALL tracing_eval_B(self%neq,t,ytmp,ydot)
END IF
END SUBROUTINE trace_rk_eval
!------------------------------------------------------------------------------
!> Initialize tracer using the Bogacki-Shampine 3(2) Runge-Kutta method
!------------------------------------------------------------------------------
SUBROUTINE trace_setup_rk(self,y,cell)
CLASS(tracer_rk), INTENT(inout) :: self !< RK tracer object
REAL(8), INTENT(in) :: y(2) !< Initial position
INTEGER(4), OPTIONAL, INTENT(in) :: cell !< Guess for starting cell
INTEGER(i4) :: cell0
REAL(r8) :: pttmp(3),d0,d1,d2,h0,f0(3),gop0(3,3),y0(2),dy0(2)
REAL(r8), ALLOCATABLE, DIMENSION(:) :: v0,dv0,sc
IF(self%neq<=0)CALL oft_abort('Invalid number of equations.','trace_setup_rk',__FILE__)
!---
IF(.NOT.self%initialized)THEN
  ALLOCATE(self%v(self%neq),self%dv(self%neq),self%k(self%neq,4))
END IF
self%v=0.d0
self%dv=0.d0
self%k=0.d0
!---
self%t=0.d0
self%tmax=2.d0*pi
self%nsteps=0
!---Find starting point
self%cell=0
IF(PRESENT(cell))self%cell=cell
IF(self%inv)THEN
  self%v(1)=y(1)-self%raxis
  self%v(2)=0.d0
ELSE
  self%v(1:2)=y
END IF
!---
self%y=y
self%dy=0.d0
pttmp=[self%y(1),self%y(2),0.d0]
CALL bmesh_findcell(self%mesh,self%cell,pttmp,self%f)
self%initialized=.TRUE.
self%status=0
!---Evaluate the first stage at the starting point
ALLOCATE(v0(self%neq),dv0(self%neq),sc(self%neq))
v0=self%v
CALL trace_rk_eval(self,self%t,v0,dv0)
cell0=self%cell; f0=self%f; gop0=self%gop; y0=self%y; dy0=self%dy
!---Initial step size (Hairer, Norsett & Wanner, Solving ODEs I, Sec. II.4)
sc=self%tol*(1.d0+ABS(v0))
d0=SQRT(SUM((v0/sc)**2)/self%neq)
d1=SQRT(SUM((dv0/sc)**2)/self%neq)
h0=MIN(rk_probe_step(d0,d1),self%tmax)
CALL trace_rk_eval(self,self%t+h0,v0+h0*dv0,self%k(:,2))
IF(self%cell==0)THEN ! Probe left the mesh, no estimate of the second derivative
  d2=0.d0
ELSE
  d2=SQRT(SUM(((self%k(:,2)-dv0)/sc)**2)/self%neq)/h0
END IF
self%h=MIN(rk_initial_step(h0,d1,d2),self%tmax)
!---Restore the location and field at the starting point (the probe may have left the cell or mesh)
self%cell=cell0; self%f=f0; self%gop=gop0; self%y=y0; self%dy=dy0
self%v=v0; self%dv=dv0
DEALLOCATE(v0,dv0,sc)
END SUBROUTINE trace_setup_rk
!------------------------------------------------------------------------------
!> Advance the tracer by one accepted step of the Bogacki-Shampine 3(2) method
!!
!! The step is limited to end just past the point where a straight-line extrapolation
!! of the current direction leaves the current cell. A step starting on a face it is crossing
!! (within the tolerance of the cell search) starts in the neighboring cell instead. A step that is rejected by the
!! error test, or whose stages leave the mesh, is retried with a smaller step size.
!! If no acceptable step can be found the tracer is marked as having left the mesh
!! (`cell=0`, `status=-4`).
!------------------------------------------------------------------------------
SUBROUTINE trace_advance_rk(self)
CLASS(tracer_rk), INTENT(inout) :: self !< RK tracer object
INTEGER(i4) :: i,cell0,nfail
REAL(r8) :: h,err,fac,facmax,texit,dl,dx(2),f0(3),gop0(3,3),y0(2)
REAL(r8) :: v0(self%neq),dv0(self%neq),ynew(self%neq),ytmp(self%neq),sc(self%neq)
LOGICAL :: last,clipped,outside
REAL(r8), PARAMETER :: clip_rel=1.d-6 !< Overshoot past the estimated cell exit, relative to the distance
REAL(r8) :: clip_min
!---Save state at the start of the step
cell0=self%cell; f0=self%f; gop0=self%gop; y0=self%y
v0=self%v; dv0=self%dv
!---A point on (or just past, within the tolerance of the cell search) a face it is crossing starts
!---the step in the neighboring cell, so that the step is limited by the faces of that cell
IF(cell0>0)THEN
  IF(self%inv)THEN
    dx(1)=dv0(1)*COS(self%t)-v0(1)*SIN(self%t)
    dx(2)=dv0(1)*SIN(self%t)+v0(1)*COS(self%t)
  ELSE
    dx=dv0(1:2)
  END IF
  DO i=1,3
    IF(f0(i)>0.d0)CYCLE
    IF(self%mesh%lcc(i,cell0)==0)CYCLE
    IF(gop0(1,i)*dx(1)+gop0(2,i)*dx(2)>=0.d0)CYCLE
    self%cell=self%mesh%lcc(i,cell0)
    CALL trace_rk_eval(self,self%t,v0,ytmp)
    IF(self%cell==0)THEN ! Not found, continue from the current cell
      self%cell=cell0; self%f=f0; self%gop=gop0; self%y=y0
      self%v=v0; self%dv=dv0
    ELSE
      cell0=self%cell; f0=self%f; gop0=self%gop; y0=self%y
      dv0=ytmp
    END IF
    EXIT
  END DO
END IF
facmax=5.d0
nfail=0
clip_min=MAX(1.d-6,MIN(1.d-3,self%tol)) ! Overshoot past the estimated cell exit, relative to the nominal step
DO
  h=self%h
  last=.FALSE.
  clipped=.FALSE.
  !---End the step just past the exit of the current cell (linear estimate)
  IF(cell0>0)THEN
    IF(self%inv)THEN
      dx(1)=dv0(1)*COS(self%t)-v0(1)*SIN(self%t)
      dx(2)=dv0(1)*SIN(self%t)+v0(1)*COS(self%t)
    ELSE
      dx=dv0(1:2)
    END IF
    texit=HUGE(1.d0)
    DO i=1,3
      ! Faces the point is already on (or just past) and not crossing into a neighbor (see above)
      ! do not limit the step
      IF(f0(i)<=0.d0)CYCLE
      dl=gop0(1,i)*dx(1)+gop0(2,i)*dx(2)
      IF(dl<0.d0)texit=MIN(texit,-f0(i)/dl)
    END DO
    texit=MAX(texit,0.d0)*(1.d0+clip_rel)+clip_min*h
    IF(texit<h)THEN
      h=texit
      clipped=.TRUE.
    END IF
  END IF
  IF(self%inv.AND.(self%t+h>=self%tmax))THEN ! Do not pass one full poloidal transit
    h=self%tmax-self%t
    last=.TRUE.
  END IF
  !---Stages (first same as last)
  self%k(:,1)=dv0
  CALL trace_rk_eval(self,self%t+bs32_c2*h,v0+(bs32_c2*h)*self%k(:,1),self%k(:,2))
  outside=(self%cell==0)
  IF(.NOT.outside)THEN
    CALL trace_rk_eval(self,self%t+bs32_c3*h,v0+(bs32_c3*h)*self%k(:,2),self%k(:,3))
    outside=(self%cell==0)
  END IF
  IF(.NOT.outside)THEN
    ynew=v0+h*(bs32_b(1)*self%k(:,1)+bs32_b(2)*self%k(:,2)+bs32_b(3)*self%k(:,3))
    CALL trace_rk_eval(self,self%t+h,ynew,self%k(:,4))
    outside=(self%cell==0)
  END IF
  !---Error test
  IF(outside)THEN
    err=1.d10
  ELSE
    ytmp=h*(bs32_e(1)*self%k(:,1)+bs32_e(2)*self%k(:,2)+bs32_e(3)*self%k(:,3)+bs32_e(4)*self%k(:,4))
    sc=self%tol*(1.d0+MAX(ABS(v0),ABS(ynew)))
    err=SQRT(SUM((ytmp/sc)**2)/self%neq)
  END IF
  IF(err<=1.d0)THEN
    self%v=ynew
    self%dv=self%k(:,4)
    IF(last)THEN
      self%t=self%tmax
    ELSE
      self%t=self%t+h
    END IF
    fac=rk_step_factor(err,facmax)
    IF(clipped.OR.last)THEN ! Truncated steps should not reduce the nominal step size
      self%h=MAX(self%h,h*fac)
    ELSE
      self%h=h*fac
    END IF
    EXIT
  END IF
  !---Reject step and restore state at the start of the step
  nfail=nfail+1
  self%h=h*rk_step_factor(err,1.d0)
  facmax=1.d0
  self%cell=cell0; self%f=f0; self%gop=gop0; self%y=y0
  self%v=v0; self%dv=dv0
  IF((self%t+self%h==self%t).OR.(nfail>50))THEN
    self%cell=0
    self%status=-4
    RETURN
  END IF
END DO
self%nsteps=self%nsteps+1
END SUBROUTINE trace_advance_rk
!------------------------------------------------------------------------------
!> Destroy RK tracer and deallocate internal storage
!------------------------------------------------------------------------------
SUBROUTINE trace_delete_rk(self)
CLASS(tracer_rk), INTENT(inout) :: self !< RK tracer object
self%nsteps=0
self%initialized=.FALSE.
IF(ASSOCIATED(self%v))DEALLOCATE(self%v)
IF(ASSOCIATED(self%dv))DEALLOCATE(self%dv)
IF(ASSOCIATED(self%k))DEALLOCATE(self%k)
END SUBROUTINE trace_delete_rk
end module tracing_2d
