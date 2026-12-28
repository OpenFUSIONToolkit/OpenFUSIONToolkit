!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file xmhd_schur.F90
!
!> Shared physics-based Block-Schur preconditioner for 3-D xMHD
!!
!! Implements @ref xmhd_schur::oft_xmhd_schur_pre "oft_xmhd_schur_pre" and its
!! XML parsing, sub-block solver setup, block transfer, update, cleanup, and
!! cell-overlap attachment utilities independently of any module-global state so
!! both \ref xmhd (mixed \f$ H(\text{curl}) + \nabla H^1 \f$) and \ref xmhd_lag
!! (nodal Lagrange) share the same implementation.
!!
!! @authors Chris Hansen
!! @date April 2026
!! @ingroup doxy_oft_physics
!---------------------------------------------------------------------------------
MODULE xmhd_schur
USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
USE oft_base
USE multigrid, ONLY: multigrid_mesh
USE oft_la_base, ONLY: oft_vector, oft_matrix, oft_matrix_ptr, oft_local_mat, &
  OFT_ACCESS_READ, OFT_ACCESS_WRITE
USE oft_native_la, ONLY: oft_native_matrix, oft_native_vector
USE oft_solver_base, ONLY: oft_solver, solver_delete
USE oft_solver_utils, ONLY: create_mlpre, create_solver_xml, create_pre_xml, &
  create_cg_solver, create_gmres_solver, create_bjacobi_pre, create_ilu_pre
#ifdef HAVE_PETSC
USE oft_petsc_solvers, ONLY: oft_petsc_precond, petsc_precond_cast, &
  oft_petsc_asprecond, oft_petsc_direct_solver
#endif
USE fem_composite, ONLY: oft_fem_comp_type, oft_ml_fem_comp_type, oft_ml_fe_comp_vecspace
USE fem_utils, ONLY: comp_fem_partition
USE fem_cell_overlap, ONLY: oft_fem_cell_overlap, fem_cell_overlap_create
IMPLICIT NONE
#include "local.h"
PRIVATE
!------------------------------------------------------------------------------
!> Physics-based Block-Schur preconditioner for 3-D xMHD
!!
!! Separates the magnetic (\f$ B_c, B_g \f$ [+ \f$ j_2 \f$] in \ref xmhd, or
!! \f$ B_x, B_y, B_z \f$ [+ \f$ j_2 \f$] in \ref xmhd_lag), velocity
!! (\f$ V_x, V_y, V_z \f$), and optional scalar (\f$ n, T \f$ [, \f$ T_e, n_2 \f$])
!! blocks, applying independent sub-block solvers or \f$ h+p \f$-MG to the
!! magnetic block \f$ J_{BB} \f$, the parabolized velocity Schur complement
!! \f$ S_V = J_{VV} + c (\theta \Delta t)^2 W(B_0, p_0) \approx J_{VV} - J_{VB} J_{BB}^{-1} J_{BV} - J_{VS} J_{SS}^{-1} J_{SV} \f$,
!! and the scalar block \f$ J_{SS} \f$. While the parabolized wave contribution
!! \f$ W(B_0, p_0) \f$ is symmetric positive semidefinite for non-negative
!! coefficients, the complete velocity operator \f$ S_V \f$ includes \f$ J_{VV} \f$
!! (advection, velocity-gradient, and boundary row terms) and can be nonsymmetric;
!! use GMRES for general flows and reserve CG for cases where both \f$ S_V \f$ and
!! its preconditioner satisfy CG symmetry and positive-definiteness assumptions.
!------------------------------------------------------------------------------
TYPE, PUBLIC, EXTENDS(oft_solver) :: oft_xmhd_schur_pre
  INTEGER(i4) :: schur_type = 1 !< Factorization type: 1=lower, 2=upper, 3=LDU, 4=diag
  LOGICAL :: has_scalars = .FALSE. !< Include scalar block (n,T[,Te,n2])
  INTEGER(i4) :: nb_fields = 2 !< Number of magnetic fields in B block (2..4)
  INTEGER(i4) :: ns_fields = 0 !< Number of scalar fields in S block (0..4)
  INTEGER(i4) :: B_fields(4) = (/1, 2, 0, 0/) !< Full-vector indices of B-block fields
  INTEGER(i4) :: V_fields(3) = (/3, 4, 5/) !< Full-vector indices of V-block fields
  INTEGER(i4) :: S_fields(4) = (/6, 7, 0, 0/) !< Full-vector indices of S-block fields
  TYPE(oft_ml_fem_comp_type), POINTER :: ML_schur_B => NULL() !< Borrowed ML composite FE space for B block
  TYPE(oft_ml_fem_comp_type), POINTER :: ML_schur_V => NULL() !< Borrowed ML composite FE space for V block
  TYPE(oft_ml_fem_comp_type), POINTER :: ML_schur_S => NULL() !< Borrowed ML composite FE space for S block
  CLASS(oft_solver), POINTER :: B_solver => NULL() !< Magnetic block solver/preconditioner
  CLASS(oft_solver), POINTER :: V_solver => NULL() !< Velocity Schur solver/preconditioner
  CLASS(oft_solver), POINTER :: S_solver => NULL() !< Scalar block solver/preconditioner
  CLASS(oft_matrix), POINTER :: J_VB => NULL() !< Off-diagonal V<-B coupling matrix (MFNK lower/LDU)
  CLASS(oft_matrix), POINTER :: J_VS => NULL() !< Off-diagonal V<-S coupling matrix (MFNK lower/LDU)
  CLASS(oft_matrix), POINTER :: J_BV => NULL() !< Off-diagonal B<-V coupling matrix (MFNK upper/LDU)
  CLASS(oft_matrix), POINTER :: J_SV => NULL() !< Off-diagonal S<-V coupling matrix (MFNK upper/LDU)
  CLASS(oft_vector), POINTER :: w_full => NULL() !< Work full composite vector (assembled J path)
  CLASS(oft_vector), POINTER :: tmp_full => NULL() !< Work full matvec result (assembled J path)
  CLASS(oft_vector), POINTER :: r_B => NULL() !< Work magnetic RHS
  CLASS(oft_vector), POINTER :: z_B => NULL() !< Work magnetic solution
  CLASS(oft_vector), POINTER :: dz_B => NULL() !< Work magnetic back-substitution update
  CLASS(oft_vector), POINTER :: r_V => NULL() !< Work velocity RHS
  CLASS(oft_vector), POINTER :: z_V => NULL() !< Work velocity solution
  CLASS(oft_vector), POINTER :: r_S => NULL() !< Work scalar RHS
  CLASS(oft_vector), POINTER :: z_S => NULL() !< Work scalar solution
  CLASS(oft_vector), POINTER :: dz_S => NULL() !< Work scalar back-substitution update
CONTAINS
  !> Apply Block-Schur preconditioner
  PROCEDURE :: apply => schur_pre_apply
  !> Update sub-block solvers
  PROCEDURE :: update => schur_pre_update
  !> Destroy internal storage
  PROCEDURE :: delete => schur_pre_delete
END TYPE oft_xmhd_schur_pre
PUBLIC :: xmhd_parse_schur_xml, xmhd_setup_schur_pre, attach_mat_cell_ovl, xmhd_mat_add_rect
CONTAINS
!------------------------------------------------------------------------------
!> Attach a cell overlap builder (native) and optional coloring to a composite matrix
!------------------------------------------------------------------------------
SUBROUTINE attach_mat_cell_ovl(mat,cell_ovl,ml_mesh,fe_comp,nparts)
CLASS(oft_matrix), POINTER, INTENT(inout) :: mat !< Matrix to configure
TYPE(oft_fem_cell_overlap), TARGET, INTENT(inout) :: cell_ovl !< Cell overlap builder storage
TYPE(multigrid_mesh), INTENT(inout) :: ml_mesh !< Multigrid mesh container
CLASS(oft_fem_comp_type), TARGET, INTENT(inout) :: fe_comp !< Composite FE representation
INTEGER(i4), INTENT(in) :: nparts !< Number of local partitions per process
DEBUG_STACK_PUSH
SELECT TYPE(this=>mat)
  CLASS IS(oft_native_matrix)
    IF(nparts>1)THEN
      ALLOCATE(this%color(this%nr))
      CALL fem_cell_overlap_create(cell_ovl,ml_mesh,fe_comp,nparts,this%color)
    ELSE
      CALL fem_cell_overlap_create(cell_ovl,ml_mesh,fe_comp,nparts)
    END IF
    this%cell_ovl=>cell_ovl
  CLASS IS(oft_matrix)
    IF(nparts>1)THEN
      ALLOCATE(this%color(this%nr))
      CALL comp_fem_partition(fe_comp,this%color,nparts)
    END IF
END SELECT
DEBUG_STACK_POP
END SUBROUTINE attach_mat_cell_ovl
!------------------------------------------------------------------------------
!> Parse `<pre type="block_schur">` XML settings (`sv_scale` and optional `schur_type`)
!!
!! Detects `type="block_schur"` on `pre_node`, reads and validates `<sv_scale>`
!! (finite and non-negative), and optionally reads and validates `<schur_type>`
!! (`lower`, `upper`, `ldu`, or `diag`).
!------------------------------------------------------------------------------
SUBROUTINE xmhd_parse_schur_xml(pre_node,use_schur,sv_scale,schur_type)
TYPE(xml_node), INTENT(in) :: pre_node !< `<pre>` XML node (may be unassociated)
LOGICAL, INTENT(out) :: use_schur !< True if `<pre type="block_schur">` is selected
REAL(r8), INTENT(out) :: sv_scale !< Scaling factor on parabolized velocity Schur term (default 1.0)
INTEGER(i4), OPTIONAL, INTENT(out) :: schur_type !< Factorization type (1=lower, 2=upper, 3=ldu, 4=diag)
CHARACTER(LEN=:), ALLOCATABLE :: pre_type,str_val
TYPE(xml_node) :: sub_node
INTEGER(i4) :: ierr,stype_val
DEBUG_STACK_PUSH
use_schur=.FALSE.
sv_scale=1.d0
stype_val=1
IF(PRESENT(schur_type))schur_type=stype_val
IF(.NOT.pre_node%associated())THEN
  DEBUG_STACK_POP
  RETURN
END IF
CALL xml_read_attribute(pre_node,"type",pre_type,iostat=ierr)
IF(ierr/=0)THEN
  DEBUG_STACK_POP
  RETURN
END IF
IF(TRIM(ADJUSTL(pre_type))=="block_schur")THEN
  use_schur=.TRUE.
  CALL xml_get_element(pre_node,"sv_scale",sub_node,ierr)
  IF(ierr==0)THEN
    CALL xml_read_content(sub_node,sv_scale,iostat=ierr)
    IF(ierr/=0)CALL oft_abort('Error reading "sv_scale" in block_schur XML', &
      'xmhd_parse_schur_xml',__FILE__)
  END IF
  IF((.NOT.IEEE_IS_FINITE(sv_scale)).OR.(sv_scale<0.d0))THEN
    CALL oft_abort('"sv_scale" must be finite and non-negative', &
      'xmhd_parse_schur_xml',__FILE__)
  END IF
  CALL xml_get_element(pre_node,"schur_type",sub_node,ierr)
  IF(ierr==0)THEN
    CALL xml_read_content(sub_node,str_val,iostat=ierr)
    IF(ierr/=0)CALL oft_abort('Error reading "schur_type" in block_schur XML', &
      'xmhd_parse_schur_xml',__FILE__)
    SELECT CASE(TRIM(ADJUSTL(str_val)))
      CASE("lower")
        stype_val=1
      CASE("upper")
        stype_val=2
      CASE("ldu")
        stype_val=3
      CASE("diag")
        stype_val=4
      CASE DEFAULT
        CALL oft_abort('Invalid "schur_type" (use lower, upper, ldu, or diag)', &
          'xmhd_parse_schur_xml',__FILE__)
    END SELECT
    DEALLOCATE(str_val)
  END IF
  IF(PRESENT(schur_type))schur_type=stype_val
END IF
DEALLOCATE(pre_type)
DEBUG_STACK_POP
END SUBROUTINE xmhd_parse_schur_xml
!------------------------------------------------------------------------------
!> Construct physics-based Block-Schur preconditioner from XML specification
!------------------------------------------------------------------------------
SUBROUTINE xmhd_setup_schur_pre(pre,pre_node,levels,nu_smooth, &
  nb_fields,B_fields,V_fields,has_scalars,ns_fields,S_fields, &
  ML_schur_B,ML_schur_V,ml_b_vs,ml_v_vs,ml_JBB,ml_SV,sv_scale, &
  ML_schur_S,ml_s_vs,ml_JSS,default_b_nlocal,A_full,J_VB,J_VS,J_BV,J_SV)
CLASS(oft_solver), POINTER, INTENT(out) :: pre !< Preconditioner object
TYPE(xml_node), INTENT(in) :: pre_node !< `<pre type="block_schur">` XML node
INTEGER(i4), INTENT(in) :: levels(:) !< Multigrid level indices [nlevels]
INTEGER(i4), INTENT(in) :: nu_smooth(:) !< Smoother iterations per level [nlevels]
INTEGER(i4), INTENT(in) :: nb_fields !< Number of magnetic fields in B block (2..4)
INTEGER(i4), INTENT(in) :: B_fields(:) !< Full-vector indices of B-block fields [nb_fields]
INTEGER(i4), INTENT(in) :: V_fields(3) !< Full-vector indices of V-block fields
LOGICAL, INTENT(in) :: has_scalars !< Include scalar block?
INTEGER(i4), INTENT(in) :: ns_fields !< Number of scalar fields in S block (0..4)
INTEGER(i4), INTENT(in) :: S_fields(:) !< Full-vector indices of S-block fields [ns_fields]
TYPE(oft_ml_fem_comp_type), TARGET, INTENT(in) :: ML_schur_B !< ML composite FE container for B block
TYPE(oft_ml_fem_comp_type), TARGET, INTENT(in) :: ML_schur_V !< ML composite FE container for V block
CLASS(oft_ml_fe_comp_vecspace), TARGET, INTENT(inout) :: ml_b_vs !< ML vector space for B block
CLASS(oft_ml_fe_comp_vecspace), TARGET, INTENT(inout) :: ml_v_vs !< ML vector space for V block
TYPE(oft_matrix_ptr), INTENT(in) :: ml_JBB(:) !< Multilevel magnetic block matrices [nlevels]
TYPE(oft_matrix_ptr), INTENT(in) :: ml_SV(:) !< Multilevel velocity Schur matrices [nlevels]
REAL(r8), INTENT(in) :: sv_scale !< Configured parabolized Schur scaling factor (for diagnostics)
TYPE(oft_ml_fem_comp_type), TARGET, OPTIONAL, INTENT(in) :: ML_schur_S !< ML composite FE container for S block (required if `has_scalars`)
CLASS(oft_ml_fe_comp_vecspace), TARGET, OPTIONAL, INTENT(inout) :: ml_s_vs !< ML vector space for S block (required if `has_scalars`)
TYPE(oft_matrix_ptr), OPTIONAL, INTENT(in) :: ml_JSS(:) !< Multilevel scalar block matrices [nlevels] (required if `has_scalars`)
INTEGER(i4), OPTIONAL, INTENT(in) :: default_b_nlocal !< Default `nlocal` for B-block Jacobi ILU (default -1)
CLASS(oft_matrix), POINTER, OPTIONAL, INTENT(in) :: A_full !< Fine monolithic Jacobian for off-diagonal products (optional; null in MFNK)
CLASS(oft_matrix), POINTER, OPTIONAL, INTENT(in) :: J_VB !< Sparse V<-B coupling matrix (optional; MFNK lower/LDU)
CLASS(oft_matrix), POINTER, OPTIONAL, INTENT(in) :: J_VS !< Sparse V<-S coupling matrix (optional; MFNK lower/LDU)
CLASS(oft_matrix), POINTER, OPTIONAL, INTENT(in) :: J_BV !< Sparse B<-V coupling matrix (optional; MFNK upper/LDU)
CLASS(oft_matrix), POINTER, OPTIONAL, INTENT(in) :: J_SV !< Sparse S<-V coupling matrix (optional; MFNK upper/LDU)
TYPE(oft_xmhd_schur_pre), POINTER :: this
TYPE(xml_node) :: sub_group
INTEGER(i4) :: nlevels,ierr,b_nlocal,stype_val
LOGICAL :: dummy_use
REAL(r8) :: dummy_sv
DEBUG_STACK_PUSH
nlevels=SIZE(levels)
b_nlocal=-1
IF(PRESENT(default_b_nlocal))b_nlocal=default_b_nlocal
ALLOCATE(oft_xmhd_schur_pre::pre)
SELECT TYPE(pre)
  TYPE IS(oft_xmhd_schur_pre)
    this=>pre
  CLASS DEFAULT
    CALL oft_abort("Failed to allocate Block-Schur preconditioner","xmhd_setup_schur_pre",__FILE__)
END SELECT
IF((nb_fields<1).OR.(nb_fields>4))CALL oft_abort("Invalid nb_fields for Block-Schur","xmhd_setup_schur_pre",__FILE__)
this%nb_fields=nb_fields
this%B_fields=0
this%B_fields(1:nb_fields)=B_fields(1:nb_fields)
this%V_fields=V_fields
this%has_scalars=has_scalars
this%ns_fields=0
this%S_fields=0
IF(has_scalars)THEN
  IF((ns_fields<1).OR.(ns_fields>4))CALL oft_abort("Invalid ns_fields for Block-Schur","xmhd_setup_schur_pre",__FILE__)
  IF((.NOT.PRESENT(ML_schur_S)).OR.(.NOT.PRESENT(ml_s_vs)).OR.(.NOT.PRESENT(ml_JSS)))THEN
    CALL oft_abort("Scalar block containers required when has_scalars=.TRUE.","xmhd_setup_schur_pre",__FILE__)
  END IF
  this%ns_fields=ns_fields
  this%S_fields(1:ns_fields)=S_fields(1:ns_fields)
  this%ML_schur_S=>ML_schur_S
  ml_s_vs%ML_FE_rep=>ML_schur_S
END IF
this%ML_schur_B=>ML_schur_B
this%ML_schur_V=>ML_schur_V
ml_b_vs%ML_FE_rep=>ML_schur_B
ml_v_vs%ML_FE_rep=>ML_schur_V
NULLIFY(this%A,this%J_VB,this%J_VS,this%J_BV,this%J_SV)
IF(PRESENT(A_full))this%A=>A_full
IF(PRESENT(J_VB))this%J_VB=>J_VB
IF(PRESENT(J_VS))this%J_VS=>J_VS
IF(PRESENT(J_BV))this%J_BV=>J_BV
IF(PRESENT(J_SV))this%J_SV=>J_SV
!---Read and validate schur_type ("lower", "upper", "ldu", "diag")
CALL xmhd_parse_schur_xml(pre_node,dummy_use,dummy_sv,schur_type=stype_val)
this%schur_type=stype_val
!---Setup magnetic (B) sub-block solver
CALL xml_get_element(pre_node,"b_pre",sub_group,ierr)
IF(ierr==0)THEN
  CALL setup_subblock_solver(this%B_solver,sub_group,ml_JBB,levels,nlevels,ml_b_vs,"b_pre")
ELSE
  CALL setup_default_bjacobi_ilu(this%B_solver,4,b_nlocal)
END IF
this%B_solver%A=>ml_JBB(nlevels)%m
this%B_solver%full_residual=.FALSE.
IF(ASSOCIATED(this%B_solver%pre))this%B_solver%pre%A=>ml_JBB(nlevels)%m
!---Setup velocity Schur (S_V) sub-block solver
CALL xml_get_element(pre_node,"v_pre",sub_group,ierr)
IF(ierr==0)THEN
  CALL setup_subblock_solver(this%V_solver,sub_group,ml_SV,levels,nlevels,ml_v_vs,"v_pre")
ELSE IF(nlevels>1)THEN
  CALL create_mlpre(this%V_solver,ml_SV,levels,nlevels=nlevels, &
    ml_vecspace=ml_v_vs,stype=2,nu=nu_smooth)
ELSE
  CALL setup_default_bjacobi_ilu(this%V_solver,4,1)
END IF
this%V_solver%A=>ml_SV(nlevels)%m
this%V_solver%full_residual=.FALSE.
IF(ASSOCIATED(this%V_solver%pre))this%V_solver%pre%A=>ml_SV(nlevels)%m
!---Setup scalar (S) sub-block solver if active
IF(this%has_scalars)THEN
  CALL xml_get_element(pre_node,"s_pre",sub_group,ierr)
  IF(ierr==0)THEN
    CALL setup_subblock_solver(this%S_solver,sub_group,ml_JSS,levels,nlevels,ml_s_vs,"s_pre")
  ELSE
    CALL setup_default_bjacobi_ilu(this%S_solver,2,-1)
  END IF
  this%S_solver%A=>ml_JSS(nlevels)%m
  this%S_solver%full_residual=.FALSE.
  IF(ASSOCIATED(this%S_solver%pre))this%S_solver%pre%A=>ml_JSS(nlevels)%m
END IF
IF(oft_env%head_proc.AND.oft_debug_print(1))THEN
  WRITE(*,'(2X,A,I2,A,ES10.2)')'Block-Schur preconditioner initialized: type=',this%schur_type, &
    ', sv_scale=',sv_scale
#ifdef HAVE_PETSC
  CALL report_subblock_petsc_factor('B',this%B_solver)
  CALL report_subblock_petsc_factor('V',this%V_solver)
  IF(this%has_scalars)CALL report_subblock_petsc_factor('S',this%S_solver)
#endif
END IF
DEBUG_STACK_POP
CONTAINS
!------------------------------------------------------------------------------
!> Build default GMRES + block-Jacobi ILU sub-block solver for Block-Schur
!------------------------------------------------------------------------------
SUBROUTINE setup_default_bjacobi_ilu(sub_sol,its,nlocal)
CLASS(oft_solver), POINTER, INTENT(out) :: sub_sol !< Sub-block solver object
INTEGER(i4), INTENT(in) :: its !< GMRES iteration and restart count
INTEGER(i4), INTENT(in) :: nlocal !< Local block count (-1 for field-split)
CALL create_gmres_solver(sub_sol,nrits=its)
sub_sol%its=its
CALL create_bjacobi_pre(sub_sol%pre,nlocal)
#ifdef HAVE_PETSC
SELECT TYPE(bj=>sub_sol%pre)
  CLASS IS(oft_petsc_asprecond)
    bj%sub_factor%type='ilu'
    bj%sub_factor%package='petsc'
  CLASS DEFAULT
    IF(ASSOCIATED(sub_sol%pre%pre))THEN
      DEALLOCATE(sub_sol%pre%pre)
      CALL create_ilu_pre(sub_sol%pre%pre)
    END IF
END SELECT
#else
IF(ASSOCIATED(sub_sol%pre%pre))THEN
  DEALLOCATE(sub_sol%pre%pre)
  CALL create_ilu_pre(sub_sol%pre%pre)
END IF
#endif
END SUBROUTINE setup_default_bjacobi_ilu
#ifdef HAVE_PETSC
!------------------------------------------------------------------------------
!> Report effective PETSc subdomain factor for a Block-Schur sub-block solver
!------------------------------------------------------------------------------
SUBROUTINE report_subblock_petsc_factor(label,sub_sol)
CHARACTER(LEN=*), INTENT(in) :: label !< Block label ('B', 'V', or 'S')
CLASS(oft_solver), POINTER, INTENT(in) :: sub_sol !< Sub-block solver object
CLASS(oft_solver), POINTER :: bj_cand
CHARACTER(LEN=16) :: ftype,fpack
IF(.NOT.ASSOCIATED(sub_sol))RETURN
bj_cand=>sub_sol
SELECT TYPE(s=>sub_sol)
  CLASS IS(oft_petsc_asprecond)
    bj_cand=>sub_sol
  CLASS DEFAULT
    IF(.NOT.ASSOCIATED(sub_sol%pre))RETURN
    bj_cand=>sub_sol%pre
END SELECT
SELECT TYPE(bj=>bj_cand)
  CLASS IS(oft_petsc_asprecond)
    ftype=TRIM(bj%sub_factor%type)
    fpack=TRIM(bj%sub_factor%package)
    IF(ASSOCIATED(bj%pre))THEN
      SELECT TYPE(sub=>bj%pre)
        CLASS IS(oft_petsc_direct_solver)
          ftype=TRIM(sub%pre_factor%type)
          fpack=TRIM(sub%pre_factor%package)
        CLASS DEFAULT
          ftype='custom'
          fpack='petsc'
      END SELECT
    END IF
    WRITE(*,'(4X,A,A,A,A,A,A)')'Block-Schur ',TRIM(label), &
      ' PETSc subdomain factor: type=',TRIM(ftype),', package=',TRIM(fpack)
END SELECT
END SUBROUTINE report_subblock_petsc_factor
#endif
!------------------------------------------------------------------------------
!> Construct a Block-Schur sub-block solver from XML (`b_pre`, `v_pre`, `s_pre`)
!------------------------------------------------------------------------------
SUBROUTINE setup_subblock_solver(sub_sol,group_node,mats_ml,levs,nlevs,ml_vs,block_name)
CLASS(oft_solver), POINTER, INTENT(out) :: sub_sol !< Sub-block solver object
TYPE(xml_node), INTENT(in) :: group_node !< Sub-block XML container node
TYPE(oft_matrix_ptr), INTENT(in) :: mats_ml(:) !< Multilevel operator matrices
INTEGER(i4), INTENT(in) :: levs(:),nlevs !< Level indices and count
CLASS(oft_ml_fe_comp_vecspace), TARGET, INTENT(in) :: ml_vs !< Multilevel vector space
CHARACTER(LEN=*), INTENT(in) :: block_name !< Sub-block XML element name (`b_pre`, `v_pre`, `s_pre`)
TYPE(xml_node) :: child_node,inner_pre
CLASS(oft_solver), POINTER :: mg_pre
#ifdef HAVE_PETSC
CLASS(oft_petsc_precond), POINTER :: petsc_pre
#endif
CHARACTER(LEN=:), ALLOCATABLE :: stype_str,pre_type_str
INTEGER(i4) :: jerr
LOGICAL :: is_pre,is_mg,is_solver_mg,has_native,force_native
is_pre=.FALSE.
is_mg=.FALSE.
is_solver_mg=.FALSE.
CALL xml_get_element(group_node,"pre",child_node,jerr)
IF(jerr==0)THEN
  is_pre=.TRUE.
  CALL xml_read_attribute(child_node,"type",stype_str,iostat=jerr)
  IF(jerr==0)THEN
    IF(TRIM(ADJUSTL(stype_str))=="mg")is_mg=.TRUE.
    DEALLOCATE(stype_str)
  END IF
ELSE
  CALL xml_get_element(group_node,"solver",child_node,jerr)
  IF(jerr/=0)CALL oft_abort("No <pre> or <solver> element in block-Schur sub-block","xmhd_setup_schur_pre",__FILE__)
  !---Check for Krylov solver wrapping an MG preconditioner (<solver ...><pre type="mg">...</pre></solver>)
  CALL xml_get_element(child_node,"pre",inner_pre,jerr)
  IF(jerr==0)THEN
    CALL xml_read_attribute(inner_pre,"type",pre_type_str,iostat=jerr)
    IF(jerr==0)THEN
      IF(TRIM(ADJUSTL(pre_type_str))=="mg")is_solver_mg=.TRUE.
      DEALLOCATE(pre_type_str)
    END IF
  END IF
END IF
IF(is_mg)THEN
  CALL build_mg_or_fallback(sub_sol,child_node,mats_ml,levs,nlevs,ml_vs)
ELSE IF(is_solver_mg)THEN
  CALL xml_read_attribute(child_node,"type",stype_str,iostat=jerr)
  IF(jerr/=0)CALL oft_abort("Error reading solver type in block-Schur sub-block","xmhd_setup_schur_pre",__FILE__)
  IF((TRIM(ADJUSTL(stype_str))/="gmres").AND.(TRIM(ADJUSTL(stype_str))/="cg"))THEN
    CALL oft_abort("Nested <pre type=""mg""> in block-Schur requires gmres or cg outer solver", &
      "xmhd_setup_schur_pre",__FILE__)
  END IF
  has_native=xml_hasAttribute(child_node,"native")
  IF(has_native)THEN
    CALL xml_read_attribute(child_node,"native",force_native,iostat=jerr)
    IF(jerr/=0)CALL oft_abort("Error reading `native` attribute in block-Schur sub-block","xmhd_setup_schur_pre",__FILE__)
  ELSE
    force_native=.TRUE.
  END IF
  NULLIFY(mg_pre)
  CALL build_mg_or_fallback(mg_pre,inner_pre,mats_ml,levs,nlevs,ml_vs)
#ifdef HAVE_PETSC
  IF(use_petsc.AND.(.NOT.force_native))THEN
    NULLIFY(petsc_pre)
    IF(.NOT.petsc_precond_cast(petsc_pre,mg_pre))THEN
      CALL oft_abort('PETSc Krylov wrapper (native="F") in "'//TRIM(block_name)// &
        '" cannot wrap non-PETSc preconditioner from <pre type="mg">; omit `native` or set native="T"', &
        "xmhd_setup_schur_pre",__FILE__)
    END IF
  END IF
#endif
  SELECT CASE(TRIM(ADJUSTL(stype_str)))
    CASE("gmres")
      CALL create_gmres_solver(sub_sol,force_native=force_native)
    CASE("cg")
      CALL create_cg_solver(sub_sol,force_native=force_native)
  END SELECT
  DEALLOCATE(stype_str)
  CALL sub_sol%setup_from_xml(child_node)
  sub_sol%pre=>mg_pre
ELSE IF(is_pre)THEN
  CALL create_pre_xml(sub_sol,child_node,.FALSE.)
ELSE
  CALL create_solver_xml(sub_sol,child_node)
END IF
END SUBROUTINE setup_subblock_solver
!------------------------------------------------------------------------------
!> Build multilevel MG preconditioner or single-level smoother/coarse fallback
!------------------------------------------------------------------------------
SUBROUTINE build_mg_or_fallback(mg_sol,mg_node,mats_ml,levs,nlevs,ml_vs)
CLASS(oft_solver), POINTER, INTENT(out) :: mg_sol !< Output MG or fallback solver/preconditioner
TYPE(xml_node), INTENT(in) :: mg_node !< `<pre type="mg">` XML node
TYPE(oft_matrix_ptr), INTENT(in) :: mats_ml(:) !< Multilevel operator matrices [nlevs]
INTEGER(i4), INTENT(in) :: levs(:) !< Level indices [nlevs]
INTEGER(i4), INTENT(in) :: nlevs !< Number of levels
CLASS(oft_ml_fe_comp_vecspace), TARGET, INTENT(in) :: ml_vs !< Multilevel vector space
TYPE(xml_node) :: sm_node,sol_node
INTEGER(i4) :: jerr
IF(nlevs>1)THEN
  CALL create_mlpre(mg_sol,mats_ml,levs,nlevels=nlevs,ml_vecspace=ml_vs, &
    stype=2,nu=nu_smooth,xml_root=mg_node)
ELSE
  !---Single-level fallback when <pre type="mg"> is given with nlevels==1
  CALL xml_get_element(mg_node,"smoother",sm_node,jerr)
  IF(jerr/=0)CALL xml_get_element(mg_node,"coarse",sm_node,jerr)
  IF(jerr/=0)CALL oft_abort("Single-level fallback for <pre type=""mg""> requires <smoother> or <coarse>", &
    "xmhd_setup_schur_pre",__FILE__)
  CALL xml_get_element(sm_node,"solver",sol_node,jerr)
  IF(jerr==0)THEN
    CALL create_solver_xml(mg_sol,sol_node)
  ELSE
    CALL xml_get_element(sm_node,"pre",sol_node,jerr)
    IF(jerr/=0)CALL oft_abort("No <solver> or <pre> inside <smoother>/<coarse>","xmhd_setup_schur_pre",__FILE__)
    CALL create_pre_xml(mg_sol,sol_node,.FALSE.)
  END IF
END IF
END SUBROUTINE build_mg_or_fallback
END SUBROUTINE xmhd_setup_schur_pre
!------------------------------------------------------------------------------
!> Apply physics-based Block-Schur preconditioner to xMHD residual
!------------------------------------------------------------------------------
SUBROUTINE schur_pre_apply(self,u,g)
CLASS(oft_xmhd_schur_pre), INTENT(inout) :: self !< Preconditioner object
CLASS(oft_vector), INTENT(inout) :: u !< Output preconditioned vector
CLASS(oft_vector), INTENT(inout) :: g !< Input residual vector
INTEGER(i4), PARAMETER :: v_sub_idx(3) = (/1, 2, 3/)
INTEGER(i4) :: b_sub_idx(4),s_sub_idx(4),i
DEBUG_STACK_PUSH
!---Allocate work vectors once
IF(.NOT.self%initialized)THEN
  IF(ASSOCIATED(self%A).AND.(self%schur_type/=4))THEN
    CALL g%new(self%w_full)
    CALL g%new(self%tmp_full)
  END IF
  CALL self%ML_schur_B%vec_create(self%r_B)
  CALL self%ML_schur_B%vec_create(self%z_B)
  IF((self%schur_type==2).OR.(self%schur_type==3))CALL self%ML_schur_B%vec_create(self%dz_B)
  CALL self%ML_schur_V%vec_create(self%r_V)
  CALL self%ML_schur_V%vec_create(self%z_V)
  IF(self%has_scalars)THEN
    CALL self%ML_schur_S%vec_create(self%r_S)
    CALL self%ML_schur_S%vec_create(self%z_S)
    IF((self%schur_type==2).OR.(self%schur_type==3))CALL self%ML_schur_S%vec_create(self%dz_S)
  END IF
  self%initialized=.TRUE.
END IF
DO i=1,self%nb_fields
  b_sub_idx(i)=i
END DO
DO i=1,self%ns_fields
  s_sub_idx(i)=i
END DO
!---Unpack input residual g into (r_B, r_V, r_S)
CALL copy_vec_blocks(g,self%B_fields(1:self%nb_fields),self%r_B,b_sub_idx(1:self%nb_fields),.TRUE.)
CALL copy_vec_blocks(g,self%V_fields,self%r_V,v_sub_idx,.TRUE.)
IF(self%has_scalars)CALL copy_vec_blocks(g,self%S_fields(1:self%ns_fields), &
  self%r_S,s_sub_idx(1:self%ns_fields),.TRUE.)
!---Apply block factorization
IF(self%schur_type==4)THEN
  !---Block-diagonal: solve B, V, S independently
  CALL self%z_B%set(0.d0)
  CALL self%B_solver%apply(self%z_B,self%r_B)
  CALL self%z_V%set(0.d0)
  CALL self%V_solver%apply(self%z_V,self%r_V)
  IF(self%has_scalars)THEN
    CALL self%z_S%set(0.d0)
    CALL self%S_solver%apply(self%z_S,self%r_S)
  END IF
ELSE IF(self%schur_type==2)THEN
  !---Upper-triangular: solve S_V first, then back-substitute B and S
  CALL self%z_V%set(0.d0)
  CALL self%V_solver%apply(self%z_V,self%r_V)
  IF(ASSOCIATED(self%A))THEN
    CALL self%w_full%set(0.d0)
    CALL copy_vec_blocks(self%z_V,v_sub_idx,self%w_full,self%V_fields,.TRUE.)
    CALL self%A%apply(self%w_full,self%tmp_full)
    CALL copy_vec_blocks(self%tmp_full,self%B_fields(1:self%nb_fields), &
      self%dz_B,b_sub_idx(1:self%nb_fields),.TRUE.)
    CALL self%r_B%add(1.d0,-1.d0,self%dz_B)
    CALL self%z_B%set(0.d0)
    CALL self%B_solver%apply(self%z_B,self%r_B)
    IF(self%has_scalars)THEN
      CALL copy_vec_blocks(self%tmp_full,self%S_fields(1:self%ns_fields), &
        self%dz_S,s_sub_idx(1:self%ns_fields),.TRUE.)
      CALL self%r_S%add(1.d0,-1.d0,self%dz_S)
      CALL self%z_S%set(0.d0)
      CALL self%S_solver%apply(self%z_S,self%r_S)
    END IF
  ELSE
    IF(ASSOCIATED(self%J_BV))THEN
      CALL self%J_BV%apply(self%z_V,self%dz_B)
      CALL self%r_B%add(1.d0,-1.d0,self%dz_B)
    END IF
    CALL self%z_B%set(0.d0)
    CALL self%B_solver%apply(self%z_B,self%r_B)
    IF(self%has_scalars)THEN
      IF(ASSOCIATED(self%J_SV))THEN
        CALL self%J_SV%apply(self%z_V,self%dz_S)
        CALL self%r_S%add(1.d0,-1.d0,self%dz_S)
      END IF
      CALL self%z_S%set(0.d0)
      CALL self%S_solver%apply(self%z_S,self%r_S)
    END IF
  END IF
ELSE
  !---Lower-triangular (1) or Full LDU (3): solve B & S, eliminate into V, solve S_V
  CALL self%z_B%set(0.d0)
  CALL self%B_solver%apply(self%z_B,self%r_B)
  IF(self%has_scalars)THEN
    CALL self%z_S%set(0.d0)
    CALL self%S_solver%apply(self%z_S,self%r_S)
  END IF
  !---Eliminate J_VB * z_B (+ J_VS * z_S) into velocity RHS
  IF(ASSOCIATED(self%A))THEN
    CALL self%w_full%set(0.d0)
    CALL copy_vec_blocks(self%z_B,b_sub_idx(1:self%nb_fields), &
      self%w_full,self%B_fields(1:self%nb_fields),.NOT.self%has_scalars)
    IF(self%has_scalars)CALL copy_vec_blocks(self%z_S,s_sub_idx(1:self%ns_fields), &
      self%w_full,self%S_fields(1:self%ns_fields),.TRUE.)
    CALL self%A%apply(self%w_full,self%tmp_full)
    CALL copy_vec_blocks(self%tmp_full,self%V_fields,self%z_V,v_sub_idx,.TRUE.)
    CALL self%r_V%add(1.d0,-1.d0,self%z_V)
  ELSE
    IF(ASSOCIATED(self%J_VB))THEN
      CALL self%J_VB%apply(self%z_B,self%z_V)
      CALL self%r_V%add(1.d0,-1.d0,self%z_V)
    END IF
    IF(self%has_scalars.AND.ASSOCIATED(self%J_VS))THEN
      CALL self%J_VS%apply(self%z_S,self%z_V)
      CALL self%r_V%add(1.d0,-1.d0,self%z_V)
    END IF
  END IF
  !---Solve parabolized velocity Schur complement S_V * z_V = r_V*
  CALL self%z_V%set(0.d0)
  CALL self%V_solver%apply(self%z_V,self%r_V)
  !---Back-substitute B (and S) for full LDU
  IF(self%schur_type==3)THEN
    IF(ASSOCIATED(self%A))THEN
      CALL self%w_full%set(0.d0)
      CALL copy_vec_blocks(self%z_V,v_sub_idx,self%w_full,self%V_fields,.TRUE.)
      CALL self%A%apply(self%w_full,self%tmp_full)
      CALL copy_vec_blocks(self%tmp_full,self%B_fields(1:self%nb_fields), &
        self%r_B,b_sub_idx(1:self%nb_fields),.TRUE.)
      CALL self%dz_B%set(0.d0)
      CALL self%B_solver%apply(self%dz_B,self%r_B)
      CALL self%z_B%add(1.d0,-1.d0,self%dz_B)
      IF(self%has_scalars)THEN
        CALL copy_vec_blocks(self%tmp_full,self%S_fields(1:self%ns_fields), &
          self%r_S,s_sub_idx(1:self%ns_fields),.TRUE.)
        CALL self%dz_S%set(0.d0)
        CALL self%S_solver%apply(self%dz_S,self%r_S)
        CALL self%z_S%add(1.d0,-1.d0,self%dz_S)
      END IF
    ELSE
      IF(ASSOCIATED(self%J_BV))THEN
        CALL self%J_BV%apply(self%z_V,self%r_B)
        CALL self%dz_B%set(0.d0)
        CALL self%B_solver%apply(self%dz_B,self%r_B)
        CALL self%z_B%add(1.d0,-1.d0,self%dz_B)
      END IF
      IF(self%has_scalars.AND.ASSOCIATED(self%J_SV))THEN
        CALL self%J_SV%apply(self%z_V,self%r_S)
        CALL self%dz_S%set(0.d0)
        CALL self%S_solver%apply(self%dz_S,self%r_S)
        CALL self%z_S%add(1.d0,-1.d0,self%dz_S)
      END IF
    END IF
  END IF
END IF
!---Pack (z_B, z_V, z_S) into output vector u
IF(.NOT.self%has_scalars)THEN
  !---Inactive scalar blocks have identity diagonal in J
  CALL u%copy(g)
END IF
CALL copy_vec_blocks(self%z_B,b_sub_idx(1:self%nb_fields),u,self%B_fields(1:self%nb_fields),.FALSE.)
CALL copy_vec_blocks(self%z_V,v_sub_idx,u,self%V_fields,.NOT.self%has_scalars)
IF(self%has_scalars)CALL copy_vec_blocks(self%z_S,s_sub_idx(1:self%ns_fields), &
  u,self%S_fields(1:self%ns_fields),.TRUE.)
DEBUG_STACK_POP
CONTAINS
!------------------------------------------------------------------------------
!> Copy indexed sub-blocks between composite vectors using zero-copy borrow
!! on native vectors (preserving cross-process consistency without stitching)
!!
!! @note MPI contract (native path): `release_local(..., .FALSE., ...)` skips
!! seam stitching, so `src` must already be stitched/consistent across MPI ranks
!! on shared DoFs, ensuring `dst` remains consistent without extra communication.
!------------------------------------------------------------------------------
SUBROUTINE copy_vec_blocks(src,src_idx,dst,dst_idx,flush_dst)
CLASS(oft_vector), INTENT(inout) :: src !< Source composite vector
INTEGER(i4), INTENT(in) :: src_idx(:) !< Sub-block indices in `src`
CLASS(oft_vector), INTENT(inout) :: dst !< Destination composite vector
INTEGER(i4), INTENT(in) :: dst_idx(:) !< Sub-block indices in `dst`
LOGICAL, INTENT(in) :: flush_dst !< Complete assembly on final block (non-native backends)
INTEGER(i4) :: j,nblk
REAL(r8), POINTER, CONTIGUOUS :: src_p(:),dst_p(:)
LOGICAL :: native_copy
nblk=SIZE(src_idx)
native_copy=.FALSE.
SELECT TYPE(s=>src)
  CLASS IS(oft_native_vector)
    SELECT TYPE(d=>dst)
      CLASS IS(oft_native_vector)
        native_copy=.TRUE.
    END SELECT
END SELECT
IF(native_copy)THEN
  DO j=1,nblk
    CALL src%borrow_local(src_p,OFT_ACCESS_READ,src_idx(j))
    CALL dst%borrow_local(dst_p,OFT_ACCESS_WRITE,dst_idx(j))
    dst_p=src_p
    CALL dst%release_local(dst_p,OFT_ACCESS_WRITE,.FALSE.,dst_idx(j))
    CALL src%release_local(src_p,OFT_ACCESS_READ,.FALSE.,src_idx(j))
  END DO
ELSE
  DO j=1,nblk
    CALL src%borrow_local(src_p,OFT_ACCESS_READ,src_idx(j))
    CALL dst%restore_local(src_p,iblock=dst_idx(j),wait=(.NOT.(flush_dst.AND.(j==nblk))))
    CALL src%release_local(src_p,OFT_ACCESS_READ,.FALSE.,src_idx(j))
  END DO
END IF
END SUBROUTINE copy_vec_blocks
END SUBROUTINE schur_pre_apply
!------------------------------------------------------------------------------
!> Update Block-Schur sub-block solvers after Jacobian rebuild
!------------------------------------------------------------------------------
SUBROUTINE schur_pre_update(self,new_pattern)
CLASS(oft_xmhd_schur_pre), INTENT(inout) :: self !< Preconditioner object
LOGICAL, OPTIONAL, INTENT(in) :: new_pattern !< Update matrix sparsity pattern?
DEBUG_STACK_PUSH
IF(ASSOCIATED(self%B_solver))CALL self%B_solver%update(new_pattern)
IF(ASSOCIATED(self%V_solver))CALL self%V_solver%update(new_pattern)
IF(ASSOCIATED(self%S_solver))CALL self%S_solver%update(new_pattern)
DEBUG_STACK_POP
END SUBROUTINE schur_pre_update
!------------------------------------------------------------------------------
!> Destroy Block-Schur preconditioner internal storage
!------------------------------------------------------------------------------
SUBROUTINE schur_pre_delete(self,propogate)
CLASS(oft_xmhd_schur_pre), INTENT(inout) :: self !< Preconditioner object
LOGICAL, OPTIONAL, INTENT(in) :: propogate !< Propagate delete to sub-solvers?
DEBUG_STACK_PUSH
IF(ASSOCIATED(self%B_solver))THEN
  CALL self%B_solver%delete(.TRUE.)
  DEALLOCATE(self%B_solver)
END IF
IF(ASSOCIATED(self%V_solver))THEN
  CALL self%V_solver%delete(.TRUE.)
  DEALLOCATE(self%V_solver)
END IF
IF(ASSOCIATED(self%S_solver))THEN
  CALL self%S_solver%delete(.TRUE.)
  DEALLOCATE(self%S_solver)
END IF
IF(ASSOCIATED(self%w_full))THEN
  CALL self%w_full%delete; DEALLOCATE(self%w_full)
END IF
IF(ASSOCIATED(self%tmp_full))THEN
  CALL self%tmp_full%delete; DEALLOCATE(self%tmp_full)
END IF
IF(ASSOCIATED(self%r_B))THEN
  CALL self%r_B%delete; DEALLOCATE(self%r_B)
END IF
IF(ASSOCIATED(self%z_B))THEN
  CALL self%z_B%delete; DEALLOCATE(self%z_B)
END IF
IF(ASSOCIATED(self%dz_B))THEN
  CALL self%dz_B%delete; DEALLOCATE(self%dz_B)
END IF
IF(ASSOCIATED(self%r_V))THEN
  CALL self%r_V%delete; DEALLOCATE(self%r_V)
END IF
IF(ASSOCIATED(self%z_V))THEN
  CALL self%z_V%delete; DEALLOCATE(self%z_V)
END IF
IF(ASSOCIATED(self%r_S))THEN
  CALL self%r_S%delete; DEALLOCATE(self%r_S)
END IF
IF(ASSOCIATED(self%z_S))THEN
  CALL self%z_S%delete; DEALLOCATE(self%z_S)
END IF
IF(ASSOCIATED(self%dz_S))THEN
  CALL self%dz_S%delete; DEALLOCATE(self%dz_S)
END IF
NULLIFY(self%ML_schur_B,self%ML_schur_V,self%ML_schur_S)
NULLIFY(self%A,self%J_VB,self%J_VS,self%J_BV,self%J_SV)
self%initialized=.FALSE.
CALL solver_delete(self,propogate)
IF(oft_env%head_proc.AND.oft_debug_print(1))THEN
  WRITE(*,'(2X,A)')'Block-Schur preconditioner destroyed'
END IF
DEBUG_STACK_POP
END SUBROUTINE schur_pre_delete
!------------------------------------------------------------------------------
!> Add thread-local rectangular coupling blocks into a global sparse matrix
!!
!! Accumulates active element-level blocks from `mloc(1:nr_f, 1:nc_f)` into
!! rectangular coupling matrix `mat`, synchronizing per row block with
!! `tlocks_r(1:nr_f)` during OpenMP assembly.
!------------------------------------------------------------------------------
SUBROUTINE xmhd_mat_add_rect(mat,mloc,iloc_r,iloc_c,nr_f,nc_f,tlocks_r)
CLASS(oft_matrix), INTENT(inout) :: mat !< Destination rectangular matrix
TYPE(oft_local_mat), INTENT(in) :: mloc(:,:) !< Local coupling block pointers [nr_f,nc_f]
TYPE(oft_1d_int), INTENT(in) :: iloc_r(:) !< Local row DOF lists [nr_f]
TYPE(oft_1d_int), INTENT(in) :: iloc_c(:) !< Local column DOF lists [nc_f]
INTEGER(i4), INTENT(in) :: nr_f !< Number of row field blocks
INTEGER(i4), INTENT(in) :: nc_f !< Number of column field blocks
INTEGER(KIND=omp_lock_kind), INTENT(inout) :: tlocks_r(:) !< Row-block OpenMP locks [nr_f]
INTEGER(i4) :: vi,vj
DEBUG_STACK_PUSH
DO vi=1,nr_f
  CALL omp_set_lock(tlocks_r(vi))
  DO vj=1,nc_f
    IF(ASSOCIATED(mloc(vi,vj)%m))THEN
      CALL mat%add_values(iloc_r(vi)%v,iloc_c(vj)%v, &
        mloc(vi,vj)%m,SIZE(mloc(vi,vj)%m,1),SIZE(mloc(vi,vj)%m,2),vi,vj)
    END IF
  END DO
  CALL omp_unset_lock(tlocks_r(vi))
END DO
DEBUG_STACK_POP
END SUBROUTINE xmhd_mat_add_rect
END MODULE xmhd_schur
