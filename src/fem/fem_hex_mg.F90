!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file fem_hex_mg.F90
!
!> Geometric multigrid interpolation operators for hexahedral meshes
!!
!! Builds the interpolation (prolongation) matrices between successive geometric
!! levels of a refined hexahedral mesh, where each coarse cell is split into 8
!! child cells. Fine level points are numbered as coarse points, followed by
!! one point per coarse edge (midpoint), face (center) and cell (center).
!!
!! - Closed form operators for order 1 nodal spaces (Lagrange and H^1) and
!!   lowest order H(Curl)
!! - A local fit operator for general scalar spaces, where fine coefficients are
!!   obtained by matching the coarse field at the child nodes in each fine cell
!!
!! All operators are constructed in the logical coordinates of the parent cell.
!! Rows for degrees of freedom shared between processors (or periodic images)
!! are only added on the processor that owns the fine element.
!!
!! @authors Chris Hansen
!! @date November 2026
!! @ingroup doxy_oft_fem
!------------------------------------------------------------------------------
MODULE oft_fem_hex_mg
USE oft_base
USE oft_mesh_type, ONLY: oft_mesh
USE oft_la_base, ONLY: oft_vector, oft_matrix, oft_graph, oft_graph_ptr
USE oft_la_utils, ONLY: create_matrix
USE fem_base, ONLY: oft_afem_type, oft_fem_type, oft_ml_fem_type
IMPLICIT NONE
#include "local.h"
PRIVATE
!------------------------------------------------------------------------------
!> Interface for evaluation of a scalar basis function in logical coordinates
!------------------------------------------------------------------------------
ABSTRACT INTERFACE
  SUBROUTINE hex_mg_scalar_eval(fe,cell,dof,f,val)
    IMPORT oft_afem_type, i4, r8
    CLASS(oft_afem_type), INTENT(in) :: fe !< FE representation
    INTEGER(i4), INTENT(in) :: cell !< Cell for evaluation
    INTEGER(i4), INTENT(in) :: dof !< Local (cell) DOF to evaluate
    REAL(r8), INTENT(in) :: f(:) !< Position in cell in logical coordinates [4]
    REAL(r8), INTENT(out) :: val !< Value of basis function at `f`
  END SUBROUTINE hex_mg_scalar_eval
END INTERFACE
PUBLIC hex_mg_scalar_eval, hex_mg_parent_log, hex_mg_child_map
PUBLIC hex_mg_q1_interp, hex_mg_hcurl1_interp, hex_mg_fit_interp
CONTAINS
!------------------------------------------------------------------------------
!> Get the logical coordinates of a fine level point in its coarse parent cell
!!
!! The point must lie on the closure of the parent cell (a coarse vertex, or the
!! midpoint/center of a coarse edge, face or cell).
!------------------------------------------------------------------------------
FUNCTION hex_mg_parent_log(cmesh,pcell,ipt) RESULT(f)
CLASS(oft_mesh), INTENT(in) :: cmesh !< Coarse mesh
INTEGER(i4), INTENT(in) :: pcell !< Parent cell on coarse mesh
INTEGER(i4), INTENT(in) :: ipt !< Point index on fine mesh
REAL(r8) :: f(3) !< Logical coordinates in parent cell
INTEGER(i4) :: k,j,ind
REAL(r8) :: ftmp(4)
f=0.d0
IF(ipt<=cmesh%np)THEN
  !---Coarse vertex
  DO k=1,cmesh%cell_np
    IF(cmesh%lc(k,pcell)==ipt)THEN
      CALL cmesh%vlog(k,ftmp)
      f=ftmp(1:3)
      RETURN
    END IF
  END DO
ELSE IF(ipt<=cmesh%np+cmesh%ne)THEN
  !---Midpoint of coarse edge
  ind=ipt-cmesh%np
  DO k=1,cmesh%cell_ne
    IF(ABS(cmesh%lce(k,pcell))==ind)THEN
      DO j=1,2
        CALL cmesh%vlog(cmesh%cell_ed(j,k),ftmp)
        f=f+ftmp(1:3)/2.d0
      END DO
      RETURN
    END IF
  END DO
ELSE IF(ipt<=cmesh%np+cmesh%ne+cmesh%nf)THEN
  !---Center of coarse face
  ind=ipt-cmesh%np-cmesh%ne
  DO k=1,cmesh%cell_nf
    IF(ABS(cmesh%lcf(k,pcell))==ind)THEN
      DO j=1,cmesh%face_np
        CALL cmesh%vlog(cmesh%cell_fc(j,k),ftmp)
        f=f+ftmp(1:3)/REAL(cmesh%face_np,8)
      END DO
      RETURN
    END IF
  END DO
ELSE
  !---Center of coarse cell
  IF(ipt-cmesh%np-cmesh%ne-cmesh%nf==pcell)THEN
    f=0.5d0
    RETURN
  END IF
END IF
CALL oft_abort('Point not found in parent cell','hex_mg_parent_log',__FILE__)
END FUNCTION hex_mg_parent_log
!------------------------------------------------------------------------------
!> Get the affine map from the logical coordinates of a fine (child) cell to the
!! logical coordinates of its coarse parent cell
!!
!! Logical coordinates map as \f$ f_{parent} = f_0 + A f_{child} \f$
!------------------------------------------------------------------------------
SUBROUTINE hex_mg_child_map(cmesh,fmesh,fcell,pcell,f0,A)
CLASS(oft_mesh), INTENT(in) :: cmesh !< Coarse mesh
CLASS(oft_mesh), INTENT(in) :: fmesh !< Fine mesh
INTEGER(i4), INTENT(in) :: fcell !< Cell on fine mesh
INTEGER(i4), INTENT(out) :: pcell !< Parent cell on coarse mesh
REAL(r8), INTENT(out) :: f0(3) !< Offset of map
REAL(r8), INTENT(out) :: A(3,3) !< Linear part of map
INTEGER(i4) :: k
REAL(r8) :: fv(3,8)
pcell=(fcell-1)/8+1
DO k=1,8
  fv(:,k)=hex_mg_parent_log(cmesh,pcell,fmesh%lc(k,fcell))
END DO
f0=fv(:,1)
A(:,1)=fv(:,2)-fv(:,1)
A(:,2)=fv(:,4)-fv(:,1)
A(:,3)=fv(:,5)-fv(:,1)
!---Check consistency of map with opposite vertex
IF(MAXVAL(ABS(f0+A(:,1)+A(:,2)+A(:,3)-fv(:,7)))>1.d-10)CALL oft_abort( &
  'Inconsistent child cell mapping','hex_mg_child_map',__FILE__)
END SUBROUTINE hex_mg_child_map
!------------------------------------------------------------------------------
!> Get ownership flags for fine level DOFs
!!
!! A DOF is owned unless it is a boundary element whose stitching ownership flag is
!! not set (shared with another processor or periodic image)
!------------------------------------------------------------------------------
SUBROUTINE hex_mg_owned(fe,own)
CLASS(oft_afem_type), INTENT(in) :: fe !< Fine level FE representation
LOGICAL, INTENT(out) :: own(:) !< Ownership flags [fe%ne]
INTEGER(i4) :: i
own=.TRUE.
DO i=1,fe%linkage%nbe
  IF(.NOT.fe%linkage%leo(i))own(fe%linkage%lbe(i))=.FALSE.
END DO
END SUBROUTINE hex_mg_owned
!------------------------------------------------------------------------------
!> Build interpolation graph and matrix from row-wise entries
!!
!! Row entries are sorted by column before the graph is created. Values are only
!! added to the matrix (and stored in the graph if requested) for owned rows.
!------------------------------------------------------------------------------
SUBROUTINE hex_mg_build_matrix(ML_rep,kr,lc,vals,own,mat,store_vals)
CLASS(oft_ml_fem_type), INTENT(inout) :: ML_rep !< ML FE representation (at fine level)
INTEGER(i4), INTENT(in) :: kr(:) !< Row pointer [nr+1]
INTEGER(i4), INTENT(inout) :: lc(:) !< Column indices [nnz] (sorted on output)
REAL(r8), INTENT(inout) :: vals(:) !< Values [nnz] (sorted on output)
LOGICAL, INTENT(in) :: own(:) !< Row ownership flags [nr]
CLASS(oft_matrix), POINTER, INTENT(inout) :: mat !< Interpolation matrix
LOGICAL, INTENT(in) :: store_vals !< Store values in interpolation graph?
INTEGER(i4) :: i,j,k,nr,itmp
REAL(r8) :: rtmp
CLASS(oft_afem_type), POINTER :: fe_fine,fe_cors
CLASS(oft_vector), POINTER :: vec_fine,vec_cors
TYPE(oft_graph_ptr), POINTER :: graphs(:,:)
TYPE(oft_graph), POINTER :: interp_graph
DEBUG_STACK_PUSH
fe_fine=>ML_rep%levels(ML_rep%level)%fe
fe_cors=>ML_rep%levels(ML_rep%level-1)%fe
nr=SIZE(kr)-1
IF(nr/=fe_fine%ne)CALL oft_abort('Row count does not match FE space','hex_mg_build_matrix',__FILE__)
!---Sort columns within each row (insertion sort, rows are short)
DO i=1,nr
  DO j=kr(i)+1,kr(i+1)-1
    itmp=lc(j); rtmp=vals(j)
    k=j-1
    DO WHILE(k>=kr(i))
      IF(lc(k)<=itmp)EXIT
      lc(k+1)=lc(k); vals(k+1)=vals(k)
      k=k-1
    END DO
    lc(k+1)=itmp; vals(k+1)=rtmp
  END DO
END DO
!---Setup graph
ALLOCATE(ML_rep%interp_graphs(ML_rep%level)%g)
interp_graph=>ML_rep%interp_graphs(ML_rep%level)%g
interp_graph%nr=fe_fine%ne
interp_graph%nrg=fe_fine%global%ne
interp_graph%nc=fe_cors%ne
interp_graph%ncg=fe_cors%global%ne
interp_graph%nnz=kr(nr+1)-1
ALLOCATE(interp_graph%kr(nr+1),interp_graph%lc(interp_graph%nnz))
interp_graph%kr=kr
interp_graph%lc=lc(1:interp_graph%nnz)
IF(store_vals)THEN
  ALLOCATE(interp_graph%M(interp_graph%nnz))
  interp_graph%M=0.d0
END IF
!---Create matrix
NULLIFY(vec_fine,vec_cors)
CALL ML_rep%vec_create(vec_fine)
CALL ML_rep%vec_create(vec_cors,ML_rep%level-1)
ALLOCATE(graphs(1,1))
graphs(1,1)%g=>interp_graph
CALL create_matrix(mat,graphs,vec_fine,vec_cors)
CALL vec_fine%delete
CALL vec_cors%delete
DEALLOCATE(graphs,vec_fine,vec_cors)
!---Set values
DO i=1,nr
  IF(.NOT.own(i))CYCLE
  DO j=kr(i),kr(i+1)-1
    CALL mat%add_values([i],[lc(j)],RESHAPE([vals(j)],[1,1]),1,1)
    IF(store_vals)interp_graph%M(j)=vals(j)
  END DO
END DO
DEBUG_STACK_POP
END SUBROUTINE hex_mg_build_matrix
!------------------------------------------------------------------------------
!> Construct geometric interpolation matrix for order 1 nodal (trilinear)
!! spaces on hexahedral meshes
!!
!! Fine points interpolate from the vertices of the coarse entity they lie on
!! - Coarse vertex: injection
!! - Edge midpoint: \f$ 1/2 \f$ from each edge vertex
!! - Face center: \f$ 1/4 \f$ from each face vertex
!! - Cell center: \f$ 1/8 \f$ from each cell vertex
!!
!! @note `ML_rep` must be set to the fine level
!------------------------------------------------------------------------------
SUBROUTINE hex_mg_q1_interp(ML_rep,mat,store_vals)
CLASS(oft_ml_fem_type), INTENT(inout) :: ML_rep !< ML FE representation (at fine level)
CLASS(oft_matrix), POINTER, INTENT(inout) :: mat !< Interpolation matrix
LOGICAL, OPTIONAL, INTENT(in) :: store_vals !< Store values in interpolation graph (default: `.FALSE.`)
INTEGER(i4) :: i,j,ip,nnz
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: kr,lc
REAL(r8), ALLOCATABLE, DIMENSION(:) :: vals
LOGICAL, ALLOCATABLE, DIMENSION(:) :: own
LOGICAL :: do_store
CLASS(oft_mesh), POINTER :: cmesh
CLASS(oft_afem_type), POINTER :: fe_fine
DEBUG_STACK_PUSH
do_store=.FALSE.
IF(PRESENT(store_vals))do_store=store_vals
cmesh=>ML_rep%ml_mesh%meshes(ML_rep%ml_mesh%level-1)
IF(cmesh%type/=3)CALL oft_abort('Coarse mesh is not hexahedral','hex_mg_q1_interp',__FILE__)
fe_fine=>ML_rep%levels(ML_rep%level)%fe
IF(fe_fine%ne/=cmesh%np+cmesh%ne+cmesh%nf+cmesh%nc)CALL oft_abort( &
  'Fine FE space is not order 1','hex_mg_q1_interp',__FILE__)
!---Count entries
ALLOCATE(kr(fe_fine%ne+1))
kr(1:cmesh%np)=1
kr(cmesh%np+1:cmesh%np+cmesh%ne)=2
kr(cmesh%np+cmesh%ne+1:cmesh%np+cmesh%ne+cmesh%nf)=4
kr(cmesh%np+cmesh%ne+cmesh%nf+1:fe_fine%ne)=8
nnz=SUM(kr(1:fe_fine%ne))
kr(fe_fine%ne+1)=nnz+1
DO i=fe_fine%ne,1,-1
  kr(i)=kr(i+1)-kr(i)
END DO
ALLOCATE(lc(nnz),vals(nnz))
!---Fill entries
DO i=1,cmesh%np
  lc(kr(i))=i
  vals(kr(i))=1.d0
END DO
DO i=1,cmesh%ne
  ip=cmesh%np+i
  DO j=1,2
    lc(kr(ip)+j-1)=cmesh%le(j,i)
    vals(kr(ip)+j-1)=1.d0/2.d0
  END DO
END DO
DO i=1,cmesh%nf
  ip=cmesh%np+cmesh%ne+i
  DO j=1,4
    lc(kr(ip)+j-1)=cmesh%lf(j,i)
    vals(kr(ip)+j-1)=1.d0/4.d0
  END DO
END DO
DO i=1,cmesh%nc
  ip=cmesh%np+cmesh%ne+cmesh%nf+i
  DO j=1,8
    lc(kr(ip)+j-1)=cmesh%lc(j,i)
    vals(kr(ip)+j-1)=1.d0/8.d0
  END DO
END DO
!---Build matrix
ALLOCATE(own(fe_fine%ne))
CALL hex_mg_owned(fe_fine,own)
CALL hex_mg_build_matrix(ML_rep,kr,lc,vals,own,mat,do_store)
DEALLOCATE(kr,lc,vals,own)
DEBUG_STACK_POP
END SUBROUTINE hex_mg_q1_interp
!------------------------------------------------------------------------------
!> Construct geometric interpolation matrix for lowest order H(Curl) on
!! hexahedral meshes
!!
!! Degrees of freedom are tangential line integrals along each edge (oriented by
!! global point index). Within the parent cell lowest order fields are bilinear in the
!! transverse logical coordinates, which gives
!! - Half of a coarse edge: \f$ 1/2 \f$ of the coarse edge
!! - Fine edge from a face center to the midpoint of a face edge: \f$ 1/4 \f$ of each
!!   of the two parallel coarse face edges
!! - Fine edge from a cell center to a face center: \f$ 1/8 \f$ of each of the four
!!   parallel coarse cell edges
!!
!! Signs are determined from the relative orientation of fine and coarse edges.
!!
!! @note `ML_rep` must be set to the fine level
!------------------------------------------------------------------------------
SUBROUTINE hex_mg_hcurl1_interp(ML_rep,mat)
CLASS(oft_ml_fem_type), INTENT(inout) :: ML_rep !< ML FE representation (at fine level)
CLASS(oft_matrix), POINTER, INTENT(inout) :: mat !< Interpolation matrix
INTEGER(i4) :: i,j,k,m,ed,fe,ce,ptgt,nnz,ecors(2),fpts(4)
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: kr,lc
INTEGER(i4), POINTER, DIMENSION(:,:) :: lede,lfde,lcde
REAL(r8), ALLOCATABLE, DIMENSION(:) :: vals
LOGICAL :: fdir,cdir
LOGICAL, ALLOCATABLE, DIMENSION(:) :: own
CLASS(oft_mesh), POINTER :: cmesh,fmesh
CLASS(oft_afem_type), POINTER :: fe_fine
DEBUG_STACK_PUSH
cmesh=>ML_rep%ml_mesh%meshes(ML_rep%ml_mesh%level-1)
fmesh=>ML_rep%ml_mesh%meshes(ML_rep%ml_mesh%level)
IF(cmesh%type/=3)CALL oft_abort('Coarse mesh is not hexahedral','hex_mg_hcurl1_interp',__FILE__)
fe_fine=>ML_rep%levels(ML_rep%level)%fe
IF(fe_fine%ne/=fmesh%ne)CALL oft_abort('Fine FE space is not order 1','hex_mg_hcurl1_interp',__FILE__)
lede=>ML_rep%ml_mesh%inter(ML_rep%ml_mesh%level-1)%lede
lfde=>ML_rep%ml_mesh%inter(ML_rep%ml_mesh%level-1)%lfde
lcde=>ML_rep%ml_mesh%inter(ML_rep%ml_mesh%level-1)%lcde
!---Count entries
ALLOCATE(kr(fmesh%ne+1))
kr=0
DO i=1,cmesh%ne
  DO j=1,2
    kr(ABS(lede(j,i)))=1
  END DO
END DO
DO i=1,cmesh%nf
  DO j=1,4
    kr(ABS(lfde(j,i)))=2
  END DO
END DO
DO i=1,cmesh%nc
  DO j=1,6
    kr(ABS(lcde(j,i)))=4
  END DO
END DO
IF(ANY(kr(1:fmesh%ne)==0))CALL oft_abort('Unmapped fine edge','hex_mg_hcurl1_interp',__FILE__)
nnz=SUM(kr(1:fmesh%ne))
kr(fmesh%ne+1)=nnz+1
DO i=fmesh%ne,1,-1
  kr(i)=kr(i+1)-kr(i)
END DO
ALLOCATE(lc(nnz),vals(nnz))
!---Children of coarse edges
DO i=1,cmesh%ne
  ecors=cmesh%le(:,i)
  DO j=1,2
    fe=ABS(lede(j,i))
    !---Fine edge contains exactly one coarse end point (the other is the midpoint)
    fdir=(fmesh%le(1,fe)==ecors(1)).OR.(fmesh%le(2,fe)==ecors(2))
    lc(kr(fe))=i
    vals(kr(fe))=edge_sign(fdir,.TRUE.,fe,i)/2.d0
  END DO
END DO
!---Interior edges of coarse faces
DO i=1,cmesh%nf
  DO j=1,4
    fe=ABS(lfde(j,i))
    ed=ABS(cmesh%lfe(j,i)) ! Fine edge goes from face center to midpoint of this edge
    ptgt=cmesh%np+ed
    fdir=(fmesh%le(2,fe)==ptgt)
    m=0
    DO k=1,4
      ce=ABS(cmesh%lfe(k,i))
      IF(ce==ed)CYCLE
      !---Parallel edges share exactly one vertex with target edge
      IF(COUNT((cmesh%le(1,ce)==cmesh%le(:,ed)).OR.(cmesh%le(2,ce)==cmesh%le(:,ed)))/=1)CYCLE
      cdir=ANY(cmesh%le(2,ce)==cmesh%le(:,ed))
      lc(kr(fe)+m)=ce
      vals(kr(fe)+m)=edge_sign(fdir,cdir,fe,ce)/4.d0
      m=m+1
    END DO
    IF(m/=2)CALL oft_abort('Bad face edge stencil','hex_mg_hcurl1_interp',__FILE__)
  END DO
END DO
!---Interior edges of coarse cells
DO i=1,cmesh%nc
  DO j=1,6
    fe=ABS(lcde(j,i))
    k=ABS(cmesh%lcf(j,i)) ! Fine edge goes from cell center to center of this face
    fpts=cmesh%lf(:,k)
    ptgt=cmesh%np+cmesh%ne+k
    fdir=(fmesh%le(2,fe)==ptgt)
    m=0
    DO k=1,12
      ce=ABS(cmesh%lce(k,i))
      !---Parallel edges have exactly one vertex on target face
      IF(COUNT((cmesh%le(1,ce)==fpts).OR.(cmesh%le(2,ce)==fpts))/=1)CYCLE
      cdir=ANY(cmesh%le(2,ce)==fpts)
      lc(kr(fe)+m)=ce
      vals(kr(fe)+m)=edge_sign(fdir,cdir,fe,ce)/8.d0
      m=m+1
    END DO
    IF(m/=4)CALL oft_abort('Bad cell edge stencil','hex_mg_hcurl1_interp',__FILE__)
  END DO
END DO
!---Build matrix
ALLOCATE(own(fe_fine%ne))
CALL hex_mg_owned(fe_fine,own)
CALL hex_mg_build_matrix(ML_rep,kr,lc,vals,own,mat,.FALSE.)
DEALLOCATE(kr,lc,vals,own)
DEBUG_STACK_POP
CONTAINS
!> Sign relating global DOF orientations given relative local orientation
FUNCTION edge_sign(fine_dir,cors_dir,fine_ed,cors_ed) RESULT(sgn)
LOGICAL, INTENT(in) :: fine_dir !< Is local direction of fine edge toward target?
LOGICAL, INTENT(in) :: cors_dir !< Is local direction of coarse edge toward target?
INTEGER(i4), INTENT(in) :: fine_ed !< Fine edge index
INTEGER(i4), INTENT(in) :: cors_ed !< Coarse edge index
REAL(r8) :: sgn
sgn=1.d0
IF(fine_dir.NEQV.cors_dir)sgn=-1.d0
sgn=sgn*SIGN(1_i8,fmesh%global%le(fine_ed))*SIGN(1_i8,cmesh%global%le(cors_ed))
END FUNCTION edge_sign
END SUBROUTINE hex_mg_hcurl1_interp
!------------------------------------------------------------------------------
!> Construct geometric interpolation matrix for a general scalar space on
!! hexahedral meshes by local fitting
!!
!! In each fine cell, the coarse field is evaluated at the \f$ (p+1)^3 \f$
!! equispaced child nodes and the fine coefficients are found by solving the
!! local interpolation problem with the fine basis. As the spaces are nested, the
!! fit is exact and fine DOFs shared between cells are consistent, so each row is
!! set from the first cell that contains the DOF.
!!
!! @note `ML_rep` must be set to the fine level, and the fine and coarse spaces must
!! have the same order with \f$ (p+1)^3 \f$ DOFs per cell
!------------------------------------------------------------------------------
SUBROUTINE hex_mg_fit_interp(ML_rep,eval,mat)
CLASS(oft_ml_fem_type), INTENT(inout) :: ML_rep !< ML FE representation (at fine level)
PROCEDURE(hex_mg_scalar_eval) :: eval !< Scalar basis evaluation function
CLASS(oft_matrix), POINTER, INTENT(inout) :: mat !< Interpolation matrix
INTEGER(i4) :: i,j,k,m,n,nn,order,fcell,pcell,nnz,info
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: kr,lc,jfine,jcors,ipiv,nrow
INTEGER(i4), ALLOCATABLE, DIMENSION(:,:) :: rcols
REAL(r8) :: f0(3),A(3,3),fc(4),fp(4)
REAL(r8), ALLOCATABLE, DIMENSION(:) :: vals
REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: Vf,Vc,rvals,nodes
LOGICAL, ALLOCATABLE, DIMENSION(:) :: own
CLASS(oft_mesh), POINTER :: cmesh,fmesh
CLASS(oft_afem_type), POINTER :: fe_fine,fe_cors
REAL(r8), PARAMETER :: drop_tol=1.d-12
DEBUG_STACK_PUSH
cmesh=>ML_rep%ml_mesh%meshes(ML_rep%ml_mesh%level-1)
fmesh=>ML_rep%ml_mesh%meshes(ML_rep%ml_mesh%level)
IF(cmesh%type/=3)CALL oft_abort('Coarse mesh is not hexahedral','hex_mg_fit_interp',__FILE__)
fe_fine=>ML_rep%levels(ML_rep%level)%fe
fe_cors=>ML_rep%levels(ML_rep%level-1)%fe
order=fe_fine%order
IF(fe_cors%order/=order)CALL oft_abort('Order mismatch between levels','hex_mg_fit_interp',__FILE__)
nn=(order+1)**3
IF((fe_fine%nce/=nn).OR.(fe_cors%nce/=nn))CALL oft_abort('Unsupported FE space','hex_mg_fit_interp',__FILE__)
!---Child nodes in logical coordinates
ALLOCATE(nodes(3,nn))
n=0
DO i=0,order
  DO j=0,order
    DO k=0,order
      n=n+1
      nodes(:,n)=[REAL(i,8),REAL(j,8),REAL(k,8)]/REAL(order,8)
    END DO
  END DO
END DO
!---Compute local fits for each DOF
ALLOCATE(rcols(nn,fe_fine%ne),rvals(nn,fe_fine%ne),nrow(fe_fine%ne))
nrow=-1
ALLOCATE(jfine(nn),jcors(nn),ipiv(nn),Vf(nn,nn),Vc(nn,nn))
fc=0.d0; fp=0.d0
DO fcell=1,fmesh%nc
  CALL fe_fine%ncdofs(fcell,jfine)
  IF(ALL(nrow(jfine)>=0))CYCLE
  CALL hex_mg_child_map(cmesh,fmesh,fcell,pcell,f0,A)
  CALL fe_cors%ncdofs(pcell,jcors)
  DO n=1,nn
    fc(1:3)=nodes(:,n)
    fp(1:3)=f0+MATMUL(A,nodes(:,n))
    DO m=1,nn
      CALL eval(fe_fine,fcell,m,fc,Vf(n,m))
      CALL eval(fe_cors,pcell,m,fp,Vc(n,m))
    END DO
  END DO
  !---Solve Vf * C = Vc for fine coefficients
  CALL dgesv(nn,nn,Vf,nn,ipiv,Vc,nn,info)
  IF(info/=0)CALL oft_abort('Local fit failed','hex_mg_fit_interp',__FILE__)
  DO m=1,nn
    i=jfine(m)
    IF(nrow(i)>=0)CYCLE
    nrow(i)=0
    DO n=1,nn
      IF(ABS(Vc(m,n))<drop_tol)CYCLE
      nrow(i)=nrow(i)+1
      rcols(nrow(i),i)=jcors(n)
      rvals(nrow(i),i)=Vc(m,n)
    END DO
  END DO
END DO
IF(ANY(nrow<0))CALL oft_abort('Unmapped fine DOF','hex_mg_fit_interp',__FILE__)
DEALLOCATE(jfine,jcors,ipiv,Vf,Vc,nodes)
!---Assemble CSR structure
ALLOCATE(kr(fe_fine%ne+1))
nnz=SUM(nrow)
kr(1)=1
DO i=1,fe_fine%ne
  kr(i+1)=kr(i)+nrow(i)
END DO
ALLOCATE(lc(nnz),vals(nnz))
DO i=1,fe_fine%ne
  lc(kr(i):kr(i+1)-1)=rcols(1:nrow(i),i)
  vals(kr(i):kr(i+1)-1)=rvals(1:nrow(i),i)
END DO
DEALLOCATE(rcols,rvals,nrow)
!---Build matrix
ALLOCATE(own(fe_fine%ne))
CALL hex_mg_owned(fe_fine,own)
CALL hex_mg_build_matrix(ML_rep,kr,lc,vals,own,mat,.FALSE.)
DEALLOCATE(kr,lc,vals,own)
DEBUG_STACK_POP
END SUBROUTINE hex_mg_fit_interp
END MODULE oft_fem_hex_mg
