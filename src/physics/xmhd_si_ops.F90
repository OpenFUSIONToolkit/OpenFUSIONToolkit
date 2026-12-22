!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file xmhd_si_ops.F90
!
!> Shared parabolized MHD wave / semi-implicit force operator kernels for 3-D xMHD
!!
!! Implements quadrature-point coefficients, cell-local matrix assembly, flux-form
!! action evaluation, and local resistive attenuation for the parabolized Alfven
!! and acoustic wave operator used by both Block-Schur preconditioning (\f$ S_V \f$)
!! and semi-implicit (SI) velocity advance in \ref xmhd and \ref xmhd_lag.
!!
!! With complete perturbed induction \f$ \mathbf{Q}(\mathbf{v}) =
!! (\mathbf{B}_0 \cdot \nabla)\mathbf{v} - \mathbf{B}_0 (\nabla \cdot \mathbf{v})
!! - (\mathbf{v} \cdot \nabla)\mathbf{B}_0 \f$ (where `dB0(dir, comp)` =
!! \f$ \partial B_{0,\text{comp}} / \partial x_{\text{dir}} \f$), the principal
!! bilinear form (`full = .FALSE.`) is
!! \f[ a_{\text{SI}}(\mathbf{w}, \mathbf{v}) = \int_\Omega \left[
!!   c_A \, \mathbf{Q}(\mathbf{w}) \cdot \mathbf{Q}(\mathbf{v})
!!   + c_s \, \gamma_{\text{eff}} p_0 (\nabla \cdot \mathbf{w})(\nabla \cdot \mathbf{v})
!! \right] dV \f]
!! which is symmetric positive semidefinite for non-negative coefficients and
!! satisfies \f$ \mathbf{Q}(\alpha \mathbf{B}_0) = 0 \f$ identically for any
!! constant \f$ \alpha \f$ and divergence-free curved \f$ \mathbf{B}_0 \f$.
!! Setting `full = .TRUE.` adds the equilibrium current
!! (\f$ -c_A \, \mathbf{w} \cdot (\mathbf{J}_0 \times \mathbf{Q}(\mathbf{v})) \f$)
!! and pressure-gradient (\f$ +c_s (\nabla \cdot \mathbf{w})(\mathbf{v} \cdot \nabla p_0) \f$)
!! contributions of the full ideal MHD force operator.
!!
!! @authors Chris Hansen
!! @date April 2026
!! @ingroup doxy_oft_physics
!---------------------------------------------------------------------------------
MODULE xmhd_si_ops
USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_FINITE
USE oft_base
USE oft_la_base, ONLY: oft_local_mat
USE mhd_utils, ONLY: mu0
IMPLICIT NONE
#include "local.h"
PRIVATE
REAL(r8), PARAMETER, PUBLIC :: XMHD_DEF_LIN_RTOL = 1.d-14 !< Default relative linear solver tolerance for xMHD
PUBLIC :: xmhd_si_coeffs, xmhd_si_local, xmhd_si_flux, xmhd_sv_res_atten, xmhd_validate_si_ew
CONTAINS
!------------------------------------------------------------------------------
!> Validate semi-implicit, relative linear tolerance, and Eisenstat-Walker settings
!!
!! Checks finiteness and valid bounds on `xmhd_si`, `xmhd_si_sound`, `lin_rtol`,
!! and (when `ew_forcing` is enabled) `ew_gamma`, `ew_alpha`, `ew_eta0`,
!! `ew_eta_max`, plus the consistency requirement `lin_rtol <= ew_eta_max`.
!------------------------------------------------------------------------------
SUBROUTINE xmhd_validate_si_ew(xmhd_si,xmhd_si_sound,lin_rtol,ew_forcing, &
  ew_gamma,ew_alpha,ew_eta0,ew_eta_max,caller)
REAL(r8), INTENT(in) :: xmhd_si !< Magnetic semi-implicit scale factor
REAL(r8), INTENT(in) :: xmhd_si_sound !< Acoustic semi-implicit scale factor
REAL(r8), INTENT(in) :: lin_rtol !< Relative linear solver tolerance
LOGICAL, INTENT(in) :: ew_forcing !< Enable Eisenstat-Walker Choice 2 forcing?
REAL(r8), INTENT(in) :: ew_gamma !< EW scaling factor \f$ \gamma \in (0, 1] \f$
REAL(r8), INTENT(in) :: ew_alpha !< EW exponent \f$ \alpha \in (1, 2] \f$
REAL(r8), INTENT(in) :: ew_eta0 !< EW initial forcing term \f$ \eta_0 \in (0, 1) \f$
REAL(r8), INTENT(in) :: ew_eta_max !< EW maximum forcing term \f$ \eta_{\max} \in (0, 1) \f$
CHARACTER(LEN=*), INTENT(in) :: caller !< Calling subroutine name for error reporting
DEBUG_STACK_PUSH
IF((.NOT.IEEE_IS_FINITE(xmhd_si)).OR.(xmhd_si<0.d0))CALL oft_abort( &
  '"xmhd_si" must be finite and non-negative',caller,__FILE__)
IF((.NOT.IEEE_IS_FINITE(xmhd_si_sound)).OR.(xmhd_si_sound<0.d0))CALL oft_abort( &
  '"xmhd_si_sound" must be finite and non-negative',caller,__FILE__)
IF(.NOT.IEEE_IS_FINITE(lin_rtol))CALL oft_abort('"lin_rtol" must be finite', &
  caller,__FILE__)
IF(lin_rtol<0.d0)CALL oft_abort('"lin_rtol" must be non-negative', &
  caller,__FILE__)
IF(ew_forcing)THEN
  IF(.NOT.IEEE_IS_FINITE(ew_gamma))CALL oft_abort('"ew_gamma" must be finite', &
    caller,__FILE__)
  IF(ew_gamma<=0.d0.OR.ew_gamma>1.d0)CALL oft_abort('"ew_gamma" must be in (0, 1]', &
    caller,__FILE__)
  IF(.NOT.IEEE_IS_FINITE(ew_alpha))CALL oft_abort('"ew_alpha" must be finite', &
    caller,__FILE__)
  IF(ew_alpha<=1.d0.OR.ew_alpha>2.d0)CALL oft_abort('"ew_alpha" must be in (1, 2]', &
    caller,__FILE__)
  IF(.NOT.IEEE_IS_FINITE(ew_eta0))CALL oft_abort('"ew_eta0" must be finite', &
    caller,__FILE__)
  IF(ew_eta0<=0.d0.OR.ew_eta0>=1.d0)CALL oft_abort('"ew_eta0" must be in (0, 1)', &
    caller,__FILE__)
  IF(.NOT.IEEE_IS_FINITE(ew_eta_max))CALL oft_abort('"ew_eta_max" must be finite', &
    caller,__FILE__)
  IF(ew_eta_max<=0.d0.OR.ew_eta_max>=1.d0)CALL oft_abort('"ew_eta_max" must be in (0, 1)', &
    caller,__FILE__)
  IF(lin_rtol>ew_eta_max)CALL oft_abort('"lin_rtol" must not exceed "ew_eta_max" when EW forcing is enabled', &
    caller,__FILE__)
END IF
DEBUG_STACK_POP
END SUBROUTINE xmhd_validate_si_ew
!------------------------------------------------------------------------------
!> Compute local resistive attenuation factor for parabolized velocity Schur operator
!!
!! Scales down the parabolized magnetic wave coefficient in strongly resistive
!! cells using the cell inverse-metric trace (independent of polynomial order \f$ p \f$
!! for \f$ p \f$-MG consistency):
!! \f[ \alpha_{\text{res}} = \frac{1}{1 + \pi^2 \eta \Delta t_{\text{eff}} \sum_{k=1}^{n_c} |\nabla \xi_k|^2} \f]
!! where \f$ n_c = 3 \f$ for hexahedra and \f$ n_c = 4 \f$ for tetrahedra. This avoids
!! over-stiffening \f$ S_V \f$ in high-contrast resistive edge layers on stretched meshes.
!!
!! @result Attenuation factor in \f$ (0, 1] \f$
!------------------------------------------------------------------------------
PURE FUNCTION xmhd_sv_res_atten(eta_loc,dt_val,goptmp,cell_np) RESULT(atten)
REAL(r8), INTENT(in) :: eta_loc !< Local resistivity [m^2/s]
REAL(r8), INTENT(in) :: dt_val !< Effective time-step factor \f$ \theta \Delta t \f$ [s]
REAL(r8), INTENT(in) :: goptmp(:,:) !< Cell inverse Jacobian columns (3, 3 or 4)
INTEGER(i4), INTENT(in) :: cell_np !< Number of cell vertices (8 for hex, 4 for tet)
REAL(r8) :: atten
INTEGER(i4) :: nc
REAL(r8) :: denom
IF((eta_loc<=0.d0).OR.(dt_val<=0.d0))THEN
  atten=1.d0
  RETURN
END IF
IF(cell_np==8)THEN
  nc=3
ELSE
  nc=4
END IF
denom=1.d0+(pi**2)*eta_loc*dt_val*SUM(goptmp(1:3,1:nc)**2)
atten=1.d0/denom
END FUNCTION xmhd_sv_res_atten
!------------------------------------------------------------------------------
!> Compute quadrature-point coefficients for the parabolized MHD wave / SI operator
!!
!! Computes the magnetic (\f$ c_A \f$) and acoustic (\f$ c_s \f$) prefactors, the
!! non-negative clamped effective background pressure
!! \f$ \gamma_{\text{eff}} p_0 = \max(0, \gamma_{\text{eff}} n_{\text{ref}} k_B (T_i + T_e)) \f$,
!! and the equilibrium pressure gradient contribution \f$ \nabla p_0 \f$ (for `full = .TRUE.`).
!------------------------------------------------------------------------------
PURE SUBROUTINE xmhd_si_coeffs(n_ref,ti_ref,te_ref,dN,dTi,dTe,jcb,adv_b,adv_den,adv_temp, &
  m_ion,temp_gamma,k_boltz,dt_val,det,s_alfven,s_sound,ca,cs,gp0,dp0)
REAL(r8), INTENT(in) :: n_ref !< Reference density [m^-3]
REAL(r8), INTENT(in) :: ti_ref !< Reference ion temperature [eV] (or single-fluid T)
REAL(r8), INTENT(in) :: te_ref !< Reference electron temperature [eV] (scaled Te in 1T or Te in 2T)
REAL(r8), INTENT(in) :: dN(3) !< Reference density gradient
REAL(r8), INTENT(in) :: dTi(3) !< Reference ion temperature gradient
REAL(r8), INTENT(in) :: dTe(3) !< Reference electron temperature gradient
LOGICAL, INTENT(in) :: jcb !< Include JxB force?
LOGICAL, INTENT(in) :: adv_b !< Advance magnetic field?
LOGICAL, INTENT(in) :: adv_den !< Advance density?
LOGICAL, INTENT(in) :: adv_temp !< Advance temperature?
REAL(r8), INTENT(in) :: m_ion !< Ion mass [kg]
REAL(r8), INTENT(in) :: temp_gamma !< Ratio of specific heats \f$ \gamma \f$
REAL(r8), INTENT(in) :: k_boltz !< Boltzmann constant [J/eV]
REAL(r8), INTENT(in) :: dt_val !< Effective time-step factor \f$ \theta \Delta t \f$ [s]
REAL(r8), INTENT(in) :: det !< Quadrature weight times Jacobian determinant
REAL(r8), INTENT(in) :: s_alfven !< Dimensionless scaling on magnetic wave term
REAL(r8), INTENT(in) :: s_sound !< Dimensionless scaling on acoustic wave term
REAL(r8), INTENT(out) :: ca !< Magnetic wave quadrature prefactor
REAL(r8), INTENT(out) :: cs !< Acoustic wave quadrature prefactor
REAL(r8), INTENT(out) :: gp0 !< Clamped effective background pressure \f$ \max(0, \gamma_{\text{eff}} p_0) \f$
REAL(r8), INTENT(out) :: dp0(3) !< Equilibrium pressure gradient contribution \f$ \nabla p_0 \f$
REAL(r8) :: gam_eff,rho_inv
ca=0.d0
cs=0.d0
gp0=0.d0
dp0=0.d0
IF((n_ref<=0.d0).OR.(m_ion<=0.d0).OR.(dt_val<=0.d0).OR.(det<=0.d0))RETURN
rho_inv=1.d0/(n_ref*m_ion)
IF(jcb.AND.adv_b.AND.(s_alfven>0.d0))THEN
  ca=s_alfven*(dt_val**2)*det*rho_inv/mu0
END IF
IF((adv_den.OR.adv_temp).AND.(s_sound>0.d0))THEN
  gam_eff=0.d0
  IF(adv_den)gam_eff=gam_eff+1.d0
  IF(adv_temp)gam_eff=gam_eff+(temp_gamma-1.d0)
  cs=s_sound*(dt_val**2)*det*rho_inv
  gp0=MAX(0.d0,gam_eff*n_ref*k_boltz*(ti_ref+te_ref))
  IF(adv_den)dp0=dp0+dN*k_boltz*(ti_ref+te_ref)
  IF(adv_temp)dp0=dp0+n_ref*k_boltz*(dTi+dTe)
END IF
END SUBROUTINE xmhd_si_coeffs
!------------------------------------------------------------------------------
!> Accumulate cell-local parabolized MHD wave / SI operator matrix entries
!!
!! Adds the quadrature-point contribution to the 3x3 velocity block
!! `mtmp(roff+1:roff+3, coff+1:coff+3)`. Uses complete perturbed induction
!! \f$ \mathbf{Q}(\mathbf{v}) = (\mathbf{B}_0 \cdot \nabla)\mathbf{v}
!! - \mathbf{B}_0 (\nabla \cdot \mathbf{v}) - (\mathbf{v} \cdot \nabla)\mathbf{B}_0 \f$
!! with `dB0(dir, comp)` = \f$ \partial B_{0,\text{comp}} / \partial x_{\text{dir}} \f$.
!! When `full = .FALSE.`, the resulting block is symmetric positive semidefinite
!! for \f$ c_A \ge 0 \f$, \f$ c_s \gamma_{\text{eff}} p_0 \ge 0 \f$.
!------------------------------------------------------------------------------
SUBROUTINE xmhd_si_local(nce,rop,gop,gopt,B0,dB0,J0,ca,cs,gp0,dp0,full,mtmp,row_offset,col_offset)
INTEGER(i4), INTENT(in) :: nce !< Number of Lagrange basis functions per cell
REAL(r8), INTENT(in) :: rop(:) !< Scalar Lagrange basis values [nce]
REAL(r8), INTENT(in) :: gop(:,:) !< Scalar Lagrange basis gradients (3, nce): `gop(dir, j)`
REAL(r8), INTENT(in) :: gopt(:,:) !< Transposed basis gradients (nce, 3): `gopt(j, dir)`
REAL(r8), INTENT(in) :: B0(3) !< Background magnetic field \f$ \mathbf{B}_0 \f$
REAL(r8), INTENT(in) :: dB0(3,3) !< Background magnetic gradient `dB0(dir, comp)` = \f$ \partial B_{0,\text{comp}} / \partial x_{\text{dir}} \f$
REAL(r8), INTENT(in) :: J0(3) !< Background normalized current \f$ \mathbf{J}_0 = \nabla \times \mathbf{B}_0 \f$
REAL(r8), INTENT(in) :: ca !< Magnetic wave quadrature prefactor
REAL(r8), INTENT(in) :: cs !< Acoustic wave quadrature prefactor
REAL(r8), INTENT(in) :: gp0 !< Clamped effective background pressure \f$ \gamma_{\text{eff}} p_0 \ge 0 \f$
REAL(r8), INTENT(in) :: dp0(3) !< Equilibrium pressure gradient \f$ \nabla p_0 \f$
LOGICAL, INTENT(in) :: full !< Include equilibrium current and pressure-gradient terms?
TYPE(oft_local_mat), INTENT(inout) :: mtmp(:,:) !< Composite local element matrix
INTEGER(i4), OPTIONAL, INTENT(in) :: row_offset !< Row block offset minus one (default 0)
INTEGER(i4), OPTIONAL, INTENT(in) :: col_offset !< Column block offset minus one (default 0)
INTEGER(i4) :: roff,coff,jr,jc,vj,vm
REAL(r8) :: bg_r(nce),bg_c,qc(3),ca_qc(3),div_c,f_c(3)
IF((ca<=0.d0).AND.(cs<=0.d0))RETURN
roff=0
coff=0
IF(PRESENT(row_offset))roff=row_offset
IF(PRESENT(col_offset))coff=col_offset
IF(ca>0.d0)THEN
  DO jr=1,nce
    bg_r(jr)=B0(1)*gopt(jr,1)+B0(2)*gopt(jr,2)+B0(3)*gopt(jr,3)
  END DO
ELSE
  bg_r=0.d0
END IF
DO jc=1,nce
  bg_c=bg_r(jc)
  DO vm=1,3
    IF(ca>0.d0)THEN
      qc=-B0*gop(vm,jc)-rop(jc)*dB0(vm,:)
      qc(vm)=qc(vm)+bg_c
      ca_qc=ca*qc
      div_c=-ca*DOT_PRODUCT(B0,qc)
      f_c=-ca*MATMUL(dB0,qc)
      IF(full)f_c=f_c-ca*cross_product(J0,qc)
    ELSE
      ca_qc=0.d0
      div_c=0.d0
      f_c=0.d0
    END IF
    IF(cs>0.d0)THEN
      div_c=div_c+cs*gp0*gop(vm,jc)
      IF(full)div_c=div_c+cs*rop(jc)*dp0(vm)
    END IF
    DO vj=1,3
      !$omp simd
      DO jr=1,nce
        mtmp(roff+vj,coff+vm)%m(jr,jc)=mtmp(roff+vj,coff+vm)%m(jr,jc) &
          +bg_r(jr)*ca_qc(vj)+gopt(jr,vj)*div_c+rop(jr)*f_c(vj)
      END DO
    END DO
  END DO
END DO
END SUBROUTINE xmhd_si_local
!------------------------------------------------------------------------------
!> Evaluate quadrature-point vector and flux contributions of the SI operator
!!
!! Given velocity \f$ \mathbf{V} \f$ and gradient `dV(dir, comp)` =
!! \f$ \partial V_{\text{comp}} / \partial x_{\text{dir}} \f$, computes `fvec(3)`
!! and `fmat(3,3)` such that for test function \f$ \phi_{jr} \hat{\mathbf{e}}_{vj} \f$,
!! \f[ r_{vj,jr} = \phi_{jr} \, f_{\text{vec}}(vj) + \sum_{d=1}^3 (\partial_d \phi_{jr}) \, f_{\text{mat}}(d, vj) \f]
!! matches the matrix action of @ref xmhd_si_ops::xmhd_si_local "xmhd_si_local".
!------------------------------------------------------------------------------
PURE SUBROUTINE xmhd_si_flux(V,dV,B0,dB0,J0,ca,cs,gp0,dp0,full,fvec,fmat)
REAL(r8), INTENT(in) :: V(3) !< Velocity vector \f$ \mathbf{V} \f$
REAL(r8), INTENT(in) :: dV(3,3) !< Velocity gradient `dV(dir, comp)` = \f$ \partial V_{\text{comp}} / \partial x_{\text{dir}} \f$
REAL(r8), INTENT(in) :: B0(3) !< Background magnetic field \f$ \mathbf{B}_0 \f$
REAL(r8), INTENT(in) :: dB0(3,3) !< Background magnetic gradient `dB0(dir, comp)` = \f$ \partial B_{0,\text{comp}} / \partial x_{\text{dir}} \f$
REAL(r8), INTENT(in) :: J0(3) !< Background normalized current \f$ \mathbf{J}_0 = \nabla \times \mathbf{B}_0 \f$
REAL(r8), INTENT(in) :: ca !< Magnetic wave quadrature prefactor
REAL(r8), INTENT(in) :: cs !< Acoustic wave quadrature prefactor
REAL(r8), INTENT(in) :: gp0 !< Clamped effective background pressure \f$ \gamma_{\text{eff}} p_0 \ge 0 \f$
REAL(r8), INTENT(in) :: dp0(3) !< Equilibrium pressure gradient \f$ \nabla p_0 \f$
LOGICAL, INTENT(in) :: full !< Include equilibrium current and pressure-gradient terms?
REAL(r8), INTENT(out) :: fvec(3) !< Quadrature test-value vector contribution
REAL(r8), INTENT(out) :: fmat(3,3) !< Quadrature test-gradient flux contribution `fmat(dir, comp)`
INTEGER(i4) :: vj
REAL(r8) :: divv,si_q(3),div_term
fvec=0.d0
fmat=0.d0
IF((ca<=0.d0).AND.(cs<=0.d0))RETURN
divv=dV(1,1)+dV(2,2)+dV(3,3)
div_term=0.d0
IF(ca>0.d0)THEN
  si_q=MATMUL(B0,dV)-B0*divv-MATMUL(V,dB0)
  DO vj=1,3
    fmat(:,vj)=ca*B0(:)*si_q(vj)
  END DO
  div_term=div_term-ca*DOT_PRODUCT(B0,si_q)
  fvec=fvec-ca*MATMUL(dB0,si_q)
  IF(full)fvec=fvec-ca*cross_product(J0,si_q)
END IF
IF(cs>0.d0)THEN
  div_term=div_term+cs*gp0*divv
  IF(full)div_term=div_term+cs*DOT_PRODUCT(V,dp0)
END IF
DO vj=1,3
  fmat(vj,vj)=fmat(vj,vj)+div_term
END DO
END SUBROUTINE xmhd_si_flux
END MODULE xmhd_si_ops
