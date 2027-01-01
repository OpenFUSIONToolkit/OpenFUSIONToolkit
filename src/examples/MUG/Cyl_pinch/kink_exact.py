#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Compute the ideal MHD growth rate of the m/n external kink in the flat-current screw pinch without the
# large aspect ratio (k*a << 1) and low beta approximations of Shafranov's model. This is used by
# create_eq.py to set the reference growth rate for the MUG_cyl_pinch example, and can also be run directly.
#
# The plasma (r < a) has uniform B_z, current density and mass density, with the pressure
# p = B_theta(a)^2/mu0*(1-r^2/a^2) required for force balance, and is surrounded by a vacuum
# (a < r < b) and a perfectly conducting wall at r = b. The linearized ideal MHD equation of motion,
# rho*gamma^2*xi = F(xi), is solved for all three components of the displacement on a Chebyshev grid in
# the plasma, with the perturbed total pressure at r = a matched to the vacuum solution, which is written
# using modified Bessel functions. The ratio of specific heats can be chosen; for the MUG example, which
# advances the temperature with fixed density, the perturbed pressure follows an effective ratio of
# 2/3 (= gamma - 1).
#
# Usage: python kink_exact.py [--qa 1.6] [--R0 0.5] [--Bz 0.8]
#------------------------------------------------------------------------------
import argparse
import numpy as np
from scipy import linalg, special

mu0 = np.pi*4.E-7
proton_mass = 1.672621777E-27


def cheb(N):
    '''Chebyshev differentiation matrix and points on [-1,1] (Trefethen, Spectral Methods in MATLAB)'''
    x = np.cos(np.pi*np.arange(N+1)/N)
    c = np.hstack([2, np.ones(N-1), 2])*(-1)**np.arange(N+1)
    X = np.tile(x, (N+1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1/c)/(dX + np.eye(N+1))
    D = D - np.diag(D.sum(axis=1))
    return D, x


def growth_rate_norm(qa, ka, m=2, n=1, bw=2.0, Gam=2./3., N=60, r0=1.E-3):
    '''Squared growth rate in units of (V_A/a)^2, where a is the plasma radius and V_A uses B_z
    (multiply the square root by n/ka to get gamma*tau_A, with tau_A = R0/V_A)

    Lengths are normalized by a, B by B_z (mu0=1) and density by rho, so ka = n*a/R0 and bw = b/a.
    The displacement is xi(r)*exp(i*(m*theta + k*z)) with k = -n/R0, so that the mode is resonant
    where q = m/n. Regularity at the axis is approximated by xi_r(r0) = 0 for a small r0.
    '''
    k = -ka
    B1 = ka/(qa*n)  # B_theta(a)/B_z = k*a/q_a
    D, x = cheb(N)
    r = r0 + (1.0-r0)*(x+1)/2  # r[0] = 1 (plasma edge), r[-1] = r0
    D = D*2/(1.0-r0)
    npt = N+1
    Id = np.eye(npt)
    Z0 = np.zeros((npt, npt))
    R = np.diag(r)
    Ri = np.diag(1/r)
    dg = np.diag
    im = 1j*m
    ik = 1j*k
    zero = np.zeros(npt)
    Beq = [zero, B1*r, np.ones(npt)]
    Jeq = [zero, zero, 2*B1*np.ones(npt)]
    p = B1**2*(1-r**2)
    dp = -2*B1**2*r

    def curl(A):
        return [im*Ri@A[2] - ik*A[1], ik*A[0] - D@A[2], Ri@D@R@A[1] - im*Ri@A[0]]

    def cross_eq_left(Aeq, Bop):
        return [dg(Aeq[1])@Bop[2] - dg(Aeq[2])@Bop[1], dg(Aeq[2])@Bop[0] - dg(Aeq[0])@Bop[2],
                dg(Aeq[0])@Bop[1] - dg(Aeq[1])@Bop[0]]

    def cross_eq_right(Aop, Beq):
        return [dg(Beq[2])@Aop[1] - dg(Beq[1])@Aop[2], dg(Beq[0])@Aop[2] - dg(Beq[2])@Aop[0],
                dg(Beq[1])@Aop[0] - dg(Beq[0])@Aop[1]]

    # Operators selecting the components of xi from the state vector [xi_r, xi_theta, xi_z]
    Xi = [np.hstack([Id, Z0, Z0]), np.hstack([Z0, Id, Z0]), np.hstack([Z0, Z0, Id])]
    Q = curl(cross_eq_right(Xi, Beq))  # Perturbed field
    divxi = Ri@D@R@Xi[0] + im*Ri@Xi[1] + ik*Xi[2]
    p1 = -dg(dp)@Xi[0] - Gam*dg(p)@divxi  # Perturbed pressure
    JxQ = cross_eq_left(Jeq, Q)
    cQxB = cross_eq_right(curl(Q), Beq)
    gp1 = [D@p1, im*Ri@p1, ik*p1]
    A = np.vstack([JxQ[i] + cQxB[i] - gp1[i] for i in range(3)])
    M = np.eye(3*npt)
    # Regularity near the axis
    A[npt-1, :] = Xi[0][npt-1, :]
    M[npt-1, :] = 0.0
    # Total (Lagrangian) pressure balance with the vacuum at r = a (p(a) = 0)
    Fa = m*B1 + k
    kk = abs(k)
    kb = kk*bw
    phi = special.iv(m, kk)*special.kvp(m, kb) - special.kv(m, kk)*special.ivp(m, kb)
    dphi = kk*(special.ivp(m, kk)*special.kvp(m, kb) - special.kvp(m, kk)*special.ivp(m, kb))
    P_in = dg(Beq[1])@Q[1] + dg(Beq[2])@Q[2] + B1**2*Xi[0]
    P_out = -Fa**2*(phi/dphi)*Xi[0] - B1**2*Xi[0]
    A[0, :] = (P_in - P_out)[0, :]
    M[0, :] = 0.0
    w = linalg.eigvals(A, M)
    w = w[np.isfinite(w)]
    w = w[np.abs(w.imag) < 1.E-6*np.maximum(1.0, np.abs(w.real))]
    return w.real.max()


def shafranov_norm(qa, m=2, n=1, bw=2.0):
    '''Shafranov's large aspect ratio, low beta result for (gamma*tau_A)^2'''
    alpha = bw**(-2*m)
    delta = m - n*qa
    return 2*delta*(1-delta/(1-alpha))/qa**2


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Exact flat-current external kink growth rate")
    parser.add_argument("--qa", type=float, default=1.6, help="Edge safety factor")
    parser.add_argument("--m", type=int, default=2, help="Poloidal mode number")
    parser.add_argument("--n", type=int, default=1, help="Axial mode number (k = n/R0)")
    parser.add_argument("--a", type=float, default=0.1, help="Plasma radius [m]")
    parser.add_argument("--b", type=float, default=0.2, help="Conducting wall radius [m]")
    parser.add_argument("--R0", type=float, default=0.5, help="Equivalent major radius, L/(2*pi) [m]")
    parser.add_argument("--Bz", type=float, default=0.8, help="Axial magnetic field [T]")
    parser.add_argument("--n0", type=float, default=1.E20, help="Plasma density [m^-3]")
    parser.add_argument("--mu_ion", type=float, default=2.0, help="Ion mass [amu]")
    parser.add_argument("--gamma_ad", type=float, default=2./3., help="Ratio of specific heats for perturbed pressure")
    parser.add_argument("--N", type=int, default=60, help="Number of Chebyshev intervals")
    args = parser.parse_args()

    ka = args.n*args.a/args.R0
    V_A = args.Bz/np.sqrt(mu0*args.n0*args.mu_ion*proton_mass)
    tau_A = args.R0/V_A
    g2_shaf = shafranov_norm(args.qa, args.m, args.n, args.b/args.a)
    g2 = growth_rate_norm(args.qa, ka, args.m, args.n, args.b/args.a, args.gamma_ad, args.N)
    print("Flat-current external kink (m={0}, n={1}, q_a={2:.3f}, b/a={3:.3f})".format(args.m, args.n, args.qa, args.b/args.a))
    print("  k*a = {0:.4f}, beta(0) = {1:.4f}, tau_A = {2:.4E} [s]".format(ka, 2*(ka/(args.n*args.qa))**2, tau_A))
    if g2_shaf > 0.0:
        print("  Shafranov (k*a << 1, low beta): gamma*tau_A = {0:.4f}, gamma = {1:.4E} [1/s]".format(
            np.sqrt(g2_shaf), np.sqrt(g2_shaf)/tau_A))
    if g2 > 0.0:
        gam_tau = args.n*np.sqrt(g2)/ka  # (V_A/a) -> (V_A/R0), with R0/a = n/(k*a)
        print("  Ideal MHD (finite k*a, beta):  gamma*tau_A = {0:.4f}, gamma = {1:.4E} [1/s]".format(
            gam_tau, gam_tau/tau_A))
    else:
        print("  Ideal MHD (finite k*a, beta):  mode is stable")
