#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! TokaMaker Pulse Optimization
    @authors John Lhota
    @date Nov 2026
    @ingroup doxy_oft_python
'''
import numpy as np
from tqdm import tqdm
import cvxopt as cx
import csv
from scipy.linalg import expm

def optimize_trajectories(mygs, lcfs, psi_lcfs, dt=0.1,
                          we=1, wDe=.1, wD2e=.1,
                          wu=1.E-2, wDu=1, wD2u=1):
    #==============================================================================
    # Mesh geometry (TokaMaker's plotting triangulation: mygs.r, mygs.lc, mygs.reg)
    #==============================================================================
    rn = mygs.r[:,:2]
    lc = mygs.lc
    cell_area = 0.5*np.abs((rn[lc[:,1],0]-rn[lc[:,0],0])*(rn[lc[:,2],1]-rn[lc[:,0],1])
                        - (rn[lc[:,2],0]-rn[lc[:,0],0])*(rn[lc[:,1],1]-rn[lc[:,0],1]))
    def cell_avg(nodal):
        return nodal[lc].mean(axis=1)
    ones = np.ones(mygs.np)

    n_eq = mygs.n_eq
    cond_dict = mygs._cond_dict
    coil_names = sorted(mygs.coil_sets, key=lambda name: mygs.coil_sets[name]['id'])
    ncoils = len(coil_names)
    npts = len(lcfs[0])

    def interp_at(values, pts):
        '''Interpolate a nodal field at points [n,2]'''
        field = mygs.get_field_eval('eval', values=values)
        return np.array([field.eval(pt)[0] for pt in pts])

    #==============================================================================
    # Coil flux maps: psi per 1 A in each coil's windings
    #==============================================================================
    print('Computing coil flux maps...')
    psi_coil = np.zeros((ncoils, mygs.np))
    for i, name in enumerate(coil_names):
        mygs.set_coil_currents({name: 1.0})
        psi_coil[i] = mygs.vac_solve().get_psi(False)
    mygs.set_coil_currents({})

    def coil_linkage(i, psi):
        '''2*pi * sum_subcoil nturns * <psi>_subcoil: flux linkage of coil i's windings'''
        tot = 0.0
        for sub in mygs.coil_sets[coil_names[i]]['sub_coils']:
            tot += sub.get('nturns',1.0)*mygs.compute_area_integral(psi, sub['reg_id'])/mygs.compute_area_integral(ones, sub['reg_id'])
        return 2.0*np.pi*tot

    Lmat = mygs.Lcoils.copy()      # per-winding coil inductances [H]
    L_check = np.array([[coil_linkage(i, psi_coil[j]) for j in range(ncoils)] for i in range(ncoils)])
    err = np.max(np.abs(L_check-Lmat))/np.max(np.abs(Lmat))
    print(f'  coil flux maps reproduce mygs.Lcoils to {err:.1e}')
    assert err < 1.E-3, 'coil flux maps do not reproduce mygs.Lcoils: check the turns/units convention'

    #==============================================================================
    # Vessel modes
    #==============================================================================
    nmodes = 10
    vv_tau, vv_psi = mygs.compute_wall_modes(nmodes=nmodes)
    vv_J = []
    vv_mask = np.zeros((lc.shape[0],), dtype=np.int32)

    for _, cond_reg in cond_dict.items():
        eta = cond_reg.get('eta',-1.0)
        if eta > 0:
            mask_tmp = (mygs.reg == cond_reg['reg_id'])
            vv_mask = np.logical_or(vv_mask, mask_tmp)

    for k in range(nmodes):
        # mask, J = mygs.get_conductor_source(-vv_psi[k]/vv_tau[k])   # Ohm's law current [A/m^2], cell-centred
        J = mygs.calc_delstar_curr(vv_psi[k])
        Jc = np.zeros(mygs.nc)
        for cell in range(mygs.nc):
            n1, n2, n3 = mygs.lc[cell]
            Jc[cell] += (J[n1] + J[n2] + J[n3]) / 3.0
            # Jreduced = np.zeros(mygs.nc)
            # Jreduced[n1] = J[n1]
            # Jreduced[n2] = J[n2]
            # Jreduced[n3] = J[n3]
            # Jc[cell] = mygs.compute_area_integral(Jreduced)
        scale = 1.0/mygs.compute_area_integral(Jc * vv_mask)
        vv_psi[k] *= scale
        vv_J.append(Jc*scale)
    vv_J = np.array(vv_J)
    vv_cell_idx = np.where(vv_mask)[0]
    Jv_area = vv_J[:, vv_cell_idx]*cell_area[vv_cell_idx]           # [nmodes, nvcells] A per cell

    nx = ncoils + nmodes

    #==============================================================================
    # Green's matrices for each slice's LCFS points: interpolated flux maps
    #==============================================================================
    print("Constructing Green's matrices...")
    C_list = []
    for j in range(n_eq):
        C_list.append(np.array([interp_at(psi_coil[i], lcfs[j]) for i in range(ncoils)]
                            + [interp_at(vv_psi[k], lcfs[j]) for k in range(nmodes)]).T)

    #==============================================================================
    # Inductances and resistances
    #==============================================================================
    print('Calculating inductances...')
    vv_psi_cell = np.array([cell_avg(vv_psi[k]) for k in range(nmodes)])
    M_vv_full = 2.0*np.pi*Jv_area @ vv_psi_cell[:, vv_cell_idx].T
    M_vv = np.diag(np.diag(M_vv_full))
    offdiag = np.max(np.abs(M_vv_full-M_vv))/np.max(np.diag(M_vv))
    print(f'  vessel mode L [uH]: {np.round(np.diag(M_vv)*1e6, 3)}  (max off-diagonal / max L = {offdiag:.1e})')

    # Coil-mode mutual from the vessel side, reusing the coil flux maps
    psi_coil_cell = np.array([cell_avg(psi_coil[i]) for i in range(ncoils)])
    M_cv = 2.0*np.pi*(psi_coil_cell[:, vv_cell_idx] @ Jv_area.T)    # [ncoils, nmodes]

    M_full = np.block([[Lmat, M_cv],[M_cv.T, M_vv]])

    R_coil = {}
    with open('./src/examples/TokaMaker/DIIID/toksys_d3d_resistances.csv', mode='r') as f:
        reader = csv.reader(f)
        _ = next(reader)
        _ = next(reader)
        for row in reader:
            if row[2] in mygs.coil_sets:
                R_coil[row[2]] = float(row[3])
    missing = [name for name in coil_names if name not in R_coil]
    if missing:
        raise ValueError(f'No resistance for coils {missing}')
    R_full = np.diag([R_coil[name] for name in coil_names] + list(np.diag(M_vv)/vv_tau))

    #==============================================================================
    # Plasma coupling: TokaMaker's plasma-coil mutuals, and 2*pi*int J_plasma psi_k dA for the modes
    #==============================================================================
    def plasma_terms(j):
        '''Plasma linkage Phi [nx] with every circuit, and plasma flux at slice j's points'''
        Ip_j = mygs.get_stats(eq_idx=j)['Ip']
        M_pc = mygs.get_coil_Lmat(eq_idx=j)[-1, :-1]                # per amp of plasma current
        Jp = mygs.calc_jtor_plasma(eq_idx=j)
        Phi_v = np.array([2.0*np.pi*mygs.compute_area_integral(Jp*vv_psi[k]) for k in range(nmodes)])
        Phi = np.concatenate([M_pc*Ip_j, Phi_v])
        Ic_eq = mygs.coil_dict2vec(mygs.get_coil_currents(eq_idx=j)[0])   # includes #VSC
        psi_pl_pts = interp_at(mygs.get_psi(False, eq_idx=j), lcfs[j]) - C_list[j][:, :ncoils] @ Ic_eq
        return Phi, psi_pl_pts, Ip_j
    #==============================================================================
    # Discrete-time model, solved exactly over each 50 ms step (the vessel modes decay in <= 12 ms).
    # The vessel starts with no current; the free variables are the initial coil currents and voltages.
    #   M dx/dt + R x = [I;0] V - dPhi/dt, solved exactly over each slice:
    #   x_{n+1} = Ad x_n + Bd V_{n+1} + w_{n+1},  Ad = exp(A dt), A = -M^-1 R
    #   x_n = Ad^n [Ic0;0] + sum_{j=1..n} Ad^(n-j) (Bd V_j + w_j)
    #==============================================================================
    A_ct = -np.linalg.solve(M_full, R_full)
    Ad = expm(A_ct*dt)
    Gam = np.linalg.solve(A_ct, Ad - np.eye(nx))                   # A^-1 (exp(A dt) - I)
    Bd = Gam @ np.linalg.solve(M_full, np.vstack([np.eye(ncoils), np.zeros((nmodes, ncoils))]))
    Pd = Gam @ np.linalg.inv(M_full)/dt                            # w_{n+1} = -Pd (Phi_{n+1} - Phi_n)
    nu = (n_eq-1)*ncoils                    # decision vector p = [Ic0, V_1 ... V_{n_eq-1}]
    npar = ncoils + nu
    Apow = [np.linalg.matrix_power(Ad, n) for n in range(n_eq)]
    Ebig = np.zeros((n_eq*nx, ncoils))
    Fbig = np.zeros((n_eq*nx, nu))
    Wbig = np.zeros((n_eq*nx, (n_eq-1)*nx))   # maps stacked w_1..w_{n_eq-1} to x
    for n in range(n_eq):
        Ebig[n*nx:(n+1)*nx] = Apow[n][:, :ncoils]
        for jj in range(1, n+1):
            Fbig[n*nx:(n+1)*nx, (jj-1)*ncoils:jj*ncoils] = Apow[n-jj] @ Bd
            Wbig[n*nx:(n+1)*nx, (jj-1)*nx:jj*nx] = Apow[n-jj]
    Chat = np.zeros((n_eq*npts, n_eq*nx))
    for n in range(n_eq):
        Chat[n*npts:(n+1)*npts, n*nx:(n+1)*nx] = C_list[n]
    Mq = Chat @ np.hstack([Ebig, Fbig])     # flux at all points per unit p

    #==============================================================================
    # Cost weights, in absolute units (flux in Wb/rad, voltage in V). TUNE THESE.
    #==============================================================================
    psi_scale = 1.E-3     # 1 mWb/rad of shape error ...
    V_scale = 100.0       # ... costs about as much as 100 V of coil voltage. TUNE.
    we, wDe, wD2e = we/psi_scale**2, wDe/psi_scale**2, wD2e/psi_scale**2
    wu, wDu, wD2u = wu/V_scale**2, wDu/V_scale**2, wD2u/V_scale**2

    def diff_ops(n):
        D1 = np.zeros((n-1, n)); D2 = np.zeros((n-2, n))
        for i in range(n-1):
            D1[i, i], D1[i, i+1] = -1.0, 1.0
        for i in range(n-2):
            D2[i, i], D2[i, i+1], D2[i, i+2] = 1.0, -2.0, 1.0
        return D1, D2
    # Shape-error smoothness along each LCFS (as in the original, with the D2 bug fixed)
    D1e, D2e = diff_ops(npts)
    He_blk = we*np.eye(npts) + wDe*D1e.T@D1e + wD2e*D2e.T@D2e
    He = np.kron(np.eye(n_eq), He_blk)
    # Voltage smoothness in time (V_n - V_{n-1}), per coil
    D1t, D2t = diff_ops(n_eq-1)
    Hu = (wu*np.eye(nu) + wDu*np.kron(D1t.T@D1t, np.eye(ncoils)) + wD2u*np.kron(D2t.T@D2t, np.eye(ncoils)))
    Tup = np.hstack([np.zeros((nu, ncoils)), np.eye(nu)])
    H0 = Tup.T @ Hu @ Tup + Mq.T @ He @ Mq

    # Limits: |I_coil| <= Imax at every slice, |V| <= Vmax
    Imax = 5.0E3
    Vmax = 300.0
    Sel_coil = np.kron(np.eye(n_eq), np.hstack([np.eye(ncoils), np.zeros((ncoils, nmodes))]))
    Gc = Sel_coil @ np.hstack([Ebig, Fbig])           # coil currents at all slices per unit p (w added below)
    Gv = np.hstack([np.zeros((nu, ncoils)), np.eye(nu)])

    #==============================================================================
    # Picard iteration
    #==============================================================================
    print('Optimizing...')
    Ip = np.zeros(n_eq)
    Vp = np.zeros(n_eq)
    psi_target = np.zeros(n_eq)
    density = np.append(np.linspace(1E19, 1E20, 5), [1E20] * 5)
    X = np.zeros((n_eq, nx))
    Vsol = np.zeros((n_eq, ncoils))
    Phi = np.zeros((n_eq, nx))
    d = np.zeros((n_eq, npts))

    def spitzer_resistivity(n,T):
        def log_lambda(n,T):
            return 24.0-np.log(np.sqrt(n/1.E6)/T)
        return 5.253E-5*log_lambda(n,T)/np.power(T,1.5)

    def te_from_p(p,n,te_edge=10.0,ti_frac=0.2):
        from OpenFUSIONToolkit.util import eC
        total_temp = p/(n*eC)
        Te = total_temp/(1.0+ti_frac)
        return Te + te_edge

    for it in tqdm(range(mygs.settings.maxits)):
        converged = mygs.multistep()
        if converged:
            break

        Phi = np.zeros((n_eq, nx))
        d = np.zeros((n_eq, npts))
        for j in range(n_eq):
            Ip[j] = mygs.get_stats(eq_idx=j)['Ip']
            psi_prof = np.linspace(0.0,1.0,100)
            _,_,_,pres,_ = mygs.get_profiles(psi_prof, eq_idx=j)
            Te = te_from_p(pres,density[j])
            eta_prof = spitzer_resistivity(density[j], Te)
            mygs.set_resistivity({'type': 'linterp', 'x': psi_prof, 'y': eta_prof}, eq_idx=j)
            Vp[j] = mygs.calc_loopvoltage(eq_idx=j) / (2.0 * np.pi)
            # Flux consumed through slice j (including slice j). TODO (from original): check sign and 0.0321
            cflux = np.trapezoid(Vp[:j+1], dx=dt)
            psi_target[j] = psi_lcfs - cflux
            # Plasma linkage with each circuit, and the plasma's own flux at the points, in absolute units
            Phi[j], psi_pl, _ = plasma_terms(j)
            d[j] = psi_target[j] - psi_pl

        # Plasma drive w_n = -Pd (Phi_n - Phi_{n-1}), n = 1..n_eq-1
        wvec = np.concatenate([-Pd @ (Phi[n]-Phi[n-1]) for n in range(1, n_eq)])
        x_free = Wbig @ wvec                                   # state response to the plasma alone
        dvec = d.flatten() - Chat @ x_free
        f = -Mq.T @ He @ dvec

        scale_factor = np.max(np.abs(H0))
        H = H0/scale_factor + 1e-9*np.eye(npar)
        fs = f/scale_factor
        G = np.vstack([Gc, -Gc, Gv, -Gv])
        xf_coil = Sel_coil @ x_free
        h = np.concatenate([Imax - xf_coil, Imax + xf_coil, Vmax*np.ones(nu), Vmax*np.ones(nu)])
        cx.solvers.options['show_progress'] = False
        sol = cx.solvers.qp(cx.matrix(H), cx.matrix(fs), cx.matrix(G), cx.matrix(h))
        if sol['status'] != 'optimal':
            raise RuntimeError(f'QP failed: {sol["status"]}')
        p = np.array(sol['x']).flatten()

        X = (np.hstack([Ebig, Fbig]) @ p + x_free).reshape(n_eq, nx)
        Vsol = np.vstack([np.zeros(ncoils), p[ncoils:].reshape(n_eq-1, ncoils)])

        # Feed the predicted coil currents back to each slice, and subtract the vessel's flux from the
        # flux targets (TokaMaker's equilibria contain no vessel current)
        for j in range(n_eq):
            reg_terms = [mygs.coil_reg_term({name: 1.0}, target=X[j, i], weight=1.0E2) for i, name in enumerate(coil_names)]
            reg_terms.append(mygs.coil_reg_term({'#VSC': 1.0},target=0.0,weight=1.E-2))
            mygs.set_coil_reg(reg_terms=reg_terms, eq_idx=j)
            psi_vv = C_list[j][:, ncoils:] @ X[j, ncoils:]
            mygs.set_flux_constraints(lcfs[j], targets=psi_target[j] - psi_vv, eq_idx=j)

    return Vsol, X