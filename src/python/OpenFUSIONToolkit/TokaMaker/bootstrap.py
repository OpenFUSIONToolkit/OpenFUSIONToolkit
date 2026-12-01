#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''! Solvers and helper functions for TokaMaker bootstrap current functionality

@authors Daniel Burgess
@date January 2026
@ingroup doxy_oft_python
'''
import numpy
from warnings import warn
from ._interface import *
from OpenFUSIONToolkit.TokaMaker.util import get_jphi_from_GS, get_dIdA_from_jphi

def parameterize_edge_jbs(psi, amp, center, width, offset, sk, y_sep=0.0, blend_width=0.03, tail_alpha=1.5):
    r'''! Generate parameterized edge bootstrap current profile with tunable concave fall-off

    @param psi Normalized poloidal flux profile \f$\hat{\psi}\f$
    @param amp Amplitude of edge skewed Gaussian spike
    @param center Center location of edge skewed Gaussian spike
    @param width Width of edge skewed Gaussian spike
    @param offset Height of core flat profile
    @param sk Skewness parameter of Gaussian
    @param y_sep Value at separatrix (\f$\hat{\psi}=1\f$) for profile
    @param blend_width Blending width for smooth transition in \f$\hat{\psi}\f$
    @param tail_alpha Controls right-side fall-off shape (1.0 = cosine, >1.0 = concave)
    @result Parameterized bootstrap current profile as array over \f$\hat{\psi}\f$
    '''
    from scipy.optimize import root_scalar
    from scipy.stats import skewnorm

    def generate_baseline_prof(psi, amp, center, width, offset, sk, y_sep, blend_width, tail_alpha):
        # --- 1. Find Exact Peak of Underlying Skew Gaussian ---
        def raw_shape(x):
            return skewnorm.pdf(x, sk, loc=center, scale=width)

        # Fine grid scan for precision
        x_grid = numpy.linspace(max(0, center - 3*width), min(1, center + 3*width), 10000)
        y_grid = raw_shape(x_grid)
        idx_peak = numpy.argmax(y_grid)
        val_peak_raw = y_grid[idx_peak]
        x_peak = x_grid[idx_peak]

        # --- 2. Calculate Internal Amplitude & Left Side ---

        # Smoothing factor for the blend
        k_smooth = (amp / width) * (blend_width / 4.0)
        if k_smooth < 1e-5:
            k_smooth = 1e-5

        # Case A: Standard Spike (Amp > Offset)
        if amp > offset:
            # Solve for internal_amp to compensate for SoftMax boost
            diff = amp - offset
            if diff > 1e-10:
                argument = 1.0 - numpy.exp((offset - amp) / k_smooth)
                if argument <= 0:
                    argument = 1e-16
                internal_amp = amp + k_smooth * numpy.log(argument)
            else:
                internal_amp = amp

            spike_profile = raw_shape(psi) / val_peak_raw * internal_amp
            profile_left = k_smooth * numpy.logaddexp(offset / k_smooth, spike_profile / k_smooth)
            stitch_height = amp

        # Case B: Dominant Offset
        else:
            profile_left = numpy.full_like(psi, offset)
            stitch_height = offset

        # --- 3. Construct Right Side (Powered Cosine) ---
        # Model: y = stitch_height * cos(omega * (x - x_peak)) ^ tail_alpha

        dist_to_edge = 1.0 - x_peak
        if dist_to_edge < 1e-5:
            dist_to_edge = 1e-5

        # Determine omega to hit y_sep exactly
        # y_sep = H * cos(w * L)^alpha  =>  (y_sep/H)^(1/alpha) = cos(w * L)

        # Safety: Base for power must be positive
        # If y_sep > stitch_height, we use Cosh instead of Cos

        if y_sep < stitch_height:
            # Cosine Decay
            # Calculate target cosine value (inverse power)
            target_cos = (y_sep / stitch_height) ** (1.0 / tail_alpha)
            # Clip to valid domain for arccos [-1, 1]
            target_cos = numpy.clip(target_cos, -1.0, 1.0)

            omega = numpy.arccos(target_cos) / dist_to_edge

            # Calculate profile
            # We must protect the cosine argument so it doesn't go negative before power
            # (though strictly defined, it stays in [0, pi/2] for this range)
            arg = omega * (psi - x_peak)
            base_cos = numpy.cos(arg)
            # Ensure positive base for float power
            base_cos = numpy.maximum(base_cos, 0)

            profile_right = stitch_height * (base_cos ** tail_alpha)

        else:
            # Cosh Rise (Rare)
            target_cosh = (y_sep / stitch_height) ** (1.0 / tail_alpha)
            omega = numpy.arccosh(target_cosh) / dist_to_edge
            profile_right = stitch_height * (numpy.cosh(omega * (psi - x_peak)) ** tail_alpha)

        # --- 4. Stitching ---
        temp_profile = numpy.where(psi <= x_peak, profile_left, profile_right)

        if y_sep >= 0:
            temp_profile = numpy.maximum(temp_profile, 0)
        return temp_profile

    def objective_function(alpha, psi, amp, center, width, offset, sk, y_sep, blend_width, tail_alpha):
        r'''! Compute difference between integrated profile and \f$I_p^{target}\f$

        @param alpha Scaling factor to solve for
        @param psi Normalized poloidal flux profile \f$\hat{\psi}\f$
        @param amp Amplitude of edge spike
        @param center Center of edge spike
        @param width Width of edge spike
        @param offset Core offset
        @param sk Skewness parameter
        @param y_sep Value at separatrix
        @param blend_width Blending width
        @param tail_alpha Right-side fall-off shape
        @result Difference between computed and target offset
        '''
        temp_profile = generate_baseline_prof(psi, amp, center, width, alpha*offset, sk, y_sep, blend_width, tail_alpha)
        return temp_profile[0] - offset

    if offset == 0.0:
        final_profile = generate_baseline_prof(psi, amp, center, width, -1e10, sk, y_sep, blend_width, tail_alpha)
    else:
        # Find scalar "alpha" that solves
        result = root_scalar(objective_function,
                                args=(psi, amp, center, width, offset, sk, y_sep, blend_width, tail_alpha),
                                bracket=[-1e+10, 10*amp],
                                method='brentq',
                                rtol=1e-6)

        # Extract the solution
        a_optimal = result.root

        final_profile = generate_baseline_prof(psi, amp, center, width, a_optimal*offset, sk, y_sep, blend_width, tail_alpha)

    # find correct offset to match user input value
    return final_profile

def parameterize_edge_jBS(*args, **kwargs):
    r'''! Deprecated alias of @ref parameterize_edge_jbs'''
    warn("parameterize_edge_jBS is deprecated, use parameterize_edge_jbs", DeprecationWarning, stacklevel=2)
    return parameterize_edge_jbs(*args, **kwargs)

def Hmode_profiles(edge=0.08, ped=0.4, core=2.5, rgrid=201, expin=1.5, expout=1.5, widthp=0.04, xphalf=None):
    r'''! This function generates H-mode density and temperature profiles evenly
    spaced in your favorite radial coordinate. Copied from https://omfit.io/_modules/omfit_classes/utils_fusion.html

    @param edge Separatrix height (float)
    @param ped Pedestal height (float)
    @param core On-axis profile height (float)
    @param rgrid Number of radial grid points (int)
    @param expin Inner core exponent for H-mode pedestal profile (float)
    @param expout Outer core exponent for H-mode pedestal profile (float)
    @param widthp Width of pedestal (float)
    @param xphalf Position of tanh (float, optional)
    @result H-mode profile array over radial grid
    '''

    w_E1 = 0.5 * widthp  # width as defined in eped
    if xphalf is None:
        xphalf = 1.0 - w_E1

    xped = xphalf - w_E1

    pconst = 1.0 - numpy.tanh((1.0 - xphalf) / w_E1)
    a_t = 2.0 * (ped - edge) / (1.0 + numpy.tanh(1.0) - pconst)

    coretanh = 0.5 * a_t * (1.0 - numpy.tanh(-xphalf / w_E1) - pconst) + edge

    xpsi = numpy.linspace(0, 1, rgrid)
    ones = numpy.ones(rgrid)

    val = 0.5 * a_t * (1.0 - numpy.tanh((xpsi - xphalf) / w_E1) - pconst) + edge * ones

    xtoped = xpsi / xped
    for i in range(0, rgrid):
        if xtoped[i] ** expin < 1.0:
            val[i] = val[i] + (core - coretanh) * (1.0 - xtoped[i] ** expin) ** expout

    return val

def analyze_bootstrap_edge_spike(psi_N, jphi_bs, diagnostic_plots=False):
    r'''! Analyze bootstrap edge spike location, width, and height

    @param psi_N Normalized poloidal flux profile \f$\hat{\psi}\f$
    @param jphi_bs Bootstrap current profile \f$j_{\phi,BS}(\hat{\psi})\f$ [A/m^2]
    @param diagnostic_plots If True, plot diagnostic figures
    @result Dictionary with spike properties and parameterized spike model
    '''

    from scipy.signal import find_peaks, peak_widths
    from scipy.optimize import curve_fit
    import matplotlib.pyplot as plt

    # Focus on the edge region (psi_N > 0.7)
    edge_mask = psi_N >= 0.7
    psi_edge = psi_N[edge_mask]
    j_edge = jphi_bs[edge_mask]

    def _no_edge_spike_result(reason):
        # No isolable edge spike was found. Fall back to the un-isolated
        # bootstrap profile (identical to the isolate_edge_jbs=False path)
        # rather than returning None, which would break the documented dict
        # contract and crash subscripting callers (res['masked_spike']).
        warn(reason + "; using bootstrap profile without edge isolation",
             RuntimeWarning, stacklevel=2)
        j_full = numpy.array(jphi_bs, dtype=float)
        return {
            'sigma': 0.0,
            'background': 0.0,
            'gaussian_params': None,
            'parameterized_spike': j_full,
            'masked_spike': j_full.copy(),
        }

    # Guard an empty edge slice (psi_N may not reach the edge region)
    if j_edge.size == 0:
        return _no_edge_spike_result("No edge region (psi_N >= 0.7) in profile")

    # Find edge peak (prominence filter rejects noise oscillations)
    j_edge_max = numpy.max(j_edge)
    min_prominence = 0.05 * j_edge_max if j_edge_max > 0 else 0.0
    peaks, properties = find_peaks(j_edge, height=0., prominence=min_prominence)

    if len(peaks) == 0:
        return _no_edge_spike_result("No clear peak found in the edge region")

    # Tallest peak in the far edge (psi_N > 0.85), else the rightmost
    far_edge = psi_edge[peaks] > 0.85
    if numpy.any(far_edge):
        far_peaks = peaks[far_edge]
        peak_idx = far_peaks[numpy.argmax(j_edge[far_peaks])]
    else:
        peak_idx = peaks[numpy.argmax(psi_edge[peaks])]
    peak_psi = psi_edge[peak_idx]
    peak_height = j_edge[peak_idx]

    # Calculate initial FWHM (full width at half maximum)
    widths = peak_widths(j_edge, [peak_idx], rel_height=0.5)
    left_idx, right_idx = int(widths[2][0]), int(widths[3][0])

    # Convert to psi_N coordinates
    fwhm = psi_edge[right_idx] - psi_edge[left_idx]

    # Find minimum of jphi_bs in core/mantle region and use as values for flat core profile
    masked_jbs = jphi_bs[(psi_N > 0.5) & (psi_N < peak_psi)] # minimum between psi_N = 0.5 and peak of jphi_bs
    masked_psi_N = psi_N[(psi_N > 0.5) & (psi_N < peak_psi)]
    lmin_jbs = min(masked_jbs)
    lmin_arg = numpy.argmin(masked_jbs)
    fit_mask = (psi_N >= masked_psi_N[lmin_arg])

    # Splice jphi_bs edge spike onto flat profile with value set to min(jphi_bs)
    masked_spike = numpy.ones_like(psi_N)*lmin_jbs
    masked_spike[fit_mask] = jphi_bs[fit_mask]

    # Define the blend window to smooth out junction of flat core profile and edge jphi_bs spike
    # Set the total width to be half the distance between splice location and peak
    jbs_min_loc = masked_psi_N[lmin_arg]
    dist_to_peak = peak_psi - jbs_min_loc
    blend_width = min(0.5 * dist_to_peak, 0.2)

    x_start = jbs_min_loc - (blend_width / 2.0)
    x_end   = jbs_min_loc + (blend_width / 2.0)

    # Find indices for the start and end of the window
    idx_start = (numpy.abs(psi_N - x_start)).argmin()
    idx_end   = (numpy.abs(psi_N - x_end)).argmin()

    # Validation to ensure indices are ordered and within bounds
    idx_start = max(0, idx_start)
    idx_end   = min(len(psi_N) - 2, idx_end) # -2 to safe-guard derivative calc later

    # Determine Boundary Conditions
    # Left Boundary (Start): strictly flat, so slope is 0
    y_start  = masked_spike[idx_start]
    dy_start = 0.0

    # Right Boundary (End): located on the peaked profile
    # Estimate the slope (dy/dx) using a central difference at x_end
    y_end  = masked_spike[idx_end]
    dy_end = (masked_spike[idx_end + 1] - masked_spike[idx_end - 1]) / \
                (psi_N[idx_end + 1] - psi_N[idx_end - 1])

    # Generate Cubic Hermite Spline
    # Extract the x-values in the window to interpolate over
    x_window = psi_N[idx_start : idx_end + 1]

    # Normalized coordinate t (goes from 0 to 1 across the window)
    t = (x_window - x_window[0]) / (x_window[-1] - x_window[0])

    # Hermite Basis Functions
    h00 = 2*t**3 - 3*t**2 + 1           # Weight for Start Value
    h10 = t**3 - 2*t**2 + t             # Weight for Start Slope
    h01 = -2*t**3 + 3*t**2              # Weight for End Value
    h11 = t**3 - t**2                   # Weight for End Slope

    # The physical length of the window (needed to scale the derivative terms)
    dx_window = x_window[-1] - x_window[0]

    # Calculate the smooth patch
    y_patch = (h00 * y_start) + \
                (h10 * dx_window * dy_start) + \
                (h01 * y_end) + \
                (h11 * dx_window * dy_end)

    # Apply the patch to the main masked jphi_bs profile
    masked_spike[idx_start : idx_end + 1] = y_patch

    # Attempt to fit bootstrap parameterization to calculated profile (deprecated)
    # Initial parameter guess
    sigma_init = fwhm/2.355  # Convert FWHM to sigma
    p0 = [peak_height, peak_psi, sigma_init, lmin_jbs, 1.0,
          max(0.0, jphi_bs[-1]), 0.05]

    # Guard against degenerate bounds when peak_height, lmin_jbs,
    # or jphi_bs[-1] are near zero or negative (common for low-
    # pedestal L-mode-like profiles in an LH transition scan).
    _eps = max(1e-6, 1e-3 * abs(peak_height)) if peak_height != 0 else 1e-6
    amp_lo = min(0.99 * peak_height, peak_height - _eps)
    amp_hi = max(1.01 * peak_height, peak_height + _eps)

    _eps_off = max(1e-6, 1e-3 * abs(lmin_jbs)) if lmin_jbs != 0 else 1e-6
    off_lo = min(0.99 * lmin_jbs, lmin_jbs - _eps_off)
    off_hi = max(1.01 * lmin_jbs, lmin_jbs + _eps_off)

    ysep_hi = max(2 * abs(jphi_bs[-1]), abs(jphi_bs[-1]) + 1e-6, 1e-6)

    lower_bounds = [amp_lo,
                    0.8*peak_psi,
                    0.0,       # width
                    off_lo,
                    -50,       # sk
                    0.0,       # y_sep
                    0.001]     # blend_width
    upper_bounds = [amp_hi,
                    1.2*peak_psi,
                    0.33,
                    off_hi,
                    50,        # sk
                    ysep_hi,
                    0.2]

    # The parameterized fit is only used when parameterize_jbs=True; its internal
    # root_scalar can fail to bracket on some equilibria, so keep it non-fatal.
    try:
        popt, pcov = curve_fit(parameterize_edge_jbs, psi_N[fit_mask], jphi_bs[fit_mask], p0=p0,
                                bounds=(lower_bounds, upper_bounds),
                                maxfev=10000)
        amp, center, width, offset, sk, y_sep, blend_width = popt
        spike_only = parameterize_edge_jbs(psi_N, amp, center, width, offset, sk, y_sep, blend_width)
    except Exception as _edge_fit_exc:
        warn("parameterize_edge_jbs fit failed (%s); falling back to "
             "masked_spike (unused unless parameterize_jbs=True)" % _edge_fit_exc,
             RuntimeWarning, stacklevel=2)
        popt = numpy.asarray(p0, dtype=float)
        amp, center, width, offset, sk, y_sep, blend_width = popt
        spike_only = masked_spike.copy()

    if diagnostic_plots:
        plt.figure()
        plt.plot(psi_N[fit_mask],jphi_bs[fit_mask]/1e6,label='Input jphi_bs')
        plt.plot(psi_N,spike_only/1e6,label='Fitted parameterization')
        plt.plot(psi_N,masked_spike/1e6,label='Isolated')
        plt.xlabel(r'$\hat \psi$')
        plt.ylabel(r'$j_\phi$ [MA/m$^2$]')
        plt.xlim(0.5,1.02)
        plt.legend(loc='best')
        plt.show()

    results = {
        'sigma': width,                 # Gaussian width (sigma)
        'background': offset,           # background level
        'gaussian_params': popt,        # Raw parameters [amp, center, width, offset]
        'parameterized_spike': spike_only,    # Array of spike component values
        'masked_spike': masked_spike
    }

    return results

def _extrap_jbs_boundaries(psi_N, jphi_bs):
    r'''! Linearly extrapolate jphi_bs to the axis/LCFS endpoints where q is
    undefined, using the second-order gradient at the nearest well-defined
    (interior) point.

    Ensures similarity between fortran and python solves.

    @param psi_N Normalised poloidal flux grid [0, 1], standard convention
    @param jphi_bs Bootstrap current profile on psi_N
    @result jphi_bs with the axis/LCFS endpoints replaced by extrapolated values
    '''
    n_psi = len(psi_N)
    if n_psi - 2 < 3:
        raise ValueError(
            "_extrap_jbs_boundaries: too few points with well-defined q "
            "(%d) to build a second-order derivative for extrapolating jphi_bs "
            "to the axis/LCFS" % max(0, n_psi - 2))

    jphi_bs = jphi_bs.copy()
    djbs_dpsi = numpy.gradient(jphi_bs[1:-1], psi_N[1:-1], edge_order=2)
    jphi_bs[0] = jphi_bs[1] + djbs_dpsi[0] * (psi_N[0] - psi_N[1])
    jphi_bs[-1] = jphi_bs[-2] + djbs_dpsi[-1] * (psi_N[-1] - psi_N[-2])
    return jphi_bs

def solve_jphi(mygs,ffp_prof,pp_prof,Ip_target,pax_target, F0=None):
    r'''! Solve Grad-Shafranov equilibrium for given profiles

    @param mygs Grad-Shafranov solver object
    @param ffp_prof Toroidal current profile (\f$j_\phi(\hat{\psi})\f$), type 'jphi-linterp'
    @param pp_prof Pressure gradient profile (\f$P'\f$)
    @param Ip_target Target plasma current \f$I_p\f$ [A]
    @param pax_target Target on-axis pressure \f$p_{axis}\f$ [Pa]
    @param F0 Vacuum \f$F = R_0 B_0\f$ passed to `set_profiles` as `foffset` (default: keep the current value)
    @result None (updates equilibrium in-place)
    '''

    ffp_prof['type'] = 'jphi-linterp'

    mygs.set_targets(Ip=Ip_target, pax=pax_target)
    mygs.set_profiles(ffp_prof=ffp_prof, pp_prof=pp_prof, foffset=F0)

    # Solve Grad-Shafranov
    mygs.solve()

def find_optimal_scale(mygs, psi_N, pressure, ffp_prof, pp_prof, jphi_ind,
                            Ip_target, psi_pad, jphi_bs=None,
                            tolerance=0.01, max_iter=5, diagnostic_plots=False, verbose=True):
    r'''! Optimize core-\f$j_0\f$ scaling so input/output \f$j_0\f$ match

    @param mygs Grad-Shafranov solver object
    @param psi_N Normalized poloidal flux profile \f$\hat{\psi}\f$
    @param pressure Plasma pressure profile \f$p(\hat{\psi})\f$ [Pa]
    @param ffp_prof Toroidal current profile (\f$j_\phi(\hat{\psi})\f$)
    @param pp_prof Pressure gradient profile (\f$P'\f$)
    @param jphi_ind Inductive toroidal current profile \f$j_{\phi,ind}(\hat{\psi})\f$ [A/m^2]
    @param Ip_target Target plasma current \f$I_p\f$ [A]
    @param psi_pad Padding for flux surface calculations
    @param jphi_bs Optional bootstrap current profile added unscaled to the total \f$j_{\phi,BS}(\hat{\psi})\f$ [A/m^2]
    @param tolerance Relative error tolerance for secant method
    @param max_iter Maximum number of secant iterations
    @param diagnostic_plots If True, plot input/output \f$j_\phi\f$
    @result Tuple (optimal scale factor, output \f$j_\phi(\hat{\psi})\f$)
    '''
    import matplotlib.pyplot as plt

    # Endpoints clipped: the flux-surface tracer cannot resolve the axis or separatrix
    psi_eval = numpy.clip(psi_N, psi_pad, 1.0 - psi_pad)

    if jphi_bs is None:
        jphi_bs = numpy.zeros_like(jphi_ind)

    # We want: Input_J0 - Output_J0 ~ 0
    def get_j0_error(scale_val, n):
        if verbose:
            print(f"\n--- Checking scale_j0 = {scale_val:.4f} ---")

        matched_input_jphi = scale_val*jphi_ind + jphi_bs
        ffp_prof['type'] = 'jphi-linterp'
        ffp_prof['y'] = matched_input_jphi

        pax_target = pressure[0] - pressure[-1]  # P = 0 at the LCFS: target the drop

        solve_jphi(mygs,ffp_prof,pp_prof,Ip_target,pax_target)

        # Check Convergence
        _, f, fp, _, pp = mygs.get_profiles(psi=psi_eval)
        _, _, ravgs, _, _, _ = mygs.get_q(psi=psi_eval)

        jphi_total = get_jphi_from_GS(f*fp, pp, ravgs['<R>'], ravgs['<1/R>'])

        if diagnostic_plots:
            plt.figure()
            plt.plot(psi_N, matched_input_jphi/1e6, linestyle='--', label=r'Input $j_\phi$')
            plt.plot(psi_N, jphi_total/1e6, label=r'Output $j_\phi$')
            plt.title(f'Iteration {n}')#', Ip error: {Ip_err:.3f} %')
            plt.legend()
            plt.xlabel(r'$\hat \psi$')
            plt.ylabel(r'$j_\phi$ [MA/m$^2$]')
            plt.grid(ls=':')
            plt.show()

        # Input j_0 at this scale
        input_j0 = scale_val * jphi_ind[0] + jphi_bs[0]

        # Output j_0 from solver
        output_j0 = jphi_total[0]

        # Calculate residual (difference) and relative error
        diff = input_j0 - output_j0
        rel_err = abs(diff) / output_j0

        if verbose:
            print(f"   Input j_0:  {input_j0:.4e}")
            print(f"   Output j_0: {output_j0:.4e}")
            print(f"   Mismatch:  {rel_err*100:.3f}%")

        return diff, rel_err, jphi_total

    # --- Step 1: Initial Guess (1.0) ---
    p0 = 1.0
    err0, rel_err0, res_jphi = get_j0_error(p0, 0)

    # Check if we got lucky immediately
    if rel_err0 < tolerance:
        return p0, res_jphi

    # --- Step 2: Second Guess (Directional) ---
    # If Input < Output (err0 < 0), we need more current -> Try 1.2
    # If Input > Output (err0 > 0), we have too much -> Try 0.8
    if err0 < 0:
        p1 = 1.2
    else:
        p1 = 0.8

    err1, rel_err1, res_jphi = get_j0_error(p1, 1)

    if rel_err1 < tolerance:
        return p1, res_jphi

    # --- Step 3: Secant Method Loop ---
    # Iterate to find the root where Input - Output = 0
    for i in range(max_iter):
        if verbose:
            print(f"--- Optimization Iteration {i+1} ---")

        # Avoid division by zero
        if abs(err1 - err0) < 1e-9:
            if verbose:
                print("Error difference too small, stopping.")
            break

        # Secant formula: x_new = x1 - f(x1) * (x1 - x0) / (f(x1) - f(x0))
        # This projects the line between (p0, err0) and (p1, err1) to zero.
        p_new = p1 - err1 * (p1 - p0) / (err1 - err0)

        # Safety clamp: If the projection is wild (negative or huge), constrain it
        # This acts as a loose bracket to prevent the solver from crashing
        if p_new < 0.1:
            p_new = 0.1
        if p_new > 5.0:
            p_new = 5.0

        # Execute Solver at new point
        err_new, rel_err_new, res_jphi = get_j0_error(p_new, i+2)

        if rel_err_new < tolerance:
            if verbose:
                print(f"Converged! Optimal scale factor: {p_new:.4f}")
            return p_new, res_jphi

        # Update points for next step (move window forward)
        p0, err0 = p1, err1
        p1, err1 = p_new, err_new

    if verbose:
        print("Max iterations reached. Returning best last effort.")
    return p1, res_jphi


def calculate_ln_lambda(Te, Ti, ne, ni, Zeff=1.0,
                        electron_lnLambda_model='sauter',
                        ion_lnLambda_model='unity', floor=10.0):
    r'''! Calculate Coulomb logarithm for electrons and ions

    @param Te Electron temperature profile \f$T_e\f$ [eV]
    @param Ti Ion temperature profile \f$T_i\f$ [eV]
    @param ne Electron density profile \f$n_e\f$ [m$^{-3}$]
    @param ni Ion density profile \f$n_i\f$ [m$^{-3}$]
    @param Zeff Effective charge \f$Z_{eff}\f$
    @param electron_lnLambda_model Model for electron Coulomb log ('sauter', 'NRL')
    @param ion_lnLambda_model Model for ion Coulomb log ('unity', 'Zavg')
    @param floor Lower bound of both logarithms (`None` for none: Sauter 1999 eqs. 18d-18e as published, the
    solvers' `ln_lambda_model` = 2)
    @result Tuple (\f$\ln\Lambda_e\f$, \f$\ln\Lambda_{ii}\f$)
    '''
    if electron_lnLambda_model == 'NRL':
        ln_lambda_e = (23.5
                       - numpy.log(numpy.sqrt(ne / 1e6) * Te**(-5.0/4.0))
                       - numpy.sqrt(1e-5 + (numpy.log(Te) - 2)**2 / 16.0))
    else:
        ln_lambda_e = 31.3 - numpy.log(numpy.sqrt(ne) / Te)

    if ion_lnLambda_model == 'Zavg':
        Z_lnLam = numpy.clip(ne / ni, 1.0, None)
    else:
        Z_lnLam = 1.0
    ln_lambda_ii = 30.0 - numpy.log(Z_lnLam**3 * numpy.sqrt(ni) / Ti**1.5)

    if floor is not None:
        ln_lambda_e = numpy.maximum(ln_lambda_e, floor)
        ln_lambda_ii = numpy.maximum(ln_lambda_ii, floor)
    return ln_lambda_e, ln_lambda_ii


def sauter_coefficients(fT, nu_e_star, nu_i_star, Zeff):
    r'''! Bootstrap coefficients of Sauter et al., Phys. Plasmas 6, 2834 (1999), eqs. 14-17, with the + sign of
    the \f$0.315\,\nu_{i*}^2 f_t^6\f$ term of \f$\alpha\f$ (eq. 17b) of the Erratum, Phys. Plasmas 9, 5140 (2002)

    \f$Z = Z_{eff}\f$ in every coefficient (the charge of these fits; Sauter 1999, eqs. 14-17). Used by @ref redl_bootstrap with
    `coefficient_model='sauter'`, whose `'jboot1'` assembly has the \f$(1-R_{pe})/R_{pe}\f$ factor in the
    ion-temperature term; the erratum's main-ion charge in \f$\nu_{i*}\f$ and \f$\ln\Lambda_{ii}\f$ (eqs. 18c, 18e)
    is up to the caller (in @ref redl_bootstrap `ion_collisionality_model='unity'`; in the solver
    `ion_charge_model` = 2).

    @param fT Trapped particle fraction \f$f_t\f$
    @param nu_e_star Electron collisionality \f$\nu_{e*}\f$
    @param nu_i_star Ion collisionality \f$\nu_{i*}\f$
    @param Zeff Effective charge \f$Z_{eff}\f$
    @result Dictionary of \f$L_{31}\f$ (eq. 14), \f$L_{32}\f$ (eq. 15) and its parts `'F32_ee'` and `'F32_ei'`,
    \f$L_{34}\f$ (eq. 16), \f$\alpha\f$ and \f$\alpha_0\f$ (eq. 17)
    '''
    sq_e = numpy.sqrt(nu_e_star)

    def F31(t):  # eq. 14a
        return ((1.0 + 1.4/(Zeff + 1.0))*t - 1.9/(Zeff + 1.0)*t**2
                + 0.3/(Zeff + 1.0)*t**3 + 0.2/(Zeff + 1.0)*t**4)
    # Effective trapped fractions of eqs. 14b, 16b, 15d and 15e
    X31 = fT/(1.0 + (1.0 - 0.1*fT)*sq_e + 0.5*(1.0 - fT)*nu_e_star/Zeff)
    X34 = fT/(1.0 + (1.0 - 0.1*fT)*sq_e + 0.5*(1.0 - 0.5*fT)*nu_e_star/Zeff)
    X = fT/(1.0 + 0.26*(1.0 - fT)*sq_e + 0.18*(1.0 - 0.37*fT)*nu_e_star/numpy.sqrt(Zeff))
    Y = fT/(1.0 + (1.0 + 0.6*fT)*sq_e + 0.85*(1.0 - 0.37*fT)*nu_e_star*(1.0 + Zeff))
    F32_ee = ((0.05 + 0.62*Zeff)/(Zeff*(1.0 + 0.44*Zeff))*(X - X**4)
              + (X**2 - X**4 - 1.2*(X**3 - X**4))/(1.0 + 0.22*Zeff)
              + 1.2/(1.0 + 0.5*Zeff)*X**4)
    F32_ei = (-(0.56 + 1.93*Zeff)/(Zeff*(1.0 + 0.44*Zeff))*(Y - Y**4)
              + 4.95/(1.0 + 2.48*Zeff)*(Y**2 - Y**4 - 0.55*(Y**3 - Y**4))
              - 1.2/(1.0 + 0.5*Zeff)*Y**4)
    alpha0 = -1.17*(1.0 - fT)/(1.0 - 0.22*fT - 0.19*fT**2)
    w = nu_i_star**2*fT**6
    alpha = (((alpha0 + 0.25*(1.0 - fT**2)*numpy.sqrt(nu_i_star))/(1.0 + 0.5*numpy.sqrt(nu_i_star)) + 0.315*w)
             / (1.0 + 0.15*w))
    return {'L31': F31(X31), 'L32': F32_ee + F32_ei, 'L34': F31(X34), 'alpha': alpha, 'alpha0': alpha0,
            'F32_ee': F32_ee, 'F32_ei': F32_ei}


def redl_bootstrap(
    psi_N=None,
    Te=None, Ti=None,
    ne=None, ni=None,
    pe=None, pi=None,
    Zeff=None,
    R=None, q=None, eps=None, fT=None, I_psi=None,
    dT_e_dpsi=None, dT_i_dpsi=None,
    dn_e_dpsi=None, dn_i_dpsi=None,
    dp_dpsi=None,
    ln_lambda_e=17.0, ln_lambda_ii=17.0,
    # --- Legacy-matching toggles ---
    use_legacy_L34=False,
    use_sign_q=False,
    ion_collisionality_model='Zeff',
    formula_form='jB',
    Zeff_override=None,          # <- add this back
    nu_e_star_override=None,      # <- NEW
    nu_i_star_override=None,      # <- NEW
    coefficient_model='redl',
):
    r'''! Bootstrap current via Redl et al., Phys. Plasmas 28, 022502 (2021), or Sauter et al., Phys. Plasmas 6,
    2834 (1999) with its Erratum, Phys. Plasmas 9, 5140 (2002)

    The internal solver (@ref TokaMaker.TokaMaker.solve_bootstrap "solve_bootstrap",
    @ref TokaMaker.TokaMaker.eval_bootstrap "eval_bootstrap") evaluates this formula with
    `formula_form='jboot1'`, `use_legacy_L34=False`, `use_sign_q=False`, `ion_collisionality_model='Zavg_Zeff'`,
    \f$|q|\f$, and the Coulomb logarithms of `calculate_ln_lambda(..., 'NRL', 'Zavg')`. The defaults here
    differ (`'jB'`, \f$Z_{eff}^4\f$, \f$\ln\Lambda = 17\f$), which changes the current by several percent.
    The solver's `bs_model` 1 or 2 is `coefficient_model` 'redl' or 'sauter': the two differ only in the fits
    of \f$L_{31}, L_{32}, L_{34}\f$ and \f$\alpha\f$ (@ref sauter_coefficients); collisionalities and assembly are shared.
    The solver's `ion_charge_model` = 2 (main-ion charge 1 in \f$\nu_{i*}\f$ and \f$\ln\Lambda_{ii}\f$, as the 2002
    erratum) is `ion_collisionality_model='unity'` with the logarithms of `calculate_ln_lambda(..., 'unity')`.

    @param psi_N Normalized poloidal flux profile \f$\hat{\psi}\f$
    @param Te Electron temperature profile \f$T_e\f$ [eV]
    @param Ti Ion temperature profile \f$T_i\f$ [eV]
    @param ne Electron density profile \f$n_e\f$ [m$^{-3}$]
    @param ni Ion density profile \f$n_i\f$ [m$^{-3}$]
    @param pe Electron pressure profile \f$p_e\f$ [Pa]
    @param pi Ion pressure profile \f$p_i\f$ [Pa]
    @param Zeff Effective charge \f$Z_{eff}\f$
    @param R Major radius \f$R\f$ [m]
    @param q Safety factor \f$q\f$
    @param eps Inverse aspect ratio \f$\epsilon\f$
    @param fT Trapped particle fraction \f$f_T\f$
    @param I_psi Toroidal current function \f$I(\psi)\f$
    @param dT_e_dpsi Derivative of \f$T_e\f$ w.r.t. \f$\psi\f$
    @param dT_i_dpsi Derivative of \f$T_i\f$ w.r.t. \f$\psi\f$
    @param dn_e_dpsi Derivative of \f$n_e\f$ w.r.t. \f$\psi\f$
    @param dn_i_dpsi Derivative of \f$n_i\f$ w.r.t. \f$\psi\f$
    @param dp_dpsi Derivative of total pressure w.r.t. \f$\psi\f$
    @param ln_lambda_e Electron Coulomb logarithm \f$\ln\Lambda_e\f$
    @param ln_lambda_ii Ion Coulomb logarithm \f$\ln\Lambda_{ii}\f$
    @param use_legacy_L34 Use legacy L34 formula (see Redl Eq. 19; Redl fits only, not with 'sauter', whose
    \f$L_{34}\f$ is Sauter eq. 16)
    @param use_sign_q Multiply by sign of \f$q\f$
    @param ion_collisionality_model Charge factor \f$Z^4\f$ of the ion collisionality: 'Zeff' (\f$Z_{eff}^4\f$),
    'Koh' (\f$Z_{eff}\f$), 'Zavg_Zeff' (\f$(n_e/n_i) Z_{eff}\f$, the internal solver's form) or 'unity' (1)
    @param formula_form Use 'jB' (default) or 'jboot1' equation
    @param Zeff_override Override \f$Z_{eff}\f$ if set
    @param nu_e_star_override Override electron collisionality if set
    @param nu_i_star_override Override ion collisionality if set
    @param coefficient_model Fits of \f$L_{31}, L_{32}, L_{34}, \alpha\f$: 'redl' (default) or 'sauter'
    @result Tuple (\f$\langle j_{BS} \cdot B \rangle(\hat{\psi})\f$ [T A/m^2], coefficient dictionary)
    '''
    if coefficient_model not in ('redl', 'sauter'):
        raise ValueError("coefficient_model must be 'redl' or 'sauter'")
    if use_legacy_L34 and coefficient_model == 'sauter':
        raise ValueError("use_legacy_L34 is a Redl fit; it cannot be used with coefficient_model='sauter'")

    # Apply Zeff override if requested
    if Zeff_override is not None:
        Zeff = (numpy.full_like(Zeff, Zeff_override)
                if numpy.isscalar(Zeff_override) else Zeff_override)

    inputs = [Te, Ti, ne, ni, pe, pi, Zeff, R, q, eps, fT, I_psi,
              dT_e_dpsi, dT_i_dpsi, dn_e_dpsi]
    if any(x is None for x in inputs):
        raise ValueError("All primary inputs must be provided.")
    if formula_form == 'jboot1' and dn_i_dpsi is None:
        raise ValueError("dn_i_dpsi required for jboot1 form.")

    EC = 1.602176634e-19
    p_total = pe + pi
    R_pe = pe / p_total

    # =====================================================================
    # 1. Collisionality
    # =====================================================================

    if nu_e_star_override is not None:
        nu_e_star = nu_e_star_override
    else:
        nu_e_star = (6.921e-18 * q * R * ne * Zeff * ln_lambda_e
                     / (Te**2 * eps**1.5))

    if nu_i_star_override is not None:
        nu_i_star = nu_i_star_override
    else:
        if ion_collisionality_model == 'Koh':
            nu_i_star = (4.90e-18 * q * R * ni * Zeff * ln_lambda_ii
                         / (Ti**2 * eps**1.5))
        elif ion_collisionality_model == 'Zavg_Zeff':
            nu_i_star = (4.90e-18 * q * R * ni * (ne / ni) * Zeff * ln_lambda_ii
                         / (Ti**2 * eps**1.5))
        elif ion_collisionality_model == 'unity':
            nu_i_star = (4.90e-18 * q * R * ni * 1.0 * ln_lambda_ii
                         / (Ti**2 * eps**1.5))
        else:
            nu_i_star = (4.90e-18 * q * R * ni * (Zeff**4) * ln_lambda_ii
                         / (Ti**2 * eps**1.5))

    # =====================================================================
    # 2. L31 (Redl Eqs. 10-11)
    # =====================================================================

    ft_31_d1 = ((0.67 * (1 - 0.7 * fT) * numpy.sqrt(nu_e_star))
                / (0.56 + 0.44 * Zeff))
    ft_31_d2 = (((0.52 + 0.086 * numpy.sqrt(nu_e_star))
                 * (1 + 0.87 * fT) * nu_e_star)
                / (1 + 1.13 * numpy.sqrt(numpy.maximum(Zeff - 1, 0.0))))
    X31 = fT / (1 + ft_31_d1 + ft_31_d2)

    def F31_poly(X):
        dZ = Zeff**1.2 - 0.71
        return ((1 + 0.15 / dZ) * X
                - (0.22 / dZ) * X**2
                + (0.01 / dZ) * X**3
                + (0.06 / dZ) * X**4)

    L31 = F31_poly(X31)

    # =====================================================================
    # 2b. L34
    # =====================================================================

    if use_legacy_L34:
        f33_d1 = (0.25 * (1 - 0.7 * fT) * numpy.sqrt(nu_e_star)
                  * (1 + 0.45 * numpy.sqrt(numpy.maximum(Zeff - 1, 0.0))))
        f33_d2 = ((0.61 * (1 - 0.41 * fT) * nu_e_star)
                  / numpy.sqrt(Zeff))
        f33teff = fT / (1 + f33_d1 + f33_d2)
        L34 = F31_poly(f33teff)
    else:
        L34 = L31

    # =====================================================================
    # 3. L32 (Redl Eqs. 12-16)
    # =====================================================================

    dee_2 = ((0.23 * (1 - 0.96 * fT) * numpy.sqrt(nu_e_star))
             / numpy.sqrt(Zeff))
    dee_3 = ((0.13 * (1 - 0.38 * fT) * nu_e_star / (Zeff**2))
             * (numpy.sqrt(1 + 2 * numpy.sqrt(numpy.maximum(Zeff - 1, 0.0)))
                + fT**2 * numpy.sqrt(
                    (0.075 + 0.25 * (Zeff - 1)**2) * nu_e_star)))
    X32_ee = fT / (1 + dee_2 + dee_3)
    F32_ee = (
        (0.1 + 0.6 * Zeff)
        / (Zeff * (0.77 + 0.63 * (1 + numpy.maximum(Zeff - 1, 0)**1.1)))
        * (X32_ee - X32_ee**4)
        + 0.7 / (1 + 0.2 * Zeff)
        * (X32_ee**2 - X32_ee**4 - 1.2 * (X32_ee**3 - X32_ee**4))
        + 1.3 / (1 + 0.5 * Zeff) * X32_ee**4)

    dei_2 = ((0.87 * (1 + 0.39 * fT) * numpy.sqrt(nu_e_star))
             / (1 + 2.95 * (Zeff - 1)**2))
    dei_3 = (1.53 * (1 - 0.37 * fT) * nu_e_star
             * (2 + 0.375 * (Zeff - 1)))
    X32_ei = fT / (1 + dei_2 + dei_3)
    F32_ei = (
        -(0.4 + 1.93 * Zeff)
        / (Zeff * (0.8 + 0.6 * Zeff))
        * (X32_ei - X32_ei**4)
        + 5.5 / (1.5 + 2 * Zeff)
        * (X32_ei**2 - X32_ei**4 - 0.8 * (X32_ei**3 - X32_ei**4))
        - 1.3 / (1 + 0.5 * Zeff) * X32_ei**4)

    L32 = F32_ee + F32_ei

    # =====================================================================
    # 4. Alpha (Redl Eqs. 20-21)
    # =====================================================================

    alpha0 = (
        -(0.62 + 0.055 * (Zeff - 1))
        / (0.53 + 0.17 * (Zeff - 1))
        * (1 - fT)
        / (1 - (0.31 - 0.065 * (Zeff - 1)) * fT - 0.25 * fT**2))

    alpha = (
        ((alpha0 + 0.7 * Zeff * numpy.sqrt(fT) * numpy.sqrt(nu_i_star))
         / (1 + 0.18 * numpy.sqrt(nu_i_star))
         - 0.002 * nu_i_star**2 * fT**6)
        / (1 + 0.004 * nu_i_star**2 * fT**6))

    if coefficient_model == 'sauter':  # The Sauter 1999 fits replace the four Redl fits; the rest is shared
        sc = sauter_coefficients(fT, nu_e_star, nu_i_star, Zeff)
        L31, L32, L34, alpha, alpha0, F32_ee, F32_ei = (sc[k] for k in ('L31', 'L32', 'L34', 'alpha', 'alpha0',
                                                                        'F32_ee', 'F32_ei'))

    # =====================================================================
    # 5. Assemble
    # =====================================================================

    if formula_form == 'jboot1':
        if dp_dpsi is None:
            dp_dpsi = (ne * dT_e_dpsi + Te * dn_e_dpsi
                       + ni * dT_i_dpsi + Ti * dn_i_dpsi) * EC
        bra1 = L31 * dp_dpsi / pe
        bra2 = L32 * dT_e_dpsi / Te
        bra3 = L34 * alpha * (1 - R_pe) / R_pe * dT_i_dpsi / Ti
        jdotB_bs = -I_psi * pe * (bra1 + bra2 + bra3)
        term_decomp = {
            'bra1': -I_psi * pe * bra1,
            'bra2': -I_psi * pe * bra2,
            'bra3': -I_psi * pe * bra3,
        }
    else:
        term_n = p_total * L31 * (1.0 / ne) * dn_e_dpsi
        term_Te = pe * (L31 + L32) * (1.0 / Te) * dT_e_dpsi
        term_Ti = pi * (L31 + L34 * alpha) * (1.0 / Ti) * dT_i_dpsi
        jdotB_bs = -I_psi * (term_n + term_Te + term_Ti)
        term_decomp = {
            'term_n': -I_psi * term_n,
            'term_Te': -I_psi * term_Te,
            'term_Ti': -I_psi * term_Ti,
        }

    if use_sign_q:
        jdotB_bs *= numpy.sign(q)
        for k in term_decomp:
            term_decomp[k] *= numpy.sign(q)

    coeffs = {
        'L31': L31, 'L32': L32, 'L34': L34,
        'alpha': alpha, 'alpha0': alpha0,
        'nu_e_star': nu_e_star, 'nu_i_star': nu_i_star,
        'Zeff_used': Zeff,
        'R_pe': R_pe,
        'formula_form': formula_form,
        'F32_ee': F32_ee,
        'F32_ei': F32_ei,
    }
    coeffs.update(term_decomp)

    return jdotB_bs, coeffs

def _validate_grid(values, name, x=None):
    r'''! Validate (or build) the normalized radial grid a profile is sampled on

    @param values Profile values
    @param name Profile name, used in the raised error message
    @param x Normalized radial grid (\f$\hat{\psi}\f$ or \f$\hat{\Phi}\f$) `values` is sampled on
    (strictly increasing, in [0,1]); if `None`, `values` is assumed evenly sampled on [0,1]
    @result Validated grid
    '''
    n_x = len(values)
    if n_x < 5:
        raise ValueError("The '{0}' profile needs at least 5 points".format(name))
    if x is None:
        return numpy.linspace(0., 1., n_x)
    x = numpy.asarray(x, dtype=float)
    if x.shape != (n_x,):
        raise ValueError("x must be 1D and the same length as the '{0}' profile".format(name))
    if not numpy.all(numpy.isfinite(x)):
        raise ValueError("x contains non-finite values")
    if numpy.any(numpy.diff(x) <= 0.0):
        raise ValueError("x must be strictly increasing")
    if not (numpy.isclose(x[0], 0.0) and numpy.isclose(x[-1], 1.0)):
        raise ValueError("x must span [0,1] ({0}, {1})".format(x[0], x[-1]))
    return x

def _default_profile(values, name, x=None, scale=1.0):
    r'''! Build a {'x','y'} profile dict on the validated grid `x`

    @param values Profile values
    @param name Profile name, used in the raised error message
    @param x Normalized radial grid `values` is sampled on (see `_validate_grid`)
    @param scale Multiplicative scaling applied to `values` (e.g. eV -> keV)
    @result Profile dict {'x': x, 'y': values * scale}
    '''
    values = numpy.asarray(values)
    return {'x': _validate_grid(values, name, x=x), 'y': values * scale}

## Deprecated solve_with_bootstrap kwargs (old name -> (new name, default))
_RENAMED_KWARGS = {'scale_jBS': ('scale_jbs', 1.0),
                   'isolate_edge_jBS': ('isolate_edge_jbs', False),
                   'parameterize_jBS': ('parameterize_jbs', False)}

def _pop_renamed_kwargs(kwargs, values):
    r'''! Move deprecated names in `kwargs` to `values` (new name -> value), with a DeprecationWarning

    @param kwargs Keyword arguments (deprecated names are removed)
    @param values Values of the new names
    @result Updated `values`
    '''
    for old, (new, default) in _RENAMED_KWARGS.items():
        if old not in kwargs:
            continue
        if values[new] != default:
            raise TypeError("solve_with_bootstrap: got both '{0}' and its deprecated name '{1}'".format(new, old))
        warn("solve_with_bootstrap: '{0}' is deprecated, use '{1}'".format(old, new), DeprecationWarning, stacklevel=3)
        values[new] = kwargs.pop(old)
    return values

class _BootstrapResults(dict):
    r'''! solve_with_bootstrap results; deprecated keys are still readable, with a DeprecationWarning'''
    ## Deprecated result keys (old name -> new name)
    _RENAMED = {'total_j_phi': 'jphi_total',
                'j_BS': 'jphi_bs_raw',
                'j_inductive': 'jphi_ind',
                'isolated_j_BS': 'jphi_bs'}

    def _key(self, key):
        new = self._RENAMED.get(key)
        if new is None or dict.__contains__(self, key):
            return key
        warn("solve_with_bootstrap result '{0}' is deprecated, use '{1}'".format(key, new),
             DeprecationWarning, stacklevel=3)
        return new

    def __getitem__(self, key):
        return dict.__getitem__(self, self._key(key))

    def get(self, key, default=None):
        return dict.get(self, self._key(key), default)

    def __contains__(self, key):
        return dict.__contains__(self, self._key(key))

def solve_with_bootstrap(mygs,
                         ne,
                         Te,
                         ni,
                         Ti,
                         Zeff,
                         Ip_target,
                         inductive_jphi=None,
                         Zis=None,
                         scale_jbs=1.0,
                         isolate_edge_jbs=False,
                         psi_pad=1e-3,
                         iterations=3,
                         diagnostic_plots=False,
                         parameterize_jbs = False,
                         use_OMFIT_sauter = False,
                         verbose = True,
                         psi_N = None,
                         use_sauter_eps = True,
                         diagnose_bs = False,
                         use_python_solve = False,
                         jphi_fixed = None,
                         p_fixed = None,
                         F0 = None,
                         x = None,
                         coord = None,
                         jphi_saw = None,
                         **kwargs):
    r'''! Self-consistently compute bootstrap current from H-mode profiles

    @param mygs Grad-Shafranov solver object
    @param ne Electron density profile \f$n_e(x)\f$ [m$^{-3}$]
    @param Te Electron temperature profile \f$T_e(x)\f$ [eV]
    @param ni Ion density profile \f$n_i(x)\f$ [m$^{-3}$]
    @param Ti Ion temperature profile \f$T_i(x)\f$ [eV]
    @param Zeff Effective charge profile \f$Z_{eff}(x)\f$
    @param Ip_target Target plasma current \f$I_p\f$ [A]
    @param inductive_jphi Inductive toroidal current profile \f$j_{ind}(x)\f$
    @param Zis List of impurity atomic numbers (default: [1.0])
    @param scale_jbs Scaling factor for the field-aligned bootstrap current, not its pressure-driven p'G part (was `scale_jBS`, deprecated)
    @param isolate_edge_jbs If True, isolate edge spike in bootstrap current (was `isolate_edge_jBS`, deprecated)
    @param psi_pad Padding for flux surface calculations
    @param iterations Number of solver iterations
    @param diagnostic_plots If True, plot diagnostic figures
    @param parameterize_jbs If True, use parameterized edge spike; Python solver only (was `parameterize_jBS`, deprecated)
    @param use_OMFIT_sauter If True, use OMFIT Sauter model
    @param verbose Print iteration progress (Python solver only)
    @param psi_N Deprecated alias of `x`
    @param use_sauter_eps If True (default), use the geometric inverse aspect ratio
      \f$\varepsilon = (R_{\max}-R_{\min})/(R_{\max}+R_{\min})\f$ of each surface (`TokaMaker.sauter_fc`).
      If False, use the formula \f$\varepsilon = \langle a\rangle / \langle R\rangle\f$.
    @param diagnose_bs If True, print per-iteration diagnostics (internal solver: see `TokaMaker.solve_bootstrap`;
      Python solver with `parameterize_jbs`: the 7 edge-spike fit parameters and spike table)
    @param use_python_solve If True, run the deprecated Python iteration; else (default) forward to
      `TokaMaker.solve_bootstrap` (internal Fortran solver)
    @param jphi_fixed Fixed toroidal current density \f$j_{fixed}\f$ [A/m$^2$] on `x` (array or profile dict),
      added to the total without rescaling (internal Fortran solver only)
    @param F0 Vacuum \f$F(\psi)\f$ value (B0*R0), passed to the solver (default: keep the current value)
    @param p_fixed Additional pressure \f$P_{fixed}\f$ [Pa] on `x` (array or profile dict, e.g. fast-ion pressure),
      added to \f$e_C(n_e T_e + n_i T_i)\f$ for the GS pressure but excluded from the bootstrap current (internal Fortran solver only)
    @param x Normalized radial grid the profiles are sampled on, in `coord` (strictly increasing,
    in [0,1]); if `None`, profiles are assumed evenly sampled on [0,1]
    @param coord Coordinate of `x`: `'psi_n'` (default, \f$\hat{\psi}\f$) or `'phi_n'`
    (\f$\hat{\Phi}\f$, internal solver only; see `TokaMaker.solve_bootstrap`). `None` keeps the
    internal solver's previous/loaded value (`'psi_n'` if none)
    @param jphi_saw Input sawtooth toroidal current density [A/m$^2$] (array or profile dict), added without rescaling;
      with `saw_q_s` > 0 the sawtooth reset current is added to it (internal Fortran solver only)
    @param kwargs Further TokaMaker.solve_bootstrap options (internal Fortran solver only, except `bs_model`,
      `ln_lambda_model` and `ion_charge_model`, which act on the Python solve as on the internal one; not with
      `use_OMFIT_sauter`; `imp_pressure` is not supported by the Python solve)
    @result Dictionary of TokaMaker \f$j_\phi = \langle j_\phi \rangle\f$ profiles [A/m$^2$] (see
      doc_tokamaker_current_conventions) on `'psi_n'`: `'jphi_total'`, `'jphi_bs_raw'` (field-aligned, before
      isolation/scaling), `'jphi_pd_raw'` (p'G), `'jphi_bs'`, `'jphi_pd'` (= `'jphi_pd_raw'`) and `'jphi_ind'` (the last
      solve's input is `scale_j0` times `'jphi_ind'` plus `'jphi_bs'` plus `'jphi_pd'`), plus `'scale_j0'`, `'scale_Ip'`;
      the internal solver returns every TokaMaker.solve_bootstrap key. The pre-rename keys `'total_j_phi'`, `'j_BS'`,
      `'j_inductive'`, `'isolated_j_BS'` are deprecated aliases.
    '''

    if psi_N is not None:
        if x is not None:
            raise ValueError("pass the grid as x only (psi_N is its deprecated alias)")
        warn("solve_with_bootstrap(psi_N=) is deprecated: pass the grid as x= and its "
             "coordinate as coord= ('psi_n' or 'phi_n')", DeprecationWarning, stacklevel=2)
        x = psi_N

    _opts = _pop_renamed_kwargs(kwargs, {'scale_jbs': scale_jbs, 'isolate_edge_jbs': isolate_edge_jbs,
                                         'parameterize_jbs': parameterize_jbs})
    scale_jbs, isolate_edge_jbs, parameterize_jbs = _opts['scale_jbs'], _opts['isolate_edge_jbs'], _opts['parameterize_jbs']

    if not use_python_solve:
        _python_only = {
            'Zis': (Zis, None),
            'psi_pad': (psi_pad, 1e-3),
            'iterations': (iterations, 3),
            'diagnostic_plots': (diagnostic_plots, False),
            'use_OMFIT_sauter': (use_OMFIT_sauter, False),
            'use_sauter_eps': (use_sauter_eps, True),
        }
        non_default = [k for k, (v, d) in _python_only.items() if v != d]
        if non_default:
            warn(
                "solve_with_bootstrap(use_python_solve=False): the following kwargs have no effect "
                f"with the internal Fortran solver: {non_default}. ",
                UserWarning, stacklevel=2,
            )
        if inductive_jphi is None:
            raise ValueError("inductive_jphi must be provided with use_python_solve=False")
        if parameterize_jbs:
            raise ValueError("parameterize_jbs is not supported by the internal solver (use_python_solve=True)")
        _ne   = ne if isinstance(ne, dict) else _default_profile(ne, 'ne', x=x)
        _Te   = Te if isinstance(Te, dict) else _default_profile(Te, 'Te', x=x, scale=1e-3)
        _ni   = ni if isinstance(ni, dict) else _default_profile(ni, 'ni', x=x)
        _Ti   = Ti if isinstance(Ti, dict) else _default_profile(Ti, 'Ti', x=x, scale=1e-3)
        _ffp  = inductive_jphi if isinstance(inductive_jphi, dict) else _default_profile(inductive_jphi, 'inductive_jphi', x=x)
        _jfix = None if jphi_fixed is None else (jphi_fixed if isinstance(jphi_fixed, dict) else _default_profile(jphi_fixed, 'jphi_fixed', x=x))
        _pfix = None if p_fixed is None else (p_fixed if isinstance(p_fixed, dict) else _default_profile(p_fixed, 'p_fixed', x=x))
        _jsaw = None if jphi_saw is None else (jphi_saw if isinstance(jphi_saw, dict) else _default_profile(jphi_saw, 'jphi_saw', x=x))
        Zeff_arg = Zeff if isinstance(Zeff, dict) else (_default_profile(Zeff, 'Zeff', x=x) if numpy.ndim(Zeff) > 0 and numpy.size(Zeff) > 1 else float(Zeff))
        _results = mygs.solve_bootstrap(
            ffp_prof=_ffp,
            te_prof=_Te,
            ne_prof=_ne,
            ti_prof=_Ti,
            ni_prof=_ni,
            Zeff=Zeff_arg,
            Ip_target=Ip_target,
            jphi_fixed_prof=_jfix,
            p_fixed_prof=_pfix,
            jphi_saw_prof=_jsaw,
            scale_jbs=scale_jbs,
            isolate_edge_jbs=isolate_edge_jbs,
            diagnose_bs=diagnose_bs,
            coord=coord,
            F0=F0,
            **kwargs
        )
        results = _BootstrapResults(_results)
        results.update({'scale_j0': 1.0, 'scale_Ip': 1.0})
        return results
    else:
        if coord not in (None, 'psi_n'):
            raise ValueError("coord='%s' requires the internal solver (use_python_solve=False)" % coord)
        if jphi_fixed is not None:
            raise NotImplementedError("jphi_fixed is only supported by the internal Fortran solver (use_python_solve=False)")
        if p_fixed is not None:
            raise NotImplementedError("p_fixed is only supported by the internal Fortran solver (use_python_solve=False)")
        if jphi_saw is not None or kwargs.get('saw_q_s'):
            raise NotImplementedError("jphi_saw / saw_q_s are only supported by the internal Fortran solver (use_python_solve=False)")
        if kwargs.get('imp_pressure'):
            raise NotImplementedError("imp_pressure is only supported by the internal Fortran solver (use_python_solve=False)")
        # The three model options act on this solve too: bs_model (coefficients), ln_lambda_model (Coulomb
        # logarithms) and ion_charge_model (ion charge in nu_i* and ln Lambda_ii)
        def _model_option(name, meanings):
            value = kwargs.get(name)
            if value is None:
                return 1
            if isinstance(value, (bool, numpy.bool_)) or not isinstance(value, (int, numpy.integer)) \
                    or value not in (1, 2):
                raise ValueError("{0} must be the integer 1 ({1}) or 2 ({2})".format(name, *meanings))
            return int(value)
        bs_model = _model_option('bs_model', ('Redl 2021', 'Sauter 1999'))
        ln_lambda_model = _model_option('ln_lambda_model', ('NRL', 'Sauter 1999'))
        ion_charge_model = _model_option('ion_charge_model', ('Koh form', 'main-ion charge'))
        if use_OMFIT_sauter and bs_model != 1:
            raise ValueError("use_OMFIT_sauter evaluates OMFIT's Redl 2021 fits ('neo_2021'); "
                             "it cannot be combined with bs_model=2")
        if use_OMFIT_sauter and (ln_lambda_model != 1 or ion_charge_model != 1):
            raise ValueError("use_OMFIT_sauter evaluates OMFIT's own logarithms and ion charge; "
                             "it cannot be combined with ln_lambda_model=2 or ion_charge_model=2")
        coefficient_model = 'sauter' if bs_model == 2 else 'redl'

    warn(
        "The Python bootstrap solve (use_python_solve=True) is deprecated; use mygs.solve_bootstrap() "
        "(internal solver), which solve_with_bootstrap() calls by default.",
        DeprecationWarning,
        stacklevel=2,
    )

    from scipy.optimize import root_scalar
    import matplotlib.pyplot as plt

    if use_OMFIT_sauter:
        try:
            from omfit_classes.utils_fusion import sauter_bootstrap
        except ImportError:
            raise ImportError('omfit_classes.utils_fusion not installed')

    EC = 1.602176634e-19

    # Handle mutable default argument
    if Zis is None:
        Zis = [1.]

    ne = numpy.asarray(ne)
    Te = numpy.asarray(Te)
    ni = numpy.asarray(ni)
    Ti = numpy.asarray(Ti)
    Zeff = numpy.asarray(Zeff)

    if inductive_jphi is not None:
        inductive_jphi = numpy.asarray(inductive_jphi).copy()

    # Calculate Pressure [Pa]
    # p = n * T * k_B. Since T is in eV, k_B is essentially elementary charge e
    pressure = (EC * ne * Te) + (EC * ni * Ti) # Kinetic profiles same length

    psi_N = _validate_grid(pressure, 'pressure', x=x) # coord is 'psi_n' here

    # Equilibrium quantities are sampled on the profile grid, with endpoints clipped
    # because the flux-surface tracer cannot resolve the axis or separatrix
    psi_eval = numpy.clip(psi_N, psi_pad, 1.0 - psi_pad)
    if numpy.any(numpy.diff(psi_eval) <= 0.0):
        raise ValueError("psi_pad ({0}) exceeds the first/last psi_N interval".format(psi_pad))

    def current_scaling_objective(alpha, jphi_ind, jphi_bs, psi_N, target_ip, geom):
        '''Objective function to match total Ip: exact I_p of TokaMaker jphi (eqs. A5, A9c).'''
        jphi_total = (alpha * jphi_ind) + jphi_bs
        dIdA = get_dIdA_from_jphi(jphi_total, *geom)
        ip_computed = mygs.compute_flux_integral(psi_N, dIdA)
        return ip_computed - target_ip

    def calculate_profiles_and_bootstrap(include_jbs):
        '''
        Main physics calculation:
        1. Gets geometry from current equilibrium (self).
        2. Calculates gradients.
        3. Calls Sauter bootstrap model.
        4. Scales inductive current to match Ip_target.
        '''
        # Get geometry and flux functions
        _, f, _, _, pp_eq = mygs.get_profiles(psi=psi_eval)
        if use_sauter_eps:
            _, fc, r_avgs, b_avgs, eps = mygs.sauter_fc(psi=psi_eval, return_eps=True)
        else:
            warn(
                "Using use_sauter_eps = False introduces error to the bootstrap calculation in highly elongated plasmas, "
                "use_sauter_eps = True recommended",
                UserWarning,
                stacklevel=2,
            )
            _, fc, r_avgs, b_avgs = mygs.sauter_fc(psi=psi_eval)
            eps = r_avgs['<a>'] / r_avgs['<R>']
        
        # Geometry terms
        ft = 1 - fc 
        _, qvals, ravgs_q, _, _, _ = mygs.get_q(psi=psi_eval)
        R_avg = ravgs_q['<R>']
        fsa = mygs.get_fsa(psi=psi_eval)
        R_geo = 0.5*(fsa['R_min'] + fsa['R_max'])  # major radius in nu*, as eps = r/R_geo

        # Gradients (using raw psi for derivatives); edge_order=2 is required, the
        # first-order default is badly inaccurate at the axis and separatrix
        psi_range = mygs.psi_bounds[1] - mygs.psi_bounds[0]
        if psi_range == 0.0:
            raise ValueError("Degenerate equilibrium: psi_bounds are equal")

        pprime_local = numpy.gradient(pressure, psi_N, edge_order=2) / psi_range

        jphi_bs_raw = numpy.zeros_like(pressure)
        jphi_pd_raw = numpy.zeros_like(pressure)

        if include_jbs:
            dn_e_dpsi = numpy.gradient(ne, psi_N, edge_order=2) / psi_range
            dT_e_dpsi = numpy.gradient(Te, psi_N, edge_order=2) / psi_range
            dn_i_dpsi = numpy.gradient(ni, psi_N, edge_order=2) / psi_range
            dT_i_dpsi = numpy.gradient(Ti, psi_N, edge_order=2) / psi_range

            if use_OMFIT_sauter:
                jdotB_bs = sauter_bootstrap( # legacy OMFIT implementation
                    psi_N=psi_N, Te=Te, Ti=Ti, ne=ne, p=pressure,
                    nis=[ni], Zis=Zis, Zeff=Zeff, gEQDSKs=[None],
                    psiraw=psi_N * psi_range + mygs.psi_bounds[0],
                    R=R_geo, eps=eps, q=qvals, fT=ft, I_psi=f,
                    nt=1, version='neo_2021', debug_plots=False,
                    return_units=True, return_package=False,
                    charge_number_to_use_in_ion_collisionality='Koh',
                    charge_number_to_use_in_ion_lnLambda='Zavg',
                    dT_e_dpsi=dT_e_dpsi, dT_i_dpsi=dT_i_dpsi,
                    dn_e_dpsi=dn_e_dpsi, dnis_dpsi=[dn_i_dpsi]
                )[0]
            else:
                # Coulomb logarithm: NRL formulary (ln_lambda_model = 1) or Sauter 1999 eqs. 18d-18e (2)
                ln_le, ln_lii = calculate_ln_lambda(
                    Te, Ti, ne, ni, Zeff,
                    electron_lnLambda_model='sauter' if ln_lambda_model == 2 else 'NRL',
                    ion_lnLambda_model='unity' if ion_charge_model == 2 else 'Zavg',
                    floor=None if ln_lambda_model == 2 else 10.0,
                )

                # Ion collisionality: Koh multi-species formula (ion_charge_model = 1) or main-ion charge (2)
                Zdom = 1.0  # main-ion charge: hydrogen isotopes only
                Zavg = ne / ni
                Zion = (Zdom**2 * Zavg * Zeff)**0.25
                if ion_charge_model == 2:
                    Zion = Zdom
                nu_i_star = (4.90e-18 * numpy.abs(qvals) * R_geo * ni
                            * Zion**4 * ln_lii / (Ti**2 * eps**1.5))

                # Electron collisionality
                nu_e_star = (6.921e-18 * numpy.abs(qvals) * R_geo * ne
                            * Zeff * ln_le / (Te**2 * eps**1.5))

                jdotB_bs, _ = redl_bootstrap( # Redl 2021 or Sauter 1999 coefficients (bs_model)
                    psi_N=psi_N, Te=Te, Ti=Ti, ne=ne, ni=ni,
                    pe=EC*(ne*Te), pi=EC*(ni*Ti),
                    Zeff=Zeff, R=R_geo, q=qvals, eps=eps, fT=ft, I_psi=f,
                    dT_e_dpsi=dT_e_dpsi, dT_i_dpsi=dT_i_dpsi,
                    dn_e_dpsi=dn_e_dpsi, dn_i_dpsi=dn_i_dpsi,
                    ln_lambda_e=ln_le, ln_lambda_ii=ln_lii,
                    # No Zeff_override -- OMFIT preserves input Zeff
                    nu_e_star_override=nu_e_star,
                    nu_i_star_override=nu_i_star,
                    use_legacy_L34=False, # L34 = L31 (correct Redl 2021)
                    use_sign_q=False, # <j.B> is odd in F through I_psi
                    formula_form='jboot1', # no d(ln ne)=d(ln ni) assumption
                    coefficient_model=coefficient_model,
                )

            # Redl jdotB_bs -> TokaMaker jphi = <j_phi> (doc_tokamaker_current_conventions.md eq. A7):
            # field-aligned F<1/R>/<B^2> * jdotB_bs plus the pressure-driven part P'(<R> - F^2<1/R>/<B^2>)
            inv_R, B2 = ravgs_q['<1/R>'], b_avgs[1]
            jphi_pd_raw = numpy.nan_to_num(pp_eq * (R_avg - f**2 * inv_R / B2), nan=0.0)
            jphi_bs_raw = numpy.nan_to_num(jdotB_bs * f * inv_R / B2, nan=0.0)

            # Extrapolate to LCFS/axis to match fortran solve
            jphi_bs_raw = _extrap_jbs_boundaries(psi_N, jphi_bs_raw)
            jphi_pd_raw = _extrap_jbs_boundaries(psi_N, jphi_pd_raw)

        def scaled(j):
            # As the Fortran solve: scaling (and isolation) act on the field-aligned part; p'G is added whole
            return scale_jbs * j + jphi_pd_raw

        # Scale Currents to match Ip
        current_jphi_target = inductive_jphi if inductive_jphi is not None else numpy.zeros_like(pressure)

        jphi_bs = numpy.zeros_like(jphi_bs_raw)

        if include_jbs:
            if isolate_edge_jbs:
                if parameterize_jbs:
                    res = analyze_bootstrap_edge_spike(psi_N, jphi_bs_raw, diagnostic_plots=diagnostic_plots)
                    jphi_bs = scaled(res['parameterized_spike'])
                    if diagnose_bs:
                        popt = res['gaussian_params']
                        amp, center, width, offset, sk, y_sep, bw = popt
                        print(f'  [edge_spike_fit_ext]'
                              f' amp={amp:.6E} center={center:.6E} width={width:.6E}'
                              f' offset={offset:.6E} sk={sk:.6E} y_sep={y_sep:.6E}'
                              f' bw={bw:.6E}')
                        print('  [edge_spike_profile_ext] i  psi_N(std)    jphi_bs_raw[A/m2]  j_spike_masked[A/m2]  parameterized_spike[A/m2]')
                        for _i, (_p, _r, _m, _v) in enumerate(
                                zip(psi_N, jphi_bs_raw, res['masked_spike'], res['parameterized_spike']), 1):
                            print(f'   {_i:4d}   {_p:.5E}   {_r:.5E}   {_m:.5E}   {_v:.5E}')
                else:
                    res = analyze_bootstrap_edge_spike(psi_N, jphi_bs_raw)
                    jphi_bs = scaled(res['masked_spike'])
            else:
                jphi_bs = scaled(jphi_bs_raw)

        # Solve for alpha: Ip(alpha * jphi_ind + jphi_bs) = Ip_target
        try:
            sol = root_scalar(current_scaling_objective,
                                args=(current_jphi_target, jphi_bs, psi_N, Ip_target,
                                      (pp_eq, R_avg, ravgs_q['<1/R>'], ravgs_q['<1/R^2>'])),
                                bracket=[1.0, 10. * Ip_target],
                                method='brentq', rtol=1e-6)
            alpha_opt = sol.root
        except ValueError:
            if verbose:
                print("WARNING: Root scalar failed to bracket. Defaulting to alpha=1.0")
            alpha_opt = 1.0

        jphi_ind = alpha_opt * current_jphi_target
        matched_jphi = jphi_ind + jphi_bs

        # Package results
        pp_dict = {'type': 'linterp', 'x': psi_N, 'y': pprime_local / pprime_local[0]}
        ffp_dict = {'type': 'jphi-linterp', 'x': psi_N, 'y': numpy.nan_to_num(matched_jphi)}

        return pp_dict, ffp_dict, jphi_bs_raw, jphi_pd_raw, jphi_ind, jphi_bs

    # --- Main Execution Flow ---
    mygs.set_targets(Ip=Ip_target, pax=pressure[0] - pressure[-1])

    if inductive_jphi is not None:

        if verbose:
            print('\n >>> Matching input core j_phi with G-S solution')

        # Calculate new profiles
        pp_prof, ffp_prof, jphi_bs_raw, jphi_pd_raw, jphi_ind, jphi_bs = calculate_profiles_and_bootstrap(
            include_jbs=True
        )

        # Enforce P' edge condition
        pp_prof['y'][-1] = 0.

        ffp_prof['type'] = 'jphi-linterp'
        ffp_prof['y'] = jphi_ind + jphi_bs

        pax_target = pressure[0] - pressure[-1]  # P = 0 at the LCFS: target the drop

        # Run through once for better profile convergence
        solve_jphi(mygs,ffp_prof,pp_prof,Ip_target,pax_target,F0=F0)

        # Calculate new profiles
        pp_prof, ffp_prof, jphi_bs_raw, jphi_pd_raw, jphi_ind, jphi_bs = calculate_profiles_and_bootstrap(
            include_jbs=True
        )

        # Enforce P' edge condition
        pp_prof['y'][-1] = 0.

        if verbose:
            print('\n >>> Finding optimal j_phi scale factor')
        # Find optimal jphi scale
        final_scale_j0, final_jphi = find_optimal_scale(mygs,
            psi_N, pressure, ffp_prof, pp_prof, jphi_ind,
            Ip_target, psi_pad, jphi_bs=jphi_bs,
            diagnostic_plots=diagnostic_plots, verbose=verbose
        )
        # Ip-scale secant removed as redundant; core-j0 scaling retained.
        final_scale_Ip = 1.0

        if verbose:
            print('\n >>> Iterating on H-mode equilibrium solution')

        for n in range(iterations):
            # Calculate new profiles
            pp_prof, ffp_prof, jphi_bs_raw, jphi_pd_raw, jphi_ind, jphi_bs = calculate_profiles_and_bootstrap(
                include_jbs=True
            )

            # Enforce P' edge condition
            pp_prof['y'][-1] = 0.

            matched_input_jphi = final_scale_j0*jphi_ind + jphi_bs
            ffp_prof['type'] = 'jphi-linterp'
            ffp_prof['y'] = matched_input_jphi

            scaled_Ip_target = Ip_target*final_scale_Ip
            pax_target = pressure[0] - pressure[-1]  # P = 0 at the LCFS: target the drop

            solve_jphi(mygs,ffp_prof,pp_prof,scaled_Ip_target,pax_target,F0=F0)

            # Check Convergence
            _, f, fp, _, pp = mygs.get_profiles(psi=psi_eval)
            _, _, ravgs, _, _, _ = mygs.get_q(psi=psi_eval)

            jphi_total = get_jphi_from_GS(f*fp, pp, ravgs['<R>'], ravgs['<1/R>'])

            if diagnostic_plots:
                plt.figure()
                plt.plot(psi_N, matched_input_jphi/1e6, linestyle='--', label=r'Input $j_\phi$')
                plt.plot(psi_N, jphi_total/1e6, label=r'Output $j_\phi$')
                plt.title(f'Iteration {n}')#', Ip error: {Ip_err:.3f} %')
                plt.legend()
                plt.xlabel(r'$\hat \psi$')
                plt.ylabel(r'$j_\phi$ [MA/m$^2$]')
                plt.grid(ls=':')
                plt.show()
    else:
        raise ValueError("inductive_jphi must be specified.")

    # jphi_total is the GS output; the last solve's input is scale_j0*jphi_ind + jphi_bs (with p'G here)
    return _BootstrapResults(psi_n=psi_N,
                             jphi_total=jphi_total,
                             jphi_bs_raw=jphi_bs_raw,
                             jphi_pd_raw=jphi_pd_raw,
                             jphi_bs=jphi_bs - jphi_pd_raw,
                             jphi_pd=jphi_pd_raw,
                             jphi_ind=jphi_ind,
                             scale_j0=final_scale_j0,
                             scale_Ip=final_scale_Ip)


def _saw_reset_1d(rho, q, itor, area, c1, q_s, dq=0.03, ramp=0.01, rule=2):
    r'''! Fortran 1-D sawtooth q reset (grad_shaf_bootstrap::saw_reset_1d) on given profiles, axis first

    @param rule 1 = fuse (axis to rho_m), 2 = local (each dip, two-sided)
    @result (q_new, dj, dict(rho_s, rho_m, rho_out, n_dips, w, wr, ierr)); dj in the units of itor/area divided by c1,
      wr the per-node reset weight, ierr nonzero if the reset failed (then q_new = q and dj = 0)
    '''
    from ._interface import tokamaker_saw_reset_1d
    arrs = [numpy.ascontiguousarray(a, dtype=numpy.float64) for a in (rho, q, itor, area, c1)]
    n = arrs[0].size
    if any(a.size != n for a in arrs):
        raise ValueError('rho, q, itor, area and c1 must have the same length')
    q_new, dj, wr, scal = numpy.zeros(n), numpy.zeros(n), numpy.zeros(n), numpy.zeros(5)
    ierr = c_int()
    tokamaker_saw_reset_1d(n, *arrs, float(q_s), float(dq), float(ramp), int(rule), q_new, dj, wr, scal, ctypes.byref(ierr))
    return q_new, dj, {'rho_s': scal[0], 'rho_m': scal[1], 'rho_out': scal[4], 'n_dips': int(scal[2]), 'w': scal[3], 'wr': wr,
                       'ierr': ierr.value}
