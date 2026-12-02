#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# ThinCurr tests: JAMfit filament current reconstruction from synthetic magnetics (one filament in a torus)
import os
import numpy as np
from thincurr_testing import mp_run

# Files written by the JAMfit case, removed before and after each run so stale caches are never reused
JAMFIT_RUN_FILES = ('jamfit_floops.loc', 'jamfit_Mcoil.save', 'jamfit_L.save', 'jamfit_reduced_model.h5',
                    'first_reduced_model_temp.h5', 'floops.hist', 'jumpers.hist', 'oft_xdmf.0001.h5')

# Case setup, following the one_filament JAMfit example on the small test torus (R0 = 1 m, a = 0.5 m)
R0 = 1.0                    # major radius of the torus and of the filament [m]
NUM_SENSORS = 16            # poloidal Mirnov probes at toroidal angle 0
R_PROBE = 0.4               # minor radius of the probe circle [m], inside the wall
NUM_NON_FIL_COILS = 2       # upper and lower coils, listed before the filament in oft_in_jamfit.xml
NUM_MODES = 2               # wall eigenmodes kept in the reduced model
INITIAL_NUM_EIGS = 10       # wall eigenmodes computed before choosing the NUM_MODES to keep
DT = 2.E-4                  # time step [s]
NSTEPS = 200                # 40 ms
# Waveforms: time [s], upper coil [A], lower coil [A], filament [A]; flat top of the filament from 5 to 15 ms
TIME_PTS = np.array([0.0, 0.005, 0.015, 0.020, 0.040])
UPPER_WAVE = np.full(5, 1.E3)
LOWER_WAVE = np.full(5, 1.E3)
FIL_WAVE = np.array([0.0, 1.E6, 1.E6, 0.0, 0.0])


def _remove_run_files():
    for filename in JAMFIT_RUN_FILES:
        if os.path.isfile(filename):
            os.remove(filename)
    for filename in os.listdir('.'):
        if filename.endswith('.rst') or filename.endswith('.xmf'):
            os.remove(filename)


def run_jamfit_one_filament(mp_q):
    '''Synthetic data from the full ThinCurr model, a reduced wall model from its dominant eigenmodes, and lstsq
    reconstructions at every measurement time for a weak and a strong Ip constraint'''
    try:
        _remove_run_files()
        from OpenFUSIONToolkit import OFT_env
        from OpenFUSIONToolkit.ThinCurr.JAMfit import JAMfit
        from OpenFUSIONToolkit.ThinCurr.sensor import Mirnov
        myOFT = OFT_env(nthreads=-1)
        # B0 only sets F0 in TokaMaker, which this case does not use
        jam_obj = JAMfit('oft_in_jamfit.xml', 'tw_test-torus.h5', 'jamfit_test_tokamaker_mesh.h5', 1.0, R0, oft_env=myOFT)

        # Mirnov probes measuring the poloidal field, normal (-sin, 0, cos) at poloidal angle theta
        theta = (np.arange(NUM_SENSORS) + 0.5)*2.0*np.pi/NUM_SENSORS
        sensors = []
        for i, th in enumerate(theta):
            sensors.append(Mirnov(np.r_[R0 + R_PROBE*np.cos(th), 0.0, R_PROBE*np.sin(th)],
                                  np.r_[-np.sin(th), 0.0, np.cos(th)], 'Bp_{0}'.format(i + 1)))
        floops_file = jam_obj.set_sensors(sensors, floops_path='jamfit_floops.loc')
        jam_obj.setup_JAMfit(floops_file, mcoil_cache='jamfit_Mcoil.save', lmat_cache='jamfit_L.save')

        # Synthetic signals from the full wall model (no noise, so the result is deterministic)
        all_currs = np.column_stack((TIME_PTS, UPPER_WAVE, LOWER_WAVE, FIL_WAVE))
        hist = jam_obj.gen_synthetic_data(all_currs, DT, NSTEPS, s_freq=NSTEPS, p_freq=50)
        time_meas = np.asarray(hist['time'])
        signals = np.column_stack([hist['Bp_{0}'.format(i + 1)] for i in range(NUM_SENSORS)])
        coil_meas = np.column_stack((np.interp(time_meas, TIME_PTS, UPPER_WAVE),
                                     np.interp(time_meas, TIME_PTS, LOWER_WAVE)))
        ip_meas = np.interp(time_meas, TIME_PTS, FIL_WAVE)

        _, mode_info = jam_obj.create_from_runTD_top_modes(NUM_MODES, 'jamfit_reduced_model.h5', all_currs, DT, NSTEPS,
                                                           initial_num_eigs=INITIAL_NUM_EIGS, s_freq=NSTEPS, p_freq=5)

        # Sensor weights: 1% of each probe's peak signal, as in the example; tiny Tikhonov factors
        sigma = 0.01*np.abs(signals).max(axis=0)
        prep = jam_obj.prepare_lstsq(sigma, NUM_NON_FIL_COILS, 1.E-8, 1.E-8)
        fil = {}
        wall = {}
        for ip_weight in (1.0, 1.E4):
            fil[ip_weight] = np.zeros(len(time_meas))
            wall[ip_weight] = np.zeros((len(time_meas), NUM_MODES))
            for t_idx in range(len(time_meas)):
                curr_fil, curr_wall, _, _ = jam_obj.solve_lstsq(prep, signals[t_idx, :], ip_meas[t_idx],
                                                                coil_meas[t_idx, :], ip_weight)
                fil[ip_weight][t_idx] = curr_fil[0]
                wall[ip_weight][t_idx, :] = curr_wall

        # Fitted signals from the reduced model: wall part + coil part (coils then filament) [T]
        Ms = jam_obj.torus_reduced.Ms[:, :NUM_SENSORS]
        Msc = jam_obj.torus_reduced.Msc[:, :NUM_SENSORS]
        fitted = wall[1.0] @ Ms + np.column_stack((coil_meas, fil[1.0])) @ Msc
        result = {
            'time': time_meas,
            'ip': ip_meas,
            'signals': signals,
            'fitted': fitted,
            'fil_weak': fil[1.0],
            'fil_strong': fil[1.E4],
            'eig_inds': list(mode_info['eig_inds']),
        }
    except BaseException as e:
        print(e)
        result = None
    _remove_run_files()
    mp_q.put(result)


def test_jamfit_one_filament():
    '''JAMfit end to end on one filament inside the test torus with two coils (the one_filament example):
    set_sensors/setup_JAMfit, gen_synthetic_data with the full wall model, create_from_runTD_top_modes, then
    prepare_lstsq/solve_lstsq at every time. Checked against the known truth, not stored numbers: with a weak Ip
    constraint the sensors alone recover the filament current on the flat top and the fitted signals match the
    measured ones; with a strong Ip constraint the filament current follows the given Ip.'''
    result = mp_run(run_jamfit_one_filament, (), timeout=300)
    assert result is not None
    assert len(result['eig_inds']) == NUM_MODES
    # Flat top of the filament current, away from the ramps where the wall currents change fastest
    flat_top = (result['time'] > 0.006) & (result['time'] < 0.015)
    assert flat_top.sum() > 0
    ip = result['ip'][flat_top]

    # Weak Ip constraint: error comes only from truncating the wall to NUM_MODES eigenmodes
    ip_err_weak = np.max(np.abs(result['fil_weak'][flat_top] - ip)/ip)
    print('Max relative Ip error on the flat top (ip_weight = 1): {0:.3e}'.format(ip_err_weak))
    assert ip_err_weak < 2.E-3

    sig = result['signals'][flat_top, :]
    sig_err = np.linalg.norm(result['fitted'][flat_top, :] - sig)/np.linalg.norm(sig)
    print('Relative sensor fit error on the flat top: {0:.3e}'.format(sig_err))
    assert sig_err < 1.E-2

    # Strong Ip constraint: the Ip row dominates the sensor rows
    ip_err_strong = np.max(np.abs(result['fil_strong'][flat_top] - ip)/ip)
    print('Max relative Ip error on the flat top (ip_weight = 1E4): {0:.3e}'.format(ip_err_strong))
    assert ip_err_strong < 1.E-5
