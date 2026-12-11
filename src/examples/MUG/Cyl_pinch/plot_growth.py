#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Compute the growth rate of the external kink from the history file of a
# MUG_cyl_pinch run and compare it to the ideal MHD growth rate of the flat-current model.
#
# The growth rate is fit to the kinetic energy, which grows as exp(2*gamma*t),
# over the last part of the run (after the initial transient has decayed). If the
# run used energy rescaling (escale), the unscaled energies are first
# reconstructed from the ratio of the recorded total energy to escale (taken
# from the history file header, or from --escale for full precision). The
# reference growth rate and Alfven time are read from the first line of the
# equilibrium file written by create_eq.py, unless given on the command line.
#
# Usage: python plot_growth.py [--hist_file xmhd.hist] [--eq_file kink_eq.dat]
#------------------------------------------------------------------------------
import argparse
import numpy as np
from scipy.constants import mu_0
import matplotlib.pyplot as plt
from OpenFUSIONToolkit.io import histfile

parser = argparse.ArgumentParser(description="Plot growth of external kink in MUG_cyl_pinch")
parser.add_argument("--hist_file", type=str, default="xmhd.hist", help="History file")
parser.add_argument("--eq_file", type=str, default="kink_eq.dat", help="Equilibrium file (from create_eq.py)")
parser.add_argument("--gamma_ref", type=float, default=None, help="Reference growth rate [1/s] (default: from eq_file)")
parser.add_argument("--tau_A", type=float, default=None, help="Alfven time [s] (default: from eq_file)")
parser.add_argument("--escale", type=float, default=None,
                    help="Energy rescaling value [J] used in the run (default: from hist_file header, which has 4 digits)")
parser.add_argument("--fit_frac", type=float, default=0.5, help="Fraction of run (from end) used for fit")
parser.add_argument("--save", type=str, default=None, help="Save figure to file")
args = parser.parse_args()

# Reference values from the header of the equilibrium file
if (args.gamma_ref is None) or (args.tau_A is None):
    with open(args.eq_file, 'r') as fid:
        header = fid.readline().split()
    if len(header) < 3:
        raise ValueError('No reference values in "{0}", rerun create_eq.py or pass --gamma_ref and --tau_A'.format(args.eq_file))
    if args.gamma_ref is None:
        args.gamma_ref = float(header[1])
    if args.tau_A is None:
        args.tau_A = float(header[2])

hist = histfile(args.hist_file)
time = np.asarray(hist['time'])
ven = np.asarray(hist['ven'])
men = np.asarray(hist['men'])
# Undo energy rescaling: each step starts from total energy E0, so the growth over
# a step is the ratio of the total energy recorded at the next step to E0
E0 = None
for line in hist.header:
    if line.strip('# ').startswith('E0 ='):
        E0 = float(line.split('=')[1])
if args.escale is not None:
    E0 = args.escale
if E0 is not None:
    etot = ven + men/mu_0
    unscaled = etot[0]*np.cumprod(np.concatenate(([1.0], etot[1:]/E0)))
    ven = ven*unscaled/etot
    men = men*unscaled/etot
# Drop samples before the first solve (zero kinetic energy)
valid = ven > 0.0
time, ven, men = time[valid], ven[valid], men[valid]

# Fit growth rate to kinetic energy
fit_mask = time >= time[-1]*(1.0-args.fit_frac)
fit = np.polyfit(time[fit_mask], np.log(ven[fit_mask]), 1)
gamma = fit[0]/2.0
# Instantaneous growth rate
gamma_inst = 0.5*np.gradient(np.log(ven), time)

print('Growth rate (MUG)          = {0:.4E} [1/s] (gamma*tau_A = {1:.4f})'.format(gamma, gamma*args.tau_A))
has_ref = args.gamma_ref > 0.0
if has_ref:
    print('Growth rate (reference)    = {0:.4E} [1/s] (gamma*tau_A = {1:.4f})'.format(args.gamma_ref, args.gamma_ref*args.tau_A))
    print('Relative difference        = {0:.2f}%'.format((gamma/args.gamma_ref-1.0)*100.0))
else:
    print('Reference mode is stable (gamma_ref = 0), no comparison made')

t_us = time*1.E6
fig, ax = plt.subplots(2, 1, sharex=True, figsize=(6, 6), constrained_layout=True)
ax[0].semilogy(t_us, ven, label='Kinetic')
ax[0].semilogy(t_us, men, label='Magnetic (perturbed)')
ax[0].semilogy(t_us[fit_mask], np.exp(np.polyval(fit, time[fit_mask])), 'k--', label='Fit')
ax[0].set_ylabel('Energy [arb.]')
ax[0].legend(loc='lower right')
ax[1].plot(t_us, gamma_inst*args.tau_A, label='MUG')
if has_ref:
    ax[1].axhline(args.gamma_ref*args.tau_A, color='k', linestyle='--', label='Ideal MHD (flat current)')
    ax[1].set_ylim(0.0, 2.0*args.gamma_ref*args.tau_A)
ax[1].set_ylabel(r'$\gamma \tau_A$')
ax[1].set_xlabel(r'Time [$\mu$s]')
ax[1].legend(loc='lower right')
if args.save is not None:
    fig.savefig(args.save, dpi=150)
else:
    plt.show()
