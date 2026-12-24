#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Shared helpers for MUG tests: input templates and runners for the 3-D wave cases, validation of error norms and
# plot output
import os
import sys
import math
import h5py
test_dir = os.path.abspath(os.path.dirname(__file__))
sys.path.append(os.path.abspath(os.path.join(test_dir, '..', '..')))
from oft_testing import run_OFT
from OpenFUSIONToolkit.io import histfile


def validate_errors(results_file, expected, factor):
    '''Check errors written by a test program, one per line, against their expected values

    `expected` is a sequence of (name, expected error) pairs in file order, and each error
    may exceed its expected value by at most `factor`. Non-finite errors always fail.
    '''
    retval = True
    with open(results_file, 'r') as fid:
        for name, err_exp in expected:
            err_test = float(fid.readline())
            if not math.isfinite(err_test) or err_test > factor*err_exp:
                print("FAILED: {0} error too high!".format(name))
                print("  Expected = {0:.8E}".format(err_exp))
                print("  Actual =   {0:.8E}".format(err_test))
                retval = False
    return retval


def validate_mug_output(steps_exp=11, linear=False, two_temp=False):
    '''Check the number of time steps and fields in the MUG plot group of `oft_xdmf.0001.h5`

    Linear runs must also output the equilibrium field (`B0`) and two-temperature runs the
    electron temperature (`Te`).
    '''
    retval = True
    step_count = 0
    B0_found = False
    Te_found = False
    with h5py.File("{0}.{1}.h5".format('oft_xdmf',str(1).zfill(4)),'r') as h5_file:
        if 'mug' in h5_file:
            for _, mesh_obj in h5_file['mug'].items():
                if mesh_obj['TYPE'][()] > 30:
                    for i in range(9999):
                        timestep = mesh_obj.get('{0:04d}'.format(i),None)
                        if timestep is None:
                            break
                        step_count += 1
                        if 'B0' in timestep:
                            B0_found = True
                        if 'Te' in timestep:
                            Te_found = True
        else:
            print('FAILED: "mug" plot group not found in output file')
            retval = False
    if step_count != steps_exp:
        print("FAILED: Incorrect number of time steps!")
        print("  Expected = {0}".format(steps_exp))
        print("  Actual =   {0}".format(step_count))
        retval = False
    if linear and (not B0_found):
        print("FAILED: Linearization plot fields missing for linear run!")
        retval = False
    if two_temp and (not Te_found):
        print("FAILED: Te plot field missing for two-temperature run!")
        retval = False
    return retval


# Input for a traveling sound wave in a triply periodic box (test_sound.F90, test_sound_lag.F90)
SOUND_TEMPLATE = """
&runtime_options
 ppn=1
 debug={debug}
 test_run=T
 use_petsc={petsc}
/

&mesh_options
 meshname='cube'
 cad_type=92
 nlevels={nlevels}
 nbase={nbase}
 grid_order=1
/

&cube_options
 mesh_type={mesh_type}
 ni=1,1,4
 rscale=1.,1.,2.
 shift=-0.5,-0.5,-1.
 ref_per={ref_per}
/

&test_sound_options
 order={order}
 minlev={minlev}
 delta=1.e-3
 linear={linear}
 two_temp={two_temp}
/

&xmhd_options
 xmhd_jcb=F
 xmhd_advec=F
 xmhd_adv_den=T
 xmhd_adv_temp=T
 xmhd_hall=F
 xmhd_visc_heat=F
{rep_options} vbc='{vbc}'
 dt={dt}
 eta=1.
 nu_par=1.e-3
 nsteps={nsteps}
 rst_freq=25
 lin_tol={lin_tol}
 nl_tol=1.E-5
 nu_xmhd={nu_mhd}
 nclean=500
 rst_ind=0
 maxextrap=2
 kappa_par=1.d-6
 kappa_perp=1.d-6
 ittarget=100
 xmhd_mfnk={mfnk}
/

&xmhd_plot_options
 t0=.9e-5
 dt=1.e-5
 rst_start=0
 rst_end={nsteps}
/
"""

# Input for a traveling shear Alfven wave in a triply periodic box (test_alfven.F90, test_alfven_lag.F90)
ALFVEN_TEMPLATE = """
&runtime_options
 ppn=1
 debug={debug}
 test_run=T
 use_petsc={petsc}
/

&mesh_options
 meshname='cube'
 cad_type=92
 nlevels={nlevels}
 nbase={nbase}
 grid_order=1
/

&cube_options
 mesh_type={mesh_type}
 ni=1,2,4
 rscale=1.,1.,2.
 shift=-0.5,-0.5,-1.
 ref_per=T,T,T
/

&test_alfven_options
 order={order}
 minlev={minlev}
 delta=1.e-3
 linear={linear}
{test_options}/

&xmhd_options
 xmhd_jcb=T
 xmhd_advec=F
 xmhd_hall=F
 xmhd_adv_temp=F
 xmhd_adv_den=F
{rep_options} vbc='{vbc}'
 dt={dt}
 eta={eta}
 nsteps={nsteps}
 rst_freq={rst_freq}
 lin_tol={lin_tol}
 nl_tol=1.E-5
 nu_xmhd={nu_mhd}
 nclean={nclean}
 rst_ind={rst_ind}
 maxextrap={maxextrap}
 ittarget={ittarget}
 xmhd_mfnk={mfnk}
/

&xmhd_plot_options
 t0={plot_t0}
 dt=1.e-5
 rst_start={rst_start}
 rst_end={rst_end}
/
"""

# Magnetic field representation of the 3-D xMHD modules: the mixed H(curl)/Lagrange module (xmhd) and the nodal
# Lagrange module (xmhd_lag), which adds a divergence cleaning term (k_db) to the induction equation
REPRESENTATIONS = ('hcurl', 'lagrange')


def namelist_flag(value):
    return 'T' if value else 'F'


def mpi_ranks(nbase, nlevels):
    '''Two ranks when the mesh has a distributed level: the level above nbase is the base mesh distributed over the
    processes (a transfer level, not a refinement), so MPI runs reproduce the serial errors'''
    return 2 if nbase != nlevels else 1


def mug_command(exe, nlevels, order, minlev, petsc=False, xml=None):
    '''Command line for a 3-D xMHD test program, with an XML file selecting a fast preconditioner

    The tests do not need to exercise the default preconditioners, so native runs use a block-Jacobi/LU
    preconditioner: inside one GMRES iteration (`oft_in_xmhd.xml`) on a single level, or as the GMRES smoother of a
    multigrid preconditioner (`oft_in_xmhd_mg.xml`). The FE levels run from `minlev` to the mesh levels plus
    `order-1`. PETSc runs keep the default preconditioners unless an explicit `xml` file is provided.
    '''
    if xml is not None:
        if xml:
            return "{0} oft.in {1}".format(exe, xml)
        return exe
    if petsc:
        return exe
    if nlevels + order - 1 > minlev:
        return "{0} oft.in oft_in_xmhd_mg.xml".format(exe)
    return "{0} oft.in oft_in_xmhd.xml".format(exe)


def sound_setup(representation,nbase,nlevels,order,minlev,nu_mhd='-1',linear=False,mf=False,petsc=False,hex_mesh=False,two_temp=False,
                periodic=True,xml=None,nparts=1,dt='1.e-6',nsteps=100,extra_options='',vbc='all',
                debug=0,return_stdout=False,expect_abort=None):
    '''Write the input for a traveling sound wave and run test_sound (`representation` 'hcurl') or test_sound_lag
    ('lagrange')

    `nu_mhd` gives the multigrid smoother iterations per level. Matrix-free Jacobian products (`mf`, nonlinear runs
    only) are finite-difference approximations, so the linear tolerance is relaxed. `periodic=False` replaces the
    triply periodic box by a box with walls (the wave is then no longer a solution, so errors are regression values
    only), `xml` replaces the XML file of native runs, `nparts` sets the number of local partitions per process
    (`xmhd_nparts`), `dt`, `nsteps`, and `extra_options` override the time step, step count, and extra namelist
    entries, `vbc` sets the velocity boundary condition ('all', 'norm', 'tang', or 'xml'), `debug` sets
    the OFT runtime debug verbosity, `return_stdout` also returns standard output, and `expect_abort` asserts an
    expected `oft_abort` message.
    '''
    exe, rep_options, timeout = {'hcurl': ('./test_sound', " bbc='bc'\n nu_visc=0.\n", 2000),
                                 'lagrange': ('./test_sound_lag', " bbc='bc'\n nu_visc=0.\n k_db=1.\n", 1000)}[representation]
    # Start linear BDF2 runs with a backward Euler step
    if linear:
        rep_options += " xmhd_lin_euler_start=T\n"
    if extra_options:
        rep_options += extra_options
    lin_tol = '1.E-12'
    mfnk = False
    if (not linear) and mf:
        lin_tol = '1.E-9'
        mfnk = True
    nprocs = mpi_ranks(nbase, nlevels)
    if nparts > 1:
        # Total partitions per FE level, divided across processes
        rep_options += " xmhd_nparts={0}\n".format(','.join([str(nparts*nprocs)]*(nlevels+order-1)))
    os.chdir(test_dir)
    with open('oft.in','w+') as fid:
        fid.write(SOUND_TEMPLATE.format(nbase=nbase, nlevels=nlevels, order=order, minlev=minlev, nu_mhd=nu_mhd,
                                        linear=namelist_flag(linear), dt=str(dt), nsteps=str(nsteps), lin_tol=lin_tol,
                                        mfnk=namelist_flag(mfnk), petsc=namelist_flag(petsc),
                                        mesh_type=(2 if hex_mesh else 1), two_temp=namelist_flag(two_temp),
                                        rep_options=rep_options, ref_per=('T,T,T' if periodic else 'F,F,F'),
                                        vbc=vbc, debug=debug))
    return run_OFT(mug_command(exe, nlevels, order, minlev, petsc, xml), nprocs, timeout,
                   return_stdout=return_stdout, expect_abort=expect_abort)


def validate_sound(nerr_exp,terr_exp,verr_exp,steps_exp=11,linear=False,two_temp=False):
    '''Density, temperature and velocity errors of a sound wave run, and its plot output; the errors are regression
    values from a reference run and each may exceed its stored value by up to 1%'''
    errors_ok = validate_errors('sound.results', (('Density', nerr_exp), ('Temperature', terr_exp), ('Velocity', verr_exp)), 1.01)
    output_ok = validate_mug_output(steps_exp, linear=linear, two_temp=two_temp)
    return errors_ok and output_ok


def alfven_setup(representation,nbase,nlevels,order,minlev,nu_mhd='-1',linear=False,mf=False,petsc=False,hex_mesh=False,
                 bdf2=True,vel_scale=None,temp_scale=None,lin_tol=None,nsteps=125,rst_ind=0,rst_freq=125,plot_t0='.9e-5',
                 escale=None,eta='1.e-3',nu_visc='1.E-3',nclean=5000,maxextrap=2,xml=None,nparts=1,eta_hyper=None,
                 dt='8.E-7',ittarget=100,extra_options='',vbc='all',monitor_div=False,debug=0,
                 return_stdout=False,expect_abort=None):
    '''Write the input for a traveling shear Alfven wave and run test_alfven (`representation` 'hcurl') or
    test_alfven_lag ('lagrange')

    `nu_mhd` gives the multigrid smoother iterations per level; `mf` selects the matrix-free Newton-Krylov solver
    (nonlinear runs only); `bdf2=False` uses first-order backward Euler steps (linear runs only); `vel_scale` and
    `temp_scale` set the optional scaling namelist options (`-1` for automatic balanced scaling); `lin_tol` overrides
    the default linear solver tolerance; `escale` enables energy rescaling in `xmhd_lin_run`; `eta`, `nu_visc`,
    `nclean`, `maxextrap`, and `xml` override the resistivity, viscosity, divergence-cleaning cadence, extrapolation
    order, and XML solver configuration; `nparts` sets local partitions per process (`xmhd_nparts`); `eta_hyper`
    enables hyper-resistivity; `dt`, `ittarget`, and `extra_options` override the time step, iteration target, and
    extra namelist entries. Order 4 needs a tighter linear tolerance to reach the expected error, otherwise MPI
    runs (with a different multigrid layout) do not reproduce the serial errors. `monitor_div` enables the divergence
    error monitor (`xmhd_monitor_div`, 'hcurl' only) and `return_stdout` also returns the run's standard output.
    '''
    exe, rep_options, timeout = {'hcurl': ('./test_alfven', " bbc='bc'\n nu_visc={0}\n".format(nu_visc), 4000),
                                 'lagrange': ('./test_alfven_lag', " bbc='bc'\n nu_visc={0}\n k_db=1.\n".format(nu_visc), 2000)}[representation]
    test_options = ''
    if escale is not None:
        test_options = " escale={0}\n".format(escale)
    # Start linear BDF2 runs with a backward Euler step, or use backward Euler throughout
    if linear:
        if bdf2:
            rep_options += " xmhd_lin_euler_start=T\n"
        else:
            rep_options += " xmhd_lin_bdf2=F\n"
    if vel_scale is not None:
        rep_options += " vel_scale={0}\n".format(vel_scale)
    if temp_scale is not None:
        rep_options += " temp_scale={0}\n".format(temp_scale)
    if eta_hyper is not None:
        rep_options += " eta_hyper={0}\n".format(eta_hyper)
        if representation == 'lagrange':
            test_options += " use_hcurl=T\n"
    if extra_options:
        rep_options += extra_options
    if monitor_div:
        rep_options += " xmhd_monitor_div=T\n"
    nprocs = mpi_ranks(nbase, nlevels)
    if nparts > 1:
        rep_options += " xmhd_nparts={0}\n".format(','.join([str(nparts*nprocs)]*(nlevels+order-1)))
    # lin_tol is an absolute tolerance (solver%atol); automatic vel_scale reduces |dV/vel_scale| from ~1e-2 to
    # ~|dB| (~2e-6), so 1e-13 (1e-14 at order 4) corresponds to a ~5e-8 (~5e-9) relative residual
    if lin_tol is None:
        lin_tol = '1.E-13'
        if order == 4:
            lin_tol = '1.E-14'
    mfnk = False
    if not linear:
        mfnk = mf
    os.chdir(test_dir)
    with open('oft.in','w+') as fid:
        fid.write(ALFVEN_TEMPLATE.format(nbase=nbase, nlevels=nlevels, order=order, minlev=minlev, nu_mhd=nu_mhd,
                                         linear=namelist_flag(linear), dt=str(dt), eta=str(eta), nsteps=str(nsteps),
                                         rst_freq=str(rst_freq), rst_ind=str(rst_ind), lin_tol=lin_tol,
                                         nclean=str(nclean), maxextrap=str(maxextrap), ittarget=str(ittarget),
                                         mfnk=namelist_flag(mfnk), petsc=namelist_flag(petsc),
                                         mesh_type=(2 if hex_mesh else 1), test_options=test_options,
                                         rep_options=rep_options,
                                         plot_t0=plot_t0, rst_start=str(rst_ind), rst_end=str(rst_ind + nsteps),
                                         vbc=vbc, debug=debug))
    return run_OFT(mug_command(exe, nlevels, order, minlev, petsc, xml), nprocs, timeout,
                   return_stdout=return_stdout, expect_abort=expect_abort)


def validate_div_monitor(std_out, max_div=None, max_jump=None, exp_jump=None, rtol=0.05):
    '''Check the divergence and jump errors reported by the xMHD divergence monitor (`xmhd_monitor_div`)

    The run header must report both errors (`Div Error  = <div> <jump>`), and the per-step values in `xmhd.hist`
    (`derr` and `jerr`) must be finite and non-negative (disabled monitors report -1). If given, every step must
    stay below `max_div` and `max_jump`, and the jump error at the final step must match `exp_jump` within `rtol`.
    '''
    for line in std_out.splitlines():
        if line.strip().startswith('Div Error'):
            try:
                div_hdr, jump_hdr = (float(val) for val in line.split('=')[1].split())
            except ValueError:
                print('FAILED: could not parse divergence monitor output: "{0}"'.format(line))
                return False
            break
    else:
        print('FAILED: divergence monitor output not found')
        return False
    hist = histfile('xmhd.hist')
    div_vals = [div_hdr] + [float(val) for val in hist['derr']]
    jump_vals = [jump_hdr] + [float(val) for val in hist['jerr']]
    retval = True
    for name, vals, max_val in (('Divergence', div_vals, max_div), ('Jump', jump_vals, max_jump)):
        if not all(math.isfinite(val) and val >= 0.0 for val in vals):
            print('FAILED: invalid {0} error found'.format(name))
            retval = False
        elif (max_val is not None) and (max(vals) > max_val):
            print('FAILED: {0} error too high!'.format(name))
            print('  Maximum = {0:.8E}'.format(max_val))
            print('  Actual =  {0:.8E}'.format(max(vals)))
            retval = False
    if (exp_jump is not None) and not (abs(jump_vals[-1]-exp_jump) <= rtol*exp_jump):
        print('FAILED: Final jump error incorrect!')
        print('  Expected = {0:.8E}'.format(exp_jump))
        print('  Actual =   {0:.8E}'.format(jump_vals[-1]))
        retval = False
    return retval


def validate_alfven(berr_exp,verr_exp,steps_exp=11,linear=False):
    '''Magnetic field and velocity errors of an Alfven wave run, and its plot output; the errors are regression
    values from a reference run and each may exceed its stored value by up to 1%'''
    errors_ok = validate_errors('alfven.results', (('Magnetic', berr_exp), ('Velocity', verr_exp)), 1.01)
    output_ok = validate_mug_output(steps_exp, linear=linear)
    return errors_ok and output_ok


def convert_rst_to_v2(rst_file):
    '''Rewrite an xMHD restart file in legacy xMHD_Version=2 format (without stored scale datasets)'''
    with h5py.File(rst_file, 'r+') as h5_file:
        h5_file['xMHD_Version'][...] = 2
        for key in ('vel_scale', 'den_scale', 'temp_scale'):
            if key in h5_file:
                del h5_file[key]


def validate_alfven_auto_vel_scale(n0=1.e19, t0=None, mu_ion=2.0, rtol=1.e-6, rst_file='xMHD_00000.rst'):
    '''Check that the saved restart `vel_scale` (and optionally `temp_scale`) match the automatic balanced formulas'''
    mu0 = 4.e-7 * math.pi
    proton_mass = 1.672621777e-27
    elec_charge = 1.60217662e-19
    m_ion = mu_ion * proton_mass
    expected_vel = 1.0 / math.sqrt(mu0 * n0 * m_ion)
    with h5py.File(rst_file, 'r') as h5_file:
        actual_vel = float(h5_file['vel_scale'][()].item())
        if 'temp_scale' in h5_file:
            actual_temp = float(h5_file['temp_scale'][()].item())
        else:
            actual_temp = None
    if not math.isfinite(actual_vel) or abs(actual_vel - expected_vel) > rtol * expected_vel:
        print("FAILED: Auto vel_scale mismatch!")
        print("  Expected = {0:.8E}".format(expected_vel))
        print("  Actual =   {0:.8E}".format(actual_vel))
        return False
    if t0 is not None:
        if t0 > 0.0:
            expected_temp = expected_vel * math.sqrt(m_ion * t0 / elec_charge)
        else:
            expected_temp = 1.0
        temp_ok = (actual_temp is not None) and math.isfinite(actual_temp)
        if temp_ok:
            temp_ok = abs(actual_temp - expected_temp) <= rtol * expected_temp
        if not temp_ok:
            print("FAILED: Auto temp_scale mismatch!")
            print("  Expected = {0:.8E}".format(expected_temp))
            print("  Actual =   {0}".format(actual_temp))
            return False
    return True


SCHUR_XML_FILE = 'oft_in_xmhd_schur_test.xml'


def read_results(results_file):
    '''Read a whitespace/line-delimited sequence of floats from a test results file.'''
    with open(results_file, 'r') as fid:
        return [float(tok) for tok in fid.read().split()]


def check_max_lits(max_allowed, hist_file='xmhd.hist'):
    '''Verify every time step in `hist_file` stayed within `max_allowed` linear iterations.'''
    hist = histfile(hist_file)
    lits = [int(val) for val in hist['lits']]
    if not lits:
        print("FAILED: no linear iteration records in {0}".format(hist_file))
        return False
    worst = max(lits)
    if worst > max_allowed:
        print("FAILED: linear iteration count too high ({0} > {1})!".format(worst, max_allowed))
        return False
    return True


def validate_high_cfl_run(dt_expected, nsteps, rst_file=None, hist_file='xmhd.hist',
                          results_file='alfven.results'):
    '''Check finite fields, exact step count, final time, and zero hidden dt cuts; return mean lits.'''
    if rst_file is None:
        rst_file = 'xMHD_{0:05d}.rst'.format(nsteps)
    if results_file is not None:
        vals = read_results(results_file)
        assert vals and all(math.isfinite(val) for val in vals), (
            "Non-finite wave errors in {0}".format(results_file))
    hist = histfile(hist_file)
    lits = hist['lits']
    times = hist['time']
    assert len(lits) == nsteps, "Expected {0} accepted steps, got {1}".format(nsteps, len(lits))
    assert all(l > 0 for l in lits), "Non-converged linear solve recorded in history: {0}".format(lits)
    for key in ('men', 'ven', 'tflux', 'tcurr'):
        assert all(math.isfinite(float(val)) for val in hist[key]), "Non-finite {0} in history".format(key)
    for step_idx, t_val in enumerate(times):
        t_exp = step_idx * dt_expected
        assert abs(float(t_val) - t_exp) <= 1.0e-5 * dt_expected + 1.0e-15, (
            "Hidden dt change detected at step {0}: t={1:.6e} vs expected {2:.6e}".format(
                step_idx, float(t_val), t_exp))
    with h5py.File(rst_file, 'r') as h5f:
        t_final = float(h5f['t'][()].item())
        dt_final = float(h5f['dt'][()].item())
    t_final_exp = nsteps * dt_expected
    assert math.isfinite(t_final) and abs(t_final - t_final_exp) <= 1.0e-6 * t_final_exp, (
        "Final time mismatch: {0:.8e} vs expected {1:.8e}".format(t_final, t_final_exp))
    assert math.isfinite(dt_final) and abs(dt_final - dt_expected) <= 1.0e-6 * dt_expected, (
        "Final dt mismatch (hidden timestep reduction): {0:.8e} vs expected {1:.8e}".format(
            dt_final, dt_expected))
    return float(sum(lits)) / float(len(lits))


def write_schur_xml(body, extra_xmhd='', filename=SCHUR_XML_FILE):
    '''Write a <pre type="block_schur"> XML file in the MUG test directory.'''
    os.chdir(test_dir)
    extra_block = ''
    if extra_xmhd:
        extra_block = '\n' + extra_xmhd
    xml_text = '<oft>\n  <xmhd>\n{0}{1}\n  </xmhd>\n</oft>\n'.format(body, extra_block)
    with open(filename, 'w+') as fid:
        fid.write(xml_text)
    return filename


def schur_mg_xml(schur_type='lower', v_wrap_gmres=False, s_mg=False, b_mg=False,
                 sv_scale=None, b_nlocal=-1):
    '''Build a portable Block-Schur XML working with both native and PETSc backends.'''
    b_block = """      <b_pre>
        <solver type="gmres">
          <its>2</its>
          <nrits>2</nrits>
          <pre type="block_jacobi">
            <nlocal>{0}</nlocal>
            <solver type="ilu"></solver>
          </pre>
        </solver>
      </b_pre>""".format(b_nlocal)
    if b_mg:
        b_block = """      <b_pre>
        <pre type="mg">
          <smoother direction="both">
            <solver type="gmres">
              <its>2</its>
              <nrits>2</nrits>
              <pre type="block_jacobi">
                <nlocal>{0}</nlocal>
                <solver type="ilu"></solver>
              </pre>
            </solver>
          </smoother>
          <coarse>
            <solver type="gmres">
              <its>2</its>
              <nrits>2</nrits>
              <pre type="block_jacobi">
                <nlocal>1</nlocal>
                <solver type="lu"></solver>
              </pre>
            </solver>
          </coarse>
        </pre>
      </b_pre>""".format(b_nlocal)
    v_mg = """        <pre type="mg">
          <smoother direction="both">
            <solver type="gmres">
              <its>2</its>
              <nrits>2</nrits>
              <pre type="block_jacobi">
                <nlocal>1</nlocal>
                <solver type="ilu"></solver>
              </pre>
            </solver>
          </smoother>
          <coarse>
            <solver type="gmres">
              <its>2</its>
              <nrits>2</nrits>
              <pre type="block_jacobi">
                <nlocal>1</nlocal>
                <solver type="lu"></solver>
              </pre>
            </solver>
          </coarse>
        </pre>"""
    if v_wrap_gmres:
        v_block = """      <v_pre>
        <solver type="gmres">
          <its>2</its>
          <nrits>2</nrits>
{0}
        </solver>
      </v_pre>""".format(v_mg)
    else:
        v_block = """      <v_pre>
{0}
      </v_pre>""".format(v_mg)
    s_block = ''
    if s_mg:
        s_block = """
      <s_pre>
        <pre type="mg">
          <smoother direction="both">
            <solver type="gmres">
              <its>2</its>
              <nrits>2</nrits>
              <pre type="block_jacobi">
                <nlocal>-1</nlocal>
                <solver type="ilu"></solver>
              </pre>
            </solver>
          </smoother>
          <coarse>
            <solver type="gmres">
              <its>2</its>
              <nrits>2</nrits>
              <pre type="block_jacobi">
                <nlocal>1</nlocal>
                <solver type="lu"></solver>
              </pre>
            </solver>
          </coarse>
        </pre>
      </s_pre>"""
    sv_tag = ''
    if sv_scale is not None:
        sv_tag = '\n      <sv_scale>{0}</sv_scale>'.format(sv_scale)
    return """    <pre type="block_schur">
      <schur_type>{0}</schur_type>{1}
{2}
{3}{4}
    </pre>""".format(schur_type, sv_tag, b_block, v_block, s_block)
