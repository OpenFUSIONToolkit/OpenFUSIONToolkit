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
import itertools
import numpy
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
 debug=0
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
{rep_options} vbc='all'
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
 debug=0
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
{rep_options} vbc='all'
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
 ittarget=100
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
    `order-1`. PETSc runs keep the default preconditioners. `xml` replaces the XML file of native runs.
    '''
    if petsc:
        return exe
    if xml is not None:
        return "{0} oft.in {1}".format(exe, xml) if xml else exe
    if nlevels + order - 1 > minlev:
        return "{0} oft.in oft_in_xmhd_mg.xml".format(exe)
    return "{0} oft.in oft_in_xmhd.xml".format(exe)


def sound_setup(representation,nbase,nlevels,order,minlev,nu_mhd='-1',linear=False,mf=False,petsc=False,hex_mesh=False,two_temp=False,
                periodic=True,xml=None,nparts=1):
    '''Write the input for a traveling sound wave and run test_sound (`representation` 'hcurl') or test_sound_lag
    ('lagrange')

    `nu_mhd` gives the multigrid smoother iterations per level and `mf` selects the matrix-free Newton-Krylov solver
    (nonlinear runs only). `periodic=False` replaces the triply periodic box by a box with walls (the wave is then no
    longer a solution, so errors are regression values only), `xml` replaces the XML file of native runs and `nparts`
    sets the number of local partitions per process (`xmhd_nparts`).
    '''
    exe, rep_options, timeout = {'hcurl': ('./test_sound', " bbc='bc'\n nu_visc=0.\n", 2000),
                                 'lagrange': ('./test_sound_lag', " bbc='bc'\n nu_visc=0.\n k_db=1.\n", 1000)}[representation]
    # Start linear BDF2 runs with a backward Euler step
    if linear:
        rep_options += " xmhd_lin_euler_start=T\n"
    # lin_tol is an absolute tolerance (solver%atol) and sets the accuracy of the solution, since steps typically take
    # one Newton iteration. Automatic vel_scale makes the wave small (|dV/vel_scale| ~ 2e-6), so matrix-free runs need
    # the same tolerance as the others; it is well above the error of their finite-difference Jacobian products
    lin_tol = '1.E-12'
    mfnk = (not linear) and mf
    nprocs = mpi_ranks(nbase, nlevels)
    if nparts > 1:
        # Total partitions per FE level, divided across processes
        rep_options += " xmhd_nparts={0}\n".format(','.join([str(nparts*nprocs)]*(nlevels+order-1)))
    os.chdir(test_dir)
    with open('oft.in','w+') as fid:
        fid.write(SOUND_TEMPLATE.format(nbase=nbase, nlevels=nlevels, order=order, minlev=minlev, nu_mhd=nu_mhd,
                                        linear=namelist_flag(linear), dt='1.e-6', nsteps='100', lin_tol=lin_tol,
                                        mfnk=namelist_flag(mfnk), petsc=namelist_flag(petsc),
                                        mesh_type=(2 if hex_mesh else 1), two_temp=namelist_flag(two_temp),
                                        rep_options=rep_options, ref_per=('T,T,T' if periodic else 'F,F,F')))
    return run_OFT(mug_command(exe, nlevels, order, minlev, petsc, xml), nprocs, timeout)


def validate_sound(nerr_exp,terr_exp,verr_exp,steps_exp=11,linear=False,two_temp=False):
    '''Density, temperature and velocity errors of a sound wave run, and its plot output; the errors are regression
    values from a reference run and each may exceed its stored value by up to 1%'''
    errors_ok = validate_errors('sound.results', (('Density', nerr_exp), ('Temperature', terr_exp), ('Velocity', verr_exp)), 1.01)
    output_ok = validate_mug_output(steps_exp, linear=linear, two_temp=two_temp)
    return errors_ok and output_ok


def alfven_setup(representation,nbase,nlevels,order,minlev,nu_mhd='-1',linear=False,mf=False,petsc=False,hex_mesh=False,
                 bdf2=True,vel_scale=None,temp_scale=None,lin_tol=None,nsteps=125,rst_ind=0,rst_freq=125,plot_t0='.9e-5',
                 escale=None,eta='1.e-3',nu_visc='1.E-3',nclean=5000,maxextrap=2,xml=None,
                 monitor_div=False,return_stdout=False):
    '''Write the input for a traveling shear Alfven wave and run test_alfven (`representation` 'hcurl') or
    test_alfven_lag ('lagrange')

    `nu_mhd` gives the multigrid smoother iterations per level; `mf` selects the matrix-free Newton-Krylov solver
    (nonlinear runs only); `bdf2=False` uses first-order backward Euler steps (linear runs only); `vel_scale` and
    `temp_scale` set the optional scaling namelist options (`-1` for automatic balanced scaling); `lin_tol` overrides
    the default linear solver tolerance; `escale` enables energy rescaling in `xmhd_lin_run`; `eta`, `nu_visc`,
    `nclean`, `maxextrap`, and `xml` override the resistivity, viscosity, divergence-cleaning cadence, extrapolation
    order, and XML solver configuration. Order 4 needs a tighter linear tolerance to reach the expected error,
    otherwise MPI runs (with a different multigrid layout) do not reproduce the serial errors. `monitor_div` enables
    the divergence error monitor (`xmhd_monitor_div`, 'hcurl' only) and `return_stdout` also returns the run's
    standard output.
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
    if monitor_div:
        rep_options += " xmhd_monitor_div=T\n"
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
                                         linear=namelist_flag(linear), dt='8.E-7', eta=str(eta), nsteps=str(nsteps),
                                         rst_freq=str(rst_freq), rst_ind=str(rst_ind), lin_tol=lin_tol,
                                         nclean=str(nclean), maxextrap=str(maxextrap),
                                         mfnk=namelist_flag(mfnk), petsc=namelist_flag(petsc),
                                         mesh_type=(2 if hex_mesh else 1), test_options=test_options,
                                         rep_options=rep_options,
                                         plot_t0=plot_t0, rst_start=str(rst_ind), rst_end=str(rst_ind + nsteps)))
    return run_OFT(mug_command(exe, nlevels, order, minlev, petsc, xml), mpi_ranks(nbase, nlevels), timeout,
                   return_stdout=return_stdout)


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


# Input file template for the solid-region cases, filled in by `solid_case`
solid_oft_in_template = """
&runtime_options
 ppn=1
 debug=0
 test_run=T
 use_petsc={petsc}
/

&mesh_options
 meshname='solid'
 cad_type=0
 nlevels={nlevels}
 nbase=1
 grid_order=1
/

&native_mesh_options
 filename='solid_box.h5'
/

&test_solid_options
 order=2
 b0=0.1
 n0=1.E19
 t0=10.
 v0=1.E2
/

&xmhd_options
 xmhd_jcb=T
 xmhd_advec=T
 xmhd_adv_den=T
 xmhd_adv_temp=T
 xmhd_hall=F
 xmhd_upwind=F
 bbc='bc'
 vbc='{vbc}'
 nbc='{nbc}'
 tbc='{tbc}'
 dt=2.E-7
 eta=1.E-2
 nu_visc=1.E1
 d_dens=1.E1
 kappa_par=1.E1,1.E1
 kappa_perp=1.E1,1.E1
 nsteps=10
 rst_freq=10
 lin_tol={lin_tol}
 nl_tol={nl_tol}
 maxextrap=2
 ittarget={ittarget}
 xmhd_collapse_bc={collapse}
/
"""

# Maximum velocity allowed at nodes in the solid region (relative to the perturbation amplitude)
SOLID_VEL_TOL = 1.E-12

SOLID_NCELLS = 4


def write_solid_box_mesh(filename):
    '''Write a tetrahedral mesh of the unit cube with region 2 for x > 1/2 (each hex split into 6 Kuhn tets)'''
    def node_id(i, j, k):
        return (i*(SOLID_NCELLS+1) + j)*(SOLID_NCELLS+1) + k
    r = numpy.array([[i, j, k] for i in range(SOLID_NCELLS+1) for j in range(SOLID_NCELLS+1) for k in range(SOLID_NCELLS+1)],
                    dtype=float)/SOLID_NCELLS
    cells = []
    for i, j, k in itertools.product(range(SOLID_NCELLS), repeat=3):
        for perm in itertools.permutations(range(3)):
            corner = [i, j, k]
            tet = [node_id(*corner)]
            for axis in perm:
                corner[axis] += 1
                tet.append(node_id(*corner))
            cells.append(tet)
    lc = numpy.array(cells)
    edges = [r[lc[:, m]]-r[lc[:, 0]] for m in (1, 2, 3)]
    vol = numpy.einsum('ij,ij->i', numpy.cross(edges[0], edges[1]), edges[2])
    lc[vol < 0] = lc[vol < 0][:, [0, 1, 3, 2]]
    reg = numpy.where(r[lc].mean(axis=1)[:, 0] > 0.5, 2, 1)
    with h5py.File(filename, 'w') as h5_file:
        h5_file.create_dataset('mesh/R', data=r, dtype='f8')
        h5_file.create_dataset('mesh/LC', data=lc+1, dtype='i4')
        h5_file.create_dataset('mesh/REG', data=reg, dtype='i4')


def solid_case(exe, vbc, nbc, tbc, nlevels=1, nproc=1, nlocal=1, collapse=True, tight=False,
               petsc=False):
    '''Write the input and mesh for the solid-region case and run `exe` (test_MUG_solid or test_MUG_solid_lag)

    Quadratic elements on the base mesh (`nlevels=1`), or on one refinement of it (`nlevels=2`, needed for MPI).
    `nlocal` is the number of block-Jacobi blocks per process, `collapse` sets `xmhd_collapse_bc`, and
    `tight` reduces the solver tolerances (to compare runs with different preconditioners).
    `petsc` uses the PETSc linear algebra backend.
    '''
    os.chdir(test_dir)
    write_solid_box_mesh('solid_box.h5')
    # The time step is reduced above `ittarget` iterations, which must not happen in runs to be compared
    with open('oft.in', 'w+') as fid:
        fid.write(solid_oft_in_template.format(vbc=vbc, nbc=nbc, tbc=tbc, nlevels=nlevels,
                                               collapse=namelist_flag(collapse), petsc=namelist_flag(petsc),
                                               lin_tol='1.E-12' if tight else '1.E-9',
                                               nl_tol='1.E-9' if tight else '1.E-6',
                                               ittarget=200 if tight else 40))
    with open('oft_in_xmhd_solid.xml', 'r') as fid:
        xml = fid.read()
    with open('oft_in_solid.xml', 'w+') as fid:
        fid.write(xml.replace('<nlocal>1</nlocal>', '<nlocal>{0}</nlocal>'.format(nlocal)))
    if os.path.exists('solid.results'):
        os.remove('solid.results')
    return run_OFT("./{0} oft.in oft_in_solid.xml".format(exe), nproc, 300)


def validate_solid():
    '''Check that the velocity is zero in the solid region and that the plasma flow is still present'''
    with open('solid.results', 'r') as fid:
        vmax_solid = float(fid.readline())
        vrms = float(fid.readline())
    print("max |V| (solid)/v0 = {0:.4E}, RMS V/v0 = {1:.4E}".format(vmax_solid, vrms))
    retval = True
    if not vmax_solid < SOLID_VEL_TOL:
        print("FAILED: Velocity in solid region! ({0})".format(vmax_solid))
        retval = False
    if not (1.E-2 < vrms < 1.0):
        print("FAILED: Unexpected plasma flow amplitude! ({0})".format(vrms))
        retval = False
    return retval


def validate_solid_collapse(exe, vbc, nbc, tbc, rtol, max_its_ratio=1.0, **kwargs):
    '''Run a solid-region case with and without `xmhd_collapse_bc` and compare every field of the final states

    Differences are relative to the maximum of each field, except for the velocity components, which use the maximum over
    all of them. The number of linear iterations in any step may be at most `max_its_ratio` times that without collapsing.
    '''
    fields = []
    times = []
    its = []
    for collapse in (True, False):
        if not solid_case(exe, vbc, nbc, tbc, collapse=collapse, **kwargs):
            return False
        if not validate_solid():
            return False
        with h5py.File('xMHD_00010.rst', 'r') as fid:
            times.append(fid['t'][0])
            fields.append({key: numpy.array(fid[key]) for key in fid if key.startswith('U_')})
        its.append(numpy.array(histfile('xmhd.hist')['lits']))
    retval = True
    if times[0] != times[1]:
        print("FAILED: Runs ended at different times! ({0})".format(times))
        retval = False
    vmax = max(abs(val).max() for key, val in fields[1].items() if key.startswith('U_V'))
    for key, full in fields[1].items():
        scale = vmax if key.startswith('U_V') else abs(full).max()
        err = abs(fields[0][key]-full).max()/scale
        print("{0}: {1:.2E}".format(key, err))
        if not err < rtol:
            print("FAILED: {0} differs with collapsed rows! ({1})".format(key, err))
            retval = False
    print("Linear iterations: {0} (collapsed), {1} (full)".format(its[0], its[1]))
    if (its[0] > max_its_ratio*its[1]).any():
        print("FAILED: More linear iterations with collapsed rows!")
        retval = False
    return retval
