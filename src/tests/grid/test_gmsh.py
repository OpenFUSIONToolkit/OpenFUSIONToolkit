#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
import os
import sys
import shlex
import pytest
test_dir = os.path.abspath(os.path.dirname(__file__))
python_dir = os.path.abspath(os.path.join(test_dir, '..', '..', 'python'))
sys.path.append(os.path.abspath(os.path.join(test_dir, '..')))
from oft_testing import run_OFT, run_command

# Basic template for input file
oft_in_template = """
&runtime_options
 ppn=1
 debug=0
 test_run=T
/

&mesh_options
 meshname='cylinder'
 cad_type=0
 nlevels={1}
 nbase={0}
 grid_order={2}
/

&native_mesh_options
 filename='{3}.h5'
 zstretch={5}
/

&gmsh_test_options
 test_surf={4}
/
"""

# Common setup function and process handling
def gmsh_setup(nbase, nlevels, mesh_file, grid_order=1, test_2d='F', zstretch=1.0):
    nproc = 1
    if nbase != nlevels:
        nproc = 2
    mesh_name = mesh_file.split('.')[0]
    #
    os.chdir(test_dir)
    with open('oft.in', 'w+') as fid:
        fid.write(oft_in_template.format(nbase, nlevels, grid_order, mesh_name, test_2d, zstretch))
    # Run mesh conversion script
    convert_cmd = ["OFT_convert_gmsh.py", "--in_file={0}".format(mesh_file)]
    # Run under the interpreter running the tests; the stub's "#!/usr/bin/env python" shebang
    # would otherwise pick up whichever interpreter comes first on PATH
    convert_cmd = [sys.executable, os.path.join(python_dir, convert_cmd[0])] + convert_cmd[1:]
    outs, errs, errcode = run_command(" ".join(shlex.quote(arg) for arg in convert_cmd))
    if errcode != 0:
        print("FAILED: OFT_convert_gmsh.py exited with non-zero error code!")
        print("========== STD OUTPUT ==========")
        print(outs.decode())
        print("========== ERR OUTPUT ==========")
        print(errs.decode())
        print("ERRCODE = {0}".format(errcode))
        print("========== END OUTPUT ==========")
        return False
    return run_OFT("./test_gmsh", nproc, 60)

#
def check_result(volume_test, area_test):
    retval = True
    fid = open('gmsh.results','r')
    volume = float(fid.readline())
    if volume != volume_test:
        print("FAILED: Incorrect domain volume!")
        print("  Expected = {0}".format(volume_test))
        print("  Actual =   {0}".format(volume))
        retval = False
    area = float(fid.readline())
    if area != area_test:
        print("FAILED: Incorrect domain surface area!")
        print("  Expected = {0}".format(area_test))
        print("  Actual =   {0}".format(area))
        retval = False
    return retval

#============================================================================
# Test runners for Cylinder volume mesh
@pytest.mark.parametrize("top_lev", (1, 2))
@pytest.mark.parametrize("mesh_name", ('cyl_gmsh_3D.msh', 'cyl_gmsh_3D_v1.msh', 'cyl_gmsh_3D.mesh'))
def test_vol_base(top_lev,mesh_name):
    volume_gmsh = pytest.approx(3.079621, abs=1.E-4)
    area_gmsh = pytest.approx(12.376435, abs=1.E-4)
    assert gmsh_setup(1,top_lev,mesh_name)
    assert check_result(volume_gmsh, area_gmsh)
@pytest.mark.coverage
@pytest.mark.parametrize("top_lev", (1, 2))
@pytest.mark.parametrize("mesh_name", ('cyl_gmsh_3D.msh', 'cyl_gmsh_3D_v1.msh', 'cyl_gmsh_3D.mesh'))
def test_vol_quad(top_lev,mesh_name):
    volume_gmsh = pytest.approx(3.141495, abs=1.E-4)
    area_gmsh = pytest.approx(12.565964, abs=1.E-4)
    assert gmsh_setup(1,top_lev,mesh_name,grid_order=2)
    assert check_result(volume_gmsh, area_gmsh)
@pytest.mark.coverage
@pytest.mark.parametrize("top_lev", (2, 3))
@pytest.mark.parametrize("mesh_name", ('cyl_gmsh_3D.msh', 'cyl_gmsh_3D_v1.msh', 'cyl_gmsh_3D.mesh'))
def test_vol_1ref(top_lev,mesh_name):
    volume_gmsh = pytest.approx(3.126017, abs=1.E-4)
    area_gmsh = pytest.approx(12.518663, abs=1.E-4)
    minlev = 4 - top_lev
    assert gmsh_setup(minlev,top_lev,mesh_name)
    assert check_result(volume_gmsh, area_gmsh)

#============================================================================
# Test runners for basic Cylinder surface mesh
@pytest.mark.parametrize("top_lev", (1, 2))
def test_surf_base(top_lev):
    volume_gmsh = pytest.approx(0.0, abs=1.E-4)
    area_gmsh = pytest.approx(12.376435, abs=1.E-4)
    assert gmsh_setup(1,top_lev,'cyl_gmsh_2D.msh',test_2d='T')
    assert check_result(volume_gmsh, area_gmsh)
@pytest.mark.coverage
@pytest.mark.parametrize("top_lev", (1, 2))
def test_surf_quad(top_lev):
    volume_gmsh = pytest.approx(0.0, abs=1.E-4)
    area_gmsh = pytest.approx(12.565964, abs=1.E-4)
    assert gmsh_setup(1,top_lev,'cyl_gmsh_2D.msh',grid_order=2,test_2d='T')
    assert check_result(volume_gmsh, area_gmsh)
# Refining the imported quadratic mesh (shared and distributed levels) places the
# new nodes on the parent's quadratic map, so the area must not change
@pytest.mark.coverage
@pytest.mark.parametrize("levels", ((2, 2), (1, 3)))
def test_surf_quad_ref(levels):
    volume_gmsh = pytest.approx(0.0, abs=1.E-4)
    area_gmsh = pytest.approx(12.565964, abs=1.E-4)
    assert gmsh_setup(levels[0],levels[1],'cyl_gmsh_2D.msh',grid_order=2,test_2d='T')
    assert check_result(volume_gmsh, area_gmsh)
@pytest.mark.coverage
@pytest.mark.parametrize("top_lev", (2, 3))
def test_surf_1ref(top_lev):
    volume_gmsh = pytest.approx(0.0, abs=1.E-4)
    area_gmsh = pytest.approx(12.518663, abs=1.E-4)
    minlev = 4 - top_lev
    assert gmsh_setup(minlev,top_lev,'cyl_gmsh_2D.msh',test_2d='T')
    assert check_result(volume_gmsh, area_gmsh)

#============================================================================
# Test runners for stretched Cylinder surface mesh
@pytest.mark.parametrize("top_lev", (1, 2))
def test_surf_stretch_base(top_lev):
    volume_gmsh = pytest.approx(0.0, abs=1.E-4)
    area_gmsh = pytest.approx(18.618320, abs=1.E-4)
    assert gmsh_setup(1,top_lev,'cyl_gmsh_2D.msh',test_2d='T',zstretch=2.0)
    assert check_result(volume_gmsh, area_gmsh)
@pytest.mark.coverage
@pytest.mark.parametrize("top_lev", (1, 2))
def test_surf_stretch_quad(top_lev):
    volume_gmsh = pytest.approx(0.0, abs=1.E-4)
    area_gmsh = pytest.approx(18.849052, abs=1.E-4)
    assert gmsh_setup(1,top_lev,'cyl_gmsh_2D.msh',grid_order=2,test_2d='T',zstretch=2.0)
    assert check_result(volume_gmsh, area_gmsh)
@pytest.mark.coverage
@pytest.mark.parametrize("top_lev", (2, 3))
def test_surf_stretch_1ref(top_lev):
    volume_gmsh = pytest.approx(0.0, abs=1.E-4)
    area_gmsh = pytest.approx(18.791498, abs=1.E-4)
    minlev = 4 - top_lev
    assert gmsh_setup(minlev,top_lev,'cyl_gmsh_2D.msh',test_2d='T',zstretch=2.0)
    assert check_result(volume_gmsh, area_gmsh)