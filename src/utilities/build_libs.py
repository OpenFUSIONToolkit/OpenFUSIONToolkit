#!/usr/bin/env python
#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
import os
import platform
import shutil
import sys
import time
import subprocess
import tarfile
import re
import shlex
import socket
import ssl
import argparse
import math
import hashlib
import http.client
import urllib.request
import urllib.error

script_dir = os.path.dirname(os.path.abspath(__file__))


def error_exit(error_str, extra_info=None, exception=None):
    # Exit build script with error
    print("\n\n============  BUILD FAILED!  ============")
    print("ERROR: {0}".format(error_str))
    if extra_info is not None:
        for info in extra_info:
            print("INFO: {0}".format(info))
    print()
    if exception is not None:
        raise exception
    sys.exit(-1)


def fetch_file(url, file, headers={'User-Agent' : "Magic Browser"}):
    def format_bytes(size):
        if size <= 0:
            return "? MB"
        elif size < 1.E6:
            return "{0:.1F} KB".format(size/1.E3)
        else:
            return "{0:.1F} MB".format(size/1.E6)
    def update_progress(curr_size, total_size, old_len, final_update=False):
        if old_len > 0:
            print(" "*old_len, end="\r")
        if final_update:
            line = "    Total size: {0}".format(format_bytes(max(curr_size,total_size)))
            print(line)
        else:
            line = "    ({0}/{1})".format(format_bytes(curr_size), format_bytes(total_size))
            print(line, end="\r")
        return len(line)
    # Download file from url
    original_url = url
    try:
        req = urllib.request.Request(url, headers=headers)
        response = urllib.request.urlopen(req)
        resolved_url = response.geturl()
        for _ in range(10): # Handle redirects
            if resolved_url == url:
                break
            url = resolved_url
            redirect_req = urllib.request.Request(resolved_url, headers=headers)
            response = urllib.request.urlopen(redirect_req)
            resolved_url = response.geturl()
        try:
            file_size = int(response.headers["content-length"])
        except:
            file_size = -1
    except ValueError as e:
        error_exit('Invalid download URL: "{0}"'.format(original_url), exception=e)
    else:
        line = "  Downloading: {0}".format(original_url)
        print(line)
        if fetch_progress:
            old_len = update_progress(0, file_size, 0)
            blocksize = max(4096, file_size//100)
            size = 0
            full_buf = b""
            while True:
                buf1 = response.read(blocksize)
                if not buf1:
                    break
                full_buf += buf1
                size += len(buf1)
                old_len = update_progress(size, file_size, old_len)
            update_progress(size, file_size, old_len, final_update=True)
        else:
            update_progress(file_size, file_size, 0, final_update=True)
            full_buf = response.read()
            size = len(full_buf)
            if file_size < 0:
                update_progress(size, file_size, 0, final_update=True)
        # Save to disk
        with open(file, "wb") as handle:
            handle.write(full_buf)


# Download errors from the network (local I/O errors, eg. a full disk, are not included); TLS errors
# while reading the response (eg. a dropped connection) are raised directly, not as URLError
NETWORK_ERRORS = (urllib.error.URLError, http.client.HTTPException, ConnectionError, TimeoutError, socket.timeout,
                  ssl.SSLError)


def fetch_with_retry(url, file, nretry=2):
    # Download file, retrying on errors that may be transient
    for i in range(nretry+1):
        try:
            fetch_file(url, file)
        except NETWORK_ERRORS as e:
            # Client errors (eg. 403/404) will not resolve on retry, except request timeout and rate limiting
            permanent = isinstance(e, urllib.error.HTTPError) and (400 <= e.code < 500) and (e.code not in (408, 429))
            if permanent or (i == nretry):
                raise
            print(repr(e))
            print('Warning: Retrying download ({0}/{1})'.format(i+1,nretry+1))
            time.sleep(5*(i+1))
            continue
        break


def fetch_github_archive_git(url, file, build_dir=None):
    # Recreate a GitHub tag archive ("https://github.com/<owner>/<repo>/archive/refs/tags/<tag>.tar.gz")
    # from a shallow git clone, for networks that allow git access but block archive downloads.
    # Without "build_dir", the top-level directory follows GitHub's naming ("<repo>-<tag without leading v>").
    # Returns False if the URL is not a GitHub tag archive or git is unavailable.
    match = re.match(r'^https://github\.com/([^/]+)/([^/]+)/archive/refs/tags/(.+)\.tar\.gz$', url)
    if (match is None) or (shutil.which('git') is None):
        return False
    repo_url = 'https://github.com/{0}/{1}.git'.format(match.group(1), match.group(2))
    tag = match.group(3)
    if build_dir is None:
        build_dir = '{0}-{1}'.format(match.group(2), re.sub(r'^v(?=[0-9])', '', tag))
    print('  Download failed, retrying with git: {0} (tag {1})'.format(repo_url, tag))
    clone_dir = os.path.abspath('{0}_git_tmp'.format(build_dir))
    # Fail instead of prompting for credentials (eg. if the repository was renamed or removed)
    git_env = dict(os.environ, GIT_TERMINAL_PROMPT='0')
    if os.path.isdir(clone_dir):
        shutil.rmtree(clone_dir)
    try:
        subprocess.run(['git', '-c', 'advice.detachedHead=false', 'clone', '-q', '--depth', '1',
                        '--branch', tag, repo_url, clone_dir], check=True, env=git_env, stdin=subprocess.DEVNULL)
        # Same layout as the GitHub archive: everything under "<build_dir>/"
        subprocess.run(['git', '-C', clone_dir, 'archive', '--format=tar.gz',
                        '--prefix={0}/'.format(build_dir), '-o', os.path.abspath(file), 'HEAD'], check=True,
                       env=git_env, stdin=subprocess.DEVNULL)
    except subprocess.CalledProcessError as e:
        if os.path.isfile(file):
            os.remove(file)
        error_exit('Failed to fetch "{0}" with git'.format(url), exception=e)
    finally:
        if os.path.isdir(clone_dir):
            shutil.rmtree(clone_dir)
    return True


def fetch_with_fallback(url, file, build_dir=None, nretry=2):
    # Download file, falling back to git for GitHub tag archives if the download fails
    try:
        fetch_with_retry(url, file, nretry)
    except NETWORK_ERRORS:
        if not fetch_github_archive_git(url, file, build_dir):
            raise


def extract_archive(file):
    # Extract tarball
    try:
        with tarfile.open(file, errorlevel=2) as tar:
            tar.extractall()
    except Exception as e:
        error_exit('Extraction failed for file: "{0}"'.format(file), exception=e)


def resolve_abspath(command):
    result, errcode = run_command("which {0}".format(command))
    if errcode != 0:
        print('WARNING: Could not resolve path for command "{0}"'.format(command))
        return command
    else:
        return result.strip()


def run_command(command, timeout=10, env_vars={}):
    # Run shell command
    my_env = os.environ.copy()
    for key, val in env_vars.items():
        my_env[key] = val
    pid = subprocess.Popen(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=my_env)
    # Wait for process to complete or timeout
    try:
        outs, _ = pid.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        pid.kill()
        outs, _ = pid.communicate()
        print("WARNING: Command timeout")
    errcode = pid.poll()
    result = outs.decode("utf-8")
    return result, errcode


# Suppress Homebrew auto-update and hint messages during package lookups
brew_env = {"HOMEBREW_NO_AUTO_UPDATE": "1", "HOMEBREW_NO_ENV_HINTS": "1"}


def brew_prefix(package):
    # Get install prefix for a Homebrew package (None if not installed)
    result, errcode = run_command("brew --prefix --installed {0}".format(package), timeout=60, env_vars=brew_env)
    if errcode != 0:
        return None
    # Status output (eg. API data downloads) may precede the path, so use the last non-empty line
    lines = [line.strip() for line in result.splitlines() if line.strip() != ""]
    if (len(lines) == 0) or (not os.path.isdir(lines[-1])):
        return None
    return lines[-1]


def ver_lt(ver_string, ver_test):
    ver_string = ver_string.split("-")[0].split("_")[0]  # Needed if patch release
    ver_test = ver_test.split("-")[0].split("_")[0]  # Needed if patch release
    v1 = ver_test.split('.')
    v2 = ver_string.split('.')
    if int(v2[0]) < int(v1[0]):
        return True
    elif int(v2[0]) == int(v1[0]):
        if int(v2[1]) < int(v1[1]):
            return True
    return False


def ver_gt(ver_string, ver_test):
    ver_string = ver_string.split("-")[0].split("_")[0]  # Needed if patch release
    ver_test = ver_test.split("-")[0].split("_")[0]  # Needed if patch release
    v1 = ver_test.split('.')
    v2 = ver_string.split('.')
    if int(v2[0]) > int(v1[0]):
        return True
    elif int(v2[0]) == int(v1[0]):
        if int(v2[1]) > int(v1[1]):
            return True
    return False


def ver_range(ver_string, ver_min, ver_max):
    return ver_gt(ver_string, ver_min) and ver_lt(ver_string, ver_max)


def check_c_compiles_and_runs(source, flags, config_dict, compiler_key='CC'):
    def cleanup(pwd):
        os.remove('test.c')
        try:
            os.remove('test')
        except OSError:
            pass
        os.chdir(pwd)
    # Write test file
    tmp_dict = config_dict.copy()
    pwd = os.getcwd()
    os.chdir(tmp_dict['base_dir'])
    with open('test.c', "w+") as handle:
        handle.write(source)
    # Compile source
    tmp_dict["TMP_FLAGS"] = flags
    tmp_dict["TMP_CC"] = tmp_dict[compiler_key]
    compile_out, errcode = run_command("{TMP_CC} {TMP_FLAGS} test.c -o test".format(**tmp_dict))
    if errcode != 0:
        cleanup(pwd)
        return False, compile_out, 'N/A'
    # Run source
    run_out, errcode = run_command("./test")
    cleanup(pwd)
    if errcode != 0:
        return False, compile_out, run_out
    else:
        return True, compile_out, run_out


def check_fortran_compiles_and_runs(source, flags, config_dict, compiler_key='FC'):
    def cleanup(pwd):
        os.remove('test.f90')
        try:
            os.remove('test')
        except OSError:
            pass
        os.chdir(pwd)
    # Write test file
    tmp_dict = config_dict.copy()
    pwd = os.getcwd()
    os.chdir(tmp_dict['base_dir'])
    with open('test.f90', "w+") as handle:
        handle.write(source)
    # Compile source
    tmp_dict["TMP_FLAGS"] = flags
    tmp_dict["TMP_FC"] = tmp_dict[compiler_key]
    compile_out, errcode = run_command("{TMP_FC} {TMP_FLAGS} test.f90 -o test".format(**tmp_dict))
    if errcode != 0:
        cleanup(pwd)
        return False, compile_out, 'N/A'
    # Run source
    run_out, errcode = run_command("./test")
    cleanup(pwd)
    if errcode != 0:
        return False, compile_out, run_out
    else:
        return True, compile_out, run_out


def setup_build_env(build_dir="build", build_cmake_ver=None, cross_compile_target=None):
    def detect_compiler_target(compiler):
        result, errcode = run_command("{0} -v".format(compiler))
        if errcode == 0:
            for line in result.splitlines():
                if line.find("Target:") >= 0:
                    arch = line.split("Target:")[1].strip()
                    if arch.startswith('arm64') or arch.startswith('aarch64'):
                        return 'arm64'
                    elif arch.startswith('x86_64'):
                        return 'x86_64'
                    else:
                        return arch.split('-')[0]
        # Try "-dumpmachine" option if "-v" did not work
        result, errcode = run_command("{0} -dumpmachine".format(compiler))
        if errcode != 0:
            return 'unknown'
        else:
            arch = result.strip()
            if arch.startswith('arm64') or arch.startswith('aarch64'):
                return 'arm64'
            elif arch.startswith('x86_64'):
                return 'x86_64'
            else:
                return arch.split('-')[0]


    # Setup build environment
    # Set defaults
    config_dict = {"CC": "gcc", "CXX": "g++", "FC": "gfortran", "LD": None,
                   "AR": "ar rv", "RANLIB": "ranlib", "CMAKE": "cmake", "LD_FLAGS": "",
                   "OMP_FLAGS": "", "DEBUG_FLAGS": "", "CHK_FLAGS": "", "OPT_FLAGS": "",
                   "BASE_FFLAGS": "", "BASE_CFLAGS": "", "MAKE_THREADS": 1,
                   "CC_VENDOR": "unknown", "CC_VERSION": "unknown"
                  }
    # Check for environment variables
    for key in ('CC', 'CXX', 'FC', 'LD', 'CMAKE'):
        temp = os.environ.get(key)
        if temp is not None:
            config_dict[key] = resolve_abspath(temp)
    if config_dict["LD"] is None:
        config_dict["LD"] = config_dict["FC"]
    # Get build location
    config_dict['base_dir'] = os.getcwd()
    config_dict['build_dir'] = os.path.join(config_dict['base_dir'], build_dir)
    if (not os.path.isdir(config_dict['build_dir'])):
        os.mkdir(config_dict['build_dir'])
    # Check for "patch" command
    _, errcode = run_command("patch --version")
    if errcode != 0:
        error_exit('"patch" not found')
    # Check CMAKE version
    if build_cmake_ver is None:
        result, errcode = run_command("{CMAKE} --version".format(**config_dict))
        cmake_err_string = ''
        if errcode != 0:
            config_dict['CMAKE'] = None
            cmake_err_string = "specified CMAKE does not appear to work"
        else:
            try:
                line = result.split("\n")[0]
                ver_string = line.split("version")[1]
                ver_string = ver_string.split("-")[0]  # Needed if patch release
                if ver_lt(ver_string,"3.27"):
                    config_dict['CMAKE'] = None
                    cmake_err_string = "specified CMAKE version < 3.27"
                else:
                    config_dict['CMAKE_VERSION'] = ver_string
            except:
                config_dict['CMAKE'] = None
                cmake_err_string = "could not determine system CMAKE version"
        if config_dict['CMAKE'] is None:
            error_exit('CMAKE required, but {0}'.format(cmake_err_string), ('Update or retry with "--build_cmake=1" to build a compatible version',))
    else:
        config_dict['CMAKE'] = 'tobuild'
        config_dict['CMAKE_VERSION'] = build_cmake_ver
    # Check FORTRAN compiler
    result, errcode = run_command("{FC} --version".format(**config_dict))
    if errcode != 0:
        error_exit("FORTRAN compiler does not appear to work!")
    line = result.strip().split("\n")[0]
    fc_vendor = 'unknown'
    if line.find('GNU') >= 0:
        fc_vendor = 'gnu'
    elif line.find('flang') >= 0:
        ver_string = line.split("version")[1]
        ver_string = ver_string.split("-")[0]  # Needed if patch release
        if ver_lt(ver_string,"23.0"):
            error_exit('LLVM Flang version must be >= 23.0')
        fc_vendor = 'llvm'
    elif (line.find('ifort') >= 0) or (line.find('ifx') >= 0):
        fc_vendor = 'intel'
        if line.find('ifx') >= 0:
            if ver_lt(config_dict.get('CMAKE_VERSION','0.0'),"3.20"):
                error_exit('CMAKE >= 3.20 required for Intel "ifx" Fortran compiler', ('Update or retry with "--build_cmake=1" to build a compatible version',))
    elif line.find('nvfortran') >= 0:
        ver_string = line.split(" ")[1]
        ver_string = ver_string.split("-")[0]  # Needed if patch release
        if ver_lt(ver_string,"26.0"):
            error_exit('Nvidia Fortran compiler version must be >= 26.0')
        fc_vendor = 'nvidia'
    # Check C++ compiler
    result, errcode = run_command("{CXX} --version".format(**config_dict))
    if errcode != 0:
        error_exit("C++ compiler does not appear to work!")
    # Check C compiler and determine compiler types
    result, errcode = run_command("{CC} --version".format(**config_dict))
    if errcode != 0:
        error_exit("C compiler does not appear to work!")
    if result.find('LLVM') >= 0:
        error_exit("Apple compiler wrappers detected!", ("Native GCC required on MacOS",))
    elif result.find('oneAPI DPC++/C++') >= 0:
        if ver_lt(config_dict.get('CMAKE_VERSION','0.0'),"3.20"):
            error_exit('CMAKE >= 3.20 required for Intel "icx" C/C++ compiler', ('Update or retry with "--build_cmake=1" to build a compatible version',))
    line = result.strip().split("\n")[0]
    cc_vendor = 'unknown'
    cc_version = 'unknown'
    if line.find('gcc') >= 0:
        cc_vendor = 'gnu'
        try:
            cc_version = line.split(')')[1].split()[0]
        except:
            print('Unable to determine GCC version, assuming version 12+')
            cc_version = '12.0.0'
    elif line.find('clang') >= 0:
        cc_vendor = 'llvm'
    elif (line.find('icc') >= 0) or (line.find('oneAPI') >= 0):
        cc_vendor = 'intel'
    elif line.find('nvc') >= 0:
        cc_vendor = 'nvidia'
    # Make sure we are using compaitble C and Fortran compilers
    if cc_vendor != fc_vendor:
        error_exit("C and FORTRAN compilers appear to be from different vendors!",
                   ("FORTRAN vendor = " + fc_vendor, "C vendor = " + cc_vendor))
    # Set default flags based on compiler vendor
    config_dict['CC_VENDOR'] = cc_vendor
    config_dict['CC_VERSION'] = cc_version
    if cc_vendor == 'gnu':
        config_dict['OMP_FLAGS'] = "-fopenmp"
    elif cc_vendor == 'llvm':
        config_dict['OMP_FLAGS'] = "-fopenmp"
    elif cc_vendor == 'intel':
        config_dict['OMP_FLAGS'] = "-qopenmp"
    elif cc_vendor == 'nvidia':
        config_dict['OMP_FLAGS'] = "-mp"
    # Determine OS type
    config_dict['OS_TYPE'] = platform.uname().system
    config_dict['HOST_ARCH'] = platform.uname().machine
    config_dict['TARGET_ARCH'] = cross_compile_target if cross_compile_target is not None else config_dict['HOST_ARCH']
    if config_dict['OS_TYPE'] == 'Darwin':
        result, errcode = run_command('sw_vers -productVersion')
        config_dict['OS_VER'] = result
        config_dict['DYN_EXT'] = '.dylib'
    else:
        config_dict['OS_VER'] = platform.uname().release
        config_dict['DYN_EXT'] = '.so'
    # Check compiler targets
    if (config_dict['TARGET_ARCH'] == 'x86_64') or (config_dict['TARGET_ARCH'] == 'amd64'):
        match_archs = ['x86_64', 'amd64']
    elif (config_dict['TARGET_ARCH'] == 'arm64') or (config_dict['TARGET_ARCH'] == 'aarch64'):
        match_archs = ['arm64', 'aarch64']
    else:
        match_archs = [config_dict['TARGET_ARCH'],]
    for compiler_key in ('CC', 'CXX', 'FC'):
        if config_dict['CC_VENDOR'] == 'nvidia':
            print('WARNING: Unable to detect default target architecture for NVIDIA compilers, skipping check')
            break
        else:
            target_arch = detect_compiler_target(config_dict[compiler_key])
        if target_arch not in match_archs:
            error_exit('Detected compiler "{0}" target "{1}" does not match target architecture "{2}"'.format(config_dict[compiler_key], target_arch, ', '.join(match_archs)),
                       ["If cross-compiling, specify target architecture with --cross_compile_arch (e.g. --cross_compile_arch=arm64)"])
    # Return dictionary
    return config_dict


def build_cmake_script(mydict,build_debug=False,use_openmp=False,build_python=False,build_tests=False,
                       build_examples=False,build_docs=False,build_coverage=False,package_build=False,
                       package_python=True,package_release=False,enable_debug_stack=False,enable_profiling=False,
                       use_lto=True,debug_check_flags=True,debug_asanitizer=False):
    def bool_to_string(val):
        if val:
            return "TRUE"
        else:
            return "FALSE"
    # Create "config_cmake.sh" file containing library and build information
    tmp_dict = mydict.copy()
    tmp_dict['date'] = time.strftime("%c")
    tmp_dict['machine'] = platform.uname().node
    tmp_dict['script_args'] = ' '.join(sys.argv[1:])
    tmp_dict['LD'] = mydict['FC']
    tmp_dict['cmake_install_dir'] = os.path.join("$ROOT_PATH","install_debug" if build_debug else "install_release")
    tmp_dict['cmake_build_dir'] = os.path.join("$ROOT_PATH","build_debug" if build_debug else "build_release")
    env_lines = []
    cmake_lines = [
        "{CMAKE}",
        "-DCMAKE_BUILD_TYPE={0}".format("Debug" if build_debug else "Release"),
        "-DCMAKE_INSTALL_PREFIX:PATH=$INSTALL_DIR",
        "-DOFT_BUILD_TESTS:BOOL={0}".format(bool_to_string(build_tests)),
        "-DOFT_PY_KERNEL:STRING={0}".format(mydict.get('OFT_PY_KERNEL', 'python3')),
        "-DOFT_BUILD_EXAMPLES:BOOL={0}".format(bool_to_string(build_examples)),
        "-DOFT_BUILD_PYTHON:BOOL={0}".format(bool_to_string(build_python)),
        "-DOFT_BUILD_DOCS:BOOL={0}".format(bool_to_string(build_docs)),
        "-DOFT_USE_OpenMP:BOOL={0}".format(bool_to_string(use_openmp)),
        "-DOFT_USE_LTO:BOOL={0}".format(bool_to_string(use_lto)),
        "-DOFT_PACKAGE_BUILD:BOOL={0}".format(bool_to_string(package_build)),
        "-DOFT_PACKAGE_PYTHON:BOOL={0}".format(bool_to_string(package_python)),
        "-DOFT_PACKAGE_NIGHTLY:BOOL={0}".format(bool_to_string(not package_release)),
        "-DOFT_COVERAGE:BOOL={0}".format(bool_to_string(build_coverage)),
        "-DOFT_DEBUG_STACK:BOOL={0}".format(bool_to_string(enable_debug_stack)),
        "-DOFT_DEBUG_CHECK:BOOL={0}".format(bool_to_string(debug_check_flags)),
        "-DOFT_DEBUG_SANITIZER:BOOL={0}".format(bool_to_string(debug_asanitizer)),
        "-DOFT_PROFILING:BOOL={0}".format(bool_to_string(enable_profiling)),
        "-DCMAKE_C_COMPILER:FILEPATH={CC}",
        "-DCMAKE_CXX_COMPILER:FILEPATH={CXX}",
        "-DCMAKE_Fortran_COMPILER:FILEPATH={FC}"
    ]
    if tmp_dict['OS_TYPE'] == 'Darwin' and tmp_dict['CC_VENDOR'] == 'llvm':
        LLVM_fix_path = os.path.abspath(os.path.join(script_dir, os.pardir))
        cmake_lines.append('-DCMAKE_USER_MAKE_RULES_OVERRIDE:PATH={0}'.format(os.path.join(LLVM_fix_path,"cmake","Apple-LLVMFlang-Fortran.cmake")))
    if 'MACOS_SDK_PATH' in tmp_dict:
        env_lines.append('export SYSROOT={0}'.format(tmp_dict['MACOS_SDK_PATH']))
        cmake_lines.append('-DCMAKE_OSX_SYSROOT={0}'.format(tmp_dict['MACOS_SDK_PATH']))
    if 'MACOSX_DEPLOYMENT_TARGET' in tmp_dict:
        env_lines.append('export MACOSX_DEPLOYMENT_TARGET={0}'.format(tmp_dict['MACOSX_DEPLOYMENT_TARGET']))
    if mydict['BASE_CFLAGS'] != '':
        cmake_lines.append('-DCMAKE_C_FLAGS:STRING="{BASE_CFLAGS}"')
    if mydict['BASE_FFLAGS'] != '':
        cmake_lines.append('-DCMAKE_Fortran_FLAGS:STRING="{BASE_FFLAGS}"')
    if mydict['LD_FLAGS'] != '':
        cmake_lines.append('-DCMAKE_EXE_LINKER_FLAGS:STRING="{LD_FLAGS}"')
    have_mpi = False
    if "MPI_ROOT" in mydict:
        have_mpi = True
        cmake_lines.append("-DOFT_USE_MPI:BOOL=TRUE")
        cmake_lines.append("-DMPI_HOME:PATH={0}".format(mydict["MPI_ROOT"]))
    else:
        if "MPI_CC" in mydict:
            have_mpi = True
            cmake_lines.append("-DOFT_USE_MPI:BOOL=TRUE")
            cmake_lines.append("-DMPI_C_COMPILER:PATH={0}".format(mydict["MPI_CC"]))
        if "MPI_CXX" in mydict:
            cmake_lines.append("-DMPI_CXX_COMPILER:PATH={0}".format(mydict["MPI_CXX"]))
        if "MPI_FC" in mydict:
            cmake_lines.append("-DMPI_Fortran_COMPILER:PATH={0}".format(mydict["MPI_FC"]))
    if have_mpi:
        cmake_lines.append("-DOFT_MPI_HEADER:BOOL={0}".format(bool_to_string(mydict.get("MPI_USE_HEADERS",False))))
    else:
        cmake_lines.append("-DOFT_USE_MPI:BOOL=FALSE")
    if "HDF5_ROOT" in mydict:
        cmake_lines.append("-DHDF5_ROOT:PATH={0}".format(mydict["HDF5_ROOT"]))
    if mydict.get("HDF5_HAS_HL",False):
        cmake_lines.append("-DOFT_HDF5_HL:BOOL=TRUE")
    if "BLAS_ROOT" in mydict:
        cmake_lines.append("-DBLAS_ROOT:PATH={0}".format(mydict["BLAS_ROOT"]))
        cmake_lines.append("-DLAPACK_ROOT:PATH={0}".format(mydict["LAPACK_ROOT"]))
        cmake_lines.append("-DBLA_VENDOR:STRING={0}".format(mydict["BLAS_VENDOR"]))
    elif "MKL_FLAGS" in mydict:
        cmake_lines.append("-DBLA_VENDOR:STRING={0}".format(mydict["BLAS_VENDOR"]))
    elif mydict.get("BLAS_ACCELERATE",False):
        cmake_lines.append("-DOFT_LAPACK_LIBRARIES:STRING={0}".format(mydict["LAPACK_LIB_PATH"]))
    if "ARPACK_ROOT" in mydict:
        cmake_lines.append("-DOFT_ARPACK_ROOT:PATH={0}".format(mydict["ARPACK_ROOT"]))
    if "LIBXML2_ROOT" in mydict:
        cmake_lines.append("-DLIBXML2_ROOT:PATH={0}".format(mydict["LIBXML2_ROOT"]))
    if "PETSC_ROOT" in mydict:
        cmake_lines.append("-DOFT_PETSc_ROOT:PATH={0}".format(mydict["PETSC_ROOT"]))
    else:
        if "METIS_ROOT" in mydict:
            cmake_lines.append("-DOFT_METIS_ROOT:PATH={0}".format(mydict["METIS_ROOT"]))
        if "SUPERLU_ROOT" in mydict:
            cmake_lines.append("-DOFT_SUPERLU_ROOT:PATH={0}".format(mydict["SUPERLU_ROOT"]))
            if "SUPERLU_VER_MAJOR" in mydict:
                cmake_lines.append('-DOFT_SUPERLU_VER_MAJOR:STRING="{0}"'.format(mydict["SUPERLU_VER_MAJOR"]))
        if "SUPERLU_DIST_ROOT" in mydict:
            cmake_lines.append("-DOFT_SUPERLU_DIST_ROOT:PATH={0}".format(mydict["SUPERLU_DIST_ROOT"]))
        if "UMFPACK_ROOT" in mydict:
            cmake_lines.append("-DOFT_UMFPACK_ROOT:PATH={0}".format(mydict["UMFPACK_ROOT"]))
            if mydict.get("UMFPACK_LONG",False):
                cmake_lines.append("-DOFT_UMFPACK_LONG:BOOL=TRUE")
    if "STRUMPACK_ROOT" in mydict:
        cmake_lines.append("-DOFT_STRUMPACK_ROOT:PATH={0}".format(mydict["STRUMPACK_ROOT"]))
        if "SCALAPACK_ROOT" in mydict:
            cmake_lines.append("-DOFT_SCALAPACK_ROOT:PATH={0}".format(mydict["SCALAPACK_ROOT"]))
        if "MAGMA_ROOT" in mydict:
            cmake_lines.append("-DOFT_MAGMA_ROOT:PATH={0}".format(mydict["MAGMA_ROOT"]))
    if tmp_dict['OS_TYPE'] == 'Darwin':
        linker_test_source = """
program test_program
implicit none
integer :: i
write(*,*)'Hello World'
end program test_program
        """
        linker_test, compile_res, run_res = check_fortran_compiles_and_runs(linker_test_source, '', mydict)
        if not linker_test:
            if compile_res.find('ld: Assertion failed:') >= 0:
                print('macOS linker bug detected, adding "-Wl,-ld_classic" flags')
                cmake_lines.append('-DCMAKE_EXE_LINKER_FLAGS:STRING="-Wl,-ld_classic"')
                cmake_lines.append('-DCMAKE_SHARED_LINKER_FLAGS:STRING="-Wl,-ld_classic"')
            else:
                error_exit("Unable to compile Fortran test program",
                           ["===Compile output===", compile_res, "===Run output===", run_res])
    cmake_lines += [os.path.abspath(os.path.join(script_dir, os.pardir))]
    cmake_lines_str = ' \\\n  '.join(cmake_lines)
    if len(env_lines) > 0:
        env_lines_str = '# Environment modifications\n' + '\n'.join(env_lines) + '\n\n'
    else:
        env_lines_str = ''
    # Template string
    template = """# Auto-Generated on {date}
# using library build at {base_dir}
# on machine {machine}
# settings: {script_args}

# Setup build and install paths
ROOT_PATH=$(pwd)
BUILD_DIR={cmake_build_dir}
INSTALL_DIR={cmake_install_dir}

# Create fresh build directory
rm -rf $BUILD_DIR
mkdir $BUILD_DIR && cd $BUILD_DIR

""" + env_lines_str + cmake_lines_str + '\n'
    string = template.format(**tmp_dict)
    # Output
    with open('config_cmake.sh', 'w+') as fid:
        fid.write(string)


def find_rocm(name, required):
    # Find ROCm installation and check for required packages
    rocm_path = os.environ.get('ROCM_PATH')
    if not rocm_path:
        result, errcode = run_command("hipconfig --rocmpath")
        rocm_path = result.strip() if errcode == 0 else "/opt/rocm"
    missing = [package for package in required if not os.path.isdir(os.path.join(rocm_path, 'lib', 'cmake', package))]
    if missing:
        error_exit('{0} with HIP requires missing ROCm packages: {1}'.format(name, ', '.join(missing)),
                   ('Searched in "{0}", set ROCM_PATH to use another ROCm installation'.format(rocm_path),))
    return rocm_path


def find_mpi_include(name, config_dict):
    # Find folder with "mpi.h", for sources that are not compiled with the MPI compiler wrappers
    if 'MPI_INCLUDE' in config_dict:
        return config_dict['MPI_INCLUDE']
    # Folders used by the compiler wrapper ("-show" is supported by MPICH and OpenMPI), then next to its "bin" folder
    include_dirs = []
    result, errcode = run_command("{0} -show".format(config_dict['MPI_CXX']))
    if errcode == 0:
        include_dirs = re.findall(r'(?:^|\s)-I\s*(\S+)', result)
    mpi_root = os.path.dirname(os.path.dirname(config_dict['MPI_CXX']))
    include_dirs.append(os.path.join(mpi_root, 'include'))
    for include_dir in include_dirs:
        if os.path.isfile(os.path.join(include_dir, 'mpi.h')):
            return include_dir
    error_exit('{0} could not find the folder containing "mpi.h"'.format(name),
               ('Searched in: {0}'.format(', '.join(include_dirs)), 'Specify the folder with "--mpi_include_dir"'))


class package:
    name = "Unitialized"
    display_name = None
    url = None
    version = None
    file = None
    build_dir = None
    install_dir = None
    root_path = None
    root_build_path = None
    skip = False
    build_timeout = 15
    extra_fetch = []
    patch_files = []
    install_chk_files = []
    config_dict = {}
    children = []

    def setup(self, config_dict):
        error_exit("No setup method defined for package!")
        return config_dict

    def post_child_setup(self, config_dict):
        return config_dict

    def setup_build(self):
        error_exit("No build method defined for package!")

    def install(self, config_dict, keep_build_dirs=False, force=False):
        def handle_children(config_dict):
            for child in self.children:
                config_dict = child.install(config_dict, keep_build_dirs, force)
            return self.post_child_setup(config_dict)
        #
        if self.url is not None:
            # error_exit("No download URL specified for package: " + self.name)
            if self.file is None:
                self.file = self.url.split("/")[-1]
            if self.build_dir is None:
                self.build_dir = os.path.splitext(self.file)[0]
                if os.path.splitext(self.build_dir)[-1] == '.tar':
                    self.build_dir = os.path.splitext(self.build_dir)[0]
            #
            if self.install_dir is None:
                self.install_dir = re.sub(r"[\.]", "_", self.build_dir)
            self.root_path = config_dict['base_dir']
            self.root_build_path = config_dict['build_dir']
        config_dict = self.setup(config_dict)
        if self.skip:
            return handle_children(config_dict)
        if self.install_dir is None:
            error_exit("No install directory specified for package: " + self.name)
        if self.build_dir is None:
            error_exit("No build directory specified for package: " + self.name)
        print("=========================================================")
        print("Building library: {0}".format(self.name if self.display_name is None else self.display_name))
        #
        os.chdir(self.root_build_path)
        self.fetch(force)
        if config_dict['DOWN_ONLY']:
            return handle_children(config_dict)
        if (not os.path.isdir(self.build_dir)) or force:
            self.extract()
        else:
            print("  Using existing folder: {0}".format(self.build_dir))
        #
        build_dir_abspath = os.path.abspath(os.path.join(self.root_build_path, self.build_dir))
        os.chdir(self.build_dir)
        self.setup_build()
        with open("build_tmp.sh", "r") as fid:
            build_hash = hashlib.sha256((fid.read()+self.build_dir+self.install_dir).encode('utf-8')).hexdigest()
        # Check hash against existing install if present
        install_dir_abspath = os.path.abspath(os.path.join(self.root_path, self.install_dir))
        if os.path.isdir(install_dir_abspath) and (not force):
            try:
                with open(os.path.join(install_dir_abspath, "OFT_build_hash.txt"), "r") as fid:
                    existing_hash = fid.read().strip()
            except Exception:
                existing_hash = ''
            if existing_hash == build_hash:
                print("  Using existing installation: {0}".format(install_dir_abspath))
                os.chdir(self.root_path)
                config_dict = self.post_install(config_dict)
                if self.check_install(do_abort=False):
                    config_dict = handle_children(config_dict)
                    # Remove build directory to save space
                    if not keep_build_dirs:
                        shutil.rmtree(build_dir_abspath)
                    return config_dict
            else:
                print("  Ignoring existing installation due to hash mismatch")
                shutil.rmtree(install_dir_abspath)
        print("  Executing build (this may take a few minutes)")
        build_start = time.time()
        self.run_build(self.config_dict)
        build_duration = time.time() - build_start
        build_minutes = math.floor(build_duration/60)
        print("    Elapsed Time = {0}:{1:02d}".format(build_minutes,int(build_duration-build_minutes*60)))
        os.chdir(self.root_path)
        # Check to make sure Installation succeeded
        config_dict = self.post_install(config_dict)
        self.check_install()
        config_dict = handle_children(config_dict)
        # Put hash of build script in install directory for tracking
        with open(os.path.join(install_dir_abspath, "OFT_build_hash.txt"), "w+") as fid:
            fid.write(build_hash)
        # Remove build directory to save space
        if not keep_build_dirs:
            shutil.rmtree(build_dir_abspath)
        return config_dict

    def post_install(self, config_dict):
        return config_dict

    def fetch(self, force=False, nretry=2):
        # Download library archive
        if self.skip:
            return
        if (not os.path.isfile(self.file)) or force:
            fetch_with_fallback(self.url, self.file, self.build_dir, nretry)
        else:
            print("  Using existing file: {0}".format(self.file))
        for args in self.extra_fetch:
            url = args[0]
            if len(args) == 1:
                tmp_file = url.split("/")[-1]
            elif len(args) == 2:
                tmp_file = args[1]
            else:
                error_exit('Invalid "extra_fetch" object!')
            if (not os.path.isfile(tmp_file)) or force:
                fetch_with_fallback(url, tmp_file, None, nretry)
            else:
                print("  Using existing file: {0}".format(tmp_file))

    def extract(self):
        # Extract archive containing library
        if self.skip:
            return
        print("  Extracting file: {0}".format(self.file))
        extract_archive(self.file)
        # Apply patches
        for patch in self.patch_files:
            patch_name = os.path.basename(patch)
            os.chdir(self.build_dir)
            result, errcode = run_command("patch -N -p0 < {0}".format(patch))
            os.chdir("..")
            if errcode == 0:
                print('  Applied patch "{0}"'.format(patch_name))
            else:
                shutil.rmtree(self.build_dir)
                with open("{0}.log".format(patch_name), "w+") as fid:
                    fid.write(result)
                error_exit('Failed to apply patch "{0}"'.format(patch_name),
                           ('See "{0}.log" for more information'.format(os.path.join(self.root_build_path, patch_name)),))

    def setup_root_struct(self, lib_path="lib", inc_path="include", bin_path="bin"):
        # Setup default directory structure
        self.config_dict[self.name + '_ROOT'] = os.path.join(self.root_path, self.install_dir)
        self.config_dict[self.name + '_LIB'] = os.path.join(self.config_dict[self.name + '_ROOT'], lib_path)
        self.config_dict[self.name + '_INCLUDE'] = os.path.join(self.config_dict[self.name + '_ROOT'], inc_path)
        self.config_dict[self.name + '_BIN'] = os.path.join(self.config_dict[self.name + '_ROOT'], bin_path)

    def setup_build_script(self, build_lines, config_dict):
        # Setup build script
        # Write build script to file and add step status checks
        script_lines = ['build_base=$(pwd)', 'rm -f $build_base/build_tmp.stat']
        for line in build_lines:
            line_stripped = line.strip()
            if line_stripped != "":
                if line_stripped.startswith("export ") or line_stripped.endswith("\\"):
                    script_lines += ['{0}'.format(line.format(**config_dict))]
                else:
                    script_lines += ['{0}; echo $? >> $build_base/build_tmp.stat'.format(line.format(**config_dict))]
        with open("build_tmp.sh", "w+") as fid:
            fid.write("\n".join(script_lines))

    def run_build(self, config_dict):
        # Run build script
        if config_dict['SETUP_ONLY']:
            return
        addl_envs = {}
        if 'MACOS_SDK_PATH' in config_dict:
            addl_envs['SDKROOT'] = config_dict['MACOS_SDK_PATH']
        if 'MACOSX_DEPLOYMENT_TARGET' in config_dict:
            addl_envs['MACOSX_DEPLOYMENT_TARGET'] = config_dict['MACOSX_DEPLOYMENT_TARGET']
        result, _ = run_command("bash build_tmp.sh", timeout=self.build_timeout*60, env_vars=addl_envs)
        with open("build_tmp.log", "w+") as fid:
            fid.write(result)
        # Check for build success
        build_success = True
        with open("build_tmp.stat", "r") as fid:
            for line in fid:
                build_success = build_success and (int(line) == 0)
        if not build_success:
            log_path = os.path.join(os.path.join(self.root_build_path, self.build_dir),'build_tmp.log')
            shutil.copy(log_path,os.path.join(self.root_build_path, 'build_error.log'))
            error_exit("Build failed for package: " + self.name,
                       ("See '{0}' for more information".format(log_path),))

    def check_install(self, do_abort=True):
        # Check to make sure Installation succeeded
        # Look for each expected install files
        if self.config_dict['SETUP_ONLY']:
            return True
        for chk_file in self.install_chk_files:
            if not os.path.isfile(chk_file):
                if do_abort:
                    log_path = os.path.join(os.path.join(self.root_build_path, self.build_dir),'build_tmp.log')
                    shutil.copy(log_path,os.path.join(self.root_build_path, 'build_error.log'))
                    error_exit("Installation failed for package: " + self.name,
                               ("Did not find expected install file at path '{0}'".format(chk_file),
                                "See '{0}' for more information".format(log_path)
                                )
                               )
                else:
                    return False
        return True


class CMAKE(package):
    def __init__(self):
        self.name = "CMAKE"
        self.url = "https://github.com/Kitware/CMake/releases/download/v3.27.9/cmake-3.27.9.tar.gz"
        self.version = '3.27'

    def setup(self, config_dict):
        self.config_dict = config_dict.copy()
        self.setup_root_struct()
        # Installation check files
        self.install_chk_files = [os.path.join(self.config_dict['CMAKE_BIN'], 'cmake')]
        # Replace CMAKE executable
        self.config_dict['CMAKE'] = os.path.join(self.config_dict['CMAKE_BIN'], 'cmake')
        self.config_dict['CMAKE_VERSION'] = self.version
        return self.config_dict

    def setup_build(self):
        build_lines = [
            "rm -rf build",
            "mkdir build",
            "cd build",
            "unset CC",
            "unset CXX",
            "unset FC",
            "../bootstrap -- -DCMAKE_USE_OPENSSL=OFF -DCMAKE_INSTALL_PREFIX={CMAKE_ROOT}",
            "make -j{MAKE_THREADS}",
            "make install"
        ]
        self.setup_build_script(build_lines, self.config_dict)


class METIS(package):
    def __init__(self, comp_wrapper=False):
        self.name = "METIS"
        # PETSc's patched METIS 5.1.0 (bundled GKlib, portable GKRAND), as used by PETSc's --download-metis
        # Pinned by commit (tag v5.1.0-p13), which also fixes the archive's top-level directory name
        self.url = "https://bitbucket.org/petsc/pkg-metis/get/08c3082720ff.tar.gz"
        self.file = "petsc-pkg-metis-v5.1.0-p13.tar.gz"
        self.build_dir = "petsc-pkg-metis-08c3082720ff"
        self.install_dir = "metis-5_1_0-p13"
        self.comp_wrapper = comp_wrapper

    def detect_sizes(self):
        print("  Testing METIS sizes")
        with open('tmp.cc', 'w+') as fid:
            fid.write('#include "metis.h"\n\nTEST_INDWIDTH IDXTYPEWIDTH\nTEST_REALWIDTH REALTYPEWIDTH')
        result, _ = run_command("{CC} -E tmp.cc | tail -2".format(**config_dict))
        os.remove('tmp.cc')
        values = result.split()
        idx_size = 4
        real_size = 4
        if int(values[1]) == 64:
            idx_size = 8
        if int(values[3]) == 64:
            real_size = 8
        print("    idx_width  = {0}".format(values[1]))
        print("    real_width = {0}".format(values[3]))
        return idx_size, real_size

    def setup(self, config_dict):
        self.config_dict = config_dict.copy()
        if self.comp_wrapper:
            self.skip = True
            print("Detecting METIS compiler wrapper:")
            try:
                self.detect_sizes()
            except:
                self.skip = False
                print("  Failed, building")
            else:
                print("  METIS found, skiping build")
        if self.skip:
            return self.config_dict
        self.setup_root_struct()
        self.config_dict['METIS_LIBS'] = "-lmetis"
        # Installation check files
        self.install_chk_files = [os.path.join(self.config_dict['METIS_LIB'], 'libmetis.a')]
        #
        return self.config_dict

    def setup_build(self):
        build_dir = os.getcwd()
        cmake_options = [
            '-DCMAKE_INSTALL_PREFIX={METIS_ROOT}',
            '-DCMAKE_C_COMPILER={CC}',
            '-DCMAKE_CXX_COMPILER={CXX}',
            '-DCMAKE_BUILD_TYPE=Release',
            '-DCMAKE_POSITION_INDEPENDENT_CODE:BOOL=ON',
            '-DGKRAND:BOOL=ON',
            '-DMATH_LIB=m',
            '-DGKLIB_PATH=$GKLIB_PATH'
        ]
        if 'MACOS_SDK_PATH' in self.config_dict:
            cmake_options.append('-DCMAKE_OSX_SYSROOT={0}'.format(self.config_dict['MACOS_SDK_PATH']))
        build_lines = [
            "GKLIB_PATH={0}".format(os.path.join(build_dir,"GKlib")),
            "rm -rf build",
            "mkdir -p build",
            "cd build",
            "{CMAKE} " + " ".join(cmake_options) + " .. ",
            "make -j{MAKE_THREADS}",
            "make install"
        ]
        self.setup_build_script(build_lines, self.config_dict)


class MPICH(package):
    def __init__(self, use_headers, ver_major, shared_libs=True):
        self.name = "MPI"
        self.display_name = "MPICH"
        self.ver_major = ver_major
        if ver_major == 3:
            self.url = "https://www.mpich.org/static/downloads/3.3.2/mpich-3.3.2.tar.gz"
        elif ver_major == 4:
            self.url = "https://github.com/pmodels/mpich/releases/download/v4.2.3/mpich-4.2.3.tar.gz"
        else:
            raise ValueError("Unknown MPICH version")
        self.build_timeout = 30
        self.use_headers = use_headers
        self.shared_libs = shared_libs

    def setup(self, config_dict):
        self.config_dict = config_dict.copy()
        if self.use_headers:
            self.config_dict["MPI_USE_HEADERS"] = True
        if "MPI_CC" in config_dict:
            self.skip = True
            print("MPI provided by compiler wrappers: Skipping build")
            return self.config_dict
        if "MPI_LIBS" in config_dict:
            self.skip = True
            print("MPI libraries specified: Skipping build")
            return self.config_dict
        self.setup_root_struct()
        bin_dir = self.config_dict['MPI_BIN']
        self.config_dict['MPI_CC'] = os.path.join(bin_dir, "mpicc")
        self.config_dict['MPI_CXX'] = os.path.join(bin_dir, "mpicxx")
        self.config_dict['MPI_FC'] = os.path.join(bin_dir, "mpif90")
        print('To use MPI please add "{0}" to your path'.format(bin_dir))
        # Installation check files
        self.install_chk_files = [self.config_dict['MPI_CC'], self.config_dict['MPI_FC']]
        return self.config_dict

    def setup_build(self):
        build_lines = [
            "rm -rf build",
            "mkdir build",
            "cd build",
            "export CC={CC}",
            "export FC={FC}"]
        if config_dict['CC_VENDOR'] == 'gnu' and int(config_dict['CC_VERSION'].split(".")[0]) > 9:
            build_lines.append('export FFLAGS=-fallow-argument-mismatch')
        config_options = [
            "--prefix={MPI_ROOT}",
            "--enable-fortran=yes",
            "--without-hip",
            "--without-cuda"
        ]
        if self.config_dict['OS_TYPE'] == 'Darwin' and self.config_dict['CC_VENDOR'] == 'llvm':
            # Libtool cannot build shared Fortran libraries with LLVM Flang on macOS (silently falls back
            # to static), so request static libraries explicitly to ensure dependencies (eg. hwloc) are
            # included in the compiler wrappers
            if self.shared_libs:
                print("  Warning: Shared MPICH libraries are not supported with LLVM on macOS, building static libraries instead")
            self.shared_libs = False
        if self.shared_libs:
            config_options += [
                "--enable-shared=yes",
                "--enable-static=no",
                "--with-pic"
            ]
        else:
            config_options += [
                "--enable-shared=no",
                "--enable-static=yes",
                "--with-pic"
            ]
        if self.config_dict['OS_TYPE'] == 'Darwin':
            print("  macOS detected: Looking for required packages with homebrew")
            # Search for HWLOC
            hwloc_path = brew_prefix("hwloc")
            if hwloc_path is not None:
                print("    Using hwloc from homebrew: {0}".format(hwloc_path))
                config_options.append('--with-hwloc={0}'.format(hwloc_path))
            else:
                print("    Could not find hwloc, using MPICH-bundled version")
            # # Search for PMIx (If external PMIx is used mpiexec is not built)
            # pmix_path = brew_prefix("pmix")
            # if pmix_path is not None:
            #     print("    Using pmix from homebrew: {0}".format(pmix_path))
            #     config_options.append('--with-pmix={0}'.format(pmix_path))
            # else:
            #     print("    Could not find pmix, using MPICH-bundled version")
        build_lines += [
            "../configure " + " ".join(config_options),
            "make -j{MAKE_THREADS}",
            "make install"
        ]
        self.setup_build_script(build_lines, self.config_dict)

    def post_install(self, config_dict):
        # Add MPI bin directory to path for following builds
        os.environ["PATH"] = "{0}:".format(self.config_dict['MPI_BIN']) + os.environ.get("PATH", "")
        return config_dict


class OpenMPI(package):
    def __init__(self, use_headers, shared_libs=True):
        self.name = "MPI"
        self.display_name = "OpenMPI"
        self.url = "https://download.open-mpi.org/release/open-mpi/v5.0/openmpi-5.0.8.tar.gz"
        self.use_headers = use_headers
        self.build_timeout = 30
        self.shared_libs = shared_libs

    def setup(self, config_dict):
        self.config_dict = config_dict.copy()
        if self.use_headers:
            self.config_dict["MPI_USE_HEADERS"] = True
        if "MPI_CC" in config_dict:
            self.skip = True
            print("MPI provided by compiler wrappers: Skipping build")
            return self.config_dict
        if "MPI_LIBS" in config_dict:
            self.skip = True
            print("MPI libraries specified: Skipping build")
            return self.config_dict
        self.setup_root_struct()
        bin_dir = self.config_dict['MPI_BIN']
        self.config_dict['MPI_CC'] = os.path.join(bin_dir, "mpicc")
        self.config_dict['MPI_CXX'] = os.path.join(bin_dir, "mpicxx")
        self.config_dict['MPI_FC'] = os.path.join(bin_dir, "mpif90")
        print('To use MPI please add "{0}" to your path'.format(bin_dir))
        # Installation check files
        self.install_chk_files = [self.config_dict['MPI_CC'], self.config_dict['MPI_FC']]
        return self.config_dict

    def setup_build(self):
        build_lines = [
            "rm -rf build",
            "mkdir build",
            "cd build",
            "export CC={CC}",
            "export CXX={CXX}",
            "export FC={FC}"
        ]
        if config_dict['CC_VENDOR'] == 'gnu' and int(config_dict['CC_VERSION'].split(".")[0]) > 9:
            build_lines.append('export FFLAGS=-fallow-argument-mismatch')
        config_options = [
            "--prefix={MPI_ROOT}",
            "--enable-mpi-fortran=yes",
            "--disable-sphinx",
            "--without-rocm",
            "--without-cuda"
        ]
        if self.shared_libs:
            config_options += [
                "--enable-shared=yes",
                "--enable-static=no",
                "--with-pic"
            ]
        else:
            config_options += [
                "--enable-shared=no",
                "--enable-static=yes",
                "--with-pic"
            ]
        if self.config_dict['OS_TYPE'] == 'Darwin':
            print("  macOS detected: Looking for required packages with homebrew")
            # Search for HWLOC
            hwloc_path = brew_prefix("hwloc")
            if hwloc_path is not None:
                print("    Using hwloc from homebrew: {0}".format(hwloc_path))
                config_options.append('--with-hwloc={0}'.format(hwloc_path))
            else:
                print("    Could not find hwloc, build may fail")
            # Search for PMIx
            pmix_path = brew_prefix("pmix")
            if pmix_path is not None:
                ver_result, errcode = run_command("brew list --versions pmix", timeout=60, env_vars=brew_env)
                if errcode == 0:
                    pmix_ver = ver_result.split()[-1].strip()
                    if not ver_lt(pmix_ver, "6.0"):
                        print("  Found pmix version {0}, which is not compatible with OpenMPI 5.x".format(pmix_ver))
                        config_options.append('--with-pmix=internal')
                    else:
                        print("    Using pmix from homebrew: {0}".format(pmix_path))
                        config_options.append('--with-pmix={0}'.format(pmix_path))
            else:
                print("    Could not find pmix, build may fail")
            # Search for libevent
            libevent_path = brew_prefix("libevent")
            if libevent_path is not None:
                print("    Using libevent from homebrew: {0}".format(libevent_path))
                config_options.append('--with-libevent={0}'.format(libevent_path))
            else:
                print("    Could not find libevent, build may fail")
        build_lines += [
            "../configure " + " ".join(config_options),
            "make -j{MAKE_THREADS}",
            "make install"
        ]
        self.setup_build_script(build_lines, self.config_dict)

    def post_install(self, config_dict):
        # Add MPI bin directory to path for following builds
        os.environ["PATH"] = "{0}:".format(self.config_dict['MPI_BIN']) + os.environ.get("PATH", "")
        return config_dict


class HDF5(package):
    def __init__(self, parallel=False, cmake_build=False, build_hl=False, shared_libs=True):
        self.name = "HDF5"
        self.url = "https://github.com/HDFGroup/hdf5/releases/download/hdf5_1.14.6/hdf5-1.14.6.tar.gz"
        #self.url = "https://github.com/HDFGroup/hdf5/releases/download/2.0.0/hdf5-2.0.0.tar.gz"
        self.parallel = parallel
        self.cmake_build = cmake_build
        self.build_hl = build_hl
        self.shared_libs = shared_libs

    def setup(self, config_dict):
        self.config_dict = config_dict.copy()
        if self.build_hl:
            self.config_dict["HDF5_HAS_HL"] = True
        if "HDF5_CC" in config_dict:
            self.skip = True
            print("HDF5 provided by compiler wrappers: Skipping build")
            return self.config_dict
        self.setup_root_struct()
        bin_dir = self.config_dict['HDF5_BIN']
        if self.parallel:
            self.config_dict['HDF5_CC'] = os.path.join(bin_dir, "h5pcc")
            self.config_dict['HDF5_FC'] = os.path.join(bin_dir, "h5pfc")
        else:
            self.config_dict['HDF5_CC'] = os.path.join(bin_dir, "h5cc")
            self.config_dict['HDF5_FC'] = os.path.join(bin_dir, "h5fc")
        # Installation check files
        self.install_chk_files = [self.config_dict['HDF5_CC'], self.config_dict['HDF5_FC']]
        return self.config_dict

    def setup_build(self):
        build_lines = [
            "rm -rf build",
            "mkdir build",
            "cd build"
        ]
        if self.cmake_build:
            cmake_options = [
                '-DCMAKE_INSTALL_PREFIX:PATH="{HDF5_ROOT}"',
                '-DHDF5_BUILD_FORTRAN:BOOL=ON',
                '-DHDF5_BUILD_CPP_LIB=OFF',
                '-DBUILD_TESTING=OFF',
                '-DHDF5_BUILD_EXAMPLES=OFF',
                '-DHDF5_BUILD_HL_LIB=OFF',
                '-DHDF5_ENABLE_SZIP_SUPPORT=OFF'
            ]
            if self.shared_libs:
                cmake_options += [
                    '-DCMAKE_POSITION_INDEPENDENT_CODE:BOOL=ON',
                    '-DBUILD_SHARED_LIBS:BOOL=ON',
                    '-DBUILD_STATIC_LIBS:BOOL=OFF'
                ]
                if self.config_dict['OS_TYPE'] == 'Darwin' and self.config_dict['CC_VENDOR'] == 'llvm':
                    LLVM_fix_path = os.path.abspath(os.path.join(script_dir, os.pardir))
                    cmake_options.append('-DCMAKE_USER_MAKE_RULES_OVERRIDE:PATH={0}'.format(os.path.join(LLVM_fix_path,"cmake","Apple-LLVMFlang-Fortran.cmake")))
            else:
                cmake_options += [
                    '-DCMAKE_POSITION_INDEPENDENT_CODE:BOOL=ON',
                    '-DBUILD_SHARED_LIBS:BOOL=OFF',
                    '-DBUILD_STATIC_LIBS:BOOL=ON'
                ]
        else:
            configure_options = [
                "--prefix={HDF5_ROOT}",
                "--enable-fortran",
                "--enable-hl=no",
                "--enable-tests=no"
            ]
            if self.shared_libs:
                configure_options += [
                    "--enable-shared=yes",
                    "--enable-static=no",
                    "--with-pic"
                ]
            else:
                configure_options += [
                    "--enable-shared=no",
                    "--enable-static=yes",
                    "--with-pic"
                ]
        if self.build_hl:
            if self.cmake_build:
                cmake_options.append("HDF5_BUILD_HL_LIB:BOOL=ON")
            else:
                configure_options.append("--enable-hl=yes")
        else:
            if not self.cmake_build:
                configure_options.append("--enable-hl=no")
        if self.parallel and ("MPI_CC" in self.config_dict):
            build_lines += [
                "export CC={MPI_CC}",
                "export FC={MPI_FC}"
            ]
        else:
            build_lines += [
                "export CC={CC}",
                "export FC={FC}"
            ]
        if self.parallel:
            if self.cmake_build:
                cmake_options.append("-DHDF5_ENABLE_PARALLEL:BOOL=ON")
            else:
                configure_options.append("--enable-parallel")
            if "MPI_LIBS" in self.config_dict:
                build_lines += [
                    'export CPPFLAGS="-I{MPI_INCLUDE}"',
                    'export FCFLAGS="-I{MPI_INCLUDE}"',
                    'export LDFLAGS="-L{MPI_LIB}"',
                    'export LIBS="{MPI_LIBS}"'
                ]
        if self.cmake_build and ('MACOS_SDK_PATH' in self.config_dict):
            if self.cmake_build:
                cmake_options.append('-DCMAKE_OSX_SYSROOT={0}'.format(self.config_dict['MACOS_SDK_PATH']))
            else:
                configure_options.append('--with-sysroot={0}'.format(self.config_dict['MACOS_SDK_PATH']))
        #
        if self.cmake_build:
            build_lines.append("{CMAKE} " + " ".join(cmake_options) + " ..")
        else:
            build_lines.append("../configure " + " ".join(configure_options))
        build_lines += [
            "make -j{MAKE_THREADS}",
            "make install"
        ]
        self.setup_build_script(build_lines, self.config_dict)


class OpenBLAS(package):
    def __init__(self, build_threaded=False, dynamic_arch=False, no_avx=False, shared_libs=False):
        self.name = "OpenBLAS"
        self.url = "https://github.com/OpenMathLib/OpenBLAS/archive/refs/tags/v0.3.33.tar.gz"
        self.build_dir = "OpenBLAS-0.3.33"
        self.install_dir = "OpenBLAS-0_3_33"
        self.threaded = build_threaded
        self.dynamic_arch = dynamic_arch
        self.no_avx = no_avx
        self.shared_libs = shared_libs
        self.build_timeout = 30

    def setup(self, config_dict):
        self.config_dict = config_dict.copy()
        self.setup_root_struct()
        self.config_dict['BLAS_ROOT'] = self.config_dict['OpenBLAS_ROOT']
        self.config_dict['LAPACK_ROOT'] = self.config_dict['OpenBLAS_ROOT']
        self.config_dict['BLAS_VENDOR'] = "OpenBLAS"
        self.config_dict['LAPACK_LIB'] = self.config_dict['OpenBLAS_LIB']
        self.config_dict['LAPACK_LIBS'] = "-lopenblas"
        if self.shared_libs:
            self.config_dict['BLAS_LIB_PATH'] = os.path.join(self.config_dict['LAPACK_LIB'], 'libopenblas'+self.config_dict['DYN_EXT'])
        else:
            self.config_dict['BLAS_LIB_PATH'] = os.path.join(self.config_dict['LAPACK_LIB'], 'libopenblas.a')
        self.config_dict['LAPACK_LIB_PATH'] = self.config_dict['BLAS_LIB_PATH']
        if self.threaded:
            self.config_dict['OpenBLAS_THREADS'] = True
        else:
            self.config_dict['OpenBLAS_THREADS'] = False
        # Installation check files
        self.install_chk_files = [self.config_dict['BLAS_LIB_PATH']]
        #
        return self.config_dict

    def setup_build(self):
        avx_test_source = """
#include <immintrin.h>
int main(int argc, char** argv) {
  double a[4] = {1.0, 2.0, 3.0, 4.0};
  __m256d t = _mm256_loadu_pd(a);
  return 0;
}
        """
        avx2_test_source = """
#include <immintrin.h>
int main(int argc, char** argv) {
  double a[4] = {1.0, 2.0, 3.0, 4.0};
  __m128i vindex = _mm_set_epi32(0, 2, 1, 3);
  __m256d t = _mm256_i32gather_pd(a, vindex, 8);
  return 0;
}
        """
        tmp_dict = self.config_dict.copy()
        oblas_options = ['NO_CBLAS=1', 'NO_LAPACKE=1']
        if self.shared_libs:
            oblas_options.append('NO_STATIC=1')
        else:
            oblas_options.append('NO_SHARED=1')
        if self.config_dict['MAKE_THREADS'] == 1:
            make_thread = ['NO_PARALLEL_MAKE=1']
        else:
            make_thread = ['MAKE_NB_JOBS={MAKE_THREADS}']
        # fopt = ["-fPIC"]
        #if config_dict['CC_VENDOR'] == 'gnu':
        #    fopt.append("-frecursive")
        if self.threaded:
            oblas_options += ['USE_THREAD=1', 'USE_OPENMP=1']
        else:
            oblas_options += ['USE_THREAD=0', 'USE_LOCKING=1']
        if self.no_avx or (self.config_dict['TARGET_ARCH'] == 'arm64'):
            oblas_options += ['NO_AVX=1', 'NO_AVX2=1']
        else:
            if self.config_dict['OS_TYPE'] == 'Darwin':
                avx_test, _, _ = check_c_compiles_and_runs(avx_test_source, "-mavx", tmp_dict)
                if not avx_test:
                    oblas_options += ['NO_AVX=1']
                avx2_test, _, _ = check_c_compiles_and_runs(avx2_test_source, "-mavx2", tmp_dict)
                if not avx2_test:
                    oblas_options += ['NO_AVX2=1']
        if self.config_dict['CC_VENDOR'] == 'nvidia':
            # OpenBLAS targets a generic CPU with NVIDIA compilers, for which its AVX-512 kernels do not compile
            oblas_options += ['NO_AVX512=1']
        if self.dynamic_arch:
            oblas_options += ['DYNAMIC_ARCH=1']
        build_lines = [
            'export CC={CC}',
            'export FC={FC}',
            'make clean',
            'make {0} shared'.format(' '.join(oblas_options + make_thread)),
            'make {0} install'.format(' '.join(oblas_options + ['NO_PARALLEL_MAKE=1', 'PREFIX={OpenBLAS_ROOT}']))
        ]
        self.setup_build_script(build_lines, tmp_dict)


class MKL(package):
    def __init__(self, mkl_root=None):
        self.name = "MKL"
        self.skip = True
        if mkl_root is None:
            error_exit("MKL root path required when using MKL")
        self.mkl_root = mkl_root

    def setup(self, config_dict):
        self.config_dict = config_dict.copy()
        print("Using MKL library:")
        self.config_dict['BLAS_VENDOR'] = "Intel10_64lp"
        if self.config_dict['CC_VENDOR'] == 'intel':
            print("  Intel compiler flag = {0}".format("-mkl"))
            self.config_dict['MKL_FLAGS'] = "-mkl"
        else:
            # iomp_path = os.path.normpath(os.path.join(self.mkl_root, "../lib"))
            mkl_libs = ("libmkl_intel_lp64.a", "libmkl_intel_thread.a", "libmkl_core.a")
            flag_string = ""
            for mkl_lib in mkl_libs:
                flag_string += "$(MKL_ROOT)/lib/{0} ".format(mkl_lib)
            self.config_dict['MKL_FLAGS'] = flag_string[:-1] #"$(MKL_ROOT)/lib/libmkl_intel_lp64.a $(MKL_ROOT)/lib/libmkl_intel_thread.a $(MKL_ROOT)/lib/libmkl_core.a"
            self.config_dict['BLAS_ROOT'] = self.mkl_root
            self.config_dict['LAPACK_ROOT'] = self.mkl_root
            print("  MKL libraries    = {0}".format(" ".join(mkl_libs)))
        self.config_dict['MKL_ROOT'] = self.mkl_root
        return self.config_dict


class ACCELERATE(package):
    """! BLAS/LAPACK from the macOS Accelerate framework

    Accelerate's legacy Fortran interface (eg. "dgemm_") is not compatible with gfortran, so a small
    shim library mapping the standard Fortran symbols to Accelerate's modern "$NEWLAPACK" interface is
    generated and built by "accelerate_shim.py" from the routines listed in "accelerate_symbols.txt"
    (see that script for details).
    """

    def __init__(self):
        self.name = "ACCELERATE"
        self.display_name = "Accelerate (BLAS/LAPACK shim)"
        self.build_dir = "accelerate_shim"
        self.install_dir = "accelerate_shim"

    def install(self, config_dict, keep_build_dirs=False, force=False):
        # Nothing to download, so set paths that would normally be set from the URL
        self.root_path = config_dict['base_dir']
        self.root_build_path = config_dict['build_dir']
        return super().install(config_dict, keep_build_dirs, force)

    def fetch(self, force=False, nretry=2):
        return

    def extract(self):
        if not os.path.isdir(self.build_dir):
            os.mkdir(self.build_dir)

    def setup(self, config_dict):
        self.config_dict = config_dict.copy()
        if self.config_dict['OS_TYPE'] != 'Darwin':
            error_exit('Accelerate BLAS/LAPACK is only available on macOS')
        if ver_lt(self.config_dict['OS_VER'], '14.0'):
            error_exit('Accelerate BLAS/LAPACK requires macOS >= 14.0 (found {0})'.format(self.config_dict['OS_VER']))
        if ver_lt(self.config_dict.get('MACOSX_DEPLOYMENT_TARGET', '14.0'), '14.0'):
            error_exit('Accelerate BLAS/LAPACK requires MACOSX_DEPLOYMENT_TARGET >= 14.0')
        if self.config_dict['TARGET_ARCH'] not in ('arm64', 'x86_64'):
            error_exit('Unsupported architecture for Accelerate BLAS/LAPACK: {0}'.format(self.config_dict['TARGET_ARCH']))
        self.setup_root_struct()
        # BLAS_VENDOR is intentionally not set: FindBLAS's "Apple" vendor links Accelerate's legacy
        # (f2c) interface directly, so packages must use the shim through BLAS_LIB_PATH/LAPACK_LIB_PATH
        self.config_dict['BLAS_ACCELERATE'] = True
        self.config_dict['LAPACK_LIB'] = self.config_dict['ACCELERATE_LIB']
        self.config_dict['LAPACK_LIBS'] = "-loftaccelerate"
        self.config_dict['BLAS_LIB_PATH'] = os.path.join(self.config_dict['LAPACK_LIB'], 'liboftaccelerate.a')
        self.config_dict['LAPACK_LIB_PATH'] = self.config_dict['BLAS_LIB_PATH']
        # Installation check files
        self.install_chk_files = [self.config_dict['BLAS_LIB_PATH']]
        return self.config_dict

    def setup_build(self):
        # Shim is generated by a helper script from a fixed symbol list; hash of both forces a rebuild if either changes
        shim_script = os.path.join(script_dir, 'accelerate_shim.py')
        hasher = hashlib.sha256()
        for shim_file in (shim_script, os.path.join(script_dir, 'accelerate_symbols.txt')):
            with open(shim_file, 'rb') as fid:
                hasher.update(fid.read())
        script_hash = hasher.hexdigest()
        shim_cmd = [sys.executable, shim_script, '--output', self.config_dict['BLAS_LIB_PATH'],
                    '--cc', self.config_dict['CC'], '--arch', self.config_dict['TARGET_ARCH']]
        if 'MACOS_SDK_PATH' in self.config_dict:
            shim_cmd += ['--sdk_path', self.config_dict['MACOS_SDK_PATH']]
        build_lines = [
            'export OFT_ACCELERATE_SHIM_HASH={0}'.format(script_hash),
            # Command is quoted and escaped here, as it is not a format string
            ' '.join(shlex.quote(arg) for arg in shim_cmd).replace('{', '{{').replace('}', '}}')
        ]
        self.setup_build_script(build_lines, self.config_dict)


class BLAS_LAPACK(package):
    def __init__(self, comp_wrapper=False, blas_lib_path=None, lapack_lib_path=None):
        self.name = "BLAS_LAPACK"
        self.url = "https://github.com/Reference-LAPACK/lapack/archive/refs/tags/v3.12.1.tar.gz"
        self.build_dir = "lapack-3.12.1"
        self.comp_wrapper = comp_wrapper
        self.blas_lib_path = blas_lib_path
        self.lapack_lib_path = lapack_lib_path
        if (self.blas_lib_path is not None) and (self.lapack_lib_path is not None):
            if not os.path.isfile(self.blas_lib_path):
                error_exit('Specified BLAS library "{0}" does not exist'.format(self.blas_lib_path))
            if not os.path.isfile(self.lapack_lib_path):
                error_exit('Specified LAPACK library "{0}" does not exist'.format(self.lapack_lib_path))

    def setup(self, config_dict):
        self.config_dict = config_dict.copy()
        if self.comp_wrapper:
            self.config_dict['BLAS_LIB_PATH'] = "-lm"
            self.config_dict['LAPACK_LIB_PATH'] = "-lm"
            self.skip = True
            print("BLAS/LAPACK provided by compiler wrappers: Skipping build")
            return self.config_dict
        if (self.blas_lib_path is not None) and (self.lapack_lib_path is not None):
            self.config_dict['BLAS_LIB_PATH'] = self.blas_lib_path
            self.config_dict['LAPACK_LIB_PATH'] = self.lapack_lib_path
            self.skip = True
            print("Pre-built BLAS/LAPACK provided: Skipping build")
            return self.config_dict
        self.setup_root_struct()
        self.config_dict['BLAS_ROOT'] = self.config_dict['BLAS_LAPACK_ROOT']
        self.config_dict['LAPACK_ROOT'] = self.config_dict['BLAS_LAPACK_ROOT']
        self.config_dict['BLAS_VENDOR'] = "Generic"
        self.config_dict['LAPACK_LIB'] = self.config_dict['BLAS_LAPACK_LIB']
        self.config_dict['LAPACK_LIBS'] = "-llapack -lblas"
        self.config_dict['BLAS_LIB_PATH'] = os.path.join(self.config_dict['LAPACK_LIB'], 'libblas.a')
        self.config_dict['LAPACK_LIB_PATH'] = os.path.join(self.config_dict['LAPACK_LIB'], 'liblapack.a')
        # Installation check files
        self.install_chk_files = [self.config_dict['BLAS_LIB_PATH'], self.config_dict['LAPACK_LIB_PATH']]
        #
        return self.config_dict

    def setup_build(self):
        fflags = []
        if (self.config_dict['CC_VENDOR'] == 'gnu') and (int(self.config_dict['CC_VERSION'].split(".")[0]) > 9):
            fflags.append("-fallow-argument-mismatch")
        build_lines = [
            "rm -rf build",
            "mkdir build",
            "cd build",
            "export CC={CC}",
            "export FC={FC}"
        ]
        if len(fflags) > 0:
            build_lines += [
                'export FFLAGS="{0}"'.format(" ".join(fflags)),
                'export FCFLAGS="{0}"'.format(" ".join(fflags))
            ]
        cmake_options = [
            "-DCMAKE_INSTALL_PREFIX:PATH={BLAS_LAPACK_ROOT}",
            "-DCMAKE_POSITION_INDEPENDENT_CODE:BOOL=ON",
            "-DBUILD_SHARED_LIBS:BOOL=OFF",
            "-Wno-dev",
            "-DCMAKE_BUILD_TYPE=Release"
        ]
        if 'MACOS_SDK_PATH' in self.config_dict:
            cmake_options.append('-DCMAKE_OSX_SYSROOT={0}'.format(self.config_dict['MACOS_SDK_PATH']))
        build_lines += [
            "{CMAKE} " + " ".join(cmake_options) + " .. ",
            "make -j{MAKE_THREADS}",
            "make install"
        ]
        self.setup_build_script(build_lines, self.config_dict)


class ARPACK(package):
    def __init__(self, parallel=False, link_omp=False, shared_libs=False):
        self.name = "ARPACK"
        self.url = "https://github.com/opencollab/arpack-ng/archive/refs/tags/3.9.1.tar.gz"
        self.build_dir = "arpack-ng-3.9.1"
        self.parallel = parallel
        self.link_omp = link_omp
        self.shared_libs = shared_libs

    def setup(self, config_dict):
        self.config_dict = config_dict.copy()
        self.setup_root_struct()
        if self.parallel:
            self.config_dict['ARPACK_LIBS'] = "-lparpack -larpack"
        else:
            self.config_dict['ARPACK_LIBS'] = "-larpack"
        # Installation check files
        if self.shared_libs:
            self.install_chk_files = [os.path.join(self.config_dict['ARPACK_LIB'], 'libarpack'+self.config_dict['DYN_EXT'])]
        else:
            self.install_chk_files = [os.path.join(self.config_dict['ARPACK_LIB'], 'libarpack.a')]
        #
        return self.config_dict

    def setup_build(self):
        tmp_dict = self.config_dict.copy()
        cmake_options = [
            "-DCMAKE_INSTALL_PREFIX:PATH={ARPACK_ROOT}",
            "-DCMAKE_INSTALL_LIBDIR=lib",
            "-DEXAMPLES=OFF",
            "-DTESTS=OFF"
        ]
        if self.shared_libs:
            cmake_options += [
                '-DCMAKE_POSITION_INDEPENDENT_CODE:BOOL=ON',
                '-DBUILD_SHARED_LIBS:BOOL=ON'
            ]
        else:
            cmake_options += [
                '-DCMAKE_POSITION_INDEPENDENT_CODE:BOOL=ON',
                '-DBUILD_SHARED_LIBS:BOOL=OFF'
            ]
        if "BLAS_LIB_PATH" in self.config_dict:
            cmake_options += [
                '-DBLAS_LIBRARIES:PATH={BLAS_LIB_PATH}',
                '-DLAPACK_LIBRARIES:PATH={LAPACK_LIB_PATH}'
            ]
        build_lines = [
            "rm -rf build",
            "mkdir build",
            "cd build"
        ]
        fflags = []
        if (config_dict['CC_VENDOR'] == 'gnu') and (int(config_dict['CC_VERSION'].split(".")[0]) > 9):
            fflags.append("-fallow-argument-mismatch")
        if self.link_omp:
            fflags.append("{0}".format(tmp_dict['OMP_FLAGS']))
        if self.parallel:
            cmake_options.append("-DMPI=ON")
            if "MPI_CC" in tmp_dict:
                build_lines += [
                    "export CC={MPI_CC}",
                    "export F77={MPI_FC}",
                    "export FC={MPI_FC}",
                    "export MPIF77={MPI_FC}"
                ]
            else:
                build_lines += [
                    "export CC={CC}",
                    "export F77={FC}",
                    "export FC={FC}",
                    'export LDFLAGS="-L{MPI_LIB}"',
                    'export LIBS="{MPI_LIBS}"',
                    'export CPPFLAGS="-I{MPI_INCLUDE}"'
                ]
        else:
            cmake_options.append("-DMPI=OFF")
            build_lines += [
                "export CC={CC}",
                "export F77={FC}",
                "export FC={FC}"
            ]
        if 'MACOS_SDK_PATH' in tmp_dict:
            cmake_options.append('-DCMAKE_OSX_SYSROOT={0}'.format(tmp_dict['MACOS_SDK_PATH']))
        #
        build_lines += [
            'export FFLAGS="{0}"'.format(" ".join(fflags)),
            "{CMAKE} " + " ".join(cmake_options) + " ..",
            "make -j{MAKE_THREADS}",
            "make install"
        ]
        self.setup_build_script(build_lines, tmp_dict)


class SUPERLU(package):
    def __init__(self, comp_wrapper=False, shared_libs=False):
        self.name = "SUPERLU"
        self.url = "https://github.com/xiaoyeli/superlu/archive/refs/tags/v7.0.0.tar.gz"
        self.build_dir = 'superlu-7.0.0'
        self.comp_wrapper = comp_wrapper
        self.shared_libs = shared_libs

    def setup(self, config_dict):
        self.config_dict = config_dict.copy()
        if self.comp_wrapper:
            self.skip = True
            print("SUPERLU provided by compiler wrappers: Skipping build")
            return self.config_dict
        self.setup_root_struct()
        self.config_dict['SUPERLU_LIBS'] = '-lsuperlu'
        # Installation check files
        if self.shared_libs:
            self.install_chk_files = [os.path.join(self.config_dict['SUPERLU_LIB'], 'libsuperlu'+self.config_dict['DYN_EXT'])]
        else:
            self.install_chk_files = [os.path.join(self.config_dict['SUPERLU_LIB'], 'libsuperlu.a')]
        #
        return self.config_dict

    def setup_build(self):
        cmake_options = [
            "-DCMAKE_INSTALL_PREFIX:PATH={SUPERLU_ROOT}",
            "-Denable_blaslib:BOOL=TRUE",
            "-Denable_examples:BOOL=OFF",
            "-Denable_tests:BOOL=OFF",
        ]
        if self.shared_libs:
            cmake_options += [
                '-DCMAKE_POSITION_INDEPENDENT_CODE:BOOL=ON',
                '-DBUILD_SHARED_LIBS:BOOL=ON'
            ]
        else:
            cmake_options += [
                '-DCMAKE_POSITION_INDEPENDENT_CODE:BOOL=ON',
                '-DBUILD_SHARED_LIBS:BOOL=OFF'
            ]
        if "BLAS_LIB_PATH" in self.config_dict:
            cmake_options.append("-DTPL_BLAS_LIBRARIES:PATH={BLAS_LIB_PATH}")
        if 'MACOS_SDK_PATH' in self.config_dict:
            cmake_options.append('-DCMAKE_OSX_SYSROOT={0}'.format(self.config_dict['MACOS_SDK_PATH']))
        build_lines = [
            "rm -rf build",
            "mkdir build",
            "cd build",
            "export CC={CC}",
            "export CXX={CXX}",
            "export FC={FC}",
            "{CMAKE} " + " ".join(cmake_options) + " ..",
            "make -j{MAKE_THREADS}",
            "make install"
        ]
        self.setup_build_script(build_lines, self.config_dict)


class SUPERLU_DIST(package):
    def __init__(self, build_openmp, comp_wrapper=False, shared_libs=False):
        self.name = "SUPERLU_DIST"
        self.url = "https://github.com/xiaoyeli/superlu_dist/archive/refs/tags/v8.2.1.tar.gz"
        self.build_dir = "superlu_dist-8.2.1"
        self.build_openmp = build_openmp
        self.comp_wrapper = comp_wrapper
        self.shared_libs = shared_libs

    def setup(self, config_dict):
        self.config_dict = config_dict.copy()
        if self.comp_wrapper:
            self.skip = True
            print("SUPERLU_DIST provided by compiler wrappers: Skipping build")
            return self.config_dict
        self.setup_root_struct()
        self.config_dict['SUPERLU_DIST_LIBS'] = "-lsuperlu_dist"
        #
        if self.shared_libs:
            self.install_chk_files = [os.path.join(self.config_dict['SUPERLU_DIST_LIB'], 'libsuperlu_dist'+self.config_dict['DYN_EXT'])]
        else:
            self.install_chk_files = [os.path.join(self.config_dict['SUPERLU_DIST_LIB'], "libsuperlu_dist.a")]
        return self.config_dict

    def setup_build(self):
        #
        tmp_dict = self.config_dict.copy()
        if 'MPI_CXX' not in self.config_dict:
            error_exit('SuperLU-DIST requires an MPI C++ compiler')
        cmake_options = [
            "-DTPL_ENABLE_PARMETISLIB:BOOL=FALSE",
            "-DCMAKE_INSTALL_PREFIX:PATH={SUPERLU_DIST_ROOT}",
            "-Denable_tests=OFF -Denable_examples=OFF",
            "-DMPI_Fortran_COMPILER={MPI_FC}",
            "-DMPI_C_COMPILER={MPI_CC}",
            "-DMPI_CXX_COMPILER={MPI_CXX}",
            "-DCMAKE_INSTALL_LIBDIR=lib",
        ]
        if self.config_dict['CC_VENDOR'] == 'gnu'and ver_gt(self.config_dict.get("CC_VERSION","0.0"), "12.99"):
            cmake_options.append('-DCMAKE_C_FLAGS="-std=c11"')
        if self.shared_libs:
            cmake_options += [
                '-DCMAKE_POSITION_INDEPENDENT_CODE:BOOL=ON',
                '-DBUILD_SHARED_LIBS:BOOL=ON',
                '-DBUILD_STATIC_LIBS:BOOL=OFF'
            ]
        else:
            cmake_options += [
                '-DCMAKE_POSITION_INDEPENDENT_CODE:BOOL=ON',
                '-DBUILD_SHARED_LIBS:BOOL=OFF',
                '-DBUILD_STATIC_LIBS:BOOL=ON'
            ]
        if "BLAS_LIB_PATH" in self.config_dict:
            cmake_options += [
                "-DTPL_BLAS_LIBRARIES:PATH={BLAS_LIB_PATH}",
                "-DTPL_LAPACK_LIBRARIES:PATH={LAPACK_LIB_PATH}"
            ]
        if self.build_openmp:
            cmake_options.append("-Denable_openmp:BOOL=TRUE")
        else:
            cmake_options.append("-Denable_openmp:BOOL=FALSE")
        if 'MACOS_SDK_PATH' in self.config_dict:
            cmake_options.append('-DCMAKE_OSX_SYSROOT={0}'.format(self.config_dict['MACOS_SDK_PATH']))
        build_lines = [
            "rm -rf build_dir",
            "mkdir build_dir",
            "cd build_dir",
            "export CC={CC}",
            "export CXX={CXX}",
            "export FC={FC}",
            "{CMAKE} " + " ".join(cmake_options) + " ..",
            "make -j{MAKE_THREADS}",
            "make install"
        ]
        self.setup_build_script(build_lines, tmp_dict)


class UMFPACK(package):
    def __init__(self, use_long=False, comp_wrapper=False, shared_libs=False):
        self.name = "UMFPACK"
        self.use_long = use_long
        self.url = "https://github.com/DrTimothyAldenDavis/SuiteSparse/archive/refs/tags/v7.10.1.tar.gz"
        self.build_dir = "SuiteSparse-7.10.1"
        self.install_dir = "UMFPACK-6_3_5"
        self.comp_wrapper = comp_wrapper
        self.shared_libs = shared_libs

    def setup(self, config_dict):
        self.config_dict = config_dict.copy()
        if self.comp_wrapper:
            self.skip = True
            print("UMFPACK provided by compiler wrappers: Skipping build")
            return self.config_dict
        self.setup_root_struct()
        self.config_dict['UMFPACK_LIBS'] = "-lumfpack -lamd -lsuitesparseconfig"
        if self.use_long:
            self.config_dict['UMFPACK_LONG'] = True
        # Installation check files
        if self.shared_libs:
            self.install_chk_files = [os.path.join(self.config_dict['UMFPACK_LIB'], 'libumfpack'+self.config_dict['DYN_EXT'])]
        else:
            self.install_chk_files = [os.path.join(self.config_dict['UMFPACK_LIB'], 'libumfpack.a')]
        #
        return self.config_dict

    def setup_build(self):
        if ver_lt(self.config_dict.get('CMAKE_VERSION','0.0'),"3.22"):
            error_exit('CMAKE >= 3.22 required for UMFPACK', ('Update or retry with "--build_cmake=1" to build a compatible version',))
        AMD_CMAKE_options = [
            "-DCMAKE_INSTALL_PREFIX={UMFPACK_ROOT}",
            "-DCMAKE_INSTALL_LIBDIR=lib",
            "-DSUITESPARSE_USE_CUDA:BOOL=OFF" # Not used by OFT, otherwise enabled if CUDA is found
        ]
        if self.shared_libs:
            AMD_CMAKE_options += [
                '-DCMAKE_POSITION_INDEPENDENT_CODE:BOOL=ON',
                '-DBUILD_SHARED_LIBS:BOOL=ON',
                '-DBUILD_STATIC_LIBS:BOOL=OFF'
            ]
        else:
            AMD_CMAKE_options += [
                '-DCMAKE_POSITION_INDEPENDENT_CODE:BOOL=ON',
                '-DBUILD_SHARED_LIBS:BOOL=OFF',
                '-DBUILD_STATIC_LIBS:BOOL=ON'
            ]
        if self.config_dict.get('OpenBLAS_THREADS',False):
            AMD_CMAKE_options.append("-DCMAKE_EXE_LINKER_FLAGS={0}".format(self.config_dict['OMP_FLAGS']))
        if 'MACOS_SDK_PATH' in self.config_dict:
            AMD_CMAKE_options.append('-DCMAKE_OSX_SYSROOT={0}'.format(self.config_dict['MACOS_SDK_PATH']))
        if 'BLAS_ROOT' in self.config_dict:
            config_CMAKE_options = AMD_CMAKE_options.copy() + [
                "-DBLAS_ROOT:PATH={BLAS_ROOT}",
                "-DBLA_VENDOR:STRING={BLAS_VENDOR}"
            ]
        elif self.config_dict.get('BLAS_ACCELERATE',False):
            config_CMAKE_options = AMD_CMAKE_options.copy() + [
                "-DBLAS_LIBRARIES:FILEPATH={BLAS_LIB_PATH}",
                "-DLAPACK_LIBRARIES:FILEPATH={LAPACK_LIB_PATH}"
            ]
        else:
            config_CMAKE_options = AMD_CMAKE_options.copy()
        UMFPACK_CMAKE_options = config_CMAKE_options.copy() + [
            "-DUMFPACK_USE_CHOLMOD:BOOL=OFF"
        ]
        if (config_dict['CC_VENDOR'] == 'gnu') and (self.config_dict['OS_TYPE'] == 'Darwin'):
            UMFPACK_CMAKE_options.append("-DCMAKE_SHARED_LINKER_FLAGS:STRING=-lgfortran")
        #
        build_lines = [
            "export CC={CC}",
            "export CX={CXX}",
            "export FC={FC}"
        ]
        if 'CMAKE_BIN' in self.config_dict:
            build_lines += ["export PATH={0}:$PATH".format(self.config_dict['CMAKE_BIN'])]
        build_lines += [
            "export JOBS={MAKE_THREADS}",
            "export OPTIMIZATION=-O2",
            "export AUTOCC=no",
            "make distclean",
            "cd SuiteSparse_config",
            'make library CMAKE_OPTIONS="{0}"'.format(' '.join(config_CMAKE_options)),
            "make install",
            "cd ..",
            "cd AMD",
            'make library CMAKE_OPTIONS="{0}"'.format(' '.join(AMD_CMAKE_options)),
            "make install",
            "cd ..",
            "cd UMFPACK",
            'make library CMAKE_OPTIONS="{0}"'.format(' '.join(UMFPACK_CMAKE_options)),
            "make install"
        ]
        if not self.shared_libs:
            if self.config_dict['OS_TYPE'] == 'Darwin':
                build_lines += ["rm -f {UMFPACK_ROOT}/lib/lib*.dylib*"]
            else:
                build_lines += ["rm -f {UMFPACK_ROOT}/lib/lib*.so*"]
        self.setup_build_script(build_lines, self.config_dict)


class SCALAPACK(package):
    def __init__(self, shared_libs=False):
        self.name = "SCALAPACK"
        self.url = "https://github.com/Reference-ScaLAPACK/scalapack/archive/refs/tags/v2.2.2.tar.gz"
        self.build_dir = "scalapack-2.2.2"
        self.shared_libs = shared_libs

    def setup(self, config_dict):
        self.config_dict = config_dict.copy()
        self.setup_root_struct()
        self.config_dict['SCALAPACK_LIBS'] = "-lscalapack"
        # Installation check files
        if self.shared_libs:
            self.install_chk_files = [os.path.join(self.config_dict['SCALAPACK_LIB'], 'libscalapack'+self.config_dict['DYN_EXT'])]
        else:
            self.install_chk_files = [os.path.join(self.config_dict['SCALAPACK_LIB'], 'libscalapack.a')]
        return self.config_dict

    def setup_build(self):
        if 'MPI_CC' not in self.config_dict:
            error_exit('ScaLAPACK requires MPI compilers')
        cmake_options = [
            "-DCMAKE_INSTALL_PREFIX:PATH={SCALAPACK_ROOT}",
            "-DCMAKE_INSTALL_LIBDIR=lib",
            "-DCMAKE_BUILD_TYPE=Release",
            "-DSCALAPACK_BUILD_TESTS:BOOL=OFF",
            "-DCMAKE_POSITION_INDEPENDENT_CODE:BOOL=ON"
        ]
        if self.shared_libs:
            cmake_options.append('-DBUILD_SHARED_LIBS:BOOL=ON')
        else:
            cmake_options.append('-DBUILD_SHARED_LIBS:BOOL=OFF')
        if "BLAS_LIB_PATH" in self.config_dict:
            cmake_options += [
                "-DBLAS_LIBRARIES:PATH={BLAS_LIB_PATH}",
                "-DLAPACK_LIBRARIES:PATH={LAPACK_LIB_PATH}"
            ]
        if self.config_dict['CC_VENDOR'] == 'gnu':
            # Legacy (K&R style) C sources (C23 is the default in GCC 15+) and Fortran argument mismatches
            cmake_options.append('-DCMAKE_C_FLAGS="-std=gnu17 -Wno-implicit-function-declaration -Wno-incompatible-pointer-types -Wno-implicit-int"')
            if int(self.config_dict['CC_VERSION'].split(".")[0]) > 9:
                cmake_options.append('-DCMAKE_Fortran_FLAGS="-fallow-argument-mismatch"')
        elif self.config_dict['CC_VENDOR'] == 'llvm':
            # Legacy (K&R style) C sources: implicit declarations are errors by default in Clang 16+
            cmake_options.append('-DCMAKE_C_FLAGS="-std=gnu17 -Wno-implicit-function-declaration -Wno-incompatible-pointer-types -Wno-implicit-int"')
        if 'MACOS_SDK_PATH' in self.config_dict:
            cmake_options.append('-DCMAKE_OSX_SYSROOT={0}'.format(self.config_dict['MACOS_SDK_PATH']))
        build_lines = [
            "rm -rf build_dir",
            "mkdir build_dir",
            "cd build_dir",
            "export CC={MPI_CC}",
            "export FC={MPI_FC}",
            # Allow configure with CMake 4+ (also needed by the nested BLACS configure step)
            "export CMAKE_POLICY_VERSION_MINIMUM=3.5",
            "{CMAKE} " + " ".join(cmake_options) + " ..",
            "make -j{MAKE_THREADS}",
            "make install"
        ]
        self.setup_build_script(build_lines, self.config_dict)


class MAGMA(package):
    def __init__(self, build_openmp, hip_arch, shared_libs=False):
        self.name = "MAGMA"
        self.url = "https://icl.utk.edu/projectsfiles/magma/downloads/magma-2.10.0.tar.gz"
        self.build_openmp = build_openmp
        self.hip_arch = hip_arch
        self.shared_libs = shared_libs
        # Many kernels for each GPU type
        self.build_timeout = 60*len(hip_arch.split(','))

    def setup(self, config_dict):
        self.config_dict = config_dict.copy()
        self.setup_root_struct()
        self.config_dict['MAGMA_LIBS'] = "-lmagma"
        # Installation check files
        lib_ext = self.config_dict['DYN_EXT'] if self.shared_libs else '.a'
        self.install_chk_files = [
            os.path.join(self.config_dict['MAGMA_LIB'], 'libmagma'+lib_ext),
            os.path.join(self.config_dict['MAGMA_INCLUDE'], 'magma_v2.h'),
            os.path.join(self.config_dict['MAGMA_INCLUDE'], 'magma_config.h')
        ]
        return self.config_dict

    def setup_build(self):
        if ver_lt(self.config_dict.get('CMAKE_VERSION','0.0'),"3.21"):
            error_exit('CMAKE >= 3.21 required for MAGMA', ('Update or retry with "--build_cmake=1" to build a compatible version',))
        rocm_path = find_rocm(self.name, ('hip', 'hipblas', 'hipsparse', 'rocblas'))
        # GPU_TARGETS (used by HIP's CMake package) selects the GPU types. MAGMA's own GPU_TARGET is not used for
        # compiling, and without GPU_TARGETS the GPUs of the build machine are used
        cmake_options = [
            "-DCMAKE_BUILD_TYPE=Release",
            "-DMAGMA_ENABLE_HIP:BOOL=ON",
            "-DMAGMA_ENABLE_CUDA:BOOL=OFF",
            "-DUSE_FORTRAN:BOOL=OFF",
            '-DGPU_TARGET:STRING="{0}"'.format(self.hip_arch.replace(',', ';')),
            '-DGPU_TARGETS:STRING="{0}"'.format(self.hip_arch.replace(',', ';')),
            "-DCMAKE_PREFIX_PATH:PATH={0}".format(rocm_path),
            '-DCMAKE_POSITION_INDEPENDENT_CODE:BOOL=ON',
            '-DBUILD_SHARED_LIBS:BOOL={0}'.format('ON' if self.shared_libs else 'OFF')
        ]
        if not self.build_openmp:
            cmake_options.append("-DCMAKE_DISABLE_FIND_PACKAGE_OpenMP:BOOL=ON")
        if "LAPACK_LIB_PATH" in self.config_dict:
            cmake_options.append('-DLAPACK_LIBRARIES:STRING="{LAPACK_LIB_PATH};{BLAS_LIB_PATH}"')
        build_lines = [
            "rm -rf build_dir",
            "mkdir build_dir",
            "cd build_dir",
            # All sources are compiled as HIP code
            "export CC={0}".format(os.path.join(rocm_path, 'lib', 'llvm', 'bin', 'clang')),
            "export CXX={0}".format(os.path.join(rocm_path, 'lib', 'llvm', 'bin', 'clang++')),
            "{CMAKE} " + " ".join(cmake_options) + " ..",
            "make -j{MAKE_THREADS} magma",  # Skip tests and sparse library
            # The install target requires the sparse library
            "mkdir -p {MAGMA_LIB} {MAGMA_INCLUDE}",
            "cp -P lib/libmagma.* {MAGMA_LIB}",
            "cp ../include/*.h include/magma_config.h {MAGMA_INCLUDE}"
        ]
        self.setup_build_script(build_lines, self.config_dict)


class STRUMPACK(package):
    def __init__(self, build_openmp, with_mpi=False, comp_wrapper=False, shared_libs=False, hip_arch=None, with_magma=False):
        self.name = "STRUMPACK"
        self.url = "https://github.com/pghysels/STRUMPACK/archive/refs/tags/v8.1.0.tar.gz"
        self.build_dir = "STRUMPACK-8.1.0"
        self.build_openmp = build_openmp
        self.with_mpi = with_mpi
        self.comp_wrapper = comp_wrapper
        self.shared_libs = shared_libs
        self.hip_arch = hip_arch
        self.with_magma = with_magma

    def setup(self, config_dict):
        self.config_dict = config_dict.copy()
        if self.comp_wrapper:
            self.skip = True
            print("STRUMPACK provided by compiler wrappers: Skipping build")
            return self.config_dict
        self.setup_root_struct()
        self.config_dict['STRUMPACK_LIBS'] = "-lstrumpack"
        # Installation check files
        if self.shared_libs:
            self.install_chk_files = [os.path.join(self.config_dict['STRUMPACK_LIB'], 'libstrumpack'+self.config_dict['DYN_EXT'])]
        else:
            self.install_chk_files = [os.path.join(self.config_dict['STRUMPACK_LIB'], 'libstrumpack.a')]
        #
        return self.config_dict

    def setup_build(self):
        if ver_lt(self.config_dict.get('CMAKE_VERSION','0.0'),"3.21"):
            error_exit('CMAKE >= 3.21 required for STRUMPACK', ('Update or retry with "--build_cmake=1" to build a compatible version',))
        # Local build (optionally with MPI using ScaLAPACK, and with HIP for AMD GPUs), other GPU and optional TPLs disabled
        cmake_options = [
            "-DCMAKE_INSTALL_PREFIX:PATH={STRUMPACK_ROOT}",
            "-DCMAKE_INSTALL_LIBDIR=lib",
            "-DCMAKE_BUILD_TYPE=Release",
            "-DSTRUMPACK_USE_CUDA:BOOL=OFF",
            "-DSTRUMPACK_USE_HIP:BOOL={0}".format("ON" if self.hip_arch else "OFF"),
            "-DSTRUMPACK_USE_SYCL:BOOL=OFF",
            "-DTPL_ENABLE_SLATE:BOOL=OFF",
            "-DTPL_ENABLE_PARMETIS:BOOL=OFF",
            "-DTPL_ENABLE_SCOTCH:BOOL=OFF",
            "-DTPL_ENABLE_PTSCOTCH:BOOL=OFF",
            "-DTPL_ENABLE_COMBBLAS:BOOL=OFF",
            "-DTPL_ENABLE_BPACK:BOOL=OFF",
            "-DTPL_ENABLE_ZFP:BOOL=OFF",
            "-DTPL_ENABLE_SZ3:BOOL=OFF",
            "-DTPL_ENABLE_MAGMA:BOOL={0}".format("ON" if self.with_magma else "OFF"),
            "-DTPL_ENABLE_KBLAS:BOOL=OFF",
            "-DTPL_ENABLE_MATLAB:BOOL=OFF",
            # STRUMPACK's bundled (Fortran) minimum degree ordering defines genmmd_, which SuperLU also defines
            # with a different argument list. When both are linked, SuperLU's MMD column orderings
            # (ColPerm = MMD_ATA, MMD_AT_PLUS_A) can call STRUMPACK's genmmd_ and crash. Rename it, and its
            # helpers mmdint_, mmdelm_, mmdupd_ and mmdnum_ (generic names, slu_-prefixed in SuperLU), in
            # STRUMPACK's preprocessed sources, with names of the same length to keep fixed-form lines within
            # 72 columns. STRUMPACK itself only calls their driver ordmmd_.
            '-DCMAKE_Fortran_FLAGS:STRING="-Dgenmmd=spgmmd -Dmmdint=spmint -Dmmdelm=spmelm -Dmmdupd=spmupd -Dmmdnum=spmnum"'
        ]
        extra_lines = []
        check_lines = []
        if self.with_magma:
            cmake_options.append("-DTPL_MAGMA_PREFIX:PATH={MAGMA_ROOT}")
        if self.hip_arch:
            rocm_path = find_rocm(self.name, ('hip', 'hipblas', 'hipsparse', 'rocblas', 'rocprim', 'rocsolver'))
            cmake_options += [
                '-DCMAKE_HIP_ARCHITECTURES:STRING="{0}"'.format(self.hip_arch.replace(',', ';')),
                "-DCMAKE_PREFIX_PATH:PATH={0}".format(rocm_path)
            ]
            # STRUMPACK uses the GPU unless told otherwise, but its constructors (with MPI) already look for one and
            # exit if there is none. Change the default, as OFT selects the GPU itself and enables its use if needed
            extra_lines = ["sed -i.orig 's/bool use_gpu_ = true;/bool use_gpu_ = false;/' ../src/StrumpackOptions.hpp"]
            if self.with_magma:
                extra_lines += [
                    # Free the factors on the GPU before they are computed again. Otherwise both are stored at the same
                    # time, and the old ones are used for solves if the new ones no longer fit in GPU memory
                    "sed -i.orig -e 's/^ *std::vector<std::vector<F_t\\*>> fp(lvls);/dev_factors_.reset(); &/'"
                    # Print warning for solves on the CPU only once (also fixes builds without MPI)
                    " -e 's/if (!mpi_rank())/static bool warned = false; if (!std::exchange(warned, true))/'"
                    " -e 's/^#include <array>/#include <utility>\\n&/' ../src/sparse/fronts/FrontMAGMA.cpp",
                    # Use the active GPU instead of the first one
                    "sed -i.orig 's/magma_queue_create_from_hip(0,/"
                    "magma_queue_create_from_hip([]{{ int d = 0; hipGetDevice(\\&d); return d; }}(),/' ../src/dense/HIPWrapper.cpp"
                ]
                # STRUMPACK continues without MAGMA if it is not found
                check_lines = ["grep -q '^#define STRUMPACK_USE_MAGMA' {STRUMPACK_INCLUDE}/StrumpackConfig.h"]
        if self.build_openmp:
            cmake_options.append("-DSTRUMPACK_USE_OPENMP:BOOL=ON")
        else:
            cmake_options.append("-DSTRUMPACK_USE_OPENMP:BOOL=OFF")
        compilers = {'CC': '{CC}', 'CXX': '{CXX}', 'FC': '{FC}'}
        if self.with_mpi:
            if ('MPI_CXX' not in self.config_dict) or ('SCALAPACK_LIB' not in self.config_dict):
                error_exit('STRUMPACK with MPI requires an MPI C++ compiler and ScaLAPACK')
            cmake_options += [
                "-DSTRUMPACK_USE_MPI:BOOL=ON",
                "-DTPL_SCALAPACK_LIBRARIES:PATH={0}".format(os.path.join(self.config_dict['SCALAPACK_LIB'], 'libscalapack.a'))
            ]
            compilers = {'CC': '{MPI_CC}', 'CXX': '{MPI_CXX}', 'FC': '{MPI_FC}'}
            if self.hip_arch:
                # HIP sources are not compiled with the MPI compiler wrappers
                cmake_options.append('-DCMAKE_HIP_FLAGS:STRING="-I{0}"'.format(find_mpi_include(self.name, self.config_dict)))
        else:
            cmake_options.append("-DSTRUMPACK_USE_MPI:BOOL=OFF")
        if self.shared_libs:
            cmake_options += [
                '-DCMAKE_POSITION_INDEPENDENT_CODE:BOOL=ON',
                '-DBUILD_SHARED_LIBS:BOOL=ON'
            ]
        else:
            cmake_options += [
                '-DCMAKE_POSITION_INDEPENDENT_CODE:BOOL=ON',
                '-DBUILD_SHARED_LIBS:BOOL=OFF'
            ]
        if "METIS_ROOT" in self.config_dict:
            cmake_options.append("-DTPL_METIS_PREFIX:PATH={METIS_ROOT}")
        if "BLAS_LIB_PATH" in self.config_dict:
            cmake_options += [
                "-DTPL_BLAS_LIBRARIES:PATH={BLAS_LIB_PATH}",
                "-DTPL_LAPACK_LIBRARIES:PATH={LAPACK_LIB_PATH}"
            ]
        if 'MACOS_SDK_PATH' in self.config_dict:
            cmake_options.append('-DCMAKE_OSX_SYSROOT={0}'.format(self.config_dict['MACOS_SDK_PATH']))
        build_lines = [
            "rm -rf build_dir",
            "mkdir build_dir",
            "cd build_dir",
            "export CC={0}".format(compilers['CC']),
            "export CXX={0}".format(compilers['CXX']),
            "export FC={0}".format(compilers['FC'])
        ] + extra_lines + [
            "{CMAKE} " + " ".join(cmake_options) + " ..",
            "make -j{MAKE_THREADS} strumpack",  # Skip tests and examples
            "make install/fast"
        ] + check_lines
        self.setup_build_script(build_lines, self.config_dict)


class LIBXML2(package):
    def __init__(self, static_libs=True):
        self.name = "LIBXML2"
        self.url = "https://gitlab.gnome.org/GNOME/libxml2/-/archive/v2.15.2/libxml2-v2.15.2.tar.gz"
        self.static_libs = static_libs

    def setup(self, config_dict):
        self.config_dict = config_dict.copy()
        self.setup_root_struct()
        install_path = os.path.join(self.root_path, self.install_dir)
        self.config_dict["LIBXML2_INCLUDE"] = os.path.join(install_path, "include")
        self.config_dict["LIBXML2_LIBS"] = "-lxml2"
        # # Installation check files
        # if self.static_libs:
        #     self.install_chk_files = [os.path.join(self.config_dict['LIBXML2_LIB'], 'libxml2.a')]
        # else:
        #     self.install_chk_files = [os.path.join(self.config_dict['LIBXML2_LIB'], 'libxml2'+self.config_dict['DYN_EXT'])]
        #
        return self.config_dict

    def setup_build(self):
        build_lines = [
            "rm -rf build",
            "mkdir build",
            "cd build",
            "export CC={CC}"
        ]
        cmake_options = [
            '-DCMAKE_INSTALL_PREFIX:PATH={LIBXML2_ROOT}',
            '-DCMAKE_POSITION_INDEPENDENT_CODE:BOOL=ON',
            '-DLIBXML2_WITH_PROGRAMS:BOOL=OFF',
            '-DLIBXML2_WITH_TESTS:BOOL=OFF',
            '-DLIBXML2_WITH_ICONV:BOOL=OFF'
        ]
        if self.static_libs:
            cmake_options += [
                '-DBUILD_SHARED_LIBS:BOOL=OFF'
            ]
        else:
            cmake_options += [
                '-DBUILD_SHARED_LIBS:BOOL=ON'
            ]
        build_lines += [
            "{CMAKE} " + " ".join(cmake_options) + " ..",
            "make -j{MAKE_THREADS}",
            "make install"
        ]
        self.setup_build_script(build_lines, self.config_dict)


class PETSC(package):
    def __init__(self, debug=False, with_openmp=False, with_superlu=False, with_superlu_dist=False, with_umfpack=False,
                 with_mumps=False, version="3.23", comp_wrapper=False, shared_libs=None, mpi_f08=True):
        self.name = "PETSC"
        self.display_name = "PETSc"
        self.version = version
        if self.version == '3.20':
            self.url = "https://gitlab.com/petsc/petsc/-/archive/v3.20.6/petsc-v3.20.6.tar.gz"
        elif self.version == '3.21':
            self.url = "https://gitlab.com/petsc/petsc/-/archive/v3.21.6/petsc-v3.21.6.tar.gz"
        elif self.version == '3.22':
            self.url = "https://gitlab.com/petsc/petsc/-/archive/v3.22.5/petsc-v3.22.5.tar.gz"
        elif self.version == '3.23':
            self.url = "https://gitlab.com/petsc/petsc/-/archive/v3.23.7/petsc-v3.23.7.tar.gz"
        elif self.version == '3.24':
            self.url = "https://gitlab.com/petsc/petsc/-/archive/v3.24.6/petsc-v3.24.6.tar.gz"
        elif self.version == '3.25':
            self.url = "https://gitlab.com/petsc/petsc/-/archive/v3.25.2/petsc-v3.25.2.tar.gz"
        else:
            error_exit('Invalid PETSc version requested (3.20 <= version <= 3.25)')
        self.debug = debug
        self.with_openmp = with_openmp
        self.with_superlu = with_superlu
        self.with_superlu_dist = with_superlu_dist
        self.with_umfpack = with_umfpack
        self.with_mumps = with_mumps
        self.comp_wrapper = comp_wrapper
        self.shared_libs = shared_libs
        self.mpi_f08 = mpi_f08
        # Building PETSc with external solvers (eg. MUMPS, SuperLU-DIST) can exceed the default timeout
        self.build_timeout = 30

    def detect_version(self):
        print("  Testing PETSc version")
        with open('tmp.c', 'w+') as fid:
            fid.write('#include "petscversion.h"\n\nPETSC_VERSION_MAJOR PETSC_VERSION_MINOR')
        command = "{CC} -E tmp.c | tail -1".format(**self.config_dict)
        result, errcode = run_command(command)
        os.remove('tmp.c')
        if errcode == 0:
            values = result.split()
            ver_major = int(values[0])
            ver_minor = int(values[1])
            print("    Found PETSc version {0}.{1} ".format(ver_major, ver_minor))
            return ver_major, ver_minor
        else:
            return None, None

    def setup(self, config_dict):
        self.config_dict = config_dict.copy()
        if self.comp_wrapper:
            self.skip = True
            # Detect PETSc version
            ver_major, ver_minor = self.detect_version()
            if ver_major is None:
                print("    PETSc not found!")
                sys.exit(1)
            self.version = '{0}.{1}'.format(ver_major, ver_minor)
            # self.config_dict['COMP_DEFS'].append('-DHAVE_PETSC -DPETSC_VERSION_MAJOR={0} -DPETSC_VERSION_MINOR={1}'.format(ver_major, ver_minor))
            try:
                metis_tmp = METIS()
                metis_tmp.detect_sizes()
            except:
                print("    Cannot detect PETSc METIS!")
                sys.exit(1)
            return self.config_dict
        self.setup_root_struct()
        # PETSc < 3.25 always builds its Fortran interface on the "mpi" module (integer handles)
        if self.mpi_f08 and ver_lt(self.version, "3.25"):
            print("  Note: PETSc {0} does not support the MPI Fortran 2008 interface, header-based interface will be used".format(self.version))
            self.mpi_f08 = False
            self.config_dict["MPI_USE_HEADERS"] = True
        # Setup library build type
        if self.shared_libs is None:
            if self.config_dict['OS_TYPE'] == 'Darwin':
                self.shared_libs = False
            else:
                self.shared_libs = True
        # Setup libraries
        libsuffix = '.a'
        if self.shared_libs:
            libsuffix = self.config_dict['DYN_EXT']
        self.config_dict['METIS_ROOT'] = self.config_dict["PETSC_ROOT"]
        self.config_dict['PETSC_LIBS'] = "-lpetsc"
        if self.with_umfpack:
            self.config_dict['PETSC_LIBS'] += " -lumfpack -lamd"
            self.install_chk_files.append(os.path.join(self.config_dict['PETSC_LIB'], 'libumfpack'+libsuffix))
        if self.with_superlu:
            self.config_dict['PETSC_LIBS'] += " -lsuperlu"
            self.install_chk_files.append(os.path.join(self.config_dict['PETSC_LIB'], 'libsuperlu'+libsuffix))
        if self.with_superlu_dist:
            self.config_dict['PETSC_LIBS'] += " -lsuperlu_dist"
            self.install_chk_files.append(os.path.join(self.config_dict['PETSC_LIB'], 'libsuperlu_dist'+libsuffix))
        if self.with_mumps:
            self.config_dict['PETSC_LIBS'] += " -ldmumps -lmumps_common -lpord -lscalapack"
            self.install_chk_files.append(os.path.join(self.config_dict['PETSC_LIB'], 'libdmumps'+libsuffix))
        self.config_dict['PETSC_LIBS'] += " -lparmetis -lmetis"
        # Installation check files
        self.install_chk_files = [os.path.join(self.config_dict['PETSC_LIB'], 'libpetsc'+libsuffix)]
        #
        ver_string = self.version.split('.')
        ver_major = ver_string[0]
        ver_minor = ver_string[1]
        # self.config_dict['COMP_DEFS'].append('-DHAVE_PETSC -DPETSC_VERSION_MAJOR={0} -DPETSC_VERSION_MINOR={1}'.format(ver_major, ver_minor))
        return self.config_dict

    def setup_build(self):
        if ver_gt(self.config_dict.get('CMAKE_VERSION','0.0'),"3.99"):
            error_exit('CMAKE >= 4.0 not presently supported with PETSc', ('Update or retry with "--build_cmake=1" to build a compatible version',))
        #
        def_lines = []
        options = [
            '--download-metis',
            '--download-parmetis',
            '--with-x=no',
            '--with-ssl=0',
            '--with-cmake-exec={CMAKE}',
            '--with-cuda=0'
        ]
        if self.mpi_f08:
            options += ['--with-mpi-ftn-module=mpi_f08']
        if self.shared_libs:
            options += ['--with-shared-libraries=1']
        else:
            options += ['--with-shared-libraries=0']
        if self.with_openmp:
            options += ['--with-openmp']
            if ver_gt(self.version,"3.22"):
                options += ['--with-openmp-kernels']
            else:
                print('Warning: OpenMP kernels requires PETSc 3.23+, OpenMP will only be used in third party libraries')
        need_cxx = False
        if self.with_superlu:
            # # Fix SDK issue on MacOS "Catalina" (10.15)
            # if (self.config_dict['OS_TYPE'] == 'Darwin') and (not ver_lt(self.config_dict['OS_VER'], '10.15')):
            #     result, _ = run_command("{0} -print-sysroot".format(self.config_dict['CC']))
            #     def_lines.append('export SDKROOT={0}'.format(result.strip()))
            options += ['--download-superlu']
        if self.with_superlu_dist:
            options += ['--download-superlu_dist']
            need_cxx = True
        if self.with_umfpack:
            options += ['--download-suitesparse']
        if self.with_mumps:
            options += ['--download-mumps', '--download-scalapack', '--download-blacs']
            if config_dict['CC_VENDOR'] == 'llvm':
                # ScaLAPACK detection of Fortran name mangling fails with LLVM Flang (STOP message is captured)
                print('  Warning: Setting ScaLAPACK Fortran name mangling to "Add_" for LLVM, as automatic detection fails with LLVM Flang')
                options += ['--download-scalapack-cmake-arguments="-DCDEFS=Add_"']
        #
        if 'MKL_ROOT' in self.config_dict:
            options += ['--with-blas-lapack-dir={MKL_ROOT}']
        else:
            options += ['--with-blas-lib={BLAS_LIB_PATH}', '--with-lapack-lib={LAPACK_LIB_PATH}']
        #
        if 'MPI_CC' in self.config_dict:
            options += ['--CC={MPI_CC}', '--FC={MPI_FC}']
        else:
            options += ['--with-mpi-dir={MPI_ROOT}']
        if config_dict['CC_VENDOR'] == 'gnu' and int(config_dict['CC_VERSION'].split(".")[0]) > 9:
            options.append('--FFLAGS="-fallow-argument-mismatch -ffree-line-length-none"')
        if self.debug:
            options += ['--with-debugging=yes']
        else:
            options += ['--with-debugging=no']
            if config_dict['CC_VENDOR'] == 'gnu':
                # GCC 15+ defaults to C23, which breaks K&R-style declarations in some PETSc dependencies (eg. SuperLU-DIST)
                if int(config_dict['CC_VERSION'].split(".")[0]) >= 15:
                    options += ['--COPTFLAGS="-O2 -std=gnu17"', '--FOPTFLAGS=-O2']
                else:
                    options += ['--COPTFLAGS=-O2', '--FOPTFLAGS=-O2']
            elif config_dict['CC_VENDOR'] == 'intel':
                options += ['--COPTFLAGS=""', '--FOPTFLAGS=""']
        if need_cxx:
            if 'MPI_CXX' not in self.config_dict:
                error_exit('PETSc build as configured requires an MPI C++ compiler')
            options += ['--with-cxx={MPI_CXX}']
            if config_dict['CC_VENDOR'] == 'gnu':
                options += ['--CXXOPTFLAGS=-O2']
            elif config_dict['CC_VENDOR'] == 'intel':
                options += ['--CXXOPTFLAGS=""']
        else:
            options += ['--with-cxx=0']
        build_lines = def_lines + [
            "./configure --prefix={PETSC_ROOT} " + " ".join(options),
            "make MAKE_NP={MAKE_THREADS} all",
            "make install"
        ]
        run_command("make distclean", timeout=30)
        self.setup_build_script(build_lines, self.config_dict)


# Start of main script
parser = argparse.ArgumentParser()
parser.description = "Third-party library build script for the Open FUSION Toolkit"
parser.add_argument("--download_only", action="store_true", default=False, help="Only download packages")
parser.add_argument("--setup_only", action="store_true", default=False, help="Download and setup build, but do not actually build")
parser.add_argument("--keep_build_dirs", action="store_true", default=False, help="Keep build directories after successful build (default: False)")
parser.add_argument("--nthread", "--nthreads", default=1, type=int, help="Number of threads to use for make (default=1)")
parser.add_argument("--ld_flags", default=None, type=str, help="Linker flags")
parser.add_argument("--macos_sdk_path", default=None, type=str, help="Path to macOS SDK to use for building")
parser.add_argument("--macos_deployment_target", default=None, type=str, help="macOS deployment target version, required for python package builds (e.g. 10.15)")
parser.add_argument("--cross_compile_arch", default=None, type=str, help="Architecture type for cross-compilation")
parser.add_argument("--no_dl_progress", action="store_false", default=True, help="Do not report progress during file download")
#
group = parser.add_argument_group("CMAKE", "CMAKE configure options for the Open FUSION Toolkit")
group.add_argument("--build_cmake", default=0, type=int, choices=(0,1), help="Build CMAKE instead of using system version? (default: 0)")
group.add_argument("--oft_build_debug", default=0, type=int, choices=(0,1), help="Build debug version of OFT? (default: 0)")
group.add_argument("--oft_build_python", default=1, type=int, choices=(0,1), help="Build OFT Python libraries? (default: 1)")
group.add_argument("--oft_use_openmp", default=1, type=int, choices=(0,1), help="Build OFT with OpenMP support? (default: 1)")
group.add_argument("--oft_use_lto", default=1, type=int, choices=(0,1), help="Build OFT with Link-Time Optimization? (default: 1)")
group.add_argument("--oft_build_tests", default=0, type=int, choices=(0,1), help="Build OFT tests? (default: 0)")
group.add_argument("--oft_py_kernel", default="python3", type=str, help="Name of Jupyter kernel for testing Python examples (default: python3)")
group.add_argument("--oft_build_examples", default=0, type=int, choices=(0,1), help="Build OFT examples? (default: 0)")
group.add_argument("--oft_build_docs", default=0, type=int, choices=(0,1), help="Build OFT documentation (requires doxygen)? (default: 0)")
group.add_argument("--oft_package", action="store_true", default=False, help="Perform a packaging build of OFT?")
group.add_argument("--oft_package_python", default=1, type=int, choices=(0,1), help="Setup for build of PYPI wheels when packaging?")
group.add_argument("--oft_package_release", action="store_true", default=False, help="Perform a release package of OFT?")
group.add_argument("--oft_build_coverage", action="store_true", default=False, help="Build OFT with code coverage flags?")
group.add_argument("--oft_debug_checks", default=1, type=int, choices=(0,1), help="Build OFT with compiler runtime checks (requires Debug build)? (default: 1)")
group.add_argument("--oft_debug_asanitizer", default=0, type=int, choices=(0,1), help="Build OFT with address sanitizer checks (requires Debug build)? (default: 0)")
group.add_argument("--oft_debug_stack", action="store_true", default=False, help="Enable internal debug stack?")
group.add_argument("--oft_profiling", action="store_true", default=False, help="Enable internal profiling?")
#
group = parser.add_argument_group("MPI", "MPI package options")
group.add_argument("--build_mpich", "--build_mpi", default=0, type=int, choices=(0,1), help="Build MPICH libraries?")
group.add_argument("--mpich_version", default=4, type=int, choices=(3,4), help="MPICH major version (default: 4)")
group.add_argument("--build_openmpi", default=0, type=int, choices=(0,1), help="Build OpenMPI libraries?")
group.add_argument("--mpi_cc", default=None, type=str, help="MPI C compiler wrapper")
group.add_argument("--mpi_cxx", default=None, type=str, help="MPI C++ compiler wrapper")
group.add_argument("--mpi_fc", default=None, type=str, help="MPI FORTRAN compiler wrapper")
group.add_argument("--mpi_lib_dir", default=None, type=str, help="MPI library directory")
group.add_argument("--mpi_libs", default=None, type=str, help="MPI libraries")
group.add_argument("--mpi_include_dir", default=None, type=str, help="MPI include directory (folder containing \"mpi.h\", default: from MPI C++ compiler wrapper if needed)")
group.add_argument("--mpi_use_headers", action="store_true", default=False, help="Use header-based MPI interface instead of Fortran 2008 module")
#
group = parser.add_argument_group("HDF5", "HDF5 package options")
group.add_argument("--hdf5_cc", default=None, type=str, help="HDF5 C compiler wrapper")
group.add_argument("--hdf5_fc", default=None, type=str, help="HDF5 FORTRAN compiler wrapper")
group.add_argument("--hdf5_parallel", action="store_true", default=False, help="Use parallel HDF5 interface?")
group.add_argument("--hdf5_cmake_build", action="store_true", default=False, help="Use CMake build instead of legacy?")
group.add_argument("--hdf5_static", action="store_true", default=False, help="Build and link HDF5 statically?")
#
group = parser.add_argument_group("BLAS/LAPACK", "BLAS/LAPACK package options")
group.add_argument("--oblas_threads", action="store_true", default=False, help="Build OpenBLAS with thread support (OpenMP)")
group.add_argument("--oblas_dynamic_arch", action="store_true", default=False, help="Build OpenBLAS with multiple architecure support")
group.add_argument("--oblas_no_avx", action="store_true", default=False, help="Build OpenBLAS without AVX support (for Rosetta)")
group.add_argument("--ref_blas", action="store_true", default=False, help="Use reference BLAS/LAPACK instead of OpenBLAS")
group.add_argument("--blas_lapack_wrapper", action="store_true", default=False, help="BLAS/LAPACK included in compilers")
group.add_argument("--use_mkl", action="store_true", default=False, help="Use MKL BLAS/LAPACK instead of OpenBLAS")
group.add_argument("--mkl_root", default=None, type=str, help="MKL root directory path (required for MKL)")
group.add_argument("--use_accelerate", action="store_true", default=False, help="Use macOS Accelerate BLAS/LAPACK instead of OpenBLAS (macOS >= 14.0)")
group.add_argument("--blas_lib_path", default=None, type=str, help="Path to pre-built BLAS library")
group.add_argument("--lapack_lib_path", default=None, type=str, help="Path to pre-built LAPACK library")
#
group = parser.add_argument_group("METIS", "METIS package options")
group.add_argument("--metis_wrapper", action="store_true", default=False, help="METIS included in compilers")
#
group = parser.add_argument_group("XML", "XML package options")
group.add_argument("--libxml2_shared", action="store_true", default=False, help="Build and link Libxml2 as a shared library?")
#
group = parser.add_argument_group("ARPACK", "ARPACK package options")
group.add_argument("--build_arpack", default=0, type=int, choices=(0,1), help="Build ARPACK library? (default: 0)")
#
group = parser.add_argument_group("SuperLU", "SuperLU package options")
group.add_argument("--build_superlu", default=0, type=int, choices=(0,1), help="Build SuperLU library? (default: 0)")
# Disabled: no install root is passed to CMake, so the library is never enabled
# group.add_argument("--superlu_wrapper", action="store_true", default=False, help="SuperLU included in compilers")
#
group = parser.add_argument_group("SuperLU-DIST", "SuperLU-DIST package options")
group.add_argument("--build_superlu_dist", default=0, type=int, choices=(0,1), help="Build SuperLU-DIST library? (default: 0)")
group.add_argument("--superlu_dist_threads", action="store_true", default=False, help="Build SuperLU-DIST with thread support (OpenMP)")
# Disabled: no install root is passed to CMake, so the library is never enabled
# group.add_argument("--superlu_dist_wrapper", action="store_true", default=False, help="SuperLU-DIST included in compilers")
#
group = parser.add_argument_group("UMFPACK", "UMFPACK package options")
group.add_argument("--build_umfpack", default=0, type=int, choices=(0,1), help="Build UMFPACK library? (default: 0)")
group.add_argument("--umfpack_long", action="store_true", default=False, help="Use 64-bit integer UMFPACK interface (umfpack_dl), needed for factors larger than ~16 GB")
# Disabled: no install root is passed to CMake, so the library is never enabled
# group.add_argument("--umfpack_wrapper", action="store_true", default=False, help="UMFPACK included in compilers")
#
group = parser.add_argument_group("STRUMPACK", "STRUMPACK package options")
group.add_argument("--build_strumpack", default=0, type=int, choices=(0,1), help="Build STRUMPACK library? (default: 0)")
group.add_argument("--strumpack_mpi", default=0, type=int, choices=(0,1), help="Build STRUMPACK with MPI support (and ScaLAPACK) for distributed factorization? (default: 0)")
group.add_argument("--strumpack_hip", default=None, type=str, help="Build STRUMPACK with HIP for these types of AMD GPUs, separated by commas (eg. gfx90a,gfx942). Requires ROCm (default: no GPU support)")
group.add_argument("--strumpack_magma", default=0, type=int, choices=(0,1), help="Build MAGMA for STRUMPACK with HIP, required for solves on the GPU? (default: 0)")
# Disabled: no install root is passed to CMake, so the library is never enabled
# group.add_argument("--strumpack_wrapper", action="store_true", default=False, help="STRUMPACK included in compilers")
#
group = parser.add_argument_group("PETSc", "PETSc package options")
group.add_argument("--build_petsc", default=0, type=int, choices=(0,1), help="Build PETSc library? (default: 0)")
group.add_argument("--petsc_debug", default=0, type=int, choices=(0,1), help="Build PETSc with debugging information (default: 0)")
group.add_argument("--petsc_openmp", default=0, type=int, choices=(0,1), help="Build PETSc with OpenMP support (default: 0)")
group.add_argument("--petsc_superlu", default=0, type=int, choices=(0,1), help="Build PETSc with SuperLU (default: 0)")
group.add_argument("--petsc_superlu_dist", default=1, type=int, choices=(0,1), help="Build PETSc with SuperLU-DIST (default: 1)")
group.add_argument("--petsc_mumps", default=0, type=int, choices=(0,1), help="Build PETSc with MUMPS (default: 0)")
group.add_argument("--petsc_umfpack", default=1, type=int, choices=(0,1), help="Build PETSc with UMFPACK (default: 1)")
group.add_argument("--petsc_version", default="3.23", type=str,
    help="Use different version of PETSc [3.20,3.21,3.22,3.23,3.24,3.25] (default: 3.23)")
# Disabled: no install root is passed to CMake, so the library is never enabled
# group.add_argument("--petsc_wrapper", action="store_true", default=False, help="PETSc included in compilers")
#
options = parser.parse_args()
fetch_progress = options.no_dl_progress
build_cmake_ver = None
if options.build_cmake == 1:
    build_cmake_ver = CMAKE().version
config_dict = setup_build_env(build_cmake_ver=build_cmake_ver,cross_compile_target=options.cross_compile_arch)
config_dict['DOWN_ONLY'] = options.download_only
config_dict['SETUP_ONLY'] = options.setup_only
if options.nthread > 1:
    config_dict['MAKE_THREADS'] = options.nthread
if options.ld_flags is not None:
    config_dict['LD_FLAGS'] = options.ld_flags
if config_dict['OS_TYPE'] == 'Darwin':
    if options.macos_sdk_path is not None:
        if not os.path.isdir(options.macos_sdk_path):
            parser.exit(-1, 'Specified "--macos_sdk_path={0}" directory does not exist\n'.format(options.macos_sdk_path))
        config_dict['MACOS_SDK_PATH'] = options.macos_sdk_path
    if options.oft_package and (options.macos_deployment_target is not None):
        config_dict['MACOSX_DEPLOYMENT_TARGET'] = options.macos_deployment_target
    if options.oft_package and ('MACOSX_DEPLOYMENT_TARGET' not in config_dict):
        macos_deployment_target = os.environ.get('MACOSX_DEPLOYMENT_TARGET',None)
        if macos_deployment_target is not None:
            config_dict['MACOSX_DEPLOYMENT_TARGET'] = macos_deployment_target
        else:
            if options.oft_package_python == 1:
                parser.exit(-1, '"--macos_deployment_target" is required for Python package builds on macOS\n')
            else:
                print('Warning: "--macos_deployment_target" is recommended for package builds on macOS')
# Building with MPI?
use_mpi = False
if (options.mpi_cc is not None) and (options.mpi_fc is not None):
    config_dict['MPI_CC'] = resolve_abspath(options.mpi_cc)
    config_dict['MPI_FC'] = resolve_abspath(options.mpi_fc)
    if options.mpi_cxx is not None:
        config_dict['MPI_CXX'] = resolve_abspath(options.mpi_cxx)
    if options.mpi_include_dir is not None:
        config_dict['MPI_INCLUDE'] = options.mpi_include_dir
    use_mpi = True
else:
    if options.mpi_lib_dir is not None:
        use_mpi = True
        config_dict['MPI_LIB'] = options.mpi_lib_dir
        if options.mpi_libs is not None:
            config_dict['MPI_LIBS'] = options.mpi_libs
        else:
            parser.exit(-1, '"MPI_LIBS" required when "MPI_LIB" is specified\n')
        if options.mpi_include_dir is not None:
            config_dict['MPI_INCLUDE'] = options.mpi_include_dir
        else:
            parser.exit(-1, '"MPI_INCLUDE" required when "MPI_LIB" is specified\n')
    elif options.build_mpich or options.build_openmpi:
        if options.build_mpich and options.build_openmpi:
            parser.exit(-1, '"--build_mpich" and "--build_openmpi" cannot be specified together')
        use_mpi = True
# Setup library builds (in order of dependency)
packages = []
# CMAKE
if options.build_cmake == 1:
    packages.append(CMAKE())
# BLAS/LAPACK
if options.use_accelerate:
    if options.use_mkl or options.ref_blas or options.blas_lapack_wrapper:
        parser.exit(-1, '"--use_accelerate" cannot be combined with "--use_mkl", "--ref_blas", or "--blas_lapack_wrapper"\n')
    if (options.blas_lib_path is not None) or (options.lapack_lib_path is not None):
        parser.exit(-1, '"--use_accelerate" cannot be combined with "--blas_lib_path" or "--lapack_lib_path"\n')
if options.use_mkl:
    packages.append(MKL(options.mkl_root))
elif options.use_accelerate:
    packages.append(ACCELERATE())
else:
    if (options.blas_lib_path is not None) or (options.lapack_lib_path is not None):
        if (options.blas_lib_path is None) or (options.lapack_lib_path is None):
            parser.exit(-1, 'Both "blas_lib_path" and "lapack_lib_path" must be specified to use pre-built BLAS/LAPACK\n')
        packages.append(BLAS_LAPACK(blas_lib_path=options.blas_lib_path, lapack_lib_path=options.lapack_lib_path))
    else:
        if options.ref_blas or options.blas_lapack_wrapper:
            packages.append(BLAS_LAPACK(options.blas_lapack_wrapper))
        else:
            packages.append(OpenBLAS(options.oblas_threads,options.oblas_dynamic_arch,options.oblas_no_avx))
# MPI
if use_mpi:
    if options.build_openmpi:
        packages.append(OpenMPI(options.mpi_use_headers))
    elif options.build_mpich:
        packages.append(MPICH(options.mpi_use_headers,options.mpich_version))
    elif (options.mpi_cc is not None) and (options.mpi_fc is not None):
        pass
    else:
        parser.exit(-1, 'Invalid MPI package')
else:
    if options.hdf5_parallel:
        print('Warning: Reverting to serial HDF5 library without MPI')
    if options.build_petsc == 1:
        parser.exit(-1, 'PETSc requires MPI\n')
# HDF5
HDF5_HL_required = False
if (options.hdf5_cc is not None) and (options.hdf5_fc is not None):
    config_dict['HDF5_CC'] = options.hdf5_cc
    config_dict['HDF5_FC'] = options.hdf5_fc
    packages.append(HDF5(parallel=(options.hdf5_parallel and use_mpi),cmake_build=options.hdf5_cmake_build,build_hl=HDF5_HL_required))
else:
    packages.append(HDF5(parallel=(options.hdf5_parallel and use_mpi),cmake_build=options.hdf5_cmake_build,build_hl=HDF5_HL_required,shared_libs=(not options.hdf5_static)))
# Always build Libxml2
packages.append(LIBXML2(not options.libxml2_shared))
# Are we building ARPACK?
if options.build_arpack == 1:
    packages.append(ARPACK(parallel=use_mpi, link_omp=options.oblas_threads))
# The 64-bit UMFPACK interface needs UMFPACK built here (not through PETSc)
if options.umfpack_long:
    if options.build_petsc == 1:
        parser.exit(-1, '--umfpack_long is not supported with PETSc\n')
    if options.build_umfpack != 1:
        parser.exit(-1, '--umfpack_long requires --build_umfpack=1\n')
# Are we building PETSc?
if options.build_petsc == 1:
    if options.build_strumpack == 1:
        parser.exit(-1, 'STRUMPACK is not currently supported with PETSc\n')
    packages.append(PETSC(debug=options.petsc_debug, with_openmp=options.petsc_openmp, with_superlu=options.petsc_superlu,
                          with_superlu_dist=options.petsc_superlu_dist, with_umfpack=options.petsc_umfpack,
                          with_mumps=options.petsc_mumps, version=options.petsc_version,
                          mpi_f08=(not options.mpi_use_headers)))
else:
    packages.append(METIS(options.metis_wrapper))
    if options.build_superlu == 1:
        packages.append(SUPERLU())
    if options.build_superlu_dist == 1:
        if not use_mpi:
            parser.exit(-1, 'SuperLU-DIST requires MPI\n')
        packages.append(SUPERLU_DIST(options.superlu_dist_threads))
    if options.build_umfpack == 1:
        packages.append(UMFPACK(options.umfpack_long))
    if options.build_strumpack == 1:
        if options.strumpack_mpi == 1:
            if not use_mpi:
                parser.exit(-1, 'STRUMPACK with MPI requires MPI\n')
            packages.append(SCALAPACK())
        if options.strumpack_hip and not re.fullmatch(r'gfx[0-9a-f]+(:[a-z]+[+-])*(,gfx[0-9a-f]+(:[a-z]+[+-])*)*', options.strumpack_hip):
            parser.exit(-1, 'Invalid value for "--strumpack_hip", use types of AMD GPUs (eg. gfx90a,gfx942)\n')
        if options.strumpack_magma == 1:
            if not options.strumpack_hip:
                parser.exit(-1, '"--strumpack_magma=1" requires "--strumpack_hip"\n')
            packages.append(MAGMA(options.oft_use_openmp == 1, options.strumpack_hip))
        packages.append(STRUMPACK(options.oft_use_openmp == 1, with_mpi=(options.strumpack_mpi == 1), hip_arch=options.strumpack_hip,
                                  with_magma=(options.strumpack_magma == 1)))
#
for package in packages:
    config_dict = package.install(config_dict, keep_build_dirs=options.keep_build_dirs)
#
if not (config_dict['DOWN_ONLY'] or config_dict['SETUP_ONLY']):
    config_dict['OFT_PY_KERNEL'] = options.oft_py_kernel
    build_cmake_script(config_dict,
        build_debug=(options.oft_build_debug == 1),
        use_openmp=(options.oft_use_openmp == 1),
        build_python=(options.oft_build_python == 1),
        build_tests=(options.oft_build_tests == 1),
        build_examples=(options.oft_build_examples == 1),
        build_docs=(options.oft_build_docs == 1),
        build_coverage=options.oft_build_coverage,
        package_build=options.oft_package,
        package_python=(options.oft_package_python == 1),
        package_release=options.oft_package_release,
        enable_debug_stack=options.oft_debug_stack,
        enable_profiling=options.oft_profiling,
        use_lto=(options.oft_use_lto==1),
        debug_check_flags=(options.oft_debug_checks==1),
        debug_asanitizer=(options.oft_debug_asanitizer==1)
    )
