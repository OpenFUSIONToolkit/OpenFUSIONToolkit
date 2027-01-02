Regression Tests     {#doc_tests}
================

[TOC]

The Open FUSION Toolkit includes a set of regression tests which are used to monitor the main API automatically. These
tests are located in the `src/tests` folder, in sub-folders matching the source layout (`base`, `grid`, `lin_alg`,
`fem`, and `physics`), where each `test_*.py` file drives the corresponding `test_*.F90` programs and/or Python
interfaces. Tests are run automatically on GitHub Actions for each pull request and each time the `main` branch is
updated, and ensure that certain basic cases produce the expected results.

\section doc_tests_run Running Tests

The tests are setup to be run as a batch using the Python testing framework
[pytest](https://docs.pytest.org/en/latest/). Tests must be run from the build directory (not the source tree),
as the compiled test programs are located there. To build the tests OFT must be configured with
`-DOFT_BUILD_TESTS=ON` (`--oft_build_tests=1` when using `build_libs.py`). With pytest installed, the standard
set of tests can then be run from the build directory with the following command.

\verbatim
~$ make test
\endverbatim

This runs `pytest -m "not slow" base grid lin_alg fem physics` in the `tests` folder of the build directory.
The marker filter `"not slow"` skips time consuming tests, such as those for time-dependent MHD modules. To run all
tests, including those marked as slow, use `make test_full` instead.

Individual test files or tests can be run using the `run_test.sh` script in the `tests` folder of the build
directory, which sets up the required environment and passes all arguments to pytest. For example:

\verbatim
~$ cd tests
~$ ./run_test.sh physics/TokaMaker/test_TokaMaker_ITER.py -k "test_ITER_eq"
\endverbatim

The following pytest markers are available to select subsets of tests:
 - `slow`: Tests that are too slow for routine CI testing
 - `coverage`: Tests used for code coverage analysis
 - `mpi`: Parallel tests that require MPI
 - `linear`: Linear MHD tests
 - `gpu`: Tests that require a build with GPU offload (`OFT_GPU_BACKEND`, eg. `shadow` to run them without a GPU, `nvidia` or `amd`). Add `OFT_GPU_FILL_STALE` to find missing transfers on a GPU, and set `OMP_TARGET_OFFLOAD=MANDATORY` so that kernels cannot run on the CPU instead

\note The number of OpenMP threads used by each test should be set using the `OMP_NUM_THREADS` environment
variable (eg. `export OMP_NUM_THREADS=2`).

\section doc_tests_write Writing Tests

New tests should be added to the sub-folder of `src/tests` corresponding to the location of the code being tested,
following the pattern of the existing tests in that folder. New files must also be added to the `CMakeLists.txt`
file in the same folder, using `oft_add_test()` for Fortran test programs (`test_*.F90`) and `configure_file()` to copy
Python test drivers (`test_*.py`) and any required input files into the build directory.
