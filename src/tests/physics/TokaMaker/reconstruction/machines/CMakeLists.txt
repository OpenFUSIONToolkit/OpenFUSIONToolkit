# TokaMaker reconstruction tests: machine modules
configure_file( conftest.py ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
configure_file( d3d_testing.py ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
configure_file( test_TokaMaker_machines_d3d.py ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
configure_file( test_TokaMaker_machines_d3d_fit.py ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
configure_file( test_TokaMaker_machines_d3d_kinetic.py ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
configure_file( test_TokaMaker_machines_d3d_kinetic_fit.py ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
configure_file( test_TokaMaker_machines_d3d_kinetic_series.py ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
configure_file( test_TokaMaker_machines_d3d_readers.py ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
configure_file( test_TokaMaker_machines_d3d_shot_file.py ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
configure_file( test_TokaMaker_machines_d3d_example_notebook.py ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
# The DIII-D kinetic slice-fit example notebook, read (never executed) by the test above
configure_file( ${CMAKE_SOURCE_DIR}/examples/TokaMaker/DIIID/DIIID_kinetic_slice_fit_ex.ipynb ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
