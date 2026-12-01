# TokaMaker reconstruction tests, one subdirectory per topic. The tests import the helpers of the parent directory
# (tokamaker_testing) through conftest.py; cases run by tokamaker_testing.mp_run run in the parent directory, which
# holds the shared data files.
configure_file( conftest.py ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
add_subdirectory( constraints )
add_subdirectory( bootstrap )
add_subdirectory( kinetic )
add_subdirectory( sources )
add_subdirectory( machines )
