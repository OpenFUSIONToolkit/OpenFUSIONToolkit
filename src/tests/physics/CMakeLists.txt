if( OFT_BUILD_TESTS )

  # Tests for each physics tool
  add_subdirectory( TokaMaker )
  add_subdirectory( ThinCurr )
  add_subdirectory( Marklin )
  add_subdirectory( MUG )

  # Axisymmetric Green's function tests (shared by TokaMaker and ThinCurr)
  oft_add_test( test_axi_green.F90 )
  configure_file( test_axi_green.py ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )

  # Field line tracing tests (shared tracing module)
  oft_add_test( test_tracing.F90 )
  configure_file( test_tracing.py ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )

  # TokaMaker tests
  configure_file( test_TokaMaker.py ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
  configure_file( ITER_geom.json ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
  configure_file( ITER_test.eqdsk ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
  configure_file( ITER_test.ifile ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
  configure_file( LTX_geom.json ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
  configure_file( D3Dlike_Hmode_test.peqdsk ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
  configure_file( eqdsk_gfile_expected.json ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
  configure_file( eqdsk_gfile_tol.json ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
  configure_file( eqdsk_pfile_expected.json ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
  configure_file( isoflux_xpts_expected.json ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
  configure_file( test_sol.py ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
  configure_file( ${CMAKE_SOURCE_DIR}/examples/TokaMaker/DIIID/DIIID_mesh.h5 ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
  configure_file( ${CMAKE_SOURCE_DIR}/examples/TokaMaker/DIIID/g192185.02440 ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )

  # Combined tests
  configure_file( test_python_comb.py ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
  configure_file( Marklin/cyl_Marklin.h5 ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
  configure_file( ThinCurr/tw_test-plate.h5 ${CMAKE_CURRENT_BINARY_DIR} COPYONLY )
endif()
