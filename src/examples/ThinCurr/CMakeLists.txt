install(DIRECTORY plate DESTINATION examples/ThinCurr COMPONENT examples)
install(DIRECTORY cyl DESTINATION examples/ThinCurr COMPONENT examples)
install(DIRECTORY torus DESTINATION examples/ThinCurr COMPONENT examples)
install(DIRECTORY ports DESTINATION examples/ThinCurr COMPONENT examples)
install(DIRECTORY REGCOIL DESTINATION examples/ThinCurr COMPONENT examples)
install(DIRECTORY xml DESTINATION examples/ThinCurr COMPONENT examples)
install(DIRECTORY junctions DESTINATION examples/ThinCurr COMPONENT examples)
install(DIRECTORY filament_reconstruct DESTINATION examples/ThinCurr COMPONENT examples)

if( OFT_BUILD_TESTS )
  file(COPY plate DESTINATION ${CMAKE_CURRENT_BINARY_DIR})
  file(COPY cyl DESTINATION ${CMAKE_CURRENT_BINARY_DIR})
  file(COPY torus DESTINATION ${CMAKE_CURRENT_BINARY_DIR})
  file(COPY ports DESTINATION ${CMAKE_CURRENT_BINARY_DIR})  # one_filament_ex reads ../ports/thincurr_ex-ports.h5
#   file(COPY REGCOIL DESTINATION ${CMAKE_CURRENT_BINARY_DIR})
  file(COPY xml DESTINATION ${CMAKE_CURRENT_BINARY_DIR})
  file(COPY junctions DESTINATION ${CMAKE_CURRENT_BINARY_DIR})
  file(COPY filament_reconstruct DESTINATION ${CMAKE_CURRENT_BINARY_DIR})
  # Create test driver
  configure_file( ${CMAKE_CURRENT_SOURCE_DIR}/test_examples.sh.in ${CMAKE_CURRENT_BINARY_DIR}/test_examples.sh @ONLY )
  file(
    CHMOD ${CMAKE_CURRENT_BINARY_DIR}/test_examples.sh
    PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE GROUP_READ WORLD_READ
  )
endif()
