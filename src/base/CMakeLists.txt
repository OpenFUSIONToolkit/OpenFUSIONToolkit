set( BASE_OBJS
  oft_local_c.c
  oft_xml_c.c
  oft_sort_c.cxx
  spline.f
  oft_local.F90
  oft_base.F90
  oft_device.F90
  oft_sort.F90
  oft_io.F90
  oft_scatter.F90
  oft_stitching.F90
  oft_xml.F90
)

# GPU backend (device memory interface)
if( OFT_GPU_BACKEND STREQUAL "shadow" )
  list( APPEND BASE_OBJS oft_device_shadow.c )
endif()

add_library( oftbase
  ${BASE_OBJS}
)
