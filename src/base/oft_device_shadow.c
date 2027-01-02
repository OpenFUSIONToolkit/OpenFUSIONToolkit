/*-----------------------------------------------------------------------------
* Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
*
* SPDX-License-Identifier: LGPL-3.0-only
*------------------------------------------------------------------------------
* Shadow GPU backend: device memory is a second host allocation, so transfers can be
* debugged without a GPU. Copies that are out of date are filled in oft_device.F90.
*----------------------------------------------------------------------------*/
#include <stdlib.h>
#include <string.h>
#include "oft_device_bridge.h"

void *oft_dev_alloc_c(const void *host, size_t nbytes)
{
  (void)host;
  return malloc(nbytes);
}

void oft_dev_free_c(const void *host, void *dev)
{
  (void)host;
  free(dev);
}

int oft_dev_upload_c(void *dev, const void *host, size_t nbytes)
{
  memcpy(dev, host, nbytes);
  return 0;
}

int oft_dev_download_c(void *host, const void *dev, size_t nbytes)
{
  memcpy(host, dev, nbytes);
  return 0;
}
