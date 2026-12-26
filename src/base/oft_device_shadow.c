/*-----------------------------------------------------------------------------
* Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
*
* SPDX-License-Identifier: LGPL-3.0-only
*------------------------------------------------------------------------------
* Shadow GPU backend: device memory is a second host allocation, so transfers can be
* debugged without a GPU. Copies that are out of date are filled with bytes 0xFF, which
* are NaN as real or complex values and -1 as integers.
*----------------------------------------------------------------------------*/
#include <stdlib.h>
#include <string.h>
#include "oft_device_bridge.h"

void *oft_dev_alloc_c(const void *host, size_t nbytes)
{
  void *dev = malloc(nbytes);
  (void)host;
  if (dev) memset(dev, 0xFF, nbytes);
  return dev;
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

void oft_dev_poison_c(void *data, size_t nbytes, int on_device)
{
  (void)on_device;
  memset(data, 0xFF, nbytes);
}
