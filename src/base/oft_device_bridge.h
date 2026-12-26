/*-----------------------------------------------------------------------------
* Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
*
* SPDX-License-Identifier: LGPL-3.0-only
*------------------------------------------------------------------------------
* Device memory interface that each GPU backend implements (one source file per
* backend, selected by OFT_GPU_BACKEND). Only called from oft_device.F90.
*
* All functions wait for completion before returning.
*----------------------------------------------------------------------------*/
#if !defined(OFT_DEVICE_BRIDGE_H)
#define OFT_DEVICE_BRIDGE_H
#include <stddef.h>

/* Allocate `nbytes` (> 0) of device memory as the device copy of `host`. Backends that use
*  OpenMP offload also associate the two, so that `map` clauses on the host array find it.
*  Contents are undefined. Returns NULL on failure */
void *oft_dev_alloc_c(const void *host, size_t nbytes);

/* Undo `oft_dev_alloc_c` */
void oft_dev_free_c(const void *host, void *dev);

/* Copy from host to device, returns 0 on success */
int oft_dev_upload_c(void *dev, const void *host, size_t nbytes);

/* Copy from device to host, returns 0 on success */
int oft_dev_download_c(void *host, const void *dev, size_t nbytes);

/* Mark a host (on_device=0) or device (on_device=1) copy as out of date. Debugging backends
*  overwrite it so that later use is noticed, others do nothing */
void oft_dev_poison_c(void *data, size_t nbytes, int on_device);

#endif
