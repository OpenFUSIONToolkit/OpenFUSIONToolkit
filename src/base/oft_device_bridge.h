/*-----------------------------------------------------------------------------
* Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
*
* SPDX-License-Identifier: LGPL-3.0-only
*------------------------------------------------------------------------------
* Device memory interface for GPU backends that do not use OpenMP offload (selected by
* OFT_GPU_BACKEND), currently only `shadow`. Backends that use OpenMP offload
* manage memory with directives in oft_device.F90 instead. Only called from that file.
*
* All functions wait for completion before returning.
*----------------------------------------------------------------------------*/
#if !defined(OFT_DEVICE_BRIDGE_H)
#define OFT_DEVICE_BRIDGE_H
#include <stddef.h>

/* Allocate `nbytes` (> 0) of device memory as the device copy of `host`. Contents are
*  undefined. Returns NULL on failure */
void *oft_dev_alloc_c(const void *host, size_t nbytes);

/* Undo `oft_dev_alloc_c` */
void oft_dev_free_c(const void *host, void *dev);

/* Copy from host to device, returns 0 on success */
int oft_dev_upload_c(void *dev, const void *host, size_t nbytes);

/* Copy from device to host, returns 0 on success */
int oft_dev_download_c(void *host, const void *dev, size_t nbytes);

#endif
