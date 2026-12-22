!---------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------
#if (PETSC_VERSION_MAJOR==3 && PETSC_VERSION_MINOR<23)
#include "petsc/finclude/petscmat.h"
#include "petsc/finclude/petscksp.h"
#include "petsc/finclude/petscpc.h"
#undef Vec
#undef Mat
#undef IS
#undef KSP
#undef DM
#endif
