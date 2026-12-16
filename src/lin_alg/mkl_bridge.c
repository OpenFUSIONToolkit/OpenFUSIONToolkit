/*-----------------------------------------------------------------------------
* Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
*
* SPDX-License-Identifier: LGPL-3.0-only
*------------------------------------------------------------------------------
* MKL LU/iLU solver interface for the Open FUSION Toolkit
*----------------------------------------------------------------------------*/
#ifdef HAVE_MKL
#include <stdlib.h>
#include "mkl_spblas.h"
#include "mkl_rci.h"

#include <string.h>

/* Error codes returned in `info` by oft_mkl_ilu_c (besides the negative error
   codes of dcsrilu0, -101 to -106) */
#define OFT_MKL_ILU_NO_FACTORS -1  /* Solve without factors */
#define OFT_MKL_ILU_SIZE -2        /* Solve with a different size than factored */
#define OFT_MKL_ILU_BAD_IOPT -3    /* Unknown operation */
#define OFT_MKL_ILU_SPARSE 1000    /* Sparse BLAS error: OFT_MKL_ILU_SPARSE + sparse_status_t */

typedef struct {
	int n;                 /* Number of rows of the factored matrix */
	int nnz;               /* Number of non-zeros of the factored matrix */
	double *ilu_vals;      /* Factor values [nnz] */
	int *rowptr;           /* Private copy of the row pointer (1-based) [n+1] */
	int *colind;           /* Private copy of the column indices (1-based) [nnz] */
	sparse_matrix_t A_iLU; /* Sparse BLAS handle of the factors (references the arrays above) */
} factors_t;

/* Free the factor storage (except the structure itself) */
static void
mkl_ilu_free_storage(factors_t *LUfactors)
{
	if (LUfactors->A_iLU) mkl_sparse_destroy(LUfactors->A_iLU);
	LUfactors->A_iLU = NULL;
	free(LUfactors->ilu_vals);
	free(LUfactors->rowptr);
	free(LUfactors->colind);
	LUfactors->ilu_vals = NULL;
	LUfactors->rowptr = NULL;
	LUfactors->colind = NULL;
	LUfactors->n = 0;
	LUfactors->nnz = 0;
}

void
oft_mkl_ilu_c(int iopt, int n, int nnz, double *values, int *colind,
			  int *rowptr, double *b, factors_t **f_factors, int *info)
/*
* This routine can be called from Fortran.
*
* iopt (input) int
*      Specifies the operation:
*      = 1, performs iLU decomposition (the factor storage is reallocated
*           if the size of the matrix changed)
*      = 2, performs triangular solve (in place in b)
*      = 3, free all the storage in the end
*
* f_factors (input/output) ptr*
*      If iopt == 1, it is an output and contains the pointer pointing to
*                    the structure of the factored matrices.
*      Otherwise, it it an input.
*
* info (output) int
*      = 0, success
*      < 0, error: dcsrilu0 error code (-101 to -106), no factors (-1), size
*           differs from the factored matrix (-2) or unknown operation (-3)
*      > 1000, Sparse BLAS error (1000 + sparse_status_t)
*
* The factors are stored with private copies of the row pointer and column
* indices, so the Sparse BLAS handle only references memory owned by the
* factor structure.
*/
{
	factors_t *LUfactors;
	sparse_status_t stat;
	struct matrix_descr descr_L, descr_U;
	descr_L.type = SPARSE_MATRIX_TYPE_TRIANGULAR;
	descr_L.mode = SPARSE_FILL_MODE_LOWER;
	descr_L.diag = SPARSE_DIAG_UNIT;
	descr_U.type = SPARSE_MATRIX_TYPE_TRIANGULAR;
	descr_U.mode = SPARSE_FILL_MODE_UPPER;
	descr_U.diag = SPARSE_DIAG_NON_UNIT;
	*info = 0;
	if ( iopt == 1 ) { /* iLU0 decomposition */
		// Create or unpack storage structure
		if ( !*f_factors ) {
			LUfactors = (factors_t*) calloc(1, sizeof(factors_t));
			if ( !LUfactors ) {
				*info = OFT_MKL_ILU_SPARSE + SPARSE_STATUS_ALLOC_FAILED;
				return;
			}
			*f_factors = LUfactors;
		} else {
			LUfactors = *f_factors;
		}
		// Destroy old handle (references the storage below)
		if (LUfactors->A_iLU) mkl_sparse_destroy(LUfactors->A_iLU);
		LUfactors->A_iLU = NULL;
		// (Re)allocate storage if the size changed
		if ( (LUfactors->n != n) || (LUfactors->nnz != nnz) || !LUfactors->ilu_vals ) {
			mkl_ilu_free_storage(LUfactors);
			LUfactors->ilu_vals = (double *) malloc((nnz > 0 ? nnz : 1) * sizeof(double));
			LUfactors->rowptr = (int *) malloc((n+1) * sizeof(int));
			LUfactors->colind = (int *) malloc((nnz > 0 ? nnz : 1) * sizeof(int));
			if ( !LUfactors->ilu_vals || !LUfactors->rowptr || !LUfactors->colind ) {
				mkl_ilu_free_storage(LUfactors);
				*info = OFT_MKL_ILU_SPARSE + SPARSE_STATUS_ALLOC_FAILED;
				return;
			}
			LUfactors->n = n;
			LUfactors->nnz = nnz;
		}
		// Private copy of the structure (may differ for the same size)
		memcpy(LUfactors->rowptr, rowptr, (n+1) * sizeof(int));
		memcpy(LUfactors->colind, colind, nnz * sizeof(int));
		// Setup default settings
		int ipar[128] = {0};
		double dpar[128] = {0.0};
		ipar[30] = 1;
		dpar[30] = 1.E-20;
		dpar[31] = 1.E-16;
		// Factor matrix
		dcsrilu0(&n, values, LUfactors->rowptr, LUfactors->colind, LUfactors->ilu_vals, ipar, dpar, info);
		if ( *info != 0 ) return;
		// Construct factored matrix object for backsolves
		stat = mkl_sparse_d_create_csr(&LUfactors->A_iLU, SPARSE_INDEX_BASE_ONE, n, n, LUfactors->rowptr,
			LUfactors->rowptr+1, LUfactors->colind, LUfactors->ilu_vals);
		if ( stat != SPARSE_STATUS_SUCCESS ) {
			LUfactors->A_iLU = NULL;
			*info = OFT_MKL_ILU_SPARSE + stat;
			return;
		}
		// Optimize matrix representation (hints are advisory only; triangular-solve hints
		// for both triangles of the same handle crash mkl_sparse_optimize in MKL 2020)
		mkl_sparse_set_mv_hint(LUfactors->A_iLU, SPARSE_OPERATION_NON_TRANSPOSE, descr_L, 100);
		mkl_sparse_set_mv_hint(LUfactors->A_iLU, SPARSE_OPERATION_NON_TRANSPOSE, descr_U, 100);
		stat = mkl_sparse_optimize(LUfactors->A_iLU);
		if ( stat != SPARSE_STATUS_SUCCESS ) {
			*info = OFT_MKL_ILU_SPARSE + stat;
			return;
		}
	} else if ( iopt == 2 ) { /* Perform triangular solve */
		LUfactors = *f_factors;
		if ( !LUfactors || !LUfactors->A_iLU ) {
			*info = OFT_MKL_ILU_NO_FACTORS;
			return;
		}
		if ( LUfactors->n != n ) {
			*info = OFT_MKL_ILU_SIZE;
			return;
		}
		// Temporary working vector (per call, so concurrent solves with the same factors are safe)
		double *x = (double *) malloc((n > 0 ? n : 1) * sizeof(double));
		if ( !x ) {
			*info = OFT_MKL_ILU_SPARSE + SPARSE_STATUS_ALLOC_FAILED;
			return;
		}
		// Apply triangular solves: L*x = b, then U*b = x
		stat = mkl_sparse_d_trsv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0, LUfactors->A_iLU, descr_L, b, x);
		if ( stat == SPARSE_STATUS_SUCCESS )
			stat = mkl_sparse_d_trsv(SPARSE_OPERATION_NON_TRANSPOSE, 1.0, LUfactors->A_iLU, descr_U, x, b);
		free(x);
		if ( stat != SPARSE_STATUS_SUCCESS ) *info = OFT_MKL_ILU_SPARSE + stat;
	} else if ( iopt == 3 ) { /* Free storage */
		LUfactors = *f_factors;
		if ( LUfactors ) {
			mkl_ilu_free_storage(LUfactors);
			free(LUfactors);
		}
		*f_factors = NULL;
	} else {
		*info = OFT_MKL_ILU_BAD_IOPT;
	}
}
#endif
