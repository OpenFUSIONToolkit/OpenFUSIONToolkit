/*-----------------------------------------------------------------------------
* Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
*
* SPDX-License-Identifier: LGPL-3.0-only
*------------------------------------------------------------------------------
* SuperLU single-precision (FP32) LU/iLU solver interface for the Open FUSION Toolkit
*----------------------------------------------------------------------------*/
#if defined(HAVE_SUPERLU) && defined(HAVE_SUPERLU_SINGLE)
#include <stdbool.h>
#include <stdint.h>
#include "slu_sdefs.h"

#include "superlu_bridge_common.h"

void
oft_superlu_sgssv_c(int iopt, int n, int nnz, int nrhs,
                    float *values, int *colind, int *rowptr,
                    float *b, int ldb,
                    factors_t **f_factors,
                    int perm_spec, bool iter_refine, int *info)
/*
* This routine can be called from Fortran.
*
* iopt (input) int
*      Specifies the operation:
*      = 1, performs single-precision LU decomposition for the first time
*      = 2, performs single-precision triangular solve
*      = 3, refactor matrix with the same non-zero pattern
*      = 4, free all the storage in the end
*/
{
    SuperMatrix A, AC, B;
    SuperMatrix *L, *U;
    int *perm_r; /* row permutations from partial pivoting */
    int *perm_c; /* column permutation vector */
    int *etree;  /* column elimination tree */
    int panel_size, permc_spec, relax;
    trans_t trans;
    superlu_options_t options;
#if SUPERLU_VER_MAJOR >= 5
    GlobalLU_t Glu;
#endif
    SuperLUStat_t stat;
    factors_t *LUfactors;

    trans = TRANS; /* Row storage format is passed so we solve the transposed system */

    if ( iopt == 1 || iopt == 3 ) { /* LU decomposition */
        if ( !*f_factors ) {
            set_default_options(&options);
            if ( perm_spec == 0 ) {
                options.ColPerm = NATURAL;
            } else if (perm_spec == 1) {
                options.ColPerm = MMD_ATA;
            } else if (perm_spec == 2) {
                options.ColPerm = MMD_AT_PLUS_A;
            } else if (perm_spec == 3) {
                options.ColPerm = COLAMD;
            } else if (perm_spec == -1) {
                /* Use default */
            } else {
                ABORT("Invalid column permutation type.");
            }
            if (!iter_refine) options.IterRefine = NOREFINE;
            L = (SuperMatrix *) SUPERLU_MALLOC( sizeof(SuperMatrix) );
            U = (SuperMatrix *) SUPERLU_MALLOC( sizeof(SuperMatrix) );
            if ( !(perm_r = intMalloc(n)) ) ABORT("Malloc fails for perm_r[].");
            if ( !(perm_c = intMalloc(n)) ) ABORT("Malloc fails for perm_c[].");
            if ( !(etree = intMalloc(n)) ) ABORT("Malloc fails for etree[].");
        } else {
            LUfactors = *f_factors;
            Destroy_SuperNode_Matrix(LUfactors->L);
            SUPERLU_FREE(LUfactors->L);
            Destroy_CompCol_Matrix(LUfactors->U);
            SUPERLU_FREE(LUfactors->U);
            L = (SuperMatrix *) SUPERLU_MALLOC( sizeof(SuperMatrix) );
            U = (SuperMatrix *) SUPERLU_MALLOC( sizeof(SuperMatrix) );
            perm_c = LUfactors->perm_c;
            perm_r = LUfactors->perm_r;
            etree = LUfactors->etree;
            options = LUfactors->options;
#if SUPERLU_VER_MAJOR >= 5
            Glu = LUfactors->Glu;
#endif
        }
        options.Fact = DOFACT;
        if ( iopt == 3 ) options.Fact = SamePattern;
        StatInit(&stat);
        sCreate_CompCol_Matrix(&A, n, n, nnz, values, colind, rowptr,
                               SLU_NC, SLU_S, SLU_GE);
        if ( iopt == 3 ) {
            sp_preorder(&options, &A, perm_c, etree, &AC);
            panel_size = sp_ienv(1);
            relax = sp_ienv(2);
#if SUPERLU_VER_MAJOR >= 5
            sgstrf(&options, &AC, relax, panel_size, etree,
                   NULL, 0, perm_c, perm_r, L, U, &Glu, &stat, info);
#else
            sgstrf(&options, &AC, relax, panel_size, etree,
                   NULL, 0, perm_c, perm_r, L, U, &stat, info);
#endif
        } else {
            permc_spec = options.ColPerm;
            get_perm_c(permc_spec, &A, perm_c);
            sp_preorder(&options, &A, perm_c, etree, &AC);
            panel_size = sp_ienv(1);
            relax = sp_ienv(2);
#if SUPERLU_VER_MAJOR >= 5
            sgstrf(&options, &AC, relax, panel_size, etree,
                   NULL, 0, perm_c, perm_r, L, U, &Glu, &stat, info);
#else
            sgstrf(&options, &AC, relax, panel_size, etree,
                   NULL, 0, perm_c, perm_r, L, U, &stat, info);
#endif
        }

        if ( !*f_factors ) {
            LUfactors = (factors_t*) SUPERLU_MALLOC(sizeof(factors_t));
            LUfactors->perm_c = perm_c;
            LUfactors->perm_r = perm_r;
            LUfactors->etree = etree;
            LUfactors->options = options;
#if SUPERLU_VER_MAJOR >= 5
            LUfactors->Glu = Glu;
#endif
            *f_factors = LUfactors;
        }
        LUfactors->L = L;
        LUfactors->U = U;

        Destroy_SuperMatrix_Store(&A);
        Destroy_CompCol_Permuted(&AC);
        StatFree(&stat);

    } else if ( iopt == 2 ) { /* Triangular solve */
        if ( !*f_factors ) {
            *info = -2;
            return;
        }
        StatInit(&stat);
        LUfactors = *f_factors;
        L = LUfactors->L;
        U = LUfactors->U;
        perm_c = LUfactors->perm_c;
        perm_r = LUfactors->perm_r;

        sCreate_Dense_Matrix(&B, n, nrhs, b, ldb, SLU_DN, SLU_S, SLU_GE);
        sgstrs(trans, L, U, perm_c, perm_r, &B, &stat, info);

        Destroy_SuperMatrix_Store(&B);
        StatFree(&stat);

    } else if ( iopt == 4 ) { /* Free storage */
        if ( !*f_factors ) {
            *info = 0;
            return;
        }
        LUfactors = *f_factors;
        SUPERLU_FREE(LUfactors->etree);
        SUPERLU_FREE(LUfactors->perm_r);
        SUPERLU_FREE(LUfactors->perm_c);
        Destroy_SuperNode_Matrix(LUfactors->L);
        Destroy_CompCol_Matrix(LUfactors->U);
        SUPERLU_FREE(LUfactors->L);
        SUPERLU_FREE(LUfactors->U);
        SUPERLU_FREE(LUfactors);
        *f_factors = NULL;
    } else {
        fprintf(stderr, "Invalid iopt=%d passed to oft_superlu_sgssv_c()\n", iopt);
        *info = -1;
    }
}
void
oft_superlu_sgsisx_c(int iopt, int n, int nnz, int nrhs,
                     float *values, int *colind, int *rowptr,
                     float *b, int ldb,
                     factors_t **f_factors,
                     int perm_spec, double drop_tol, double fill_factor,
                     double fill_tol, double pivot_thresh, int milu,
                     int64_t *nnz_lu, int *info)
/*
* Single-precision (FP32) incomplete LU factorization (ILUTP, sgsitrf) and solve with
* SuperLU. This routine can be called from Fortran.
*
* Single-precision version of oft_superlu_dgsisx_c (see superlu_bridge.c) with the
* same arguments, operations (iopt), options and return values; only the matrix
* values and right hand sides are single precision. Factor handles of the two
* routines are not interchangeable: a handle must be used and freed by the routine
* that created it.
*
* The tolerances (drop_tol, fill_tol) are relative to the magnitudes of the matrix
* columns, so the factorization does not depend on a common scale factor applied to
* the values (other than through round-off and the FP32 range).
*/
{
    SuperMatrix A, AC, B;
    SuperMatrix *L, *U;
    int *perm_r; /* row permutations from partial pivoting */
    int *perm_c; /* column permutation vector */
    int *etree;  /* column elimination tree */
    int panel_size, relax;
    trans_t trans;
    superlu_options_t options;
    SuperLUStat_t stat;
    factors_t *LUfactors;
#if SUPERLU_VER_MAJOR >= 5
    int_t finfo;
#else
    int finfo;
#endif

    trans = TRANS; /* Row storage format is passed so we solve the transposed system */
    *info = 0;

    if ( iopt == 1 || iopt == 3 ) { /* iLU decomposition */
        LUfactors = oft_superlu_ilu_begin(iopt, n, f_factors, perm_spec, drop_tol,
                                          fill_factor, fill_tol, pivot_thresh, milu,
                                          &options, "oft_superlu_sgsisx_c", info);
        if ( !LUfactors ) return;
        L = LUfactors->L;
        U = LUfactors->U;
        perm_c = LUfactors->perm_c;
        perm_r = LUfactors->perm_r;
        etree = LUfactors->etree;
        StatInit(&stat);
        sCreate_CompCol_Matrix(&A, n, n, nnz, values, colind, rowptr,
                               SLU_NC, SLU_S, SLU_GE);
        if ( iopt == 1 ) get_perm_c(options.ColPerm, &A, perm_c);
        /* Elimination tree and postordered perm_c (reused with SamePattern) */
        sp_preorder(&options, &A, perm_c, etree, &AC);
        panel_size = sp_ienv(1);
        relax = sp_ienv(2);
        finfo = 0;
#if SUPERLU_VER_MAJOR >= 5
        sgsitrf(&options, &AC, relax, panel_size, etree,
                NULL, 0, perm_c, perm_r, L, U, &LUfactors->Glu, &stat, &finfo);
#else
        sgsitrf(&options, &AC, relax, panel_size, etree,
                NULL, 0, perm_c, perm_r, L, U, &stat, &finfo);
#endif
        *info = (int) finfo;
        Destroy_SuperMatrix_Store(&A);
        Destroy_CompCol_Permuted(&AC);
        StatFree(&stat);
        /* Keep the factors (and options for refactoring), or release a failed factorization */
        oft_superlu_ilu_finish(LUfactors, f_factors, n, &options, nnz_lu, info);

    } else if ( iopt == 2 ) { /* Triangular solve */
        if ( !*f_factors ) {
            fprintf(stderr,"Solve without a factorization passed to oft_superlu_sgsisx_c()\n");
            *info = -1;
            return;
        }
        StatInit(&stat);
        LUfactors = *f_factors;
        L = LUfactors->L;
        U = LUfactors->U;
        perm_c = LUfactors->perm_c;
        perm_r = LUfactors->perm_r;

        sCreate_Dense_Matrix(&B, n, nrhs, b, ldb, SLU_DN, SLU_S, SLU_GE);
        /* Solve the system A*X=B, overwriting B with X. */
        sgstrs(trans, L, U, perm_c, perm_r, &B, &stat, info);

        Destroy_SuperMatrix_Store(&B);
        StatFree(&stat);

    } else if ( iopt == 4 ) { /* Free storage */
        oft_superlu_ilu_free(*f_factors);
        *f_factors = NULL;
    } else {
        fprintf(stderr,"Invalid iopt=%d passed to oft_superlu_sgsisx_c()\n",iopt);
        *info = -1;
    }
}
#endif
