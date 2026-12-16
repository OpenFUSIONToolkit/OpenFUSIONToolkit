/*-----------------------------------------------------------------------------
* Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
*
* SPDX-License-Identifier: LGPL-3.0-only
*------------------------------------------------------------------------------
* SuperLU-DIST single-precision (FP32) LU solver interface for the Open FUSION Toolkit
*----------------------------------------------------------------------------*/
#if defined(HAVE_SUPERLU_DIST) && defined(HAVE_SUPERLU_DIST_SINGLE)
#include <stdbool.h>
#include "superlu_sdefs.h"

/* Row permutation (static pivoting) used when row permutation is enabled */
#if (SUPERLU_DIST_MAJOR_VERSION > 5) || ((SUPERLU_DIST_MAJOR_VERSION == 5) && (SUPERLU_DIST_MINOR_VERSION > 3))
#define OFT_SLUD_ROWPERM_MC64 LargeDiag_MC64
#else
#define OFT_SLUD_ROWPERM_MC64 LargeDiag
#endif

typedef struct {
    sScalePermstruct_t *ScalePermstruct;
    sLUstruct_t *LUstruct;
    SuperMatrix A;
} factors_dist_s_t;

void
oft_superlu_dist_sgssv_c(int iopt, int_t n, int_t nnz, int nrhs,
                         float *values, int_t *colind, int_t *rowptr,
                         float *b, int ldb, gridinfo_t *grid,
                         factors_dist_s_t **f_factors, int perm_spec, bool iter_refine, bool row_perm, int *info)
/*
 * Fortran wrapper to use psgssvx_ABglobal() in single precision (FP32).
 * If row_perm is false no row permutation (MC64) is applied before factorization.
 */
{
    superlu_dist_options_t options;
    SuperLUStat_t stat;
    SuperMatrix A;
    sScalePermstruct_t *ScalePermstruct;
    sLUstruct_t *LUstruct;
    factors_dist_s_t *LUfactors;

    if ( iopt == 1 || iopt == 3 ) { /* LU decomposition */
        if ( !*f_factors ) {
            ScalePermstruct = (sScalePermstruct_t *) SUPERLU_MALLOC(sizeof(sScalePermstruct_t));
            sScalePermstructInit(n, n, ScalePermstruct);
            LUstruct = (sLUstruct_t *) SUPERLU_MALLOC(sizeof(sLUstruct_t));
            sLUstructInit(n, LUstruct);
            sCreate_CompCol_Matrix_dist(&A, n, n, nnz, values, colind, rowptr,
                                        SLU_NC, SLU_S, SLU_GE);
            LUfactors = (factors_dist_s_t *) SUPERLU_MALLOC(sizeof(factors_dist_s_t));
            *f_factors = LUfactors;
        } else {
            LUfactors = *f_factors;
            A = LUfactors->A;
            Destroy_SuperMatrix_Store_dist(&A);
            sCreate_CompCol_Matrix_dist(&A, n, n, nnz, values, colind, rowptr,
                                        SLU_NC, SLU_S, SLU_GE);
            sDestroy_LU(n, grid, LUfactors->LUstruct);
            sLUstructFree(LUfactors->LUstruct);
            SUPERLU_FREE(LUfactors->LUstruct);
            LUstruct = (sLUstruct_t *) SUPERLU_MALLOC(sizeof(sLUstruct_t));
            sLUstructInit(n, LUstruct);
            if ( iopt == 1 ) {
                sScalePermstructFree(LUfactors->ScalePermstruct);
                SUPERLU_FREE(LUfactors->ScalePermstruct);
                ScalePermstruct = (sScalePermstruct_t *) SUPERLU_MALLOC(sizeof(sScalePermstruct_t));
                sScalePermstructInit(n, n, ScalePermstruct);
            } else {
                ScalePermstruct = LUfactors->ScalePermstruct;
            }
        }

        set_default_options_dist(&options);
        options.Equil = NO;
        options.RowPerm = row_perm ? OFT_SLUD_ROWPERM_MC64 : NOROWPERM;
        options.ColPerm = MMD_AT_PLUS_A;
        options.ReplaceTinyPivot = NO;
        if (!iter_refine) options.IterRefine = NO;
        options.Trans = NOTRANS;
        options.SolveInitialized = NO;
        options.RefineInitialized = NO;
        options.PrintStat = NO;
        options.Fact = DOFACT;
        if ( iopt == 3 ) options.Fact = SamePattern;

        PStatInit(&stat);
        float *berr = NULL;
        psgssvx_ABglobal(&options, &A, ScalePermstruct, NULL, ldb, 0,
                         grid, LUstruct, berr, &stat, info);

        LUfactors->ScalePermstruct = ScalePermstruct;
        LUfactors->LUstruct = LUstruct;
        LUfactors->A = A;

        PStatFree(&stat);

    } else if ( iopt == 2 ) { /* Triangular solve */
        if ( !*f_factors ) {
            *info = -2;
            return;
        }
        LUfactors = *f_factors;
        ScalePermstruct = LUfactors->ScalePermstruct;
        LUstruct = LUfactors->LUstruct;
        A = LUfactors->A;

        PStatInit(&stat);
        set_default_options_dist(&options);
        options.Equil = NO;
        options.RowPerm = row_perm ? OFT_SLUD_ROWPERM_MC64 : NOROWPERM;
        options.ColPerm = MMD_AT_PLUS_A;
        options.ReplaceTinyPivot = NO;
        if (!iter_refine) options.IterRefine = NO;
        options.Trans = NOTRANS;
        options.SolveInitialized = NO;
        options.RefineInitialized = NO;
        options.PrintStat = NO;
        options.Fact = FACTORED;

        float *berr = (float *) SUPERLU_MALLOC(nrhs * sizeof(float));
        psgssvx_ABglobal(&options, &A, ScalePermstruct, b, ldb, nrhs,
                         grid, LUstruct, berr, &stat, info);
        PStatFree(&stat);
        SUPERLU_FREE(berr);

    } else if ( iopt == 4 ) { /* Free storage */
        if ( !*f_factors ) {
            *info = -2;
            return;
        }
        LUfactors = *f_factors;
        A = LUfactors->A;
        Destroy_SuperMatrix_Store_dist(&A);
        sDestroy_LU(n, grid, LUfactors->LUstruct);
        sLUstructFree(LUfactors->LUstruct);
        sScalePermstructFree(LUfactors->ScalePermstruct);
        SUPERLU_FREE(LUfactors->ScalePermstruct);
        SUPERLU_FREE(LUfactors->LUstruct);
        SUPERLU_FREE(LUfactors);
        *f_factors = NULL;
    } else {
        fprintf(stderr, "Invalid iopt=%d passed to oft_superlu_dist_sgssv_c()\n", iopt);
        *info = -1;
    }
}

typedef struct {
    int_t n;
    superlu_dist_options_t options;
    sScalePermstruct_t ScalePermstruct;
    sLUstruct_t LUstruct;
    sSOLVEstruct_t SOLVEstruct;
    SuperMatrix A;
    bool A_set;
    bool row_perm; /* Row permutation used in the last factorization */
} factors_dist_loc_s_t;

static void oft_superlu_dist_loc_s_free(factors_dist_loc_s_t *LUfactors, gridinfo_t *grid)
{
    if ( LUfactors->A_set ) Destroy_CompRowLoc_Matrix_dist(&LUfactors->A);
    sDestroy_LU(LUfactors->n, grid, &LUfactors->LUstruct);
    sScalePermstructFree(&LUfactors->ScalePermstruct);
    sLUstructFree(&LUfactors->LUstruct);
    if ( LUfactors->options.SolveInitialized == YES ) {
        sSolveFinalize(&LUfactors->options, &LUfactors->SOLVEstruct);
    }
    SUPERLU_FREE(LUfactors);
}

void
oft_superlu_dist_psgssvx_c(int iopt, int_t n, int_t nnz_loc, int_t m_loc, int_t fst_row,
                           int nrhs, double *values, double a_scale, int_t *colind, int_t *rowptr,
                           float *b, int ldb, gridinfo_t *grid,
                           factors_dist_loc_s_t **f_factors, bool iter_refine, bool row_perm, int *info)
/*
 * Fortran wrapper to use psgssvx() in single precision (FP32) with a row-distributed matrix.
 * Input matrix values are passed in double precision, scaled by 1/a_scale, and converted to
 * float while copying into SuperLU-DIST's internal SLU_NR_loc storage.
 * If row_perm is false no row permutation (MC64) is applied before factorization.
 */
{
    factors_dist_loc_s_t *LUfactors;
    SuperLUStat_t stat;
    float *berr;
    float *a_vals;
    int_t *a_colind, *a_rowptr;
    int_t i;
    double scale;

    *info = 0;
    if ( iopt == 1 || iopt == 3 ) { /* LU decomposition */
        LUfactors = *f_factors;
        if ( LUfactors && iopt == 1 ) {
            oft_superlu_dist_loc_s_free(LUfactors, grid);
            LUfactors = NULL;
            *f_factors = NULL;
        }
        if ( !LUfactors ) {
            LUfactors = (factors_dist_loc_s_t *) SUPERLU_MALLOC(sizeof(factors_dist_loc_s_t));
            LUfactors->n = n;
            LUfactors->A_set = false;
            set_default_options_dist(&LUfactors->options);
            LUfactors->options.Equil = NO;
            LUfactors->options.ReplaceTinyPivot = NO;
            if (!iter_refine) LUfactors->options.IterRefine = NOREFINE;
            LUfactors->options.Trans = NOTRANS;
            LUfactors->options.SolveInitialized = NO;
            LUfactors->options.RefineInitialized = NO;
            LUfactors->options.PrintStat = NO;
            LUfactors->options.Fact = DOFACT;
            sScalePermstructInit(n, n, &LUfactors->ScalePermstruct);
            sLUstructInit(n, &LUfactors->LUstruct);
            *f_factors = LUfactors;
        } else {
            sDestroy_LU(LUfactors->n, grid, &LUfactors->LUstruct);
            /* Reuse column ordering only without row permutation (see oft_superlu_dist_pdgssvx_c) */
            LUfactors->options.Fact = ( row_perm || LUfactors->row_perm ) ? DOFACT : SamePattern;
        }
        LUfactors->options.RowPerm = row_perm ? OFT_SLUD_ROWPERM_MC64 : NOROWPERM;
        LUfactors->row_perm = row_perm;

        if ( LUfactors->A_set ) Destroy_CompRowLoc_Matrix_dist(&LUfactors->A);
        a_vals = floatMalloc_dist(nnz_loc);
        a_colind = intMalloc_dist(nnz_loc);
        a_rowptr = intMalloc_dist(m_loc + 1);
        scale = (a_scale > 0.0) ? a_scale : 1.0;
        for ( i = 0; i < nnz_loc; i++ ) {
            a_vals[i] = (float) (values[i] / scale);
            a_colind[i] = colind[i] - 1;
        }
        for ( i = 0; i <= m_loc; i++ ) a_rowptr[i] = rowptr[i] - 1;
        sCreate_CompRowLoc_Matrix_dist(&LUfactors->A, n, n, nnz_loc, m_loc, fst_row,
                                       a_vals, a_colind, a_rowptr, SLU_NR_loc, SLU_S, SLU_GE);
        LUfactors->A_set = true;

        PStatInit(&stat);
        berr = NULL;
        psgssvx(&LUfactors->options, &LUfactors->A, &LUfactors->ScalePermstruct, NULL, ldb, 0,
                grid, &LUfactors->LUstruct, &LUfactors->SOLVEstruct, berr, &stat, info);
        PStatFree(&stat);

    } else if ( iopt == 2 ) { /* Triangular solve */
        if ( !*f_factors ) {
            *info = -2;
            return;
        }
        LUfactors = *f_factors;
        LUfactors->options.Fact = FACTORED;

        PStatInit(&stat);
        berr = (float *) SUPERLU_MALLOC(nrhs * sizeof(float));
        psgssvx(&LUfactors->options, &LUfactors->A, &LUfactors->ScalePermstruct, b, ldb, nrhs,
                grid, &LUfactors->LUstruct, &LUfactors->SOLVEstruct, berr, &stat, info);
        SUPERLU_FREE(berr);
        PStatFree(&stat);

    } else if ( iopt == 4 ) { /* Free storage */
        if ( !*f_factors ) {
            *info = -2;
            return;
        }
        oft_superlu_dist_loc_s_free(*f_factors, grid);
        *f_factors = NULL;

    } else {
        fprintf(stderr, "Invalid iopt=%d passed to oft_superlu_dist_psgssvx_c()\n", iopt);
        *info = -1;
    }
}
#endif
