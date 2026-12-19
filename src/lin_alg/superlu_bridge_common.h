/*-----------------------------------------------------------------------------
* Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
*
* SPDX-License-Identifier: LGPL-3.0-only
*------------------------------------------------------------------------------
* Precision-independent parts of the SuperLU LU/iLU solver interfaces: the factor
* handle and the set-up and clean-up of incomplete LU (ILUTP) factorizations.
*
* Shared by the double (superlu_bridge.c) and single (superlu_s_bridge.c) precision
* interfaces. Include after "slu_ddefs.h" or "slu_sdefs.h": only the
* precision-independent declarations of "slu_util.h" are used here, so a translation
* unit never needs both precision headers. The values held by the factors (L and U)
* are in the precision of the interface that created the handle, which must also be
* the one that uses and frees it.
*----------------------------------------------------------------------------*/
#ifndef OFT_SUPERLU_BRIDGE_COMMON_H
#define OFT_SUPERLU_BRIDGE_COMMON_H
#include <stdint.h>

/* Factor handle (one per factorization, created and freed by the same interface) */
typedef struct {
    SuperMatrix *L;
    SuperMatrix *U;
    int *perm_c;
    int *perm_r;
    int *etree;
    superlu_options_t options;
#if SUPERLU_VER_MAJOR >= 5
    GlobalLU_t Glu;
#endif
} factors_t;

/* Free an ILU factor handle and everything it owns (L and U are only destroyed
 * once their storage has been created by the factorization) */
static void
oft_superlu_ilu_free(factors_t *LUfactors)
{
    if ( !LUfactors ) return;
    if ( LUfactors->L ) {
        if ( LUfactors->L->Store ) Destroy_SuperNode_Matrix(LUfactors->L);
        SUPERLU_FREE(LUfactors->L);
    }
    if ( LUfactors->U ) {
        if ( LUfactors->U->Store ) Destroy_CompCol_Matrix(LUfactors->U);
        SUPERLU_FREE(LUfactors->U);
    }
    if ( LUfactors->etree ) SUPERLU_FREE(LUfactors->etree);
    if ( LUfactors->perm_r ) SUPERLU_FREE(LUfactors->perm_r);
    if ( LUfactors->perm_c ) SUPERLU_FREE(LUfactors->perm_c);
    SUPERLU_FREE(LUfactors);
}

/* Empty SuperMatrix for the factorization to fill (Store stays NULL until it does) */
static SuperMatrix *
oft_superlu_ilu_new_matrix(void)
{
    SuperMatrix *M = (SuperMatrix *) SUPERLU_MALLOC( sizeof(SuperMatrix) );
    if ( !M ) ABORT("Malloc fails for SuperMatrix.");
    M->Store = NULL;
    return M;
}

/* Set up the factor handle and options of an ILU factorization (iopt 1 or 3, see
 * oft_superlu_dgsisx_c). For iopt 1 any existing factorization is freed and a new
 * handle is created; for iopt 3 the handle is reused (column permutation, elimination
 * tree and options of the previous factorization, Fact = SamePattern) and its old
 * factors are destroyed. The numerical options are set from the arguments in both
 * cases. Returns the handle (not yet stored in *f_factors for iopt 1), or NULL with
 * *info = -1 for invalid options or a refactorization without a handle. */
static factors_t *
oft_superlu_ilu_begin(int iopt, int n, factors_t **f_factors, int perm_spec,
                      double drop_tol, double fill_factor, double fill_tol,
                      double pivot_thresh, int milu, superlu_options_t *options,
                      const char *caller, int *info)
{
    factors_t *LUfactors;
    if ( drop_tol < 0.0 || fill_factor <= 0.0 || fill_tol < 0.0
         || pivot_thresh < 0.0 || pivot_thresh > 1.0 || milu < 0 || milu > 3
         || perm_spec < -1 || perm_spec > 3 ) {
        fprintf(stderr,"Invalid ILU option passed to %s()\n",caller);
        *info = -1;
        return NULL;
    }
    if ( iopt == 1 ) {
        /* Fresh factorization: options and permutation arrays are sized and set up anew */
        oft_superlu_ilu_free(*f_factors);
        *f_factors = NULL;
        LUfactors = (factors_t*) SUPERLU_MALLOC(sizeof(factors_t));
        if ( !LUfactors ) ABORT("Malloc fails for factors_t.");
        LUfactors->L = NULL;
        LUfactors->U = NULL;
        LUfactors->etree = NULL;
        LUfactors->perm_r = NULL;
        LUfactors->perm_c = NULL;
        if ( !(LUfactors->perm_r = intMalloc(n)) ) ABORT("Malloc fails for perm_r[].");
        if ( !(LUfactors->perm_c = intMalloc(n)) ) ABORT("Malloc fails for perm_c[].");
        if ( !(LUfactors->etree = intMalloc(n)) ) ABORT("Malloc fails for etree[].");
        ilu_set_default_options(options);
        /*
        * Column permutation vector perm_c[], according to permc_spec:
        *   permc_spec = 0: natural ordering
        *   permc_spec = 1: minimum degree on structure of A'*A
        *   permc_spec = 2: minimum degree on structure of A'+A
        *   permc_spec = 3: approximate minimum degree for unsymmetric matrices
        */
        if ( perm_spec == 0 ) {
            options->ColPerm = NATURAL;
        } else if (perm_spec == 1) {
            options->ColPerm = MMD_ATA;
        } else if (perm_spec == 2) {
            options->ColPerm = MMD_AT_PLUS_A;
        } else if (perm_spec == 3) {
            options->ColPerm = COLAMD;
        } /* perm_spec == -1: SuperLU default (COLAMD) */
        options->Fact = DOFACT;
    } else {
        if ( !*f_factors ) {
            fprintf(stderr,"Refactor without a factorization passed to %s()\n",caller);
            *info = -1;
            return NULL;
        }
        LUfactors = *f_factors;
        /* Previous factors are replaced (the factorization allocates new storage) */
        if ( LUfactors->L->Store ) Destroy_SuperNode_Matrix(LUfactors->L);
        LUfactors->L->Store = NULL;
        if ( LUfactors->U->Store ) Destroy_CompCol_Matrix(LUfactors->U);
        LUfactors->U->Store = NULL;
        *options = LUfactors->options;
        options->Fact = SamePattern;
    }
    /* Numerical options apply to every factorization */
    options->ILU_DropTol = drop_tol;
    options->ILU_FillFactor = fill_factor;
    options->ILU_FillTol = fill_tol;
    options->DiagPivotThresh = pivot_thresh;
    if ( milu == 0 ) {
        options->ILU_MILU = SILU;
    } else if ( milu == 1 ) {
        options->ILU_MILU = SMILU_1;
    } else if ( milu == 2 ) {
        options->ILU_MILU = SMILU_2;
    } else {
        options->ILU_MILU = SMILU_3;
    }
    if ( !LUfactors->L ) LUfactors->L = oft_superlu_ilu_new_matrix();
    if ( !LUfactors->U ) LUfactors->U = oft_superlu_ilu_new_matrix();
    *info = 0;
    return LUfactors;
}

/* Finish an ILU factorization (after oft_superlu_ilu_begin and the factorization
 * itself): a failed factorization (*info < 0 or > n, or missing factors) releases
 * the handle (*f_factors = NULL, *info > n); otherwise the options are saved for
 * refactoring, the handle is stored in *f_factors and the non-zeros of L+U
 * (diagonal counted once) are returned in *nnz_lu. */
static void
oft_superlu_ilu_finish(factors_t *LUfactors, factors_t **f_factors, int n,
                       const superlu_options_t *options, int64_t *nnz_lu, int *info)
{
    if ( *info < 0 || *info > n || !LUfactors->L->Store || !LUfactors->U->Store ) {
        /* Failed factorization: no usable factors, release the handle */
        if ( *info == 0 ) *info = n + 1;
        oft_superlu_ilu_free(LUfactors);
        *f_factors = NULL;
        *nnz_lu = 0;
        return;
    }
    LUfactors->options = *options;
    *f_factors = LUfactors;
    *nnz_lu = (int64_t) ((SCformat *) LUfactors->L->Store)->nnz
            + (int64_t) ((NCformat *) LUfactors->U->Store)->nnz - (int64_t) n;
}
#endif
