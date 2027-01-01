/*-----------------------------------------------------------------------------
* Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
*
* SPDX-License-Identifier: LGPL-3.0-only
*------------------------------------------------------------------------------
* NVIDIA cuDSS sparse LU solver interface for the Open FUSION Toolkit
*
* The matrix, right hand sides and solution stay on the host. Device copies are kept by
* the solver between calls, so a refactorization only sends the matrix values and a solve
* only the right hand sides. A single right hand side and solution that are already on the
* device can be used in place (see `oft_cudss_solve_dev_c`).
*
* Each solver has its own cuDSS handle and stream, so solvers share no state and can be
* freed in any order. All calls are serialized within a process, as cuDSS does not
* guarantee thread safety for analysis and factorization, and block-Jacobi factors and
* applies its blocks from several threads.
*
* Rows and columns are scaled here before each factorization. The matching of cuDSS (which
* also scales the matrix) is only used if pivots had to be replaced without it: for matrices
* that do not need it, it can take much longer than all other steps, add fill, and even give
* a wrong solution (seen for the 2D MHD Jacobian of MUG with cuDSS 1.0.0).
*----------------------------------------------------------------------------*/
#ifdef HAVE_CUDSS
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <cuda_runtime.h>
#include "cudss.h"

/* Return values (`info`), translated to messages by `cudss_check` in oft_lu.F90 */
#define INFO_OK 0
#define INFO_BAD_CALL -1
#define INFO_NO_GPU 1
#define INFO_NO_MEMORY 2
#define INFO_SINGULAR 3
#define INFO_FAILED 4

/* Pivots smaller than this (the largest entry of the scaled matrix is about 1) are replaced by cuDSS */
#define PIVOT_EPS_D 1.e-13
#define PIVOT_EPS_S 1.e-7
/* Number of refinement steps with `refine` or replaced pivots (double precision only) */
#define REFINE_STEPS 2

/* Number of values returned by `oft_cudss_stats_c` */
#define NSTATS 12

typedef struct {
    int single;                 /* Single precision (FP32) values and factors? */
    int device;                 /* CUDA device used by this solver */
    int n, nnz;                 /* Matrix size */
    int row_perm;               /* Use matching if pivots have to be replaced without it? */
    int matching;               /* Matching used for the current analysis? */
    double *row_scale, *col_scale; /* Scale factors for the last matrix (powers of 2) */
    int factored;               /* Are there usable factors? */
    int nperturbed;             /* Number of replaced pivots in the last factorization */
    int nperturbed_new;         /* Same, for the first factorization with the current matching */
    cudaStream_t stream;
    cudssHandle_t handle;
    cudssConfig_t config;
    cudssData_t data;
    cudssMatrix_t A, x, b;
    void *d_kr, *d_lc, *d_vals; /* Matrix on the device */
    void *d_b, *d_x;            /* Right hand sides and solution on the device */
    cudssMatrix_t x_ext, b_ext; /* Descriptions of vectors that belong to the caller */
    int nrhs, nrhs_max;         /* Right hand sides in `x` and `b`, and space available */
    /* Statistics */
    int64_t lu_nnz, mem_perm, mem_peak;
    double bytes_up, bytes_down;
    double t_analysis, t_factor, t_solve, t_transfer;
    int nanalysis, nfactor, nsolve;
} cudss_factors_t;

static double wtime(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1.e-9*(double)ts.tv_nsec;
}

static size_t value_size(const cudss_factors_t *f) {
    return f->single ? sizeof(float) : sizeof(double);
}

/* Bytes of device memory held directly by the bridge (not by cuDSS) */
static double bridge_bytes(const cudss_factors_t *f) {
    double bytes = 0.0;
    if ( f->d_kr ) bytes += ((double)f->n + 1.0)*sizeof(int);
    if ( f->d_lc ) bytes += (double)f->nnz*sizeof(int);
    if ( f->d_vals ) bytes += (double)f->nnz*(double)value_size(f);
    return bytes + 2.0*(double)f->nrhs_max*(double)f->n*(double)value_size(f);
}

/* Report memory use when an allocation fails */
static void report_memory(const cudss_factors_t *f) {
    size_t avail = 0, total = 0;
    if ( cudaMemGetInfo(&avail, &total) == cudaSuccess ) {
        fprintf(stderr, "cuDSS: %.2f GB free of %.2f GB on GPU %d\n", 1.e-9*(double)avail,
                1.e-9*(double)total, f->device);
    }
    fprintf(stderr, "cuDSS: matrix has %d rows and %d non-zeros", f->n, f->nnz);
    if ( f->mem_peak > 0 ) {
        fprintf(stderr, ", factors have %lld non-zeros, estimated peak memory %.2f GB",
                (long long)f->lu_nnz, 1.e-9*(double)f->mem_peak);
    }
    fprintf(stderr, "\n");
}

static int cuda_error(const cudss_factors_t *f, cudaError_t err, const char *what) {
    if ( err == cudaSuccess ) return INFO_OK;
    fprintf(stderr, "cuDSS: %s failed: %s\n", what, cudaGetErrorString(err));
    if ( err == cudaErrorMemoryAllocation ) {
        report_memory(f);
        return INFO_NO_MEMORY;
    }
    return INFO_FAILED;
}

static const char *status_name(cudssStatus_t status) {
    switch ( status ) {
        case CUDSS_STATUS_SUCCESS: return "success";
        case CUDSS_STATUS_NOT_INITIALIZED: return "not initialized";
        case CUDSS_STATUS_ALLOC_FAILED: return "memory allocation failed";
        case CUDSS_STATUS_INVALID_VALUE: return "invalid value";
        case CUDSS_STATUS_NOT_SUPPORTED: return "not supported";
        case CUDSS_STATUS_EXECUTION_FAILED: return "execution failed";
        case CUDSS_STATUS_INTERNAL_ERROR: return "internal error";
        case CUDSS_STATUS_IR_FAILED: return "iterative refinement failed";
        default: return "unknown status";
    }
}

static int cudss_error(const cudss_factors_t *f, cudssStatus_t status, const char *what) {
    if ( status == CUDSS_STATUS_SUCCESS ) return INFO_OK;
    fprintf(stderr, "cuDSS: %s failed: %s (status %d)\n", what, status_name(status), (int)status);
    if ( status == CUDSS_STATUS_ALLOC_FAILED ) {
        report_memory(f);
        return INFO_NO_MEMORY;
    }
    return INFO_FAILED;
}

#define TRY(call) do { const int ierr_ = (call); if ( ierr_ != INFO_OK ) return ierr_; } while (0)

/* Run one phase and wait for it. Errors found on the device are only available afterwards */
static int run_phase(cudss_factors_t *f, int phase, cudssMatrix_t x, cudssMatrix_t b, const char *what) {
    int dev_info = 0;
    size_t nwritten = 0;
    TRY( cudss_error(f, cudssExecute(f->handle, phase, f->config, f->data, f->A, x, b), what) );
    TRY( cuda_error(f, cudaStreamSynchronize(f->stream), what) );
    TRY( cudss_error(f, cudssDataGet(f->handle, f->data, CUDSS_DATA_INFO, &dev_info, sizeof(dev_info),
                                     &nwritten), "error query") );
    if ( dev_info != 0 ) {
        fprintf(stderr, "cuDSS: %s failed on the device (info %d)\n", what, dev_info);
        return INFO_SINGULAR;
    }
    return INFO_OK;
}

static int upload(cudss_factors_t *f, void *dev, const void *host, size_t nbytes) {
    const double t0 = wtime();
    const cudaError_t err = cudaMemcpy(dev, host, nbytes, cudaMemcpyHostToDevice);
    f->t_transfer += wtime() - t0;
    f->bytes_up += (double)nbytes;
    return cuda_error(f, err, "copy to the GPU");
}

static int download(cudss_factors_t *f, void *host, const void *dev, size_t nbytes) {
    const double t0 = wtime();
    const cudaError_t err = cudaMemcpy(host, dev, nbytes, cudaMemcpyDeviceToHost);
    f->t_transfer += wtime() - t0;
    f->bytes_down += (double)nbytes;
    return cuda_error(f, err, "copy from the GPU");
}

static void free_rhs(cudss_factors_t *f) {
    if ( f->x ) cudssMatrixDestroy(f->x);
    if ( f->b ) cudssMatrixDestroy(f->b);
    if ( f->d_x ) cudaFree(f->d_x);
    if ( f->d_b ) cudaFree(f->d_b);
    f->x = NULL; f->b = NULL;
    f->d_x = NULL; f->d_b = NULL;
    f->nrhs = 0; f->nrhs_max = 0;
}

/* Free the analysis and everything that depends on the matrix pattern */
static void free_matrix(cudss_factors_t *f) {
    free_rhs(f);
    if ( f->x_ext ) cudssMatrixDestroy(f->x_ext);
    if ( f->b_ext ) cudssMatrixDestroy(f->b_ext);
    f->x_ext = NULL; f->b_ext = NULL;
    if ( f->A ) cudssMatrixDestroy(f->A);
    if ( f->data ) cudssDataDestroy(f->handle, f->data);
    if ( f->config ) cudssConfigDestroy(f->config);
    if ( f->d_vals ) cudaFree(f->d_vals);
    if ( f->d_lc ) cudaFree(f->d_lc);
    if ( f->d_kr ) cudaFree(f->d_kr);
    f->A = NULL; f->data = NULL; f->config = NULL;
    f->d_vals = NULL; f->d_lc = NULL; f->d_kr = NULL;
    f->n = 0; f->nnz = 0;
    f->factored = 0;
    f->lu_nnz = 0; f->mem_perm = 0; f->mem_peak = 0;
}

static void free_solver(cudss_factors_t *f) {
    if ( !f ) return;
    cudaSetDevice(f->device); /* The current device belongs to the calling thread */
    free_matrix(f);
    if ( f->handle ) cudssDestroy(f->handle);
    if ( f->stream ) cudaStreamDestroy(f->stream);
    free(f->row_scale);
    free(f->col_scale);
    free(f);
}

/* Create an empty solver on the GPU for this process (one of the GPUs of the node, in turn) */
static int create_solver(cudss_factors_t **out, int node_rank, int single) {
    int ndev = 0;
    const cudaError_t err = cudaGetDeviceCount(&ndev);
    if ( err != cudaSuccess || ndev < 1 ) {
        fprintf(stderr, "cuDSS: no usable NVIDIA GPU: %s\n",
                ( err != cudaSuccess ) ? cudaGetErrorString(err) : "none found");
        return INFO_NO_GPU;
    }
    cudss_factors_t *f = (cudss_factors_t *)calloc(1, sizeof(cudss_factors_t));
    if ( !f ) return INFO_FAILED;
    *out = f;
    f->single = single;
    f->device = ( node_rank > 0 ) ? node_rank % ndev : 0;
    TRY( cuda_error(f, cudaSetDevice(f->device), "GPU selection") );
    TRY( cuda_error(f, cudaStreamCreate(&f->stream), "stream creation") );
    TRY( cudss_error(f, cudssCreate(&f->handle), "setup") );
    return cudss_error(f, cudssSetStream(f->handle, f->stream), "setup");
}

/* Make room for `nrhs` right hand sides, and describe them to cuDSS */
static int setup_rhs(cudss_factors_t *f, int nrhs) {
    const cudaDataType_t vtype = f->single ? CUDA_R_32F : CUDA_R_64F;
    if ( nrhs == f->nrhs ) return INFO_OK;
    if ( nrhs > f->nrhs_max ) {
        const size_t nbytes = (size_t)f->n*(size_t)nrhs*value_size(f);
        free_rhs(f);
        TRY( cuda_error(f, cudaMalloc(&f->d_b, nbytes), "allocation of right hand sides") );
        TRY( cuda_error(f, cudaMalloc(&f->d_x, nbytes), "allocation of the solution") );
        f->nrhs_max = nrhs;
    } else {
        if ( f->x ) cudssMatrixDestroy(f->x);
        if ( f->b ) cudssMatrixDestroy(f->b);
        f->x = NULL; f->b = NULL;
    }
    f->nrhs = 0;
    TRY( cudss_error(f, cudssMatrixCreateDn(&f->b, f->n, nrhs, f->n, f->d_b, vtype,
                                            CUDSS_LAYOUT_COL_MAJOR), "setup of right hand sides") );
    TRY( cudss_error(f, cudssMatrixCreateDn(&f->x, f->n, nrhs, f->n, f->d_x, vtype,
                                            CUDSS_LAYOUT_COL_MAJOR), "setup of the solution") );
    f->nrhs = nrhs;
    return INFO_OK;
}

/* Power of 2 that scales `val` to between 0.5 and 1, so that scaling does not round */
static double scale_factor(double val) {
    int iexp = 0;
    if ( val == 0.0 || !isfinite(val) ) return 1.0;
    frexp(val, &iexp);
    return ldexp(1.0, -iexp);
}

/*
* Scale the largest entry of each row, and then of each column, to between 0.5 and 1.
* Returns a scaled copy of the values, to be freed by the caller
*/
static int scale_matrix(cudss_factors_t *f, int n, int nnz, const void *values, const int *colind,
                        const int *rowptr, void **scaled) {
    const double *vals_d = (const double *)values;
    const float *vals_s = (const float *)values;
    double amax = 0.0;
    int nfail = 0;
    double *rs = (double *)realloc(f->row_scale, (size_t)n*sizeof(double));
    if ( rs ) f->row_scale = rs;
    double *cs = (double *)realloc(f->col_scale, (size_t)n*sizeof(double));
    if ( cs ) f->col_scale = cs;
    *scaled = malloc((size_t)nnz*value_size(f));
    if ( !rs || !cs || !*scaled ) {
        fprintf(stderr, "cuDSS: not enough memory on the host\n");
        return INFO_FAILED;
    }
    #pragma omp parallel for reduction(max:amax)
    for (int i = 0; i < n; ++i) {
        double rmax = 0.0;
        for (int j = rowptr[i] - 1; j < rowptr[i+1] - 1; ++j) {
            const double val = fabs(f->single ? (double)vals_s[j] : vals_d[j]);
            if ( val > rmax ) rmax = val;
        }
        rs[i] = scale_factor(rmax);
        if ( rmax > amax ) amax = rmax;
    }
    if ( amax == 0.0 ) {
        fprintf(stderr, "cuDSS: all matrix values are zero\n");
        return INFO_SINGULAR;
    }
    for (int i = 0; i < n; ++i) cs[i] = 0.0;
    #pragma omp parallel reduction(+:nfail)
    {
        double *cmax = (double *)calloc((size_t)n, sizeof(double)); /* Of the rows of this thread */
        if ( !cmax ) nfail++;
        #pragma omp for
        for (int i = 0; i < n; ++i) {
            if ( !cmax ) continue;
            for (int j = rowptr[i] - 1; j < rowptr[i+1] - 1; ++j) {
                const double val = rs[i]*fabs(f->single ? (double)vals_s[j] : vals_d[j]);
                if ( val > cmax[colind[j]-1] ) cmax[colind[j]-1] = val;
            }
        }
        #pragma omp critical (oft_cudss_scale)
        for (int i = 0; i < n; ++i) if ( cmax && cmax[i] > cs[i] ) cs[i] = cmax[i];
        free(cmax);
    }
    if ( nfail > 0 ) {
        fprintf(stderr, "cuDSS: not enough memory on the host\n");
        return INFO_FAILED;
    }
    for (int i = 0; i < n; ++i) cs[i] = scale_factor(cs[i]);
    #pragma omp parallel for
    for (int i = 0; i < n; ++i) {
        for (int j = rowptr[i] - 1; j < rowptr[i+1] - 1; ++j) {
            const double fac = rs[i]*cs[colind[j]-1];
            if ( f->single ) ((float *)*scaled)[j] = (float)(fac*vals_s[j]);
            else ((double *)*scaled)[j] = fac*vals_d[j];
        }
    }
    return INFO_OK;
}

/* Multiply the columns of `b` by the factors `scale` */
static void scale_rhs(const cudss_factors_t *f, int nrhs, const double *scale, void *b) {
    for (int k = 0; k < nrhs; ++k) {
        const size_t i0 = (size_t)k*(size_t)f->n;
        for (int i = 0; i < f->n; ++i) {
            if ( f->single ) ((float *)b)[i0+i] = (float)(scale[i]*((float *)b)[i0+i]);
            else ((double *)b)[i0+i] *= scale[i];
        }
    }
}

/* Send a new (scaled) matrix to the device and analyze it. The values are used by the matching */
static int analyze(cudss_factors_t *f, int n, int nnz, const void *values, const int *colind,
                   const int *rowptr, int matching) {
    const cudaDataType_t vtype = f->single ? CUDA_R_32F : CUDA_R_64F;
    const cudssMatchingAlg_t alg = matching ? CUDSS_MATCHING_ALG_MAX_DIAG_PRODUCT : CUDSS_MATCHING_ALG_NONE;
    const double eps = f->single ? PIVOT_EPS_S : PIVOT_EPS_D;
    int64_t mem[16] = {0};
    size_t nwritten = 0;
    double t0;
    free_matrix(f);
    f->n = n;
    f->nnz = nnz;
    f->matching = matching;
    TRY( cuda_error(f, cudaMalloc(&f->d_kr, ((size_t)n + 1)*sizeof(int)), "allocation of the matrix") );
    TRY( cuda_error(f, cudaMalloc(&f->d_lc, (size_t)nnz*sizeof(int)), "allocation of the matrix") );
    TRY( cuda_error(f, cudaMalloc(&f->d_vals, (size_t)nnz*value_size(f)), "allocation of the matrix") );
    TRY( upload(f, f->d_kr, rowptr, ((size_t)n + 1)*sizeof(int)) );
    TRY( upload(f, f->d_lc, colind, (size_t)nnz*sizeof(int)) );
    TRY( upload(f, f->d_vals, values, (size_t)nnz*value_size(f)) );
    TRY( cudss_error(f, cudssConfigCreate(&f->config), "setup") );
    TRY( cudss_error(f, cudssDataCreate(f->handle, &f->data), "setup") );
    /* Separate row ends are not supported (NULL: rows are contiguous) */
    TRY( cudss_error(f, cudssMatrixCreateCsr(&f->A, n, n, nnz, f->d_kr, NULL, f->d_lc, f->d_vals,
                                             CUDA_R_32I, CUDA_R_32I, vtype, CUDSS_MTYPE_GENERAL,
                                             CUDSS_MVIEW_FULL, CUDSS_BASE_ONE), "matrix setup") );
    TRY( cudss_error(f, cudssConfigSet(f->config, CUDSS_CONFIG_MATCHING_ALG, &alg, sizeof(alg)),
                     "matching option") );
    TRY( cudss_error(f, cudssConfigSet(f->config, CUDSS_CONFIG_PIVOT_EPSILON, &eps, sizeof(eps)),
                     "pivot option") );
    TRY( setup_rhs(f, 1) );
    t0 = wtime();
    TRY( run_phase(f, CUDSS_PHASE_ANALYSIS, f->x, f->b, "analysis") );
    f->t_analysis += wtime() - t0;
    f->nanalysis++;
    /* Used for messages and statistics only, so failures are not errors */
    if ( cudssDataGet(f->handle, f->data, CUDSS_DATA_MEMORY_ESTIMATES, mem, sizeof(mem), &nwritten)
         == CUDSS_STATUS_SUCCESS ) {
        f->mem_perm = mem[0];
        f->mem_peak = mem[1];
    }
    if ( cudssDataGet(f->handle, f->data, CUDSS_DATA_LU_NNZ, &f->lu_nnz, sizeof(f->lu_nnz), &nwritten)
         != CUDSS_STATUS_SUCCESS ) f->lu_nnz = 0;
    return INFO_OK;
}

/* Solve with vectors on the device (without scaling) */
static int solve_dev(cudss_factors_t *f, cudssMatrix_t x, cudssMatrix_t b, int refine) {
    const int nsteps = ( !f->single && ( refine || f->nperturbed > 0 ) ) ? REFINE_STEPS : 0;
    double t0;
    TRY( cudss_error(f, cudssConfigSet(f->config, CUDSS_CONFIG_IR_N_STEPS, &nsteps, sizeof(nsteps)),
                     "refinement option") );
    t0 = wtime();
    TRY( run_phase(f, CUDSS_PHASE_SOLVE, x, b, "solve") );
    f->t_solve += wtime() - t0;
    f->nsolve++;
    return INFO_OK;
}

/* Describe a vector that belongs to the caller to cuDSS */
static int setup_ext(cudss_factors_t *f, cudssMatrix_t *mat, void *vals) {
    const cudaDataType_t vtype = f->single ? CUDA_R_32F : CUDA_R_64F;
    if ( *mat ) return cudss_error(f, cudssMatrixSetValues(*mat, vals), "setup of a vector");
    return cudss_error(f, cudssMatrixCreateDn(mat, f->n, 1, f->n, vals, vtype, CUDSS_LAYOUT_COL_MAJOR),
                       "setup of a vector");
}

/* Solve for a right hand side of the caller on the device */
static int solve_ext(cudss_factors_t *f, void *b, void *x, int refine) {
    TRY( cuda_error(f, cudaSetDevice(f->device), "GPU selection") );
    TRY( setup_ext(f, &f->b_ext, b) );
    TRY( setup_ext(f, &f->x_ext, x) );
    return solve_dev(f, f->x_ext, f->b_ext, refine);
}

/* Solve for the right hand sides on the host, in place */
static int solve(cudss_factors_t *f, int nrhs, void *b, int refine) {
    const size_t nbytes = (size_t)f->n*(size_t)nrhs*value_size(f);
    TRY( setup_rhs(f, nrhs) );
    scale_rhs(f, nrhs, f->row_scale, b);
    TRY( upload(f, f->d_b, b, nbytes) );
    TRY( solve_dev(f, f->x, f->b, refine) );
    TRY( download(f, b, f->d_x, nbytes) );
    scale_rhs(f, nrhs, f->col_scale, b);
    return INFO_OK;
}

/* Factor the (scaled) matrix, which is on the device already after an analysis */
static int factor(cudss_factors_t *f, const void *values, int refactor) {
    double t0;
    size_t nwritten = 0;
    f->factored = 0;
    if ( refactor ) TRY( upload(f, f->d_vals, values, (size_t)f->nnz*value_size(f)) );
    t0 = wtime();
    TRY( run_phase(f, refactor ? CUDSS_PHASE_REFACTORIZATION : CUDSS_PHASE_FACTORIZATION, f->x, f->b,
                      "factorization") );
    f->t_factor += wtime() - t0;
    f->nfactor++;
    TRY( cudss_error(f, cudssDataGet(f->handle, f->data, CUDSS_DATA_NPIVOTS, &f->nperturbed,
                                     sizeof(f->nperturbed), &nwritten), "pivot query") );
    f->factored = 1;
    return INFO_OK;
}

/* Analyze (if needed) and factor new values */
static int setup_factors(cudss_factors_t *f, int refactor, int n, int nnz, const void *values,
                         const int *colind, const int *rowptr, int row_perm) {
    if ( !refactor || row_perm != f->row_perm ) {
        refactor = 0;
        f->row_perm = row_perm;
        TRY( analyze(f, n, nnz, values, colind, rowptr, 0) );
    }
    TRY( factor(f, values, refactor) );
    /* An existing matching is only replaced if it has become worse since it was computed, as some
       pivots may be too small with any matching */
    if ( row_perm && f->nperturbed > ( f->matching ? f->nperturbed_new : 0 ) ) {
        TRY( analyze(f, n, nnz, values, colind, rowptr, 1) );
        TRY( factor(f, values, 0) );
        f->nperturbed_new = f->nperturbed;
    }
    return INFO_OK;
}

static int cudss_call(int iopt, int single, int n, int nnz, int nrhs, const void *values, const int *colind,
                      const int *rowptr, void *b, int ldb, cudss_factors_t **f_factors, int refine,
                      int row_perm, int node_rank) {
    cudss_factors_t *f = *f_factors;
    if ( iopt == 4 ) {
        free_solver(f);
        *f_factors = NULL;
        return INFO_OK;
    }
    if ( iopt == 1 || iopt == 3 ) {
        int ierr = INFO_OK;
        if ( !f ) {
            if ( iopt == 3 ) return INFO_BAD_CALL;
            ierr = create_solver(f_factors, node_rank, single);
            f = *f_factors;
        } else {
            if ( single != f->single ) return INFO_BAD_CALL;
            ierr = cuda_error(f, cudaSetDevice(f->device), "GPU selection");
        }
        if ( ierr == INFO_OK && iopt == 3 && ( !f->data || n != f->n || nnz != f->nnz ) ) ierr = INFO_BAD_CALL;
        if ( ierr == INFO_OK ) {
            void *scaled = NULL;
            ierr = scale_matrix(f, n, nnz, values, colind, rowptr, &scaled);
            if ( ierr == INFO_OK ) ierr = setup_factors(f, iopt == 3, n, nnz, scaled, colind, rowptr, row_perm);
            free(scaled);
        }
        if ( ierr != INFO_OK ) {
            free_solver(f);
            *f_factors = NULL;
        }
        return ierr;
    }
    if ( iopt == 2 ) {
        if ( !f || !f->factored || n != f->n || nrhs < 1 || ldb != n || single != f->single ) return INFO_BAD_CALL;
        TRY( cuda_error(f, cudaSetDevice(f->device), "GPU selection") );
        TRY( solve(f, nrhs, b, refine) );
        for (size_t i = 0; i < (size_t)n*(size_t)nrhs; ++i) {
            if ( !isfinite( single ? (double)((float *)b)[i] : ((double *)b)[i] ) ) {
                fprintf(stderr, "cuDSS: solution is not finite (%d pivots replaced)\n", f->nperturbed);
                return INFO_SINGULAR;
            }
        }
        return INFO_OK;
    }
    return INFO_BAD_CALL;
}

/*
* Routines called from Fortran, in double (dgssv) and single precision (sgssv).
*
* iopt (input) int
*      Specifies the operation:
*      = 1, analyze and factor a matrix (new pattern)
*      = 2, solve with the existing factors
*      = 3, factor new values with the same pattern, reusing the analysis (and its
*           matching, if any) unless `row_perm` has changed or more pivots have to be
*           replaced than before
*      = 4, free all storage
*
* values, colind, rowptr (input)
*      Matrix in CSR format with 1-based indices (iopt = 1 or 3)
*
* b (input/output)
*      On input the right hand sides, on output the solutions (iopt = 2), with ldb = n
*
* f_factors (input/output)
*      Solver, created if NULL and iopt = 1. Freed if the factorization fails.
*
* refine (input) int
*      Perform iterative refinement? In double precision this is always done if pivots were
*      replaced. Ignored in single precision, where cuDSS would compute the residual in
*      single precision as well.
*
* row_perm (input) int
*      Permute large entries to the diagonal if pivots have to be replaced without this?
*
* node_rank (input) int
*      Rank of this process on its node, used to share out the GPUs
*
* info (output) int
*      0 if successful, otherwise one of the INFO_* values. Details are printed.
*/
void oft_cudss_dgssv_c(int iopt, int n, int nnz, int nrhs, double *values, int *colind, int *rowptr,
                       double *b, int ldb, cudss_factors_t **f_factors, int refine, int row_perm,
                       int node_rank, int *info) {
    #pragma omp critical (oft_cudss)
    *info = cudss_call(iopt, 0, n, nnz, nrhs, values, colind, rowptr, b, ldb, f_factors, refine, row_perm, node_rank);
}

void oft_cudss_sgssv_c(int iopt, int n, int nnz, int nrhs, float *values, int *colind, int *rowptr,
                       float *b, int ldb, cudss_factors_t **f_factors, int refine, int row_perm,
                       int node_rank, int *info) {
    #pragma omp critical (oft_cudss)
    *info = cudss_call(iopt, 1, n, nnz, nrhs, values, colind, rowptr, b, ldb, f_factors, refine, row_perm, node_rank);
}

/* Factors by which rows and columns of the last factored matrix were multiplied [n] */
void oft_cudss_scales_c(const cudss_factors_t *f, double *row_scale, double *col_scale) {
    if ( !f || !f->row_scale || !f->col_scale ) return;
    for (int i = 0; i < f->n; ++i) {
        row_scale[i] = f->row_scale[i];
        col_scale[i] = f->col_scale[i];
    }
}

/*
* Solve for one right hand side with vectors on the device, which must be the GPU used by the
* solver. Work on the vectors must be finished. In contrast to the solves above, the caller has to
*   - multiply the right hand side by the row factors before, and the solution by the column
*     factors after the call (see `oft_cudss_scales_c`), and
*   - check that the solution is finite.
*
* single (input) int
*      Precision of the vectors, must be that of the factors
*
* b, x (input)
*      Device addresses of the right hand side (not changed) and of the solution [n]
*/
void oft_cudss_solve_dev_c(cudss_factors_t *f, int single, int n, void *b, void *x, int refine, int *info) {
    #pragma omp critical (oft_cudss)
    {
        if ( !f || !f->factored || n != f->n || single != f->single ) *info = INFO_BAD_CALL;
        else *info = solve_ext(f, b, x, refine);
    }
}

/*
* Totals for a solver since it was created (see `cudss_stats` in oft_lu.F90 for the order).
* Transfer times are not included in the times of the phases.
*/
void oft_cudss_stats_c(const cudss_factors_t *f, double stats[NSTATS]) {
    for (int i = 0; i < NSTATS; ++i) stats[i] = 0.0;
    if ( !f ) return;
    stats[0] = (double)f->lu_nnz;
    stats[1] = (double)f->mem_perm + bridge_bytes(f);
    stats[2] = (double)f->mem_peak + bridge_bytes(f);
    stats[3] = (double)f->nperturbed;
    stats[4] = (double)f->nanalysis;
    stats[5] = (double)f->nfactor;
    stats[6] = (double)f->nsolve;
    stats[7] = f->t_analysis;
    stats[8] = f->t_factor;
    stats[9] = f->t_solve;
    stats[10] = f->t_transfer;
    stats[11] = f->bytes_up + f->bytes_down;
}
#endif
