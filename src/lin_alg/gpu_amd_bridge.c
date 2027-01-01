/*-----------------------------------------------------------------------------
* Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
*
* SPDX-License-Identifier: LGPL-3.0-only
*------------------------------------------------------------------------------
* AMD library interface for GPU offload: sparse products (rocSPARSE), dense products (rocBLAS)
* and dense factorizations (rocSOLVER). Provides the same functions as gpu_nvidia_bridge.c. Fortran
* interfaces are in gpu_lib.F90, which is the only caller, apart from the functions at the end for
* STRUMPACK (strumpack_bridge.cxx).
*
* All arrays are device addresses, unless noted. Every function waits for completion before
* returning. Calls are serialized by the caller, as they share one set of library handles.
*----------------------------------------------------------------------------*/
#if defined(OFT_GPU_AMD)
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <hip/hip_runtime_api.h>
#include <rocsparse/rocsparse.h>
#include <rocblas/rocblas.h>
#include <rocsolver/rocsolver.h>

/* Return values, translated to messages by `gpu_lib_error` in gpu_lib.F90 */
#define INFO_OK 0
#define INFO_NO_MEMORY 2
#define INFO_SINGULAR 3
#define INFO_FAILED 4

#define TRY(call) do { const int ierr_ = (call); if ( ierr_ != INFO_OK ) return ierr_; } while (0)

static int lib_device = -1; /* Device of the handles below */
static rocsparse_handle h_sparse = NULL;
static rocblas_handle h_blas = NULL;

static int hip_error(hipError_t err, const char *what) {
    size_t avail = 0, total = 0;
    if ( err == hipSuccess ) return INFO_OK;
    fprintf(stderr, "GPU library: %s failed: %s\n", what, hipGetErrorString(err));
    if ( err != hipErrorOutOfMemory ) return INFO_FAILED;
    if ( hipMemGetInfo(&avail, &total) == hipSuccess ) {
        fprintf(stderr, "GPU library: %.2f GB free of %.2f GB\n", 1.e-9*(double)avail, 1.e-9*(double)total);
    }
    return INFO_NO_MEMORY;
}

static int sparse_error(rocsparse_status err, const char *what) {
    if ( err == rocsparse_status_success ) return INFO_OK;
    fprintf(stderr, "rocSPARSE: %s failed: %s\n", what, rocsparse_get_status_description(err));
    return err == rocsparse_status_memory_error ? INFO_NO_MEMORY : INFO_FAILED;
}

static int blas_error(rocblas_status err, const char *what) {
    if ( err == rocblas_status_success ) return INFO_OK;
    fprintf(stderr, "rocBLAS: %s failed: %s\n", what, rocblas_status_to_string(err));
    return err == rocblas_status_memory_error ? INFO_NO_MEMORY : INFO_FAILED;
}

/* Wait for all library calls, which use the default stream of the device */
static int finish(const char *what) {
    return hip_error(hipStreamSynchronize(0), what);
}

/* Select the device (each thread has its own setting). Library handles belong to one device */
static int setup(int device) {
    if ( lib_device >= 0 && device != lib_device ) {
        fprintf(stderr, "GPU library: called for GPU %d after GPU %d\n", device, lib_device);
        return INFO_FAILED;
    }
    TRY( hip_error(hipSetDevice(device), "device selection") );
    lib_device = device;
    return INFO_OK;
}

/*-----------------------------------------------------------------------------
* Sparse products
*----------------------------------------------------------------------------*/

/* Matrix, analysis and work space for products with vectors of one type */
typedef struct {
    int ready;               /* Analysis done? */
    rocsparse_const_spmat_descr A;
    rocsparse_spmv_descr descr;
    void *buffer;            /* Work space of products */
    size_t nbytes;           /* Size of `buffer` */
} csr_op_t;

typedef struct {
    int nr, nc, nnz;
    int cmplx;               /* Complex matrix values? */
    const int *kr, *lc;
    const void *vals;
    csr_op_t op[2];          /* For real and complex vectors */
} csr_plan_t;

/* Create a plan for products with one CSR matrix (1-based indices). The device arrays must stay
*  in place while the plan is used. Values may change, the structure may not */
int oft_gpu_csr_create_c(void **handle, int device, int nr, int nc, int nnz, int cmplx,
                         const int *kr, const int *lc, const void *vals) {
    csr_plan_t *p = NULL;
    *handle = NULL;
    TRY( setup(device) );
    if ( !h_sparse ) TRY( sparse_error(rocsparse_create_handle(&h_sparse), "setup") );
    p = (csr_plan_t *)calloc(1, sizeof(csr_plan_t));
    if ( !p ) return INFO_NO_MEMORY;
    p->nr = nr; p->nc = nc; p->nnz = nnz; p->cmplx = cmplx;
    p->kr = kr; p->lc = lc; p->vals = vals;
    *handle = p;
    return INFO_OK;
}

static void free_op(csr_op_t *op) {
    if ( op->descr ) rocsparse_destroy_spmv_descr(op->descr);
    if ( op->A ) rocsparse_destroy_spmat_descr(op->A);
    if ( op->buffer ) hipFree(op->buffer);
    *op = (csr_op_t){0};
}

/* Analyze the matrix for products with vectors of type `vtype` */
static int csr_analysis(const csr_plan_t *p, csr_op_t *op, rocsparse_datatype vtype,
                        rocsparse_const_dnvec_descr vx, rocsparse_dnvec_descr vy) {
    /* Not "csr_adaptive": with rocSPARSE 5.1 it sometimes gave wrong products (gfx1151, several processes on the GPU) */
    const rocsparse_spmv_alg alg = rocsparse_spmv_alg_csr_rowsplit;
    const rocsparse_operation trans = rocsparse_operation_none;
    const double done[2] = {1.0, 0.0}, dzero[2] = {0.0, 0.0};
    void *work = NULL;
    size_t nbytes = 0;
    int ierr;
    TRY( sparse_error(rocsparse_create_const_csr_descr(&op->A, p->nr, p->nc, p->nnz, p->kr, p->lc, p->vals,
        rocsparse_indextype_i32, rocsparse_indextype_i32, rocsparse_index_base_one,
        p->cmplx ? rocsparse_datatype_f64_c : rocsparse_datatype_f64_r), "matrix setup") );
    TRY( sparse_error(rocsparse_create_spmv_descr(&op->descr), "product setup") );
    TRY( sparse_error(rocsparse_spmv_set_input(h_sparse, op->descr, rocsparse_spmv_input_alg,
        &alg, sizeof(alg), NULL), "product setup") );
    TRY( sparse_error(rocsparse_spmv_set_input(h_sparse, op->descr, rocsparse_spmv_input_operation,
        &trans, sizeof(trans), NULL), "product setup") );
    TRY( sparse_error(rocsparse_spmv_set_input(h_sparse, op->descr, rocsparse_spmv_input_scalar_datatype,
        &vtype, sizeof(vtype), NULL), "product setup") );
    TRY( sparse_error(rocsparse_spmv_set_input(h_sparse, op->descr, rocsparse_spmv_input_compute_datatype,
        &vtype, sizeof(vtype), NULL), "product setup") );
    TRY( sparse_error(rocsparse_v2_spmv_buffer_size(h_sparse, op->descr, op->A, vx, vy,
        rocsparse_v2_spmv_stage_analysis, &nbytes, NULL), "work space query") );
    if ( nbytes > 0 ) TRY( hip_error(hipMalloc(&work, nbytes), "work space allocation") );
    ierr = sparse_error(rocsparse_v2_spmv(h_sparse, op->descr, done, op->A, vx, dzero, vy,
        rocsparse_v2_spmv_stage_analysis, nbytes, work, NULL), "analysis");
    if ( !ierr ) ierr = finish("analysis");
    if ( work ) hipFree(work);
    TRY( ierr );
    TRY( sparse_error(rocsparse_v2_spmv_buffer_size(h_sparse, op->descr, op->A, vx, vy,
        rocsparse_v2_spmv_stage_compute, &op->nbytes, NULL), "work space query") );
    if ( op->nbytes > 0 ) TRY( hip_error(hipMalloc(&op->buffer, op->nbytes), "work space allocation") );
    op->ready = 1;
    return INFO_OK;
}

/* Product y = A*x. `cmplx_vec` selects complex vectors, required for complex matrices. The
*  analysis is done by the first product for each vector type */
int oft_gpu_csr_apply_c(void *handle, int device, int cmplx_vec, const void *x, void *y) {
    csr_plan_t *p = (csr_plan_t *)handle;
    csr_op_t *op = &p->op[cmplx_vec ? 1 : 0];
    const rocsparse_datatype vtype = cmplx_vec ? rocsparse_datatype_f64_c : rocsparse_datatype_f64_r;
    const double done[2] = {1.0, 0.0}, dzero[2] = {0.0, 0.0};
    rocsparse_const_dnvec_descr vx = NULL;
    rocsparse_dnvec_descr vy = NULL;
    int ierr;
    TRY( setup(device) );
    ierr = sparse_error(rocsparse_create_const_dnvec_descr(&vx, p->nc, x, vtype), "source vector setup");
    if ( !ierr ) ierr = sparse_error(rocsparse_create_dnvec_descr(&vy, p->nr, y, vtype), "result vector setup");
    if ( !ierr && !op->ready ) {
        ierr = csr_analysis(p, op, vtype, vx, vy);
        if ( ierr ) free_op(op);
    }
    if ( !ierr ) ierr = sparse_error(rocsparse_v2_spmv(h_sparse, op->descr, done, op->A, vx, dzero, vy,
        rocsparse_v2_spmv_stage_compute, op->nbytes, op->buffer, NULL), "product");
    if ( !ierr ) ierr = finish("sparse product");
    if ( vx ) rocsparse_destroy_dnvec_descr(vx);
    if ( vy ) rocsparse_destroy_dnvec_descr(vy);
    return ierr;
}

/* Free a plan. Call before the device arrays of the matrix are freed */
void oft_gpu_csr_free_c(void **handle) {
    csr_plan_t *p = (csr_plan_t *)*handle;
    if ( !p ) return;
    (void)setup(lib_device);
    free_op(&p->op[0]);
    free_op(&p->op[1]);
    free(p);
    *handle = NULL;
}

/*-----------------------------------------------------------------------------
* Dense products
*----------------------------------------------------------------------------*/

static int setup_blas(int device) {
    TRY( setup(device) );
    if ( !h_blas ) TRY( blas_error(rocblas_create_handle(&h_blas), "setup") );
    return INFO_OK;
}

/* Product C = op(A)*op(B), where C is m by n and the other dimension of op(A) and op(B) is k */
static int gemm(int cmplx, int transa, int transb, int m, int n, int k, const void *a, int lda,
                const void *b, int ldb, void *c, int ldc) {
    const rocblas_operation opa = transa ? rocblas_operation_transpose : rocblas_operation_none;
    const rocblas_operation opb = transb ? rocblas_operation_transpose : rocblas_operation_none;
    const int rows = transa ? k : m, cols = transa ? m : k;
    const double rone = 1.0, rzero = 0.0;
    const rocblas_double_complex cone = {1.0, 0.0}, czero = {0.0, 0.0};
    if ( n == 1 && !transb ) {
        if ( cmplx ) return blas_error(rocblas_zgemv(h_blas, opa, rows, cols, &cone, a, lda, b, 1, &czero, c, 1), "zgemv");
        return blas_error(rocblas_dgemv(h_blas, opa, rows, cols, &rone, a, lda, b, 1, &rzero, c, 1), "dgemv");
    }
    if ( cmplx ) return blas_error(rocblas_zgemm(h_blas, opa, opb, m, n, k, &cone, a, lda, b, ldb, &czero, c, ldc), "zgemm");
    return blas_error(rocblas_dgemm(h_blas, opa, opb, m, n, k, &rone, a, lda, b, ldb, &rzero, c, ldc), "dgemm");
}

/* Products Y = A*X or Y = A^T*X of an nr by nc matrix with nrhs vectors. The result is complex if
*  the matrix (cmat) or the vectors (cvec) are. Complex values are pairs of real values, so most
*  mixed products are real products with other dimensions */
int oft_gpu_dense_mult_c(int device, int cmat, int cvec, int trans, int nr, int nc, int nrhs,
                         const void *a, const void *x, void *y) {
    const int nx = trans ? nr : nc, ny = trans ? nc : nr;
    int i, ierr = INFO_OK;
    TRY( setup_blas(device) );
    if ( cmat == cvec ) {
        ierr = gemm(cmat, trans, 0, ny, nrhs, nx, a, nr, x, nx, y, ny);
    } else if ( cvec ) {
        /* Each vector is a real 2 by nx matrix, Y^T = X^T*op(A)^T */
        for ( i = 0; i < nrhs && !ierr; i++ )
            ierr = gemm(0, 0, !trans, 2, ny, nx, (const double *)x + 2*(size_t)nx*i, 2, a, nr,
                        (double *)y + 2*(size_t)ny*i, 2);
    } else if ( !trans ) {
        /* The matrix is a real 2*nr by nc matrix */
        ierr = gemm(0, 0, 0, 2*nr, nrhs, nc, a, 2*nr, x, nc, y, 2*nr);
    } else {
        /* Use complex copies of the vectors */
        void *xc = NULL;
        const size_t nbytes = 2*sizeof(double)*(size_t)nx*(size_t)nrhs;
        TRY( hip_error(hipMalloc(&xc, nbytes), "work space allocation") );
        ierr = hip_error(hipMemset(xc, 0, nbytes), "work space setup");
        for ( i = 0; i < nrhs && !ierr; i++ )
            ierr = blas_error(rocblas_dcopy(h_blas, nx, (const double *)x + (size_t)nx*i, 1,
                (double *)xc + 2*(size_t)nx*i, 2), "dcopy");
        if ( !ierr ) ierr = gemm(1, 1, 0, ny, nrhs, nx, a, nr, xc, nx, y, ny);
        if ( !ierr ) ierr = finish("dense product");
        hipFree(xc);
        return ierr;
    }
    if ( !ierr ) ierr = finish("dense product");
    return ierr;
}

/*-----------------------------------------------------------------------------
* Dense factorizations (upper triangle for Cholesky)
*----------------------------------------------------------------------------*/

enum { FACTOR, SOLVE, INVERSE };

static size_t max_work = 0; /* Largest device work space used so far in bytes */

static int solver_error(rocblas_status err, const char *what) {
    if ( err == rocblas_status_success ) return INFO_OK;
    fprintf(stderr, "rocSOLVER: %s failed: %s\n", what, rocblas_status_to_string(err));
    return err == rocblas_status_memory_error ? INFO_NO_MEMORY : INFO_FAILED;
}

/* Call one rocSOLVER function, with LU factors if there are pivots, otherwise with Cholesky factors. The
*  inverse has no variant with 64-bit integers */
static rocblas_status solver_call(rocblas_handle h, int op, int cmplx, int n, int nrhs, void *a, int64_t *ipiv,
                                  void *b, int64_t *info) {
    const rocblas_fill uplo = rocblas_fill_upper;
    const rocblas_operation trans = rocblas_operation_none;
    if ( op == FACTOR && ipiv )
        return cmplx ? rocsolver_zgetrf_64(h, n, n, a, n, ipiv, info) : rocsolver_dgetrf_64(h, n, n, a, n, ipiv, info);
    if ( op == FACTOR )
        return cmplx ? rocsolver_zpotrf_64(h, uplo, n, a, n, info) : rocsolver_dpotrf_64(h, uplo, n, a, n, info);
    if ( op == SOLVE && ipiv )
        return cmplx ? rocsolver_zgetrs_64(h, trans, n, nrhs, a, n, ipiv, b, n)
                     : rocsolver_dgetrs_64(h, trans, n, nrhs, a, n, ipiv, b, n);
    if ( op == SOLVE )
        return cmplx ? rocsolver_zpotrs_64(h, uplo, n, nrhs, a, n, b, n) : rocsolver_dpotrs_64(h, uplo, n, nrhs, a, n, b, n);
    return cmplx ? rocsolver_zpotri(h, uplo, n, a, n, (rocblas_int *)info)
                 : rocsolver_dpotri(h, uplo, n, a, n, (rocblas_int *)info);
}

/* Run one rocSOLVER function and wait for completion. Uses a separate library handle with its own work space, as
*  this can be as large as the matrix and handles keep it otherwise */
static int solver_run(int device, int op, int cmplx, int n, int nrhs, void *a, int64_t *ipiv, void *b,
                      const char *what) {
    const size_t offset = 256; /* Space for the return value at the start of the work space */
    rocblas_handle h = NULL;
    rocblas_status err;
    size_t nbytes = 0;
    char *work = NULL;
    int64_t info = 0; /* The inverse only sets the lower half, which comes first */
    int ierr;
    TRY( setup(device) );
    TRY( solver_error(rocblas_create_handle(&h), "setup") );
    ierr = solver_error(rocblas_start_device_memory_size_query(h), what);
    if ( !ierr ) {
        err = solver_call(h, op, cmplx, n, nrhs, a, ipiv, b, (int64_t *)a);
        if ( err == rocblas_status_size_increased || err == rocblas_status_size_unchanged ) err = rocblas_status_success;
        ierr = solver_error(err, what);
    }
    if ( !ierr ) ierr = solver_error(rocblas_stop_device_memory_size_query(h, &nbytes), what);
    if ( !ierr ) ierr = hip_error(hipMalloc((void **)&work, nbytes + offset), "work space allocation");
    if ( !ierr && nbytes + offset > max_work ) max_work = nbytes + offset;
    if ( !ierr ) ierr = hip_error(hipMemset(work, 0, offset), "work space setup");
    if ( !ierr && nbytes > 0 ) ierr = solver_error(rocblas_set_workspace(h, work + offset, nbytes), "work space setup");
    if ( !ierr ) ierr = solver_error(solver_call(h, op, cmplx, n, nrhs, a, ipiv, b, (int64_t *)work), what);
    if ( !ierr ) ierr = finish(what);
    if ( !ierr ) ierr = hip_error(hipMemcpy(&info, work, sizeof(info), hipMemcpyDeviceToHost), what);
    rocblas_destroy_handle(h);
    if ( work ) hipFree(work);
    if ( ierr ) return ierr;
    return info > 0 ? INFO_SINGULAR : INFO_OK;
}

/* Factor an n by n matrix in place, with LU if there are pivots, otherwise with Cholesky */
int oft_gpu_factor_c(int device, int cmplx, int n, void *a, int64_t *ipiv) {
    return solver_run(device, FACTOR, cmplx, n, 0, a, ipiv, NULL, ipiv ? "LU factorization" : "Cholesky factorization");
}

/* Solve A*X = B in place with factors from oft_gpu_factor_c */
int oft_gpu_solve_c(int device, int cmplx, int n, int nrhs, const void *a, const int64_t *ipiv, void *b) {
    return solver_run(device, SOLVE, cmplx, n, nrhs, (void *)a, (int64_t *)ipiv, b, ipiv ? "LU solve" : "Cholesky solve");
}

/* Replace a Cholesky factor by the upper triangle of the inverse */
int oft_gpu_chol_inverse_c(int device, int cmplx, int n, void *a) {
    return solver_run(device, INVERSE, cmplx, n, 0, a, NULL, NULL, "inverse from Cholesky factor");
}

/* Largest device work space used by the functions above in bytes */
int64_t oft_gpu_max_work_c(void) {
    return (int64_t)max_work;
}

/* Memory available to new host allocations in bytes if the GPU uses the same memory (-1 if it has its own) */
int64_t oft_gpu_shared_free_c(int device) {
    int integrated = 0;
    int64_t avail = -1;
    char line[256];
    unsigned long long kbytes;
    FILE *fid;
    if ( hipDeviceGetAttribute(&integrated, hipDeviceAttributeIntegrated, device) != hipSuccess || !integrated ) return -1;
    fid = fopen("/proc/meminfo", "r");
    while ( fid && fgets(line, sizeof(line), fid) ) {
        if ( sscanf(line, "MemAvailable: %llu kB", &kbytes) != 1 ) continue;
        avail = 1024*(int64_t)kbytes;
        break;
    }
    if ( fid ) fclose(fid);
    return avail;
}

/* Free device memory in bytes (-1 if unknown). HIP does not consider host use of memory shared with the
*  GPU, so what is available to the host is also a limit */
int64_t oft_gpu_free_memory_c(int device) {
    size_t avail = 0, total = 0;
    int64_t shared;
    if ( setup(device) != INFO_OK ) return -1;
    if ( hip_error(hipMemGetInfo(&avail, &total), "memory query") != INFO_OK ) return -1;
    shared = oft_gpu_shared_free_c(device);
    if ( shared >= 0 && (size_t)shared < avail ) avail = shared;
    return (int64_t)avail;
}

/* Select the device for other libraries, which may call HIP from all OpenMP threads */
int oft_gpu_select_c(int device) {
    int nerr = 0;
    TRY( hip_error(hipSetDevice(device), "device selection") );
#pragma omp parallel reduction(+:nerr)
    nerr += (hipSetDevice(device) != hipSuccess);
    return nerr ? INFO_FAILED : INFO_OK;
}
#endif
