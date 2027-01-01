/*-----------------------------------------------------------------------------
* Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
*
* SPDX-License-Identifier: LGPL-3.0-only
*------------------------------------------------------------------------------
* NVIDIA library interface for GPU offload: sparse products (cuSPARSE), dense products
* (cuBLAS) and dense factorizations (cuSOLVER). Fortran interfaces are in gpu_lib.F90, which is the only caller.
*
* All arrays are device addresses, unless noted. Every function waits for completion before
* returning. Calls are serialized by the caller, as they share one set of library handles.
*----------------------------------------------------------------------------*/
#if defined(OFT_GPU_NVIDIA)
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <cuda_runtime.h>
#include <cusparse.h>
#include <cublas_v2.h>
#include <cusolverDn.h>

/* Return values, translated to messages by `gpu_lib_error` in gpu_lib.F90 */
#define INFO_OK 0
#define INFO_NO_MEMORY 2
#define INFO_SINGULAR 3
#define INFO_FAILED 4

#define TRY(call) do { const int ierr_ = (call); if ( ierr_ != INFO_OK ) return ierr_; } while (0)

static int lib_device = -1; /* Device of the handles below */
static cusparseHandle_t h_sparse = NULL;
static cublasHandle_t h_blas = NULL;
static cusolverDnHandle_t h_dn = NULL;
static cusolverDnParams_t h_dn_params = NULL;

static int cuda_error(cudaError_t err, const char *what) {
    size_t avail = 0, total = 0;
    if ( err == cudaSuccess ) return INFO_OK;
    fprintf(stderr, "GPU library: %s failed: %s\n", what, cudaGetErrorString(err));
    if ( err != cudaErrorMemoryAllocation ) return INFO_FAILED;
    if ( cudaMemGetInfo(&avail, &total) == cudaSuccess ) {
        fprintf(stderr, "GPU library: %.2f GB free of %.2f GB\n", 1.e-9*(double)avail, 1.e-9*(double)total);
    }
    return INFO_NO_MEMORY;
}

static int sparse_error(cusparseStatus_t err, const char *what) {
    if ( err == CUSPARSE_STATUS_SUCCESS ) return INFO_OK;
    fprintf(stderr, "cuSPARSE: %s failed: %s\n", what, cusparseGetErrorString(err));
    return err == CUSPARSE_STATUS_ALLOC_FAILED || err == CUSPARSE_STATUS_INSUFFICIENT_RESOURCES ?
        INFO_NO_MEMORY : INFO_FAILED;
}

static int blas_error(cublasStatus_t err, const char *what) {
    if ( err == CUBLAS_STATUS_SUCCESS ) return INFO_OK;
    fprintf(stderr, "cuBLAS: %s failed: %s\n", what, cublasGetStatusString(err));
    return err == CUBLAS_STATUS_ALLOC_FAILED ? INFO_NO_MEMORY : INFO_FAILED;
}

static int solver_error(cusolverStatus_t err, const char *what) {
    if ( err == CUSOLVER_STATUS_SUCCESS ) return INFO_OK;
    fprintf(stderr, "cuSOLVER: %s failed (status %d)\n", what, (int)err);
    return err == CUSOLVER_STATUS_ALLOC_FAILED ? INFO_NO_MEMORY : INFO_FAILED;
}

/* Wait for all library calls, which use the default stream of the device */
static int finish(const char *what) {
    return cuda_error(cudaStreamSynchronize(0), what);
}

/* Select the device (each thread has its own setting) and create the library handles */
static int setup(int device) {
    if ( lib_device >= 0 && device != lib_device ) {
        fprintf(stderr, "GPU library: called for GPU %d after GPU %d\n", device, lib_device);
        return INFO_FAILED;
    }
    TRY( cuda_error(cudaSetDevice(device), "device selection") );
    lib_device = device;
    return INFO_OK;
}

/*-----------------------------------------------------------------------------
* Sparse products
*----------------------------------------------------------------------------*/

/* Matrix and work space for products with vectors of one type */
typedef struct {
    int ready;               /* Analysis done? */
    cusparseSpMatDescr_t A;
    void *buffer;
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
    if ( !h_sparse ) TRY( sparse_error(cusparseCreate(&h_sparse), "setup") );
    p = (csr_plan_t *)calloc(1, sizeof(csr_plan_t));
    if ( !p ) return INFO_NO_MEMORY;
    p->nr = nr; p->nc = nc; p->nnz = nnz; p->cmplx = cmplx;
    p->kr = kr; p->lc = lc; p->vals = vals;
    *handle = p;
    return INFO_OK;
}

/* Product y = A*x. `cmplx_vec` selects complex vectors, required for complex matrices. The
*  analysis is done by the first product for each vector type */
int oft_gpu_csr_apply_c(void *handle, int device, int cmplx_vec, const void *x, void *y) {
    csr_plan_t *p = (csr_plan_t *)handle;
    csr_op_t *op = &p->op[cmplx_vec ? 1 : 0];
    const cudaDataType vtype = cmplx_vec ? CUDA_C_64F : CUDA_R_64F;
    const cusparseSpMVAlg_t alg = CUSPARSE_SPMV_ALG_DEFAULT;
    const double done[2] = {1.0, 0.0}, dzero[2] = {0.0, 0.0};
    cusparseConstDnVecDescr_t vx = NULL;
    cusparseDnVecDescr_t vy = NULL;
    size_t nbytes = 0;
    int ierr;
    TRY( setup(device) );
    ierr = sparse_error(cusparseCreateConstDnVec(&vx, p->nc, x, vtype), "source vector setup");
    if ( !ierr ) ierr = sparse_error(cusparseCreateDnVec(&vy, p->nr, y, vtype), "result vector setup");
    if ( !ierr && !op->ready ) {
        if ( !op->A ) ierr = sparse_error(cusparseCreateCsr(&op->A, p->nr, p->nc, p->nnz, (void *)p->kr,
            (void *)p->lc, (void *)p->vals, CUSPARSE_INDEX_32I, CUSPARSE_INDEX_32I, CUSPARSE_INDEX_BASE_ONE,
            p->cmplx ? CUDA_C_64F : CUDA_R_64F), "matrix setup");
        if ( !ierr ) ierr = sparse_error(cusparseSpMV_bufferSize(h_sparse, CUSPARSE_OPERATION_NON_TRANSPOSE,
            done, op->A, vx, dzero, vy, vtype, alg, &nbytes), "work space query");
        if ( !ierr && nbytes > 0 && !op->buffer )
            ierr = cuda_error(cudaMalloc(&op->buffer, nbytes), "work space allocation");
        if ( !ierr ) ierr = sparse_error(cusparseSpMV_preprocess(h_sparse, CUSPARSE_OPERATION_NON_TRANSPOSE,
            done, op->A, vx, dzero, vy, vtype, alg, op->buffer), "analysis");
        op->ready = !ierr;
    }
    if ( !ierr ) ierr = sparse_error(cusparseSpMV(h_sparse, CUSPARSE_OPERATION_NON_TRANSPOSE, done, op->A,
        vx, dzero, vy, vtype, alg, op->buffer), "product");
    if ( !ierr ) ierr = finish("sparse product");
    if ( vx ) cusparseDestroyDnVec(vx);
    if ( vy ) cusparseDestroyDnVec(vy);
    return ierr;
}

/* Free a plan. Call before the device arrays of the matrix are freed */
void oft_gpu_csr_free_c(void **handle) {
    csr_plan_t *p = (csr_plan_t *)*handle;
    int i;
    if ( !p ) return;
    (void)setup(lib_device);
    for ( i = 0; i < 2; i++ ) {
        if ( p->op[i].A ) cusparseDestroySpMat(p->op[i].A);
        if ( p->op[i].buffer ) cudaFree(p->op[i].buffer);
    }
    free(p);
    *handle = NULL;
}

/*-----------------------------------------------------------------------------
* Dense products
*----------------------------------------------------------------------------*/

static int setup_blas(int device) {
    TRY( setup(device) );
    if ( !h_blas ) TRY( blas_error(cublasCreate(&h_blas), "setup") );
    return INFO_OK;
}

/* Product C = op(A)*op(B), where C is m by n and the other dimension of op(A) and op(B) is k */
static int gemm(int cmplx, int transa, int transb, int m, int n, int k, const void *a, int lda,
                const void *b, int ldb, void *c, int ldc) {
    const cublasOperation_t opa = transa ? CUBLAS_OP_T : CUBLAS_OP_N, opb = transb ? CUBLAS_OP_T : CUBLAS_OP_N;
    const int rows = transa ? k : m, cols = transa ? m : k;
    const double rone = 1.0, rzero = 0.0;
    const cuDoubleComplex cone = {1.0, 0.0}, czero = {0.0, 0.0};
    if ( n == 1 && !transb ) {
        if ( cmplx ) return blas_error(cublasZgemv(h_blas, opa, rows, cols, &cone, a, lda, b, 1, &czero, c, 1), "zgemv");
        return blas_error(cublasDgemv(h_blas, opa, rows, cols, &rone, a, lda, b, 1, &rzero, c, 1), "dgemv");
    }
    if ( cmplx ) return blas_error(cublasZgemm(h_blas, opa, opb, m, n, k, &cone, a, lda, b, ldb, &czero, c, ldc), "zgemm");
    return blas_error(cublasDgemm(h_blas, opa, opb, m, n, k, &rone, a, lda, b, ldb, &rzero, c, ldc), "dgemm");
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
        TRY( cuda_error(cudaMalloc(&xc, nbytes), "work space allocation") );
        ierr = cuda_error(cudaMemset(xc, 0, nbytes), "work space setup");
        for ( i = 0; i < nrhs && !ierr; i++ )
            ierr = blas_error(cublasDcopy(h_blas, nx, (const double *)x + (size_t)nx*i, 1,
                (double *)xc + 2*(size_t)nx*i, 2), "dcopy");
        if ( !ierr ) ierr = gemm(1, 1, 0, ny, nrhs, nx, a, nr, xc, nx, y, ny);
        if ( !ierr ) ierr = finish("dense product");
        cudaFree(xc);
        return ierr;
    }
    if ( !ierr ) ierr = finish("dense product");
    return ierr;
}

/*-----------------------------------------------------------------------------
* Dense factorizations (upper triangle for Cholesky)
*----------------------------------------------------------------------------*/

static size_t max_work = 0; /* Largest device work space used so far in bytes */

static int setup_solver(int device) {
    TRY( setup(device) );
    if ( !h_dn ) TRY( solver_error(cusolverDnCreate(&h_dn), "setup") );
    if ( !h_dn_params ) TRY( solver_error(cusolverDnCreateParams(&h_dn_params), "setup") );
    return INFO_OK;
}

/* Allocate device work space with room for the return value of the library at its start */
static int alloc_work(size_t nbytes, void **block, int **info, void **work) {
    const size_t offset = 256;
    *block = NULL;
    TRY( cuda_error(cudaMalloc(block, nbytes + offset), "work space allocation") );
    *info = (int *)*block;
    *work = (char *)*block + offset;
    if ( nbytes + offset > max_work ) max_work = nbytes + offset;
    return INFO_OK;
}

/* Wait for completion, check the return value of the library and free the work space */
static int finish_work(int ierr, void *block, const char *what) {
    int info = 0;
    if ( !ierr ) ierr = finish(what);
    if ( !ierr ) ierr = cuda_error(cudaMemcpy(&info, block, sizeof(int), cudaMemcpyDeviceToHost), what);
    if ( block ) cudaFree(block);
    if ( ierr ) return ierr;
    if ( info > 0 ) return INFO_SINGULAR;
    if ( info < 0 ) {
        fprintf(stderr, "cuSOLVER: %s failed, argument %d is invalid\n", what, -info);
        return INFO_FAILED;
    }
    return INFO_OK;
}

/* Factor an n by n matrix in place, with LU if there are pivots, otherwise with Cholesky */
int oft_gpu_factor_c(int device, int cmplx, int n, void *a, int64_t *ipiv) {
    const cudaDataType type = cmplx ? CUDA_C_64F : CUDA_R_64F;
    const char *what = ipiv ? "LU factorization" : "Cholesky factorization";
    size_t ndev = 0, nhost = 0;
    void *block = NULL, *work = NULL, *hwork = NULL;
    int *info = NULL, ierr;
    TRY( setup_solver(device) );
    if ( ipiv ) {
        ierr = solver_error(cusolverDnXgetrf_bufferSize(h_dn, h_dn_params, n, n, type, a, n, type, &ndev, &nhost), what);
    } else {
        ierr = solver_error(cusolverDnXpotrf_bufferSize(h_dn, h_dn_params, CUBLAS_FILL_MODE_UPPER, n, type, a, n, type,
            &ndev, &nhost), what);
    }
    if ( !ierr && nhost > 0 ) {
        hwork = malloc(nhost);
        if ( !hwork ) ierr = INFO_FAILED;
    }
    if ( !ierr ) ierr = alloc_work(ndev, &block, &info, &work);
    if ( !ierr ) {
        if ( ipiv ) {
            ierr = solver_error(cusolverDnXgetrf(h_dn, h_dn_params, n, n, type, a, n, ipiv, type, work, ndev,
                hwork, nhost, info), what);
        } else {
            ierr = solver_error(cusolverDnXpotrf(h_dn, h_dn_params, CUBLAS_FILL_MODE_UPPER, n, type, a, n, type,
                work, ndev, hwork, nhost, info), what);
        }
    }
    ierr = finish_work(ierr, block, what);
    free(hwork);
    return ierr;
}

/* Solve A*X = B in place with factors from oft_gpu_factor_c */
int oft_gpu_solve_c(int device, int cmplx, int n, int nrhs, const void *a, const int64_t *ipiv, void *b) {
    const cudaDataType type = cmplx ? CUDA_C_64F : CUDA_R_64F;
    void *block = NULL, *work = NULL;
    int *info = NULL, ierr;
    TRY( setup_solver(device) );
    TRY( alloc_work(0, &block, &info, &work) );
    if ( ipiv ) {
        ierr = solver_error(cusolverDnXgetrs(h_dn, h_dn_params, CUBLAS_OP_N, n, nrhs, type, a, n, ipiv, type, b, n,
            info), "LU solve");
    } else {
        ierr = solver_error(cusolverDnXpotrs(h_dn, h_dn_params, CUBLAS_FILL_MODE_UPPER, n, nrhs, type, a, n, type,
            b, n, info), "Cholesky solve");
    }
    return finish_work(ierr, block, "solve");
}

/* Replace a Cholesky factor by the upper triangle of the inverse */
int oft_gpu_chol_inverse_c(int device, int cmplx, int n, void *a) {
    const char *what = "inverse from Cholesky factor";
    void *block = NULL, *work = NULL;
    int *info = NULL, lwork = 0, ierr;
    TRY( setup_solver(device) );
    if ( cmplx ) {
        ierr = solver_error(cusolverDnZpotri_bufferSize(h_dn, CUBLAS_FILL_MODE_UPPER, n, a, n, &lwork), what);
    } else {
        ierr = solver_error(cusolverDnDpotri_bufferSize(h_dn, CUBLAS_FILL_MODE_UPPER, n, a, n, &lwork), what);
    }
    if ( !ierr ) ierr = alloc_work((size_t)lwork*(cmplx ? 16 : 8), &block, &info, &work);
    if ( !ierr ) {
        if ( cmplx ) {
            ierr = solver_error(cusolverDnZpotri(h_dn, CUBLAS_FILL_MODE_UPPER, n, a, n, work, lwork, info), what);
        } else {
            ierr = solver_error(cusolverDnDpotri(h_dn, CUBLAS_FILL_MODE_UPPER, n, a, n, work, lwork, info), what);
        }
    }
    return finish_work(ierr, block, what);
}

/* Free device memory in bytes (-1 if unknown) */
int64_t oft_gpu_free_memory_c(int device) {
    size_t avail = 0, total = 0;
    if ( setup(device) != INFO_OK ) return -1;
    if ( cuda_error(cudaMemGetInfo(&avail, &total), "memory query") != INFO_OK ) return -1;
    return (int64_t)avail;
}

/* Largest device work space used by the functions above in bytes */
int64_t oft_gpu_max_work_c(void) {
    return (int64_t)max_work;
}
#endif
