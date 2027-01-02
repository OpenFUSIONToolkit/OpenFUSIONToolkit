/*-----------------------------------------------------------------------------
* Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
*
* SPDX-License-Identifier: LGPL-3.0-only
*------------------------------------------------------------------------------
* STRUMPACK sparse (multifrontal) LU solver interface for the Open FUSION Toolkit
*----------------------------------------------------------------------------*/
#ifdef HAVE_STRUMPACK
#include <algorithm>
#include <cmath>
#include <exception>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "StrumpackSparseSolver.hpp"
#ifdef HAVE_STRUMPACK_MPI
#include "StrumpackSparseSolverMPIDist.hpp"
#endif

using namespace strumpack;

#ifdef HAVE_STRUMPACK_GPU
#include <cstdint>
#include <mutex>
/* From gpu_amd_bridge.c */
extern "C" int64_t oft_gpu_shared_free_c(int device);
extern "C" int oft_gpu_select_c(int device);
#ifdef STRUMPACK_USE_MAGMA
/* From MAGMA, where STRUMPACK stores factors on the GPU and also uses it for solves */
extern "C" int magma_init(void);
#endif
/* Only one factorization or solve uses the GPU at a time. Each factorization uses up to 90 % of the memory that is
*  free when it starts, so two at once can run out of memory, which STRUMPACK handles by ending the program */
static std::mutex gpu_mutex;
#endif

/* Solver options used for a factorization */
struct options_t {
    int comp_type;
    int leaf_size;
    int max_rank;
    int min_sep_size;
    int verbose;
    int matching;
    double rel_tol;
    double abs_tol;
    int gpu; /* GPU for factorizations (-1 -> CPU) */
    bool operator==(const options_t& o) const {
        return comp_type == o.comp_type && leaf_size == o.leaf_size && max_rank == o.max_rank
            && min_sep_size == o.min_sep_size && verbose == o.verbose && matching == o.matching
            && rel_tol == o.rel_tol && abs_tol == o.abs_tol && gpu == o.gpu;
    }
};

/* Factorization and the matrix size/options it was computed with */
struct factors_t {
    std::unique_ptr<SparseSolver<double,int>> sp;
    int n = 0;
    int nnz = 0;
    bool on_gpu = false; /* Do factorizations (and solves with MAGMA) use the GPU? */
    double gpu_held = 0.0; /* Bytes used by existing factors on the GPU, freed before the next factorization */
    bool check = false;  /* Check the residual of the next solve? */
    options_t opts = {};
};

/* Convert compression type, returns false for invalid options */
static bool get_compression(const options_t& o, CompressionType& comp) {
    if ( o.comp_type == 0 || o.comp_type == -1 ) {
        comp = CompressionType::NONE;
    } else if ( o.comp_type == 1 ) {
        comp = CompressionType::HSS;
    } else if ( o.comp_type == 2 ) {
        comp = CompressionType::BLR;
    } else {
        std::cerr << "Invalid comp_type=" << o.comp_type << " passed to STRUMPACK interface" << std::endl;
        return false;
    }
    return true;
}

/* Apply options to a STRUMPACK solver */
static void apply_options(SPOptions<double>& opts, const options_t& o, CompressionType comp) {
    opts.disable_gpu();
    opts.set_compression(comp);
    if ( o.rel_tol > 0.0 ) opts.set_compression_rel_tol(o.rel_tol);
    if ( o.abs_tol > 0.0 ) opts.set_compression_abs_tol(o.abs_tol);
    if ( o.leaf_size > 0 ) opts.set_compression_leaf_size(o.leaf_size);
    if ( o.max_rank > 0 ) {
        opts.HSS_options().set_max_rank(o.max_rank);
        opts.BLR_options().set_max_rank(o.max_rank);
    }
    if ( o.min_sep_size > 0 ) opts.set_compression_min_sep_size(o.min_sep_size);
    /* Disable row permutation (and scaling) from MC64 matching if requested */
    if ( o.matching == 0 ) opts.set_matching(MatchingJob::NONE);
    /* Single application of the (approximate) factorization, no outer iterative solver */
    opts.set_Krylov_solver(KrylovSolver::DIRECT);
}

/* Create a new solver in f and apply options, returns false for invalid options */
static bool setup_solver(factors_t *f, const options_t& o, bool gpu) {
    CompressionType comp;
    if ( !get_compression(o, comp) ) return false;
    f->sp.reset(new SparseSolver<double,int>(o.verbose != 0));
    apply_options(f->sp->options(), o, comp);
    f->on_gpu = false;
    f->gpu_held = 0.0;
#ifdef HAVE_STRUMPACK_GPU
    if ( gpu ) { /* Must be known when the frontal matrices are created */
        f->sp->options().enable_gpu();
        f->on_gpu = true;
    }
#else
    (void)gpu;
#endif
    f->opts = o;
    return true;
}

#ifdef HAVE_STRUMPACK_GPU
/* Exclusive use of the GPU. Not needed to free factors, which is safe during other work and for any active GPU */
struct gpu_lock_t {
    std::lock_guard<std::mutex> lock;
    explicit gpu_lock_t(int gpu) : lock(gpu_mutex) {
        if ( oft_gpu_select_c(gpu) != 0 ) throw std::runtime_error("GPU not available");
#ifdef STRUMPACK_USE_MAGMA
        static bool magma_ready = false; /* STRUMPACK does not initialize MAGMA */
        if ( !magma_ready && magma_init() != 0 ) throw std::runtime_error("MAGMA initialization failed");
        magma_ready = true;
#endif
    }
};
#endif

/*
* Is there enough memory to factor on the GPU? Call after reordering.
*
* If its memory is too small STRUMPACK factors in several parts, but it does not consider that some GPUs use
* the memory of the host, which also needs space for the factors. Their size is a good estimate for the largest
* amount on the GPU as well, so require it twice, and once more for work space. With MAGMA the factors are only
* stored on the GPU, if they fit, but this is not known here.
*/
static bool gpu_memory_ok(const factors_t& f) {
#ifdef HAVE_STRUMPACK_GPU
    const int64_t avail = oft_gpu_shared_free_c(f.opts.gpu);
    const double need = 3.0*sizeof(double)*(double)f.sp->factor_nonzeros();
    if ( avail < 0 || need <= (double)avail + f.gpu_held ) return true;
    std::cerr << "WARNING: Not enough memory for STRUMPACK factorization on the GPU, using the CPU instead ("
              << 1.e-9*need << " GB needed, " << 1.e-9*(double)avail << " GB available)" << std::endl;
#else
    (void)f;
#endif
    return false;
}

/* Factor, one at a time on the GPU. Its use is disabled again after, as STRUMPACK prints a warning for each solve
*  without MAGMA otherwise. With MAGMA the type of the factors selects where solves run, not this option */
static ReturnCode factor(factors_t& f) {
    f.check = ( f.opts.comp_type <= 0 );
#ifdef HAVE_STRUMPACK_GPU
    if ( f.on_gpu ) {
        const gpu_lock_t lock(f.opts.gpu);
#ifdef STRUMPACK_USE_MAGMA
        f.gpu_held = sizeof(double)*(double)f.sp->factor_nonzeros();
        if ( f.opts.verbose ) std::cout << "# STRUMPACK factorization and solves use GPU ";
#else
        if ( f.opts.verbose ) std::cout << "# STRUMPACK factorization uses GPU ";
#endif
        if ( f.opts.verbose ) std::cout << f.opts.gpu << std::endl;
        f.sp->options().enable_gpu();
        const ReturnCode ierr = f.sp->factor();
        f.sp->options().disable_gpu();
        return ierr;
    }
#endif
    return f.sp->factor();
}

/* Solve, one at a time if the factors are on the GPU */
static ReturnCode solve(factors_t& f, int nrhs, const double *b, double *x, int ld) {
#if defined(HAVE_STRUMPACK_GPU) && defined(STRUMPACK_USE_MAGMA)
    if ( f.on_gpu ) {
        const gpu_lock_t lock(f.opts.gpu);
        return f.sp->solve(nrhs, b, ld, x, ld);
    }
#endif
    return f.sp->solve(nrhs, b, ld, x, ld);
}

/*
* Warn if a solution is inaccurate (|b - A*x| relative to |A|*|x| + |b|, maximum norms). STRUMPACK only pivots
* within each front and does not report large errors, which depend on the matrix and the row permutation.
* Returns false if the solution is not finite, but the matrix and right-hand side are. STRUMPACK does not report
* zero pivots in factorizations on the GPU.
*/
static bool check_residual(int n, const double *values, const int *colind, const int *rowptr,
                           const double *b, const double *x) {
    double anorm = 0.0, xnorm = 0.0, bnorm = 0.0, rnorm = 0.0;
    bool finite = true, input_finite = true;
    for (int i = 0; i < n; ++i) {
        double asum = 0.0, r = b[i];
        for (int j = rowptr[i]; j < rowptr[i+1]; ++j) {
            asum += std::abs(values[j]);
            r -= values[j]*x[colind[j]];
        }
        finite = finite && std::isfinite(r);
        input_finite = input_finite && std::isfinite(asum) && std::isfinite(b[i]);
        anorm = std::max(anorm, asum);
        xnorm = std::max(xnorm, std::abs(x[i]));
        bnorm = std::max(bnorm, std::abs(b[i]));
        rnorm = std::max(rnorm, std::abs(r));
    }
    if ( finite && rnorm <= 1.e-8*(anorm*xnorm + bnorm) ) return true;
    std::cerr << "WARNING: Inaccurate solution from STRUMPACK, relative residual = ";
    if ( finite ) std::cerr << rnorm/(anorm*xnorm + bnorm); else std::cerr << "NaN";
    std::cerr << " (try the other setting of \"row_perm\")" << std::endl;
    return finite || !input_finite;
}

/*
* Compute matching, scaling and fill-reducing ordering for a new matrix.
*
* STRUMPACK pads the (matching-permuted) matrix to a symmetric non-zero pattern by
* appending the missing entries inside an OpenMP critical section, so with multiple
* threads the order of each row depends on thread scheduling. The graph passed to
* METIS then differs between runs, giving a different ordering and pivot sequence on
* every factorization. For indefinite matrices that need off-diagonal pivoting this
* occasionally yields a much less accurate factorization. This step is (almost) all
* serial, so run it with a single thread to keep the ordering deterministic.
*/
static ReturnCode reorder_serial(SparseSolver<double,int>& sp) {
#ifdef _OPENMP
    const int nthreads = omp_get_max_threads();
    omp_set_num_threads(1);
    ReturnCode ierr;
    try {
        ierr = sp.reorder();
    } catch (...) {
        omp_set_num_threads(nthreads);
        throw;
    }
    omp_set_num_threads(nthreads);
    return ierr;
#else
    return sp.reorder();
#endif
}

extern "C" void
oft_strumpack_sparse_c(int iopt, int n, int nnz, int nrhs,
                       double *values, int *colind, int *rowptr,
                       double *b, int ldb,
                       factors_t **f_factors,
                       int comp_type, double rel_tol, double abs_tol,
                       int leaf_size, int max_rank, int min_sep_size,
                       int verbose, int matching, int gpu, int *info)
/*
* This routine can be called from Fortran.
*
* iopt (input) int
*      Specifies the operation:
*      = 1, performs reordering and LU decomposition for the first time
*      = 2, performs solve using existing factorization
*      = 3, refactor matrix with the same non-zero pattern (reuses the existing
*           reordering and MC64 matching/scaling, a full factorization is
*           performed instead if the solver options have changed)
*      = 4, free all the storage in the end
*
* values, colind, rowptr (input)
*      Matrix in CSR format with 0-based indices (copied by STRUMPACK)
*
* comp_type (input) int
*      Compression type for frontal matrices: 0 -> none, 1 -> HSS,
*      2 -> BLR, -1 -> STRUMPACK default (none)
*
* rel_tol, abs_tol, leaf_size, max_rank, min_sep_size (input)
*      Compression options, values <= 0 select the STRUMPACK default
*
* matching (input) int
*      Row permutation from MC64 matching before factorization: 0 -> none,
*      otherwise STRUMPACK default (maximum diagonal product with scaling)
*
* gpu (input) int
*      GPU for factorizations: device number, -1 -> use the CPU. Only without
*      compression and if built for AMD GPUs (ignored otherwise). If STRUMPACK
*      was built with MAGMA the factors stay on the GPU, which is then used for
*      solves until the next factorization (value is ignored for solves). The
*      CPU is used for solves without MAGMA, or if the factors do not fit in
*      GPU memory (STRUMPACK prints a warning).
*
* f_factors (input/output) ptr*
*      If iopt == 1, it is an output and contains the pointer pointing to
*                    the structure of the factored matrices.
*      Otherwise, it it an input.
*
*/
{
    const options_t o = {comp_type, leaf_size, max_rank, min_sep_size, verbose, matching, rel_tol, abs_tol, gpu};
    *info = 0;
    try {
        if ( iopt == 1 || iopt == 3 ) { /* LU decomposition */
            if ( !*f_factors ) *f_factors = new factors_t;
            factors_t *f = *f_factors;
            bool full = ( iopt == 1 ) || !f->sp || !( f->opts == o );
            bool use_gpu = ( gpu >= 0 && comp_type <= 0 );
            if ( !full && f->on_gpu && n == f->n && nnz == f->nnz && !gpu_memory_ok(*f) ) {
                /* Memory use has changed, start again on the CPU */
                full = true;
                use_gpu = false;
            }
            while ( full ) {
                if ( !setup_solver(f, o, use_gpu) ) {
                    f->sp.reset();
                    *info = -1;
                    return;
                }
                f->sp->set_csr_matrix(n, rowptr, colind, values, false);
                f->n = n;
                f->nnz = nnz;
                ReturnCode ierr = reorder_serial(*f->sp);
                if ( ierr != ReturnCode::SUCCESS ) {
                    std::cerr << "STRUMPACK reordering failed: " << ierr << std::endl;
                    f->sp.reset();
                    *info = 1;
                    return;
                }
                if ( !f->on_gpu || gpu_memory_ok(*f) ) break;
                use_gpu = false; /* Start again on the CPU */
            }
            if ( !full ) {
                /* STRUMPACK does not report a changed non-zero pattern, so check size here */
                if ( n != f->n || nnz != f->nnz ) {
                    std::cerr << "Matrix size changed on refactor in oft_strumpack_sparse_c()" << std::endl;
                    *info = -1;
                    return;
                }
                f->sp->update_matrix_values(n, rowptr, colind, values, false);
            }
            ReturnCode ierr = factor(*f);
            if ( ierr != ReturnCode::SUCCESS ) {
                std::cerr << "STRUMPACK factorization failed: " << ierr << std::endl;
                *info = 1;
            }
        } else if ( iopt == 2 ) { /* Solve */
            factors_t *f = *f_factors;
            if ( !f || !f->sp ) {
                std::cerr << "Solve requested before factorization in oft_strumpack_sparse_c()" << std::endl;
                *info = -1;
                return;
            }
            if ( n != f->n ) {
                std::cerr << "Matrix size changed since factorization in oft_strumpack_sparse_c()" << std::endl;
                *info = -1;
                return;
            }
            /* Solve the system A*X=B, overwriting B with X (RHS copy required) */
            std::vector<double> rhs(b, b + (size_t)ldb*nrhs);
            ReturnCode ierr = solve(*f, nrhs, rhs.data(), b, ldb);
            if ( ierr != ReturnCode::SUCCESS ) {
                std::cerr << "STRUMPACK solve failed: " << ierr << std::endl;
                *info = 1;
            } else if ( f->check && nrhs > 0 &&
                        std::any_of(rhs.begin(), rhs.begin() + n, [](double v) { return v != 0.0; }) ) {
                /* First solve with these factors, except for solutions that are zero */
                f->check = false;
                if ( !check_residual(n, values, colind, rowptr, rhs.data(), b) && f->on_gpu ) *info = 1;
            }
        } else if ( iopt == 4 ) { /* Free storage */
            delete *f_factors;
            *f_factors = nullptr;
        } else {
            std::cerr << "Invalid iopt=" << iopt << " passed to oft_strumpack_sparse_c()" << std::endl;
            *info = -1;
        }
    } catch (std::exception& e) {
        std::cerr << "STRUMPACK operation (iopt=" << iopt << ") failed: " << e.what() << std::endl;
        if ( *f_factors && iopt != 2 ) (*f_factors)->sp.reset();
        *info = 1;
    } catch (...) {
        std::cerr << "STRUMPACK operation (iopt=" << iopt << ") failed: unknown exception" << std::endl;
        if ( *f_factors && iopt != 2 ) (*f_factors)->sp.reset();
        *info = 1;
    }
}

#ifdef HAVE_STRUMPACK_MPI
/* Distributed factorization, the stored (0-based) local graph and the options it was computed with */
struct factors_dist_t {
    std::unique_ptr<SparseSolverMPIDist<double,int>> sp;
    MPI_Comm comm = MPI_COMM_NULL;
    int n = 0;
    std::vector<int> rowptr;
    std::vector<int> colind;
    std::vector<int> dist;
    options_t opts = {};
};

extern "C" void
oft_strumpack_dist_c(int iopt, int n, int nnz_loc, int m_loc,
                     double *values, int *colind, int *rowptr, int *dist,
                     double *b, int *f_comm,
                     factors_dist_t **f_factors,
                     int comp_type, double rel_tol, double abs_tol,
                     int leaf_size, int max_rank, int min_sep_size,
                     int verbose, int matching, int *info)
/*
* Distributed (row-block) factorization of the full system using STRUMPACK's
* SparseSolverMPIDist. This routine can be called from Fortran and must be
* called collectively by all processes in the communicator. Always uses the CPU, as STRUMPACK
* requires SLATE for frontal matrices that are distributed over several GPUs.
*
* iopt (input) int
*      Specifies the operation:
*      = 1, performs reordering and LU decomposition for the first time
*      = 2, performs solve using existing factorization
*      = 3, refactor matrix with the same non-zero pattern (reuses the existing
*           reordering and MC64 matching/scaling, a full factorization is
*           performed instead if the solver options have changed)
*      = 4, free all the storage in the end
*
* n (input) int, global number of rows
*
* nnz_loc, m_loc (input) int
*      Number of non-zeros and rows owned by this process
*
* values, colind, rowptr (input)
*      Locally-owned rows in CSR format with 1-based indices. Row pointers are
*      local, column indices are global.
*
* dist (input) int array of size nprocs+1
*      Row distribution, process p owns rows [dist[p],dist[p+1]) (0-based)
*
* b (input/output) double array of size m_loc
*      On input the locally-owned rows of the RHS, on output the solution (iopt = 2)
*
* f_comm (input) Fortran MPI communicator handle (used when iopt = 1)
*
* comp_type, rel_tol, abs_tol, leaf_size, max_rank, min_sep_size, matching (input)
*      See oft_strumpack_sparse_c
*/
{
    const options_t o = {comp_type, leaf_size, max_rank, min_sep_size, verbose, matching, rel_tol, abs_tol, -1};
    *info = 0;
    try {
        if ( iopt == 1 || iopt == 3 ) { /* LU decomposition */
            if ( !*f_factors ) *f_factors = new factors_dist_t;
            factors_dist_t *f = *f_factors;
            if ( f->comm == MPI_COMM_NULL ) f->comm = MPI_Comm_f2c(*f_comm);
            int nprocs;
            MPI_Comm_size(f->comm, &nprocs);
            const bool full = ( iopt == 1 ) || !f->sp || !( f->opts == o );
            if ( iopt == 1 ) {
                /* Store 0-based copy of local graph and distribution */
                f->rowptr.resize(m_loc+1);
                for (int i = 0; i <= m_loc; ++i) f->rowptr[i] = rowptr[i] - 1;
                f->colind.resize(nnz_loc);
                for (int i = 0; i < nnz_loc; ++i) f->colind[i] = colind[i] - 1;
                f->dist.assign(dist, dist + nprocs + 1);
                f->n = n;
            } else if ( n != f->n || nnz_loc != (int)f->colind.size() || m_loc+1 != (int)f->rowptr.size() ) {
                std::cerr << "Matrix size changed on refactor in oft_strumpack_dist_c()" << std::endl;
                *info = -1;
                return;
            }
            if ( full ) {
                CompressionType comp;
                if ( !get_compression(o, comp) ) {
                    f->sp.reset();
                    *info = -1;
                    return;
                }
                f->sp.reset(new SparseSolverMPIDist<double,int>(f->comm, o.verbose != 0));
                apply_options(f->sp->options(), o, comp);
                f->opts = o;
                f->sp->set_distributed_csr_matrix(m_loc, f->rowptr.data(), f->colind.data(), values,
                                                  f->dist.data(), false);
            } else {
                f->sp->update_matrix_values(m_loc, f->rowptr.data(), f->colind.data(), values,
                                            f->dist.data(), false);
            }
            ReturnCode ierr = f->sp->factor();
            if ( ierr != ReturnCode::SUCCESS ) {
                std::cerr << "STRUMPACK factorization failed: " << ierr << std::endl;
                *info = 1;
            }
        } else if ( iopt == 2 ) { /* Solve */
            factors_dist_t *f = *f_factors;
            if ( !f || !f->sp ) {
                std::cerr << "Solve requested before factorization in oft_strumpack_dist_c()" << std::endl;
                *info = -1;
                return;
            }
            /* Solve the system A*X=B, overwriting B with X (RHS copy required) */
            std::vector<double> rhs(b, b + m_loc);
            ReturnCode ierr = f->sp->solve(rhs.data(), b);
            if ( ierr != ReturnCode::SUCCESS ) {
                std::cerr << "STRUMPACK solve failed: " << ierr << std::endl;
                *info = 1;
            }
        } else if ( iopt == 4 ) { /* Free storage */
            delete *f_factors;
            *f_factors = nullptr;
        } else {
            std::cerr << "Invalid iopt=" << iopt << " passed to oft_strumpack_dist_c()" << std::endl;
            *info = -1;
        }
    } catch (std::exception& e) {
        std::cerr << "STRUMPACK operation (iopt=" << iopt << ") failed: " << e.what() << std::endl;
        if ( *f_factors && iopt != 2 ) (*f_factors)->sp.reset();
        *info = 1;
    } catch (...) {
        std::cerr << "STRUMPACK operation (iopt=" << iopt << ") failed: unknown exception" << std::endl;
        if ( *f_factors && iopt != 2 ) (*f_factors)->sp.reset();
        *info = 1;
    }
}
#endif
#endif
