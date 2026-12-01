// Domain sweep of (I - G0 T) X = B with the matrix rows built from the pair data, on the GPU or, as a control,
// on the CPU with the same code (OpenMP element loops, BLAS and LAPACK).
//
// Element for row (destination atom D, lk, mk) and column (source atom S, lj, mj):
//   D == S : delta(row, column)
//   D != S : -T_D(lk) * sum_L HP(L,D,S) * Y(L, mj-mk; D,S) * Gaunt(L; lk mk, lj mj)
// HP holds i^L h_L(k r) exp(-Im k r) 4 pi i. This is the element of MS_TREE_PAIR_BLOCK.
//
// One pass, for each domain g (rows of its atoms):
//   R = B_g - A_g X ;  solve A_gg d = R (one LU factor per domain) ;  X_g <- X_g + beta d
// The rows A_g are kept in memory while they fit the cache budget; the others are rebuilt in column blocks at
// each pass. After the last pass the relative residual max_rhs ||B - A X|| / ||B|| is computed.
//
// All arithmetic of this file is in single precision (FP32). The matrix rows can be stored in four formats:
//   single  complex FP32, 8 bytes per element
//   tf32    complex FP32 storage; the residual product uses the TF32 tensor-core mode of cuBLAS
//   fp16    complex FP16, 4 bytes per element, one real scale per stored column block
//   bf16    complex BF16, 4 bytes per element
// fp16 and bf16 blocks are expanded to FP32, column block by column block, for the product. The local factors,
// the solution and the residual stay in FP32. Rows that are not stored are rebuilt in FP32. tf32, fp16 and bf16
// need the GPU. The CPU control in double precision is in ms_sweep_cpu64.cpp (format 4, device 0 only).
//
// Called from MS_SWEEP_EXT (ms_sweep_ext.f) through dlopen.
#include <cuda_bf16.h>
#include <cuda_fp16.h>
#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <cusolverDn.h>
#include <cblas.h>
#include <omp.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

extern "C" {
void cgetrf_(const int *, const int *, void *, const int *, int *, int *);
void cgetrs_(const char *, const int *, const int *, const void *, const int *, const int *, void *, const int *, int *, size_t);
}

namespace {

struct C32 { float re, im; };          // complex FP32, layout of cuComplex
struct Z { double re, im; };           // complex double of the Fortran arrays (host only, converted on input)
enum Format { SINGLE = 0, TF32 = 1, FP16 = 2, BF16 = 3 };

struct Index { int atom, ip, l, m; };   // one row or column of the matrix: atom, local index l*l+l+m, l, m

struct Pair {
    const C32 *tl;        // (lm1, ntype)
    const float *gnt;     // (nl, q, q)
    const C32 *yp;        // (nlq, nat, nat)
    const C32 *hp;        // (nl, nat, nat)
    const int *atype;     // (nat), 1-based
    int lm1, q, nl, nlq, nat;
};

__host__ __device__ inline C32 element(const Pair &p, Index r, Index c) {
    C32 out = {0, 0};
    if (r.atom == c.atom) {
        if (r.ip == c.ip) out.re = 1;
        return out;
    }
    const size_t pair = (size_t)r.atom + (size_t)p.nat * c.atom;
    const C32 *y = p.yp + p.nlq * pair, *h = p.hp + p.nl * pair;
    const float *g = p.gnt + p.nl * ((size_t)r.ip + (size_t)p.q * c.ip);
    const int M = c.m - r.m, am = M < 0 ? -M : M;
    float sr = 0, si = 0;
    for (int L = r.l > c.l ? r.l - c.l : c.l - r.l; L <= r.l + c.l; L += 2) {
        if (am > L) continue;
        const C32 a = h[L], b = y[L * L + L + M];
        const float w = g[L];
        sr += (a.re * b.re - a.im * b.im) * w;
        si += (a.re * b.im + a.im * b.re) * w;
    }
    const C32 t = p.tl[r.l + p.lm1 * (p.atype[r.atom] - 1)];
    out.re = -(t.re * sr - t.im * si);
    out.im = -(t.re * si + t.im * sr);
    return out;
}

__global__ void assemble_kernel(Pair p, const Index *rows, int nr, const Index *cols, int nc, C32 *A) {
    const size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= (size_t)nr * nc) return;
    A[k] = element(p, rows[k % nr], cols[k / nr]);
}

__global__ void gather_kernel(const C32 *full, int n, const int *idx, int m, int nrhs, C32 *part) {
    const int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= m * nrhs) return;
    part[k] = full[idx[k % m] + (size_t)n * (k / m)];
}

__global__ void update_kernel(C32 *full, int n, const int *idx, int m, int nrhs, const C32 *part, float beta) {
    const int k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= m * nrhs) return;
    C32 &x = full[idx[k % m] + (size_t)n * (k / m)];
    x.re += beta * part[k].re;
    x.im += beta * part[k].im;
}

// FP32 block -> FP16 block divided by the scale s (no element above 1 in magnitude)
__global__ void to_fp16_kernel(const C32 *in, __half2 *out, size_t count, float s) {
    const size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= count) return;
    out[k] = __floats2half2_rn(in[k].re / s, in[k].im / s);
}
__global__ void from_fp16_kernel(const __half2 *in, C32 *out, size_t count, float s) {
    const size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= count) return;
    out[k] = {s * __low2float(in[k]), s * __high2float(in[k])};
}
__global__ void to_bf16_kernel(const C32 *in, __nv_bfloat162 *out, size_t count) {
    const size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= count) return;
    out[k] = __floats2bfloat162_rn(in[k].re, in[k].im);
}
__global__ void from_bf16_kernel(const __nv_bfloat162 *in, C32 *out, size_t count) {
    const size_t k = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (k >= count) return;
    out[k] = {__low2float(in[k]), __high2float(in[k])};
}

inline unsigned blocks(size_t count) { return (unsigned)((count + 255) / 256); }

#define CUDA_OK(e) do { cudaError_t e_ = (e); if (e_ != cudaSuccess) { \
    fprintf(stderr, "MS_SWEEP_GPU CUDA error %s at line %d\n", cudaGetErrorString(e_), __LINE__); return -1; } } while (0)
#define LIB_OK(e) do { int s_ = (int)(e); if (s_ != 0) { \
    fprintf(stderr, "MS_SWEEP_GPU library status %d at line %d\n", s_, __LINE__); return -1; } } while (0)

double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

struct Input {
    int format, nat, n, nrhs, ldb, lm, ntype, ng, order, maxord;
    const int *atom_q, *atype, *abase, *gmem, *gstart;
    const Z *tl, *yp, *hp;
    const double *gnt;
    double beta, restol;
    Z *B;
};

struct Solver {
    const Input &in;
    const bool gpu;
    cublasHandle_t blas = nullptr;
    cusolverDnHandle_t solver = nullptr;
    std::vector<void *> held;                 // every allocation, released at the end
    size_t bytes = 0, peak = 0;

    Solver(const Input &i, bool g) : in(i), gpu(g) {}
    ~Solver() {
        for (void *p : held) if (gpu) cudaFree(p); else free(p);
        if (blas) cublasDestroy(blas);
        if (solver) cusolverDnDestroy(solver);
    }

    template <class U> U *alloc(size_t count) {
        void *p = nullptr;
        const size_t size = count * sizeof(U);
        if (gpu) { if (cudaMalloc(&p, size) != cudaSuccess) return nullptr; }
        else p = malloc(size);
        if (p) { held.push_back(p); bytes += size; peak = std::max(peak, bytes); }
        return (U *)p;
    }
    template <class U, class V> U *upload(const V *src, size_t count) {
        std::vector<U> tmp(count);
        const double *s = (const double *)src;
        float *d = (float *)tmp.data();
        const size_t reals = count * sizeof(U) / sizeof(float);
#pragma omp parallel for if (!gpu)
        for (size_t i = 0; i < reals; ++i) d[i] = (float)s[i];
        U *p = alloc<U>(count);
        if (p) put(p, tmp.data(), count * sizeof(U));
        return p;
    }
    template <class U> U *copy_in(const std::vector<U> &v) {
        U *p = alloc<U>(v.size());
        if (p) put(p, v.data(), v.size() * sizeof(U));
        return p;
    }
    void put(void *dst, const void *src, size_t size) { if (gpu) cudaMemcpy(dst, src, size, cudaMemcpyHostToDevice); else memcpy(dst, src, size); }
    void get(void *dst, const void *src, size_t size) { if (gpu) cudaMemcpy(dst, src, size, cudaMemcpyDeviceToHost); else memcpy(dst, src, size); }

    void assemble(const Pair &p, const Index *rows, int nr, const Index *cols, int nc, C32 *A) {
        if (gpu) {
            assemble_kernel<<<blocks((size_t)nr * nc), 256>>>(p, rows, nr, cols, nc, A);
        } else {
#pragma omp parallel for schedule(static)
            for (int c = 0; c < nc; ++c)
                for (int r = 0; r < nr; ++r) A[r + (size_t)nr * c] = element(p, rows[r], cols[c]);
        }
    }
    // R <- R - A X
    int subtract(const C32 *A, int m, int k, const C32 *X, int ldx, C32 *R) {
        C32 minus = {-1, 0}, one = {1, 0};
        if (gpu)
            return cublasCgemm(blas, CUBLAS_OP_N, CUBLAS_OP_N, m, in.nrhs, k, (cuComplex *)&minus, (const cuComplex *)A, m,
                               (const cuComplex *)X, ldx, (cuComplex *)&one, (cuComplex *)R, m);
        cblas_cgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, m, in.nrhs, k, &minus, A, m, X, ldx, &one, R, m);
        return 0;
    }

    int run(double *residual, int *info) {
        const double t0 = now();
        const int nat = in.nat, n = in.n, nrhs = in.nrhs, ng = in.ng;
        const int lm1 = in.lm + 1, q = lm1 * lm1, nl = 2 * in.lm + 1, nlq = nl * nl;
        if (gpu) { LIB_OK(cublasCreate(&blas)); LIB_OK(cusolverDnCreate(&solver)); }
        if (gpu) LIB_OK(cublasSetMathMode(blas, in.format == TF32 ? CUBLAS_TF32_TENSOR_OP_MATH : CUBLAS_DEFAULT_MATH));
        const bool narrow = in.format == FP16 || in.format == BF16;
        const size_t esize = narrow ? 4 : sizeof(C32);          // bytes of one stored element
        Pair p;
        p.lm1 = lm1; p.q = q; p.nl = nl; p.nlq = nlq; p.nat = nat;
        p.tl = upload<C32>(in.tl, (size_t)lm1 * in.ntype);
        p.gnt = upload<float>(in.gnt, (size_t)nl * q * q);
        p.yp = upload<C32>(in.yp, (size_t)nlq * nat * nat);
        p.hp = upload<C32>(in.hp, (size_t)nl * nat * nat);
        p.atype = copy_in(std::vector<int>(in.atype, in.atype + nat));
        if (!p.tl || !p.gnt || !p.yp || !p.hp || !p.atype) { fprintf(stderr, "MS_SWEEP_GPU: pair data do not fit in memory\n"); return -1; }

        auto indices = [&](const std::vector<int> &atoms, std::vector<Index> &v, std::vector<int> *global) {
            for (int a : atoms) {
                int ip = 0;
                for (int l = 0; ip < in.atom_q[a]; ++l)
                    for (int m = -l; m <= l; ++m, ++ip) {
                        v.push_back({a, ip, l, m});
                        if (global) global->push_back(in.abase[a] + ip);
                    }
            }
        };
        std::vector<int> everyone(nat);
        for (int a = 0; a < nat; ++a) everyone[a] = a;
        std::vector<Index> allcols;
        indices(everyone, allcols, nullptr);
        if ((int)allcols.size() != n) { fprintf(stderr, "MS_SWEEP_GPU: dimension mismatch\n"); return -1; }
        const Index *cols = copy_in(allcols);

        struct Domain { int dim; std::vector<int> global; std::vector<char> owned; const Index *rows; const int *idx; C32 *lu; int *piv; char *cache; std::vector<float> scale; };
        std::vector<Domain> dom(ng);
        std::vector<char> seen(n, 0);
        int maxdim = 0;
        for (int g = 0; g < ng; ++g) {
            std::vector<int> atoms;
            for (int k = in.gstart[g]; k < in.gstart[g + 1]; ++k) atoms.push_back(in.gmem[k - 1] - 1);
            std::vector<Index> rows;
            Domain &d = dom[g];
            indices(atoms, rows, &d.global);
            d.dim = (int)rows.size();
            maxdim = std::max(maxdim, d.dim);
            for (int i : d.global) { d.owned.push_back(!seen[i]); seen[i] = 1; }
            d.rows = copy_in(rows);
            d.idx = copy_in(d.global);
            d.cache = nullptr;
            // local factor
            d.lu = alloc<C32>((size_t)d.dim * d.dim);
            d.piv = alloc<int>(d.dim);
            if (!cols || !d.rows || !d.idx || !d.lu || !d.piv) { fprintf(stderr, "MS_SWEEP_GPU: domain factors do not fit in memory\n"); return -1; }
            assemble(p, d.rows, d.dim, d.rows, d.dim, d.lu);
            int status = 0;
            if (gpu) {
                int lwork = 0;
                int *dinfo = alloc<int>(1);
                cuComplex *work = nullptr;
                LIB_OK(cusolverDnCgetrf_bufferSize(solver, d.dim, d.dim, (cuComplex *)d.lu, d.dim, &lwork));
                CUDA_OK(cudaMalloc(&work, sizeof(cuComplex) * (size_t)std::max(lwork, 1)));
                LIB_OK(cusolverDnCgetrf(solver, d.dim, d.dim, (cuComplex *)d.lu, d.dim, work, d.piv, dinfo));
                get(&status, dinfo, sizeof(int));
                cudaFree(work);
            } else {
                cgetrf_(&d.dim, &d.dim, d.lu, &d.dim, d.piv, &status);
            }
            if (status != 0) { fprintf(stderr, "MS_SWEEP_GPU: singular domain block %d\n", g + 1); *info = -2; return 0; }
        }
        if (gpu) CUDA_OK(cudaDeviceSynchronize());
        const double t1 = now();

        C32 *B = upload_rhs();
        C32 *X = alloc<C32>((size_t)n * nrhs);
        C32 *R = alloc<C32>((size_t)maxdim * nrhs);
        int *dinfo = alloc<int>(1);
        if (!B || !X || !R || !dinfo) { fprintf(stderr, "MS_SWEEP_GPU: vectors do not fit in memory\n"); return -1; }
        if (gpu) CUDA_OK(cudaMemset(X, 0, sizeof(C32) * (size_t)n * nrhs));
        else memset(X, 0, sizeof(C32) * (size_t)n * nrhs);

        // column block for the domains that are not kept in memory
        const char *env = getenv("MSSPEC_SWEEP_CHUNK_MIB");
        const double chunk_mib = env ? atof(env) : 256.0;
        const int chunk = (int)std::max(1.0, std::min((double)n, chunk_mib * 1048576.0 / (sizeof(C32) * (double)maxdim)));
        C32 *buffer = alloc<C32>((size_t)maxdim * chunk);
        if (!buffer) { fprintf(stderr, "MS_SWEEP_GPU: work block does not fit in memory\n"); return -1; }
        // cache budget: MSSPEC_SWEEP_CACHE_MIB (-1: free device memory minus a margin; on the CPU no limit)
        env = getenv("MSSPEC_SWEEP_CACHE_MIB");
        double budget = env ? atof(env) : -1.0;
        if (budget < 0) {
            if (gpu) {
                size_t freeb = 0, total = 0;
                CUDA_OK(cudaMemGetInfo(&freeb, &total));
                budget = std::max(0.0, freeb / 1048576.0 - 300.0);
            } else budget = 1e12;
        }
        double used = 0, maxabs = 0;
        int ncached = 0;
        for (Domain &d : dom) {
            const double need = esize * (double)d.dim * n / 1048576.0;
            if (used + need > budget) continue;
            d.cache = alloc<char>(esize * d.dim * n);
            if (!d.cache) break;
            if (!narrow) assemble(p, d.rows, d.dim, cols, n, (C32 *)d.cache);
            else
                for (int c = 0; c < n; c += chunk) {        // build in FP32, then store in the narrow format
                    const int w = std::min(chunk, n - c);
                    const size_t count = (size_t)d.dim * w, at = (size_t)d.dim * c;
                    assemble(p, d.rows, d.dim, cols + c, w, buffer);
                    if (in.format == FP16) {                // scale: |re|+|im| of the largest element of the block
                        int imax = 0;
                        C32 v = {0, 0};
                        LIB_OK(cublasIcamax(blas, (int)count, (const cuComplex *)buffer, 1, &imax));
                        get(&v, buffer + imax - 1, sizeof(C32));
                        const float s = std::fabs(v.re) + std::fabs(v.im);
                        if (!std::isfinite(s)) { fprintf(stderr, "MS_SWEEP_GPU: matrix element not finite\n"); return -1; }
                        d.scale.push_back(s > 0 ? s : 1.0f);
                        maxabs = std::max(maxabs, (double)s);
                        to_fp16_kernel<<<blocks(count), 256>>>(buffer, (__half2 *)d.cache + at, count, d.scale.back());
                    } else
                        to_bf16_kernel<<<blocks(count), 256>>>(buffer, (__nv_bfloat162 *)d.cache + at, count);
                }
            used += need;
            ++ncached;
        }
        if (gpu) CUDA_OK(cudaDeviceSynchronize());
        const double t2 = now();

        // R = B_g - A_g X ; stored = false rebuilds every row in FP32
        auto local_residual = [&](Domain &d, bool stored) -> int {
            if (gpu) gather_kernel<<<blocks((size_t)d.dim * nrhs), 256>>>(B, n, d.idx, d.dim, nrhs, R);
            else
                for (int j = 0; j < nrhs; ++j)
                    for (int i = 0; i < d.dim; ++i) R[i + (size_t)d.dim * j] = B[d.idx[i] + (size_t)n * j];
            const bool cached = stored && d.cache;
            if (cached && !narrow) LIB_OK(subtract((const C32 *)d.cache, d.dim, n, X, n, R));
            else
                for (int c = 0, k = 0; c < n; c += chunk, ++k) {
                    const int w = std::min(chunk, n - c);
                    const size_t count = (size_t)d.dim * w, at = (size_t)d.dim * c;
                    if (!cached) assemble(p, d.rows, d.dim, cols + c, w, buffer);
                    else if (in.format == FP16)
                        from_fp16_kernel<<<blocks(count), 256>>>((const __half2 *)d.cache + at, buffer, count, d.scale[k]);
                    else
                        from_bf16_kernel<<<blocks(count), 256>>>((const __nv_bfloat162 *)d.cache + at, buffer, count);
                    LIB_OK(subtract(buffer, d.dim, w, X + c, n, R));
                }
            return 0;
        };

        std::vector<C32> hostR((size_t)maxdim * nrhs), hostB((size_t)n * nrhs);
        get(hostB.data(), B, sizeof(C32) * hostB.size());
        std::vector<double> bn(nrhs, 0.0);
        for (int j = 0; j < nrhs; ++j)
            for (int i = 0; i < n; ++i) { const C32 v = hostB[i + (size_t)n * j]; bn[j] += (double)v.re * v.re + (double)v.im * v.im; }
        double bnorm = 0;
        for (double v : bn) bnorm += v;
        bnorm = std::sqrt(bnorm);

        double res = 0, resprev = 1e300, upd1 = 0;
        *info = 0;
        const bool verbose = getenv("MSSPEC_SWEEP_VERBOSE") && getenv("MSSPEC_SWEEP_VERBOSE")[0] == '1';
        for (int it = 1;; ++it) {
            double upd = 0;
            for (Domain &d : dom) {
                LIB_OK(local_residual(d, true));
                int status = 0;
                if (gpu) {
                    LIB_OK(cusolverDnCgetrs(solver, CUBLAS_OP_N, d.dim, nrhs, (cuComplex *)d.lu, d.dim, d.piv, (cuComplex *)R, d.dim, dinfo));
                    update_kernel<<<blocks((size_t)d.dim * nrhs), 256>>>(X, n, d.idx, d.dim, nrhs, R, (float)in.beta);
                } else {
                    cgetrs_("N", &d.dim, &nrhs, d.lu, &d.dim, d.piv, R, &d.dim, &status, 1);
                    for (int j = 0; j < nrhs; ++j)
                        for (int i = 0; i < d.dim; ++i) {
                            C32 &x = X[d.idx[i] + (size_t)n * j];
                            x.re += (float)in.beta * R[i + (size_t)d.dim * j].re;
                            x.im += (float)in.beta * R[i + (size_t)d.dim * j].im;
                        }
                }
                if (in.restol > 0) {
                    get(hostR.data(), R, sizeof(C32) * (size_t)d.dim * nrhs);
                    for (size_t k = 0; k < (size_t)d.dim * nrhs; ++k)
                        upd += in.beta * in.beta * ((double)hostR[k].re * hostR[k].re + (double)hostR[k].im * hostR[k].im);
                }
            }
            if (in.restol > 0) {
                upd = std::sqrt(upd) / std::max(bnorm, 1e-300);
                if (it == 1) upd1 = upd;
                if (upd != upd || upd > 10.0 * std::max(upd1, 1e-300)) { printf(" MS_SWEEP_GPU update grows at order %d\n", it); *info = 1; break; }
            }
            if (!verbose && it < in.order) continue;
            std::vector<double> rn(nrhs, 0.0);
            for (Domain &d : dom) {
                LIB_OK(local_residual(d, !(narrow && in.restol > 0)));
                get(hostR.data(), R, sizeof(C32) * (size_t)d.dim * nrhs);
                for (int j = 0; j < nrhs; ++j)
                    for (int i = 0; i < d.dim; ++i)
                        if (d.owned[i]) { const C32 v = hostR[i + (size_t)d.dim * j]; rn[j] += (double)v.re * v.re + (double)v.im * v.im; }
            }
            res = 0;
            for (int j = 0; j < nrhs; ++j)
                if (bn[j] > 0) { const double r = std::sqrt(rn[j] / bn[j]); if (r != r) res = 1e300; else res = std::max(res, r); }
            printf(" MS_SWEEP_GPU order,beta,max rel residual = %d %.6f %.16e\n", it, in.beta, res);
            if (it >= in.order) {
                if (in.restol <= 0 || res <= in.restol) break;
                if (res > 10.0 || it >= in.maxord || (it > in.order && res > 0.9 * resprev)) {
                    printf(" MS_SWEEP_GPU not converged: order %d residual %.6e\n", it, res); *info = 1; break;
                }
                resprev = res;
            }
        }
        *residual = res;
        if (*info == 0) {
            std::vector<C32> hostX((size_t)n * nrhs);
            get(hostX.data(), X, sizeof(C32) * hostX.size());
            for (int j = 0; j < nrhs; ++j)
                for (int i = 0; i < n; ++i) in.B[i + (size_t)in.ldb * j] = {(double)hostX[i + (size_t)n * j].re, (double)hostX[i + (size_t)n * j].im};
        }
        if (gpu) CUDA_OK(cudaGetLastError());
        const double t3 = now();
        static const char *const name[] = {"single", "tf32", "fp16", "bf16"};
        printf(" MS_SWEEP_GPU device=%s precision=%s n=%d nrhs=%d domains=%d cached=%d chunk=%d\n", gpu ? "gpu" : "cpu_stored",
               name[in.format], n, nrhs, ng, ncached, chunk);
        if (in.format == FP16) printf(" MS_SWEEP_GPU largest fp16 block scale = %.4e\n", maxabs);
        printf(" MS_SWEEP_GPU seconds factor=%.4f cache=%.4f passes=%.4f total=%.4f peak_alloc_mib=%.1f\n",
               t1 - t0, t2 - t1, t3 - t2, t3 - t0, peak / 1048576.0);
        fflush(stdout);
        return 0;
    }

    C32 *upload_rhs() {
        std::vector<C32> tmp((size_t)in.n * in.nrhs);
        for (int j = 0; j < in.nrhs; ++j)
            for (int i = 0; i < in.n; ++i) { const Z v = in.B[i + (size_t)in.ldb * j]; tmp[i + (size_t)in.n * j] = {(float)v.re, (float)v.im}; }
        return copy_in(tmp);
    }
};

}  // namespace

extern "C" int ms_sweep_cpu64(int nat, int n, int nrhs, int ldb, int lm, int ntype,
                              const int *atom_q, const int *atype, const int *abase, const void *tl, const double *gnt,
                              const void *yp, const void *hp, int ng, const int *gmem, const int *gstart,
                              int order, double beta, double restol, int maxord, void *B, double *residual, int *info);

// device: 1 GPU, 0 CPU (stored-matrix control). format: 0 single, 1 tf32, 2 fp16, 3 bf16 (1-3 on the GPU only),
// 4 double (CPU only).
// Returns 0 when it ran; info as in MS_SWEEP_GRP (0 solved, 1 not converged with B untouched, -2 singular domain
// block). Any other failure returns -1.
extern "C" int ms_sweep_ext(int device, int format, int nat, int n, int nrhs, int ldb, int lm, int ntype,
                            const int *atom_q, const int *atype, const int *abase, const void *tl, const double *gnt,
                            const void *yp, const void *hp, int ng, const int *gmem, const int *gstart,
                            int order, double beta, double restol, int maxord, void *B, double *residual, int *info) {
    if (format == 4 && device == 0)
        return ms_sweep_cpu64(nat, n, nrhs, ldb, lm, ntype, atom_q, atype, abase, tl, gnt, yp, hp, ng, gmem, gstart,
                              order, beta, restol, maxord, B, residual, info);
    if (format < SINGLE || format > BF16 || (device != 1 && format != SINGLE)) {
        fprintf(stderr, "MS_SWEEP_GPU: format %d is not available on this device\n", format);
        return -1;
    }
    Input in = {format, nat, n, nrhs, ldb, lm, ntype, ng, order, maxord, atom_q, atype, abase, gmem, gstart,
                (const Z *)tl, (const Z *)yp, (const Z *)hp, gnt, beta, restol, (Z *)B};
    Solver s(in, device == 1);
    return s.run(residual, info);
}
