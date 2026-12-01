// Domain sweep with stored matrix rows on the CPU in double precision (sweep_device='cpu_stored',
// sweep_precision='double'). Same elements, domains, pass and stopping rules as ms_sweep_gpu.cu, which holds the
// single-precision formats. This file is plain C++: no double-precision arithmetic runs on the GPU.
#include <cblas.h>
#include <omp.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <vector>

extern "C" {
void zgetrf_(const int *, const int *, void *, const int *, int *, int *);
void zgetrs_(const char *, const int *, const int *, const void *, const int *, const int *, void *, const int *, int *, size_t);
}

namespace {

typedef std::ptrdiff_t Offset;
struct Z { double re, im; };
struct Index { int atom, ip, l, m; };   // one row or column of the matrix: atom, local index l*l+l+m, l, m

struct Pair {
    const Z *tl;            // (lm1, ntype)
    const double *gnt;      // (nl, q, q)
    const Z *yp;            // (nlq, nat, nat)
    const Z *hp;            // (nl, nat, nat)
    const int *atype;       // (nat), 1-based
    int lm1, q, nl, nlq, nat;
};

inline Z element(const Pair &p, Index r, Index c) {
    Z out = {0, 0};
    if (r.atom == c.atom) {
        if (r.ip == c.ip) out.re = 1;
        return out;
    }
    const Offset pair = r.atom + (Offset)p.nat * c.atom;
    const Z *y = p.yp + p.nlq * pair, *h = p.hp + p.nl * pair;
    const double *g = p.gnt + p.nl * (r.ip + (Offset)p.q * c.ip);
    const int M = c.m - r.m, am = M < 0 ? -M : M;
    double sr = 0, si = 0;
    for (int L = r.l > c.l ? r.l - c.l : c.l - r.l; L <= r.l + c.l; L += 2) {
        if (am > L) continue;
        const Z a = h[L], b = y[L * L + L + M];
        const double w = g[L];
        sr += (a.re * b.re - a.im * b.im) * w;
        si += (a.re * b.im + a.im * b.re) * w;
    }
    const Z t = p.tl[r.l + p.lm1 * (p.atype[r.atom] - 1)];
    out.re = -(t.re * sr - t.im * si);
    out.im = -(t.re * si + t.im * sr);
    return out;
}

void assemble(const Pair &p, const Index *rows, int nr, const Index *cols, int nc, Z *A) {
#pragma omp parallel for schedule(static)
    for (int c = 0; c < nc; ++c)
        for (int r = 0; r < nr; ++r) A[r + (Offset)nr * c] = element(p, rows[r], cols[c]);
}

double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

struct Domain {
    int dim = 0;
    std::vector<int> global, piv;
    std::vector<char> owned;
    std::vector<Index> rows;
    std::vector<Z> lu, cache;
};

}  // namespace

// Returns 0 when it ran; info as in MS_SWEEP_GRP (0 solved, 1 not converged with B untouched, -2 singular domain
// block). std::bad_alloc is turned into -1.
extern "C" int ms_sweep_cpu64(int nat, int n, int nrhs, int ldb, int lm, int ntype,
                              const int *atom_q, const int *atype, const int *abase, const void *tl, const double *gnt,
                              const void *yp, const void *hp, int ng, const int *gmem, const int *gstart,
                              int order, double beta, double restol, int maxord, void *Bv, double *residual, int *info) try {
    const double t0 = now();
    Z *B = (Z *)Bv;
    const int lm1 = lm + 1, nl = 2 * lm + 1;
    const Pair p = {(const Z *)tl, gnt, (const Z *)yp, (const Z *)hp, atype, lm1, lm1 * lm1, nl, nl * nl, nat};
    auto indices = [&](const std::vector<int> &atoms, std::vector<Index> &v, std::vector<int> *global) {
        for (int a : atoms) {
            int ip = 0;
            for (int l = 0; ip < atom_q[a]; ++l)
                for (int m = -l; m <= l; ++m, ++ip) {
                    v.push_back({a, ip, l, m});
                    if (global) global->push_back(abase[a] + ip);
                }
        }
    };
    std::vector<int> everyone(nat);
    for (int a = 0; a < nat; ++a) everyone[a] = a;
    std::vector<Index> cols;
    indices(everyone, cols, nullptr);
    if ((int)cols.size() != n) { fprintf(stderr, "MS_SWEEP_GPU: dimension mismatch\n"); return -1; }

    std::vector<Domain> dom(ng);
    std::vector<char> seen(n, 0);
    int maxdim = 0;
    for (int g = 0; g < ng; ++g) {
        std::vector<int> atoms;
        for (int k = gstart[g]; k < gstart[g + 1]; ++k) atoms.push_back(gmem[k - 1] - 1);
        Domain &d = dom[g];
        indices(atoms, d.rows, &d.global);
        d.dim = (int)d.rows.size();
        maxdim = std::max(maxdim, d.dim);
        for (int i : d.global) { d.owned.push_back(!seen[i]); seen[i] = 1; }
        d.lu.resize((size_t)d.dim * d.dim);
        d.piv.resize(d.dim);
        assemble(p, d.rows.data(), d.dim, d.rows.data(), d.dim, d.lu.data());
        int status = 0;
        zgetrf_(&d.dim, &d.dim, d.lu.data(), &d.dim, d.piv.data(), &status);
        if (status != 0) { fprintf(stderr, "MS_SWEEP_GPU: singular domain block %d\n", g + 1); *info = -2; return 0; }
    }
    const double t1 = now();

    std::vector<Z> X((size_t)n * nrhs, Z{0, 0}), R((size_t)maxdim * nrhs);
    const char *env = getenv("MSSPEC_SWEEP_CHUNK_MIB");
    const double chunk_mib = env ? atof(env) : 256.0;
    const int chunk = (int)std::max(1.0, std::min((double)n, chunk_mib * 1048576.0 / (sizeof(Z) * (double)maxdim)));
    std::vector<Z> buffer((size_t)maxdim * chunk);
    env = getenv("MSSPEC_SWEEP_CACHE_MIB");
    double budget = env ? atof(env) : -1.0;
    if (budget < 0) budget = 1e12;
    double used = 0;
    int ncached = 0;
    for (Domain &d : dom) {
        const double need = sizeof(Z) * (double)d.dim * n / 1048576.0;
        if (used + need > budget) continue;
        d.cache.resize((size_t)d.dim * n);
        assemble(p, d.rows.data(), d.dim, cols.data(), n, d.cache.data());
        used += need;
        ++ncached;
    }
    const double t2 = now();

    // R = B_g - A_g X
    const Z minus = {-1, 0}, one = {1, 0};
    auto subtract = [&](const Z *A, int m, int k, const Z *x, Z *r) {
        cblas_zgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, m, nrhs, k, &minus, A, m, x, n, &one, r, m);
    };
    auto local_residual = [&](Domain &d) {
        for (int j = 0; j < nrhs; ++j)
            for (int i = 0; i < d.dim; ++i) R[i + (Offset)d.dim * j] = B[d.global[i] + (Offset)ldb * j];
        if (!d.cache.empty()) subtract(d.cache.data(), d.dim, n, X.data(), R.data());
        else
            for (int c = 0; c < n; c += chunk) {
                const int w = std::min(chunk, n - c);
                assemble(p, d.rows.data(), d.dim, cols.data() + c, w, buffer.data());
                subtract(buffer.data(), d.dim, w, X.data() + c, R.data());
            }
    };

    std::vector<double> bn(nrhs, 0.0);
    double bnorm = 0;
    for (int j = 0; j < nrhs; ++j) {
        for (int i = 0; i < n; ++i) { const Z v = B[i + (Offset)ldb * j]; bn[j] += v.re * v.re + v.im * v.im; }
        bnorm += bn[j];
    }
    bnorm = std::sqrt(bnorm);

    double res = 0, resprev = 1e300, upd1 = 0;
    *info = 0;
    const bool verbose = getenv("MSSPEC_SWEEP_VERBOSE") && getenv("MSSPEC_SWEEP_VERBOSE")[0] == '1';
    for (int it = 1;; ++it) {
        double upd = 0;
        for (Domain &d : dom) {
            local_residual(d);
            int status = 0;
            zgetrs_("N", &d.dim, &nrhs, d.lu.data(), &d.dim, d.piv.data(), R.data(), &d.dim, &status, 1);
            for (int j = 0; j < nrhs; ++j)
                for (int i = 0; i < d.dim; ++i) {
                    const Z v = R[i + (Offset)d.dim * j];
                    Z &x = X[d.global[i] + (Offset)n * j];
                    x.re += beta * v.re;
                    x.im += beta * v.im;
                    if (restol > 0) upd += beta * beta * (v.re * v.re + v.im * v.im);
                }
        }
        if (restol > 0) {
            upd = std::sqrt(upd) / std::max(bnorm, 1e-300);
            if (it == 1) upd1 = upd;
            if (upd != upd || upd > 10.0 * std::max(upd1, 1e-300)) { printf(" MS_SWEEP_GPU update grows at order %d\n", it); *info = 1; break; }
        }
        if (!verbose && it < order) continue;
        std::vector<double> rn(nrhs, 0.0);
        for (Domain &d : dom) {
            local_residual(d);
            for (int j = 0; j < nrhs; ++j)
                for (int i = 0; i < d.dim; ++i)
                    if (d.owned[i]) { const Z v = R[i + (Offset)d.dim * j]; rn[j] += v.re * v.re + v.im * v.im; }
        }
        res = 0;
        for (int j = 0; j < nrhs; ++j)
            if (bn[j] > 0) { const double r = std::sqrt(rn[j] / bn[j]); if (r != r) res = 1e300; else res = std::max(res, r); }
        printf(" MS_SWEEP_GPU order,beta,max rel residual = %d %.6f %.16e\n", it, beta, res);
        if (it >= order) {
            if (restol <= 0 || res <= restol) break;
            if (res > 10.0 || it >= maxord || (it > order && res > 0.9 * resprev)) {
                printf(" MS_SWEEP_GPU not converged: order %d residual %.6e\n", it, res); *info = 1; break;
            }
            resprev = res;
        }
    }
    *residual = res;
    if (*info == 0)
        for (int j = 0; j < nrhs; ++j)
            for (int i = 0; i < n; ++i) B[i + (Offset)ldb * j] = X[i + (Offset)n * j];
    const double t3 = now();
    printf(" MS_SWEEP_GPU device=cpu_stored precision=double n=%d nrhs=%d domains=%d cached=%d chunk=%d\n", n, nrhs, ng, ncached, chunk);
    printf(" MS_SWEEP_GPU seconds factor=%.4f cache=%.4f passes=%.4f total=%.4f\n", t1 - t0, t2 - t1, t3 - t2, t3 - t0);
    fflush(stdout);
    return 0;
} catch (const std::exception &e) {
    fprintf(stderr, "MS_SWEEP_GPU: %s\n", e.what());
    return -1;
}
