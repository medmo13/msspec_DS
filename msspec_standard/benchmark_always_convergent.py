"""Benchmark the normal-equation (always-convergent) series on real kernels.

Usage: python benchmark_always_convergent.py [kernel.bin ...]
Default: every *_kernel.bin under msspec_algo/order_sweep/arnoldi/matrices.
Kernel .bin format: int32 n, then n*n complex128 column-major.
"""

from __future__ import annotations

import csv
import pathlib
import re
import struct
import sys
import time

import numpy as np

from always_convergent_series import (
    block_jacobi, chebyshev_normal_series, extreme_singular_values,
    landweber_series, system_matrix,
)
from renormalization_experiment import g1_matrix, spectral_radius

ROOT = pathlib.Path("external/msspec_algo/order_sweep/arnoldi")
HERE = pathlib.Path(__file__).resolve().parent


def load_kernel(path: pathlib.Path):
    raw = path.read_bytes()
    n = struct.unpack("<i", raw[:4])[0]
    K = np.frombuffer(raw, dtype="<c16", offset=4, count=n * n)
    K = K.reshape((n, n), order="F").copy()
    log = path.parent.parent / "logs" / f"{path.stem.replace('_kernel', '')}_eig_matrix_export.log"
    lmax = None
    if log.exists():
        m = re.search(r"FINAL LMAX\s*=\s*(\d+)", log.read_text(errors="replace"))
        lmax = int(m.group(1)) if m else None
    return K, lmax


def orders_to(errors, tol):
    for i, e in enumerate(errors):
        if e < tol:
            return i
    return None


def best_affine_rho(eig):
    best = np.inf
    for w in np.linspace(0.02, 1.0, 50):
        best = min(best, np.max(np.abs(1 + w * (eig - 1))))
    return float(best)


def run(path, order=60):
    K, lmax = load_kernel(path)
    n = K.shape[0]
    A = system_matrix(K)
    nrhs = min(9, n)
    B = np.zeros((n, nrhs), dtype=complex)
    B[np.arange(nrhs), np.arange(nrhs)] = 1.0
    t0 = time.perf_counter()
    exact = np.linalg.solve(A, B)
    t_lu = time.perf_counter() - t0
    eig = np.linalg.eigvals(K)
    row = dict(material=path.stem.replace("_kernel", ""), n=n,
               rho_K=float(np.max(np.abs(eig))), rho_affine=best_affine_rho(eig))
    scale = np.linalg.norm(exact)

    def errs(hist):
        return [np.linalg.norm(h - exact) / scale for h in hist]

    for tag, M, rhs in (("plain", A, B), ("bjac", None, None)):
        if tag == "bjac":
            P = block_jacobi(A, (lmax + 1) ** 2 if lmax is not None else 0)
            if P is None:
                row.update(kappa_bjac=None, cheb_rate_bjac=None,
                           err_cheb_bjac=None, ord1e2_bjac=None)
                continue
            M, rhs = P @ A, P @ B
        lo, hi = extreme_singular_values(M)
        kappa = np.sqrt(hi / lo)
        t0 = time.perf_counter()
        hist, rate = chebyshev_normal_series(M, rhs, order, lo, hi / 1.05)
        t_it = time.perf_counter() - t0
        e = errs(hist)
        lw = errs(landweber_series(M, rhs, order, 1.0 / hi))
        sfx = "" if tag == "plain" else "_bjac"
        row.update({
            f"rho_landweber{sfx}": 1 - 1 / kappa ** 2,
            f"kappa{sfx}": kappa,
            f"cheb_rate{sfx}": rate,
            f"err_landweber{sfx}": lw[-1],
            f"err_cheb{sfx}": e[-1],
            f"ord1e2{sfx}": orders_to(e, 1e-2),
            f"ord1e3{sfx}": orders_to(e, 1e-3),
            f"t_iter{sfx}": t_it,
        })
        if tag == "plain":
            row["err_curve"] = e
    row["t_lu"] = t_lu
    return row


def main(argv):
    paths = [pathlib.Path(a) for a in argv] or sorted((ROOT / "matrices").glob("*_kernel.bin"))
    rows = []
    for p in paths:
        r = run(p)
        rows.append(r)
        print({k: (round(v, 4) if isinstance(v, float) else v)
               for k, v in r.items() if k != "err_curve"}, flush=True)
    fields = sorted({k for r in rows for k in r if k != "err_curve"},
                    key=lambda k: (k not in ("material", "n", "rho_K"), k))
    with (HERE / "always_convergent_results.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        plt.figure(figsize=(6, 4))
        for r in rows:
            plt.semilogy(r["err_curve"], label=f"{r['material']} (rho_K={r['rho_K']:.2f})")
        plt.xlabel("order (A and A^H passes)")
        plt.ylabel("relative error vs LU")
        plt.legend(fontsize=7)
        plt.tight_layout()
        plt.savefig(HERE / "always_convergent_convergence.png", dpi=130)
    except Exception as exc:  # plotting is optional
        print("plot skipped:", exc)


if __name__ == "__main__":
    main(sys.argv[1:])
