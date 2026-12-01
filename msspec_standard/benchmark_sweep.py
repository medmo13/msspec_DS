"""Compare the Gauss-Seidel sweep series with best-affine and normal-equation series.

Uses kernels + cluster files from export_divergent_kernels.py.
Error = relative Frobenius norm vs dense LU on 9 unit absorber columns.
"""
import csv, pathlib, re, sys
import numpy as np
import benchmark_always_convergent as bm
from always_convergent_series import (certified_series, chebyshev_normal_series,
    extreme_singular_values, sweep_series, system_matrix, block_sweep_operators)

D = pathlib.Path(__file__).resolve().parent / "divergent_kernels"

def block_sizes(name):
    rows = [l.split() for l in (D/"matrices"/f"{name}_cluster.clu").read_text().splitlines()[1:] if l.strip()]
    log = (D/"logs"/f"{name}_eig_matrix_export.log").read_text(errors="replace")
    lm = {int(a): int(c) for a, c in re.findall(
        r"PROTOTYPICAL ATOM No\s+(\d+)\s+INITIAL LMAX =\s+\d+\s+FINAL LMAX =\s+(\d+)", log)}
    return [(lm[int(r[6])] + 1) ** 2 for r in rows]

def first(errs, tol):
    return next((i for i, e in enumerate(errs) if e < tol), None)

def rich(A, B, om, order):
    x = np.zeros_like(B); out = [x]
    for _ in range(order):
        x = x + om * (B - A @ x); out.append(x)
    return out

def main(names):
    rows = []
    for name in names or ["Au", "Pt", "AlN", "Ir"]:
        K, _ = bm.load_kernel(D/"matrices"/f"{name}_kernel.bin"); n = K.shape[0]
        sizes = block_sizes(name); A = system_matrix(K)
        B = np.zeros((n, 9), dtype=complex); B[np.arange(9), np.arange(9)] = 1
        exact = np.linalg.solve(A, B); sc = np.linalg.norm(exact)
        e = lambda h: [np.linalg.norm(x - exact) / sc for x in h]
        eig = np.linalg.eigvals(K)
        oms = np.linspace(0.02, 1, 99)
        om = oms[np.argmin([np.max(np.abs(1 + w * (eig - 1))) for w in oms])]
        order = 80
        aff = e(rich(A, B, om, order))
        sw = e(sweep_series(A, B, sizes, order))
        hist, method = certified_series(A, B, sizes, order)
        lo, hi = extreme_singular_values(A)
        ch = e(chebyshev_normal_series(A, B, order, lo, hi / 1.05)[0])
        r = dict(material=name, n=n, rho_K=float(np.max(np.abs(eig))), omega=float(om), certified_method=method)
        for tag, c in (("affine", aff), ("sweep", sw), ("normal_cheb", ch)):
            r[f"{tag}_ord1e2"] = first(c, 1e-2); r[f"{tag}_ord1e3"] = first(c, 1e-3); r[f"{tag}_err{order}"] = c[-1]
        rows.append(r); print(r, flush=True)
    with (pathlib.Path(__file__).resolve().parent / "sweep_results.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    main(sys.argv[1:])
