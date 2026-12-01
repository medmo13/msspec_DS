"""Round-2 benchmark: numerical-range step, deflation, SOR/SSOR on real kernels.

Error = relative Frobenius norm vs dense LU on 9 unit absorber columns.
'passes' = orders x kernel passes per order (SSOR costs 2 per order).
"""
import csv, pathlib, sys, time
import numpy as np
import benchmark_always_convergent as bm
from benchmark_sweep import block_sizes, first
from always_convergent_series import (deflated_series, numerical_range_step,
    richardson_series, sor_sweep_series, sweep_system, sweep_series, system_matrix)

D = pathlib.Path(__file__).resolve().parent / "divergent_kernels"
ORDER = 80
rows = []

def rec(name, method, errs, passes_per_order=1, **extra):
    r = dict(material=name, method=method, ord1e2=first(errs, 1e-2), ord1e3=first(errs, 1e-3),
             passes1e3=None if first(errs, 1e-3) is None else first(errs, 1e-3) * passes_per_order,
             err_final=float(errs[-1]), **extra)
    rows.append(r); print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)

for name in sys.argv[1:] or ["Au", "Pt", "AlN", "Ir"]:
    K, _ = bm.load_kernel(D / "matrices" / f"{name}_kernel.bin"); n = K.shape[0]
    sizes = block_sizes(name); A = system_matrix(K)
    B = np.zeros((n, 9), dtype=complex); B[np.arange(9), np.arange(9)] = 1
    exact = np.linalg.solve(A, B); sc = np.linalg.norm(exact)
    e = lambda h: [np.linalg.norm(x - exact) / sc for x in h]
    M, c, perm = sweep_system(A, B, sizes)
    inv = np.empty_like(perm); inv[perm] = np.arange(n)
    back = lambda h: [x[inv] for x in h]
    # 1. numerical-range step (proven) on A and on the sweep operator
    for tag, mat, rhs, unperm in (("A", A, B, False), ("sweep", M, c, True)):
        t0 = time.perf_counter(); res = numerical_range_step(mat); t = time.perf_counter() - t0
        if res is None:
            rec(name, f"W-step[{tag}]", [1.0] * 2, note="0 in W: no proven step", t_setup=t)
            continue
        alpha, bound, d = res
        h = richardson_series(mat, rhs, alpha, 400)
        h = back(h) if unperm else h
        rec(name, f"W-step[{tag}]", e(h), proven_bound=bound, d=d, t_setup=t)
    # 2. deflation on Watson series and on the sweep series
    for tag, G, rhs, unperm in (("watson", K, B, False), ("sweep", np.eye(n) - M, c, True)):
        for k in (0, 1, 2, 4, 8):
            t0 = time.perf_counter(); h, info = deflated_series(G, rhs, k, ORDER); t = time.perf_counter() - t0
            h = back(h) if unperm else h
            rec(name, f"deflate[{tag}] k={k}", e(h), rho_after=info["rho_after"], cond=info["cond"], t_setup=t)
    # 3. SOR scan and SSOR
    best = None
    for om in (0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4):
        errs = e(sor_sweep_series(A, B, sizes, ORDER, omega=om))
        o = first(errs, 1e-3)
        if o is not None and (best is None or o < best[0]): best = (o, om, errs)
    if best: rec(name, f"SOR omega={best[1]}", best[2])
    for om in (0.8, 1.0, 1.2):
        rec(name, f"SSOR omega={om}", e(sor_sweep_series(A, B, sizes, ORDER, omega=om, symmetric=True)), passes_per_order=2)
    # reference
    rec(name, "sweep (omega=1)", e(sweep_series(A, B, sizes, ORDER)))

keys = sorted({k for r in rows for k in r}, key=lambda k: (k not in ("material", "method"), k))
with open("improvements_results.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
