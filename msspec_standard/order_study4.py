"""Geometric grouping (no matrix entries needed) vs coupling-norm grouping."""
import sys, numpy as np
from benchmark_round3 import load, record
from always_convergent_series import (system_matrix, group_sweep_series, block_norms, local_cost, outward_partition_groups)
for name in sys.argv[1:] or ["Au", "Pt", "Ir", "AlN", "GaAs200"]:
    K, sizes, xyz = load(name); n = K.shape[0]; na = len(sizes); A = system_matrix(K)
    B = np.zeros((n, 9), dtype=complex); B[np.arange(9), np.arange(9)] = 1
    exact = np.linalg.solve(A, B); sc = np.linalg.norm(exact); C = block_norms(K, sizes)
    r = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=2); np.fill_diagonal(r, np.inf)
    Cgeo = 1.0 / r
    print("==", name, flush=True)
    for g in sorted({min(8, na - 1), min(16, na - 1), min(32, na - 1), max(8, na // 6)}):
        if g >= na: continue
        for label, M in (("coupling", C), ("geometric 1/r", Cgeo)):
            gr = outward_partition_groups(M, xyz, g)
            h, ppo = group_sweep_series(A, B, sizes, gr, 4)
            dim, ratio = local_cost(gr, sizes, n)
            record(name, f"{label} g={g} [{len(gr)} grp]", h, exact, sc, ppo, f"max local {dim}, cost {ratio:.4f}")
