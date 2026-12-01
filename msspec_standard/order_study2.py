"""Tune the outward group sweep: shell width, relaxation, group size, exact core start."""
import sys, numpy as np
from benchmark_round3 import load, record
from always_convergent_series import (system_matrix, group_sweep_series, shell_groups, block_norms, local_cost,
    outward_partition_groups, shell_partition_groups, core_start)
MAXORD = 6
for name in sys.argv[1:] or ["Au", "Pt", "Ir", "AlN", "GaAs200"]:
    K, sizes, xyz = load(name); n = K.shape[0]; na = len(sizes); A = system_matrix(K)
    B = np.zeros((n, 9), dtype=complex); B[np.arange(9), np.arange(9)] = 1
    exact = np.linalg.solve(A, B); sc = np.linalg.norm(exact); C = block_norms(K, sizes)
    print(f"== {name}", flush=True)
    def go(label, groups, omega=1.0, x0=None):
        h, ppo = group_sweep_series(A, B, sizes, groups, MAXORD, omega=omega, x0=x0)
        dim, ratio = local_cost(groups, sizes, n)
        record(name, f"{label} [{len(groups)} grp]", h, exact, sc, ppo, f"max local {dim}, cost {ratio:.4f} n^3")
    for tol in (0.15, 0.4, 0.8, 1.5):
        go(f"shells tol={tol}", shell_groups(xyz, tol))
    for om in (0.9, 1.1, 1.2):
        go(f"shells tol=0.15 w={om}", shell_groups(xyz, 0.15), om)
    for g in (4, 8, 16):
        if g < na: go(f"shell-partition g={g}", shell_partition_groups(C, xyz, g))
    for g in (8, 16):
        if g < na: go(f"outward coupling partition g={g}", outward_partition_groups(C, xyz, g))
    for rad in (4.0, 6.0):
        x0, nc = core_start(A, B, sizes, xyz, rad)
        if 1 < nc < na: go(f"core r={rad} ({nc} at) + shells", shell_groups(xyz, 0.15), x0=x0)
