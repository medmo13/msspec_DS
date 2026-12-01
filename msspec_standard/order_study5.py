import sys, numpy as np
from benchmark_round3 import load, record
from always_convergent_series import system_matrix, group_sweep_series, local_cost, outward_geo_groups, default_group_atoms
for name in sys.argv[1:] or ["Au", "Pt", "Ir", "AlN", "GaAs200"]:
    K, sizes, xyz = load(name); n = K.shape[0]; na = len(sizes); A = system_matrix(K)
    B = np.zeros((n, 9), dtype=complex); B[np.arange(9), np.arange(9)] = 1
    exact = np.linalg.solve(A, B); sc = np.linalg.norm(exact)
    g = default_group_atoms(na); gr = outward_geo_groups(xyz, g)
    h, ppo = group_sweep_series(A, B, sizes, gr, 4)
    dim, ratio = local_cost(gr, sizes, n)
    record(name, f"outward geometric g={g} [{len(gr)} grp]", h, exact, sc, ppo, f"max local {dim}, local cost {ratio:.4f} n^3")
