"""Which group ordering needs the fewest operator passes? (matrix level, all five clusters)"""
import sys, numpy as np
import benchmark_always_convergent as bm
from benchmark_round3 import load, record, rows_out
from always_convergent_series import (system_matrix, sweep_series, plane_groups, shell_groups, outward_plane_groups,
    group_sweep_series, block_norms, partition_groups, local_cost, z_order)
MAXORD = 6
for name in sys.argv[1:] or ["Au", "Pt", "Ir", "AlN", "GaAs200"]:
    K, sizes, xyz = load(name); n = K.shape[0]; na = len(sizes); A = system_matrix(K)
    B = np.zeros((n, 9), dtype=complex); B[np.arange(9), np.arange(9)] = 1
    exact = np.linalg.solve(A, B); sc = np.linalg.norm(exact)
    z = xyz[:, 2]; print(f"== {name}: emitter z = {z[0]:.2f}, z range {z.min():.2f}..{z.max():.2f}; atoms above emitter {(z > z[0] + 0.05).sum()}, same plane {(abs(z - z[0]) <= 0.05).sum()}, below {(z < z[0] - 0.05).sum()}", flush=True)
    variants = {
        "planes up": plane_groups(xyz), "planes down": plane_groups(xyz, descending=True),
        "planes outward from emitter": outward_plane_groups(xyz), "planes inward to emitter": outward_plane_groups(xyz, inward=True),
        "shells outward": shell_groups(xyz), "shells inward": shell_groups(xyz, inward=True),
    }
    for label, g in variants.items():
        h, ppo = group_sweep_series(A, B, sizes, g, MAXORD)
        dim, ratio = local_cost(g, sizes, n)
        record(name, f"{label} ({len(g)} groups)", h, exact, sc, ppo, f"max local {dim}")
    # emitter-first atom-level order by 3D distance (outward), for comparison
    d = np.linalg.norm(xyz - xyz[0], axis=1)
    record(name, "atoms outward by distance", sweep_series(A, B, sizes, MAXORD, atom_order=list(np.argsort(d, kind="stable"))), exact, sc, 1.0)
