"""Round 3: how few operator passes do group / ordered / extrapolated series need?

Error is relative Frobenius norm vs dense LU on the absorber unit columns.
'passes' = rows of A applied relative to one full pass (overlap and backward sweeps count).
Usage: python benchmark_round3.py [Name ...]  (default Au Pt AlN Ir GaAs200)
"""
import csv, pathlib, sys, time
import numpy as np
import benchmark_always_convergent as bm
from benchmark_sweep import block_sizes
from always_convergent_series import (system_matrix, sweep_series, sor_sweep_series, plane_groups,
    block_norms, patch_groups, coupling_order, forward_weight, group_sweep_series, core_start, rre,
    partition_groups, z_order, zpartition_groups, plane_partition_groups, local_cost)

D = pathlib.Path(__file__).resolve().parent / "divergent_kernels"
MAXORD = 8
rows_out = []

def load(name):
    K, _ = bm.load_kernel(D / "matrices" / f"{name}_kernel.bin")
    sizes = block_sizes(name)
    clu = [l.split() for l in (D / "matrices" / f"{name}_cluster.clu").read_text().splitlines()[1:] if l.strip()]
    xyz = np.array([[float(v) for v in r[3:6]] for r in clu])
    return K, sizes, xyz

def err_at(hist, exact, sc, passes_per_order):
    """error after at most p passes for p = 1, 2, 3 (None if not even one order fits)."""
    out = {}
    for p in (1, 2, 3):
        m = int(np.floor(p / passes_per_order + 1e-9))
        out[p] = None if m < 1 else float(np.linalg.norm(hist[m] - exact) / sc)
    return out

def passes_to(hist, exact, sc, ppo, tol):
    for m in range(1, len(hist)):
        if np.linalg.norm(hist[m] - exact) / sc < tol:
            return m * ppo
    return None

def record(name, method, hist, exact, sc, ppo, setup="", extra=0):
    e = err_at(hist, exact, sc, ppo)
    r = dict(material=name, method=method, ppo=round(ppo, 3), err_1pass=e[1], err_2pass=e[2], err_3pass=e[3],
             pass10=passes_to(hist, exact, sc, ppo, 0.10), pass3=passes_to(hist, exact, sc, ppo, 0.03),
             pass1=passes_to(hist, exact, sc, ppo, 0.01), setup=setup)
    rows_out.append(r)
    f = lambda v: "  -   " if v is None else f"{100*v:6.2f}"
    print(f"{name:7s} {method:34s} ppo={ppo:5.2f}  err% @1/2/3 passes: {f(e[1])} {f(e[2])} {f(e[3])}   passes to 10/3/1%: "
          f"{r['pass10']}/{r['pass3']}/{r['pass1']}  {setup}", flush=True)

def run(name):
    K, sizes, xyz = load(name)
    n = K.shape[0]; na = len(sizes); A = system_matrix(K)
    nrhs = 9
    B = np.zeros((n, nrhs), dtype=complex); B[np.arange(nrhs), np.arange(nrhs)] = 1
    t0 = time.perf_counter(); exact = np.linalg.solve(A, B); tlu = time.perf_counter() - t0
    sc = np.linalg.norm(exact)
    print(f"== {name}: n={n}, atoms={na}, LU {tlu:.1f}s", flush=True)
    C = block_norms(K, sizes)
    o_file = list(range(na)); o_cpl = coupling_order(C)
    print(f"   forward weight: file order {forward_weight(C, o_file):.3f}  coupling order {forward_weight(C, o_cpl):.3f}", flush=True)
    # baselines
    for om in (1.0, 0.9):
        record(name, f"atom sweep, file order, w={om}", sweep_series(A, B, sizes, MAXORD) if om == 1.0
               else sor_sweep_series(A, B, sizes, MAXORD, omega=om), exact, sc, 1.0)
    # C: coupling-optimized order
    record(name, "atom sweep, coupling order", sweep_series(A, B, sizes, MAXORD, atom_order=o_cpl), exact, sc, 1.0)
    # control: atoms ordered by z (toward / away from the detector), no exact plane solves
    for desc in (False, True):
        record(name, f"atom sweep, z order {'down' if desc else 'up'}", sweep_series(A, B, sizes, MAXORD, atom_order=z_order(xyz, desc)), exact, sc, 1.0)
    # non-overlapping coupling partitions (cost = 1 pass per order)
    for gsz in (8,):
        if gsz >= na: continue
        gp = partition_groups(C, gsz)
        h, ppo = group_sweep_series(A, B, sizes, gp, MAXORD)
        record(name, f"partition g={gsz} ({len(gp)} groups)", h, exact, sc, ppo)
    # combinations: z-ordered partitions, partitions inside planes, with and without SOR omega
    for gsz in (4, 8, 12, 16):
        if gsz >= na: continue
        for label, gp in ((f"zpartition g={gsz}", zpartition_groups(C, xyz, gsz)),
                          (f"plane-partition g={gsz}", plane_partition_groups(C, xyz, gsz))):
            dim, ratio = local_cost(gp, sizes, n)
            for om in ((1.0, 0.9) if gsz == 8 else (1.0,)):
                h, ppo = group_sweep_series(A, B, sizes, gp, MAXORD, omega=om)
                record(name, f"{label}, w={om}", h, exact, sc, ppo, f"{len(gp)} groups, max local {dim}, local cost {ratio:.3f} n^3")
    # A: planes (RFS-like)
    for desc in (False, True):
        g = plane_groups(xyz, descending=desc)
        h, ppo = group_sweep_series(A, B, sizes, g, MAXORD)
        dim, ratio = local_cost(g, sizes, n)
        record(name, f"plane sweep {'down' if desc else 'up'} ({len(g)} planes)", h, exact, sc, ppo, f"max local {dim}, local cost {ratio:.3f} n^3")
    g = plane_groups(xyz)
    h, ppo = group_sweep_series(A, B, sizes, g, MAXORD, symmetric=True)
    record(name, "plane sweep symmetric (up+down)", h, exact, sc, ppo)
    # B: patches
    for k in (4,):
        if k + 1 > na or n > 3000: continue
        g = patch_groups(C, k)
        h, ppo = group_sweep_series(A, B, sizes, g, MAXORD)
        record(name, f"patch k={k}, file order", h, exact, sc, ppo, f"patch {k+1} atoms")
        gc = [g[i] for i in o_cpl]
        h, ppo = group_sweep_series(A, B, sizes, gc, MAXORD)
        record(name, f"patch k={k}, coupling order", h, exact, sc, ppo)
    # D: exact core start
    for rad in (5.0,):
        try:
            x0, nc = core_start(A, B, sizes, xyz, rad)
        except Exception as e:
            continue
        if nc < 2 or nc >= na: continue
        hh, _ = group_sweep_series(A, B, sizes, [[a] for a in range(na)], MAXORD, x0=x0)
        record(name, f"core r={rad} ({nc} atoms) + sweep", hh, exact, sc, 1.0, f"core {nc} atoms")
    # E: RRE on the sweep and on the plane sweep (passes = k+1 for k+1 differences from k+2 iterates, x0=0 free)
    for label, hist, ppo in (("atom sweep", sweep_series(A, B, sizes, MAXORD), 1.0),
                             ("plane sweep up", group_sweep_series(A, B, sizes, plane_groups(xyz), MAXORD)[0], 1.0)):
        for k in (1, 2, 3):
            if len(hist) < k + 2: continue
            xe = rre(hist, k)
            e = float(np.linalg.norm(xe - exact) / sc)
            passes = (k + 1) * ppo
            rows_out.append(dict(material=name, method=f"RRE k={k} of {label}", ppo=passes, err_1pass="", err_2pass="", err_3pass=e,
                                 pass10="", pass3="", pass1="", setup=f"uses x0..x{k+1}"))
            print(f"{name:7s} RRE k={k} of {label:20s} uses {k+1} passes: error {100*e:6.2f}%", flush=True)

if __name__ == "__main__":
    for nm in sys.argv[1:] or ["Au", "Pt", "AlN", "Ir"]:
        run(nm)
    keys = sorted({k for r in rows_out for k in r}, key=lambda k: (k not in ("material", "method"), k))
    with open("round3_results.csv", "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, restval=""); w.writeheader(); w.writerows(rows_out)
