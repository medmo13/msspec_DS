"""Matrix-level analysis of the exported kernels: spectrum of K (series) and of M (outward domain sweep).

For each kernel K (n x n, from MSSPEC_KERNEL_MATRIX_FILE) with A = I - K and B = identity columns of the emitter block:
  * eig(K), rho(K); eig(M) and rho(M) for the group sweep exactly as the Fortran code builds it
    (outward_geo_groups + default_group_atoms, omega = 0.8 and 1.0). M = I - P^-1 A, P = D/omega + L (group blocks).
  * relative error ||X_k - X|| / ||X|| of the Neumann sum (k = 1..6 products with K) and of k sweep passes, against solve(A, B).
  * truncation order n >= log(eps)/log(rho) - 1 for eps = 0.1 and 0.01, for K and for M.
  * order predictor: rho estimated with 10 passes of the sweep on a random start vector (b = 0, power method), against eig.
  * ablations at matrix level: group size g, omega, group order (outward / inward / random).
Each kernel runs in its own process under /usr/bin/time. Output: pool_kernels/spectra/<id>.{npz,json}, paper_spectra.csv.
Usage: python paper_spectra.py [--only ID]
"""
import argparse, csv, json, pathlib, re, struct, subprocess, sys, time
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
STD = HERE.parent / "msspec_standard"
sys.path.insert(0, str(STD))
from always_convergent_series import group_sweep_series, outward_geo_groups, default_group_atoms

PK = HERE / "pool_kernels"
OLD = STD / "divergent_kernels"
PY = STD / "_venv" / "bin" / "python"
OMEGAS = [0.6, 0.7, 0.8, 0.9, 1.0]
GSIZES = [1, 4, 8, "auto", 32, 64]
KMAX = 6
REDO = {"r_1738_s_0484_ke_55.16_GaP_zincblende_o_1m2m2_phi_264.0"}


def kernel_paths(sid):
    if (PK / "matrices" / f"{sid}_kernel.bin").exists():
        return PK / "matrices" / f"{sid}_kernel.bin", PK / "matrices" / f"{sid}_cluster.clu", PK / "runs" / sid / "stdout.log"
    return (OLD / "matrices" / f"{sid}_kernel.bin", OLD / "matrices" / f"{sid}_cluster.clu",
            OLD / "logs" / f"{sid}_eig_matrix_export.log")


def load(sid):
    kpath, cpath, lpath = kernel_paths(sid)
    raw = kpath.read_bytes()
    n = struct.unpack("<i", raw[:4])[0]
    K = np.frombuffer(raw, dtype="<c16", offset=4, count=n * n).reshape((n, n), order="F").copy()
    atoms = [l.split() for l in cpath.read_text().splitlines()[1:] if l.strip()]
    xyz = np.array([[float(v) for v in a[3:6]] for a in atoms]); proto = [int(a[6]) for a in atoms]
    lmax = {}
    for m in re.finditer(r"PROTOTYPICAL ATOM No\s+(\d+)\s+INITIAL LMAX =\s*\d+\s+FINAL LMAX =\s*(\d+)", lpath.read_text(errors="replace")):
        lmax[int(m.group(1))] = int(m.group(2))
    if not lmax:   # imposed lmax (prod3000 pool runs): "lmax =  8 on center =  3"
        for m in re.finditer(r"lmax =\s*(\d+) on center =\s*(\d+)", lpath.read_text(errors="replace")):
            lmax[int(m.group(2))] = int(m.group(1))
    sizes = [(lmax[p] + 1) ** 2 for p in proto]
    assert sum(sizes) == n, f"{sid}: block sizes sum {sum(sizes)} != n {n}"
    return K, np.array(sizes), xyz


def sweep_matrix(A, sizes, groups, omega):
    """Iteration matrix M = I - P^-1 A in the group index order (returns M and the permutation), P = D/omega + L (group blocks, group order)."""
    off = np.concatenate([[0], np.cumsum(sizes)])
    idx = [np.concatenate([np.arange(off[a], off[a + 1]) for a in g]) for g in groups]
    perm = np.concatenate(idx)
    Ap = A[np.ix_(perm, perm)]
    goff = np.concatenate([[0], np.cumsum([len(i) for i in idx])])
    P = np.zeros_like(Ap)
    for i in range(len(idx)):
        s, e = goff[i], goff[i + 1]
        P[s:e, :s] = Ap[s:e, :s]
        P[s:e, s:e] = Ap[s:e, s:e] / omega
    # block lower triangular system: solve for P^-1 Ap
    return np.eye(len(perm)) - np.linalg.solve(P, Ap), perm


def rel_err(h, X):
    return [float(np.linalg.norm(x - X) / np.linalg.norm(X)) for x in h]


def neumann(K, B, kmax):
    x = np.zeros_like(B); out = [x]
    for _ in range(kmax):
        x = K @ x + B; out.append(x)
    return out


def trunc_order(rho, eps):
    return float(np.log(eps) / np.log(rho) - 1) if 0 < rho < 1 else float("inf")


def rho_of(M):
    return float(np.max(np.abs(np.linalg.eigvals(M))))


def predictor(A, sizes, groups, omega, passes=10, seed=0):
    """Power-method estimate of rho(M) without forming M: sweep with b = 0 from a random vector, ratio of norms."""
    rng = np.random.default_rng(seed)
    x = rng.standard_normal((A.shape[0], 1)) + 1j * rng.standard_normal((A.shape[0], 1))
    z = np.zeros_like(x)
    hist, _ = group_sweep_series(A, z, sizes, groups, passes, omega=omega, x0=x)
    nrm = [np.linalg.norm(h) for h in hist]
    ratios = [nrm[i + 1] / nrm[i] for i in range(passes)]
    return float(np.exp(np.mean(np.log(ratios[-3:])))), ratios


def analyse(sid):
    t0 = time.perf_counter()
    K, sizes, xyz = load(sid)
    n, nat = K.shape[0], len(sizes)
    A = np.eye(n) - K
    B = np.zeros((n, int(sizes[0])), dtype=complex); B[np.arange(sizes[0]), np.arange(sizes[0])] = 1
    X = np.linalg.solve(A, B)
    eK = np.linalg.eigvals(K); rhoK = float(np.max(np.abs(eK)))
    g = default_group_atoms(nat)
    groups = outward_geo_groups(xyz, g)
    res = dict(id=sid, n=n, natoms=nat, rho_K=rhoK, group_atoms=g, ngroups=len(groups))
    out = {"eig_K": eK}
    for om in (0.8, 1.0):
        M, perm = sweep_matrix(A, sizes, groups, om)
        e = np.linalg.eigvals(M); out[f"eig_M_w{om}"] = e
        res[f"rho_M_w{om}"] = float(np.max(np.abs(e)))
        if om == 0.8:     # the matrix form must reproduce the sweep: apply M to a random vector
            rng = np.random.default_rng(1); v = rng.standard_normal((n, 1)) + 0j
            h, _ = group_sweep_series(A, np.zeros_like(v), sizes, groups, 1, omega=om, x0=v)
            res["check_M_vs_sweep"] = float(np.linalg.norm(M @ v[perm] - h[1][perm]) / np.linalg.norm(h[1]))
    # error against order: Neumann (k products with K) and sweep (k passes)
    res["err_neumann"] = rel_err(neumann(K, B, KMAX), X)
    for om in (0.8, 1.0):
        h, _ = group_sweep_series(A, B, sizes, groups, KMAX, omega=om)
        res[f"err_sweep_w{om}"] = rel_err(h, X)
    for eps in (0.1, 0.01):
        res[f"order_K_{eps}"] = trunc_order(rhoK, eps); res[f"order_M_{eps}"] = trunc_order(res["rho_M_w0.8"], eps)
    # order predictor
    est, ratios = predictor(A, sizes, groups, 0.8)
    res["rho_M_est"] = est; res["est_ratios"] = ratios
    # ablations at matrix level (error after 3 passes, rho(M))
    abl = []
    for gs in GSIZES:
        gg = default_group_atoms(nat) if gs == "auto" else min(gs, nat)
        grp = outward_geo_groups(xyz, gg)
        h, _ = group_sweep_series(A, B, sizes, grp, 3, omega=0.8)
        abl.append(dict(kind="group_atoms", value=str(gs), ngroups=len(grp), rho_M=rho_of(sweep_matrix(A, sizes, grp, 0.8)[0]),
                        err3=rel_err(h, X)[3]))
    for om in OMEGAS:
        h, _ = group_sweep_series(A, B, sizes, groups, 3, omega=om)
        abl.append(dict(kind="omega", value=str(om), ngroups=len(groups), rho_M=rho_of(sweep_matrix(A, sizes, groups, om)[0]),
                        err3=rel_err(h, X)[3]))
    rng = np.random.default_rng(2)
    orders = {"outward": groups, "inward": groups[::-1],
              "random": [groups[i] for i in rng.permutation(len(groups))]}
    for name, grp in orders.items():
        h, _ = group_sweep_series(A, B, sizes, grp, 3, omega=0.8)
        abl.append(dict(kind="group_order", value=name, ngroups=len(grp), rho_M=rho_of(sweep_matrix(A, sizes, grp, 0.8)[0]),
                        err3=rel_err(h, X)[3]))
    res["ablation"] = abl
    res["analysis_s"] = time.perf_counter() - t0
    (PK / "spectra").mkdir(exist_ok=True)
    np.savez(PK / "spectra" / f"{sid}.npz", **out)
    (PK / "spectra" / f"{sid}.json").write_text(json.dumps(res, indent=1))
    return res


def all_ids():
    ids = [r["id"] for r in csv.DictReader((PK / "kernel_export.csv").open()) if r["status"] == "ok"]
    return ids + ["Au", "Pt", "Ir", "AlN", "GaAs200"]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--only"); ap.add_argument("--inner", action="store_true")
    args = ap.parse_args()
    if args.inner:
        r = analyse(args.only)
        print(f"{r['id']} n={r['n']} rhoK={r['rho_K']:.3f} rhoM(0.8)={r['rho_M_w0.8']:.3f} check={r['check_M_vs_sweep']:.1e}")
        return
    ids = [args.only] if args.only else all_ids()
    rows = []
    for k, sid in enumerate(ids, 1):
        tf = PK / "spectra" / f"{sid}.time"
        if not args.only and tf.exists() and (PK / "spectra" / f"{sid}.json").exists() and sid not in REDO:
            w, m = tf.read_text().split()[-2:]      # keep the finished analysis and its measured time/RSS
            r = json.loads((PK / "spectra" / f"{sid}.json").read_text()); r.update(wall_s=w, peak_rss_mib=round(float(m) / 1024, 1))
            rows.append(r); print(f"[{k}/{len(ids)}] {sid} kept", flush=True); continue
        tf = PK / "spectra" / f"{sid}.time"; tf.parent.mkdir(exist_ok=True)
        p = subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(tf), str(PY), __file__, "--inner", "--only", sid],
                           capture_output=True, text=True, env={"OMP_NUM_THREADS": "4", "PATH": "/usr/bin:/bin"})
        w, m = tf.read_text().split()[-2:]
        print(f"[{k}/{len(ids)} {100 * k // len(ids)}%] {p.stdout.strip() or p.stderr[-300:]}  wall {w} s, {float(m) / 1024:.0f} MiB", flush=True)
        if p.returncode == 0:
            r = json.loads((PK / "spectra" / f"{sid}.json").read_text()); r.update(wall_s=w, peak_rss_mib=round(float(m) / 1024, 1))
            rows.append(r)
    keys = ["id", "n", "natoms", "group_atoms", "ngroups", "rho_K", "rho_M_w0.8", "rho_M_w1.0", "rho_M_est", "check_M_vs_sweep",
            "order_K_0.1", "order_M_0.1", "order_K_0.01", "order_M_0.01", "wall_s", "peak_rss_mib"]
    with (HERE / "paper_spectra.csv").open("w", newline="") as f:
        wr = csv.writer(f); wr.writerow(keys + [f"err_neumann_k{i}" for i in range(1, KMAX + 1)] +
                                        [f"err_sweep_w0.8_k{i}" for i in range(1, KMAX + 1)] +
                                        [f"err_sweep_w1.0_k{i}" for i in range(1, KMAX + 1)])
        for r in rows:
            wr.writerow([r[k] for k in keys] + r["err_neumann"][1:] + r["err_sweep_w0.8"][1:] + r["err_sweep_w1.0"][1:])


if __name__ == "__main__":
    main()
