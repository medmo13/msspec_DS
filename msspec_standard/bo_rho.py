"""Bayesian optimisation of rho(K) over (material, energy, planes), rho from the MsSpec power method.

GP (numpy, Matern-5/2 on energy and planes, one-hot kernel on material) + expected improvement.
Usage: python bo_rho.py [n_init] [n_iter] [seed]. Results append to bo_rho/bo_results.csv (resumable).
"""
import csv, math, pathlib, sys
import numpy as np
from scipy.stats import norm
from bo_rho_eval import evaluate, materials, HERE

OUT = HERE / "bo_rho" / "bo_results.csv"
E_GRID = np.arange(5.0, 100.5, 1.0)
P_GRID = np.arange(3, 7)            # planes 3..6
MATS = materials()
FIELDS = ["i", "phase", "material", "energy", "planes", "natoms", "rho", "seconds", "ok"]

def feat(m, e, p):
    return np.array([(e - 5) / 95.0, (p - 3) / 3.0, MATS.index(m)])

def matern52(r):
    s = math.sqrt(5) * r
    return (1 + s + s * s / 3.0) * np.exp(-s)

def kern(A, B, ls_e, ls_p, w_mat, sf):
    dE = (A[:, None, 0] - B[None, :, 0]) / ls_e
    dP = (A[:, None, 1] - B[None, :, 1]) / ls_p
    r = np.sqrt(dE ** 2 + dP ** 2)
    same = (A[:, None, 2] == B[None, :, 2]).astype(float)
    return sf * matern52(r) * (w_mat + (1 - w_mat) * same)   # w_mat = correlation between materials

def fit(X, y):
    best = None
    for ls_e in (0.05, 0.1, 0.2, 0.4):
        for ls_p in (0.3, 0.6, 1.2):
            for w in (0.0, 0.2, 0.5):
                K = kern(X, X, ls_e, ls_p, w, 1.0) + 1e-3 * np.eye(len(X))
                try: L = np.linalg.cholesky(K)
                except np.linalg.LinAlgError: continue
                a = np.linalg.solve(L.T, np.linalg.solve(L, y))
                nll = 0.5 * y @ a + np.log(np.diag(L)).sum()
                if best is None or nll < best[0]: best = (nll, ls_e, ls_p, w, L, a)
    return best

def propose(rows, tried, rng):
    X = np.array([feat(r["material"], r["energy"], r["planes"]) for r in rows]); y = np.array([r["rho"] for r in rows])
    mu0, sd0 = y.mean(), y.std() + 1e-9
    yn = (y - mu0) / sd0
    _, ls_e, ls_p, w, L, a = fit(X, yn)
    C = np.array([feat(m, e, p) for m in MATS for e in E_GRID for p in P_GRID])
    Ks = kern(C, X, ls_e, ls_p, w, 1.0)
    mu = Ks @ a
    v = np.linalg.solve(L, Ks.T)
    var = np.maximum(1.0 - (v ** 2).sum(0), 1e-9)
    s = np.sqrt(var)
    imp = mu - yn.max() - 0.01
    z = imp / s
    ei = imp * norm.cdf(z) + s * norm.pdf(z)
    for idx in np.argsort(-ei):
        m = MATS[int(C[idx, 2])]; e = 5 + C[idx, 0] * 95; p = 3 + round(C[idx, 1] * 3)
        if (m, float(e), int(p)) not in tried: return m, float(round(e, 1)), int(p), (ls_e, ls_p, w)

def load():
    if not OUT.exists(): return []
    return [dict(material=r["material"], energy=float(r["energy"]), planes=int(r["planes"]), rho=float(r["rho"]),
                 natoms=int(r["natoms"]), ok=r["ok"] == "True") for r in csv.DictReader(OUT.open())]

def main(n_init=40, n_iter=100, seed=0):
    rng = np.random.default_rng(seed)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    new = not OUT.exists(); f = OUT.open("a", newline=""); w = csv.DictWriter(f, fieldnames=FIELDS)
    if new: w.writeheader()
    all_rows = load()
    tried = {(r["material"], r["energy"], r["planes"]) for r in all_rows}  # failed points count as done
    rows = [r for r in all_rows if r["ok"] and np.isfinite(r["rho"])]
    i = len(all_rows)
    def run(m, e, p, phase):
        nonlocal i
        tried.add((m, e, p))
        res = evaluate(m, e, p)
        w.writerow(dict(i=i, phase=phase, material=m, energy=e, planes=p, natoms=res["natoms"], rho=res["rho"],
                        seconds=round(res["seconds"], 1), ok=res["ok"])); f.flush()
        print(f"{i:3d} {phase:4s} {m:24s} E={e:6.1f} planes={p} atoms={res['natoms']:4d} rho={res['rho']:.4f} ({res['seconds']:.0f}s)", flush=True)
        if res["ok"] and np.isfinite(res["rho"]):
            rows.append(dict(material=m, energy=e, planes=p, rho=res["rho"]))
        i += 1
    for _ in range(max(0, n_init - len(rows))):
        run(MATS[rng.integers(len(MATS))], float(round(rng.uniform(5, 100), 1)), int(rng.choice(P_GRID)), "init")
    for _ in range(n_iter):
        m, e, p, hp = propose(rows, tried, rng)
        run(m, e, p, "bo")

if __name__ == "__main__":
    a = sys.argv[1:]
    main(int(a[0]) if a else 40, int(a[1]) if len(a) > 1 else 100, int(a[2]) if len(a) > 2 else 0)
