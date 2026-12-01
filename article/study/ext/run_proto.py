"""Matrix-level test of overlap and of adaptive relaxation against the plain sweep, on the exported matrices.

Error = max over right-hand sides of ||X_k - X_LU|| / ||X_LU|| after k passes (k = 1,2,3,4,6).
Overlap: each domain gets ov extra atoms; 'full' writes the whole domain correction back, 'restricted' only its own atoms.
Adaptive rules (one coefficient per right-hand side, applied to the whole pass, d_k = S(X_k) - X_k, X_{k+1} = X_k + a_k d_k):
  aitken  : a_k = -a_{k-1} <d_{k-1}, d_k - d_{k-1}> / ||d_k - d_{k-1}||^2 , a_1 = 1 (no extra pass)
  aitkenr : the same with the real part only
  halve   : the in-domain weight is halved (floor 0.3) when ||d_k|| > ||d_{k-1}|| (no extra pass)
  minres  : a_k minimises ||B - A (X_k + a d_k)|| (one extra operator pass per sweep, counted in pass_cost)
  krylov  : GMRES on (I - M) X = S(0), one sweep per Krylov vector (reference: k stored vectors)
Output proto.csv (resumable). Usage: python run_proto.py
"""
import csv, time
import numpy as np
from scipy.linalg import solve
from sweeplib import HERE, load, Sweep, rhs

KS = [1, 2, 3, 4, 6]
F = ["id", "g", "overlap", "write", "rule", "omega", "k", "err", "pass_cost"]


def plain(S, B, w, rule):
    X = np.zeros_like(B); out = {}
    a = np.ones(B.shape[1], complex); dp = None; wk = np.full(1, w)[0]; ndp = None
    for k in range(1, max(KS) + 1):
        d = S.one(X, B, wk) - X
        if rule in ("aitken", "aitkenr") and dp is not None:
            dd = d - dp
            den = np.sum(abs(dd) ** 2, axis=0)
            a = -a * np.sum(dp.conj() * dd, axis=0) / np.where(den == 0, 1, den)
            if rule == "aitkenr": a = a.real + 0j
        if rule == "minres":
            r = B - S.A @ X; q = S.A @ d
            den = np.sum(abs(q) ** 2, axis=0)
            a = np.sum(q.conj() * r, axis=0) / np.where(den == 0, 1, den)
        X = X + (d if rule in ("none", "halve") else d * a)
        if rule == "halve":
            nd = np.linalg.norm(d) / wk
            if ndp is not None and nd > ndp: wk = max(0.3, wk / 2)
            ndp = nd
        dp = d; out[k] = X
    return out


def krylov(S, B, w):
    """Left-preconditioned GMRES, column by column; the operator v -> v - M v is one homogeneous sweep (all columns at once)."""
    c = S.one(np.zeros_like(B), B, w)
    nrhs = B.shape[1]; beta = np.linalg.norm(c, axis=0)
    V = [c / beta]; H = np.zeros((max(KS) + 1, max(KS), nrhs), complex); out = {1: c}
    for j in range(max(KS) - 1):                 # pass 1 builds c, passes 2..k build the basis
        z = V[j] - S.one(V[j], None, w)
        for i in range(j + 1):
            H[i, j] = np.sum(V[i].conj() * z, axis=0); z = z - V[i] * H[i, j]
        H[j + 1, j] = np.linalg.norm(z, axis=0); V.append(z / H[j + 1, j])
        if j + 2 in KS:
            X = np.zeros_like(B)
            for n in range(nrhs):
                e = np.zeros(j + 2, complex); e[0] = beta[n]
                y = np.linalg.lstsq(H[:j + 2, :j + 1, n], e, rcond=None)[0]
                X[:, n] = sum(V[i][:, n] * y[i] for i in range(j + 1))
            out[j + 2] = X
    return out


def main():
    res = HERE / "proto.csv"
    done = {tuple(x[f] for f in F[:6]) for x in csv.DictReader(res.open())} if res.exists() else set()
    fh = res.open("a", newline=""); wr = csv.DictWriter(fh, fieldnames=F)
    if not res.stat().st_size: wr.writeheader()
    jobs = []
    for g, ov, wm in [(0, 0, "full"), (64, 0, "full"), (0, 8, "full"), (0, 16, "full"), (0, 32, "full"),
                      (0, 8, "restricted"), (0, 16, "restricted"), (0, 32, "restricted")]:
        jobs += [(g, ov, wm, "none", w) for w in (0.3, 0.5, 0.65, 0.8, 1.0)]
        if ov in (0, 16) and wm == "full" and g == 0:
            jobs += [(g, ov, wm, r, w) for r in ("aitken", "aitkenr", "halve", "minres", "krylov") for w in (0.8, 1.0)]
    ids = [x["id"] for x in csv.DictReader((HERE / "kernels.csv").open())]
    for n, sid in enumerate(ids, 1):
        t = time.time()
        K, sizes, xyz, li = load(sid)
        B = rhs(sizes, [l for l in (li - 1, li + 1) if l >= 0])
        cache = {}; Xlu = None
        for g, ov, wm, rule, w in jobs:
            key = (sid, str(g), str(ov), wm, rule, str(w))
            if key in done: continue
            ck = (g, ov, wm)
            if ck not in cache:
                cache = {ck: Sweep(K, sizes, xyz, g=g, ov=ov, restricted=wm == "restricted", sid=sid)}
            S = cache[ck]
            if Xlu is None: Xlu = solve(S.A, B)
            with np.errstate(all="ignore"):
                out = krylov(S, B, w) if rule == "krylov" else plain(S, B, w, rule)
            for k in KS:
                err = float(np.max(np.linalg.norm(out[k] - Xlu, axis=0) / np.linalg.norm(Xlu, axis=0)))
                wr.writerow(dict(id=sid, g=g, overlap=ov, write=wm, rule=rule, omega=w, k=k, err=f"{err:.5g}",
                                 pass_cost=round(S.rows + (1 if rule == "minres" else 0), 3)))
            fh.flush()
        print(f"[{n}/{len(ids)} {100 * n // len(ids)}%] {sid[:30]} done in {time.time() - t:.0f} s", flush=True)


if __name__ == "__main__":
    main()
