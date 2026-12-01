"""rho(M) of the sweep iteration matrix (largest eigenvalue modulus, ARPACK on the exact action of M).

Grid: relaxation weight x (domain size g, overlap). Output rhoM.csv (resumable). Usage: python run_rhoM.py
"""
import csv, time
import numpy as np
from sweeplib import HERE, load, Sweep

W = [0.3, 0.5, 0.65, 0.8, 1.0]
CFG = [(0, 0), (64, 0), (0, 8), (0, 16), (0, 32)]    # (g, overlap); g 0 = default, with the Fortran domains
F = ["id", "g", "overlap", "omega", "rho_M", "lambda_re", "lambda_im", "pass_cost", "seconds"]
res = HERE / "rhoM.csv"
done = {(x["id"], x["g"], x["overlap"], x["omega"]) for x in csv.DictReader(res.open())} if res.exists() else set()
f = res.open("a", newline=""); w = csv.DictWriter(f, fieldnames=F)
if not res.stat().st_size: w.writeheader()
ids = [x["id"] for x in csv.DictReader((HERE / "kernels.csv").open())]
total = len(ids) * len(CFG) * len(W); n = 0
for sid in ids:
    K, sizes, xyz, li = load(sid)
    for g, ov in CFG:
        todo = [o for o in W if (sid, str(g), str(ov), str(o)) not in done]
        n += len(W) - len(todo)
        if not todo: continue
        S = Sweep(K, sizes, xyz, g=g, ov=ov, sid=sid)
        for o in todo:
            t = time.time(); n += 1
            try:
                ev = S.rho(o); r, l = abs(ev[0]), ev[0]
            except Exception as e:
                print("ARPACK failed", sid, g, ov, o, str(e)[:80]); r, l = np.nan, complex(np.nan, np.nan)
            w.writerow(dict(id=sid, g=g, overlap=ov, omega=o, rho_M=f"{r:.5g}", lambda_re=f"{l.real:.5g}",
                            lambda_im=f"{l.imag:.5g}", pass_cost=round(S.rows, 3), seconds=round(time.time() - t, 1))); f.flush()
            print(f"[{n}/{total} {100*n//total}%] {sid[:28]} g={g} ov={ov} w={o} rho={r:.4g} cost {S.rows:.2f} ({time.time()-t:.1f} s)", flush=True)
        del S
