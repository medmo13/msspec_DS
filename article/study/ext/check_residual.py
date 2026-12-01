"""Check: 6 passes in Python (omega 0.8, default domains) give the residual printed by the Fortran sweep."""
import csv, re, time
import numpy as np
from sweeplib import HERE, load, Sweep, rhs

for sid in [x["id"] for x in csv.DictReader((HERE / "kernels.csv").open())]:
    K, sizes, xyz, li = load(sid)
    log = (HERE.parent / "param_runs/w0.8_g0" / sid / "sweep6/stdout.log").read_text()
    f = float(re.findall(r"max rel residual =\s*\d+\s+\S+\s+(\S+)", log)[-1])
    t = time.time(); S = Sweep(K, sizes, xyz, sid=sid)
    B = rhs(sizes, [l for l in (li - 1, li + 1) if l >= 0]); X = np.zeros_like(B)
    for _ in range(6): X = S.one(X, B, 0.8)
    p = S.residual(X, B)
    print(f"{sid[:30]:30s} n={S.n} domains={S.ng} nrhs={B.shape[1]} residual Fortran {f:.6e} Python {p:.6e} rel diff {abs(p-f)/f:.1e} ({time.time()-t:.1f} s)", flush=True)
