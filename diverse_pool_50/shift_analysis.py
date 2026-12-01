"""Optimal real shift c of the domain-sweep spectrum: rho_c = max|lam - c| / |1 - c|, from the Fortran eigenvalues.
Writes shift_results.csv (id, rho_M08, c08, rho_shift08, rho_M10, c10, rho_shift10)."""
import csv, struct, pathlib
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
def eigs(i, tag):
    raw = (HERE/"pool_eigs"/i/tag/"eigenvalues.dat").read_bytes()
    _, n = struct.unpack("<fi", raw[:8]); return np.frombuffer(raw, dtype="<c16", offset=8, count=n)
def best(e):
    cs = np.linspace(-0.5, 0.98, 1481)
    r = [np.abs(e-c).max()/abs(1-c) for c in cs]; k = int(np.argmin(r)); return cs[k], r[k]
ids = sorted(p.name for p in (HERE/"pool_eigs").iterdir() if (p/"M_w1.0"/"eigenvalues.dat").exists())
with open(HERE/"shift_results.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["id","rho_M08","c08","rho_shift08","rho_M10","c10","rho_shift10"])
    for i in ids:
        row=[i]
        for t in ("M_w0.8","M_w1.0"):
            e=eigs(i,t); c,r=best(e); row+= [round(np.abs(e).max(),4), round(c,3), round(r,4)]
        w.writerow(row)
        print(*row)
