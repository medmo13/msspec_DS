"""Best real and best complex shift c of the domain-sweep spectrum (omega 0.8 and 1.0):
rho_c = max|lam - c| / |1 - c|. Also the spread of the cloud: real and imaginary half-widths and the mean imaginary part.
Writes shift_complex_results.csv. Reads pool_eigs/ (Fortran eigenvalues)."""
import csv, struct, pathlib
import numpy as np
from scipy.optimize import minimize
HERE = pathlib.Path(__file__).resolve().parent
def eigs(i, tag):
    raw = (HERE/"pool_eigs"/i/tag/"eigenvalues.dat").read_bytes()
    _, n = struct.unpack("<fi", raw[:8]); return np.frombuffer(raw, dtype="<c16", offset=8, count=n)
def rho(e, c): return np.abs(e - c).max() / abs(1 - c)
def best_real(e):
    cs = np.linspace(-0.6, 0.98, 1581); r = [rho(e, c) for c in cs]; k = int(np.argmin(r)); return cs[k], r[k]
def best_complex(e):
    c0, _ = best_real(e); bestv = None
    for im in (0.0, 0.05, -0.05):
        s = minimize(lambda p: rho(e, p[0] + 1j*p[1]), [c0, im], method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-8, maxiter=2000))
        if bestv is None or s.fun < bestv.fun: bestv = s
    return complex(*bestv.x), bestv.fun
if __name__ == "__main__":
    ids = sorted(p.name for p in (HERE/"pool_eigs").iterdir() if (p/"M_w1.0"/"eigenvalues.dat").exists() and "LaAlO3" not in p.name)
    with open(HERE/"shift_complex_results.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["id","omega","rho_M","rho_real_shift","c_real","rho_complex_shift","c_complex_re","c_complex_im","halfwidth_re","halfwidth_im","mean_im"])
        for i in ids:
            for t, om in (("M_w0.8", 0.8), ("M_w1.0", 1.0)):
                e = eigs(i, t); cr, rr = best_real(e); cc, rc = best_complex(e)
                w.writerow([i, om, round(abs(e).max(),4), round(rr,4), round(cr,3), round(rc,4), round(cc.real,3), round(cc.imag,3),
                            round((e.real.max()-e.real.min())/2,3), round((e.imag.max()-e.imag.min())/2,3), round(e.imag.mean(),4)])
