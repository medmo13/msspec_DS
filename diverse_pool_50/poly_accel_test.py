"""Polynomial (Chebyshev) acceleration of the outward domain sweep, tested on the saved Fortran spectra.

The sweep is the stationary iteration x_{k+1} = M x_k + c with error e_k = M^k e_0 (M = I - P^{-1} A).
A polynomial p_k(M) with p_k(1) = 1 gives the error p_k(M) e_0 after k passes. Choose p_k small on the spectrum of M.

Three candidate polynomials, each with its spectral bound on the eigenvalues of M (eigenvalues only; M is not stored):
  raw M              p_k(z) = z^k                                 bound rho^k
  disk, recentred    p_k(z) = ((z - c) / (1 - c))^k               bound (r / |1 - c|)^k, disk |z - c| <= r
  ellipse, Chebyshev p_k(z) = T_k((z - c) / f) / T_k((1 - c) / f) real foci c +- f, ellipse with
                                                                 semi-axes f cosh(xi), f sinh(xi)
The disk case is the one used by the earlier shift study. For a disk the best polynomial is the monomial, so it
equals the disk recentred row. Chebyshev needs an ellipse; its exact value is max over the eigenvalues of |p_k|.

Chebyshev costs one application of M per pass (the same as a sweep pass), plus two extra vectors per right-hand side.
Centre c and focal half-distance f are chosen on a grid to minimise the asymptotic rate R / |u(1)|, where
R is the ellipse that encloses the spectrum and u is the Joukowski variable. Passes are the smallest k with the exact
max over the spectrum of |p_k| <= target.

Input: pool_eigs/<id>/{M_w0.8,M_w1.0}/eigenvalues.dat (float32 ke, int32 n, n complex128), pool_eigs_results.csv.
Output: poly_accel_results.csv, plots/eigs/poly_accel.png.
Usage: _venv/bin/python poly_accel_test.py
"""
import csv, math, pathlib, struct
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
EIGS = HERE / "pool_eigs"
OUT_CSV = HERE / "poly_accel_results.csv"
OUT_PNG = HERE / "plots" / "eigs" / "poly_accel.png"
TARGETS = [1e-03, 1e-06]
TAGS = ["M_w0.8", "M_w1.0"]
KMAX = 400
REAL_GRID = np.arange(-0.50, 0.951, 0.01)
FOCAL_GRID = np.geomspace(0.01, 3.0, 80)


def load_eigs(path):
    with open(path, "rb") as f:
        _, n = struct.unpack("<fi", f.read(8))
        return np.frombuffer(f.read(16 * n), dtype="<c16")


def passes_needed(curve, target):
    """Smallest k >= 1 with curve[k - 1] <= target; inf if none up to KMAX."""
    hit = np.nonzero(curve <= target)[0]
    return int(hit[0]) + 1 if hit.size else math.inf


def joukowski(w):
    """u with u + 1/u = 2 w and |u| >= 1 (the larger of the two roots)."""
    s = np.sqrt(w * w - 1 + 0j)
    u1, u2 = w + s, w - s
    return np.where(np.abs(u1) >= np.abs(u2), u1, u2)


def ellipse_rate(lam, c, f):
    """Asymptotic per-pass factor R / |u(w0)| of the ellipse Chebyshev, R = smallest ellipse enclosing the spectrum."""
    R = float(np.max(np.abs(joukowski((lam - c) / f))))
    u0 = float(abs(joukowski(np.array([(1 - c) / f]))[0]))
    return R / u0, R


def ratio_curve(lam, c, f):
    """Array over k = 1..KMAX of max over the spectrum of |p_k|, p_k(z) = T_k((z - c) / f) / T_k((1 - c) / f)."""
    w = (lam - c) / f
    w0 = (1 - c) / f
    t_prev, t = np.ones_like(w), w
    d_prev, d = 1.0, w0
    out = np.empty(KMAX)
    with np.errstate(all="ignore"):
        out[0] = np.max(np.abs(t)) / abs(d)
        for k in range(1, KMAX):
            t_prev, t = t, 2 * w * t - t_prev
            d_prev, d = d, 2 * w0 * d - d_prev
            out[k] = np.max(np.abs(t)) / abs(d)
    return out


def best_disk(lam):
    """Real centre that maximises |1 - c| / r for the enclosing disk."""
    best = None
    for c in REAL_GRID:
        r = np.max(np.abs(lam - c))
        d = abs(1 - c) / r
        if best is None or d > best[0]:
            best = (d, c, r)
    return best


def best_ellipse(lam):
    """Real centre and focal half-distance that minimise the asymptotic rate."""
    best = None
    for c in REAL_GRID:
        for f in FOCAL_GRID:
            if f >= abs(1 - c):
                continue
            rate, R = ellipse_rate(lam, c, f)
            if rate < 1 and (best is None or rate < best[0]):
                best = (rate, c, f, R)
    return best


def analyse(lam):
    rho = float(np.max(np.abs(lam)))
    d, c_disk, r = best_disk(lam)
    row = dict(n=len(lam), rho=rho, c_disk=c_disk, rho_disk=r / abs(1 - c_disk))
    ell = best_ellipse(lam)
    if ell is None:
        row.update(rate_ell=math.inf, c_ell=math.nan, f_ell=math.nan, R_ell=math.nan)
    else:
        rate, c, f, R = ell
        row.update(rate_ell=rate, c_ell=c, f_ell=f, R_ell=R)
    ks = np.arange(1, KMAX + 1)
    with np.errstate(over="ignore"):
        curve_raw = rho ** ks
        curve_disk = row["rho_disk"] ** ks
    curve_ell = ratio_curve(lam, row["c_ell"], row["f_ell"]) if ell is not None else np.full(KMAX, np.inf)
    for tgt in TARGETS:
        tag = f"{tgt:.0e}"
        row[f"raw_{tag}"] = passes_needed(curve_raw, tgt)
        row[f"disk_{tag}"] = passes_needed(curve_disk, tgt)
        row[f"ell_{tag}"] = passes_needed(curve_ell, tgt)
    return row


def main():
    rows = [r for r in csv.DictReader((HERE / "pool_eigs_results.csv").open()) if r["status"] == "ok"]
    ids = sorted({r["id"] for r in rows if r["tag"] == "M_w0.8"})
    out, spectra = [], {}
    for sid in ids:
        for tag in TAGS:
            lam = load_eigs(EIGS / sid / tag / "eigenvalues.dat")
            res = analyse(lam)
            res.update(id=sid, omega=tag[-3:])
            out.append(res)
            spectra[(sid, tag)] = (lam, res)
    fields = ["id", "omega", "n", "rho", "c_disk", "rho_disk", "raw_1e-03", "disk_1e-03", "ell_1e-03",
              "raw_1e-06", "disk_1e-06", "ell_1e-06", "c_ell", "f_ell", "R_ell", "rate_ell"]
    with OUT_CSV.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in out:
            w.writerow({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items() if k in fields})

    f_ = lambda x: "inf" if x == math.inf else str(x)
    print(f"{'id':30s} {'om':4s} {'rho':>6s} {'c_ell':>6s} {'f':>5s} {'R':>6s} {'raw':>5s} {'disk':>5s} {'ell':>5s}"
          f" | {'raw6':>5s} {'disk6':>5s} {'ell6':>5s}")
    for r in out:
        print(f"{r['id'][:30]:30s} {r['omega']:4s} {r['rho']:6.3f} {r['c_ell']:6.3f} {r['f_ell']:5.3f} "
              f"{r['R_ell']:6.3f} {f_(r['raw_1e-03']):>5s} {f_(r['disk_1e-03']):>5s} {f_(r['ell_1e-03']):>5s} | "
              f"{f_(r['raw_1e-06']):>5s} {f_(r['disk_1e-06']):>5s} {f_(r['ell_1e-06']):>5s}")

    med = {}
    for omega in ("0.8", "1.0"):
        sel = [r for r in out if r["omega"] == omega and r["rho"] < 1 and r["ell_1e-03"] < math.inf]
        med[omega] = (len(sel),
                      np.median([r["raw_1e-03"] for r in sel]), np.median([r["disk_1e-03"] for r in sel]),
                      np.median([r["ell_1e-03"] for r in sel]))
        print(f"omega {omega}: n={med[omega][0]} median passes to 1e-03 raw {med[omega][1]}, "
              f"disk {med[omega][2]}, ellipse {med[omega][3]}")
    make_plot(out, spectra)
    print("wrote", OUT_CSV, "and", OUT_PNG)


def make_plot(out, spectra):
    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.8), gridspec_kw=dict(width_ratios=[1.1, 1]))
    cap = 150
    for omega, mk in (("0.8", "o"), ("1.0", "s")):
        sel = [r for r in out if r["omega"] == omega]
        x = [min(r["raw_1e-03"], cap) for r in sel]
        y = [min(r["ell_1e-03"], cap) for r in sel]
        a.scatter(x, y, marker=mk, alpha=0.8, label=f"omega = {omega}")
    a.plot([1, cap], [1, cap], color="grey", lw=0.8, ls="--", label="no change")
    a.set_xscale("log"); a.set_yscale("log")
    a.set_xlabel("passes to 1e-03, plain sweep (raw M)")
    a.set_ylabel("passes to 1e-03, Chebyshev (ellipse)")
    a.set_title("Points at 150 are not converged (rho(M) > 1 or no ellipse)", fontsize=9)
    a.legend(fontsize=8)
    a.grid(alpha=0.3, which="both")

    r = next((r for r in out if r["id"].startswith("GaAs_E5.0") and r["omega"] == "0.8"), None)
    if r is not None:
        lam, _ = spectra[(r["id"], "M_w0.8")]
        c, f, R = r["c_ell"], r["f_ell"], r["R_ell"]
        cosh_x, sinh_x = (R + 1 / R) / 2, (R - 1 / R) / 2
        th = np.linspace(0, 2 * np.pi, 400)
        b.scatter(lam.real, lam.imag, s=10, color="tab:blue", label="eig(M), omega = 0.8")
        b.plot(c + f * cosh_x * np.cos(th), f * sinh_x * np.sin(th), color="tab:orange", lw=1.2,
               label="Chebyshev ellipse")
        b.plot([c - f, c + f], [0, 0], "o", color="tab:orange", ms=3, label="foci")
        b.plot([1], [0], "k*", ms=10, label="z = 1")
        b.axhline(0, color="grey", lw=0.5); b.axvline(0, color="grey", lw=0.5)
        a_ax, b_ax = f * (R + 1 / R) / 2, f * (R - 1 / R) / 2
        h = 1.2 * max(b_ax, np.abs(lam.imag).max())
        b.set_xlim(min(c - a_ax, lam.real.min()) - 0.05, max(c + a_ax, 1.0, lam.real.max()) + 0.05)
        b.set_ylim(-h, h)
        b.set_title(f"{r['id']}, omega = 0.8: passes to 1e-03, raw {r['raw_1e-03']}, Chebyshev {r['ell_1e-03']}",
                    fontsize=8)
        b.set_xlabel("Re"); b.set_ylabel("Im")
        b.legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    main()
