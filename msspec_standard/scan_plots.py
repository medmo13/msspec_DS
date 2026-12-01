"""Figures for the domain-sweep order scan (1-12) and the theta-scan comparison (LU vs domain sweep).

Reads domain_order_scan.csv and methods_runs/<case>/<label>/data/*theta_scan.txt.
Writes scan_figures/*.png and scan_figures/theta_compare.csv.
"""
import csv, pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ped_sweep_test import compare

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "scan_figures"; OUT.mkdir(exist_ok=True)
rows = list(csv.DictReader(open(HERE / "domain_order_scan.csv")))
cases = []
for r in rows:
    if r["case"] not in cases: cases.append(r["case"])
mat = {c: next(r["material"] for r in rows if r["case"] == c) for c in cases}
ORD = list(range(1, 13))
tab = {(r["case"], int(r["order"])): r for r in rows}
COLOR = {"W": "#d62728", "Ni": "#ff7f0e", "Al": "#9467bd", "Rh": "#1f77b4", "Ir": "#2ca02c"}

# Figure A: max pointwise error vs order, one line per cluster
fig, ax = plt.subplots(figsize=(9, 5.5))
for c in cases:
    y = [float(tab[(c, k)]["max_pointwise"]) for k in ORD]
    ax.plot(ORD, y, marker="o", ms=4, color=COLOR[mat[c]], alpha=0.85, label=f"{c} ({mat[c]})")
ax.axhline(0.1, color="k", ls="--", lw=1); ax.text(12.2, 0.11, "10%", fontsize=9, va="bottom")
ax.set_yscale("log"); ax.set_xticks(ORD)
ax.set_xlabel("sweep order (number of domain passes)")
ax.set_ylabel(r"max pointwise error $\max|b-a|/\max(|a|,10^{-3}\max|a|)$ vs LU (log)")
ax.set_title("Domain sweep error vs order, top-10 Bayesian clusters")
ax.legend(fontsize=7, ncol=2, loc="upper right", frameon=False)
fig.tight_layout(); fig.savefig(OUT / "order_error.png", dpi=150); plt.close(fig)

# Figure B: wall time and peak RSS vs order, per material class
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.6))
for c in cases:
    t = [float(tab[(c, k)]["wall_s"]) for k in ORD]
    m = [float(tab[(c, k)]["peak_rss_mib"]) for k in ORD]
    a1.plot(ORD, t, marker="o", ms=3, color=COLOR[mat[c]], alpha=0.8)
    a2.plot(ORD, m, marker="o", ms=3, color=COLOR[mat[c]], alpha=0.8)
for a, yl, ttl in [(a1, "wall time (s)", "Time vs order"), (a2, "peak RSS (MiB)", "Memory vs order")]:
    a.set_xlabel("sweep order"); a.set_ylabel(yl); a.set_title(ttl); a.set_xticks(ORD)
handles = [plt.Line2D([], [], color=v, marker="o", ms=3, label=k) for k, v in COLOR.items() if k in mat.values()]
a2.legend(handles=handles, fontsize=8, frameon=False, loc="center right")
fig.suptitle("Cost of the domain sweep vs order (each line one cluster; memory includes the local LU blocks)", fontsize=10)
fig.tight_layout(); fig.savefig(OUT / "order_cost.png", dpi=150); plt.close(fig)

# Summary table: first order below 10%, and best order
summary = []
for c in cases:
    y = {k: float(tab[(c, k)]["max_pointwise"]) for k in ORD}
    first10 = next((k for k in ORD if y[k] < 0.1), None)
    best = min(ORD, key=lambda k: y[k])
    summary.append((c, mat[c], y[1], y[3], y[6], y[12], best, y[best], first10,
                    float(tab[(c, 3)]["wall_s"]), float(tab[(c, 3)]["peak_rss_mib"])))
print(f"{'case':14s}{'mat':>4s}{'o1':>8s}{'o3':>8s}{'o6':>8s}{'o12':>8s}{'best':>6s}{'err':>8s}{'<10% at':>9s}{'t_o3':>7s}{'MiB_o3':>8s}")
for s in summary:
    f10 = str(s[8]) if s[8] else "never"
    print(f"{s[0]:14s}{s[1]:>4s}{s[2]:8.3f}{s[3]:8.3f}{s[4]:8.3f}{s[5]:8.3f}{s[6]:6d}{s[7]:8.4f}{f10:>9s}{s[9]:7.2f}{s[10]:8.1f}")

# Theta scan: LU vs domain sweep orders 2, 3 and adaptive, same grid, column 3 = cross section
def theta(case, label):
    p = HERE / "methods_runs" / case / label / "data"
    f = next(p.glob("*theta_scan.txt"))
    return np.loadtxt(f, comments="#")

TH = [("domain_sweep_order_2", "o2", "#1f77b4"), ("domain_sweep_order_3", "o3", "#2ca02c"),
      ("domain_sweep_adaptive", "adaptive", "#17becf")]
fig, axes = plt.subplots(2, 5, figsize=(16, 7), sharex=True)
trows = []
for ax, c in zip(axes.flat, cases):
    ref = theta(c, "LU")
    ax.plot(ref[:, 0], ref[:, 3], "k-", lw=2, label="LU")
    for lab, tag, col in TH:
        d = theta(c, lab)
        ax.plot(d[:, 0], d[:, 3], "--", color=col, lw=1.2, label=tag)
        if tag != "adaptive":
            rel, mx = compare(ref, d)
            trows.append(dict(case=c, method=tag, rel_L2=rel, max_pointwise=mx))
    ax.set_title(f"{c}", fontsize=9); ax.set_yscale("log")
for ax in axes[-1]: ax.set_xlabel(r"$\theta$ (deg)")
for ax in axes[:, 0]: ax.set_ylabel("cross section (log)")
axes.flat[0].legend(fontsize=7, frameon=False)
fig.suptitle(r"Theta scan at $\phi=0$: LU (solid) vs domain sweep (dashed), 10 clusters", fontsize=11)
fig.tight_layout(); fig.savefig(OUT / "theta_compare.png", dpi=150); plt.close(fig)
with open(OUT / "theta_compare.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["case", "method", "rel_L2", "max_pointwise"]); w.writeheader(); w.writerows(trows)
print("theta:")
for r in trows: print(f"  {r['case']:14s}{r['method']:>9s}  rel_L2={r['rel_L2']:.4f}  max={r['max_pointwise']:.4f}")
