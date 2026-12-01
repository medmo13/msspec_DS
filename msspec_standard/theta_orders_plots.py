"""Theta scan (phi=0) for every domain-sweep order 1-12, one figure per cluster, plus time/memory per order.

Reads methods_runs/<case>/domain_order_scan_<k>/data/*theta_scan.txt (already computed by domain_order_scan.py),
methods_runs/<case>/LU/data/*theta_scan.txt, and domain_order_scan.csv (wall_s, peak_rss_mib, max_pointwise).
Writes scan_figures/theta_orders_<case>.png, scan_figures/order_time_memory.csv, scan_figures/order_time_memory.png.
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
tab = {(r["case"], int(r["order"])): r for r in rows}
ORD = list(range(1, 13))

def theta(case, label):
    f = next((HERE / "methods_runs" / case / label / "data").glob("*theta_scan.txt"))
    return np.loadtxt(f, comments="#")

tm = []
for c in cases:
    ref = theta(c, "LU")
    fig, axes = plt.subplots(3, 4, figsize=(14, 9), sharex=True)
    for ax, k in zip(axes.flat, ORD):
        d = theta(c, f"domain_order_scan_{k}")
        rel, mx = compare(ref, d)
        ax.plot(ref[:, 0], ref[:, 3], "k-", lw=1.8, label="LU")
        ax.plot(d[:, 0], d[:, 3], "--", color="#1f77b4", lw=1.2, label=f"order {k}")
        ax.set_yscale("log")
        ax.set_title(f"order {k}: max err {mx:.3g}", fontsize=9)
        t = float(tab[(c, k)]["wall_s"]); m = float(tab[(c, k)]["peak_rss_mib"])
        ax.text(0.02, 0.04, f"{t:.2f} s, {m:.0f} MiB", transform=ax.transAxes, fontsize=8)
        tm.append(dict(case=c, order=k, max_pointwise=mx, rel_L2=rel, wall_s=t, peak_rss_mib=m))
    for ax in axes[-1]: ax.set_xlabel(r"$\theta$ (deg)")
    for ax in axes[:, 0]: ax.set_ylabel("cross section (log)")
    axes.flat[0].legend(fontsize=7, frameon=False)
    fig.suptitle(f"{c}: theta scan at phi=0, domain sweep orders 1-12 vs LU (solid)", fontsize=11)
    fig.tight_layout(); fig.savefig(OUT / f"theta_orders_{c}.png", dpi=110); plt.close(fig)

with open(OUT / "order_time_memory.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(tm[0].keys())); w.writeheader(); w.writerows(tm)

# Time and memory vs order: one line per cluster, plus the LU baseline as dashed
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.8))
for c in cases:
    sub = [r for r in tm if r["case"] == c]
    a1.plot(ORD, [r["wall_s"] for r in sub], marker="o", ms=3, label=c)
    a2.plot(ORD, [r["peak_rss_mib"] for r in sub], marker="o", ms=3, label=c)
lu = {c: next(r for r in csv.DictReader(open(HERE / "methods_benchmark.csv"))
              if r["case"] == c and r["method"] == "LU") for c in cases}
for a, key, yl in [(a1, "wall_s", "wall time (s)"), (a2, "peak_rss_mib", "peak RSS (MiB)")]:
    a.set_xlabel("sweep order"); a.set_ylabel(yl); a.set_xticks(ORD)
a1.set_title("Time per order (full run, includes setup)"); a2.set_title("Peak memory per order")
a2.legend(fontsize=6, ncol=2, frameon=False, loc="lower right")
fig.tight_layout(); fig.savefig(OUT / "order_time_memory.png", dpi=130); plt.close(fig)

print(f"{'case':14s}{'ord':>4s}{'max_err':>10s}{'rel_L2':>10s}{'time_s':>9s}{'MiB':>8s}")
for r in tm:
    print(f"{r['case']:14s}{r['order']:4d}{r['max_pointwise']:10.4f}{r['rel_L2']:10.4f}{r['wall_s']:9.2f}{r['peak_rss_mib']:8.1f}")
