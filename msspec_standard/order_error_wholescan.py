"""Domain-sweep error vs order, whole theta scan (phi=0), for the top-10 Bayesian clusters.

Top panel: whole-scan difference in % (relative L2 = ||b-a|| / ||a|| * 100).
Bottom panel (additive): worst single-point difference in %, floor 1e-3 * max|a| in the denominator.
Reads methods_runs/<case>/LU and methods_runs/<case>/domain_order_scan_<k>, column 3 of *theta_scan.txt.
Writes scan_figures/order_error_wholescan.png and scan_figures/order_error_wholescan.csv.
"""
import csv, pathlib, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
RUNS = HERE / "methods_runs"
OUT = HERE / "scan_figures"
OUT.mkdir(exist_ok=True)
CASES = ["BO1_W_E6", "BO2_W_E5", "BO3_W_E7", "BO4_Ni_E5", "BO5_Rh_E27",
         "BO6_Rh_E28", "BO7_Ir_E26", "BO8_Rh_E26", "BO9_Ir_E27.7", "BO10_Al_E5"]
MAT = {"W": "W", "Ni": "Ni", "Rh": "Rh", "Ir": "Ir", "Al": "Al"}
COL = {"W": ["#7f1d1d", "#b91c1c", "#ef4444"], "Ni": ["#f97316"], "Rh": ["#1e3a8a", "#1d4ed8", "#3b82f6"],
       "Ir": ["#166534", "#22c55e"], "Al": ["#7e22ce"]}
ORDERS = range(1, 13)
# Optional: pass case names to plot a subset; output name then gets the suffix "_subset".
SUBSET = len(sys.argv) > 1
if SUBSET:
    CASES = sys.argv[1:]
TAG = "_divergent" if SUBSET else ""

def theta(case, label):
    f = next((RUNS / case / label / "data").glob("*theta_scan.txt"))
    return np.loadtxt(f, comments="#")[:, 3]

rows, series = [], {}
for case in CASES:
    a = theta(case, "LU")
    floor = 1e-3 * np.abs(a).max()
    l2, worst = [], []
    for k in ORDERS:
        b = theta(case, f"domain_order_scan_{k}")
        l2.append(100 * np.linalg.norm(b - a) / np.linalg.norm(a))
        worst.append(100 * np.max(np.abs(b - a) / np.maximum(np.abs(a), floor)))
        rows.append(dict(case=case, order=k, wholescan_rel_L2_pct=round(l2[-1], 4), worst_point_pct=round(worst[-1], 4)))
    series[case] = (np.array(l2), np.array(worst))

with open(OUT / f"order_error_wholescan{TAG}.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

def style(case):
    mat = case.split("_")[1]
    shades = COL[mat]
    idx = CASES.index(case)
    same = [c for c in CASES if c.split("_")[1] == mat]
    return shades[same.index(case) % len(shades)], mat

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 9), sharex=True)
for case in CASES:
    c, mat = style(case)
    l2, worst = series[case]
    lab = f"{case} ({mat})"
    ax1.plot(ORDERS, l2, "o-", color=c, label=lab, ms=4)
    ax2.plot(ORDERS, worst, "o:", color=c, label=lab, ms=3, alpha=0.8)

for ax, title, yl in [(ax1, "Whole theta scan (phi=0): relative L2 difference vs LU", "whole-scan difference, % (log)"),
                      (ax2, "Additive: worst single point vs LU", "worst point difference, % (log)")]:
    ax.set_yscale("log")
    ax.axhline(10, color="k", ls="--", lw=1)
    ax.text(12.4, 10, "10%", va="center", fontsize=8)
    ax.set_title(title, fontsize=11)
    ax.set_ylabel(yl)
    ax.grid(True, which="both", alpha=0.25)
ax1.legend(fontsize=7, ncol=2, loc="upper left")
ax2.set_xlabel("sweep order (number of domain passes)")
ax2.set_xticks(list(ORDERS))
fig.suptitle("Domain sweep error vs order, top-10 Bayesian clusters", fontsize=12)
fig.tight_layout()
fig.savefig(OUT / f"order_error_wholescan{TAG}.png", dpi=150)
print("wrote", OUT / f"order_error_wholescan{TAG}.png")
print("wrote", OUT / f"order_error_wholescan{TAG}.csv")
