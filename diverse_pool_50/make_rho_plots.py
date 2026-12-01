"""Plots of spectral radius (rho) against the domain sweep error, and rho over the whole pool.

Reads pool_50.csv (rho per sample) and domain_sweep_results.csv (errors vs LU per order). Writes plots/rho/.
"""
import csv, pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "plots" / "rho"
GATE = 10.0   # relative L2 error gate (%) used in PLAN.md
ORDERS = [1, 2, 3]

pool = [r for r in csv.DictReader((HERE / "pool_50.csv").open()) if r["rho"]]
rho = {r["id"]: float(r["rho"]) for r in pool}
dom = list(csv.DictReader((HERE / "domain_sweep_results.csv").open()))
ids = list(dict.fromkeys(r["id"] for r in dom))
OUT.mkdir(parents=True, exist_ok=True)
norm = LogNorm(vmin=min(rho[m] for m in ids), vmax=max(rho[m] for m in ids))
CMAP = plt.get_cmap("viridis")


def err(mid, k, col):
    for r in dom:
        if r["id"] == mid and r["method"] == f"dom{k}" and r["status"] == "ok":
            return float(r[col])
    return np.nan


# 1. error against rho, one curve per sample coloured by its rho, both error measures
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.5, 4.6), layout="constrained")
for mid in ids:
    for ax, col in [(a1, "max_pointwise_pct"), (a2, "rel_L2_pct")]:
        ax.plot(ORDERS, [err(mid, k, col) for k in ORDERS], "o-", color=CMAP(norm(rho[mid])), lw=1.2, ms=4)
for ax, title, ylabel in [(a1, "Worst pointwise error vs LU", "max pointwise error (%)"),
                          (a2, "Whole-scan relative L2 vs LU", "relative L2 error (%)")]:
    ax.set_yscale("log")
    ax.set_xticks(ORDERS)
    ax.set_xlabel("domain sweep order")
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=10)
    ax.grid(alpha=0.3)
a2.axhline(GATE, ls=":", color="grey", lw=1)
a2.text(1.03, GATE * 1.15, f"{GATE:g} % gate", color="grey", fontsize=8)
sm = plt.cm.ScalarMappable(norm=norm, cmap=CMAP)
sm.set_array([])
fig.colorbar(sm, ax=[a1, a2], label="spectral radius rho (log scale)", pad=0.02)
fig.text(0.5, -0.02, "Colour = spectral radius of each sample (pool_50.csv). Order 3 is the last sweep pass.",
         ha="center", fontsize=8)
fig.savefig(OUT / "error_vs_rho.png", dpi=130)
plt.close(fig)

# 2. error at order 3 against rho, with the rho = 1 line
fig, ax = plt.subplots(figsize=(6.4, 4.6), layout="constrained")
for mid in ids:
    ax.scatter(rho[mid], err(mid, 3, "rel_L2_pct"), s=60, color=CMAP(norm(rho[mid])), edgecolor="black", lw=0.5)
ax.axhline(GATE, ls=":", color="grey", lw=1)
ax.axvline(1.0, ls="--", color="grey", lw=1)
ax.text(1.05, GATE * 1.2, "rho = 1", color="grey", fontsize=8)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("spectral radius rho (log)")
ax.set_ylabel("relative L2 error at order 3 (%)")
ax.set_title("Order-3 error against spectral radius (one point per sample)", fontsize=10)
ax.grid(alpha=0.3)
fig.savefig(OUT / "order3_error_vs_rho.png", dpi=130)
plt.close(fig)

# 3. rho over the whole pool, tested samples highlighted
order = sorted(rho, key=lambda m: -rho[m])
fig, ax = plt.subplots(figsize=(11, 4.2), layout="constrained")
x = np.arange(len(order))
colors = ["tab:red" if rho[m] > 1 else "tab:grey" for m in order]
ax.bar(x, [rho[m] for m in order], color=colors)
for i, m in enumerate(order):
    if m in ids:
        ax.text(i, rho[m] * 1.08, "tested", rotation=90, ha="center", va="bottom", fontsize=6)
ax.axhline(1.0, ls="--", color="black", lw=1)
ax.text(len(order) - 1, 1.08, "rho = 1", ha="right", fontsize=8)
ax.set_yscale("log")
ax.set_xticks([])
ax.set_xlabel(f"{len(order)} pool samples, sorted by rho (red: rho above 1)")
ax.set_ylabel("spectral radius rho (log)")
ax.set_title("Spectral radius over the pool; labelled samples went through the domain sweep", fontsize=10)
ax.grid(alpha=0.3, axis="y")
fig.savefig(OUT / "pool_rho.png", dpi=130)
plt.close(fig)
print("wrote", sorted(p.name for p in OUT.glob("*.png")))
