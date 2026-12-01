"""Theta scan (phi=0) of the divergent clusters: LU (black) vs domain sweep orders 1-12 (colour by order).

Panel titles give the whole-scan relative L2 difference in % at order 12, with the worst point as additive info.
Writes scan_figures/theta_divergent.png.
"""
import pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import cm

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "scan_figures"; OUT.mkdir(exist_ok=True)
CASES = ["BO1_W_E6", "BO2_W_E5", "BO3_W_E7", "BO4_Ni_E5", "BO10_Al_E5"]
ORD = list(range(1, 13))

def theta(case, label):
    f = next((HERE / "methods_runs" / case / label / "data").glob("*theta_scan.txt"))
    return np.loadtxt(f, comments="#")

fig, axes = plt.subplots(2, 3, figsize=(15, 9), sharex=True)
for ax, case in zip(axes.flat, CASES):
    ref = theta(case, "LU"); a = ref[:, 3]
    floor = 1e-3 * np.abs(a).max()
    ax.plot(ref[:, 0], a, "k-", lw=2.2, label="LU", zorder=10)
    for k in ORD:
        d = theta(case, f"domain_order_scan_{k}"); b = d[:, 3]
        ax.plot(d[:, 0], b, "-", color=cm.viridis((k - 1) / 11), lw=1.0, label=f"order {k}")
    b12 = theta(case, "domain_order_scan_12")[:, 3]
    l2 = 100 * np.linalg.norm(b12 - a) / np.linalg.norm(a)
    rel = 100 * np.abs(b12 - a) / np.maximum(np.abs(a), floor)
    i = rel.argmax()
    ax.set_title(f"{case}\norder 12: whole-scan {l2:.1f}%  (worst point {rel[i]:.1f}% at θ={ref[i,0]:.0f}°)", fontsize=9)
    ax.set_yscale("log")
    ax.set_xlabel(r"$\theta$ (deg)"); ax.set_ylabel("cross section (log)")
axes.flat[-1].axis("off")
handles, labels = axes.flat[0].get_legend_handles_labels()
axes.flat[-1].legend(handles, labels, loc="center", fontsize=8, ncol=2, frameon=False)
fig.suptitle("Divergent clusters: theta scan at φ=0, domain sweep orders 1-12 vs LU (black)", fontsize=12)
fig.tight_layout()
fig.savefig(OUT / "theta_divergent.png", dpi=120)
print("wrote", OUT / "theta_divergent.png")
