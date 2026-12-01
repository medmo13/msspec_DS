"""Theta scans of sample runs at the best, median and worst pendry_R, one figure per method.

Reads metrics.csv (from recompute_metrics.py) and runs/<id>/{LU,<method>}/data/*theta*.txt, column 4 is the cross section.
Each figure has three panels: best, median and worst sample by pendry_R. Linear y-axis. Writes plots/samples/.
Prints the median and max of eps_rel_pct and pendry_R per method, for the report table.
"""
import csv, pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
RUNS, OUT = HERE / "runs", HERE / "plots" / "samples"
OUT.mkdir(parents=True, exist_ok=True)
METHODS = ["exp1", "dom1", "dom2", "dom3"]
LABEL = {"exp1": "series order 1", "dom1": "domain sweep 1", "dom2": "domain sweep 2", "dom3": "domain sweep 3"}

rows = [r for r in csv.DictReader((HERE / "metrics.csv").open()) if r["pendry_R"] != ""]


def scan(mid, method):
    files = sorted((RUNS / mid / method / "data").rglob("*theta*.txt"))
    d = np.atleast_2d(np.loadtxt(files[0], comments="#"))
    return d[:, 0], d[:, 3]


def label(r):
    return f"{r['material']}, {float(r['ke_eV']):g} eV"


for m in METHODS:
    rs = sorted((r for r in rows if r["method"] == m), key=lambda r: float(r["pendry_R"]))
    picks = [("best", rs[0]), ("median", rs[len(rs) // 2]), ("worst", rs[-1])]
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.8), sharey=False)
    for ax, (kind, r) in zip(axs, picks):
        th, lu = scan(r["id"], "LU")
        _, cs = scan(r["id"], m)
        ok = np.isfinite(cs)
        ax.plot(th, lu, "-", color="black", lw=2, label="LU (inversion)")
        ax.plot(th[ok], cs[ok], "--", color="tab:red", lw=1.4, label=LABEL[m])
        ax.set_title(f"{kind}: {label(r)}\nε_rel = {float(r['eps_rel_pct']):.1f}%, R = {float(r['pendry_R']):.3f}",
                     fontsize=9)
        ax.set_xlabel("theta (deg)")
        ax.set_xlim(-90, 90)
        ax.grid(alpha=0.3)
    axs[0].set_ylabel("cross section, column 4")
    axs[0].legend(fontsize=8)
    fig.suptitle(f"{LABEL[m]} against LU: best, median and worst sample by Pendry R", fontsize=10)
    fig.tight_layout()
    out = OUT / f"samples_{m}.png"
    fig.savefig(out, dpi=130)
    plt.close(fig)
    print("wrote", out)

print("\nmethod  n  eps_rel median  eps_rel max  R median  R max")
for m in ["exp1", "exp2", "exp3", "dom1", "dom2", "dom3"]:
    rs = [r for r in rows if r["method"] == m]
    e = np.array([float(r["eps_rel_pct"]) for r in rs])
    R = np.array([float(r["pendry_R"]) for r in rs])
    print(f"{m:6s} {len(rs):2d}  {np.median(e):12.2f}  {e.max():11.2f}  {np.median(R):8.4f}  {R.max():7.4f}")
