"""Theta-scan plot of the pool_50 runs (LU and series orders 1-3 per sample), plus the per-method summary table.

Reads results.csv and runs/<id>/<method>/data/*theta*.txt. Writes plots/ next to this file.
Each scan covers -90 to 90 deg in 1 deg steps (181 points).
"""
import csv, pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
RUNS, OUT = HERE / "runs", HERE / "plots"
METHODS = ["LU", "exp1", "exp2", "exp3"]
COLORS = {"LU": "black", "exp1": "tab:blue", "exp2": "tab:orange", "exp3": "tab:green"}
GATE = 10.0   # relative L2 error gate (%) used in PLAN.md

rows = list(csv.DictReader((HERE / "results.csv").open()))
mats = list(dict.fromkeys(r["id"] for r in rows))
by = {(r["id"], r["method"]): r for r in rows}
OUT.mkdir(exist_ok=True)


def num(x):
    return float(x) if x not in ("", None) else np.nan


def short(mid):
    r = by[(mid, "LU")]
    name = r["material"] if not r["material"].startswith("r_") else r["id"].split("_ke_")[1].split("_")[1]
    return f"{name}, {float(r['ke_eV']):g} eV, {r['natoms']} atoms"


def scan(mid, method):
    files = sorted((RUNS / mid / method / "data").rglob("*theta*.txt"))
    if not files:
        return None
    d = np.atleast_2d(np.loadtxt(files[0], comments="#"))
    return d[:, 0], d[:, 3]


# 1. theta curves, one panel per material
cols = 3
nrow = -(-len(mats) // cols)
fig, axs = plt.subplots(nrow, cols, figsize=(4.4 * cols, 3.3 * nrow), squeeze=False)
for ax, mid in zip(axs.flat, mats):
    for m in METHODS:
        s = scan(mid, m)
        if s is None:
            continue
        th, cs = s
        ok = np.isfinite(cs)
        ax.plot(th[ok], cs[ok], "o-" if m == "LU" else "s--", color=COLORS[m], label=m, ms=5)
    ax.set_title(short(mid), fontsize=9)
    ax.set_xlabel("theta (deg)")
    ax.set_ylabel("cross section, column 4")
    ax.legend(fontsize=7)
for ax in axs.flat[len(mats):]:
    ax.axis("off")
fig.suptitle("Theta scan per material and method, -90 to 90 deg in 1 deg steps", fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.97))
fig.savefig(OUT / "theta_curves.png", dpi=130)
plt.close(fig)

# 4. summary table per method
summary = []
for m in METHODS:
    rs = [by[(mid, m)] for mid in mats if (mid, m) in by]
    walls = [num(r["wall_s"]) for r in rs]
    rss = [num(r["peak_rss_mib"]) for r in rs]
    l2 = [num(r["rel_L2_pct"]) for r in rs if r["status"] == "ok"]
    summary.append(dict(method=m, runs=len(rs),
                        ok=sum(r["status"] == "ok" for r in rs),
                        nonfinite=sum(r["status"] == "NONFINITE" for r in rs),
                        median_wall_s=round(float(np.nanmedian(walls)), 2),
                        max_wall_s=round(float(np.nanmax(walls)), 2),
                        median_rss_mib=round(float(np.nanmedian(rss)), 1),
                        max_rss_mib=round(float(np.nanmax(rss)), 1),
                        within_gate=sum(v <= GATE for v in l2 if np.isfinite(v))))
with (OUT / "summary.csv").open("w", newline="") as f:
    wr = csv.DictWriter(f, fieldnames=list(summary[0]))
    wr.writeheader()
    wr.writerows(summary)
for s in summary:
    print(s)
