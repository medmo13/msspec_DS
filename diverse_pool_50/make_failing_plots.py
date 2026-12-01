"""Theta curves of the samples that miss the 10% relative L2 gate at domain sweep order 3.

Reads domain_sweep_results.csv (failing set), results.csv and runs/<id>/{LU,dom1..3,exp1..3}/data/*theta*.txt.
Writes plots/domain/failing_theta_curves.png. Each scan covers -90 to 90 deg in 1 deg steps (181 points).
The y-axis is log scale, so only points with a positive cross section are drawn.
"""
import csv, pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
RUNS, OUT = HERE / "runs", HERE / "plots" / "domain"
ORDERS = [1, 2, 3]
GATE = 10.0   # relative L2 error gate (%) used in PLAN.md
ORD_COL = {1: "tab:red", 2: "tab:orange", 3: "tab:purple"}
EXP_COL = {1: "tab:cyan", 2: "tab:green", 3: "tab:blue"}

dom_rows = list(csv.DictReader((HERE / "domain_sweep_results.csv").open()))
ser_rows = list(csv.DictReader((HERE / "results.csv").open()))
by = {(r["id"], r["method"]): r for r in dom_rows + ser_rows}
RHO = {r["id"]: float(r["rho"]) for r in csv.DictReader((HERE / "pool_50.csv").open())}
failing = [r["id"] for r in dom_rows
           if r["method"] == "dom3" and not (r["status"] == "ok" and float(r["rel_L2_pct"]) <= GATE)]
OUT.mkdir(parents=True, exist_ok=True)


def short(mid):
    r = by[(mid, "LU")]
    name = r["material"] if not r["material"].startswith("r_") else r["id"].split("_ke_")[1].split("_")[1]
    return f"{name}, {float(r['ke_eV']):g} eV"


def scan(mid, method):
    files = sorted((RUNS / mid / method / "data").rglob("*theta*.txt"))
    if not files:
        return None
    d = np.atleast_2d(np.loadtxt(files[0], comments="#"))
    return d[:, 0], d[:, 3]


def draw(ax, th, cs, **kw):
    pos = np.isfinite(cs) & (cs > 0)
    ax.plot(th[pos], cs[pos], **kw)


cols = 4
nrow = -(-len(failing) // cols)
fig, axs = plt.subplots(nrow, cols, figsize=(4.4 * cols, 3.4 * nrow), squeeze=False)
for ax, mid in zip(axs.flat, failing):
    lu = scan(mid, "LU")
    draw(ax, lu[0], lu[1], linestyle="-", color="black", lw=2, label="LU")
    for k in ORDERS:
        s = scan(mid, f"dom{k}")
        if s is None:
            continue
        draw(ax, s[0], s[1], linestyle="--", color=ORD_COL[k], lw=1.2, label=f"domain order {k}")
    for k in ORDERS:
        s = scan(mid, f"exp{k}")
        if s is None:
            continue
        draw(ax, s[0], s[1], linestyle=":", color=EXP_COL[k], lw=1.6, label=f"series order {k}")
    ax.set_yscale("log")
    d3 = float(by[(mid, "dom3")]["rel_L2_pct"])
    ax.set_title(f"{short(mid)}, rho {RHO[mid]:.2f}\norder 3 rel L2 {d3:.1f}%", fontsize=8)
    ax.set_xlabel("theta (deg)", fontsize=8)
    ax.set_ylabel("cross section, column 4 (log)", fontsize=7)
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=6, loc="best")
for ax in axs.flat[len(failing):]:
    ax.axis("off")
fig.suptitle("Samples above the 10% gate at domain sweep order 3: LU, domain sweep (dashed) "
             "and series expansion (dotted), log scale", fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.96))
out = OUT / "failing_theta_curves.png"
fig.savefig(out, dpi=130)
plt.close(fig)
print("wrote", out, len(failing), "samples")
