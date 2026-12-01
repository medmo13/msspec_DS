"""Plots of the domain sweep (MSSPEC_TEST_SWEEP_SERIES=3, RESTOL=0) against LU and the series expansion.

Reads domain_sweep_results.csv, results.csv and runs/<id>/{LU,dom1..3,exp1..3}/data/*theta*.txt. Writes plots/domain/.
Each scan covers -90 to 90 deg in 1 deg steps (181 points).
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
ids = list(dict.fromkeys(r["id"] for r in dom_rows))
OUT.mkdir(parents=True, exist_ok=True)
SAMPLE_COL = {mid: plt.get_cmap("tab10")(i) for i, mid in enumerate(ids)}


def num(x):
    return float(x) if x not in ("", None) else np.nan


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


def err(mid, prefix, k, col):
    r = by.get((mid, f"{prefix}{k}"))
    return num(r[col]) if r and r["status"] == "ok" else np.nan


# 1. theta curves: LU and the three domain orders, one panel per sample
cols = 3
nrow = -(-len(ids) // cols)
fig, axs = plt.subplots(nrow, cols, figsize=(4.6 * cols, 3.4 * nrow), squeeze=False)
for ax, mid in zip(axs.flat, ids):
    lu = scan(mid, "LU")
    ax.plot(lu[0], lu[1], "-", color="black", lw=2, label="LU")
    for k in ORDERS:
        s = scan(mid, f"dom{k}")
        if s is None:
            continue
        th, cs = s
        ok = np.isfinite(cs)
        ax.plot(th[ok], cs[ok], "--", color=ORD_COL[k], lw=1.2, label=f"domain order {k}")
    for k in ORDERS:
        s = scan(mid, f"exp{k}")
        if s is None:
            continue
        th, cs = s
        ok = np.isfinite(cs)
        ax.plot(th[ok], cs[ok], ":", color=EXP_COL[k], lw=1.6, label=f"series order {k}")
    ax.set_title(f"{short(mid)}, rho {RHO[mid]:.2f}", fontsize=9)
    ax.set_xlabel("theta (deg)")
    ax.set_ylabel("cross section, column 4")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7, loc="best")
for ax in axs.flat[len(ids):]:
    ax.axis("off")
fig.suptitle("Domain sweep (dashed) and series expansion (dotted) vs LU, linear scale, theta scan -90 to 90 deg in 1 deg steps",
             fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.97))
fig.savefig(OUT / "theta_curves_domain.png", dpi=130)
plt.close(fig)

# 2. error vs order: each sample as a thin line, the median over samples as a thick line
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
for ax, col in [(a1, "max_pointwise_pct"), (a2, "rel_L2_pct")]:
    dom_all = np.array([[err(mid, "dom", k, col) for k in ORDERS] for mid in ids])
    ser_all = np.array([[err(mid, "exp", k, col) for k in ORDERS] for mid in ids])
    ax.plot(ORDERS, dom_all.T, "-", color="tab:red", alpha=0.2, lw=0.8)
    ax.plot(ORDERS, ser_all.T, ":", color="tab:blue", alpha=0.2, lw=0.8)
    ax.plot(ORDERS, np.nanmedian(dom_all, axis=0), "o-", color="tab:red", lw=2.2, label="domain sweep, median")
    ax.plot(ORDERS, np.nanmedian(ser_all, axis=0), "x:", color="tab:blue", lw=2.2, label="series expansion, median")
    ax.set_yscale("log")
    ax.set_xticks(ORDERS)
    ax.set_xlabel("order")
    ax.grid(alpha=0.3)
a1.set_ylabel("max pointwise error (%)")
a1.set_title("Worst pointwise error vs LU", fontsize=10)
a2.set_ylabel("relative L2 error (%)")
a2.set_title("Whole-scan relative L2 vs LU", fontsize=10)
a2.axhline(GATE, ls=":", color="grey", lw=1)
a2.text(1.03, GATE * 1.15, f"{GATE:g} % gate", color="grey", fontsize=8)
handles, labels = a1.get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=2, fontsize=8, bbox_to_anchor=(0.5, 0.06))
fig.text(0.5, 0.02, "Thin lines: each sample. Thick lines: median over samples. Red solid: domain sweep. "
         "Blue dotted: series expansion.", ha="center", fontsize=8)
fig.tight_layout(rect=(0, 0.16, 1, 1))
fig.savefig(OUT / "error_vs_order_domain.png", dpi=130)
plt.close(fig)

# 3. wall time and peak RSS: LU and the three domain orders
methods = ["LU", "dom1", "dom2", "dom3"]
meth_col = {"LU": "black", "dom1": ORD_COL[1], "dom2": ORD_COL[2], "dom3": ORD_COL[3]}
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.5, 4.8))
x = np.arange(len(ids))
w = 0.2
for i, m in enumerate(methods):
    t = [num(by[(mid, m)]["wall_s"]) if (mid, m) in by else np.nan for mid in ids]
    g = [num(by[(mid, m)]["peak_rss_mib"]) if (mid, m) in by else np.nan for mid in ids]
    a1.bar(x + (i - 1.5) * w, t, w, color=meth_col[m], label=m)
    a2.bar(x + (i - 1.5) * w, g, w, color=meth_col[m], label=m)
for ax, ylabel, title in [(a1, "wall time (s)", "Wall time per run"), (a2, "peak RSS (MiB)", "Peak memory per run")]:
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels([short(mid).split(",")[0] for mid in ids], rotation=30, ha="right", fontsize=8)
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=10)
    ax.grid(alpha=0.3, axis="y")
    ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(OUT / "time_memory_domain.png", dpi=130)
plt.close(fig)
print("wrote", sorted(p.name for p in OUT.glob("*.png")))
