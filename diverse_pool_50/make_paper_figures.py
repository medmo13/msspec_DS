"""Accuracy figures for the arXiv paper: claim 1 (SE fails for rho>1, slow for rho<1; the sweep handles both).
F5: eps_rel and Pendry R against order, SE (exp) and domain sweep, rho<=1 and rho>1 panels.
F7: order-3 eps_rel against rho(K) for all 50 samples, with the 10 % line.
Sources: timing_results.csv (LU, exp), timing_results_ties.csv (sweep, default tie rule), pool_rho_ped.csv (rho).
Output: plots/paper/F5_accuracy_vs_order.png, plots/paper/F7_eps_vs_rho.png."""
import csv, pathlib, statistics as st
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "plots" / "paper"
OUT.mkdir(parents=True, exist_ok=True)
CAP = 1e4  # diverged SE values are drawn at this level and marked


def load(path):
    return {(r["id"], r["method"]): r for r in csv.DictReader(path.open())}


TIME = {**load(HERE / "timing_results.csv"), **load(HERE / "timing_results_ties.csv")}
RHO = {r["id"]: float(r["rho_ped"]) for r in csv.DictReader((HERE / "pool_rho_ped.csv").open())}
ids = sorted(RHO)


def eps(i, m):
    """eps_rel in % or None when the run diverged or failed."""
    r = TIME.get((i, m))
    if r is None or r["status"] != "ok" or float(r["rel_L2_pct"]) >= 1e10:
        return None
    return float(r["rel_L2_pct"])


def pend(i, m):
    r = TIME.get((i, m))
    if r is None or r["status"] != "ok" or float(r["rel_L2_pct"]) >= 1e10:
        return None
    return float(r["pendry_R"])


ORDERS = [1, 2, 3]
FAMILY = {"exp": "SE (exp)", "sweep": "Domain sweep"}
COL = {"exp": "tab:red", "sweep": "tab:blue"}


def draw_series(ax, sel, fam, getter, clamp):
    """One thin line per sample, a thick median line, diverged points marked on the top edge."""
    for i in sel:
        xs, ys, bad = [], [], []
        for k in ORDERS:
            v = getter(i, f"{fam}{k}")
            if v is None:
                bad.append(k)
            else:
                xs.append(k)
                ys.append(min(v, clamp) if clamp else v)
        if xs:
            ax.plot(xs, ys, color=COL[fam], lw=0.6, alpha=0.25)
        for k in bad if clamp is not None else []:
            ax.plot(k, clamp, marker="^", color=COL[fam], ms=5, alpha=0.6, clip_on=False)
    med = []
    for k in ORDERS:
        vals = [getter(i, f"{fam}{k}") for i in sel]
        vals = [v for v in vals if v is not None]
        med.append(st.median(vals) if vals else float("nan"))
    ax.plot(ORDERS, med, color=COL[fam], lw=2.6, marker="o", label=f"{FAMILY[fam]}, median")


def panel_eps(ax, sel, title):
    draw_series(ax, sel, "exp", eps, CAP)
    draw_series(ax, sel, "sweep", eps, CAP)
    ax.axhline(10, ls="--", color="k", lw=0.9)
    ax.set_yscale("log")
    ax.set_ylim(0.5, CAP * 2)
    ax.set_xticks(ORDERS)
    ax.set_xlim(0.8, 3.2)
    ax.set_title(f"{title} (n = {len(sel)})", fontsize=10)
    ax.grid(alpha=0.25, which="both")


def panel_R(ax, sel, title):
    draw_series(ax, sel, "exp", pend, None)
    draw_series(ax, sel, "sweep", pend, None)
    ax.set_xticks(ORDERS)
    ax.set_xlim(0.8, 3.2)
    ax.set_ylim(-0.02, 1.05)
    ax.set_xlabel("order k (SE) or sweep passes")
    ax.set_title(title, fontsize=10)
    ax.grid(alpha=0.25)


lo = [i for i in ids if RHO[i] <= 1]
hi = [i for i in ids if RHO[i] > 1]

fig, axes = plt.subplots(2, 2, figsize=(9.0, 7.2), sharex=True)
panel_eps(axes[0, 0], lo, r"$\rho(\mathrm{K})\leq 1$")
panel_eps(axes[0, 1], hi, r"$\rho(\mathrm{K})> 1$")
panel_R(axes[1, 0], lo, "Pendry R, theta-adapted")
panel_R(axes[1, 1], hi, "Pendry R, theta-adapted")
axes[0, 0].set_ylabel(r"$\varepsilon_{rel}$ (%), log scale")
axes[1, 0].set_ylabel("R (Pendry)")
axes[0, 0].text(3.15, 11, "10 %", fontsize=8, ha="right", va="bottom")
axes[0, 0].legend(loc="lower left", fontsize=8, frameon=False)
axes[0, 1].text(0.95, 0.03, "triangles: diverged at the top edge",
                transform=axes[0, 1].transAxes, fontsize=7, ha="right")
fig.tight_layout()
fig.savefig(OUT / "F5_accuracy_vs_order.png", dpi=200)
print("wrote", OUT / "F5_accuracy_vs_order.png")

# F7. Order-3 eps_rel against rho(K), all samples
fig, ax = plt.subplots(figsize=(7.0, 4.6))
for m, lab, mk, c in (("exp3", "SE, order 3", "s", "tab:red"), ("sweep3", "Domain sweep, order 3", "o", "tab:blue")):
    xs, ys, bad_x = [], [], []
    for i in ids:
        v = eps(i, m)
        if v is None:
            bad_x.append(RHO[i])
        else:
            xs.append(RHO[i])
            ys.append(v)
    ax.scatter(xs, ys, marker=mk, color=c, s=28, alpha=0.8, label=f"{lab}")
    if bad_x:
        ax.scatter(bad_x, [CAP] * len(bad_x), marker="^", color=c, s=34, alpha=0.8,
                   label=f"{lab}: diverged ({len(bad_x)})")
ax.axhline(10, ls="--", color="k", lw=0.9)
ax.axvline(1, ls=":", color="grey", lw=0.9)
ax.text(1.02, 0.6, r"$\rho(\mathrm{K})=1$", fontsize=8, color="grey")
ax.text(0.15, 11.5, "10 %", fontsize=8)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xticks([0.2, 0.5, 1, 2, 3])
ax.set_xticklabels(["0.2", "0.5", "1", "2", "3"])
ax.minorticks_off()
ax.set_ylim(0.5, CAP * 2)
ax.set_xlabel(r"$\rho(\mathrm{K})$, matched PED kernel (log)")
ax.set_ylabel(r"$\varepsilon_{rel}$ (%), order 3 (log)")
ax.grid(alpha=0.25, which="both")
ax.legend(fontsize=8, loc="upper left", frameon=False)
fig.tight_layout()
fig.savefig(OUT / "F7_eps_vs_rho.png", dpi=200)
print("wrote", OUT / "F7_eps_vs_rho.png")
