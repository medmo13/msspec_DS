"""Theta scans of the back-end benchmark in the paper F4 house style (helpers of diverse_pool_50/make_paper_cluster_theta.py),
one figure per case: LU and the domain sweep of every back end with the cluster beside the scan, and below it the
difference of each back end from the standard sweep. Scans: runs/<id>/<cfg>/ (last run), LU: ../runs/<id>/LU.
Argument: benchmark CSV name (default bench_backend). Output: plots/theta_<id>.png and ../../cpc_domain_sweep/figures/bk_<id>.pdf."""
import csv, pathlib, re, sys
import numpy as np

H = pathlib.Path(__file__).resolve().parent; S = H.parent; ROOT = S.parents[1]; POOL = ROOT / "diverse_pool_50"
OUT = H / "plots"; OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(ROOT / "msspec_standard/material_platform"))
from platform_common import compare  # noqa: E402
src = (POOL / "make_paper_cluster_theta.py").read_text().split("# F2.")[0]
g = {}
exec(compile(src.replace('HERE = pathlib.Path(__file__).resolve().parent', f'HERE = pathlib.Path("{POOL}")')
             .replace('OUT.mkdir(parents=True, exist_ok=True)', ''), "house", "exec"), g)
plt, VIEWS, draw_view, group_colours, groups_for = (g[k] for k in
    ("plt", "VIEWS", "draw_view", "group_colours", "groups_for"))
from ase.io import read  # noqa: E402

CFG = {  # cfg: (label, colour, linestyle, marker, first marker)
    "cpu": ("Sweep, standard", "tab:red", "--", "o", 0),
    "cpu_stored": ("Stored rows, CPU FP64", "tab:blue", ":", "+", 1),
    "gpu32": ("GPU FP32", "tab:purple", "--", "^", 4),
    "gputf32": ("GPU TF32", "tab:green", ":", "v", 6),
    "gpu16": ("GPU FP16", "tab:orange", "--", "s", 8),
    "gpubf16": ("GPU BF16", "tab:brown", ":", "x", 10),
}
NAME = sys.argv[1] if len(sys.argv) > 1 else "bench_backend"
info = {r["case"]: r for r in csv.DictReader((H / f"{NAME}.csv").open()) if r["cfg"] == "gpu32" and r["status"] == "ok"}
ART = ROOT / "article/cpc_domain_sweep/figures"


def cluster(c):
    run = (S / "runs" / c / "LU" / "run.py").read_text()
    m = re.search(r"read\('([^']+)'", run)
    if m:
        a = read(m.group(1), format="extxyz"); return a, int(np.flatnonzero(a.arrays["is_absorber"])[0])
    f = sorted((S / "runs" / c / "LU" / "data").glob("*cluster.xyz"))[0]
    return read(str(f)), int(re.search(r"absorber=(\d+)", f.read_text().splitlines()[1]).group(1))


def scan(d):
    a = np.loadtxt(sorted((d / "data").rglob("*theta*.txt"))[0], comments="#")
    assert len(a) == 181, (d, len(a)); return a


for c, row in info.items():
    atoms, ia = cluster(c); cols = group_colours(atoms, groups_for(atoms, ia))
    fig = plt.figure(figsize=(9.6, 5.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.9, 1], height_ratios=[2.6, 1], wspace=0.22, hspace=0.08,
                          left=0.11, right=0.98, top=0.93, bottom=0.22)
    ax = fig.add_subplot(gs[0, 0]); ad = fig.add_subplot(gs[1, 0], sharex=ax)
    lu = scan(S / "runs" / c / "LU"); cpu = scan(H / "runs" / c / "cpu")
    ax.plot(lu[:, 0], lu[:, 3], color="k", lw=1.8, label="LU")
    for k, (lab, col, ls, mk, first) in CFG.items():
        a = scan(H / "runs" / c / k)
        eps, R = compare(lu, a)
        ax.plot(a[:, 0], a[:, 3], color=col, ls=ls, lw=1.1, marker=mk, markevery=(first, 12), ms=4,
                label=f"{lab}: ε {eps:.3g} %, R {R:.3g}")
        if k != "cpu":
            diff = np.abs(a[:, 3] - cpu[:, 3]) / np.max(np.abs(cpu[:, 3]))
            ad.plot(a[:, 0], np.where(diff > 0, diff, np.nan), color=col, ls="none", marker=mk, ms=3, mfc="none", label=lab)
    ax.set_yscale("log"); ax.set_ylabel("cross section (arb. units, log)"); ax.set_xlim(-90, 90)
    ax.grid(alpha=0.25, which="both"); ax.tick_params(labelbottom=False)
    ad.set_xlabel(r"$\theta$ (deg)"); ad.set_yscale("log"); ad.set_ylabel("|difference| from\nstandard sweep / max", fontsize=8)
    ad.grid(alpha=0.25)
    h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ad.get_legend_handles_labels()
    ad.legend(h1, l1, fontsize=7, frameon=False, loc="upper center", bbox_to_anchor=(0.53, -0.42), ncol=3, columnspacing=1.0)
    fig.legend(h2, l2, fontsize=7, frameon=False, loc="lower right", bbox_to_anchor=(0.98, 0.04), ncol=1,
               title="lower panel", title_fontsize=7.5)
    mat, rest = c.split("_E")
    ax.set_title(f"{mat}, {float(rest.split('_')[0]):g} eV, matrix order {row['n']}: θ scan", fontsize=9)
    draw_view(fig.add_subplot(gs[:, 1]), atoms, ia, VIEWS[0], cols, f"{len(atoms)} atoms, outward groups")
    out = OUT / f"theta_{c}.png"
    fig.savefig(out, dpi=200); fig.savefig(ART / f"bk_{c}.pdf"); plt.close(fig); print("wrote", out)
