"""One figure per sample: the theta scan of LU (inversion), series expansion orders 1-3 and domain sweep orders 1-3,
next to the atomic cluster drawn as in make_cluster_figures.py (xy and xz projections, absorber ringed).

Reads runs/<id>/{LU,exp1..3,dom1..3}/data/*theta*.txt and the cluster file of each run. Writes plots/theta_cluster/.
Each scan covers -90 to 90 deg in 1 deg steps (181 points). The theta panel uses a linear y-axis.
"""
import pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ase.io import read
from make_cluster_figures import VIEWS, absorber_index, cluster_file, draw_view, legend_handles

HERE = pathlib.Path(__file__).resolve().parent
RUNS, OUT = HERE / "runs", HERE / "plots" / "theta_cluster"
OUT.mkdir(parents=True, exist_ok=True)

STYLE = {  # method: (label, color, linestyle)
    "LU": ("LU (inversion)", "black", "-"),
    "exp1": ("series order 1", "tab:cyan", ":"),
    "exp2": ("series order 2", "tab:green", ":"),
    "exp3": ("series order 3", "tab:blue", ":"),
    "dom1": ("domain sweep 1", "tab:red", "--"),
    "dom2": ("domain sweep 2", "tab:orange", "--"),
    "dom3": ("domain sweep 3", "tab:purple", "--"),
}


def scan(run, method):
    files = sorted((run / method / "data").rglob("*theta*.txt"))
    if not files:
        return None
    d = np.atleast_2d(np.loadtxt(files[0], comments="#"))
    return d[:, 0], d[:, 3]


def short(run):
    name = run.name
    if name.startswith("r_"):
        return name.split("_ke_")[1].split("_")[1]
    return name.split("_")[0]


def title(run):
    name = run.name
    if name.startswith("r_"):
        mat = name.split("_ke_")[1].split("_")[1]
        ke = name.split("_ke_")[1].split("_")[0]
        return f"{mat}, {float(ke):g} eV"
    mat, rest = name.split("_E")
    return f"{mat}, {float(rest.split('_')[0]):g} eV"


def draw_cluster(fig, cell, run):
    atoms = read(str(cluster_file(run)))
    ia = absorber_index(run, atoms)
    sub = cell.subgridspec(1, 2, wspace=0.15)
    axs = [fig.add_subplot(sub[0, k]) for k in range(2)]
    for ax, view in zip(axs, VIEWS):
        draw_view(ax, atoms, ia, view)
        ax.set_title(f"{view[0]} projection, {len(atoms)} atoms", fontsize=9)
    axs[1].legend(handles=legend_handles(atoms), loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=7,
                  frameon=False)


runs = sorted(p for p in RUNS.iterdir() if (p / "LU").exists())
for run in runs:
    fig = plt.figure(figsize=(15, 5.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.6])
    ax = fig.add_subplot(gs[0, 0])
    for k in ["LU", "exp1", "exp2", "exp3", "dom1", "dom2", "dom3"]:
        s = scan(run, k)
        if s is None:
            continue
        th, cs = s
        ok = np.isfinite(cs)
        label, color, ls = STYLE[k]
        ax.plot(th[ok], cs[ok], ls, color=color, lw=2 if k == "LU" else 1.4, label=label)
    ax.set_xlabel("theta (deg)")
    ax.set_ylabel("cross section, column 4")
    ax.set_title(f"Theta scan, {title(run)}", fontsize=10)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7, loc="best")
    draw_cluster(fig, gs[0, 1], run)
    fig.tight_layout()
    out = OUT / f"theta_cluster_{run.name}.png"   # run id, not material: several samples share a material
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print("wrote", out.name)
