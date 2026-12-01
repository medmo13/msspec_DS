"""Publication-style figure for one sample: the theta scan (LU, series orders 1-3, domain sweep orders 1-3) on the left,
and the xy and xz projections of the cluster on the right. Same data and cluster drawing as make_theta_cluster_plots.py,
with a layout for a paper: one row, panel labels (a)-(c), smaller type, and series orders drawn as markers so the
curves can be told apart.

Reads runs/<id>/{LU,exp1..3,dom1..3}/data/scan/*/theta_scan_*.txt (column 4 is the cross section) and the cluster file.
Writes the PNG at OUT, overwriting it.
"""
import pathlib
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ase.io import read
from make_cluster_figures import VIEWS, absorber_index, cluster_file, draw_view, legend_handles

HERE = pathlib.Path(__file__).resolve().parent
RUNS = HERE / "runs"
DEFAULT_RUN = "r_0293_s_0085_ke_806.27_Si_diamond_o_10m2_phi_176.3"
RUN = RUNS / (sys.argv[1] if len(sys.argv) > 1 else DEFAULT_RUN)   # run folder name as the one argument
OUT = HERE / "plots" / "theta_cluster" / f"theta_cluster_{RUN.name}.png"

plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
                     "xtick.labelsize": 7.5, "ytick.labelsize": 7.5})

STYLE = {  # method: (label, color, linestyle, marker, marker offset along theta)
    "LU": ("LU (inversion)", "black", "-", None, 0),
    "exp1": ("series order 1", "tab:cyan", "none", "o", 0),
    "exp2": ("series order 2", "tab:green", "none", "s", 3),
    "exp3": ("series order 3", "tab:blue", "none", "^", 6),
    "dom1": ("domain sweep 1", "tab:red", "--", None, 0),
    "dom2": ("domain sweep 2", "tab:orange", "--", None, 0),
    "dom3": ("domain sweep 3", "tab:purple", "--", None, 0),
}


def scan(run, method):
    files = sorted((run / method / "data").rglob("*theta*.txt"))
    d = np.atleast_2d(np.loadtxt(files[0], comments="#"))
    return d[:, 0], d[:, 3]


def title(run):
    name = run.name
    if name.startswith("r_"):
        mat = name.split("_ke_")[1].split("_")[1]
        ke = name.split("_ke_")[1].split("_")[0]
    else:   # BO-style name, for example GaAs_E5.0_p6
        mat, rest = name.split("_E")
        ke = rest.split("_")[0]
    return f"{mat}, {float(ke):g} eV"


def plot_theta(ax, run):
    for k, (label, color, ls, mk, off) in STYLE.items():
        th, cs = scan(run, k)
        ok = np.isfinite(cs)
        ax.plot(th[ok], cs[ok], ls, color=color, lw=1.8 if k == "LU" else 1.1, label=label,
                marker=mk, ms=3.2, markevery=(off, 8) if mk else None, markerfacecolor="none",
                markeredgewidth=0.8)
    ax.set_xlim(-90, 90)
    ax.set_xticks([-90, -60, -30, 0, 30, 60, 90])
    ax.set_xlabel(r"$\theta$ (deg)")
    ax.set_ylabel("Cross section")
    ax.grid(alpha=0.25, lw=0.5)
    ax.legend(fontsize=6.5, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=4, columnspacing=1.0, handlelength=2.0)
    ax.set_title(f"(a) Theta scan, {title(run)}", fontsize=8.5, loc="left")


def draw_cluster(axs, run):
    atoms = read(str(cluster_file(run)))
    ia = absorber_index(run, atoms)
    for ax, view, tag in zip(axs, VIEWS, "bc"):
        draw_view(ax, atoms, ia, view)
        ax.set_title(f"({tag}) {view[0]} projection, {len(atoms)} atoms", fontsize=8.5, loc="left")
    axs[1].legend(handles=legend_handles(atoms), loc="upper left", bbox_to_anchor=(1.03, 1.0), fontsize=7)


fig = plt.figure(figsize=(7.4, 3.3))
gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1, 1], wspace=0.18, left=0.08, right=0.97, top=0.9, bottom=0.3)
plot_theta(fig.add_subplot(gs[0, 0]), RUN)
draw_cluster([fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2])], RUN)
OUT.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT, dpi=300, bbox_inches="tight")
plt.close(fig)
print("wrote", OUT)
