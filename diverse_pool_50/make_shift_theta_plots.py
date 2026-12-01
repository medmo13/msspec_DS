"""Theta scans with the cluster beside them, for the recentring study (order 3, Fortran domain sweep).

Per sample, one PNG in plots/shift_theta/: left, the theta scan of LU, the sweep at omega 0.8 without recentring,
the sweep at omega 0.8 with recentring sweep_shift 0.2, and the sweep at omega 1.0; right, the xy and xz projections
of the cluster. Reads runs_timed/<id>/LU and runs_ablation/<id>/{group_atoms_0, shift_0.2, omega_1.0}.
Writes one PNG per sample and prints the paths.
"""
import pathlib
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ase.io import read
from make_cluster_figures import VIEWS, absorber_index, cluster_file, draw_view, legend_handles
from run_theta_scan import theta_file

HERE = pathlib.Path(__file__).resolve().parent
OUTDIR = HERE / "plots" / "shift_theta"
SAMPLES = ["Cu3Au-L12_E6.6_p3", "Al2O3-corundum_E56.4_p6", "Al_E15.0_p4", "Ni_E8.0_p6"]
STYLE = [  # (folder, label, color, linestyle)
    ("LU", "LU (reference)", "black", "-"),
    ("group_atoms_0", "sweep 3, ω 0.8", "tab:purple", "--"),
    ("shift_0.2", "sweep 3, ω 0.8, recentred c 0.2", "tab:green", "-."),
    ("omega_1.0", "sweep 3, ω 1.0", "tab:red", ":"),
]

plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5})


def scan(folder):
    d = np.atleast_2d(np.loadtxt(theta_file(folder), comments="#"))
    return d[:, 0], d[:, 3]


def draw(sid):
    lu_dir = HERE / "runs_timed" / sid / "LU"
    abl = HERE / "runs_ablation" / sid
    fig = plt.figure(figsize=(7.4, 3.3))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1, 1], wspace=0.18, left=0.08, right=0.97, top=0.9, bottom=0.3)
    ax = fig.add_subplot(gs[0, 0])
    for sub, label, color, ls in STYLE:
        folder = lu_dir if sub == "LU" else abl / sub
        th, cs = scan(folder)
        ax.plot(th, cs, ls, color=color, lw=1.6 if sub == "LU" else 1.1, label=label)
    ax.set_xlim(-90, 90); ax.set_xticks([-90, -60, -30, 0, 30, 60, 90])
    ax.set_xlabel(r"$\theta$ (deg)"); ax.set_ylabel("Cross section"); ax.grid(alpha=0.25, lw=0.5)
    ax.legend(fontsize=6.5, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, columnspacing=1.0, handlelength=2.0)
    ax.set_title(f"(a) Theta scan, {sid}", fontsize=8.5, loc="left")
    sample_dir = lu_dir.parent  # cluster_file and absorber_index look in the sample folder
    atoms = read(str(cluster_file(sample_dir)))
    ia = absorber_index(sample_dir, atoms)
    axs = [fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2])]
    for a, view, tag in zip(axs, VIEWS, "bc"):
        draw_view(a, atoms, ia, view)
        a.set_title(f"({tag}) {view[0]} projection, {len(atoms)} atoms", fontsize=8.5, loc="left")
    axs[1].legend(handles=legend_handles(atoms), loc="upper left", bbox_to_anchor=(1.03, 1.0), fontsize=7)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    out = OUTDIR / f"shift_theta_{sid}.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


if __name__ == "__main__":
    for sid in (sys.argv[1:] or SAMPLES):
        print("wrote", draw(sid))
