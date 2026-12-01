"""Theta scans with the cluster beside them, high-rho samples plus low-rho references (order 3).

Per sample, one PNG in plots/highrho_theta/: left, the theta scan of LU, the unshifted sweep at omega 0.8
(runs/<id>/dom3), the sweep at omega 0.8 with recentring sweep_shift 0.2 (runs_recentring/<id>/shift_0.2),
and the sweep at omega 1.0 (runs_recentring/<id>/omega_1.0); right, the xy and xz projections of the cluster.
Reads runs_timed/<id>/LU for the reference. Writes one PNG per sample and prints the paths.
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
OUTDIR = HERE / "plots" / "highrho_theta"
SAMPLES = [  # high rho first, then low-rho references
    "r_2181_s_0611_ke_36.85_LaAlO3_perovskite_o_00m1_phi_96.5",
    "W_E6.0_p6",
    "Ni_E5.0_p6",
    "Ir_E27.7_p6",
    "Cu3Au-L12_E6.6_p3",
    "r_0293_s_0085_ke_806.27_Si_diamond_o_10m2_phi_176.3",
]
STYLE = [  # (label, color, linestyle, folder builder)
    ("LU (reference)", "black", "-", lambda sid: HERE / "runs_timed" / sid / "LU"),
    ("sweep 3, ω 0.8", "tab:purple", "--", lambda sid: HERE / "runs" / sid / "dom3"),
    ("sweep 3, ω 0.8, recentred c 0.2", "tab:green", "-.", lambda sid: HERE / "runs_recentring" / sid / "shift_0.2"),
    ("sweep 3, ω 1.0", "tab:red", ":", lambda sid: HERE / "runs_recentring" / sid / "omega_1.0"),
]

plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5})


def scan(folder):
    d = np.atleast_2d(np.loadtxt(theta_file(folder), comments="#"))
    return d[:, 0], d[:, 3]


def draw(sid):
    sample_dir = HERE / "runs_timed" / sid
    fig = plt.figure(figsize=(7.4, 3.3))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1, 1], wspace=0.18, left=0.08, right=0.97, top=0.9, bottom=0.3)
    ax = fig.add_subplot(gs[0, 0])
    for i, (label, color, ls, folder_of) in enumerate(STYLE):
        th, cs = scan(folder_of(sid))
        ax.plot(th, cs, ls, color=color, lw=1.6 if i == 0 else 1.1, label=label)
    ax.set_xlim(-90, 90); ax.set_xticks([-90, -60, -30, 0, 30, 60, 90])
    ax.set_xlabel(r"$\theta$ (deg)"); ax.set_ylabel("Cross section"); ax.grid(alpha=0.25, lw=0.5)
    ax.legend(fontsize=6.5, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, columnspacing=1.0, handlelength=2.0)
    ax.set_title(f"(a) Theta scan, {sid}", fontsize=8.0, loc="left")
    atoms = read(str(cluster_file(sample_dir)))
    ia = absorber_index(sample_dir, atoms)
    axs = [fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[0, 2])]
    for a, view, tag in zip(axs, VIEWS, "bc"):
        draw_view(a, atoms, ia, view)
        a.set_title(f"({tag}) {view[0]} projection, {len(atoms)} atoms", fontsize=8.5, loc="left")
    axs[1].legend(handles=legend_handles(atoms), loc="upper left", bbox_to_anchor=(1.03, 1.0), fontsize=7)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    out = OUTDIR / f"highrho_theta_{sid}.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


if __name__ == "__main__":
    for sid in (sys.argv[1:] or SAMPLES):
        print("wrote", draw(sid))
