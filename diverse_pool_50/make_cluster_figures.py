"""Cluster figures in the style of computational materials science papers: two orthogonal projections per sample,
atoms as shaded spheres coloured by element (Jmol palette), bonds as sticks between neighbours, the absorber ringed,
and a 2 A scale bar. Reads the same cluster files as make_theta_cluster_plots.py (ase.io.read). Writes plots/cluster/.
"""
import pathlib, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from ase.io import read
from ase.data import covalent_radii, atomic_numbers
from ase.data.colors import jmol_colors

HERE = pathlib.Path(__file__).resolve().parent
RUNS, OUT = HERE / "runs", HERE / "plots" / "cluster"
P3000 = pathlib.Path("external/msspec_ML/prod3000/runs")
OUT.mkdir(parents=True, exist_ok=True)
BOND_TOL = 1.2   # bond if d < BOND_TOL * (r_i + r_j), covalent radii from ase
VIEWS = [("xy", 0, 1, 2, "x (Å)", "y (Å)"), ("xz", 0, 2, 1, "x (Å)", "z (Å)")]   # (name, h, v, depth, labels)


def cluster_file(run):
    own = sorted((run / "LU" / "data").glob("*cluster.xyz"))
    return own[0] if own else P3000 / run.name / "cluster.xyz"


def absorber_index(run, atoms):
    src = (run / "LU" / "run.py").read_text()
    m = re.search(r"cluster\.absorber = (\d+)\s*$", src, re.M)
    if m:
        return int(m.group(1))
    return int(np.argmin(np.linalg.norm(atoms.positions, axis=1)))


def label(run):
    name = run.name
    if name.startswith("r_"):
        mat = name.split("_ke_")[1].split("_")[1]
        return f"{mat}"
    return name.split("_E")[0]


def bonds(pos, num):
    r = covalent_radii[num]
    d = np.linalg.norm(pos[:, None] - pos[None], axis=-1)
    cut = BOND_TOL * (r[:, None] + r[None])
    i, j = np.where((d > 0.1) & (d < cut) & np.triu(np.ones_like(d, bool), 1))
    return i, j


def draw_view(ax, atoms, ia, view):
    _, h, v, dp, xl, yl = view
    pos = atoms.positions
    num = atoms.numbers
    P = pos[:, [h, v]]
    depth = pos[:, dp]
    rad = covalent_radii[num] * 0.75
    i, j = bonds(pos, num)
    segs = [[P[a], P[b]] for a, b in zip(i, j)]
    ax.add_collection(LineCollection(segs, colors="0.35", linewidths=1.3, zorder=1))
    order = np.argsort(depth)   # far atoms first
    for k in order:
        col = jmol_colors[num[k]]
        shade = 0.75 + 0.25 * (depth[k] - depth.min()) / max(np.ptp(depth), 1e-9)
        face = np.clip(np.array(col) * shade, 0, 1)
        ax.add_patch(plt.Circle(P[k], rad[k], facecolor=face, edgecolor="k", linewidth=0.6, zorder=2 + 0.001 * k))
    ax.add_patch(plt.Circle(P[ia], rad[ia] * 1.18, fill=False, edgecolor="red", linewidth=2.2, zorder=1000))
    pad = rad.max() + 0.4   # leave room for the largest drawn sphere, so no atom is cut at the frame edge
    lo, hi = P.min(axis=0) - pad, P.max(axis=0) + pad
    ax.set_xlim(lo[0], hi[0]); ax.set_ylim(lo[1], hi[1])
    ax.set_aspect("equal")
    ax.set_xlabel(xl); ax.set_ylabel(yl)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    # 2 A scale bar in the lower-left corner
    x0 = lo[0] + 0.4; y0 = lo[1] + 0.4
    ax.plot([x0, x0 + 2], [y0, y0], color="k", lw=2.5, solid_capstyle="butt", zorder=1001)
    ax.text(x0 + 1, y0 + 0.25, "2 Å", ha="center", va="bottom", fontsize=8, zorder=1001)


def legend_handles(atoms):
    from matplotlib.lines import Line2D
    syms = sorted(set(atoms.get_chemical_symbols()), key=lambda s: atomic_numbers[s])
    h = [Line2D([], [], marker="o", ls="", markerfacecolor=jmol_colors[atomic_numbers[s]], markeredgecolor="k",
                markersize=8, label=s) for s in syms]
    h.append(Line2D([], [], marker="o", ls="", markerfacecolor="none", markeredgecolor="red", markeredgewidth=2,
                    markersize=10, label="absorber"))
    return h


if __name__ == "__main__":
    runs = sorted(p for p in RUNS.iterdir() if (p / "LU").exists())
    for run in runs:
        atoms = read(str(cluster_file(run)))
        ia = absorber_index(run, atoms)
        fig, axs = plt.subplots(1, 2, figsize=(9.5, 4.8))
        for ax, view in zip(axs, VIEWS):
            draw_view(ax, atoms, ia, view)
            ax.set_title(f"{view[0]} projection", fontsize=9)
        axs[1].legend(handles=legend_handles(atoms), loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=8,
                      frameon=False)
        fig.suptitle(f"{label(run)}: {len(atoms)}-atom cluster, absorber atom {ia}", fontsize=10)
        fig.tight_layout()
        out = OUT / f"cluster_{label(run)}.png"
        fig.savefig(out, dpi=200)
        plt.close(fig)
        print("wrote", out.name)
