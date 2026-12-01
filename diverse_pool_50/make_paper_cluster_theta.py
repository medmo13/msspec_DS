"""F2, F4: cluster pictures coloured by outward domain, and theta scans with the cluster beside them, for the four
representative samples. Serves claims 1 and 4 (the sweep at order 3 on each class; where it fails).
The absorber is read from the cluster header (absorber=N). outward_geo_groups seeds from atom 0, so the atoms are
reordered with the absorber first, grouped, and the group indices are mapped back to the original atom indices.
Run data are not changed. Theta scans: runs/<id>/<method>/data/*theta*.txt (181 rows), columns 0 (theta) and 3 (I).
Writes plots/paper/F2_cluster_groups.png and plots/paper/F4_theta_<id>.png."""
import csv, pathlib, re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from ase.io import read
from ase.data import covalent_radii
from ase.data.colors import jmol_colors

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "msspec_standard"))
from always_convergent_series import outward_geo_groups, default_group_atoms  # noqa: E402

RUNS = HERE / "runs"
OUT = HERE / "plots" / "paper"
OUT.mkdir(parents=True, exist_ok=True)
IDS = ["Cu3Au-L12_E6.6_p3", "Fe_E100.0_p6", "MgO_E85.0_p6", "MgO_E5.0_p6"]
METHODS = ["LU", "exp1", "exp2", "exp3", "dom1", "dom2", "dom3"]
STYLE = {  # (label, colour, linestyle, marker)
    "LU": ("LU", "k", "-", None),
    "exp1": ("SE 1", "tab:cyan", "-", "o"),
    "exp2": ("SE 2", "tab:green", "-", "s"),
    "exp3": ("SE 3", "tab:blue", "-", "^"),
    "dom1": ("sweep 1", "tab:red", "--", "o"),
    "dom2": ("sweep 2", "tab:orange", "--", "s"),
    "dom3": ("sweep 3", "tab:purple", "--", "^"),
}
GROUP_COL = ["tab:red", "tab:blue", "tab:green", "tab:orange", "tab:purple", "tab:brown", "tab:pink", "tab:olive",
             "tab:cyan", "goldenrod"]
VIEWS = [("xy", 0, 1, 2, "x (Å)", "y (Å)"), ("xz", 0, 2, 1, "x (Å)", "z (Å)")]
BOND_TOL = 1.2
RHO = {r["id"]: float(r["rho_ped"]) for r in csv.DictReader((HERE / "pool_rho_ped.csv").open())}
TIME = {}
for fn in ("timing_results.csv", "timing_results_ties.csv"):
    for r in csv.DictReader((HERE / fn).open()):
        TIME[(r["id"], r["method"])] = r


def cluster_file(i):
    return sorted((RUNS / i / "LU" / "data").glob("*cluster.xyz"))[0]


def absorber_from_header(path):
    m = re.search(r"absorber=(\d+)", path.read_text().splitlines()[1])
    return int(m.group(1))


def groups_for(atoms, ia):
    """Outward groups in original atom indices. Emitter first for the grouping call, then mapped back."""
    order = [ia] + [k for k in range(len(atoms)) if k != ia]
    pos = atoms.positions[order]
    g = default_group_atoms(len(atoms))
    grp = outward_geo_groups(pos, g)
    return [[order[k] for k in gr] for gr in grp]


def bonds(pos, num):
    r = covalent_radii[num]
    d = np.linalg.norm(pos[:, None] - pos[None], axis=-1)
    cut = BOND_TOL * (r[:, None] + r[None])
    i, j = np.where((d > 0.1) & (d < cut) & np.triu(np.ones_like(d, bool), 1))
    return i, j


def draw_view(ax, atoms, ia, view, colours, title):
    _, h, v, dp, xl, yl = view
    pos, num = atoms.positions, atoms.numbers
    P = pos[:, [h, v]]
    depth = pos[:, dp]
    rad = covalent_radii[num] * 0.75
    i, j = bonds(pos, num)
    ax.add_collection(LineCollection([[P[a], P[b]] for a, b in zip(i, j)], colors="0.35", linewidths=1.2, zorder=1))
    for k in np.argsort(depth):
        shade = 0.75 + 0.25 * (depth[k] - depth.min()) / max(np.ptp(depth), 1e-9)
        face = np.clip(np.array(colours[k]) * shade, 0, 1)
        ax.add_patch(plt.Circle(P[k], rad[k], facecolor=face, edgecolor="k", linewidth=0.5, zorder=2 + 0.001 * k))
    ax.add_patch(plt.Circle(P[ia], rad[ia] * 1.18, fill=False, edgecolor="k", linewidth=2.2, zorder=1000))
    pad = rad.max() + 0.4
    lo, hi = P.min(axis=0) - pad, P.max(axis=0) + pad
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[1], hi[1])
    ax.set_aspect("equal")
    ax.set_xlabel(xl, fontsize=8)
    ax.set_ylabel(yl, fontsize=8)
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    x0, y0 = lo[0] + 0.4, lo[1] + 0.4
    ax.plot([x0, x0 + 2], [y0, y0], color="k", lw=2.5, solid_capstyle="butt", zorder=1001)
    ax.text(x0 + 1, y0 + 0.25, "2 Å", ha="center", va="bottom", fontsize=7.5, zorder=1001)
    ax.set_title(title, fontsize=8.5)


def group_colours(atoms, groups):
    col = [None] * len(atoms)
    for g, idx in enumerate(groups):
        for k in idx:
            col[k] = GROUP_COL[g % len(GROUP_COL)]
    return [matplotlib.colors.to_rgb(c) for c in col]


def label(i):
    mat, rest = i.split("_E")
    return f"{mat}, {float(rest.split('_')[0]):g} eV"


# F2. Cluster pictures coloured by outward group, for the four samples, xy and xz projections.
fig, axs = plt.subplots(len(IDS), 2, figsize=(7.4, 3.3 * len(IDS)))
for row, i in enumerate(IDS):
    f = cluster_file(i)
    atoms = read(str(f))
    ia = absorber_from_header(f)
    groups = groups_for(atoms, ia)
    cols = group_colours(atoms, groups)
    for ax, view in zip(axs[row], VIEWS):
        draw_view(ax, atoms, ia, view, cols,
                  f"{label(i)}, {len(atoms)} atoms, {len(groups)} groups" if view[0] == "xy" else f"{view[0]} projection")
fig.text(0.5, 0.005, "Colours: outward domains G1 (absorber) to Gn. Black ring: absorber. Fixed group size per sample.",
         ha="center", fontsize=8)
fig.tight_layout(rect=(0, 0.02, 1, 1))
out = OUT / "F2_cluster_groups.png"
fig.savefig(out, dpi=200)
plt.close(fig)
print("wrote", out)


# F4. Theta scans (left) with the xy cluster beside them, one figure per sample.
def scan(i, m):
    fs = sorted((RUNS / i / m / "data").glob("*theta*.txt"))
    a = np.loadtxt(fs[0], comments="#")
    return a[:, 0], a[:, 3], a.shape[0]


for i in IDS:
    f = cluster_file(i)
    atoms = read(str(f))
    ia = absorber_from_header(f)
    cols = group_colours(atoms, groups_for(atoms, ia))
    fig = plt.figure(figsize=(9.6, 4.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.9, 1], wspace=0.25, left=0.08, right=0.98, top=0.86, bottom=0.30)
    ax = fig.add_subplot(gs[0])
    skipped = []
    for m in METHODS:
        th, y, rows = scan(i, m)
        assert rows == 181, (i, m, rows)
        lab, c, ls, mk = STYLE[m]
        t = TIME.get((i, m.replace("dom", "sweep")))
        if m == "LU":
            tag = "reference"
        else:
            eps = float(t["rel_L2_pct"])
            if eps >= 1e10 or t["status"] != "ok":
                skipped.append(lab)
                continue
            tag = f"ε {eps:.3g} %, R {float(t['pendry_R']):.3g}"
        ax.plot(th, y, color=c, ls=ls, lw=1.8 if m == "LU" else 1.2, marker=mk, markevery=15, ms=4,
                label=f"{lab}: {tag}" if m != "LU" else lab)
    ax.set_yscale("log")
    ax.set_xlabel(r"$\theta$ (deg)")
    ax.set_ylabel("cross section (arb. units, log)")
    ax.set_xlim(-90, 90)
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=7, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3)
    note = f"ρ(K) = {RHO[i]:.2f}"
    if skipped:
        note += f". Not shown (non-finite): {', '.join(skipped)}"
    ax.set_title(f"{label(i)}: θ scan. {note}", fontsize=8.5)
    axc = fig.add_subplot(gs[1])
    draw_view(axc, atoms, ia, VIEWS[0], cols, f"{len(atoms)} atoms, outward groups")
    out = OUT / f"F4_theta_{i}.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print("wrote", out, "skipped:", skipped)
