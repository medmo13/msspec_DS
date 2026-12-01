"""F1, F3, F6: method schematic, eig(K) against eig(M) in the complex plane, and rho(K) against rho(M) for the
matched kernels. Serves claims 1 and 2 (the sweep changes the spectrum; rho(M) < rho(K)).
F1 is a schematic, not data. F3 and F6 read pool_kernels/spectra/<id>.npz (eig_K, eig_M_w0.8) and paper_spectra.csv.
Writes plots/paper/F1_method_schematic.png, F3_spectra_complex_plane.png, F6_rho_K_vs_rho_M.png."""
import csv, pathlib, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "plots" / "paper"
OUT.mkdir(parents=True, exist_ok=True)
SPEC = HERE / "pool_kernels" / "spectra"
ROWS = {r["id"]: r for r in csv.DictReader((HERE / "paper_spectra.csv").open())}
plt.rcParams.update({"font.size": 9, "axes.linewidth": 0.8})


def label(i):
    """Material and energy from a sample id, for example Cu3Au-L12_E6.6_p3 -> Cu3Au-L12, 6.6 eV."""
    mat, rest = i.split("_E")
    return f"{mat}, {float(rest.split('_')[0]):g} eV"


def short(i):
    """Material only, for point labels in F6. Radial-cut ids (r_..._ke_<E>_<material>_...) give the material."""
    m = re.search(r"ke_[\d.]+_([A-Za-z0-9-]+?)(?:_|$)", i)
    return m.group(1) if m else i.split("_E")[0]


# F1. Schematic. Left: a toy cluster with three outward domains. Right: one pass of the sweep.
fig, (a, b) = plt.subplots(1, 2, figsize=(9.2, 4.3), gridspec_kw={"width_ratios": [1, 1.15]})
COL = ["tab:red", "tab:blue", "tab:green"]
shells = [(0.0, [(0.0, 0.0)]), (1.0, [(np.cos(t), np.sin(t)) for t in np.arange(6) * np.pi / 3]),
          (2.0, [(2 * np.cos(t), 2 * np.sin(t)) for t in np.arange(12) * np.pi / 6]),
          (3.0, [(3 * np.cos(t), 3 * np.sin(t)) for t in np.arange(12) * np.pi / 6])]
for sites, col in zip([shells[0][1] + shells[1][1], shells[2][1], shells[3][1]], COL):
    xs, ys = zip(*sites)
    a.scatter(xs, ys, s=170, color=col, alpha=0.35, edgecolors="none")
    a.scatter(xs, ys, s=60, color=col, edgecolors="k", linewidths=0.5)
a.scatter([0], [0], s=170, facecolors="none", edgecolors="k", linewidths=1.6)
a.text(0, -0.55, "absorber", ha="center", fontsize=8)
handles = [plt.Line2D([], [], marker="o", ls="", ms=7, mfc=c, mec="k", alpha=0.6) for c in COL]
a.legend(handles, ["G1: absorber and nearest shell", "G2: next shell", "G3: outer shell"],
         loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=3, fontsize=7.5, frameon=False,
         handletextpad=0.3, columnspacing=1.0)
a.set_aspect("equal")
a.set_xlim(-3.7, 3.7)
a.set_ylim(-4.0, 3.6)
a.axis("off")
a.set_title("(a) Domains grow outward (schematic)", loc="left", fontsize=9.5)

b.set_xlim(-0.9, 10)
b.set_ylim(0, 10)
b.axis("off")
b.set_title("(b) One pass of the outward domain sweep", loc="left", fontsize=9.5)


def box(x, y, w, h, text, fc="white", ec="k"):
    b.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.05,rounding_size=0.15", fc=fc, ec=ec, lw=0.9))
    b.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=8)


def arrow(p, q, color="k"):
    b.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=10, color=color, lw=1.0))


box(0.4, 8.2, 9.2, 1.2, "Start: X = 0, source B fixed by the absorber")
for k, (x, col) in enumerate(zip([0.4, 3.7, 7.0], COL)):
    box(x, 5.0, 2.9, 1.5, f"G{k + 1}: local solve\nof its own block", fc="white", ec=col)
arrow((1.7, 8.2), (1.7, 6.5))
arrow((3.0, 5.75), (3.7, 5.75))
arrow((6.3, 5.75), (7.0, 5.75))
b.text(3.35, 6.8, "outward", fontsize=7, ha="center")
b.text(6.65, 6.8, "outward", fontsize=7, ha="center")
box(0.4, 2.4, 9.2, 1.4, "Pass done: every group updated once (one matrix product\nwith the full coupling)")
arrow((8.3, 5.0), (8.3, 3.8))
box(0.4, 0.2, 9.2, 1.1, "Stop after k passes (k = sweep order).\nOutput: tau(j0), the column of the absorber.")
arrow((5.0, 2.4), (5.0, 1.3))
# Feedback loop: leave the left edge of "Pass done", run along the left margin, enter G1 from the left.
b.plot([0.4, -0.2, -0.2], [3.1, 3.1, 5.75], ls="--", color="tab:red", lw=1.1)
arrow((-0.2, 5.75), (0.4, 5.75), color="tab:red")
b.text(-0.5, 4.4, "next pass", color="tab:red", fontsize=7.5, ha="center", va="center", rotation=90)
b.text(5.0, 4.4, "next pass: coupling carried back to G1", color="tab:red", fontsize=7.5, ha="center")
fig.tight_layout()
fig.savefig(OUT / "F1_method_schematic.png", dpi=200)
plt.close(fig)
print("wrote", OUT / "F1_method_schematic.png")

# F3. eig(K) against eig(M) in the complex plane for three kernels: rho(K) below, near and above 1.
CASES = ["Cu3Au-L12_E6.6_p3", "SiC_E21.7_p5", "Pt_E35.6_p5"]
t = np.linspace(0, 2 * np.pi, 300)
fig, axs = plt.subplots(1, 3, figsize=(10.4, 3.9))
for ax, i in zip(axs, CASES):
    z = np.load(SPEC / f"{i}.npz")
    K, M = z["eig_K"], z["eig_M_w0.8"]
    lim = max(1.2, 1.1 * max(np.abs(K).max(), np.abs(M).max()))
    ax.plot(np.cos(t), np.sin(t), "k--", lw=0.8)
    ax.axhline(0, color="grey", lw=0.4)
    ax.axvline(0, color="grey", lw=0.4)
    ax.scatter(K.real, K.imag, s=8, c="tab:red", label=r"eig($\mathbf{K}$)")
    ax.scatter(M.real, M.imag, s=8, c="tab:blue", label=r"eig($\mathbf{M}$), $\omega$ 0.8")
    out = np.abs(K) > 1
    if out.any():
        ax.scatter(K[out].real, K[out].imag, s=26, facecolors="none", edgecolors="k", lw=0.6)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.set_xlabel("Re")
    ax.set_title(f"{label(i)}\n" + rf"$\rho(\mathbf{{K}})$ = {float(ROWS[i]['rho_K']):.2f}, "
                 + rf"$\rho(\mathbf{{M}})$ = {float(ROWS[i]['rho_M_w0.8']):.2f}", fontsize=9)
axs[0].set_ylabel("Im")
axs[0].legend(loc="upper left", fontsize=7.5, frameon=False, markerscale=2)
fig.text(0.5, 0.005, "Dashed: unit circle. Open circles: eig(K) outside it (the series diverges). "
         "Full spectra from the matched PED kernel.", ha="center", fontsize=7.5)
fig.tight_layout(rect=(0, 0.04, 1, 1))
fig.savefig(OUT / "F3_spectra_complex_plane.png", dpi=200)
plt.close(fig)
print("wrote", OUT / "F3_spectra_complex_plane.png")

# F6. rho(K) against rho(M) for the 15 matched kernels in paper_spectra.csv.
rk = np.array([float(r["rho_K"]) for r in ROWS.values()])
fig, ax = plt.subplots(figsize=(6.2, 5.6))
hi = 1.1 * max(rk.max(), max(float(r["rho_M_w0.8"]) for r in ROWS.values()))
ax.plot([0, hi], [0, hi], "k--", lw=0.9, label=r"$\rho(\mathbf{M})=\rho(\mathbf{K})$")
ax.axvline(1, color="grey", lw=0.8)
ax.axhline(1, color="grey", lw=0.8)
for key, mk, lab, col in (("rho_M_w0.8", "o", r"$\omega$ 0.8", "tab:blue"),
                          ("rho_M_w1.0", "s", r"$\omega$ 1.0", "tab:purple")):
    ys = np.array([float(r[key]) for r in ROWS.values()])
    ax.scatter(rk, ys, marker=mk, s=30, color=col, alpha=0.85, label=lab)
# Offsets cycle through six directions so neighbouring points near rho = 1 do not share a label position.
OFF = [(5, -9), (5, 4), (-5, 5), (-5, -11), (6, -2), (-6, -9)]
order = sorted(ROWS, key=lambda i: float(ROWS[i]["rho_K"]))
for k, i in enumerate(order):
    dx, dy = OFF[k % len(OFF)]
    ax.annotate(short(i), (float(ROWS[i]["rho_K"]), float(ROWS[i]["rho_M_w0.8"])), xytext=(dx, dy),
                textcoords="offset points", fontsize=6.5, color="0.25", ha="left" if dx > 0 else "right")
ax.set_xlim(0, hi)
ax.set_ylim(0, hi)
ax.set_aspect("equal")
ax.set_xlabel(r"$\rho(\mathbf{K})$, matched PED kernel")
ax.set_ylabel(r"$\rho(\mathbf{M})$, sweep iteration matrix")
ax.legend(loc="upper left", fontsize=8, frameon=False)
ax.grid(alpha=0.2)
ax.text(hi * 0.98, 0.04, "ρ(M) < ρ(K) below the diagonal", ha="right", fontsize=7.5, color="0.35")
fig.tight_layout()
fig.savefig(OUT / "F6_rho_K_vs_rho_M.png", dpi=200)
plt.close(fig)
print("wrote", OUT / "F6_rho_K_vs_rho_M.png")
