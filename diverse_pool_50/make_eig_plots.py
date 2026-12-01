"""Eigenvalue plots from the MsSpec Fortran runs (pool_eigs/<id>/{K,M_w0.8,M_w1.0}/eigenvalues.dat).

  plots/eigs/eigs_complex_plane.png   eig(K) (series) and eig(M) (domain sweep, omega = 0.8) for representative samples, unit circle
  plots/eigs/eigs_all_samples.png     the same for every sample with Fortran eigenvalues
  plots/eigs/rho_K_vs_rho_M.png       spectral radius of M against that of K, all samples, omega = 0.8 and 1.0
"""
import csv, pathlib, struct
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "plots" / "eigs"; OUT.mkdir(parents=True, exist_ok=True)
rows = [r for r in csv.DictReader((HERE / "pool_eigs_results.csv").open()) if r["status"] == "ok"]
ids = sorted({r["id"] for r in rows if sum(q["id"] == r["id"] for q in rows) == 3}, key=lambda i: float(next(r["rho"] for r in rows if r["id"] == i and r["tag"] == "K")))
info = {r["id"]: r for r in rows if r["tag"] == "K"}
mat = {r["id"]: r for r in csv.DictReader((HERE / "pool_50.csv").open())}


def eigs(i, tag):
    raw = (HERE / "pool_eigs" / i / tag / "eigenvalues.dat").read_bytes()
    _, n = struct.unpack("<fi", raw[:8])
    return np.frombuffer(raw, dtype="<c16", offset=8, count=n)


def name(i):
    m = mat[i]
    mt = m["material"] if not m["material"].startswith("r_") else i.split("_ke_")[1].split("_")[1]
    return f"{mt}, {float(m['ke_eV']):g} eV, {m['natoms']} atoms"


def panel(ax, i, small=False):
    eK, eM = eigs(i, "K"), eigs(i, "M_w0.8")
    t = np.linspace(0, 2 * np.pi, 300)
    ax.plot(np.cos(t), np.sin(t), "k--", lw=0.8)
    s = 3 if small else 6
    ax.scatter(eK.real, eK.imag, s=s, c="tab:red", alpha=0.7, lw=0)
    ax.scatter(eM.real, eM.imag, s=s, c="tab:blue", alpha=0.7, lw=0)
    ax.text(0.02, 0.02, f"ρ(K) = {abs(eK).max():.2f}\nρ(M) = {abs(eM).max():.2f}", transform=ax.transAxes, fontsize=6 if small else 8,
            va="bottom", bbox=dict(fc="white", ec="0.7", lw=0.5))
    lim = max(1.15, 1.08 * abs(eK).max())
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
    ax.set_title(f"{name(i)}\nn = {len(eK)}, {int((abs(eK) > 1).sum())} eigenvalues of K outside the circle", fontsize=7 if small else 9)
    ax.tick_params(labelsize=6); ax.set_xlabel("Re λ", fontsize=7); ax.set_ylabel("Im λ", fontsize=7)


rhos = {i: float(info[i]["rho"]) for i in ids}
pick = [ids[0], min(ids, key=lambda i: abs(rhos[i] - 0.7)), min(ids, key=lambda i: abs(rhos[i] - 1.2)), max(ids, key=lambda i: rhos[i])]
fig, axs = plt.subplots(1, 4, figsize=(17, 5.4))
for ax, i in zip(axs, pick):
    panel(ax, i)
from matplotlib.lines import Line2D
LEG = [Line2D([], [], marker="o", ls="", c="tab:red", label="series expansion: eigenvalues of K"),
       Line2D([], [], marker="o", ls="", c="tab:blue", label="domain sweep: eigenvalues of M (ω = 0.8)"),
       Line2D([], [], ls="--", c="k", label="unit circle (convergence limit)")]
fig.legend(handles=LEG, loc="lower center", ncol=3, fontsize=9)
fig.suptitle("Eigenvalues from MsSpec Fortran (EIG): series kernel K and domain sweep matrix M (ω = 0.8); dashed = unit circle", fontsize=10)
fig.tight_layout(rect=(0, 0.06, 1, 0.95)); fig.savefig(OUT / "eigs_complex_plane.png", dpi=140); plt.close(fig)

cols = 5; nr = -(-len(ids) // cols)
fig, axs = plt.subplots(nr, cols, figsize=(3.6 * cols, 4.4 * nr), squeeze=False)
for ax, i in zip(axs.flat, ids):
    panel(ax, i, small=True)
for ax in axs.flat[len(ids):]:
    ax.axis("off")
fig.legend(handles=LEG, loc="lower center", ncol=3, fontsize=10)
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(OUT / "eigs_all_samples.png", dpi=110); plt.close(fig)

rK = np.array([rhos[i] for i in ids])
r8 = np.array([float(next(r["rho"] for r in rows if r["id"] == i and r["tag"] == "M_w0.8")) for i in ids])
r10 = np.array([float(next(r["rho"] for r in rows if r["id"] == i and r["tag"] == "M_w1.0")) for i in ids])
fig, ax = plt.subplots(figsize=(6.2, 5.2))
ax.scatter(rK, r8, c="tab:blue", label="domain sweep ω = 0.8 (default)", s=28)
ax.scatter(rK, r10, c="tab:green", marker="s", label="domain sweep ω = 1.0", s=22)
x = np.linspace(0.05, 3.2, 50)
ax.plot(x, x, "k:", lw=1, label="ρ(M) = ρ(K)"); ax.axhline(1, color="k", ls="--", lw=0.8); ax.axvline(1, color="k", ls="--", lw=0.8)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("spectral radius of the series kernel, ρ(K)")
ax.set_ylabel("spectral radius of the sweep matrix, ρ(M)")
ax.set_title("Fortran EIG, all pool samples computed", fontsize=9); ax.legend(fontsize=8); ax.grid(alpha=0.3, which="both")
fig.tight_layout(); fig.savefig(OUT / "rho_K_vs_rho_M.png", dpi=140); plt.close(fig)
print("samples", len(ids), "->", OUT)
