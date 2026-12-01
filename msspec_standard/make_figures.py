import pathlib, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Circle
import benchmark_always_convergent as bm
from benchmark_sweep import block_sizes
from always_convergent_series import system_matrix, sweep_series, sor_sweep_series, richardson_series, block_sweep_operators

HERE = pathlib.Path(__file__).resolve().parent
D = HERE / "divergent_kernels"; FIG = HERE / "figures"
GEO = pathlib.Path("external/msspec_algo/order_sweep/large_cluster_200atom_20eV/GaAs_20eV_target200/runs")
C = dict(watson="#c0392b", affine="#e67e22", sweep="#1f77b4", sor="#2ca02c", lu="black")

# ---------- Figure 1: concept ----------
fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
xs = np.arange(5)
for ax, title in zip(axes, ["Watson series: order n = n hops in total", "Sweep series: order m = up to m-1 backward hops,\nany number of forward hops"]):
    ax.set_xlim(-0.6, 4.6); ax.set_ylim(-1.7, 2.3); ax.axis("off"); ax.set_title(title, fontsize=11)
    for i in xs:
        ax.add_patch(Circle((i, 0), 0.25, fc="#f4d03f", ec="k")); ax.text(i, 0, str(i + 1), ha="center", va="center", fontweight="bold")
    ax.text(-0.55, -0.62, "atoms in sweep order", fontsize=8, color="gray")
def arc(ax, i, j, color, rad, lw=2):
    ax.add_patch(FancyArrowPatch((i, 0.27), (j, 0.27), connectionstyle=f"arc3,rad={rad}", arrowstyle="-|>", mutation_scale=14, color=color, lw=lw))
a0, a1 = axes
for i, j in [(0, 1), (1, 2)]: arc(a0, i, j, C["watson"], -0.5)
a0.text(2, 1.7, "order 2: only 2 hops\n(e.g. 1 -> 2 -> 3)", ha="center", fontsize=9, color=C["watson"])
a0.text(2, -1.2, "a path with 4 hops needs order 4", ha="center", fontsize=9)
for i, j in [(0, 1), (1, 2), (2, 3), (3, 4)]: arc(a1, i, j, C["sweep"], -0.5)
arc(a1, 4, 1, C["watson"], -0.45)
a1.text(2, 1.9, "ONE sweep: 1->2->3->4->5 and every shorter\nforward chain, all summed exactly", ha="center", fontsize=9, color=C["sweep"])
a1.text(2, -1.2, "red arrow = one backward hop (5 -> 2): added by the next order", ha="center", fontsize=9, color=C["watson"])
fig.suptitle("Same multiple-scattering paths, summed in a different order", fontsize=12)
fig.tight_layout(); fig.savefig(FIG / "fig1_concept.png", dpi=140); plt.close(fig)

# ---------- Figure 2: real data ----------
K, _ = bm.load_kernel(D / "matrices" / "Au_kernel.bin"); n = K.shape[0]
sizes = block_sizes("Au"); A = system_matrix(K)
B = np.zeros((n, 9), dtype=complex); B[np.arange(9), np.arange(9)] = 1
exact = np.linalg.solve(A, B); sc = np.linalg.norm(exact)
err = lambda h: np.array([np.linalg.norm(x - exact) / sc for x in h])
orders = 14
x = np.zeros_like(B); watson = [x]
for _ in range(orders): x = K @ x + B; watson.append(x)
eigK = np.linalg.eigvals(K)
oms = np.linspace(0.02, 1, 99); om = oms[np.argmin([np.max(np.abs(1 + w * (eigK - 1))) for w in oms])]
aff = richardson_series(A, B, om, orders)
sw = sweep_series(A, B, sizes, orders)
sor = sor_sweep_series(A, B, sizes, orders, omega=0.9)
perm, L, Ap = block_sweep_operators(A, sizes)
eigM = np.linalg.eigvals(np.eye(n) - np.linalg.solve(L, Ap))

fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
a = ax[0]
t = np.linspace(0, 2 * np.pi, 200); a.plot(np.cos(t), np.sin(t), "k--", lw=1, label="unit circle (limit for convergence)")
a.scatter(eigK.real, eigK.imag, s=6, c=C["watson"], label=f"Watson: eigenvalues of K, max|λ| = {abs(eigK).max():.2f}")
a.scatter(eigM.real, eigM.imag, s=6, c=C["sweep"], label=f"Sweep: max|λ| = {abs(eigM).max():.2f}")
a.set_xlim(-1.3, 1.3); a.set_ylim(-1.3, 1.3); a.set_aspect("equal"); a.set_xlabel("Re λ"); a.set_ylabel("Im λ")
out = eigK[abs(eigK) > 1]; a.scatter(out.real, out.imag, s=40, facecolors="none", edgecolors="k", lw=1.2, label=f"{len(out)} Watson eigenvalue(s) outside the circle -> divergence")
a.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.12))
a.set_title("(a) Why it converges (Au cluster, 14 atoms)\nseries converges only if all points are inside the circle", fontsize=9)
a = ax[1]
o = np.arange(orders + 1)
a.semilogy(o, np.clip(err(watson), 1e-8, 1e6), "o-", c=C["watson"], label="Watson series (ρ = 1.10 > 1: does not converge)")
a.semilogy(o, err(aff), "s-", c=C["affine"], label=f"renormalized (best affine ω={om:.2f}, needs full spectrum)")
a.semilogy(o, err(sw), "^-", c=C["sweep"], label="sweep series (ω = 1)")
a.semilogy(o, err(sor), "d-", c=C["sor"], label="sweep series, SOR ω = 0.9")
a.axhline(0.1, c="gray", ls=":", lw=1); a.text(0.2, 0.13, "10% error", ha="left", fontsize=8, color="gray")
a.set_ylim(1e-6, 1e3); a.set_xlabel("order (number of passes)"); a.set_ylabel("relative error vs exact (LU)")
a.legend(fontsize=7, loc="lower left"); a.set_title("(b) Error versus order, Au (real MsSpec kernel)", fontsize=9)
a = ax[2]
def curve(p): return np.loadtxt(p)
lu = curve(HERE / "ped_runs/GaAs200/E20/lu/data/GaAs_lu_theta_scan.txt")
s3 = curve(HERE / "ped_runs/GaAs200/E20/sweep_o3_w1.0/data/GaAs_sweep_o3_w1.0_theta_scan.txt")
s5 = curve(HERE / "ped_runs/GaAs200/E20/sweep_o5_w1.0/data/GaAs_sweep_o5_w1.0_theta_scan.txt")
ren = curve(GEO / "g_n_path3_ren1/data/GaAs_g_n_path3_ren1_theta_scan.txt")
a.plot(lu[:, 0], lu[:, 3], "k-", lw=2.5, label="exact (matrix inversion)")
a.plot(ren[:, 0], ren[:, 3], "-", c=C["affine"], lw=1.3, label="existing I_REN (G_n, optimized ω, order 3): 56% error")
a.plot(s3[:, 0], s3[:, 3], "--", c=C["sweep"], lw=1.5, label="sweep, order 3: 8% error")
a.plot(s5[:, 0], s5[:, 3], ":", c=C["sor"], lw=2.2, label="sweep, order 5: 2.9% error")
a.set_xlabel("polar angle θ (deg)"); a.set_ylabel("PED cross section")
a.legend(fontsize=7); a.set_title("(c) Real PED, GaAs 200 atoms, 20 eV", fontsize=9)
fig.tight_layout(); fig.savefig(FIG / "fig2_results.png", dpi=140)
print("ok", om, abs(eigK).max(), abs(eigM).max(), err(sw)[[3, 5, 8]], err(aff)[[3, 5, 8]], err(watson)[[3, 8, 14]])
