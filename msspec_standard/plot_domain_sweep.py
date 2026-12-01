"""Figures for the domain sweep: group partition of a real cluster (Rh, 6 planes, 183 atoms) and error comparison."""
import csv, pathlib, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent / "rho_atoms"))
from make_start import build

HERE = pathlib.Path(__file__).resolve().parent
c = build("Rh", 6)
pos = c.positions; ab = c.absorber; n = len(c)
pos = pos - pos[ab]
r = np.linalg.norm(pos[:, None] - pos[None], axis=2); np.fill_diagonal(r, np.inf)
G = min(32, max(8, (n + 2) // 3))   # GATOMS default from the Fortran code

# greedy partition as in MS_SWEEP_GRP: seed = unassigned atom nearest the absorber, then add the
# unassigned atom with the largest sum of 1/r to the current group
d_abs = np.linalg.norm(pos, axis=1)
group = -np.ones(n, int); g = 0; unassigned = set(range(n))
while unassigned:
    seed = min(unassigned, key=lambda i: d_abs[i]); members = [seed]; unassigned.remove(seed)
    while len(members) < G and unassigned:
        cand = max(unassigned, key=lambda j: sum(1 / r[j, m] for m in members))
        members.append(cand); unassigned.remove(cand)
    group[members] = g; g += 1
print("atoms", n, "group size", G, "groups", g, "sizes", np.bincount(group).tolist())

fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 5.2))
sc = a1.scatter(pos[:, 0], pos[:, 2], c=group, cmap="tab20", s=28, edgecolors="k", linewidths=0.2)
a1.scatter(0, 0, marker="*", s=300, c="red", zorder=5, label="absorber")
a1.set_xlabel("x (Å)"); a1.set_ylabel("z (Å)"); a1.set_aspect("equal")
a1.set_title(f"Domain groups (Rh, 6 planes, {n} atoms, {g} groups)\ncolour = group index, 0 = seeded at absorber")
a1.legend(loc="upper right", fontsize=8)
cb = fig.colorbar(sc, ax=a1, fraction=0.046); cb.set_label("group index")

# error comparison for the Rh clusters from the benchmark
rows = list(csv.DictReader(open(HERE / "methods_benchmark.csv")))
cases = ["BO5_Rh_E27", "BO6_Rh_E28", "BO8_Rh_E26"]
methods = [("atom sweep order 6", "atom sweep o6", "#9467bd"), ("domain sweep order 2", "domain o2", "#1f77b4"),
           ("domain sweep order 3", "domain o3", "#2ca02c"), ("domain sweep adaptive", "domain adaptive", "#17becf")]
x = np.arange(len(cases)); w = 0.2
for k, (m, lab, col) in enumerate(methods):
    ys = []
    for cs in cases:
        r_ = next(r for r in rows if r["case"] == cs and r["method"] == m)
        ys.append(float(r_["max_pointwise"]) if r_["note"] != "fallback to LU" else np.nan)
    a2.bar(x + (k - 1.5) * w, ys, w, color=col, label=lab)
a2.axhline(0.1, color="k", ls="--", lw=1); a2.text(len(cases) - 0.5, 0.11, "10% target", ha="right", fontsize=8)
a2.set_yscale("log"); a2.set_xticks(x); a2.set_xticklabels([c_.replace("_", "\n") for c_ in cases])
a2.set_ylabel("max pointwise error vs LU (log)"); a2.set_title("Error vs LU on Rh clusters (below dashed line = usable)")
a2.legend(fontsize=8); a2.grid(axis="y", alpha=0.3)
fig.tight_layout(); fig.savefig(HERE / "plots" / "domain_sweep_groups.png", dpi=130)
print("saved")
