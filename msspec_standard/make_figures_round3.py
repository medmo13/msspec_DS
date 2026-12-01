import csv, pathlib, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = pathlib.Path(__file__).resolve().parent
old = list(csv.DictReader(open(HERE / "ped_gaas200_results.csv")))
grp = [r for r in csv.DictReader(open(HERE / "ped_gaas200_grp_results.csv")) if r["method"] != "LU" and r["threads"] == "1"]
GEO = pathlib.Path("external/msspec_algo/order_sweep/large_cluster_200atom_20eV/GaAs_20eV_target200/runs")
fig, ax = plt.subplots(1, 5, figsize=(21, 4.4), gridspec_kw=dict(width_ratios=[1, 1, 1, 1, 1.5]))
for a, E in zip(ax[:4], ("20.0", "40.0", "70.0", "100.0")):
    def pts(rows, method, om=None, key="max_pointwise"):
        xs = [(int(r["order"]), float(r[key]) * 100) for r in rows if r["energy"] == E and r["method"] == method and (om is None or r["omega"] == om) and r["order"]]
        return sorted(xs)
    s1 = pts(old, "sweep", "1.0"); s09 = pts(old, "sweep", "0.9"); g = pts(grp, "outward domain sweep")
    a.semilogy(*zip(*s1), "^-", c="#1f77b4", label="atom sweep (round 2)")
    a.semilogy(*zip(*s09), "d-", c="#2ca02c", label="atom sweep, SOR 0.9")
    a.semilogy(*zip(*g), "o-", c="#d62728", lw=2.2, label="outward domain sweep (new)")
    ren = [float(r["max_pointwise"]) * 100 for r in old if r["energy"] == E and r["method"] == "G_n fixed omega"]
    a.axhline(ren[0], c="#e67e22", ls="--", lw=1.2, label="G_n renormalized, order 3")
    a.axhline(10, c="gray", ls=":"); a.set_ylim(0.05, 400); a.set_xlim(0.5, 8.5)
    a.set_title(f"GaAs 200 atoms, {float(E):g} eV", fontsize=10); a.set_xlabel("order (operator passes)")
    if E == "20.0": a.set_ylabel("max pointwise PED error vs exact (%)"); a.legend(fontsize=7, loc="upper right")
a = ax[4]
def curve(p): return np.loadtxt(p)
R = HERE / "ped_runs/GaAs200/E20"
lu = curve(R / "lu/data/GaAs_lu_theta_scan.txt")
a.plot(lu[:, 0], lu[:, 3], "k-", lw=3, label="exact (matrix inversion)")
ren = curve(GEO / "g_n_path3_ren1/data/GaAs_g_n_path3_ren1_theta_scan.txt")
a.plot(ren[:, 0], ren[:, 3], "-", c="#e67e22", lw=1.2, label="existing I_REN order 3: 56% error")
for n, st, c in ((1, "--", "#9467bd"), (2, ":", "#d62728")):
    d = curve(R / f"grp_o{n}_t1/data/GaAs_grp_o{n}_t1_theta_scan.txt")
    e = [float(r["rel_L2"]) * 100 for r in grp if r["energy"] == "20.0" and r["order"] == str(n)][0]
    a.plot(d[:, 0], d[:, 3], st, c=c, lw=2, label=f"outward domain sweep, order {n}: {e:.1f}% error")
a.set_xlabel("polar angle θ (deg)"); a.set_ylabel("PED cross section"); a.legend(fontsize=7); a.set_title("PED curve at 20 eV", fontsize=10)
fig.tight_layout(); fig.savefig(HERE / "figures" / "fig3_round3.png", dpi=130); print("ok")
