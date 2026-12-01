"""GaAs-200: outward domain sweep (MSSPEC_TEST_SWEEP_SERIES=3) vs LU, several energies and thread counts."""
import csv, sys
import ped_gaas200 as g
from ped_sweep_test import compare
rows = []
for E in [float(v) for v in sys.argv[1:]] or [20.0, 40.0, 70.0, 100.0]:
    ref, w, rss, _ = g.run(E, "lu", "inversion")
    rows.append(dict(energy=E, method="LU", order="", threads="", rel_L2=0.0, max_pointwise=0.0, wall_s=w, peak_rss_mib=rss)); print(rows[-1], flush=True)
    for thr, orders in (("1", (1, 2, 3, 4)), ("16", (2, 3))):
        for n in orders:
            env = {"MSSPEC_TEST_SWEEP_SERIES": "3", "MSSPEC_SWEEP_ORDER": str(n), "MSSPEC_SWEEP_BETA": "1.0",
                   "MSSPEC_TREE_ACTION_THREADS": thr, "MSSPEC_TREE_GEOMETRY_CACHE": "1", "OMP_NUM_THREADS": thr}
            d, w, rss, _ = g.run(E, f"grp_o{n}_t{thr}", "inversion", env_extra=env)
            if d is None: print("FAILED", E, n, thr, flush=True); continue
            l2, pw = compare(ref, d)
            rows.append(dict(energy=E, method="outward domain sweep", order=n, threads=thr, rel_L2=l2, max_pointwise=pw, wall_s=w, peak_rss_mib=rss))
            print(rows[-1], flush=True)
with open("ped_gaas200_grp_results.csv", "a", newline="") as f:
    wr = csv.DictWriter(f, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
