"""GaAs-200: matrix-free sweep (MSSPEC_TEST_SWEEP_SERIES=2, chunk 1) vs LU, several energies."""
import csv, sys
import ped_gaas200 as g
from ped_sweep_test import compare
rows = []
for E in [float(v) for v in sys.argv[1:]] or [20.0, 40.0, 70.0, 100.0]:
    ref, w, rss, _ = g.run(E, "lu", "inversion")
    rows.append(dict(energy=E, method="LU", order="", omega="", rel_L2=0.0, max_pointwise=0.0, wall_s=w, peak_rss_mib=rss))
    print(rows[-1], flush=True)
    for om, orders in (("0.9", (4, 5, 6)), ("1.0", (5,))):
        for n in orders:
            env = {"MSSPEC_TEST_SWEEP_SERIES": "2", "MSSPEC_SWEEP_CHUNK": "1", "MSSPEC_SWEEP_ORDER": str(n), "MSSPEC_SWEEP_BETA": om}
            d, w, rss, _ = g.run(E, f"mf_o{n}_w{om}", "inversion", env_extra=env)
            if d is None: print("FAILED", E, n, om, flush=True); continue
            l2, pw = compare(ref, d)
            rows.append(dict(energy=E, method="matrix-free sweep", order=n, omega=om, rel_L2=l2, max_pointwise=pw, wall_s=w, peak_rss_mib=rss))
            print(rows[-1], flush=True)
with open("ped_gaas200_mf_results.csv", "a", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
