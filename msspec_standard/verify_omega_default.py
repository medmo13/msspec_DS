"""Verify the rebuilt library with the new default omega=0.8 (no omega env var) at fixed order 12, all ten clusters.

Whole theta scan (phi=0) relative L2 in % vs LU, worst point in % as additive info. Writes verify_omega_default.csv.
"""
import csv, pathlib
import numpy as np
from benchmark_methods import run, CASES
HERE = pathlib.Path(__file__).resolve().parent
rows = []
for case in [c for c in CASES if c.startswith("BO")]:
    a = np.loadtxt(next((HERE/"methods_runs"/case/"LU"/"data").glob("*theta_scan.txt")), comments="#")[:, 3]
    floor = 1e-3*np.abs(a).max()
    env = {"MSSPEC_TEST_SWEEP_SERIES": "3", "MSSPEC_SWEEP_ORDER": "12", "MSSPEC_SWEEP_RESTOL": "0"}
    data, wall, rss, note, _ = run(case, "verify_default_omega_o12", "inversion", "", env)
    b = data[:, 3]
    l2 = 100*np.linalg.norm(b-a)/np.linalg.norm(a)
    worst = 100*np.max(np.abs(b-a)/np.maximum(np.abs(a), floor))
    rows.append(dict(case=case, wholescan_L2_pct=round(l2, 4), worst_pct=round(worst, 3), wall_s=round(wall, 2), peak_rss_mib=round(rss, 1), note=note))
    print(case, round(l2, 4), round(worst, 3), round(wall, 2), note, flush=True)
with open(HERE/"verify_omega_default.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("done", flush=True)
