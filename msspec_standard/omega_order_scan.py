"""Domain sweep with relaxation omega in {0.6,0.7,0.8,0.9,1.0} at orders {3,6,9,12} on the divergent clusters.

Whole theta scan (phi=0) relative L2 in % vs LU, worst point in % as additive info. Writes omega_order_scan.csv.
"""
import csv, pathlib
import numpy as np
from benchmark_methods import run

HERE = pathlib.Path(__file__).resolve().parent
CASES = ["BO1_W_E6", "BO2_W_E5", "BO3_W_E7", "BO4_Ni_E5", "BO10_Al_E5"]
OMEGAS = ["0.6", "0.7", "0.8", "0.9", "1.0"]
ORDERS = [3, 6, 9, 12]
def lu(case):
    return np.loadtxt(next((HERE / "methods_runs" / case / "LU" / "data").glob("*theta_scan.txt")), comments="#")
rows = []
for case in CASES:
    ref = lu(case); a = ref[:, 3]; floor = 1e-3 * np.abs(a).max()
    for om in OMEGAS:
        for k in ORDERS:
            env = {"MSSPEC_TEST_SWEEP_SERIES": "3", "MSSPEC_SWEEP_ORDER": str(k), "MSSPEC_SWEEP_RESTOL": "0",
                   "MSSPEC_SWEEP_BETA": om}
            data, wall, rss, note, _ = run(case, f"om{om}_o{k}", "inversion", "", env)
            if data is None:
                rows.append(dict(case=case, omega=om, order=k, note=note)); continue
            b = data[:, 3]
            l2 = 100 * np.linalg.norm(b - a) / np.linalg.norm(a)
            worst = 100 * np.max(np.abs(b - a) / np.maximum(np.abs(a), floor))
            rows.append(dict(case=case, omega=om, order=k, wholescan_L2_pct=round(l2, 3), worst_pct=round(worst, 3),
                             wall_s=round(wall, 2), peak_rss_mib=round(rss, 1), note=note))
            print(case, om, k, round(l2, 3), round(worst, 3), flush=True)
keys = sorted({k for r in rows for k in r}, key=lambda k: (k not in ("case", "omega", "order"), k))
with open(HERE / "omega_order_scan.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
print("done", flush=True)
