"""Try domain-sweep knobs (relaxation omega, group size) on divergent clusters, theta scan at phi=0.

Compares each run to the LU theta scan (column 3) with the whole-scan relative L2 in %, and reports the worst point.
Writes sweep_fix_scan.csv next to this file.
"""
import csv, pathlib, sys
import numpy as np
from benchmark_methods import run
from ped_sweep_test import compare

HERE = pathlib.Path(__file__).resolve().parent
CASES = sys.argv[1:] or ["BO1_W_E6", "BO4_Ni_E5"]
ORDER = "12"
CONFIGS = [
    ("omega1_auto", {"MSSPEC_SWEEP_BETA": "1.0"}),
    ("omega0.7_auto", {"MSSPEC_SWEEP_BETA": "0.7"}),
    ("omega0.5_auto", {"MSSPEC_SWEEP_BETA": "0.5"}),
    ("omega1_g8", {"MSSPEC_SWEEP_BETA": "1.0", "MSSPEC_SWEEP_GROUP_ATOMS": "8"}),
    ("omega1_g16", {"MSSPEC_SWEEP_BETA": "1.0", "MSSPEC_SWEEP_GROUP_ATOMS": "16"}),
    ("omega0.5_g8", {"MSSPEC_SWEEP_BETA": "0.5", "MSSPEC_SWEEP_GROUP_ATOMS": "8"}),
]
def lu(case):
    f = next((HERE / "methods_runs" / case / "LU" / "data").glob("*theta_scan.txt"))
    return np.loadtxt(f, comments="#")
rows = []
for case in CASES:
    ref = lu(case)
    for name, knobs in CONFIGS:
        env = {"MSSPEC_TEST_SWEEP_SERIES": "3", "MSSPEC_SWEEP_ORDER": ORDER, "MSSPEC_SWEEP_RESTOL": "0", **knobs}
        data, wall, rss, note, _ = run(case, f"fix_{name}_o{ORDER}", "inversion", "", env)
        if data is None:
            rows.append(dict(case=case, config=name, note=note)); print(case, name, "FAILED", flush=True); continue
        b, a = data[:, 3], ref[:, 3]
        l2 = 100 * np.linalg.norm(b - a) / np.linalg.norm(a)
        rel, _ = compare(ref, data)
        floor = 1e-3 * np.abs(a).max()
        worst = 100 * np.max(np.abs(b - a) / np.maximum(np.abs(a), floor))
        rows.append(dict(case=case, config=name, wholescan_L2_pct=round(l2, 3), worst_pct=round(worst, 3),
                         wall_s=round(wall, 2), peak_rss_mib=round(rss, 1), note=note))
        print(case, name, round(l2, 3), round(worst, 3), round(wall, 2), note, flush=True)
with open(HERE / "sweep_fix_scan.csv", "w", newline="") as f:
    keys = sorted({k for r in rows for k in r}, key=lambda k: (k != "case", k != "config", k))
    w = csv.DictWriter(f, fieldnames=keys); w.writeheader(); w.writerows(rows)
print("done", flush=True)
