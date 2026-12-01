"""Fixed orders 3-5 for the 12 clusters (orders 1,2 and adaptive already in ped_cases_results.csv).
Reference = existing LU run from ped_cases.py. Writes ped_orders_results.csv."""
import csv, re, sys
import numpy as np
from ped_cases import run, CASES, HERE, OUT
from ped_sweep_test import compare

names = [c for c in CASES if "@" not in c]
FIELDS = ["case", "order", "rel_L2", "max_pointwise", "wall_s", "peak_rss_mib"]
path = HERE / "ped_orders_results.csv"; new = not path.exists()
f = path.open("a", newline=""); w = csv.DictWriter(f, fieldnames=FIELDS)
if new: w.writeheader()
for case in (sys.argv[1:] or names):
    src = CASES[case].read_text(); name = re.search(r"'calc' / '([^']+)_expansion'", src).group(1)
    ref = np.loadtxt(OUT / case / "lu" / "data" / f"{name}_lu_theta_scan.txt")
    base = {"MSSPEC_TEST_SWEEP_SERIES": "3", "MSSPEC_SWEEP_BETA": "1.0", "MSSPEC_SWEEP_RESTOL": "0"}
    for o in (3, 4, 5):
        d, wall, rss, out = run(case, f"fixed{o}", "inversion", {**base, "MSSPEC_SWEEP_ORDER": str(o)})
        if d is None: print(case, o, "FAILED", flush=True); continue
        l2, pw = compare(ref, d)
        w.writerow(dict(case=case, order=o, rel_L2=l2, max_pointwise=pw, wall_s=wall, peak_rss_mib=rss)); f.flush()
        print(case, o, round(l2, 4), round(pw, 4), flush=True)
print("done", flush=True)
