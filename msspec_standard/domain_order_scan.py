"""Domain sweep (MSSPEC_TEST_SWEEP_SERIES=3) at fixed orders 1..12 on the top-10 Bayesian clusters.

Reference = LU run of the same case (methods_runs/<case>/LU). RESTOL=0 so each run does exactly `order` passes.
Writes domain_order_scan.csv (resumable). Usage: python domain_order_scan.py [case ...]
"""
import csv, pathlib, sys
import numpy as np
from benchmark_methods import CASES, OUT, run
from ped_sweep_test import compare

HERE = pathlib.Path(__file__).resolve().parent
CSV = HERE / "domain_order_scan.csv"
FIELDS = ["case", "material", "energy", "natoms", "order", "rel_L2", "max_pointwise", "wall_s", "peak_rss_mib", "note"]
BO = [c for c in CASES if c.startswith("BO")]

def main(names):
    new = not CSV.exists(); f = CSV.open("a", newline=""); w = csv.DictWriter(f, fieldnames=FIELDS)
    if new: w.writeheader()
    done = {(r["case"], int(r["order"])) for r in csv.DictReader(CSV.open())} if not new else set()
    for case in names or BO:
        mat, E, planes, emp, rot = CASES[case]
        t = list((OUT / case / "LU" / "data").glob("*theta_scan.txt"))
        ref = np.loadtxt(t[0])
        for order in range(1, 13):
            if (case, order) in done: continue
            label = f"domain order scan {order}"
            data, wall, rss, note, nat = run(case, label, "inversion", "",
                                             {"MSSPEC_TEST_SWEEP_SERIES": "3", "MSSPEC_SWEEP_ORDER": str(order),
                                              "MSSPEC_SWEEP_RESTOL": "0"})
            row = dict(case=case, material=mat, energy=E, natoms=nat, order=order, wall_s=round(wall, 2),
                       peak_rss_mib=round(rss, 1), note=note)
            if data is not None:
                l2, pw = compare(ref, data); row.update(rel_L2=l2, max_pointwise=pw)
            w.writerow(row); f.flush()
            print(case, order, row.get("max_pointwise", "NA"), row["wall_s"], row["peak_rss_mib"], note, flush=True)
    print("done", flush=True)

if __name__ == "__main__":
    main(sys.argv[1:])
