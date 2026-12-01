"""Pool-wide check of the two candidate changes to the order-3 domain sweep, against LU (runs_timed/<id>/LU):
  omega 1.0 (sweep_beta = 1.0) and recentring (sweep_shift = 0.2, omega 0.8).
The default (omega 0.8, no shift) error comes from metrics.csv (method dom3), so it is not rerun.
Each run is its own process under /usr/bin/time. Output: pool_recentring_results.csv (resumable), runs_recentring/."""
import csv, pathlib
import numpy as np
from run_theta_scan import pool_rows, theta_file, HERE
from platform_common import compare
import run_ablations as A

OUT = HERE / "pool_recentring_results.csv"
RHO = {r["id"]: r["rho_ped"] for r in csv.DictReader((HERE / "pool_rho_ped.csv").open())}  # matched PED kernel
FIELDS = ["id", "rho_K", "factor", "value", "status", "wall_s", "peak_rss_mib", "eps_rel_pct", "pendry_R"]
CONFIGS = [("omega", 1.0), ("shift", 0.2)]
A.RUNS_A = HERE / "runs_recentring"


def main():
    done = {(r["id"], r["factor"], r["value"]) for r in csv.DictReader(OUT.open())} if OUT.exists() else set()
    f = OUT.open("a", newline=""); w = csv.DictWriter(f, fieldnames=FIELDS)
    if not done: w.writeheader()
    rows = pool_rows(); k = 0; total = len(rows) * len(CONFIGS)
    for r in rows:
        ref = np.loadtxt(theta_file(HERE / "runs_timed" / r["id"] / "LU"), comments="#")
        for factor, value in CONFIGS:
            k += 1
            if (r["id"], factor, str(value)) in done: continue
            o = A.run(r, factor, value, f"{factor}_{value}")
            row = dict(id=r["id"], rho_K=RHO[r["id"]], factor=factor, value=value, status=o["status"], wall_s=o["wall_s"],
                       peak_rss_mib=o["peak_rss_mib"], eps_rel_pct="", pendry_R="")
            if o["txt"]:
                eps, R = compare(ref, np.loadtxt(o["txt"], comments="#"))
                row.update(eps_rel_pct=round(eps, 4), pendry_R=round(float(R), 5))
            w.writerow(row); f.flush()
            print(f"[{k}/{total} {100 * k // total}%] {r['id']} {factor}={value} {row['status']} wall {row['wall_s']} s "
                  f"eps={row['eps_rel_pct']}% R={row['pendry_R']}", flush=True)


if __name__ == "__main__":
    main()
