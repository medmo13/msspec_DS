"""Recompute the per-method error metrics of the pool runs with compare() from platform_common.

For each run in results.csv (series orders) and domain_sweep_results.csv (domain sweep orders) it reads the LU
theta scan and the method's theta scan (column 4 is the cross section), then writes metrics.csv with
eps_rel_pct (relative norm error, %) and pendry_R (Pendry R-factor on the theta log-derivative).
Rows with a non-finite scan are kept with empty values. Also prints a per-method median table.
"""
import csv, pathlib, sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "msspec_standard" / "material_platform"))
from platform_common import compare  # noqa: E402

RUNS = HERE / "runs"
OUT = HERE / "metrics.csv"


def scan(mid, method):
    files = sorted((RUNS / mid / method / "data").rglob("*theta*.txt"))
    if not files:
        return None
    return np.atleast_2d(np.loadtxt(files[0], comments="#"))


rows = []
for src in ["results.csv", "domain_sweep_results.csv"]:
    for r in csv.DictReader((HERE / src).open()):
        if r["method"] == "LU":
            continue
        ref = scan(r["id"], "LU")
        test = scan(r["id"], r["method"])
        eps = R = ""
        if ref is not None and test is not None and np.all(np.isfinite(test[:, 3])):
            e, R_ = compare(ref, test)
            eps, R = round(e, 4), round(R_, 4)
        rows.append(dict(id=r["id"], material=r["material"], ke_eV=r["ke_eV"], method=r["method"],
                         status=r["status"], eps_rel_pct=eps, pendry_R=R))

with OUT.open("w", newline="") as f:
    wr = csv.DictWriter(f, fieldnames=list(rows[0]))
    wr.writeheader()
    wr.writerows(rows)

for m in ["exp1", "exp2", "exp3", "dom1", "dom2", "dom3"]:
    rs = [r for r in rows if r["method"] == m and r["eps_rel_pct"] != ""]
    if not rs:
        continue
    e = np.array([float(r["eps_rel_pct"]) for r in rs])
    R = np.array([float(r["pendry_R"]) for r in rs])
    print(f"{m}: n={len(rs)} eps_rel median={np.median(e):.2f}% max={e.max():.2f}% | "
          f"R median={np.median(R):.4f} max={R.max():.4f}")
print("wrote", OUT)
