"""Pendry R-factor of the dom3 failing samples against LU, with the relative L2 error for the same scan.

Uses compare() from msspec_standard/material_platform/platform_common.py (same formulas as the gate).
Reads domain_sweep_results.csv and runs/<id>/{LU,dom3}/data/*theta*.txt. Writes plots/domain/failing_pendry_r.csv.
"""
import csv, pathlib, sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "msspec_standard" / "material_platform"))
from platform_common import compare

RUNS, OUT = HERE / "runs", HERE / "plots" / "domain"
GATE = 10.0
dom_rows = list(csv.DictReader((HERE / "domain_sweep_results.csv").open()))
by = {(r["id"], r["method"]): r for r in dom_rows}
failing = [r["id"] for r in dom_rows
           if r["method"] == "dom3" and not (r["status"] == "ok" and float(r["rel_L2_pct"]) <= GATE)]


def load(mid, method):
    files = sorted((RUNS / mid / method / "data").rglob("*theta*.txt"))
    return np.atleast_2d(np.loadtxt(files[0], comments="#"))


rows = []
for mid in failing:
    ref, test = load(mid, "LU"), load(mid, "dom3")
    eps, R = compare(ref, test)
    r = by[(mid, "dom3")]
    rows.append(dict(id=mid, material=r["material"], ke_eV=r["ke_eV"], rel_L2_pct=round(eps, 2), pendry_R=round(R, 4)))

rows.sort(key=lambda x: -x["pendry_R"])
OUT.mkdir(parents=True, exist_ok=True)
with (OUT / "failing_pendry_r.csv").open("w", newline="") as f:
    wr = csv.DictWriter(f, fieldnames=list(rows[0]))
    wr.writeheader()
    wr.writerows(rows)
for x in rows:
    print(f"{x['id']:<32} {x['material']:<14} {float(x['ke_eV']):>7g} eV  eps_rel {x['rel_L2_pct']:>7.2f}%  R {x['pendry_R']:.4f}")
