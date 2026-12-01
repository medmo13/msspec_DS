"""S60 study: LU, series expansion orders 1-3, domain sweep orders 1,2,3,4,6 on 60 cases, all with averaged_tl damping.

Cases: the 50 samples of diverse_pool_50 (pool_rows) + 10 diverse P100 cases of MsSpec_GRMES (grmes_sets/pick10.py).
Scripts: run_pool_timed.script_text with 'debye_waller' -> 'averaged_tl'. One process per run under /usr/bin/time
(wall_s and peak RSS are end to end). Errors against the LU run of the same case in this study.
Output: results.csv (resumable), runs/<id>/<method>/.  Usage: python run_study.py [--ids A,B] [--methods M,M]
"""
import argparse, csv, pathlib, sys
HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for p in (ROOT / "diverse_pool_50", ROOT / "msspec_standard" / "material_platform", ROOT / "grmes_sets"):
    sys.path.insert(0, str(p))
import numpy as np
import run_pool_timed as R
from run_theta_scan import pool_rows
from run_sets import case_rows
P100_10 = "H17,H25,H13,H07,H32,L14,L02,L35,L21,L06".split(",")
METHODS = ["LU", "exp1", "exp2", "exp3", "sweep1", "sweep2", "sweep3", "sweep4", "sweep6"]
FIELDS = ["set"] + R.FIELDS
FIXED_SE = "external/MsSpec_SE_fast/pathfast_omp/src"   # SE tree with the matdif/polhan corrections
RA = 8   # Rehr-Albers cutoff: full basis for lmax 8 (default 1 truncates the basis: W 60 eV SE2 eps 144 % at RA 1, 11.4 % at RA 8)
_orig = R.script_text
_cur = {"m": ""}


def _script(r, m, d):
    _cur["m"] = m
    t = _orig(r, m, d).replace("'debye_waller'", "'averaged_tl'")
    if m.startswith("exp"):
        t, n = __import__("re").subn(r"(calc\.calculation_parameters\.scattering_order = \d+\n)",
                                     lambda x: x.group(1) + f"calc.calculation_parameters.RA_cutoff = {RA}\n", t)
        assert n == 1, "scattering_order line not found"
    return t


_env = R.env_base


def _env_base(extra=None):
    e = dict(extra or {}, MPLCONFIGDIR=str(HERE / "work" / "mpl"), TMPDIR=str(HERE / "work"))
    if _cur["m"].startswith("exp"): e["PYTHONPATH"] = FIXED_SE
    return _env(e)


R.script_text, R.env_base = _script, _env_base
R.RUNS_T = HERE / "runs"


def all_cases():
    rows = [dict(r, set="pool50") for r in pool_rows()]
    rows += [dict(r, set="p100") for r in case_rows("p100", P100_10)]
    return rows


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--ids", default=""); ap.add_argument("--methods", default=",".join(METHODS))
    a = ap.parse_args()
    res = HERE / "results.csv"
    done = {(x["id"], x["method"]) for x in csv.DictReader(res.open())} if res.exists() else set()
    f = res.open("a", newline=""); w = csv.DictWriter(f, fieldnames=FIELDS)
    if not res.stat().st_size: w.writeheader()
    rows = [r for r in all_cases() if not a.ids or r["id"] in a.ids.split(",")]
    print("work dir:", HERE / "runs", "cases:", len(rows), flush=True)
    for n, r in enumerate(rows, 1):
        ref = None
        for m in a.methods.split(","):
            if (r["id"], m) in done: continue
            s = R.run(r, m)
            row = dict(set=r["set"], id=r["id"], source=r["source"], material=r["material"], ke_eV=r["ke_eV"], natoms=s["natoms"],
                       rho="", method=m, status=s["status"], wall_s=s["wall_s"], calc_s=s["calc_s"],
                       peak_rss_mib=s["peak_rss_mib"], rel_L2_pct="", max_pointwise_pct="", pendry_R="", note=s["note"])
            if m == "LU" and s["txt"]: ref = np.loadtxt(s["txt"], comments="#")
            if m != "LU" and ref is None:
                t = R.theta_file(R.RUNS_T / r["id"] / "LU"); ref = np.loadtxt(t, comments="#") if t else None
            if s["txt"] and ref is not None and s["status"] == "ok":
                t = np.loadtxt(s["txt"], comments="#"); e, Rf = R.compare(ref, t)
                row.update(rel_L2_pct=round(e, 4), pendry_R=round(float(Rf), 6), max_pointwise_pct=round(R.pointwise(ref, t), 4))
            w.writerow(row); f.flush()
            print(f"[{n}/{len(rows)} {100*n//len(rows)}%] {r['id'][:45]} {m} {row['status']} {row['wall_s']} s "
                  f"{row['peak_rss_mib']} MiB eps={row['rel_L2_pct']}", flush=True)
    f.close()


if __name__ == "__main__":
    main()
