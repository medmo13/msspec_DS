"""LU, SE 1-3 and domain sweep 1-3 on the GRMES test sets (P100 and big), with the pool runner unchanged.

Cases come from MsSpec_GRMES/runs/<set>/rows.csv (one row per case, run_tag = prod3000 id, rho = GRMES rho).
Scripts come from diverse_pool_50/run_pool_timed.py (same LMAX, theta grid, MSSPEC_DEBYE_QD, /usr/bin/time).
--damping averaged_tl replaces vibrational_damping='debye_waller' in every script (SE gives NaN with debye_waller
from order 2, see msspec_SE/FAILURE_LOG.md F-013).
Usage: python run_sets.py --set p100 --cases H01,L01 --damping averaged_tl [--methods LU,exp2]
Output: <set>_<damping>/results.csv and <set>_<damping>/runs/<case>/<method>/
"""
import argparse, csv, pathlib, sys
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "diverse_pool_50")); sys.path.insert(0, str(HERE.parent / "msspec_standard" / "material_platform"))
import numpy as np
import run_pool_timed as R
from run_theta_scan import P3000, debye_qd_for
GR = pathlib.Path("external/MsSpec_GRMES/runs")
FIELDS = ["set", "case", "stratum"] + R.FIELDS


def case_rows(set_name, cases):
    meta = {x["run_tag"]: x for x in csv.DictReader((P3000 / "data.csv").open())}
    seen = {}
    for g in csv.DictReader((GR / set_name / "rows.csv").open()):
        if g["case"] not in seen and (not cases or g["case"] in cases):
            m = meta[g["run_tag"]]
            seen[g["case"]] = dict(m, id=g["run_tag"], source="prod3000", material=m.get("formula", ""), ke_eV=m["ke"],
                                   rho=g["rho"], case=g["case"], stratum=g["stratum"], debye_qd=debye_qd_for(g["run_tag"]))
    return [seen[c] for c in (cases or sorted(seen))]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", default="p100"); ap.add_argument("--cases", default="")
    ap.add_argument("--damping", default="averaged_tl"); ap.add_argument("--methods", default=",".join(R.METHODS))
    a = ap.parse_args()
    out = HERE / f"{a.set}_{a.damping}"; out.mkdir(exist_ok=True)
    R.RUNS_T = out / "runs"
    orig = R.script_text
    R.script_text = lambda r, m, d: orig(r, m, d).replace("'debye_waller'", repr(a.damping))
    res = out / "results.csv"
    done = {(x["case"], x["method"]) for x in csv.DictReader(res.open())} if res.exists() else set()
    f = res.open("a", newline=""); w = csv.DictWriter(f, fieldnames=FIELDS)
    if not done: w.writeheader()
    rows = case_rows(a.set, [c for c in a.cases.split(",") if c])
    print("temp/work dir:", out, flush=True)
    for n, r in enumerate(rows, 1):
        ref = None
        for m in a.methods.split(","):
            if (r["case"], m) in done: continue
            s = R.run(r, m)
            row = dict(set=a.set, case=r["case"], stratum=r["stratum"], id=r["id"], source="prod3000", material=r["material"],
                       ke_eV=r["ke_eV"], natoms=s["natoms"], rho=r["rho"], method=m, status=s["status"], wall_s=s["wall_s"],
                       calc_s=s["calc_s"], peak_rss_mib=s["peak_rss_mib"], rel_L2_pct="", max_pointwise_pct="", pendry_R="", note=s["note"])
            if m == "LU" and s["txt"]: ref = np.loadtxt(s["txt"], comments="#")
            if m != "LU" and ref is None:
                t = R.theta_file(R.RUNS_T / r["id"] / "LU"); ref = np.loadtxt(t, comments="#") if t else None
            if s["txt"] and ref is not None and s["status"] == "ok":
                t = np.loadtxt(s["txt"], comments="#"); e, Rf = R.compare(ref, t)
                row.update(rel_L2_pct=round(e, 4), pendry_R=round(float(Rf), 5), max_pointwise_pct=round(R.pointwise(ref, t), 4))
            w.writerow(row); f.flush()
            print(f"[{n}/{len(rows)}] {r['case']} {r['id'][:40]} {m} {row['status']} {row['wall_s']} s {row['peak_rss_mib']} MiB "
                  f"eps={row['rel_L2_pct']} R={row['pendry_R']}", flush=True)
    f.close()


if __name__ == "__main__":
    main()
