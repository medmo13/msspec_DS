"""Parameter scan of the domain sweep on the bad cases: relaxation weight omega x domain size g x passes k.

Same scripts as run_study (averaged_tl), only sweep_beta and sweep_group_atoms are added. One process per run under
/usr/bin/time (end-to-end wall and peak RSS). Error against the LU scan of the study (runs/<id>/LU).
Output: param.csv (resumable), param_runs/w<omega>_g<g>/<id>/sweep<k>/.
Usage: python run_param.py --ids A,B --omega 0.4,0.6,0.8,1.0 --g 0,8,16,32 --k 1,2,3,4,6
"""
import argparse, csv, re, sys
sys.path.insert(0, __import__("pathlib").Path(__file__).resolve().parent.as_posix())
import numpy as np
import run_study as S  # noqa: E402  (patches R for averaged_tl and the study env)
R = S.R
OUT = S.HERE / "param.csv"
FIELDS = ["id", "omega", "g", "k", "status", "wall_s", "peak_rss_mib", "rel_L2_pct", "pendry_R"]
_base = R.script_text
_par = {}


def _script(r, m, d):
    t = _base(r, m, d)
    add = f"calc.calculation_parameters.sweep_beta = {_par['omega']}\ncalc.calculation_parameters.sweep_group_atoms = {_par['g']}\n"
    t, n = re.subn(r"(calc\.calculation_parameters\.sweep_order = \d+\n)", lambda x: x.group(1) + add, t)
    assert n == 1
    return t


R.script_text = _script


def main():
    ap = argparse.ArgumentParser()
    for a in ("ids", "omega", "g", "k"): ap.add_argument("--" + a, required=True)
    a = ap.parse_args()
    rows = {r["id"]: r for r in S.all_cases()}
    done = {(x["id"], x["omega"], x["g"], x["k"]) for x in csv.DictReader(OUT.open())} if OUT.exists() else set()
    new = not OUT.exists(); f = OUT.open("a", newline=""); w = csv.DictWriter(f, fieldnames=FIELDS)
    if new: w.writeheader()
    jobs = [(i, o, g, k) for i in a.ids.split(",") for o in a.omega.split(",") for g in a.g.split(",") for k in a.k.split(",")]
    for n, (cid, o, g, k) in enumerate(jobs, 1):
        if (cid, o, g, k) in done: continue
        _par.update(omega=o, g=g)
        R.RUNS_T = S.HERE / "param_runs" / f"w{o}_g{g}"   # run() writes RUNS_T/<id>/sweepK
        res = R.run(rows[cid], f"sweep{k}")
        dst = R.RUNS_T / cid / f"sweep{k}"
        row = dict(id=cid, omega=o, g=g, k=k, status=res["status"], wall_s=res["wall_s"], peak_rss_mib=res["peak_rss_mib"],
                   rel_L2_pct="", pendry_R="")
        lu = R.theta_file(S.HERE / "runs" / cid / "LU")
        if res["txt"] is not None and lu:
            txt = R.theta_file(dst)
            eps, Rf = R.compare(np.loadtxt(lu, comments="#"), np.loadtxt(txt, comments="#"))
            row.update(rel_L2_pct=round(eps, 4), pendry_R=round(float(Rf), 5))
        w.writerow(row); f.flush()
        print(f"[{n}/{len(jobs)} {100 * n // len(jobs)}%] {cid[:40]} w={o} g={g} k={k} {row['status']} "
              f"{row['wall_s']} s {row['peak_rss_mib']} MiB eps={row['rel_L2_pct']}%", flush=True)


if __name__ == "__main__":
    main()
