"""Domain sweep with overlap and adaptive relaxation: weight x domain size x overlap x adaptive x passes.

Same scripts and clock as run_study / run_param (one process per run under /usr/bin/time, end to end), error against the
LU scan of the study. Output: ext_runs.csv (resumable), ext_runs/w<w>_g<g>_ov<ov>_a<a>/<id>/sweep<k>/.
Usage: python run_ext.py --ids A,B --cfg w:g:ov:a,... --k 3,6
"""
import argparse, csv, re, sys
sys.path.insert(0, __import__("pathlib").Path(__file__).resolve().parent.as_posix())
import numpy as np
import run_study as S  # noqa: E402
R = S.R
OUT = S.HERE / "ext_runs.csv"
FIELDS = ["id", "omega", "g", "overlap", "adaptive", "k", "status", "wall_s", "peak_rss_mib", "rel_L2_pct", "pendry_R"]
_base = R.script_text
_par = {}


def _script(r, m, d):
    t = _base(r, m, d)
    if not m.startswith("sweep"): return t
    add = (f"calc.calculation_parameters.sweep_beta = {_par['omega']}\ncalc.calculation_parameters.sweep_group_atoms = {_par['g']}\n"
           f"calc.calculation_parameters.sweep_overlap = {_par['overlap']}\n"
           f"calc.calculation_parameters.sweep_adaptive = {_par['adaptive'] == '1'}\n")
    t, n = re.subn(r"(calc\.calculation_parameters\.sweep_order = \d+\n)", lambda x: x.group(1) + add, t)
    assert n == 1
    return t


R.script_text = _script


def main():
    ap = argparse.ArgumentParser()
    for a in ("ids", "cfg", "k"): ap.add_argument("--" + a, required=True)
    a = ap.parse_args()
    rows = {r["id"]: r for r in S.all_cases()}
    key = ("id", "omega", "g", "overlap", "adaptive", "k")
    done = {tuple(x[f] for f in key) for x in csv.DictReader(OUT.open())} if OUT.exists() else set()
    new = not OUT.exists(); f = OUT.open("a", newline=""); w = csv.DictWriter(f, fieldnames=FIELDS)
    if new: w.writeheader()
    jobs = [(i, *c.split(":"), k) for i in a.ids.split(",") for c in a.cfg.split(",") for k in a.k.split(",")]
    for n, (cid, o, g, ov, ad, k) in enumerate(jobs, 1):
        if (cid, o, g, ov, ad, k) in done: continue
        _par.update(omega=o, g=g, overlap=ov, adaptive=ad)
        R.RUNS_T = S.HERE / "ext_runs" / f"w{o}_g{g}_ov{ov}_a{ad}"
        res = R.run(rows[cid], f"sweep{k}")
        row = dict(id=cid, omega=o, g=g, overlap=ov, adaptive=ad, k=k, status=res["status"], wall_s=res["wall_s"],
                   peak_rss_mib=res["peak_rss_mib"], rel_L2_pct="", pendry_R="")
        lu = R.theta_file(S.HERE / "runs" / cid / "LU")
        if res["txt"] is not None and lu:
            eps, Rf = R.compare(np.loadtxt(lu, comments="#"), np.loadtxt(R.theta_file(R.RUNS_T / cid / f"sweep{k}"), comments="#"))
            row.update(rel_L2_pct=round(eps, 4), pendry_R=round(float(Rf), 5))
        w.writerow(row); f.flush()
        print(f"[{n}/{len(jobs)} {100 * n // len(jobs)}%] {cid[:30]} w={o} g={g} ov={ov} a={ad} k={k} {row['status']} "
              f"{row['wall_s']} s {row['peak_rss_mib']} MiB eps={row['rel_L2_pct']}%", flush=True)


if __name__ == "__main__":
    main()
