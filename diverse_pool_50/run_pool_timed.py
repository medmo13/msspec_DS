"""End-to-end timed rerun of the whole pool in one session: LU, series orders 1-3, domain sweep orders 1-3.

The domain sweep is called through the Python API, MSSPEC(spectroscopy='PED', algorithm='domain_sweep'), with
sweep_order = k and sweep_tolerance = 0 (exactly k sweeps, no residual check, no fallback).
Each run is its own subprocess under /usr/bin/time, run one after the other, so wall time and peak RSS belong to that run.
  wall_s    whole process: Python start, cluster build, phagen, spec, output files
  calc_s    the get_theta_scan call alone (the "Execution time" the run script prints)
  peak_rss_mib  peak resident memory of the whole process
Errors are against the LU run of the same sample in this session. Output: timing_results.csv (resumable), runs_timed/.
--methods sweep1,sweep2,sweep3 --tag NAME reruns only some methods into timing_results_NAME.csv / runs_timed_NAME
(the LU reference stays the one in runs_timed). --legacy-ties sets MSSPEC_SWEEP_LEGACY_TIES=1 (old group tie-break).
Usage: python run_pool_timed.py [--only ID] [--limit N] [--methods M,M] [--tag NAME] [--legacy-ties]
"""
import argparse, csv, re, shutil, subprocess
import numpy as np
from run_theta_scan import HERE, PY, pool_rows, script_for, theta_file
from platform_common import TIMEOUT_S, env_base, compare

RUNS_T = HERE / "runs_timed"
OUT = HERE / "timing_results.csv"
METHODS = ["LU", "exp1", "exp2", "exp3", "sweep1", "sweep2", "sweep3"]
LEGACY = False
FIELDS = ["id", "source", "material", "ke_eV", "natoms", "rho", "method", "status", "wall_s", "calc_s",
          "peak_rss_mib", "rel_L2_pct", "max_pointwise_pct", "pendry_R", "note"]


def script_text(r, method, d):
    if not method.startswith("sweep"):
        return script_for(r, method, d)
    text = script_for(r, "LU", d)
    text, n = re.subn(r"(MSSPEC\(spectroscopy='PED', )algorithm='inversion'", r"\1algorithm='domain_sweep'", text)
    assert n == 1, "algorithm line not found"
    text, n = re.subn(r"(calc = MSSPEC\([^\n]*\)\n)",
                      lambda m: m.group(1) + f"calc.calculation_parameters.sweep_order = {int(method[5:])}\n", text)
    assert n == 1, "calc line not found"
    return text


def run(r, method):
    d = RUNS_T / r["id"] / method
    shutil.rmtree(d, ignore_errors=True); (d / "data").mkdir(parents=True)
    (d / "run.py").write_text(script_text(r, method, d))
    extra = {"MSSPEC_DEBYE_QD": r["debye_qd"]} if r["source"] == "prod3000" else {}
    if LEGACY:
        extra["MSSPEC_SWEEP_LEGACY_TIES"] = "1"
    tfile = d / "time.txt"
    out = dict(status="", wall_s="", calc_s="", peak_rss_mib="", natoms="", note="", txt=None)
    try:
        p = subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(tfile), str(PY), str(d / "run.py")], cwd=d,
                           env=env_base(extra), capture_output=True, text=True, timeout=TIMEOUT_S)
    except subprocess.TimeoutExpired:
        out["status"] = "TIMEOUT"; out["wall_s"] = TIMEOUT_S; return out
    log = p.stdout + "\n--stderr--\n" + p.stderr
    (d / "stdout.log").write_text(log)
    timing = tfile.read_text().split() if tfile.exists() else []
    if len(timing) >= 2:                      # last two tokens: a "Command exited ..." line can come first
        w, m = timing[-2:]
        out["wall_s"], out["peak_rss_mib"] = round(float(w), 2), round(float(m) / 1024, 1)
    n = re.search(r"NATOMS (\d+)", log)
    out["natoms"] = int(n.group(1)) if n else ""
    c = re.search(r"Execution time: ([\d.]+) seconds", log)
    out["calc_s"] = round(float(c.group(1)), 2) if c else ""
    if "falling back to dense LU" in log:
        out["note"] = "fallback to dense LU"
    txt = theta_file(d)
    if p.returncode or txt is None:
        out["status"] = "FAILED"; out["note"] = (out["note"] + " " + log[-200:].replace("\n", " ")).strip()
        return out
    data = np.loadtxt(txt, comments="#")
    out["status"] = "ok" if np.all(np.isfinite(data[:, 3])) and len(data) == 181 else "NONFINITE"
    out["txt"] = txt
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only"); ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--methods"); ap.add_argument("--tag", default=""); ap.add_argument("--legacy-ties", action="store_true")
    args = ap.parse_args()
    global RUNS_T, OUT, LEGACY
    LEGACY = args.legacy_ties
    methods = args.methods.split(",") if args.methods else METHODS
    if args.tag:
        RUNS_T = HERE / f"runs_timed_{args.tag}"; OUT = HERE / f"timing_results_{args.tag}.csv"
    done = {(r["id"], r["method"]) for r in csv.DictReader(OUT.open())} if OUT.exists() else set()
    new = not OUT.exists()
    f = OUT.open("a", newline=""); w = csv.DictWriter(f, fieldnames=FIELDS)
    if new: w.writeheader()
    rows = [r for r in pool_rows() if not args.only or r["id"] == args.only]
    if args.limit: rows = rows[:args.limit]
    for n, r in enumerate(rows, 1):
        ref = None
        for method in methods:
            if (r["id"], method) in done:
                continue
            res = run(r, method)
            row = dict(id=r["id"], source=r["source"], material=r["material"], ke_eV=r["ke_eV"],
                       natoms=res["natoms"], rho=r["rho"], method=method, status=res["status"], wall_s=res["wall_s"],
                       calc_s=res["calc_s"], peak_rss_mib=res["peak_rss_mib"], rel_L2_pct="", max_pointwise_pct="",
                       pendry_R="", note=res["note"])
            if method == "LU" and res["txt"]:
                ref = np.loadtxt(res["txt"], comments="#")
            if method != "LU" and ref is None:           # resumed run: take the LU scan stored in this session
                t = theta_file(HERE / "runs_timed" / r["id"] / "LU")
                ref = np.loadtxt(t, comments="#") if t else None
            if res["txt"] and ref is not None:
                test = np.loadtxt(res["txt"], comments="#")
                eps, R = compare(ref, test)
                # max pointwise is a diagnostic only; same definition as run_theta_scan (compare() returns 2 numbers)
                row.update(rel_L2_pct=round(eps, 4), pendry_R=round(float(R), 5),
                           max_pointwise_pct=round(pointwise(ref, test), 4))
            w.writerow(row); f.flush()
            print(f"[{n}/{len(rows)} {100 * n // len(rows)}%] {r['id']} {method} {row['status']} wall {row['wall_s']} s "
                  f"calc {row['calc_s']} s {row['peak_rss_mib']} MiB eps={row['rel_L2_pct']}% R={row['pendry_R']}",
                  flush=True)
    f.close()


def pointwise(ref, test):
    a, b = ref[:, 3], test[:, 3]
    return float(np.max(np.abs(b - a) / np.maximum(np.abs(a), 1e-3 * np.max(np.abs(a)))) * 100)


if __name__ == "__main__":
    main()
