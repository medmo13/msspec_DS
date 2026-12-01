"""Stereographic (theta-phi) scan on the top-10 Bayesian clusters for LU and the domain sweep.

Same run harness as benchmark_methods.py, but calls calc.get_theta_phi_scan and reads *theta_phi_scan.txt.
Writes stereo_scan/<case>/<method>.txt (copied grid) and stereo_scan.csv (error vs LU, time, memory).
Usage: python stereo_scan.py [case ...]
"""
import csv, os, pathlib, re, shutil, subprocess, sys, time
import numpy as np
from benchmark_methods import CASES, OUT, PY, SRC, make_script
from ped_sweep_test import compare

HERE = pathlib.Path(__file__).resolve().parent
RES = HERE / "stereo_scan"
CSV = HERE / "stereo_scan.csv"
FIELDS = ["case", "method", "npoints", "max_pointwise", "rel_L2", "wall_s", "peak_rss_mib", "note"]
METHODS = [
 ("LU", {}),
 ("domain sweep order 2", {"MSSPEC_TEST_SWEEP_SERIES": "3", "MSSPEC_SWEEP_ORDER": "2", "MSSPEC_SWEEP_RESTOL": "0"}),
 ("domain sweep order 3", {"MSSPEC_TEST_SWEEP_SERIES": "3", "MSSPEC_SWEEP_ORDER": "3", "MSSPEC_SWEEP_RESTOL": "0"}),
 ("domain sweep adaptive", {"MSSPEC_TEST_SWEEP_SERIES": "3"}),
]
BO = [c for c in CASES if c.startswith("BO")]

def run(case, label, env_extra):
    d = RES / case / re.sub(r"\W+", "_", label); shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
    script = make_script(case, d, "inversion", "").replace("get_theta_scan(", "get_theta_phi_scan(")
    (d / "run.py").write_text(script)
    env = os.environ.copy()
    env.update(PYTHONPATH=str(SRC), MPLCONFIGDIR="/tmp/msspec-matplotlib-cache", OMP_NUM_THREADS="4", **env_extra)
    tfile = d / "time.txt"; t0 = time.perf_counter()
    p = subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(tfile), str(PY), str(d / "run.py")], cwd=d, env=env,
                       capture_output=True, text=True, timeout=3600)
    out = p.stdout + "\n--stderr--\n" + p.stderr; (d / "stdout.log").write_text(out)
    txts = list((d / "data").glob("*theta_scan.txt"))
    note = "fallback to LU" if "falling back to dense LU" in out else ""
    if p.returncode or not txts:
        return None, 0.0, 0.0, "FAILED " + out[-200:].replace("\n", " ")
    wall, rss = map(float, tfile.read_text().split()[:2])
    return np.loadtxt(txts[0], comments="#"), wall, rss / 1024, note

def main(names):
    RES.mkdir(exist_ok=True)
    new = not CSV.exists(); f = CSV.open("a", newline=""); w = csv.DictWriter(f, fieldnames=FIELDS)
    if new: w.writeheader()
    for case in names or BO:
        ref = None
        for label, env in METHODS:
            data, wall, rss, note = run(case, label, env)
            row = dict(case=case, method=label, wall_s=round(wall, 2), peak_rss_mib=round(rss, 1), note=note)
            if data is not None:
                if ref is None: ref = data
                row["npoints"] = len(data)
                if label != "LU": row["rel_L2"], row["max_pointwise"] = compare(ref, data)
                np.savetxt(RES / case / f"{re.sub(r'\W+', '_', label)}.txt", data)
            w.writerow(row); f.flush()
            print(case, label, row.get("max_pointwise", ""), row["wall_s"], row["peak_rss_mib"], note, flush=True)
    print("done", flush=True)

if __name__ == "__main__":
    main(sys.argv[1:])
