"""More real clusters: LU vs outward domain sweep (default adaptive, fixed 1 and 2 orders).

Usage: python ped_cases.py [case_name ...]   (default: all)
"""
import csv, os, pathlib, re, shutil, subprocess, sys, time
import numpy as np
from ped_sweep_test import compare

HERE = pathlib.Path(__file__).resolve().parent
SRC, PY = HERE / "msspec_python3" / "src", HERE / "_venv" / "bin" / "python"
BASE = pathlib.Path("external/msspec_algo/order_sweep")
OUT = HERE / "ped_runs" / "cases"
CASES = {"Bi200_20eV": BASE / "large_cluster_200atom_20eV/Bi_20eV_target200/geometry/Bi_expansion.py",
         "MoS2_200_20eV": BASE / "large_cluster_200atom_20eV/MoS2-2H_20eV_target200/geometry/MoS2-2H_expansion.py"}
for d in sorted((BASE / "scale_sample").glob("case*")):
    g = list((d / "geometry").glob("*_expansion.py"))
    if g: CASES[d.name] = g[0]
FIELDS = ["case", "method", "rel_L2", "max_pointwise", "orders_checked", "fallback", "wall_s", "peak_rss_mib", "atoms", "kernel_n"]

def run(case, label, algorithm, env_extra=None):
    base_case, _, ke = case.partition("@")
    src = CASES[base_case].read_text()
    if ke:
        src = re.sub(r"kinetic_energy=[\d.]+", f"kinetic_energy={float(ke)}", src)
    case = case.replace("@", "_at")
    name = re.search(r"'calc' / '([^']+)_expansion'", src).group(1)
    d = OUT / case / label
    shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
    s = src.replace("HERE = pathlib.Path(__file__).resolve().parent", f"HERE = pathlib.Path({str(d)!r})")
    s = s.replace(f"{name}_expansion", f"{name}_{label}").replace("algorithm='expansion'", f"algorithm={algorithm!r}")
    (d / "run.py").write_text(s)
    env = os.environ.copy(); env.update(PYTHONPATH=str(SRC), MPLCONFIGDIR="/tmp/msspec-matplotlib-cache", **(env_extra or {}))
    tfile = d / "time.txt"; t0 = time.perf_counter()
    p = subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(tfile), str(PY), str(d / "run.py")], cwd=d, env=env,
                       capture_output=True, text=True, timeout=3400)
    wall = time.perf_counter() - t0
    (d / "stdout.log").write_text(p.stdout + "\n--stderr--\n" + p.stderr)
    txt = d / "data" / f"{name}_{label}_theta_scan.txt"
    if p.returncode or not txt.exists(): return None, wall, 0.0, p.stdout
    return np.loadtxt(txt), wall, float(tfile.read_text().split()[1]) / 1024, p.stdout

def main(names):
    path = HERE / "ped_cases_results.csv"; new = not path.exists()
    f = path.open("a", newline=""); w = csv.DictWriter(f, fieldnames=FIELDS)
    if new: w.writeheader()
    for case in names or list(CASES):
        ref, wall, rss, out = run(case, "lu", "inversion")
        if ref is None: print(case, "LU FAILED", flush=True); continue
        info = re.search(r"MSSPEC_SWEEP_GRP atoms.*", "")  # filled below from the sweep run
        row = dict(case=case, method="LU", rel_L2=0.0, max_pointwise=0.0, wall_s=wall, peak_rss_mib=rss); w.writerow(row); f.flush(); print(row, flush=True)
        base = {"MSSPEC_TEST_SWEEP_SERIES": "3", "MSSPEC_SWEEP_BETA": "1.0"}
        for tag, env in (("adaptive (default)", {}), ("fixed order 1", {"MSSPEC_SWEEP_ORDER": "1", "MSSPEC_SWEEP_RESTOL": "0"}),
                         ("fixed order 2", {"MSSPEC_SWEEP_ORDER": "2", "MSSPEC_SWEEP_RESTOL": "0"})):
            d, wall, rss, out = run(case, tag.split()[0] + tag.split()[-1].strip("()"), "inversion", {**base, **env})
            if d is None: print(case, tag, "FAILED", flush=True); continue
            l2, pw = compare(ref, d)
            orders = [o for o in re.findall(r"max rel residual =\s*(\d+)", out)]
            g = re.search(r"MSSPEC_SWEEP_GRP atoms,group size,groups,max local,factor MiB =\s*(\d+)\s+(\d+)\s+(\d+)\s+(\d+)", out)
            row = dict(case=case, method=f"domain sweep, {tag}", rel_L2=l2, max_pointwise=pw, orders_checked=",".join(orders),
                       fallback="yes" if "falling back to dense LU" in out else "no", wall_s=wall, peak_rss_mib=rss,
                       atoms=g.group(1) if g else "", kernel_n="")
            w.writerow(row); f.flush(); print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)

if __name__ == "__main__":
    main(sys.argv[1:])
