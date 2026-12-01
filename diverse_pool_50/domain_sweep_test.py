"""Domain sweep (MSSPEC_TEST_SWEEP_SERIES=3, RESTOL=0: exactly ORDER passes) vs the LU theta scan of each pool sample.

Reuses the inversion script of run_theta_scan.py with the sweep env set. Each run is its own subprocess under
/usr/bin/time, so wall time and peak RSS belong to that run. Errors are against runs/<id>/LU (same measure as the theta runs).
Writes domain_sweep_results.csv (resumable). Usage: python domain_sweep_test.py [--only ID] [--orders 1 2 3]
"""
import argparse, csv, pathlib, re, shutil, subprocess
import numpy as np
from run_theta_scan import HERE, PY, RUNS, pool_rows, script_for, theta_file
from platform_common import TIMEOUT_S, env_base, compare

OUT = HERE / "domain_sweep_results.csv"
FIELDS = ["id", "source", "material", "ke_eV", "natoms", "method", "status", "wall_s", "peak_rss_mib",
          "rel_L2_pct", "max_pointwise_pct", "note"]


def run(r, order):
    method = f"dom{order}"
    d = RUNS / r["id"] / method
    shutil.rmtree(d, ignore_errors=True); (d / "data").mkdir(parents=True)
    (d / "run.py").write_text(script_for(r, "LU", d))   # LU script = inversion; the sweep is set by env
    extra = {"MSSPEC_TEST_SWEEP_SERIES": "3", "MSSPEC_SWEEP_ORDER": str(order), "MSSPEC_SWEEP_RESTOL": "0"}
    if r["source"] == "prod3000":
        extra["MSSPEC_DEBYE_QD"] = r["debye_qd"]
    tfile = d / "time.txt"
    out = dict(status="", wall_s="", peak_rss_mib="", note="", txt=None, natoms="")
    try:
        p = subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(tfile), str(PY), str(d / "run.py")], cwd=d,
                           env=env_base(extra), capture_output=True, text=True, timeout=TIMEOUT_S)
    except subprocess.TimeoutExpired:
        out["status"] = "TIMEOUT"; out["wall_s"] = TIMEOUT_S; return out
    log = p.stdout + "\n--stderr--\n" + p.stderr
    (d / "stdout.log").write_text(log)
    timing = tfile.read_text().split() if tfile.exists() else []
    if len(timing) >= 2:
        w, m = timing[-2:]
        out["wall_s"], out["peak_rss_mib"] = round(float(w), 2), round(float(m) / 1024, 1)
    n = re.search(r"NATOMS (\d+)", log)
    out["natoms"] = int(n.group(1)) if n else ""
    txt = theta_file(d)
    if p.returncode or txt is None:
        out["status"] = "FAILED"; out["note"] = log[-200:].replace("\n", " ")
        return out
    data = np.loadtxt(txt, comments="#")
    out["status"] = "ok" if np.all(np.isfinite(data[:, 3])) else "NONFINITE"
    out["txt"] = txt
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only"); ap.add_argument("--orders", type=int, nargs="+", default=[1, 2, 3])
    args = ap.parse_args()
    done = {(r["id"], r["method"]) for r in csv.DictReader(OUT.open())} if OUT.exists() else set()
    new = not OUT.exists()
    f = OUT.open("a", newline=""); w = csv.DictWriter(f, fieldnames=FIELDS)
    if new: w.writeheader()
    rows = [r for r in pool_rows() if (not args.only or r["id"] == args.only)
            and (RUNS / r["id"] / "LU" / "data").exists()]
    for n, r in enumerate(rows, 1):
        lu = theta_file(RUNS / r["id"] / "LU")
        ref = np.loadtxt(lu, comments="#")
        for order in args.orders:
            method = f"dom{order}"
            if (r["id"], method) in done: continue
            res = run(r, order)
            row = dict(id=r["id"], source=r["source"], material=r["material"], ke_eV=r["ke_eV"], natoms=res["natoms"],
                       method=method, status=res["status"], wall_s=res["wall_s"], peak_rss_mib=res["peak_rss_mib"],
                       rel_L2_pct="", max_pointwise_pct="", note=res["note"])
            if res["txt"]:
                l2, pw = compare(ref, np.loadtxt(res["txt"], comments="#"))
                row.update(rel_L2_pct=round(l2, 4), max_pointwise_pct=round(pw, 4))
            w.writerow(row); f.flush()
            print(f"[{n}/{len(rows)}] {r['id']} {method} {row['status']} {row['wall_s']} s {row['peak_rss_mib']} MiB "
                  f"L2={row['rel_L2_pct']}% max={row['max_pointwise_pct']}%", flush=True)
    f.close()


if __name__ == "__main__":
    main()
