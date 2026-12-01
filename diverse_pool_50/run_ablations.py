"""Ablations of the domain sweep at order 3 on the theta scan (Fortran, through MSSPEC(..., algorithm='domain_sweep')).

One factor changes at a time from the default (sweep_group_atoms auto, sweep_beta 0.8, sweep_order 3):
  group size  sweep_group_atoms in {1, 4, 8, auto, 32, 64}
  relaxation  sweep_beta in {0.6, 0.7, 0.8, 0.9, 1.0}
  recentring  sweep_shift in {0.1, 0.2, 0.3} (real-axis recentring, omega 0.8)
Errors (relative L2 and theta Pendry R) are against the LU scan of the same sample from runs_timed/<id>/LU.
Each run is its own process under /usr/bin/time. Output: ablation_results.csv (resumable), runs_ablation/.
Usage: python run_ablations.py [--only ID]
"""
import argparse, csv, re, shutil, subprocess
import numpy as np
from run_theta_scan import HERE, PY, pool_rows, script_for, theta_file
from platform_common import TIMEOUT_S, env_base, compare
from run_pool_timed import script_text, pointwise

RUNS_A = HERE / "runs_ablation"
OUT = HERE / "ablation_results.csv"
# rho < 1, rho about 1, rho > 1 passing at order 3, rho > 1 failing at order 3
SAMPLES = ["Cu3Au-L12_E6.6_p3", "Ir_E16.8_p3", "Al2O3-corundum_E56.4_p6", "SiC_E21.7_p5", "Al_E15.0_p4",
           "W_E6.0_p5", "GaAs_E5.0_p6", "Ni_E8.0_p6"]
CONFIGS = ([("group_atoms", g) for g in (1, 4, 8, 0, 32, 64)] + [("omega", w) for w in (0.6, 0.7, 0.9, 1.0)]
           + [("shift", c) for c in (0.1, 0.2, 0.3)])
KEYS = {"group_atoms": "sweep_group_atoms", "omega": "sweep_beta", "shift": "sweep_shift"}
FIELDS = ["id", "natoms", "factor", "value", "status", "wall_s", "calc_s", "peak_rss_mib", "rel_L2_pct", "max_pointwise_pct",
          "pendry_R", "note"]


def run(r, factor, value, tag):
    d = RUNS_A / r["id"] / tag
    shutil.rmtree(d, ignore_errors=True); (d / "data").mkdir(parents=True)
    text = script_text(r, "sweep3", d)
    key = KEYS[factor]
    text, n = re.subn(r"(calc\.calculation_parameters\.sweep_order = 3\n)", lambda m: m.group(1) + f"calc.calculation_parameters.{key} = {value}\n", text)
    assert n == 1
    (d / "run.py").write_text(text)
    extra = {"MSSPEC_DEBYE_QD": r["debye_qd"]} if r["source"] == "prod3000" else {}
    tfile = d / "time.txt"
    out = dict(status="", wall_s="", calc_s="", peak_rss_mib="", note="", txt=None)
    try:
        p = subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(tfile), str(PY), str(d / "run.py")], cwd=d,
                           env=env_base(extra), capture_output=True, text=True, timeout=TIMEOUT_S)
    except subprocess.TimeoutExpired:
        out["status"] = "TIMEOUT"; return out
    log = p.stdout + "\n--stderr--\n" + p.stderr
    (d / "stdout.log").write_text(log)
    w, m = tfile.read_text().split()[-2:]
    out["wall_s"], out["peak_rss_mib"] = round(float(w), 2), round(float(m) / 1024, 1)
    c = re.search(r"Execution time: ([\d.]+) seconds", log)
    out["calc_s"] = round(float(c.group(1)), 2) if c else ""
    out["txt"] = theta_file(d)
    out["status"] = "ok" if p.returncode == 0 and out["txt"] else "FAILED"
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--only"); args = ap.parse_args()
    done = {(r["id"], r["factor"], r["value"]) for r in csv.DictReader(OUT.open())} if OUT.exists() else set()
    new = not OUT.exists()
    f = OUT.open("a", newline=""); w = csv.DictWriter(f, fieldnames=FIELDS)
    if new: w.writeheader()
    rows = {r["id"]: r for r in pool_rows()}
    ids = [args.only] if args.only else SAMPLES
    total = len(ids) * len(CONFIGS); k = 0
    for sid in ids:
        r = rows[sid]
        ref = np.loadtxt(theta_file(HERE / "runs_timed" / sid / "LU"), comments="#")
        for factor, value in CONFIGS:
            k += 1
            if (sid, factor, str(value)) in done: continue
            o = run(r, factor, value, f"{factor}_{value}")
            row = dict(id=sid, natoms="", factor=factor, value=value, status=o["status"], wall_s=o["wall_s"], calc_s=o["calc_s"],
                       peak_rss_mib=o["peak_rss_mib"], rel_L2_pct="", max_pointwise_pct="", pendry_R="", note=o["note"])
            if o["txt"]:
                test = np.loadtxt(o["txt"], comments="#"); eps, R = compare(ref, test)
                row.update(rel_L2_pct=round(eps, 4), pendry_R=round(float(R), 5), max_pointwise_pct=round(pointwise(ref, test), 4))
            w.writerow(row); f.flush()
            print(f"[{k}/{total} {100 * k // total}%] {sid} {factor}={value} {row['status']} wall {row['wall_s']} s "
                  f"{row['peak_rss_mib']} MiB eps={row['rel_L2_pct']}% R={row['pendry_R']}", flush=True)


if __name__ == "__main__":
    main()
