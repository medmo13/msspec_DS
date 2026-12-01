"""Test of MSSPEC(spectroscopy='PED', algorithm='domain_sweep').

1. API runs (sweep_order = 1 and 3) on three pool samples (rho < 1, rho about 1, rho > 1) must give the same theta scan
   as the stored env-var runs diverse_pool_50/runs/<id>/dom<k> (max |difference| = 0).
2. sweep_group_atoms larger than the cluster is one domain and sweep_beta = 1, so the result is the exact LU scan (relative L2 below 1e-6).
3. A bad value (sweep_order = 0) must raise.

Each run is its own subprocess under /usr/bin/time (wall time and peak RSS are printed).
Usage: _venv/bin/python test_domain_sweep_api.py
"""
import pathlib, re, subprocess, sys, shutil
import numpy as np

STD = pathlib.Path(__file__).resolve().parent
POOL = STD.parent / "diverse_pool_50"
sys.path.insert(0, str(POOL))
sys.path.insert(0, str(STD / "material_platform"))
from run_theta_scan import RUNS, PY, pool_rows, script_for, theta_file
from platform_common import env_base, compare

WORK = POOL / "api_test_runs"
SAMPLES = ["Cu3Au-L12_E6.6_p3", "Al2O3-corundum_E56.4_p6", "Al_E15.0_p4"]   # rho 0.64, 1.11, 2.13


def api_script(r, tag, settings):
    d = WORK / f"{r['id']}_{tag}"
    shutil.rmtree(d, ignore_errors=True); (d / "data").mkdir(parents=True)
    text = script_for(r, "LU", d)
    text, n = re.subn(r"(MSSPEC\(spectroscopy='PED', )algorithm='inversion'", r"\1algorithm='domain_sweep'", text)
    assert n == 1, "algorithm line not found"
    lines = "".join(f"calc.calculation_parameters.{k} = {v}\n" for k, v in settings.items())
    text, n = re.subn(r"(calc = MSSPEC\([^\n]*\)\n)", lambda m: m.group(1) + lines, text)
    assert n == 1, "calc line not found"
    (d / "run.py").write_text(text)
    return d


def run(d, r):
    extra = {"MSSPEC_DEBYE_QD": r["debye_qd"]} if r["source"] == "prod3000" else {}
    t = d / "time.txt"
    p = subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(t), str(PY), str(d / "run.py")], cwd=d,
                       env=env_base(extra), capture_output=True, text=True, timeout=1800)
    (d / "stdout.log").write_text(p.stdout + "\n--stderr--\n" + p.stderr)
    w, m = t.read_text().split()[-2:]
    assert p.returncode == 0, p.stderr[-500:]
    return np.loadtxt(theta_file(d), comments="#"), float(w), float(m) / 1024


def main():
    rows = {r["id"]: r for r in pool_rows()}
    for sid in SAMPLES:
        r = rows[sid]
        lu = np.loadtxt(theta_file(RUNS / sid / "LU"), comments="#")
        for k in (1, 3):
            ref = np.loadtxt(theta_file(RUNS / sid / f"dom{k}"), comments="#")
            new, wall, rss = run(api_script(r, f"api{k}", {"sweep_order": k, "sweep_tolerance": 0}), r)
            diff = float(np.max(np.abs(new[:, 3] - ref[:, 3])))
            print(f"{sid} order {k}: rows {len(new)}, max|API - env-var run| = {diff:.3e}, {wall:.1f} s, {rss:.0f} MiB")
            assert len(new) == 181 and diff == 0.0, f"{sid} order {k} differs from the env-var run"
        new, wall, rss = run(api_script(r, "onedomain", {"sweep_order": 1, "sweep_beta": 1.0, "sweep_group_atoms": 10000}), r)
        eps, _ = compare(lu, new)
        print(f"{sid} one domain: relative L2 against LU = {eps:.2e} %, {wall:.1f} s, {rss:.0f} MiB")
        assert eps < 1e-4, "one domain must reproduce LU"
    # bad value must raise (no Fortran run: the parameter check fires first)
    code = ("from msspec.calculator import MSSPEC\n"
            "c = MSSPEC(spectroscopy='PED', algorithm='domain_sweep')\n"
            "c.calculation_parameters.sweep_order = 0\n")
    p = subprocess.run([str(PY), "-c", code], env=env_base(), capture_output=True, text=True)
    assert p.returncode != 0, "sweep_order = 0 did not raise"
    print("sweep_order = 0 raises: ok")
    print("ALL OK")


if __name__ == "__main__":
    main()
