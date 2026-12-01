"""GaAs 200-atom PED: LU vs sweep series vs I_REN series expansion, several energies.

Same cluster as msspec_algo/order_sweep/large_cluster_200atom_20eV/GaAs_20eV_target200.
Error = cross_section of the theta scan vs the LU result of this build.
Usage: python ped_gaas200.py [energy ...]   (default 20 40 70 100)
"""
import csv, os, pathlib, re, shutil, subprocess, sys, time
import numpy as np
from ped_sweep_test import compare

HERE = pathlib.Path(__file__).resolve().parent
SRC, PY = HERE / "msspec_python3" / "src", HERE / "_venv" / "bin" / "python"
GEO = pathlib.Path("external/msspec_algo/order_sweep/large_cluster_200atom_20eV/GaAs_20eV_target200")
OLD = GEO / "runs"
OUT = HERE / "ped_runs" / "GaAs200"
TEMPLATE = (GEO / "geometry" / "GaAs_expansion.py").read_text()
FIELDS = ["energy", "method", "order", "omega", "rel_L2", "max_pointwise", "wall_s", "peak_rss_mib", "residual", "status"]

def make_script(d, label, energy, algorithm, extra=""):
    s = TEMPLATE.replace("HERE = pathlib.Path(__file__).resolve().parent", f"HERE = pathlib.Path({str(d)!r})")
    s = s.replace("GaAs_expansion", f"GaAs_{label}").replace("kinetic_energy=20.0", f"kinetic_energy={energy!r}")
    s = s.replace("algorithm='expansion'", f"algorithm={algorithm!r}")
    line = next(l for l in s.splitlines() if l.startswith("calc = MSSPEC("))
    return s.replace(line, line + ("\n" + extra if extra else ""))

def run(energy, label, algorithm, extra="", env_extra=None):
    d = OUT / f"E{energy:g}" / label
    shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
    (d / "run.py").write_text(make_script(d, label, energy, algorithm, extra))
    env = os.environ.copy(); env.update(PYTHONPATH=str(SRC), MPLCONFIGDIR="/tmp/msspec-matplotlib-cache", **(env_extra or {}))
    tfile = d / "time.txt"
    t0 = time.perf_counter()
    p = subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(tfile), str(PY), str(d / "run.py")],
                       cwd=d, env=env, capture_output=True, text=True, timeout=3400)
    wall = time.perf_counter() - t0
    (d / "stdout.log").write_text(p.stdout + "\n--stderr--\n" + p.stderr)
    txt = d / "data" / f"GaAs_{label}_theta_scan.txt"
    if p.returncode or not txt.exists():
        return None, wall, 0.0, []
    res = [float(m.group(1)) for m in re.finditer(r"max rel residual =\s*(\S+)", p.stdout)]
    rss = float(tfile.read_text().split()[1]) / 1024
    return np.loadtxt(txt), wall, rss, res

def main(energies):
    csv_path = HERE / "ped_gaas200_results.csv"
    new = not csv_path.exists()
    f = csv_path.open("a", newline=""); w = csv.DictWriter(f, fieldnames=FIELDS)
    if new: w.writeheader()
    def emit(**r):
        r = {k: r.get(k, "") for k in FIELDS}; w.writerow(r); f.flush()
        print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
    for E in energies:
        ref, wall, rss, _ = run(E, "lu", "inversion")
        if ref is None:
            emit(energy=E, method="LU", status="FAILED"); continue
        emit(energy=E, method="LU", rel_L2=0.0, max_pointwise=0.0, wall_s=wall, peak_rss_mib=rss, status="ok")
        if E == 20:  # existing optimized-omega I_REN runs from the earlier benchmark
            old_ref = np.loadtxt(OLD / "inversion" / "data" / "GaAs_inversion_ref_theta_scan.txt") \
                if (OLD / "inversion" / "data" / "GaAs_inversion_ref_theta_scan.txt").exists() else None
            for p in sorted((OLD).glob("*/data/*_theta_scan.txt")):
                name = p.parent.parent.name
                try: l2, pw = compare(ref, np.loadtxt(p))
                except Exception: continue
                emit(energy=E, method=f"old[{name}]", rel_L2=l2, max_pointwise=pw, status="existing run (optimized omega)")
        for om in ("1.0", "0.9"):
            for n in ((3, 4, 5, 6, 8) if om == "1.0" else (4, 5, 6)):
                d, wall, rss, res = run(E, f"sweep_o{n}_w{om}", "inversion", env_extra={
                    "MSSPEC_TEST_SWEEP_SERIES": "1", "MSSPEC_SWEEP_ORDER": str(n), "MSSPEC_SWEEP_BETA": om})
                if d is None: emit(energy=E, method="sweep", order=n, omega=om, status="FAILED"); continue
                l2, pw = compare(ref, d)
                emit(energy=E, method="sweep", order=n, omega=om, rel_L2=l2, max_pointwise=pw, wall_s=wall,
                     peak_rss_mib=rss, residual=max(res) if res else "", status="ok")
        for n in (1, 2, 3):
            d, wall, rss, _ = run(E, f"series_o{n}", "expansion", f"calc.calculation_parameters.scattering_order = {n}")
            if d is None: emit(energy=E, method="series(no ren)", order=n, status="FAILED"); continue
            l2, pw = compare(ref, d)
            emit(energy=E, method="series(no ren)", order=n, rel_L2=l2, max_pointwise=pw, wall_s=wall, peak_rss_mib=rss, status="ok")
        extra = ("calc.calculation_parameters.scattering_order = 3\n"
                 "calc.calculation_parameters.renormalization_mode = 'G_n'\n"
                 "calc.calculation_parameters.renormalization_omega = (0.7+0j)\n"
                 "calc.spec_parameters.set_parameter('calc_nren', 1, force=True)")
        d, wall, rss, _ = run(E, "G_n_w0.7", "expansion", extra)
        if d is None: emit(energy=E, method="G_n fixed omega", order=3, omega="0.7", status="FAILED")
        else:
            l2, pw = compare(ref, d)
            emit(energy=E, method="G_n fixed omega", order=3, omega="0.7", rel_L2=l2, max_pointwise=pw, wall_s=wall, peak_rss_mib=rss, status="ok")

if __name__ == "__main__":
    main([float(v) for v in sys.argv[1:]] or [20.0, 40.0, 70.0, 100.0])
