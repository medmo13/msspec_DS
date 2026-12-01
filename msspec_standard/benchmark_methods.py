"""Accuracy, time and memory of each method on many clusters (material, energy, size, emitter depth, rotation).

Methods: LU (reference), Watson series order 3, I_REN G_n order 3 (omega 0.7), atom sweep (matrix-free, order 6),
domain sweep fixed order 2 and 3, domain sweep adaptive default, streamed GMRES.
Error = cross_section column of the theta scan vs LU of the same build. All runs use OMP_NUM_THREADS=4.
Usage: python benchmark_methods.py [case_name ...]  -> methods_benchmark.csv (resumable)
"""
import csv, os, pathlib, re, shutil, subprocess, sys, time
import numpy as np
from ped_sweep_test import compare

HERE = pathlib.Path(__file__).resolve().parent
SRC, PY = HERE / "msspec_python3" / "src", HERE / "_venv" / "bin" / "python"
LOWKE = pathlib.Path("external/msspec_algo/test_materials_lowKE")  # read only
OUT = HERE / "methods_runs"
CSV = HERE / "methods_benchmark.csv"
FIELDS = ["case", "material", "energy", "planes", "emitter_plane", "rot_deg", "natoms", "method", "rel_L2", "max_pointwise",
          "wall_s", "peak_rss_mib", "note"]

# name: (material, energy eV, planes, emitter_plane, rotation about x in degrees)
CASES = {
 "Cu_p3_E40": ("Cu", 40, 3, 2, 0), "Cu_p4_E40": ("Cu", 40, 4, 2, 0), "Cu_p5_E40": ("Cu", 40, 5, 2, 0), "Cu_p6_E40": ("Cu", 40, 6, 2, 0),
 "Au_p4_E15": ("Au", 15, 4, 2, 0), "Au_p4_E40": ("Au", 40, 4, 2, 0), "Au_p4_E80": ("Au", 80, 4, 2, 0),
 "Cu_p5_em1": ("Cu", 40, 5, 1, 0), "Cu_p5_em3": ("Cu", 40, 5, 3, 0), "Cu_p5_rot20": ("Cu", 40, 5, 2, 20), "Cu_p5_rot45": ("Cu", 40, 5, 2, 45),
 "MgO_p4_E20": ("MgO", 20, 4, 2, 0), "Si_p5_E50": ("Si", 50, 5, 2, 0), "Fe_p5_E30": ("Fe", 30, 5, 2, 0),
 "GaAs_p5_E20": ("GaAs", 20, 5, 2, 0), "Al_p5_E60": ("Al", 60, 5, 2, 0), "Ag_p5_E66": ("Ag", 66.5, 5, 2, 0),
 "Ir_p6_E8": ("Ir", 8.2, 6, 2, 0), "Cu3Au_p6_E5": ("Cu3Au-L12", 5.3, 6, 2, 0),
 # top 10 Bayesian clusters (bo_rho/bo_results.csv), 6 planes
 "BO1_W_E6": ("W", 6.0, 6, 2, 0), "BO2_W_E5": ("W", 5.0, 6, 2, 0), "BO3_W_E7": ("W", 7.0, 6, 2, 0),
 "BO4_Ni_E5": ("Ni", 5.0, 6, 2, 0), "BO5_Rh_E27": ("Rh", 27.0, 6, 2, 0), "BO6_Rh_E28": ("Rh", 28.0, 6, 2, 0),
 "BO7_Ir_E26": ("Ir", 26.0, 6, 2, 0), "BO8_Rh_E26": ("Rh", 26.0, 6, 2, 0), "BO9_Ir_E27.7": ("Ir", 27.7, 6, 2, 0),
 "BO10_Al_E5": ("Al", 5.0, 6, 2, 0),
}
REN = ("calc.calculation_parameters.scattering_order = 3\ncalc.calculation_parameters.renormalization_mode = 'G_n'\n"
       "calc.calculation_parameters.renormalization_omega = (0.7+0j)\ncalc.spec_parameters.set_parameter('calc_nren', 1, force=True)")
METHODS = [  # label, algorithm, extra python line, env
 ("LU", "inversion", "", {}),
 ("Watson series order 3", "expansion", "calc.calculation_parameters.scattering_order = 3", {}),
 ("I_REN G_n order 3", "expansion", REN, {}),
 ("atom sweep order 6", "inversion", "", {"MSSPEC_TEST_SWEEP_SERIES": "2", "MSSPEC_SWEEP_ORDER": "6", "MSSPEC_SWEEP_RESTOL": "0"}),
 ("domain sweep order 2", "inversion", "", {"MSSPEC_TEST_SWEEP_SERIES": "3", "MSSPEC_SWEEP_ORDER": "2", "MSSPEC_SWEEP_RESTOL": "0"}),
 ("domain sweep order 3", "inversion", "", {"MSSPEC_TEST_SWEEP_SERIES": "3", "MSSPEC_SWEEP_ORDER": "3", "MSSPEC_SWEEP_RESTOL": "0"}),
 ("domain sweep adaptive", "inversion", "", {"MSSPEC_TEST_SWEEP_SERIES": "3"}),
 ("streamed GMRES", "inversion", "", {"MSSPEC_TEST_STREAMED_GMRES": "1", "MSSPEC_STREAMED_GMRES_RTOL": "1e-3"}),
]

def make_script(case, d, algorithm, extra):
    mat, E, planes, emp, rot = CASES[case]
    src = (LOWKE / f"{mat}_expansion.py").read_text()
    s = src.replace("HERE = pathlib.Path(__file__).resolve().parent", f"HERE = pathlib.Path({str(d)!r})")
    s = re.sub(r"planes=\d+, emitter_plane=\d+", f"planes={planes}, emitter_plane={emp}", s, count=1)
    s = re.sub(r"kinetic_energy=[\d.]+\)", f"kinetic_energy={float(E)})", s)   # the get_theta_scan call
    s = s.replace("algorithm='expansion'", f"algorithm={algorithm!r}")
    s = s.replace(f"{mat}_expansion", f"{mat}_run")
    lines = s.splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith("calc = MSSPEC("))
    pre = ["print('NATOMS', len(cluster))"]
    if rot:
        j = next(k for k, l in enumerate(lines) if l.startswith("cluster.absorber"))
        lines.insert(j + 1, f"cluster.rotate({float(rot)}, 'x', center=(0, 0, 0))")
        i += 1
    lines[i:i] = pre
    i += len(pre)
    if extra: lines.insert(i + 1, extra)
    return "\n".join(lines) + "\n"

def run(case, label, algorithm, extra, env_extra):
    d = OUT / case / re.sub(r"\W+", "_", label); shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
    (d / "run.py").write_text(make_script(case, d, algorithm, extra))
    env = os.environ.copy()
    env.update(PYTHONPATH=str(SRC), MPLCONFIGDIR="/tmp/msspec-matplotlib-cache", OMP_NUM_THREADS="4", **env_extra)
    tfile = d / "time.txt"; t0 = time.perf_counter()
    try:
        p = subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(tfile), str(PY), str(d / "run.py")], cwd=d, env=env,
                           capture_output=True, text=True, timeout=1800)
    except subprocess.TimeoutExpired:
        return None, 1800.0, 0.0, "timeout", 0
    wall = time.perf_counter() - t0
    out = p.stdout + "\n--stderr--\n" + p.stderr; (d / "stdout.log").write_text(out)
    txts = list((d / "data").glob("*theta_scan.txt"))
    n = re.search(r"NATOMS (\d+)", out)
    note = "fallback to LU" if "falling back to dense LU" in out else ""
    if p.returncode or not txts:
        return None, wall, 0.0, "FAILED " + out[-200:].replace("\n", " "), int(n.group(1)) if n else 0
    rss = float(tfile.read_text().split()[1]) / 1024
    return np.loadtxt(txts[0]), wall, rss, note, int(n.group(1)) if n else 0

def main(names):
    new = not CSV.exists(); f = CSV.open("a", newline=""); w = csv.DictWriter(f, fieldnames=FIELDS)
    if new: w.writeheader()
    done = {(r["case"], r["method"]) for r in csv.DictReader(CSV.open())}
    for case in names or list(CASES):
        mat, E, planes, emp, rot = CASES[case]
        ref = None
        for label, algo, extra, env in METHODS:
            if (case, label) in done and label != "LU": continue
            if label != "LU" and ref is None:
                lu = OUT / case / "LU" / "data"
                t = list(lu.glob("*theta_scan.txt")); ref = np.loadtxt(t[0]) if t else None
            data, wall, rss, note, nat = run(case, label, algo, extra, env)
            row = dict(case=case, material=mat, energy=E, planes=planes, emitter_plane=emp, rot_deg=rot, natoms=nat,
                       method=label, wall_s=round(wall, 2), peak_rss_mib=round(rss, 1), note=note)
            if label == "LU": ref = data
            if data is not None and ref is not None:
                l2, pw = compare(ref, data); row.update(rel_L2=l2, max_pointwise=pw)
            if (case, label) not in done: w.writerow(row); f.flush()
            print(case, nat, label, row.get("max_pointwise", ""), row["wall_s"], row["peak_rss_mib"], note, flush=True)
    print("done", flush=True)

if __name__ == "__main__":
    main(sys.argv[1:])
