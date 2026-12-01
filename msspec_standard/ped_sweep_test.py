"""Run real MsSpec PED (algorithm='inversion') with LU vs the sweep series.

Usage: python ped_sweep_test.py Material [orders ...]
Runs the msspec_algo/test_materials_lowKE/<Material>_inversion.py script with this
tree's Fortran (MSSPEC_TEST_SWEEP_SERIES=1, MSSPEC_SWEEP_ORDER=n, MSSPEC_SWEEP_BETA=w).
"""
import os, pathlib, re, shutil, subprocess, sys, time
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE / "msspec_python3" / "src"
PY = HERE / "_venv" / "bin" / "python"
LOWKE = pathlib.Path("external/msspec_algo/test_materials_lowKE")
OUT = HERE / "ped_runs"

def run(material, label, env_extra):
    d = OUT / material / label
    if d.exists(): shutil.rmtree(d)
    d.mkdir(parents=True)
    script = d / f"{material}_inversion.py"
    shutil.copy2(LOWKE / f"{material}_inversion.py", script)
    env = os.environ.copy()
    env.update(PYTHONPATH=str(SRC), MPLCONFIGDIR="/tmp/msspec-matplotlib-cache", **env_extra)
    t0 = time.perf_counter()
    p = subprocess.run([str(PY), str(script)], cwd=d, env=env, capture_output=True, text=True, timeout=3000)
    wall = time.perf_counter() - t0
    (d / "stdout.log").write_text(p.stdout + "\n--stderr--\n" + p.stderr)
    txt = d / "data" / f"{material}_inversion_theta_scan.txt"
    if p.returncode or not txt.exists():
        raise RuntimeError(f"{material}/{label} failed rc={p.returncode}; see {d/'stdout.log'}")
    res = [float(m.group(1)) for m in re.finditer(r"MSSPEC_SWEEP order,(?:beta|omega),max rel residual =\s*\d+\s+\S+\s+(\S+)", p.stdout)]
    return np.loadtxt(txt), wall, res

def compare(ref, test):
    a, b = ref[:, 3], test[:, 3]  # cross_section
    rel_l2 = np.linalg.norm(b - a) / np.linalg.norm(a)
    floor = 1e-3 * np.max(np.abs(a))
    pw = np.max(np.abs(b - a) / np.maximum(np.abs(a), floor))
    return rel_l2, pw

if __name__ == "__main__":
    material = sys.argv[1]
    orders = [int(v) for v in sys.argv[2:]] or [1, 2, 3, 4, 6, 8]
    omega = os.environ.get("SWEEP_BETA", "1.0")
    ref, wall, _ = run(material, "lu", {})
    print(f"{material} LU baseline: {ref.shape}, {wall:.1f}s", flush=True)
    for n in orders:
        env = {"MSSPEC_TEST_SWEEP_SERIES": "1", "MSSPEC_SWEEP_ORDER": str(n), "MSSPEC_SWEEP_BETA": omega}
        data, wall, res = run(material, f"sweep_o{n}_w{omega}", env)
        l2, pw = compare(ref, data)
        print(f"{material} sweep order {n} omega {omega}: PED rel-L2 {100*l2:.3f}%  max-pointwise {100*pw:.2f}%  "
              f"max residual {max(res) if res else float('nan'):.2e}  {wall:.1f}s", flush=True)
