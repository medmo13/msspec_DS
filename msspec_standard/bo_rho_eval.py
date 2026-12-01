"""Evaluate rho(K) of a (material, energy, planes) cluster with the MsSpec power method.

One call = one MsSpec run (algorithm='power', matrix-free). Output goes under bo_rho/runs/.
"""
import os, pathlib, re, subprocess, time
HERE = pathlib.Path(__file__).resolve().parent
SRC, PY = HERE / "msspec_python3" / "src", HERE / "_venv" / "bin" / "python"
LOWKE = pathlib.Path("external/msspec_algo/test_materials_lowKE")  # read only
RUNS = HERE / "bo_rho" / "runs"

def materials():
    return sorted(p.stem.removesuffix("_expansion") for p in LOWKE.glob("*_expansion.py"))

def make_script(material, energy, planes, work):
    src = (LOWKE / f"{material}_expansion.py").read_text()
    geom = src.split("HERE = pathlib.Path(__file__).resolve().parent", 1)[0]
    geom = re.sub(r"planes=\d+", f"planes={int(planes)}", geom, count=1)
    geom = geom.replace("from msspec.calculator import MSSPEC", "from msspec.calculator import MSSPEC\nimport pathlib")
    return geom + f"""
calc = MSSPEC(spectroscopy='EIG', algorithm='power', folder={str(work / 'calc')!r}, txt=None)
calc.set_atoms(cluster)
natoms = len(cluster)
print('NATOMS', natoms)
calc.get_eigen_values(kinetic_energy={float(energy)!r})
calc.shutdown()
"""

def evaluate(material, energy, planes, timeout=900):
    tag = f"{material}_E{energy:.1f}_p{int(planes)}"
    work = RUNS / tag; work.mkdir(parents=True, exist_ok=True)
    script = work / "run.py"; script.write_text(make_script(material, energy, planes, work))
    env = os.environ.copy(); env.update(PYTHONPATH=str(SRC), MPLCONFIGDIR="/tmp/msspec-matplotlib-cache")
    t0 = time.perf_counter()
    try:
        p = subprocess.run([str(PY), str(script)], cwd=work, env=env, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return dict(tag=tag, rho=float("nan"), natoms=0, seconds=timeout, ok=False)
    sec = time.perf_counter() - t0
    out = p.stdout + p.stderr
    (work / "log.txt").write_text(out)
    m = re.findall(r"SPECTRAL RADIUS BY ACCELERATION\s*:\s*([0-9.Ee+-]+)", out) or \
        re.findall(r"SPECTRAL RADIUS BY THE POWER METHOD\s*:\s*([0-9.Ee+-]+)", out)
    n = re.search(r"NATOMS (\d+)", out)
    return dict(tag=tag, rho=float(m[-1]) if m else float("nan"), natoms=int(n.group(1)) if n else 0, seconds=sec, ok=bool(m))

if __name__ == "__main__":
    import sys
    print(evaluate(sys.argv[1], float(sys.argv[2]), int(sys.argv[3])))
