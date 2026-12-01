"""Shared pieces of the material platform.

A platform material is either a prod3000 run (source 'prod3000': settings from that run's data.csv, lmax 8, Debye model on)
or one of the 10 Bayesian-optimisation clusters (source 'BO': settings as in benchmark_methods.CASES, run as they were).
Every calculation is its own subprocess, so wall time and peak RSS belong to that one run.
"""
import csv, json, os, pathlib, re, shutil, subprocess, sys, time
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
STD = HERE.parent                                   # msspec_standard
SRC, PY = STD / "msspec_python3" / "src", STD / "_venv" / "bin" / "python"
P3000 = pathlib.Path("external/msspec_ML/prod3000")
P3000_RUNS = P3000 / "runs"
ORDERS = list(range(1, 9))
METHODS = ["LU", *[f"exp{k}" for k in ORDERS], "GMRES"]
THETA = [float(t) for t in np.arange(-90, 91, 1)]   # get_theta_scan takes a list of angles: -90 to 90 deg, step 1 deg (181 points)
LMAX = 8
GMRES_ENV = {"MSSPEC_TEST_STREAMED_GMRES": "1", "MSSPEC_STREAMED_GMRES_RTOL": "1e-3"}
TIMEOUT_S = 1800
RHO_RE = (r"SPECTRAL RADIUS BY ACCELERATION\s*:\s*([0-9.Ee+-]+)", r"SPECTRAL RADIUS BY THE POWER METHOD\s*:\s*([0-9.Ee+-]+)")


def env_base(extra=None):
    env = os.environ.copy()
    env.update(PYTHONPATH=str(SRC), MPLCONFIGDIR="/tmp/msspec-matplotlib-cache", OMP_NUM_THREADS="4")
    env.update(extra or {})
    return env


def compare(ref, test):
    """Two metrics on the cross-section column (column 3), against the reference scan (LU).

    eps_rel: relative norm error ||test - ref|| / ||ref||, in % (Takatsu2022, eq. 41).
    R: Pendry R-factor on the log-derivative L = dY/dtheta / (Y^2 + V^2), with Y the cross section and
       V = 0.05 * max|ref| (regularises the zeros of Y). Derivative taken along theta in degrees, not energy,
       because the scan is in theta. R = sum (L_test - L_ref)^2 / sum (L_test^2 + L_ref^2); 0 is perfect.
    """
    theta, a, b = ref[:, 0], ref[:, 3], test[:, 3]
    eps_rel = np.linalg.norm(b - a) / np.linalg.norm(a)
    V = 0.05 * np.max(np.abs(a))
    La = np.gradient(a, theta) / (a ** 2 + V ** 2)
    Lb = np.gradient(b, theta) / (b ** 2 + V ** 2)
    R = np.sum((Lb - La) ** 2) / np.sum(Lb ** 2 + La ** 2)
    return 100 * eps_rel, R


def load_p3000_rows():
    with open(P3000 / "data.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        r["source"], r["run_tag"] = "prod3000", r["run_tag"]
    return rows


def debye_qd_for(tag):
    """Debye wave vector of the run's crystal, as ped_pipeline sets it (MSSPEC_DEBYE_QD)."""
    struct = json.loads((P3000_RUNS / tag / "sample.json").read_text())["struct"]
    sys.path.insert(0, str(P3000))
    import materials as M
    return f"{M.debye_qd(struct):.6f}"


def bo_row(case):
    from benchmark_methods import CASES
    mat, E, planes, emp, rot = CASES[case]
    return dict(source="BO", run_tag=case, formula=mat, ke=str(E), planes=str(planes), level="",
                use_debye="False", lmax="default", orientation_class="bo_cluster")


def p3000_script(r, mode, d):
    tag = r["run_tag"]
    algo = {"rho": "power", "LU": "inversion", "GMRES": "inversion"}.get(mode, "expansion")
    spectro = "EIG" if mode == "rho" else "PED"
    ctor = f"calc = MSSPEC(spectroscopy={spectro!r}, algorithm={algo!r}, folder={str(d / 'calc')!r}"
    ctor += ", txt=None)" if mode == "rho" else ")"
    lines = ["from ase.io import read", "from msspec.calculator import MSSPEC",
             f"cluster = read({str(P3000_RUNS / tag / 'cluster.xyz')!r}, format='extxyz')",
             f"cluster.absorber = {int(r['absorber_idx'])}",
             "print('NATOMS', len(cluster))",
             ctor,
             "calc.tmatrix_parameters.lmax_mode = 'imposed'",
             f"calc.tmatrix_parameters.lmaxt = {LMAX}",
             "calc.calculation_parameters.use_debye_model = True",
             "calc.calculation_parameters.vibrational_damping = 'debye_waller'",
             f"calc.calculation_parameters.temperature = {float(r['temperature'])!r}",
             f"calc.calculation_parameters.debye_temperature = {float(r['debye_temperature'])!r}"]
    if algo == "expansion":
        lines += [f"calc.calculation_parameters.scattering_order = {int(mode[3:])}", "calc.spec_parameters.calc_npath = 0"]
    lines.append("calc.set_atoms(cluster)")
    ke = float(r["ke"])
    if mode == "rho":
        lines += [f"calc.get_eigen_values(kinetic_energy={ke!r})", "calc.shutdown()"]
    else:
        lines += [f"data = calc.get_theta_scan(phi={float(r['phi'])!r}, theta={THETA!r}, level={r['level']!r}, kinetic_energy={ke!r})",
                  f"data.export({str(d / 'data' / 'scan')!r})", "calc.shutdown()"]
    return "\n".join(lines) + "\n"


def bo_script(r, mode, d):
    from benchmark_methods import make_script, CASES
    case = r["run_tag"]
    E = CASES[case][1]
    if mode == "rho":
        s = make_script(case, d, "power", "")
        head = s.split("calc.set_atoms(cluster)", 1)[0].replace("spectroscopy='PED'", "spectroscopy='EIG'")
        return head + f"calc.set_atoms(cluster)\ncalc.get_eigen_values(kinetic_energy={float(E)!r})\ncalc.shutdown()\n"
    if mode == "LU" or mode == "GMRES":
        return make_script(case, d, "inversion", "")
    k = int(mode[3:])
    return make_script(case, d, "expansion", f"calc.calculation_parameters.scattering_order = {k}")


def find_scan_txt(d):
    txts = sorted((d / "data").rglob("*.txt"))
    pick = [t for t in txts if "theta" in t.name] or txts
    return pick[0] if pick else None


def run_one(r, mode, d):
    """One MsSpec run in its own process. Returns a dict with status, wall_s, peak_rss_mib, natoms, rho, note, txt."""
    d = pathlib.Path(d); shutil.rmtree(d, ignore_errors=True); (d / "data").mkdir(parents=True)
    text = bo_script(r, mode, d) if r["source"] == "BO" else p3000_script(r, mode, d)
    (d / "run.py").write_text(text)
    extra = dict(GMRES_ENV) if mode == "GMRES" else {}
    if r["source"] == "prod3000":
        extra["MSSPEC_DEBYE_QD"] = r["debye_qd"]
    tfile = d / "time.txt"
    out = {"status": "", "wall_s": 0.0, "peak_rss_mib": 0.0, "natoms": "", "rho": "", "note": "", "txt": ""}
    try:
        p = subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(tfile), str(PY), str(d / "run.py")], cwd=d,
                           env=env_base(extra), capture_output=True, text=True, timeout=TIMEOUT_S)
    except subprocess.TimeoutExpired:
        out["status"] = "TIMEOUT"; return out
    log = p.stdout + "\n--stderr--\n" + p.stderr
    (d / "stdout.log").write_text(log)
    if tfile.exists() and tfile.read_text().split():
        w, m = tfile.read_text().split()[:2]
        out["wall_s"], out["peak_rss_mib"] = round(float(w), 2), round(float(m) / 1024, 1)
    n = re.search(r"NATOMS (\d+)", log)
    out["natoms"] = int(n.group(1)) if n else ""
    if "falling back to dense LU" in log:
        out["note"] = "fallback to dense LU"
    if mode == "rho":
        m = [x for pat in RHO_RE for x in re.findall(pat, log)]
        out["rho"] = float(m[-1]) if m else ""
        out["status"] = "ok" if m and p.returncode == 0 else "FAILED"
        if not m: out["note"] = (out["note"] + " " + log[-200:].replace("\n", " ")).strip()
        return out
    txt = find_scan_txt(d)
    if p.returncode or txt is None:
        out["status"] = "FAILED"; out["note"] = (out["note"] + " " + log[-200:].replace("\n", " ")).strip()
        return out
    data = np.loadtxt(txt, comments="#")
    out["status"] = "ok" if np.all(np.isfinite(data[:, 3])) else "NONFINITE"
    out["txt"] = str(txt)
    return out


def CASES_NAMES():
    from benchmark_methods import CASES
    return [c for c in CASES if c.startswith("BO")]
