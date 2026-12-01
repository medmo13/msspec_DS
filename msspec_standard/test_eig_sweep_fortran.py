"""Test of the Fortran eigenvalues of the domain sweep: MSSPEC(spectroscopy='EIG', algorithm='domain_sweep').

For pool samples with a stored kernel, the Fortran eigenvalues of M (all of them, ZGEEV, same path as the series EIG) must
match the NumPy eigenvalues of M built from the exported kernel (diverse_pool_50/paper_spectra.py), for omega = 0.8, omega = 1
and a custom group size. The eigenvalues of K from the same EIG run with algorithm='inversion' are checked too.
Usage: _venv/bin/python test_eig_sweep_fortran.py
"""
import pathlib, re, struct, subprocess, sys, shutil
import numpy as np

STD = pathlib.Path(__file__).resolve().parent
POOL = STD.parent / "diverse_pool_50"
sys.path.insert(0, str(POOL)); sys.path.insert(0, str(STD / "material_platform")); sys.path.insert(0, str(STD))
from run_theta_scan import pool_rows, script_for
from export_pool_kernels import eig_script
from platform_common import PY, env_base
import paper_spectra as ps

WORK = POOL / "eig_sweep_test"


def read_eigs(path):
    raw = path.read_bytes()
    ke, n = struct.unpack("<fi", raw[:8])
    return ke, np.frombuffer(raw, dtype="<c16", offset=8, count=n)


def run(r, tag, algo, settings):
    d = WORK / f"{r['id']}_{tag}"
    shutil.rmtree(d, ignore_errors=True); (d / "data").mkdir(parents=True)
    text = eig_script(script_for(r, "LU", d), float(r["ke_eV"]))
    text = text.replace("algorithm='inversion'", f"algorithm={algo!r}")
    lines = "".join(f"calc.calculation_parameters.{k} = {v}\n" for k, v in settings.items())
    text, n = re.subn(r"(calc = MSSPEC\([^\n]*\)\n)", lambda m: m.group(1) + lines, text)
    assert n == 1
    text += ("import glob, shutil as _sh\n"
             "_f = glob.glob(str(calc.tmp_folder) + '/**/eigenvalues.dat', recursive=True)\n"
             f"assert _f, 'no eigenvalues.dat'\n_sh.copy2(_f[0], {str(d / 'eigenvalues.dat')!r})\ncalc.shutdown()\n")
    (d / "run.py").write_text(text)
    t = d / "time.txt"
    extra = {"MSSPEC_DEBYE_QD": r["debye_qd"]} if r["source"] == "prod3000" else {}
    p = subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(t), str(PY), str(d / "run.py")], cwd=d,
                       env=env_base(extra), capture_output=True, text=True, timeout=3600)
    (d / "stdout.log").write_text(p.stdout + "\n--stderr--\n" + p.stderr)
    assert p.returncode == 0, p.stderr[-800:]
    w, m = t.read_text().split()[-2:]
    f = d / "eigenvalues.dat"
    return read_eigs(f)[1], float(w), float(m) / 1024


def match(a, b):
    """largest distance from each eigenvalue of a to the closest of b (set comparison)"""
    return float(max(np.min(np.abs(b - x)) for x in a))


def main():
    rows = {r["id"]: r for r in pool_rows()}
    for sid in ["Cu3Au-L12_E6.6_p3", "Bi_E45.4_p4", "Al2O3-corundum_E56.4_p6"]:
        r = rows[sid]
        K, sizes, xyz = ps.load(sid); A = np.eye(len(K)) - K
        eK, w, m = run(r, "K", "inversion", {})
        print(f"{sid}: eig(K) Fortran rho {np.abs(eK).max():.5f}, numpy rho {np.abs(np.linalg.eigvals(K)).max():.5f}, "
              f"match {match(eK, np.linalg.eigvals(K)):.1e}, {w:.1f} s, {m:.0f} MiB")
        for tag, omega, g in [("w0.8", 0.8, 0), ("w1.0", 1.0, 0), ("g4", 0.8, 4)]:
            nat = len(sizes)
            groups = ps.outward_geo_groups(xyz, ps.default_group_atoms(nat) if g == 0 else g)
            M = ps.sweep_matrix(A, sizes, groups, omega)[0]
            eM = np.linalg.eigvals(M)
            eF, w, m = run(r, tag, "domain_sweep", {"sweep_beta": omega, "sweep_group_atoms": g})
            d = max(match(eF, eM), match(eM, eF))
            print(f"  {tag}: {len(eF)} eigenvalues, rho Fortran {np.abs(eF).max():.6f}, numpy {np.abs(eM).max():.6f}, "
                  f"max set distance {d:.1e}, {w:.1f} s, {m:.0f} MiB")
            assert len(eF) == len(eM) and d < 1e-8, "Fortran and NumPy eigenvalues differ"
    print("ALL OK")


if __name__ == "__main__":
    main()
