"""Cross-check of rho(M): ARPACK (rhoM.csv) against Fortran EIG algorithm='domain_sweep' (all eigenvalues, ZGEEV)."""
import csv, struct, subprocess, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from sweeplib import HERE, load
sys.path.insert(0, str(HERE.parent))
import run_study as S
R = S.R
arp = {(x["id"], x["omega"]): float(x["rho_M"]) for x in csv.DictReader((HERE / "rhoM.csv").open()) if x["g"] == "0" and x["overlap"] == "0"}
out = []
for sid in ["GaAs_E5.0_p6", "W_E6.0_p5"]:
    for om in ["0.8", "1.0"]:
        d = HERE / "eigcheck" / f"{sid}_w{om}"; (d / "data").mkdir(parents=True, exist_ok=True)
        src = HERE / "kernels" / sid
        t = (src / "run.py").read_text().replace(str(src), str(d))
        t = t.replace("algorithm='inversion'", "algorithm='domain_sweep'")
        t = t.replace("calc.set_atoms(cluster)", f"calc.calculation_parameters.sweep_beta = {om}\ncalc.calculation_parameters.sweep_group_atoms = 0\ncalc.set_atoms(cluster)")
        t = t.replace("calc.shutdown()", "import glob\n_f = glob.glob(str(calc.tmp_folder) + '/**/eigenvalues.dat', recursive=True)\n"
                      f"_sh.copy2(_f[0], {str(d / 'eigenvalues.dat')!r})\ncalc.shutdown()")
        assert str(src) not in t
        (d / "run.py").write_text(t)
        r = next(c for c in S.all_cases() if c["id"] == sid); S._cur["m"] = "LU"
        p = subprocess.run([str(R.PY), str(d / "run.py")], cwd=d, env=R.env_base({}), capture_output=True, text=True, timeout=1800)
        (d / "stdout.log").write_text(p.stdout + "\n--stderr--\n" + p.stderr)
        assert p.returncode == 0, p.stderr[-600:]
        raw = (d / "eigenvalues.dat").read_bytes(); n = struct.unpack("<i", raw[4:8])[0]
        e = np.frombuffer(raw, dtype="<c16", offset=8, count=n)
        out.append(dict(id=sid, omega=om, n=n, rho_fortran_eig=float(np.abs(e).max()), rho_arpack=arp.get((sid, om), "")))
        print(out[-1], flush=True)
with (HERE / "rho_check.csv").open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
