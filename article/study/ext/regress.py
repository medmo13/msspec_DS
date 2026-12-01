"""Regression: overlap 0 and adaptive off must reproduce the scan of the previous build (param_runs, omega 0.8, default g, 6 passes)."""
import csv, pathlib, sys
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent; ST = HERE.parent
sys.path.insert(0, str(ST))
import run_study as S
for x in csv.DictReader((HERE / "kernels.csv").open()):
    a = np.loadtxt(S.R.theta_file(ST / "param_runs/w0.8_g0" / x["id"] / "sweep6"), comments="#")
    b = np.loadtxt(S.R.theta_file(ST / "ext_runs/w0.8_g0_ov0_a0" / x["id"] / "sweep6"), comments="#")
    d = np.max(np.abs(a - b) / np.maximum(np.abs(a), 1e-300))
    print(f"{x['id'][:30]:30s} rows {len(a)} {len(b)} identical {np.array_equal(a, b)} max rel diff {d:.2e}")
