"""Check omega 0.8 vs 1.0 at order 12 on the converging Rh/Ir clusters (BO5-BO9), theta scan phi=0."""
import pathlib
import numpy as np
from benchmark_methods import run
HERE = pathlib.Path(__file__).resolve().parent
for case in ["BO5_Rh_E27", "BO6_Rh_E28", "BO7_Ir_E26", "BO8_Rh_E26", "BO9_Ir_E27.7"]:
    a = np.loadtxt(next((HERE/"methods_runs"/case/"LU"/"data").glob("*theta_scan.txt")), comments="#")[:, 3]
    for om in ["1.0", "0.8"]:
        env = {"MSSPEC_TEST_SWEEP_SERIES": "3", "MSSPEC_SWEEP_ORDER": "12", "MSSPEC_SWEEP_RESTOL": "0", "MSSPEC_SWEEP_BETA": om}
        data, wall, rss, note, _ = run(case, f"chk_om{om}_o12", "inversion", "", env)
        b = data[:, 3]
        print(case, om, round(100*np.linalg.norm(b-a)/np.linalg.norm(a), 4), round(wall, 2), note, flush=True)
print("done", flush=True)
