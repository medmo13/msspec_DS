"""plots/eigs/shift_recentred.png: left, spectrum of M (omega 0.8) and the recentred spectrum (M - cI)/(1 - c) for one sample;
right, rho of M (omega 0.8), recentred M, and M (omega 1.0) for every sample. Reads pool_eigs/ and shift_results.csv."""
import csv, pathlib
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from shift_analysis import eigs
HERE = pathlib.Path(__file__).resolve().parent
R = [r for r in csv.DictReader((HERE/"shift_results.csv").open()) if "LaAlO3" not in r["id"]]
fig, (a, b) = plt.subplots(1, 2, figsize=(12, 5))
i = "Al_E15.0_p4"; r = next(x for x in R if x["id"] == i); c = float(r["c08"])
e = eigs(i, "M_w0.8"); es = (e-c)/(1-c); t = np.linspace(0, 6.3, 300)
a.plot(np.cos(t), np.sin(t), "k--", lw=.8)
a.scatter(e.real, e.imag, s=6, c="tab:blue", label=f"M, ω=0.8: ρ={abs(e).max():.2f}")
a.scatter(es.real, es.imag, s=6, c="tab:green", label=f"recentred, c={c:.2f}: ρ={abs(es).max():.2f}")
a.set_aspect("equal"); a.set_title(f"{i}"); a.set_xlabel("Re λ"); a.set_ylabel("Im λ"); a.legend(fontsize=8, loc="upper left")
x = np.arange(len(R))
b.plot(x, [float(q["rho_M08"]) for q in R], "o-", c="tab:blue", label="M, ω=0.8")
b.plot(x, [float(q["rho_shift08"]) for q in R], "s-", c="tab:green", label="M, ω=0.8, recentred")
b.plot(x, [float(q["rho_M10"]) for q in R], "^-", c="tab:orange", label="M, ω=1.0")
b.plot(x, [float(q["rho_shift10"]) for q in R], "v:", c="tab:red", label="M, ω=1.0, recentred")
b.axhline(1, c="k", ls="--", lw=.8); b.set_yscale("log"); b.set_xlabel("sample (sorted by name; LaAlO3 omitted, ρ>>1)"); b.set_ylabel("spectral radius"); b.legend(fontsize=8)
fig.tight_layout(); fig.savefig(HERE/"plots"/"eigs"/"shift_recentred.png", dpi=130)
