"""Check: the Fortran overlap and adaptive options give the same final residual as the Python reference."""
import csv, pathlib, re, sys
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from sweeplib import load, Sweep, rhs
from run_proto import plain
out = []
cache = {}
for x in csv.DictReader((HERE.parent / "ext_runs.csv").open()):
    key = (x["omega"], x["g"], x["overlap"], x["adaptive"], x["k"])
    if x["k"] != "6" or x["g"] != "0" or (x["overlap"], x["adaptive"]) == ("0", "0"): continue
    sid = x["id"]
    log = (HERE.parent / f"ext_runs/w{key[0]}_g{key[1]}_ov{key[2]}_a{key[3]}" / sid / "sweep6/stdout.log").read_text()
    f = float(re.findall(r"max rel residual =\s*\d+\s+\S+\s+(\S+)", log)[-1])
    K, sizes, xyz, li = load(sid); S = Sweep(K, sizes, xyz, ov=int(x["overlap"]), sid=sid)
    B = rhs(sizes, [l for l in (li - 1, li + 1) if l >= 0])
    X = plain(S, B, float(x["omega"]), "aitkenr" if x["adaptive"] == "1" else "none")[6]
    p = S.residual(X, B)
    out.append(dict(id=sid, omega=x["omega"], overlap=x["overlap"], adaptive=x["adaptive"], residual_fortran=f, residual_python=p))
    print(f"{sid[:24]:24s} w={x['omega']} ov={x['overlap']} a={x['adaptive']} Fortran {f:.6e} Python {p:.6e} rel diff {abs(p-f)/f:.1e}", flush=True)
with (HERE / "check_ext.csv").open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
