"""One verbose sweep pass per case: prints the domains the Fortran code uses (MSSPEC_SWEEP_MEMBERS). Output: groups_check.csv."""
import csv, re, subprocess
import numpy as np
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sweeplib import HERE, load, outward_geo_groups, default_group_atoms
import run_study as S
R = S.R
out = []
for x in csv.DictReader((HERE / "kernels.csv").open()):
    sid = x["id"]; d = HERE / "verbose" / sid; (d / "data").mkdir(parents=True, exist_ok=True)
    old = HERE.parent / "param_runs/w0.8_g0" / sid / "sweep6"
    t = (old / "run.py").read_text().replace(str(old), str(d)).replace("sweep_order = 6", "sweep_order = 1\ncalc.calculation_parameters.sweep_verbose = True")
    t = re.sub(r"theta=\[[^\]]*\]", "theta=[0.0]", t)
    assert str(old) not in t
    (d / "run.py").write_text(t)
    r = next(c for c in S.all_cases() if c["id"] == sid)
    S._cur["m"] = "sweep1"
    p = subprocess.run([str(R.PY), str(d / "run.py")], cwd=d, env=R.env_base({"MSSPEC_DEBYE_QD": r["debye_qd"]} if r.get("debye_qd") else {}),
                       capture_output=True, text=True, timeout=900)
    (d / "stdout.log").write_text(p.stdout + "\n--stderr--\n" + p.stderr)
    s = p.stdout; F = []
    for m in re.finditer(r"MSSPEC_SWEEP_MEMBERS((?:\s+\d+)+)", s):
        v = [int(a) for a in m.group(1).split()]; F.append(sorted(a - 1 for a in v[1:]))
    K, sizes, xyz, li = load(sid)
    P = [sorted(g) for g in outward_geo_groups(xyz, default_group_atoms(len(sizes)))]
    diff = sum(len(set(a) - set(b)) for a, b in zip(F, P))
    out.append(dict(id=sid, rc=p.returncode, fortran_domains=len(F), python_domains=len(P), atoms_placed_differently=diff))
    (d / "groups.txt").write_text("\n".join(" ".join(map(str, g)) for g in F) + "\n")
    print(out[-1], flush=True)
with (HERE / "groups_check.csv").open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
