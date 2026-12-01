"""Write the domains (as the Fortran code builds them, optional overlap) and the source degrees of the 8 cases to domains.json.
Run with the project venv: python prep.py"""
import csv, json, sys
from pathlib import Path
H = Path(__file__).resolve().parent; sys.path.insert(0, str(H.parent / "ext"))
from sweeplib import HERE, load, extend
out = {}
for x in csv.DictReader((HERE / "kernels.csv").open()):
    sid = x["id"]; K, sizes, xyz, li = load(sid)
    g = [[int(a) for a in l.split()] for l in (HERE / "verbose" / sid / "groups.txt").read_text().split("\n") if l]
    out[sid] = dict(sizes=[int(s) for s in sizes], li=li, groups={str(o): [sorted(int(a) for a in d) for d in (extend(g, xyz, o) if o else g)] for o in (0, 16, 32)})
(H / "domains.json").write_text(json.dumps(out))
print("cases", len(out))
