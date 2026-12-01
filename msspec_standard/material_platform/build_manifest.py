"""Assemble the 100-material platform manifest.

Divergent (rho >= 2): bo_divergent_manifest.csv (BO runs, settings as run).
Convergent (rho < 1): rho_screen.csv (prod3000 runs, settings as run), picked round-robin over orientation classes.
Writes manifest.csv and prints the property summary.
"""
import csv, pathlib, collections
HERE = pathlib.Path(__file__).resolve().parent
P3000 = pathlib.Path("external/msspec_ML/prod3000/data.csv")
N_CONV, FIELDS = 50, ["slot", "source", "run_tag", "formula", "prototype", "orientation_class", "ke_eV", "natoms",
                      "absorber_level", "T_K", "debye_T_K", "lmax", "debye_model", "rho", "class"]

meta = {r["run_tag"]: r for r in csv.DictReader(P3000.open())}
rows = []
for r in csv.DictReader((HERE / "bo_divergent_manifest.csv").open()):
    rows.append(dict(source="BO", run_tag=r["run_tag"], formula=r["material"], prototype="", orientation_class="bo_cluster",
                     ke_eV=r["ke"], natoms=r["natoms"], absorber_level="", T_K="", debye_T_K="", lmax="default",
                     debye_model="no", rho=r["rho_bo_run"], **{"class": "divergent"}))

conv = [r for r in csv.DictReader((HERE / "rho_screen.csv").open())
        if r["status"] == "ok" and r["rho"] and float(r["rho"]) < 1]
groups = collections.defaultdict(list)
for r in sorted(conv, key=lambda r: float(r["rho"])):
    groups[meta[r["run_tag"]]["orientation_class"]].append(r)
picked, classes = [], sorted(groups)
while len(picked) < N_CONV and any(groups.values()):
    for c in classes:
        if groups[c] and len(picked) < N_CONV:
            picked.append(groups[c].pop(0))
for r in picked:
    m = meta[r["run_tag"]]
    rows.append(dict(source="prod3000", run_tag=r["run_tag"], formula=m["formula"], prototype=m["prototype"],
                     orientation_class=m["orientation_class"], ke_eV=m["ke"], natoms=m["natoms"],
                     absorber_level=m["level"], T_K=m["temperature"], debye_T_K=m["debye_temperature"], lmax=m["lmax"],
                     debye_model="yes", rho=r["rho"], **{"class": "convergent"}))
for i, r in enumerate(rows, 1):
    r["slot"] = i
with (HERE / "manifest.csv").open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=FIELDS)
    w.writeheader(); w.writerows(rows)

cls = collections.Counter(r["class"] for r in rows)
src = collections.Counter((r["source"], r["class"]) for r in rows)
print("materials", len(rows), dict(cls), dict(src))
print("convergent short by", N_CONV - len([r for r in rows if r["class"] == "convergent"]), "(screen still running)" if len(picked) < N_CONV else "")
for k, lab in [("natoms", "natoms"), ("ke_eV", "ke_eV")]:
    v = sorted(float(r[k]) for r in rows if r[k])
    print(lab, "min", v[0], "median", v[len(v)//2], "max", v[-1])
print("orientation classes", dict(collections.Counter(r["orientation_class"] for r in rows)))
print("formulas", len({r["formula"] for r in rows}), "prototypes", dict(collections.Counter(r["prototype"] for r in rows if r["prototype"])))
