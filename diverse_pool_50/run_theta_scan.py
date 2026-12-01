"""Theta scan of every material in pool_50.csv with four methods: LU (inversion), series orders 1, 2, 3.

Each run is its own subprocess under /usr/bin/time, run serially, so wall time and peak RSS belong to that run only.
Errors are measured against the LU scan of the same material (compare() from platform_common).
Resumable: rows already in results.csv are skipped.
Usage: python run_theta_scan.py [--only ID] [--limit N]
"""
import argparse, csv, pathlib, re, shutil, subprocess, sys

HERE = pathlib.Path(__file__).resolve().parent
STD = HERE.parent / "msspec_standard"
sys.path.insert(0, str(STD / "material_platform"))
import numpy as np
from platform_common import PY, P3000, THETA, TIMEOUT_S, env_base, compare, debye_qd_for, p3000_script

LOWKE = pathlib.Path("external/msspec_algo/test_materials_lowKE")
RUNS = HERE / "runs"
RESULTS = HERE / "results.csv"
METHODS = ["LU", "exp1", "exp2", "exp3"]
FIELDS = ["id", "source", "material", "ke_eV", "natoms", "method", "status", "wall_s", "peak_rss_mib",
          "rel_L2_pct", "max_pointwise_pct", "note"]
BO_PLANES_EMITTER = 2


def bo_script(mat, ke, planes, method, d):
    """Same substitutions as benchmark_methods.make_script, for the pool's BO clusters (no Debye model, default lmax)."""
    s = (LOWKE / f"{mat}_expansion.py").read_text()
    s = s.replace("HERE = pathlib.Path(__file__).resolve().parent", f"HERE = pathlib.Path({str(d)!r})")
    s = re.sub(r"planes=\d+, emitter_plane=\d+", f"planes={planes}, emitter_plane={BO_PLANES_EMITTER}", s, count=1)
    s = re.sub(r"kinetic_energy=[\d.]+\)", f"kinetic_energy={float(ke)})", s)
    s = s.replace("get_theta_scan(", f"get_theta_scan(theta={THETA!r}, ")
    algo = "inversion" if method == "LU" else "expansion"
    s = s.replace("algorithm='expansion'", f"algorithm={algo!r}")
    s = s.replace(f"{mat}_expansion", f"{mat}_run")
    lines = s.splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith("calc = MSSPEC("))
    lines[i:i] = ["print('NATOMS', len(cluster))"]
    if method != "LU":
        k = int(method[3:])
        lines.insert(i + 2, f"calc.calculation_parameters.scattering_order = {k}")
    return "\n".join(lines) + "\n"


def script_for(r, method, d):
    if r["source"] == "BO":
        return bo_script(r["material"], r["ke_eV"], re.search(r"_p(\d+)$", r["id"]).group(1), method, d)
    return p3000_script(r, method, d)


def theta_file(d):
    txts = sorted((d / "data").rglob("*.txt"))
    pick = [t for t in txts if "theta" in t.name] or txts
    return pick[0] if pick else None


def run(r, method):
    d = RUNS / r["id"] / method
    shutil.rmtree(d, ignore_errors=True); (d / "data").mkdir(parents=True)
    (d / "run.py").write_text(script_for(r, method, d))
    extra = {"MSSPEC_DEBYE_QD": r["debye_qd"]} if r["source"] == "prod3000" else {}
    tfile = d / "time.txt"
    out = dict(status="", wall_s="", peak_rss_mib="", note="", txt=None, natoms="")
    try:
        p = subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(tfile), str(PY), str(d / "run.py")], cwd=d,
                           env=env_base(extra), capture_output=True, text=True, timeout=TIMEOUT_S)
    except subprocess.TimeoutExpired:
        out["status"] = "TIMEOUT"; out["wall_s"] = TIMEOUT_S; return out
    log = p.stdout + "\n--stderr--\n" + p.stderr
    (d / "stdout.log").write_text(log)
    timing = tfile.read_text().split() if tfile.exists() else []
    if len(timing) >= 2:
        w, m = timing[-2:]
        out["wall_s"], out["peak_rss_mib"] = round(float(w), 2), round(float(m) / 1024, 1)
    n = re.search(r"NATOMS (\d+)", log)
    out["natoms"] = int(n.group(1)) if n else ""
    if "falling back to dense LU" in log:
        out["note"] = "fallback to dense LU"
    txt = theta_file(d)
    if p.returncode or txt is None:
        out["status"] = "FAILED"; out["note"] = (out["note"] + " " + log[-200:].replace("\n", " ")).strip()
        return out
    data = np.loadtxt(txt, comments="#")
    out["status"] = "ok" if np.all(np.isfinite(data[:, 3])) else "NONFINITE"
    out["txt"] = txt
    return out


def pool_rows():
    rows = []
    with (HERE / "pool_50.csv").open() as f:
        for r in csv.DictReader(f):
            if r["source"] == "prod3000":
                meta = next(x for x in csv.DictReader((P3000 / "data.csv").open()) if x["run_tag"] == r["id"])
                r = dict(r, **meta, debye_qd=debye_qd_for(r["id"]))
                r["ke_eV"] = meta["ke"]
            rows.append(r)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only"); ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()
    done = {(r["id"], r["method"]) for r in csv.DictReader(RESULTS.open())} if RESULTS.exists() else set()
    new = not RESULTS.exists()
    f = RESULTS.open("a", newline=""); w = csv.DictWriter(f, fieldnames=FIELDS)
    if new: w.writeheader()
    rows = [r for r in pool_rows() if not args.only or r["id"] == args.only]
    if args.limit: rows = rows[:args.limit]
    for n, r in enumerate(rows, 1):
        ref = None
        for method in METHODS:
            if (r["id"], method) in done: continue
            res = run(r, method)
            row = dict(id=r["id"], source=r["source"], material=r["material"], ke_eV=r["ke_eV"], natoms=res["natoms"],
                       method=method, status=res["status"], wall_s=res["wall_s"], peak_rss_mib=res["peak_rss_mib"],
                       rel_L2_pct="", max_pointwise_pct="", note=res["note"])
            if method == "LU" and res["txt"]:
                ref = np.loadtxt(res["txt"], comments="#")
            if method != "LU" and res["txt"] and ref is None:
                lu = RUNS / r["id"] / "LU" / "data"
                t = sorted(lu.rglob("*theta*.txt")) or sorted(lu.rglob("*.txt"))
                ref = np.loadtxt(t[0], comments="#") if t else None
            if res["txt"] and ref is not None:
                test = np.loadtxt(res["txt"], comments="#")
                l2, pw = compare(ref, test)
                row.update(rel_L2_pct=round(l2, 4), max_pointwise_pct=round(pw, 4))
            w.writerow(row); f.flush()
            print(f"[{n}/{len(rows)}] {r['id']} {method} {row['status']} {row['wall_s']} s {row['peak_rss_mib']} MiB "
                  f"L2={row['rel_L2_pct']}% max={row['max_pointwise_pct']}%", flush=True)
    f.close()


if __name__ == "__main__":
    main()
