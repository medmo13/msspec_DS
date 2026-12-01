"""Medians of bench.csv per case and configuration: wall time, peak RSS, GPU memory, calculation time, solver time,
speed-up against the normal CPU sweep (cpu) and against the OpenMP CPU copy (cpu_omp), and the scan difference from the
stored normal CPU sweep. Output: summary.csv and a table on the screen."""
import collections, csv, pathlib, statistics as st, sys

H = pathlib.Path(__file__).resolve().parent
NAME = sys.argv[1] if len(sys.argv) > 1 else "bench"     # bench or bench_fp32
rows = list(csv.DictReader((H / f"{NAME}.csv").open()))
print("rows", len(rows), "columns", list(rows[0]))
print("status", collections.Counter(r["status"] for r in rows))
G = collections.defaultdict(list)
for r in rows:
    G[(r["case"], r["cfg"])].append(r)
CFGS = [k for k in ("cpu", "cpu_omp", "cpu_stored", "cpu32_stored", "gpu32", "gpu16")
        if any(r["cfg"] == k for r in rows)]
BASES = [b for b in ("cpu", "cpu_omp", "cpu_stored", "cpu32_stored") if b in CFGS]
ok = [r for r in rows if r["status"] == "ok"]
nat = {r["case"]: int(r["natoms"]) for r in ok}
dim = {r["case"]: int(r["n"]) for r in ok if r["n"]}
dom = {r["case"]: int(r["domains"]) for r in ok if r["domains"]}
cases = sorted(nat, key=lambda c: -dim.get(c, 0))


def med(v, f):
    x = [float(r[f]) for r in v if r["status"] == "ok" and r[f] != ""]
    return st.median(x) if x else ""


out = []
for c in cases:
    for k in CFGS:
        v = G[(c, k)]
        o = dict(case=c, natoms=nat[c], n=dim.get(c, ""), domains=dom.get(c, ""), cfg=k,
                 runs_ok=sum(r["status"] == "ok" for r in v), runs=len(v))
        for f in ("wall_s", "peak_rss_mib", "gpu_peak_mib", "calc_s", "solver_s", "cached", "eps_LU_pct"):
            o[f] = med(v, f)
        walls = [float(r["wall_s"]) for r in v if r["status"] == "ok"]
        o["wall_min_s"], o["wall_max_s"] = (min(walls), max(walls)) if walls else ("", "")
        d = [float(r["maxrel_vs_cpu"]) for r in v if r["maxrel_vs_cpu"] != ""]
        o["maxrel_vs_cpu"] = max(d) if d else ""
        out.append(o)
for o in out:
    for base in BASES:
        b = next(x for x in out if x["case"] == o["case"] and x["cfg"] == base)
        o["speedup_vs_" + base] = round(b["wall_s"] / o["wall_s"], 3) if o["wall_s"] and b["wall_s"] else ""
with (H / f"summary{NAME[5:]}.csv").open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
for o in out:
    print(" | ".join(f"{k}={o[k]}" for k in o if o[k] != ""))
print("max scan difference from stored CPU sweep, all ok runs:", max(float(r["maxrel_vs_cpu"]) for r in ok))
for base in BASES:
    for k in CFGS:
        s = [o["speedup_vs_" + base] for o in out if o["cfg"] == k and o["speedup_vs_" + base] != ""]
        print(k, "speed-up vs", base, min(s), "to", max(s))
