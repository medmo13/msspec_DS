"""Plots of method comparisons from methods_benchmark.csv (top-10 Bayesian clusters and all cases)."""
import csv, pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "methods_benchmark.csv")))
METHODS = ["Watson series order 3", "I_REN G_n order 3", "atom sweep order 6", "domain sweep order 2",
           "domain sweep order 3", "domain sweep adaptive", "streamed GMRES"]
SHORT = ["Watson o3", "I_REN o3", "atom sweep o6", "domain o2", "domain o3", "domain adaptive", "GMRES"]
COL = ["#d62728", "#ff7f0e", "#9467bd", "#1f77b4", "#2ca02c", "#17becf", "#8c564b"]

def ok(r):
    return r["method"] != "LU" and r["note"] != "fallback to LU" and r["max_pointwise"] not in ("", None)

def bo_clusters():
    seen = []
    for r in rows:
        if r["case"].startswith("BO") and r["case"] not in seen: seen.append(r["case"])
    return seen

# Figure 1: max pointwise error, top-10 clusters, log scale
cases = bo_clusters()
fig, ax = plt.subplots(figsize=(12, 5.5))
w = 0.11
for k, (m, s, c) in enumerate(zip(METHODS, SHORT, COL)):
    xs, ys = [], []
    for i, case in enumerate(cases):
        r = next((r for r in rows if r["case"] == case and r["method"] == m and ok(r)), None)
        if r is not None and float(r["max_pointwise"]) > 0:
            xs.append(i + (k - 3) * w); ys.append(float(r["max_pointwise"]))
    ax.bar(xs, ys, width=w, color=c, label=s)
ax.set_yscale("log"); ax.axhline(0.1, color="k", ls="--", lw=1)
ax.text(len(cases) - 0.5, 0.11, "10% PED target", ha="right", va="bottom", fontsize=9)
ax.set_xticks(range(len(cases)))
ax.set_xticklabels([c.replace("_", "\n") for c in cases], fontsize=8)
ax.set_ylabel("max pointwise error vs LU (log)")
ax.set_title("Series methods vs LU on top-10 Bayesian clusters (6 planes)")
ax.legend(ncol=4, fontsize=8); ax.grid(axis="y", alpha=0.3)
fig.tight_layout(); fig.savefig(HERE / "plots" / "top10_error.png", dpi=130)

# Figure 2: wall time and peak memory vs LU, top-10 clusters
fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 5))
lu = {r["case"]: r for r in rows if r["method"] == "LU"}
labels = [c.replace("BO", "").replace("_", " ") for c in cases]
x = np.arange(len(cases))
for k, (m, s, c) in enumerate(zip(METHODS, SHORT, COL)):
    t, mem = [], []
    for case in cases:
        r = next((r for r in rows if r["case"] == case and r["method"] == m and ok(r)), None)
        t.append(float(r["wall_s"]) if r else np.nan); mem.append(float(r["peak_rss_mib"]) if r else np.nan)
    a1.plot(x, t, "o-", color=c, label=s, ms=4); a2.plot(x, mem, "o-", color=c, label=s, ms=4)
lt = [float(lu[c]["wall_s"]) for c in cases]; lm = [float(lu[c]["peak_rss_mib"]) for c in cases]
a1.plot(x, lt, "k--s", label="LU (reference)", ms=5); a2.plot(x, lm, "k--s", label="LU (reference)", ms=5)
for a, yl in ((a1, "wall time (s)"), (a2, "peak RSS (MiB)")):
    a.set_xticks(x); a.set_xticklabels(labels, rotation=45, ha="right", fontsize=8); a.set_ylabel(yl)
    a.grid(alpha=0.3); a.set_yscale("log")
a1.set_title("Wall time (fallback-to-LU runs still show the time spent)"); a2.set_title("Peak memory")
a2.legend(fontsize=7, ncol=2)
fig.tight_layout(); fig.savefig(HERE / "plots" / "top10_time_memory.png", dpi=130)

# Figure 3: all cases, error of the best series method per case (domain o3 and domain o2)
allc = list(dict.fromkeys(r["case"] for r in rows))
fig, ax = plt.subplots(figsize=(13, 5))
for k, (m, s, c) in enumerate(zip(METHODS[3:5], SHORT[3:5], COL[3:5])):
    ys = []
    for case in allc:
        r = next((r for r in rows if r["case"] == case and r["method"] == m and ok(r)), None)
        ys.append(float(r["max_pointwise"]) if r and float(r["max_pointwise"]) > 0 else np.nan)
    ax.plot(range(len(allc)), ys, "o", color=c, label=s, ms=6)
ax.set_yscale("log"); ax.axhline(0.1, color="k", ls="--", lw=1)
ax.set_xticks(range(len(allc))); ax.set_xticklabels(allc, rotation=60, ha="right", fontsize=7)
ax.set_ylabel("max pointwise error vs LU (log)"); ax.set_title("Domain sweep error on all 29 benchmark cases")
ax.legend(); ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(HERE / "plots" / "all_cases_domain_error.png", dpi=130)
print("saved")
