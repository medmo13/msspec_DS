import csv, collections, pathlib, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
H = pathlib.Path(__file__).resolve().parent
rows = list(csv.DictReader(open(H / "methods_benchmark.csv")))
cases = []; by = collections.defaultdict(dict)
for r in rows:
    if r["case"] not in cases: cases.append(r["case"])
    by[r["case"]][r["method"]] = r
M = [("Watson series order 3", "#7f7f7f", "x"), ("I_REN G_n order 3", "#e67e22", "s"), ("atom sweep order 6", "#1f77b4", "^"),
     ("domain sweep order 2", "#f5a3a3", "o"), ("domain sweep order 3", "#d62728", "o"), ("domain sweep adaptive", "k", "*")]
x = np.arange(len(cases))
fig, ax = plt.subplots(3, 1, figsize=(13, 12), sharex=True)
for lab, c, mk in M:
    ys, xs = [], []
    for i, cs in enumerate(cases):
        r = by[cs].get(lab)
        if r and r["max_pointwise"]:
            ys.append(max(float(r["max_pointwise"]) * 100, 1e-3)); xs.append(i)
    ax[0].semilogy(xs, ys, mk, c=c, ms=9 if mk != "*" else 13, ls="", label=lab)
ax[0].axhline(10, c="gray", ls=":"); ax[0].set_ylabel("max pointwise PED error vs LU (%)"); ax[0].legend(fontsize=8, ncol=4)
ax[0].set_title("Accuracy (values under 0.001% drawn at 0.001%; missing marker = run failed)")
for lab, c, mk in M[2:]:
    ys, xs = [], []
    for i, cs in enumerate(cases):
        r = by[cs].get(lab)
        if r and r["max_pointwise"]: xs.append(i); ys.append(float(r["wall_s"]) / float(by[cs]["LU"]["wall_s"]))
    ax[1].semilogy(xs, ys, mk, c=c, ms=9 if mk != "*" else 13, ls="")
ax[1].axhline(1, c="gray", ls=":"); ax[1].set_ylabel("time / LU time (same case)"); ax[1].set_title("Speed (below the dotted line = faster than LU)")
for lab, c, mk in M:
    ys, xs = [], []
    for i, cs in enumerate(cases):
        r = by[cs].get(lab)
        if r and r["max_pointwise"]: xs.append(i); ys.append(float(r["peak_rss_mib"]) / float(by[cs]["LU"]["peak_rss_mib"]))
    ax[2].plot(xs, ys, mk, c=c, ms=9 if mk != "*" else 13, ls="")
ax[2].axhline(1, c="gray", ls=":"); ax[2].set_ylabel("peak memory / LU memory"); ax[2].set_title("Memory (below the dotted line = less than LU)")
ax[2].set_xticks(x); ax[2].set_xticklabels([f"{c}\n{by[c]['LU']['natoms']} at." for c in cases], rotation=60, ha="right", fontsize=8)
fig.tight_layout(); fig.savefig(H / "figures" / "fig6_methods_benchmark.png", dpi=110)
print("ok")
