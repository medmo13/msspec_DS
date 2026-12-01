"""Plots: (1) 12 clusters, max pointwise PED error vs order (fixed 1-5, adaptive marked); (2) orders needed
at the 10% gate and at 5%; (3) 13 extra energies."""
import csv, re, pathlib
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = pathlib.Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "ped_cases_results.csv")))
orders = list(csv.DictReader(open(HERE / "ped_orders_results.csv")))
cases = []
for r in rows:
    if "@" not in r["case"] and r["case"] not in cases: cases.append(r["case"])
err = {}   # case -> {order: max_pointwise}
for r in rows:
    m = r["method"]
    if m.endswith("fixed order 1"): err.setdefault(r["case"], {})[1] = float(r["max_pointwise"])
    if m.endswith("fixed order 2"): err.setdefault(r["case"], {})[2] = float(r["max_pointwise"])
for r in orders: err.setdefault(r["case"], {})[int(r["order"])] = float(r["max_pointwise"])
ada = {r["case"]: (float(r["max_pointwise"]), max(int(x) for x in r["orders_checked"].split(",") if x)) for r in rows if "adaptive" in r["method"]}
short = lambda c: c.replace("_expansion", "")
fig, ax = plt.subplots(3, 4, figsize=(15, 9), sharey=True)
need10, need5 = {}, {}
for a, c in zip(ax.flat, cases):
    xs = sorted(err[c]); ys = [err[c][o] * 100 for o in xs]
    a.semilogy(xs, ys, "o-", c="#d62728", lw=2)
    a.plot([ada[c][1]], [ada[c][0] * 100], "*", c="k", ms=14, label="adaptive result")
    a.axhline(10, c="gray", ls=":"); a.set_ylim(0.1, 600); a.set_xticks([1, 2, 3, 4, 5])
    a.set_title(short(c), fontsize=9)
    need10[c] = next((o for o in xs if err[c][o] < 0.10), None); need5[c] = next((o for o in xs if err[c][o] < 0.05), None)
for a in ax[:, 0]: a.set_ylabel("max pointwise PED error (%)")
for a in ax[-1]: a.set_xlabel("order (operator passes)")
ax.flat[0].legend(fontsize=8)
fig.suptitle("Outward domain sweep on 12 clusters: fixed orders 1-5 (red); star = adaptive default; dotted = 10% gate")
fig.tight_layout(); fig.savefig(HERE / "figures" / "fig4_12clusters.png", dpi=120)
# summary bars
fig, a = plt.subplots(figsize=(11, 4))
x = np.arange(len(cases)); w = 0.38
a.bar(x - w / 2, [need10[c] or 6 for c in cases], w, label="fixed order needed for 10% gate", color="#1f77b4")
a.bar(x + w / 2, [ada[c][1] for c in cases], w, label="adaptive default (highest order checked)", color="#d62728")
a.axhline(3, c="k", ls="--", lw=1); a.set_xticks(x); a.set_xticklabels([short(c)[:16] for c in cases], rotation=55, ha="right", fontsize=8)
a.set_ylabel("orders"); a.legend(fontsize=8); a.set_title("Orders needed on 12 clusters (dashed: 3)")
fig.tight_layout(); fig.savefig(HERE / "figures" / "fig5_orders_needed.png", dpi=120)
print("need10:", need10); print("need5:", need5)
print("pass at order 3:", sum(1 for c in cases if err[c].get(3, 9) < 0.10), "of", len(cases))
print("pass at order 2:", sum(1 for c in cases if err[c].get(2, 9) < 0.10))
for c in cases: print(f"{c:26s}", {o: round(err[c][o] * 100, 1) for o in sorted(err[c])})
