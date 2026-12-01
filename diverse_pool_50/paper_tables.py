"""Paper tables T1-T5 and the SI tie-sensitivity table for the outward domain sweep article.
Serves claims 1-4: accuracy by method and rho class (T2), matched spectra (T3), failures (T4), end-to-end cost (T5).
Time and memory are end-to-end wall_s and peak_rss_mib only; calc_s is not used.
Sources: timing_results.csv (LU, exp), timing_results_ties.csv (sweep), timing_results_legacy.csv (SI),
metrics.csv (eps, R; its dom1-3 rows are the sweep, renamed to sweep1-3 here), pool_rho_ped.csv (rho),
pool_eigs_results.csv (exact rho(K), rho(M)), pool_50.csv (source, ke only).
Output: article/arxiv_domain_sweep/tables/."""
import csv, pathlib, statistics as st

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent / "article" / "arxiv_domain_sweep" / "tables"
OUT.mkdir(parents=True, exist_ok=True)
RHO_ROWS = list(csv.DictReader((HERE / "pool_rho_ped.csv").open()))
RHO = {r["id"]: float(r["rho_ped"]) for r in RHO_ROWS}
NAT = {r["id"]: int(r["natoms"]) for r in RHO_ROWS}
POOL = list(csv.DictReader((HERE / "pool_50.csv").open()))
ORDER = ["LU", "exp1", "exp2", "exp3", "sweep1", "sweep2", "sweep3"]


def load(path):
    out = {}
    for r in csv.DictReader(path.open()):
        out[(r["id"], r["method"])] = r
    return out


def status_of(r):
    # A diverged series can return a huge finite value (e.g. AgTiF 96 eV, 3e35); count it as non-finite.
    if r["status"] == "ok" and float(r["rel_L2_pct"]) >= 1e10:
        return "NONFINITE"
    return r["status"]


def load_metrics():
    # Exp and sweep rows both come from the timing files (default tie rule), so T2-T4 and numbers.tex agree.
    out = {}
    for k, r in TIME.items():
        if k[1].startswith("exp") or k[1].startswith("sweep"):
            out[k] = {"id": r["id"], "status": status_of(r), "eps_rel_pct": r["rel_L2_pct"], "pendry_R": r["pendry_R"]}
    return out


TIME = {**load(HERE / "timing_results.csv"), **load(HERE / "timing_results_ties.csv")}
TIES = load(HERE / "timing_results_ties.csv")
MET = load_metrics()
ids = sorted({k[0] for k in TIME})
rho_class = lambda i: "rho<=1" if RHO[i] <= 1 else "rho>1"


def fmt(x, nd=2):
    return f"{x:.{nd}f}"


def table(name, caption, header, body):
    lines = [r"\begin{table}[ht]", r"\centering", rf"\caption{{{caption}}}", rf"\label{{tab:{name}}}",
             r"\begin{tabular}{" + "l" + "r" * (len(header) - 1) + "}", r"\toprule",
             " & ".join(header) + r" \\", r"\midrule"]
    lines += [" & ".join(r) + r" \\" for r in body]
    lines += [r"\bottomrule", r"\end{tabular}", r"\end{table}", ""]
    (OUT / f"{name}.tex").write_text("\n".join(lines))
    print(f"wrote {name}.tex ({len(body)} rows)")


# T1. Pool description
def t1():
    src = [r["source"] for r in POOL]
    ke = [float(r["ke_eV"]) for r in POOL]
    n_other = len(src) - src.count("BO") - src.count("prod3000")
    body = [
        ["samples", str(len(RHO))],
        ["from BO / curated / random pool", f"{src.count('BO')} / {src.count('prod3000')} / {n_other}"],
        ["kinetic energy (eV)", f"{min(ke):.1f} to {max(ke):.1f}"],
        ["atoms", f"{min(NAT.values())} to {max(NAT.values())}"],
        ["rho(K), matched PED kernel", f"{min(RHO.values()):.3f} to {max(RHO.values()):.2f}"],
        ["samples with rho<=1 / rho>1", f"{sum(v <= 1 for v in RHO.values())} / {sum(v > 1 for v in RHO.values())}"],
    ]
    table("T1", "Pool of 50 samples used in the accuracy and cost tests.", ["Property", "Value"], body)


# T2. Accuracy by method and rho class (median, count within 10 %, non-finite count)
def t2():
    body = []
    for m in ORDER:
        if m == "LU":
            continue
        for cls in ("rho<=1", "rho>1", "all"):
            sel = [i for i in ids if (cls == "all" or rho_class(i) == cls) and (i, m) in MET]
            eps = [float(MET[(i, m)]["eps_rel_pct"]) for i in sel if MET[(i, m)]["status"] == "ok"]
            nonf = sum(MET[(i, m)]["status"] != "ok" for i in sel)
            if not eps:
                continue
            within = sum(e <= 10 for e in eps)
            body.append([m, cls, str(len(sel)), fmt(st.median(eps)), f"{within}/{len(sel)}", str(nonf)])
    table("T2", "Accuracy of the cross section against LU by method and rho class. eps is the relative L2 error on the theta scan (%). Non-finite means the series diverged.",
          ["Method", "Class", "n", "median eps (%)", "eps<=10 %", "non-finite"], body)


# T3. Matched spectra: exact rho(K), rho(M) at omega 0.8 and 1.0
def t3():
    by = {}
    for r in csv.DictReader((HERE / "pool_eigs_results.csv").open()):
        by.setdefault(r["id"], {})[r["tag"]] = r
    body = []
    for i in sorted(by, key=lambda x: NAT.get(x, 0)):
        d = by[i]
        if not all(d.get(t, {}).get("status") == "ok" for t in ("K", "M_w0.8", "M_w1.0")):
            continue
        body.append([i, str(NAT[i]), fmt(float(d["K"]["rho"]), 3),
                     fmt(float(d["M_w0.8"]["rho"]), 3), fmt(float(d["M_w1.0"]["rho"]), 3)])
    table("T3", "Exact spectral radius of the EIG kernel K and of the sweep matrix M (omega = 0.8 and 1.0), for the samples with complete eig coverage.",
          ["Sample", "atoms", "rho(K)", "rho(M), omega 0.8", "rho(M), omega 1.0"], body)


# T4. Failures of the order-3 sweep (eps above 10 %)
def t4():
    body = []
    for i in ids:
        r = MET.get((i, "sweep3"))
        if not r or r["status"] != "ok" or float(r["eps_rel_pct"]) <= 10:
            continue
        body.append([i.split("_")[0], f"{float(TIME[(i, 'sweep3')]['ke_eV']):.1f}", str(NAT[i]), fmt(RHO[i], 2),
                     fmt(float(r["eps_rel_pct"]), 1), fmt(float(r["pendry_R"]), 3)])
    body.sort(key=lambda b: -float(b[4]))
    table("T4", "Samples where the order-3 domain sweep has eps above 10 % (limits).",
          ["Material", "E (eV)", "atoms", "rho", "eps (%)", "R"], body)


# T5. End-to-end wall time and peak RSS by method and rho class
def t5():
    body = []
    for m in ORDER:
        for cls in ("rho<=1", "rho>1", "all"):
            sel = [i for i in ids if (cls == "all" or rho_class(i) == cls) and (i, m) in TIME]
            w = [float(TIME[(i, m)]["wall_s"]) for i in sel if TIME[(i, m)]["wall_s"]]
            mem = [float(TIME[(i, m)]["peak_rss_mib"]) for i in sel if TIME[(i, m)]["peak_rss_mib"]]
            if not w:
                continue
            body.append([m, cls, str(len(w)), fmt(st.median(w)), fmt(max(w)), f"{st.median(mem):.0f}", f"{max(mem):.0f}"])
    table("T5", "End-to-end wall time (s) and peak resident memory (MiB) of each run, median and maximum.",
          ["Method", "Class", "n", "median wall (s)", "max wall (s)", "median RSS (MiB)", "max RSS (MiB)"], body)


# SI. Tie-rule sensitivity, order 3: new default (timing_results_ties.csv) against legacy ties
def si_ties():
    leg = load(HERE / "timing_results_legacy.csv")
    body = []
    for cls in ("rho<=1", "rho>1", "all"):
        sel = [i for i in ids if (cls == "all" or rho_class(i) == cls) and (i, "sweep3") in TIME and (i, "sweep3") in leg]
        new = [float(TIME[(i, "sweep3")]["rel_L2_pct"]) for i in sel if TIME[(i, "sweep3")]["rel_L2_pct"]]
        old = [float(leg[(i, "sweep3")]["rel_L2_pct"]) for i in sel if leg[(i, "sweep3")]["rel_L2_pct"]]
        if not new or not old:
            continue
        body.append([cls, str(len(new)), fmt(st.median(new)), fmt(st.median(old)),
                     f"{sum(e <= 10 for e in new)}/{len(new)}", f"{sum(e <= 10 for e in old)}/{len(old)}"])
    table("S_ties", "Sensitivity of the order-3 sweep to the group tie rule. Default (new) against legacy tie rule. eps in %.",
          ["Class", "n", "median new (%)", "median legacy (%)", "new <=10 %", "legacy <=10 %"], body)


if __name__ == "__main__":
    t1(); t2(); t3(); t4(); t5(); si_ties()
