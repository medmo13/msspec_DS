"""S60 analysis: tables (LaTeX), numbers.tex (macros), and F4 house-style theta scans for every case.

Inputs: results.csv (run_study.py), rho.csv (run_rho.py). Method names are taken from the data file.
Outputs (article/cpc_domain_sweep/): tables/*.tex, numbers.tex, figures/F4_*.pdf|png, figures/SI_theta/*.png.
eps: rel_L2_pct is already in % (compare() returns %). A run counts as failed when status != ok or eps is not finite.
Usage: python analysis.py [--plots]
"""
import csv, math, pathlib, re, sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ART = HERE.parent / "cpc_domain_sweep"
POOL = HERE.parents[1] / "diverse_pool_50"
TAB, FIG = ART / "tables", ART / "figures"
for d in (TAB, FIG, FIG / "SI_theta"): d.mkdir(parents=True, exist_ok=True)

res = list(csv.DictReader((HERE / "results.csv").open()))
print("results.csv columns:", list(res[0].keys()))
rho = {r["id"]: r for r in csv.DictReader((HERE / "rho.csv").open())} if (HERE / "rho.csv").exists() else {}
print("rho.csv rows:", len(rho))
# rho(M) of the iteration matrix (weight 0.8, default domains, no overlap), computed for the hard cases (ext/run_rhoM.py)
rhoM = {r["id"]: float(r["rho_M"]) for r in csv.DictReader((HERE / "ext" / "rhoM.csv").open())
        if (r["g"], r["overlap"], r["omega"]) == ("0", "0", "0.8")}
METHODS = list(dict.fromkeys(r["method"] for r in res))
SE = [m for m in METHODS if m.startswith("exp")]
SW = [m for m in METHODS if m.startswith("sweep")]
R = {(r["id"], r["method"]): r for r in res}
CASES = list(dict.fromkeys(r["id"] for r in res))
CASES = [c for c in CASES if all((c, m) in R for m in METHODS)]  # complete cases only
print("complete cases:", len(CASES), "methods:", METHODS)
INFO = {c: R[(c, "LU")] for c in CASES}


def eps(c, m):
    r = R[(c, m)]
    try: v = float(r["rel_L2_pct"])
    except ValueError: return math.inf
    return v if r["status"] == "ok" and math.isfinite(v) else math.inf


def rhoK(c):
    try: return float(rho[c]["rho_K"])
    except (KeyError, ValueError): return math.nan


def label(m):
    return {"LU": "LU"}.get(m, m.replace("exp", "SE ").replace("sweep", "sweep "))


def mat_of(c):
    t = INFO[c]["material"].split("_")
    m = t[6] if t[0] == "r" and len(t) > 6 and t[4] == "ke" else t[0]  # BO ids: r_N_s_N_ke_E_<mat>_...
    return re.sub(r"(\d+)", r"$_{\1}$", m)  # chemical subscripts (LaTeX and matplotlib mathtext)


def sci(v, p=3):
    """Number for LaTeX: plain below 1e4, else a$\\times10^{n}$."""
    if not math.isfinite(v): return r"$\infty$"
    if 1e3 <= abs(v) < 1e4: return f"{float(f'{v:.{p}g}'):.0f}"  # .3g alone gives 7.89e+03
    if abs(v) < 1e4: return f"{v:.{p}g}"
    e = int(math.floor(math.log10(abs(v)))); return f"${v / 10**e:.{p-1}f}\\times10^{{{e}}}$"


# ---- numbers ---------------------------------------------------------------------------------------------------------
N = {}
def put(k, v, fmt="{:.3g}"):
    N[k] = v if isinstance(v, str) else (sci(v) if fmt == "{:.3g}" else fmt.format(v))


put("NCases", len(CASES), "{:d}")
put("NPool", sum(INFO[c]["set"] == "pool50" for c in CASES), "{:d}")
put("NPhundred", sum(INFO[c]["set"] == "p100" for c in CASES), "{:d}")
put("NMaterials", len({mat_of(c) for c in CASES}), "{:d}")
ke = [float(INFO[c]["ke_eV"]) for c in CASES]; nat = [int(float(INFO[c]["natoms"])) for c in CASES]
put("EMin", min(ke), "{:.0f}"); put("EMax", max(ke), "{:.0f}")
put("NatMin", min(nat), "{:d}"); put("NatMax", max(nat), "{:d}")
rk = [rhoK(c) for c in CASES]
put("NRho", sum(math.isfinite(x) for x in rk), "{:d}")
put("NRhoAbove", sum(x > 1 for x in rk if math.isfinite(x)), "{:d}")
put("RhoMin", np.nanmin(rk), "{:.2f}"); put("RhoMax", np.nanmax(rk), "{:.1f}")
CLS = {"lo": [c for c in CASES if rhoK(c) <= 1], "hi": [c for c in CASES if rhoK(c) > 1]}


def stats(cs, m):
    e = np.array([eps(c, m) for c in cs])
    fin = e[np.isfinite(e)]
    return dict(n=len(e), med=float(np.median(e)) if len(e) else math.nan, max=float(e.max()) if len(e) else math.nan,
                p90=float(np.percentile(e, 90)) if len(e) else math.nan,
                le1=int((e <= 1).sum()), le5=int((e <= 5).sum()), le10=int((e <= 10).sum()), nonfin=int((~np.isfinite(e)).sum()))


def fmt(v):
    return r"$\infty$" if not math.isfinite(v) else (f"{v:.2g}" if v < 1 else sci(v))


def mname(m): return re.sub(r"\D", "", m)
for m in SE + SW:
    s = stats(CASES, m); k = ("SE" if m in SE else "Sw") + "o" + "abcdefghij"[int(mname(m))]
    put(k + "Med", s["med"]); put(k + "Max", s["max"]); put(k + "LeTen", s["le10"], "{:d}"); put(k + "LeFive", s["le5"], "{:d}")
    put(k + "LeOne", s["le1"], "{:d}"); put(k + "Nonfin", s["nonfin"], "{:d}")
    for cl in CLS:
        s2 = stats(CLS[cl], m); put(k + "Med" + cl.capitalize(), s2["med"]); put(k + "Max" + cl.capitalize(), s2["max"])
put("NLo", len(CLS["lo"]), "{:d}"); put("NHi", len(CLS["hi"]), "{:d}")

# T2: accuracy per method and rho class.
with (TAB / "T2_accuracy.tex").open("w") as f:
    f.write("\\begin{table}[t]\n\\centering\n\\caption{Error $\\varepsilon$ (\\%) of each method against LU over the "
            f"{len(CASES)} cases, split by $\\rho(\\mathbf K)$. Med: median; $\\le$10: number of cases with $\\varepsilon\\le10$\\%; "
            "n.f.: non-finite runs (counted as $\\infty$ in the median and maximum).}\n\\label{tab:accuracy}\n\\footnotesize\\setlength{\\tabcolsep}{4pt}\\smallskip\n"
            "\\begin{tabular}{l rrrr rrr rrr}\n\\toprule\n"
            f" & \\multicolumn{{4}}{{c}}{{all ({len(CASES)})}} & \\multicolumn{{3}}{{c}}{{$\\rho\\le1$ ({len(CLS['lo'])})}} & "
            f"\\multicolumn{{3}}{{c}}{{$\\rho>1$ ({len(CLS['hi'])})}}\\\\\n"
            "\\cmidrule(lr){2-5}\\cmidrule(lr){6-8}\\cmidrule(lr){9-11}\n"
            "Method & Med & Max & $\\le$10 & n.f. & Med & Max & $\\le$10 & Med & Max & $\\le$10\\\\\n\\midrule\n")
    for m in SE + SW:
        a, lo, hi = stats(CASES, m), stats(CLS["lo"], m), stats(CLS["hi"], m)
        f.write(f"{label(m)} & {fmt(a['med'])} & {fmt(a['max'])} & {a['le10']} & {a['nonfin']} & {fmt(lo['med'])} & "
                f"{fmt(lo['max'])} & {lo['le10']} & {fmt(hi['med'])} & {fmt(hi['max'])} & {hi['le10']}\\\\\n")
        if m == SE[-1]: f.write("\\midrule\n")
    f.write("\\bottomrule\n\\end{tabular}\n\\end{table}\n")

# Pendry R per method (median, max).
with (TAB / "T3_pendry.tex").open("w") as f:
    f.write("\\begin{table}[t]\n\\centering\n\\caption{Pendry $R$ ($\\theta$ form, SM Section~\\ref{S-sec:R}) of each method against LU. "
            "Non-finite runs are left out and counted.}\n\\label{tab:pendry}\n\\footnotesize\\setlength{\\tabcolsep}{4pt}\\smallskip\n\\begin{tabular}{l rrr r}\n\\toprule\n"
            "Method & median & 90th pct. & max & left out\\\\\n\\midrule\n")
    for m in SE + SW:
        v = np.array([float(R[(c, m)]["pendry_R"]) for c in CASES if math.isfinite(eps(c, m)) and R[(c, m)]["pendry_R"]])
        f.write(f"{label(m)} & {v.mean()*0 + np.median(v):.3f} & {np.percentile(v, 90):.3f} & {v.max():.3f} & {len(CASES)-len(v)}\\\\\n")
        if m == SE[-1]: f.write("\\midrule\n")
        k = ("SE" if m in SE else "Sw") + "o" + "abcdefghij"[int(mname(m))]
        put(k + "RMed", float(np.median(v)), "{:.3f}")
    f.write("\\bottomrule\n\\end{tabular}\n\\end{table}\n")

# Observed contraction of the sweep: q = (eps6/eps4)^(1/2), an estimate of rho(M) seen on the cross section.
q = {}
if "sweep4" in SW and "sweep6" in SW:
    for c in CASES:
        e4, e6 = eps(c, "sweep4"), eps(c, "sweep6")
        if math.isfinite(e4) and math.isfinite(e6) and e4 > 0 and e6 > 0: q[c] = (e6 / e4) ** 0.5
    qv = np.array(list(q.values()))
    put("QMed", float(np.median(qv)), "{:.2f}"); put("QMax", float(qv.max()), "{:.2f}")
    put("QBelowOne", int((qv < 1).sum()), "{:d}"); put("NQ", len(qv), "{:d}")

# Wall time and memory (end to end).
def num(c, m, k):
    try: return float(R[(c, m)][k])
    except ValueError: return math.nan
with (TAB / "T4_cost.tex").open("w") as f:
    f.write("\\begin{table}[t]\n\\centering\n\\caption{Wall time (s) and peak memory (MiB) over the test set. Last column: median over the clusters of the "
            "wall time relative to LU.}\n\\label{tab:cost}\n\\footnotesize\\setlength{\\tabcolsep}{4pt}\\smallskip\n\\begin{tabular}{l rrr rr r}\n\\toprule\n"
            " & \\multicolumn{3}{c}{wall (s)} & \\multicolumn{2}{c}{peak memory (MiB)} & \\\\\n\\cmidrule(lr){2-4}\\cmidrule(lr){5-6}\n"
            "Method & median & max & sum & median & max & median ratio to LU\\\\\n\\midrule\n")
    for m in METHODS:
        w = np.array([num(c, m, "wall_s") for c in CASES]); r_ = np.array([num(c, m, "peak_rss_mib") for c in CASES])
        rat = np.array([num(c, m, "wall_s") / num(c, "LU", "wall_s") for c in CASES])
        f.write(f"{label(m)} & {np.nanmedian(w):.3g} & {np.nanmax(w):.3g} & {np.nansum(w):.0f} & {np.nanmedian(r_):.0f} & "
                f"{np.nanmax(r_):.0f} & {np.nanmedian(rat):.2f}\\\\\n")
        k = "LU" if m == "LU" else ("SE" if m in SE else "Sw") + "o" + "abcdefghij"[int(mname(m))]
        put(k + "WallMed", float(np.nanmedian(w))); put(k + "WallMax", float(np.nanmax(w)))
        put(k + "RssMax", float(np.nanmax(r_)), "{:.0f}"); put(k + "RssMed", float(np.nanmedian(r_)), "{:.0f}")
        put(k + "RatioMed", float(np.nanmedian(rat)), "{:.2f}")
        if m in ("LU", SW[-1]): f.write("\\midrule\n")
    f.write("\\bottomrule\n\\end{tabular}\n\\end{table}\n")

# Cost against size: the five largest clusters.
big = sorted(CASES, key=lambda c: -int(float(INFO[c]["natoms"])))[:6]
with (TAB / "T5_largest.tex").open("w") as f:
    f.write("\\begin{table}[t]\n\\centering\n\\caption{Wall time (s), peak memory (MiB) and error $\\varepsilon$ (\\%) for the six largest clusters.}\n\\label{tab:largest}\n\\footnotesize\\setlength{\\tabcolsep}{4pt}\\smallskip\n"
            "\\begin{tabular}{l r rr rrr rrr}\n\\toprule\n"
            " & & \\multicolumn{2}{c}{LU} & \\multicolumn{3}{c}{SE 3} & \\multicolumn{3}{c}{sweep 3}\\\\\n"
            "\\cmidrule(lr){3-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}\n"
            "Case & $N_{\\mathrm{at}}$ & s & MiB & s & MiB & $\\varepsilon$ & s & MiB & $\\varepsilon$\\\\\n\\midrule\n")
    for c in big:
        i = INFO[c]
        f.write(f"{mat_of(c)} {float(i['ke_eV']):.0f} eV & {int(float(i['natoms']))} & {num(c,'LU','wall_s'):.3g} & "
                f"{num(c,'LU','peak_rss_mib'):.0f} & {num(c,'exp3','wall_s'):.3g} & {num(c,'exp3','peak_rss_mib'):.0f} & "
                f"{fmt(eps(c,'exp3'))} & {num(c,'sweep3','wall_s'):.3g} & {num(c,'sweep3','peak_rss_mib'):.0f} & {fmt(eps(c,'sweep3'))}\\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n\\end{table}\n")

# Worst cases of sweep 3.
worst = sorted(CASES, key=lambda c: -eps(c, "sweep3"))[:8]
with (TAB / "T6_worst.tex").open("w") as f:
    f.write("\\begin{table}[t]\n\\centering\n\\caption{Error $\\varepsilon$ (\\%) for the eight clusters with the largest error after three passes.}\n\\label{tab:worst}\n\\scriptsize\\setlength{\\tabcolsep}{3pt}\\smallskip\n"
            "\\begin{tabular}{l rrrr " + "r" * len(SW) + " r}\n\\toprule\n"
            "Case & $E_{\\mathrm k}$ (eV) & $N_{\\mathrm{at}}$ & $\\rho(\\mathbf K)$ & $\\rho(\\mathbf M)$ & " +
            " & ".join(label(m) for m in SW) + " & SE 3\\\\\n\\midrule\n")
    for c in worst:
        i = INFO[c]
        f.write(f"{mat_of(c)} & {float(i['ke_eV']):.0f} & {int(float(i['natoms']))} & {rhoK(c):.2f} & {rhoM[c]:.3g} & " +
                " & ".join(fmt(eps(c, m)) for m in SW) + f" & {fmt(eps(c,'exp3'))}\\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n\\end{table}\n")
assert all(c in rhoM for c in worst)
above = sorted((c for c in worst if rhoM[c] >= 1), key=lambda c: -rhoM[c])
put("NRhoMAbove", len(above), "{:d}")
put("RhoMAboveCases", ", ".join(f"{mat_of(c)} at {float(INFO[c]['ke_eV']):.0f}~eV ({rhoM[c]:.3g})" for c in above))
put("NRhoMBelow", len(worst) - len(above), "{:d}")
put("RhoMBelowMin", min(rhoM[c] for c in worst if rhoM[c] < 1), "{:.2f}")
put("RhoMBelowMax", max(rhoM[c] for c in worst if rhoM[c] < 1), "{:.2f}")
put("NWorstBelowTen", sum(rhoM[c] < 1 and eps(c, "sweep6") <= 10 for c in worst), "{:d}")
put("WorstSwoc", eps(worst[0], "sweep3")); put("WorstSwocCase", f"{mat_of(worst[0])} at {float(INFO[worst[0]]['ke_eV']):.0f}~eV")

# Error falls with sweep order: count cases where eps decreases monotonically from order 1 to the last order.
mono = sum(all(eps(c, a) >= eps(c, b) for a, b in zip(SW, SW[1:])) for c in CASES)
put("NMono", mono, "{:d}")
# SE: cases where SE 3 beats SE 1 (series improves with order).
put("NSEImproves", sum(eps(c, "exp3") < eps(c, "exp1") for c in CASES), "{:d}")
put("NSweepBeatsSE", sum(eps(c, "sweep3") < eps(c, "exp3") for c in CASES), "{:d}")
# Extra numbers for the Results text.
if q:
    qa = sorted((c for c in q if q[c] >= 1), key=lambda c: -q[c])
    put("NQAboveOne", len(qa), "{:d}")
    put("QAboveOneCases", ", ".join(f"{mat_of(c)} at {float(INFO[c]['ke_eV']):.0f}~eV" for c in qa))
    put("QRhoCorr", float(np.corrcoef(np.log([rhoK(c) for c in q]), np.log(list(q.values())))[0, 1]), "{:.2f}")
hi = [c for c in CASES if rhoK(c) > 1]
put("NHiSwogLeTen", sum(eps(c, "sweep6") <= 10 for c in hi), "{:d}")
put("NHiSEodLeTen", sum(eps(c, "exp3") <= 10 for c in hi), "{:d}")
big = max(CASES, key=lambda c: num(c, "LU", "wall_s"))
put("BigCase", f"{mat_of(big)} at {float(INFO[big]['ke_eV']):.0f}~eV ({int(float(INFO[big]['natoms']))} atoms)")
put("BigTimeRatio", num(big, "LU", "wall_s") / num(big, "sweep3", "wall_s"), "{:.1f}")
put("BigMemRatio", num(big, "LU", "peak_rss_mib") / num(big, "sweep3", "peak_rss_mib"), "{:.1f}")
put("NLUSlower", sum(num(c, "LU", "wall_s") > num(c, "sweep3", "wall_s") for c in CASES), "{:d}")

# Per-case SI table.
with (TAB / "S1_percase.tex").open("w") as f:
    f.write("\\begin{longtable}{l r r r " + "r" * (len(SE) + len(SW)) + "}\n\\caption{Error $\\varepsilon$ (\\%) per case and "
            "method against LU.}\\label{tab:S_percase}\\\\\n\\toprule\nCase & $E_{\\mathrm k}$ & $N_{\\mathrm{at}}$ & $\\rho(\\mathbf K)$ & "
            + " & ".join(label(m) for m in SE + SW) + "\\\\\n\\midrule\n\\endfirsthead\n\\toprule\n"
            "Case & $E_{\\mathrm k}$ & $N_{\\mathrm{at}}$ & $\\rho(\\mathbf K)$ & " + " & ".join(label(m) for m in SE + SW) + "\\\\\n\\midrule\n\\endhead\n")
    for c in sorted(CASES, key=rhoK):
        i = INFO[c]
        f.write(f"{mat_of(c)} & {float(i['ke_eV']):.0f} & {int(float(i['natoms']))} & {rhoK(c):.2f} & " +
                " & ".join(fmt(eps(c, m)) for m in SE + SW) + "\\\\\n")
    f.write("\\bottomrule\n\\end{longtable}\n")

# Set table (SI): materials, energies, sizes.
with (TAB / "S2_set.tex").open("w") as f:
    f.write("\\begin{longtable}{l l r r r l}\n\\caption{The S60 test set.}\\label{tab:S_set}\\\\\n\\toprule\n"
            "Set & Material & $E_{\\mathrm k}$ (eV) & $N_{\\mathrm{at}}$ & $\\rho(\\mathbf K)$ & damping\\\\\n\\midrule\n\\endfirsthead\n\\toprule\n"
            "Set & Material & $E_{\\mathrm k}$ (eV) & $N_{\\mathrm{at}}$ & $\\rho(\\mathbf K)$ & damping\\\\\n\\midrule\n\\endhead\n")
    for c in sorted(CASES, key=lambda c: (INFO[c]["set"], mat_of(c))):
        i = INFO[c]; deb = "Debye, averaged $t$" if (c in rho and rho[c]["idamp"] == "3") else "none"
        f.write(f"{'pool' if i['set']=='pool50' else 'P100'} & {mat_of(c)} & {float(i['ke_eV']):.1f} & "
                f"{int(float(i['natoms']))} & {rhoK(c):.2f} & {deb}\\\\\n")
    f.write("\\bottomrule\n\\end{longtable}\n")

with (ART / "numbers.tex").open("w") as f:
    f.write("% Generated by article/study/analysis.py. Do not edit.\n")
    for k, v in N.items():
        f.write(f"\\newcommand{{\\num{k}}}{{{v}}}\n")
print("numbers:", len(N)); [print(f"  {k} = {v}") for k, v in N.items()]

# ---- F4 theta scans --------------------------------------------------------------------------------------------------
if "--plots" in sys.argv:
    src = (POOL / "make_paper_cluster_theta.py").read_text().split("# F2.")[0]
    g = {}
    exec(compile(src.replace('HERE = pathlib.Path(__file__).resolve().parent', f'HERE = pathlib.Path("{POOL}")'), "house", "exec"), g)
    plt, STYLE, VIEWS, draw_view, group_colours, groups_for = (g[k] for k in
        ("plt", "STYLE", "VIEWS", "draw_view", "group_colours", "groups_for"))
    from ase.io import read

    def cluster(c):
        run = (HERE / "runs" / c / "LU" / "run.py").read_text()
        m = re.search(r"read\('([^']+)'", run)
        if m:
            a = read(m.group(1), format="extxyz"); ia = int(np.flatnonzero(a.arrays["is_absorber"])[0]); return a, ia
        f = sorted((HERE / "runs" / c / "LU" / "data").glob("*cluster.xyz"))[0]
        return read(str(f)), int(re.search(r"absorber=(\d+)", f.read_text().splitlines()[1]).group(1))

    def scan(c, m):
        a = np.loadtxt(sorted((HERE / "runs" / c / m / "data").rglob("*theta*.txt"))[0], comments="#")
        assert len(a) == 181, (c, m, len(a)); return a

    def theta_fig(c, out, meth=("LU", "exp1", "exp2", "exp3", "sweep1", "sweep2", "sweep3")):
        atoms, ia = cluster(c); cols = group_colours(atoms, groups_for(atoms, ia))
        fig = plt.figure(figsize=(9.6, 4.2))
        gs = fig.add_gridspec(1, 2, width_ratios=[1.9, 1], wspace=0.25, left=0.08, right=0.98, top=0.86, bottom=0.30)
        ax = fig.add_subplot(gs[0]); skipped = []
        for m in meth:
            if not math.isfinite(eps(c, m)): skipped.append(label(m)); continue
            a = scan(c, m); lab, col, ls, mk = STYLE[m.replace("sweep", "dom")]
            r = R[(c, m)]
            txt = lab if m == "LU" else f"{lab}: ε {float(r['rel_L2_pct']):.3g} %, R {float(r['pendry_R']):.3g}"
            ax.plot(a[:, 0], a[:, 3], color=col, ls=ls, lw=1.8 if m == "LU" else 1.2, marker=mk, markevery=15, ms=4, label=txt)
        ax.set_yscale("log"); ax.set_xlabel(r"$\theta$ (deg)"); ax.set_ylabel("cross section (arb. units, log)")
        ax.set_xlim(-90, 90); ax.grid(alpha=0.25, which="both")
        ax.legend(fontsize=7, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3)
        note = f"ρ(K) = {rhoK(c):.2f}" + (f". Not shown (non-finite): {', '.join(skipped)}" if skipped else "")
        ax.set_title(f"{mat_of(c)}, {float(INFO[c]['ke_eV']):g} eV: θ scan. {note}", fontsize=8.5)
        draw_view(fig.add_subplot(gs[1]), atoms, ia, VIEWS[0], cols, f"{len(atoms)} atoms, outward groups")
        fig.savefig(out.with_suffix(".png"), dpi=200)
        if out.parent == FIG: fig.savefig(out.with_suffix(".pdf"))
        plt.close(fig)

    for n, c in enumerate(CASES, 1):
        theta_fig(c, FIG / "SI_theta" / f"S_theta_{n:02d}")
        print(f"[{n}/{len(CASES)}] SI theta {c}", flush=True)
    with (TAB / "S_gallery.tex").open("w") as f:
        for n, c in enumerate(CASES, 1):
            f.write(f"\\begin{{figure}}[H]\\centering\\includegraphics[width=0.9\\textwidth]{{SI_theta/S_theta_{n:02d}.png}}\n"
                    f"\\caption{{Case {n}: {mat_of(c)}, {float(INFO[c]['ke_eV']):.1f}~eV, "
                    f"{int(float(INFO[c]['natoms']))} atoms, $\\rho(\\mathbf K)={rhoK(c):.2f}$.}}\n\\end{{figure}}\n")
            if n % 2 == 0: f.write("\\clearpage\n")
    # Representative cases: lowest rho, median, highest rho, and the worst sweep-3 case.
    srt = sorted([c for c in CASES if math.isfinite(rhoK(c))], key=rhoK)
    rep = list(dict.fromkeys([srt[0], srt[len(srt) // 2], srt[-1], worst[0]]))
    for k, c in enumerate(rep, 1):
        theta_fig(c, FIG / f"F4_theta_{k}"); print("F4", k, c)
    (FIG / "F4_cases.txt").write_text("\n".join(rep) + "\n")
