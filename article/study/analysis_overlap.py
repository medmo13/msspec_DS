"""Overlapping domains and adaptive weight: tables and macros for the article.

Inputs: results.csv (LU and plain sweep on S60), ext_runs.csv (overlap and adaptive), ext/rhoM.csv (spectral radius of
the iteration matrix, weight 0.8, default domain size), bench/bench_overlap.csv (end-to-end time and memory, 3 repeats).
Outputs (../cpc_domain_sweep/): tables/T7_overlap_set.tex, T8_overlap_hard.tex, T9_overlap_cost.tex, numbers_overlap.tex."""
import csv, math, pathlib, re, statistics
import numpy as np

H = pathlib.Path(__file__).resolve().parent; ART = H.parent / "cpc_domain_sweep"; TAB = ART / "tables"
rd = lambda p: list(csv.DictReader((H / p).open()))
base, ext, rhom, bench = rd("results.csv"), rd("ext_runs.csv"), rd("ext/rhoM.csv"), rd("bench/bench_overlap.csv")
for n, t in (("results", base), ("ext_runs", ext), ("rhoM", rhom), ("bench", bench)):
    print(n, len(t), list(t[0]))
B = {(r["id"], r["method"]): r for r in base}
E = {(r["id"], r["omega"], r["overlap"], r["adaptive"], int(r["k"])): r for r in ext if r["g"] == "0"}
RM = {(r["id"], r["overlap"]): float(r["rho_M"]) for r in rhom if r["g"] == "0" and r["omega"] == "0.8"}
CASES = list(dict.fromkeys(r["id"] for r in base))
HARD = [x["id"] for x in rd("ext/kernels.csv")]


def val(r):
    if r["status"] != "ok" or not r["rel_L2_pct"]: return math.inf
    v = float(r["rel_L2_pct"]); return v if math.isfinite(v) else math.inf


# variant -> (label, getter(case, k))
VAR = {"plain": ("no overlap", lambda c, k: B[(c, f"sweep{k}")]),
       "adapt": ("no overlap, adaptive weight", lambda c, k: E[(c, "0.8", "0", "1", k)]),
       "ovA": ("overlap 16", lambda c, k: E[(c, "0.8", "16", "0", k)]),
       "ovB": ("overlap 32", lambda c, k: E[(c, "0.8", "32", "0", k)])}
KEY = {"plain": "Plain", "adapt": "Adapt", "ovA": "OvA", "ovB": "OvB"}
KW = {3: "c", 6: "f"}
N = {}


def up(v):
    """Upper bound with two digits, rounded up (for 'at most' statements)."""
    s = 10.0 ** (math.floor(math.log10(v)) - 1); return math.ceil(v / s) * s


def sci(v):
    if not math.isfinite(v): return r"$\infty$"
    if v == 0 or (1e-2 <= abs(v) < 1e3): return f"{v:.3g}" if abs(v) >= 1 else f"{v:.2g}"
    if 1e3 <= abs(v) < 1e4: return f"{float(f'{v:.3g}'):.0f}"
    e = int(math.floor(math.log10(abs(v)))); return f"${v / 10**e:.1f}\\times10^{{{e}}}$"


def mat(c):
    i = B[(c, "LU")]; t = i["material"].split("_")
    m = t[6] if t[0] == "r" and len(t) > 6 and t[4] == "ke" else t[0]
    return re.sub(r"(\d+)", r"$_{\1}$", m)


def name(c): return f"{mat(c)} {float(B[(c, 'LU')]['ke_eV']):.0f}~eV"


missing = [(c, v, k) for c in CASES for v in VAR for k in (3, 6)
           if not (v == "plain" or (c, "0.8", {"adapt": "0", "ovA": "16", "ovB": "32"}[v], "1" if v == "adapt" else "0", k) in E)]
assert not missing, missing[:5]
with (TAB / "T7_overlap_set.tex").open("w") as f:
    f.write("\\begin{table}[t]\n\\centering\n\\caption{Error $\\varepsilon$ (\\%) against LU over the " + str(len(CASES)) +
            " clusters for the sweep without overlap, with the adaptive weight, and with overlaps of 16 and 32 atoms per domain. "
            "$\\le$10: number of clusters with $\\varepsilon\\le10$\\%.}\n\\label{tab:overlapset}\n\\footnotesize\\setlength{\\tabcolsep}{4pt}\\smallskip\n"
            "\\begin{tabular}{l rrr rrr}\n\\toprule\n & \\multicolumn{3}{c}{3 passes} & \\multicolumn{3}{c}{6 passes}\\\\\n"
            "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\nVariant & median & max & $\\le$10 & median & max & $\\le$10\\\\\n\\midrule\n")
    for v, (lab, get) in VAR.items():
        row = [lab]
        for k in (3, 6):
            e = np.array([val(get(c, k)) for c in CASES])
            med, mx, le = float(np.median(e)), float(e.max()), int((e <= 10).sum())
            row += [sci(med), sci(mx), str(le)]
            for s, x in (("Med", sci(med)), ("Max", sci(mx)), ("LeTen", str(le))):
                N[f"{KEY[v]}{KW[k]}{s}"] = x
            print(f"{v:6s} k={k} median {med:.3g} max {mx:.3g} le10 {le}")
        f.write(" & ".join(row) + "\\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n\\end{table}\n")
# cases that get worse by more than one percentage point against the plain sweep
for v in ("adapt", "ovA", "ovB"):
    for k in (3, 6):
        w = [(c, val(VAR["plain"][1](c, k)), val(VAR[v][1](c, k))) for c in CASES]
        w = [x for x in w if x[2] > x[1] + 1]
        N[f"{KEY[v]}{KW[k]}NWorse"] = str(len(w))
        N[f"{KEY[v]}{KW[k]}WorseMax"] = sci(up(max(x[2] - x[1] for x in w)) if w else 0.0)
        print(v, k, "worse by >1 point:", [(c[:20], round(a, 2), round(b, 2)) for c, a, b in w])

with (TAB / "T8_overlap_hard.tex").open("w") as f:
    f.write("\\begin{table}[t]\n\\centering\n\\caption{The eight clusters with the largest three-pass error: number of atoms, domain size $g$, "
            "spectral radius $\\rho(\\mathbf M)$ of the iteration matrix for overlaps of 0, 16 and 32 atoms, and error $\\varepsilon$ (\\%) after six passes "
            "(0+a and 16+a: with the adaptive weight).}\n"
            "\\label{tab:overlaphard}\n\\scriptsize\\setlength{\\tabcolsep}{2.6pt}\\smallskip\n\\begin{tabular}{l rr rrr rrrrr}\n\\toprule\n"
            " & & & \\multicolumn{3}{c}{$\\rho(\\mathbf M)$} & \\multicolumn{5}{c}{$\\varepsilon$, 6 passes}\\\\\n\\cmidrule(lr){4-6}\\cmidrule(lr){7-11}\n"
            "Case & $N_{\\mathrm{at}}$ & $g$ & 0 & 16 & 32 & 0 & 0+a & 16 & 16+a & 32\\\\\n\\midrule\n")
    order = sorted(HARD, key=lambda c: -val(B[(c, "sweep3")]))
    fr = {}
    for c in order:
        n = int(float(B[(c, "LU")]["natoms"])); g = min(32, max(8, (n + 2) // 3)); fr[c] = min(1.0, (g + 32) / n)
        f.write(f"{name(c)} & {n} & {g} & " + " & ".join(sci(RM[(c, o)]) for o in ("0", "16", "32")) + " & " +
                " & ".join(sci(val(x)) for x in (VAR["plain"][1](c, 6), VAR["adapt"][1](c, 6), VAR["ovA"][1](c, 6), E[(c, "0.8", "16", "1", 6)], VAR["ovB"][1](c, 6))) + "\\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n\\end{table}\n")
N["RhoMOvAMax"] = sci(max(RM[(c, "16")] for c in HARD)); N["RhoMOvBMax"] = sci(max(RM[(c, "32")] for c in HARD))
N["NRhoMOvAAbove"] = str(sum(RM[(c, "16")] >= 1 for c in HARD)); N["NRhoMOvBAbove"] = str(sum(RM[(c, "32")] >= 1 for c in HARD))
N["FracBMin"] = f"{100 * min(fr.values()):.0f}"; N["FracBMax"] = f"{100 * max(fr.values()):.0f}"

# end-to-end time and memory (median of 3 runs)
W = {}
for r in bench:
    assert r["status"] == "ok"; W.setdefault((r["id"], r["method"]), []).append((float(r["wall_s"]), float(r["peak_rss_mib"])))
assert all(len(v) == 3 for v in W.values())
med = {k: (statistics.median(x[0] for x in v), statistics.median(x[1] for x in v)) for k, v in W.items()}
spread = max((max(x[0] for x in v) - min(x[0] for x in v)) / statistics.median(x[0] for x in v) for v in W.values())
N["BenchSpread"] = f"{100 * spread:.1f}"
M = [("LU", "LU"), ("sweep6_plain", "$m{=}0$, 6"), ("sweep6_ov16_adapt", "16+a, 6"), ("sweep3_ov32", "32, 3"), ("sweep6_ov32", "32, 6")]
with (TAB / "T9_overlap_cost.tex").open("w") as f:
    f.write("\\begin{table}[t]\n\\centering\n\\caption{Wall time (s) and peak memory (MiB) of complete calculations, median of three runs, for LU and for the sweep "
            "(column heads: shared atoms $m$ and number of passes; +a: adaptive weight).}\n\\label{tab:overlapcost}\n\\scriptsize\\setlength{\\tabcolsep}{3pt}\\smallskip\n\\begin{tabular}{l" + " rr" * len(M) + "}\n\\toprule\n"
            + " & " + " & ".join(f"\\multicolumn{{2}}{{c}}{{{l}}}" for _, l in M) + "\\\\\nCase" + " & s & MiB" * len(M) + "\\\\\n\\midrule\n")
    for c in sorted(HARD, key=lambda c: -val(B[(c, "sweep3")])):
        f.write(name(c) + " & " + " & ".join(f"{med[(c, m)][0]:.2f} & {med[(c, m)][1]:.0f}" for m, _ in M) + "\\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n\\end{table}\n")
for m, s in (("sweep6_plain", "Plain"), ("sweep6_ov16_adapt", "OvAAd"), ("sweep3_ov32", "OvBc"), ("sweep6_ov32", "OvBf")):
    tr = [med[(c, m)][0] / med[(c, "LU")][0] for c in HARD]; mr = [med[(c, m)][1] / med[(c, "LU")][1] for c in HARD]
    N[s + "TimeMin"] = f"{min(tr):.2f}"; N[s + "TimeMax"] = f"{max(tr):.2f}"; N[s + "MemMin"] = f"{min(mr):.2f}"; N[s + "MemMax"] = f"{max(mr):.2f}"
    N[s + "NFaster"] = str(sum(x < 1 for x in tr)); N[s + "NLessMem"] = str(sum(x < 1 for x in mr))
    print(m, "time/LU", [round(x, 2) for x in tr], "mem/LU", [round(x, 2) for x in mr])
e = [val(E[(c, "0.8", "16", "1", 6)]) for c in HARD]; N["OvAAdHardMax"] = sci(max(e)); N["OvAAdHardLeTen"] = str(sum(x <= 10 for x in e))
for v, s in (("ovA", "OvA"), ("ovB", "OvB")):
    e = [val(VAR[v][1](c, 6)) for c in HARD]; N[s + "HardMax"] = sci(max(e)); N[s + "HardLeTen"] = str(sum(x <= 10 for x in e))
N["BhardcMax"] = sci(max(val(VAR["ovB"][1](c, 3)) for c in HARD))
# agreement of the Fortran residual with an independent matrix-level reference; ARPACK against dense eigenvalues
ck = rd("ext/check_ext.csv")
d = max(abs(float(r["residual_fortran"]) - float(r["residual_python"])) / float(r["residual_python"]) for r in ck)
N["CheckN"] = str(len(ck)); N["CheckMax"] = sci(up(d))
dn = rd("ext/rho_check.csv")
d2 = max(abs(float(r["rho_M"]) - float(x["rho_fortran_eig"])) / float(x["rho_fortran_eig"]) for x in dn for r in rhom
         if r["id"] == x["id"] and r["g"] == "0" and r["overlap"] == "0" and r["omega"] == x["omega"])
N["DenseN"] = str(len(dn)); N["DenseMax"] = sci(up(d2))
la = next(c for c in HARD if c.startswith("r_"))
N["LaOvAf"] = sci(val(VAR["ovA"][1](la, 6))); N["LaOvARho"] = sci(RM[(la, "16")])
# largest matrix order of the eight clusters (the exported matrix holds one integer and n*n complex doubles)
N["OvNmax"] = str(max(math.isqrt((int(r["bytes"]) - 4) // 16) for r in rd("ext/kernels.csv")))
with (ART / "numbers_overlap.tex").open("w") as f:
    f.write("% Generated by article/study/analysis_overlap.py. Do not edit.\n")
    for k, v in N.items():
        f.write(f"\\newcommand{{\\num{k}}}{{{v}}}\n")
print("macros:", len(N)); [print(f"  {k} = {v}") for k, v in N.items()]
