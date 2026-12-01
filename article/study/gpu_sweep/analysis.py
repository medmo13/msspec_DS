"""Back ends of the domain sweep: tables and macros for the article and its supplement.

Input: <name>.csv written by bench.py (argument, default bench_backend). Accuracy, memory and stored domains are always
taken from it. Wall and solver times are written only with --times; without it every time cell is a red placeholder
(use this for a run on battery power). Outputs (../../cpc_domain_sweep/): numbers_gpu.tex,
tables/T10_backend_time.tex, tables/T11_backend_format.tex, tables/S4_backend.tex."""
import collections, csv, math, pathlib, re, statistics as st, sys

H = pathlib.Path(__file__).resolve().parent; ART = H.parents[1] / "cpc_domain_sweep"; TAB = ART / "tables"
args = [a for a in sys.argv[1:] if a != "--times"]; TIMES = "--times" in sys.argv
NAME = args[0] if args else "bench_backend"
rows = list(csv.DictReader((H / f"{NAME}.csv").open()))
print("rows", len(rows), list(rows[0])); print(collections.Counter(r["status"] for r in rows))
assert all(r["status"] == "ok" for r in rows)
rows = [r for r in rows if r["cfg"] != "cpu32_stored"]     # the article reports CPU runs in FP64 only
CFG = {"lu": "Dense LU", "cpu": "Sweep, standard", "cpu_omp": "Sweep, OpenMP",
       "cpu_stored": "Stored rows, CPU, FP64",
       "gpu32": "GPU, FP32", "gputf32": "GPU, TF32", "gpu16": "GPU, FP16", "gpubf16": "GPU, BF16"}
GPU = ["gpu32", "gputf32", "gpu16", "gpubf16"]
G = collections.defaultdict(list)
for r in rows:
    G[(r["case"], r["cfg"])].append(r)
cases = {r["case"] for r in rows}
reps = {len(v) for v in G.values()}; assert len(reps) == 1 and len(G) == len(cases) * len(CFG), (reps, len(G))
REPS = reps.pop()
first = lambda c, f: next(r[f] for k in GPU for r in G[(c, k)] if r[f] != "")
n = {c: int(first(c, "n")) for c in cases}; nat = {c: int(first(c, "natoms")) for c in cases}
CASES = sorted(cases, key=lambda c: -n[c])
assert min(nat.values()) > 100, nat

def med(c, k, f):
    v = [float(r[f]) for r in G[(c, k)] if r[f] != ""]
    return st.median(v) if v else None


def big(c, k, f):
    v = [float(r[f]) for r in G[(c, k)] if r[f] != ""]
    return max(v) if v else None


def name(c):
    m, e = c.split("_E"); m = "TiO$_2$" if m.startswith("TiO2") else re.sub(r"(\d+)", r"$_{\1}$", m)
    return f"{m} {float(e.split('_')[0]):.0f}~eV"


def T(v, d=2): return (f"{v:.{d}f}" if v is not None else "--") if TIMES else r"\TODOnum{t}"
def sci(v):
    m, e = f"{v:.1e}".split("e"); return f"${m}\\times10^{{{int(e)}}}$"
def up(v):
    s = 10.0 ** (math.floor(math.log10(v)) - 1); return math.ceil(v / s - 1e-9) * s


note = "" if TIMES else " Times are not yet filled in."
with (TAB / "T10_backend_time.tex").open("w") as f:
    f.write("\\begin{table}[!htbp]\n\\centering\n\\caption{Wall time (s) and peak host memory (MiB) of complete calculations with six passes "
            "($\\beta=0.8$, no overlap), " + ("one run" if REPS == 1 else f"median of {REPS} runs") + ". "
            "CPU: standard solver (std.), copy built with OpenMP (OMP), and rows stored in double precision (S64); all CPU runs in FP64. GPU: rows stored in FP32 and FP16." + note + "}\n\\label{tab:bktime}\n\\scriptsize\\setlength{\\tabcolsep}{2.4pt}\\smallskip\n")
    cols = ["lu", "cpu", "cpu_omp", "cpu_stored", "gpu32", "gpu16"]
    f.write("\\begin{tabular}{lr rrrrrr@{\\hspace{14pt}}rrrrrr}\n\\toprule\n & & \\multicolumn{6}{c}{Wall time (s)} & \\multicolumn{6}{c}{Peak memory (MiB)}\\\\\n"
            "\\cmidrule(lr){3-8}\\cmidrule(lr){9-14}\n & & & \\multicolumn{3}{c}{CPU sweep} & \\multicolumn{2}{c}{GPU} & & \\multicolumn{3}{c}{CPU sweep} & \\multicolumn{2}{c}{GPU}\\\\\n"
            "Case & $n$" + " & LU & std. & OMP & S64 & FP32 & FP16" * 2 + "\\\\\n\\midrule\n")
    for c in CASES:
        f.write(f"{name(c)} & {n[c]} & " + " & ".join(T(med(c, k, 'wall_s'), 1) for k in cols) + " & " +
                " & ".join(f"{med(c, k, 'peak_rss_mib'):.0f}" for k in cols) + "\\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n\\end{table}\n")
ncase = len(CASES)
with (TAB / "T11_backend_format.tex").open("w") as f:
    f.write("\\begin{table}[!htbp]\n\\centering\n\\caption{Storage formats of the external back end over the " + str(ncase) + " large clusters: range of the error "
            "$\\varepsilon$ against LU, largest difference $\\Delta$ of the scan from that of the standard sweep (relative to its maximum), domains kept in memory, "
            "largest device memory allocated, and range of the solver time (factorisation, row storage and passes)." + note + "}\n\\label{tab:bkformat}\n"
            "\\scriptsize\\setlength{\\tabcolsep}{3.5pt}\\smallskip\n\\begin{tabular}{l ccccc}\n\\toprule\n"
            "Back end & $\\varepsilon$ (\\%) & $\\Delta$ & domains kept & device MiB & solver (s)\\\\\n\\midrule\n")
    for k in ["cpu_stored"] + GPU:
        e = [med(c, k, "eps_LU_pct") for c in CASES]
        d = max(big(c, k, "maxrel_vs_cpu") for c in CASES)
        kept = sum(int(med(c, k, "cached")) for c in CASES); tot = sum(int(med(c, k, "domains")) for c in CASES)
        mem = f"{max(big(c, k, 'alloc_mib') for c in CASES):.0f}" if k in GPU else "--"
        s = [med(c, k, "solver_s") for c in CASES]
        f.write(f"{CFG[k]} & {min(e):.2f}--{max(e):.2f} & {sci(up(d))} & {kept}/{tot} & {mem} & " +
                (f"{min(s):.2f}--{max(s):.2f}" if TIMES else r"\TODOnum{t}") + "\\\\\n")
        print(k, "eps", [round(x, 3) for x in e], "dmax", d, "kept", kept, tot, "mem", mem, "solver", s)
    e = [med(c, "cpu", "eps_LU_pct") for c in CASES]; print("cpu eps", [round(x, 3) for x in e])
    f.write("\\midrule\nStandard sweep, CPU (reference) & " + f"{min(e):.2f}--{max(e):.2f}" + " & -- & -- & -- & --\\\\\n\\bottomrule\n\\end{tabular}\n\\end{table}\n")
with (TAB / "S4_backend.tex").open("w") as f:
    f.write("{\\scriptsize\\setlength{\\tabcolsep}{4pt}\n\\begin{longtable}{l rrrrrr}\n"
            "\\caption{Every cluster and back end: wall time and solver time (s), peak host memory and allocated device memory (MiB), domains kept in memory, "
            "and error $\\varepsilon$ (\\%) against LU; " + ("one run." if REPS == 1 else f"medians of {REPS} runs.") + note + "}\\label{tab:S_backend}\\\\\n\\toprule\n"
            "Back end & wall & solver & host MiB & device MiB & kept & $\\varepsilon$\\\\\n\\midrule\n\\endfirsthead\n\\toprule\n"
            "Back end & wall & solver & host MiB & device MiB & kept & $\\varepsilon$\\\\\n\\midrule\n\\endhead\n\\bottomrule\n\\endfoot\n")
    for c in CASES:
        f.write(f"\\multicolumn{{7}}{{l}}{{\\emph{{{name(c)}, {nat[c]} atoms, $n={n[c]}$}}}}\\\\*\n")
        for k in CFG:
            sv, gm, kp = med(c, k, "solver_s"), med(c, k, "alloc_mib") if k in GPU else None, med(c, k, "cached")
            f.write(f"{CFG[k]} & {T(med(c, k, 'wall_s'))} & {T(sv) if sv is not None else '--'} & {med(c, k, 'peak_rss_mib'):.0f} & "
                    f"{'--' if gm is None else f'{gm:.0f}'} & {'--' if kp is None else f'{int(kp)}/{int(med(c, k, 'domains'))}'} & "
                    f"{'--' if k == 'lu' else f'{med(c, k, 'eps_LU_pct'):.3f}'}\\\\\n")
        if c != CASES[-1]: f.write("\\midrule\n")
    f.write("\\end{longtable}}\n")

N = {"NCases": str(ncase), "Nmin": str(min(n.values())), "Nmax": str(max(n.values())), "NatMin": str(min(nat.values())), "NatMax": str(max(nat.values())), "Reps": str(REPS)}
for k, s in (("cpu_stored", "Double"), ("gpu32", "Single"), ("gputf32", "Tf"), ("gpu16", "Half"), ("gpubf16", "Bf")):
    N[s + "DiffMax"] = sci(up(max(big(c, k, "maxrel_vs_cpu") for c in CASES)))
    v = up(max(abs(med(c, k, 'eps_LU_pct') - med(c, 'cpu', 'eps_LU_pct')) for c in CASES))
    N[s + "DepsMax"] = sci(v) if v < 1e-3 else f"{v:.2g}"
    N[s + "NAll"] = str(sum(med(c, k, "cached") == med(c, k, "domains") for c in CASES))
def rng(key, vals, d=2):
    N[key + "Min"], N[key + "Max"] = f"{min(vals):.{d}f}", f"{max(vals):.{d}f}"; print(key, [round(v, 3) for v in vals])
rng("DevMemRatio", [med(c, "gpu32", "alloc_mib") / med(c, "gpu16", "alloc_mib") for c in CASES])
rng("HostMemCpu", [med(c, "gpu32", "peak_rss_mib") / med(c, "cpu", "peak_rss_mib") for c in CASES])
rng("HostMemLU", [med(c, "lu", "peak_rss_mib") / med(c, "gpu32", "peak_rss_mib") for c in CASES], 1)
e = {c: med(c, "cpu", "eps_LU_pct") for c in CASES}; worst = max(CASES, key=e.get); rest = [e[c] for c in CASES if c != worst]
N.update(EpsMin=f"{min(e.values()):.2f}", EpsRestMax=f"{up(max(rest)):.2g}", EpsWorst=f"{e[worst]:.1f}", WorstCase=name(worst))
for k, s in (("gpu32", "Single"), ("gpu16", "Half")):
    N[s + "DevMax"] = f"{max(med(c, k, 'alloc_mib') for c in CASES):.0f}"
miss = [c for c in CASES if med(c, "gpu32", "cached") != med(c, "gpu32", "domains")]; assert len(miss) == 1
N.update(MissCase=name(miss[0]), MissKept=str(int(med(miss[0], "gpu32", "cached"))), MissDom=str(int(med(miss[0], "gpu32", "domains"))), MissN=str(n[miss[0]]))
N["DoubleHostMax"] = f"{max(med(c, 'cpu_stored', 'peak_rss_mib') for c in CASES):.0f}"
N["GpuHostMax"] = f"{max(med(c, 'gpu32', 'peak_rss_mib') for c in CASES):.0f}"
N["LUHostMax"] = f"{max(med(c, 'lu', 'peak_rss_mib') for c in CASES):.0f}"
print("host LU below GPU:", [c for c in CASES if med(c, "lu", "peak_rss_mib") < med(c, "gpu32", "peak_rss_mib")])
print("host GPU below std:", [c for c in CASES if med(c, "gpu32", "peak_rss_mib") < med(c, "cpu", "peak_rss_mib")])
if TIMES:
    for key, a, b in (("WallCpu", "cpu", "gpu32"), ("WallOmp", "cpu_omp", "gpu32"), ("WallStored", "cpu_stored", "gpu32"),
                      ("WallLU", "lu", "gpu32"), ("WallLUOmp", "lu", "cpu_omp"), ("WallOmpCpu", "cpu", "cpu_omp"), ("WallHalf", "gpu16", "gpu32")):
        rng(key, [med(c, a, "wall_s") / med(c, b, "wall_s") for c in CASES])
    for key, a, b in (("SolStored", "cpu_stored", "gpu32"), ("SolHalf", "gpu16", "gpu32"), ("SolBf", "gpubf16", "gpu32"), ("SolTf", "gputf32", "gpu32")):
        rng(key, [med(c, a, "solver_s") / med(c, b, "solver_s") for c in CASES])
    best = {c: min(("lu", "cpu", "cpu_omp", "cpu_stored"), key=lambda k: med(c, k, "wall_s")) for c in CASES}
    print("fastest CPU configuration", best)
    rng("WallBestCpu", [med(c, best[c], "wall_s") / med(c, "gpu32", "wall_s") for c in CASES])
    W = lambda c, k: med(c, k, "wall_s")
    gain = [c for c in CASES if W(c, "gpu32") < 0.99 * W(c, best[c])]
    rest_c = [c for c in CASES if c not in gain]; assert len(rest_c) == 1 and rest_c[0] == min(CASES, key=n.get), rest_c
    assert all(best[c] == "cpu_stored" for c in gain), best
    N["NFaster"] = str(len(gain)); N["SmallRatio"] = f"{W(rest_c[0], best[rest_c[0]]) / W(rest_c[0], 'gpu32'):.2f}"
    rng("Gain", [W(c, best[c]) / W(c, "gpu32") for c in gain])
    rng("SolGain", [med(c, "cpu_stored", "solver_s") / med(c, "gpu32", "solver_s") for c in gain], 1)
    rng("Outside", [W(c, "gpu32") - med(c, "gpu32", "solver_s") for c in CASES], 1)
    big_c = max(CASES, key=n.get)
    for k, s in (("lu", "BigLU"), ("cpu", "BigStd"), ("cpu_omp", "BigOmp"), ("cpu_stored", "BigStored"), ("gpu32", "BigGpu")):
        N[s] = f"{W(big_c, k):.1f}"
    N["BigSolStored"], N["BigSolGpu"] = (f"{med(big_c, k, 'solver_s'):.2f}" for k in ("cpu_stored", "gpu32"))
    assert all(max(GPU, key=lambda k: big(c, k, "maxrel_vs_cpu")) == "gpubf16" for c in CASES)
    rng("SolShare", [100 * med(c, "gpu32", "solver_s") / med(c, "gpu32", "wall_s") for c in CASES], 0)
    N["Spread"] = f"{math.ceil(max(100 * (max(w) - min(w)) / st.median(w) for v in G.values() for w in [[float(r['wall_s']) for r in v]]))}"
    for a in ("lu", "cpu", "cpu_omp", "cpu_stored"):
        print("gpu32 faster than", a, sum(med(c, "gpu32", "wall_s") < med(c, a, "wall_s") for c in CASES), "of", ncase)
with (ART / "numbers_gpu.tex").open("w") as f:
    f.write(f"% Generated by article/study/gpu_sweep/analysis.py from {NAME}.csv{' (times included)' if TIMES else ' (no times)'}. Do not edit.\n")
    f.write("\\providecommand{\\TODOnum}[1]{\\textcolor{red}{\\textbf{[#1]}}}\n")
    for k, v in N.items():
        f.write(f"\\newcommand{{\\numBk{k}}}{{{v}}}\n")
for k, v in N.items(): print(f"  {k} = {v}")
