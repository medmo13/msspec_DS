"""Linear solve on CPU and GPU: tables and macros for the supplement.

Input: gpu/bench_gpu.csv (median of 3 shuffled repeats). solve_s = linear solve only, from the matrix in host memory to the
solution in host memory; the build of the matrix is not included. err_vs_lu = max relative L2 difference of the solution
columns against the CPU LU solution in double precision.
CPU rows are in double and single precision; GPU rows are in single precision (FP32).
Outputs (gpu/out/): S4_gpu_time.tex, S5_gpu_error.tex, numbers_gpu.tex."""
import collections, csv, math, pathlib, re, statistics as st

H = pathlib.Path(__file__).resolve().parent; ART = TAB = H / "gpu" / "out"; ART.mkdir(exist_ok=True)
rows = list(csv.DictReader((H / "gpu" / "bench_gpu.csv").open()))
print(len(rows), list(rows[0]))
assert not any(r["device"] == "cuda" and r["prec"] == "c128" for r in rows)
assert len(rows) == 216 and all(r["status"] == "ok" for r in rows)
info = {r["id"]: r for r in csv.DictReader((H / "results.csv").open()) if r["method"] == "LU"}
W = collections.defaultdict(list)
for r in rows:
    W[(r["id"], r["method"], r["overlap"], r["device"], r["prec"])].append(r)
assert all(len(v) == 3 for v in W.values())
n = {r["id"]: int(r["n"]) for r in rows}
IDS = sorted(n, key=lambda c: -n[c])
med = lambda k, f="solve_s": st.median(float(r[f]) for r in W[k])
err = lambda k: max(float(r["err_vs_lu"]) for r in W[k])


def name(c):
    t = info[c]["material"].split("_")
    m = t[6] if t[0] == "r" and len(t) > 6 and t[4] == "ke" else t[0]
    return re.sub(r"(\d+)", r"$_{\1}$", m) + f" {float(info[c]['ke_eV']):.0f}~eV"


def sec(v): return f"{v:.2f}" if v >= 1 else (f"{v:.3f}" if v >= 0.1 else f"{v:.4f}")


def sci(v):
    m, e = f"{v:.1e}".split("e"); return f"${m}\\times10^{{{int(e)}}}$"


COL = [(m, ov, d, p) for m, ov in (("lu", ""), ("sweep", "16")) for d, p in (("cpu", "c128"), ("cpu", "c64"), ("cuda", "c64"))]
with (TAB / "S4_gpu_time.tex").open("w") as f:
    f.write("\\begin{table}[ht]\n\\centering\n\\caption{Time (s) of the linear solve only, from the matrix in host memory to the solution in host memory, "
            "median of three runs. LU and sweep (six passes, overlap of 16 atoms, $\\beta=0.8$) on the CPU in double (FP64) and single (FP32) complex arithmetic and on the GPU "
            "in single (FP32) complex arithmetic.}\n\\label{tab:S_gputime}\n\\scriptsize\\setlength{\\tabcolsep}{3.5pt}\\smallskip\n\\begin{tabular}{lr rrr rrr}\n\\toprule\n"
            " & & \\multicolumn{3}{c}{LU} & \\multicolumn{3}{c}{Sweep}\\\\\n\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\n"
            " & & \\multicolumn{2}{c}{CPU} & GPU & \\multicolumn{2}{c}{CPU} & GPU\\\\\n"
            "Case & $n$" + " & FP64 & FP32 & FP32" * 2 + "\\\\\n\\midrule\n")
    for c in IDS:
        f.write(f"{name(c)} & {n[c]} & " + " & ".join(sec(med((c, *k))) for k in COL) + "\\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n\\end{table}\n")
with (TAB / "S5_gpu_error.tex").open("w") as f:
    f.write("\\begin{table}[ht]\n\\centering\n\\caption{Largest relative $L_2$ difference of the solution columns from the double-precision CPU LU solution, "
            "for LU in single precision and for six passes of the sweep without overlap and with an overlap of 16 atoms (single precision, GPU).}\n"
            "\\label{tab:S_gpuerr}\n\\footnotesize\\smallskip\n\\begin{tabular}{lr ccc}\n\\toprule\n"
            "Case & $n$ & LU & sweep, no overlap & sweep, overlap 16\\\\\n\\midrule\n")
    for c in IDS:
        f.write(f"{name(c)} & {n[c]} & " + " & ".join(sci(err((c, m, ov, "cuda", "c64"))) for m, ov in (("lu", ""), ("sweep", "0"), ("sweep", "16"))) + "\\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n\\end{table}\n")

N = {}
big = [c for c in IDS if n[c] >= 3970]
rat = lambda c, a, b: med((c, *a)) / med((c, *b))
LU = lambda d, p: ("lu", "", d, p); SW = lambda d, p: ("sweep", "16", d, p)
def rng(key, vals): N[key + "Min"] = f"{min(vals):.1f}"; N[key + "Max"] = f"{max(vals):.1f}"; print(key, [round(v, 2) for v in vals])
rng("GpuBigSame", [rat(c, LU("cpu", "c64"), LU("cuda", "c64")) for c in big])
rng("GpuBigMixed", [rat(c, LU("cpu", "c128"), LU("cuda", "c64")) for c in big])
rng("GpuSwLU", [rat(c, SW("cuda", "c64"), LU("cuda", "c64")) for c in big])
N["GpuNBig"] = str(len(big)); N["GpuNmin"] = str(min(n[c] for c in big)); N["GpuNmax"] = str(max(n.values()))
N["GpuNSweepFaster"] = str(sum(rat(c, SW("cuda", "c64"), LU("cuda", "c64")) < 1 for c in IDS))
m = max(info and (e for e in (err((c, "lu", "", "cuda", "c64")) for c in IDS))); s = 10.0 ** (math.floor(math.log10(m)) - 1); N["GpuLUErrMax"] = sci(math.ceil(m / s) * s)   # upper bound: round up
top = IDS[0]; N["GpuTopCase"] = name(top)
for key, k in (("TopCpuD", LU("cpu", "c128")), ("TopCpuS", LU("cpu", "c64")), ("TopGpuS", LU("cuda", "c64")), ("TopSwGpuS", SW("cuda", "c64"))):
    N["Gpu" + key] = sec(med((top, *k))); N["Gpu" + key + "Proc"] = f"{med((top, *k), 'wall_s'):.2f}"
spread = lambda c: max((max(x) - min(x)) / st.median(x) for k, v in W.items() if k[0] == c for x in [[float(r["solve_s"]) for r in v]])
N["GpuSpreadBig"] = f"{100 * max(spread(c) for c in big):.0f}"; N["GpuSpreadAll"] = f"{100 * max(spread(c) for c in IDS):.0f}"
e = [err((c, *("sweep", "16", "cuda", "c64"))) for c in big]; N["GpuSwErrMin"] = sci(min(e)); N["GpuSwErrMax"] = sci(max(e))
with (ART / "numbers_gpu.tex").open("w") as f:
    f.write("% Generated by article/study/analysis_gpu.py from gpu/bench_gpu.csv. Do not edit.\n")
    for k, v in N.items():
        f.write(f"\\newcommand{{\\num{k}}}{{{v}}}\n")
for k, v in N.items(): print(f"  {k} = {v}")
