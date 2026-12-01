"""SE order 2 on W 60.1 eV against LU as a function of RA_cutoff: eps, R, wall, RSS from the runs in ra_test/.
RA 1, 2, 4 from ra_test/W_exp2_ra*, RA 6, 8 from ra_test/W_exp2_fx_ra* (RA 4 of both trees agree, checked here).
Writes ra_test/ra.csv and ../cpc_domain_sweep/tables/S3_ra.tex."""
import csv, pathlib, sys
import numpy as np
H = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(H))
import run_study as S  # noqa: E402
compare = S.R.compare

def scan(d):
    return np.loadtxt(sorted(d.rglob("*theta*.txt"))[0], comments="#")

lu = scan(H / "runs" / "W_E60.1_p3" / "LU"); assert len(lu) == 181
a4, b4 = scan(H / "ra_test" / "W_exp2_ra4"), scan(H / "ra_test" / "W_exp2_fx_ra4")
print("RA4 tree difference (%):", compare(a4, b4)[0])
rows = []
for ra, d in [(1, "W_exp2_ra1"), (2, "W_exp2_ra2"), (4, "W_exp2_ra4"), (6, "W_exp2_fx_ra6"), (8, "W_exp2_fx_ra8")]:
    p = H / "ra_test" / d; s = scan(p); assert len(s) == 181
    e, R = compare(lu, s)
    t = sorted(p.rglob("time.txt")); w, m = (t[0].read_text().split()[-2:] if t else ("", ""))
    rows.append(dict(ra=ra, eps_pct=round(e, 3), pendry_R=round(float(R), 4), wall_s=w,
                     peak_rss_mib=round(float(m) / 1024, 1) if m else ""))
    print(rows[-1])
with (H / "ra_test" / "ra.csv").open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
with (H.parent / "cpc_domain_sweep" / "tables" / "S3_ra.tex").open("w") as f:
    f.write("\\begin{table}[h]\n\\centering\n\\caption{SE of order 2 on W at 60.1~eV (10 atoms, $\\ell_{\\max}=8$) against LU, "
            "for several Rehr--Albers orders. Wall time and peak memory end to end.}\\label{tab:ra}\n"
            "\\begin{tabular}{rrrrr}\n\\toprule\n\\texttt{RA\\_cutoff} & $\\varepsilon$ (\\%) & $R$ & wall (s) & RSS (MiB)\\\\\n\\midrule\n")
    for r in rows:
        f.write(f"{r['ra']} & {r['eps_pct']:.3g} & {r['pendry_R']:.3g} & {r['wall_s']} & {r['peak_rss_mib']}\\\\\n")
    f.write("\\bottomrule\n\\end{tabular}\n\\end{table}\n")
