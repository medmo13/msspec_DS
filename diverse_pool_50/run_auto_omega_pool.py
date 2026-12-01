"""Pool-wide test of sweep_beta = 'auto' (adaptive omega) at order 3, against fixed omega 0.8 and 1.0 and LU (runs_timed/<id>/LU).
Each run goes through the Python API (MSSPEC(spectroscopy='PED', algorithm='domain_sweep')) in its own process under /usr/bin/time.
For 'auto' the Fortran log line MSSPEC_SWEEP_AUTO gives the two power-method estimates rho_hat(0.8), rho_hat(1.0) and the chosen omega.
Output: pool_auto_omega_results.csv (resumable), runs_auto_omega/."""
import csv, pathlib, re, sys
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
STD = HERE.parent / "msspec_standard"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(STD))
import test_domain_sweep_api as T
from run_theta_scan import pool_rows, theta_file
from platform_common import compare

OUT = HERE / "pool_auto_omega_results.csv"
FIELDS = ["id", "mode", "rho_hat_08", "rho_hat_10", "omega_chosen", "status", "wall_s", "peak_rss_mib", "eps_rel_pct", "pendry_R"]
MODES = [("auto", "'auto'"), ("0.8", 0.8), ("1.0", 1.0)]
T.WORK = HERE / "runs_auto_omega"
AUTO_RE = re.compile(r"MSSPEC_SWEEP_AUTO rho\(0\.8\),rho\(1\.0\),(?:beta|omega) =\s*(\S+)\s+(\S+)\s+(\S+)")


def main():
    done = {(r["id"], r["mode"]) for r in csv.DictReader(OUT.open())} if OUT.exists() else set()
    f = OUT.open("a", newline=""); w = csv.DictWriter(f, fieldnames=FIELDS)
    if not done: w.writeheader()
    rows = [r for r in pool_rows() if not sys.argv[1:] or r["id"] in sys.argv[1:]]
    k = 0; total = len(rows) * len(MODES)
    for r in rows:
        ref = np.loadtxt(theta_file(HERE / "runs_timed" / r["id"] / "LU"), comments="#")
        for mode, value in MODES:
            k += 1
            if (r["id"], mode) in done: continue
            tag = f"auto_{mode}" if mode == "auto" else f"omega_{mode}"
            row = dict(id=r["id"], mode=mode, rho_hat_08="", rho_hat_10="", omega_chosen="", status="", wall_s="",
                       peak_rss_mib="", eps_rel_pct="", pendry_R="")
            try:
                d = T.api_script(r, tag, {"sweep_order": 3, "sweep_tolerance": 0, "sweep_beta": value})
                theta, wall, rss = T.run(d, r)
                log = (d / "stdout.log").read_text()
                m = AUTO_RE.search(log)
                if m:
                    row.update(rho_hat_08=float(m.group(1)), rho_hat_10=float(m.group(2)), omega_chosen=float(m.group(3)))
                eps, R = compare(ref, theta)
                row.update(status="ok" if len(theta) == 181 else "rows", wall_s=wall, peak_rss_mib=round(rss, 1),
                           eps_rel_pct=round(eps, 4), pendry_R=round(float(R), 5))
            except AssertionError as e:
                row.update(status=f"fail: {str(e)[:80]}")
            w.writerow(row); f.flush()
            print(f"[{k}/{total} {100 * k // total}%] {r['id']} {mode} {row['status']} omega={row['omega_chosen']} "
                  f"wall {row['wall_s']} s eps={row['eps_rel_pct']}%", flush=True)


if __name__ == "__main__":
    main()
