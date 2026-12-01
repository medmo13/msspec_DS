"""Spectral radius rho(K) of every pool sample for the matrix the PED sweep applies (power method, EIG path).

Same cluster, energy, lmax and Debye settings as the pool theta scans, with the PED core-hole potential and the PED
damping (export_pool_kernels.eig_script, match_ped=True). The old pool_50.csv value came from the EIG defaults
(K edge, ground-state potential, vibrations in the T-matrices), so it is a different matrix for samples with a Debye model.
Each run is its own process under /usr/bin/time. Output: pool_rho_ped.csv (resumable).
Usage: python run_pool_rho.py [--only ID]
"""
import argparse, csv, re, shutil, subprocess
from run_theta_scan import HERE, PY, pool_rows, script_for
from platform_common import RHO_RE, TIMEOUT_S, env_base
from export_pool_kernels import eig_script

RES = HERE / "pool_rho_ped.csv"
FIELDS = ["id", "natoms", "rho_old", "rho_ped", "status", "wall_s", "peak_rss_mib"]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--only"); args = ap.parse_args()
    done = {r["id"] for r in csv.DictReader(RES.open()) if r["status"] == "ok"} if RES.exists() else set()
    old = {r["id"]: r for r in csv.DictReader(RES.open())} if RES.exists() else {}
    pn = {r["id"]: r for r in csv.DictReader((HERE / "pool_50.csv").open())}
    rows = [r for r in pool_rows() if not args.only or r["id"] == args.only]
    for k, r in enumerate(rows, 1):
        sid = r["id"]
        if sid in done: continue
        d = HERE / "pool_rho_runs" / sid
        shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
        text = eig_script(script_for(r, "LU", d), float(r["ke_eV"])).replace("algorithm='inversion'", "algorithm='power'")
        text += "calc.shutdown()\n"
        (d / "run.py").write_text(text)
        extra = {"MSSPEC_DEBYE_QD": r["debye_qd"]} if r["source"] == "prod3000" else {}
        t = d / "time.txt"
        try:
            p = subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(t), str(PY), str(d / "run.py")], cwd=d,
                               env=env_base(extra), capture_output=True, text=True, timeout=TIMEOUT_S)
            log = p.stdout + "\n--stderr--\n" + p.stderr
            m = [x for pat in RHO_RE for x in re.findall(pat, log)]
            w, mem = t.read_text().split()[-2:]
            row = dict(id=sid, natoms=pn[sid]["natoms"], rho_old=pn[sid]["rho"], rho_ped=float(m[-1]) if m else "",
                       status="ok" if m and p.returncode == 0 else "FAILED", wall_s=w, peak_rss_mib=round(float(mem) / 1024, 1))
        except subprocess.TimeoutExpired:
            log = ""; row = dict(id=sid, natoms=pn[sid]["natoms"], rho_old=pn[sid]["rho"], rho_ped="", status="TIMEOUT",
                                 wall_s=TIMEOUT_S, peak_rss_mib="")
        (d / "stdout.log").write_text(log)
        old[sid] = row
        with RES.open("w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=FIELDS); wr.writeheader(); wr.writerows(old.values())
        print(f"[{k}/{len(rows)} {100 * k // len(rows)}%] {sid[:50]} {row['status']} rho_old {float(row['rho_old']):.3f} "
              f"rho_ped {row['rho_ped']} wall {row['wall_s']} s {row['peak_rss_mib']} MiB", flush=True)


if __name__ == "__main__":
    main()
