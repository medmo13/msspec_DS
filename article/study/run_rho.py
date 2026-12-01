"""rho(K) by the power method for every S60 case, on the matrix of the PED run used in the study.

Cases with a Debye model (pool random/curated and P100) run the study with vibrational_damping='averaged_tl', so the vibrations are in the
T-matrices: eigval_idamp = 3. BO cases have no Debye model, so idamp 2 and 3 give the same matrix (idamp 2 kept).
Each run is its own process under /usr/bin/time. Output: rho.csv (resumable). Usage: python run_rho.py
"""
import csv, re, shutil, subprocess, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_study as S  # noqa: E402  (sets up paths and the averaged_tl script wrapper)
R = S.R
sys.path.insert(0, str(HERE.parents[1] / "diverse_pool_50"))
from export_pool_kernels import eig_script  # noqa: E402
from platform_common import RHO_RE, TIMEOUT_S  # noqa: E402

RES = HERE / "rho.csv"
FIELDS = ["id", "set", "idamp", "rho_K", "status", "wall_s", "peak_rss_mib"]


def main():
    old = {r["id"]: r for r in csv.DictReader(RES.open())} if RES.exists() else {}
    rows = S.all_cases()
    for k, r in enumerate(rows, 1):
        sid = r["id"]
        if old.get(sid, {}).get("status") == "ok": continue
        d = HERE / "rho_runs" / sid
        shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
        idamp = 3 if r.get("debye_qd") else 2
        text = eig_script(R.script_text(r, "LU", d), float(r["ke_eV"])).replace("algorithm='inversion'", "algorithm='power'")
        text = text.replace("eigval_idamp = 2", f"eigval_idamp = {idamp}") + "calc.shutdown()\n"
        (d / "run.py").write_text(text)
        extra = {"MSSPEC_DEBYE_QD": r["debye_qd"]} if r.get("debye_qd") else {}
        t = d / "time.txt"
        try:
            p = subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(t), str(R.PY), str(d / "run.py")], cwd=d,
                               env=R.env_base(extra), capture_output=True, text=True, timeout=TIMEOUT_S)
            log = p.stdout + "\n--stderr--\n" + p.stderr
            m = [x for pat in RHO_RE for x in re.findall(pat, log)]
            w, mem = t.read_text().split()[-2:]
            row = dict(id=sid, set=r["set"], idamp=idamp, rho_K=float(m[-1]) if m else "",
                       status="ok" if m and p.returncode == 0 else "FAILED", wall_s=w, peak_rss_mib=round(float(mem) / 1024, 1))
        except subprocess.TimeoutExpired:
            log = ""; row = dict(id=sid, set=r["set"], idamp=idamp, rho_K="", status="TIMEOUT", wall_s=TIMEOUT_S, peak_rss_mib="")
        (d / "stdout.log").write_text(log)
        old[sid] = row
        with RES.open("w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=FIELDS); wr.writeheader(); wr.writerows(old.values())
        print(f"[{k}/{len(rows)} {100 * k // len(rows)}%] {sid[:50]} {row['status']} rho_K {row['rho_K']} "
              f"wall {row['wall_s']} s {row['peak_rss_mib']} MiB", flush=True)


if __name__ == "__main__":
    main()
