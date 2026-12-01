"""Export the matrix K = G0 T of the 8 hard cases with the settings of the study (averaged_tl).

Output: ext/kernels/<id>/{K.bin, cluster.clu, stdout.log, time.txt}; ext/kernels.csv. Usage: python export_k.py
"""
import csv, shutil, subprocess, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent; ST = HERE.parent
sys.path.insert(0, str(ST))
import run_study as S  # noqa: E402
R = S.R
from export_pool_kernels import eig_script  # noqa: E402

ids = list(dict.fromkeys(x["id"] for x in csv.DictReader((ST / "param.csv").open())))
rows = {r["id"]: r for r in S.all_cases()}
out = []
for n, sid in enumerate(ids, 1):
    r = rows[sid]; d = HERE / "kernels" / sid
    shutil.rmtree(d, ignore_errors=True); (d / "data").mkdir(parents=True)
    idamp = 3 if r.get("debye_qd") else 2
    text = eig_script(R.script_text(r, "LU", d), float(r["ke_eV"])).replace("eigval_idamp = 2", f"eigval_idamp = {idamp}")
    text += ("import shutil as _sh, pathlib as _pl\n"
             f"_sh.copy2(_pl.Path(calc.tmp_folder) / 'output' / 'cluster.clu', {str(d / 'cluster.clu')!r})\ncalc.shutdown()\n")
    (d / "run.py").write_text(text)
    extra = {"MSSPEC_KERNEL_MATRIX_FILE": str(d / "K.bin")}
    if r.get("debye_qd"): extra["MSSPEC_DEBYE_QD"] = r["debye_qd"]
    p = subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(d / "time.txt"), str(R.PY), str(d / "run.py")], cwd=d,
                       env=R.env_base(extra), capture_output=True, text=True, timeout=1800)
    (d / "stdout.log").write_text(p.stdout + "\n--stderr--\n" + p.stderr)
    w, m = (d / "time.txt").read_text().split()[-2:]
    ok = p.returncode == 0 and (d / "K.bin").exists()
    out.append(dict(id=sid, status="ok" if ok else "FAILED", idamp=idamp, wall_s=w, peak_rss_mib=round(float(m) / 1024, 1),
                    bytes=(d / "K.bin").stat().st_size if ok else 0))
    with (HERE / "kernels.csv").open("w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(out[0])); wr.writeheader(); wr.writerows(out)
    print(f"[{n}/{len(ids)} {100*n//len(ids)}%] {sid[:40]} {out[-1]}", flush=True)
