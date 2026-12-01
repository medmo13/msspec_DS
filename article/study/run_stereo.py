"""Stereographic (theta-phi) scans of LU, SE 3 and sweep 3 for chosen S60 cases (same scripts as the study).

The study script of each method (run_study wrappers: averaged_tl, RA 8 and the corrected SE tree for SE) is changed
only in the scan call: get_theta_scan(theta=181 pts) -> get_theta_phi_scan(theta 0..90 step 2, phi 0..357 step 3).
Each run is its own process under /usr/bin/time. Output: stereo/<id>/<method>/, stereo.csv.
Usage: python run_stereo.py ID [ID ...]
"""
import csv, re, shutil, subprocess, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_study as S  # noqa: E402
R = S.R
from platform_common import TIMEOUT_S  # noqa: E402

OUT = HERE / "stereo"; RES = HERE / "stereo.csv"
METHODS = ["LU", "exp3", "sweep3"]
TH = [float(t) for t in range(0, 91, 2)]
PH = [float(p) for p in range(0, 360, 3)]


def script(r, m, d):
    t = R.script_text(r, m, d)
    i = t.index("get_theta_scan(")
    j = t.index("\n", i)
    call = t[i:j]
    # default theta-phi grid of msspec (as msspec_standard/stereo_scan): a custom 46x120 grid overflows NPH_M
    call = re.sub(r"theta=\[[^\]]*\],?\s*", "", call)
    call = re.sub(r"phi=[-\d.]+,?\s*", "", call)
    return t[:i] + call.replace("get_theta_scan(", "get_theta_phi_scan(") + t[j:]


def main(ids):
    rows = {r["id"]: r for r in S.all_cases()}
    old = [x for x in (csv.DictReader(RES.open()) if RES.exists() else []) if x["id"] not in ids]
    for sid in ids:
        r = rows[sid]
        for m in METHODS:
            d = OUT / sid / m
            shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
            (d / "run.py").write_text(script(r, m, d))
            extra = {"MSSPEC_DEBYE_QD": r["debye_qd"]} if r["source"] == "prod3000" else {}
            t = d / "time.txt"
            try:
                p = subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(t), str(R.PY), str(d / "run.py")], cwd=d,
                                   env=R.env_base(extra), capture_output=True, text=True, timeout=TIMEOUT_S * 2)
                (d / "stdout.log").write_text(p.stdout + "\n--stderr--\n" + p.stderr)
                w, mem = t.read_text().split()[-2:]
                txt = sorted(d.rglob("*theta*scan*.txt"))  # name differs between script families
                st = "ok" if p.returncode == 0 and txt else "FAILED"
            except subprocess.TimeoutExpired:
                w, mem, st = TIMEOUT_S * 2, "0", "TIMEOUT"
            row = dict(id=sid, method=m, status=st, wall_s=w, peak_rss_mib=round(float(mem) / 1024, 1))
            old.append(row)
            with RES.open("w", newline="") as f:
                wr = csv.DictWriter(f, fieldnames=list(row)); wr.writeheader(); wr.writerows(old)
            print(sid[:45], m, st, w, "s", row["peak_rss_mib"], "MiB", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
