"""All eigenvalues from MsSpec Fortran, for the pool samples: series kernel K and domain sweep matrix M.

  K        MSSPEC(spectroscopy='EIG', algorithm='inversion')       eigenvalues of G0 T  (the series expansion)
  M_w0.8   MSSPEC(spectroscopy='EIG', algorithm='domain_sweep')    eigenvalues of the sweep matrix, omega = 0.8, auto groups
  M_w1.0   same with sweep_beta = 1.0
Same cluster, energy, lmax and Debye settings as the pool theta scans. ZGEEV in Fortran (eig/common/diagonalize_matrix.f).
Each run is its own process under /usr/bin/time. Output: pool_eigs/<id>/<tag>/eigenvalues.dat (ke float32, n int32,
n complex128), pool_eigs_results.csv (resumable). Samples with more than --max-atoms atoms are skipped (dense ZGEEV).
Usage: python run_pool_eigs.py [--only ID] [--max-atoms 60]
"""
import argparse, csv, re, shutil, struct, subprocess, sys
import numpy as np
from run_theta_scan import HERE, PY, pool_rows, script_for
from platform_common import TIMEOUT_S, env_base
from export_pool_kernels import eig_script

OUT = HERE / "pool_eigs"
RES = HERE / "pool_eigs_results.csv"
TAGS = {"K": ("inversion", {}), "M_w0.8": ("domain_sweep", {"sweep_beta": 0.8}),
        "M_w1.0": ("domain_sweep", {"sweep_beta": 1.0})}
FIELDS = ["id", "natoms", "n", "rho_pool", "tag", "status", "rho", "n_outside_unit_circle", "wall_s", "peak_rss_mib"]


def mem_available_gib():
    for line in open("/proc/meminfo"):
        if line.startswith("MemAvailable:"):
            return int(line.split()[1]) / 2**20
    return 0.0


def run(r, tag):
    algo, settings = TAGS[tag]
    d = OUT / r["id"] / tag
    shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True)
    text = eig_script(script_for(r, "LU", d), float(r["ke_eV"])).replace("algorithm='inversion'", f"algorithm={algo!r}")
    lines = "".join(f"calc.calculation_parameters.{k} = {v}\n" for k, v in settings.items())
    text, n = re.subn(r"(calc = MSSPEC\([^\n]*\)\n)", lambda m: m.group(1) + lines, text)
    assert n == 1
    text += ("import glob, shutil as _sh\n_f = glob.glob(str(calc.tmp_folder) + '/**/eigenvalues.dat', recursive=True)\n"
             f"assert _f, 'no eigenvalues.dat'\n_sh.copy2(_f[0], {str(d / 'eigenvalues.dat')!r})\ncalc.shutdown()\n")
    (d / "run.py").write_text(text)
    t = d / "time.txt"
    extra = {"MSSPEC_DEBYE_QD": r["debye_qd"]} if r["source"] == "prod3000" else {}
    try:
        p = subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(t), str(PY), str(d / "run.py")], cwd=d,
                           env=env_base(extra), capture_output=True, text=True, timeout=TIMEOUT_S)
    except subprocess.TimeoutExpired:
        return dict(status="TIMEOUT")
    (d / "stdout.log").write_text(p.stdout + "\n--stderr--\n" + p.stderr)
    out = {}
    if t.exists() and t.read_text().split():
        w, m = t.read_text().split()[-2:]
        out.update(wall_s=round(float(w), 2), peak_rss_mib=round(float(m) / 1024, 1))
    f = d / "eigenvalues.dat"
    if p.returncode or not f.exists():
        out["status"] = "FAILED"; return out
    raw = f.read_bytes(); _, n = struct.unpack("<fi", raw[:8])
    ev = np.frombuffer(raw, dtype="<c16", offset=8, count=n)
    out.update(status="ok", n=n, rho=round(float(np.abs(ev).max()), 6), n_outside_unit_circle=int((np.abs(ev) > 1).sum()))
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--only"); ap.add_argument("--max-atoms", type=int, default=60)
    args = ap.parse_args()
    done = {(r["id"], r["tag"]) for r in csv.DictReader(RES.open())} if RES.exists() else set()
    new = not RES.exists()
    f = RES.open("a", newline=""); w = csv.DictWriter(f, fieldnames=FIELDS)
    if new: w.writeheader()
    pn = {r["id"]: r for r in csv.DictReader((HERE / "pool_50.csv").open())}
    rows = [r for r in pool_rows() if (not args.only or r["id"] == args.only) and int(pn[r["id"]]["natoms"]) <= args.max_atoms]
    rows.sort(key=lambda r: int(pn[r["id"]]["natoms"]))
    for k, r in enumerate(rows, 1):
        # worst observed n per atom is about 88 (Fe, 95 atoms); peak RSS was about 1.4 x 16 n^2 there; keep a margin
        need_gib = 1.5 * 16 * (88 * int(pn[r["id"]]["natoms"])) ** 2 / 2**30 + 1
        ram_ok = mem_available_gib() >= need_gib
        for tag in TAGS:
            if (r["id"], tag) in done: continue
            o = run(r, tag) if ram_ok else dict(status="SKIP_RAM")
            row = dict(id=r["id"], natoms=pn[r["id"]]["natoms"], rho_pool=pn[r["id"]]["rho"], tag=tag, n="", rho="",
                       n_outside_unit_circle="", wall_s="", peak_rss_mib="", status="")
            row.update(o); w.writerow(row); f.flush()
            if not ram_ok:
                print(f"[{k}/{len(rows)}] {r['id']} {tag} SKIP_RAM need {need_gib:.1f} GiB", flush=True); continue
            print(f"[{k}/{len(rows)} {100 * k // len(rows)}%] {r['id']} {tag} {row['status']} n={row['n']} rho={row['rho']} "
                  f"(pool {float(row['rho_pool']):.3f}) out={row['n_outside_unit_circle']} wall {row['wall_s']} s "
                  f"{row['peak_rss_mib']} MiB", flush=True)


if __name__ == "__main__":
    main()
