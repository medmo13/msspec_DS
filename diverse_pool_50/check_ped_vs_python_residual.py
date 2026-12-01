"""Check that the exported kernel K is the matrix the PED sweep solves.

For each exported pool kernel: run the PED domain sweep (API, sweep_verbose, order 3, one theta) and read its
max relative residual per order from the log; apply the Python group sweep to the exported K with the same groups
and omega and compute the same residual (max over RHS columns of ||B - A X|| / ||B||). PED solves only the
dipole-allowed emitter channels l = l_core +- 1, so B holds the emitter columns of those l (all m) only.
An existing PED log in residual_check/<id>/stdout.log is reused unless --rerun is given.
Output: ped_vs_python_residual.csv (id, order, res_ped, res_python, ratio). Each PED run is timed with /usr/bin/time.
Usage: python check_ped_vs_python_residual.py [--rerun] [ID ...]
"""
import csv, re, subprocess, sys
import numpy as np
from run_theta_scan import HERE, PY, pool_rows   # sets sys.path for the standard modules
import paper_spectra as P
from always_convergent_series import default_group_atoms, group_sweep_series, outward_geo_groups
from platform_common import TIMEOUT_S, env_base

SCRATCH = HERE / "pool_kernels" / "residual_check"
ORDER = 3
RERUN = "--rerun" in sys.argv


def level_of(sid):
    return re.search(r"level='(\d+)([spdfg])", (HERE / "runs" / sid / "dom3" / "run.py").read_text()).group(2)


def ped_residuals(r, rerun=False):
    sid = r["id"]
    d = SCRATCH / sid; d.mkdir(parents=True, exist_ok=True)
    if not rerun and (d / "stdout.log").exists() and (d / "time.txt").exists():
        w, m = (d / "time.txt").read_text().split()[-2:]
        res = [float(x) for x in re.findall(r"max rel residual =\s+\d+\s+\S+\s+(\S+)", (d / "stdout.log").read_text())]
        return res, float(w), float(m) / 1024
    text = (HERE / "runs" / sid / "dom3" / "run.py").read_text()
    text = text.replace("algorithm='inversion'", "algorithm='domain_sweep'")
    text = re.sub(r"folder=[^\n]*?\)\n", f"folder={str(d / 'calc')!r})\n", text, count=1)
    text = text.replace("calc.set_atoms(cluster)", f"cp = calc.calculation_parameters; cp.sweep_order = {ORDER}; "
                        "cp.sweep_beta = 0.8; cp.sweep_verbose = True\ncalc.set_atoms(cluster)")
    text = re.sub(r"theta=\[[^\]]*\]", "theta=[0.0]", text)
    text = re.sub(r"data\.export\([^\n]*\n", "", text)
    (d / "run.py").write_text(text)
    extra = {"MSSPEC_DEBYE_QD": r["debye_qd"]} if r["source"] == "prod3000" else {}
    p = subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(d / "time.txt"), str(PY), str(d / "run.py")], cwd=d,
                       env=env_base(extra), capture_output=True, text=True, timeout=TIMEOUT_S)
    (d / "stdout.log").write_text(p.stdout + "\n--stderr--\n" + p.stderr)
    w, m = (d / "time.txt").read_text().split()[-2:]
    res = [float(x) for x in re.findall(r"max rel residual =\s+\d+\s+\S+\s+(\S+)", p.stdout)]
    return res, float(w), float(m) / 1024


def python_residuals(sid):
    K, sizes, xyz = P.load(sid); n = K.shape[0]; A = np.eye(n) - K
    q = int(sizes[0]); lc = "spdfg".index(level_of(sid))
    cols = [l * l + l + m for l in (lc - 1, lc + 1) if 0 <= l <= int(round(q ** 0.5)) - 1 for m in range(-l, l + 1)]
    B = np.zeros((n, len(cols)), dtype=complex); B[cols, np.arange(len(cols))] = 1
    groups = outward_geo_groups(xyz, default_group_atoms(len(sizes)))
    h, _ = group_sweep_series(A, B, sizes, groups, ORDER, omega=0.8)
    return [max(np.linalg.norm(B[:, c] - A @ x[:, c]) / np.linalg.norm(B[:, c]) for c in range(B.shape[1])) for x in h[1:]]


def main():
    rows = {r["id"]: r for r in pool_rows()}
    ids = [a for a in sys.argv[1:] if a != "--rerun"] or [r["id"] for r in csv.DictReader((P.PK / "kernel_export.csv").open()) if r["status"] == "ok"]
    out = HERE / "ped_vs_python_residual.csv"
    with out.open("w", newline="") as f:
        wr = csv.writer(f); wr.writerow(["id", "order", "res_ped", "res_python", "ratio_python_over_ped", "ped_wall_s", "ped_rss_mib"])
        for k, sid in enumerate(ids, 1):
            ped, w, m = ped_residuals(rows[sid], RERUN); py = python_residuals(sid)
            for o, (a, b) in enumerate(zip(ped, py), 1):
                wr.writerow([sid, o, f"{a:.5g}", f"{b:.5g}", f"{b / a:.3f}", w, round(m, 1)])
            print(f"[{k}/{len(ids)} {100 * k // len(ids)}%] {sid[:40]} ped {['%.3g' % x for x in ped]} python {['%.3g' % x for x in py]} "
                  f"wall {w} s {m:.0f} MiB", flush=True)


if __name__ == "__main__":
    main()
