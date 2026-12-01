"""Export the dense kernel matrix K = G0 T of selected pool samples (EIG, algorithm='inversion', settings of the PED run).

Same cluster, energy, lmax and Debye settings as the pool runs (script_for(r, "rho", d)).
MSSPEC_KERNEL_MATRIX_FILE makes the solver write K; cluster.clu is copied next to it.
Each export runs in its own process under /usr/bin/time. Output: pool_kernels/{matrices,runs}/, kernel_export.csv.
Usage: python export_pool_kernels.py [--only ID]
"""
import argparse, csv, re, shutil, subprocess
from run_theta_scan import HERE, PY, pool_rows, script_for
from platform_common import TIMEOUT_S, env_base

OUT = HERE / "pool_kernels"
# rho < 1 (SE slow), rho about 1, rho > 1 passing at dom3, dom3 failures (last two)
SAMPLES = ["Cu3Au-L12_E6.6_p3", "Bi_E45.4_p4", "r_1738_s_0484_ke_55.16_GaP_zincblende_o_1m2m2_phi_264.0",
           "Al2O3-corundum_E56.4_p6", "SiC_E21.7_p5", "Al_E15.0_p4", "Pt_E35.6_p5", "W_E6.0_p5", "GaAs_E5.0_p6",
           "r_2181_s_0611_ke_36.85_LaAlO3_perovskite_o_00m1_phi_96.5"]  # rho(M) check: Fortran eig 21.6 vs PED contraction 0.47
FIELDS = ["id", "rho_pool", "status", "wall_s", "peak_rss_mib", "matrix_bytes", "n_from_bytes"]


def eig_script(lu_text, ke, match_ped=True):
    """LU run script -> EIG run script: same cluster and settings, stop before the theta scan, ask for the eigenvalues.

    match_ped=True makes the EIG matrix the one the PED sweep applies: core-hole potential of the PED level
    (calctype 'xpd' and the edge of that level, not the default K edge with the ground-state 'led' potential),
    and eigval_idamp = 2 (Im(k) damping only; the default 3 also puts averaged vibrations into the T-matrices, which
    the PED matrix does not have). Check: check_ped_vs_python_residual.py.
    """
    lines = lu_text.splitlines()
    i = next(k for k, l in enumerate(lines) if "get_theta_scan(" in l)
    head = "\n".join(lines[:i]).replace("spectroscopy='PED'", "spectroscopy='EIG'")
    assert "spectroscopy='EIG'" in head
    if match_ped:
        level = re.search(r"level='([^']+)'", lines[i]).group(1)
        head += ("\nfrom msspec.misc import get_level_from_electron_configuration as _level_edge\n"
                 f"calc.phagen_parameters.calctype = 'xpd'\ncalc.phagen_parameters.edge = _level_edge({level!r})\n"
                 "calc.spec_parameters.eigval_idamp = 2")
    return head + f"\ncalc.get_eigen_values(kinetic_energy={ke!r})\n"


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--only"); args = ap.parse_args()
    rows = {r["id"]: r for r in pool_rows()}
    (OUT / "matrices").mkdir(parents=True, exist_ok=True)
    out_csv = OUT / "kernel_export.csv"
    old = {r["id"]: r for r in csv.DictReader(out_csv.open())} if out_csv.exists() else {}
    for n, sid in enumerate(SAMPLES, 1):
        if args.only and sid != args.only or old.get(sid, {}).get("status") == "ok":
            continue
        r = rows[sid]
        d = OUT / "runs" / sid
        shutil.rmtree(d, ignore_errors=True); (d / "data").mkdir(parents=True)
        mat = OUT / "matrices" / f"{sid}_kernel.bin"; clu = OUT / "matrices" / f"{sid}_cluster.clu"
        text = eig_script(script_for(r, "LU", d), float(r["ke_eV"])) + (
            "import shutil as _sh, pathlib as _pl\n"
            f"_sh.copy2(_pl.Path(calc.tmp_folder) / 'output' / 'cluster.clu', {str(clu)!r})\ncalc.shutdown()\n")
        (d / "run.py").write_text(text)
        extra = {"MSSPEC_KERNEL_MATRIX_FILE": str(mat), "OMP_NUM_THREADS": "2"}
        if r["source"] == "prod3000":
            extra["MSSPEC_DEBYE_QD"] = r["debye_qd"]
        tfile = d / "time.txt"
        p = subprocess.run(["/usr/bin/time", "-f", "%e %M", "-o", str(tfile), str(PY), str(d / "run.py")], cwd=d,
                           env=env_base(extra), capture_output=True, text=True, timeout=TIMEOUT_S)
        (d / "stdout.log").write_text(p.stdout + "\n--stderr--\n" + p.stderr)
        w, m = tfile.read_text().split()[-2:]
        size = mat.stat().st_size if mat.exists() else 0
        row = dict(id=sid, rho_pool=r["rho"], status="ok" if p.returncode == 0 and size else "FAILED",
                   wall_s=w, peak_rss_mib=round(float(m) / 1024, 1), matrix_bytes=size,
                   n_from_bytes=round((size / 16) ** 0.5) if size else "")
        old[sid] = row
        with out_csv.open("w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=FIELDS); wr.writeheader(); wr.writerows(old.values())
        print(f"[{n}/{len(SAMPLES)} {100 * n // len(SAMPLES)}%] {sid} {row['status']} wall {w} s {row['peak_rss_mib']} MiB "
              f"bytes {size}", flush=True)


if __name__ == "__main__":
    main()
