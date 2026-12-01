"""Domain sweep: normal CPU sweep against the GPU back end and the CPU controls, complete calculations.

Each run is one process under /usr/bin/time (wall s, peak RSS, end to end), from the stored run script of the case
(../runs/<id>/sweep6/run.py: six passes, beta 0.8, default domains) with only the back-end parameters added.
Configurations:
  lu            dense LU of MsSpec (algorithm inversion), 14 threads
  cpu           normal sweep (FP64, matrix-free, as built: operator action on one thread; OpenBLAS 4 threads)
  cpu_omp       normal sweep, copy of the source built with -fopenmp (work/omp_src), 14 threads
  cpu_stored    external back end on the CPU, double precision, matrix rows kept in memory, 14 threads
  cpu32_stored  the same in FP32
  gpu32         GPU, rows stored in FP32 (those that fit; the others rebuilt at each pass)
  gputf32       GPU, FP32 storage, TF32 tensor-core products
  gpu16         GPU, rows stored in FP16
  gpubf16       GPU, rows stored in BF16
One untimed warm-up run per configuration, then --reps repeats of all (case, configuration) pairs in random order.
GPU memory: alloc_mib is the peak the back end allocated (its log); gpu_peak_mib is nvidia-smi sampled every 0.2 s (misses short peaks).
Output: <out>.csv (appended), runs/<case>/<cfg>/.
"""
import argparse, csv, os, pathlib, random, re, shutil, subprocess, threading, time
import numpy as np

H = pathlib.Path(__file__).resolve().parent; S = H.parent; ROOT = S.parents[1]
PY = ROOT / "msspec_standard/_venv/bin/python"; SRC = ROOT / "msspec_standard/msspec_python3/src"
OMPSRC = H / "work" / "omp_src"
CFG = {  # name: (parameters added to the run script, threads, source tree)
    "lu": (None, 14, SRC),               # dense LU: the stored LU run script of the case
    "cpu": ({}, 4, SRC),
    "cpu_omp": ({}, 14, OMPSRC),
    "cpu_stored": ({"sweep_device": "'cpu_stored'", "sweep_precision": "'double'"}, 14, SRC),
    "cpu32_stored": ({"sweep_device": "'cpu_stored'", "sweep_precision": "'single'"}, 14, SRC),
    "gpu32": ({"sweep_device": "'gpu'", "sweep_precision": "'single'"}, 4, SRC),
    "gputf32": ({"sweep_device": "'gpu'", "sweep_precision": "'tf32'"}, 4, SRC),
    "gpu16": ({"sweep_device": "'gpu'", "sweep_precision": "'fp16'"}, 4, SRC),
    "gpubf16": ({"sweep_device": "'gpu'", "sweep_precision": "'bf16'"}, 4, SRC),
}
FIELDS = ("case cfg rep status natoms n wall_s peak_rss_mib calc_s gpu_peak_mib alloc_mib factor_s cache_s passes_s solver_s "
          "cached domains fp16_scale residual eps_LU_pct maxrel_vs_cpu ac").split()


def on_ac():
    return any(p.read_text().strip() == "1" for p in pathlib.Path("/sys/class/power_supply").glob("A*/online"))


def gpu_used():
    out = subprocess.run(["nvidia-smi", "--query-gpu=memory.used", "--format=csv,noheader,nounits"], capture_output=True, text=True)
    return float(out.stdout.split()[0])


def scan(d):
    return np.loadtxt(next((d / "data").glob("*theta_scan.txt")), comments="#")


def run(case, cfg, rep):
    params, threads, src = CFG[cfg]
    old = S / "runs" / case / ("LU" if params is None else "sweep6")
    d = H / "runs" / case / cfg; shutil.rmtree(d, ignore_errors=True); (d / "data").mkdir(parents=True)
    t = (old / "run.py").read_text().replace(str(old), str(d)); assert str(old) not in t
    if params is not None:
        add = "".join(f"calc.calculation_parameters.{k} = {v}\n" for k, v in params.items())
        t, k = re.subn(r"(calc\.calculation_parameters\.sweep_order = 6\n)", lambda m: m.group(1) + add, t); assert k == 1
    (d / "run.py").write_text(t)
    env = dict(os.environ, PYTHONPATH=str(src), MPLCONFIGDIR=str(H / "work" / "mpl"), TMPDIR=str(H / "work"),
               OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS=str(threads))
    if cfg.startswith("cpu_omp"):
        env.update(MSSPEC_TREE_ACTION_THREADS=str(threads), OMP_STACKSIZE="512M")
    ac = on_ac()
    base = gpu_used(); peak = [base]; stop = threading.Event()

    def poll():
        while not stop.wait(0.2):
            peak[0] = max(peak[0], gpu_used())
    th = threading.Thread(target=poll); th.start()
    p = subprocess.run(["bash", "-c", 'ulimit -s unlimited; exec /usr/bin/time -f "%e %M" -o time.txt "$0" run.py', str(PY)],
                       cwd=d, env=env, capture_output=True, text=True, timeout=3600)
    stop.set(); th.join()
    ac = ac and on_ac()
    log = p.stdout + "\n--stderr--\n" + p.stderr; (d / "stdout.log").write_text(log)
    row = dict.fromkeys(FIELDS, ""); row.update(case=case, cfg=cfg, rep=rep, status="FAILED", ac=int(ac))
    wall, rss = (d / "time.txt").read_text().split()[-2:]
    row.update(wall_s=float(wall), peak_rss_mib=round(int(rss) / 1024, 1))
    if cfg.startswith("gpu"):
        row["gpu_peak_mib"] = round(peak[0] - base)
    m = re.search(r"NATOMS (\d+)", log); row["natoms"] = int(m.group(1)) if m else ""
    m = re.search(r"Execution time: ([\d.]+)", log); row["calc_s"] = round(float(m.group(1)), 2) if m else ""
    m = re.search(r"MS_SWEEP_GPU device=\S+ precision=\S+ n=(\d+) nrhs=\d+ domains=(\d+) cached=(\d+)", log)
    if m:
        row.update(n=int(m.group(1)), domains=int(m.group(2)), cached=int(m.group(3)))
    m = re.search(r"MS_SWEEP_GPU seconds factor=([\d.]+) cache=([\d.]+) passes=([\d.]+) total=([\d.]+)", log)
    if m:
        row.update(factor_s=float(m.group(1)), cache_s=float(m.group(2)), passes_s=float(m.group(3)), solver_s=float(m.group(4)))
    m = re.search(r"peak_alloc_mib=([\d.]+)", log); row["alloc_mib"] = float(m.group(1)) if m and cfg.startswith("gpu") else ""
    m = re.search(r"largest fp16 block scale = (\S+)", log); row["fp16_scale"] = float(m.group(1)) if m else ""
    if params and "sweep_precision" in params:
        assert f"precision={params['sweep_precision'][1:-1]} " in log, (case, cfg, d)
    res = re.findall(r"(?:SWEEP_GPU|SWEEP_GRP) order,beta,max rel residual =\s*\d+\s+[\d.]+\s+([\d.E+-]+)", log, re.I)
    if res:
        row["residual"] = float(res[-1])
    if p.returncode == 0 and "falling back" not in log:
        a = scan(d)
        if len(a) == 181 and np.all(np.isfinite(a[:, 3])):
            row["status"] = "ok"
            lu = scan(S / "runs" / case / "LU")
            row["eps_LU_pct"] = float(100 * np.linalg.norm(a[:, 3] - lu[:, 3]) / np.linalg.norm(lu[:, 3]))
            ref = scan(old)       # stored normal CPU sweep of the study
            row["maxrel_vs_cpu"] = float(np.max(np.abs(a[:, 3] - ref[:, 3])) / np.max(np.abs(ref[:, 3])))
    return row


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--cases", required=True); ap.add_argument("--cfgs", default=",".join(CFG))
    ap.add_argument("--need-ac", action="store_true"); ap.add_argument("--reps", type=int, default=1); ap.add_argument("--out", default="bench"); ap.add_argument("--warm", default="TiO2-rutile_E5.0_p6")
    a = ap.parse_args(); cases = a.cases.split(","); cfgs = a.cfgs.split(",")
    (H / "work").mkdir(exist_ok=True)
    for c in cfgs:
        r = run(a.warm, c, 0); print("warm-up", c, r["status"], r["wall_s"], flush=True)
    jobs = [(c, k, n) for n in range(1, a.reps + 1) for c in cases for k in cfgs]
    random.Random(20261201).shuffle(jobs)
    out = H / f"{a.out}.csv"; new = not out.exists()
    with out.open("a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        if new: w.writeheader()
        for i, (c, k, n) in enumerate(jobs, 1):
            r = run(c, k, n)
            if a.need_ac and not r["ac"]: raise SystemExit(f"charger disconnected at job {i}: run stopped, row not written")
            w.writerow(r); f.flush()
            print(f"[{i}/{len(jobs)} {100*i//len(jobs)}%] " + " ".join(f"{x}={r[x]}" for x in FIELDS if r[x] != ""), flush=True)


if __name__ == "__main__":
    main()
