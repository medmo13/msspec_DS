"""CPU against GPU (RTX A500, PyTorch): LU and domain sweep (6 passes, without and with overlap 16).
CPU in double (reference) and single precision, GPU in single precision.

Each run is one process of solve_one.py under /usr/bin/time. Per case: one untimed warm-up (CPU LU c128, which also
writes the reference solution), then 3 repetitions in shuffled order (seed 0). Output: bench_gpu.csv.
wall_s and peak_rss_mib: the whole process (Python start, torch import, reading K, solve, writing X)."""
import csv, json, os, random, subprocess
from pathlib import Path
H = Path(__file__).resolve().parent
env = dict(os.environ, TMPDIR=str(H / "work"), OMP_NUM_THREADS="14")
ids = [x["id"] for x in csv.DictReader((H.parent / "ext" / "kernels.csv").open())]
METH = [(m, ov, d, p) for m, ov in (("lu", None), ("sweep", 0), ("sweep", 16)) for d, p in (("cpu", "c128"), ("cpu", "c64"), ("cuda", "c64"))]
FIELDS = ["id", "n", "method", "overlap", "device", "prec", "rep", "order", "status", "err_vs_lu", "residual", "copy_s", "factor_s",
          "solve_s", "t_total_s", "wall_s", "peak_rss_mib", "gpu_peak_mib"]


def run(cid, m, ov, d, p, tag):
    out = H / "runs" / f"{cid}_{tag}.json"; t = H / "work" / "time.txt"
    if out.exists(): out.unlink()
    cmd = ["/usr/bin/time", "-f", "%e %M", "-o", str(t), "python3", str(H / "solve_one.py"), cid, m, d, p, "--w", "0.8",
           "--ov", str(ov or 0), "--k", "6", "--out", str(out)]
    r = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=900)
    w, mem = t.read_text().split()[-2:]
    if r.returncode or not out.exists():
        return dict(status="FAILED " + r.stderr[-150:].replace("\n", " "), wall_s=w, peak_rss_mib=round(int(mem) / 1024, 1))
    j = json.loads(out.read_text()); out.with_suffix(".npy").unlink()
    return dict({k: j[k] for k in ("n", "err_vs_lu", "residual", "copy_s", "factor_s", "solve_s", "t_total_s", "gpu_peak_mib")},
                status="ok", wall_s=w, peak_rss_mib=round(int(mem) / 1024, 1))


rng = random.Random(0); total = len(ids) * len(METH) * 3; n = 0
with (H / "bench_gpu.csv").open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=FIELDS); w.writeheader()
    for cid in ids:
        assert run(cid, "lu", None, "cpu", "c128", "warm")["status"] == "ok"
        for rep in (1, 2, 3):
            order = list(METH); rng.shuffle(order)
            for pos, (m, ov, d, p) in enumerate(order):
                s = run(cid, m, ov, d, p, "run"); n += 1
                w.writerow(dict(s, id=cid, method=m, overlap="" if ov is None else ov, device=d, prec=p, rep=rep, order=pos)); f.flush()
                print(f"[{n}/{total} {100 * n // total}%] {cid[:20]} {m} ov={ov} {d} {p} rep{rep} {s['status'][:60]} solve {s.get('solve_s')} wall {s['wall_s']}", flush=True)
print("BENCH_DONE")
