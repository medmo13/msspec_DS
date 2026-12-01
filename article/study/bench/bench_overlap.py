"""End-to-end wall time and peak memory: LU against the domain sweep without and with overlap, 8 hard cases.

One process per run under /usr/bin/time (start of the Python process to the written result). For each case: one untimed
warm-up run, then 3 repetitions with the method order shuffled in each repetition (seed 0). Output: bench_overlap.csv."""
import csv, random, sys
from pathlib import Path
H = Path(__file__).resolve().parent; sys.path.insert(0, str(H.parent))
import run_ext as X  # noqa: E402
S, R = X.S, X.R
METHODS = {"LU": None, "sweep6_plain": ("0.8", "0", "0", "0", 6), "sweep3_ov32": ("0.8", "0", "32", "0", 3),
           "sweep6_ov32": ("0.8", "0", "32", "0", 6), "sweep6_ov16_adapt": ("0.8", "0", "16", "1", 6)}


def one(r, name):
    R.RUNS_T = H / "runs" / name
    cfg = METHODS[name]
    if cfg is None: return R.run(r, "LU")
    X._par.update(omega=cfg[0], g=cfg[1], overlap=cfg[2], adaptive=cfg[3])
    return R.run(r, f"sweep{cfg[4]}")


def main():
    rows = {r["id"]: r for r in S.all_cases()}
    ids = [x["id"] for x in csv.DictReader((H.parent / "ext" / "kernels.csv").open())]
    out = H / "bench_overlap.csv"; fields = ["id", "method", "rep", "order", "status", "wall_s", "peak_rss_mib"]
    rng = random.Random(0); total = len(ids) * len(METHODS) * 3; n = 0
    with out.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields); w.writeheader()
        for cid in ids:
            one(rows[cid], "LU")                       # untimed warm-up (file cache)
            for rep in (1, 2, 3):
                order = list(METHODS); rng.shuffle(order)
                for pos, name in enumerate(order):
                    s = one(rows[cid], name); n += 1
                    w.writerow(dict(id=cid, method=name, rep=rep, order=pos, status=s["status"], wall_s=s["wall_s"], peak_rss_mib=s["peak_rss_mib"])); f.flush()
                    print(f"[{n}/{total} {100 * n // total}%] {cid[:24]} {name} rep{rep} {s['status']} {s['wall_s']} s {s['peak_rss_mib']} MiB", flush=True)


if __name__ == "__main__":
    main()
