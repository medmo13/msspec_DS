"""Spectral-radius screen (power method) for the platform candidates, run under each material's own settings.

Writes rho_screen.csv (resumable): one row per candidate with rho, natoms, wall time, status.
Usage: python screen_rho.py [--pilot N] [--pool N]
"""
import argparse, csv, pathlib, random, sys
import platform_common as P

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "rho_screen.csv"
WORK = HERE / "work" / "rho"
FIELDS = ["source", "run_tag", "orientation_class", "ke", "natoms", "rho", "wall_s", "peak_rss_mib", "status", "note"]


def pool(n_pool, seed=20261024):
    """Stratified prod3000 pool: equal shares over orientation classes, spread over ke."""
    rows = P.load_p3000_rows()
    by = {}
    for r in rows:
        by.setdefault(r["orientation_class"], []).append(r)
    rng = random.Random(seed)
    per = max(1, n_pool // len(by))
    out = []
    for cls in sorted(by):
        cand = by[cls][:]
        rng.shuffle(cand)
        out += cand[:per]
    return out[:n_pool]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pilot", type=int, default=0)
    ap.add_argument("--pool", type=int, default=150)
    a = ap.parse_args()
    cands = pool(a.pool) + [P.bo_row(c) for c in P.CASES_NAMES()]
    if a.pilot:
        cands = cands[:a.pilot]
    done = set()
    if OUT.exists():
        with OUT.open() as f:
            done = {r["run_tag"] for r in csv.DictReader(f)}
    new = not OUT.exists()
    with OUT.open("a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS, extrasaction="ignore")
        if new:
            w.writeheader()
        for i, r in enumerate(cands, 1):
            if r["run_tag"] in done:
                continue
            if r["source"] == "prod3000":
                r["debye_qd"] = P.debye_qd_for(r["run_tag"])
            res = P.run_one(r, "rho", WORK / r["run_tag"])
            row = dict(source=r["source"], run_tag=r["run_tag"], orientation_class=r.get("orientation_class", ""),
                       ke=r["ke"], **res)
            w.writerow(row); f.flush()
            print(f"{i}/{len(cands)} {r['run_tag']} rho={res['rho']} {res['status']} {res['wall_s']}s", flush=True)


if __name__ == "__main__":
    main()
