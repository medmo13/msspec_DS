"""Pick 50 statistically diverse samples from every material with a known rho.

Pool: BO clusters (bo_rho/bo_results.csv) and prod3000 screen candidates with a value (material_platform/rho_screen.csv).
Features (standardised): log10(natoms), log10(ke), rho.
Selection: greedy maximin (farthest point) starting from the sample closest to the pool mean,
so the 50 samples cover the range of size, energy and rho instead of clustering around the mean.
Writes pool_50.csv and pool_summary.txt next to this file.
"""
import collections, csv, math, pathlib, statistics

ROOT = pathlib.Path("msspec_standard")
HERE = pathlib.Path(__file__).resolve().parent
N_POOL = 50
FIELDS = ["source", "id", "material", "ke_eV", "natoms", "rho"]

def valid(rho, natoms, ke):
    """Keep only finished runs: finite rho, positive size and energy."""
    try:
        return math.isfinite(float(rho)) and float(natoms) > 0 and float(ke) > 0
    except ValueError:
        return False

pool = []
for r in csv.DictReader((ROOT / "bo_rho" / "bo_results.csv").open()):
    if valid(r["rho"], r["natoms"], r["energy"]):
        pool.append(dict(source="BO", id=f"{r['material']}_E{r['energy']}_p{r['planes']}",
                         material=r["material"], ke_eV=float(r["energy"]), natoms=int(r["natoms"]), rho=float(r["rho"])))
for r in csv.DictReader((ROOT / "material_platform" / "rho_screen.csv").open()):
    if r["status"] == "ok" and valid(r["rho"], r["natoms"], r["ke"]):
        pool.append(dict(source="prod3000", id=r["run_tag"], material=r["run_tag"],
                         ke_eV=float(r["ke"]), natoms=int(r["natoms"]), rho=float(r["rho"])))

def feat(p):
    return [math.log10(p["natoms"]), math.log10(p["ke_eV"]), p["rho"]]

X = [feat(p) for p in pool]
cols = list(zip(*X))
mu = [statistics.fmean(c) for c in cols]
sd = [statistics.pstdev(c) or 1.0 for c in cols]
Z = [[(v - m) / s for v, m, s in zip(x, mu, sd)] for x in X]

def d2(a, b):
    return sum((u - v) ** 2 for u, v in zip(a, b))

first = min(range(len(Z)), key=lambda i: d2(Z[i], [0.0] * 3))
chosen = [first]
mind = [d2(z, Z[first]) for z in Z]
while len(chosen) < min(N_POOL, len(Z)):
    nxt = max((i for i in range(len(Z)) if i not in chosen), key=lambda i: mind[i])
    chosen.append(nxt)
    mind = [min(m, d2(z, Z[nxt])) for m, z in zip(mind, Z)]

picked = [pool[i] for i in chosen]
with (HERE / "pool_50.csv").open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=FIELDS, extrasaction="ignore")
    w.writeheader(); w.writerows(picked)

def stats(rows, label):
    rhos = [p["rho"] for p in rows]
    na = [p["natoms"] for p in rows]
    ke = [p["ke_eV"] for p in rows]
    return (f"{label}: n={len(rows)}\n"
            f"  rho  min {min(rhos):.3f}  median {statistics.median(rhos):.3f}  max {max(rhos):.3f}  "
            f"convergent(<1) {sum(r < 1 for r in rhos)}  divergent(>=1) {sum(r >= 1 for r in rhos)}\n"
            f"  natoms min {min(na)}  median {statistics.median(na):.0f}  max {max(na)}\n"
            f"  ke_eV  min {min(ke):.1f}  median {statistics.median(ke):.1f}  max {max(ke):.1f}\n"
            f"  sources {dict(collections.Counter(p['source'] for p in rows))}\n")

text = stats(pool, "FULL POOL") + "\n" + stats(picked, "PICKED 50")
(HERE / "pool_summary.txt").write_text(text)
print(text)
