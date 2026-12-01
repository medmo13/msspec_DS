"""Table of the recentring study at order 3: eps_rel (%) and theta Pendry R against LU for the 8 ablation samples,
for omega 0.8 without recentring, with recentring sweep_shift 0.1 / 0.2 / 0.3, and omega 1.0. Reads ablation_results.csv
and pool_50.csv (rho of K from the power method). Prints the table and writes shift_ablation_table.csv."""
import csv, pathlib
HERE = pathlib.Path(__file__).resolve().parent
rho = {r["id"]: float(r["rho"]) for r in csv.DictReader((HERE / "pool_50.csv").open())}
abl = [r for r in csv.DictReader((HERE / "ablation_results.csv").open())]
COLS = [("omega", "0.8", "w0.8"), ("shift", "0.1", "c0.1"), ("shift", "0.2", "c0.2"), ("shift", "0.3", "c0.3"), ("omega", "1.0", "w1.0")]
SAMPLES = ["Cu3Au-L12_E6.6_p3", "Ir_E16.8_p3", "Al2O3-corundum_E56.4_p6", "SiC_E21.7_p5", "Al_E15.0_p4",
           "W_E6.0_p5", "GaAs_E5.0_p6", "Ni_E8.0_p6"]
def get(sid, factor, value):
    # omega 0.8 with no recentring is the default row (sweep_group_atoms auto = value 0)
    if factor == "omega" and value == "0.8":
        hit = [r for r in abl if r["id"] == sid and r["factor"] == "group_atoms" and r["value"] == "0"]
    else:
        hit = [r for r in abl if r["id"] == sid and r["factor"] == factor and float(r["value"]) == float(value)]
    return hit[0] if hit else None
out = []
print(f"{'sample':28s} {'rho(K)':>7s} " + " ".join(f"{c[2]:>16s}" for c in COLS))
for sid in sorted(SAMPLES, key=lambda s: rho[s]):
    cells = []
    row = dict(id=sid, rho_K=rho[sid])
    for f, v, tag in COLS:
        h = get(sid, f, v)
        e = h["rel_L2_pct"] if h else "NA"; R = h["pendry_R"] if h else "NA"
        row[f"eps_{tag}"] = e; row[f"R_{tag}"] = R
        cells.append(f"{float(e):6.2f}% R{float(R):.3f}" if h else "NA")
    out.append(row)
    print(f"{sid:28s} {rho[sid]:7.3f} " + " ".join(f"{c:>16s}" for c in cells))
with (HERE / "shift_ablation_table.csv").open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
print("wrote", HERE / "shift_ablation_table.csv")
