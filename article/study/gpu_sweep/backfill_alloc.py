"""Add the column alloc_mib (device memory allocated by the back end, from its log) to a one-repetition CSV of bench.py."""
import csv, pathlib, re, sys
H = pathlib.Path(__file__).resolve().parent; p = H / f"{sys.argv[1]}.csv"
rows = list(csv.DictReader(p.open())); fields = list(rows[0])
if "alloc_mib" not in fields: fields.insert(fields.index("gpu_peak_mib") + 1, "alloc_mib")
n = 0
for r in rows:
    r.setdefault("alloc_mib", "")
    if r["cfg"].startswith("gpu"):
        assert r["rep"] == "1"
        log = (H / "runs" / r["case"] / r["cfg"] / "stdout.log").read_text()
        m = re.search(r"total=([\d.]+) peak_alloc_mib=([\d.]+)", log)
        assert float(m.group(1)) == float(r["solver_s"]), (r["case"], r["cfg"])   # same run as the CSV row
        r["alloc_mib"] = m.group(2); n += 1
with p.open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(rows)
print("filled", n, "of", len(rows))
