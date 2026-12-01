"""Pick 10 diverse P100 cases: 5 high + 5 low stratum, greedy max-min distance on (log ke, log natoms, rho), one per material."""
import csv, re, numpy as np
c = {}
for r in csv.DictReader(open('external/MsSpec_GRMES/runs/p100/rows.csv')): c.setdefault(r['case'], r)
C = [dict(case=k, mat=re.search(r'ke_[\d.]+_(.+?)_o_', r['run_tag']).group(1), ke=float(r['ke']), n=int(r['natoms']), rho=float(r['rho']), st=r['stratum']) for k, r in c.items()]
X = np.array([[np.log(x['ke']), np.log(x['n']), x['rho']] for x in C]); X = (X - X.mean(0)) / X.std(0)
pick = []
for st in ('high', 'low'):
    idx = [i for i, x in enumerate(C) if x['st'] == st]
    sel = [min(idx, key=lambda i: C[i]['ke'])]          # start at lowest energy
    while len(sel) < 5:
        used = {C[i]['mat'].split('_')[0] for i in sel}
        cand = [i for i in idx if i not in sel and C[i]['mat'].split('_')[0] not in used]
        sel.append(max(cand, key=lambda i: min(np.linalg.norm(X[i] - X[j]) for j in sel + pick)))
    pick += sel
for i in pick: print(C[i])
print(','.join(C[i]['case'] for i in pick))
