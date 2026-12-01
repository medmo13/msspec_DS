import re
from sweeplib import *
K,sizes,xyz,li=load("SrTiO3_E5.0_p6")
S=Sweep(K,sizes,xyz)
m=[len(d[0]) for d in S.dom]
print("python: max local",max(m),"factor MiB",sum(x*x for x in m)*16/2**20, m)
lg=(HERE.parent/"param_runs/w0.8_g0/SrTiO3_E5.0_p6/sweep6/stdout.log").read_text()
print(re.findall(r"MSSPEC_SWEEP_GRP.*",lg))
for f in (HERE/"kernels/SrTiO3_E5.0_p6/run.py", HERE.parent/"param_runs/w0.8_g0/SrTiO3_E5.0_p6/sweep6/run.py"):
    print(f); print(f.read_text())
print(sorted(set(sizes)), sizes[:5])
for ls in ([1],[3],[1,3]):
    B=rhs(sizes,ls); X=np.zeros_like(B)
    for _ in range(6): X=S.one(X,B,0.8)
    r=B-S.A@X; print(ls, np.round(np.linalg.norm(r,axis=0),5))
