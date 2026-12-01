"""One process, one solver, on the exported matrix K of one case: LU or domain sweep, CPU or GPU (PyTorch, same code path).

Clock: starts before K is read from disk and stops after X is written (t_total_s); the matrix build of MsSpec is NOT included.
t_solve_s = host matrix in memory -> solution back in host memory (device copy, factorisation, passes, copy back),
measured after one untimed warm-up on a 256 x 256 problem (library and CUDA initialisation).
Usage: python3 solve_one.py CASE lu|sweep cpu|cuda c128|c64 [--w 1.0 --ov 16 --k 3] --out FILE.json
"""
import argparse, json, struct, time
T0 = time.perf_counter()
from pathlib import Path
import numpy as np
import torch

H = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("case"); ap.add_argument("method"); ap.add_argument("device"); ap.add_argument("prec")
ap.add_argument("--w", type=float, default=1.0); ap.add_argument("--ov", type=int, default=16); ap.add_argument("--k", type=int, default=3)
ap.add_argument("--out", required=True)
a = ap.parse_args()
if a.device == "cuda" and a.prec != "c64": raise SystemExit("on the GPU use single precision (c64)")
torch.set_num_threads(14)
dev = torch.device(a.device); dt = torch.complex128 if a.prec == "c128" else torch.complex64


def sync():
    if a.device == "cuda": torch.cuda.synchronize()


def solve(Kh, Bh, groups, off):
    """Kh, Bh: host tensors (c128, column-major view of K). Returns X on the host and a dict of phase times."""
    t = time.perf_counter(); ph = {}
    A = Kh.to(dtype=dt).to(dev)
    A = A.neg_() if A.data_ptr() != Kh.data_ptr() else -A
    A.diagonal().add_(1)
    B = Bh.to(dtype=dt).to(dev)
    sync(); ph["copy_s"] = time.perf_counter() - t
    if a.method == "lu":
        LU, piv = torch.linalg.lu_factor(A)
        sync(); ph["factor_s"] = time.perf_counter() - t - ph["copy_s"]
        X = torch.linalg.lu_solve(LU, piv, B)
    else:
        doms = []
        for d in groups:
            i = torch.from_numpy(np.concatenate([np.arange(off[n], off[n + 1]) for n in d])).to(dev)
            rows = A.index_select(0, i)
            doms.append((i, rows, *torch.linalg.lu_factor(rows.index_select(1, i))))
        del A
        sync(); ph["factor_s"] = time.perf_counter() - t - ph["copy_s"]
        X = torch.zeros_like(B)
        for _ in range(a.k):
            for i, rows, LU, piv in doms:
                r = B.index_select(0, i) - rows @ X
                X.index_add_(0, i, torch.linalg.lu_solve(LU, piv, r), alpha=a.w)
    Xh = X.cpu(); sync()
    ph["solve_s"] = time.perf_counter() - t
    return Xh, ph


# untimed warm-up (initialises the device and the linear algebra libraries)
n = 256
w = torch.randn(n, n, dtype=torch.complex128) * 0.01
solve(w, torch.randn(n, 3, dtype=torch.complex128), [list(range(16))], np.arange(0, n + 1, 16))
if a.device == "cuda": torch.cuda.reset_peak_memory_stats()

D = json.loads((H / "domains.json").read_text())[a.case]
sizes = np.array(D["sizes"]); off = np.concatenate([[0], np.cumsum(sizes)]); N = int(off[-1])
f = H.parent / "ext" / "kernels" / a.case / "K.bin"
with f.open("rb") as fh:
    assert struct.unpack("<i", fh.read(4))[0] == N
    K = np.fromfile(fh, dtype="<c16", count=N * N)
Kh = torch.from_numpy(K).reshape(N, N).T.contiguous()          # file is column-major
ls = [l for l in (D["li"] - 1, D["li"] + 1) if l >= 0]
cols = [l * l + m for l in ls for m in range(2 * l + 1) if l * l + m < sizes[0]]
Bh = torch.zeros(N, len(cols), dtype=torch.complex128); Bh[cols, range(len(cols))] = 1
X, ph = solve(Kh, Bh, D["groups"][str(a.ov)], off)
Xn = X.to(torch.complex128).numpy()
res = Bh.numpy() - (Xn - Kh.numpy() @ Xn)
ref = H / "work" / f"{a.case}_Xref.npy"
if a.method == "lu" and a.device == "cpu" and a.prec == "c128" and not ref.exists(): np.save(ref, Xn)
out = Path(a.out); np.save(out.with_suffix(".npy"), Xn)
err = float(np.max(np.linalg.norm(Xn - np.load(ref), axis=0) / np.linalg.norm(np.load(ref), axis=0))) if ref.exists() else None
rec = dict(case=a.case, n=N, nrhs=len(cols), method=a.method, device=a.device, prec=a.prec,
           w=a.w if a.method == "sweep" else None, ov=a.ov if a.method == "sweep" else None, k=a.k if a.method == "sweep" else None,
           err_vs_lu=err, residual=float(np.max(np.linalg.norm(res, axis=0) / np.linalg.norm(Bh.numpy(), axis=0))),
           gpu_peak_mib=round(torch.cuda.max_memory_allocated() / 2**20, 1) if a.device == "cuda" else None,
           **{k: round(v, 4) for k, v in ph.items()}, t_total_s=round(time.perf_counter() - T0, 3))
out.write_text(json.dumps(rec)); print(json.dumps(rec))
