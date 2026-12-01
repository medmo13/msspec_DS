"""Matrix-level domain sweep on the exported K (same domains as the Fortran code), with overlap and adaptive relaxation."""
import re, struct, sys
from pathlib import Path
import numpy as np
from scipy.linalg import lu_factor, lu_solve
from scipy.sparse.linalg import LinearOperator, eigs

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "msspec_standard"))
from always_convergent_series import outward_geo_groups, default_group_atoms  # noqa: E402


def load(sid):
    d = HERE / "kernels" / sid
    raw = np.memmap(d / "K.bin", dtype=np.uint8, mode="r")
    n = struct.unpack("<i", raw[:4].tobytes())[0]
    K = np.frombuffer(raw, dtype="<c16", offset=4, count=n * n).reshape((n, n), order="F")
    atoms = [l.split() for l in (d / "cluster.clu").read_text().splitlines()[1:] if l.strip()]
    xyz = np.array([[float(v) for v in a[3:6]] for a in atoms]); proto = [int(a[6]) for a in atoms]
    log = (d / "stdout.log").read_text(errors="replace")
    lmax = {int(p): int(l) for p, l in re.findall(r"PROTOTYPICAL ATOM No\s+(\d+)\s+INITIAL LMAX =\s*\d+\s+FINAL LMAX =\s*(\d+)", log)}
    if not lmax:
        lmax = {int(p): int(l) for l, p in re.findall(r"lmax =\s*(\d+) on center =\s*(\d+)", log)}
    sizes = np.array([(lmax[p] + 1) ** 2 for p in proto])
    assert sizes.sum() == n, (sid, sizes.sum(), n)
    level = re.search(r"_level_edge\('(\d)([spdf])", (d / "run.py").read_text())
    return K, sizes, xyz, "spdf".index(level.group(2))


def extend(groups, xyz, ov):
    """For each domain, add the ov atoms outside it with the largest sum of 1/r to its members."""
    out = []
    for g in groups:
        rest = [a for a in range(len(xyz)) if a not in set(g)]
        sc = [np.sum(1.0 / np.linalg.norm(xyz[g] - xyz[a], axis=1)) for a in rest]
        order = sorted(range(len(rest)), key=lambda i: (-round(float(sc[i]), 9), tuple(np.rint(1e4 * (xyz[rest[i]] - xyz[0])).astype(int))))
        out.append(list(g) + [rest[i] for i in order[:ov]])
    return out


class Sweep:
    def __init__(self, K, sizes, xyz, g=0, ov=0, restricted=False, sid=None):
        n = len(K); off = np.concatenate([[0], np.cumsum(sizes)])
        self.A = -np.array(K, order="C"); self.A[np.diag_indices(n)] += 1.0
        self.n = n; nat = len(sizes)
        groups = outward_geo_groups(xyz, g if g else default_group_atoms(nat))
        groups = [sorted(x) for x in groups]
        f = HERE / "verbose" / str(sid) / "groups.txt"
        if not g and sid and f.exists():      # the domains printed by the Fortran run (default g)
            groups = [[int(a) for a in l.split()] for l in f.read_text().split("\n") if l]
        ext = extend(groups, xyz, ov) if ov else groups
        idx = lambda atoms: np.concatenate([np.arange(off[a], off[a + 1]) for a in atoms])
        self.dom = []
        for own, e in zip(groups, ext):
            e = sorted(e); i = idx(e)
            keep = np.isin(i, idx(own)) if restricted else np.ones(len(i), bool)
            # rows of the domain are contiguous copies so one pass costs one product with the rows of the extended domains
            self.dom.append((i, self.A[i], lu_factor(self.A[np.ix_(i, i)]), keep))
        self.rows = sum(len(d[0]) for d in self.dom) / n        # cost of one pass in units of one operator pass
        self.ng = len(self.dom)

    def one(self, X, B, w):
        X = X.copy()
        for i, rows, lu, keep in self.dom:
            r = (0 if B is None else B[i]) - rows @ X
            c = w * lu_solve(lu, r)
            X[i[keep]] += c[keep]
        return X

    def rho(self, w, tol=1e-3, k=4):
        op = LinearOperator((self.n, self.n), matvec=lambda v: self.one(v.reshape(-1, 1), None, w).ravel(), dtype=complex)
        v0 = np.exp(1j * np.arange(self.n) * 0.37)
        ev = eigs(op, k=k, which="LM", tol=tol, ncv=40, v0=v0, return_eigenvectors=False, maxiter=200)
        return ev[np.argsort(-abs(ev))]

    def residual(self, X, B):
        r = B - self.A @ X
        return float(np.max(np.linalg.norm(r, axis=0) / np.linalg.norm(B, axis=0)))


def rhs(sizes, ls):
    n = int(np.sum(sizes))
    cols = [l * l + m for l in ls for m in range(2 * l + 1) if l * l + m < sizes[0]]
    B = np.zeros((n, len(cols)), complex); B[cols, range(len(cols))] = 1
    return B
