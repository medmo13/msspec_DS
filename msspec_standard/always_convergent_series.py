"""Always-convergent reformulation of the multiple-scattering series.

Instead of expanding (I-K)^-1 = sum K^n (divergent when rho(K) > 1), expand the
normal equation  (A^H A) x = A^H b,  A = I - K.  A^H A is Hermitian positive
definite with spectrum in [lo, hi] subset (0, inf), so the Landweber series
with alpha < 2/hi has rho = max|1 - alpha*s| < 1 for every invertible A, and
the Chebyshev weighting reaches (sqrt(k)-1)/(sqrt(k)+1), k = hi/lo.
Research prototype; not wired to the production Fortran.
"""

from __future__ import annotations

import numpy as np


def system_matrix(kernel: np.ndarray) -> np.ndarray:
    """Return A = I - K."""
    return np.eye(kernel.shape[0], dtype=np.result_type(kernel, complex)) - kernel


def extreme_singular_values(A: np.ndarray, safety: float = 1.05):
    """Return (lo, hi) bounds of the spectrum of A^H A.

    A is dense, so use a subset symmetric eigensolver on A^H A for both ends
    (no shift-invert with an inner iterative solve). hi is inflated by
    `safety` so alpha=1/hi stays inside (0, 2/sigma_max^2).
    """
    from scipy.linalg import eigh
    n = A.shape[0]
    N = A.conj().T @ A
    lo = float(eigh(N, subset_by_index=[0, 0], eigvals_only=True)[0])
    hi = float(eigh(N, subset_by_index=[n - 1, n - 1], eigvals_only=True)[0])
    return lo, hi * safety


def landweber_series(A: np.ndarray, b: np.ndarray, order: int,
                     alpha: float) -> list[np.ndarray]:
    """Partial sums x_m = alpha * sum_{n<m} (I - alpha A^H A)^n A^H b."""
    x = np.zeros_like(b)
    history = [x]
    for _ in range(order):
        x = x + alpha * (A.conj().T @ (b - A @ x))
        history.append(x)
    return history


def chebyshev_normal_series(A: np.ndarray, b: np.ndarray, order: int,
                            lo: float, hi: float):
    """Chebyshev-accelerated iteration on A^H A x = A^H b over [lo, hi].

    Returns (history, rate) with rate = (sqrt(k)-1)/(sqrt(k)+1).
    """
    theta, delta = (hi + lo) / 2, (hi - lo) / 2
    sigma = theta / delta
    rhs = A.conj().T @ b
    normal = lambda v: A.conj().T @ (A @ v)
    x = np.zeros_like(b)
    r = rhs.copy()
    d = r / theta
    rho_old = 1.0 / sigma
    history = [x]
    for _ in range(order):
        x = x + d
        history.append(x)
        r = r - normal(d)
        rho_new = 1.0 / (2 * sigma - rho_old)
        d = rho_new * rho_old * d + (2 * rho_new / delta) * r
        rho_old = rho_new
    k = hi / lo
    return history, (np.sqrt(k) - 1) / (np.sqrt(k) + 1)


def block_jacobi(A: np.ndarray, block_size: int):
    """Return P = blockdiag(A_ii)^-1 or None if n is not a block multiple."""
    n = A.shape[0]
    if block_size <= 0 or n % block_size:
        return None
    P = np.zeros_like(A)
    for s in range(0, n, block_size):
        sl = slice(s, s + block_size)
        P[sl, sl] = np.linalg.inv(A[sl, sl])
    return P


def guaranteed_rho(A: np.ndarray, alpha: float) -> float:
    """Exact spectral radius of I - alpha A^H A (small kernels)."""
    w = np.linalg.eigvalsh(A.conj().T @ A)
    return float(np.max(np.abs(1 - alpha * w)))


def _offsets(n: int, block_size):
    """Block offsets for a uniform int block size or a sequence of sizes."""
    if np.ndim(block_size) == 0:
        if block_size <= 0 or n % block_size:
            raise ValueError("n must be a multiple of block_size")
        sizes = [int(block_size)] * (n // int(block_size))
    else:
        sizes = [int(v) for v in block_size]
        if sum(sizes) != n:
            raise ValueError("block sizes must sum to n")
    return np.concatenate([[0], np.cumsum(sizes)])


def block_sweep_operators(A: np.ndarray, block_size, order=None):
    """Return (perm, L, Ap) for the block Gauss-Seidel splitting of A.

    block_size is an int or a per-atom sequence of block sizes. A is permuted
    atom-wise by `order` (default: file order). L is the block lower triangle
    of the permuted matrix, including its diagonal blocks, so the sweep
    preconditioner is P = L^-1 and the iteration is x <- x + L^-1 (b - A x).
    """
    n = A.shape[0]
    off = _offsets(n, block_size)
    na = len(off) - 1
    order = list(range(na)) if order is None else list(order)
    perm = np.concatenate([np.arange(off[a], off[a + 1]) for a in order])
    Ap = A[np.ix_(perm, perm)]
    sizes = np.diff(off)[order]
    poff = np.concatenate([[0], np.cumsum(sizes)])
    L = np.zeros_like(Ap)
    for i in range(na):
        L[poff[i]:poff[i + 1], :poff[i + 1]] = Ap[poff[i]:poff[i + 1], :poff[i + 1]]
    return perm, L, Ap


def sweep_series(A: np.ndarray, b: np.ndarray, block_size, order: int,
                 atom_order=None):
    """Block Gauss-Seidel series: x_{m+1} = x_m + L^-1 (b - A x_m).

    One order costs one pass over the kernel. Returns the history in the
    original index space.
    """
    from scipy.linalg import solve_triangular
    perm, L, Ap = block_sweep_operators(A, block_size, atom_order)
    inv = np.empty_like(perm)
    inv[perm] = np.arange(len(perm))
    bp = b[perm]
    x = np.zeros_like(bp)
    history = [x[inv]]
    for _ in range(order):
        r = bp - Ap @ x
        x = x + solve_triangular(L, r, lower=True)
        history.append(x[inv])
    return history


def certified_series(A: np.ndarray, b: np.ndarray, block_size,
                     order: int, atom_order=None, window: int = 4,
                     tol_factor: float = 0.95):
    """Sweep series with a runtime contraction check and guaranteed fallback.

    Run the sweep. If the residual norm has not dropped by `tol_factor`
    on average over each `window` orders, restart from zero with the
    Chebyshev normal-equation series (guaranteed rho < 1).
    Returns (history, method) with method "sweep" or "normal-equation".
    """
    history = sweep_series(A, b, block_size, order, atom_order)
    res = [np.linalg.norm(b - A @ h) for h in history]
    ok = all(res[i + window] <= tol_factor ** window * res[i] * 1.0 + 1e-14
             for i in range(0, len(res) - window, window))
    if ok:
        return history, "sweep"
    lo, hi = extreme_singular_values(A)
    hist, _ = chebyshev_normal_series(A, b, order, lo, hi / 1.05)
    return hist, "normal-equation"


# ---------------------------------------------------------------------------
# Round 2: numerical-range step, preconditioned form, deflation, SOR / SSOR
# ---------------------------------------------------------------------------

def numerical_range_step(A: np.ndarray, n_angles: int = 64):
    """Complex Richardson step with a proven norm bound, or None.

    If 0 is not in the numerical range W(A), then for some angle t the
    Hermitian part of exp(it) A has a smallest eigenvalue d > 0. With
    alpha = exp(it) d / ||A||^2 the iteration x <- x + alpha (b - A x) obeys
    ||I - alpha A||_2 <= sqrt(1 - d^2 / ||A||^2) < 1.
    Returns (alpha, bound, d) or None. The angle grid only gives a lower
    bound on the true distance of 0 from W(A), so the bound stays valid.
    """
    from scipy.linalg import eigh
    n = A.shape[0]
    best_d, best_t = -np.inf, 0.0
    for t in np.linspace(0, 2 * np.pi, n_angles, endpoint=False):
        B = np.exp(1j * t) * A
        H = (B + B.conj().T) / 2
        d = float(eigh(H, subset_by_index=[0, 0], eigvals_only=True)[0])
        if d > best_d:
            best_d, best_t = d, t
    if best_d <= 0:
        return None
    _, hi = extreme_singular_values(A, safety=1.0)
    alpha = np.exp(1j * best_t) * best_d / hi
    return alpha, float(np.sqrt(1 - best_d ** 2 / hi)), best_d


def richardson_series(A: np.ndarray, b: np.ndarray, alpha: complex,
                      order: int) -> list[np.ndarray]:
    """x <- x + alpha (b - A x)."""
    x = np.zeros_like(b)
    history = [x]
    for _ in range(order):
        x = x + alpha * (b - A @ x)
        history.append(x)
    return history


def sweep_system(A: np.ndarray, b: np.ndarray, block_size, atom_order=None):
    """Return (M, c, perm) with M = L^-1 A_p and c = L^-1 b_p (permuted).

    The sweep series is Richardson (alpha = 1) on M x = c. Map a solution back
    with x[perm] = y.
    """
    from scipy.linalg import solve_triangular
    perm, L, Ap = block_sweep_operators(A, block_size, atom_order)
    M = solve_triangular(L, Ap, lower=True)
    c = solve_triangular(L, b[perm], lower=True)
    return M, c, perm


def deflated_series(G: np.ndarray, c: np.ndarray, k: int, order: int):
    """Solve x = G x + c with the k largest-|lambda| modes of G removed.

    Weinberg-style deflation: the spectral projector Pi onto the k dominant
    right/left eigenvectors is applied exactly, and the series y <- (I-Pi) G y
    + (I-Pi) c runs on the rest, with rate |lambda_{k+1}|.
    Returns (history, info) with info = dict(removed, rho_after, cond).
    """
    from scipy.sparse.linalg import eigs
    n = G.shape[0]
    if k == 0:
        x = np.zeros_like(c)
        hist = [x]
        for _ in range(order):
            x = G @ x + c
            hist.append(x)
        w = np.linalg.eigvals(G)
        return hist, dict(removed=np.array([]), rho_after=float(np.max(np.abs(w))), cond=1.0)
    kk = min(k + 1, n - 2)
    wr, V = eigs(G, k=kk, which="LM")
    wl, U = eigs(G.conj().T, k=kk, which="LM")
    ir = np.argsort(-np.abs(wr)); il = np.argsort(-np.abs(wl))
    wr, V = wr[ir], V[:, ir]; U = U[:, il]
    lam = wr[:k]
    Vk, Uk = V[:, :k], U[:, :k]
    S = Uk.conj().T @ Vk
    cond = float(np.linalg.cond(S))
    S_inv = np.linalg.inv(S)
    proj = lambda v: Vk @ (S_inv @ (Uk.conj().T @ v))
    pc = S_inv @ (Uk.conj().T @ c)
    x1 = Vk @ (pc / (1 - lam)[:, None] if c.ndim == 2 else pc / (1 - lam))
    c2 = c - proj(c)
    y = np.zeros_like(c)
    hist = [x1.copy()]
    for _ in range(order):
        gy = G @ y
        y = gy - proj(gy) + c2
        hist.append(x1 + y)
    return hist, dict(removed=lam, rho_after=float(abs(wr[k])) if kk > k else 0.0, cond=cond)


def sor_sweep_series(A: np.ndarray, b: np.ndarray, block_size, order: int,
                     omega: float = 1.0, symmetric: bool = False,
                     atom_order=None):
    """Block SOR (or forward + backward SSOR) series.

    Forward half step: x += (I/omega + Ls)^-1 r, Ls = strict block lower part of A.
    With symmetric=True a backward half step (I/omega + Us)^-1 follows, so one
    order costs two passes. Returns the history in the original index space.
    """
    from scipy.linalg import solve_triangular
    perm, L, Ap = block_sweep_operators(A, block_size, atom_order)
    n = Ap.shape[0]
    off = _offsets(n, block_size)
    sizes = np.diff(off)[list(range(len(off) - 1)) if atom_order is None else list(atom_order)]
    poff = np.concatenate([[0], np.cumsum(sizes)])
    Ls = L.copy(); Us = np.zeros_like(Ap)
    for i in range(len(sizes)):
        Ls[poff[i]:poff[i + 1], poff[i]:poff[i + 1]] = 0
        Us[poff[i]:poff[i + 1], poff[i + 1]:] = Ap[poff[i]:poff[i + 1], poff[i + 1]:]
    eye = np.eye(n) / omega
    Lw, Uw = eye + Ls, eye + Us
    inv = np.empty_like(perm); inv[perm] = np.arange(n)
    bp = b[perm]; x = np.zeros_like(bp); hist = [x[inv]]
    for _ in range(order):
        x = x + solve_triangular(Lw, bp - Ap @ x, lower=True)
        if symmetric:
            x = x + solve_triangular(Uw, bp - Ap @ x, lower=False)
        hist.append(x[inv])
    return hist


# ---------------------------------------------------------------------------
# Round 3: group (plane / patch) sweeps, coupling ordering, exact core, RRE
# ---------------------------------------------------------------------------

def plane_groups(xyz: np.ndarray, tol: float = 0.05, descending: bool = False):
    """Atom indices grouped by plane (equal z within tol), ordered by z."""
    z = np.asarray(xyz)[:, 2]
    order = np.argsort(z, kind="stable")
    planes, cur, zref = [], [], None
    for i in order:
        if zref is None or abs(z[i] - zref) <= tol:
            cur.append(int(i))
            zref = z[i] if zref is None else zref
        else:
            planes.append(sorted(cur)); cur = [int(i)]; zref = z[i]
    if cur:
        planes.append(sorted(cur))
    return planes[::-1] if descending else planes


def block_norms(K: np.ndarray, block_size) -> np.ndarray:
    """C[i, j] = spectral-ish (Frobenius) norm of block K_ij."""
    off = _offsets(K.shape[0], block_size)
    na = len(off) - 1
    C = np.zeros((na, na))
    for i in range(na):
        for j in range(na):
            C[i, j] = np.linalg.norm(K[off[i]:off[i + 1], off[j]:off[j + 1]])
    return C


def patch_groups(C: np.ndarray, k: int):
    """One patch per atom: the atom plus its k strongest-coupled neighbours."""
    S = C + C.T
    na = S.shape[0]
    groups = []
    for i in range(na):
        nb = [int(j) for j in np.argsort(-S[i]) if j != i][:k]
        groups.append(sorted([i] + nb))
    return groups


def coupling_order(C: np.ndarray):
    """Atom order that puts strong hops forward (Eades-Lin-Smyth heuristic).

    C[i, j] is the strength of the hop j -> i. The atom with the largest
    (outgoing - incoming) strength among the remaining atoms goes next.
    """
    W = C.T.copy()  # W[j, i]: hop j -> i
    np.fill_diagonal(W, 0.0)
    left = list(range(W.shape[0]))
    order = []
    while left:
        sub = W[np.ix_(left, left)]
        score = sub.sum(axis=1) - sub.sum(axis=0)
        pick = left[int(np.argmax(score))]
        order.append(pick)
        left.remove(pick)
    return order


def forward_weight(C: np.ndarray, order) -> float:
    """Fraction of total hop strength that moves forward in the given order."""
    pos = np.empty(len(order), dtype=int)
    pos[list(order)] = np.arange(len(order))
    fwd = tot = 0.0
    for i in range(C.shape[0]):
        for j in range(C.shape[1]):
            if i != j:
                tot += C[i, j]
                if pos[i] > pos[j]:
                    fwd += C[i, j]
    return fwd / tot


def group_sweep_series(A: np.ndarray, b: np.ndarray, block_size, groups,
                       order: int, omega: float = 1.0, symmetric: bool = False,
                       x0=None):
    """Multiplicative Schwarz series with exact local solves.

    For each group G in turn: x_G += omega * A_GG^-1 (b_G - (A x)_G).
    Groups may overlap. symmetric=True follows each forward pass by a
    backward pass over the groups. Returns (history, passes_per_order), where
    passes counts rows of A applied relative to one full pass (overlap and
    the backward pass both raise it).
    """
    n = A.shape[0]
    off = _offsets(n, block_size)
    na = len(off) - 1
    idx = [np.concatenate([np.arange(off[a], off[a + 1]) for a in g]) for g in groups]
    lu = [np.linalg.inv(A[np.ix_(ix, ix)]) for ix in idx]
    x = np.zeros_like(b) if x0 is None else x0.copy()
    hist = [x.copy()]
    seq = list(range(len(groups)))
    if symmetric:
        seq = seq + seq[::-1]
    rows = sum(len(ix) for ix in idx) / n * (2 if symmetric else 1)
    for _ in range(order):
        for g in seq:
            ix = idx[g]
            r = b[ix] - A[ix, :] @ x
            x[ix] += omega * (lu[g] @ r)
        hist.append(x.copy())
    return hist, rows


def core_start(A: np.ndarray, b: np.ndarray, block_size, xyz: np.ndarray,
               radius: float):
    """Exact solve on the atoms within `radius` of atom 0 (the emitter)."""
    n = A.shape[0]
    off = _offsets(n, block_size)
    d = np.linalg.norm(np.asarray(xyz) - np.asarray(xyz)[0], axis=1)
    core = [a for a in range(len(off) - 1) if d[a] <= radius]
    ix = np.concatenate([np.arange(off[a], off[a + 1]) for a in core])
    x0 = np.zeros_like(b)
    x0[ix] = np.linalg.solve(A[np.ix_(ix, ix)], b[ix])
    return x0, len(core)


def rre(history, k: int, reg: float = 1e-12):
    """Reduced rank extrapolation of order k from x_0..x_{k+1}, per column.

    Minimizes ||sum_i g_i (x_{i+1} - x_i)|| subject to sum g_i = 1 and returns
    sum_i g_i x_i. history is a list of arrays (n,) or (n, m).
    """
    X = [np.asarray(h) for h in history[:k + 2]]
    if len(X) < k + 2:
        raise ValueError("need k+2 iterates")
    one_d = X[0].ndim == 1
    if one_d:
        X = [x[:, None] for x in X]
    out = np.zeros_like(X[0])
    for c in range(X[0].shape[1]):
        U = np.column_stack([X[i + 1][:, c] - X[i][:, c] for i in range(k + 1)])
        G = U.conj().T @ U
        G = G + reg * np.trace(G).real / (k + 1) * np.eye(k + 1)
        y = np.linalg.solve(G, np.ones(k + 1))
        g = y / y.sum()
        out[:, c] = sum(g[i] * X[i][:, c] for i in range(k + 1))
    return out[:, 0] if one_d else out


def partition_groups(C: np.ndarray, g: int):
    """Non-overlapping groups of up to g atoms, grown greedily by coupling."""
    S = C + C.T
    left = set(range(S.shape[0]))
    groups = []
    while left:
        seed = min(left)
        grp = [seed]
        left.discard(seed)
        while len(grp) < g and left:
            nxt = max(left, key=lambda j: sum(S[j, i] for i in grp))
            grp.append(nxt)
            left.discard(nxt)
        groups.append(sorted(grp))
    return groups


def z_order(xyz: np.ndarray, descending: bool = False):
    """Atom order by z (ascending = toward the surface / detector)."""
    o = list(np.argsort(np.asarray(xyz)[:, 2], kind="stable"))
    return o[::-1] if descending else o


def zpartition_groups(C: np.ndarray, xyz: np.ndarray, g: int, descending: bool = False):
    """Coupling partition, then groups ordered by mean z (toward the detector)."""
    groups = partition_groups(C, g)
    z = np.asarray(xyz)[:, 2]
    groups.sort(key=lambda grp: float(np.mean(z[grp])), reverse=descending)
    return groups


def plane_partition_groups(C: np.ndarray, xyz: np.ndarray, g: int, descending: bool = False):
    """Partition inside each plane (groups never straddle planes), planes ordered by z."""
    out = []
    for plane in plane_groups(xyz, descending=descending):
        sub = C[np.ix_(plane, plane)]
        for grp in partition_groups(sub, g):
            out.append(sorted(plane[i] for i in grp))
    return out


def local_cost(groups, block_size, n: int):
    """(largest local system, sum of m^3 relative to n^3) for exact group solves."""
    off = _offsets(n, block_size)
    dims = [sum(int(off[a + 1] - off[a]) for a in g) for g in groups]
    return max(dims), float(sum(m ** 3 for m in dims)) / float(n) ** 3


def shell_groups(xyz: np.ndarray, tol: float = 0.15, inward: bool = False):
    """Atoms grouped by distance from atom 0 (the emitter); outward by default."""
    d = np.linalg.norm(np.asarray(xyz) - np.asarray(xyz)[0], axis=1)
    order = np.argsort(d, kind="stable")
    shells, cur, ref = [], [], None
    for i in order:
        if ref is None or d[i] - ref <= tol:
            cur.append(int(i))
            ref = d[i] if ref is None else ref
        else:
            shells.append(sorted(cur)); cur = [int(i)]; ref = d[i]
    if cur:
        shells.append(sorted(cur))
    return shells[::-1] if inward else shells


def outward_plane_groups(xyz: np.ndarray, tol: float = 0.05, inward: bool = False):
    """Planes ordered by |z - z_emitter| (emitter plane first); ties: above first."""
    xyz = np.asarray(xyz)
    planes = plane_groups(xyz, tol)
    z0 = xyz[0, 2]
    key = lambda p: (round(abs(float(np.mean(xyz[p, 2])) - z0), 3), -float(np.mean(xyz[p, 2])))
    planes.sort(key=key)
    return planes[::-1] if inward else planes


def outward_partition_groups(C: np.ndarray, xyz: np.ndarray, g: int):
    """Coupling partition (groups of up to g atoms), ordered outward from atom 0."""
    d = np.linalg.norm(np.asarray(xyz) - np.asarray(xyz)[0], axis=1)
    groups = partition_groups(C, g)
    groups.sort(key=lambda grp: float(np.min(d[grp])))
    return groups


def shell_partition_groups(C: np.ndarray, xyz: np.ndarray, g: int, tol: float = 0.15):
    """Shells outward from the emitter, each split into coupling groups of up to g atoms."""
    out = []
    for shell in shell_groups(xyz, tol):
        sub = C[np.ix_(shell, shell)]
        for grp in partition_groups(sub, g):
            out.append(sorted(shell[i] for i in grp))
    return out


def default_group_atoms(nat: int) -> int:
    """Group size rule used by the Fortran group sweep: aim for about 3 groups, 8..32 atoms."""
    return min(32, max(8, (nat + 2) // 3))


def outward_geo_groups(xyz: np.ndarray, g: int, legacy: bool = False):
    """Outward domain decomposition from geometry only (no matrix entries).

    Each group is seeded at the remaining atom nearest to atom 0 (the emitter)
    and grown by repeatedly adding the atom with the largest sum of 1/r to the
    current members. Groups come out ordered outward from the emitter.
    Mirror of MS_SWEEP_GROUPS (Fortran): distances within 1e-6 and scores
    within a relative 1e-9 are ties, broken by the emitter-relative
    coordinates rounded to 1e-4 (x, then y, then z), so the groups do not
    depend on the atom order. legacy=True gives the old lowest-index rule.
    """
    xyz = np.asarray(xyz, dtype=float)
    na = len(xyz)
    rel = xyz - xyz[0]
    key = [tuple(k) for k in np.rint(1e4 * rel).astype(int)]
    r = np.linalg.norm(xyz[:, None, :] - xyz[None, :, :], axis=2)
    np.fill_diagonal(r, np.inf)
    inv = 1.0 / r
    d0 = np.linalg.norm(rel, axis=1)
    left = list(range(na))
    groups = []
    while left:
        seed = None
        for a in left:
            if seed is None:
                seed = a
            elif legacy:
                seed = a if d0[a] < d0[seed] else seed
            elif d0[a] < d0[seed] - 1e-6 or (abs(d0[a] - d0[seed]) <= 1e-6 and key[a] < key[seed]):
                seed = a
        grp = [seed]
        left.remove(seed)
        score = inv[:, seed].copy()
        while len(grp) < g and left:
            nxt = None
            for a in left:
                if nxt is None:
                    nxt = a
                    continue
                tol = 1e-9 * max(abs(score[a]), abs(score[nxt]))
                if legacy:
                    better = score[a] > score[nxt]
                else:
                    better = score[a] > score[nxt] + tol or (abs(score[a] - score[nxt]) <= tol and key[a] < key[nxt])
                if better:
                    nxt = a
            grp.append(nxt)
            left.remove(nxt)
            score += inv[:, nxt]
        groups.append(sorted(grp))
    return groups
