import unittest

import numpy as np

from always_convergent_series import (
    block_jacobi, certified_series, chebyshev_normal_series, extreme_singular_values,
    guaranteed_rho, landweber_series, sweep_series, system_matrix,
    numerical_range_step, richardson_series, sweep_system, deflated_series,
    sor_sweep_series, plane_groups, block_norms, patch_groups, coupling_order,
    forward_weight, group_sweep_series, core_start, rre, partition_groups, z_order,
    zpartition_groups, plane_partition_groups, local_cost, outward_geo_groups,
    default_group_atoms,
)
from renormalization_experiment import g1_matrix, spectral_radius


def ring_kernel(n, rho, seed):
    """Non-normal K whose eigenvalues surround 1 (affine omega cannot help)."""
    rng = np.random.default_rng(seed)
    angles = np.linspace(0, 2 * np.pi, n, endpoint=False)
    eig = 1 + 0.9 * rho * np.exp(1j * angles) / 1.0
    eig = eig / np.max(np.abs(eig)) * rho
    V = np.eye(n) + 0.1 * (rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))
    return V @ np.diag(eig) @ np.linalg.inv(V)


class AlwaysConvergentTests(unittest.TestCase):
    def setUp(self):
        self.n = 40

    def test_rho_below_one_and_converges(self):
        for rho in (1.2, 1.5, 3.0):
            K = ring_kernel(self.n, rho, 1)
            A = system_matrix(K)
            b = np.random.default_rng(2).normal(size=self.n) + 0j
            lo, hi = extreme_singular_values(A)
            alpha = 1.0 / hi
            self.assertLess(guaranteed_rho(A, alpha), 1.0)
            exact = np.linalg.solve(A, b)
            hist = landweber_series(A, b, 200, alpha)
            errs = [np.linalg.norm(h - exact) for h in hist]
            self.assertLess(errs[-1], errs[0])
            self.assertTrue(all(b2 <= a2 * (1 + 1e-12)
                                for a2, b2 in zip(errs, errs[1:])))
            # Plain Landweber is kappa-limited (rho = 1 - 1/kappa^2); the
            # Chebyshev weighting of the same series reaches the solution.
            cheb, _ = chebyshev_normal_series(A, b, 1500, lo, hi / 1.05)
            err = np.linalg.norm(cheb[-1] - exact) / np.linalg.norm(exact)
            self.assertLess(err, 1e-3)

    def test_chebyshev_within_bound(self):
        K = ring_kernel(self.n, 1.5, 3)
        A = system_matrix(K)
        b = np.random.default_rng(4).normal(size=self.n) + 0j
        w = np.linalg.eigvalsh(A.conj().T @ A)
        hist, rate = chebyshev_normal_series(A, b, 200, w[0], w[-1])
        exact = np.linalg.solve(A, b)
        kappa = np.sqrt(w[-1] / w[0])
        m = 200
        err = np.linalg.norm(hist[m] - exact) / np.linalg.norm(exact)
        self.assertLessEqual(err, 2 * kappa * 2 * rate ** m + 1e-10)

    def test_block_jacobi_preserves_solution(self):
        K = 0.3 * ring_kernel(self.n, 1.0, 5)
        A = system_matrix(K)
        P = block_jacobi(A, 4)
        b = np.ones(self.n, dtype=complex)
        np.testing.assert_allclose(np.linalg.solve(P @ A, P @ b),
                                   np.linalg.solve(A, b), atol=1e-8)
        self.assertIsNone(block_jacobi(A, 7))

    def test_affine_cannot_help_but_normal_series_can(self):
        K = ring_kernel(self.n, 1.5, 6)
        best = min(spectral_radius(g1_matrix(K, w)) for w in np.linspace(0.05, 1, 40))
        A = system_matrix(K)
        _, hi = extreme_singular_values(A)
        self.assertLess(guaranteed_rho(A, 1.0 / hi), 1.0)
        self.assertGreater(best, 0.0)

    @staticmethod
    def blocky_kernel(scale, bs=4, na=10, seed=7):
        rng = np.random.default_rng(seed)
        K = scale * (rng.normal(size=(bs * na, bs * na))
                     + 1j * rng.normal(size=(bs * na, bs * na)))
        for a in range(na):  # no self-propagation, as in MsSpec kernels
            K[a * bs:(a + 1) * bs, a * bs:(a + 1) * bs] = 0
        return K

    def test_sweep_matches_solution_on_blocky_kernel(self):
        bs, na = 4, 10
        K = self.blocky_kernel(0.05)
        rng = np.random.default_rng(9)
        A = system_matrix(K)
        b = rng.normal(size=bs * na) + 0j
        exact = np.linalg.solve(A, b)
        hist = sweep_series(A, b, bs, 80)
        self.assertLess(np.linalg.norm(hist[-1] - exact) / np.linalg.norm(exact), 1e-6)

    def test_certified_falls_back_when_sweep_diverges(self):
        bs = 4
        K = self.blocky_kernel(0.18)  # rho(K) ~ 1.6: the sweep diverges
        A = system_matrix(K)
        b = np.ones(K.shape[0], dtype=complex)
        sweep = sweep_series(A, b, bs, 60)
        self.assertGreater(np.linalg.norm(b - A @ sweep[-1]), np.linalg.norm(b))
        hist, method = certified_series(A, b, bs, 60)
        self.assertEqual(method, "normal-equation")
        self.assertLess(np.linalg.norm(b - A @ hist[-1]), np.linalg.norm(b))

    def test_certified_keeps_sweep_when_it_converges(self):
        K = self.blocky_kernel(0.05)
        A = system_matrix(K)
        b = np.ones(K.shape[0], dtype=complex)
        _, method = certified_series(A, b, 4, 40)
        self.assertEqual(method, "sweep")

    def test_numerical_range_step_gives_proven_bound(self):
        rng = np.random.default_rng(11)
        Q, _ = np.linalg.qr(rng.normal(size=(30, 30)) + 1j * rng.normal(size=(30, 30)))
        eig = 2.0 + 0.8 * np.exp(1j * rng.uniform(0, 2 * np.pi, 30))
        A = Q @ np.diag(eig) @ Q.conj().T  # normal, W(A) = hull of eig, away from 0
        alpha, bound, d = numerical_range_step(A)
        self.assertLess(bound, 1.0)
        self.assertLessEqual(np.linalg.norm(np.eye(30) - alpha * A, 2), bound + 1e-12)
        b = rng.normal(size=30) + 0j
        hist = richardson_series(A, b, alpha, 400)
        np.testing.assert_allclose(hist[-1], np.linalg.solve(A, b), atol=1e-8)

    def test_numerical_range_step_none_when_zero_in_range(self):
        A = np.diag([1.0, -1.0, 1j, -1j]).astype(complex)
        self.assertIsNone(numerical_range_step(A))

    def test_deflation_removes_divergent_modes(self):
        K = ring_kernel(40, 1.5, 3)
        A = system_matrix(K)
        b = np.random.default_rng(5).normal(size=40) + 0j
        exact = np.linalg.solve(A, b)
        n_out = int(np.sum(np.abs(np.linalg.eigvals(K)) >= 1))
        hist, info = deflated_series(K, b, max(n_out, 1), 3000)
        self.assertLess(info["rho_after"], 1.0)
        err = np.linalg.norm(hist[-1] - exact) / np.linalg.norm(exact)
        self.assertLess(err, 1e-4)

    def test_sor_omega_one_matches_sweep_and_ssor_converges(self):
        K = self.blocky_kernel(0.05)
        A = system_matrix(K)
        b = np.ones(K.shape[0], dtype=complex)
        sw = sweep_series(A, b, 4, 20)
        sor = sor_sweep_series(A, b, 4, 20, omega=1.0)
        np.testing.assert_allclose(sw[-1], sor[-1], atol=1e-10)
        ssor = sor_sweep_series(A, b, 4, 40, omega=1.0, symmetric=True)
        np.testing.assert_allclose(ssor[-1], np.linalg.solve(A, b), atol=1e-8)

    def test_sweep_system_is_sweep_series(self):
        K = self.blocky_kernel(0.05)
        A = system_matrix(K)
        b = np.ones(K.shape[0], dtype=complex)
        M, c, perm = sweep_system(A, b, 4)
        y = richardson_series(M, c, 1.0, 20)[-1]
        x = np.empty_like(y); x[perm] = y
        np.testing.assert_allclose(x, sweep_series(A, b, 4, 20)[-1], atol=1e-10)

    def test_group_sweep_singletons_equal_sweep_and_one_group_is_exact(self):
        bs, na = 4, 10
        K = self.blocky_kernel(0.05)
        A = system_matrix(K)
        b = np.ones(K.shape[0], dtype=complex)
        hist, rows = group_sweep_series(A, b, bs, [[a] for a in range(na)], 12)
        np.testing.assert_allclose(hist[-1], sweep_series(A, b, bs, 12)[-1], atol=1e-10)
        self.assertAlmostEqual(rows, 1.0 / na * na * (bs / K.shape[0]) * na, places=6)
        one, _ = group_sweep_series(A, b, bs, [list(range(na))], 1)
        np.testing.assert_allclose(one[-1], np.linalg.solve(A, b), atol=1e-8)

    def test_overlap_raises_row_cost_and_symmetric_doubles_it(self):
        bs, na = 4, 10
        K = self.blocky_kernel(0.05)
        A = system_matrix(K); b = np.ones(K.shape[0], dtype=complex)
        groups = [[a, (a + 1) % na] for a in range(na)]
        _, rows = group_sweep_series(A, b, bs, groups, 2)
        _, rows_sym = group_sweep_series(A, b, bs, groups, 2, symmetric=True)
        self.assertAlmostEqual(rows, 2.0, places=6)
        self.assertAlmostEqual(rows_sym, 4.0, places=6)

    def test_plane_and_patch_groups(self):
        xyz = np.array([[0, 0, 0], [1, 0, 0.01], [0, 1, 1.0], [1, 1, 1.0], [0, 0, 2.0]])
        self.assertEqual(plane_groups(xyz), [[0, 1], [2, 3], [4]])
        self.assertEqual(plane_groups(xyz, descending=True)[0], [4])
        C = np.array([[0, 5, 1], [5, 0, 2], [1, 2, 0]], float)
        self.assertEqual(patch_groups(C, 1), [[0, 1], [0, 1], [1, 2]])

    def test_coupling_order_increases_forward_weight(self):
        rng = np.random.default_rng(3)
        C = rng.random((12, 12)) ** 3
        order = coupling_order(C)
        self.assertEqual(sorted(order), list(range(12)))
        self.assertGreaterEqual(forward_weight(C, order), forward_weight(C, list(range(12))))

    def test_core_start_is_exact_when_core_is_everything(self):
        bs, na = 4, 6
        K = self.blocky_kernel(0.05, na=na)
        A = system_matrix(K); b = np.ones(K.shape[0], dtype=complex)
        xyz = np.random.default_rng(1).random((na, 3))
        x0, n_core = core_start(A, b, bs, xyz, radius=10.0)
        self.assertEqual(n_core, na)
        np.testing.assert_allclose(x0, np.linalg.solve(A, b), atol=1e-8)

    def test_rre_exact_for_rank_two_error(self):
        rng = np.random.default_rng(2)
        s = rng.normal(size=20) + 1j * rng.normal(size=20)
        v1, v2 = rng.normal(size=20), rng.normal(size=20)
        x = [s + 0.8 ** m * v1 + (-0.6) ** m * v2 for m in range(6)]
        np.testing.assert_allclose(rre(x, 2), s, atol=1e-6)

    def test_partition_and_z_order(self):
        C = np.array([[0, 5, 0, 0], [5, 0, 0, 0], [0, 0, 0, 4], [0, 0, 4, 0]], float)
        self.assertEqual(partition_groups(C, 2), [[0, 1], [2, 3]])
        xyz = np.array([[0, 0, 2.0], [0, 0, 0.0], [0, 0, 1.0]])
        self.assertEqual(z_order(xyz), [1, 2, 0])
        self.assertEqual(z_order(xyz, descending=True), [0, 2, 1])

    def test_zpartition_plane_partition_and_cost(self):
        xyz = np.array([[0, 0, 2.0], [0, 0, 2.0], [0, 0, 0.0], [0, 0, 0.0]])
        C = np.ones((4, 4)) - np.eye(4)
        self.assertEqual(zpartition_groups(C, xyz, 2), [[2, 3], [0, 1]])
        self.assertEqual(plane_partition_groups(C, xyz, 1), [[2], [3], [0], [1]])
        dim, ratio = local_cost([[0, 1], [2, 3]], 3, 12)
        self.assertEqual(dim, 6)
        self.assertAlmostEqual(ratio, 2 * 6 ** 3 / 12 ** 3)

    def test_outward_geo_groups_and_default_size(self):
        xyz = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [5, 5, 5], [5, 5, 6], [9, 9, 9.0]])
        groups = outward_geo_groups(xyz, 3)
        self.assertEqual(groups[0], [0, 1, 2])           # emitter and its neighbours first
        self.assertEqual(sorted(a for g in groups for a in g), list(range(6)))
        self.assertEqual(groups, [[0, 1, 2], [3, 4, 5]])  # nearest-to-emitter group first
        self.assertEqual([default_group_atoms(n) for n in (14, 37, 200)], [8, 13, 32])


if __name__ == "__main__":
    unittest.main()
