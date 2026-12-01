"""Numerical checks for the standalone renormalization research prototype."""

import unittest

import numpy as np

from renormalization_experiment import (
    g1_matrix,
    evaluate_polynomial_matrix,
    lambda_matrix,
    lambda_polynomial,
    lambda_resolvent,
    recovery_polynomial,
    sigma1_matrix,
    spectral_radius,
)


class RenormalizationExperimentTests(unittest.TestCase):
    def test_g1_sigma1_affine_parameter_map(self):
        kernel = np.array([[0.2 + 0.1j, 0.3], [-0.4j, 0.7 - 0.2j]])
        for omega_sigma in (0.2 + 0.7j, -1.1 + 0.3j, 2.0 - 0.5j):
            omega_g = (1 + omega_sigma) / 2
            np.testing.assert_allclose(
                sigma1_matrix(kernel, omega_sigma),
                g1_matrix(kernel, omega_g),
                rtol=1e-13,
                atol=1e-13,
            )
            self.assertAlmostEqual(
                spectral_radius(sigma1_matrix(kernel, omega_sigma)),
                spectral_radius(g1_matrix(kernel, omega_g)),
                places=12,
            )

    def test_lambda_polynomial_matches_definition_and_recovers_resolvent(self):
        kernel = np.array([
            [0.15 + 0.05j, 0.65 - 0.1j, 0.0],
            [0.0, 0.42 - 0.08j, 0.3],
            [0.1j, 0.0, 0.68 + 0.02j],
        ])
        omega = 0.37 + 0.21j
        order = 3

        product = np.eye(kernel.shape[0], dtype=complex)
        terms = []
        for j in range(order + 1):
            g_j = (1 - omega**j) * np.eye(kernel.shape[0]) + omega**j * kernel
            product = product @ g_j
            terms.append(product)
        expected_lambda = sum(terms) / (order + 1)
        np.testing.assert_allclose(
            lambda_matrix(kernel, omega, order), expected_lambda,
            rtol=1e-12, atol=1e-12,
        )

        polynomial = lambda_polynomial(omega, order)
        recovery = recovery_polynomial(polynomial)
        np.testing.assert_allclose(
            np.polynomial.polynomial.polyval(1.0, polynomial), 1.0,
            atol=1e-12,
        )
        identity = np.eye(kernel.shape[0], dtype=complex)
        got = lambda_resolvent(kernel, omega, order)
        expected = np.linalg.inv(identity - kernel)
        np.testing.assert_allclose(got, expected, rtol=1e-11, atol=1e-11)

        # Check the quotient used for the exact recovery factor.
        recovery_matrix = evaluate_polynomial_matrix(recovery, kernel)
        np.testing.assert_allclose(
            (identity - expected_lambda) @ expected,
            recovery_matrix,
            rtol=1e-11,
            atol=1e-11,
        )

    def test_lambda_zero_parameter_reduces_to_original_kernel(self):
        kernel = np.array([[0.2, 0.1], [0.3j, 0.4]])
        np.testing.assert_allclose(lambda_matrix(kernel, 0.0, 4), kernel)


if __name__ == "__main__":
    unittest.main()
