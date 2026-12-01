"""Small, reproducible research prototype for renormalization ideas.

This module is deliberately separate from MsSpec's production Fortran
implementation.  It provides the G1/Sigma1 affine reparameterization and an
experimental Lambda_n average of Pi terms for testing on supplied kernels.
"""

from __future__ import annotations

import numpy as np


def g1_matrix(kernel: np.ndarray, omega: complex) -> np.ndarray:
    """Return G1(omega) = (1 - omega) I + omega K."""
    identity = np.eye(kernel.shape[0], dtype=np.result_type(kernel, omega))
    return (1 - omega) * identity + omega * kernel


def sigma1_matrix(kernel: np.ndarray, omega: complex) -> np.ndarray:
    """Return Sigma1 using s=(1+omega)/2 as its affine coefficient."""
    s = (1 + omega) / 2
    identity = np.eye(kernel.shape[0], dtype=np.result_type(kernel, omega))
    return (1 - s) * identity + s * kernel


def _poly_multiply(left: np.ndarray, right: np.ndarray) -> np.ndarray:
    """Multiply ascending-order scalar polynomial coefficient arrays."""
    return np.polynomial.polynomial.polymul(left, right)


def lambda_polynomial(omega: complex, order: int) -> np.ndarray:
    """Polynomial coefficients for Lambda_n(K)=mean(Pi_0,...,Pi_n).

    The factors follow the proposed definition G_j=(1-omega**j)I+
    omega**j K and Pi_k=G_0 G_1 ... G_k. Coefficients are returned in
    ascending powers of K.  The order must be nonnegative.
    """
    if order < 0:
        raise ValueError("order must be nonnegative")

    product = np.array([1.0 + 0.0j])
    average = np.zeros(1, dtype=complex)
    for j in range(order + 1):
        scale = omega**j
        factor = np.array([1 - scale, scale], dtype=complex)
        product = _poly_multiply(product, factor)
        if average.size < product.size:
            average = np.pad(average, (0, product.size - average.size))
        average[: product.size] += product / (order + 1)
    return _trim(average)


def _trim(coefficients: np.ndarray, tolerance: float = 1e-14) -> np.ndarray:
    end = len(coefficients)
    while end > 1 and abs(coefficients[end - 1]) <= tolerance:
        end -= 1
    return coefficients[:end]


def evaluate_polynomial_matrix(coefficients: np.ndarray,
                               matrix: np.ndarray) -> np.ndarray:
    """Evaluate an ascending-order scalar polynomial at a square matrix."""
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
        raise ValueError("matrix must be square")
    dtype = np.result_type(coefficients, matrix)
    identity = np.eye(matrix.shape[0], dtype=dtype)
    result = coefficients[-1] * identity
    for coefficient in coefficients[-2::-1]:
        result = result @ matrix + coefficient * identity
    return result


def lambda_matrix(kernel: np.ndarray, omega: complex,
                  order: int) -> np.ndarray:
    """Evaluate the experimental Lambda_n polynomial at a kernel matrix."""
    return evaluate_polynomial_matrix(lambda_polynomial(omega, order), kernel)


def recovery_polynomial(lambda_coefficients: np.ndarray) -> np.ndarray:
    """Return N(K)=(I-Lambda(K))(I-K)^-1 as polynomial coefficients.

    Since each G_j(1)=1, Lambda(1)=1, so 1-Lambda(x) is divisible by
    1-x.  Cumulative coefficients perform that polynomial division without
    inverting (I-K), including when K has an eigenvalue close to one.
    """
    numerator = -np.asarray(lambda_coefficients, dtype=complex).copy()
    numerator[0] += 1
    quotient = np.cumsum(numerator)[:-1]
    if not np.isclose(np.sum(numerator), 0.0, atol=1e-10, rtol=1e-10):
        raise ValueError("Lambda polynomial must satisfy Lambda(1)=1")
    return _trim(quotient)


def lambda_resolvent(kernel: np.ndarray, omega: complex,
                     order: int) -> np.ndarray:
    """Recover (I-K)^-1 through the Lambda_n renormalized series kernel."""
    coefficients = lambda_polynomial(omega, order)
    renormalized = evaluate_polynomial_matrix(coefficients, kernel)
    recovery = evaluate_polynomial_matrix(
        recovery_polynomial(coefficients), kernel
    )
    identity = np.eye(kernel.shape[0], dtype=np.result_type(kernel, complex))
    return np.linalg.solve(identity - renormalized, recovery)


def spectral_radius(matrix: np.ndarray) -> float:
    """Return the spectral radius of a square matrix."""
    return float(np.max(np.abs(np.linalg.eigvals(matrix))))
