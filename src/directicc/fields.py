"""Outgoing spherical Hankel fields and their regular surface match."""

import math
from functools import lru_cache

import numpy as np
from scipy.special import spherical_jn, spherical_yn


@lru_cache(maxsize=32)
def double_factorial(n: int) -> int:
    return math.prod(range(n, 0, -2))


def _scaled_j(n, z):
    """(2n+1)!! j_n(z) / z^n on 0 < z <= 0.5."""
    term = np.ones_like(z)
    result = term.copy()
    for s in range(1, 10):
        term = term * (-z * z / (2 * s * (2 * n + 2 * s + 1)))
        result += term
    return result


def _scaled_y(n, z):
    """-z^(n+1) y_n(z) / (2n-1)!! on 0 < z <= 0.5."""
    prev = np.cos(z)
    if n == 0:
        return prev
    current = prev + z * np.sin(z)
    for k in range(1, n):
        prev, current = current, current - z * z * prev / ((2 * k - 1) * (2 * k + 1))
    return current


def _matched(n, z, b):
    if np.any(z > b * (1.0 + 1e-12)):
        raise ValueError("SC inner field requested outside the nuclear radius")
    if b <= 0.5:
        j_scaled = _scaled_j(n, b)
        ratio = (z / b) ** n * _scaled_j(n, z) / j_scaled
        surface = complex(
            b**n * j_scaled / double_factorial(2 * n + 1),
            -double_factorial(2 * n - 1) * _scaled_y(n, b) / b ** (n + 1),
        )
        return ratio * surface
    den = spherical_jn(n, b)
    derivative = b * spherical_jn(n, b, derivative=True)
    if abs(den) <= 1e-12 * max(abs(derivative), 1e-300):
        raise ValueError("SC matching denominator is near a zero of j_n")
    return spherical_jn(n, z) * complex(1.0, spherical_yn(n, b) / den)


def field(n: int, z, b: float, inside: bool = False) -> np.ndarray:
    """h_n^(1) or j_n(z) h_n^(1)(b)/j_n(b) on the SC interior only."""
    if not isinstance(n, int) or not 0 <= n <= 10:
        raise ValueError("field order must be in 0..10")
    z = np.asarray(z, dtype=float)
    if not (math.isfinite(b) and b > 0 and np.isfinite(z).all() and (z > 0).all()):
        raise ValueError("field arguments must be positive and finite")
    with np.errstate(divide="raise", over="raise", invalid="raise"):
        if inside:
            result = _matched(n, z, b)
        else:
            result = np.empty(z.shape, dtype=complex)
            small = z <= 0.5
            if small.any():
                t = z[small]
                j = _scaled_j(n, t) * t**n / double_factorial(2 * n + 1)
                y = -_scaled_y(n, t) * double_factorial(2 * n - 1) / t ** (n + 1)
                result[small] = j + 1j * y
            if (~small).any():
                t = z[~small]
                result[~small] = spherical_jn(n, t) + 1j * spherical_yn(n, t)
    if not np.isfinite(result).all():
        raise ValueError("non-finite radial field")
    return result
