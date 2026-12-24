"""Dirac angular selection and the closed-subshell angular weight."""

import re
from fractions import Fraction
from functools import lru_cache
from math import factorial, prod
from numbers import Integral


def kappa(value: int, limit: int = 42) -> int:
    """Keep factorials and the near-origin powers in the supported range."""
    if isinstance(value, bool) or not isinstance(value, Integral) or not 1 <= abs(int(value)) <= limit:
        raise ValueError(f"kappa must be a nonzero integer with |kappa| <= {limit}")
    return int(value)


def multipole(value: str) -> str:
    if not isinstance(value, str) or not re.fullmatch(r"[EeMm]([1-9]|10)", value):
        raise ValueError("multipole must be E1 through E10 or M1 through M10")
    return value.upper()


def ell(k: int) -> int:
    return k if k > 0 else -k - 1


def powers(k: int) -> tuple[int, int]:
    """Leading powers of the regular reduced large and small components."""
    return ell(k) + 1, ell(-k) + 1


def channels(initial: int, transition: str) -> tuple[int, ...]:
    """Allowed final kappa values in increasing order of final j."""
    i = kappa(initial, limit=32)
    xl = multipole(transition)
    rank = int(xl[1:])
    ji2 = 2 * abs(i) - 1
    allowed = []
    for j2 in range(abs(ji2 - 2 * rank), ji2 + 2 * rank + 1, 2):
        size = (j2 + 1) // 2
        for k in (size, -size):
            if (ell(i) + ell(k) + rank + (xl[0] == "M")) % 2 == 0:
                allowed.append(k)
    return tuple(allowed)


def coefficients(initial: int, final: int, transition: str) -> tuple[int, int, int]:
    xl = multipole(transition)
    i, k = kappa(initial, limit=32), kappa(final)
    if k not in channels(i, xl):
        raise ValueError(f"forbidden partial wave for {xl} from {i} to {k}")
    rank = int(xl[1:])
    if xl[0] == "E":
        return i - k - rank, i - k + rank, rank
    return i + k, i + k, 0


@lru_cache(maxsize=512)
def _weight(a: int, b: int, rank: int) -> float:
    # Racah's factorial sum for (a-1/2, b-1/2, L; 1/2, -1/2, 0)^2.
    # The phase disappears on squaring. Keep the alternating sum rational.
    triangle = a + b - 1 - rank, a - b + rank, b - a + rank
    prefactor = Fraction(prod(map(factorial, triangle)), factorial(a + b + rank))
    prefactor *= prod(map(factorial, (a, a - 1, b - 1, b, rank, rank)))
    lo = max(0, b - 1 - rank, a - 1 - rank)
    hi = min(triangle[0], a - 1, b - 1)
    series = Fraction()
    for t in range(lo, hi + 1):
        terms = (t, triangle[0] - t, a - 1 - t, b - 1 - t,
                 rank - b + 1 + t, rank - a + 1 + t)
        series += Fraction((-1) ** t, prod(map(factorial, terms)))
    return float(4 * a * b * prefactor * series**2 / (rank * (rank + 1)))


def angular_factor(initial: int, final: int, transition: str) -> float:
    """Dimensionless closed-subshell factor, without pi * photon energy / (C m c²)."""
    coefficients(initial, final, transition)
    return _weight(abs(int(initial)), abs(int(final)), int(transition[1:]))
