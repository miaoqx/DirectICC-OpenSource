"""Analytic test functions. These do not describe a particular atom."""

import numpy as np

from .angular import channels, powers
from .data import C, MASS_KEV, Case, RadialWave


def _wave(k, r, ratio):
    g, f = powers(k)
    envelope = np.exp(-2.0 * r)
    return RadialWave(k, r, r**g * envelope, ratio * r**f * envelope)


def synthetic_case(multipole: str = "E2") -> Case:
    """Two intentionally staggered grids with beta=10 and R=7 fm."""
    r = np.r_[0.0, np.geomspace(1e-8, 25.0, 2900)]
    x = np.geomspace(2e-6, 24.0, 3400)
    bound = _wave(-1, r, -0.22)
    continuum = tuple(_wave(k, x, 0.13) for k in channels(-1, multipole))
    return Case(multipole, 10 * MASS_KEV / C, 7.0, bound, continuum, synthetic=True)
