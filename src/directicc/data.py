"""Validated solver-independent input types. No file access on import."""

import math
from dataclasses import dataclass
from numbers import Real

import numpy as np
from scipy import constants

from .angular import channels, kappa, multipole

C = 1.0 / constants.alpha
MASS_KEV = constants.physical_constants["electron mass energy equivalent in MeV"][0] * 1000
A0_FM = constants.physical_constants["Bohr radius"][0] * 1e15
NORMALIZATION = "reduced-rho-v1"


def _positive(value: Real, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(f"{label} must be a number")
    value = float(value)
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"{label} must be finite and positive")
    return value


def _vector(values, label):
    v = np.asarray(values)
    if v.ndim != 1 or v.dtype.kind not in "iuf":
        raise ValueError(f"{label} must be a one-dimensional real numeric array")
    v = v.astype(float, copy=True)
    if not np.isfinite(v).all():
        raise ValueError(f"{label} contains non-finite entries")
    v.flags.writeable = False
    return v


@dataclass(frozen=True, eq=False)
class RadialWave:
    """Real reduced G, F in the integration convention, sampled at r/a0."""

    kappa: int
    r_a0: np.ndarray
    G: np.ndarray
    F: np.ndarray

    def __post_init__(self):
        object.__setattr__(self, "kappa", kappa(self.kappa))
        for name in ("r_a0", "G", "F"):
            object.__setattr__(self, name, _vector(getattr(self, name), name))
        x = self.r_a0
        if len(x) != len(self.G) or len(x) != len(self.F) or len(x) < 8:
            raise ValueError("r_a0, G and F must have equal lengths of at least 8")
        if x[0] < 0 or np.any(x[1:] <= x[:-1]):
            raise ValueError("r_a0 must be nonnegative and strictly increasing")
        if x[0] == 0 and (self.G[0] != 0 or self.F[0] != 0):
            raise ValueError("reduced components must vanish at zero radius")
        if not (np.any(self.G) or np.any(self.F)):
            raise ValueError("both wave components are identically zero")


@dataclass(frozen=True)
class Case:
    """One pure transition, one bound wave and distinct final partial waves."""

    multipole: str
    photon_energy_keV: float
    radius_fm: float
    bound: RadialWave
    continuum: tuple[RadialWave, ...]
    synthetic: bool = False

    def __post_init__(self):
        object.__setattr__(self, "multipole", multipole(self.multipole))
        for key in ("photon_energy_keV", "radius_fm"):
            object.__setattr__(self, key, _positive(getattr(self, key), key))
        if not isinstance(self.synthetic, bool):
            raise ValueError("synthetic must be true or false")
        if not isinstance(self.bound, RadialWave):
            raise ValueError("bound must be a RadialWave")
        if not isinstance(self.continuum, (tuple, list)) or not self.continuum:
            raise ValueError("provide at least one continuum wave")
        object.__setattr__(self, "continuum", tuple(self.continuum))
        r = self.bound.r_a0
        seen = set()
        for wave in self.continuum:
            if not isinstance(wave, RadialWave):
                raise ValueError("every continuum entry must be a RadialWave")
            k = wave.kappa
            if k in seen:
                raise ValueError(f"duplicate continuum kappa {k}")
            if k not in self.allowed:
                raise ValueError(f"forbidden kappa {k}, allowed values are {self.allowed}")
            seen.add(k)
            x = wave.r_a0
            end = min(r[-1], x[-1])
            if not r[1] < x[0] < self.q < 0.3 * end:
                raise ValueError(
                    f"kappa {k} requires bound r[1] < continuum r[0] < R/a0 "
                    "< 0.3 * min(last radii)"
                )
            if x[6] > r[-1]:
                raise ValueError(f"kappa {k} requires seven continuum points within bound support")

    @property
    def q(self) -> float:
        return self.radius_fm / A0_FM

    @property
    def beta(self) -> float:
        return self.photon_energy_keV / MASS_KEV * C

    @property
    def allowed(self) -> tuple[int, ...]:
        return channels(self.bound.kappa, self.multipole)

    @property
    def missing(self) -> tuple[int, ...]:
        supplied = {wave.kappa for wave in self.continuum}
        return tuple(k for k in self.allowed if k not in supplied)
