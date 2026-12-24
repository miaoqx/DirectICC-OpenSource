"""Piecewise radial quadrature and numerical sensitivity diagnostics."""

import math
from dataclasses import dataclass, replace
from functools import lru_cache
from typing import Iterable

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import make_interp_spline

from .angular import angular_factor, coefficients, powers
from .data import C, MASS_KEV, Case, RadialWave
from .fields import field

MODELS = ("SC", "NP")
_COMPONENTS = ("bound_G", "bound_F", "continuum_G", "continuum_F")
_RULE = lru_cache(maxsize=2)(leggauss)


def exact_sum(values: Iterable[complex]) -> complex:
    items = tuple(values)
    return complex(math.fsum(v.real for v in items), math.fsum(v.imag for v in items))


def _array_sum(values: np.ndarray) -> complex:
    return complex(np.sum(values.real, dtype=np.longdouble), np.sum(values.imag, dtype=np.longdouble))


def _nodes(knots, order):
    u, w = _RULE(order)
    half = 0.5 * np.diff(knots)[:, None]
    points = knots[:-1, None] + half * (1 + u)
    return points.ravel(), (C * half * w).ravel()


def _change(amplitude: complex, delta: float, scale: float) -> float:
    return scale * (2 * abs(amplitude) * delta + delta**2)


def assess(amplitude: complex, delta: float, scale: float, total: float) -> str:
    """Compare sensitivity with a channel's amplitude and a complete shell sum."""
    if abs(amplitude) > 0 and delta <= 1e-6 * abs(amplitude):
        return "PASS"
    if total > 0 and _change(amplitude, delta, scale) <= 1e-10 * total:
        return "WEAK"
    return "REVIEW"


@dataclass(frozen=True)
class Sensitivity:
    quadrature: float
    interpolation: float
    origin: float
    tail: float
    roundoff: float

    @property
    def total(self) -> float:
        return math.fsum((self.quadrature, self.interpolation, self.origin, self.tail, self.roundoff))


@dataclass(frozen=True)
class Partial:
    """One complex amplitude. Inner and outer contain unweighted R1, R2, R3."""

    model: str
    kappa: int
    coefficients: tuple[int, int, int]
    scale: float
    amplitude: complex
    alpha: float
    origin: complex
    inner: tuple[complex, ...]
    outer: tuple[complex, ...]
    absolute: float
    sensitivity: Sensitivity
    status: str = "REVIEW"

    @property
    def delta_m(self) -> float:
        return self.sensitivity.total

    @property
    def delta_alpha(self) -> float:
        return _change(self.amplitude, self.delta_m, self.scale)

    @property
    def condition(self) -> float | None:
        return self.absolute / abs(self.amplitude) if self.amplitude else None

    @property
    def relative(self) -> float | None:
        return self.delta_m / abs(self.amplitude) if self.amplitude else None


@dataclass(frozen=True)
class Total:
    """Incoherent sum over the supplied channels only."""

    alpha: float
    delta_alpha: float
    complete: bool
    status: str


@dataclass(frozen=True)
class Result:
    case: Case
    partials: tuple[Partial, ...]
    totals: dict[str, Total]
    profiles: dict[int, dict[str, np.ndarray]]

    def partial(self, kappa: int, model: str) -> Partial:
        for p in self.partials:
            if p.kappa == kappa and p.model == model:
                return p
        raise KeyError((kappa, model))


@dataclass(frozen=True)
class _Block:
    stop: float
    radial: tuple[complex, ...]
    amplitude: complex
    absolute: float
    direct: complex


def _combine(coeff, terms):
    return exact_sum(c * t for c, t in zip(coeff, terms))


def _pointwise(coeff, terms):
    return sum(c * t for c, t in zip(coeff, terms))


def _amplitude(blocks):
    return exact_sum(block.amplitude for block in blocks)


class _Integrator:
    """One shared grid for both field models and all quadrature passes."""

    def __init__(self, case: Case, final: RadialWave):
        self.case, self.final = case, final
        i, k, xl = case.bound.kappa, final.kappa, case.multipole
        self.rank, self.electric = int(xl[1:]), xl[0] == "E"
        self.coeff = coefficients(i, k, xl)
        self.scale = math.pi * case.photon_energy_keV / MASS_KEV / C * angular_factor(i, k, xl)
        self.powers = np.array(powers(i) + powers(k))[:, None]
        r, x = case.bound.r_a0, final.r_a0
        self.start, self.end = float(x[0]), float(min(r[-1], x[-1]))
        self.edges = np.array([0.0, self.start, case.q, 0.8 * self.end, self.end])
        self.knots = np.unique(np.concatenate((
            self.edges, r[(r > self.start) & (r < self.end)], x[(x > self.start) & (x < self.end)]
        )))
        self.splines = {}

    def _spinors(self, t, degree, *, origin=False, correction=True):
        if degree not in self.splines:
            self.splines[degree] = tuple(
                make_interp_spline(wave.r_a0, np.column_stack((wave.G, wave.F)),
                                   k=degree)
                for wave in (self.case.bound, self.final)
            )
        bound, free = self.splines[degree]
        if not origin:
            if t[0] < self.start or t[-1] > self.end:
                raise ValueError("spinor extrapolation outside common support")
            return np.vstack((bound(t, extrapolate=False).T, free(t, extrapolate=False).T))
        # Continue regular reduced components on (0, x0), anchored at x0.
        x = self.final.r_a0[:7]
        scaled = np.vstack((bound(x, extrapolate=False).T, self.final.G[:7], self.final.F[:7]))
        scaled /= (x / self.start) ** self.powers
        z = t / self.start
        anchor = scaled[:, :1]
        if correction:
            basis = (x / self.start) ** 2 - 1
            slope = (scaled - anchor) @ basis / (basis @ basis)
            anchor = anchor + slope[:, None] * (z**2 - 1)
        return anchor * z**self.powers

    def _terms(self, t, w, spinors, matched):
        G, F, g, f = spinors
        z, b = self.case.beta * t, self.case.beta * self.case.q
        cross = field(self.rank - int(self.electric), z, b, matched)
        a, d = w * G * f * cross, w * F * g * cross
        if self.electric:
            same = w * (G * g + F * f) * field(self.rank, z, b, matched)
        else:
            same = np.zeros_like(a)
        return a, d, same

    def _panels(self):
        boundaries = np.searchsorted(self.knots, self.edges)
        for lo, hi in zip(boundaries, boundaries[1:]):
            for start in range(lo, hi, 3000):
                yield self.knots[start:min(hi, start + 3000) + 1]

    def integrate(self, degree=5, order=8, *, diagnose=False, trace=None):
        blocks = {model: [] for model in MODELS}
        for knots in self._panels():
            t, w = _nodes(knots, order)
            Y = self._spinors(t, degree, origin=knots[0] == 0)
            inner = knots[-1] <= self.case.q
            # Outside the surface both models use exactly the same integral.
            for matched in ((False, True) if inner else (False,)):
                terms = self._terms(t, w, Y, matched)
                radial = tuple(_array_sum(a) for a in terms)
                amplitude = _combine(self.coeff, radial)
                absolute, direct = 0.0, amplitude
                if diagnose or trace is not None:
                    pointwise = _pointwise(self.coeff, terms)
                    direct = _array_sum(pointwise)
                    absolute = math.fsum(
                        abs(c) * float(np.sum(np.abs(a))) for c, a in zip(self.coeff, terms)
                    )
                block = _Block(float(knots[-1]), radial, amplitude, absolute, direct)
                models = (("SC",) if matched else ("NP",)) if inner else MODELS
                for model in models:
                    if trace is not None:
                        trace.record(model, knots, pointwise, order, blocks[model], block)
                    blocks[model].append(block)
        return blocks

    def evaluate(self, samples):
        trace = _Trace(self, samples) if samples else None
        main = self.integrate(diagnose=True, trace=trace)
        low_order = self.integrate(order=4)
        high_degree = self.integrate(degree=7)
        t, w = _nodes(self.edges[:2], 8)
        leading = self._spinors(t, 5, origin=True, correction=False)
        rows = []
        for model, blocks in main.items():
            inside = [a for a in blocks if a.stop <= self.case.q]
            outside = [a for a in blocks if a.stop > self.case.q]
            inner, outer = (
                tuple(exact_sum(a.radial[j] for a in group) for j in range(3))
                for group in (inside, outside)
            )
            m = _amplitude(blocks)
            origin = blocks[0].amplitude
            absolute = math.fsum(a.absolute for a in blocks)
            tail = math.fsum(a.absolute for a in blocks if a.stop > self.edges[-2])
            direct = exact_sum(a.direct for a in blocks)
            combined = _combine(self.coeff, (a + b for a, b in zip(inner, outer)))
            terms = self._terms(t, w, leading, model == "SC")
            initial = _combine(self.coeff, map(_array_sum, terms))
            sensitivity = Sensitivity(
                abs(m - _amplitude(low_order[model])),
                abs(m - _amplitude(high_degree[model])),
                abs(initial - origin), tail,
                max(64 * np.finfo(float).eps * absolute, abs(m - direct), abs(m - combined)),
            )
            p = Partial(model, self.final.kappa, self.coeff, self.scale, m, self.scale * abs(m)**2,
                        origin, inner, outer, absolute, sensitivity)
            if not all(math.isfinite(x) for x in (abs(m), p.alpha, p.delta_m, p.delta_alpha, absolute)):
                raise ValueError("non-finite amplitude or sensitivity")
            rows.append(p)
        return rows, trace.finish(self) if trace is not None else None


class _Trace:
    """Sample actual panel endpoints without changing the numerical integration."""

    def __init__(self, engine, samples):
        candidates = engine.knots[1:]
        if len(candidates) <= samples:
            self.r = candidates
        else:
            # Include landmarks, then cover both near-origin and outer structure.
            n = (samples - 4) // 3
            targets = np.concatenate((
                np.geomspace(engine.start, engine.end, n),
                np.linspace(engine.start, engine.end, n),
                candidates[np.linspace(0, len(candidates) - 1, n, dtype=int)],
                engine.edges[1:],
            ))
            indices = np.minimum(np.searchsorted(candidates, targets), len(candidates) - 1)
            self.r = candidates[np.unique(indices)]
        self.running = {m: np.full(len(self.r), np.nan, complex) for m in MODELS}

    def record(self, model, knots, pointwise, order, previous, block):
        lo, hi = np.searchsorted(self.r, [knots[0], knots[-1]], side="right")
        if lo == hi:
            return
        indices = np.searchsorted(knots, self.r[lo:hi]) - 1
        pieces = np.sum(pointwise.reshape(-1, order), axis=1, dtype=np.clongdouble)
        prefix = np.cumsum(pieces, dtype=np.clongdouble)
        self.running[model][lo:hi] = _amplitude(previous) + prefix[indices]
        # At a block boundary use the same component-first reduction as the result.
        if self.r[hi - 1] == block.stop:
            self.running[model][hi - 1] = _amplitude([*previous, block])

    def finish(self, engine):
        y = engine._spinors(self.r, 5)
        data = {"r_a0": self.r, **dict(zip(_COMPONENTS, y))}
        for model in MODELS:
            derivative = np.empty(len(self.r), complex)
            for inner in (True, False):
                sel = (self.r <= engine.case.q) == inner
                terms = engine._terms(self.r[sel], C, y[:, sel], inner and model == "SC")
                derivative[sel] = _pointwise(engine.coeff, terms)
            for key, values in (("integrand", derivative), ("cumulative", self.running[model])):
                data[f"{model}_{key}_re"] = values.real
                data[f"{model}_{key}_im"] = values.imag
        if not all(np.isfinite(values).all() for values in data.values()):
            raise ValueError("non-finite profile data")
        return data


def compute(case: Case, *, samples: int = 0) -> Result:
    """Evaluate SC and NP. Set samples to 64..8192 to include radial profiles."""
    if type(samples) is not int or (samples != 0 and not 64 <= samples <= 8192):
        raise ValueError("samples must be 0 or an integer from 64 through 8192")
    rows, profiles = [], {}
    with np.errstate(divide="raise", over="raise", invalid="raise"):
        for wave in case.continuum:
            parts, profile = _Integrator(case, wave).evaluate(samples)
            rows.extend(parts)
            if profile is not None:
                profiles[wave.kappa] = profile

    totals, rated = {}, []
    complete = not case.missing
    for model in MODELS:
        group = [p for p in rows if p.model == model]
        value = math.fsum(p.alpha for p in group)
        delta = math.fsum(p.delta_alpha for p in group)
        statuses = [assess(p.amplitude, p.delta_m, p.scale, value if complete else 0.0) for p in group]
        rated.extend(replace(p, status=status) for p, status in zip(group, statuses))
        review = "REVIEW" in statuses or value <= 0 or delta > 2e-6 * value
        status = "REVIEW" if review else ("PASS" if complete else "PARTIAL")
        totals[model] = Total(value, delta, complete, status)
    return Result(case, tuple(rated), totals, profiles)
