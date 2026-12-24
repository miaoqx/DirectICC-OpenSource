"""Reproducible numerical checks with no atomic files or external solver."""

import math
from decimal import Decimal, localcontext
from math import factorial
from pathlib import Path
from platform import python_version

import numpy as np
import scipy

from .angular import powers
from .data import C, Case
from .engine import _Integrator, _amplitude, assess, compute, exact_sum
from .fields import field
from .files import new_directory, write_json, write_records
from .synthetic import _wave, synthetic_case

FIELD_LIMIT = 2e-12
INTEGRAL_LIMIT = 1e-7


def _reference(n, argument):
    # Forward recurrence at high precision, independent of SciPy and the scaled fields.
    with localcontext() as ctx:
        ctx.prec = 360
        x = Decimal(float(argument))
        sine = ds = x
        cosine = dc = Decimal(1)
        for m in range(1, 180):
            ds *= -x * x / (2 * m * (2 * m + 1))
            dc *= -x * x / ((2 * m - 1) * 2 * m)
            sine += ds
            cosine += dc
            if max(abs(ds), abs(dc)) < Decimal("1e-350"):
                break
        prev_j, j = cosine / x, sine / x
        prev_y, y = sine / x, -cosine / x
        for k in range(n):
            j, prev_j = (2 * k + 1) * j / x - prev_j, j
            y, prev_y = (2 * k + 1) * y / x - prev_y, y
        return j, y


def check_fields():
    rows = []
    for n in range(11):
        for z in (1e-12, 1e-8, 1e-5, 0.001, 0.2, 0.5, 0.500001, 1.0, 4.0, 18.0):
            b = max(z, 0.02)
            j, y = _reference(n, z)
            jb, yb = _reference(n, b)
            for inside in (True, False):
                actual = field(n, [z], b, inside)[0]
                target = complex(float(j), float(j * yb / jb if inside else y))
                re = abs(float(actual.real) / target.real - 1)
                im = abs(float(actual.imag) / target.imag - 1)
                if not max(re, im) < FIELD_LIMIT:
                    raise AssertionError(f"field mismatch for n={n}, z={z}, inside={inside}")
                rows.append(dict(n=n, z=z, b=b, side="SC" if inside else "H1", real_rel=re, imag_rel=im))
    try:
        field(0, [1.0], math.pi, True)
    except ValueError as exc:
        if "near a zero" not in str(exc):
            raise
    else:
        raise AssertionError("undetected SC pole")
    return rows


def _moment(n, p, beta, q, sc):
    # Integrate x^p exp(-4x) h_n^(1)(beta*x) using the finite expansion
    # in DLMF 10.49.6. The SC replacement uses short series only at tiny q.
    nu = 4 - 1j * beta

    def small(m, lam):
        return q**(m + 1) * sum((-lam * q)**t / (factorial(t) * (t + m + 1)) for t in range(16))

    result = 0j
    for t in range(n + 1):
        m = p - 1 - t
        coeff = (1j**(t - n - 1) * factorial(n + t) /
                 (2**t * factorial(t) * factorial(n - t) * beta**(1 + t)))
        result += coeff * (factorial(m) / nu**(m + 1) - (small(m, nu) if sc else 0))
    if sc:
        j, y = _reference(n, beta * q)
        inner = sum(
            (-1)**t * beta**(n + 2*t) * small(p + n + 2*t, 4)
            / (2**t * factorial(t) * math.prod(range(1, 2*n + 2*t + 2, 2)))
            for t in range(10)
        )
        result += inner * complex(1, float(y / j))
    return C * result


def check_integrals():
    rows = []
    for rank in range(1, 11):
        for kind in "EM":
            case = synthetic_case(f"{kind}{rank}")
            i = case.bound.kappa
            gi, fi = powers(i)
            for wave in case.continuum:
                k = wave.kappa
                gf, ff = powers(k)
                blocks = _Integrator(case, wave).integrate()
                for model, parts in blocks.items():
                    def moment(order, power):
                        return _moment(order, power, case.beta, case.q, model == "SC")

                    a = 0.13 * moment(rank - (kind == "E"), gi + ff)
                    b = -0.22 * moment(rank - (kind == "E"), fi + gf)
                    if kind == "E":
                        d = moment(rank, gi + gf) - 0.22 * 0.13 * moment(rank, fi + ff)
                        reference = (i - k) * (a + b) + rank * (b - a + d)
                    else:
                        reference = (i + k) * (a + b)
                    m = _amplitude(parts)
                    relative = abs((m - reference) / reference)
                    if not relative < INTEGRAL_LIMIT:
                        raise AssertionError(f"integral mismatch: {case.multipole}, {k}, {model}")
                    rows.append(dict(multipole=case.multipole, kappa=k, model=model, M_re=m.real,
                                     M_im=m.imag, ref_re=reference.real, ref_im=reference.imag,
                                     relative=relative))
    return rows


def check_cancellation():
    base = synthetic_case("M1")
    weak = _wave(-1, base.continuum[0].r_a0, 0.22 * (1 + 1e-12))
    case = Case("M1", base.photon_energy_keV, base.radius_fm, base.bound,
                (weak, base.continuum[1]), synthetic=True)
    part = compute(case).partial(-1, "SC")
    unit = assess(part.amplitude, part.delta_m, part.scale, 1.0)
    alone = assess(part.amplitude, part.delta_m, part.scale, part.alpha)
    if not (part.condition and part.condition > 1e10 and unit == part.status == "WEAK" and alone == "REVIEW"):
        raise AssertionError("weak partial wave was not classified correctly")
    if exact_sum(v for v in (1 + 1j, 1 - 3j)) != 2 - 2j:
        raise AssertionError("complex sum mismatch")
    return dict(condition=part.condition, relative_sensitivity=part.relative,
                unit_total=unit, full_set=part.status, own_total=alone)


def verify(directory: Path | str | None = None) -> dict:
    """Run all checks. Optionally write the individual comparisons for inspection."""
    fields = check_fields()
    integrals = check_integrals()
    if len(fields) != 220 or len(integrals) != 80:
        raise AssertionError("incomplete numerical verification")
    summary = {
        "scope": "synthetic only",
        "python": python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
        "fields": {"count": len(fields), "limit": FIELD_LIMIT,
                   "max_relative": max(max(r["real_rel"], r["imag_rel"]) for r in fields)},
        "integrals": {"count": len(integrals), "limit": INTEGRAL_LIMIT,
                      "max_relative": max(r["relative"] for r in integrals)},
        "sc_pole_rejected": True, "cancellation": check_cancellation(),
    }
    if directory is not None:
        with new_directory(directory) as stage:
            write_records(stage / "functions.csv", fields)
            write_records(stage / "analytic.csv", integrals)
            write_json(stage / "verification.json", summary)
    return summary
