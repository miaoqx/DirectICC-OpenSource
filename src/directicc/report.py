"""Export numerical results and an optional self-contained, offline inspector."""

import json
from dataclasses import asdict
from importlib.resources import files
from pathlib import Path
from platform import python_version

import numpy as np
import scipy

from . import __version__
from .data import A0_FM, C, MASS_KEV, NORMALIZATION
from .engine import Partial, Result, exact_sum
from .files import new_directory, write_csv, write_json, write_records


def _complex(z):
    return {"re": z.real, "im": z.imag}


def _partial(p: Partial):
    item = {
        "model": p.model, "kappa": p.kappa, "status": p.status,
        "coefficients": p.coefficients, "scale": p.scale,
        "amplitude": _complex(p.amplitude), "alpha": p.alpha,
        "absolute": p.absolute, "condition": p.condition,
        "delta_m": p.delta_m, "delta_alpha": p.delta_alpha,
        "relative_sensitivity": p.relative, "sensitivity": asdict(p.sensitivity),
        "origin": _complex(p.origin),
    }
    for key, terms in (("inner", p.inner), ("outer", p.outer)):
        item[key] = {
            "radial": [_complex(v) for v in terms],
            "amplitude": _complex(exact_sum(c * v for c, v in zip(p.coefficients, terms))),
        }
    return item


def summary(result: Result) -> dict:
    """Return the JSON-ready summary. No filenames or individual wave samples."""
    case = result.case
    return {
        "schema": 1, "directicc": __version__,
        "environment": {"python": python_version(), "numpy": np.__version__, "scipy": scipy.__version__},
        "constants": {"inverse_fine_structure": C, "mass_energy_keV": MASS_KEV, "a0_fm": A0_FM},
        "normalization": NORMALIZATION, "synthetic": case.synthetic, "multipole": case.multipole,
        "photon_energy_keV": case.photon_energy_keV, "radius_fm": case.radius_fm,
        "surface_r_a0": case.q, "beta": case.beta, "initial_kappa": case.bound.kappa,
        "allowed_kappa": case.allowed, "missing_kappa": case.missing,
        "grids": [
            {"kappa": w.kappa, "start_r_a0": float(w.r_a0[0]),
             "end_r_a0": float(min(case.bound.r_a0[-1], w.r_a0[-1])),
             "bound_points": len(case.bound.r_a0), "continuum_points": len(w.r_a0),
             "profile_points": len(result.profiles.get(w.kappa, {}).get("r_a0", []))}
            for w in case.continuum
        ],
        "totals": {m: asdict(total) for m, total in result.totals.items()},
        "partials": [_partial(p) for p in result.partials],
    }


def _row(p: Partial):
    return {
        "model": p.model, "kappa": p.kappa, "status": p.status,
        "M_re": p.amplitude.real, "M_im": p.amplitude.imag, "alpha": p.alpha,
        "condition": p.condition, "delta_m": p.delta_m, "relative_sensitivity": p.relative,
        "delta_alpha": p.delta_alpha, "scale": p.scale, "absolute": p.absolute,
        "origin_re": p.origin.real, "origin_im": p.origin.imag,
        **{f"delta_{key}": value for key, value in asdict(p.sensitivity).items()},
    }


def _html(info, profiles):
    template = files("directicc").joinpath("viewer.html").read_text(encoding="utf-8")
    data = {
        "summary": info,
        "profiles": {str(k): {name: values.tolist() for name, values in columns.items()}
                     for k, columns in profiles.items()},
    }
    payload = json.dumps(data, separators=(",", ":"), ensure_ascii=True, allow_nan=False)
    payload = payload.replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")
    if template.count("__DIRECTICC_DATA__") != 1:
        raise ValueError("invalid report template")
    return template.replace("__DIRECTICC_DATA__", payload)


def export(result: Result, directory: Path | str) -> Path:
    """Write a new results directory. A trace includes potentially private wave samples."""
    info = summary(result)
    with new_directory(directory) as stage:
        write_json(stage / "summary.json", info)
        write_records(stage / "channels.csv", [_row(p) for p in result.partials])
        if result.profiles:
            for k, columns in result.profiles.items():
                write_csv(stage / f"profile_{k}.csv", columns, zip(*columns.values()))
            html = _html(info, result.profiles)
            (stage / "report.html").write_text(html, encoding="utf-8")
    return Path(directory)
