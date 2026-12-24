"""Internal conversion radial amplitudes from user-supplied Dirac spinors."""

__version__ = "1.0.0"

from .angular import angular_factor, channels
from .data import Case, RadialWave
from .engine import Partial, Result, Sensitivity, Total, compute
from .files import load_case, read_wave, save_case
from .report import export, summary
from .synthetic import synthetic_case

__all__ = [
    "__version__", "angular_factor", "channels", "Case", "RadialWave", "Partial",
    "Result", "Sensitivity", "Total", "compute", "load_case", "read_wave", "save_case",
    "export", "summary", "synthetic_case",
]
