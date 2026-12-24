"""Strict case files and staged local output. No solver-specific readers."""

import csv
import json
import math
import re
from contextlib import contextmanager
from pathlib import Path, PureWindowsPath
from tempfile import TemporaryDirectory

from .data import NORMALIZATION, Case, RadialWave

HEADER = ("r_a0", "G", "F")
_CASE_KEYS = {"schema", "normalization", "multipole", "photon_energy_keV", "radius_fm",
              "bound", "continuum", "synthetic"}


@contextmanager
def new_directory(destination):
    """Publish a finished directory only when every output has been written."""
    dest = Path(destination)
    if dest.exists() or dest.is_symlink():
        raise FileExistsError(f"output already exists: {dest}. Choose a new directory")
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".directicc-", dir=dest.parent) as tmp:
        stage = Path(tmp) / "data"
        stage.mkdir()
        yield stage
        if dest.exists() or dest.is_symlink():
            raise FileExistsError(f"output already exists: {dest}")
        stage.rename(dest)


def write_json(path, obj):
    text = json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False)
    path.write_text(text + "\n", encoding="utf-8")


def write_csv(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def write_records(path, rows):
    fields = list(rows[0])
    write_csv(path, fields, ([r[key] for key in fields] for r in rows))


def _unique(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def _check_keys(obj, required, optional=()):
    if not isinstance(obj, dict):
        raise ValueError("expected a JSON object")
    missing = required - obj.keys()
    extra = obj.keys() - required - set(optional)
    if missing:
        raise ValueError(f"missing required field(s): {', '.join(sorted(missing))}")
    if extra:
        raise ValueError(f"unknown field(s): {', '.join(sorted(extra))}")


def read_wave(path, kappa: int) -> RadialWave:
    """Read one UTF-8 CSV, without converting units, phases or normalization."""
    path = Path(path)
    radii, large, small = [], [], []
    try:
        with path.open("r", encoding="utf-8-sig", newline="") as stream:
            reader = csv.reader(stream, strict=True)
            if next(reader, None) != list(HEADER):
                raise ValueError("expected CSV header r_a0,G,F")
            for row in reader:
                if len(row) != 3:
                    raise ValueError(f"line {reader.line_num}: expected three values")
                try:
                    x, g, f = map(float, row)
                except ValueError as exc:
                    raise ValueError(f"line {reader.line_num}: expected real numbers") from exc
                if not all(map(math.isfinite, (x, g, f))):
                    raise ValueError(f"line {reader.line_num}: non-finite number")
                if x < 0 or (radii and x <= radii[-1]):
                    raise ValueError(f"line {reader.line_num}: radii must be nonnegative and strictly increasing")
                radii.append(x)
                large.append(g)
                small.append(f)
        return RadialWave(kappa, radii, large, small)
    except (csv.Error, ValueError) as exc:
        raise ValueError(f"{path.name}: {exc}") from exc


def _wave_path(folder, name):
    # One portable filename, no drive, URL, alternate data stream or subdirectory.
    if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.+-]*\.csv", name):
        raise ValueError("file must be a plain .csv filename next to the manifest")
    if PureWindowsPath(name).stem.split(".")[0].upper() in {
        "CON", "PRN", "AUX", "NUL", *(f"COM{i}" for i in range(1, 10)), *(f"LPT{i}" for i in range(1, 10))
    }:
        raise ValueError("reserved file name")
    path = folder / name
    if path.is_symlink() or path.resolve().parent != folder:
        raise ValueError("each CSV must be a local file next to the manifest")
    if not path.is_file():
        raise ValueError(f"missing CSV file: {name}")
    return path


def load_case(path) -> Case:
    """Load one case relative to its manifest, independently of the working directory."""
    path = Path(path)
    obj = json.loads(path.read_text(encoding="utf-8-sig"), object_pairs_hook=_unique)
    _check_keys(obj, _CASE_KEYS - {"synthetic"}, {"synthetic"})
    if type(obj["schema"]) is not int or obj["schema"] != 1:
        raise ValueError("expected integer schema 1")
    if obj["normalization"] != NORMALIZATION:
        raise ValueError(f"normalization must be {NORMALIZATION}")
    if not isinstance(obj["continuum"], list) or not obj["continuum"]:
        raise ValueError("continuum must be a nonempty array")
    folder = path.parent.resolve()
    used = set()

    def wave(spec):
        _check_keys(spec, {"kappa", "file"})
        csv_path = _wave_path(folder, spec["file"])
        if csv_path.name.casefold() in used:
            raise ValueError("use a separate CSV file for each wave")
        used.add(csv_path.name.casefold())
        return read_wave(csv_path, spec["kappa"])

    return Case(obj["multipole"], obj["photon_energy_keV"], obj["radius_fm"], wave(obj["bound"]),
                tuple(wave(spec) for spec in obj["continuum"]), obj.get("synthetic", False))


def save_case(case: Case, directory) -> Path:
    """Write lossless decimal CSVs and a matching manifest into a new directory."""
    with new_directory(directory) as stage:
        def write(wave, name):
            write_csv(stage / name, HEADER, zip(wave.r_a0, wave.G, wave.F))
            return {"kappa": wave.kappa, "file": name}

        manifest = {
            "schema": 1, "normalization": NORMALIZATION, "synthetic": case.synthetic,
            "multipole": case.multipole, "photon_energy_keV": case.photon_energy_keV,
            "radius_fm": case.radius_fm, "bound": write(case.bound, "bound.csv"),
            "continuum": [write(w, f"continuum_{w.kappa}.csv") for w in case.continuum],
        }
        write_json(stage / "case.json", manifest)
    return Path(directory) / "case.json"
