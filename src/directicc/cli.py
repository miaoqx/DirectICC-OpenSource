"""Local command-line interface for DirectICC radial calculations."""

import argparse
import json
import sys
from pathlib import Path

from . import __version__, channels, compute, export, load_case, save_case, synthetic_case
from .verify import verify


def _parser():
    parser = argparse.ArgumentParser(
        prog="directicc", description="Radial ICC for supplied real reduced wavefunctions."
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)

    selection = commands.add_parser("channels", help="list permitted final kappa values")
    selection.add_argument("multipole")
    selection.add_argument("--kappa", type=int, required=True, help="initial Dirac kappa")

    example = commands.add_parser("example", help="create synthetic case.json and wave CSVs")
    example.add_argument("directory", type=Path, help="new input directory")
    example.add_argument("--multipole", default="E2", help="E1..E10 or M1..M10 (default E2)")

    run = commands.add_parser("run", help="evaluate SC and NP and export local files")
    run.add_argument("manifest", type=Path, help="case.json")
    run.add_argument("-o", "--out", type=Path, required=True, help="new results directory")
    mode = run.add_mutually_exclusive_group()
    mode.add_argument("--samples", type=int, help="profile sample cap, 64..8192 (default 1800)")
    mode.add_argument("--summary-only", action="store_true", help="omit wave profiles and HTML")
    run.add_argument("--strict", action="store_true", help="exit 3 for REVIEW or incomplete sums")

    check = commands.add_parser("verify", help="check fields, synthetic integrals and cancellation")
    check.add_argument("-o", "--out", type=Path, help="new directory for verification CSVs and JSON")
    return parser


def _run(args):
    if args.command == "channels":
        print(" ".join(map(str, channels(args.kappa, args.multipole))))
    elif args.command == "example":
        print(save_case(synthetic_case(args.multipole), args.directory))
    elif args.command == "verify":
        print(json.dumps(verify(args.out), indent=2, allow_nan=False))
    else:
        if args.samples is not None and not 64 <= args.samples <= 8192:
            raise ValueError("--samples must be between 64 and 8192")
        case = load_case(args.manifest)
        result = compute(case, samples=0 if args.summary_only else (args.samples or 1800))
        export(result, args.out)
        if case.synthetic:
            print("SYNTHETIC: numerical example only")
        if case.missing:
            print("PARTIAL sum, missing kappa:", *case.missing)
        for model, total in result.totals.items():
            print(f"{model}  alpha={total.alpha:.12g}  delta_alpha={total.delta_alpha:.3g}  {total.status}")
        for row in result.partials:
            if row.status != "PASS":
                print(f"{row.model} kappa={row.kappa}: {row.status}")
        print(args.out / ("summary.json" if args.summary_only else "report.html"))
        if args.strict and any(t.status != "PASS" for t in result.totals.values()):
            return 3
    return 0


def main(argv=None):
    args = _parser().parse_args(argv)
    try:
        return _run(args)
    except (ValueError, OSError, ArithmeticError, RecursionError) as exc:
        print(f"directicc: {exc}", file=sys.stderr)
        return 2
    except AssertionError as exc:
        print(f"directicc: verification failed: {exc}", file=sys.stderr)
        return 1
