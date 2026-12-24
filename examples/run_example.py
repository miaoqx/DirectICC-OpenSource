"""Installed API example. Run as python examples/run_example.py NEW_DIRECTORY."""

import argparse
import math
from pathlib import Path

from directicc import compute, export, load_case, save_case, synthetic_case


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    root = args.directory
    root.mkdir(parents=True, exist_ok=False)
    case = synthetic_case("E2")
    manifest = save_case(case, root / "inputs")
    result = compute(load_case(manifest), samples=1800)
    output = export(result, root / "results")
    for model, total in result.totals.items():
        print(f"{model}  alpha={total.alpha:.12g}  {total.status}")
        for k in case.allowed:
            part = result.partial(k, model)
            p = result.profiles[k]
            last = complex(p[f"{model}_cumulative_re"][-1], p[f"{model}_cumulative_im"][-1])
            if last != part.amplitude or not math.isfinite(part.alpha):
                raise ArithmeticError("inconsistent radial profile")
            print(f"  kappa={k:2d}  M={last:.9g}  alpha={part.alpha:.9g}")
    print(output / "report.html")


if __name__ == "__main__":
    main()
