# DirectICC Open Source 1.0.0

[简体中文](README.zh-CN.md) · [File format](docs/input.md) · [Physics](docs/physics.md) · [Validation](docs/validation.md)

DirectICC computes internal conversion radial amplitudes from supplied real, reduced electron wavefunctions. Inspect each final partial wave, the complex integrand and its running integral for the surface-matched (SC) and no-penetration (NP) fields. A single HTML file contains the plots. It works offline without a server, a solver or an atomic database.

**Python ≥3.10** · [MIT License](LICENSE) · [Qingxiang Miao (@miaoqx)](https://github.com/miaoqx) · [Release notes](CHANGELOG.md)

## First run

**Preview without installation.** Open the local [examples/synthetic-e2.html](examples/synthetic-e2.html) in a browser. Select **English**, then **Inside R** and **SC / NP imaginary**. Expand **Radial terms by region** to inspect the complex contributions.

Use Python 3.10 or newer in a fresh virtual environment. Run these commands in the source directory. Standard pip installation may fetch missing dependencies. For an offline installation from local wheels, see below.

```console
python -m pip install .
python -m directicc example example-data
python -m directicc run example-data/case.json -o results --strict
python -m directicc verify -o checks
```

Open `results/report.html` and select **English**. The default E2 example starts from κ = −1 and supplies both final waves, κ = 2 and −3. Expect synthetic α sums of about `3.90410087149e-7` for SC and `3.90410051013e-7` for NP. The analytic functions are unnormalized test signals with no atomic identity.

- Switch model, partial wave and G or F. The cursor follows the same radius across all three plots.
- Choose **Full** for the entire sampled range or **Inside R** and **SC / NP imaginary** for the nuclear interior. **Focus** selects a range from the magnitude of the sampled integrand.
- Click to pin, drag horizontally to zoom, or use the arrow keys to step. **Scale each to peak** affects only the wave plot. Legend readouts and CSV values remain unscaled.
- The HTML and profile CSVs contain wave samples. Use `--summary-only` to omit them. Review even the summary before sharing scientific results.

Every output directory must be new. Choose another name on repeated runs. The installed `directicc` executable is equivalent to `python -m directicc`.

## Supply your own waves

```console
python -m directicc channels E2 --kappa -1
python -m directicc run my-case/case.json -o my-results --summary-only
```

Follow the [manifest and CSV specification](docs/input.md). Provide `r_a0,G,F` columns, a photon energy in keV, a nuclear radius in fm and the `reduced-rho-v1` convention. Check the electron kinetic energy, binding energy, normalization and component signs before importing. The program does not solve for these quantities.

Supported transitions are pure E1–E10 and M1–M10. Missing channels are listed explicitly and the sum is marked incomplete. A closed-subshell interpretation requires all allowed channels and the [stated physical assumptions](docs/physics.md).

## Python API

```python
from directicc import compute, export, load_case

case = load_case("example-data/case.json")
result = compute(case, samples=1800)
p = result.partial(2, "SC")
print(p.amplitude, p.alpha, p.status)
print(result.totals["SC"], result.case.missing)
export(result, "api-results")
```

`compute(case)` returns numerical results by default. Set `samples` between 64 and 8192 for profiles. Run `python examples/run_example.py api-example` to exercise the full API, or [construct a case from arrays](docs/input.md#arrays).

## Installation and checks

Runtime dependencies are NumPy and SciPy. See [third-party notes](THIRD_PARTY.md). With compatible DirectICC, NumPy and SciPy wheels in a local directory called `wheelhouse`, install into a fresh environment using the commands below.

```console
python -m pip install --no-index --find-links wheelhouse directicc==1.0.0
python -m pip check
```

After installation run `python -I -m unittest discover -s tests -v` from the source directory. The separate `verify` command checks 220 field evaluations, 80 synthetic integrals, rejection of a matching pole and a nearly cancelled partial wave. A numerical `PASS` only applies to the supplied grids. Independently check normalization, extend and refine the grids, and compare with a suitable physical reference.

Version 1.0.0 has no real-atom accuracy assessment or full Windows desktop acceptance test. It omits electronic solvers, E0, mixed multipolarities, dynamic nuclear penetration and many-body corrections. The synthetic errors cannot establish physical ICC accuracy.

## Citation and reuse

> Qingxiang Miao. *DirectICC Open Source*, version 1.0.0 [software].

See [CITATION.cff](CITATION.cff) for machine-readable metadata. For reproducibility, record the field model, wave sources and normalization, grids, dependency versions and numerical diagnostics. Cite the sources of the input waves separately.

The software and documentation are available under the [MIT License](LICENSE). Retain the copyright and permission notices when redistributing copies or substantial portions. Check permissions for input data and results separately. See [third-party notes](THIRD_PARTY.md) and [contribution guidelines](CONTRIBUTING.md).
