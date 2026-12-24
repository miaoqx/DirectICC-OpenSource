# Input and output · 输入与输出

[English quick start](../README.md) · [中文快速开始](../README.zh-CN.md) · [Physics / 物理约定](physics.md)

## Case file · 清单

One UTF-8 JSON object describes one initial subshell and one pure multipole. Paths are resolved beside the manifest regardless of the calling directory. Create a complete working set with `directicc example example-data`.

每份 UTF-8 JSON 清单描述一个初态亚壳层和一种纯多极跃迁。文件相对于清单所在目录解析。运行 `directicc example example-data` 会生成与下例配套的全部 CSV。

```json
{
  "schema": 1,
  "normalization": "reduced-rho-v1",
  "synthetic": true,
  "multipole": "E2",
  "photon_energy_keV": 37.28939503172281,
  "radius_fm": 7.0,
  "bound": {"kappa": -1, "file": "bound.csv"},
  "continuum": [
    {"kappa": 2, "file": "continuum_2.csv"},
    {"kappa": -3, "file": "continuum_-3.csv"}
  ]
}
```

| Field / 字段 | Required value / 要求 |
|---|---|
| `schema` | Integer 1 / 整数 1 |
| `normalization` | Exactly `reduced-rho-v1`. A declaration of prepared data, with no automatic rescaling. / 声明输入已符合约定，不触发换算。 |
| `synthetic` | Optional boolean, default false. Keep true for the example. / 可选布尔值，默认 false。合成示例保留 true。 |
| `multipole` | E1–E10 or M1–M10. Lower case is accepted. / 纯电或磁多极，可小写。 |
| `photon_energy_keV` | Positive finite photon energy in keV. / 正的有限光子能量，不能填电子动能。 |
| `radius_fm` | Positive finite SC matching radius in fm. / 正的有限核面接续半径。 |
| `bound` | One wave with nonzero integer κ, absolute value ≤32. / 一个束缚态，κ 为非零整数，绝对值不超过 32。 |
| `continuum` | At least one allowed final κ, no repetition. / 至少一个允许末态，κ 不重复。 |
| `file` | Distinct sibling CSV filenames. Use ASCII letters or digits first, then letters, digits, `_`, `.`, `+` or `-` and the extension `.csv`. / 各文件同目录且不同名，用英数字开头。拒绝子目录、绝对路径、符号链接和保留设备名。 |

Unknown or duplicate JSON keys are errors. Use `directicc channels E2 --kappa -1` to list allowed final values. When changing the transition, supply matching CSVs. For user data, change `synthetic` to `false` and replace the numerical inputs.

未知字段和重复键均报错。`directicc channels E2 --kappa -1` 可列出允许的末态。使用自备数据时按实际情况设定 `synthetic`，并同步更换能量、半径、κ 和波函数。程序不会从文件名判断原子或壳层。

## CSV

Each file is UTF-8, optionally with a BOM. Use a comma, decimal point, optional e/E exponent and the exact header below. This excerpt shows syntax only. The generated example contains the full grids.

每个 UTF-8 文件可带 BOM。表头、列序固定，逗号分隔，小数点用英文句点，科学计数用 e 或 E。下列片段仅说明语法，不能单独运行。

```csv
r_a0,G,F
0,0,0
1.0e-8,9.9999998e-9,-2.199999956e-17
1.1e-8,1.0999999758e-8,-2.6619999414e-17
```

- At least eight rows per wave. All three columns are finite real numbers. The two components cannot both vanish everywhere. No extra columns, blank rows, complex values or Fortran D exponents.
- Radius `x = r/a₀` is nonnegative and strictly increasing. At zero both reduced components must vanish. The bound and continuum grids can differ.
- For each continuum grid `x` and bound grid `r`, use zero-based indexing and require `r[1] < x[0] < R/a₀ < 0.3 min(r[-1], x[-1])` and `x[6] ≤ r[-1]`. Start the continuum at a positive radius. Supply seven early samples within the regular near-origin regime. The fitting and interpolation rules are described in [Physics](physics.md).

每条波函数至少 8 行，三列均为有限实数，两个分量不能同时恒为零。不要写空行、额外列、复数或 Fortran 的 D 指数。半径非负且严格递增，零点处两个分量必须同时为零。两套网格不必相同。上式采用从 0 开始的下标。连续态首半径必须为正，起始 7 点应能反映近原点的正则行为。

## Arrays

The array API assumes the same [normalization](physics.md). The following runnable fragment uses the generated CSVs to illustrate direct construction. `read_wave(path, kappa)` is an alternative for a single CSV.

数组接口同样要求输入已归一化。下例从合成 CSV 取数组来演示直接构造。单个文件也可用 `read_wave(path, kappa)` 读取。

```python
from pathlib import Path
import numpy as np
from directicc import Case, RadialWave, compute, load_case

folder = Path("example-data")
source = load_case(folder / "case.json")

def wave(kappa, name):
    x, G, F = np.loadtxt(folder / name, delimiter=",", skiprows=1, unpack=True)
    return RadialWave(kappa, x, G, F)

case = Case(
    multipole="E2",
    photon_energy_keV=source.photon_energy_keV,
    radius_fm=7.0,
    bound=wave(-1, "bound.csv"),
    continuum=(wave(2, "continuum_2.csv"), wave(-3, "continuum_-3.csv")),
    synthetic=True,
)
result = compute(case, samples=1800)
print(result.partial(-3, "NP").sensitivity)
print(result.profiles[-3]["NP_cumulative_im"][-1])
```

`RadialWave` takes a copy. `save_case(case, directory)` writes new input files. `summary(result)` returns JSON-compatible metadata and numbers. `export(result, directory)` writes the result files. No source paths or machine identifiers are included.

`RadialWave` 复制输入数组。`save_case` 写新输入目录，`summary` 返回可转成 JSON 的结果，`export` 导出结果目录。导出内容不含输入路径或机器标识。

## Files and status · 输出和状态

| File | Contents / 内容 |
|---|---|
| `summary.json` | Units and constants, supplied and missing channels, SC/NP sums, complex amplitudes as `re` and `im`, inner/outer R1–R3 and weighted amplitudes, local diagnostics. / 常数、网格、通道完整性、两模型之和、复振幅、核内外三项及局部诊断。 |
| `channels.csv` | One row per model and final κ. Ratios with zero denominator are blank in CSV and null in JSON. / 每模型每末态一行。零分母比值留空，JSON 中为 null。 |
| `profile_K.csv` | One file per final κ, with K replaced by the signed integer. Radius, interpolated G/F for both waves, real and imaginary parts of `dM/dx` and `M(≤x)` for both models. / 含半径、插值后的四个分量、两模型被积函数及累积振幅实虚部。 |
| `report.html` | A self-contained bilingual inspector with the same sampled data. / 内嵌相同采样数据的双语离线查看器。 |

**Before sharing** review each result file. The HTML and profile CSVs expose sampled wavefunctions. The viewer's [MIT License](../LICENSE) applies to its code. Check rights for the data separately. Even `--summary-only` retains numerical results.

**分享前请逐份复核。** HTML 与曲线 CSV 含有波函数采样。查看器附带的 [MIT 许可证](../LICENSE) 适用于其代码，数据权限需另行核对。即便使用 `--summary-only`，文件中仍会保留计算结果。

The CLI caps profiles at 1,800 samples by default. `--samples N` accepts 64–8192. The first positive continuum radius, nuclear surface, tail boundary and common endpoint are retained. Other samples are selected from native panel boundaries on geometric, linear and index grids. The actual count can be lower than the cap. The first cumulative value already includes the interval from zero. The integrand is per unit `x`, including the measure factor C. A trapezoid rule applied to displayed points will generally differ from the full quadrature. The HTML button exports both models for the selected κ across the entire sampled range.

CLI 默认每条曲线上限 1800 点。`--samples N` 可设 64 至 8192。保留连续态首点、核面、尾段起点和共同终点，其他点从原分段边界中按对数、线性和索引位置选取。实际点数可能少于上限。首个累积值已含从零到首半径的积分。被积函数是对 `x` 的导数，已含 C。对抽样点做梯形积分一般不能复现完整求积。页面的导出按钮保存所选分波、两种模型和全部采样半径，缩放范围不影响 CSV。

`--summary-only` writes the first two files. Output directories must be new. Exit code 0 indicates normal completion, 1 a failed numerical self-check, 2 an invalid command, input, I/O or numerical error. `run --strict` returns 3 after writing diagnostics if a model sum is incomplete or needs review. A `WEAK` partial wave alone need not fail the complete sum. See [validation](validation.md).

`--summary-only` 只写前两份文件。输出目录必须尚不存在。正常结束返回 0，自检不通过返回 1，命令、输入、读写或计算错误返回 2。`run --strict` 在结果不完整或总量需要复核时先写结果，再返回 3。单个 `WEAK` 分波不一定导致总量不通过。
