# Numerical validation · 数值验证

[English](../README.md) · [中文](../README.zh-CN.md) · [Physics / 物理约定](physics.md)

Run from the installed environment. Choose a new directory for each saved check. The unit tests are run from the source root.

安装后从源码目录运行。保存复核结果时请使用新目录。

```console
python -I -m directicc verify --out checks
python -I -m unittest discover -s tests -v
```

## Synthetic reference set · 合成参考组

Local run of DirectICC 1.0.0 on Windows with Python 3.10.0, NumPy 2.2.6 and SciPy 1.15.3. The observations are rounded. Reproduce them from `verification.json` and the two comparison CSVs. Floating-point libraries and constants can change the last digits.

本机使用 DirectICC 1.0.0、Windows、Python 3.10.0、NumPy 2.2.6 和 SciPy 1.15.3。下表为取舍后的实测值。完整精度由 `verification.json` 和两份逐项 CSV 给出。平台、物理常数和数学库会影响末位。

| Check / 项目 | Cases / 数量 | Acceptance / 阈值 | Observed / 实测 |
|---|---:|---:|---:|
| Field real/imaginary components / 场函数分量 | 220 | max relative < 2e−12 | 5.77e−15 |
| Complex integrals / 复振幅解析积分 | 80 | max relative < 1e−7 | 1.27e−13 |
| Near-zero SC denominator / 接续极点 | 1 | reject / 拒绝 | rejected / 已拒绝 |
| Nearly cancelled SC M1 / 极弱分波 | 1 | condition > 1e10 | 2.66e13 |

- `functions.csv` compares orders 0–10 at ten arguments, with both interior SC and outgoing fields. A separate 360-digit Decimal sine/cosine recurrence produces the reference. The statistic takes the largest componentwise relative error.
- `analytic.csv` compares E1–E10 and M1–M10, two final waves and two field models each. Synthetic reduced functions are proportional to $x^p e^{-2x}$ with small-component multipliers −0.22 and 0.13. The bound grid has 2,901 points and the continuum grid has 3,400. Reference moments use the finite Hankel expansion, factorial integrals on the positive half-line and short series for the small SC interior. The statistic is $|M-M_{\rm ref}|/|M_{\rm ref}|$.
- The SC M1 cancellation case reverses the sign of the small component with a $10^{-12}$ imbalance. Its relative sensitivity is about 0.38. It must be `WEAK` in the full synthetic set and against a unit reference sum, and `REVIEW` against its own contribution.

`functions.csv` 分别核对实部与虚部，参考值来自独立高精度三角函数级数和递推。`analytic.csv` 覆盖 E1 至 E10、M1 至 M10，每种两个末态、两种核场。参考积分使用有限 Hankel 展开及核内小区间级数。极弱 M1 例子要求强相消时既能提示该支自身相对精度不足，又能识别其对完整总量的影响很小。

## Additional tests · 补充测试

The `unittest` suite extends the 80 comparisons in `verify` with 56 amplitudes from six other initial κ values. The cases are (1, M1), (−2, E1), (2, E2), (−3, M2), (3, M3) and (4, E4). The small-component factors are −0.17 and 0.11. The test derives the powers and radial combinations separately and uses the same analytic moment formula. It compares 54 nonzero amplitudes at a relative tolerance of 1e−7. For the two magnetic results with κᵢ + κf = 0, both the amplitude and the coefficient must equal zero exactly. Relative error is undefined there.

在 `verify` 的 80 项对照之外，`unittest` 还覆盖上列 6 个初态 κ 与多极性组合的 56 个振幅。小分量系数为 −0.17 和 0.11。测试另行构造幂次和径向组合，复用解析矩公式。54 项非零振幅按相对误差小于 10⁻⁷ 判定。另两项磁跃迁满足 κᵢ + κf = 0，直接检查振幅与分波系数严格等于零，避免用零作分母。

The offline demo test compares the bundled HTML with the installed viewer template. It recombines the inner and outer radial terms, checks both complex components at the last cumulative sample and sums the partial coefficients for each model.

离线演示测试会比较随附 HTML 与安装包的查看器模板，核对核内外径向分项的线性组合、累积振幅终点的实部和虚部，以及 SC 和 NP 各自的分波系数之和。

## Local diagnostics · 局部诊断

Let $u_j$ denote a coefficient-weighted term in $dM/d\rho$. The reported `absolute` is $A=\sum_j\int |u_j|\,d\rho$. The condition indicator is $A/|M|$. A large value indicates cancellation across terms or radii.

`absolute` 为各带系数被积项绝对值积分的和。它与总振幅模之比反映不同项和不同半径区间的相消。

| Component / 分项 | Definition / 定义 |
|---|---|
| `quadrature` | Difference of 8- and 4-point amplitudes / 8 点与 4 点求积振幅的绝对差 |
| `interpolation` | Degree-five versus degree-seven spline / 五次与七次样条的振幅差 |
| `origin` | Leading power versus anchored even correction / 仅正则幂与带偶次修正之间的振幅差 |
| `tail` | Absolute integral over the final 20% of radius / 末端 20% 半径区间的绝对积分 |
| `roundoff` | Maximum of $64\epsilon A$ and discrepancies between component, pointwise and region sums / 舍入基线与三种合并方式差异的最大值 |

The five components sum to $\delta M$. For $s_f$ defined in [Physics](physics.md), the propagated indicator is $\delta\alpha_f=s_f(2|M|\delta M+\delta M^2)$. This is a sensitivity estimate. It provides no bound on the omitted infinite tail, on the electronic input or on model error.

五项相加得到 $\delta M$。传播后的 $\delta\alpha_f$ 用于诊断。该估计无法严格约束网格外的无穷尾项、电子波函数误差或模型误差。

- **PASS** requires a nonzero channel amplitude and $\delta M\le10^{-6}|M|$.
- **WEAK** applies to a remaining channel only for a complete positive total with $\delta\alpha_f\le10^{-10}\alpha_{\rm sum}$.
- **REVIEW** covers other unresolved channels. A sum also needs review if nonpositive, if any channel needs review, or if $\sum_f\delta\alpha_f>2\times10^{-6}\alpha_{\rm sum}$.
- **PARTIAL** denotes an otherwise acceptable incomplete sum. Missing channels are always listed, even when the sum also needs review.

分波通过要求非零振幅且相对指标不大于 $10^{-6}$。未达到时，仅当分波齐全、总量为正且该支对总量的估计影响不超过 $10^{-10}$，才标为 WEAK。其余标为 REVIEW。总量还检查各支传播指标之和与总量之比，阈值为 $2\times10^{-6}$。通道不全时，正常的局部结果也只能标为 PARTIAL。

## What remains untested · 尚未验证的范围

The checks isolate the radial algorithm. They cannot certify energy matching, physical normalization, many-body approximations, shell occupancy, a solver, a real atomic benchmark, independent grid convergence, or a packaged Windows application. Inspect sensitivity terms and repeat with independently refined and extended inputs. A configured workflow is not evidence of a completed remote CI run.

这些检查仅覆盖独立算法和软件接口，不能认定连续态能量、归一化、多体近似、壳层占据、实际原子基准或完整 Windows 桌面版正确。请用独立加密与延长的原始网格复算。工作流配置本身也不能证明已在远端执行成功。
