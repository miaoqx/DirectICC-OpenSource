# Release notes · 版本说明

## 1.0.0

DirectICC evaluates internal conversion radial amplitudes from supplied reduced electron wavefunctions. Start with the [synthetic E2 report](examples/synthetic-e2.html) by opening a local copy in a browser, or follow the [installation and run instructions](README.md).

- **Computation** — Pure E1–E10 and M1–M10 transitions, SC and NP fields, allowed final κ values, partial amplitudes and sums with explicit channel completeness.
- **Diagnostics** — Numerical sensitivity, cancellation, near-pole rejection and separate treatment of negligible and unresolved contributions.
- **Inputs and exports** — A JSON manifest with CSV spinors, Python API, command line, JSON and CSV results. A self-contained bilingual HTML report links the wavefunctions, integrand and cumulative integral at the same radius.
- **Checks** — The `verify` command covers 220 field comparisons, 80 synthetic analytic amplitudes, an SC pole and cancellation. The test suite also checks other initial states, input handling, exports and license notices.

The program does not solve electron states or supply atomic data. The tests do not establish real-atom accuracy or certify a desktop application. See [validation](docs/validation.md), [physics conventions](docs/physics.md) and [license](LICENSE).

### 中文

DirectICC 从用户提供的约化电子径向波函数计算内转换振幅。可用浏览器直接打开本地[合成 E2 报告](examples/synthetic-e2.html)，也可按[中文说明](README.zh-CN.md)安装和复算。

- **计算**　支持纯 E1 至 E10、M1 至 M10，计算 SC 和 NP 两种核场的分波振幅与系数之和，列出允许的末态 κ 和缺失通道。
- **诊断**　检查数值敏感性、强相消和核面接续极点，区分对总量影响很小的分波与仍需复核的结果。
- **输入和导出**　提供 JSON 清单、CSV 波函数、Python 接口、命令行和 JSON、CSV 结果。双语离线 HTML 报告可在同一半径联读波函数、被积函数和累积积分。
- **复核**　`verify` 覆盖 220 项场函数、80 项合成解析振幅、SC 极点和强相消。测试还覆盖其他初态、错误输入、结果导出和许可声明。

本版不求解电子态，不附带原子数据库。合成检查不能证明实际原子精度或整套桌面程序通过验收。详见[数值验证](docs/validation.md)、[物理约定](docs/physics.md)和[许可证](LICENSE)。
