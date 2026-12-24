# Contributing · 参与开发

[English overview](README.md) · [中文说明](README.zh-CN.md) · [Validation / 验证](docs/validation.md)

## Reproduce a change · 复现改动

Use a fresh Python 3.10+ environment. From the source root, install a non-editable copy, then run the checks below. Reinstall after changing the package. Use new output directories on subsequent runs.

请从独立的 Python 3.10 或更新版本环境开始。在源码根目录安装并测试。每次改动包内文件后重新安装，重复运行时更换输出目录。

```console
python -m pip install .
python -m pip check
python -I -m unittest discover -s tests -v
python -I -m directicc verify -o checks
python -I -m directicc example sample-input
python -I -m directicc run sample-input/case.json -o sample-output --strict
```

For numerical changes include the transition, κ values, units, field model, grids, expected behavior and an independent reference or limiting case. Explain any changed tolerances. Separate absolute errors at a zero from relative errors at nonzero amplitudes. Keep [physics conventions](docs/physics.md) and both README files in sync.

数值改动请说明多极性、κ、单位、核场模型、网格、预期行为，以及独立参考值或极限情形。阈值变更要有依据。零振幅请核对绝对误差，非零振幅再考察相对误差。同步更新[物理约定](docs/physics.md)与中英文说明。

For viewer changes, regenerate the synthetic E2 report with the commands above and review the result before replacing `examples/synthetic-e2.html`. Check both languages, both models, each partial wave, the nuclear interior and the exported CSV. Keep the embedded viewer license intact. Use the [documented environment](docs/validation.md) to minimize changes in floating-point data.

修改查看器后，用上述命令重新生成 E2 示例，核对后再替换 `examples/synthetic-e2.html`。检查两种语言、两种模型、各分波、核内视图和 CSV 导出。保留内嵌查看器的许可声明。使用[记录的环境](docs/validation.md)可减少浮点数据差异。

## Safe examples and reports · 示例与问题报告

- Give the DirectICC, Python, NumPy and SciPy versions, the smallest reproducing command, expected output and actual behavior. Prefer a synthetic input generator. Remove account details and local paths.
- Use only material you are entitled to share under the [MIT License](LICENSE). Document the origin of new code and test cases. Keep external solvers, proprietary tables, private wavefunctions, credentials and unpublished results out of contributions.
- Reports and profiles contain samples. Even `--summary-only` retains calculated quantities. Inspect all attachments before sharing.

- 反馈问题请给出 DirectICC、Python、NumPy 和 SciPy 的版本、最小复现命令、预期结果和实际表现。优先提供合成输入生成方法。去除账户信息与本机路径。
- 请仅贡献有权按 [MIT 许可证](LICENSE) 共享的内容，说明新代码与用例的来源。请勿提交第三方求解器、专有表格、私有波函数、凭据或未发表结果。
- 离线报告和曲线包含波函数采样。即使使用 `--summary-only` 也会保留计算值。分享前请逐份检查附件。
