# DirectICC Open Source 1.0.0

[English](README.md) · [输入和输出](docs/input.md) · [物理约定](docs/physics.md) · [验证与局限](docs/validation.md)

给定束缚态与连续态的实约化径向波函数，DirectICC 计算纯电或磁多极跃迁的内转换径向振幅、各分波贡献和已提供通道的非相干和。它同时计算表面接续模型 SC 与无穿透模型 NP。无需原子结构求解器、元素表、服务器或旧工程。

**Python ≥3.10** · [MIT 许可证](LICENSE) · [Qingxiang Miao (@miaoqx)](https://github.com/miaoqx) · [版本说明](CHANGELOG.md)

## 从合成算例开始

**无需安装即可看图。** 在本地用浏览器打开 [examples/synthetic-e2.html](examples/synthetic-e2.html)。选择“核内”和“对照 SC / NP 虚部”，可查看两种核场的差异。页面下方可展开“核内外分项积分”。

使用 Python 3.10 或更新版本。建议先进入独立虚拟环境，在源码目录运行以下命令。普通安装会在需要时由 pip 获取依赖，有本地轮包时可按下文离线安装。

```console
python -m pip install .
python -m directicc example example-data
python -m directicc run example-data/case.json -o results --strict
python -m directicc verify -o checks
```

打开 `results/report.html`。默认 E2 例子的初态 κ 为 −1，末态 κ 为 2、−3。SC 和 NP 的合成 α 之和分别约为 `3.90410087149e-7` 与 `3.90410051013e-7`。两套函数由解析表达式生成，未拟合任何原子，也没有按真实谱线归一化。

- 选择模型和末态分波，在同一半径联读波函数、被积函数和累积复振幅。G、F 分别是大、小分量。
- “主区间”侧重被积函数明显的区域。“全域”切到对数半径。“核内”可配合“对照 SC / NP 虚部”查看核面接续。
- 单击可固定光标，横拖可放大，方向键可逐点移动。“各自除以峰值”只调整波函数图的显示，图例和 CSV 保留原值。
- 报告和曲线 CSV 含有波函数采样。要避免生成这些文件，使用 `--summary-only`。摘要仍可能含研究结果，分享前请复核。

每个输出路径必须是**尚不存在的目录**。再次运行时另选目录。程序也提供同名 `directicc` 命令，安装环境的脚本目录未加入 PATH 时可用 `python -m directicc`。

## 自备数据

```console
python -m directicc channels E2 --kappa -1
python -m directicc run my-case/case.json -o my-results --summary-only
```

照 [格式说明](docs/input.md) 创建清单及各波函数的 `r_a0,G,F` CSV。半径用玻尔半径为单位，核半径用 fm，光子能量用 keV。输入需预先转换到 `reduced-rho-v1` 约定。程序不会自动求解电子态、推算结合能、修正相对符号或替输入做物理归一化。请自行确认连续态动能与跃迁能量、结合能相符。

程序支持 E1 至 E10、M1 至 M10，可以只提供部分允许分波。缺失通道时，程序列出 κ 并报告部分和。只有满占据、纯多极且通道齐备等假设成立时，才可按[物理约定](docs/physics.md)解释壳层系数。

## Python 接口

```python
from directicc import compute, export, load_case

case = load_case("example-data/case.json")
result = compute(case, samples=1800)
p = result.partial(2, "SC")
print(p.amplitude, p.alpha, p.status)
print(result.totals["SC"], result.case.missing)
export(result, "api-results")
```

`compute(case)` 默认只计算数值，指定 `samples=64` 至 `8192` 时附带曲线。完整例子可运行 `python examples/run_example.py api-example`。已有数组的用法见[接口示例](docs/input.md#arrays)。

## 安装、验证和边界

运行依赖为 NumPy 和 SciPy，详见[第三方说明](THIRD_PARTY.md)。有适配当前系统和 Python 的 DirectICC、NumPy、SciPy 轮包时，可在空环境运行以下命令。把 `wheelhouse` 换成本机轮包目录。

```console
python -m pip install --no-index --find-links wheelhouse directicc==1.0.0
python -m pip check
```

安装后从源码目录运行 `python -I -m unittest discover -s tests -v`。`verify` 单独复核 220 项场函数、80 项合成解析积分、SC 极点拒绝和极弱分波相消。`PASS` 仅代表当前网格上的局部数值检查通过。仍应独立核对物理输入、加密网格、延长外端并比较可靠参考结果。

当前范围不含真实原子精度验收、求解器、整套 Windows 桌面软件、E0、混合多极、动态核穿透或多体修正。请勿把合成误差当作真实 ICC 的精度。

## 引用与使用

> Qingxiang Miao. *DirectICC Open Source*, version 1.0.0 [software].

机器可读的引用信息见 [CITATION.cff](CITATION.cff)。如需复现计算，请同时注明物理模型、波函数来源与归一化、网格、依赖版本及数值诊断。波函数的来源应单独引用。

软件及文档采用 [MIT 许可证](LICENSE)。再分发软件副本或其实质部分时，请保留版权和许可声明。自备输入及其计算结果的权限需单独确认。另见[第三方说明](THIRD_PARTY.md)与[贡献指南](CONTRIBUTING.md)。
