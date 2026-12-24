# Dependencies and provenance · 依赖与来源

## License scope · 许可范围

Copyright (c) 2026 Qingxiang Miao. The [MIT License](LICENSE) covers the DirectICC code, documentation and synthetic examples. The embedded viewer in each exported report includes the full license notice. External dependencies keep their own licenses. Permission to use or share user-supplied wavefunctions and their results must be checked separately.

本项目的代码、文档和合成示例采用 [MIT 许可证](LICENSE)。每份导出报告都带有内嵌查看器的完整许可声明。依赖保留各自的许可证。使用和分享用户导入的波函数及其结果前，请单独核对权限。

## What is installed · 安装内容

| Component / 组件 | Use / 用途 | Distribution / 分发 |
|---|---|---|
| Python ≥3.10 | Interpreter, CLI, JSON, CSV, tests / 解释器、命令行、文件、测试 | Supplied separately / 另备 |
| NumPy ≥1.24 | Arrays, sums, Gauss–Legendre nodes / 数组、求和、求积点 | pip dependency / 单独安装 |
| SciPy ≥1.10 | Constants, B-splines, spherical functions / 常数、样条、球函数 | pip dependency / 单独安装 |
| setuptools ≥77.0.3 | Build backend / 构建后端 | Build time / 仅构建 |
| Browser with JavaScript and Canvas | Optional HTML plots / 可选离线查看 | User's browser / 本机浏览器 |

The DirectICC wheel contains its Python package and an original HTML/CSS/JavaScript report template. The template uses local system fonts and Canvas, with no remote scripts, fonts or images. The tests use Python's `unittest`. The CI configuration refers to the separately provided GitHub Actions checkout and Python setup actions. These actions are unnecessary for local runs.

Python, NumPy and SciPy are separate projects. Consult the license and notices supplied with each exact installed build, including any bundled numerical libraries, before preparing any binary redistribution. Useful project pages include [Python](https://www.python.org/), [NumPy](https://numpy.org/) and [SciPy](https://scipy.org/). None of their runtime files are vendored here.

DirectICC 轮包只包含本项目 Python 模块、报告模板及轮包元数据。模板使用系统字体和 Canvas，不加载远程资源。测试使用标准库。工作流引用 GitHub 提供的独立操作，本地运行无需这些操作。若另作二进制整包，需逐一核查实际版本及其底层数值库随附的许可和声明。

## Scope of source review · 源码审查范围

The radial fields, integration, selection rules, angular weights, cancellation criteria and synthetic checks were adapted from Qingxiang Miao’s DirectICC project. The extraction, solver-independent input layer, packaging, API, command interface, viewer, examples, documentation and tests were prepared with Codex assistance. See [formula pointers](docs/physics.md) and [validation limits](docs/validation.md).

核场、径向积分、选择定则、角权、相消判据及合成核对依据 Qingxiang Miao 的 DirectICC 原项目整理。提取通用逻辑、编写独立输入层、打包、接口、离线查看器、示例、文档和测试时使用了 Codex 辅助。详见[物理约定](docs/physics.md)与[验证边界](docs/validation.md)。

No CONTWVSA or GRASP source, binaries or solver archives are included. No BrIcc tables, private wavefunctions, atomic datasets, paper reproductions, historic results, runtime bundles or remote access settings are included. The example is generated from analytic functions in the package. Users are responsible for choosing inputs they can lawfully use and share.

本项目不包含 CONTWVSA 或 GRASP 求解器源码、二进制或原包，也不包含 BrIcc 表、私人波函数、原子数据集、论文全文、历史结果、运行时或远程连接设置。示例全部由包内解析函数生成。
