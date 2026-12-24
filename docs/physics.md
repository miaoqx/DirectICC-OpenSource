# Radial conventions · 径向约定

[Input / 输入](input.md) · [Checks / 验证](validation.md)

## Prepared waves · 预处理波函数

`reduced-rho-v1` uses real, reduced large and small components $G,F$. The radial factors of $1/r$ in the spinors cancel the volume element. Do not multiply by $r^2$ or divide the components by the radius. Retain the relative sign of $G$ and $F$ within each spinor. A global sign reversal of a single spinor reverses the channel amplitude and preserves its squared magnitude.

输入是实约化大、小分量，已含半径因子。积分时不另乘 $r^2$，也不把输入再次除以半径。保留同一旋量两个分量间的相对符号。将一条波的两分量同时反号会翻转该通道振幅，模平方保持不变。

$$
x = r/a_0,\quad C=1/\alpha_{\rm fs},\quad \rho=Cx,\quad
k=E_\gamma/(m_ec^2),\quad \beta=kC,\quad q=R/a_0,\quad z=\beta x,\quad b=\beta q.
$$

$E_\gamma$ is in keV, while $R$ and $a_0$ in the ratio $q$ are in fm. The code takes the fine-structure constant, Bohr radius and electron rest energy from SciPy and records them in the summary. The photon energy sets the field. Supply a continuum state at the appropriate positive kinetic energy $T$, typically $T=E_\gamma-B$ for binding energy $B$ under the chosen atomic approximation. No binding or recoil calculation is included.

光子能量以 keV 输入，$q$ 中两种长度均以 fm 表示。物理常数取自 SciPy 并写入摘要。场函数使用光子能量，用户需要在选定的原子模型下提供合适正动能的连续态，通常取 $T=E_\gamma-B$。本模块不计算结合能或反冲。

For a physical bound state use $\int (G_i^2+F_i^2)\,d\rho=1$. If the supplied reduced pair is normalized in $dx$, divide both components by $\sqrt C$. Use a real energy-normalized continuum in the same $\rho$ convention, with energy measured in electron rest-energy units. For a free asymptotic tail define $W=1+T/(m_ec^2)$ and $u=\sqrt{W^2-1}$. Its large-component oscillation amplitude is $\sqrt{(W+1)/(\pi u)}$, with small-component amplitude smaller by $u/(W+1)$. An asymptotic consistency diagnostic is

$$
D = \frac{\sqrt{G_f^2+[(W+1)F_f/u]^2}}{\sqrt{(W+1)/(\pi u)}}\ \longrightarrow\ 1.
$$

A finite interval can still contain Coulomb corrections. The continuum integral of squared components over a finite grid has no unit-norm requirement. The program applies no automatic normalization. Multiplying one input by a real constant $a$ rescales the corresponding $M$ by $a$ and its contribution to $\alpha$ by $a^2$.

物理束缚态按 $d\rho$ 归一到 1。如果原约化波函数按 $dx$ 归一，两分量均需除以 $\sqrt C$。连续态按以电子静能为单位的能量归一，远区自由波振幅应符合上式。有限半径仍可能有库仑修正，不能把连续态在有限网格上归一到 1。程序不自动校正这些条件。输入振幅放大 $a$ 倍会使相应分波系数放大 $a^2$ 倍。

## Fields · 核场

Both models use the outgoing spherical Hankel function $h_n^{(1)}=j_n+{\rm i}y_n$ outside the surface. NP extends it inward. SC matches a regular solution at $R$.

两种模型在核外均用第一类球 Hankel 函数。NP 直接向内延拓，SC 取核面接续的正则解。

$$
X_n^{\rm NP}(z)=h_n^{(1)}(z),\qquad
X_n^{\rm SC}(z)=
\begin{cases}
j_n(z)h_n^{(1)}(b)/j_n(b) & z\le b,\\
h_n^{(1)}(z) & z>b .
\end{cases}
$$

The field is continuous at the surface. Its derivative may jump. SC evaluation rejects a near-zero matching denominator. Small arguments up to 0.5 use a scaled series for $j_n$ and scaled recurrence for $y_n$. Larger arguments use SciPy. The integrator never evaluates a singular field at the origin.

核面处函数值连续、导数可能跳变。SC 分母接近零点时拒绝计算。小自变量使用缩放级数和递推，较大自变量使用 SciPy。求积点不含零。

## Channel amplitudes · 分波振幅

Write $i=\kappa_i$, $f=\kappa_f$, $j(\kappa)=|\kappa|-1/2$ and $\ell(\kappa)=\kappa$ for positive $\kappa$ or $-\kappa-1$ otherwise. Keep $|j_i-j_f|\le L\le j_i+j_f$. Require $\ell_i+\ell_f+L$ even for electric transitions and odd for magnetic ones.

$i,f$ 为初末态 Dirac 量子数。按角动量三角条件选通道，电多极要求 $\ell_i+\ell_f+L$ 为偶数，磁多极为奇数。

$$
R_{1,n}=\int G_iF_fX_n\,d\rho,\qquad
R_{2,n}=\int F_iG_fX_n\,d\rho,\qquad
R_{3,n}=\int (G_iG_f+F_iF_f)X_n\,d\rho .
$$

$$
M_{EL}=(i-f-L)R_{1,L-1}+(i-f+L)R_{2,L-1}+L R_{3,L},
\qquad
M_{ML}=(i+f)(R_{1,L}+R_{2,L}).
$$

For M transitions the stored third term is zero. Add the complex interior and exterior amplitudes before taking a squared magnitude. Distinct final channels add incoherently. The closed-subshell convention is

$$
s_f=\frac{\pi k}{C}\frac{4|if|}{L(L+1)}
\begin{pmatrix}
j_i & j_f & L\\
1/2 & -1/2 & 0
\end{pmatrix}^{\!2},
\qquad \alpha_f=s_f |M_f|^2,\qquad
\alpha_{\rm shell}=\sum_{f\ \rm allowed}\alpha_f .
$$

磁多极的第三项输出为零。同一末态的核内外复振幅先相加，再取模平方。不同末态的系数非相干相加。角权按满占据亚壳层定义。缺少任一允许末态时只给已提供通道的和。未引入空位占据修正、混合多极相位或壳层间耦合。

## Domain and interpolation · 区间与插值

1. Integrate from zero to the shorter input endpoint. Split at every common-domain native knot above the first continuum point $x_0$, at $x_0$, $q$, and at 80% of the endpoint. Fit each spinor on its own grid with a degree-five spline. Apply eight-point Gauss–Legendre quadrature to each panel with $d\rho=C\,dx$.
2. Below $x_0$, use regular finite-potential powers $p_G=\ell(\kappa)+1$ and $p_F=\ell(-\kappa)+1$. Divide each of the four components by $(x/x_0)^p$ at the first seven continuum radii and fit $a+d[(x/x_0)^2-1]$ with $a$ fixed by the first sample. Multiply the powers back for the origin panel. A leading-power variant sets $d=0$.
3. Accumulate real and imaginary parts separately, using NumPy extended precision where available and `math.fsum` across blocks. The display samples the primary quadrature, with cumulative values anchored to the block reductions at boundaries. The origin contribution is reported separately.

积分终点为较短网格的末端。用两套网格在共同区间的节点并集、连续态首点、核面、末端 80% 位置分段。各波按自身网格做五次样条，每段 8 点 Gauss–Legendre 求积。原点至连续态首点之间采用有限核势下的正则幂次，首 7 点拟合锚定偶次修正。实虚部分开求和，扩展精度随平台不同。显示的累积曲线来自主求积，各块终点与分量合并结果一致。

## Formula pointers · 公式索引

The radial convention follows the DirectICC reading of Band et al. (2002), equations (23), (26) and (28)–(31). Mathematical references include [DLMF 10.47](https://dlmf.nist.gov/10.47), [10.49.6](https://dlmf.nist.gov/10.49.E6), [10.51](https://dlmf.nist.gov/10.51) and [10.53](https://dlmf.nist.gov/10.53). The links are reading references. No network access is needed to compute or verify.
