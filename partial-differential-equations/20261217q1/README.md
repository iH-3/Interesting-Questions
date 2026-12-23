# 20261217q1　零初速度退化波方程的整体光滑解

给定实值函数 $f\in C_c^\infty(\mathbb R^n)$，下列初值问题是否总有定义在 $\mathbb R^n\times[0,\infty)$ 上的光滑解？

$$
U_{tt}=U^2\Delta U,\qquad U(x,0)=f(x),\qquad U_t(x,0)=0.
$$

**一维情形尚未解决。** 对任意这样的 $f$，局部光滑解存在且唯一。仍需证明它总能延拓到任意有限时刻，或给出一个不能整体光滑延拓的初值。

**当 $n\ge 2$ 时，答案是否定的。** 对每个这样的维数，都存在非负初值和有限的 $T>0$，使得方程在 $\mathbb R^n\times[0,T]$ 上没有 $C^2$ 解。

## 一维研究方向

先尝试证明整体存在。保持零初速度，对 $U_{tt}=(U^2+\varepsilon^2)U_{xx}$ 的解建立与 $\varepsilon$ 无关的估计，再令 $\varepsilon\downarrow0$。

- [第 2 页](wave.pdf#page=2) 说明选取这条路线的理由和估计的适用范围。
- [第 3 至 9 页](wave.pdf#page=3) 对 $p=U_x$ 分频估计。高阶范数的对数由空间斜率上界控制，斜率上界又由 $p$ 的半阶 Sobolev 半范数的平方及常数项控制。
- [第 10 页式 (17) 至 (19)](wave.pdf#page=10) 给出两族特征的源项和半范数平方的精确变化公式。
- [第 11 页式 (20) 至 (23)](wave.pdf#page=11) 将积分改写为相邻空间尺度上同一对特征的贡献，无需除以两条特征的相对速度。把两族特征的完整乘积写成同一中心、跨度为 $h$ 和 $3h$ 的差分乘积。
- [第 12 页式 (24) 及第 13 至 15 页的证明](wave.pdf#page=12) 估计穿零附近的合计贡献。保留各尺度内的抵消后，取绝对值再对时间和尺度求和。该估计不含穿零次数，也无需控制 $U_t/a$。

**一维问题的缺口**是式 (20) 在任意有限时段上仅依赖初值与时限的统一上界。式 (24) 的右端仍含空间斜率上界和快速穿零区以外的分频能量。正则化时，若覆盖全部零点，还需计入式 (24) 中的高频项。

## 正文与源文件

| 内容 | 正文 | 源文件 |
| --- | --- | --- |
| 原题、局部解与一维研究方向 | [wave.pdf](wave.pdf) | [20261217q1.tex](20261217q1.tex) · [编译入口](wave.tex) |
| 高维反例的构造与证明 | [wave_counterexample.pdf](wave_counterexample.pdf) | [wave_counterexample.tex](wave_counterexample.tex) |

## 编译与核验

在本目录用 XeLaTeX 分别编译两遍。中文字体可用 Noto Serif CJK SC 和 Noto Sans CJK SC，或 Fandol。

~~~sh
xelatex -halt-on-error wave.tex
xelatex -halt-on-error wave.tex
xelatex -halt-on-error wave_counterexample.tex
xelatex -halt-on-error wave_counterexample.tex
python3 verify_wave.py
~~~

[verify_wave.py](verify_wave.py) 用 Python 标准库核对高维反例中的多项式比较、常数界和二维延拓估计的有理数递推。微分方程的解构造与唯一性论证见正文。
