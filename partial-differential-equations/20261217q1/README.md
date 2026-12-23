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
- [第 16 页式 (27) 至 (29) 及第 17 至 24 页的证明](wave.pdf#page=16) 从未分频能量的精确收支出发，用穿零前实际损失的能量控制穿零附近的增能。记 $a=\sqrt{U^2+\varepsilon^2}$，$e_0=U_{xt}^2+a^2U_{xx}^2$。在任意光滑存在区间上得到

  $$
  2\int_0^S\int_{\mathbb R}a|U_t|U_{xx}^2\,dx\,dt
  \le C\int_0^S\int_{\mathbb R}e_0^{5/4}\,dx\,dt .
  $$

- [第 24 页式 (38)、(39) 及第 25 至 28 页的证明](wave.pdf#page=24) 对原始分频能量 $q_\lambda^2+a^2g_\lambda^2$ 的两个源项取绝对值，再对时间、空间和全部频段求和。上界仍为上式右端，限制到 $\lambda a<L$ 的增能区也不损失最大斜率因子。
- [第 29 页式 (43) 及第 30 至 37 页的证明](wave.pdf#page=29) 按一阶导数选取快速穿零区 $\mathcal T_\theta$。区内 $e_0^{5/4}$ 的积分至多为区外 $UU_t<0$ 一侧相应积分的 $C\theta$ 倍。式 (51) 用穿零前的耗能吸收区内两族高次能量的全部增能。
- [第 38 至 40 页式 (52) 至 (55)](wave.pdf#page=38) 按波速选择时空矩形，控制 $U_{xt}$ 在每个矩形上的振荡和平均值。记 $Y_s$ 为区外 $|aU_{xx}|^s$ 的时空积分，$Y_+(t)$ 为 $Y_{5/2}$ 中限于 $[0,t]$ 且只取 $UU_t>0$ 的部分。对 $F(t)=\int e_0(x,t)\,dx$ 有

  $$
  F(t)-F(0)\le C Y_{5/2}^{1/5}Y_+(t)^{4/5},\qquad
  \int_0^S|F'(t)|\,dt+\int_0^S\int_{\mathbb R}e_0^{5/4}\,dx\,dt\le C Y_{5/2}.
  $$

  [第 40 页式 (54)](wave.pdf#page=40) 还保留了耗能项。式 (55) 以 $CY_{5/2}$ 控制原始分频能量的源项绝对值之和。上述常数与 $\varepsilon$、$S$ 和穿零次数无关。

**一维问题的缺口**在于尚未从一般初值 $f$ 和时限 $T$ 得到 $Y_{5/2}$ 的一致上界。式 (24) 用的是另一种带权能量，式 (55) 不能直接消去其中的 $L$。式 (20) 的统一上界也尚未得到。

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
