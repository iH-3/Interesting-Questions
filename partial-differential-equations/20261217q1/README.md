# 20261217q1　零初速度退化波方程的整体光滑解

给定实值函数 $f\in C_c^\infty(\mathbb R^n)$，下列初值问题是否总有定义在 $\mathbb R^n\times[0,\infty)$ 上的光滑解？

$$
U_{tt}=U^2\Delta U,\qquad U(x,0)=f(x),\qquad U_t(x,0)=0.
$$

**一维情形尚未解决。** 对任意这样的 $f$，局部光滑解存在且唯一。仍需证明它总能延拓到任意有限时刻，或给出一个不能整体光滑延拓的初值。

**当 $n\ge 2$ 时，答案是否定的。** 对每个这样的维数，都存在非负初值和有限的 $T>0$，使得方程在 $\mathbb R^n\times[0,T]$ 上没有 $C^2$ 解。

| 内容 | 正文 | 源文件 |
| --- | --- | --- |
| 原题、局部解与各维结论 | [wave.pdf](wave.pdf) | [20261217q1.tex](20261217q1.tex) · [编译入口](wave.tex) |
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
