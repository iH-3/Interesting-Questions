# 一些有趣的问题

按问题类别分目录，每道题的证明、源文件和相关程序存放在同一编号下。

## 矩阵不等式

### [20261214q1　半正定矩阵的元素乘积不等式](matrix-inequalities/20261214q1/)

对任意 $n$ 阶复 Hermite 半正定矩阵 $A=(a_{ij})$，下式成立。

$$
\prod_{i,j=1}^{n}|1-a_{ij}|\leq \prod_{i=1}^{n}|1-a_{ii}^{n}|.
$$

若有对角元为 $1$，两端同为零。一阶恒取等号。对于 $n\ge 2$ 且所有对角元都不为 $1$ 的情形，等号成立当且仅当 $A=0$，或同时重排行列后

$$
a_{ij}=s\omega^{i-j},\qquad \omega=e^{2\pi\mathrm{i}/n},\quad s>0,\quad s\ne1.
$$

后一族矩阵的每行相位遍历所有 $n$ 次单位根。它在二阶给出 $a_{11}=a_{22}=-a_{12}$，在三阶及以上没有实矩阵。

| 范围 | 证明 | 源文件 | 样本核验 |
| --- | --- | --- | --- |
| 实对称半正定矩阵 | [两页短证](matrix-inequalities/20261214q1/psd-product.pdf) | [psd-product.tex](matrix-inequalities/20261214q1/psd-product.tex) | [verify.py](matrix-inequalities/20261214q1/verify.py) |
| 复 Hermite 半正定矩阵 | [一般证明及等号分类](matrix-inequalities/20261214q1/hermitian-product.pdf) | [hermitian-product.tex](matrix-inequalities/20261214q1/hermitian-product.tex) | [verify_hermitian.py](matrix-inequalities/20261214q1/verify_hermitian.py) |

两份证明均可独立阅读。实数短证使用指数估计。复数版利用在单位根处精确的三角多项式处理相位，再用半正定核处理不相等的对角元。

在题目目录内用 XeLaTeX 编译相应源文件两次即可生成 PDF。源文件优先使用 Noto CJK 简体中文字体，也支持 TeX Live 的 Fandol 字体。

可选的核验程序仅使用 Python 3.8 及以上版本的标准库。运行 `python verify.py` 或 `python verify_hermitian.py` 可分别用整数运算核验 11,604 组实数样本或 11,616 组复数样本。两份证明均不依赖计算。

## 整函数

### [20261007q1　整函数乘法缺陷零集的相等性与代数超曲面的实现](entire-functions/20261007q1/)

给定整函数 $f\colon\mathbb C^n\to\mathbb C$，记

$$
P_f(x,y)=f(x+y)-f(x)f(y),\qquad X(f)=Z(P_f).
$$

对任意 $n\ge 1$，报告分类满足 $X(g)=X(f)$ 的全部整函数。若共同零集非空、真且不可约，则 $g=e^Lf$，其中 $L$ 为唯一的复线性泛函。第 13 节证明缺陷的分支重数至多为二并给出达到上界的例子。第 14 节给出从代数超曲面方程判定可实现性并恢复全部代表的方法。

[研究报告](entire-functions/20261007q1/entire-defect.pdf) · [正文](entire-functions/20261007q1/20261007q1.tex) · [XeLaTeX 编译入口](entire-functions/20261007q1/entire-defect.tex) · [恢复程序](entire-functions/20261007q1/recover.py) · [精确核验](entire-functions/20261007q1/verify.py)

## 偏微分方程

### [20261217q1　零初速度退化波方程的整体光滑解](partial-differential-equations/20261217q1/)

设 $f\in C_c^\infty(\mathbb R^n)$ 为实值函数。初值 $U(\cdot,0)=f$、$U_t(\cdot,0)=0$ 能否保证 $U_{tt}=U^2\Delta U$ 有整体光滑解？

当 $n\ge 2$ 时，有非负初值使解在有限时间内无法保持 $C^2$。**一维情形尚未解决。**

[原题与一维研究方向](partial-differential-equations/20261217q1/wave.pdf) · [高维反例](partial-differential-equations/20261217q1/wave_counterexample.pdf) · [源文件与核验方法](partial-differential-equations/20261217q1/)

## 数论

### [20260914q1　Euler 函数闭包与无穷等比数列](number-theory/20260914q1/)

从互素互异的正整数 $a_0,b_0$ 出发，每次可对集合中互素互异的 $a,b$ 加入 $\varphi(ab)$。若所得最小闭包无限，则其中包含 $\{aq^N:N=0,1,2,\ldots\}$，其中 $a,q$ 为正整数且 $q>1$。证明还给出一串可重复的合法操作，每轮将数列的一项变为下一项。

[证明](number-theory/20260914q1/euler-closure.pdf) · [正文](number-theory/20260914q1/20260914q1.tex) · [XeLaTeX 编译入口](number-theory/20260914q1/euler-closure.tex)
