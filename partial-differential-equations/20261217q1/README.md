# 20261217q1　零初速度退化波方程的整体光滑解

设 $f\in C_c^\infty(\mathbb R^n)$ 为实值函数。是否总存在整体光滑解满足

$$
U_{tt}=U^2\Delta U,\qquad U(x,0)=f(x),\qquad U_t(x,0)=0?
$$

当 $n\ge 2$ 时，存在非负反例。**一维原问题尚未解决。** 零初值给出零解。对任意非零初值，第 16 稿给出逐次穿零构造，证明若解整体光滑，则每个 $f(x)\ne0$ 的固定点都必须无限次穿零，时刻趋于正无穷。

## 一维最新结论

[第 17 稿](wave_1d_averaging.pdf)研究高频扰动。以下结论区分了全空间解、局部逐段解和自由给定穿零数据的情形。

- **全空间解的失稳（定理 F，第 41 至 45 节）**。任给初值和固定点，可选支集有共同紧集界的光滑初值列，一致且在每个有限 $p$ 的 $W^{1,p}$ 中趋于原初值。相应解在该点极短时间内穿零两次，且首次穿零以前，空间和时间导数在同一列收缩区间上的 $L^1$ 范数同时趋于无穷。两次穿零均严格早于全空间最大时间。
- **速度的全部极限（定理 G，第 46 至 49 节）**。在上述初值收敛条件下，选取趋零且早于首次穿零的正时刻，速度的所有 $H^{-1}$ 强极限恰为在 $\{f>0\}$ 上非正、在 $\{f<0\}$ 上非负的紧支实 $H^{-1}$ 分布。当 $f=0$ 且允许变号扰动时，任意紧支实 $H^{-1}$ 分布都能实现。
- **两次穿零的定量构造（定理 E，第 31 至 38 节）**。另有一族非负初值趋于光滑平台。固定中心区的逐段解满足 $(\gamma_2-\gamma_1)/\gamma_1\to0$，两次速度绝对值的比趋于 $b$，其中 $1.30830220\le b\le1.30830221$。区间证明见第 51 节。
- **单步返回（定理 B、D）**。允许独立给定零点图和速度时，在 $C^{3/4}$ 和 $C^{1/4}$ 中同时接近水平图及常速度，仍可任意快地返回。第 39、40 节的平方和下界限于平均方程。

这些构造使用变化的初值。尚未实现一份初值在有限时间内的无穷次穿零。

## 逐次穿零与最大存在时间

在 $O=\{f\ne0\}$ 上，无须预设整体存在，就可以逐次求出第 $j$ 张零点图 $\gamma_j$ 和相应速度的绝对值。若整条实线上的解先在别处终止，较晚的时刻只表示分段拼接得到的局部解的零点。全空间的最大光滑时间恰为

$$
T_{\max}(f)=\min_{x\in O}\lim_{j\to\infty}\gamma_j(x)
=\lim_{j\to\infty}\min_{x\in O}\gamma_j(x).
$$

- [第 16 稿](wave_1d_return.pdf)第 1 至 24 节证明上述公式。第 25 至 28 节给出相邻两次最早穿零的时间差估计、三次方积分恒等式及其边界项。
- 第 29 至 32 节证明若有一维反例，就有最大时间和累积点相同、支集为单个闭区间且内部严格为正的非负反例。
- 第 33 至 34 节给出等价判据。对固定的光滑截断函数 $\rho$，寻找 $g_N=\rho P_N$，其中 $P_N$ 是在 $[-1,1]$ 上严格为正的有理系数多项式。要求中心第 $N$ 次穿零早于时刻一，且 $g_N$ 每一固定阶的导数都关于 $N$ 一致有界。第 15 稿尚未同时实现这两项要求。

先读[四页总览](wave.pdf)。[合编篇稿](20261217q1.tex) 使用单个 problemnote 环境，[独立编译入口](wave.tex) 载入该篇稿。各专题保留自己的公式编号。

## 阅读顺序

高维直接读第 1 稿。一维先读第 16 稿的逐次穿零构造和第 17 稿的失稳定理，再读第 15 稿的有限次等比穿零。第 2、6 稿分别给出首次穿零和有限次穿零的延拓论证。第 3 至 5 稿保留逐步减弱延拓条件的过程，第 6 稿已去掉其中的附加增长率条件。第 7 至 14 稿分别研究定量限制与稳定性。

| 序号 | 专题与 PDF | 源文件 | 精确核验 |
| --- | --- | --- | --- |
| 1 | [退化波方程的有限时间二阶导数爆破](wave_counterexample.pdf)（10 页） | [TeX](wave_counterexample.tex) | [程序](verify_wave.py) |
| 2 | [一维退化波方程的首次穿零与光滑延拓](wave_1d.pdf)（11 页） | [TeX](wave_1d.tex) | — |
| 3 | [反复穿零与有限时间奇性的两个必要条件](wave_1d_continuation.pdf)（10 页） | [TeX](wave_1d_continuation.tex) | — |
| 4 | [有限尺度积分界下的光滑延拓](wave_1d_contraction.pdf)（14 页） | [TeX](wave_1d_contraction.tex) | — |
| 5 | [一维退化波方程的特征线收缩与光滑延拓](wave_1d_rigidity.pdf)（23 页） | [TeX](wave_1d_rigidity.tex) | — |
| 6 | [一维退化波方程的有限次穿零与光滑延拓](wave_1d_finite_crossings.pdf)（20 页） | [TeX](wave_1d_finite_crossings.tex) | — |
| 7 | [一维退化波方程相邻穿零之间的梯度估计](wave_1d_diamonds.pdf)（22 页） | [TeX](wave_1d_diamonds.tex) | — |
| 8 | [一维退化波方程的穿零与特征流的伸缩](wave_1d_flow.pdf)（20 页） | [TeX](wave_1d_flow.tex) | — |
| 9 | [一维退化波方程穿零的梯度下界与严格余量](wave_1d_gap.pdf)（19 页） | [TeX](wave_1d_gap.tex) | — |
| 10 | [一维退化波方程的零点曲线与穿零间隔](wave_1d_trace.pdf)（18 页） | [TeX](wave_1d_trace.tex) | [程序](verify_wave_1d_trace.py) |
| 11 | [一维退化波方程首次穿零时的四分之一阶损失](wave_1d_first_trace.pdf)（25 页） | [TeX](wave_1d_first_trace.tex) | — |
| 12 | [一维退化波方程的多次穿零与初值稳定性](wave_1d_transmission.pdf)（29 页） | [TeX](wave_1d_transmission.tex) | [程序](verify_wave_1d_transmission.py) |
| 13 | [首次穿零的最早时间与光滑延拓](wave_1d_ray.pdf)（31 页） | [TeX](wave_1d_ray.tex) | [程序](verify_wave_1d_ray.py) |
| 14 | [零点曲线的反射与有限时间奇性](wave_1d_reflection.pdf)（35 页） | [TeX](wave_1d_reflection.tex) | — |
| 15 | [一维退化波方程的有限次等比穿零](wave_1d_geometric.pdf)（40 页） | [TeX](wave_1d_geometric.tex) | — |
| 16 | [一维退化波方程的逐次穿零与最大存在时间](wave_1d_return.pdf)（34 页） | [TeX](wave_1d_return.tex) | [程序](verify_wave_1d_return.py) |
| 17 | [一维退化波方程的高频扰动与相邻穿零](wave_1d_averaging.pdf)（51 页） | [TeX](wave_1d_averaging.tex) | [有理区间](verify_wave_1d_averaging.py) · [符号核验](verify_wave_1d_profiles.py) |

## 编译与复核

在本目录中用 XeLaTeX 对 wave.tex 或任一专题的 .tex 文件编译两遍。需要 Noto CJK 简体中文字体或 TeX Live 的 Fandol 字体。合编时只插入 20261217q1.tex。

下列四个程序使用 Python 3.8 及以上版本的标准库。它们分别核验高维构造的有理数比较、第 10 稿的 4/5 界、第 12 稿的标量不等式及第 13 稿的常数估计。解析论证见各稿正文。

```sh
python3 verify_wave.py
python3 verify_wave_1d_trace.py
python3 verify_wave_1d_transmission.py
python3 verify_wave_1d_ray.py
```

第 16 稿另用 SymPy 作符号核验（本次使用 1.14.0）。它逐项检查第 4、5、20、26 节的特征公式，第 27、28 节的通量与边界符号，以及第 30、31 节的对数坐标变换和一阶系统。程序不验证存在性、紧性或极限论证。

```sh
python3 verify_wave_1d_return.py
```

第 17 稿的有理区间程序只用 Python 3 标准库。它在第 35 节极限方程的首正根处包围时间积分和速度，逐步排除更早的根。符号程序用 SymPy 检查平均值与起伏的方程、两族特征的符号、穿零传递矩阵、两个可解模型及速度积分的缩放。这些检查不替代正文的解析证明。请保留 Python 的断言检查。

```sh
python3 verify_wave_1d_averaging.py
python3 verify_wave_1d_profiles.py
```

[七组精确核验输出](verification.txt)

## 一维数值试验

[程序](wave_1d_probe.cpp) 复算第 15 稿第 30 节。依次传入网格小区间数、时间步长因子、截止时间和探测点横坐标的分子，分母固定为 256。程序利用周期初值的反射对称性在单位区间上计算。与紧支初值的比较条件见第 29 节。

```sh
g++ -std=c++17 -O3 -march=native -ffp-contract=off wave_1d_probe.cpp -o probe
for M in 4096 8192 16384 32768
do
  ./probe "$M" 0.85 9.76 61
done
./probe 16384 0.55 9.76 61
```

[五组逐次穿零记录](probe-results.txt) 中每组第一间隔从初始时刻计起。后期变号次数对步长和网格敏感，浮点结果不参与证明。第 15 稿附录的无限穿零候选在过渡区不满足方程，第 31 节的确切爆破解初值无界，均不能用作原题的一维反例。
