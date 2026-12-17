# 20261217q1　零初速度退化波方程的整体光滑解

设 $f\in C_c^\infty(\mathbb R^n)$ 为实值函数。是否总存在整体光滑解满足

$$
U_{tt}=U^2\Delta U,\qquad U(x,0)=f(x),\qquad U_t(x,0)=0?
$$

**结论分维数。** 当 $n\ge 2$ 时，存在非负反例。一维的零初值给出零解，一般情形在本组研究中尚未解决。首次穿零可以光滑通过。要沿穿零路线得到反例，需证明同一个初值在同一个空间点于有限时间内穿零无穷多次。

先读[两页总览](wave.pdf)。[合编篇稿](20261217q1.tex) 使用单个 problemnote 环境，[独立编译入口](wave.tex) 载入该篇稿。各专题保留自己的公式编号。

## 阅读顺序

高维直接读第 1 稿。一维先读第 2、6、15 稿。第 3 至 5 稿保留逐步减弱延拓条件的过程，第 6 稿已去掉其中的附加增长率条件。第 7 至 14 稿分别研究定量限制与稳定性。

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

## 编译与复核

在本目录中用 XeLaTeX 对 wave.tex 或任一专题的 .tex 文件编译两遍。需要 Noto CJK 简体中文字体或 TeX Live 的 Fandol 字体。合编时只插入 20261217q1.tex。

下列程序使用 Python 3.8 及以上版本的标准库。它们分别核验高维构造的有理数比较、第 10 稿的 4/5 界、第 12 稿的标量不等式及第 13 稿的常数估计。解析论证见各稿正文。

```sh
python3 verify_wave.py
python3 verify_wave_1d_trace.py
python3 verify_wave_1d_transmission.py
python3 verify_wave_1d_ray.py
```

[本次精确核验输出](verification.txt)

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
