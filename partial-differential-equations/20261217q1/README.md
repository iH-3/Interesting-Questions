# 20261217q1　零初速度退化波方程的整体光滑解

设 $f\in C_c^\infty(\mathbb R^n)$ 为实值函数。是否总存在整体光滑解满足

$$
U_{tt}=U^2\Delta U,\qquad U(x,0)=f(x),\qquad U_t(x,0)=0?
$$

当 $n\ge 2$ 时，存在非负反例。**一维原问题尚未解决。** 零初值给出零解。对任意非零初值，第 16 稿给出逐次穿零构造，证明若解整体光滑，则每个 $f(x)\ne0$ 的固定点都必须无限次穿零，时刻趋于正无穷。

## 第 102 稿　收缩区域外的穿零时刻与速度

[研究稿](wave_1d_outer_return.pdf)（11 页，[TeX](wave_1d_outer_return.tex)，[核验程序](verify_wave_1d_outer_return.py)）。**从第 101 稿的收缩区域向外求到下一张零图。** 设 $f(x)=x+a x^{n+1}+O(x^{n+2})$，$n\ge1$，$a\ne0$，$c=\sqrt{1+1/n}$。在第 16 稿的逐段解中记 $v_i(x)=|U_t(x,\gamma_i(x))|$。

**定理 A** 在 $a>0$ 时取 $j=1$，在 $a<0$ 时取 $j=2$。存在 $L_*\ge L>0$，其中 $L$ 是第 101 稿定理 B 的常数，使得

$$
 \gamma_j(x)=\frac{\log L_*-\log x}{c}+o(1),\qquad
 \frac{v_j(x)}x\longrightarrow+\infty\qquad(x\downarrow0).
$$

第 3 至 6 页确定最后一条一直留在本层的向内特征。第 7 至 10 页证明，由这条线沿另一族走到上根的时间趋于零，并将速度下界推进到上根。结论覆盖全部充分小的正横坐标。

**定理 B** 在 $a<0$ 时给出同一份初值上两次穿零的比较。记 $S_z$ 为第 101 稿极限剖面的零点，有

$$
 \gamma_2(x)-\gamma_1(x)\longrightarrow\frac{\log L_*-S_z}{c}>0,\qquad
 \frac{v_2(x)}{v_1(x)}\longrightarrow+\infty .
$$

速度比无界时，两次穿零仍可保持正间隔。这里两次穿零时刻都趋于无穷。**全空间整体光滑性与有限时反例仍未判定。**

## 第 101 稿　简单零点附近的全时特征与双指数压缩

[研究稿](wave_1d_simple_zero.pdf)（11 页，[TeX](wave_1d_simple_zero.tex)，[核验程序](verify_wave_1d_simple_zero.py)）。**从同一份初值直接构造一块包含完整反向依赖区的全时光滑解。** 设 $f(x)=x+a x^{n+1}+O(x^{n+2})$，$n\ge1$，$a\ne0$，令 $c=\sqrt{1+1/n}$，$\epsilon=\operatorname{sgn}a$，$E(t)=\exp(ct/2)$。从 $\xi$ 出发令 $X_t=-|U(X,t)|$。

**定理 A、B** 给出 $b>0$，使 $[0,b]$ 上的初值唯一决定 $0\le x\le X(t,b)$ 上直到任意有限时刻的光滑解。对每条 $0<\xi\le b$ 的向内特征，$a>0$ 时不穿零，$a<0$ 时恰穿零一次。存在 $L=L(n,a)>0$ 及依赖于初值的正连续函数 $B$，使得沿该线有

$$
\begin{aligned}
 e^{ct}X(t,\xi)&\to L, & e^{ct}U(X(t,\xi),t)&\to\epsilon cL,\\
 U_x(X(t,\xi),t)/E(t)&\to\epsilon B(\xi),&
 \log X_\xi(t,\xi)/E(t)&\to-2B(\xi)/c.
\end{aligned}
$$

**定理 C** 求出 $s=\log x+ct$ 坐标下 $U/x$ 的极限剖面。当 $a<0$ 时，首次穿零时刻满足 $\gamma_1(x)=(S_z-\log x+o(1))/c$，其中 $S_z$ 是剖面的零点。

第 11 页取原点附近 $f(x)=x+x^2-x^3/20$，外部光滑截断。两侧向内特征围成的截面上 $\log(2+\sup|U_{xx}|)\asymp\exp(t/\sqrt2)$。**双指数增长发生在无穷时间，截面宽度趋零。全空间的整体光滑性仍未判定。**

## 第 100 稿　相邻零图对时间驻点斜率的控制

[研究稿](wave_1d_adjacent_traces.pdf)（14 页，[TeX](wave_1d_adjacent_traces.tex)，[核验程序](verify_wave_1d_adjacent_traces.py)）。**用相邻两张零图的数据去掉第 99 稿的负曲率积分。** 第 2 页式 (2) 用图上速度 $v_i$ 和时刻 $\gamma_i$ 的一阶导数积分定义局部时间 $h_i$，置 $b_i=v_i h_i$。

**定理 A** 直接适用于第 98 稿比较路径上的驻点。设 $P$ 是第 $j$ 层的时间驻点，反射后 $K=u_x(P)>0$。沿速度 $-u,+u$ 向过去的下根横坐标分别为 $a,a'$。若 $P$ 可沿允许路径到达时刻不超过 $H$ 的上根 $Z$，横坐标为 $y$，则

$$
 K\le\frac{C}{h_j(a)}
    \left(\frac{\int_{I_Z}v_j(x)\,dx}{b_j(a')b_{j+1}(y)}\right)^{1/2}.
$$

$I_Z$ 是 $Z$ 的过去锥在下图上的底边投影。在特征坐标中把 $\log u$ 的混合导数在三个矩形上积分，即使路径换向也保留非负积分。第 14 页式 (23) 给出同一条无限穿零路径上的必要条件。

**定理 B** 控制 $t(P)\le H$ 的所有驻点。记 $I$ 为所在分支，

$$
 \Lambda_a=\frac{10^5|I|}{v_j(a)h_j(a)^2},\qquad
 d_a=\inf_{\substack{y\in I\\ \gamma_{j+1}(y)\le H+14H\Lambda_a}} b_{j+1}(y).
$$

空集下确界取正无穷。用特征所占的横距控制延长时限后仍未到达上图的部分，得到

$$
 K\le \frac{C}{h_j(a)}
        \max\left\{1,\left(\frac{\Lambda_a^2 b_j(a)}{d_a}\right)^{2/3}\right\}.
$$

当 $K h_j(a)$ 足够大，第 12、13 页式 (21)、(22) 在上图两个有序集合上给出积分下界，其中第二项至少为 $c\log(K h_j(a))-C$。**尚未从一般初值控制小尺度跨层出现的频率，一维整体光滑性仍未证明。**

## 第 99 稿　时间驻点的斜率与零图上的导数积分

[研究稿](wave_1d_stationary_slope.pdf)（10 页，[TeX](wave_1d_stationary_slope.tex)，[核验程序](verify_wave_1d_stationary_slope.py)）。在第 $j$ 张零图 $\gamma_j$ 与下一张零图之间令 $u=|U|$，取 $t\le H$ 的所有时间驻点处 $|u_x|$ 的上确界 $K_j(H)$。它控制第 98 稿的 $K_j(H,0)$。写 $v_j=|U_t(\cdot,\gamma_j)|$，$p=3+2\sqrt2$，$\omega(t)=1-((t-H)_+/H)^3$。**定理 A** 给出

$$
 K_j(H)\le \frac6H+C\left(A_j(H)B_j(H)\right)^{1/(p+2)} .
$$

两个空间积分分别取在下方零图和加权振幅的时间极大点上，空集上确界取零。

$$
\begin{aligned}
 A_j(H)&=\int_{\gamma_j\le2H}
 (|v_j\gamma_j'|^p+|v_j'|^{p/2})\,dx,\\
 B_j(H)&=\int_{\{f\ne0\}}\sup_{\substack{\gamma_j<t<\gamma_{j+1},\ t<2H\\(\omega u)_t=0}}
 \omega^2(-u_{xx})_+^2\,dx .
\end{aligned}
$$

从一个斜率为 $K>6/H$ 的驻点沿空间走到半高，下降只发生在 $\omega u$ 的严格时间极大点。第 9 页式 (14) 只需这条曲线上发生下降的部分。**定理 B** 用零图导数积分控制曲线上高斜率部分的加权长度。特征量在下根发散，第 5 至 8 页按每条特征起点附近的导数平均确定起算时刻。

若对每个正整数 $H$ 有无穷多个 $N=2^m$ 满足

$$
 \left(\sum_{N\le j<2N} A_j(H)\right)
 \left(\sum_{N\le j<2N} B_j(H)\right)=O_H(N^{p+4}),
$$

则每个这样的层组至少有一半层号满足 $K_j(H)=O_H(j)$，合起来的倒数和发散。第 98 稿定理 B 随即给出整体光滑性。**一般初值下的层组增长界尚未证明。**

## 第 98 稿　单次回返的截面判据与放大极限的缺陷传递

[研究稿](wave_1d_section_defect.pdf)（17 页，[TeX](wave_1d_section_defect.tex)，[核验程序](verify_wave_1d_section_defect.py)）。**全部一维情形可以用同一个级数判定。** 在 $U\ne0$ 处记 $u=|U|$、$k=|u_x|$，在 $k>0$ 处令 $L=\partial_t+\operatorname{sgn}(u_x)u\partial_x$。取

$$
 \Sigma_0=\{U\ne0,\ k>0,\ U_t=0,\ Lk\le0\},\qquad
 M_0(t)=\sup_{x:(x,t)\in\Sigma_0} k(x,t).
$$

**定理 A** 给出延拓判据。解在 $[0,T)$ 光滑且 $T<\infty$ 时，能光滑延拓过 $T$ 当且仅当 $\limsup_{t\uparrow T}(T-t)M_0(t)<1$。若不能延拓，则同一条比较路径在相邻穿零时刻 $t_j,t_{j+1}$ 之间必经一点 $B_j\in\Sigma_0$，满足 $(t_{j+1}-t(B_j))k(B_j)>1$。无须预设 I 型界。

**定理 B** 去掉了未知的最大时间。用第 16 稿的逐层解，在 $f(x)\ne0$ 上记第 $j$ 张零图为 $\gamma_j$。对正整数 $H$ 取

$$
 K_j(H,0)=\sup\{k(x,t):(x,t)\in\Sigma_0,\ \gamma_j(x)<t<\gamma_{j+1}(x),\ t\le H\}.
$$

空集上确界取零。给定初值的解整体光滑，当且仅当对每个 $H$ 都有

$$
 \sum_{j\ge1}\frac1{1+K_j(H,0)}=\infty .
$$

只要对每个 $H$ 找到一组层号 $J_H$，使 $\sum_{j\in J_H}1/j=\infty$，且在这些层上 $K_j(H,0)\le C_Hj$ 即可。第 3 至 5 页还给出可替换的截面及 $\kappa\le1.9$ 时的必要条件。

**定理 C** 对第 97 稿的两种放大尺度都成立。平方缺陷 $D$ 在一般横截零图上的两侧迹满足

$$
 (3-2\sqrt2)D^{\rm in}\le D^{\rm out}\le(3+2\sqrt2)D^{\rm in}.
$$

若在某个非空开时间段的全空间上 $D=0$ 几乎处处成立，则整个极限中 $D=0$ 几乎处处成立。第 17 页排除了全空间定号、具有非零常加速度的纯时间极限。**一般初值的级数发散仍待证明，$\kappa\le1.9$ 时的有限时奇性也尚未排除。**

## 第 97 稿　穿零附近的斜率控制与有限时奇性的两种尺度

[研究稿](wave_1d_truncated_slope.pdf)（17 页，[TeX](wave_1d_truncated_slope.tex)，[核验程序](verify_wave_1d_truncated_slope.py)）。记 $W=U_x$，允许路径满足 $|X'|\le |U|$。只在下列区域测量斜率。

$$
 \mathcal C_\eta=\{|UW|\ge\eta|U_t|\},\qquad
 S_\eta(t)=\sup_{x:(x,t)\in\mathcal C_\eta}|W(x,t)|,\qquad
 \kappa_\eta=\limsup_{t\uparrow T}(T-t)S_\eta(t).
$$

**每次回返的必要条件。** 第 96 稿的 $1.5101$ 下界限制到 $\mathcal C_{1/10}$ 仍成立，限制到 $\mathcal C_1$ 有 $3/2$ 下界。若 $T<\infty$，则 $\kappa_{1/10}\ge1.5101$ 且 $\kappa_1\ge3/2$。这包括 $\kappa=\infty$ 的情形。

**穿零附近的估计。** 固定 $0<\eta<1$。若 $hS_\eta\le1$ 在 $|t-t_0|\le2h$ 成立，则在中间一半 $I$ 上有

$$
 |W|\le C_\eta\left(h^{-1}+\sqrt{\frac{|U_t|}{h|U|}}\right)\quad(U\ne0),\qquad
 h\sup_{X,\lambda>0}\lambda^2|\{t\in I:|W(X(t),t)|>\lambda\}|\le C_\eta .
$$

**同一条路径上的积累。** 若 $T<\infty$，存在一条无限穿零路径，对每个 $0<\eta<1$ 都有无穷多个趋向 $T$ 的分离时段 $J$，其中至少固定比例的时间位于 $\mathcal C_\eta$ 且 $|W|\ge c_\eta/|J|$。定理 D 对任意 $1<p<2$ 给出

$$
 \kappa_\eta<\infty\quad\Longleftrightarrow\quad
 \sup_{0<r<T/2,\ X}r^{p-1}\int_{T-2r}^{T-r}|W(X(t),t)|^p\,\mathrm dt<\infty .
$$

**两种尺度。** 上述条件成立时按剩余时间取得非常数极限，否则按控制区大斜率的倒数取得全时极限。后者若恒为一，沿一条中心特征的归一化斜率在每个紧时段上强 $L^2$ 趋向非零常数。第 16 页式 (18) 保留了非负误差 $D$，并证明时间导数平方的弱极限等于 $V_t^2+|V|D$。一般情形尚不能删去 $D$。**$1.5101\le\kappa\le1.9$、更大的有限 $\kappa$ 及 $\kappa=\infty$ 均未排除。**

## 第 96 稿　单次穿零的分层积分与斜率下界

[研究稿](wave_1d_nested_crossing.pdf)（11 页，[TeX](wave_1d_nested_crossing.tex)，[精确核验](verify_wave_1d_nested_crossing.py)）。取 $f(y)\ne0$ 的竖线上第 $j+1$ 个零点 $P_*=(y,t_*)$，其中 $j\ge1$。从 $P_*$ 沿 $|X'|\le|U|$ 的路径向过去走到前一个零点，记所有这些开段的并为 $\mathcal W(P_*)$。第 95 稿的单层下界从 $1.50201$ 提高到

$$
 \sup_{(x,t)\in\mathcal W(P_*)}(t_*-t)|U_x(x,t)|\ge1.5101 .
$$

结合第 16 稿，若一维最大光滑时间 $T$ 有限，则 $\kappa=\limsup_{t\uparrow T}(T-t)\|U_x(\cdot,t)\|_\infty\ge1.5101$。

在同一次回返的一段特征上，较小分量 $p$ 从 $1$ 到达 $-2$。第 4 页按 $g(p)=1-p(p+1)/2$ 的增量给 50 个嵌套区间中的停留时间加权。第 5 至 10 页用整段斜率界及另一族特征的传递证明各时长下界。加权后，较大分量必须增长至少 $0.008905877884$，超过反设所允许的 $0.00867$。

**方法的限度。** 第 11 页证明，在 $K=1.9$ 时，若仍用本文的单调比较曲线和式 (13) 的终止条件，分层求和至多给出 $5/24$，所需增长却超过 $0.34$。继续加密高度划分无法达到目标。**$1.5101\le\kappa\le1.9$ 仍未排除。**

## 第 95 稿　单次穿零的特征比较与显式斜率下界

[研究稿](wave_1d_single_crossing.pdf)（10 页，[TeX](wave_1d_single_crossing.tex)，[精确核验](verify_wave_1d_single_crossing.py)）。本稿回到一维原解，在相邻两次穿零之间直接比较两族特征。证明不使用第 91 至 94 稿的能量衰减或同步条件。

**单层定理。** 取 $f(y)\ne0$ 的竖线上第 $j+1$ 个零点 $P_*=(y,t_*)$，其中 $j\ge1$。从 $P_*$ 沿满足 $|X'|\le |U|$ 的路径向过去走，直到遇到前一个零点。记所有这类开段的并为 $\mathcal W(P_*)$。则

$$
 \sup_{(x,t)\in\mathcal W(P_*)}(t_*-t)|U_x(x,t)|\ge1.50201 .
$$

若最大光滑时间 $T$ 有限，结合第 16 稿的逐次穿零定理得到

$$
 \kappa=\limsup_{t\uparrow T}(T-t)\|U_x(\cdot,t)\|_\infty\ge1.50201 .
$$

第 90 稿证明了 $\kappa\ge3/2+c$，当时没有给出 $c>0$ 的数值。本稿给出显式下界。反设单层估计失效，则沿一族必能截出对数时长至多 $0.00625$ 的一段特征，另一分量在其上从 $0.8$ 降到 $-1.8$。把两端沿另一族推进，并在新段上重新截取所需的值域。第 8 页式 (11) 保证每次都能把末端值降得更低，直到 $-8.2$ 时两端的斜率要求矛盾。**$1.50201\le\kappa\le1.9$ 的情形仍未排除。**

## 第 94 稿　截面矩与两侧穿零同步的能量判据

[研究稿](wave_1d_tail_moments.pdf)（18 页，[TeX](wave_1d_tail_moments.tex)，[精确核验](verify_wave_1d_tail_moments.py)）。仍设 $T<\infty,\ \kappa\le19/10$。从第 93 稿第 24 页式 (33) 的非负余项 $Q_m=\mathcal E_m+\iint_{\Omega_m}S-C_m$ 出发。记共同末端为 $y$，完整截面为 $[L(t),R(t)]$，两侧横距为 $W_L=y-L,\ W_R=R-y$。

**小量的充要条件。** 定理 A 证明

$$
 Q_m=o(H_m)\quad\Longleftrightarrow\quad
 \lim_{r\downarrow0}
 \operatorname{osc}_{r/2\le T-t\le r}\log\frac{W_L(t)}{W_R(t)}=0 .
$$

这里 $H_m=\delta_m^2v_m^3$。若将左、右沿值的二次、三次积分分别按本侧横距归一化，所得两对矩之差趋零也是等价条件。矩可以用内部一阶量和水平截面计算。以 $\mathcal M_m$ 表示右侧第 $m$ 根以后两对矩的绝对差之和的上确界，$\mathcal O_m$ 表示同一尾段内上式振幅的上确界。第 8 页式 (12) 对 $n\ge m$ 给出

$$
 C_n\ge\mathcal E_n+\iint_{\Omega_n}S\,\mathrm dx\,\mathrm dt
               -C H_n\min(\mathcal M_m,\mathcal O_m)^{1/9}.
$$

**同步与两族能量。** 定理 B 证明，若余项为小量，则每个固定层数的窗口内，两侧根按时间配对，沿值接近同一比例，特征伸缩倍率之比趋于一。定理 C 允许用归一后的两侧累计流出量代替三次积分，两侧收支由式 (26) 的内部源项和水平截面给出。

**下一步。** 第 18 页式 (31)、(32) 将判据写成完整区域内单个有符号斜率积分的振幅条件。现有估计只给出该归一积分有界。尚未从一般紧支光滑初值推出 $Q_m=o(H_m)$，成比例的共同振荡和 $\kappa\le19/10$ 下的 I 型奇性均未排除。

## 第 93 稿　特征交点的有符号能量差与逐层伸缩

[研究稿](wave_1d_corner_balance.pdf)（24 页，[TeX](wave_1d_corner_balance.tex)，[精确核验](verify_wave_1d_corner_balance.py)）。从第 92 稿定理 G 出发，设 $T<\infty,\ \kappa=\limsup_{t\uparrow T}(T-t)\|U_x\|_\infty\le19/10$。固定无限穿零路径的末端，记 $u=|U|$。

**交点误差。** 在早截面从左、右两端向内量标签 $a,b$。记两族特征至交点的流出量之和为 $G(a,b)$。定理 A 至 E 对四个交点作差。在标签矩形 $[0,a]\times[0,h]$ 的时空像 $\mathcal R$ 上有

$$
 W_h(a)=G(a,h)-G(a,0)-G(0,h)+G(0,0)
       =\iint_{\mathcal R} S\,\mathrm dx\,\mathrm dt,\qquad S=-2UU_tU_x^2 .
$$

设右边界第 $l$ 次穿零的速度模为 $v_l$，相应的位置导数为 $J_l$。从第 $m$ 层看到末端，宽 $h$ 的标签带在第 $n$ 层内到达左侧。若 $n-m$ 充分大，$W_h/h$ 的正负变差各自与 $\sum_{l=m}^n J_lv_l^2$ 同阶。有界变差恰好要求这一正项级数收敛。一致收敛的判据见第 13、16、17 页。

**两侧之差与两侧之和。** 设 $D=u_t^2-3u^2u_x^2$。定理 F 至 H 表明，整层的 $\iint u_xD$ 等于左、右流出量之差。任取两族交点，以它的过去截取该层，$D$ 在截后区域的积分非负，交点在该层时恰等于该点的 $\tfrac23u^3$。

**连续多层的穿零偏差。** 记从第 $m$ 张零图到末端的区域为 $\Omega_m$，图上能量为 $\mathcal E_m$。定理 I、J 将两侧流出量之和写成 $C_m+Q_m$。$C_m$ 由水平截面上 $u^2,D$ 的积分恢复，$Q_m$ 度量左右沿值比例的变化。第 24 页式 (33) 给出

$$
 \mathcal E_m+\iint_{\Omega_m}S\,\mathrm dx\,\mathrm dt-C_m
      =Q_m\ge c\sum_{l\ge m+j_0} H_l(d_l^*)^2 .
$$

这里 $H_l=\delta_l^2v_l^3$，$d_l^*$ 是右侧第 $l$ 根到左侧最近根的时间距离除以剩余时间 $\delta_l$。若左端为 $o(H_m)$，则每个固定 $j\ge j_0$ 都有 $d_{m+j}^*\to0$。尚未得到排除持续净流失的严格比较，$\kappa\le19/10$ 下的 I 型奇性仍未排除。

## 第 92 稿　两族特征的能量分解与末端映射

[研究稿](wave_1d_signed_flux.pdf)（16 页，[TeX](wave_1d_signed_flux.tex)，[精确核验](verify_wave_1d_signed_flux.py)）。从第 91 稿定理 E 出发，仍假设 $T<\infty,\ \kappa=\limsup_{t\uparrow T}(T-t)\|U_x\|_\infty\le19/10$。

**逐层能量。** 在一条无限穿零路径的完整可达区域中，沿相邻两张零图截取一层。记 $\mathcal E_i=\int_{\Gamma_i}|U_t|^2\,\mathrm dx$，$u=|U|$。按沿边界的 $u$ 上升、下降分开两部分流出量 $F_i^\pm$，按源项 $-2uu_tu_x^2$ 的正负部分别积分得 $B_i^\pm$。定理 A 证明

$$
 \mathcal E_i=F_i^++B_i^-+M_i,\qquad
 \mathcal E_{i+1}+F_i^-=B_i^++M_i .
$$

其中 $M_i$ 为 $\tfrac12|u_x|(u|u_x|-|u_t|)_+(3u|u_x|+|u_t|)$ 在本层的积分，恰在两族导数异号时产生。五项各自都与 $\mathcal E_i$ 同阶。通常的能量等式将 $M_i$ 完全消去。

**同族特征不重合。** 定理 B、C 证明，从任一固定初始截面沿 $X'=+|U|$ 或 $X'=-|U|$ 到 $T$，每一族的末端映射都是实线同胚，逆映射局部 $1/1000$ 阶 Hölder 连续。关键是回看时的位置导数满足 $J\le C(A_{\rm early}/A_{\rm late})^{999/1000}$。常数与回看的层数无关。

**累计通量。** 设 $\theta=0.034^{1/1000}<1$。定理 D 至 F 证明，经过 $n$ 层仍留在上述区域的同族特征，起始位置所占的能量份额至多为 $C\theta^n$。沿这批线分别计算上升、下降两部分通量，其对起点的总变差至多为 $C\mathcal E_i\theta^n$。将回推映射的定义域和值域各自归一到单位区间，还有一致的 $C^{1,1/16}$ 界和双向 Lipschitz 界。

**光滑截断。** 定理 G 将锥顶提前到第 $i+n$ 根时完整截面中的任一点。起始能量、两侧分向通量、内部各项及零图能量总和的相对变化均至多为 $C\theta^n$。仅比较主项仍不能排除持续净流失。下一步要比较两族交点决定的有符号误差。尚未排除 $\kappa\le19/10$ 的全部 I 型奇性。

## 第 91 稿　异族特征与连续穿零的能量衰减

[研究稿](wave_1d_opposite_transfer.pdf)（15 页，[TeX](wave_1d_opposite_transfer.tex)，[精确核验](verify_wave_1d_opposite_transfer.py)）。以下假设一维最大光滑时间 $T<\infty$，且 $\kappa=\limsup_{t\uparrow T}(T-t)\|U_x\|_\infty\le19/10$。

**另一族传出的数据。** 记 $s=T-t$。在根处记 $\delta=s,\ v=|U_t|,\ W=\delta^{33/50}v$。从任一充分晚的第 $j+1$ 根 $P$ 向过去，先按第 90 稿选较大分量，在 $k=0.845m$ 时改沿传递负分量的一族。定理 A 给出前根 $Q$ 满足

$$
 W(Q)\ge 1.01W(P).
$$

这给出每张实际零图上 $\sup W$ 的几何衰减。利用截断段，定理 B 证明全空间 $\|U_t\|_\infty+\|UU_x\|_\infty\le C s^{-33/50}$，位移有一致终值，空间 Hölder 指数至少为 $17/67$。

**任意路径上的多层估计。** 在一条允许路径上取第 $i,j$ 根，$i$ 充分大，$n=j-i>0$。令 $r=\delta^2v,\ H=\delta^2v^3$。定理 C 证明

$$
 \frac{\delta_j}{\delta_i}\le C(2/25)^n,\qquad
 \frac{W_j}{W_i}\le C(1.01)^{-n},\qquad
 \frac{r_j}{r_i}\le C(0.034)^n,\qquad
 \frac{H_j}{H_i}\le C(0.923)^n .
$$

两次反推所选的路径可以不同。由完整可达截面上的编号差和尺度比较，常数只在整串末端出现一次。任意路径的单步比未必由此得到。在每张图的全部实际根中取最大剩余时间，充分晚时则有相邻比小于 $2/25$。

**真实能量。** 对任一无限穿零路径，从所有更晚路径点回到 $s=\delta_i$ 的可达横段并起来取闭包 $I_i$。定理 D、E 给出

$$
 \mathcal H_i=\int_{I_i}(U_t^2+U^2U_x^2)\,\mathrm dx\asymp H_i .
$$

左右边界各自的流出通量，以及内部源项 $-2UU_tU_x^2$ 的正负部积分，四项在固定层数内都与 $\mathcal H_i$ 同阶。尚须比较它们相减后的净流失能否持续，未排除 $\kappa\le19/10$ 的全部 I 型奇性。

## 第 90 稿　两族特征的换向与穿零代价

[研究稿](wave_1d_switching.pdf)（14 页，[TeX](wave_1d_switching.tex)，[精确核验](verify_wave_1d_switching.py)）。第 2、3 页按依赖回顾前 89 稿。第 4 至 9 页直接在一份原解上构造连续多层的比较路径。

**有限时间奇性的必要条件。** 若 $T=T_{\max}<\infty$，则存在与初值无关的常数 $c_*>0$ 使

$$
 \limsup_{r\downarrow0}r\sup_{|X'|\le|U|}
 \int_{T-2r}^{T-r}\left(|U_x(X(t),t)|-\frac{3}{2(T-t)}\right)_+^2
 \,\mathrm dt\ge c_* .
$$

因而 $\kappa=\limsup_{t\uparrow T}(T-t)\|U_x(\cdot,t)\|_\infty\ge 3/2+\sqrt{2c_*}$。这把第 87 稿的必要下界从 $3/10$ 提高到严格超过 $3/2$。正余量来自紧性，尚无显式数值。

**换向。** 令 $s=T-t$，$\tau=\log(s/T)$，$u=|U(x,T-s)|$。在两根之间，置 $k=s|u_x|$，$m=su_s/u+k$。沿 $\tau$ 增大的方向，分步选取传递较大比值的一族，取极限得到

$$
 m'\ge m(1-m)+k(3m-2k).
$$

每次回返都要从 $m=+\infty$ 走到 $m=-\infty$。定理 B 在同一条无限穿零路径上给出每层经过 $1-\eta<m<1$ 时的斜率超额下界。二进窗的路径平方积分一致有界时，定理 C 还把超限点扩展为一次回返内部的一整个矩形。

**相邻层。** 只在能继续无限穿零的 $E_j$ 内取最早时刻 $b_j$，记 $d_j=T-b_j$。定理 D 给出 $d_{j+1}/d_j$ 的显式上界及严格余量。若 $\kappa\le 19/10$，则充分晚时有 $d_{j+1}/d_j<2/25$。不能把这个逐层比例套到任意路径上。

**下一步。** 检验连续多层中，超限区域向另一族传出的数据能否与上述时间比例同时维持。尚未完全排除 $\kappa\le19/10$ 的共同振荡，一维原题仍未决。

## 第 89 稿　放大极限的刚性与零截面

[研究稿](wave_1d_limit_rigidity.pdf)（21 页，[TeX](wave_1d_limit_rigidity.tex)，[恒等式核验](verify_wave_1d_limit_rigidity.py)）。从第 88 稿定理 B 出发，排除能向奇时无限穿零的半无限极限中含中心分量上的完整水平零截面。

**原解上的结论。** 设 $T=T_{\max}<\infty$，且在所有足够小的 $r>0$ 有

$$
 r\sup_{|X'|\le |U|}\int_{T-2r}^{T-r}|U_x(X(t),t)|^2\,\mathrm dt\le K .
$$

此条件包括 I 型界。取一处充分晚的横截根 $(y,t_0)$，从该点能沿一条允许路径在 $T$ 前继续无限穿零。记 $\delta=T-t_0$，$v=|U_t(y,t_0)|$。定理 D 在**同一张穿零图**上给出一点 $z$ 满足

$$
 |z-y|\asymp v\delta^2,\qquad
 |\gamma_j(z)-t_0|\ge c\delta,\qquad |U(z,t_0)|\ge c v\delta .
$$

两点间整段图的剩余时间与穿零速度分别与 $\delta,v$ 可比。无需假定 $z$ 也能接入无限延续。

**证明路线。** 第 1 至 8 页把半无限极限的一阶量强紧性扩到全空间。若非静止分量内有一条允许路径向过去最终保持定号，则归一化极限只能是 $s-1$。由此得到相邻剩余时间比的双向控制。对只在可接无限穿零的点中取最早时刻的选择，上述二进窗假设等价于 $B_j+(T-b_j)/\Delta_j$ 在晚层有界。

第 9 至 18 页用两族特征的交点坐标，证明横截零图 $\gamma$ 和速度 $v$ 唯一决定图两侧的局部解，并有 $\gamma\in C^{3/4}_{\rm loc}\cap H^{3/4}_{\rm loc}$、$v\in C^{1/4}_{\rm loc}\cap H^{1/4}_{\rm loc}$。完整水平零截面迫使时间奇反射。第 19 至 21 页说明，若一条路径向奇时无限穿零，一次反射就会把无限多个根搬到有限正时间窗内，与零距下界矛盾。

**未决。** 穿零计数同步、尺度可比仍允许非水平图反复振荡。一般全时极限也未排除。下一步应研究相邻非水平图之间速度和图形的传递。

## 第 87 稿后研判与第 88 稿

[方向研判](20261217q1_review_87.pdf)（7 页，[TeX](20261217q1_review_87.tex)，[多项式证书](verify_wave_1d_review87.py)）按依赖关系回顾前 87 稿。[第 88 稿](wave_1d_path_compactness.pdf)（14 页，[TeX](wave_1d_path_compactness.tex)，[恒等式核验](verify_wave_1d_path_compactness.py)）研究没有逐点斜率界时怎样保留完整过去区域。

**原解的同末端路径。** 假设 $T=T_{\max}<\infty$，$\kappa=\limsup_{t\uparrow T}(T-t)\|U_x(t)\|_\infty\le3$。置 $s=T-t$，$A(x,s)=s\max_{s\le l\le2s}|U(x,T-l)|$。研判第 3 至 7 页在原解末段证明，对每个 $\epsilon>0$，充分晚时

$$
 A(y,s)\le C_\epsilon A(x,s)+\epsilon|x-y|.
$$

若从非静止点向过去沿 $|X'|\le|U|$ 所达横段为 $I$，且全程充分晚，则 $|I|\le C\inf_I A$。每条向未来的允许路径均有空间末端。同末端路径的穿零编号差一致有界，因而其中一条无限穿零就推出其余路径也无限穿零。第 86 稿的完整截面估计由此延伸到 $\kappa\le3$。这里的 $3$ 是同步定理的适用范围，当时已排除的是 $\kappa\le0.3$（第 90 稿已推进到 $3/2$）。

**相邻间隔与放大。** 取第 $j$ 张图的最早时刻 $b_j$，也可始终只在能够接回无限穿零路径的点中取最早时刻。记 $I_j=[b_j,b_{j+1}]$，$\Delta_j=|I_j|$，

$$
 B_j=\Delta_j\sup_{|X'|\le|U|}\int_{I_j}|U_x(X(t),t)|^2\,\mathrm dt.
$$

第 88 稿定理 A 证明 $B_j\ge c>0$。若 $B_j\le K$，任一相邻间隔均有 $B_i\ge c(K)\Delta_i/\Delta_j$。第 6 至 8 页的关键是让仿射极限穿过退化截面，使用沿路径的权重、修正能量和 Hardy 不等式。

若 $B_j$ 一致有界，第 88 稿定理 B 按 $(T-b_j)/\Delta_j$ 分类。比值无界时有全时放大极限，无需第 85 稿式 (D1) 的长时段正密度；比值有界时按剩余时间放大。两种情形都在完整过去可达区域保留方程和每条路径的反复穿零。全时情形的结论是路径平方积分界，未断言逐点斜率有界。

**后续方向。** 在同步范围内，要排除不同路径共同振荡。对一般初值，关键是判断 $B_j$ 能否无界，以及如何排除上述两类反复穿零的极限。请区分两种最早时刻；只有第二种在 I 型界下已自动满足单层积分条件。

## 第 87 稿　两族特征的交点与穿零障碍

[研究稿](wave_1d_two_families.pdf)（8 页，[TeX](wave_1d_two_families.tex)，[有理数证书](verify_wave_1d_two_families.py)）。若 $T=T_{\max}<\infty$，则

$$
 \kappa=\limsup_{t\uparrow T}(T-t)\|U_x(\cdot,t)\|_\infty>3/10 .
$$

**定理 A。** 在第 84 稿后研判定理 B 的极限中取 $\tau=\log s$，$G=sV$。沿速度 $+G$ 的参考线，从时刻 $r$ 发出速度 $-G$ 的特征，与另一条正向线相交于 $t$。沿后者跟踪交点，在正值段有 $\mathrm dr/\mathrm dt=\exp\int_r^t(1+sV_s/V)\,\mathrm d\tau$，积分沿负向线。第 3 至 5 页用 $t-r$ 构造比较函数。沿正向线得到的上界在负向线上与斜率界冲突。第 6 页用有理数核验。

**定理 B。** 若 $\kappa<\infty$，从完整过去区域的任一可达零点 $P=(y,a)$（对数时间）出发，记可达截面为 $I_P(\tau)$，沿用第 86 稿的 $A$。存在与 $P$ 无关的 $D,c>0$，使

$$
 \int_a^{a+D}\int_{I_P(\tau)} (|G_x|-0.3)_+
       \frac{\mathrm dx\,\mathrm d\tau}{A(x,e^\tau)}\ge c .
$$

若 $\kappa\le1.9$，则同一时间窗内，整个过去区域按上述测度有固定正比例满足 $|G_x|>0.3$。尚未排除 $0.3<\kappa\le1.9$ 的共同振荡。一维原题未决。

## 第 86 稿　穿零同步与完整过去截面的长度

[研究稿](wave_1d_synchrony.pdf)（8 页，[TeX](wave_1d_synchrony.tex)，[有理数证书](verify_wave_1d_synchrony.py)）。设 $T=T_{\max}<\infty$，$\kappa=\limsup_{t\uparrow T}(T-t)\|U_x(\cdot,t)\|_\infty$。第 8 页用沿特征的 Riccati 方程直接证明

$$
                 \kappa>3-2\sqrt2 .
$$

若 $\kappa<\infty$，只取第 84 稿后研判定理 B 的极限 $V$。从 $(0,1)$ 沿允许路径走向过去，记可达横段为 $I_s$，路径穿零次数为 $\nu(x,s)$，$A(x,s)=s\max_{s\le l\le 2s}|V(x,l)|$。第 2、3 页证明 $A\asymp s|V|+s^2|V_s|$，且

$$
 |\nu(x,s)-\nu(y,s)|\le C\left(1+\left|\int_x^y\frac{\mathrm dz}{A(z,s)}\right|\right).
$$

**若 $\kappa\le19/10$**，第 4 至 7 页将两族特征的倒数型密度相加，得到

$$
 \sup_{s\ge1}\int_{I_s}\frac{\mathrm dx}{A(x,s)}<\infty .
$$

故任意两条路径的穿零次数差一致有界。$s\ge2$ 时整个截面上 $A\asymp |I_s|$，沿任意允许路径向过去有幂次增长下界。第 5 页对密度不等式作精确多项式核验。同步仍可能伴随共同振荡，较大斜率还缺第 7 页的余项界。一维原题未决。

## 第 84 稿后研判与第 85 稿

[方向研判](20261217q1_review_84.pdf)（28 页，[TeX](20261217q1_review_84.tex)）回顾前 84 稿。[第 85 稿](wave_1d_weighted_layers.pdf)（26 页，[TeX](wave_1d_weighted_layers.tex)）继续研究完整区域中的反复穿零。两稿共用[核验程序](verify_wave_1d_weighted_layers.py)。

**研究方向。** 若 $T=T_{\max}<\infty$，第 16、83 稿保证同一份初值存在一条固定竖线和一条固定物理特征，分别在 $T$ 前无限穿零。优先研究整个反向依赖区域中各条路径之间的联系。记 $M(t)=\|U_x(t)\|_\infty$。

- 在 I 型界 $(T-t)M(t)\le K$ 下，考察穿零点 $(y,b)$ 的剩余时间 $\delta=T-b$、速度 $v=|U_t(y,b)|$ 和横距尺度 $r=v\delta^2$。研判定理 A 给出对数行波 $V=(x/s)F(\log|x|-c\log s)$，非零光滑周期剖面恰在 $c>3$ 时存在。该模型在静止零线上不光滑。定理 B、C 分别选出无静止零线的极限和穿零速度受幂次上界控制的极限，两种选法都排除了这一行波。两者未必得到同一个极限。
- 若 $(T-t)M(t)$ 无界，先比较时段 $I$ 中全空间最早穿零时刻的个数 $N_I$ 与 $|I|\sup_I M$。第 85 稿定理 D 在 $N_I\to\infty$ 且 $|I|\sup_I M=O(N_I)$ 时给出全时极限。含中心的非静止分量内，每一条允许路径向过去都反复穿零。一般非 I 型情形尚未推出这一时段条件。

**第 85 稿定理 A 至 C。** 对任意光滑存在时段 $[0,T)$，记第 $i$ 张穿零图为 $\gamma_i$，$\delta_i=T-\gamma_i$，$v_i=|U_t(x,\gamma_i)|$。沿绝对连续路径 $|X'|\le|U|$ 取

$$
 H_K(x,t)=\sup_{X(t)=x}\int_0^t
 \left(|U_x(X(l),l)|-\frac K{T-l}\right)_+\,\mathrm dl.
$$

令 $F=T^2\int f^2+T^4\int f^2(f')^2$。对 $0\le p\le2$ 和第 11 页给出的 $K_p$，式 (A13) 证明

$$
 \sum_{i\ge k}\int_{\gamma_i<T}
 e^{-C_0H_{K_p}(x,\gamma_i)}T^p\delta_i^{4-p}v_i^2\,\mathrm dx
                       \le C F e^{-\eta k}.
$$

这里 $K_0=\sqrt{27+6\sqrt2}$，$K_2=4/\sqrt3$。若 $\int_0^T (M(t)-K_p/(T-t))_+\,\mathrm dt$ 有限，可调整常数后去掉权重。若 $T=T_{\max}<\infty$ 且 $\limsup (T-t)M(t)\le K_p$，则研判定理 C 的横距指数满足 $\gamma\ge p/3+\epsilon$，其中 $\epsilon>0$ 可统一选择。

**第 85 稿定理 E。** 令 $t_j=\min\gamma_j$。不要求 I 型界，在光滑时段内有

$$
 (t_{j+1}-t_j)\sup_{t_j\le t\le t_{j+1}}M(t)
                  \ge\log 4+\frac32+10^{-20}.
$$

第 23 至 25 页利用两族特征流像的重叠给出显式余量。零图的能量可以集中到越来越短的横段，最早间隔仍可按几何级数缩短。尚未由一般初值推出第 82 稿式 (34)，一维原题未决。

## 第 84 稿　高频计数与放大极限的刚性

[研究稿](wave_1d_folds_rigidity.pdf)（35 页，[TeX](wave_1d_folds_rigidity.tex)，[核验程序](verify_wave_1d_folds_rigidity.py)）给出两种高频计数界，并限制相邻穿零历时能缩短多少。

**定理 A、B。** 取第 82 稿的首次取等支路，历时 $1/\lambda$，固定足点为 $y$，穿零速度为 $v$。对横轴作适当反射，取符号使 $V=\pm U$ 在该层为正。写 $B=V_x,\ Q=V-(x-y)V_x$。在第 5 页规定的相邻两层时间窗内有

$$
\iint_{B\asymp\beta\lambda,\ Q\asymp v/\lambda}
        \frac{(-U_t U_{xx})_+}{BQ}\,\mathrm dx\,\mathrm dt\ge c.
$$

该式使用空间切线的参数像。式 (3) 另给出保留正负抵消的等振幅线估计，两式均不含第 83 稿式 (20) 的最小横距。第 8 至 13 页证明单条物理特征在指定分量接近零时的斜率平方积分下界，并给出穿零速度、流导数与初始标签区间的关系。

**定理 C、D。** 沿绝对连续路径 $|x'|\le |U|$，设连续三个零点的时刻为 $b'<b<b''$，中间点位置 $y=x(b)$，令 $d=b''-b$，$v=|U_t(y,b)|>0$。对任意 $K\ge1$，存在只依赖 $K$ 的 $R>2$，使

$$
b-b'\ge R d\quad\Longrightarrow\quad
\sup_{\substack{d/R\le b''-t\le R d\\ |x-y|\le R v d^2}}
                    (b''-t)|U_x(x,t)|>K .
$$

第 30 页的局部定理只需解在这段时间上光滑。由此，若 $T$ 为有限最大时间且 $(T-t)\|U_x(t)\|_\infty$ 有界，沿无限穿零路径的相邻剩余时间之比有正下界，且一致小于一。证明先对重标极限建立正值区域的扩张与空间刚性，再处理退化截面的唯一性。

**尚未解决。** 这些结论仍允许穿零历时按固定比例缩短。尚未从一般初值控制式 (11) 或式 (17) 所需的累计积分，未推出第 82 稿式 (34) 或相应的正比例结论。

## 第 83 稿　高频伸缩与标签集中

[研究稿](wave_1d_frequency_concentration.pdf)（28 页，[TeX](wave_1d_frequency_concentration.tex)，[核验程序](verify_wave_1d_frequency_concentration.py)）研究第 82 稿第 20 页式 (34) 的频率计数。设 $u=|U|,\ w=u_x,\ \pi=-u_t,\ z=\pi/u$，在 $z>0$ 时取 $K=w^2/z$。

**定理 A、B。** 沿 $\dot x=\sigma u$，用第 $j$ 张图上的终点横坐标 $y$ 标记，令 $J=\partial_y x,\ P=\pi+\sigma uw$。则

$$
(PJ)'=2u w^2J,\qquad (PJ/u)'=(z^2+w^2)J.
$$

据此可对全部频率同时积分。沿同一方向连续穿零的局部事件，若初值支集在 $[-R,R]$，则第 5 页式 (10) 的空间加权和至多为 $C\beta^2R$，与层数无关。该上界保留了横截集的长度。

**定理 C。** 回到第 82 稿的全层选取。记 $m_j$ 为第 8 页式 (12) 定义的相对标签面积，$\lambda_j$ 为所选支路历时的倒数。若 $m_j$ 很小，从 $\lambda_j$ 的常数倍到 $\lambda_j/\sqrt{m_j}$ 的常数倍之间，每个二进档 $\lambda$ 都有至少 $c/\lambda$ 长的时刻出现 $z\asymp\lambda,\ K\asymp\beta^2\lambda_j$。在第 11 页所定的时间窗和比例范围上，

$$
\sum_{\lambda_j\ge L}\lambda_j(1+\log(1/m_j))
   \le C\beta^{-2}\int\sup_{S_L(t)} w^2\,\mathrm dt .
$$

**定理 D。** 令 $\kappa=w^2/\sqrt{z_+^2+w^2}$，分母为零时取零。只在 $\kappa>c\beta^2L$ 处积分 $w^2(-u_{xx})_+$，即可控制 $\beta^4\sum_{\lambda_j\ge L}\lambda_j^2$。第 18 页给出这一类通量的幂次限制。

**定理 E。** 另加 $(T-t)\|U_x(t)\|_\infty\le C$，证明同一初值在穿零点重标后的自然梯度强紧。若有限时间累积，每个倍频档内所选事件数有统一上界，且固定点的放大极限必须保留空间变化。

**尚未解决。** 空间宽度可以很小，单档计数也未限制频档总数。尚未由一般初值推出第 82 稿式 (34) 或每个充分大的二进层组中都有固定正比例的层满足 $P_j\le C_{f,T}N\log(N+1)$。

## 第 82 稿　大对数伸缩的出现频率

[研究稿](wave_1d_distortion_frequency.pdf)（25 页，[TeX](wave_1d_distortion_frequency.tex)，[核验程序](verify_wave_1d_distortion_frequency.py)）从第 81 稿的带符号伸缩下界出发。令 $u=|U|,\ w=u_x,\ \pi=-u_t,\ h=uw$，$t_j=\min\gamma_j,\ \Delta_j=t_{j+1}-t_j$。

**定理 A。** 对每个 $j\ge2$ 及每个充分小的固定 $\beta>0$，在上一层有一段终止于第 $j$ 张图的物理特征，历时 $d\le24\Delta_j$，整段横坐标在 $\{\gamma_j\le t_{j+1}\}$ 内，且

$$
          |\log J|\ge c\beta,\qquad |h|\le\beta\pi .
$$

其中至少 $cd$ 长的时刻同时满足 $|h|/\pi\asymp\beta$、$\pi/u\asymp d^{-1}$、$|w|\asymp\beta/d$。第 24 页将结论定位到任意固定点的每一轮。

**定理 B。** 用第 9 页放宽的截止时间选取各层首次达到阈值的特征段，令 $\lambda_j$ 为其历时倒数。在 $N\le j<2N$ 上，令 $\lambda_{2N}=0$。对二进数 $\lambda$，记 $E_\lambda$ 为指定下降区内满足 $|h|/\pi\asymp\beta,\ \pi/u\asymp\lambda$ 的点投影到时间轴的集合。对第 81 稿的量有

$$
\begin{aligned}
 P_j&\le D_j+K_j\le C(\lambda_j+\lambda_{j+1}),\\
 \#\{j:\lambda\le\lambda_j<2\lambda\}&\le C\lambda |E_\lambda|,\\
 \sum_{j=N}^{2N-1}P_j&\le C\sum_{\lambda=2^k}\lambda^2|E_\lambda| .
\end{aligned}
$$

**定理 C、D。** 第 11 至 20 页用两族标签的面积平均代替单条线上的测量。得到上一层下降区中空间斜率的时空弱 $L^6$ 必要下界，以及按振幅选取空间平均尺度的时间弱 $L^2$ 必要下界。

**定理 E。** 第 21 至 23 页分类满足指定逐点增长估计的自主一阶非负能量。分类要求估计对任意局部光滑解成立，不能据此排除利用零初速度的估计。

**尚未解决。** 对一般紧支光滑初值，仍缺少 $\sum_\lambda\lambda^2|E_\lambda|=O_{f,T}(N^2\log(N+1))$ 或第 20 页式 (34) 的较弱频率界。第 25 页列出已有的粗上界。

## 第 81 稿　入射伸缩与快速返回

[研究稿](wave_1d_incoming_distortion.pdf)（25 页，[TeX](wave_1d_incoming_distortion.tex)，[核验程序](verify_wave_1d_incoming_distortion.py)）研究相邻两次最早穿零很接近时，同族标签必须发生多大的变形。设 $u=|U|$，$t_j=\min\gamma_j$，$\Delta_j=t_{j+1}-t_j$，$j\ge2$。

**定理 A。** 在上一层中取终止于第 $j$ 张图的物理特征段，限于 $x\in I_j=\{\gamma_j\le t_{j+1}\}$、$\pi=-u_t>2|h|$、$h=u u_x$、历时 $0<d\le32\Delta_j$。记 $J_\sigma$ 为固定起止时间的位置流导数。第 1 至 13 页证明

$$
 D_j=\sup\frac{|\log J_\sigma|^2}{d},\qquad
 \log J_\sigma=\sigma\int_{\text{段}}u_x\,\mathrm dt,\qquad
 K_j=\sup_{\text{段上各点}}\frac{u u_x^2}{\pi},\qquad
 \Delta_j\min(D_j,K_j)\ge c.
$$

上述下降区内 $|u_x|$ 的空间上确界在相应时间窗上的弱 $L^2$ 范数平方也至少为 $c/\Delta_j$。定理 B 由出射端的指数矩控制任意标签子集的相对长度。

**定理 C。** 对第 2 页选取的底弧，若同一高度 $\rho$ 的入口块覆盖此弧，记 $\Omega=\max_{a=\pm1}\operatorname{osc}_{S_a}(\pi-ah)$，其中 $S_a$ 是按第 79 稿第 21 页反推的入口集。$B_0$ 为底弧横坐标范围内的入口斜率绝对值上界，$v_*$ 为下一次最早返回点在出发图上的速度。则

$$
            1\le C\Delta_j\left(B_0+\frac{\Omega^2}{v_*\rho}\right).
$$

这里对每一族都先积带符号的导数，再对入口子区间取最大值。多块覆盖的另一种界见第 17 页式 (29)。

**定理 D、E。** 第 18 至 21 页构造两族零初速度真解，其初始位移在 $C^1\cap W^{2,1}$ 中趋于同一光滑函数。一束宽度与 $\nu$ 同阶的标签在第一次穿零后可压缩或膨胀 $\exp(\mp\Theta(\sqrt{\log(1/\nu)}))$ 倍。膨胀例的下一下降入口在固定正高度可有一个分量趋于无穷。第 22 至 24 页给出第 80 稿式 (37) 中主算子乘积的本质范数界。若 $k$ 次过零保留全部路径，本质范数至少为 $(1+\sqrt2)^k$。

**尚缺的估计。** 同一份一般初值下，仍需证明在 $t_{2N}\le T$ 时 $\sum_{j=N}^{2N-1}\min(D_j,K_j)=O_{f,T}(N^2\log(N+1))$ 或第 25 页的较小量上界。上述真解例改变初值，算子下界也不决定实际通量的增长。

## 第 80 稿　多层入射传递与标签压缩

[研究稿](wave_1d_mass_transfer.pdf)（25 页，[TeX](wave_1d_mass_transfer.tex)，[核验程序](verify_wave_1d_mass_transfer.py)）从第 79 稿第 21 页式 (28) 出发，在连续多层中反推同一段入口的质量。令 $u=|U|,\ V=\sqrt u\,U_x$，在 $u>0$ 处，

$$
 q_\sigma=\frac{V_t-\sigma uV_x}{2u},\qquad
 \partial_t q_\sigma+\partial_x(\sigma u q_\sigma)
  =-\frac{3(u_t/u)^2+u_x^2}{8\sqrt u}\,U_x .
$$

**标签压缩。** 第 2 至 5 页沿特征传递截面通量。将密度写成 $p+\mathcal H h$，其中 $\mathcal H$ 是 Hilbert 变换，以 $\|p\|_1+\|h\|_1$ 的下确界定义 $\mathcal X$ 范数。标签映射 $\Psi$ 与 Hilbert 变换交换时的误差由割线斜率对数的变差控制。统一伸缩的误差为零。

**定理 A。** 第 6 至 14 页用零点图上两族特征的足点标签 $a<b$，写 $r=b-a,\ y=(a+b)/2$，得到

$$
 V_{rr}-\tfrac14 V_{yy}+\frac{3}{16r^2}V=E .
$$

源项 $E$ 可用一阶量计算。$V$ 的 $r^{1/4}$ 系数在两侧相同，$r^{3/4}$ 系数反号。过零在 $\mathcal X$ 和 $L^2$ 中都有一致估计，两项迹分别满足弱 $L^4$ 和弱 $L^{4/3}$ 估计。

**定理 B、C。** 从初始线开始按第 15 页递推，$P,D$ 分别控制下降入口两族通量的 $\mathcal X,L^2$ 范数。在第 79 稿的两个入口集 $S_a$ 上记 $\ell=\sum_a|S_a|$，则

$$
 \sum_a\mu_a(S_a)\le \sum_a\int_{S_a}\frac{|U_x|}{2\rho}\,\mathrm d\eta+
 C\sqrt\rho\min\left\{\sqrt\ell D,\
 P\left(1+\log_+\frac{\sqrt\ell D}{P}\right)\right\}.
$$

第 17 页式 (27) 将此式用于第 79 稿定理 D 的累计量。若直接在第 78 稿的短弧上取迹，可去掉最后一次对数。第 22 至 24 页将主算子连续复合，余项只用一阶量控制。

**真解检验。** 第 19 至 21 页计算连续 $N$ 层中同一束特征线上的任意标签子集。首末入口的标签长度比为 $\exp(-\Theta(N^2))$，质量比与长度比的平方根同阶。局部各块的量之和为 $O(N^2)$。这族初值随 $N$ 改变，所取特征束也没有覆盖整张图。**一般初值下所需的 $O_{f,T}(N^2\log(N+1))$ 累计上界仍未得到。**

## 第 79 稿　入射集中与穿零图上的积分

[研究稿](wave_1d_incoming_trace.pdf)（21 页，[TeX](wave_1d_incoming_trace.tex)，[核验程序](verify_wave_1d_incoming_trace.py)）研究第 78 稿定理 F 的累计上界。设 $I_j=\{\gamma_j\le t_{j+1}\}$，$\mathrm dY=\mathrm dx/v_j$，记

$$
 L_j=\int_{I_j}|v_j'|^2\,\mathrm dY,\quad
 H_j=\int_{I_j}|v_j\gamma_j'|^4\,\mathrm dY,\quad
 G_j=\int_{I_j}|v_j'|^{4/3}\,\mathrm dY .
$$

**定理 A。** 对 $j\ge2$，

$$
 c(L_j+H_j)\le\inf_{\lambda>0}M_j(\lambda)
 \le \lim_{\lambda\to\infty}M_j(\lambda)
 =(\log 2)(L_j+H_j).
$$

故对截断参数逐层优化，所得量与两种图上积分之和同阶。设 $\operatorname{supp}f\subset[-R,R]$，$D=10+R+T+\|f\|_{H^2}$，$E_0(s)=s$，$E_{k+1}(s)=\exp(E_k(s))$。从一般紧支光滑初值可得，对 $N\ge2,\ t_{2N}\le T$，

$$
 \log\left(2+\sum_{j=N}^{2N-1}\inf_{\lambda>0}M_j(\lambda)\right)
 +\sum_{j=N}^{2N-1}(G_j+H_j)\le E_{2N-1}(D^C).
$$

**两种集中程度。** 在下降至零的区域取 $V=-|U|$，从入口 $V=-\rho$ 走到零点图的一段 $J$。用 $\pi=V_t,\ h=VV_x,\ \mathrm d\eta=(\pi^2-h^2)\,\mathrm dx/\pi$。第 3 至 9 页用入口测度 $|\partial_\eta(\pi\pm h)|\,\mathrm d\eta$ 估计图上的导数。速度导数平方项需要对两点距离的负二分之一次幂积分，斜率四次项只涉及四点直径的对数。第 10 至 12 页利用沿特征的流导数除以 $\sqrt{|U|}$ 后的凸性，将测度推回底弧，保留同族标签的实际距离。

**只用一次积分的判据。** 第 14 页定理 D 在每个 $J$ 上只取两份入口测度的总质量 $e_J$、$\pi\pm h$ 的共同正下界 $m$ 和 $r_0=\rho^2/2$。若 $B_j$ 是本层所选入口上的最大绝对斜率，则对任意这样的有限覆盖，

$$
 (t_{j+1}-t_j)\left[B_j+
  \left(\sum_J\left(\frac{e_J}{\sqrt m\,r_0^{1/4}}\right)^{4/3}\right)^{3/2}
 \right]\ge c.
$$

方括号在同一组上求和若为 $O_{f,T}(N^2\log(N+1))$，也可排除累积。第 21 页把单段质量进一步限制在两族各自的一段短区间上。

**单次返回的限制。** 第 15 至 20 页从零初速度构造一族非负紧支光滑初值，$\|f\|_{C^1}+\|f''\|_1$ 一致有界。宽度为 $\epsilon$ 的二阶导数脉冲使首次穿零图一段上的 $L$ 与 $\epsilon^{-1/2}$ 同阶，$G,H$ 与 $\log(1/\epsilon)$ 同阶。多尺度例子说明控制 $L$ 的入口 $L^{4/3,2}$ 范数不能换成有限的第二指数 $q>2$。这些例子改变初值。**同一初值所需的 $O_{f,T}(N^3\log^2(N+1))$ 累计上界尚未得到。**

## 第 78 稿　单步返回与临界平方和

[研究稿](wave_1d_critical_return.pdf)（20 页，[TeX](wave_1d_critical_return.tex)，[核验程序](verify_wave_1d_critical_return.py)）研究一整段零点图上的速度与倾斜，给出新的单步下界和多轮延拓判据。令 $\gamma_j$ 为第 $j$ 次穿零图，$v_j=|U_t(\cdot,\gamma_j)|$，$t_j=\min\gamma_j$，$\Delta_j=t_{j+1}-t_j$。

**单步所需的振荡。** 从下一次穿零点沿两条物理边界反推至 $\gamma_j$。在底弧投影 $J$ 上取 $\mathrm dY=\mathrm dx/v_j$，以 $\ell$ 表示相应长度，$\omega$ 表示用此距离计算的连续模，$r_k=2^{-k}\ell$。第 1 至 11 页证明

$$
 \sqrt{\ell}\sum_{k\ge0}\left(
  \frac{\omega_{\log v_j}(r_k)^2}{r_k^{1/2}}+
  \frac{\omega_{\gamma_j}(r_k)^2}{r_k^{3/2}}\right)\ge c>0 .
$$

允许自由给定单步数据时，第 17 稿的两类构造表明，任一列改用 $\ell^p$ 范数、$p>2$ 都会失效。第 12 至 14 页还可将两项平方和分别与 $\|v_j'\|_{L^{4/3,\infty}(\mathrm dY)}^2$、$\|v_j\gamma_j'\|_{L^{4,\infty}(\mathrm dY)}^2$ 取小。

**第 20 页定理 F。** 在 $\Omega_j=\{\gamma_{j-1}<t<\min(\gamma_j,t_{j+1})\}$ 上取 $u=|U|$，令 $w=u_x,\ z=u_t/u$，并设 $B_\lambda=\{z-|w|<-\lambda,\ z+|w|>-2\lambda\}\cap\Omega_j$。对 $j\ge2$，

$$
 M_j(\lambda)=\iint_{B_\lambda}
   \left(1+\frac{w^2}{\lambda^2}\right)
   (u_{xt}^2+u^2u_{xx}^2+w^4)\frac{\mathrm dx\,\mathrm dt}{u},
 \qquad \Delta_j^2\inf_{\lambda>0} M_j(\lambda)\ge c .
$$

第 15 至 17 页在 $4/3$ 次幂下得到非负余项。第 18 至 20 页在二次能量中加入空间通量，同时控制速度导数和图的倾斜。固定 $\lambda$ 时，$B_\lambda$ 与两张穿零图分离。若在 $t_{2N}\le T$ 时能证明

$$
  \sum_{j=N}^{2N-1}\inf_{\lambda>0}M_j(\lambda)
        =O_{f,T}(N^3\log^2(N+1)),
$$

就能排除累积。这个积分与第 74 稿的累计单侧曲率不同。两条路线都还缺一般初值下的相应上界。

## 第 1 至 77 稿后的方向研判

[物理特征线与穿零累积](20261217q1_review_77.pdf)（22 页，[TeX](20261217q1_review_77.tex)，[核验程序](verify_wave_1d_review77.py)）以 [1142ebb](https://github.com/iH-3/Interesting-Questions/commit/1142ebb0aebe18e50ab93dc5e7c95889d4097356) 为基准。后续优先研究一整段零点图的传递，同时要求反例方案核对完整反向依赖区。

**定理 A。** 对同一份非负紧支光滑初值和零初速度，可以在包含初始直线和两条向内物理特征线的开邻域中构造光滑解。两线上都有无限次横截穿零，时刻在有限的 $T$ 聚集。然而同一初值的全空间柯西解光滑越过 $T$，并在两线之间保持严格为正。由此证明即使沿两条线的开邻域始终有真解，也不能据此补满依赖区。这一构造没有给出原题反例。

- 第 4 至 9 页求出指定穿零速度比和流导数比时，单段沿线斜率平方积分的下确界，并把它用于第 70 稿后研判的速度积分。
- 第 10 至 18 页从第 15 稿附录的沿线导数出发，在退化端点解单侧问题，拼成无限多段，再接回零初速度。
- 第 19 至 21 页证明，在非零分支内部实解析的初值无法实现第 55、56 稿的指定中心运动。一般紧支光滑初值仍允许内部非解析点。

## 第 77 稿　低振幅时长与穿零能量

[研究稿](wave_1d_low_amplitude.pdf)（30 页，[TeX](wave_1d_low_amplitude.tex)，[核验程序](verify_wave_1d_low_amplitude.py)）改进第 76 稿定理 B 和式 (25)。在第 16 稿的逐段解中取 $u=|U|$，令 $D_i(T)$ 为第 $i$ 次和第 $i+1$ 次穿零之间且 $t<T$ 的区域。记 $E_0(s)=s$，$E_{j+1}(s)=\exp(E_j(s))$。

**定理 A。** 对支集在 $[-R,R]$ 内且 $\|f\|_{H^2(\mathbb R)}\le M$ 的全部光滑初值，存在绝对常数 $C$，使得对 $n\ge2$，

$$
 \sum_{i=1}^{n-1} K_i(T)
 =\sum_{i=1}^{n-1}\iint_{D_i(T)}|u_x|(-u_{xx})_+\,\mathrm dx\,\mathrm dt
 \le E_n\big((10+M+R+T)^C\big).
$$

指数迭代次数从 $4n+1$ 降为 $n$。

- **正值区的单指数上界。** 第 2 至 9 页用底弧正部积分 $\Lambda$ 分段，对任意允许路径证明低振幅总时长至多为 $C T e^{C\Lambda}(s/a)^\theta$，其中 $a$ 为底弧振幅下界，$\theta>1/2$。由此控制 $u_t/u\pm u_x$ 和返回速度。
- **二阶能量。** 第 10 至 13 页的式 (23) 可在原放大因子和两个新因子中取小。第一个新因子使用底弧数据，第二个使用本层单侧曲率，后者单独不能闭合归纳。
- **穿零传递。** 第 14 至 28 页分别控制二阶导数的一次积分和平方积分。借助入射两族之间的转换和同高传播，下一层只需继承平方能量的对数。第 29、30 页处理初始零集和层数递推。

**未决部分。** 尚未得到第 74 稿式 (8) 所需的 $O_{f,T}(n^2\log(n+1))$。第 77 稿给出了每次穿零至多增加一次指数的上界，没有排除有限时间内的穿零累积。

## 第 76 稿　正值区的定量估计与逐层曲率上界

[研究稿](wave_1d_layer_bounds.pdf)（18 页，[TeX](wave_1d_layer_bounds.tex)，[核验程序](verify_wave_1d_layer_bounds.py)）定量化第 75 稿第 4 页和第 15 页的两步。令 $E_0(s)=s$，$E_{j+1}(s)=\exp(E_j(s))$。在第 16 稿的逐段解中取 $u=|U|$，$D_i(T)$ 为第 $i$ 次与第 $i+1$ 次穿零之间且 $t<T$ 的区域。

**定理 A。** 对所有支集在 $[-R,R]$ 内且 $\|f\|_{H^2(\mathbb R)}\le M$ 的光滑初值，存在共同的增长上界。对 $n\ge2$ 有

$$
 \sum_{i=1}^{n-1} K_i(T)
 =\sum_{i=1}^{n-1}\iint_{D_i(T)} |u_x|(-u_{xx})_+\,\mathrm dx\,\mathrm dt
 \le E_{4n+1}\big((10+M+R+T)^C\big),
$$

其中 $C$ 是绝对常数。

- **正值区。** 第 2 至 11 页在所有反向子锥中估计振幅分档的停留时间。先以正部损失的总积分限制例外档数，再用大值处的沿线衰减排除重新越界，得到 $u_t/u\pm u_x$ 的三重指数上界。
- **穿过零点图。** 第 12 至 16 页统一取首次升至给定振幅的图作底弧。式 (24) 中入射与出射的能量缩放因子抵消，式 (25) 的常数不含覆盖区间的个数。第 17、18 页处理初始零集与层数递推。

**结论范围。** 振幅分档的几何衰减只用于单个正值区。上式尚不能推出第 74 稿所需的 $O_{f,T}(n^2\log(n+1))$，一维原问题仍未判定。

## 第 75 稿　有限层曲率与二阶初值

[研究稿](wave_1d_h2_layers.pdf)（17 页，[TeX](wave_1d_h2_layers.tex)，[核验程序](verify_wave_1d_h2_layers.py)）研究第 74 稿式 (8) 的累计单侧曲率。用第 16 稿的逐段解，记 $u=|U|$，$D_i(T)$ 为第 $i$ 和第 $i+1$ 张穿零图之间且 $0<t<T$ 的区域。

**定理 A。** 固定 $M,R,T>0$ 和整数 $n\ge2$。所有支集在 $[-R,R]$ 内且 $\|f\|_{H^2(\mathbb R)}\le M$ 的光滑初值都满足

$$
 \sum_{i=1}^{n-1}K_i(T)
 =\sum_{i=1}^{n-1}\iint_{D_i(T)}|u_x|(-u_{xx})_+\,\mathrm dx\,\mathrm dt
 \le C(M,R,T,n).
$$

- 第 2 至 5 页从正值三角形底边的二阶能量和一阶导数界推出接近零点的速度下界。第 6 至 11 页用振幅作时间坐标，使两族速度之差恒为二。分频估计在穿过一张图后恢复同阶能量。
- 第 12 至 15 页把估计逐层接续，所需的初值阶数始终为二。第 16 页还得到固定编号在有限时限内的局部一致界 $\gamma_i\in H^{7/4}$、$v_i\in H^{5/4}$，其中 $v_i$ 为穿零速度绝对值。
- **定理 B。** 第 20 稿的一列初值在 $C^1$ 中收敛且二阶导数在 $L^1$ 中收敛，但 $K_1(T)\ge c/(T-m_1(g_j))\to\infty$。第 17 页把这一代价定位在缩小的时空矩形内。只用二阶导数的 $L^1$ 界无法得到上述共同上界。

**尚缺的增长估计。** 第 4 页的紧性论证和第 15 页的逐层覆盖没有给出 $C(M,R,T,n)$ 的增长速度。即使允许常数依赖整份初值，也尚未证明 $O_{f,T}(n^2\log(n+1))$。一维原问题未判定。

## 第 74 稿　穿零边界与单侧曲率

[研究稿](wave_1d_curvature.pdf)（13 页，[TeX](wave_1d_curvature.tex)，[核验程序](verify_wave_1d_curvature.py)）研究第 73 稿的时间弱 $L^2$ 上界。设解在 $[0,T)$ 光滑，$T<\infty$，$u=|U|$，$O=\{f\ne0\}$。在 $u>0$ 处取导数，$\mathcal R$ 与 $b_r$ 见下节。

- **定理 A，第 2 至 4 页。** 从两族角函数之和中减去时间方向的角项，跨零边界值都为零。按尺度积分后，得到不显含层数的估计。时间一次积分与平方积分分别由顶边项和带权单侧曲率控制，仍需估计演化中的 $(-u_{xx})_+$。
- **定理 B，第 5 至 7 页。** 令 $M=T\|f'\|_\infty$。取中心为 $x\in O$、半径为 $3e^{2M}T|f(x)|$ 的区间 $I_x$。在 $T\inf_b\int_{I_x}|f'-b|^2\le\delta_M|f(x)|$ 的点上不发生穿零。只在这些点积分的 $b_r$ 一致不超过 $C_M\|f''\|_1$，无简单根时还不超过 $C_Mr\|f'''\|_1$。余下的点可用至多 $C_MT\|f''\|_1$ 个 $I_x$ 的五倍扩大覆盖。
- **定理 C，第 8、9 页。** 在每个初始非零中心，若前 $n$ 层合在一起的 $\sup_j\|b_{r_j}^{[n]}\|_{2,\infty}^2=O(n\log(n+1))$，就能延拓。另一充分条件是下列累计曲率界，其中 $D_i$ 指第 $i$ 次与第 $i+1$ 次穿零之间且 $0<t<T$ 的区域。

$$
 \sum_{i=1}^{n-1}\iint_{D_i}|u_x|(-u_{xx})_+\,\mathrm dx\,\mathrm dt
                  =O(n^2\log(n+1)).
$$

**高阶正则性的限制。** 第 10 至 12 页证明一类跨零局部能量不等式的对数损失下界，涵盖任意有限阶。第 13 页证明第 19 稿定理 B 的实际构造满足 $\int_{-1/5}^{1/5}|g_N^{(m)}|\ge c_m N^{m-1}$，其中 $m\ge2$。尚未从一般初值控制例外区间内的曲率增长，一维原题未判定。

## 第 73 稿　累计斜率与超水平集

[研究稿](wave_1d_superlevels.pdf)（12 页，[TeX](wave_1d_superlevels.tex)，[核验程序](verify_wave_1d_superlevels.py)）继续研究第 72 稿定理 B 的累计上界。固定 $f(x_0)\ne0$，$u=|U|$，$B_r=[x_0-r,x_0+r]$，$r_j=2^{-j}R$，最大半径取为支集相对中心的最大距离的充分大倍数。令

$$
 \mathcal R=\frac{|U_x|^2}{|U_t|+u|U_x|},\qquad
 b_r(t)=\frac1{2r^2}\int_{B_r\cap\{\mathcal R\ge1/r\}}u(x,t)\,\mathrm dx,\qquad
 E_j=\sup_{\lambda>0}\lambda^2|\{0<t<T:b_{r_j}(t)>\lambda\}|.
$$

在 $u=0$ 或分母为零时置 $\mathcal R=0$。

- **定理 A。** 每一项 $E_j$ 都不超过第 72 稿的时间平方积分。在每个初始非零点有 $\sum_{j=0}^K E_j=O(K^2\log K)$ 即可延拓。证明的关键是第 4、5 页覆盖整个特征四边形的带权 $4/3$ 次矩估计。若能延拓，充分大的 $j$ 甚至有 $E_j=0$。
- **定理 B。** 将每个初始非零点的时间截到第 $n$ 次穿零或 $T$，所得区域记为 $\Omega_n$。一般初值都有 $\lambda\iint_{\Omega_n\cap\{\mathcal R\ge\lambda\}}u\,\mathrm dx\,\mathrm dt\le Cn|\{f\ne0\}|$。这个上界依赖层数，对 $b_r$ 只给出时间一次积分控制。
- **定理 C。** 在第 19 稿定理 B 的光滑解序列上，新旧两种累计量除以 $(K+1)^2\log(K+2)$ 后，对 $K$ 的上确界都无统一上界。第 11 页给出它与穿零次数的定量关系。这排除了只用共同支集、共同初始斜率上界和中心初值正下界来控制常数的方案。

尚未证明每一份固定紧支光滑初值都满足所需上界，也未构造一维反例。

## 第 72 稿　穿零代价与振幅下降时间

[研究稿](wave_1d_crossing_cost.pdf)（15 页，[TeX](wave_1d_crossing_cost.tex)，[核验程序](verify_wave_1d_crossing_cost.py)）从第 16 稿的穿零判据和第 52 稿的双向特征坐标出发。设解在 $[0,T)$ 光滑，$T<\infty$。

**同心区间上的累计斜率。** 对每个 $f(x_0)\ne0$，取 $R$ 使中心半径 $R$ 的区间包含初值支集。记 $r_k=2^{-k}R$。若在每个这样的点都有

$$
 a_r(t)=\frac1{2r}\int_{x_0-r}^{x_0+r}|U_x(x,t)|\,\mathrm dx,\qquad
 \sum_{k=0}^K\int_0^T a_{r_k}(t)^2\,\mathrm dt=O(K^2\log K),
$$

则解可以光滑延拓过 $T$。定理 B 用振幅最后一次达到指定值后首次减半的时间作估计，允许相邻峰值之比任意小。这里先平均绝对值再平方，保留了平均斜率。在空间偶对称中心，若第 34 稿的累计方差为 $O(K^2\log K)$，便可排除该点的穿零累积。

**每轮的局部估计。** 第 2 至 7 页在同一中心竖线的一段上选出特征四边形，得到允许时空权重的分布下界。第 14 页只在首次穿零之后检验。置 $\mathrm d\mu=|U|\,\mathrm dx\,\mathrm dt$，$Q=|U_x|^2/(|U_t|+|U|\,|U_x|)$，在零集和分母为零处取零。光滑延拓等价于

$$
 \lim_{s\uparrow T}\sup_{\lambda>0}\lambda^2
 \mu\{(x,t): f(x)\ne0,\ \max(s,\gamma_1(x))<t<T,\ Q>\lambda\}=0.
$$

**检验第 55、56 稿。** 若任一中心运动能由全空间解实现，则 $F_T(x)=\int_0^T|U_x(x,t)|\,\mathrm dt$ 必满足 $\int_{-r}^r F_T(x)\,\mathrm dx\ge c\sqrt r$。只在各自的已知区域内积分，两者都恰有 $F_{\rm loc}(x)\sim C|x|^{-1/2}$，常数见式 (24)。

尚未从一般初值推出所需上界，也未将任一候选的全部轮次接回同一份紧支光滑初值。

## 第 71 稿　相邻两层的穿零速度积分与外侧交点的位置

[研究稿](wave_1d_two_layers.pdf)（18 页，[TeX](wave_1d_two_layers.tex)，[核验程序](verify_wave_1d_two_layers.py)）沿用第 56 稿的固定参数和第 70 稿后研判的两条实际右边界 $R_i,R_{i+1}$。记 $x_{k,l}$ 为 $R_l$ 在第 $k$ 张零点图上的横坐标，$M_{k,i}$ 为该图上从 $x_{k,i}$ 到 $x_{k,i+1}$ 的穿零速度 $|U_t|$ 的空间积分，$g_{k,i}=\log(M_{k+1,i}/M_{k,i})$。

取 $d=\pi/\sqrt2$，$Z=Z_k$，$m=\lfloor Z/d\rfloor$，$\rho=Z-md$，$i=k+m+1$，$j=k+1$。只取 $\rho$ 与 $0,d$ 保持固定正距离的轮次。令 $\Lambda=\log Z_j$，$L_*=\pi\sqrt6/4$，$\nu=2/(\sqrt{10}-1)$。

**在已解区域内。** 第 3 至 5 页将第 $j$ 张图的积分算到 $R_{i+1}$ 自身的穿零点，第 17 页式 (20) 给出外端随位置变化的积分首项。整段满足

$$
 M_{j,i}\sim\frac{A_i^2}{\sqrt2}\int_{md}^{(m+1)d}e^{-z^2}\,\mathrm dz,\qquad
 g_{j,i}=(2m-1)d^2+\log\frac{m}{m-1}+O(m^{-3}).
$$

从第 $k$ 轮固定参数的零点 $B$ 沿物理速度 $+|U|$ 向未来走，记与实际 $R_{i+1}$ 的交点为 $C$。第 6 至 12 页从负侧时间图选取一整段特征，证明

$$
 \liminf\frac{\log((r(C)-r(B))H_k/\lambda_k)}{\sqrt\Lambda}
 \ \ge\ \frac{L_*}{4}.
$$

第 18 页把实际边界接到第 70 稿的最外侧弧，仍未穿零。若再向过去有下一零点，它只能更靠外。上式的距离单位 $\lambda_k/H_k$ 随轮次缩小。

**若同一份解能完成反向延拓。** 第 13 至 17 页证明

$$
 g_{k,i}\le 2\rho Z+(3-3\nu)\log Z-(L_*-o(1))\sqrt\Lambda .
$$

相对高斯外推的损失落在第 $k$ 层。靠近 $R_i$ 的一束线在上图贡献几乎全部积分，在下图所占份额趋零。另有一束线逐条收缩。完整延拓、$x_{k,i+1}$ 与 $M_{k,i}$ 的实际值仍未知，一维原题未判定。


## 第 1 至 70 稿后的方向研判

[一维退化波方程的两类特征与外侧延拓](20261217q1_review_70.pdf)（17 页，[TeX](20261217q1_review_70.tex)，[核验程序](verify_wave_1d_review70.py)）以 [b6d484d](https://github.com/iH-3/Interesting-Questions/commit/b6d484d4aa848e16d3dec8fa44ed869851c1d22b) 为基准。建议优先检验固定参数的第 56 稿中心运动能否由同一份初值产生。取相邻两个中心零点的右侧物理反向边界，求两线之间的穿零速度积分。

**同层比较。** 记 $R_i'=-|U|$，$R_i(t_i)=0$。在第 $k$ 张零点图上，记两线 $R_i,R_{i+1}$ 截出的穿零速度积分为 $M_{k,i}$，令 $g_{k,i}=\log(M_{k+1,i}/M_{k,i})$。第 3、4 页把两个积分表示成同一测度 $2|U|U_x^2\,\mathrm dx\,\mathrm dt$ 的两个互补时间矩。

**已解内区和完整实现的差距。** 令 $d=\pi/\sqrt2$，$L_i=\lfloor(Z_i-2)/d\rfloor-1$。第 56 稿的局部解满足

$$
 M_{i-l,i}\sim\frac{A_i^2}{\sqrt2}\int_{ld}^{(l+1)d} e^{-z^2}\,\mathrm dz
 \quad(0\le l\le L_i),\qquad
 \log\frac{M_{i,i}}{M_{i-L_i,i}}=2\log i+O(\sqrt{\log i}).
$$

若存在第 67 稿所需的完整反向区域，初始迹由同一份紧支光滑位移和零初速度给出，则还必须有

$$
 \liminf_{i\to\infty}\frac{\log(M_{i-L_i,i}/M_{1,i})}{(\log i)^2}\ge\frac85,
 \qquad \sum_{i=k+1}^\infty |g_{k,i+1}-g_{k,i}|<\infty\quad(k\ \text{固定}).
$$

- 第 9 至 12 页证明第 56 稿的真解有一整段初始标签，两种带符号特征都能留在内区无限次穿零，第 54 稿的窗口量与 $m^2/\log m$ 同阶。实际物理反向边界仍然离开内区。
- 第 14 至 16 页求出远离两个端点的实际入射相位。若两条边界所在的完整区域与第 65 稿相容，最初两个外侧层合计的对数放大倍数比高斯外推值至少少一个正的常数乘 $Z_k$。
- 第 17 页列出后续步骤。该次研判没有分别算出两层的积分。第 71 稿已算出靠近中心的一层，原边界的下一穿零位置与完整初始迹仍未求出。一维原题未判定。

## 第 70 稿　外侧零点图的幂次延拓与特征导数的变号

[正文](wave_1d_zero_graph.pdf)（27 页，[TeX](wave_1d_zero_graph.tex)，[符号核验](verify_wave_1d_zero_graph.py)）从第 69 稿的 $B_{\rm n}$ 向外解出一整段横截零点图，沿同一条物理反向依赖边界 $\Gamma$ 从 $C_{\rm n}$ 延至新交点 $C_{\rm f}$。**原边界在新增段上仍未穿零。**

**到达的标号由小于任意固定幂推进到固定幂。** 取 $i=j-1$，$\varepsilon=1/Z_i$，$\Lambda=\log(1/\varepsilon)$。固定第 56 稿的构造参数及第 69 稿的 $\kappa$。用前一轮的单位 $\xi=-y_i/(\varepsilon^{3/2}\Lambda)$，$t=s_i/\sqrt\varepsilon$，$W=V_i/(\varepsilon^2\Lambda)$。下方图的标号 $b$ 是穿零速度 $W_t$ 从 $B$ 起沿空间的积分。第 69 稿的 $\log(1/b_{\rm n})\asymp_\kappa\Lambda^2$。本稿对每个充分大的固定 $N$ 求解至 $b_{\rm f}=\varepsilon^N$。

令 $v_{\rm n}=W_t(B_{\rm n})$。对 $b_{\rm n}<b\le b_{\rm f}$，图上位置及速度一致满足

$$
\begin{aligned}
 \xi(b)-\xi(B_{\rm n})&=(1+o(1))(b-b_{\rm n})/v_{\rm n},\\
 |t(b)-t(B_{\rm n})|&=o(\sqrt{b-b_{\rm n}}/v_{\rm n}),\\
 W_t(b)&=(1+o(1))v_{\rm n}.
\end{aligned}
$$

- 第 3 至 12 页直接从已知正区取数据。沿第 $i$ 轮的 $Z_1$，交点处原为负的对数导数在随后一段内变号。式 (4) 给出其低于正下界的标号集合的长度上界。
- 第 13 至 19 页处理变号以后两个方向的换元，求解零点图两侧。第 20、21 页将新图接回原边界。
- 第 22 至 26 页对两侧局部时间取半差，得到 $t(B_{\rm n})-t(B_{\rm f})\gtrsim\Lambda^{3/2}\varepsilon^{3N/4}>0$。第 27 页给出标号图。

从新端点 $B_{\rm f}$ 沿物理速度 $+|U|$ 向未来走，与 $\Gamma$ 交于 $C_{\rm f}$。在物理坐标中

$$
t_{\rm phys}(B_{\rm f})<t_{\rm phys}(C_{\rm f})<t_{\rm phys}(C_{\rm n}),
\qquad r(C_{\rm f})>r(C_{\rm n}).
$$

新段上 $W^2$ 的累计下降量至多为 $\varepsilon^N-b_{\rm n}$。交点之间的距离按式 (28) 积分，不能套用零点图上的位置公式。若在同一张图上到达下一横截零点且中间正值区域完整，从 $B_{\rm f}$ 起仍需至少 $W(C_{\rm f})^2\to\infty$ 的标号。**一维原题未决。**

## 第 69 稿　空间反函数与原反向边界的进一步延拓

[正文](wave_1d_outer_inverse.pdf)（25 页，[TeX](wave_1d_outer_inverse.tex)，[符号核验](verify_wave_1d_outer_inverse.py)）沿从 $A$ 以物理速度 $-|U|$ 向过去走的同一条 $\Gamma$ 越过 $C_\lambda$，到达新交点 $C_{\rm n}$。**新增段全程为正，尚未到达 $\Gamma$ 自身的下一零点。**

**空间反函数。** 在第 68 稿的增长矩形内令 $\xi=-x$ 向物理外侧增加，以 $z=\log W$ 解出 $\xi=X(t,z)$。在两端，沿单族的导数可能变号。用 $p,q$ 分别标记两族特征，$t_p>0,\ t_q<0$。利用 $(W^2)_{pq}\ge0$，在末段给 $W^2$ 加上两个已知的单变量函数，得到 $Z_p,Z_q>0$ 且 $Z-W^2=o(1)$。第 3、4 页给出方程，第 21 至 24 页用实际入边积分，恢复交点的时间和物理位置。

**新入边。** 取 $i=j-1$，$\varepsilon=1/Z_i$，$\Lambda=\log(1/\varepsilon)$。第 5 至 20 页从共同竖线 $y_i=L$ 上的 $s_i=P-\kappa\sqrt{\varepsilon\Lambda}$ 出发，$\kappa$ 为充分大的固定数。求出这条入射线自身的第一零点 $B_{\rm n}$。从这里沿物理速度 $+|U|$ 向未来走，得到与 $\Gamma$ 的交点 $C_{\rm n}$。

$$
\begin{aligned}
 t_{\rm phys}(B_{\rm n})&<t_{\rm phys}(C_{\rm n})<t_{\rm phys}(C_\lambda),\\
 r(C_{\rm n})&>r(C_\lambda),\\
 \log(1/b_{\rm n})&\asymp_\kappa\Lambda^2,\\
 \mathcal V_-(W^2|_\Gamma;[q_\lambda,q_{\rm n}])
    &\le q_{\rm n}-q_\lambda\le e^{-c_\kappa\Lambda^2}.
\end{aligned}
$$

这里 $b$ 是第 66 稿的穿零速度积分标号，$q$ 在下方零点图附近用本轮单位重标。对每个固定的 $\lambda,N>0$，有 $b_\lambda=o(b_{\rm n}^N)$，但 $b_{\rm n}=o(\varepsilon^N)$。第 25 页标明新增区域。若 $\Gamma$ 在同一张图上到达下一横截零点且中间正值区域完整，从 $B_{\rm n}$ 起还需至少 $W(C_{\rm n})^2\to\infty$ 的本轮标号。物理距离另由式 (32) 计算。一维原题未决。

## 第 68 稿　穿零附近的导数变号与相邻两轮之间的增长

[正文](wave_1d_lobe_derivatives.pdf)（15 页，[TeX](wave_1d_lobe_derivatives.tex)，[符号核验](verify_wave_1d_lobe_derivatives.py)）固定第 56 稿的初始参数，直接求出穿零附近的导数变化，并沿第 65、66 稿的原物理边界 $\Gamma$ 追踪振幅。

**两种变号发生在不同位置。** 在第 64 稿的归一坐标中，入射线从自身零点走到交点，位移 $u$ 从 0 增加到 1。保留交点的实际导数 $M=-(u_l-u u_x)\to+\infty$，在整条弧上一致有

$$
u_l+u u_x=1+u+o(1),\qquad
u_l-u u_x=1-u-M\sqrt u+o(1).
$$

另一族特征的切向导数在 $M^2u=1+o(1)$ 处唯一变号，固定空间的时间导数在 $M^2u=4+o(1)$ 附近变号。第 6 至 8 页求得标号放大率，比较同一零点发出的两条外弧，并在选定的固定位置算出时间导数为负的区间的对数长度。

**原边界在 $C_{\rm r}$ 后有一整段严格增长。** 用第 65 稿的放大单位，$\varepsilon=1/Z_j$，$\Lambda=\log(1/\varepsilon)$，$\nu=2/(\sqrt{10}-1)$。从相邻两轮的入边分别积分，在第 12 页的特征矩形内得到物理空间斜率下界。沿原边界从 $C_{\rm r}$ 到 $C_\lambda$，还得到位移平方的累计下降量上界。

$$
\begin{aligned}
\partial_r |U|&\ge \frac{16-o(1)}{t_{\rm phys}(A)-t_{\rm phys}(B)},\\
\mathcal V_-(W^2;C_{\rm r}\to C_\lambda)
    &=o(\varepsilon^{3\nu-2}\Lambda^{2\nu-2}).
\end{aligned}
$$

第 13、14 页的式 (20)、(21) 允许从弧上任一点起算。第 15 页标明两个不等式各自的范围。**新结果限于已经解出的区域。** 剩余标号的长度不能直接换成物理距离，$\Gamma$ 自身的下一零点仍未确定。一维原题未决。


## 第 67 稿　中心运动确定的初始区间与反例构造

[正文](wave_1d_central_trace.pdf)（16 页，[TeX](wave_1d_central_trace.tex)，[符号核验](verify_wave_1d_central_trace.py)）回顾反例路线，证明在零点横截的完整反向特征区域内，零初速度和中心两项数据 $U(0,t),U_x(0,t)$ 唯一确定初始位移。

**增大第 56 稿的参数 $D$ 有不可消除的初值代价。** 要求精确实现其从初始时刻到第 $N$ 个中心零点的整段中心位移，并保留 $U_x(0,t)=0$。取 $I=\pi/\sqrt2$，$m=\min(N,\lfloor Z(D)/I\rfloor)$。将解任意缩放，记第 $N$ 次中心穿零时间为 $L$，初值为 $f$。当 $D,N$ 同时趋于无穷时，对固定 $k\ge2$ 有

$$
\begin{aligned}
\liminf\frac{L\|f'\|_\infty}{m^2}&\ge PI,\\
\liminf\frac{\log(L^k\|f\|_\infty^{k-1}\|f^{(k)}\|_\infty)}{m^2}
 &\ge(k-1)\pi^2/4 .
\end{aligned}
$$

前 $N$ 轮的反向区域全在原构造域内时，$m=N+O(1)$。这些界使用完整中心运动。第 18、19 稿只固定离散穿零数据，不受此结论限制。

- 第 4 至 6 页证明横截穿零时从中心向外的唯一性。第 7 至 10 页用高斯尾部计算被迫出现的初始斜率与高阶导数。
- 第 11 至 13 页固定 $D$。若每个有限段都解到完整反向区域，初始区间就严格嵌套，旧区间上的位移自动相同。若能在有限极限端点光滑接回，端点位移必须严格为正。
- 第 14 至 16 页将第 66 稿的标号还原到物理单位，在同一个零点的上下两侧分别积分原方程，明确竖线上的剩余项。

**固定 $D$ 的构造仍未完成。** 同一物理边界的下一次穿零和初始区间极限端点都尚未确定。一维原题未决。

## 第 66 稿　沿原物理边界越过相邻轮的交点

[正文](wave_1d_outer_extension.pdf)（18 页，[TeX](wave_1d_outer_extension.tex)，[符号核验](verify_wave_1d_outer_extension.py)）从第 65 稿的 $C_\beta$ 继续沿同一条物理依赖边界 $\Gamma$ 向过去走。取前一轮 $i=j-1$ 的参数 $\varepsilon=1/Z_i$，$\Lambda=\log(1/\varepsilon)$。固定 $\lambda>0$，令出发时刻 $\beta_\lambda=P-\lambda\Lambda^{-2/3}$ 随轮次趋近 $P$。

**已延拓到更早的交点 $C_\lambda$。** 前一轮新入射线的自身零点为 $B_\lambda$，由它发出的反向线到达 $C_\lambda$。两条反向线、前一轮零点图和原物理边界之间的区域已求解。第 18 页给出标号图。

在 $x=y_i/(\varepsilon^{3/2}\Lambda)$，$\theta=s_i/\sqrt\varepsilon$，$W=V_i/(\varepsilon^2\Lambda)$ 中，以穿零速度沿零点图的空间积分 $b$ 作标号，从 $B$ 到 $B_\lambda$ 的标号长度为 $b_\lambda$。记新交点为 $C(b)$，相应区域为 $\mathcal D(b)$。有

$$
\begin{aligned}
 \varepsilon\Lambda^{1/3}\log(1/b_\lambda)&\to a\lambda^2/2,\\
 W(C(b))^2&=W(C_\beta)^2-b+2\iint_{\mathcal D(b)} W W_x^2\,\mathrm dx\,\mathrm d\theta.
\end{aligned}
$$

- 第 4 至 14 页处理移动出发时刻和零点图。把第一式中的 $b_\lambda$ 换成 $y_i(B)-y_i(B_\lambda)$，极限相同。
- 第 15 至 18 页直接求解新增区域。沿 $\Gamma$ 的位移平方累计下降量至多为 $b_\lambda$，实际空间距离另用式 (14) 计算。

**原边界自身的下一次穿零仍未确定。** 新段内 $W>0$。若在同一张图上延至下一零点，所需标号至少为 $W(C_\beta)^2\to+\infty$。

## 第 65 稿　相邻两轮的外侧衔接

[正文](wave_1d_lobe_bridge.pdf)（18 页，[TeX](wave_1d_lobe_bridge.tex)，[符号核验](verify_wave_1d_lobe_bridge.py)）从第 64 稿的自身零点 $A$ 出发，继续沿物理速度 $-|U|$ 向过去走，记这条边界为 $\Gamma$。前一轮取固定标号 $\beta$ 的自身零点 $B$，沿物理速度 $+|U|$ 向未来走，记为 $Z_B$。

**两轮之间的外侧正值区域已经接通。** 对充分大的轮次，$\Gamma$ 先与前一轮的 $Z_1$ 相交于 $C_{\rm r}$，再与 $Z_B$ 相交于 $C_\beta$。第 10 页的标号图给出了两条路径的区别。从 $B$ 经 $C_\beta$ 到 $A$，除 $A,B$ 外都有 $V_{j-1}>0$。

令 $\delta=\varepsilon_j^{3/2}\log(1/\varepsilon_j)$，$k=5+\sqrt2$，$\nu=2/(\sqrt{10}-1)$。任取固定 $l<G(P)$，当 $j$ 充分大，$\Gamma$ 在 $A$ 与 $C_{\rm r}$ 之间唯一通过 $y_{j-1}=l$。通过点 $Q_l$ 及两个交点 $C\in\{C_{\rm r},C_\beta\}$ 满足

$$
\begin{aligned}
 |s_{j-1}(Q_l)-P|&\lesssim_l\sqrt{\varepsilon_j}\,\delta^{-1/k}\to0,\\
 y_{j-1}(C)&\to-\infty,\\
 \delta^\nu V_{j-1}(C)/(\varepsilon_j^2\log(1/\varepsilon_j))&\to+\infty .
\end{aligned}
$$

- 第 4 至 7 页从 $A$ 沿另一族特征回到共同竖截面，求出返回常数。第 8 至 10 页从两条已知弧和该截面解出相邻两轮之间的区域。
- 第 11 至 16 页将一段真解上的导数符号传到远处，先固定有限特征段令 $j$ 趋于无穷，再延长所取的段。位置发散指前一轮的放大坐标。第 17 页还给出 $C_{\rm r}$ 处沿 $\Gamma$ 的对数导数下界。

**尚未确定 $\Gamma$ 自身再向过去的下一个零点。** 从 $C_\beta$ 回到 $B$ 需要换族。如果原边界自身再向过去有下一零点 $A^\prime$，则 $y_{j-1}(A^\prime)\le y_{j-1}(C_\beta)\to-\infty$。尚未将无限多轮接回同一份紧支零初速度数据，一维原题仍未判定。下方各稿保留各自写作时的结论范围。

## 第 64 稿　原入射线的自身穿零位置

[正文](wave_1d_ray_zero.pdf)（33 页，[TeX](wave_1d_ray_zero.tex)，[符号核验](verify_wave_1d_ray_zero.py)）从第 61 稿的实际交点出发，沿同一条 $Y_\alpha$ 向过去走。对充分大的 $j$，同一局部解可延至该线自身的第一个零点。两点间始终 $E>0$。

记交点和零点下标分别为 $\times$ 和 $0$，取 $g_{\rm e}=E_\times$、$C_*=a\sqrt{c/\mu}$。在第 61 稿的 $(X,\tau,E)$ 坐标中，

$$
\begin{aligned}
 C_*(\tau_\times-\tau_0)/\sqrt{g_{\rm e}}&=\log 2+o(1),\\
 C_*(X_\times-X_0)/g_{\rm e}^{3/2}&=1-\log 2+o(1),\\
 E_\tau(X_0,\tau_0)/(C_*\sqrt{g_{\rm e}})&=1+o(1).
\end{aligned}
$$

- 第 3 至 16 页从 $Z_1$ 上的输运等式取得平方积分界，以 $z=E/g$ 求解含零点图的区间，其中 $g$ 取自同一空间位置的 $Z_1$。
- 第 17 至 31 页处理最后一小段。交点附近的一个导数分量没有统一上界。以真实零点为标号，同时解穿零前后的两个特征三角形，恢复共同穿零速度。
- 第 32、33 页回到原坐标。$s_0\sim hT$，$y_0\sim h^3 b$，且 $\sqrt\mu\,c/\xi_0\to 3T/4$。更细的时间差和空间差以实际交点为基准。

**这是单轮结论。** 穿零以后还要在 $V<0$ 侧继续追踪物理依赖边界，跨越相邻两轮的外部区域。尚未由此得到一维反例或整体光滑性证明。下方各稿按当时的证明范围保留。

## 第 63 稿　特征压缩的变化与相邻两轮的衔接

[正文](wave_1d_ray_matching.pdf)（11 页，[TeX](wave_1d_ray_matching.tex)，[符号核验](verify_wave_1d_ray_matching.py)）分析第 56 至 62 稿的反例构造。**当前射线自身的穿零和继续退回前一轮需要分别解决。**

- 第 3 至 5 页在已有真解中比较两条同向射线。取 $t=s/h$、$x=y/h^3$、$W=V/h^4$。对 $0<u<t<T$，从旧零点发出的 $Z_1$ 和从第 61 稿负侧曲线 $m$ 的时刻 $u$ 发出的射线都趋于 $x=B(t)$，但 $W_x$ 的极限相差一个因子 $\sqrt{1-(u/T)^4}$。式 (3) 给出两线间距的指数。
- 第 6 至 9 页假设同一初值已经实现对应的光滑区域，并且 $Y_\alpha$ 自身向过去遇零。以零点图上的 $\xi=p$ 作标号，$\zeta(p)$ 为同它对应的交点位置，$\mathcal A(p)$ 为反向射线上 $F_\xi$ 的时间积分。则 $\zeta'(p)=\tfrac12 e^{-\mathcal A(p)}$。以 $d_{\rm r}=c/p$ 记压缩因子首次回到 $\mu^3$ 时的标号，必有

$$
 D_j< d_{\rm r},\qquad \sqrt\mu\,d_{\rm r}\le 3T/4+o(1).
$$

- 第 10 页在相邻两轮共用同一光滑解的前提下证明，实际依赖边界向过去进入前一轮后，严格处在该轮各固定内点标号的入射线外侧。

第 11 页给出后续求解方向。上述压缩变化的位置界带有延拓前提，尚未证明原线自身的穿零或一维反例。

## 第 62 稿　穿零图的延长与原入射线上的时间差

[正文](wave_1d_past_ray.pdf)（20 页，[TeX](wave_1d_past_ray.tex)，[符号核验](verify_wave_1d_past_ray.py)）沿第 61 稿的 $Y_\alpha$ 向过去继续走。**在新延长的整段上都保持 $y'=V/\varepsilon$，未换向。**

从 $\xi=c/d$ 处的真实零点发出 $Z_d$，以它和 $Y_\alpha$ 的交点时间 $\tau_j(d)$ 给原线标记位置。存在固定小数 $\sigma>0$，使穿零图和交点都可以取到 $1\le d\le D_j=\Lambda^\sigma$。令

$$
 I(d)=\int_1^d u^{-2}e^{au^2/2}\,\mathrm du,\qquad
 L_j=\frac{\tau_j(1)-\tau_j(2)}{I(2)} .
$$

在整个标号范围内一致有

$$
 -\tau_j'(d)=L_j d^{-2} e^{ad^2/2}(1+o(1)),\qquad
 \Delta_j=\tau_j(1)-\tau_j(D_j)\sim\frac{L_j}{aD_j^3}e^{aD_j^2/2}.
$$

- 第 3 至 14 页以缩放后的位移作坐标，控制零点及其两侧的特征。误差随移动坐标 $r=a(c/\xi)^2/2$ 至多按固定次幂增长。
- 第 15 至 20 页把零点标号的间距传到原入射线上。新段比两个固定标号之间的时间差长得多，但 $\Delta_j\to0$。沿线的 $\sqrt E$ 只减小了 $(a\sqrt c+o(1))\Delta_j/\sqrt\mu=o(1)$。

**原入射线在这整段上仍为正。** 若它继续向过去首次遇零，该零点的时间严格小于 $\tau_j(D_j)$。尚未证明它自身的零点存在，也未确定位置。

## 第 61 稿　转折处两族真实特征的相遇

[正文](wave_1d_turning_meeting.pdf)（19 页，[TeX](wave_1d_turning_meeting.tex)，[符号核验](verify_wave_1d_turning_meeting.py)）在第 56 稿的同一局部解上，把第 58 稿的入射线 $Y_\alpha$ 与从第 59 稿的真实零点发出的反向射线 $Z_d$ 延长到相遇。**交点处解严格为正。**

- $Y_\alpha$ 从固定时刻 $\alpha\in(0,P)$ 沿 $y'=V/\varepsilon$ 向过去走。
- $Z_d$ 从 $y=\varepsilon^{3/2}\Lambda c/d$ 处时刻为 $\sqrt\varepsilon(d+o(1))$ 的零点沿 $y'=-V/\varepsilon$ 向未来走。这里 $d>0$ 固定。

取 $T=12^{1/4}$、$\mu=\Lambda^{-1/2}$、$\lambda=aT$、$k=DT$，沿用第 60 稿的 $h,B$。令

$$
 J=\frac{2D}{a\lambda}\left(\tfrac14\log\Lambda+\log a_0-1\right),\qquad
 s=h(T+\mu\tau),\quad y=h^3\left(B(T)+\mu^2(X+J)\right),\quad E=V/\varepsilon^2 .
$$

交点的 $(X,\tau,E)$ 趋于与 $\alpha,d$ 无关的 $(X_*,0,E_*)$，其中 $E_*>0$。第 3 至 4 页用 $\log E$ 的混合导数控制正值特征矩形。第 5 至 16 页将原解两侧的数据接入这个矩形，第 17 至 18 页分别算出改变 $\alpha$ 或 $d$ 时交点间距的压缩率。

第 19 页证明先取极限后，时间对称的解在 $\tau=0$、$X\downarrow X_*$ 时满足

$$
 (E_\infty)_X(X,0)\sim 2\sqrt{\lambda k/E_*}\sqrt{\log(1/(X-X_*))}.
$$

**极限的零速度截面已经不光滑。** 对每个固定的 $j$，交点仍是光滑点。从交点返回已知零点需要换向。原来的依赖边界必须沿 $Y_\alpha$ 继续向过去走，这条线自身的穿零位置仍待确定。

## 第 60 稿　入射特征的转折尺度与压缩率

[正文](wave_1d_turning_scale.pdf)（12 页，[TeX](wave_1d_turning_scale.tex)，[符号核验](verify_wave_1d_turning_scale.py)）继续延长第 58 稿中从固定非零时刻出发的原射线。第 59 稿的相位常数在这里改变了射线接近零点时的主项。

用第 58 稿的坐标，取 $\varepsilon=1/Z_j$、$\Lambda=\log(1/\varepsilon)$、$D=2\ell C$、$a=1/\sqrt2$，置

$$
 h=\sqrt\varepsilon\,\Lambda^{1/4},\qquad B(t)=Dt^3/6+6D/t .
$$

对任意固定 $t>12^{1/4}$，原来的入射特征 $Y(s;\alpha)$ 可以向过去追溯到 $s=ht$。在这一时刻

$$
 Y/h^3\to B(t),\qquad V(Y,s)/(\varepsilon h^2)\to B'(t),\qquad
 hV_y(Y,s)\to\frac{v(\alpha)^2}{a\sqrt{t^2-12/t^2}} .
$$

- 第 2 至 6 页在不同时间尺度上提取数据，保留第 59 稿的相位常数。
- 第 7 至 10 页用特征流导数控制间距，在每个时间段上传递通量，最后辨认原来的射线。
- 第 11、12 页算出压缩率。取两个固定出发时刻，若它们对应的 $v$ 值不同，在两射线之间有

$$
 \liminf_{j\to\infty}\frac{\log\sup|V_{yy}|}{Z_j\log Z_j}
 \ge\min_{\alpha_1\le u\le\alpha_2}\frac{v(u)^2}{2a}>0 .
$$

**$B'$ 在 $12^{1/4}$ 处为零，估计不能直接取到此处。** 尚未把这一族射线与第 59 稿的穿零轨道接通，仍未得到同一份紧支初值的反例。

## 第 59 稿　高斯端点附近的穿零极限与特征通过公式

[正文](wave_1d_edge_crossing.pdf)（13 页，[TeX](wave_1d_edge_crossing.tex)，[符号核验及轨道复算](verify_wave_1d_edge_crossing.py)）在第 56 稿的同一个局部解上，求出穿零附近的放大极限。用第 58 稿的物理坐标，置 $\varepsilon=1/Z_j$，$\Lambda=\log(1/\varepsilon)$，并令

$$
 y=\varepsilon^{3/2}\Lambda\xi,\qquad s=\sqrt\varepsilon\,\theta,\qquad
 F_j=\frac{V}{\varepsilon^2\Lambda}.
$$

取 $a=1/\sqrt2$ 和 $c=12\ell C$，其中 $\ell=\sqrt{\pi/2}$，$C=P/\int_0^P Y^2$。在下列开集的任意固定紧子集上，$F_j$ 在 $C^1$ 中趋于 $a(\xi\theta-c)$，

$$
 \xi>X_c(\theta)=-ac\, e^{a\theta^2/2}\int_{-\infty}^{\theta}e^{-a r^2/2}\,\mathrm dr .
$$

- 第 3 至 11 页从相位修正中取出常数项，并证明非线性余项在放大后消失。真解在 $\xi>0$ 的这一尺度上有零点图 $\theta=c/\xi+o(1)$。
- 第 12 页从真实零点沿有符号特征 $\mathrm dX/\mathrm d\theta=F_j$ 到达两侧的同一个固定空间位置。两端时刻的归一化常数满足 $K_--K_+=c\sqrt{2\pi a}$。
- 第 13 页沿 $\mathrm dX/\mathrm d\theta=|F_j|$ 向过去走。实际依赖边界会通过零点并越过高斯端点，极限轨道在有限时间与 $X_c$ 相交。

**本稿处理的出发时刻距参考根约为 $\sqrt{3\varepsilon\Lambda/a}$。** 第 58 稿中出发时刻远离零点的射线尚未全部接过来，也未将全部晚期中心运动接回同一条初始直线。

## 第 58 稿　入射特征上的延拓与梯度变化

[正文](wave_1d_incoming_strip.pdf)（9 页，[TeX](wave_1d_incoming_strip.tex)，[符号核验](verify_wave_1d_incoming_strip.py)）将第 56、57 稿的同一个解延拓到真实入射特征上。**可以覆盖相邻两次参考穿零之间任意预先固定的闭子时段。** 估计常数依赖该时段与两端的距离。

取第 57 稿的物理坐标，用 $s$ 表示 $\sigma$，$V=F_j$，$\varepsilon=1/Z_j$，$v=Y_*$，$g=G'$。令 $0<a<b<P$，从 $y=G(\alpha)+(1+\varepsilon^{1/8})\varepsilon g(\alpha)/v(\alpha)$ 出发，沿真实特征 $\mathrm dY/\mathrm ds=V/\varepsilon$ 向过去走。对 $a\le s\le\alpha\le b$ 一致地有

$$
 Y(s;\alpha)=G(s)+\varepsilon g(s)/v(s)+O(\varepsilon^{9/8}),\qquad
 V_y(Y(s;\alpha),s)=v(\alpha)^2/v(s)+O(\varepsilon^{1/8}).
$$

- 第 2 至 4 页从已知的解取数据，利用两族特征的误差通量到达上述出发曲线。
- 第 5 至 8 页沿真正的入射特征求解，用沿线积分保持空间斜率的正下界。
- 第 9 页取两条出发时刻对应的 $v$ 值不同的射线。它们在较早的固定时刻指数靠近，斜率差却趋于非零值。在两条射线之间有 $\sup|V_{yy}|\ge c_1 e^{c_2 Z_j}$。

上述下界在局部解上成立。**尚未把入射特征穿过零点、逐轮追溯到同一份紧支初值。** 这仍然是一维反例构造的缺口。

## 第 57 稿　越过高斯剖面端点的光滑延拓

[正文](wave_1d_edge_extension.pdf)（10 页，[TeX](wave_1d_edge_extension.tex)，[符号核验](verify_wave_1d_edge_extension.py)）从第 56 稿已构造的解继续向外求解。**在每个充分晚的参考根之前，有一段时间，原高斯参考端点已经位于光滑解的内部，且端点处位移非零。** 没有更换中心数据和初始位移。

令 $\ell=\sqrt{\pi/2}$，在第 $j$ 个参考根附近用物理坐标

$$
 x=\lambda_j(\ell-y/H_j),\qquad t=t(\tau_j)+(\lambda_j/A_j)\sigma,\qquad
 F_j=\frac{(-1)^j H_j}{A_jZ_j}U(x,t).
$$

取 $Y_*(\sigma)=(-1)^jY(\tau_j+\sigma)$，$C=P/\int_0^P Y^2$，$G(\sigma)=2\ell C\int_0^\sigma Y_*^2$。对任意预先固定的 $a>0$，解可延拓到 $|\sigma|\le 2P/3$、$G(\sigma)+a\le y\le L_0$，其中 $L_0$ 为充分大的固定常数。当 $j$ 充分大时，

$$
 F_j(y,\sigma)=(y-G(\sigma))Y_*(\sigma)+O_a(Z_j^{-5/4}).
$$

- 第 2 至 5 页从旧解传递相容的正则化数据。第 6 至 9 页在新的空间坐标中估计各阶能量并拼接。
- 第 10 页取固定的、充分靠近零的 $\sigma<0$。此时 $G(\sigma)<0$，解已越过 $x=\ell\lambda_j$，到达 $x=\ell\lambda_j+|G(\sigma)|\lambda_j/(2H_j)$。

估计对 $a\downarrow0$ 没有一致性。反向特征仍会越过固定正间距的侧边，尚未证明同一份紧支初值决定全部晚期中心运动。

## 第 56 稿　相位修正与接近高斯剖面端点的穿零解

[正文](wave_1d_phase_correction.pdf)（14 页，[TeX](wave_1d_phase_correction.tex)，[符号核验](verify_wave_1d_phase_correction.py)）改变第 55 稿的中心数据和时钟，构造一个振幅无界、总行程有限的局部光滑解。它在有限终时前无限次穿零。初速度为零，初始位移可以光滑紧支延拓。

取 $H(s)\asymp D+s$，$\lambda=D^2/H^2$，$Q(z)=e^{-z^2/2}$，$X(z)=\int_0^z Q$，$\ell=X(+\infty)$，在 $x=\lambda X(z)$ 中构造到

$$
 |z|<Z(H)=\sqrt{2\log H-\log\log H-C_0}.
$$

- 第 2 至 4 页直接解出一次修正。调节振幅，使相位导数中增长最快的项在边缘抵消。
- 第 5 至 11 页固定穿零图，保留空间能量的主增长系数，在扩大区域上得到同一个真解。
- 第 12 页给出侧边距参考端点 $\ell\lambda$ 的渐近值 $e^{C_0/2}\lambda/(\sqrt2 H)$，与参考端点在一轮内的位移同阶。第 $j$ 个中心零点的反向特征出界前经历的完整中心间隔数为 $N_j=(2/\pi)\sqrt{\log j}+O(1)$。
- 第 13、14 页在端点附近求得位移和斜率的放大极限。令 $y=H_j(\ell-x/\lambda_j)$。在参考根附近，从 $y_2$ 向过去走到 $y_1$ 的特征耗时满足 $\sqrt{Z(H_j)}\,\delta_j\to\sqrt{2\sqrt2\log(y_2/y_1)}$，其中 $y_2>y_1>e^{C_0/2}/\sqrt2$。

**侧边仍有入射特征。** 未证明同一份初值能提供这些入射数据，因此本稿尚未构造原问题的反例。

## 第 55 稿　收缩区域里的无限次穿零与反向特征

[正文](wave_1d_shrinking_domain.pdf)（9 页，[TeX](wave_1d_shrinking_domain.tex)，[核验与独立复算](verify_wave_1d_shrinking_domain.py)）在同一个收缩区域内构造光滑解。初速度为零，位移有界，中心在有限时间内无限次穿零。初始位移可以作非负光滑紧支延拓。**尚未证明延拓后的 Cauchy 解在晚期仍与这个局部解相同。**

固定充分大的 $D$，令 $Y''=-Y^3$、$Y(0)=1$、$Y'(0)=0$，以 $\tau_j$ 表示正时间零点。在 $x=\lambda(s)\int_0^z e^{-v^2/2}\,\mathrm dv$、$\mathrm dt=\lambda(s)\,\mathrm ds$ 下，$\lambda(s)\asymp D^2/(D+s)^2$。在 $|z|<\kappa\sqrt{\log(D+s)}$ 内，由第 $j$ 个中心零点向过去追溯，特征线出界前经历的完整中心间隔数为

$$
 N_j=\frac{\sqrt 2\,\kappa}{\pi}\sqrt{\log(D+\tau_j)}+O(1).
$$

- 第 1 至 4 页给出曲率非零的穿零图、时空换元及其相容数据。
- 第 5 至 8 页证明统一能量估计、局部存在与粘合，并算出 $N_j\to\infty$ 和 $N_j/j\to0$。
- 第 9 页试算以真实特征为侧边的完整缩放。配点结果经独立演化复核后出现约 $0.38$ 的中心位移偏差，未用于证明。

## 第 54 稿　特征线上的非负时间势与穿零计数

[正文](wave_1d_positive_potential.pdf)（15 页，[TeX](wave_1d_positive_potential.tex)，[核验程序](verify_wave_1d_positive_potential.py)）沿同一条带符号速度的特征线重新计时，得到同时控制全部穿零的非负势。不需分别估计每个特征四边形。该稿的待证上界见第 15 页式 (19)。

固定一个符号 $\sigma=\pm1$，从 $f(\xi)\ne0$ 出发。取 $X'=\sigma U(X,t)$，$J=X_\xi$，$W=\sigma U_x(X,t)$，则 $J'=WJ$。在整段 $[0,b]$ 上作换元

$$
 s(t)=\int_0^t J(r)^{-3}\,\mathrm dr,\qquad
 h=\frac{U(X,t)}{J^2},\qquad
 h_{ss}+2(\partial_s\log J)^2 h=0 .
$$

令 $S=s(b)$，$\tau=\log(s/(S-s))$，$A=\partial_\tau\log J$，$D=2\log3$。对所有有限个内部不交、长度不超过 $D$ 的窗口 $K_i$ 取

$$
 \mathcal R=\sup_{\{K_i\}}\sum_i\left[\int_{K_i}A^2\,\mathrm d\tau-\frac18\right]_+ .
$$

**定理 A 至 C** 给出闭区间上穿零数 $N\le1+4\mathcal R$。固定 $H>0$，用第 16 稿的逐段解，遇到第 $m$ 张穿零图或到达 $H$ 时停止，记相应的量为 $A_m,\mathcal R_m$。若 $T_{\max}(f)\le H$，一定有**同一个**初始标签满足所有 $m$ 都有 $\mathcal R_m\ge(m-1)/4$。由滑动积分上界，对每个固定初始非零点证明下式就能越过 $H$。

$$
 \liminf_{m\to\infty}\frac1{mD}
 \int_{\mathbb R}\left[\int_x^{x+2D}A_m(\tau)^2\,\mathrm d\tau-\frac18\right]_+\,\mathrm dx
 <\frac14 .
$$

| 页码 | 结论与范围 |
| --- | --- |
| 2 至 6 | 沿线方程、窗口阈值、去掉超额的最小总量、穿零计数及固定标签的延拓判据。 |
| 7 至 9 | 沿线常微分方程的窗口常数可以逼近。无零段上界在局部光滑正解中仍最优。若完整穿零段的两端都满足 $W=W'=0$，实际光滑解迫使 $W$ 在内部变号。 |
| 10 至 13 | 定理 D、E 在物理时间估计斜率与非降函数的距离。允许自由分割。常数 $\kappa_*=1.19712049\ldots$ 的最优性仅对沿线常微分方程模型证明。 |
| 14 至 15 | 初值逼近下的稳定性及滑动积分目标。稳定性仅用在背景解已经光滑的闭时段。 |

式 (19) 还没有从一般光滑初值推出。单个窗口超过阈值与局部真解严格为正可以并存。第 19 稿定理 B 排除了只依赖共同斜率界和支集大小的统一次线性估计。

## 第 53 稿　时间势的分段估计与扰动稳定性

[正文](wave_1d_time_potential.pdf)（14 页，[TeX](wave_1d_time_potential.tex)，[核验程序](verify_wave_1d_time_potential.py)）检验[上次研判](20261217q1_review_52.pdf)提出的两种时间势指标。建议优先研究同一份光滑初值下的分段上界。有限时间失效与否仍未判定。

**怎样修正指标。** 固定时限 $H$ 和初始非零点 $x$，记 $b_i=\gamma_i(x)$。取时间势 $-UU_{xx}$，从第 $m$ 次穿零起置零，记它从时间零开始的原函数为 $P_m$。在 $[0,H]$ 内按前 $m$ 个穿零点分段，每段独立取最优非增近似。初始零点处约定取零。

$$
 d_I(P)=\inf_{g\in L^2(I),\ g\ \text{非增}}\int_I |P-g|^2\,\mathrm dt,\qquad
 \mathcal E_m(x;H)=\sum_I d_I(P_m)\le D_m(x;H).
$$

| 正文 | 结论 |
| --- | --- |
| 第 2 至 4 页，定理 A | 每个完整穿零段 $I$ 至少贡献 $\pi^2/(4\lvert I\rvert)$。分段后仍能对任意多轮求和。 |
| 第 5 至 7 页，定理 B | 若光滑紧支初值在 $C^1$ 中收敛到光滑紧支的 $f$，并有某个正指数的共同 $C^{1,\alpha}$ 界，则在 $H<T_{\max}(f)$ 时，新指标对所有 $x,m$ 一致收敛。$\alpha>1/4$ 时原 $D_m$ 也稳定。 |
| 第 8 至 11 页，定理 C | 固定 $b_j<H<T_{\max}(f)$。可以精确保留该次穿零的时刻与速度，使初值在 $C^{1,1/4}$ 中趋于 $f$，解都光滑越过 $H$，但 $D_j$ 与全时空多项式上确界 $\Lambda_j$ 均趋于无穷。 |
| 第 12 至 13 页，定理 D | 在定理 B 的初值条件下，只需在每个逼近解自身的光滑时段内，对有限多个无零区间上的 $U_t/U$ 作检验。沿趋于无穷的初值编号可取得无界下界，当且仅当 $T_{\max}(f)\le H$。 |
| 第 14 页 | 纯时间例子和第 19 稿的两列数据分别限制可用的证明方法。核验程序只核对有限计算。 |

**下一步的上界目标。** 对 $n=2^k$ 且 $b_{2n}\le H$，在第 $n$ 到第 $2n$ 次穿零间取代价最小的 $\lceil n/2\rceil$ 段，记这些段的贡献之和为 $L_n^{1/2}$。由定理 A 的证明，

$$
 L_n^{1/2}\ge\frac{\pi^2 n^2}{16(b_{2n}-b_n)} .
$$

若能对每个固定 $f,H,x$ 证明 $L_n^{1/2}=O_{f,H,x}(n^2\log(2+n))$，则这些时间间隔之和会发散，有限时间累积即被排除。这个上界仍待证明。反例方向要在保持光滑极限与共同正指数界的前提下取得定理 D 的无界检验列。单次大数值不能判定失效。

## 第 1 至 52 稿后的方向研判

[研究进展与下一步方向](20261217q1_review_52.pdf)（18 页，[TeX](20261217q1_review_52.tex)，[核验程序](verify_wave_1d_review52.py)）以 [b49207b](https://github.com/iH-3/Interesting-Questions/commit/b49207bbc130806afd834ce8069c04e794e0ef2a) 为核对基准。可从[分题阅读索引](#阅读顺序)进入各稿，或直接看[编译与复核](#编译与复核)。

**建议优先研究一维整体光滑性。** 主线从[第 16 稿第 23、24 节](wave_1d_return.pdf)的逐次穿零构造出发，绕开对单轮特征四边形的局部估计。反例方向需要把不同轮次落实到同一份光滑初值。

| 页码 | 已证结论与用途 |
| --- | --- |
| 2 至 4 | 高维反例、一维最大时间公式、有限构造与延拓条件。区分无条件结论和依赖放大极限的结论。 |
| 5 至 7 | 以时间二次型的负指数计数穿零。去掉低阶时间矩，得到固定长方形上只含一阶导数的检验。 |
| 8 至 10 | 对带符号的势作时间积分，用整批穿零建立求和判据。最优非增近似可由最小凹上界求出。另给出一个仅满足时间方程的边界例。 |
| 11 至 17 | 固定空间方向追溯初始标签，按有序且不相交的窗口比较两段像长。给出有限网格检验、逼近稳定性、一个可分离真解和一个不满足原方程的保序流。 |
| 18 | 用第 19 稿的两列初值检验上界可依赖哪些量，列出转向构造反例的条件和核验范围。 |

### 第 52 稿后提出的全时段上界

固定时限 $H>0$。由第 16 稿的逐段解，令 $q_m=-UU_{xx}$ 直到各点第 $m$ 次穿零，从该次穿零起置零。初始零点取 $q_m=0$。定义

$$
 P_m(x,t)=\int_0^t q_m(x,s)\,\mathrm ds,\qquad
 D_m(x)=\inf_{b\in L^2(0,H),\ b\ \text{非增}}\int_0^H |P_m(x,t)-b(t)|^2\,\mathrm dt .
$$

若 $T_{\max}(f)\le H$，在同一个初始非零点 $x_*$ 必有

$$
 \sum_{k\ge0}\frac{4^k}{D_{2^{k+1}}(x_*)}
 \le T_{\max}(f)-\gamma_1(x_*)<H .
$$

只要对每个初始非零点 $x$ 证明 $D_m(x)=O_{f,H,x}(m^2\log(2+m))$，沿二次幂成立即可，就能越过 $H$。**一般光滑初值下的这个上界仍待证明。** 第 19 稿定理 A 中初值随轮数改变，在共同的时限内可以有 $D_{2n}^{f_{2n}}(0)\ge c n^2 3^n$。只用一致初始斜率界的做法无法达到目标。

以下保留各专题当时的结论与方向判断。

## 一维各专题的结论

### 一批往返特征线的伸缩乘积

[第 52 稿](wave_1d_return_pairs.pdf)考察每一轮特征四边形内的竖线段 $x=h$。用 $s=\int |U(h,t)|\,\mathrm dt$ 作标签，记标签区间为 $J$。从 $p$ 沿速度 $\sigma|U|$ 正推，从 $q$ 沿速度 $-\sigma|U|$ 反推，$p<q$。令 $X_\sigma(p,q)$ 为交点到竖线的横距，两段流导数的乘积是 $K_\sigma=-4(\partial_p X_\sigma)(\partial_q X_\sigma)$。

- **定理 A（第 1 至 2、14 至 18 页）**　有绝对常数 $c>0$。每轮都能取 $h,J$ 和一侧 $\sigma$，使

$$
 \frac{2}{|J|^2}\left|\left\{(p,q)\in J^2,\ p<q\mid K_\sigma(p,q)\le1-c\right\}\right|\ge c .
$$

  因此能选出一批不同的特征线。回程从终点反推。第 19 页给出一个局部解，正向复合的空间导数恒为一，而上述乘积有四分之一的概率不超过 $e^{-\pi^2/32}$。

- **定理 B（第 3 至 13 页）**　保留原来的中心竖线，由振幅确定一个窗口，合并左右两侧取样。此时 $\mathbb E|K-1|$ 有绝对正下界。若 $\mathbb E K$ 有统一上界，原中心也满足乘积偏小的正比例结论，常数可依赖上界。只需控制中心附近窄条带的带权面积即可。
- **定理 C（第 20 至 22 页）**　将两批射线拉回初始直线，得到按初始标签取样的延拓判据。仍需控制中心行程到初始横坐标的换元，尤其要排除占固定行程比例的射线集中到相对长度趋零的初始标签集合上。一维一般情形未判定。

### 单条特征线上的平均振荡

[第 51 稿](wave_1d_ray_oscillation.pdf)直接考察同一竖线上的任意相邻两次穿零。无需假设解放大后趋于抛物线。在这两次穿零围出的特征四边形中，取 $u=|U|$，沿 $X'=\sigma u$ 记 $J(t;r)$ 为从时刻 $r$ 到 $t$ 的空间流导数。

- **定理 A、B（第 1 至 12 页）**　每轮都能找到一条方向不变的特征线的一段 $K$，以及两批时刻 $E,F\subset K$。有绝对常数 $c>0$ 和一个符号 $\eta\in\{-1,1\}$，使

$$
 \inf F-\sup E\ge c|K|,\qquad \min(|E|,|F|)\ge c|K|,\qquad
 \eta\log J(t;r)\ge c \quad(r\in E,\ t\in F).
$$

  同一对集合按行程取样也占固定比例。把权重换成 $u^\theta\,\mathrm dt$，可对 $(-1,\infty)$ 中任一给定紧区间内的 $\theta$ 同时成立，常数允许依赖该区间。$K$ 的长度与整轮之比未给出下界。

- **定理 C 与多轮估计（第 13 至 15 页）**　从零时刻沿速度 $\pm U$ 出发，先对固定初始标签计算对数流导数的时间平均振荡。对每个初始非零分支，若晚时子区间上的平均振荡对标签一致趋零，则解光滑延拓，反之亦然。若允许在每轮内部换向两次，可在同一条曲线上把各轮的临界分数阶积分下界相加。
- **局部例子与方向（第 16 至 18 页）**　原方程有局部光滑正解，某段的端点对数伸缩差为一，所有子段的时间平均振荡却可任意小。该例没有完整穿零轮次。对原题，下一步优先控制固定初值下随轮次移动的初始标签，尚未排除有限时间无限次穿零。

### 相邻穿零的相关性与多轮特征流

[第 50 稿](wave_1d_ray_products.pdf)证明，若允许光滑紧支初值随轮数改变，第 49 稿中时长比三分之一所需的渐近正交关系可以连续保持任意多轮。相邻轮的正交性仍允许更远轮次的相关性。

- **定理 A（第 1 至 4、12 至 29、32 页）**　在第 18 稿的构造中保留中心前 $N$ 次穿零时刻 $b_j=2-3^{1-j}$、速度 $2(-1)^j$ 和零初速度，各完整间隔归一化后有统一的混合积分界。任取第一张图之后连续的 $m$ 轮，用预先给定的速度 $\sigma_i |U|$ 行走。起点横坐标均匀取样，此后沿同一条路径记录各轮空间导数的对数 $L_i$。记 $k_{ij}$ 为第 $i$ 至第 $j$ 轮之间的换向次数。联合高斯逼近的协方差为

$$
 \frac{\pi^2}2 C_{ij},\qquad C_{ij}=
 \begin{cases}
 (-\sqrt{2/3})^{|j-i|-k_{ij}}3^{-k_{ij}/2},& k_{ij}\text{ 为偶数},\\
 0,& k_{ij}\text{ 为奇数}.
 \end{cases}
$$

  令 $V_r=(\pi^2/2)\sum_{i,j\le r}C_{ij}$。前 $r$ 项之和的比较分布为 $\mathcal N(-V_r/2,V_r)$。当 $m\to\infty$，累计空间导数 $J$ 的每轮几何平均 $J^{1/m}$ 依概率趋于下表的值。两个常数是所有预先给定的方向串的渐近极值。

| 行走规则 | 每轮几何平均的极限 | 近似值 |
|---|---|---|
| 始终同向，沿 $\dot X=\pm\lvert U\rvert$ | $\exp[-\pi^2(5-2\sqrt6)/4]$ | 0.7794 |
| 每次穿零都换向，沿 $\dot X=\pm U$ | $\exp[-\pi^2/2]$ | 0.0072 |

- **定理 B、C（第 5 至 11、30 至 33 页）**　一般局部解列若在相邻两轮上一致逼近对应的纯时间抛物线直至实际两端，三张横截零点图局部一致趋于对应端点且各端满足第 49 稿的混合积分条件，令时长比为 $q$。从共同图沿同一原时间方向分别走到前图和后图。按第 6 页的截断与局部中心化顺序，对两族的协方差、方差分别求和后得到相关系数

$$
                     \frac{\sqrt q+1/\sqrt q}{2\sqrt2}.
$$

  两轮同向复合映射的导数与一的平均绝对偏差按两族相加，当 $q=3\pm2\sqrt2$ 时趋零，内部比值时下极限严格为正。这一判据无需高斯假设。下一步优先研究同一初值对两种路径伸缩的限制。尚未证明一般初值能产生这类放大极限。

### 穿零前后的振荡传递与曲率比

[第 49 稿](wave_1d_zero_scattering.pdf)考察固定开矩形中的一列光滑解 $U_n$。假设零集是一张图 $t=\gamma_n(x)$，图上 $v_n=U_{n,t}>0$，且 $U_n$ 局部一致趋于纯时间函数，在 $t=0$ 取零，在两侧满足 $\varepsilon U_n(x,\varepsilon t)\to y_\varepsilon(t)>0$，其中 $t>0,\ \varepsilon=\pm1$。

以 $a_n(x)=\int_{x_*}^x v_n(\xi)\,\mathrm d\xi$ 标记起点。在每侧令 $u(x,t)=\varepsilon U_n(x,\varepsilon t)$。从标签 $a<b$ 出发，沿速度 $u,-u$ 相遇于 $(X,t)$。记 $s=(a+b)/2,\ r=b-a,\ P=X_a,\ Q=X_b$。在一段固定内部零点图上只取物理初距充分小的点对。假设对某个 $\rho>0$，

$$
 \liminf_n\sum_{\varepsilon=\pm1}
 \int_0^\rho\left(\int(1+4PQ)^3 |u_x(X,t)|^6\,\mathrm ds\right)^{1/2}\mathrm dr<\infty .
$$

- **定理 A（第 1 至 10、16 至 20 页）**　两侧均以 $C^2$ 延至端点，$y_+'(0+)=y_-'(0+)=d>0$。不需要预设 $v_n$ 有统一上下界。令 $c_\pm=-y_\pm''(0+)$，则

$$
  0\le (3-2\sqrt2)c_-\le c_+\le(3+2\sqrt2)c_- .
$$

- **定理 B（第 11 至 15 页）**　把 $u_t\mp u u_x$ 减去 $d$ 并除以 $r^{1/4}$，按各自起点对齐并作同一光滑截断。先沿子列令 $n\to\infty$，再令 $r\downarrow0$，两列振荡从过去到未来的传递矩阵在 $L^2$ 意义下为

$$
 \begin{pmatrix}\mathcal H&\sqrt2\\ \sqrt2&-\mathcal H\end{pmatrix},
$$

  其中 $\mathcal H$ 为周期 Hilbert 变换。两侧均按离开零点图的方向编号。

- **等号与局部构造（第 20 至 25 页）**　相接的两段完整抛物线的时长比也在上述区间内。该比值为三分之一当且仅当一族入射振荡经 Hilbert 变换后与另一族的内积趋零。两个端点曲率比都可由局部周期光滑解达到。构造没有要求极限在整轮内为抛物线，也没有实现原题的紧支位移和零初速度。
- **同一初值的放大（第 26 至 29 页）**　第 26 页给出物理坐标中的充分条件，第 27 页用动量恒等式检测穿零附近的集中。若式 (40) 的相邻抛物线极限存在，时长比超出上述区间，则混合积分必趋于无穷。尚未由一般初值推出定理的假设。第 50 稿验证了三分之一模型的正交关系在任意长的有限轮构造中可以保持。

### 抛物线极限与特征流的伸缩

[第 48 稿](wave_1d_parabolic_limit.pdf)考察一列光滑真解在 $(-L,L)\times I$ 内局部一致趋于纯时间抛物线 $y(t)=H-c(t-t_c)^2/2>0$ 的情形，$c>0$。令 $a<b$ 为抛物线延长后的两根。固定 $t_*\in I$，从 $(\xi,t_*)$ 沿速度 $-\sigma u_n$ 行进，记 $J_n=\partial_\xi X$。取

$$
 d=\max\left\{\int_a^{t_*}y,\int_{t_*}^b y\right\}<R<L,\qquad
 \tau=\int_{t_*}^t\frac{\mathrm dv}{2\sqrt{y(v)}},\qquad
 R+\left|\int_{t_*}^t y\right|<L .
$$

- **定理 A、B（第 1 至 3、12 至 18 页）**　对起点 $|\xi|\le R$ 及方向 $\sigma=\pm1$ 均匀平均，有

$$
 \liminf_n \langle J_n^p\rangle\ge
 \exp\left(\tfrac12 c(1-d/R)(p^2-p)\tau^2\right)
 \qquad(p<0\ \text{或}\ p>1).
$$

  固定 $t\ne t_*$，特征流趋于平移，但流导数的最大值趋于无穷、最小值趋于零。第 20 页核对第 18 稿的真解达到大区间常数。第 21 页证明，对任何固定 $B>1$，向前扩张超过 $B$ 倍且向后压缩到 $1/B$ 以下的起点和方向占正比例，反向也成立。

- **定理 C（第 4 至 11 页）**　任意连续正的纯时间极限都属于 $C^2$，且两族加权方差之和为 $-2y''$。极限或者仿射，或者处处 $y''<0$。若在整条空间轴上局部收敛，极限在正值时段内实解析。
- **对同一份初值的限制（第 22 至 26 页）**　若在 $s=2/3$ 附近、$|x|<L$、$L>1/27$ 上有第 19 稿的局部一致极限

$$
 \frac{\epsilon_j}{b_j}U(x_0+b_jr_jx,T-r_js)\longrightarrow
 \tfrac32(1-s)(s-1/3),\qquad \epsilon_j=\pm1,\quad b_j>0,\quad r_j\downarrow0 ,
$$

则每轮峰顶附近固定相对时段的最大斜率时间积分趋于无穷。若另有 $0<q_-\le r_{j+1}/r_j\le q_+<1$，则

$$
  \frac{\int_0^t\|U_x(\cdot,v)\|_\infty\,\mathrm dv}
       {1+\log(T/(T-t))}\longrightarrow+\infty\qquad(t\uparrow T).
$$

尚未从一般初值推出这种极限形状，也未排除所需伸缩。第 49 稿在穿零附近给出了两族导数的传递公式。

### 沿特征线计时的多轮积分估计

[第 47 稿](wave_1d_characteristic_time.pdf)取初始非零分支 $I$ 和有限光滑时段 $[0,T)$，记 $\Omega=I\times(0,T)$、$M=|\Omega|$、$u=|U|$。从 $u(P)>0$ 的点沿两族特征分别向过去和未来出发，遇到零点或时间端点停止。以 $d_0$ 表示四个时长的最小值。若每段用 $\int\sqrt{u(P)/u(X(t),t)}\,\mathrm dt$ 计时，最小值记为 $d_{1/2}$。

- **定理 A、B（第 1 至 8 页）**　取 $F=|U_t/U|+|U_x|$，在零点处把乘积置零。全部轮次合起来有

$$
  \frac1M\iint_\Omega(d_0F)^{4+2\sqrt2}\,\mathrm dx\,\mathrm dt\le C .
$$

- **定理 C（第 9 至 15 页）**　有 $|\{d_{1/2}F>L\}|\le CM(1+L)e^{-L/2}$。在单族特征上，临界幂次的尾界和指数尾界都给出了达到相同阶数的局部正解。两族合用时可以直接对临界次幂积分。局部最优性例子没有实现零初速度下的无限次穿零。
- **定理 D（第 16 至 19 页）**　固定一个初始非零点，在每轮完整特征四边形中，取 $G_j=\{u>H_j e^{-1/8}\}$，其中 $H_j$ 为四边形内的峰值。记

$$
 K_j=\frac1M\iint_{G_j}\left(\frac M{u d_0^2}\right)^{\sqrt2}\,\mathrm dx\,\mathrm dt .
$$

结合第 46 稿的峰顶下界，得 $\sum_jK_j^{-(1+\sqrt2)}\le C_1$。若有限时间内有无限轮，则 $K_j\to\infty$。若每个固定初始非零点都有 $\sum_jK_j<\infty$，则解能延拓过 $T$，反之亦然。第 18 页还给出用 $d_{1/2}$ 的对数平方判据。

[第 20 至 26 页](wave_1d_characteristic_time.pdf#page=20)考察峰顶面积很小的情形，证明无零点矩形内部归一化的 $u^{3/2}$ 满足 $Cr\log(e/r)$ 连续模。若每轮形状相似而时空面积缩小，级数条件仍可能自动满足。下一步需要比较相邻穿零图上的数据。

### 穿零图间的峰值比较与峰顶积分

[第 46 稿](wave_1d_peak_flux.pdf)把相邻两次穿零之间称为一轮。取 $u=|U|$，只在 $u>0$ 处记 $w=u_x,\ z=u_t/u$，令 $\mathrm d\mu=w^2\,\mathrm dx\,\mathrm dt/u$。

- **定理 A（第 2 至 9、17 页）**　以同一穿零点为终点，从初始直线沿所有 $|X'|\le u$ 的路径前进。令 $L$ 为各路径在同一轮看到的峰值对数的振荡，$S$ 为该轮反向特征区域中 $z^2<w^2$ 部分的 $\mu$ 测度。若 $S\le1/4$，则 $L^2\le S$。逐轮相加还能比较相邻峰值比。不同路径共同经历的下降仍可能很大。
- **定理 B、C（第 10 至 18 页）**　对同一中心两次相邻穿零间的特征四边形，记 $H=\max u$。在 $u>H e^{-h}$ 内，分别记 $z^2<w^2$ 和 $w^2\le z^2\le(1+\lambda)w^2$ 两块的 $\mu$ 测度为 $S(h),J(h,\lambda)$。每轮都有

$$
S(h)+\lambda J(h,\lambda)\ge10^{-4}\lambda h^2,\qquad
0<h\le\lambda/8,\quad 0<\lambda\le1.
$$

固定 $\lambda$ 时平方幂次最优。解已在 $[0,T)$ 光滑时，能延拓过有限的 $T$ 当且仅当对每个固定初始非零点，$T$ 以前的完整轮次上左边的和有限。参数可逐轮缩小，只需 $\sum_j\lambda_j h_j^2=\infty$。例如可取 $\lambda_j=(j\log(ej))^{-1/3},\ h_j=\lambda_j/8$。

- **定理 D（第 19 至 20 页）**　若一组 $N$ 轮中 $z^2<w^2$ 部分的 $\mu$ 测度总和为 $o(N)$，则在 $z^2\ge w^2$ 一侧，同时靠近峰顶和等号的加权积分平均值必须趋于无穷。式 (27) 给出定量下界。
- **定理 E（第 21 至 24 页）**　记单轮时长为 $\Delta$，令 $D_*=\Delta\sqrt{H/u}\,\big||z|-|w|\big|$。整个四边形内有 $\mu\{D_*\le\delta\}\le4\delta+\delta^2$。从定理 B 的积分中删去 $D_*\le10^{-5}\lambda h^2$ 的部分，仍保留至少一半的下界。峰顶附近对 $D_*^{-p}$ 的积分在 $0<p<1$ 时一致有界，$p=1$ 已有发散例子。

[第 25 页](wave_1d_peak_flux.pdf#page=25)说明下一步为何优先考虑光滑延拓。仍缺少同一初值在有限时间内对这些峰顶积分的累计上界。

### 单侧特征线往返与振幅放大

[第 45 稿](wave_1d_excursions.pdf)把第 43 稿的路径判据限制在中心的一侧。固定 $f(x_0)\ne0$，取相邻穿零间隔 $[a,b]$，只看右侧。从中心时刻 $p$ 出发沿正速度特征，换向一次回到中心时刻 $q$，记最远横距为 $X(p,q)$。在 $a<p<q<b$ 上，沿这次往返的 $\partial_x|U|$ 积分为

$$
 I(p,q)=\log\frac{-4X_p(p,q)X_q(p,q)}{|U(x_0,p)U(x_0,q)|}.
$$

分母所需的中心绝对值可以从 $2X(p,q)/(q-p)$ 的对角极限得到。记 $G=\sup |I(p,q)|$。在内部不交的子区间 $[p_i,q_i]$ 各取一个分点 $m_i$，将 $|I(p_i,q_i)-I(p_i,m_i)-I(m_i,q_i)|$ 相加，对所有有限选取求上确界，记为 $\delta$。

- **定理 A、C（第 3、12 至 16、22 页）**。设 $A$ 为该轮中心峰值，$H$ 为特征四边形内的最大绝对值，则 $\delta(1+\min\{G,\log(H/A)\})\ge c>0$。左侧单独使用也成立。已在 $[0,T)$ 光滑的解能延拓过有限的 $T$，当且仅当每个固定初始非零点在 $T$ 以前的完整轮次上有 $\sum_j\delta_j<\infty$ 且 $\sup_j G_j<\infty$。
- **定理 B（第 17 至 21 页）**。在振幅放大的一侧，选定对数空间与时间区域，给出排除归一化时间导数平方集中的估计。两侧比较量都小时，归一化位移与时间导数在平方平均意义下分别接近一条时间直线及其斜率。所选区域未必覆盖整轮。
- **同一份初值（第 23 至 27 页）**。若有限时间内有无限轮且累计比较量有限，在每个充分晚的 $N\le j<2N$ 的块中，至少一半的振幅比 $H_j/A_j$ 达到 $\exp(cN/s_N)$，其中 $N=2^k$，$s_N$ 是这一块的 $\delta_j$ 之和。第 44 稿的周期例子满足 $H/A\sim e^{M/2}$，两侧的 $\delta_\pm$ 均与 $\sqrt h$ 同阶。

**下一步优先研究光滑延拓。** 尝试从固定初值控制累计比较量，并用第 23 页的穿零速度积分或第 24 页的分块估计限制振幅放大。尚未对一般初值证明所需上界。

### 周期解与单轮路径积分差

[第 44 稿](wave_1d_periodic.pdf)给出第 43 稿单轮下界的限制。记 $D$ 为一轮中始末都在中心的所有允许路径上带符号斜率积分的上确界减下确界，$M$ 为中心原函数的振荡。**仅凭这一轮及邻域中的光滑性与方程，不能给出 $D$ 的统一正下界。** 本稿构造局部光滑周期解，使 $M\to\infty$ 且 $D\asymp M^{-1/5}$。因此局部估计 $D\ge c_\theta/(1+M)^\theta$ 的最优指数在 $[1/5,1]$ 之间。

- **定理 A（第 2、15 至 18 页）**。对任意预定的 $N$ 和充分小的 $h>0$，有非负光滑紧支初值，使第 16 稿的逐段解在中心附近恰于 $t_j=2j-1$ 穿零，覆盖至 $1+4N$ 稍后。在这 $2N$ 个完整间隔里，$D_j\asymp\sqrt h$，$M_j\asymp Nh^{-5/2}$。任一允许路径从中心时刻一出发，每相邻两轮的带符号积分绝对值至多为 $C\sqrt h$，终点可以自由选择。轮内的部分积分仍然可以很大。
- **第 3 至 14 页**。取 $r=B^{-1}\log x$，$s=(r+L/2)/B$ 和 $U=BxY(s,t)$，以 $s$ 为演化变量求解 $Y^2(B^{-2}Y_{ss}+Y_s)=Y_{tt}$。在时间零处偶反射、时刻一处奇反射，取得零初速度和水平穿零图。带权能量估计保证去掉正则化后仍得到光滑解。
- **第 19 至 21 页**。构造区间内初值及斜率可以极接近斜率很大的仿射函数。在零时刻附近，$Y$ 一致趋于 $1-|t|$，但 $Y_t^2\,\mathrm dt$ 弱收敛到 $\mathrm dt+\delta_0$。集中的平方项抵消折点处的跳跃。

**全空间问题仍未判定。** 截断初值后指定区域内的实现已证明。若有某份初值在时限以内先在远处失去光滑性，就得到原题反例。若全都光滑越过时限，单轮积分差的统一正下界在全空间解的光滑时段内也不成立。下一步优先保留轮内部分积分，研究固定初值能否限制第 21 页的集中现象。

### 沿路径的斜率积分与穿零次数

[第 43 稿](wave_1d_paths.pdf)把第 8 稿的路径判据从收敛放宽到有界。设一维解在 $[0,T)$ 光滑，$T<\infty$。沿 $X'=\pm|U(X,t)|$ 前进，允许在任一紧时间段内有限次换向。**解能光滑延拓过 $T$，当且仅当对每一条这样的路径都有**

$$
\sup_{0\le t<T}\left|\int_0^t U_x(X(s),s)\,\mathrm ds\right|<\infty .
$$

界允许依赖路径。固定 $f(x_0)\ne0$，取同一点相邻的穿零时刻 $a<b$。记 $M$ 为中心斜率原函数在 $[a,b]$ 上的振荡，$D$ 为所有从 $(x_0,a)$ 到 $(x_0,b)$ 的路径的斜率积分之差的上确界。

- **定理 A、B（第 2 至 19 页）**。有绝对常数 $c>0$ 使 $(1+M)D\ge c$。各轮都回到同一点，积分差可以累加。若有 $N$ 个完整间隔，则有一条路径的最大部分积分绝对值至少为 $c'\sqrt N$。有限时间内若有无限次穿零，可以让同一条路径对全部 $N$ 达到此量级的下界。一般情形的最优量级待定。
- **第 20 至 23 页**。若初值关于该点对称，则可选一条路径，每轮都得到大于某个正常数的正增量。可分离模型中每轮回到中心的最大增量恰为 $\pi^2/8$。第 22 页给出用两个标量输运不等式检验延拓的形式。
- **定理 C、D 及补充（第 24 至 32 页）**。设 $f_n\to f$ 于 $C^1$，$C^{1,\alpha}$ 一致有界，$\alpha>0$。在 $T<T_{\max}(f)$ 上，沿全部新解允许路径的斜率差在时间 $L^p$ 中一致趋零，条件是 $1\le p<\infty$ 且 $p(1/2-2\alpha)<1$。若 $0<\alpha<1/4$，等号处有一致弱型界。即使 $f_n\to f$ 于 $C^{1,\alpha}$，固定一次穿零的时刻和速度，中心竖线上的临界强型积分仍可无界。

**下一步优先尝试证明光滑性。** 第 33 页给出一个足够的目标。若在每个固定非零初值点，同终点两条路径的累计积分差有界，且各轮中心原函数振荡满足 $M_j=O(j\log(2+j))$，则由式 (44) 排除有限累积。尚未证明这两个估计。

### 窄脉冲与穿零时刻的可调范围

[第 42 稿](wave_1d_pulse.pdf)给出保持此前中心历史时，第 $j$ 次穿零最多能提前多少。设 $f(0)>0$，$t_j=\gamma_j(0)$，$T<t_j$，$s=t_j-T$。使用第 16 稿的逐段解，允许其他位置先出现奇性。

**定理 C、D（第 26 至 33 页）**。保持 $0\le t\le T$ 的 $U(0,t)$ 与 $U_x(0,t)$，恰好等价于保持从 $(0,T)$ 反推的整个初始特征区间上的初值。若新旧初值均为偶函数，只需保持中心函数值。再固定本次穿零的速度，要求初值改动的 $C^p$ 范数至多为 $\varepsilon$，$p\ge j+1$，则提前量和推迟量的上确界均为

$$
(K^{\rm past}_{j,p}+o(1))\,\varepsilon s^{2p-1/2}\qquad(s\downarrow0).
$$

系数见式 (39)。取第 40 稿嵌套构造所用的 $p=j+1$，指数为 $2j+3/2$。第 34 页给出时限和初值余量的比较。第 38 页推得在式 (50) 的条件下，若每轮都要削去剩余时间的固定比例，速度必须满足带 $(j!)^{-2}$ 因子的上界。**每次先固定编号再取极限，尚未取得整列穿零的统一估计。**

- 第 3 至 18 页对真实非线性解作局部比较。若只在右侧特征落点 $a$ 之前的 $(a-\delta,a)$ 内作光滑紧支改动，最优提前量为 $(K_{j,p}+o(1))\varepsilon\delta^{p-1/4}$。初值无需更高阶范数的统一界。
- 第 19 至 25 页把这一单侧系数化为一个幂函数的最佳积分逼近。固定速度与速度自由两种条件下，最优系数之比渐近于 $1/(4p)$。第 25 页的表用有理区间复算。
- 第 35 至 37 页证明，在 $C^{1,1/4}$ 中任意小的光滑改动可以固定此前的中心历史、本次时刻和速度，同时把 $\gamma'_j(0)$ 改成任意实数。第 39 页建议优先研究多轮特征伸缩，同时保留能影响多个后续间隔的反例构造。

### 单侧扰动与逐次穿零的响应

[第 41 稿](wave_1d_response.pdf)证明，**对任意光滑紧支初值，都能保留原点附近此前一段完整的解，在局部独立调节下一次穿零的时刻、速度及其有限阶空间导数**。需有 $f(0)\ne0$，负值时可先变号。使用第 16 稿的逐段解，其他位置可能先出现奇性。

- 取 $f(0)>0$，记 $t_j=\gamma_j(0)$，从 $(0,t_j)$ 沿 $\dot X=-|U|$ 向过去走到初始线，落点记为 $a_j$。给定 $0\le T<t_j$，扰动可支撑在 $a_j$ 的任意充分短的左邻域内，且在原点附近直至 $T$ 保持原解。若用 $a_j$ 的小双侧邻域，即使只增加初始位移也能让 $t_j$ 提前或推迟，并保持速度不变。定理 A、D 见第 2、27 页。
- 第 3 至 21 页证明穿零响应公式。令 $\delta_h$ 表示沿初值方向 $h$ 的微分，$h=\chi(x)e^{\lambda(x-a_j)}$，截断 $\chi$ 在 $a_j$ 附近为一。固定 $j$ 后，时刻图和速度图的第 $k$ 阶空间导数的响应分别与 $\lambda^{k+1/4}$ 和 $\lambda^{k+3/4}$ 同阶。第 22 至 24 页用有限差分和不同尺度实现局部控制。第 25 页证明相应临界 Hölder 范数下的局部 Lipschitz 控制失败。
- 第 26 页消去曲线伸缩和速度因子，得到

$$
\lim_{\lambda\to\infty}\frac{-\delta_h(v_j(0)\gamma'_j(0))\,\delta_h v_j(0)}{\lambda^2 f(a_j)}
=\frac{2^{j-1}}{2\sqrt2}.
$$

- 第 28 页把单侧调节用于第 40 稿的嵌套初值。若末步球的内点使下一次穿零恰好在时刻一，且两侧特征起点在 $(-1,1)$ 内，则可以再延长一步。每个长度 $m$ 都有这样的例子，同一末步球内可以既有能早于时限再穿零一次的初值，又有不能继续的子邻域。第 29 页能无限次作非负小改动，在每一步都比前一份初值的同编号时刻提前，所得初值列光滑收敛。
- 第 30 至 33 页给出可分离方向的双参数极限。穿零次数随尺度增加时，实际响应与固定轮数主项之比可以趋于零。第 34 页提出下一步优先估计在同一初值邻域内能提前多少。**目前仍未将全部时刻控制在一个有限时限内。**

### 穿零时刻的有限认证

[第 40 稿](wave_1d_certificate.pdf)给出从初值和近似解严格验证前 $m$ 次穿零的方法。**不能再延长的序列可以任意长**。一类可以延长的情形见第 41 稿第 28 页。

- 第 2 至 11 页把比较截在每条竖线的第 $m$ 次穿零，给出初值至 $m+1$ 阶、方程残差及其时间导数至空间 $m$ 阶的误差条件。每跨过一张图，少控制一阶空间导数。
- 第 12 至 15 页用窗内时间导数、窗外函数值和侧边速度保证每个时间窗对应正确的穿零编号。任意严格分开且依次包含前 $m$ 次穿零的开窗都有这样的认证材料。这里的穿零按第 16 稿逐段解定义，允许其他位置先发生奇性。
- 第 16 至 18 页的定理 D 把一维反例的存在性化为无限序列的存在性。第 $m$ 步对整个闭 $C^{m+2}$ 初值邻域认证前 $m$ 次中心穿零早于一。初值邻域与已有时间窗逐步严格嵌套，半径及窗长至多为 $2^{-m}$。所有结论传给同一个光滑紧支初值。
- 第 19 至 23 页证明，对每个 $N\ge1$ 都有通过 $N$ 步却不能再添一步的序列。记 $x(z)=\int_0^z e^{-s^2/2}\,\mathrm ds$，$Q(x(z))=e^{-z^2/2}$，$b=2N\tau$，其中 $\tau$ 为 $Y''=-Y^3,\ (Y,Y')(0)=(1,0)$ 的首个正零点。若在 $|x|\le x(5N)/b$ 上 $\|f-Q(b\,\cdot)\|_{C^{N+2}}\le 2^{-3300N^2}$，则

$$
\left|\gamma_i(0)-\frac{2i-1}{2N}\right|<\frac{2^{-100N^2}}{b}\quad(1\le i\le N),\qquad
\gamma_{N+1}(0)>1 .
$$

- 第 24、25 页限定初值支集在 $[-1/2,1/2]$ 内，固定中心正下界和各阶导数上界。定理 F 证明全类满足 $\Theta(0)>1$ 当且仅当某一层有理网格的所有容许表都有有限排除证明。要推出整体光滑性，仍需对每一组界证明有这样的层。第 26 页给出复算说明，第 27 页讨论研究方向。

### 穿零图的解析性与初值计数

[第 39 稿](wave_1d_analytic.pdf)给出只使用初始导数的穿零计数公式，并把一般光滑紧支初值的反例问题改写成一列有理数检验。该判据要求各阶段对每个固定阶有共同上界。单个阶段通过不能证明奇性。

- 第 2 至 7 页证明，若 $f$ 在包含 $x_0$ 的非零分支内部实解析，则逐次构造的解在 $0\le t<\Theta(x)$ 上联合实解析，所有穿零图和速度图在该分支解析。第 8 页排除在同一点的两个正时刻按不同时间尺度复制全部时间导数。
- 第 9 至 13 页从 $a_0=f,\ a_1=0$ 递推 $(k+2)(k+1)a_{k+2}=\sum_{i+j+l=k}a_i a_j a_l''$。对时限 $H>0$ 令

$$
p_n(z)=\frac{\sum_{k=1}^n z^k/k}{\sum_{k=1}^n 1/k},\qquad
S_n(z)=\left[\sum_{j=0}^{n^2}a_j(x_0) H^j p_n(z)^j\right]_{\deg\le n^2}.
$$

取 $S_n(i/n)$，其中 $0\le i<n$。删去绝对值不超过 $1/n$ 的项，记其余项的相邻异号次数为 $C_n$。则 $C_n\to\#\{j:\gamma_j(x_0)<H\}$。右端有限时最终准确，允许右端为无穷。计数按第 16 稿的局部解定义，可超过全空间寿命。

- 第 14 至 22 页的定理 E 回到**一般光滑初值**。令 $g=e^{-x^2/(1-x^2)}P(x)$ 于 $|x|<1$，外部补零。$P$ 在 $(1+x)/2$ 的 $d$ 次 Bernstein 基下有正有理系数 $b_i$。取 $x_0=0,H=1$。存在一维反例，当且仅当可固定正整数 $B,B_0,B_1,\ldots$，使每个 $m\ge1$ 都能选 $d,b,n$ 满足

$$
P(0)\ge 1/B,\qquad
\frac{d!}{2^k(d-k)!}\max_i|\Delta^k b_i|\le B_k\quad(0\le k\le\min(m,d)),\qquad
n\ge\max\{m,2^{\lceil(d+1)^{2/3}\rceil}\},\qquad C_n(g)\ge m .
$$

这里 $\Delta$ 是向前差分。每阶段只需选一个 $n$。证明用到在光滑极限仍可延拓时，对任意 $\sigma>1/2$，中心时间解析半径在观察时段上有 $c_\sigma(d+1)^{-\sigma}$ 的下界。第 23 页列出单次计数多计与漏计的精确例子。第 24 页给出紧支初值 $P=3$ 的非单调计数样例，并讨论研究方向。

### 周期解附近的非线性穿零加速

[第 38 稿](wave_1d_resonance.pdf)直接研究周期解附近的演化。**下一步优先检验反例机制**，固定一份初值，研究解离开小扰动区以后，改变形状的零点图能否产生可求和的穿零间隔。现有结果只保证任意预定的有限轮加速，不能推出有限时间累积。

设 $Y''=-Y^3$，$Y(0)=1$，$Y'(0)=0$，相邻零点间隔为 $P$。在第 15 稿的坐标中，沿同一个十四次 Hermite 多项式方向扰动，系数为 $a\rho^{-N}$，其中 $\rho\approx2.32204$。第 2 页给出显式非负偶紧支初值。对任意 $N\ge3$ 和统一范围内的 $a>0$，记中心过零时刻为 $T_j$，速度绝对值为 $v_j(0)$，间隔为 $d_j=T_{j+1}-T_j$，则

$$
P>d_1>\cdots>d_{N-1}>P/2,\qquad
1/\sqrt2<v_1(0)<\cdots<v_N(0),\qquad
(j-\tfrac12)P-T_j\asymp a\rho^{j-N}.
$$

- 第 7 至 10 页给出与总轮数无关的非线性余项界。第 12 至 14 页按第 16 稿的逐次构造，证明中心附近光滑存在至 $NP$。显式截断的全空间寿命尚无这一保证。对每个固定 $N$，可进一步缩小 $a$ 并另作外侧拼接，使全空间解存在至 $NP$。
- 第 11 页的缩放不变量 $I_j=\gamma_j''(0)v_j(0)^{5/4}/(-v_j''(0))^{3/4}$ 满足 $I_{j+1}>2I_j>0$，排除了逐轮精确缩放复制这些解段。
- 第 15 至 19 页构造向过去趋于周期解的非线性解族及局部返回函数 $\Phi$。对上述紧支初值，$\Delta_j=P-d_j$ 满足 $|\Delta_{j+1}-\Phi(\Delta_j)|\le C\Delta_j\rho^{-j/2}$，其中 $\Phi(0)=0,\ \Phi'(0)=\rho$。乘子描述间隔偏差的增长。
- 第 20 页说明初值的共同极限缺少光滑性。第 21 页讨论固定初值离开小扰动区后的检验。

### 移动平均的零点与方差判据

[第 37 稿](wave_1d_mean_zero.pdf)第 17 页讨论光滑性路线，目标是分别估计同一初值下的累计方差和逐时最大方差的积分。第 16 页给出允许在不同时刻改选半径的积分公式。

固定 $f(x_0)\ne0$，以 $v_k^2$ 表示 $U_x$ 在半径 $r_k=2^{-k}R_0$ 的同心区间上的空间方差，最大区间的内部包含初值支集。令

$$
S_K=\sum_{k=0}^K\int_0^T v_k^2\,\mathrm dt,\qquad
Z_K=\int_0^T\max_{0\le k\le K}v_k^2\,\mathrm dt .
$$

- 若 $S_K=O(K^{7/4})$ 且 $Z_K=O(K^{13/8}(\log K)^{3/2})$，则中心零点不会在 $T$ 累积。用同一个平均斜率估计，第 33 稿对 $Z_K$ 给出的幂次为 $3/2$。一般的幂次关系见第 14 页。
- 第 15 页改进了每个 $1<r<\infty$ 的混合范数判据。例如取 $r=2$，只需 $\int_0^T(\sum_{k=0}^K v_k^4)^{1/2}\,\mathrm dt=O(K^{3/2}/\log K)$，此前是 $O(K^{4/3}\log K)$。
- 第 3 至 6 页在空间平均为零的位置跟踪两个一阶导数的乘积。平均斜率可能接近零时，改用第 7 至 13 页的时段比较与分组计数。上述两项判据均只需同心区间的方差。第 2 页另给允许平移小区间时的判据。

这些是条件性结论。一般初值能否给出所需的方差上界仍待判定。

### 最近空间零点与光滑延拓

[第 36 稿](wave_1d_nearest.pdf)第 16 页建议**优先证明一维整体光滑性**。先估计固定初值下的累计方差。若只能得到稍大的增长幂次，可再估计下一张零点图中比中心提早穿零的部分。反例路线的关键是随穿零次数增加，对初值的每个固定阶导数仍有一致界。

固定 $f(x_0)\ne0$，取 $B_r=[x_0-r,x_0+r]$，令 $B_{r_*}\subset\{f\ne0\}$，$B_{R_0}$ 的内部包含初值支集。以 $v_k^2$ 表示 $U_x$ 在 $B_{2^{-k}R_0}$ 上的空间方差。记 $S_K=\sum_{k=0}^K\int_0^T v_k^2\,\mathrm dt$，$D(t)$ 是 $x_0$ 到最近空间零点的距离，上限取 $r_*$。在 $0<D<r_*$ 且 $D$ 可微时令

$$
\Lambda(t)=\log_2^+\frac{r_*}{D(t)+T|D'(t)|},\qquad
\Lambda_{\downarrow}(t)=\Lambda(t)\mathbf 1_{\{D'(t)<0\}} .
$$

其余时刻两者取零。以下结论均无须相邻振幅比的下界。

- 若 $S_K=O(K^2\log K)$ 且 $\int_0^T\Lambda^{1/3}\,\mathrm dt<\infty$，则中心的时间零点不会在 $T$ 累积。只测距离时，积分中的 $\Lambda$ 也可换成较大的 $\log_2^+(r_*/D)$。
- 若 $S_K=O(K^{5/3+\alpha}\log K)$，$0<\alpha<1/3$，则只须再有 $\int_0^T\Lambda_{\downarrow}^{\alpha}\,\mathrm dt<\infty$。第 3、4 页证明距离在同一轮内先增后减，下降时几乎处处由中心下一次穿零的图决定。第 15 页给出直接在图上积分的充分条件。
- 令 $G(t)$ 为截至 $t$ 在 $B_{r_*}$ 内的零点图绝对斜率的上确界加一。若 $S_K=O(K^{7/4})$ 仍有累积，则对充分小的 $\tau>0$ 有 $\log G(T-\tau)\ge c\tau^{-12}$。第 13 页证明，在 $(0,T-\tau)$ 内至少有总长度为 $\tau$ 的时刻满足 $\Lambda_{\downarrow}\ge c'\tau^{-12}$。第 12 页给出大斜率在同一张图上重复出现的次数下界。

尚未从一般初值推出上述充分条件。

### 穿零速度与振幅下降

[第 35 稿](wave_1d_speed.pdf)第 12、13 页建议**优先证明一维整体光滑性**，先估计固定初值下的累计方差。若能在逐步保留原有穿零或采样条件的同时控制初值的各阶导数，再转向反例构造。

固定 $f(x_0)\ne0$，令 $g(t)=U(x_0,t)$，取半径 $r_k=2^{-k}R_0$ 的同心区间，使最大区间的内部包含初值支集。记 $v_k^2$ 为区间上 $U_x$ 的空间方差，$t_i$ 为 $g$ 依次穿零的时刻。定义

$$
\mathcal X(I)=\sum_{k\ge0}r_k^{1/4}\left(\int_I v_k^2\,\mathrm dt\right)^{1/2},\qquad
H_i=\sup_{t_i<t<t_{i+1}}\frac{|g(t)|}{\min(t-t_i,t_{i+1}-t)} .
$$

对任意光滑时段，得到

$$
\sum_{[t_i,t_{i+1}]\subset I}\sqrt{H_i}\le C\mathcal X(I)^2.
$$

- 第 1 至 6 页证明上述估计。由于 $H_i\ge |g'(t_i)|$，第 18 稿中速度绝对值为二的前 $N$ 次穿零要求 $\mathcal X([t_1,t_N])\ge c\sqrt{N-1}$。该下界无需指定中间的曲线。
- 第 7 至 10 页证明，若 $S_K=\sum_{k=0}^K\int_0^T v_k^2\,\mathrm dt=O(K^{7/4}\log K)$ 仍有有限时间穿零累积，令 $s_i$ 为第 $i$ 个间隔最后达到峰值 $A_i$ 的时刻，则 $(t_{i+1}-s_i)\int_{s_i}^{t_{i+1}}(UU_{xx})_+(x_0,t)\,\mathrm dt$ 与 $(1+\log(1/A_i))^{3/14}$ 的比值上极限为正无穷。
- 第 11 至 13 页证明，若 $\mathcal X([0,T))<\infty$ 仍有穿零累积，则 $g(t)=o(T-t)$，且 $(T-t)^3|U_{xx}(x_0,t)|$ 在第 $i$ 个间隔内的最大值随 $i$ 趋于无穷。文末列出五组排除累积的充分条件。对一般初值尚未证明其中任何一组必然成立。

### 穿零振幅与累计方差

[第 34 稿](wave_1d_peaks.pdf)在固定的 $f(x_0)\ne0$ 处考察 $g(t)=U(x_0,t)$。记 $v_k^2$ 为 $U_x$ 在半径 $r_k=2^{-k}R_0$ 的同心区间上的方差，最大区间的内部包含初值支集，$S_K=\sum_{k=0}^K\int_0^T v_k^2\,\mathrm dt$。设 $g$ 的相邻零点为 $t_i<t_{i+1}$，$A_i$ 是此间 $|g|$ 的峰值。

**若 $t_i$ 累积于有限时刻 $T$，并且相邻振幅比 $A_{i+1}/A_i$ 最终有正下界，则**

$$
\limsup_{\substack{K\to\infty\\K=2^j}}\frac{S_K}{K^2\log K}=+\infty.
$$

振幅无需单调。没有振幅比假设时仍可用下文第 33 稿的 $5/3$ 次幂。

- 第 2、8 至 15 页给出单个时段的估计。若时段中有四个正负交替的取值，绝对值均不小于全段最大绝对值的固定比例，则时长乘以有限个尺度上的累计方差有统一正下界。所需尺度数由时长、最大绝对值与 $R_0$ 决定。此结论不要求预先控制整个寿命上的 $S_K$。
- 第 3 至 7 页证明，局部估计可只用一个指定空间区间的平均斜率，并用各层方差控制其余区间。
- 第 16 至 18 页对后面没有更高峰值的轮次计数。若 $S_K=O(K^p\log K)$，其中 $5/3<p\le2$，仍有穿零累积，则 $\log(A_i/A_{i+1})/(1+\log(1/A_i))^{3(2-p)/7}$ 的上极限必须为正无穷。

### 外层斜率与累计方差判据

[第 33 稿](wave_1d_outer.pdf)将累计方差的幂次进一步提高到 $5/3$。固定 $f(x_0)\ne0$，令 $r_k=2^{-k}R_0$，最大区间的内部包含初值支集。记 $v_k^2$ 为 $U_x$ 在 $[x_0-r_k,x_0+r_k]$ 上的方差。若 $U(x_0,\cdot)$ 的零点累积于有限时刻 $T$，则

$$
S_K=\sum_{k=0}^K\int_0^T v_k^2\,\mathrm dt,\qquad
\limsup_{\substack{K\to\infty\\K=2^j}}\frac{S_K}{K^{5/3}\log K}=+\infty.
$$

因此，在每个可能累积的点，只要对充分大的 $k$ 证明 $\int_0^T v_k^2\,\mathrm dt=O(k^{2/3}\log k)$，就能得到光滑延拓。第 2 页用有限覆盖补足大半径的积分。这一步也适用于前两稿的逐半径条件。一般初值下仍缺少相应的上界。

- 第 3 至 8 页在内层拟合截距，在较大区间上拟合斜率。斜率接近零时，外层的归一化位移也小，方程给出更强的加速度估计。
- 第 9 至 14 页分开处理斜率靠近和离开零值的时段，并让平均核的参数随待估时段的长度改变。单侧时间平均和连续性论证给出截距导数的四次积分上界。
- 第 15、16 页证明，若 $S_K$ 至多按多项式增长且仍有穿零累积，记 $A_{K,p}=\int_0^T\|(v_k^2)_{k=0}^K\|_{\ell^p}\,\mathrm dt$，则 $\sum_{K=2^j}K^{1+2/(3p)}/A_{K,p}<\infty$，其中 $1\le p\le\infty$，略去有限个起始项。
- 第 17、18 页证明，在 $S_K=O(K^{5/3}\log^q K)$、$q>1$ 时，若有穿零累积，则零点图斜率的上确界至少按双重指数增长，并给出更高幂次下的加权积分限制。

### 移动平均与累计方差下界

[第 32 稿](wave_1d_moving.pdf)把累计方差判据的幂次从 $3/2$ 提高到 $13/8$。固定 $f(x_0)\ne0$，取 $r_k=2^{-k}R_0$，使最大区间的内部包含初值支集。记 $v_k^2$ 为 $U_x$ 在 $[x_0-r_k,x_0+r_k]$ 上的方差。若 $U(x_0,\cdot)$ 的零点累积于有限时刻 $T$，则

$$
S_K=\sum_{k=0}^K\int_0^T v_k^2\,\mathrm dt,\qquad
\limsup_{\substack{K\to\infty\\K=2^j}}\frac{S_K}{K^{13/8}\log K}=+\infty.
$$

因此，只要逐点证明 $\int_0^T v_k^2\,\mathrm dt=O(k^{5/8}\log k)$，就能排除有限时间累积。对一般初值仍缺少这样的上界。

- 第 3 至 12 页把相邻尺度的斜率投影配对，再移动平均核，使其靠近空间仿射函数的零点。核的宽度随斜率改变，斜率过零时估计仍然有效。
- 第 13 至 16 页将局部估计用于各个振幅等级。在 $S_K$ 至多按多项式增长的假设下，若穿零累积，令 $A_{K,p}=\int_0^T\|(v_k^2)_{k=0}^K\|_{\ell^p}\,\mathrm dt$，则 $\sum_{K=2^j}K^{1+5/(8p)}/A_{K,p}<\infty$，其中 $1\le p\le\infty$，略去有限个起始项。
- 第 17、18 页把零点图斜率必须至少按双重指数增长的条件放宽到 $S_K=O(K^{13/8}\log^q K)$，其中 $q>1$，并单独计算 $S_K=O(K^{5/3})$ 的情形。

### 第 31 稿后的方向研判

[方向研判与有限采样判据](20261217q1_review_31.pdf)（7 页，[TeX](20261217q1_review_31.tex)，[程序](verify_wave_1d_review31.py)）建议优先证明一维整体光滑性。一般初值下的结论仍未判定。

- 第 3 页用 $W=U_x$ 满足的方程 $W_{tt}=(U^2 W_x)_x$，把空间方差写成两族特征导数乘积、空间均值项及截断项的带符号积分。下一步检验求和后的抵消能否给出第 31 稿需要的上界。
- 第 4 至 6 页把累计方差分解到互不重叠的空间区段，给出反例存在的等价判据。每阶段以有限个位移样值检验新下界并保留此前各项，同时控制初值在越来越高阶导数范数下的改变量。等价性需要整列构造及各阶段的光滑存在条件。
- 第 7 页说明何时应转向反例构造。此前的[第 1 至 27 稿研判](20261217q1_review.pdf)保留供对照。

### 振幅分层与零点图斜率

[第 31 稿](wave_1d_levels.pdf)在固定的 $f(x_0)\ne0$ 处，取 $r_k=2^{-k}R_0$，初值支集包含在 $(x_0-R_0,x_0+R_0)$ 中。用 $v_r$ 表示 $U_x$ 在 $[x_0-r,x_0+r]$ 上的标准差。若 $U(x_0,\cdot)$ 的零点累积于有限时刻 $T$，记

$$
S_K=\sum_{k=0}^K\int_0^T v_{r_k}^2\,\mathrm dt,\qquad
Z_K=\int_0^T\max_{0\le k\le K}v_{r_k}^2\,\mathrm dt .
$$

定理 A 证明，取 $K=2^j$ 时，$S_K/(K^{3/2}\log K)$ 和 $Z_K/(K\log K)$ 的上极限均为正无穷。因此只需在每个可能累积的点排除其中一种增长，就能延拓过 $T$。

- 第 5 至 9 页从每次最后达到给定振幅的时刻出发，只等到首次减半。对连续的振幅等级按等待时间分组，限制时间窗的重叠次数。
- 第 10 至 12 页在中心没有零点的时段内证明，方差较小时两侧会出现异号，由此在相邻的一张零点图上定位大斜率。
- 令 $G(t)$ 为中心固定小邻域内截至 $t$ 的零点图最大绝对斜率加一。若 $S_K=O(K^{3/2}\log^2 K)$ 或 $Z_K=O(K\log^2 K)$，第 13 页证明所有充分小的 $\tau>0$ 都满足 $G(T-\tau)\ge\exp(\exp(c/\tau))$。这个必要条件涉及比值 $|U_x/U_t|$，大斜率也可能来自穿零速度极小。一般初值下尚未排除上述情形。

### 穿零与中心区间上的斜率方差

[第 30 稿](wave_1d_variance.pdf)固定一条竖线 $x=x_0$。用 $v_r(t)$ 表示 $U_x$ 在 $[x_0-r,x_0+r]$ 上的标准差。设 $d_j=2^{-j}T$，$J_j=[T-d_j,T-d_j/4]$，$r_k=2^{-k}R_0$，其中 $R_0$ 大到使初值支集落在对应区间的内部。若 $f(x_0)\ne0$ 且穿零时刻累积于有限的 $T$，则存在绝对常数 $c_0>0$ 使

$$
\limsup_{j\to\infty}\sup_{k\ge0}
\left\{|J_j|\int_{J_j}v_{r_k}^2\,\mathrm dt+
(1+k)\left(\int_{J_j}v_{r_k}\,\mathrm dt\right)^2\right\}\ge c_0.
$$

每个半径分别对时间积分，最后再取上确界。若所有 $f(x_0)\ne0$ 的点上该上极限均小于 $c_0$，解就能光滑延拓过 $T$。

- 第 2 至 9 页给出更精确的估计。每个时间窗先用位移选出一个半径，只计算该半径的斜率方差，即可估计中心轨迹与时间仿射函数的相对误差。相邻时间窗的递推允许两次穿零间隔相差很大。
- 第 10 至 13 页给出穿零次数上界及用实际中心振幅替换空间对数权重的判据。
- 第 14 至 16 页证明，若穿零仍在 $T$ 前累积，且 $H_j=\sup_{k\ge0}|J_j|\int_{J_j}v_{r_k}^2\,\mathrm dt\to0$，则沿一列窗口存在 $0<a_j<c_j\to0$ 且 $c_j/a_j\to\infty$。除去比例趋于零的时刻，对所有 $a_j\le r\le c_j$ 同时有 $U(x_0+r,t)U(x_0-r,t)<0$。一般初值下还需处理方差集中或上述两侧异号的情形。

### 时间可积的 Osgood 判据

[第 29 稿](wave_1d_endpoint.pdf)证明，若在每点的固定邻域中，对几乎所有充分晚的时刻和充分近的任意两点有

$$
|U(x,t)-U(y,t)|\le k(t)\omega(|x-y|),\qquad
\int^T k(t)\,\mathrm dt<\infty,\qquad
\int_{0+}\frac{\mathrm dr}{\omega(r)}=\infty ,
$$

则能光滑延拓过有限时刻 $T$。这里 $k\ge0$，$\omega$ 连续非降，在正尺度上为正且 $\omega(0)=0$。例如 $\omega(r)=rL(r)\log(\mathrm e L(r))$，$L(r)=\log(\mathrm e/r)$。第 24 稿在一般 Osgood 模下使用的 $L\log L$ 时间条件可减弱到 $L^1$。

设 $I_t$ 是奇点的实际反向特征区间，$F(t)=\int_b^t\max_{I_s}|U_x|\,\mathrm ds$，$A_t(r)$ 为区间中横距至多 $r$ 的位移振荡。第 3 至 17 页按累计斜率分段，证明斜率的 $1/12$ 阶空间 Hölder 半范数至多为 $C\exp(CF(t))$。第 18 至 21 页由此得到

$$
\liminf_{r\downarrow0}\frac{\int_b^T A_t(r)\,\mathrm dt}{r\log(1/r)}>0,\qquad
\liminf_{p\to\infty}\frac1p\int_b^T\|U_x(\cdot,t)\|_{L^{p,\infty}(I_t)}\,\mathrm dt>0 .
$$

第一项将第 25 稿的平方根对数改进为对数。第二项表明，在任一趋于无穷的空间指数序列上证明相应的弱范数时间积分为 $o(p)$，就能排除该处的奇性。一般固定初值下仍缺少这样的上界。

### 穿零前后的特征通量比较

[阶段研判](20261217q1_review.pdf)（7 页，[TeX](20261217q1_review.tex)）回顾第 1 至 27 稿，比较反例构造与整体光滑性两条路线。

[第 28 稿](wave_1d_transfer.pdf)在第 $j$ 张零点图上选取同一段底弧，使过去和未来两侧的归一化通量都与穿零间隔的倒数同阶。首次穿零只取未来侧。第 14 页给出单步等待时间的临界平方和条件。

令 $N=2^k$。按第 16 页的区域和轮次分别计算振幅上升侧与下降侧的积分 $E_N^\pm$，被积函数为 $|U_x|^6/|U_t|$。每组任选一侧，都有

$$
E_N^\pm \ge cN^4/(t_{2N}-t_N)^3.
$$

若所选一侧的积分对充分大的 $k$ 满足 $E_N\le C_fN^4\log^3(2+N)$，则各组时间差之和发散，解整体光滑。一般固定初值下的这个上界仍待证明。

### 由特征线上的穿零次数估计存在时间

[第 27 稿](wave_1d_flux.pdf)沿用第 16 稿的最大存在时间公式。固定 $\sigma=\pm1$，沿从 $O=\{f\ne0\}$ 出发的特征线 $x'=-\sigma U$，在 $U\ne0$ 处令 $q_\sigma=U_t/U+\sigma U_x$。在相邻穿零的区间 $(a,b)$ 上，第 4 至 8 节给出

$$
\int_a^b\mathbf 1_I(q_\sigma)U_x^2\,\mathrm dt\longrightarrow |I|/2
\quad(b-a\to0),\qquad
\int_a^b\frac{U_x^2\,\mathrm dt}{\sqrt{q_\sigma^2+\lambda^2}}
\ge\log\left(1+\frac{1}{\lambda(b-a)}\right)-\frac9{16}.
$$

- 第一式对每个固定有界区间 $I$ 成立。若能对一个指定符号的每条特征线各找一个非退化有界区间，使相应积分在整个有限时段上有限，解就能光滑延拓。第二式对任何长度及 $\lambda>0$ 成立，对数的首项系数在所有初值间不能统一增大。
- **多轮估计。** 记 $t_j$ 为所有 $x\in O$ 中第 $j$ 次穿零的最早时刻，从一个实现 $t_{n+1}$ 的点沿 $\pm|U|$ 反推至初始直线，得区域 $\Omega_n$。令 $R_\sigma=U_t+\sigma U U_x$，$H_\sigma=U_{xt}+\sigma U U_{xx}$。固定 $\lambda>0$，取两种密度

$$
e_\sigma=\frac{U_x^2}{2\sqrt{R_\sigma^2+\lambda^2 U^2}},\qquad
E_\sigma=\frac{H_{-\sigma}^2}{2\sqrt{R_{-\sigma}^2+\lambda^2 U^2}}.
$$

将 $\partial_t e+\partial_x(\sigma Ue)$ 对上述两种密度在 $\Omega_n$ 上的积分分别记为 $s_n,g_n$。第 9 至 15 节证明

$$
T_{\max}<\infty \quad\Longrightarrow\quad
\sum_{n\ge1}\exp(-s_n/n)<\infty,\qquad
\sum_{n\ge1}\sqrt{\frac{n}{1+\max(g_n,0)}}<\infty .
$$

- **下一步。** 若能对充分大的 $n$ 证明 $s_n\le n(\log n+\log\log n+C_f)$ 或 $g_n\le C_f n^3\log^2 n$ 中任一项，就能排除有限时间累积。这里不用另估零点图的倾斜，但要控制直达初始直线的整个区域。两项上界仍待证明。
- **局部计数。** 第 17 至 19 节只选取 $q_\sigma$ 在指定范围内的部分，给出任意观察点的穿零计数公式。在有限时间内，计数误差对顶点一致有界。第 18 节还允许比值范围随轮次扩大。

### 研究判断与零点图上的新估计

[第 26 稿](wave_1d_balance.pdf)建议下一步优先证明一维整体光滑性。精确实现任意多次穿零的有限构造仍用于检验估计。这个判断针对研究路线，一维原问题的真值尚未确定。

- **反例构造的限制。** 第 19 稿定理 B 中的初值 $g_N$ 一致趋于光滑背景 $F$，而背景中心在时刻一以前不穿零。记 $\varepsilon_N=\|g_N-F\|_\infty$。第 26 稿第 2、3 节证明，对每个固定 $k\ge2$，有 $\liminf_N\varepsilon_N^{k-1}\|g_N^{(k)}\|_\infty>0$。若极限本身在观察时段内失效，这个结论不适用。
- **只用一段零点图的检验。** 令 $t_j=\min\gamma_j$，$\Delta_j=t_{j+1}-t_j$。选第 $j+1$ 次最早穿零的一个实现点，从它反推到第 $j$ 张图，记底边投影为 $J_j$，图上速度绝对值为 $v_j$。第 4 至 7 节和第 12 节证明

$$
D_j=\max_{J_j}v_j|\gamma_j'|+2\left(\int_{J_j}|(\sqrt{v_j})'|^2\,\mathrm dx\right)^{1/2},
\qquad \Delta_j D_j>10^{-6}/12 .
$$

- **分组判断。** 若最大时间有限，则 $\sum_j 1/D_j<\infty$。对任何固定 $C>0$，在 $N=2^k$ 的各组 $N\le j<2N$ 中，满足 $D_j\le Cj$ 的轮次比例之和有限。因而要证明整体光滑，只需对每份初值在无穷多个组内各找出固定正比例的轮次满足 $D_j\le C_f j$。
- **下一步。** 第 9 至 11 节把速度项化为带非负侧边通量的积分恒等式。源项在穿零两侧有局部抵消。上述分组所需的统一估计仍待证明。

### 累计斜率与时间可积的位移模

[第 25 稿](wave_1d_slope.pdf)证明一个无须预先假设连续模的估计。固定 $f(x_*)\ne0$，从竖线 $x=x_*$ 上所有 $t<v<T$ 的点反推至 $t$，将所得特征区间取并再取闭包，记为 $I_t$。令 $m(t)=\max_{I_t}|U_x(\cdot,t)|$，$F(t)=\int_b^t m(s)\,\mathrm ds$，其中 $0\le b<T$。则

$$
2+m(t)\le C_0\exp(C_2 F(t)),\qquad
x_*\text{ 在 }T\text{ 时为奇点 }\ \Longrightarrow\
F(t)\ge C_2^{-1}\log\frac1{T-t}-C .
$$

指数系数 $C_2$ 可取绝对常数。第 9 稿对斜率峰值有更强的数值估计。这里的累计下界对每个充分晚的截点都成立，因而能排除高峰出现得过于稀疏的情形。第 4 至 19 节的关键是控制斜率积分很小的一段演化，所得常数不依赖这段时间与初始时间尺度的比值。

- **各尺度分别积分。** 令 $L(r)=\log(\mathrm e/r)$，$A_s(r)$ 为 $I_s$ 内横距不超过 $r$ 的位移差绝对值的上确界。若 $x_*$ 是奇点，第 23 节证明 $\liminf_{r\downarrow0}\int_b^T A_s(r)\,\mathrm ds/(r\sqrt{L(r)})>0$。因此若 $\liminf_{p\to\infty}p^{-1/2}\int_b^T\|U_x(\cdot,s)\|_{L^p(\mathbb R)}\,\mathrm ds=0$，即可延拓。
- **共同时间系数。** 若充分小的 $r$ 上有 $A_s(r)\le K(s)\omega(r)$，$K\in L^1(b,T)$，且 $\int_{0+}\mathrm dr/(\omega(r)\sqrt{L(r)})=\infty$，则可排除该点的奇性。例如可取 $\omega(r)=r\sqrt{L(r)}\log(\mathrm e L(r))$。第 28 至 30 节给出更多时间积分条件与相应的空间模。
- **一般 Osgood 模。** 令 $\delta=T-s$，$D_T(s)=1+\log((T-b)/\delta)$。只要 $\int_b^T K(s)\log(\mathrm e+\delta D_T(s)^2 K(s))\,\mathrm ds<\infty$ 即可。若另知 $m(s)=O(1/\delta)$，只要求 $K\in L^1$ 就够了。第 27 节说明如何在每点固定邻域分别检验这些条件。

尚未从任意初值推出上述充分条件，也未找到一维反例。

### 时间积分与实际反向特征区域

[第 24 稿](wave_1d_time.pdf)把第 23 稿的统一位移模放宽为随时间变化的上界。对充分小的 $r=|x-y|>0$，若几乎所有晚时刻都满足

$$
|U(x,s)-U(y,s)|\le K(s)\omega(r),\qquad
\int_b^T K(s)\log(\mathrm e+K(s))\,\mathrm ds<\infty,\qquad
\int_{0+}\frac{\mathrm dr}{\omega(r)}=\infty,
$$

则解能光滑延拓过 $T$。这里 $K\ge0$，$\omega$ 是连续非降的连续模，正尺度上为正。可取 $\omega(r)=rL(r)\log(\mathrm e L(r))$，其中 $L(r)=\log(\mathrm e/r)$。允许各点邻域使用不同的模和时间系数。

- **每个尺度分别取时间积分。** 记 $A_s(r)$ 为同一时刻横距不超过 $r$ 的位移差绝对值的上确界。第 2、26、27 节给出一般级数判据。例如 $\|A_\cdot(r)\|_{L^2(b,T)}\le Cr L(r)\sqrt{\log(\mathrm e L(r))}$ 已足够延拓，各尺度的峰值时刻可以不同。
- **每个奇点的必要条件。** 第 3、4、28 节只在从该点反推的实际特征区域中检验上述条件，无需预设位移有界或空间等度连续。若有有限时间奇点，两种充分条件在该区域内都必须失效。
- **穿零与斜率。** 第 5 至 22 节用斜率的一次时间积分选步长，得到当前时刻的斜率与位移增量之间的估计。第 23 至 25 节处理时间系数的高峰。第 29、30 节证明，若位移模为 $K(s)r L(r)^2$ 且 $K\in L^2(b,T)$，则奇点反向区域内的最大绝对斜率不能是 $O((T-s)^{-3/2})$。

本稿仍未证明每份初值都满足延拓判据。

### 位移的 Osgood 连续模

[第 23 稿](wave_1d_displacement.pdf)给出只检查 $U$ 的延拓判据。若在 $[0,T)$ 的充分晚时刻，对充分近的任意两点一致有

$$
|U(x,t)-U(y,t)|\le C\omega(|x-y|),\qquad \int_{0+}\frac{\mathrm dr}{\omega(r)}=\infty,
$$

其中 $\omega$ 连续非降，在零处为零，在正尺度上为正，则解可光滑延拓到 $T$ 以后。允许每个空间点在自己的邻域使用不同的连续模。例如可取 $\omega(r)=rL(r)\log(\mathrm e L(r))$，其中 $L(r)=\log(\mathrm e/r)$。

- 第 2、21 节给出反例的必要条件。若最大光滑时间有限，在奇点集每个边界点的任意邻域中，位移的实际一致振荡 $\Omega(r)$ 必须满足 $\int_{0+}\mathrm dr/\Omega(r)<\infty$。
- 第 3 至 20 节证明局部定量估计。记 $M(t)$ 为收缩区间内截至 $t$ 的最大绝对斜率与 $1$ 的较大者。斜率的 $1/4$ 阶、速度的 $1/2$ 阶空间 Hölder 半范数加二后取对数，至多为 $C(1+\log M(t)+\int_b^t M(s)\,\mathrm ds)$。第 22 节据此估计穿零次数。
- 第 23 至 25 节给出空间矩与二阶差分判据。例如每点的有界邻域 $J$ 内若有 $\int_b^T\|U_{xt}(\cdot,s)\|_{L^q(J)}\,\mathrm ds\le Cq\log(\mathrm e q)$，只须检查充分大的 $q=2^j$，即可延拓。若位移模只有 $CrL(r)^\beta$，$\beta>1$，则奇点集边界附近的斜率不能是 $o((T-t)^{-\beta/(\beta-1)})$。
- 第 26 至 29 节把振荡的必要条件缩小到反向锥内。若奇点集边界点 $x_*$ 的某个邻域内位移族在空间上等度连续，则任取 $V>0$，只在 $|x-x_*|\le V(T-s)$ 内计算位移振荡，其倒数在原点附近仍可积。

尚未从一般初值推出这一位移模。以下第 21、22 稿分别从时间导数出发。

### 速度振荡与平方对数延拓判据

[第 22 稿](wave_1d_intrinsic.pdf)把第 21 稿双侧邻域内任意两点判据的对数幂次从 $3/2$ 提高到 $2$。设 $L(r)=\log(\mathrm e/r)$。若在 $[0,T)$ 的充分晚时刻，对充分近的任意两点一致有

$$
|U_t(x,t)-U_t(x',t)|\le Cr\big[L(r)\log(\mathrm e L(r))\big]^2,\qquad r=|x-x'|>0,
$$

则解可光滑延拓到 $T$ 以后。无需预设梯度增长率。更一般地，连续模 $C\omega(r)$ 满足 $\omega(0)=0$、$\omega(r)/\sqrt r$ 为正且非降、$\int_{0+}\mathrm dr/\sqrt{r\omega(r)}=\infty$ 时也可延拓。

- **第 2 至 16 节。** 在无限次穿零且速度有界的固定点，设 $A,V$ 为此后位移、速度绝对值的上确界。在以该点为中心、半径 $512 A^2/V$ 的区间内，速度的空间 $1/2$ 阶 Hölder 半范数的后续上确界至少为 $cV^{3/2}/A$。第 7 至 12 节处理空间斜率很大的情形。
- **第 17 至 23 节。** 由上述估计得到延拓判据。若只有 $Cr L(r)^\beta$ 的两点速度模，$\beta>2$，有限最大时间将迫使 $\limsup_{t\uparrow T}(T-t)^{\beta/(\beta-2)}\|U_x(\cdot,t)\|_\infty>0$。还可直接检查混合偏导数的空间积分。若对充分大的整数 $q$ 有一致界 $\|U_{xt}(\cdot,t)\|_{L^q}\le Cq^2\log^2(\mathrm e q)$，则可延拓。

第 21 稿的单侧判据保留独立价值。第 22 稿用到奇点两边的空间邻域，尚未证明任意初值都保持所需的连续模。

### 单侧估计与两处平均

[第 21 稿](wave_1d_osgood.pdf)研究一份固定初值。记 $p=U_t$、$L(r)=\log(\mathrm e/r)$。若在 $[0,T)$ 的充分晚时段有一致的空间连续模

$$
|p(x,t)-p(y,t)|\le C r \big[L(r)\log(\mathrm e L(r))\big]^{3/2},\qquad r=|x-y|\ll1,
$$

则光滑解可延拓到 $T$ 以后。无需预设 $\|U_x\|_\infty$ 的增长率。若最大时间有限，在最左侧奇点左方及最右侧奇点右方任意小的邻接区间内，都不能有这一致估计。

- **固定一个端点，第 2 至 19 节。** 只比较最左奇点与其左侧近点，$Cr L(r)\log(\mathrm e L(r))$ 的速度模就能排除累积。证明使用局部方差和 Osgood 积分。若只有 $CrL(r)^\beta$、$\beta>1$ 的界，累积将迫使 $\limsup_{t\uparrow T}(T-t)^{(\beta+1)/(\beta-1)}\|U_x(\cdot,t)\|_\infty>0$。
- **区间内任意两点，第 20 至 28 节。** 比较两个短区间的加速度平均，得到上面的 $3/2$ 次延拓判据。若只有 $CrL(r)^\beta$、$\beta>3/2$ 的速度模，而最大时间有限，梯度增长的必要幂次提高到 $(2\beta+1)/(2\beta-3)$。特别地，$\beta=2$ 时，若 $\|U_x(\cdot,t)\|_\infty=o((T-t)^{-5})$，则仍能延拓。

### 首次穿零与初值的端点稳定性

[第 20 稿](wave_1d_c1_endpoint.pdf)证明，对任意非零光滑紧支背景 $f$，初值在 $C^1$ 中收敛时，首次穿零时刻函数和图上的速度绝对值分别在初始非零集内局部强收敛于 $C^{3/4}$ 和 $C^{1/4}$。但在固定时刻比较，结论不同。

- 固定 $0<S<T_{\max}(f)$，仅取光滑存在超过 $S$ 的初值。由初值的 $C^1$ 范数到 $[0,S]$ 上时间导数的一致范数，连续依赖在 $f$ 处成立当且仅当 $S<m_1(f)$。
- 在 $S=m_1(f)$ 时，即使额外要求初值二阶导数在 $L^1$ 中收敛，也可使时间导数的误差集中在最左侧的最早穿零点。每条初始非零竖线在这段时间内至多穿零一次。

第 21 稿需要控制同一份解在整个后续演化中的速度空间模。第 20 稿给出了用初值低阶界获取这类控制的障碍。两者均未构造一份有限时间内无限次穿零的光滑初值。

## 一致斜率界下的穿零次数

[第 19 稿](wave_1d_lipschitz.pdf)证明，即使**支集固定、初值斜率一致有界、中心初值有正下界，且全空间解在整个闭时段上光滑**，穿零次数仍无统一上界。

- **定理 B，第 24、25、27 节。** 可取一列初值 $g_N$，支集为 $[-1,1]$，内部为正，每个解都光滑存在超过时刻一，中心在一以前至少穿零 $N$ 次。这些初值在每个 $C^{0,\alpha}$（$0<\alpha<1$）中收敛到同一个光滑紧支函数 $F$。在共同的观察终点，$U^{g_N}(0,1)\to0$，而 $U^F(0,1)=F(0)>0$。
- **定理 A，第 3 至 23 节。** 另一列初值可同时满足 $f_N(0)=1$、$\sup_N\|f_N'\|_\infty<\infty$，并精确实现同一列时间和速度的任意有限段。穿零间隔的比值趋于 $1/3$，速度绝对值趋于正数，支集允许改变。第 28、29 节说明初始斜率的局部分布和非线性项的极限。第 30、31 节给出末端放大后的分段抛物线极限。
- **定理 C，第 26 节。** 若 $\|f'\|_\infty\le M$ 且 $T_{\max}(f)>T$，则存在有限阈值 $\Lambda\ge19/18$。在 $MT<\Lambda$ 时穿零次数有统一上界，在 $MT>\Lambda$ 时无统一上界。等号情形归结为下确界序列是否提前达到极限，具体阈值尚未求出。

定理 A 的时间和速度与 $N$ 无关，初值依赖 $N$。其中一族初始斜率的局部均方趋于二，尽管初值局部一致趋于一。这阻碍了直接用光滑紧性取极限。

## 固定公比的精确有限段

[第 18 稿](wave_1d_cascade.pdf)给出**固定公比、任意有限次、精确命中时间和速度**的构造。预先取 $b_j=2-3^{1-j}$。对每个 $N\ge 1$，存在非负光滑紧支初值 $f_N$，支集为单个区间且内部严格为正，$f_N(0)=1$。在整条实线上的光滑解中，中心前 $N$ 次穿零严格满足

$$
T_{\max}(f_N)>b_N,\qquad U(0,b_j)=0,\qquad U_t(0,b_j)=2(-1)^j\quad(1\le j\le N).
$$

首次时刻为一，此后间隔依次为 $2/3,2/9,2/27,\ldots$。公比 $1/3$ 与 $N$ 无关。还可使 $\sup_a\int_a^{a+1}\exp(|f_N'|^2/32)\,dx\le 8$。为了保证最后一次指定穿零后全空间解仍光滑，外部截断的宽度允许依赖 $N$。

- 第 3 至 8 节用实际相位的连续性同时调节所有段。第 9 至 17 节用多组分离的频率实现方差逐段乘三的极限模型。
- 第 18 至 28 节证明平均时间、速度和相位积分的局部可调性。第 29 至 32 节从平均方程回到原方程并完成紧支截断。
- 第 33 至 36 节研究极限。一列全空间解经同步缩放后可在闭时段 $[0,2]$ 上局部一致逼近一条无限次穿零的分段抛物线。极限曲线不满足原方程。相应初始斜率的局部分布可以趋于方差为二的正态分布。

**仍缺少一份固定的初值实现有限时间内的无限次穿零。** 这里每次先固定 $N$，再选择频率及初值。第 16 稿要求的每一固定阶导数一致有界条件尚未实现。

## 高频失稳与两次穿零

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

先读[一百零七页总览](wave.pdf)。[合编篇稿](20261217q1.tex) 使用单个 problemnote 环境，[独立编译入口](wave.tex) 载入该篇稿。各专题保留自己的公式编号。

## 阅读顺序

初读可按下表选择一条路线。下方保留 102 稿的完整清单，含源文件与精确核验程序。

| 想了解的问题 | 建议阅读 |
| --- | --- |
| 为什么维数成为分界 | [第 1 稿](wave_counterexample.pdf)给出高维反例，末节说明同类一维匹配的障碍。 |
| 一维原题究竟等价于什么 | 从[第 6 稿](wave_1d_finite_crossings.pdf)读到[第 16 稿第 23 至 24 节](wave_1d_return.pdf)，再读[第 52 稿后研判第 5 至 10 页](20261217q1_review_52.pdf)。 |
| 任意多次为何还不能推出无限次 | 对照[第 18 稿](wave_1d_cascade.pdf)、[第 19 稿](wave_1d_lipschitz.pdf)和[第 26 稿](wave_1d_balance.pdf)，稳定性见[第 12 稿](wave_1d_transmission.pdf)与[第 20 稿](wave_1d_c1_endpoint.pdf)。 |
| 如何尝试构造同一份初值 | [第 38 稿](wave_1d_resonance.pdf)讨论失稳，[第 39 稿](wave_1d_analytic.pdf)、[第 40 稿](wave_1d_certificate.pdf)给出有限检验，[第 41 稿](wave_1d_response.pdf)、[第 42 稿](wave_1d_pulse.pdf)估计扰动代价。 |
| 已有哪些延拓充分条件 | 连续模见[第 29 稿](wave_1d_endpoint.pdf)，累计方差见[第 33 稿](wave_1d_outer.pdf)、[第 34 稿](wave_1d_peaks.pdf)，移动平均见[第 37 稿](wave_1d_mean_zero.pdf)。 |
| 如何从单段发展到多轮 | [第 8 稿](wave_1d_flow.pdf)的带符号伸缩，[第 43 稿](wave_1d_paths.pdf)的可换向路径，[第 44 稿](wave_1d_periodic.pdf)的周期障碍与[第 47 稿](wave_1d_characteristic_time.pdf)的时间权重。 |
| 第 48 至 52 稿的假设和范围 | [第 48 稿](wave_1d_parabolic_limit.pdf)、[第 49 稿](wave_1d_zero_scattering.pdf)研究放大极限，[第 50 稿](wave_1d_ray_products.pdf)比较多轮相关性，[第 51 稿](wave_1d_ray_oscillation.pdf)、[第 52 稿](wave_1d_return_pairs.pdf)处理射线与往返乘积。 |
| 时间势与扰动稳定性 | [第 53 稿](wave_1d_time_potential.pdf)检验第 52 稿后研判的全时段量，给出分段求和上界的目标和反例方向的有限区间检验。 |
| 直接估计同一条线的多轮穿零 | [第 54 稿](wave_1d_positive_potential.pdf)整段重新计时，得到只涉及流导数与一阶空间导数的计数上界。 |
| 直接构造无限次穿零 | [第 55 稿](wave_1d_shrinking_domain.pdf)给出曲线穿零的局部解，说明晚期反向特征在哪里离开已知区域。 |
| 如何接近高斯剖面的空间端点 | [第 56 稿](wave_1d_phase_correction.pdf)显式求解一次修正，在另一组数据上把侧边距离缩小到每轮空间尺度的变化量级。 |
| 如何越过高斯参考端点 | [第 57 稿](wave_1d_edge_extension.pdf)保留同一个解的穿零数据，在物理坐标中得到端点内外的放大极限。 |
| 如何沿真正的入射特征延拓 | [第 58 稿](wave_1d_incoming_strip.pdf)证明非零闭时段上的斜率公式和两条射线之间的二阶导数下界。 |
| 穿零时两条特征如何分开 | [第 59 稿](wave_1d_edge_crossing.pdf)计算穿零极限、有符号特征的通过公式和依赖边界的实际走向。 |
| 固定时刻出发的入射特征能追溯多远 | [第 60 稿](wave_1d_turning_scale.pdf)得到转折尺度上方的位置、斜率与两射线间距的渐近公式。 |
| 从零点发出的射线与固定时刻的入射线怎样相遇 | [第 61 稿](wave_1d_turning_meeting.pdf)证明正值相遇，给出两种间距以及转折极限的斜率渐近。 |
| 保持原入射线方向向过去还能走多远 | [第 62 稿](wave_1d_past_ray.pdf)给出随轮数增长的穿零图标号范围及原线上的相对时间差，新段上仍为正。 |
| 目前的反例构造还缺哪两处衔接 | [第 63 稿](wave_1d_ray_matching.pdf)计算两条射线的压缩差异，分析自身零点与相邻轮次的特征次序。 |
| 原入射线自身在哪里穿零 | [第 64 稿](wave_1d_ray_zero.pdf)第 1、32、33 页给出相对实际交点的时间、位置和穿零速度。 |
| 穿零后物理边界怎样接到前一轮 | [第 65 稿](wave_1d_lobe_bridge.pdf)第 10 页给出标号图，第 14 至 17 页给出外侧位置、通过时刻与导数。 |
| 越过前一轮交点以后能解到哪里 | [第 66 稿](wave_1d_outer_extension.pdf)第 15 至 18 页给出实际交点、累计下降量及标号图。 |
| 反例构造能否靠放大初始尺度取得光滑极限 | [第 67 稿](wave_1d_central_trace.pdf)第 4 至 13 页证明中心数据的唯一性、初始导数下界与固定参数时的区间嵌套。 |
| 穿零附近的导数变化能否传到原物理边界 | [第 68 稿](wave_1d_lobe_derivatives.pdf)第 5 至 8 页计算变号位置，第 9 至 15 页给出两轮之间的增长段和累计下降量。 |
| 怎样沿原边界越过旧交点 | [第 69 稿](wave_1d_outer_inverse.pdf)第 3、4 页用空间反函数，第 5 至 20 页从共同竖线求出新入边，第 21 至 25 页解出新增区域并给出交点次序。 |
| 下方零点图能延多远 | [第 70 稿](wave_1d_zero_graph.pdf)第 3 至 12 页求交点以后的数据，第 13 至 19 页解到固定幂长度，第 20 至 27 页接回原边界并确定新发射零点的时间方向。 |
| 如何比较两条实际边界 | [第 70 稿后研判](20261217q1_review_70.pdf)第 3 至 7 页给出速度积分与所需的放大，第 13 至 16 页讨论固定图号的限制和两层的偏差。 |
| 两层中哪一层偏离高斯公式 | [第 71 稿](wave_1d_two_layers.pdf)第 3 至 5 页计算上图积分，第 6 至 12 页求交点下界，第 13 至 18 页比较两层与同层内不同射线。 |
| 不要求相邻峰值可比的延拓判据 | [第 72 稿](wave_1d_crossing_cost.pdf)第 8 至 11 页给出累计斜率条件，第 12、13 页检验两个候选中心运动，第 14 页给出穿零后的分布判据。 |
| 累计上界可否由共同斜率界得到 | [第 73 稿](wave_1d_superlevels.pdf)第 2、3 页给出有限层上界，第 4 至 10 页缩小检验范围，第 11 页说明常数还须依赖更多初值信息。 |
| 高阶正则性能控制哪些区域 | [第 74 稿](wave_1d_curvature.pdf)第 2 至 7 页消去跨零跳跃并定量定位例外区间，第 8、9 页给出分层增长判据，第 10 至 13 页检验高阶能量与已有构造。 |
| 固定二阶初值能否处理任意有限层 | [第 75 稿](wave_1d_h2_layers.pdf)第 2 至 11 页给出正值区与穿零估计，第 12 至 16 页逐层推得共同曲率界和零点图正则性，第 17 页说明二阶导数的一次积分不够。 |
| 有限层常数随穿零次数怎样增长 | [第 76 稿](wave_1d_layer_bounds.pdf)第 2 至 11 页定量控制正值区，第 12 至 18 页由出射等振幅图得到 $4n+1$ 次指数迭代的上界。 |
| 如何减少指数迭代次数 | [第 77 稿](wave_1d_low_amplitude.pdf)第 2 至 9 页得正值区单指数界，第 10 至 13 页改进能量放大因子，第 14 至 30 页将累计曲率上界降为 $n$ 次指数迭代。 |
| 能否根据两条物理线的邻域构造反例 | [第 77 稿后研判](20261217q1_review_77.pdf)第 4 至 9 页给出沿线最优代价，第 10 至 18 页证明两条线的邻域内有真解仍不足以补全，第 19 至 21 页检验解析性。 |
| 怎样用零点图的差分估计下一次返回 | [第 78 稿](wave_1d_critical_return.pdf)第 1 至 11 页证明临界平方和下界，第 12 至 14 页给弱型估计，第 15 至 20 页给出通量恒等式和累计目标。 |
| 怎样估计第 78 稿的最优截断积分 | [第 79 稿](wave_1d_incoming_trace.pdf)第 1 至 14 页给出一般初值上界与入射质量判据，第 15 至 21 页检验临界指数并局部化 |
| 连续穿零时怎样传递局部入射质量 | [第 80 稿](wave_1d_mass_transfer.pdf)第 1 至 18 页给出多层递推和累计判据，第 19 至 25 页计算真解的压缩率并保留主算子乘积 |
| 快速返回对入射伸缩和振荡有何要求 | [第 81 稿](wave_1d_incoming_distortion.pdf)第 1 至 17 页给出带符号的伸缩与振荡下界，第 18 至 25 页检验真解和主算子在连续穿零时的放大 |
| 大对数伸缩在连续层中出现多少次 | [第 82 稿](wave_1d_distortion_frequency.pdf)第 1 至 10 页控制发生次数及累计量，第 11 至 20 页给出面积判据，第 21 至 25 页讨论能量限制与固定点的连续返回 |
| 高频伸缩能否一直集中在很少的标签上 | [第 83 稿](wave_1d_frequency_concentration.pdf)第 1 至 13 页给出空间加权上界与时间积分的对数下界，第 14 至 18 页估计单侧曲率的作用，第 19 至 28 页处理 I 型界下的放大极限。 |
| 相邻穿零历时能否突然缩短任意多倍 | [第 84 稿](wave_1d_folds_rigidity.pdf)第 1 至 13 页给出频率计数和跨层估计，第 14 至 29 页证明 I 型情形的比值下界，第 30 至 35 页把结论推广到局部和允许路径。 |
| 反复穿零的放大极限有哪些限制 | [第 84 稿后研判](20261217q1_review_84.pdf)第 1 至 5 页比较前 84 稿，第 6 至 12 页给出对数行波，第 13 至 28 页研究从同一初值选出的两个极限。 |
| 一般初值能否直接控制全部穿零图 | [第 85 稿](wave_1d_weighted_layers.pdf)第 1 至 11 页给加权能量尾和及单点尺度，第 12 至 18 页给全时极限，第 19 至 26 页研究最早穿零间隔。 |
| 同一过去截面上穿零次数相差多少 | [第 86 稿](wave_1d_synchrony.pdf)第 1 至 7 页给次数比较与归一化长度，第 8 页排除小斜率。 |
| 两族特征能否共同穿零 | [第 87 稿](wave_1d_two_families.pdf)第 2 至 6 页给出斜率障碍，第 7、8 页估计超限区域。 |
| 原解中哪些路径必有相同的穿零行为 | [第 87 稿后研判](20261217q1_review_87.pdf)第 3 至 7 页给同末端路径的比较。 |
| 不控制逐点斜率时怎样取极限 | [第 88 稿](wave_1d_path_compactness.pdf)第 4 至 8 页给间隔比较，第 9 至 14 页给时间尺度分类和强紧性。 |
| 每张穿零图能否趋平 | [第 89 稿](wave_1d_limit_rigidity.pdf)第 9 至 18 页证明横截图上的唯一性，第 20、21 页在有无限延续时给出单张图的起伏下界。 |
| 如何在同一条路径上提高临界斜率下界 | [第 90 稿](wave_1d_switching.pdf)第 4 至 9 页给出换向不等式和路径超额，第 10 至 14 页定位超限区域并限制最早时刻的比例。 |
| 换到另一族后怎样控制连续多层 | [第 91 稿](wave_1d_opposite_transfer.pdf)第 2 至 8 页传递负分量并估计原解，第 9 至 15 页比较路径和实际能量。 |
| 两族能量如何交换，同族能否汇到同一末端 | [第 92 稿](wave_1d_signed_flux.pdf)第 3 至 5 页拆分单层能量，第 6 至 9 页证明末端单射，第 10 至 16 页控制累计通量和光滑截断误差。 |
| 交点误差和穿零不同步怎样影响能量 | [第 93 稿](wave_1d_corner_balance.pdf)第 4 至 13 页计算混合差和正负变差，第 16 至 20 页分离两侧流出之差，第 21 至 24 页分解两侧之和并证明穿零偏差下界。 |
| 何时能从内部收支推出穿零同步 | [第 94 稿](wave_1d_tail_moments.pdf)第 4 至 11 页证明截面矩与横距比的充要条件，第 12 至 14 页比较伸缩，第 15 至 18 页给出实际能量判据与有符号斜率积分。 |
| 一次回返能否直接给出显式斜率下界 | [第 95 稿](wave_1d_single_crossing.pdf)第 3 至 4 页定位短段，第 5 至 9 页推进两端并证明单层定理，第 10 页给出区间核验。 |
| 同一次回返如何利用整段的斜率限制 | [第 96 稿](wave_1d_nested_crossing.pdf)第 4 页分层积分，第 8 页给出终止条件，第 11 页说明这种比较的限度。 |
| 穿零处的高斜率能否单独导致失效 | [第 97 稿](wave_1d_truncated_slope.pdf)第 3 至 9 页给出穿零附近的斜率估计，第 10 至 13 页证明路径上的必要下界及等价条件，第 14 至 17 页处理两种放大尺度。 |
| 一维所有剩余情形能否只考察时间驻点 | [第 98 稿](wave_1d_section_defect.pdf)第 1 至 5 页给出单一截面判据，第 6 至 16 页证明放大极限中的缺陷传递，第 17 页排除非零常加速度的纯时间极限。 |
| 时间驻点的斜率怎样由零图和负曲率控制 | [第 99 稿](wave_1d_stationary_slope.pdf)第 2 至 3 页构造单条空间曲线，第 4 至 8 页从零图传递导数积分，第 9 至 10 页给出逐层上界和层组条件。 |
| 能否去掉驻点处的负曲率积分 | [第 100 稿](wave_1d_adjacent_traces.pdf)第 1 至 5 页处理可达上根的驻点，第 6 至 10 页处理全部驻点，第 11 至 14 页给出上图的积分下界和逐层限制。 |
| 简单零点附近的向内特征能否定义到任意时刻 | [第 101 稿](wave_1d_simple_zero.pdf)第 2 至 6 页从初值求极限剖面并穿零，第 7 至 11 页证明全时延拓和双指数压缩。 |
| 简单零点附近离开收缩区域后何时穿零 | [第 102 稿](wave_1d_outer_return.pdf)第 3 至 6 页定位最后一条留在本层的向内线，第 7 至 10 页求外侧穿零时刻和速度。 |

七份独立研判分别写在[第 27 稿后](20261217q1_review.pdf)、[第 31 稿后](20261217q1_review_31.pdf)、[第 52 稿后](20261217q1_review_52.pdf)、[第 70 稿后](20261217q1_review_70.pdf)、[第 77 稿后](20261217q1_review_77.pdf)、[第 84 稿后](20261217q1_review_84.pdf)和[第 87 稿后](20261217q1_review_87.pdf)。第 89 稿后的研判见[第 90 稿](wave_1d_switching.pdf)第 2、3 页。另见[一百零七页总览](wave.pdf)和[一维数值试验](#一维数值试验)。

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
| 18 | [一维退化波方程的固定公比穿零构造](wave_1d_cascade.pdf)（37 页） | [TeX](wave_1d_cascade.tex) | [程序](verify_wave_1d_cascade.py) |
| 19 | [一维退化波方程在一致斜率界下的穿零次数](wave_1d_lipschitz.pdf)（32 页） | [TeX](wave_1d_lipschitz.tex) | [程序](verify_wave_1d_lipschitz.py) |
| 20 | [一维退化波方程在首次穿零时的端点稳定性](wave_1d_c1_endpoint.pdf)（33 页） | [TeX](wave_1d_c1_endpoint.tex) | [程序](verify_wave_1d_c1_endpoint.py) |
| 21 | [时间导数的空间连续模与一维光滑延拓](wave_1d_osgood.pdf)（29 页） | [TeX](wave_1d_osgood.tex) | [程序](verify_wave_1d_osgood.py) |
| 22 | [一维退化波方程的速度振荡与光滑延拓](wave_1d_intrinsic.pdf)（24 页） | [TeX](wave_1d_intrinsic.tex) | [程序](verify_wave_1d_intrinsic.py) |
| 23 | [一维退化波方程的位移连续模与光滑延拓](wave_1d_displacement.pdf)（29 页） | [TeX](wave_1d_displacement.tex) | [程序](verify_wave_1d_displacement.py) |
| 24 | [一维退化波方程的时间积分与光滑延拓](wave_1d_time.pdf)（30 页） | [TeX](wave_1d_time.tex) | [程序](verify_wave_1d_time.py) |
| 25 | [一维退化波方程的累计斜率与光滑延拓](wave_1d_slope.pdf)（30 页） | [TeX](wave_1d_slope.tex) | [程序](verify_wave_1d_slope.py) |
| 26 | [一维退化波方程的零点图与穿零间隔](wave_1d_balance.pdf)（12 页） | [TeX](wave_1d_balance.tex) | [程序](verify_wave_1d_balance.py) |
| 27 | [一维退化波方程的穿零计数与特征通量](wave_1d_flux.pdf)（20 页） | [TeX](wave_1d_flux.tex) | [程序](verify_wave_1d_flux.py) |
| 28 | [穿零前后的特征通量比较](wave_1d_transfer.pdf)（18 页） | [TeX](wave_1d_transfer.tex) | [程序](verify_wave_1d_transfer.py) |
| 29 | [空间尺度与时间可积的 Osgood 判据](wave_1d_endpoint.pdf)（21 页） | [TeX](wave_1d_endpoint.tex) | [程序](verify_wave_1d_endpoint.py) |
| 30 | [穿零与中心区间上的斜率方差](wave_1d_variance.pdf)（16 页） | [TeX](wave_1d_variance.tex) | [程序](verify_wave_1d_variance.py) |
| 31 | [振幅分层与零点图斜率](wave_1d_levels.pdf)（16 页） | [TeX](wave_1d_levels.tex) | [程序](verify_wave_1d_levels.py) |
| 32 | [移动平均与累计方差下界](wave_1d_moving.pdf)（18 页） | [TeX](wave_1d_moving.tex) | [程序](verify_wave_1d_moving.py) |
| 33 | [外层斜率与累计方差判据](wave_1d_outer.pdf)（18 页） | [TeX](wave_1d_outer.tex) | [程序](verify_wave_1d_outer.py) |
| 34 | [穿零振幅与累计方差](wave_1d_peaks.pdf)（18 页） | [TeX](wave_1d_peaks.tex) | [程序](verify_wave_1d_peaks.py) |
| 35 | [穿零速度与振幅下降、方向研判](wave_1d_speed.pdf)（13 页） | [TeX](wave_1d_speed.tex) | [程序](verify_wave_1d_speed.py) |
| 36 | [最近空间零点与光滑延拓、方向研判](wave_1d_nearest.pdf)（16 页） | [TeX](wave_1d_nearest.tex) | [程序](verify_wave_1d_nearest.py) |
| 37 | [移动平均的零点与方差判据、方向研判](wave_1d_mean_zero.pdf)（17 页） | [TeX](wave_1d_mean_zero.tex) | [程序](verify_wave_1d_mean_zero.py) |
| 38 | [周期解附近的非线性穿零加速、方向研判](wave_1d_resonance.pdf)（21 页） | [TeX](wave_1d_resonance.tex) | [程序](verify_wave_1d_resonance.py) |
| 39 | [穿零图的解析性与初值计数、方向研判](wave_1d_analytic.pdf)（24 页） | [TeX](wave_1d_analytic.tex) | [程序](verify_wave_1d_analytic.py) |
| 40 | [穿零时刻的有限认证、方向研判](wave_1d_certificate.pdf)（27 页） | [TeX](wave_1d_certificate.tex) | [程序](verify_wave_1d_certificate.py) |
| 41 | [单侧扰动与逐次穿零的响应、方向研判](wave_1d_response.pdf)（34 页） | [TeX](wave_1d_response.tex) | [程序](verify_wave_1d_response.py) |
| 42 | [窄脉冲与穿零时刻的可调范围、方向研判](wave_1d_pulse.pdf)（39 页） | [TeX](wave_1d_pulse.tex) | [程序](verify_wave_1d_pulse.py) |
| 43 | [沿路径的斜率积分与穿零次数、方向研判](wave_1d_paths.pdf)（33 页） | [TeX](wave_1d_paths.tex) | [程序](verify_wave_1d_paths.py) |
| 44 | [周期解与单轮路径积分差、方向研判](wave_1d_periodic.pdf)（22 页） | [TeX](wave_1d_periodic.tex) | [程序](verify_wave_1d_periodic.py) |
| 45 | [单侧特征线往返与振幅放大、方向研判](wave_1d_excursions.pdf)（27 页） | [TeX](wave_1d_excursions.tex) | [程序](verify_wave_1d_excursions.py) |
| 46 | [穿零图间的峰值比较与峰顶积分、方向研判](wave_1d_peak_flux.pdf)（25 页） | [TeX](wave_1d_peak_flux.tex) | [程序](verify_wave_1d_peak_flux.py) |
| 47 | [沿特征线计时的多轮积分估计、方向研判](wave_1d_characteristic_time.pdf)（26 页） | [TeX](wave_1d_characteristic_time.tex) | [程序](verify_wave_1d_characteristic_time.py) |
| 48 | [抛物线极限与特征流的伸缩、方向研判](wave_1d_parabolic_limit.pdf)（26 页） | [TeX](wave_1d_parabolic_limit.tex) | [程序](verify_wave_1d_parabolic_limit.py) |
| 49 | [穿零前后的振荡传递与曲率比、方向研判](wave_1d_zero_scattering.pdf)（29 页） | [TeX](wave_1d_zero_scattering.tex) | [程序](verify_wave_1d_zero_scattering.py) |
| 50 | [相邻穿零的相关性与多轮特征流、方向研判](wave_1d_ray_products.pdf)（33 页） | [TeX](wave_1d_ray_products.tex) | [程序](verify_wave_1d_ray_products.py) |
| 51 | [单条特征线上的平均振荡、方向研判](wave_1d_ray_oscillation.pdf)（18 页） | [TeX](wave_1d_ray_oscillation.tex) | [程序](verify_wave_1d_ray_oscillation.py) |
| 52 | [一批往返特征线的伸缩乘积、方向研判](wave_1d_return_pairs.pdf)（22 页） | [TeX](wave_1d_return_pairs.tex) | [程序](verify_wave_1d_return_pairs.py) |
| 53 | [时间势的分段估计与扰动稳定性](wave_1d_time_potential.pdf)（14 页） | [TeX](wave_1d_time_potential.tex) | [程序](verify_wave_1d_time_potential.py) |
| 54 | [特征线上的非负时间势与穿零计数](wave_1d_positive_potential.pdf)（15 页） | [TeX](wave_1d_positive_potential.tex) | [程序](verify_wave_1d_positive_potential.py) |
| 55 | [收缩区域里的无限次穿零与反向特征](wave_1d_shrinking_domain.pdf)（9 页） | [TeX](wave_1d_shrinking_domain.tex) | [程序](verify_wave_1d_shrinking_domain.py) |
| 56 | [相位修正与接近高斯剖面端点的穿零解](wave_1d_phase_correction.pdf)（14 页） | [TeX](wave_1d_phase_correction.tex) | [程序](verify_wave_1d_phase_correction.py) |
| 57 | [越过高斯剖面端点的光滑延拓](wave_1d_edge_extension.pdf)（10 页） | [TeX](wave_1d_edge_extension.tex) | [程序](verify_wave_1d_edge_extension.py) |
| 58 | [入射特征上的延拓与梯度变化](wave_1d_incoming_strip.pdf)（9 页） | [TeX](wave_1d_incoming_strip.tex) | [程序](verify_wave_1d_incoming_strip.py) |
| 59 | [高斯端点附近的穿零极限与特征通过公式](wave_1d_edge_crossing.pdf)（13 页） | [TeX](wave_1d_edge_crossing.tex) | [程序](verify_wave_1d_edge_crossing.py) |
| 60 | [入射特征的转折尺度与压缩率](wave_1d_turning_scale.pdf)（12 页） | [TeX](wave_1d_turning_scale.tex) | [程序](verify_wave_1d_turning_scale.py) |
| 61 | [转折处两族真实特征的相遇](wave_1d_turning_meeting.pdf)（19 页） | [TeX](wave_1d_turning_meeting.tex) | [程序](verify_wave_1d_turning_meeting.py) |
| 62 | [穿零图的延长与原入射线上的时间差](wave_1d_past_ray.pdf)（20 页） | [TeX](wave_1d_past_ray.tex) | [程序](verify_wave_1d_past_ray.py) |
| 63 | [特征压缩的变化与相邻两轮的衔接](wave_1d_ray_matching.pdf)（11 页） | [TeX](wave_1d_ray_matching.tex) | [程序](verify_wave_1d_ray_matching.py) |
| 64 | [原入射线的自身穿零位置](wave_1d_ray_zero.pdf)（33 页） | [TeX](wave_1d_ray_zero.tex) | [程序](verify_wave_1d_ray_zero.py) |
| 65 | [相邻两轮的外侧衔接](wave_1d_lobe_bridge.pdf)（18 页） | [TeX](wave_1d_lobe_bridge.tex) | [程序](verify_wave_1d_lobe_bridge.py) |
| 66 | [沿原物理边界越过相邻轮的交点](wave_1d_outer_extension.pdf)（18 页） | [TeX](wave_1d_outer_extension.tex) | [程序](verify_wave_1d_outer_extension.py) |
| 67 | [中心运动确定的初始区间与反例构造](wave_1d_central_trace.pdf)（16 页） | [TeX](wave_1d_central_trace.tex) | [程序](verify_wave_1d_central_trace.py) |
| 68 | [穿零附近的导数变号与相邻两轮之间的增长](wave_1d_lobe_derivatives.pdf)（15 页） | [TeX](wave_1d_lobe_derivatives.tex) | [程序](verify_wave_1d_lobe_derivatives.py) |
| 69 | [空间反函数与原反向边界的进一步延拓](wave_1d_outer_inverse.pdf)（25 页） | [TeX](wave_1d_outer_inverse.tex) | [程序](verify_wave_1d_outer_inverse.py) |
| 70 | [外侧零点图的幂次延拓与特征导数的变号](wave_1d_zero_graph.pdf)（27 页） | [TeX](wave_1d_zero_graph.tex) | [程序](verify_wave_1d_zero_graph.py) |
| 71 | [相邻两层的穿零速度积分与外侧交点的位置](wave_1d_two_layers.pdf)（18 页） | [TeX](wave_1d_two_layers.tex) | [程序](verify_wave_1d_two_layers.py) |
| 72 | [穿零代价与振幅下降时间](wave_1d_crossing_cost.pdf)（15 页） | [TeX](wave_1d_crossing_cost.tex) | [程序](verify_wave_1d_crossing_cost.py) |
| 73 | [累计斜率与超水平集](wave_1d_superlevels.pdf)（12 页） | [TeX](wave_1d_superlevels.tex) | [程序](verify_wave_1d_superlevels.py) |
| 74 | [穿零边界与单侧曲率](wave_1d_curvature.pdf)（13 页） | [TeX](wave_1d_curvature.tex) | [程序](verify_wave_1d_curvature.py) |
| 75 | [有限层曲率与二阶初值](wave_1d_h2_layers.pdf)（17 页） | [TeX](wave_1d_h2_layers.tex) | [程序](verify_wave_1d_h2_layers.py) |
| 76 | [正值区的定量估计与逐层曲率上界](wave_1d_layer_bounds.pdf)（18 页） | [TeX](wave_1d_layer_bounds.tex) | [程序](verify_wave_1d_layer_bounds.py) |
| 77 | [低振幅时长与穿零能量](wave_1d_low_amplitude.pdf)（30 页） | [TeX](wave_1d_low_amplitude.tex) | [程序](verify_wave_1d_low_amplitude.py) |
| 78 | [单步返回与临界平方和](wave_1d_critical_return.pdf)（20 页） | [TeX](wave_1d_critical_return.tex) | [程序](verify_wave_1d_critical_return.py) |
| 79 | [入射集中与穿零图上的积分](wave_1d_incoming_trace.pdf)（21 页） | [TeX](wave_1d_incoming_trace.tex) | [程序](verify_wave_1d_incoming_trace.py) |
| 80 | [多层入射传递与标签压缩](wave_1d_mass_transfer.pdf)（25 页） | [TeX](wave_1d_mass_transfer.tex) | [程序](verify_wave_1d_mass_transfer.py) |
| 81 | [入射伸缩与快速返回](wave_1d_incoming_distortion.pdf)（25 页） | [TeX](wave_1d_incoming_distortion.tex) | [程序](verify_wave_1d_incoming_distortion.py) |
| 82 | [大对数伸缩的出现频率](wave_1d_distortion_frequency.pdf)（25 页） | [TeX](wave_1d_distortion_frequency.tex) | [程序](verify_wave_1d_distortion_frequency.py) |
| 83 | [高频伸缩与标签集中](wave_1d_frequency_concentration.pdf)（28 页） | [TeX](wave_1d_frequency_concentration.tex) | [程序](verify_wave_1d_frequency_concentration.py) |
| 84 | [高频计数与放大极限的刚性](wave_1d_folds_rigidity.pdf)（35 页） | [TeX](wave_1d_folds_rigidity.tex) | [程序](verify_wave_1d_folds_rigidity.py) |
| 85 | [穿零图的加权能量与层间隔](wave_1d_weighted_layers.pdf)（26 页） | [TeX](wave_1d_weighted_layers.tex) | [程序](verify_wave_1d_weighted_layers.py) |
| 86 | [穿零同步与截面长度](wave_1d_synchrony.pdf)（8 页） | [TeX](wave_1d_synchrony.tex) | [程序](verify_wave_1d_synchrony.py) |
| 87 | [两族特征的交点与穿零障碍](wave_1d_two_families.pdf)（8 页） | [TeX](wave_1d_two_families.tex) | [程序](verify_wave_1d_two_families.py) |
| 88 | [路径平方积分与穿零间隔](wave_1d_path_compactness.pdf)（14 页） | [TeX](wave_1d_path_compactness.tex) | [程序](verify_wave_1d_path_compactness.py) |
| 89 | [放大极限的刚性与零截面](wave_1d_limit_rigidity.pdf)（21 页） | [TeX](wave_1d_limit_rigidity.tex) | [程序](verify_wave_1d_limit_rigidity.py) |
| 90 | [两族特征的换向与穿零代价](wave_1d_switching.pdf)（14 页） | [TeX](wave_1d_switching.tex) | [程序](verify_wave_1d_switching.py) |
| 91 | [异族特征与连续穿零的能量衰减](wave_1d_opposite_transfer.pdf)（15 页） | [TeX](wave_1d_opposite_transfer.tex) | [程序](verify_wave_1d_opposite_transfer.py) |
| 92 | [两族特征的能量分解与末端映射](wave_1d_signed_flux.pdf)（16 页） | [TeX](wave_1d_signed_flux.tex) | [程序](verify_wave_1d_signed_flux.py) |
| 93 | [特征交点的有符号能量差与逐层伸缩](wave_1d_corner_balance.pdf)（24 页） | [TeX](wave_1d_corner_balance.tex) | [程序](verify_wave_1d_corner_balance.py) |
| 94 | [截面矩与两侧穿零同步的能量判据](wave_1d_tail_moments.pdf)（18 页） | [TeX](wave_1d_tail_moments.tex) | [程序](verify_wave_1d_tail_moments.py) |
| 95 | [单次穿零的特征比较与显式斜率下界](wave_1d_single_crossing.pdf)（10 页） | [TeX](wave_1d_single_crossing.tex) | [程序](verify_wave_1d_single_crossing.py) |
| 96 | [单次穿零的分层积分与斜率下界](wave_1d_nested_crossing.pdf)（11 页） | [TeX](wave_1d_nested_crossing.tex) | [程序](verify_wave_1d_nested_crossing.py) |
| 97 | [穿零附近的斜率控制与有限时奇性的两种尺度](wave_1d_truncated_slope.pdf)（17 页） | [TeX](wave_1d_truncated_slope.tex) | [程序](verify_wave_1d_truncated_slope.py) |
| 98 | [单次回返的截面判据与放大极限的缺陷传递](wave_1d_section_defect.pdf)（17 页） | [TeX](wave_1d_section_defect.tex) | [程序](verify_wave_1d_section_defect.py) |
| 99 | [时间驻点的斜率与零图上的导数积分](wave_1d_stationary_slope.pdf)（10 页） | [TeX](wave_1d_stationary_slope.tex) | [程序](verify_wave_1d_stationary_slope.py) |
| 100 | [相邻零图对时间驻点斜率的控制](wave_1d_adjacent_traces.pdf)（14 页） | [TeX](wave_1d_adjacent_traces.tex) | [程序](verify_wave_1d_adjacent_traces.py) |
| 101 | [简单零点附近的全时特征与双指数压缩](wave_1d_simple_zero.pdf)（11 页） | [TeX](wave_1d_simple_zero.tex) | [程序](verify_wave_1d_simple_zero.py) |
| 102 | [收缩区域外的穿零时刻与速度](wave_1d_outer_return.pdf)（11 页） | [TeX](wave_1d_outer_return.tex) | [程序](verify_wave_1d_outer_return.py) |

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

第 18 稿用 Python 3.9 及以上版本与 SymPy 检查传递符号、矩的导数、响应矩阵的三个非零行列式和抛物线公式。另在模 12377 的有限域上检查三段情形的整个相位网格。任意段数的证明见正文第 20 节，连续依赖及极限论证不在程序核验范围内。

```sh
python3 verify_wave_1d_cascade.py
```

第 19 稿用 Python 3.9 及以上版本与 SymPy 核验角变量方差、尾项比值、四阶调节、响应行列式、变换后的范数权重、收缩递推、极限曲线的微分恒等式和末端放大公式。程序只检查有限计算。

```sh
python3 verify_wave_1d_lipschitz.py
```

第 20、21 稿使用 Python 3.9 及以上版本与 SymPy，核验特征输运、入射余项、穿零放大、线性传递系数、局部方差、振幅分层和梯度增长公式。程序只处理有限符号计算，极限、局部解以及完整解析论证见各稿正文。

```sh
python3 verify_wave_1d_c1_endpoint.py
python3 verify_wave_1d_osgood.py
```

第 22 稿使用 Python 3.9 及以上版本与 SymPy，检查缩放、倒数恒等式、行列式积分、相邻零点估计中的尺度、几何级数和梯度幂次。核验范围限于有限计算。

```sh
python3 verify_wave_1d_intrinsic.py
```

第 23 稿使用 Python 3.9 及以上版本与 SymPy，核验缩放、特征方程、入射余项、出射侧仿射函数的扣除、二进尺度幂次、积分公式与反向锥内的缩放。解析估计和常数的一致性由正文证明。

```sh
python3 verify_wave_1d_displacement.py
```

第 24 稿使用 Python 3.9 及以上版本与 SymPy，核验特征线上的求导、两条同族特征之间的差分方程、余项的尺度幂次、变换单位及时间积分公式。解析估计、极限论证和延拓结论见正文。

```sh
python3 verify_wave_1d_time.py
```

第 25 稿使用 Python 3.9 及以上版本与 SymPy，核验二进分解中的幂次、尺度变换、特征线上的比值方程、两线差分消项、时间分段的指数和积分条件的参数关系。程序只检查有限代数运算，分段引理和延拓证明见正文。

```sh
python3 verify_wave_1d_slope.py
```

第 26 稿使用 Python 3.9 及以上版本与 SymPy，核验插值幂次、局部积分权重、两族特征输运、通量恒等式、初始及零点图上的取值和源项关于位移的奇偶性。程序不判定第 12 节的研究目标。

```sh
python3 verify_wave_1d_balance.py
```

第 27 稿使用 Python 3.9 及以上版本与 SymPy，核验两个方向的特征公式、三种通量、侧边符号、对数下界中的配方、矩恒等式和二阶导数估计中的常数。另对前 20 个长度逐项核验有限求和及乘积权重。极限、特征区域与延拓的解析论证见正文。

```sh
python3 verify_wave_1d_flux.py
```

第 28 稿使用 Python 3.9 及以上版本与 SymPy。99 项精确核验覆盖特征输运、核矩、相位、显式算例和尺度幂次。几何与解析估计见正文。

```sh
python3 verify_wave_1d_transfer.py
```

第 29 稿使用 Python 3.9 及以上版本与 SymPy。62 项精确核验检查归一化、两族特征上的差分与抵消公式、能量通量、入射主项及幂次。程序不验证紧性、区域几何或延拓结论。

```sh
python3 verify_wave_1d_endpoint.py
```

第 30 稿使用 Python 3.9 及以上版本与 SymPy。71 项精确核验检查矩、移动边界项、缩放、仿射外推和各尺度的幂次。矩形引理、无限递推及延拓论证见正文。

```sh
python3 verify_wave_1d_variance.py
```

第 31 稿使用 Python 3.9 及以上版本与 SymPy。59 项精确核验检查同心区间的均值和方差、插值误差、重叠常数、异号时段和级数幂次。解析估计及无限递推见正文。

```sh
python3 verify_wave_1d_levels.py
```

第 31 稿后的研判稿使用 Python 3.9 及以上版本与 SymPy。44 项精确核验检查加权方差的分部积分、空间分层的系数、割线斜率细分及误差余量。反例等价判据的证明见研判稿第 5、6 页。

```sh
python3 verify_wave_1d_review31.py
```

第 32 稿使用 Python 3.9 及以上版本与 SymPy。60 项精确核验覆盖空间投影、相邻尺度的分部积分和截断项、移动核、参数缩放与幂次。解析估计、无限求和与延拓见正文。

```sh
python3 verify_wave_1d_moving.py
```

第 33 稿使用 Python 3.9 及以上版本与 SymPy。61 项精确核验检查区间交叠、外层投影、移动核、斜率经过零时的分解、单侧时间平均和各处的幂次。连续性论证和解析估计见正文。

```sh
python3 verify_wave_1d_outer.py
```

第 34 稿使用 Python 3.9 及以上版本与 SymPy。17,073 项精确核验包括 572 种符号与间隔组合、16,384 组有限振幅序列，以及投影、缩放、计数和幂次。程序不验证解析估计与极限过程。

```sh
python3 verify_wave_1d_peaks.py
```

第 35 稿使用 Python 3.9 及以上版本与 SymPy。201 项精确核验覆盖时间投影、空间分部积分、二进尺度、十六组等比时段、末段能量比较和曲率公式。程序只核验有限计算，解析论证见正文。

```sh
python3 verify_wave_1d_speed.py
```

第 36 稿使用 Python 3.9 及以上版本与 SymPy。1,296 组分段线性图检验上水平集、变差、最近零点换边和并列等情形。另有 171 项精确核验覆盖投影尺度、方向、间隔计数与幂次。图样例只检验几何关系，方程估计和极限论证见正文。

```sh
python3 verify_wave_1d_nearest.py
```

第 37 稿使用 Python 3.9 及以上版本与 SymPy。程序检查 4,100 组区间样例的重叠、分点和下标分组，另有 120 项精确核验覆盖移动平均、混合导数抵消、尺度、幂次、加权方差与分段时间权重。解析估计和极限过程见正文。

```sh
python3 verify_wave_1d_mean_zero.py
```

第 38 稿使用 Python 3.9 及以上版本、SymPy 和 mpmath。454 项精确核验覆盖坐标变换、Hermite 方程、周期传递矩阵、零点递推、缩放与级数下标。另以 60 位精度独立积分，交叉检查两列基本解和特征乘子。数值比较不参与定理证明，收敛和局部比较见正文。

```sh
python3 verify_wave_1d_resonance.py
```

第 39 稿的自测使用 Python 3.9 及以上版本与 SymPy。1,143 项精确核验包括特征导数、三重乘积、混合导数分组、Bernstein 差分、时间系数、复合截断和符号计数。光滑性、收敛和统一估计由正文证明。单个节点模式只需 Python 标准库。节点命令的参数依次给出阶段、计算下标、中心下界的分母、逗号分隔的 Bernstein 系数和逗号分隔的各阶界。大下标会产生很高的时间和内存开销。

```sh
python3 verify_wave_1d_analytic.py
python3 verify_wave_1d_analytic.py --node 1 6 2 2 2,1
python3 verify_wave_1d_analytic.py --node 2 7 1 3 3,1,1
python3 verify_wave_1d_analytic.py --node 2 8 1 3 3,1,1
python3 verify_wave_1d_analytic.py --node 2 12 1 3 3,1,1
```

第 40 稿使用 Python 3.9 及以上版本与 SymPy。11,580 项精确核验覆盖原坐标与变换坐标的误差方程、图上抵消、常数上界、有理区间、嵌套条件及拒绝样例。比较定理和极限论证见正文。

```sh
python3 verify_wave_1d_certificate.py
python3 verify_wave_1d_certificate.py --example > candidate.json
python3 verify_wave_1d_certificate.py --file candidate.json
python3 verify_wave_1d_certificate.py --profile 3
python3 verify_wave_1d_certificate.py --profile 4 --perturb '[0,"1/8","-1/4"]'
```

- `--file` 接受一份 JSON 对象或从第一步起的对象列表。多项式 `p`、`V` 的每行依次为 x 次数、t 次数、系数，`walls` 各行给出时间和左右端点，`windows` 各行给出时间窗两端。分数写成字符串，`depth` 为二分深度。模式 `bracket` 确认前 m 个窗，`exclude` 确认截至终端的次数小于 m。列表另验证第 17 页的嵌套要求。
- `--profile N` 依据第 23 页式 (22)，对指定区间上形如 $Q(bx)+2^{-3300N^2}p(x)$ 的初值验证扰动界，输出 N 个有理时间窗。可选的 `--perturb` 按升幂给出多项式系数。此模式使用定理 E 的解析证明。程序不枚举第 24 页的整层表。

第 41 稿使用 Python 3.9 及以上版本、SymPy 和 mpmath。12,247 项精确核验覆盖特征坐标、非线性残差、标量方程、跨零乘数中的因子、有限差分、可逆矩阵及可分离模式的递推。另以 55 位和 80 位精度对照第 33 页的六行数值，前三行还用空间方程的正项级数交叉检查。数值计算不参与极限和可控性证明。

```sh
python3 verify_wave_1d_response.py
```

第 42 稿使用 Python 3.9 及以上版本、SymPy 和 mpmath。共 2,761 项核验，其中 990 项检查代数恒等式、积分分部、缩放幂次与矩阵，1,771 项检查变号点区间、矩的界和数值舍入。浮点数仅用于定位。第 25 页各项最终由整数多项式符号和分数运算确认，分析估计及极限证明见正文。

```sh
python3 verify_wave_1d_pulse.py
```

第 43 稿使用 Python 3.9 及以上版本和 SymPy。核验包括 18 项微分、缩放和插值恒等式，6,288 项有理数比较与倍增分组检查，127 项可分离模型、脉冲响应及临界指数检查。有限网格用于交叉检查，连续估计、极限和拼接见正文。

```sh
python3 verify_wave_1d_paths.py
```

第 44 稿使用 Python 3.9 及以上版本和 SymPy。程序核验空间换元、初始修正、能量恒等式、微分阶数分配、尺度幂次、两轮抵消和积分矩，共 1,607 项精确检查。其中高阶分配的有限枚举检至 15 阶，任意阶的证明见第 11 页。多项式只检验积分常数，正文使用光滑紧支起伏。

```sh
python3 verify_wave_1d_periodic.py
```

第 45 稿使用 Python 3.9 及以上版本和 SymPy。3,910 项精确核验覆盖流导数、标签三角形分割、半区间检验核、空间演化、能量恒等式、尺度幂次、倍增分组和周期例子。有限数组用于检验下标和常数，连续估计与极限证明见正文。

```sh
python3 verify_wave_1d_excursions.py
```

第 46 稿使用 Python 3.9 及以上版本和 SymPy。674 项精确核验覆盖带权微分形式、特征坐标、两种空间矩、峰点角积分、分层求和与绝对差估计。有限例子检查分支、分段区间和常数，连续估计及延拓证明见正文。

```sh
python3 verify_wave_1d_peak_flux.py
```

第 47 稿使用 Python 3.9 及以上版本和 SymPy。410 项精确核验覆盖输运方程、权重与临界幂次、指数估计、特征坐标、局部例子及面积换算。程序检查代数恒等式、常数与有限组参数，连续估计与延拓证明见正文。

```sh
python3 verify_wave_1d_characteristic_time.py
```

第 48 稿使用 Python 3.9 及以上版本和 SymPy。92 项精确核验覆盖特征输运、通量、加权方差、矩估计的积分核、尺度变换和高斯例子。紧性、解析延拓和极限顺序见正文。

```sh
python3 verify_wave_1d_parabolic_limit.py
```

第 49 稿使用 Python 3.9 及以上版本和 SymPy。116 项精确核验覆盖相遇坐标、动量恒等式、线性系统、传递矩阵、曲率比常数和单频构造。端点可积性、极限顺序和周期解延拓见正文。

```sh
python3 verify_wave_1d_zero_scattering.py
```

第 50 稿使用 Python 3.9 及以上版本和 SymPy。核验程序精确检查穿零矩阵、方向符号、取样换元、归一化和概率常数。遍历长度 1 至 12 的全部 8190 个方向串，用两种方法核对累计方差及交替方向的等号条件。共通过 483368 项精确检查。任意长度的证明、平均过程和极限次序见正文。

第 51 稿使用 Python 3.9 及以上版本和 SymPy。152 项精确核验覆盖特征输运、交点坐标、缩放、平均振荡常数及局部解的退化方程。程序还对两组参数独立求出十阶 Taylor 多项式并检查各阶残差。连续估计和延拓论证见正文。

第 52 稿使用 Python 3.9 及以上版本和 SymPy。188 项精确核验覆盖交点坐标、沿线微分不等式、检验函数符号、通量、比例常数、分离变量例子及初始标签换元。连续估计、紧性和延拓论证见正文。

```sh
python3 verify_wave_1d_ray_products.py
python3 verify_wave_1d_ray_oscillation.py
python3 verify_wave_1d_return_pairs.py
```

第 52 稿后的[阶段研判](20261217q1_review_52.pdf)另有一组核验，使用 Python 3.9 及以上版本和 SymPy。在本目录运行

```sh
xelatex -halt-on-error 20261217q1_review_52.tex
xelatex -halt-on-error 20261217q1_review_52.tex
python3 verify_wave_1d_review52.py
```

程序精确核对时间矩、分部积分和 Green 核公式。对 729 组加权数据，用全部跨点弦核对非增拟合。对 256 张小表，用直接枚举核对最长记录列。第 16 页的非等距样本另外核对。

`python3 verify_wave_1d_review52.py --table positions.json` 可读取一个方向的位置表，仅用标准库。输入是 JSON 二维数组，每行对应一个时刻，每列对应一个有向初始标签，两者按递增次序排列。位置用整数、带引号的有理数或闭区间端点对表示。相邻位置须能严格分离。下例的两格像长分别从 $(1,1)$ 变到 $(5/4,1)$。

```json
[[0, 1, 2], [0, "5/4", "9/4"]]
```

输出给出长度及从零起算的时刻、单格编号 $(k,l,i,j)$。区间输入只保证一个下界。第 13 页的检验要求等距初始标签，对两个方向分别计算后取最大值。程序不求解方程，也不证明位置表包住真解。

第 53 稿使用 Python 3.9 及以上版本和 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_time_potential.tex
xelatex -halt-on-error wave_1d_time_potential.tex
python3 verify_wave_1d_time_potential.py
```

程序核对消去奇项、峰值界、扰动系数、3,645 组非增拟合比较和第 13 页的有理区间算例。它不验证微分方程解的存在性、极限过程或输入区间的真实性。

`python3 verify_wave_1d_time_potential.py --table cells.json` 只需要标准库。输入为时间递增的 JSON 表格，各行属于同一解的同一空间点。每行依次给时间格的左右端、非负试验折线的左右值、$r=U_t/U$ 在整格的下界和上界。每个区间的首尾试验值必须为零。输入方须确认整格均在允许的时段内，解不穿零且包围有效。以下为第 13 页纯时间算例中每半边分成两格的输入。

```json
[
  ["1/4", "3/8", 0, "1/2", "16/15", "8/3"],
  ["3/8", "1/2", "1/2", 1, 0, "16/15"],
  ["1/2", "5/8", 1, "1/2", "-16/15", 0],
  ["5/8", "3/4", "1/2", 0, "-8/3", "-16/15"]
]
```

带符号的积分下界是 $224/225$，分母为 $8$，商的下界为 $6272/50625$。程序在合并全部格的贡献后取正部。

第 54 稿的自检使用 Python 3.9 及以上版本和 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_positive_potential.tex
xelatex -halt-on-error wave_1d_positive_potential.tex
python3 verify_wave_1d_positive_potential.py
```

程序核对沿线换元、窗口阈值、相容条件中的凸权重、平方配方及常数的有理包围。另对六格质量的全部 4,096 组小表，用枚举的最小移除量核对不交窗口算法。

`python3 verify_wave_1d_positive_potential.py --table cells.json` 只使用标准库。每行给出窗口左端除以 $D$、右端除以 $D$、整格质量下界。质量按原坐标 $\tau$ 计算，不除以 $D$。各格须属于同一个时间坐标和同一份测度，递增排列，内部不交。第 5 页的例子为

```json
[
  [0, "1/2", "1/16"], ["1/2", 1, "3/16"],
  [1, "3/2", "1/16"], ["3/2", 2, 0],
  [2, "5/2", "1/8"], ["5/2", 3, "3/16"]
]
```

输出给出 $\mathcal R$ 的下界 $5/16$ 和从零起算的窗口首尾格编号。程序只允许整格组合。设 $P_j$ 为前 $j$ 格的质量下界之和，$V_j$ 为前 $j$ 格的最优值。可跳过第 $j$ 格，或用它作最后一格，取 $V_i+P_j-P_i-1/8$ 的最大值，要求第 $i+1$ 至第 $j$ 格的跨度不超过 $D$。**计算结果是超额的下界，不能代入式 (8) 充当穿零数上界。** 程序不验证偏微分方程的解或输入包围。

第 55 稿使用 Python 3.9 及以上版本、SymPy、NumPy 与 SciPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_shrinking_domain.tex
xelatex -halt-on-error wave_1d_shrinking_domain.tex
python3 verify_wave_1d_shrinking_domain.py
```

程序先符号检查式 (4)、(8)、(9) 和一轮的积分。随后从保存的 5×8 配点向量恢复候选，在 16、32、48 个空间节点上分别独立演化到右边界第一次下穿零。后半段只核对浮点计算，不能验证解的存在或排除其他解。

第 56 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_phase_correction.tex
xelatex -halt-on-error wave_1d_phase_correction.tex
python3 verify_wave_1d_phase_correction.py
```

程序检查换元、一次修正、正交性、相位导数、能量恒等式、轮数主项和端点特征行程的代数计算。光滑存在性、余项估计和粘合见正文证明。

第 57 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_edge_extension.tex
xelatex -halt-on-error wave_1d_edge_extension.tex
python3 verify_wave_1d_edge_extension.py
```

程序核对物理尺度、极限剖面、时间换元、能量恒等式及插值指数等代数计算。光滑存在性、一致估计和延拓的唯一性由正文论证。

第 58 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_incoming_strip.tex
xelatex -halt-on-error wave_1d_incoming_strip.tex
python3 verify_wave_1d_incoming_strip.py
```

程序独立核对两族特征的输运方程、误差通量、两侧的符号、坐标相容性和极限斜率中的代数计算。解析估计与解的延拓见正文。

第 59 稿使用 Python 3.9 及以上版本、SymPy 与 mpmath。在本目录运行

```sh
xelatex -halt-on-error wave_1d_edge_crossing.tex
xelatex -halt-on-error wave_1d_edge_crossing.tex
python3 verify_wave_1d_edge_crossing.py
```

程序核对尺度、相位、穿零图、能量、两族轨道等代数计算，另用高精度积分核对 $t_0=1$ 的极限轨道。数值只作核对，不参与存在性及极限的证明。

第 60 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_turning_scale.tex
xelatex -halt-on-error wave_1d_turning_scale.tex
python3 verify_wave_1d_turning_scale.py
```

程序核对转折位置、尺度、参考函数的一次抵消、特征方程、误差通量与压缩率中的代数计算。分段估计和延拓见正文。

第 61 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_turning_meeting.tex
xelatex -halt-on-error wave_1d_turning_meeting.tex
python3 verify_wave_1d_turning_meeting.py
```

程序核对 37 项恒等式，包括对数位移、特征坐标、平方通量和压缩率常数。特征矩形上的延拓、各尺度的误差界和极限的存在性由正文论证。

第 62 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_past_ray.tex
xelatex -halt-on-error wave_1d_past_ray.tex
python3 verify_wave_1d_past_ray.py
```

程序核对 41 项恒等式，包括移动坐标、对称化与通量、两端特征密度和时间差公式。区间长度、延拓和相对误差的证明见正文。

第 63 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_ray_matching.tex
xelatex -halt-on-error wave_1d_ray_matching.tex
python3 verify_wave_1d_ray_matching.py
```

程序核对 24 项计算，包括斜率系数、间距指数、交点微分及跨轮坐标换算。特征次序与渐近估计见正文。程序不验证延拓假设。

第 64 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_ray_zero.tex
xelatex -halt-on-error wave_1d_ray_zero.tex
python3 verify_wave_1d_ray_zero.py
```

程序核验 35 项代数关系，包括两次特征交换、能量矩阵、特征三角形、积分核和位置换算。区间估计、光滑延拓和渐近结论由正文论证。

第 65 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_lobe_bridge.tex
xelatex -halt-on-error wave_1d_lobe_bridge.tex
python3 verify_wave_1d_lobe_bridge.py
```

程序核验 35 项代数关系，包括返回弧、特征微分、两个完全平方及增长幂次。光滑拼合、区间控制和极限由正文论证。

第 66 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_outer_extension.tex
xelatex -halt-on-error wave_1d_outer_extension.tex
python3 verify_wave_1d_outer_extension.py
```

程序核验 31 项代数关系，包括移动标号的尺度、特征输运、连续模、边界积分与流导数。长区间延拓和极限由正文论证。

第 67 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_central_trace.tex
xelatex -halt-on-error wave_1d_central_trace.tex
python3 verify_wave_1d_central_trace.py
```

程序核验 33 项代数关系，涉及反函数方程、能量与特征速度、初值缩放、高斯尾部和两侧的积分符号。唯一性、区间嵌套和渐近估计由正文证明。

第 68 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_lobe_derivatives.tex
xelatex -halt-on-error wave_1d_lobe_derivatives.tex
python3 verify_wave_1d_lobe_derivatives.py
```

程序核验 32 项代数恒等式及一个指数的正性，涉及两族特征导数、积分核、标号变化和物理单位。区域覆盖与极限估计见正文。

第 69 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_outer_inverse.tex
xelatex -halt-on-error wave_1d_outer_inverse.tex
python3 verify_wave_1d_outer_inverse.py
```

程序核验 36 项代数恒等式，并检查两个指数不等式。内容涉及原方程、反函数系统、入射线上的通量、穿零图的标号与尺度。解的延拓及误差估计见正文。

第 70 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_zero_graph.tex
xelatex -halt-on-error wave_1d_zero_graph.tex
python3 verify_wave_1d_zero_graph.py
```

程序核验 46 项恒等式，涉及两族特征的传递、带符号的平方量、混合导数、零点图的单位、时间半差的积分与换元。区域覆盖、例外集合的长度及延拓论证见正文。

第 70 稿后的[方向研判](20261217q1_review_70.pdf)使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error 20261217q1_review_70.tex
xelatex -halt-on-error 20261217q1_review_70.tex
python3 verify_wave_1d_review70.py
```

程序核验 28 项代数、换元、积分与指数关系。特征区域的覆盖、极限和相容性假设见研判稿。

第 71 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_two_layers.tex
xelatex -halt-on-error wave_1d_two_layers.tex
python3 verify_wave_1d_two_layers.py
```

程序核验 44 项代数、特征导数、积分与换元。图的覆盖、解析估计及完整延拓的假设见正文。

第 72 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_crossing_cost.tex
xelatex -halt-on-error wave_1d_crossing_cost.tex
python3 verify_wave_1d_crossing_cost.py
```

程序核验 30 项恒等式、缩放与递推常数，另检查割线长度的有理数界。特征区域的选取、穿零两侧的递推及积分极限见正文。

第 73 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_superlevels.tex
xelatex -halt-on-error wave_1d_superlevels.tex
python3 verify_wave_1d_superlevels.py
```

程序核验 25 项输运恒等式、有理式、缩放和指数关系，另检查二次型与割线的常数。区域积分、零点边界、分布估计和无限次递推见正文。

第 74 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_curvature.tex
xelatex -halt-on-error wave_1d_curvature.tex
python3 verify_wave_1d_curvature.py
```

程序核验 25 项，包括修正角函数平衡式、两次 Jensen 估计后的有理式、仿射误差的能量通量、成对取值的链式法则及二次能量恒等式。穿零图上的极限、局部比较与任意阶导数的实现见正文。

第 75 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_h2_layers.tex
xelatex -halt-on-error wave_1d_h2_layers.tex
python3 verify_wave_1d_h2_layers.py
```

程序核验 30 项，包含正值区的特征公式、穿零坐标与漂移、分频修正能量、缩放和曲率下界常数。紧性、交换子界、局部化、逐层覆盖和迹估计见正文。

第 76 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_layer_bounds.tex
xelatex -halt-on-error wave_1d_layer_bounds.tex
python3 verify_wave_1d_layer_bounds.py
```

程序核验 36 项，含沿线正部损失、反向变量、移动截面、穿零能量缩放及 5 组有理数递推测试。子锥选取、两次排除、任意层数的归纳及覆盖重数由正文证明。

第 77 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_low_amplitude.tex
xelatex -halt-on-error wave_1d_low_amplitude.tex
python3 verify_wave_1d_low_amplitude.py
```

程序核验 49 项，含沿线恒等式、两种能量权、穿零反函数坐标、出射速度、流坐标修正及基本矩阵的有限阶展开。条带追赶、全变差与乘子估计、极限和层数归纳见正文。

第 77 稿后研判与第 78 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error 20261217q1_review_77.tex
xelatex -halt-on-error 20261217q1_review_77.tex
python3 verify_wave_1d_review77.py
xelatex -halt-on-error wave_1d_critical_return.tex
xelatex -halt-on-error wave_1d_critical_return.tex
python3 verify_wave_1d_critical_return.py
```

研判程序核验 23 项，含沿线配方、对偶导数、逆图变换和中心时间坐标的七阶系数。第 78 稿程序核验 61 项，含标签方程、线性比较式的有限阶多项式检验、非线性估计的幂次、通量配方和三个顺序主子式。角点光滑性、无穷拼接、尺度求和与积分估计由正文证明。

第 79 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_incoming_trace.tex
xelatex -halt-on-error wave_1d_incoming_trace.tex
python3 verify_wave_1d_incoming_trace.py
```

程序核验 44 项，含反函数坐标、沿线凸性与有符号输运、入射测度换元、尺度指数和集中例子的背景解。输运核的支集、积分界、初值构造及跨层归纳由正文证明。

第 80 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_mass_transfer.tex
xelatex -halt-on-error wave_1d_mass_transfer.tex
python3 verify_wave_1d_mass_transfer.py
```

程序核验 56 项，含势函数与通量、截面和标签换元、两列基本解的有限阶系数、过零矩阵以及实际特征束的入口公式。核范数、极限、依赖区和累计估计由正文证明。

第 81 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_incoming_distortion.tex
xelatex -halt-on-error wave_1d_incoming_distortion.tex
python3 verify_wave_1d_incoming_distortion.py
```

程序核验 78 项，含同族伸缩、交点方程、两种端点核的多项式检验、反演符号、入射修正项、通量与有限路径重合。解析估计、极限及真解例子的论证见正文。

第 82 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_distortion_frequency.tex
xelatex -halt-on-error wave_1d_distortion_frequency.tex
python3 verify_wave_1d_distortion_frequency.py
```

程序核验 45 组代数恒等式、若干有理数比较及 4,096 组时间窗，涉及沿线方程、尺度换元、反对称测试与一阶能量。连续性、指数矩和累计估计的证明见正文。

第 83 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_frequency_concentration.tex
xelatex -halt-on-error wave_1d_frequency_concentration.tex
python3 verify_wave_1d_frequency_concentration.py
```

程序核验 45 个符号恒等式、若干有理数比较及 4,096 种相邻层计数组合，涉及特征导数、相邻线比较、单侧曲率通量和重标方程。连续估计和紧性证明见正文。

第 84 稿使用 Python 3.9 及以上版本与 SymPy。在本目录运行

```sh
xelatex -halt-on-error wave_1d_folds_rigidity.tex
xelatex -halt-on-error wave_1d_folds_rigidity.tex
python3 verify_wave_1d_folds_rigidity.py
```

程序核验 44 个符号恒等式、4,096 种相邻层标记和 4,096 组历时取值。内容包括等振幅通量、切线参数映射、沿线速度和流导数、放大极限中的微分恒等式及带权能量。几何、紧性及极限论证见正文。

第 84、87 稿后研判与第 85、86、88 至 94、97 至 102 稿使用 Python 3.9 及以上版本与 SymPy。第 87、95、96 稿只用 Python 3 标准库。在本目录运行

```sh
xelatex -halt-on-error 20261217q1_review_84.tex
xelatex -halt-on-error 20261217q1_review_84.tex
xelatex -halt-on-error wave_1d_weighted_layers.tex
xelatex -halt-on-error wave_1d_weighted_layers.tex
python3 verify_wave_1d_weighted_layers.py
xelatex -halt-on-error wave_1d_synchrony.tex
xelatex -halt-on-error wave_1d_synchrony.tex
python3 verify_wave_1d_synchrony.py
xelatex -halt-on-error wave_1d_two_families.tex
xelatex -halt-on-error wave_1d_two_families.tex
python3 verify_wave_1d_two_families.py
xelatex -halt-on-error 20261217q1_review_87.tex
xelatex -halt-on-error 20261217q1_review_87.tex
python3 verify_wave_1d_review87.py
xelatex -halt-on-error wave_1d_path_compactness.tex
xelatex -halt-on-error wave_1d_path_compactness.tex
python3 verify_wave_1d_path_compactness.py
xelatex -halt-on-error wave_1d_limit_rigidity.tex
xelatex -halt-on-error wave_1d_limit_rigidity.tex
python3 verify_wave_1d_limit_rigidity.py
xelatex -halt-on-error wave_1d_switching.tex
xelatex -halt-on-error wave_1d_switching.tex
python3 verify_wave_1d_switching.py
xelatex -halt-on-error wave_1d_opposite_transfer.tex
xelatex -halt-on-error wave_1d_opposite_transfer.tex
python3 verify_wave_1d_opposite_transfer.py
xelatex -halt-on-error wave_1d_signed_flux.tex
xelatex -halt-on-error wave_1d_signed_flux.tex
python3 verify_wave_1d_signed_flux.py
xelatex -halt-on-error wave_1d_corner_balance.tex
xelatex -halt-on-error wave_1d_corner_balance.tex
python3 verify_wave_1d_corner_balance.py
xelatex -halt-on-error wave_1d_tail_moments.tex
xelatex -halt-on-error wave_1d_tail_moments.tex
python3 verify_wave_1d_tail_moments.py
xelatex -halt-on-error wave_1d_single_crossing.tex
xelatex -halt-on-error wave_1d_single_crossing.tex
python3 verify_wave_1d_single_crossing.py
xelatex -halt-on-error wave_1d_nested_crossing.tex
xelatex -halt-on-error wave_1d_nested_crossing.tex
python3 verify_wave_1d_nested_crossing.py
xelatex -halt-on-error wave_1d_truncated_slope.tex
xelatex -halt-on-error wave_1d_truncated_slope.tex
python3 verify_wave_1d_truncated_slope.py
xelatex -halt-on-error wave_1d_section_defect.tex
xelatex -halt-on-error wave_1d_section_defect.tex
python3 verify_wave_1d_section_defect.py
xelatex -halt-on-error wave_1d_stationary_slope.tex
xelatex -halt-on-error wave_1d_stationary_slope.tex
python3 verify_wave_1d_stationary_slope.py
xelatex -halt-on-error wave_1d_adjacent_traces.tex
xelatex -halt-on-error wave_1d_adjacent_traces.tex
python3 verify_wave_1d_adjacent_traces.py
python3 verify_wave_1d_simple_zero.py
xelatex -halt-on-error wave_1d_outer_return.tex
xelatex -halt-on-error wave_1d_outer_return.tex
python3 verify_wave_1d_outer_return.py
```

程序核验 46 项符号恒等式，另检查零耗散状态、125,301 组整数选点情形、显式余量的代数式与有理数界。常微分方程的延续、极值点选取、紧性、图间积分及流像重叠由正文证明。

第 90 稿另核验两族传递式、临界区间的代数、时间积分及 $2/25$ 的有理数比较。

第 91 稿核验换族前后微分式、64 段有理数积分下界、能量恒等式及两侧通量，并以整数幂比较多层的指数上界。

第 92 稿核验两种符号的收支及移动边界通量、伸缩微分式和对数比较，并用 16,384 格整数证书验证每次跨零的损失上界。

第 93 稿核验四角差的指示函数、两族传递式和图上通量、截面积分恢复公式、两侧流出量分解及式 (32) 所用的密度。几何、变差极限与穿零偏差下界由正文证明。

第 94 稿核验截面矩与能量的微分式、方差分离恒等式、传递式、两侧能量收支及式 (30) 的分支计算。连续估计、跨层配对和紧性由正文证明。

第 95 稿用向外取整的整数区间核验初始段、分段多项式的连续性、式 (11) 的严格不等式和末参数的排除。横段推进和紧性由正文证明。

第 96 稿逐段构造比较折线并用整数核验式 (9) 所需的全段不等式、末端积分排除和式 (6) 的加权和。程序只用 Python 3 标准库。

第 97 稿调用第 96 稿的程序复核最大停止参数，并用 SymPy 核验 23 个等式，涉及特征坐标、变系数势与正核、沿线方程和极限方程的平方误差。连续估计、紧性和弱极限论证见正文。

第 98 稿用 SymPy 核验 56 个等式，含单侧截面条件、时间分配、中心矩、交点坐标、两列 Fourier 解及穿零方差关系。连续性、级数判据与弱极限的证明见正文。

第 99 稿用 SymPy 核验 26 个等式，涉及空间曲线求导、特征输运、缩放、根旁比较及求和幂次。连续估计与层组论证见正文。

第 100 稿用 SymPy 核验 27 个等式和 2 个常数比较，涉及三个特征矩形、流导数、末段积分和幂次。几何与连续估计见正文。

第 101 稿用 SymPy 核验 28 个等式，涉及对数坐标、增长模和衰减模、逆图方程及对称化、两族特征与伸缩。程序只核对代数，光滑收敛和长时间估计见正文。

第 102 稿用 SymPy 核验 27 个等式，涉及两族特征输运、标签伸缩、归一化振幅、首次接触和差值估计。区域覆盖、极限与比较论证见正文。

[九十七组核验输出](verification.txt)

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
