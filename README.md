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

对 $U_{tt}=U^2\Delta U$，初始位移光滑紧支、初速度恒为零。每个 $n\ge 2$ 都有不能整体保持 $C^2$ 的非负初值。一维已构造逐次穿零序列并给出最大光滑时间公式。若有整体解，每个 $f(x)\ne0$ 的点都将无限次穿零。若有反例，可取支集为单个闭区间、内部严格为正的非负初值。第 17 稿证明，在任意初值附近可作同时在所有有限 $p$ 的 $W^{1,p}$ 中趋零的扰动，实现两次快速穿零和一阶导数失稳，并刻画首次穿零前的全部 $H^{-1}$ 速度极限。第 18 稿证明，任给有限长度 $N$，中心前 $N$ 次穿零时刻可精确取为 $2-3^{1-j}$，每次速度绝对值均为二。第 19 稿证明，即使支集固定为 $[-1,1]$、初始斜率有共同上界、中心初值有正下界且全空间解光滑存在超过时刻一，中心在一以前仍可穿零任意多次。第 20 稿证明 $C^1$ 初值下时间导数的一致稳定性恰以首次穿零为界。第 21、22 稿给出固定初值的延拓判据。时间导数在空间上一致满足 $Cr\log^2(\mathrm e/r)$ 的连续模即可排除有限时间累积，还可加入迭代对数因子。第 23 稿证明，只要位移 $U$ 满足空间 Osgood 连续模，例如 $Cr\log(\mathrm e/r)\log(\mathrm e\log(\mathrm e/r))$，即可光滑延拓。第 24 稿允许上式中的常数随时间变化，只需满足 $L\log L$ 时间积分条件，并给出各尺度分别积分的判据。第 25 稿证明，若有有限时间奇点，其实际反向特征区域内的最大绝对斜率从固定时刻累计至 $t$ 的积分至少按 $\log(1/(T-t))$ 增长。对空间模 $r\sqrt{\log(\mathrm e/r)}\log(\mathrm e\log(\mathrm e/r))$，时间系数只需可积就能延拓。第 26 稿定量说明固定支集构造的高阶导数为何发散，并给出零点图的积分估计和按轮次分组的延拓目标。第 27 稿证明，沿 $x'=-\sigma U$ 的相邻穿零间隔趋于零时，将 $U_x^2\,\mathrm dt$ 按比值 $U_t/U+\sigma U_x$ 分组，在每个固定有界区间内的质量趋于区间长度的一半。由此及侧边通量估计得到新的延拓判据。第 28 稿证明同一底弧上的双侧通量比较，给出只用振幅上升侧或下降侧的一阶导数积分延拓判据。第 29 稿证明，一般 Osgood 位移模只需时间系数可积即可延拓，奇点处的位移振荡时间积分至少有 $r\log(1/r)$ 阶。第 30 稿用同心区间上的斜率方差估计穿零次数，并证明若归一化方差在各尺度上一致趋零，有限时间累积会迫使中心两侧在一列时间窗的绝大部分时刻异号。第 31 稿由振幅分层得到累计方差下界，并证明在接近临界增长的方差假设下，有限寿命会迫使零点图斜率的上确界至少按双重指数增长。第 32 稿通过配对相邻尺度的斜率投影，并在局部近似直线的零点附近取移动平均，把累计方差延拓判据的幂次从 $3/2$ 提高到 $13/8$。第 33 稿将斜率投影移到较大区间，用单侧时间平均控制截距的导数，将幂次进一步提高到 $5/3$。第 34 稿进一步证明，若相邻穿零间隔的峰值之比最终有正下界，则累计方差判据的幂次可取 $2$，并给出只用四个交替取值的有限时段下界。第 35 稿用各尺度加权标准差之和限制穿零速度。该和有限时，若仍有穿零累积，则各次速度绝对值的平方根可求和，且 $(T-t)^3|U_{xx}|$ 在每个穿零间隔上的最大值趋于无穷。第 36 稿用最近空间零点的距离与移动速度给出不限制振幅比的条件性延拓判据。若累计方差为 $O(K^{7/4})$ 仍有穿零累积，则对充分小的 $\tau>0$，在 $(0,T-\tau)$ 内至少有总长度为 $\tau$ 的时刻，向中心靠近的最近零点所在图的绝对斜率不低于 $\exp(c\tau^{-12})$。第 37 稿跟踪移动平均零点处的导数乘积，改进同心区间的方差判据。对各尺度方差先取平方和开方再按时间积分，充分上界由 $O(K^{4/3}\log K)$ 放宽为 $O(K^{3/2}/\log K)$。第 38 稿沿同一十四次 Hermite 多项式方向扰动周期解，证明可使中心任意预定的有限轮穿零逐次提前、间隔缩短且速度增大。得到间隔偏差的局部递推与误差界，同时用缩放不变量排除逐段精确复制。第 39 稿证明非零分支内的解析性可以逐次穿过零点图，用初始导数恢复任意固定点的穿零次数，并对一般光滑紧支初值给出一维反例存在的等价条件。每阶段只需一次有限有理数检验，各阶段须共用每个固定阶的上界。第 40 稿从近似解和方程残差严格夹住前 $m$ 次穿零时刻，将反例问题化为一列嵌套初值邻域的构造。对每个 $N$ 都有通过 $N$ 步后不能再延长的序列。对固定的各阶初值界，另给出排除中心穿零累积的有限覆盖判据。第 41 稿证明可在一般初值附近保持此前一段中心历史不变，独立调节下一次穿零的时刻、速度及其有限阶空间导数。即使只增加初始位移，也能使该次穿零提前或推迟。两个线性响应的归一化乘积按穿零编号逐次翻倍。第 42 稿求出保留中心历史和穿零速度时的最优提前量。固定第 $j$ 次穿零，令 $s$ 为从保留时段末端到原穿零的时间差。若初值的 $C^{j+1}$ 改动至多为 $\varepsilon$，则当 $s\downarrow0$ 时，最多可提前 $(K_j+o(1))\varepsilon s^{2j+3/2}$，其中 $K_j>0$ 有显式公式。第 31 至 33 页还证明，保留中心的 $U,U_x$ 恰好等价于保留对应反向特征区间里的初值。上述尺度依赖编号。第 43 稿证明，有限时刻前的光滑解能延拓，当且仅当沿每条分段特征线的带符号斜率积分分别有界。若同一点有 $N$ 个完整穿零间隔，则某条路径上的最大部分积分绝对值至少为 $c\sqrt N$，在对称中心可加强为 $cN$。另给出沿路径斜率的时间 $L^p$ 稳定范围与临界失稳例子。第 44 稿构造局部光滑周期解，使同一轮的路径积分差 $D\asymp M^{-1/5}\to0$，其中 $M$ 为中心斜率原函数的振荡。可用非负光滑紧支初值在指定区域内精确实现任意预定的有限轮，尚未排除截断后远处先失去光滑性的可能。第 45 稿用中心一侧的特征线相遇位置给出延拓的充要条件。若一轮中比较一次往返与分两次往返能积出的总差为 $\delta$，中心峰值为 $A$，特征四边形内的最大振幅为 $H$，则 $\delta(1+\log(H/A))\ge c$。在振幅放大的一侧选出一个区域，证明相应缩放下时间导数平方不会集中。第 46 稿比较不同路径穿过相邻零点图时的峰值比。对每个完整轮次，记 $H$ 为特征四边形内的最大振幅。只在 $|U|>He^{-h}$ 且 $U_t^2\le(1+\lambda)U^2U_x^2$ 处积分，$U_x^2/|U|$ 的积分仍至少为 $10^{-4}\lambda h^2$，其中 $0<h\le\lambda/8,\ 0<\lambda\le1$。固定 $\lambda$ 时幂次最优。由此得到只考察逐渐缩小的峰顶区域的延拓判据。第 47 稿从每一点沿两族特征线分别向前、向后到零点或时间端点，令 $d$ 为四段时长的最小值。在任一初始非零分支的有限光滑时段内，$d(|U_t/U|+|U_x|)$ 的 $4+2\sqrt2$ 次幂的时空平均有绝对上界，与穿零次数无关。用振幅的平方根加权计时还能得到指数尾界。与第 46 稿结合，得到不含导数的峰顶积分判据。第 48 稿证明，真解在足够宽的区间内逼近纯时间正抛物线时，特征流虽趋于平移，流导数却同时出现任意大的扩张和压缩。若同一初值在相邻尺度比远离零和一的整列尺度上实现第 19 稿的峰顶极限，$\int_0^t\|U_x\|_\infty$ 必须比 $\log(T/(T-t))$ 增长得更快。第 49 稿证明，若放大后只有一张横截穿零图、局部一致趋于两侧异号的纯时间函数且满足混合积分条件，则两侧穿零速度相等，曲率大小满足 $(3-2\sqrt2)c_-\le c_+\le(3+2\sqrt2)c_-$。两个常数都可由局部周期解达到。第 50 稿在第 18 稿的有限轮构造中证明，三分之一模型所需的渐近正交关系可以连续保持任意多轮。按起点均匀取样，同向和逐轮换向的累计空间导数取每轮几何平均后，分别依概率趋于 $0.7794$ 和 $0.0072$ 左右。若相邻两轮一致逼近抛物线直至实际零点图，且三张图趋于相应端点并有混合积分界，两轮同向伸缩仅在时长比为 $3\pm2\sqrt2$ 时完全相消。第 51 稿直接对每一轮证明，能在单条特征线上选出一段和先后两批时刻，各占该段时间和行程的固定正比例。任取前后各一时刻，其间的对数伸缩都同号且绝对值有统一正下界。由此得到沿无换向特征线的时间平均振荡判据。第 52 稿允许在每轮特征四边形内另选一段竖线。在一侧按中心行程选两个时刻，分别从两端向交点走，有固定正比例的时刻对使两段流导数的乘积比一小一个统一正量。第 53、54 稿研究时间势与特征线上的穿零计数。

第 55 稿在收缩区域内构造一个有界、零初速度的真解，有限时间内无限次穿零。晚期反向特征仍会先离开该区域，局部解尚未给出紧支初值反例。第 56 稿改变振幅和时钟，显式求解一次相位修正，把构造区与高斯端点的距离缩小到一轮内端点位移的量级。

第 57 稿把第 56 稿的同一个解向外延拓，在每次充分晚的参考穿零前的一段时间越过高斯参考端点。第 58 稿在相邻参考穿零之间的任意固定闭子时段上，沿真实入射特征求解，得到两条射线之间二阶导数的指数下界。

第 59 稿证明高斯端点附近的穿零极限，在同一个解上算出一族有符号特征的通过公式，并沿依赖边界越过参考端点。两种特征在穿零后的方向不同。第 60 稿把第 58 稿从固定时刻出发的射线向过去延长到随轮数趋于零的时间，求得转折尺度上方的压缩率。

第 61 稿在同一局部解上证明固定时刻入射线与从真实零点发出的反向射线相遇，算出交点处的正值极限和两种压缩率。第 62 稿沿同一条入射线继续向过去延长，给出随轮数增长的零点标号范围和沿线时间差。新段上位移仍为正，尚未确定原入射线自身的穿零位置。

第 63 稿计算两条同向射线的间距指数，分析原入射线若能穿零时压缩必须发生的变化，并证明回到前一轮时依赖边界与固定标号射线的次序。

第 64 稿沿同一条入射线向过去延拓，得到它自身的横截零点，并算出相对实际交点的时间差与位置差。

第 65 稿从该零点沿物理依赖边界向过去走，接通相邻两轮的外侧正值区域。边界在前一轮末端附近越过该轮任意固定的外侧位置，并与前一轮两条反向射线相交。

第 66 稿从后一交点继续沿原物理边界向过去延拓。前一轮的入射时刻可随轮次趋近末端，新增区域内得到位移平方的积分公式和累计下降量上界。原边界的下一次穿零仍未确定。

第 67 稿回顾一维反例构造。在完整反向区域内，中心位移与中心空间导数确定初始位移。精确保持第 56 稿的两项中心数据并不断放大构造参数，在共同有限时限下必使初始斜率无界。固定参数时，若能解出所有完整区域，初始区间自动嵌套。外侧延拓与极限端点尚未解决。

第 68 稿算出穿零附近两种导数的变号位置。在相邻两轮之间，从两侧分别积分，确定原物理边界上的一段严格增长，得到特征矩形内的空间斜率下界及已解边界上的累计下降量上界。下一次穿零仍未确定。

第 69 稿利用空间单调性反解空间坐标，从共同竖线求出更晚出发的入射线及它的第一零点。由此解出新增区域，沿同一物理反向依赖边界越过第 66 稿的交点。新增段全程为正。

第 70 稿从相邻两轮之间已经求出的解取得新的特征数据，证明交点以后的导数变号，连续解出外侧零点图，标号长度达到小参数的固定幂。新图的端点更早且更靠外。原边界继续向过去延至更外侧的新交点，其自身的下一次穿零仍未确定。**一维整体光滑性仍未判定。**

[第 70 稿后的方向研判](partial-differential-equations/20261217q1/20261217q1_review_70.pdf)比较相邻两个中心零点发出的物理反向边界，求出高斯内区的穿零速度积分和进入外侧的相位。若完整延拓与第 65 稿相容，最初两个外侧层的合计增长就必须低于高斯公式的外推值。带符号特征可以始终留在收缩区，仍不足以确定原初值问题的侧边数据。

第 71 稿将相邻两条实际反向边界之间的穿零速度积分算到上图外端，给出原边界与外弧交点的位置和位移下界。若同一份解可完成反向延拓，最初两层中偏离高斯公式的是较早一层。该层的不同射线对速度积分有放大和收缩两种作用。原边界自身的下一零点仍未确定。

第 72 稿在每个初始非零点周围逐个半径估计 $|U_x|$ 的空间平均。前 $K+1$ 个二进半径的时间平方积分之和为 $O(K^2\log K)$ 即可延拓，无需相邻峰值可比。另有首次穿零之后的弱型分布判据。第 55、56 稿的两份局部解有相同的斜率时间积分临界幂次。一般初值下的上界仍未证明。

第 73 稿将上界目标缩小到 $r|U_x|^2\ge|U_t|+|U|\,|U_x|$ 的区域，只需检验该区域内 $|U|$ 的空间积分在时间上的分布。角函数的平衡式给出一般初值的有限层估计。第 19 稿的光滑解序列表明，固定支集和共同初始斜率界仍不足以统一控制累计上界的常数。一维原题未判定。

第 74 稿消去角函数跨零的边界跳跃，用演化中的单侧曲率控制时间平方积分。从二、三阶初值导数可直接控制初始斜率方差小的区域。在其余区间上，若前 $n$ 层的时间弱 $L^2$ 范数平方对各半径一致为 $O(n\log(n+1))$，即可排除有限时间穿零累积。尚未从一般初值推出此界。

第 75 稿证明，在支集和初值 $H^2$ 范数有共同上界的光滑初值类内，每个固定层数的累计单侧曲率都有共同上界。穿零次数增加时无需增加初值导数阶数。仅控制二阶导数的 $L^1$ 范数则连首次穿零后一层都可能无界。尚未证明所需的 $O_{f,T}(n^2\log(n+1))$ 增长界。

第 76 稿把第 75 稿的紧性与逐层覆盖定量化。设 $E_0(s)=s$、$E_{j+1}(s)=\exp(E_j(s))$。在支集半径、初值 $H^2$ 范数分别不超过 $R,M$ 时，前 $n-1$ 个穿零后正值层的累计单侧曲率至多为 $E_{4n+1}((10+M+R+T)^C)$。穿零处的二阶能量传递不损失覆盖次数。此界仍高于第 74 稿的延拓目标。

第 77 稿将正值区的一阶上界从三重指数降到单指数，改进了穿零前后的二阶能量放大因子。逐层传递时分别控制二阶导数的一次积分和平方能量的对数，从而将累计单侧曲率上界降至 $E_n((10+M+R+T)^C)$。距离 $O_{f,T}(n^2\log(n+1))$ 仍有差距。

第 77 稿后研判证明，初始直线和两条物理边界的开邻域中可有无限次穿零的局部解，而同一初值的全空间解仍光滑越过聚集时刻。反例构造须检验完整依赖区。第 78 稿转向整段零点图，得到速度 $1/4$ 阶与时刻 $3/4$ 阶的临界差分平方和下界，以及弱型估计。定理 F 用同一正值区积分控制两项，累计增长上界仍未证明。

第 79 稿证明第 78 稿的最优截断积分与穿零图上的速度导数平方积分、斜率四次积分之和同阶，给出一般初值的迭代指数上界。另得到只用入射弧一次积分的延拓判据，并在零初速度下构造集中例子，检验入口范数的临界指数。排除有限时间累积所需的多项式对数上界仍未得到。

第 80 稿给出连续多层的局部入射质量传递公式，分离同族标签的统一压缩与压缩率的变化。对一族零初速度的真解，连续 $N$ 层后同一束特征的入口标签长度比为 $\exp(-\Theta(N^2))$，质量比与其平方根同阶。一般初值的整层累计估计仍未闭合。

第 81 稿证明快速返回必伴随上一层入射特征的对数伸缩，并在单块估计中用入口分量的振荡代替总变差。真解例子给出穿零后细标签束的压缩与膨胀。一般初值的累计上界仍未证明。

第 82 稿证明每一层都出现固定幅度的入射伸缩，并按历时倒数统计发生次数。第 81 稿的累计量由指定下降区在各频率所占的时间控制。另有两族标签的面积估计和一阶能量分类。一般初值的目标频率上界仍未得到。

第 83 稿证明沿同向物理特征选取的局部事件有与层数无关的空间加权上界。若伸缩集中在很少的标签上，时间积分下界增加一个对数因子。另得高频单侧曲率估计及 I 型斜率界下的重标紧性。一般初值下的过快层比例仍未控制。

第 84 稿给出两种不含最小横距的频率计数界，并证明相邻两段穿零历时若相差任意多倍且后一段更短，则在中间零点附近必须突破任意给定的 I 型斜率界。局部定理适用于速度不超过 $|U|$ 的路径。一般初值下仍未排除按固定比例缩短的无限穿零。

第 84 稿后研判把重点放在同一初值的反复穿零极限上。对数行波满足弱方程与 I 型斜率界，但两种极值选点都排除了这种模型。第 85 稿证明一般初值下穿零图的加权能量尾和随层号指数衰减，并给出相邻最早穿零间隔乘该段最大斜率的下界 $\log 4+3/2+10^{-20}$。有限时间累积尚未排除。

第 86 稿证明有限最大时间必有 $\limsup_{t\uparrow T}(T-t)\|U_x\|_\infty>3-2\sqrt2$。若这一上极限不超过 $19/10$，研判定理 B 的放大极限中，完整过去截面的归一化长度及不同路径的穿零次数差一致有界。尚未排除同步振荡。

第 87 稿利用两族特征的交点将上述必要下界提高到 $3/10$。若上极限不超过 $1.9$，则从任一可达零点起的固定长度对数时间窗内，完整过去区域按第 86 稿的归一化测度有固定正比例超过 $3/10$。这一必要条件仍允许共同振荡。

第 87 稿后研判直接在原解上证明，若上述上极限不超过 $3$，则同末端路径的穿零编号差一致有界。第 88 稿用每层实际路径上的斜率平方积分控制相邻穿零间隔，并按剩余时间与层间隔之比给出两类放大极限。一般初值下的单层积分界与共同振荡问题仍未解决。

第 89 稿在二进时间窗的路径平方积分界下，把半无限极限的一阶量强紧性扩到全空间，并证明横截零图和穿零速度所给数据的局部唯一性。对可向奇时继续无限穿零的充分晚的根，记剩余时间为 $\delta$，穿零速度的模为 $v$，则在与 $v\delta^2$ 可比的横距内，同一张穿零图的时刻必须起伏至少 $c\delta$。非水平零图的共同振荡仍未排除。

第 90 稿在两族特征之间逐步换向，证明若一维最大光滑时间 $T$ 有限，则 $\limsup_{t\uparrow T}(T-t)\|U_x\|_\infty\ge 3/2+\epsilon$，其中 $\epsilon>0$ 为绝对常数，另有沿实际路径的平方积分下界。若上述上极限不超过 $19/10$，在每张零图能继续无限穿零的点中取最早时刻，充分晚时相邻剩余时间之比必须小于 $2/25$。尚未排除这一范围内的全部振荡。

第 91 稿在上述 $19/10$ 的假设下改沿另一族传递负分量，得到 $(T-t)^{33/50}(\|U_t\|_\infty+\|UU_x\|_\infty)\le C$。对任一无限穿零路径，跨过 $n$ 层，剩余时间之比至多为 $C(2/25)^n$，完整可达截面能量之比至多为 $C(0.923)^n$。两侧流出通量和内部源项正负部各与截面能量同阶，仍未排除持续的净流失。

第 92 稿在上述 $19/10$ 的假设下证明，每一物理特征族到 $T$ 的末端映射均为实线同胚。相邻零图间的能量按上升、下降拆分，两族导数异号产生的交换量逐层与零图能量同阶。从起始截面之后第 $n$ 层的光滑点回看，与从奇时回看相比，各项收支的相对误差至多为 $C(0.034)^{n/1000}$，仍未排除持续的净流失。

第 93、94 稿给出穿零同步的能量判据，所需的小量条件仍未证得。第 95、96 稿从单次回返得到归一化斜率下界 $1.5101$。第 97 稿证明，只计 $|UU_x|\ge |U_t|/10$ 的点，这一下界仍然成立。对任意固定 $0<\eta<1$，只在 $|UU_x|\ge\eta |U_t|$ 测得的归一化斜率有界，等价于二进时间窗内沿允许路径的归一化 $L^p$ 量一致有界（$1<p<2$）。有限时奇性的两种放大尺度均已得到必要条件，一维原题仍未解决。

第 98 稿将一维整体光滑性规约为逐层时间驻点斜率的级数判据。只需考察 $U\ne0$ 且 $U_t=0$ 处，无须预设 I 型界。两种放大尺度下，平方缺陷在横截零图两侧的迹双向可比。级数对一般初值的发散性仍待证明。

第 99 稿用下方零图的导数积分和时间极大点处的负曲率控制逐层驻点斜率，给出保证调和级数发散的层组条件。尚未从一般初值证明这一增长界。

第 100 稿用相邻两张零图的数据去掉了驻点的负曲率积分。对比较路径上的驻点可用原时限，对全部驻点给出延长时限后的多项式上界。一般初值的跨层增长估计仍待证明。

第 101 稿从简单零点附近的初值直接求得一束向内特征围成的全时光滑解。对原点附近取 $x+x^2-x^3/20$ 的固定紧支初值，左侧向内线穿零一次，右侧向内线不穿零，区域内曲率的最大绝对值随时间双指数增长。区域宽度趋零，全空间问题仍未判定。

第 102 稿求出第 101 稿收缩区域外的穿零时刻和速度。对上述固定初值，右侧首次、左侧第二次穿零的速度绝对值除以 $|x|$ 均趋于无穷。左侧第二次与第一次的穿零速度比趋于无穷，时间差却趋于严格正数。一维原问题仍未判定。

[一百零七页总览](partial-differential-equations/20261217q1/wave.pdf) · [合编篇稿](partial-differential-equations/20261217q1/20261217q1.tex) · [高维反例](partial-differential-equations/20261217q1/wave_counterexample.pdf) · [一维延拓](partial-differential-equations/20261217q1/wave_1d_finite_crossings.pdf) · [反例搜索](partial-differential-equations/20261217q1/wave_1d_geometric.pdf) · [逐次穿零与最大存在时间](partial-differential-equations/20261217q1/wave_1d_return.pdf) · [高频扰动与相邻穿零](partial-differential-equations/20261217q1/wave_1d_averaging.pdf) · [固定公比的精确有限段](partial-differential-equations/20261217q1/wave_1d_cascade.pdf) · [一致斜率界下的穿零次数](partial-differential-equations/20261217q1/wave_1d_lipschitz.pdf) · [首次穿零的端点稳定性](partial-differential-equations/20261217q1/wave_1d_c1_endpoint.pdf) · [速度空间模与延拓](partial-differential-equations/20261217q1/wave_1d_osgood.pdf) · [速度振荡与平方对数延拓](partial-differential-equations/20261217q1/wave_1d_intrinsic.pdf) · [位移连续模与光滑延拓](partial-differential-equations/20261217q1/wave_1d_displacement.pdf) · [时间积分与实际特征区域](partial-differential-equations/20261217q1/wave_1d_time.pdf) · [累计斜率与光滑延拓](partial-differential-equations/20261217q1/wave_1d_slope.pdf) · [零点图与穿零间隔](partial-differential-equations/20261217q1/wave_1d_balance.pdf) · [穿零计数与特征通量](partial-differential-equations/20261217q1/wave_1d_flux.pdf) · [第 1 至 27 稿研判](partial-differential-equations/20261217q1/20261217q1_review.pdf) · [穿零前后的特征通量比较](partial-differential-equations/20261217q1/wave_1d_transfer.pdf) · [时间可积的 Osgood 判据](partial-differential-equations/20261217q1/wave_1d_endpoint.pdf) · [穿零与中心区间上的斜率方差](partial-differential-equations/20261217q1/wave_1d_variance.pdf) · [振幅分层与零点图斜率](partial-differential-equations/20261217q1/wave_1d_levels.pdf) · [第 31 稿后的方向研判与有限采样判据](partial-differential-equations/20261217q1/20261217q1_review_31.pdf) · [移动平均与累计方差下界](partial-differential-equations/20261217q1/wave_1d_moving.pdf) · [外层斜率与累计方差判据](partial-differential-equations/20261217q1/wave_1d_outer.pdf) · [穿零振幅与累计方差](partial-differential-equations/20261217q1/wave_1d_peaks.pdf) · [穿零速度与振幅下降、方向研判](partial-differential-equations/20261217q1/wave_1d_speed.pdf) · [最近空间零点与光滑延拓、方向研判](partial-differential-equations/20261217q1/wave_1d_nearest.pdf) · [移动平均的零点与方差判据、方向研判](partial-differential-equations/20261217q1/wave_1d_mean_zero.pdf) · [周期解附近的非线性穿零加速、方向研判](partial-differential-equations/20261217q1/wave_1d_resonance.pdf) · [穿零图的解析性与初值计数、方向研判](partial-differential-equations/20261217q1/wave_1d_analytic.pdf) · [穿零时刻的有限认证、方向研判](partial-differential-equations/20261217q1/wave_1d_certificate.pdf) · [单侧扰动与逐次穿零的响应、方向研判](partial-differential-equations/20261217q1/wave_1d_response.pdf) · [窄脉冲与穿零时刻的可调范围、方向研判](partial-differential-equations/20261217q1/wave_1d_pulse.pdf) · [沿路径的斜率积分与穿零次数、方向研判](partial-differential-equations/20261217q1/wave_1d_paths.pdf) · [周期解与单轮路径积分差、方向研判](partial-differential-equations/20261217q1/wave_1d_periodic.pdf) · [单侧特征线往返与振幅放大、方向研判](partial-differential-equations/20261217q1/wave_1d_excursions.pdf) · [穿零图间的峰值比较与峰顶积分、方向研判](partial-differential-equations/20261217q1/wave_1d_peak_flux.pdf) · [沿特征线计时的多轮积分估计、方向研判](partial-differential-equations/20261217q1/wave_1d_characteristic_time.pdf) · [抛物线极限与特征流的伸缩、方向研判](partial-differential-equations/20261217q1/wave_1d_parabolic_limit.pdf) · [穿零前后的振荡传递与曲率比、方向研判](partial-differential-equations/20261217q1/wave_1d_zero_scattering.pdf) · [相邻穿零的相关性与多轮特征流、方向研判](partial-differential-equations/20261217q1/wave_1d_ray_products.pdf) · [单条特征线上的平均振荡、方向研判](partial-differential-equations/20261217q1/wave_1d_ray_oscillation.pdf) · [一批往返特征线的伸缩乘积、方向研判](partial-differential-equations/20261217q1/wave_1d_return_pairs.pdf) · [时间势与稳定性](partial-differential-equations/20261217q1/wave_1d_time_potential.pdf) · [非负时间势与穿零计数](partial-differential-equations/20261217q1/wave_1d_positive_potential.pdf) · [收缩区域里的无限次穿零](partial-differential-equations/20261217q1/wave_1d_shrinking_domain.pdf) · [相位修正与穿零解](partial-differential-equations/20261217q1/wave_1d_phase_correction.pdf) · [越过高斯剖面端点](partial-differential-equations/20261217q1/wave_1d_edge_extension.pdf) · [入射特征与梯度变化](partial-differential-equations/20261217q1/wave_1d_incoming_strip.pdf) · [穿零极限与特征通过公式](partial-differential-equations/20261217q1/wave_1d_edge_crossing.pdf) · [入射特征的转折尺度与压缩率](partial-differential-equations/20261217q1/wave_1d_turning_scale.pdf) · [转折处两族真实特征的相遇](partial-differential-equations/20261217q1/wave_1d_turning_meeting.pdf) · [穿零图的延长与原入射线上的时间差](partial-differential-equations/20261217q1/wave_1d_past_ray.pdf) · [特征压缩的变化与相邻两轮的衔接](partial-differential-equations/20261217q1/wave_1d_ray_matching.pdf) · [原入射线的自身穿零位置](partial-differential-equations/20261217q1/wave_1d_ray_zero.pdf) · [相邻两轮的外侧衔接](partial-differential-equations/20261217q1/wave_1d_lobe_bridge.pdf) · [沿原物理边界越过相邻轮的交点](partial-differential-equations/20261217q1/wave_1d_outer_extension.pdf) · [中心运动确定的初始区间与反例构造](partial-differential-equations/20261217q1/wave_1d_central_trace.pdf) · [穿零附近的导数变号与相邻两轮之间的增长](partial-differential-equations/20261217q1/wave_1d_lobe_derivatives.pdf) · [空间反函数与原反向边界的进一步延拓](partial-differential-equations/20261217q1/wave_1d_outer_inverse.pdf) · [外侧零点图的幂次延拓与特征导数的变号](partial-differential-equations/20261217q1/wave_1d_zero_graph.pdf) · [相邻两层的穿零速度积分与外侧交点的位置](partial-differential-equations/20261217q1/wave_1d_two_layers.pdf) · [穿零代价与振幅下降时间](partial-differential-equations/20261217q1/wave_1d_crossing_cost.pdf) · [累计斜率与超水平集](partial-differential-equations/20261217q1/wave_1d_superlevels.pdf) · [穿零边界与单侧曲率](partial-differential-equations/20261217q1/wave_1d_curvature.pdf) · [有限层曲率与二阶初值](partial-differential-equations/20261217q1/wave_1d_h2_layers.pdf) · [逐层曲率上界](partial-differential-equations/20261217q1/wave_1d_layer_bounds.pdf) · [低振幅时长与穿零能量](partial-differential-equations/20261217q1/wave_1d_low_amplitude.pdf) · [第 77 稿后研判](partial-differential-equations/20261217q1/20261217q1_review_77.pdf) · [单步返回与临界平方和](partial-differential-equations/20261217q1/wave_1d_critical_return.pdf) · [入射集中与穿零图上的积分](partial-differential-equations/20261217q1/wave_1d_incoming_trace.pdf) · [多层入射传递与标签压缩](partial-differential-equations/20261217q1/wave_1d_mass_transfer.pdf) · [入射伸缩与快速返回](partial-differential-equations/20261217q1/wave_1d_incoming_distortion.pdf) · [大对数伸缩的出现频率](partial-differential-equations/20261217q1/wave_1d_distortion_frequency.pdf) · [高频伸缩与标签集中](partial-differential-equations/20261217q1/wave_1d_frequency_concentration.pdf) · [高频计数与放大极限的刚性](partial-differential-equations/20261217q1/wave_1d_folds_rigidity.pdf) · [第 84 稿后研判](partial-differential-equations/20261217q1/20261217q1_review_84.pdf) · [穿零图的加权能量与层间隔](partial-differential-equations/20261217q1/wave_1d_weighted_layers.pdf) · [穿零同步与截面长度](partial-differential-equations/20261217q1/wave_1d_synchrony.pdf) · [两族特征的交点与穿零障碍](partial-differential-equations/20261217q1/wave_1d_two_families.pdf) · [第 87 稿后研判](partial-differential-equations/20261217q1/20261217q1_review_87.pdf) · [路径平方积分与穿零间隔](partial-differential-equations/20261217q1/wave_1d_path_compactness.pdf) · [放大极限的刚性与零截面](partial-differential-equations/20261217q1/wave_1d_limit_rigidity.pdf) · [两族特征的换向与穿零代价](partial-differential-equations/20261217q1/wave_1d_switching.pdf) · [异族特征与连续穿零的能量衰减](partial-differential-equations/20261217q1/wave_1d_opposite_transfer.pdf) · [两族特征的能量分解与末端映射](partial-differential-equations/20261217q1/wave_1d_signed_flux.pdf) · [特征交点的有符号能量差与逐层伸缩](partial-differential-equations/20261217q1/wave_1d_corner_balance.pdf) · [截面矩与两侧穿零同步的能量判据](partial-differential-equations/20261217q1/wave_1d_tail_moments.pdf) · [单次穿零的特征比较与显式斜率下界](partial-differential-equations/20261217q1/wave_1d_single_crossing.pdf) · [单次穿零的分层积分与斜率下界](partial-differential-equations/20261217q1/wave_1d_nested_crossing.pdf) · [穿零附近的斜率控制与有限时奇性的两种尺度](partial-differential-equations/20261217q1/wave_1d_truncated_slope.pdf) · [单次回返的截面判据与放大极限的缺陷传递](partial-differential-equations/20261217q1/wave_1d_section_defect.pdf) · [时间驻点的斜率与零图上的导数积分](partial-differential-equations/20261217q1/wave_1d_stationary_slope.pdf) · [相邻零图对时间驻点斜率的控制](partial-differential-equations/20261217q1/wave_1d_adjacent_traces.pdf) · [简单零点附近的全时特征与双指数压缩](partial-differential-equations/20261217q1/wave_1d_simple_zero.pdf) · [收缩区域外的穿零时刻与速度](partial-differential-equations/20261217q1/wave_1d_outer_return.pdf)

## 数论

### [20260914q1　Euler 函数闭包与无穷等比数列](number-theory/20260914q1/)

从互素互异的正整数 $a_0,b_0$ 出发，每次可对集合中互素互异的 $a,b$ 加入 $\varphi(ab)$。若所得最小闭包无限，则其中包含 $\{aq^N:N=0,1,2,\ldots\}$，其中 $a,q$ 为正整数且 $q>1$。证明还给出一串可重复的合法操作，每轮将数列的一项变为下一项。

[证明](number-theory/20260914q1/euler-closure.pdf) · [正文](number-theory/20260914q1/20260914q1.tex) · [XeLaTeX 编译入口](number-theory/20260914q1/euler-closure.tex)
