# 一些有趣的问题

按问题类别分目录，每道题的证明、源文件和相关程序存放在同一编号下。

## 矩阵不等式

### [20261214q1　半正定矩阵的元素乘积不等式](matrix-inequalities/20261214q1/)

对任意 $n$ 阶实对称半正定矩阵 $A=(a_{ij})$，下式成立。

$$
\prod_{i,j=1}^{n}|1-a_{ij}|\leq \prod_{i=1}^{n}|1-a_{ii}^{n}|.
$$

证明先分离对角因子，再用对角缩放和半正定性估计非对角乘积。若有对角元为 $1$，两端同为零。若所有对角元均不为 $1$，则一阶恒取等号，二阶当且仅当 $a_{11}=a_{22}=-a_{12}$ 时取等号，三阶及以上仅零矩阵取等号。

[完整证明（PDF）](matrix-inequalities/20261214q1/psd-product.pdf) · [XeLaTeX 源文件](matrix-inequalities/20261214q1/psd-product.tex) · [样本核验程序](matrix-inequalities/20261214q1/verify.py)

在题目目录内用 XeLaTeX 编译两次即可生成 PDF。源文件优先使用 Noto CJK 简体中文字体，也支持 TeX Live 的 Fandol 字体。

可选的 `python verify.py` 仅使用 Python 3.8 及以上版本的标准库，以整数运算核对 11,604 组有理 Gram 矩阵样本。证明不依赖样本核验。
