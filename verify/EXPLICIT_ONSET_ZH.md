# 一般实质量的显式正单纯形区间

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**工作定理。** 对整数 $n\ge2$ 及 $m=d+1$，若
$$
 m\ge\min\big\{n^{3/2}+10n,\ \tfrac12 n^{3/2}+45n\big\},
 \qquad\text{则}\qquad C(d,n)=\frac{m-n}{n(m-1)}. \tag{1}
$$
这是对所有预算的充分条件。它把[线性余项](LINEAR_REMAINDER_ZH.md)中的常数显式化，并保留尖锐首项 $1/2$。较早的[充分大预算精确起点](EVENTUAL_ONSET_ZH.md)有更强的结论，但没有给出可使用它的首个预算。本证明没有算出一般的准确起点。

## 1. 证明需要的量

第一项已由[三端点证明](CLUSTER_ZH.md)处理。剩下可设
$$
 n\ge4900,\quad m\ge n^{3/2}/2+45n,\quad
 R=\frac n{m-n}\le\frac1{79},\quad
 t=\frac{n-2}{m-2},\quad u=1-t .
$$
此时 $m\ge392000,\ t/u\le R,\ 1/u\le1+R,\ m R\ge n$。定义
$$
 \omega=\frac{48R+36R^2+2R^2(18R+16nR^2)/(1-3R)^2}{(1-8R)^2} .
$$
所需数值判据为
$$
 \omega+\frac{(n+3)R^2}{4(1-3R)^2(1-R^2/2)^2}\le1 . \tag{2}
$$
由 $nR^2\le4(1-44R)^2$，用右边替换两处 $nR^2$。将 1 减去所得的左边，再乘以
$$
 (1-8R)^2(1-3R)^2(1-R^2/2)^2/R .
$$
结果在 $[0,1/79]$ 上为正。文末的标准库检查将该多项式转成 Bernstein 系数并以有理数验证。以下只用 (2) 和本节列出的简单范围，故也可对具体参数直接核验 (2)。

## 2. 使用真实目标的两个候选

严格沿用[两个候选构造](TWO_CHOICES_ZH.md)第 2 至 4 节的等式，字母 $\rho$ 在这里写成 $R$。这次直接使用真实曲线，不做网格外包。低位置 $i$ 的目标介于 0 与 $\theta=n/m$，用该文式 (3) 中 $l=j=x_i/\theta$ 的情况，得到
$$
 z_i=1-y_i,\qquad 0<y_i<1,\qquad
 0<D_i\le\min(y_i,z_i),\quad D_i=y_i z_i+R^2 D_i^2 .
$$
特别地 $D_i/(y_i z_i)\le1/(1-R^2/2)$。目标 $0$ 的位置保留在抽样中，取 $y_i=D_i=0,\ z_i=1$。下面的概率比值均忽略其恒为零的第一格。目标恰为 $\theta$ 的位置看作高位置，权重可以为零。全均匀情形直接无放回抽样。

低位置集合记为 $I$。每个低位置独立按高标签盈余比例抽取两个候选 $g_{ia},\ a=1,2$，固定这整张候选表。在格子“自身、候选一、候选二”上，令
$$
 b_i=(y_i,z_i/2,z_i/2),\quad v_i=(1,-1/2,-1/2),\qquad
 A_{i1}=(D_i/2,-(z_i+D_i)/4,(z_i-D_i)/4),
$$
$A_{i2}$ 交换后两格。给高位置和指向同一高标签的其他低位置分配总和为 1 的非负权重 $W_{ia}$，具体见第 3 节。在 $m$ 个位置中均匀选 $n$ 个，指示为 $S$。已选高位置输出自身，已选低位置的边缘为
$$
 L_{ia}=(W_{ia}^{\mathsf T}S-t)/u,\qquad
 p_i=b_i+\Delta_i,\qquad \Delta_i=\sum_a A_{ia}L_{ia}.
$$
这些概率非负，由 $-t/u\le L_{ia}\le1$ 及 $D_i\le\min(y_i,z_i)$ 即得。定义 $\mathbb E_i,\mathbb E_{ij}$ 为给定相应位置均被抽中的条件期望。根据引用构造的式 (8) 至 (10)，只需使平均条件协方差等于
$$
 -R^2 D_i D_j v_i v_j^{\mathsf T}+F_{ij}, \tag{3}
$$
其中
$$
 F_{ij}=-\mathbb E_{ij}\Delta_i\Delta_j^{\mathsf T}
 +\sum_a W_{ia,j} A_{ia}(e_{g_{ia}}-b_j)^{\mathsf T}
 +\sum_a W_{ja,i}(e_{g_{ja}}-b_i)A_{ja}^{\mathsf T}.
$$
若权重正，$e_g$ 总指对方能输出的某个候选格。同名候选可任选其中一个。给出 (3) 后，合并同名格，平均候选就实现原计数误差矩 $M=bQ$，其中 $b=(m-n)/(m-1)$。本节 $b_i$ 是三格概率向量。

## 3. 权重分配与边缘保留率

设 $m_{ig}$ 是 $i$ 的两个候选中 $g$ 的出现次数。取
$$
 s_g=\sum_{i\in I} m_{ig}z_i,\qquad M_g=\max(4/t,s_g).
$$
当 $g=g_{ia}$，令 $W_{ia,j}=m_{jg}z_j/M_g$ 对所有 $j\in I\setminus\{i\}$ 成立，余下权重全放在高位置 $g$。于是 $W_{ia,i}=0$，且
$$
 W_{ia,j}\le t z_j/2\quad(j\in I),\qquad
 \sum_{j\in I,a} z_j W_{ja,i}\le 2 z_i\quad(i\in I),\qquad
 \sum_{j\in I,a} z_j W_{ja,g}\le1/t+2\quad(g\notin I). \tag{4}
$$
第二条逐个 $g$ 求和，用 $s_g/M_g\le1$ 和 $\sum_g m_{ig}=2$。最后一条的左侧为 $s_g(1-s_g/M_g)+\sum_j (m_{jg}z_j)^2/M_g$，两项分别不超过 $1/t$ 和 2。

令 $c_i=\min(1,\min_{x:b_i(x)>0}p_i(x)/b_i(x))$，$f_i=1-c_i$，$\bar c_i=\mathbb E_i c_i$。由每格概率比值，
$$
 0\le f_i\le R+\sum_a W_{ia}^{\mathsf T}S/u,\qquad
 \bar c_i\ge1-3R,\qquad \mathbb E_{ij}c_i c_j\ge1-8R . \tag{5}
$$
第一格损失至多 $t/u$。候选一的损失是 $C L_{i1}-(1-C)L_{i2}$，$C=(z_i+D_i)/(2z_i)\in[1/2,1]$，所以至多 $W_{i1}^{\mathsf T} S/u$，另一格同理。给定 $i$ 时其余各位置入样率 $(n-1)/(m-1)\le n/m$。给定 $i,j$ 时，$\mathbb E_{ij}W_{ia}^{\mathsf T}S=t+uW_{ia,j}$，所以 $\mathbb E_{ij} f_i\le4R$。

写
$$
 B_{ij}=\sum_a(W_{ia,j}+W_{ja,i}),\quad
 H_{ij}=\sum_{a,b}\langle W_{ia},W_{jb}\rangle,\quad
 \delta_{ij}=|\mathbb E_{ij}c_i c_j-\bar c_i\bar c_j|.
$$
则
$$
 \delta_{ij}\le \frac{B_{ij}+4/(m-2)}u+16R^2+R H_{ij}. \tag{6}
$$
为看这一点，在给定 $i$ 的样本中，若 $j$ 未入样，则将一个均匀的其余入样位置换成 $j$。得到给定 $i,j$ 的均匀样本。由于 $|A_{ia}(x)|\le b_i(x)$，$f_i$ 的变动至多为两个 $L$ 变动绝对值之和。因此 $|\mathbb E_i f_i-\mathbb E_{ij} f_i|\le(\sum_a W_{ia,j}+2/(m-2))/u$。对 $f_j$ 同理。又由 (5) 第一式的上界相乘，两者乘积的期望至多 $16R^2+R H_{ij}$，因为固定 $i,j$ 后余下不同位置入样指示之间的协方差非正，方差为 $tu$。无条件边缘缺额的乘积 $(1-\bar c_i)(1-\bar c_j)\le9R^2$。两项非负，取差的绝对值只需较大的上界。展开即得 (6)。

## 4. 共同负相关

以概率 $1-\omega$ 进入本分支。固定 $S$，在选中的低位置上应用[第一条联合取样引理](ACTIVATION_ZH.md)，均值 $y_i$，系数
$$
 v_i^*=\frac{R D_i}{\bar c_i\sqrt{1-\omega}} .
$$
由 (2)、(5) 和 $D_i/(y_i z_i)$ 的上界，$v_i^*\le2 y_i z_i/\sqrt{n+3}$。零均值时系数为零。二元变量为 1 就输出自身，为 0 就在两候选间独立均分。然后各位置独立地以概率 $c_i$ 保留原输出，其余时候按 $(p_i-c_i b_i)/(1-c_i)$ 独立重抽。分母为零时总是保留。

这给出条件边缘 $p_i$。乘上分支权重后，(3) 的第一项被实现到因子 $\mathbb E_{ij}c_i c_j/(\bar c_i\bar c_j)$。因此需要在余下概率 $\omega$ 的分支内补入
$$
 G_{ij}=F_{ij}+R^2D_iD_j v_i v_j^{\mathsf T}
     \left(\frac{\mathbb E_{ij}c_i c_j}{\bar c_i\bar c_j}-1\right).
$$
其行列和均为零。

## 5. 剩余成对修正

对每个 $i\ne j$ 令
$$
 \begin{aligned}
 d_{ij}={}&2\sum_a(W_{ia,j}/z_j+W_{ja,i}/z_i)
 +\sum_{a,b} W_{ia,j} W_{jb,i}\\
 &+R\left(\frac{m-2}{m-3}H_{ij}+\frac4{m-3}\right)
 +\frac{R^2}{(1-3R)^2}\delta_{ij}.
 \end{aligned}\tag{7}
$$
则 $|G_{ij}(x,y)|\le d_{ij} b_i(x)b_j(y)$。第一行第一项用 $|(e_g-b_i)(x)|\le 2 b_i(x)/z_i$，余项用 $|A_{ia}(x)|, |D_i v_i(x)|\le b_i(x)$ 和两候选构造式 (7) 的 $L$ 乘积期望。恒零格可删掉。

下面给出逐行估计以核对常数。设 $a_j=\min(1,2(1-\max_x b_j(x)))\le2 z_j$，求和均省去 $j=i$。由 (4)
$$
 B_{ij}\le2t,\quad H_{ij}\le4,\quad
 \sum_j a_j B_{ij}\le8,\qquad
 \sum_j a_j H_{ij}\le4/t+8 .
$$
最后一项先对第二个权重求和。其流向任一低位置至多 4，流向任一高位置至多 $2/t+4$，第一个位置有两份总和为 1 的权重。由 (6)
$$
 \delta_{ij}\le7R,\qquad t\sum_j a_j\delta_{ij}\le18R+16nR^2 .
$$
具体地，分别代入 $(2t+4/(m-2))/u+16R^2+4R$ 及 $(8+4m/(m-2))t/u+16mtR^2+(4+8t)R$ 得到。

式 (7) 的前两项分别不超过 $4t,t^2$。它们的加权行和分别不超过 $16,4t$。第一项的出向部分用 $a_j/z_j\le2$，入向用 (4) 第二式。第二项用 $\sum_b W_{jb,i}\le t$。于是
$$
 \begin{aligned}
 d_{ij}&\le8R+2R^2,\\
 t\sum_j a_j d_{ij}&\le20R+17R^2+
                  \frac{R^2}{(1-3R)^2}(18R+16nR^2).
 \end{aligned}
$$
第一行直接用 $4t+t^2+4R(1+2/(m-3))+7R^3/(1-3R)^2$。第二行在最后一项前用
$16t+4t^2+R[(4+8t)(m-2)/(m-3)+4mt/(m-3)]$。两者都只需 $R\le1/79,\ mR\ge4900,\ m\ge392000$。

给定 $i,j$ 选中，第三位置入样率恰为 $t$。因此[第二条联合取样引理](ACTIVATION_ZH.md)式 (3) 的左侧至多 $\omega(1-8R)^2$，由 (5) 满足条件。该引理给出所需 $G_{ij}$。两个分支合并实现 (3)，证明 (1)。

## 6. 检查

第一项按有理数核对 (2) 的多项式、匹配时钟和稀有格条件化。后两项复核固定总数定理所用的恒等式和两个候选的矩恢复。解析引理的存在性论证仍需逐段阅读。
