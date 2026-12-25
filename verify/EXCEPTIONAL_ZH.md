# 先抽取少量例外标签，再把其余边权分层

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

本页给出一个有限参数的充分判据。它可以处理少数标签对总计数的影响远大于平均值的情形。算法只需一次小维协方差求逆、条件均值、整数舍入和固定大小完全图分解。它保留总计数上限。

## 1. 目标与例外标签

沿用[分层笔记](CLIQUE_LAYERS_ZH.md)的目标，允许 $a_i$ 有符号。给定 $0<p_i<1,\ |a_i|<p_i,\ \lambda>0$，
$$
 \mathbb E B_i=p_i,\quad
 \mathbb E B_iB_j=W_{ij}=\lambda(p_i p_j-a_i a_j)\ (i\ne j),
 \quad B_i\in\{0,1\},\quad \sum B_i\le n .                       \tag{1}
$$
指定的协方差矩阵记为 $\Sigma$，总均值 $P=\sum p_i$、总方差 $V=\mathbf1^\mathsf T\Sigma\mathbf1$。将标签分成例外组 $I$ 和其余组 $J$。在例外组上找实现其全部矩的律 $X$，要求 $\Sigma_{II}$ 正定。允许 $I$ 为空。

这里有一个简单的取法。设 $m_I=\sum_{i\in I}p_i$，$2p_i\le1$ 在 $I$ 上成立，令 $L=\lceil 2m_I\rceil+1$。若
$$
            \binom L2\max_{i\ne j\in I}
            |W_{ij}/(p_i p_j)-1|\le1 ,                           \tag{2}
$$
则可令 $|X|\le L$。空的最大值在此取零。先以边际 $2p_i$ 两两独立地激活，且大小至多 $L$，使用[两两独立定理](PAIR_CAP_ZH.md)。给定激活集合 $S$，在其上以相对于独立公平符号的密度
$$
            1+\sum_{i<j\in S}(W_{ij}/(p_i p_j)-1)\sigma_i\sigma_j
$$
抽取符号。由 (2) 非负，符号正交性给出总质量 1、零均值和指定的异项乘积。在 $S$ 内以正号为 1，其余取零。积分即得所求。若 $I$ 很小，也可直接在 $I$ 上求联合律。

## 2. 条件均值与条件方差

设 $X=x$ 概率为 $\pi_x>0$。记
$$
 q^x=p_J+\Sigma_{JI}\Sigma_{II}^{-1}(x-p_I),\quad P_x=\sum_{i\in J} q_i^x,
 \quad R_x=|x|+P_x-P,\quad
 V'=V-\mathbb E R_X^2 .                                         \tag{3}
$$
要求 $0\le q_i^x\le1,\ P_x>0$。它们作为条件均值，保证了所有例外组与其余组的交叉矩。由线性回归恒等式，
$$
 \mathbb E R_X=0,\qquad
 \mathbb E R_X^2=c_I^\mathsf T\Sigma_{II}^{-1}c_I,\qquad
 c=\Sigma\mathbf1 .
$$
选择非负 $V_x$ 使 $\sum_x\pi_x V_x=V'$。置 $T_x=P_x^2-P_x+V_x$。只须给 $J$ 组的总计数选取条件律 $\nu^x$，均值 $P_x$、方差 $V_x$，支撑在 $\{2,\ldots,n-|x|\}$。本判据使用正方差，因而要求每个 $x$ 至少有两个正权重层。后面会说明怎样选择。此时
$$
 D_i=\sum_{j\in J,\ j\ne i} W_{ij},\qquad T=\sum_{i\in J}D_i=\sum_x\pi_x T_x>0 .
$$
后一个等号来自 $\operatorname{Var}(\sum_{i\in J} B_i)-\operatorname{Var}(P_X)=V'$，它是 (3) 的代数恒等式。

## 3. 同时配平所有分支的行和

令
$$
 w_i=\frac1T\sum_x\pi_x T_x q_i^x/P_x,\qquad
 d_i=D_i-T w_i.
$$
对每个条件律使用[加权中位数](CLIQUE_LAYERS_ZH.md)选择 $c_{xk}$，使
$$
 \sum_k\nu_k^x k(k-1)c_{xk}=0,\qquad
 \sum_k\nu_k^x k c_{xk}=-P_x .
$$
注意此处小写 $c_{xk}$ 和式 (3) 后的协方差列和不同。定义
$$
 \tau_{xk}=\pi_x\nu_k^x k(k-1)/T,\qquad
 b^{xk}=T(q^x/P_x-w)+c_{xk}d .                                   \tag{4}
$$
每个 $b^{xk}$ 的坐标和为零且 $\sum\tau_{xk} b^{xk}=0$。

在 $J$ 组内令 $P_0=\sum_Jp_i,\ S_0=\sum_J a_i$，再取
$$
 y_i=P_0 p_i-S_0 a_i,\quad z_i=P_0 a_i-S_0 p_i,\quad
 Y=P_0^2-S_0^2=\sum_J y_i,\qquad 2\max_J y_i<Y .
$$
对零和列 $b'$ 记 $\mathcal B(b')$ 为[分层笔记第 3 节](CLIQUE_LAYERS_ZH.md)给出的线性解，用本页的 $y,Y,\lambda$，并以 $b'$ 代替其中的 $\Delta$。即
$$
  (Y-2y_i)g_i+\sum_j y_jg_j=b'_i Y/(\lambda y_i),\qquad
  \mathcal B(b')_{ij}=\lambda y_i y_j(g_i+g_j)/Y\quad(i\ne j).
$$
对角取零。所求分支边权是
$$
                  W^{xk}=\tau_{xk}\,[W+\mathcal B(b^{xk})].       \tag{5}
$$

**有限判据。** 若每个正权重的 (5) 都可分解成 $k$ 元完全图，就能精确实现 (1)。这是因为 (5) 的总质量为 $\pi_x\nu_k^x$，相加后得到全部 $J$ 组异项矩。固定 $x$ 时，其各层贡献的未归一化边际为
$$
 \sum_k \frac{\tau_{xk}}{k-1}(D+b^{xk})
 =\frac{\pi_xP_x}{T}\left[D+T(q^x/P_x-w)-d\right]=\pi_x q^x.
$$
条件均值正确，因此 (3) 也确保了跨组矩。将 $x$ 和每个对应的子集拼接便得到合法预算。

令 $g$ 对应 (4)，写 $r_i=y_i(1+g_i)>0$。判定 (5) 时可略去共同正因子，使用
$$
 r_i r_j-z_i z_j-y_i g_i y_j g_j .
$$
这里有两个负项。可使用[最大绝对值判据](CLIQUE_ZH.md)或[加权平方和判据](ENERGY_CLIQUE_ZH.md)。这些是充分条件，在某个分支不通过不能推断原问题无解。

## 4. 最多四个总计数和中位数估计

给定均值 $Q$、方差 $U\ge\phi(Q)$，$\phi(t)=\{t\}(1-\{t\})$。选 $h\ge0$ 满足
$$
              h^2+\frac{\phi(Q-h)+\phi(Q+h)}{2}=U .              \tag{6}
$$
该函数是 $Q\pm h$ 在相邻整数间随机舍入后二阶矩的平均再减去 $Q^2$。因 $t^2+\phi(t)$ 是分段线性凸函数，(6) 左侧连续、分段线性、非减，初值为 $\phi(Q)$，趋于无穷。取最大解。以相等概率选择 $Q-h,Q+h$，再做相邻舍入即得所求矩。预算只需检查 $\lfloor Q-h\rfloor\ge2,\ \lceil Q+h\rceil\le n-|x|$。

有 $\sqrt{(U-1/4)_+}\le h\le\sqrt U$。若 $U\ge1/5$，则 $h\ge1/5$。为证最后一点，设 $s$ 为 $Q$ 到最近整数的距离。函数在 $[0,s]$ 上恒为初值，故 $h\ge s$。若 $h<1/5$，两个端点都在该最近整数的左右一格以内，式 (6) 左侧就是 $h-s^2<1/5$，矛盾。

令层号为 $K$，权重 $\nu$，最大、最小层号记为 $k_+,k_-$。由 Jensen 不等式，对任意实数 $t$ 有
$$
 \mathbb E|K-t|\ge (|Q-h-t|+|Q+h-t|)/2\ge h.
$$
在[中位数计算](CLIQUE_LAYERS_ZH.md)中令 $t$ 是倒数中位数对应的层号，得到
$$
 T_x\delta_x=\sum_k\nu_k k\,|k-t|/(t-1)\ge k_- h/(k_+-1),
 \qquad
            \max_k|c_{xk}|\le Q(k_+-1)/(k_- h).                 \tag{7}
$$
当 $Q\to\infty,\ U=o(Q^2),\ U\ge1/5$，这是 $(1+o(1))Q/h$ 的一致界。保留系数 1 对接近临界的方差很重要。
