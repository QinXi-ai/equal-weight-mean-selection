# 任意边际、两两独立和确定的计数上限

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**工作定理。** 给定 $p\in[0,1]^m$ 和正整数 $k$，若 $\sum p_i\le k-1$，则存在二元联合律
$$
  \mathbb E B_i=p_i,\qquad \mathbb E B_i B_j=p_i p_j\ (i\ne j),
  \qquad \sum B_i\le k\quad\text{几乎必然}.                  \tag{1}
$$
同理，若 $\sum p_i\ge L+1$，可保持前两类矩且令 $\sum B_i\ge L$。这两个结论使用各自的联合律。常数 1 对任意标签数是最优的。下文证明只用对称矩阵和有限维分离。

## 1. 在一个超平面上寻找反证

若 $k\ge m$，独立抽样足够。若 $\sum p_i<k-1$，增加若干临时标签使总边际为 $k-1$，最后遗忘这些标签。故处理等号即可。

记 $F(x)=c+b^\mathsf T x+x^\mathsf T Q x$，其中 $Q$ 对称且对角为零。只要在每个 $|B|=\sum B_i\le k$ 的二元点上非负的 $F$ 在所给 $p$ 也非负，有限凸分离就给出 (1)。这里已用 $B_i^2=B_i$ 化简。

在 $\sum x_i=k-1$ 的闭立方体切片上极小化 $F$。若极小点是整数，已得证。否则将所有整数位置冻结，$F$ 中与这些坐标相乘的项当成常数或一次项。仍以 $p,Q$ 表示极小点和二次项在剩余坐标上的限制，并从 $k$ 中扣除冻结的一的个数。现在
$$
 0<p_i<1,\qquad \mu=\sum p_i=k-1\ge 1 .
$$
活动坐标数至少是 $k$。一阶条件给出 $\nabla F(p)=\ell\mathbf1$。二阶条件给出 $Q$ 在零和超平面上半正定。

## 2. 距离表示和两个候选

令 $v_i$ 的 Gram 矩阵为 $(I-p\mathbf1^\mathsf T/\mu)^\mathsf T Q(I-p\mathbf1^\mathsf T/\mu)$。它半正定且 $\sum p_i v_i=0$。因 $Q_{ii}=0$，有 $Q_{ij}=-\|v_i-v_j\|^2/2$。写 $R=\sum p_i\|v_i\|^2$，对任一活动二元点 $B$，$t=|B|-\mu$，有
$$
 F(B)-F(p)
 =t(\ell+R)+\left\|\sum B_i v_i\right\|^2-t\sum B_i\|v_i\|^2.  \tag{2}
$$
当 $\ell+R\ge0$，取 $B=0$ 即可。否则只要找到一个大小 $k$ 的子集，使
$$
              \left\|\sum B_i v_i\right\|^2\le\sum B_i\|v_i\|^2 . \tag{3}
$$
下面给出平均意义下满足 (3) 的固定大小分布。

## 3. 将边际提高一份并用投影行列式抽样

取 $c\ge1$，使 $q_i=\min(1,c p_i)$ 满足 $\sum q_i=k$。这样的 $c$ 由连续性得到。令 $D=\{i:q_i=1\}$，$J$ 是剩余坐标，$h=k-|D|$，$\delta_i=q_i-p_i$。则
$$
 \sum_i\delta_i=1,\qquad
 \delta_i=(1-1/c)q_i\quad(i\in J).
$$
存在秩 $k$ 的实正交投影 $P$，其对角为 $q$。一个初等证明是把两个非整数边际 $a,b$ 改为 $0,a+b$ 或 $1,a+b-1$，使非整数个数减少。反向恢复时，整数对角元对应的行没有非对角项，故只需在这两个位置作平面正交旋转即可恢复 $a,b$。全整数情形取对角矩阵。

写 $P=UU^\mathsf T,\ U^\mathsf TU=I_k$。以 $\det(U_S)^2$ 作为 $k$ 元行集 $S$ 的概率。由 Cauchy–Binet 公式，其生成多项式为 $\det(U^\mathsf T\operatorname{diag}(x)U)$。在 $x=\mathbf1$ 处取一阶和混合二阶偏导，所得一、二阶矩为
$$
 \mathbb E B_i=q_i,\qquad
 \mathbb E B_i B_j=q_i q_j-P_{ij}^2\quad(i\ne j).                \tag{4}
$$
于是 (3) 左减右的期望等于
$$
 \left\|\sum_i\delta_i v_i\right\|^2-
             \sum_{i,j} P_{ij}^2\langle v_i,v_j\rangle .       \tag{5}
$$
矩阵 $P$ 在 $D$ 上是单位矩阵，在 $J$ 上是秩 $h$ 的投影。对任意实向量 $x$，当 $h>0$ 时
$$
 \sum_{i,j\in J}P_{ij}^2 x_i x_j
 =\operatorname{tr}\left[(P_J\operatorname{diag}(x_J)P_J)^2\right]
 \ge\frac1h\left(\sum_{i\in J}q_i x_i\right)^2 .
$$
对 $v_i$ 逐坐标使用，由 Cauchy 不等式，
$$
 \left\|\sum_i\delta_i v_i\right\|^2
 \le\left[\sum_{i\in D}\delta_i^2+h(1-1/c)^2\right]
       \left[\sum_{i\in D}\|v_i\|^2+
            \frac1h\left\|\sum_{i\in J}q_i v_i\right\|^2\right].
$$
第一因子不超过 $\sum_{i\in D}\delta_i+h(1-1/c)=1$。第二因子不超过 (5) 中减去的量。若 $h=0$，略去所有关于 $J$ 的项即可。因此 (5) 非正，存在所需的 $k$ 元子集。由 (2) 及分离得到 (1)。这里行列式抽样仅用于证明存在合适的二次式检验点，最终两两独立的联合律由分离给出。

## 4. 常数与应用

若 $p_i>0$，两两独立和上限 $k$ 强制
$$
                    1+\sum_j p_j-p_i=\mathbb E[|B|\mid B_i=1]\le k.
$$
所以总和条件中统一留出的余量不能小于 1。取总和略大于 $k-1$ 并加一个足够小的正边际即可见到障碍。对指定的边际，(1) 仍是充分条件。

取补集得到开头的下限版本。于是任意非负边权 $x_i x_j$，在 $\sum_i x_i\ge (k+1)\max_i x_i$ 时，都可以表示成 $k$ 元子集完全图的非负组合。把最大值归一到 1，先按下限版本得到大小至少 $k$ 的集合，其两点包含概率是归一化权重的乘积。对实现的每个大小 $m'\ge k$ 的集合，用其中全部 $k$ 元子集均匀分摊边权，每条边恰由 $\binom{m'-2}{k-2}$ 个子集包含。$k\ge2$ 时还原比例即可。下一步将这个分解推广到两个乘积之差。
