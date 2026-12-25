# 按抽到的标签数选择固定大小分解中的组长

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

设 $k\ge3$，给定边权
$$
 W_{ij}=y_i y_j(1-\langle z_i,z_j\rangle),\qquad
 R^2=\sum_v\max_i z_{iv}^2,\quad
 Y=\sum y_i,\quad E=\sum_i y_i\|z_i\|^2,
$$
其中已略去零权重，最大 $y_i$ 归一到 1。所求是 $W$ 在 $k$ 元完全图上的非负分解。

**判据。** 假设 $0\le a=4R^2/(1-R^2)\le1/20,\ R^2<1$。置
$$
 c=48/11,\qquad
 \Omega_\infty^{-1}=\frac{1-R^2}{1+a}
 \left[1-a-\frac{c a(1+a)}{1-a}\right].
$$
令 $C_1,C_2$ 为 $y_i<1$ 中 $|1-\Omega_\infty k\|z_i\|^2|$ 的两个最大值，缺项补零。若
$$
       Y-\Omega_\infty k E\ \ge\ (1+2\Omega_\infty)k+C_1+C_2,       \tag{1}
$$
则上述分解存在。可用较宽的 $C_1+C_2\le2\max(1,\Omega_\infty k R^2-1)$。在 $R^2\to0$ 时，式 (1) 的整组余量系数趋于 3。

**证明。** 对任意整数 $l\ge3$，在[按能量分解](ENERGY_CLIQUE_ZH.md)第 1 节中以 $l$ 代 $l_0$，写 $L=1-1/l$。化简原来的常数得
$$
 D=a/L,\quad v=c a(1+a)/(L-a)^2,\quad
 \Omega(l)^{-1}=\frac{1-R^2}{1+a}
   \left[L(L-a)-\frac{L}{L-a}c a(1+a)\right].
$$
由 $L\ge2/3,\ a\le1/20$ 有 $D<1,\ v<1$。极限也满足这些不等式，且 $\Omega_\infty\ge1$。相减得
$$
 \frac l{\Omega_\infty}-\frac l{\Omega(l)}
 =\frac{1-R^2}{1+a}\left[
     2-a-\frac1l+\frac{c a^2(1+a)}{(L-a)(1-a)}
                              \right]\le2 .                    \tag{2}
$$
确实 $c a(1+a)\le(2/3-a)(1-a)$。这些比较在 $a=1/20$ 检查即可。

对所有标签按边际 $y_i$ 用[带权两两独立上限](WEIGHTED_CAP_ZH.md)，使所选集合 $S$ 满足
$$
  m-\Omega_\infty k\sum_{i\in S}\|z_i\|^2
       \ge Y-\Omega_\infty k E-C_1-C_2,\qquad m=|S|.
$$
由 (1)，$m\ge3k$。对这个集合取 $l=\lfloor m/k\rfloor\ge3$，由 $m/k<l+1$ 及 (2)，
$$
 \sum_{i\in S}\|z_i\|^2
 \le\frac{m/k-1}{\Omega_\infty}-2
 <\frac l{\Omega_\infty}-2\le\frac l{\Omega(l)}.
$$
所以可以在 $S$ 上用等权分解。对子集的非归一化分解取平均时，每条边正好乘回 $y_i y_j$，证明完成。所有系数对 $R^2$ 的估计只须取一个共同上界，若用上界则抽样代价中的 $\Omega_\infty$ 也按该上界计算。
