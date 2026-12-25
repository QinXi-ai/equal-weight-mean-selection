# 相邻层解析律只需两个排序和条件

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

这是[阈值证明第 5 节](THRESHOLD_LIFT_ZH.md)的加强。适用于任意维数、整数预算和一个补齐计数的锚点。它不要求其他标签的目标分别落在同一区间内。

## 1. 两个条件

取 $j\ge1,\ p=j+1\le n,\ 2p\le d$。记 $D=d-2j-1,\ \delta=jp/(dD),\ \alpha=1+b/n,\ \kappa=2b-\alpha$。设 $b>0$ 满足
$$
 \delta\kappa\ \ge\ (bj/D-\delta)^2. \tag{1}
$$
相邻层系数 $b=nL(d,n,j)$ 满足等号。对更大的 $b$ 应直接核对 (1)，它有上下两个根。令
$$
 S=\frac{(d-1)b}D,\qquad
 l=\frac{j(d-j)}{d(d-1)b},\qquad h=\frac{p(d-p)}{d(d-1)b}.
$$
将除锚点以外的 $d$ 个非负目标按升序写成 $t_{(1)}\le\cdots\le t_{(d)}$，假设 $\sum t_i\le n$。若
$$
 \boxed{\quad
 \frac1p\sum_{i=1}^{p}t_{(i)}\ge l,\qquad
 \frac1{d-j}\sum_{i=j+1}^{d}t_{(i)}\le h ,
 \quad} \tag{2}
$$
则存在只使用尾部总数 $j,p$ 的二元计数律，且 $M\preceq bQ$。若希望在一批 $b$ 上同时使用此结论，可将 (2) 的 $l$ 取为该批最大的 $l$，$h$ 取为最小的 $h$。

## 2. 显式概率

令 $\nu_i=S t_i-\delta$，$w_i=d\nu_i-j$。此前的随机排列构造在每个 $0\le w_i\le1$ 时都成立。现在直接为子集 $A$ 指定概率
$$
 \pi(A)=
 \begin{cases}
 \displaystyle\frac{\sum_{i\notin A}(1-w_i)}{(d-j)\binom d j},
            & |A|=j,\\[4pt]
 \displaystyle\frac{\sum_{i\in A}w_i}{p\binom d p},
            & |A|=p,\\
 0,&\text{其余}.
 \end{cases}\tag{3}
$$
因为 $w_i=dS(t_i-l)$ 且 $1-w_i=dS(h-t_i)$，式 (2) 恰好等价于每个概率非负。各层概率之和分别为 $1-\sum w_i/d$ 和 $\sum w_i/d$。即使若干 $w_i$ 在 $[0,1]$ 外，式 (3) 仍是有效的概率律。

令 $B=\mathbf1_A$，锚点取 $n-|A|$。有
$$
 \mathbb E B_i=\nu_i,\qquad
 \mathbb E B_i B_k=\frac j{d-1}(\nu_i+\nu_k)-\frac{jp}{d(d-1)}
                   \quad(i\ne k).\tag{4}
$$
事实上，$w\in[0,1]^d$ 时 (3) 正是按排列抽取前 $j$ 个标签，再按第 $p$ 个标签的参数决定是否增加一次所得的子集分布。此时 (4) 从排列对称性得到。两边关于 $w$ 都是仿射式，故恒等式对全部 $w\in\mathbb R^d$ 成立。

令 $s=bj/D$，则 $S=b+2s$。在尾部主块上用 (4) 得
$$
 bQ-M=
 \begin{bmatrix}t&\mathbf1\end{bmatrix}
 \begin{bmatrix}
  2S-\alpha&-(\delta+s)\\
  -(\delta+s)&\delta
 \end{bmatrix}
 \begin{bmatrix}t&\mathbf1\end{bmatrix}^{\mathsf T}. \tag{5}
$$
中间矩阵的右下元为正，行列式正好是 (1) 的左端减右端。因此 (5) 半正定，按零行和恢复锚点后仍半正定。

例如 $d=9,n=4,j=2,b=2/3$ 时，区间为 $[7/24,3/8]$。取一个尾目标 $1/5$，其余八个都取 $7/20$，锚点补 1。最小三个目标平均为 $3/10$，最大七个平均为 $7/20$。所以 (2) 成立，虽然最小目标低于 $7/24$。

## 3. 盒外必须有可量化的偏离

令 $\operatorname{dist}(x,[l,h])$ 是到区间的距离。若 (2) 不成立，则对任意 $z\in[l,h]$，
$$
 \sum_{i=1}^d(t_i-z)^2>
 \min\{p(z-l)^2,\ (d-j)(h-z)^2\}. \tag{6}
$$
这是在违反平均条件的一侧对相应子集用 Cauchy 不等式。相比只知道一个坐标离开区间，该证据在两侧分别多出因子 $p$ 和 $d-j$。特别地，可取 $z$ 为相邻层等号目标 $p/(db+p)$，只要它在 $[l,h]$ 内。

对任意 $l<L<h$ 和 $2\le k\le p$，若最小 $p$ 个目标的平均低于 $l$，则
$$
 t_{(k)}<L\quad\text{或}\quad
 t_{(1)}<l-\frac{p-k+1}{k-1}(L-l).
$$
否则前 $k-1$ 项使用第二个下界，其余 $p-k+1$ 项使用 $L$，总和已达 $pl$。对最大 $d-j$ 项有完全对称的版本。由此可分别对多个偏离位置和单个更明显的偏离位置做截断插值。这个判据只减少需要验证的区域，单凭 (2) 未覆盖所有目标。
