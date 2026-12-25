# 两个有限的联合取样引理

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

下面两条引理分别处理共同的负相关和其余的成对修正。没有最小正概率的假设。它们给出[显式线性余项](EXPLICIT_ONSET_ZH.md)的两个概率论步骤，也可单独用作单锚点的充分判据。

## 1. 秩一负相关

给定 $s$ 个二元标签的均值 $y_i\in[0,1]$，以及实系数 $v_i$。先假设 $v_i\ge0$。对 $A\ge1$ 定义
$$
 f_A(y)=\frac{A-\sqrt{A^2-4y(1-y)}}2 .
$$
令 $y_0=\lceil\sum y_i\rceil-\sum y_i$。若
$$
 \sum_{i=0}^s f_A(y_i)\le A,\qquad 0\le v_i\le f_A(y_i)\quad(1\le i\le s), \tag{1}
$$
则有同一个二元联合律实现
$$
 \mathbb E B_i=y_i,\qquad \operatorname{Cov}(B_i,B_j)=-v_i v_j\qquad (i\ne j).
$$
有负系数时，先将相应的 $y_i$ 换成 $1-y_i$、将 $v_i$ 换成 $|v_i|$，再检验 (1)。还原时翻转这些二元变量。

**证明。** 加入均值为 $y_0$ 的一个临时标签。再加足够多对均值为 $u,1-u$ 的标签，使均值总和为整数 $k\ge2$。后加标签贡献的 $f_A$ 总量随 $u$ 从 0 变到 $1/2$ 而连续地从 0 增至任意所需量以上。选取恰好补足 $A$ 的 $u$。应用[固定总数定理](FIXED_SIZE_ZH.md)，取 $\gamma=\lambda=1$，便有协方差 $-f_A(y_i)f_A(y_j)$。忘掉全部临时标签。对每个保留的坐标，独立地以概率 $v_i/f_A(y_i)$ 保持原值，其余时候用独立的同均值 Bernoulli 变量刷新。分母为零的坐标直接取常值。协方差即为所需。

**方便的统一版本。** 设 $s\le N,\ N\ge2$，取
$$
 A=(N+1)/(2\sqrt N) .
$$
有 $(N+1) f_A(1/2)= A$，因为 $\sqrt{A^2-1}=(N-1)/(2\sqrt N)$。因此 (1) 的求和条件自动成立。用 $f_A(y)\ge y(1-y)/A$ 以及 $A^2\le(N+3)/4$，足够要求
$$
 |v_i|\le 2y_i(1-y_i)/\sqrt{N+3}. \tag{2}
$$
更精确地，令 $A=\sqrt{\lfloor (N+1)^2/4\rfloor/N}$，则在将 $s+1$ 个坐标补零至 $N+1$ 后，用凹性和总和为整数，仍有 $\sum f_A(y_i)\le A$。这一改进只在 $A\ge1$ 时使用。下文只使用 (2)。

## 2. 任意有限输出与稀有事件

设一组位置随机出现，附有状态 $S$，可以包含其他信息。每个出现的位置 $i$ 需要一个有限集上的输出，条件边缘为 $p_i(S)$。令 $b_i$ 为预先选定的严格正概率向量。设
$$
 0\le c_i(S)\le1,\qquad p_i(S)\ge c_i(S)b_i
$$
逐项成立。记 $\mathbb E_{ij}$ 为给定 $i,j$ 都出现的条件期望。只讨论共同出现概率为正的对。给定希望补入的平均条件协方差矩阵 $G_{ij}=G_{ji}^{\mathsf T}$，零行和、零列和，并取上界
$$
 |G_{ij}(x,y)|\le d_{ij} b_i(x)b_j(y),\qquad d_{ij}=d_{ji}\ge0 .
$$
定义
$$
 r_i(x)=\min\{1,(1-b_i(x))/b_i(x)\},\qquad
 a_i=\sum_x b_i(x)r_i(x)=\min\{1,2(1-\max_x b_i(x))\}.
$$
若对每条 $d_{ij}>0$ 的边有
$$
 d_{ij}+
 \sum_{\ell\ne i,j}\Pr(\ell\text{ 出现}\mid i,j\text{ 出现})\,
 a_\ell(d_{i\ell}+d_{j\ell})
 \ \le\ \omega\,(\mathbb E_{ij}c_i c_j)^2,\quad 0<\omega\le1 , \tag{3}
$$
则可以在占总概率 $\omega$ 的独立分支内选取同一个联合律，保持各状态的边缘 $p_i(S)$，并使
$$
 \omega\,\mathbb E_{ij}\big[\operatorname{Cov}(\text{输出 }i,\text{输出 }j\mid S)\big]=G_{ij}.
$$
输出用单位向量表示。其余分支若保持相同条件边缘，则平均条件协方差直接相加。

**证明。** 零行列和依次给出四种界，分别在两个变量上用本身或其补集。因此
$$
 |G_{ij}(x,y)|\le d_{ij} b_i(x) r_i(x)b_j(y) r_j(y). \tag{4}
$$
出现时，独立地以概率 $c_i a_i$ 将位置放进活动集合，活动位置的边缘为 $q_i(x)=b_i(x)r_i(x)/a_i$，其余位置按剩余概率独立抽取。这合法，因为 $c_i a_i q_i\le c_i b_i\le p_i$。若 $a_i=0$，该位置没有非零修正，不让它活动。可先把对应的 $d_{ij}$ 全部改为 0。

在活动集合的所有正边上，独立放置速率为 $d_{ij}$ 的指数时钟。每条比两端其余关联边都先响的边入选，得到一个匹配。记给定 $i,j$ 出现时该边入选概率为 $\pi_{ij}$。若两端都活动，给定活动集合后的概率是 $d_{ij}$ 除以两端关联边总速率，所求边只计一次。将端点的两次活动抛币先积分掉，记
$$
 Y=d_{ij}+\sum_{\ell\ne i,j}\mathbf1_{\ell\text{ 活动}}(d_{i\ell}+d_{j\ell}).
$$
得到
$$
 \pi_{ij}=a_i a_j d_{ij}\,\mathbb E_{ij}(c_i c_j/Y)
 \ge a_i a_j d_{ij}\frac{(\mathbb E_{ij}c_i c_j)^2}{\mathbb E_{ij}Y}
 \ge a_i a_j d_{ij}/\omega .
$$
第一步不等式用 Cauchy 与 $0\le c_i c_j\le1$，最后一步用 (3)。选中边的联合表取
$$
 q_i q_j^{\mathsf T}+G_{ij}/(\omega\pi_{ij}).
$$
由 (4) 非负且边缘不变。不同配对与所有单点在给定活动集合和匹配后独立。条件于 $S$ 的活动抛币相互独立，匹配不改变给定抛币结果的边缘。因此不含修正的基准项积分后就是 $p_i p_j^{\mathsf T}$，而修正项积分并乘 $\omega$ 后正好是 $G_{ij}$。证毕。

这里使用 $a_\ell$ 给所有与 $\ell$ 相邻的速率加权。若某个位置除主输出之外的总概率为 $z_\ell$，就有 $a_\ell\le2 z_\ell$。因此靠近确定性的位置即使有很多个，也可以按它们的总概率估计代价。
