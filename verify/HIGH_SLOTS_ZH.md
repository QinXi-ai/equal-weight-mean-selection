# 多高标签的三个系数

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

同一组低端点只需求一个有理可行性系统，就有机会覆盖高权重的整个单纯形。下文给出这种做法的充分性证明。个别轮廓若没有找到解，可以在该轮廓上单独改用[原始 Bernstein 展开](THRESHOLD_LIFT_ZH.md)。目前没有断言一个系统对任意参数都可行。

## 1. 一个带给定协方差的取整定理

令 $p_i,y_i\ge0$，$R=\sum p_i$ 为正整数，$T=\sum y_i\ge1$。写 $\phi(t)=\{t\}(1-\{t\})$。若逐坐标有
$$
       p_i\ge y_i,\qquad \phi(p_i)\le y_i(1-y_i/T),                    \tag{1}
$$
则存在非负整数向量 $K$，使
$$
 \sum K_i=R,\qquad \mathbb E K=p,\qquad
 \operatorname{Cov}K=\operatorname{diag} y-yy^\top/T.                \tag{2}
$$
不要求 $y_i\le T/2$。当 $R=1$ 时 $p=y$，直接用类别抽样。下面设 $R\ge2$。

令 $B=\sqrt T\ge1$，$f_b(u)=(b-\sqrt{b^2-4u(1-u)})/2$。对每个 $p_i$ 拆成若干个在 $[0,1]$ 内的数 $u_{ij}$，使 $s_i(B)=\sum_j f_B(u_{ij})$ 从下方任意接近 $y_i/B$。事实上，把整数部分拆成 1 并保留余数，由 (1) 得
$$
 s_i(B)\le\min(y_i,T-y_i)/B\le y_i/B .
$$
若把 $p_i$ 平分成 $N$ 份，则 $Nf_B(p_i/N)\longrightarrow p_i/B\ge y_i/B$。把两种拆分都补零到同一长度后线性插值，原和不变，$s_i(B)$ 连续，因此可以达到或从下方逼近目标。$B=1$ 时对 $N\ge2p_i$ 已经达到极限，所以这时可以全部取等。

若 $\sum_i s_i(B)=B$，直接用[固定总数定理](FIXED_SIZE_ZH.md)的 $\gamma=1,\ k=R$ 情形，令拆分坐标上的边际为 $u_{ij}$。聚合后组间协方差为 $-s_i(B)s_j(B)$，各对角由固定总数决定，给出 (2)。

若只能逼近，则 $B>1$。设 $\delta=B-\sum_i s_i(B)>0$ 趋于零。沿每一组拆分，$s_i(b)$ 在 $b\ge1$ 连续且不增。只要 $\delta<B-1$，就有 $b\in[B-\delta,B]$ 满足 $\sum_i s_i(b)=b$，因为区间左端的和至少为 $B-\delta$。并且
$$
 0\le s_i(b)-s_i(B)\le b-(B-\delta)\le\delta.
$$
对该 $b$ 使用同一固定总数定理再聚合。所有聚合律均落在同一个有限集合 $\{K\ge0:\sum K_i=R,\ K_i\in\mathbb Z\}$ 的概率单纯形中，取收敛子列得到 (2)。这也处理了 $y_i=p_i>0$ 的极限。

**等方差推论。** 有 $H\ge2$ 个坐标，$1/H\le a\le1-1/H$。若每个 $p_i\ge a$ 且 $\phi(p_i)\le v=a(1-a)$，给定整数总数时可以实现
$$
       \operatorname{Cov}K=\frac{Hv}{H-1}
       \left(I-\frac{\mathbf1\mathbf1^\top}H\right).               \tag{3}
$$
取 $y_i=Hv/(H-1)\le a$ 即可，此时 $T=H^2v/(H-1)\ge1$。

## 2. 给定剩余预算的高组分布

给定 $H\ge2$、整数 $R\ge0$，$w$ 为任意 $H$ 维概率向量。考虑下面三个系数 $a,C,Q$ 决定的条件律
$$
\begin{aligned}
 \mathbb E K_i&=a+\beta w_i,\\
 \mathbb E K_iK_j&=C+L(w_i+w_j)+Qw_iw_j \quad(i\ne j),\\
 \mathbb E(K_i)_2&=S w_i+Qw_i^2,\\
 \beta&=R-Ha,\qquad L=(R-1)a-(H-1)C,\qquad
 S=(R-1)\beta-(H-2)L-Q .                                         \tag{4}
\end{aligned}
$$
最后一行是总数 $R$ 给出的行和条件。$H=2$ 时只出现 $C+L=(R-1)a$，可一律记 $C=0$。以下每个构造均由真实非负整数计数实现 (4)。

**指定一个高标签。** 任取 $0\le j\le\min(H-1,R)$ 的整数，按 $w$ 抽一个标签，放 $R-j$ 个单位在它上面，其余 $H-1$ 个标签中均匀选 $j$ 个各给 1。得到
$$
 a=\frac j{H-1},\qquad C=\frac{a(j-1)}{H-2}\quad(H>2),\qquad Q=0.
$$
这里允许 $j=R$，此时选出的指定标签计数为零。

**均匀子集及额外抽取。** 取 $0\le J\le\min(H,R)$，均匀选 $J$ 个标签各给 1，独立按 $w$ 再抽 $D=R-J$ 次。此时 $a=J/H$，$C=a(Ha-1)/(H-1)$，$Q=D(D-1)$。

**等分再舍入。** 取整数 $l\ge2,D\ge0$，使
$$
    a=(R-D/l)/H,\qquad 1/H\le a\le1-1/H,\qquad l|1-2a|\le1 .
$$
先独立按 $w$ 抽 $D$ 次，记次数为 $N_i$。取 $p_i=a+N_i/l$。由于小数部分落在间距 $1/l$ 的格点上，且 $a$ 与 $1-a$ 之间的开区间长度不超过 $1/l$，没有小数部分严格落在该区间内，故 $\phi(p_i)\le a(1-a)$。总和为 $R$，条件于 $N$ 使用 (3)。现在
$$
 C=a^2-\frac{a(1-a)}{H-1}=\frac{a(Ha-1)}{H-1},\qquad
 Q=\frac{D(D-1)}{l^2}.
$$
具体地，条件于 $N$ 时异项矩为 $p_ip_j-v/(H-1)$，对角阶乘矩为 $p_i^2-p_i+v$。代入多项分布矩就得到 (4)。$H=2$ 时仍采用 $C=0$ 的记法。

**两个高标签的额外构造。** $H=2,\ R\ge1$ 时可用 $a=1/2,\ Q=(R-1)^2$。对第一个计数要求均值 $m=1/2+(R-1)w_1$、阶乘二阶矩 $u=(R-1)^2 w_1^2$。对 $j=0,\ldots,R-1$，
$$
                u-2jm+j(j+1)=((R-1)w_1-j)^2\ge0 .
$$
且 $u\le (R-1)m$。前者保证 $u$ 不低于相邻整数舍入的值，后者保证不超过在 $0,R$ 两端混合的值。两种舍入再混合即可，另一个标签补齐预算，直接得到 (4)。

## 3. 接回目标矩

沿用[阈值构造式 (1)](THRESHOLD_LIFT_ZH.md)的记号。低标签分组，每组 $k_g$ 个相同端点 $(t_g,z_g)$。设低组计数 $r_g\in\{0,\ldots,k_g\}$，$R=n-\sum r_g\ge0$。给定一组 $r$ 和一份 (4) 的条件律，低组内部独立均匀取 $r_g$ 个不同标签。证书对这样的原子取非负混合，权重与 $w$ 无关。所需等式只有总权重 1 及
$$
\begin{aligned}
 \mathbb E r_g&=k_g(\alpha t_g+z_g)/2,\\
 \mathbb E [r_g(r_h-\mathbf1_{g=h})]
 &= k_g(k_h-\mathbf1_{g=h})(t_g z_h+z_g t_h)/2,\\
 \mathbb E a&=\theta,\qquad
 \mathbb E(r_g a)=k_g(\eta t_g+\theta z_g)/2,\\
 \mathbb E C&=\theta\eta\quad(H\ge3),\qquad
 \mathbb E Q=XY-\sum_g k_g d_g .                                  \tag{5}
\end{aligned}
$$
当 $g=h,k_g=1$ 时对应行恒为零。用 (5) 依次确定 $\mathbb E R,\mathbb E R^2,\mathbb E(Ra)$，故 (4) 中其余系数的平均值也确定。具体说，先由低组行和得到 $\mathbb E(r_g\beta)$，总均值给出 $\mathbb E\beta$。异项高组的线性项由 $\mathbb E[(R-1)a]$ 及 $\mathbb E C$ 给出，$H=2$ 时只需前者。高组行和最后确定对角阶乘矩的一次项。目标矩自身满足同一组行和，所以 (5) 恢复全部高权重多项式，包括 $w$ 在单纯形边界时的值。

## 4. 证书覆盖和重放

[重放器](slots.py)将所有高标签数从 $d+1$ 枚举到 2。右端点视为权重零的高标签，左端点用[零标签恢复](CLUSTER_ZH.md)处理，故低端点只枚举中间点的多重集。相邻层情形下若第一层单锚点网格包含多高网格的所有切点，它的多边形就在多高多边形内，右端面由 $H=2$ 覆盖。否则保留第一层的单独右端面证书。其余单锚点区域仍按[嵌套网格](NESTED_ZH.md)处理。

[搜索程序](slot_build.py)只用浮点算法提议基。每个直接记录保存公共权重分母、各低组计数、三个有理数的分子分母以及正整数权重。重放时直接从三个有理数反推构造的整数条件，不读取浮点解。当使用等分舍入且 $E=R-Ha>0$ 时，$l=E/(E^2-Q)$，必须为整数并有 $lE\in\mathbb Z$。$E=0$ 的情形并入均匀子集。混合等式全部清分母逐项核验。若记录改为一个整数次数，重放器校验该轮廓的全部 Bernstein 系数，包括单正指标顶点。两种形式恢复的是同一组目标矩，所以可以按轮廓独立选择方法。
