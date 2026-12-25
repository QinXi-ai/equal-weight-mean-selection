# 从连续目标到有限计数律

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

这套构造把全部目标质量和所有欧氏几何的上界化成有限个有理线性系统。对一个固定预算，一张差分证书还可同时覆盖无穷多个维数。定理的使用范围由已核验的系统决定。本文不假设这些系统在任意参数下都自动可行。

## 1. 尺度与常数

取 $n\ge2$，保均值最小化方差，取顶点并补零后用 $m=d+1$ 个标签即可。记 $x_i=np_i$，$\sum_i x_i=n$。令

$$
 Q(x)=\operatorname{diag}x-xx^{\mathsf T}/n,\qquad
 M=\mathbb E(K-x)(K-x)^{\mathsf T}.
$$

只要计数律满足 $K\in\mathbb Z_{\ge0}^m,\sum K_i=n$ 且 $M\preceq bQ(x)$，对任意点矩阵取迹便得原尺度上界 $b/n$。零目标在这样的概率律下必有零计数。下文记

$$
 \alpha=1+b/n,\qquad \kappa=2b-\alpha,\qquad
 s=\frac{n}{2n-1},\quad b_{\rm reg}=\frac{m-n}{m-1}.
$$

候选系数记为 $b_* = nE(d,n)$，$E$ 取原稿式 (110)–(111) 的最大值。参数 $b$ 可等于 $b_*$，也允许在不接触等号的区域用略小的有理数。各个非正单纯形分支的下界和等号邻域在第 5 节统一给出。

## 2. 一对参数给出完整二阶矩

先设 $s<b<1,\ b\ge b_{\rm reg}$。定义

$$
 \theta=\frac{1-b}{1-b/n},\quad \eta=1-b,\quad
 f(t)=\frac{t}{1-2t},\quad z(t)=\kappa f(t).
$$

则 $0<\theta<1/2,\ \theta\le n/m,\ z(\theta)=\eta$。把 $x_i\le\theta$ 称为低标签，其余称为高标签。若没有高标签，必有 $x_i=\theta=n/m$，在全部 $n$ 元子集上均匀抽取即可。设高标签数 $H\ge1$。令 $w$ 支撑在高标签，真实目标上冻结为

$$
 w_h=(x_h-\theta)/X,\qquad X=n-H\theta-\sum_{\rm low} t_i,\quad t_i=x_i.
$$

有 $X>0$，$w$ 为概率向量。在每个低标签上引入 $z_i=z(t_i)$，并设

$$
 Y=n-b-H\eta-\sum_{\rm low}z_i,\qquad
 x_h=\theta+X w_h,\qquad z_h=\eta+Yw_h.
$$

为做插值，后面还会允许独立的虚拟参数对 $(t_i,z_i)$。每次变化低标签的参数后都重新计算 $X,Y$，保持 $w$ 不变。始终有 $\sum x_i=n,\ \sum z_i=n-b$。

令 $\mathbf e_i$ 为标准基。规定期望 $\mu$ 和原始二阶矩 $U$ 为

$$
 \begin{split}
 d_i&=t_i z_i+(\kappa t_i-z_i)/2,\\
 \mu&=(\alpha x+z)/2,\\
 U&=b\operatorname{diag}x+(xz^{\mathsf T}+zx^{\mathsf T})/2
          -\sum_{\rm low}d_i(\mathbf e_i-w)(\mathbf e_i-w)^{\mathsf T}.
 \end{split} \tag{1}
$$

其结构给出以下恒等式。

* $U\mathbf1=n\mu$ 且 $\sum\mu_i=n$。每个低标签有 $U_{ii}=\mu_i$。
* 真实目标上 $d_i=0$。如果 (1) 由真实计数律实现，则 $M=U-\mu x^{\mathsf T}-x\mu^{\mathsf T}+xx^{\mathsf T}=bQ(x)$。
* 固定 $w$ 后，$\mu,U$ 对每个低标签的两个参数联合仿射。事实上，$x$ 对 $t_i$ 的系数与 $z$ 对 $z_i$ 的系数都是 $\mathbf e_i-w$，乘积项在 (1) 中被精确消去。这是从有限个端点覆盖整个目标区域的关键。

在九维预算四专门笔记中，字母 $z$ 表示此处 $z$ 的六倍。该格 $\kappa=1/6$。通用程序为减少分母，输入的曲线点对是 $(t,f(t))$，进入 [universal.py](universal.py) 后才乘以 $\kappa$。

## 3. 低标签多边形和高标签的 Bernstein 系数

取 $0=g_0<\cdots<g_q=\theta$。用两个曲线端点和相邻切线的交点组成 $P(G)$。对相邻分点 $a,c$，交点的 $(t,f)$ 坐标为

$$
 \left(\frac{a+c-4ac}{2(1-a-c)},\,\frac{a+c}{2(1-a-c)}\right).
$$

曲线为凸函数，故在端点割线以下、所有切线以上，整段都在 $P(G)$ 的凸包内。每个标签独立取一个凸组合，按乘积权重混合端点律，由 (1) 的分别仿射性恢复真实目标矩。此步骤只在线性空间中对矩做插值。虚拟端点处并不要求 $M=bQ$。

固定所有低标签端点后，(1) 在高标签比例 $w$ 上次数至多二。取整数 $D\ge2$，对每个多重指标 $r_h\ge0,\sum_h r_h=D$，按

$$
 1\longmapsto1,\qquad w_h\longmapsto r_h/D,\qquad
 w_hw_\ell\longmapsto\frac{r_h(r_\ell-\mathbf1_{h=\ell})}{D(D-1)}
 \tag{2}
$$

获得一个系数。若每个系数均由真实计数律实现，按 $r\sim\operatorname{Multinomial}(D,w)$ 混合即可。式 (2) 的每个单项式都被精确恢复。混合次数 $D$ 与实际预算 $n$ 互相独立，可以随低端点多重集选择。

若 $r_h=0$，该标签与低端点 $(\theta,\eta)$ 可互换，因为 $d_h=0$ 且含 $w_h$ 的项全部消失。于是可以把所有取该端点的低标签先并入高组，给它们比例零。此时一次只需枚举正指标的无序分拆和低标签的多重集。先证明只有一个正指标的所有系数。当多个高标签的展开中只留下一个正指标时，必有至少一个尾坐标等于 $\theta$。这一事实用于下一节的等号处理。

### 系数的逐项公式

记 $q=XY-\sum_{\rm low}d_i$，$P_h=r_h/D$，$P_{h\ell}$ 为式 (2) 的二次项。低标签的均值为 $(\alpha t_i+z_i)/2$，二元，两个不同低标签的乘积期望为 $(t_i z_j+z_i t_j)/2$。其余系数如下。

$$
\begin{aligned}
 \mu_h&=\theta+(\alpha X+Y)P_h/2,\\
 U_{ih}&=[\eta t_i+\theta z_i+(t_iY+Xz_i+2d_i)P_h]/2,\\
 U_{h\ell}&=\theta\eta+(\eta X+\theta Y)(P_h+P_\ell)/2+qP_{h\ell}
       \quad(h\ne\ell),\\
 U_{hh}-\mu_h&=[\eta X+\theta Y+(\kappa X-Y)/2]P_h+qP_{hh}.
\end{aligned} \tag{3}
$$

这些公式是 [universal.py](universal.py) 的输入。每条等式源于 (1) 的双线性展开及 (2)。

## 4. 怎样核验一条分组计数律

把相同低端点聚成一组，把相同高指标聚成一组。组 $g$ 有 $m_g$ 个标签，记组总数为 $J_g$。列枚举 $\sum_g J_g=n$，每个低组满足 $J_g\le m_g$。非负权重匹配总概率 1、$\mathbb E J_g$、$\mathbb E J_g J_h$ 和 $\mathbb E J_g(J_g-1)$。若低组只有一个标签，其阶乘矩自动为零。组内用独立均匀置换，低组取互异标签。

若高组 $g$ 有至少两个标签，还需实现组内指定的对角阶乘和 $B_g=\sum_{i\in g}(U_{ii}-\mu_i)$。给定 $J_g=m_ga+c,\ 0\le c<m_g$，均分时的对角阶乘和为 $A_g(J_g)=m_g a(a-1)+2ac$，集中时为 $J_g(J_g-1)$。加一列非负松弛变量核验

$$
 \mathbb E A_g(J_g)\le B_g.
$$

上界 $B_g\le\mathbb E J_g(J_g-1)$ 由该组不同标签的指定乘积期望非负得到。于是在均分和集中之间用固定概率混合，即可实现准确的 $B_g$。再独立均匀置换恢复每个坐标及每个坐标对。高组仅有一个标签时，组总数的阶乘矩已给出所需对角。故证书确实给出合法计数分布。

## 5. 相邻层等号处的解析律

对 $j\ge1,\ p=j+1\le n,\ 2p\le d$，令 $D_0=d-2j-1$，$\beta=nL(d,n,j)$ 是原稿式 (110) 的相邻层系数。记

$$
 \delta=\frac{jp}{dD_0},\quad S=\frac{(d-1)\beta}{D_0},\quad
 t_*=\frac{p}{d\beta+p},\qquad
 l=\frac{j(d-j)}{d(d-1)\beta},\quad
 h=\frac{p(d-p)}{d(d-1)\beta}.
$$

对下文使用的各格，$\beta>s$，$\beta j/D_0>\delta$，并有
$$
 (\beta j/D_0-\delta)^2=\delta(2\beta-1-\beta/n).
 \tag{4}
$$
直接代入 $\beta$ 的二次方程即可核验。[preceding.py](preceding.py) 以有理隔离区间核验所选分支、其余分支比较、$j+1/2<dt_*<n$ 和 $l<t_*<h$。正单纯形分支与内部支并列的 $(9,4),(12,5)$ 分别取 $j=2,3$，此时 $t_*=1/3,\ \beta=2/3$，可直接代入。

若除一个锚以外的 $d$ 个坐标 $t_i$ 都在 $[l,h]$，设 $\nu_i=S t_i-\delta$，此时 $0\le d\nu_i-j\le1$。均匀随机排列尾标签，前 $j$ 个必取。当第 $j+1$ 个标签为 $i$ 时，以概率 $d\nu_i-j$ 取它。其余预算由锚补齐。计数 $B$ 有

$$
 \mathbb E B_i=\nu_i,\qquad
 \mathbb E B_iB_k=\frac j{d-1}(\nu_i+\nu_k)-\frac{jp}{d(d-1)}
 \quad (i\ne k).
$$

用 (4) 或直接展开，尾部主块上的差为

$$
 \beta Q(t)-M(t)=(2S-1-\beta/n)
 (t-t_*\mathbf1)(t-t_*\mathbf1)^{\mathsf T}\succeq0.
 \tag{5}
$$

例如令 $v=jS/(d-1)$，则 $S-\beta=2v$，$(2S-1-\beta/n)t_*=\delta+v$，$(2S-1-\beta/n)t_*^2=\delta$。两端通过零行和补全，得到整个矩阵界。

**尖锐性。** 对 $t=t_*\mathbf1$，式 (5) 取矩阵等号。取尾度量 $I+\rho\mathbf1\mathbf1^{\mathsf T}$，其中 $\rho=(1-2t_*)/(2dt_*-2j-1)>0$。固定尾总数 $J$，用 $\sum B_i^2\ge J$ 得代价下界 $J(1-2t_*)+d t_*^2+\rho(J-dt_*)^2$，在 $J=j,j+1$ 同取最小。上述概率律全由最近选择组成，所以给出原尺度下界 $\beta/n$。

**补齐其余目标。** 在 $s<b\le\beta$ 下取有理网格和 $[L,R]\subset[l,h]$，使 $0<L<R<\theta$。若只有一个正指标，九维笔记第 3 节的办法适用于一般 $d$。在 $[L,R]^d$ 用式 (5)。余下至少一个尾标签落在 $[0,L]$ 或 $[R,\theta]$，对这一标签用截短的切线多边形，其他标签用整个 $P(G)$。多高标签展开只用完整多边形。其单正指标系数包含尾点 $\theta$，必已包含在截短分支的端点证书内。此处没有对式 (5) 的偏差余量做跨区域插值。

## 6. 标量区域和正单纯形下界

$d\le3$ 可补零到四个标签。对 $n\ge3$ 和 $b=s$，$\kappa=0$。取 $\theta=1/2,\eta=1-b$，低标签 $z_i=0$，只用端点 $(0,0),(1/2,0)$，高标签仍按 (1) 构造。至少有一个高标签。高标签在零指标时取 $(1/2,\eta)$，须保留为高标签。[scalar.py](scalar.py) 对 $D=2n-1$ 的非负整数分拆逐项验算，允许零指标。标量下界取两标签目标 $1/2,n-1/2$，最近误差平方至少 $1/4$，所以计数比为 $s$。

若 $\beta=b_{\rm reg}$，取 $m$ 个标准基向量并在其仿射空间中令 $x_i=n/m$。由 $\sum_i K_i^2\ge n$，正单纯形实现原尺度下界 $\beta/n$。各格相邻层是否为最大值，也可由这一上界与原稿相邻层下界直接夹得。

## 7. 一张证书覆盖无穷维数

固定预算 $n$，取 $\beta=b=b_{\rm reg}$，且标签数 $m\ge N>2n$。只取两条端点切线。多边形的三个 $(t,f)$ 点为
$$
 (0,0),\qquad (\tau,\tau),\quad \tau=\frac{n}{2(m-n)},\qquad
 (\theta,f(\theta)),\quad \theta=\frac nm .
$$
记三种低点的个数分别为 $o,k,g$，有效高指标个数为 $L$，则 $m=k+g+o+L$。此时
$$
 \eta=\frac{n-1}{m-1},\qquad \kappa=\frac{(n-1)(m-2n)}{n(m-1)}.
$$
唯一可能非零的低点校正为 $d_i=\kappa\tau^2$。由于
$$
 (\theta-\tau)(\eta-\kappa\tau)=\kappa\tau^2,
$$
且 $X=k(\theta-\tau)+o\theta,\ Y=k(\eta-\kappa\tau)+o\eta$，有 $q=XY-k\kappa\tau^2\ge0$。因而 (3) 的组内不同高标签乘积矩在所有参数上非负。

固定高指标分拆。对 $(k,g,o)$ 的任一坐标，若让 $k$ 或 $g$ 无界增长，要求它的起始值至少为 $n$。在这样的区域内，所有分组计数列及松弛列的系数矩阵 $A$ 不变，因为低组总数最多为 $n$。零标签忽略。令 $Y_0(k,g,o)$ 为全部目标矩和松弛行右端，第一项为 1。则
$$
 m(m-1)(m-n)^2Y_0(k,g,o)
$$
是总次数至多四的向量多项式。确实，$x$ 类单点的分母至多为 $m$ 或 $m-n$，$z$ 类为 $m-1$ 或 $(m-1)(m-n)$，其中分子分别为常数或一次式。$X,Y$ 通分到 $m(m-n)$ 与 $(m-1)(m-n)$ 后分子至多二次。对低组的均值和二阶矩分别额外乘一次与二次的组个数，再用 (3) 即得上述总次数界。

取额外因子 $\prod_{v\in V}(m-v)$，其中每个 $v<N$。将右端乘以合并后正分母得到向量多项式 $W$，总次数至多 $a=4+|V|$。取区域基点 $c$ 和任意允许的非负整数增量向量 $h$，多元 Newton 展开给出

$$
 W(c+h)=\sum_{|\nu|\le a}\prod_i\binom{h_i}{\nu_i}\,\Delta^\nu W(c).
 \tag{6}
$$

只沿允许变化的坐标取差分。程序从小次数开始，取 $h=\nu$，按 (6) 减去已知低阶项获得当前系数。每个差分向量的第一项为正，除以该项后逐个验证它是 $A$ 的非负列组合。式 (6) 的组合系数全部非负，故恢复任意整数增量下的所需非负解。归一化后第一行恰好强制实际原子概率和为 1。组内对角阶乘上界在原目标上用 $q\ge0$ 保证，不必对单个差分向量假设额外性质。

[unbounded.py](unbounded.py) 的区域枚举覆盖所有 $m\ge N$。先取 $K=\max(n,N-L)$，将 $k$ 分为 $0,\ldots,K-1$ 和 $[K,\infty)$。令 $k_0$ 为各段左端，再取 $G=\max(n,N-L-k_0)$，以同样方式分 $g$，左端 $g_0$。最后 $o\ge\max(0,N-L-k_0-g_0)$。有任一无界的非零标签类时该下端即为 0。每个块的起点和允许变化的坐标至此确定。

## 8. 可核验性

[certificate.py](certificate.py) 用标准库生成线性系统并检查所有有理数等式。每个多高标签情形所用 $D$ 记录在数据行中，核验器重新枚举该次数的全部必要分拆。浮点算法只为找基，求解日志不作为证明。每个证书的核验都独立于 HiGHS、NumPy 和优化器的返回码。具体覆盖格见[全表索引](table_index_v21.csv)，复算方式见[证明包说明](../README.md)。
