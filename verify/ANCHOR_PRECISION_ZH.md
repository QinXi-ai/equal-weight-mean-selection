# 大质量标签的二元拆分与正单纯形起点

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**工作定理。** 设 $n\ge10$。对任意实质量和任意欧氏几何，
$$
 \boxed{\quad d+1\ge \tfrac12 n^{3/2}+\tfrac32n+6\sqrt n+27
   \quad\Longrightarrow\quad C(d,n)=E(d,n)=\frac{d+1-n}{dn} .\quad}       \tag{1}
$$
结合相邻层下界得到起点两侧显式相差 $O(\sqrt n)$ 的估计。在已有精确起点的范围仍取准确值。这里使用[固定总数的逆协方差定理](SLICE_PRECISION_ZH.md)的正项情形，不要求低标签数小于预算。

## 1. 一般的固定总数判据

令 $m=d+1,\ \sum x_i=n$，$0<b<1,\ \beta=b/n,\ \eta=1-b,\ u=1-\beta,\ \theta=\eta/u<1/2$，并假定 $m\theta\le n$。取
$$
 g(t)=\frac{\eta-u t}{1-2t},\quad
 0\le\sigma\le\sigma_*=\frac{\eta}{1-2\theta},\qquad
 \tau=\frac{\eta+\sigma}{u+2\sigma}\le\tau_*=2\theta(1-\theta).
$$
$x_i\le\tau$ 的标签取 $g_i=g(x_i)$，其余取 $g_i=-\sigma$。令 $\sigma$ 使 $\sum x_i g_i=0$。确有解，因为在 0 处该和非负，在 $\sigma_*$ 处
$$
 \sum x_i(g_i+\sigma_*)\le m(u+2\sigma_*)\theta^2\le n\sigma_* .
$$
第一步用 $t(\tau_*-t)/(1-2t)\le\theta^2$，等价于 $(t-\theta)^2\ge0$。跨过截断点时 $g_i$ 连续。

令
$$
 p_i=x_i(1-g_i),\quad h_i=x_i g_i,\quad
 F=\frac1b\sum x_i g_i^2,\qquad P_*=(1+\sigma_*)\tau_*,\qquad
 S_0=bn-4P_*,\qquad J(S)=\frac9{100}\left(1-\frac5{2S}\right)^2 .
$$
如果
$$
 2P_*<1,\quad (\beta+\sigma_*^2)/b^2<1,\quad S_0>5/2,\qquad
 F+\frac{(\eta+\sigma)^2}{4b^2 J(S_0)}\le1,                     \tag{2}
$$
则在这个目标上有总数为 $n$ 的非负整数计数律，使 $M=bQ(x)$。最后一项需要实际 $\sigma$，前三项只用到参数。证明如下。

### 1.1 在同一标签内部拆分两个数量

希望合并后的均值为 $p_i$，协方差为
$$
 b\operatorname{diag}x-\frac bn xx^\top-hh^\top .
$$
对每个标签，把 $(p_i,bx_i)$ 拆为有限个 $(q,D)$，使
$$
 0<q\le2P_*,\quad 0<D\le q,\quad
 q(1-q)=D-c_iD^2,\quad c_i=\frac{\beta+g_i^2}{b^2}.             \tag{3}
$$
零目标删掉。低标签取 $(q,D)=(p_i,bx_i)$ 即满足 (3)，这里用 $g_i\le\eta$。高标签取 $c=(\beta+\sigma^2)/b^2<1$。令 $D(v)$ 为 $D-cD^2=v(1-v)$ 的小根。连续函数 $D$ 在 $[0,1]$ 上凹，$D(0)=0,\ D(v)\le v$，所以 $D(v)/v$ 递减。在 $v_*=(1+\sigma)\tau$ 处有 $D(v_*)=b\tau$，因为 $g(\tau)=-\sigma$ 且 $2cb\tau<1$。

对 $x_i>\tau$ 令 $l=\lfloor x_i/\tau\rfloor\ge1$。总均值 $p_i$ 平分成 $l$ 份时，单份在 $[v_*,2v_*]$，因而 $D$ 的和不大于 $bx_i$。平分为 $l+1$ 份时则不小于 $bx_i$。在第一种分配后补零并在两种分配间线性插值，即能同时保持两种总量。删掉零份。这一步与[给定协方差取整](HIGH_SLOTS_ZH.md)一样利用连续拆分，但每个标签的 $c_i$ 可以不同。

### 1.2 一次固定总数抽样

在临时标签上继续记对角阵为 $D$，列向量 $z$ 在原标签 $i$ 拆出的所有位置上都等于 $g_i/b$。有
$$
 \mathbf1^\top D\mathbf1=bn,\quad \mathbf1^\top Dz=0,\quad
 z^\top Dz=F,\qquad
 V=D-\frac{D\mathbf1\mathbf1^\top D}{bn}-Dzz^\top D .
$$
由 (3) 得 $V_{ii}=q_i(1-q_i)$。由 (2) 有 $F<1$，故 $V$ 在 $\mathcal H=\mathbf1^\perp$ 上正定，且
$$
 V_{\mathcal H}^{-1}=D^{-1}+\frac{zz^\top}{1-F}
 \quad\text{在 $\mathcal H$ 上作为二次型成立}.
$$
右边与 $V$ 相乘在 $\mathcal H$ 上给出恒等映射再加一个 $\mathbf1$ 方向的项。又
$$
 \operatorname{tr}V\ge bn-(1+F)\max D_i\ge S_0 .
$$
因 $-\sigma\le g_i\le\eta$，从 $z$ 减去常数 $(\eta-\sigma)/(2b)$，由 (2) 得修正向量的各坐标平方不超过 $J(S_0)\le J(\operatorname{tr}V)$。因此[固定总数判据](SLICE_PRECISION_ZH.md)适用。得到均值 $q$、协方差 $V$ 的一个二元向量，总数恰为整数 $n$。按原标签合并后正好得到所需协方差及偏差 $-h$，从而 $M=bQ(x)$。这里没有对剩余计数另加支撑上限。

## 2. 同时估计余量和逆协方差

以下令 $m=d+1,\ b=(m-n)/(m-1)$，故 $\theta=n/m$。写 $a=1-2\theta$，$y=a\sigma/\eta\in[0,1]$。对低标签有
$$
 F=\frac{\sum_{\rm low} x_i(g_i+\sigma)^2-n\sigma^2}{b}.
$$
在 $[0,\tau]$ 上 $t(g(t)+\sigma)^2$ 的最大点 $l$ 满足 $\tau=l(3-2l)/(1+2l)$，由求导可得。函数 $l(3-2l)/(1+2l)$ 在 $[0,1/2]$ 上递增，代入 $\theta$ 后大于 $2\theta(1-\theta)$。所以 $l<\theta$。用 $m$ 个最大项作上界，写
$$
 v=l/\theta,\quad z=\frac{av}{1-2\theta v}\in[0,1],\qquad
 B=\frac{n\eta^2}{4ba},\qquad D_2=\frac{\eta^2}{4b^2a^2J(S_0)} .
$$
此处 $z$ 为标量。$g(l)=\eta(1-z)$，配方给出
$$
 \begin{split}
 F&\le \frac{n\eta^2}{b}\left[v(1-z+y/a)^2-(y/a)^2\right]\\
 &= B\left[1-4(z-\tfrac12)^2-\frac{4(1-z)}{a+2\theta z}(y-z)^2\right]
 \le B\left[1-\frac{28}{27}(y-\tfrac12)^2\right].                \tag{4}
 \end{split}
$$
最后一步用
$$
 (z-\tfrac12)^2+(1-z)(y-z)^2\ge \tfrac7{27}(y-\tfrac12)^2 .
$$
当 $z\le13/20$，配方所得系数 $(1-z)/(2-z)$ 已足够。若 $z>13/20$，除以 $(y-1/2)^2$，令 $r=(z-1/2)/(y-1/2)$，所得二次式为 $r^2+(1-z)(1-r)^2$。在 $|r|\ge 2z-1$ 上最小值于 $r=2z-1$ 取得，因为 $(1-z)/(2-z)<2z-1$。这相当于 $y=1$，只需最小化 $(z-1/2)^2+(1-z)^3$，极小点 $2/3$ 给出 $7/108$。$y=1/2$ 直接成立。

所以只须验证
$$
 B-\tfrac{28}{27}B w^2+D_2(a+\tfrac12+w)^2\le1,
                         \qquad -1/2\le w\le1/2.                \tag{5}
$$
此处保留了两个代价随同一个水位的变化。固定 $n$ 和 $w$ 时，$m$ 增大使 $B$ 递减，第二个正项也递减，因为它正是 $(\eta/b)^2(1+y/a)^2/[4J(S_0)]$，$S_0$ 递增。式 (2) 的其余限制也只须验证最小的 $m$。

## 3. 全参数的有理数检查

令 $x=1/\sqrt n$，取 $m=d+1$ 等于式 (1) 右端的实数值。设
$$
 r=12+54x,\quad D=1+3x+rx^2,\quad L=D-2x,\quad M=D-4x,\quad Q=LM .
$$
则 $m=D/(2x^3)$，$b=L/(D-2x^3)$，$\theta=2x/D,\ a=M/D$。为避免 $x$ 很小时相近数相减，化简为
$$
 \begin{aligned}
 B&=\frac{(1-x^2)^2}{(1-2x^3/D)Q},&
 \frac{1-B}{x^2}&=\frac{25+108x+(r^2-1)x^2-2xQ/D}{(1-2x^3/D)Q},\\
 \frac{D_2}{x^2}&=\frac{(1-x^2)^2D^2}{Q^2 J(S_0)} .
 \end{aligned}                                                   \tag{6}
$$
[有理检查](guard_anchor_precision.py)在 $[.001,.317]$ 上用宽度 $.0001$ 的 3,160 段区间外包。对 $D,L$ 直接使用端点，$M=1-x+rx^2$ 逐项包围。先检查 $\theta<1/5,\ b>1/2,\ 2P_*<1,\ 2x^2+\sigma_*^2/b^2<1,\ S_0>5/2$。再用 (6) 下包 $(1-B)/x^2$ 和 $(28/27)B/x^2$，上包 $D_2/x^2$ 及 $a$，对最后两项构成的一元二次式在 $[-1/2,1/2]$ 上取最大值。各区间都通过。

在 $0<x\le .001$，直接有 $\theta<.002,\ b>.99,\ \sigma_*<.003$，前三项限制成立，$S_0/n>.97$。因 $1\le Q\le1+24x^2$，由 (6) 得
$$
 \frac{1-B}{x^2}\ge\frac{25+105x}{1+24x^2}\ge25+104x,\qquad
 \frac{28B}{27}\ge1.
$$
同时 $D^2\le1+6.04x,\ a\le1-3.9x,\ J(S_0)\ge .09(1-6x^2)$，得 $D_2/x^2\le(1+6.1x)/.09<12$。故 (5) 中除常数 $B$ 以外部分除以 $x^2$ 后，即便在全实轴上取最大值也至多
$$
  \frac{25(1+6.1x)(1-2.6x)^2}{1-12x^2}\le25(1+x).
$$
这就证明 (5)，从而完成上界。正单纯形的均匀目标给出下界，原稿包络中 $j=n-1$ 也取到此值。

## 4. 与准确起点的距离

写 $R_n=n-1+\max_{2\le p\le n-1,\ p\in\mathbb Z}\{p+\sqrt{(n-1)p(n-p)}\}$。由[相邻分支比较](TWO_MASS_ALL_BUDGETS_ZH.md)和 (1)，
$$
 \lceil R_n\rceil\le T_n\le
 \left\lceil\tfrac12n^{3/2}+\tfrac32n+6\sqrt n+27\right\rceil-1
 \quad(n\ge10).
$$
这是一条无需整列证书的显式工作证明。它没有处理所有较小维数。两端同含 $\tfrac32 n$ 项，连续最大值在 $p=(n+\sqrt n)/2$ 取得，舍入到相邻整数后损失为 $O(1/\sqrt n)$。当维数统一定理已覆盖预言起点，直接用 $\lceil R_n\rceil$。
