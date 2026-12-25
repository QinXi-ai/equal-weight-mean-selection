# 在不同参数值固定标签，恢复完整的低标签区间

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

本页证明一类有明确参数范围的联合矩结论。它把[两种候选集大小](TWO_SIZES_ZH.md)中从零到接触质量的范围扩大到整个 $0\le p\le\gamma$，同时保留计数上限。第 6 节将它用于原表的任意几何与任意目标。以下为工作证明。

## 1. 结论与尺度

令 $h\ge10$ 为整数，$j=h-1$，实数 $J$ 满足
$$
 2h-2\le J\le2h,\qquad L=\max(2h-1,\lceil J\rceil),\qquad
 100\le L\le k_0\le d .
$$
定义
$$
 \begin{split}
 c&=1/(J+1),\quad P=h(1-c),\quad K(k)=1-1/k,\\
 A(k)^2&=h^2J^2-\frac{jh(J^2-1)}{K(k)},\\
 G(k)&=J+j-\frac{j(J-1)}{k-1},\qquad
 \lambda(k)=\frac{dK(k)}{d-1}.
 \end{split}                                                     \tag{1}
$$
假设 $A(k_0)>G(k_0)$。设 $b_0=A(k_0)/d,\ \gamma_0=G(k_0)/d$，定义
$$
 a(p)=\frac{b_0-\sqrt{b_0^2-4p(\gamma_0-p)}}{2}.
$$
则任给 $d$ 个 $p_i\in[0,\gamma_0]$，有一组二元计数满足
$$
 \boxed{\quad
 \sum B_i\le\lceil k_0\rceil,\qquad
 \mathbb EB_i=p_i,\qquad
 \mathbb E B_iB_s=\lambda(k_0)[p_i p_s-a(p_i)a(p_s)]
 \quad (i\ne s).\quad}                                           \tag{2}
$$
可补零以使用更少的标签。

**原表参数。** 取合法相邻层分支 $b=nL(d,n,h-1)$，$2h\le d,\ h\le n$，$n/(2n-1)<b<1$，记
$$
 \beta=b/n,\quad \alpha=1+\beta,\quad \gamma=\alpha-b,\quad
 t_*=\frac{h}{db+h},\quad
 \mu(t)=bt+(2b-\alpha)t^2/(1-2t),\quad c=1-d\mu(t_*)/h.
$$
在 (1) 中用 $J=1/c-1,\ k_0=d\alpha/(1+d\beta)$。由[接触恒等式](TWO_SIZES_ZH.md)第 2 节或直接展开可知
$$
 A(k_0)=db,\quad G(k_0)=d\gamma,\quad \lambda(k_0)=1/\alpha .
$$
因此只要 $J,L,k_0$ 落入上述范围，$0\le t_i\le\gamma/\alpha$ 的所有目标都可用 (2)，取 $p_i=\mu(t_i),a_i=\alpha t_i-p_i$。若 $k_0\le n$，剩余预算给单一锚点即得矩阵等号。第 6 节不要求其余原标签都落在这个区间。

## 2. 先在 $L$ 个位置上完成终点

取
$$
 B=A(L)/L,\qquad g=G(L)/L,\qquad
 v(y)=\frac{B-\sqrt{B^2-4y(g-y)}}2 .
$$
要在 $L$ 个位置上对任意 $0\le y_i\le g$ 实现均值 $y_i$ 和异项协方差 $-v(y_i)v(y_s)$。确有 $0<g\le1,\ B^2>2$，见下方的式 (3) 与区间检查。这里实际用的是全部 $L$ 个位置，位置上的均值可以任意不同。

### 2.1 有一个均值很高时

写 $e=L-2h\in\{-1,0\},\ x=1/L,\ t=L-J\in[0,1]$，取
$s=3/2$（$e=-1$）或 $5/2$（$e=0$）。记
$$
 D=\frac{(L+1)^2}{4L}-B^2
   =\frac{(1-e^2)x}4+\frac{(1-e^2x^2)(2-tx)t}{4(1-x)},\qquad
 H=L(1-g)=\frac{t(1+ex)}{2(1-x)}.                                 \tag{3}
$$
第一式用 $A(L)^2/L^2=h(L-h)J^2/[L^2(L-1)]+h(h-1)/[L(L-1)]$。假设 $\max y_i\ge9/10$。令 $m=\min(1/2,\min_i y_i)$。在 $0<y<g$，
$$
 v(y)\big[B+(1-g)y/v(y)-v(y)\big]=y(1-y).
$$
由 $B^2>2$ 得 $Bv(y)\le3/10$，因为 $Bv\le1/[2(1+\sqrt{1-1/B^2})]$。取
$$
 T=B+(1-g)(B-3/(10B))/(g-m).
$$
有 $T\le B+(1-g)y/v(y)$，因 $y/v=(B-v)/(g-y)$。又 $v<B/2$，故
$v(y)\le f_T(y)=(T-\sqrt{T^2-4y(1-y)})/2$，包括端点。

下列纯标量不等式由 [guard_frozen.py](guard_frozen.py) 对 $x\in[0,1/(50+e)], t\in[0,1], m\in[0,1/2]$ 用外向二进制有理区间检查。同时检查 $xB^2=(1+x)^2/4-xD>2x,\ g>m,\ sx<1/2$。
$$
 (1-x)[(2/5)^2+(1/2-m)^2]+
 \frac{2H[(1+x)^2/4-x(D+3/10)]}{g-m}\ \ge\ D.                    \tag{4}
$$
于是 $(1-1/L)\sum_i(y_i-1/2)^2\ge(L+1)^2/(4L)-T^2$。若 $m<1/2$，高点和低点是两处不同的坐标。若 $m=1/2$，第二项为零。

补一个边际 $y_0=\lceil\sum_i y_i\rceil-\sum_i y_i$。由 $f_T$ 关于 $y$ 的二阶界或直接对根号作差，
$$
 f_T(1/2)-f_T(y)=
 \frac{2(y-1/2)^2}{\sqrt{T^2-1+4(y-1/2)^2}+\sqrt{T^2-1}} .
$$
故 $f_T(1/2)-f_T(y)\ge 2(y-1/2)^2/(T+\sqrt{T^2-1})$。记 $U=\sqrt{T^2-1}$。当 $T^2<(L+1)^2/(4L)$ 时
$$
 [(L+1) f_T(1/2)-T](T+U)/2
 =\left[\frac{(L+1)^2}{4L}-T^2\right]\frac{L(T+U)}{(L-1)T+(L+1)U}
 \le\frac{L}{L-1}\left[\frac{(L+1)^2}{4L}-T^2\right].
$$
另一情形有 $(L+1) f_T(1/2)\le T$。合起来得到 $\sum_{i=0}^L f_T(y_i)\le T$，可用[秩一激活引理](ACTIVATION_ZH.md)。同一论证对任意负相关系数 $0\le z_i\le f_T(y_i)$ 都成立。

### 2.2 所有均值都在 $[0,9/10]$ 时

对 $L$ 个位置使用[两种大小的证明](TWO_SIZES_ZH.md)，在该文中取维数 $L$、$l_1=2h-2,\ l_2=L$。从初始 $\lambda=1$ 出发，保持接触边际 $P/L$。该文式 (1) 中 $K\le (L-1)/L$，因为 $K$ 是两个 $\rho_i$ 的调和平均。传递时的上端面必须另行处理，第 3 节给出构造。以下先单独核对传递终点的实现。由于 $L\ge100$，有 $9L/10<L-s$。

在本小节临时使用两种大小笔记第 3 至 7 节的符号。放宽 $u$ 到 $u\le K(L-s)$。新增的三个条件为
$$
 P<K(L-s)<G,\qquad
 (G-K(L-s))(Z_1-D_1s_1P)>A(d_0Z_1-D_1s_1 V).                   \tag{5}
$$
此处 $P=Kh(1-c)$，$G$ 和 $A$ 也是该文式 (3) 的缩放值。用 $v/u\ge(G-u)/A$，(5) 给出 $v/u>d_0$ 以及
$$
 R=(v-d_0u)/(V-d_0P)>0,\quad
 z_1(f_0)=Z_1R+D_1s_1 X\ge0\qquad(u>0).
$$
确实 $D_1<0,\ |d_0|<1$ 且 $V-Pd_0>0$，将 $X=u-PR$ 代回即可。由切线还有 $R\le1$。当 $u>P$ 时 $X\ge0$，因 $v/u$ 递减，故 $z_2(f_0)\ge0$。由该文式 (8)，$k_2s_2>k_1s_1$ 及 $\overline s=1$ 给出 $k_2s_2>k$，从而
$$
 F_2(f_0)=(1-R)[(E_2-k_2s_2^2E/k)R+2j(s_2-k_2s_2^2/k)X]\le0.
$$
第一项的号与该文第 6 节相同。在 $z_2=0$ 时 $0\le m_2\le u\le K(L-s)<L-1$。所以同一取根方法仍适用。由于 $l_2\le2h$，第 7 节补位时 $k'(l_i+1-k')\le h(l_i+1-h)$ 对全部整数 $k'$ 成立，不再需要 $m_2\le Y_2$。单一权重的退化情形可由连续性得到，或直接使用相应的 $f_{T_i}$。

式 (5) 用 [guard_sizes.py](guard_sizes.py) 的 cut 参数复核。该程序中 $x=1/\sqrt h$，$p=\pi_1$。令 $\delta=L-J,\ q=1-p$，精确地有
$$
 \delta=p\rho_1(L-l_1)/[(l_1+1)cK],\qquad
 G-K(L-s)=K(s-\delta)-j[p(L-l_1-\delta)/l_1-q\delta/L].
$$
用这两个式子消去随 $h$ 发散的共同部分。该程序同时复核原有的符号条件。

## 3. 短程传递的上端面

沿 (1) 把 $k$ 从 $L$ 减到 $\widehat k$，使 $K(\widehat k)$ 等于第 2.2 节所用的调和平均。这里在 $L$ 个位置上工作，系数为 $K(k)/(1-1/L)$，形状参数为 $B=A(k)/L,\ g=G(k)/L$。在 $[0,9/10]^L$ 上，终点由第 2.2 节处理。下面对**整个传递区间**处理至少有一个均值等于 $9/10$ 的情况。

### 3.1 参数化

重新用 $x=1/L,\ e=L-2h,\ \delta=L-J\in[0,1]$。设
$$
 \rho=1-x,\quad \rho_1=1-\frac{x}{1-2x},\qquad
 0\le u\le\frac{\delta}{1+3x},\quad w=u/2,\quad v=1-w,\quad
 f=1+(3/2-u)x,
$$
$$
 Z=16 wv f^2,\qquad z=\frac{u}{1-2x}+Zx,\quad
 K=\rho-zx^2=w\rho_1+v\rho-Zx^3 .                              \tag{6}
$$
这些 $K$ 覆盖整个所需区间。事实上，令 $a=L-(2h-2)=1$ 或 2，第 2.2 节的较小候选集的原始权重为 $\delta(L-a+1)/[a(J+1)]\le\delta/a$，记 $\rho'=1-1/(L-a)\ge\rho_1$。因此
$$
 \rho-K(\widehat k)\le\frac{\delta x^2}{1-2x}\frac{\rho}{\rho_1}.
$$
在 $u=\delta/(1+3x)$ 时有 $Z\ge4u$，故 $z\ge\delta[1+4x(1-2x)]/[(1+3x)(1-2x)]$。因 $0\le x\le1/100$，
$(1+4x(1-2x))/(1+3x)\ge \rho/\rho_1=1+2x^2/(1-3x)$。另一个端点为 $K=\rho$，用连续性即得覆盖。

### 3.2 两类候选集与两个系数

这一步的两种大小固定为 $L-2$ 和 $L$，其概率为 $w,v$。均匀无放回选取指定大小的候选集。令 $d_1=2,\ d_2=0,\ Q_i=1-d_i x,\ \sigma_1=w\rho_1,\ \sigma_2=v\rho$。定义
$$
 \begin{split}
 R_1&=29/10-u-\delta/2,\qquad r_1=1+x R_1,\qquad
 r_2=\sqrt{(K-\sigma_1 r_1^2)/\sigma_2},\\
 b_1&=-4v f r_2\sqrt{\rho/(K\rho_1)},\qquad
 b_2=4w f r_1\sqrt{\rho_1/(K\rho)} .
 \end{split}
$$
在每种类型 $i$ 的候选集内，给原均值为 $y$ 的标签指定新均值 $m_i(y)$ 和负相关系数 $q_i(y)$：
$$
 a(y)=\frac{B-\sqrt{B^2-4y(g-y)}}2,\qquad
 m_i(y)=\frac{y}{Q_i},\qquad
 q_i(y)=\frac{r_i a(y)+x^{3/2} b_i y}{Q_i}.
$$
有 $\sum\sigma_i r_i^2=K,\ \sum\sigma_i b_i^2=Z,\ \sum\sigma_i r_i b_i=0$。故若每种类型都能同时实现任意两个不同候选的乘积期望 $m_i(y)m_i(y')-q_i(y)q_i(y')$，候选外给零计数，平均后每个边际恰为 $y$，异项矩恰为
$$
 \frac{1}{\rho}[(\sigma_1+\sigma_2-x^3 Z)yy'-K a(y)a(y')]
 =\frac{K}{\rho}[yy'-a(y)a(y')].
$$
这里用到了两个标签同时入选的概率 $Q_i^2(1-1/(L-d_i))/\rho$。

### 3.3 单坐标判据

令 $N_i=L-d_i$，对 $y>0$ 用
$$
 T_i(y)=\frac{m_i(y)(1-m_i(y))+q_i(y)^2}{q_i(y)},\qquad
 F_i(y)=T_i(y)^2-\frac{(N_i+1)^2}{4N_i}.
$$
[guard_faces.py](guard_faces.py) 证明在 (6) 的全部参数和 $0<y\le9/10$ 上有 $g>9/10,\ B>1,\ 0<q_i(y)<1/2$，根式有定义，且
$$
 F_1(y)>0,\qquad
 F_2(y)+(1-x)\left[(2/5)^2+(1/2-y)_+^2\right]>0 .               \tag{7}
$$
取实际候选中正均值上的最小 $T_i$，全零候选无需抽取。由 (7) 该数大于 1，故所有系数都不超过相应 $f_{T_i}$ 的值。第一类用第 2.1 节的补位论证即可。第二类包含全部坐标，必有一个 $9/10$，于是 $\sum(y_j-1/2)^2\ge (2/5)^2+(1/2-y)_+^2$ 对任意一个坐标 $y$ 成立，再用第 2.1 节的同一论证即可。这一步解释了为何只在上端面上使用 (7)。

复核 (7) 时，程序以 $s=\delta-u-3ux\ge0$ 作变量。令 $b=\sqrt{x} B,\ b_0=(b^2-1/4)/x,\ H=(1-g)/x,\ D_0=a(y)/(y\sqrt{x})$，用有理化根式算 $D_0$。设 $R_i=(r_i-1)/x,\ M_i=R_iD_0+b_i,\ W_i=D_0+xM_i$。利用 $1-y=b D_0+xH-xyD_0^2$ 直接展开得到
$$
 S_i=\frac{\sqrt{x}T_i-b}{x}
 =\frac{b(d_i-R_i+xd_iR_i)}{Q_i r_i}
  +\frac{H-d_i-b b_i/r_i+x y M_i(W_i+D_0)}{Q_i W_i},
 \quad
 F_i=b_0+(2b+x S_i)S_i+\frac{d_i-2}4-\frac{x}{4Q_i}.            \tag{8}
$$
程序对 $H-d_i-bb_i/r_i$ 先消去主项得到 $(\delta-u)/2+O(x)$，并对 $F_i$ 另作一次恒等变换。该记号下每个余项都按精确代数计算，不截断级数。区间按二分覆盖闭域，在边界使用单侧连续值。

### 3.4 传递

在第 2.2 节的传递终点和上述各上端面上已经给出实际的联合律。沿整段都有 $B>g$，例如 $A^2$ 与 $G$ 分别对 $1/K$ 仿射，故 $A-G$ 最小值在两端。由 (1) 有 $G=P+c(1-c)A^2/P$，且 $K[P^2-c^2 A^2]$ 不变。这正是[参数传递](MOMENT_FLOW_ZH.md)的轨道，接触点是 $P/L$。对在全部二元点非负的任意二次式，若在起点有负值，用传递笔记第 3 节的严格极小值原理。上端面和终点因已实现而不可能取到该负极小值。下端为零时导数的秩一项在该坐标消失，故同一矛盾成立。这样在整个 $[0,9/10]^L$ 上完成 $k=L$ 时的实现。结合第 2.1 节，$L$ 个位置上的结论得证。

## 4. 从 $k_0$ 走到 $L$ 时，分别固定到达上端的坐标

在 $d$ 个标签上把 $k$ 从 $k_0$ 降至 $L$。自由坐标的上限为 $G(k)/d$。$A(k)>G(k)$ 在两端成立，由 $1/K$ 下的凹性在整段成立。又
$$
 k-G(k)=\frac{(k-J)(k-h)}{k-1}\ge0,
$$
故每个上限不超过 1。当一个坐标 $i$ 碰到上端时，可把它固定，记录当时的 $k_i=k$，$p_i=G(k_i)/d$。此时 $a_i=0$，所以它和任一仍自由坐标的异项矩为 $\lambda(k_i)p_i p_j$。以后永远使用这个公式，直到另一坐标也固定，之后该对的矩就是常数。固定坐标对自由变量的贡献一直都是仿射的。

**传递的严格论证。** 以剩余自由坐标数为归纳变量。允许过程从任意 $k$ 开始，先前的固定点有记录值 $k_i\ge k$。若在终点 $L$ 对所有记录和所有剩余自由坐标都可实现，则沿途也可实现，且支撑限制相同。事实上，固定坐标和自由坐标的交叉项关于当前自由边际仿射，系数与当前时间无关。减去小的正数乘经过的时间后，在整个移动闭域上极小化分离式。若初值为负，可选扰动使极小值不在已实现的终点或上端面。上端面的实现由固定该坐标后调用归纳假设得到。在仅有下端点和内点处，保持边际不变、沿时间稍向前仍合法。用[传递笔记式 (2)、(3)](MOMENT_FLOW_ZH.md)和其中的下端点消去，即得与极小值矛盾。所有坐标都固定时，只需终点本身。这一论证没有假设某条随机轨道的首次到达时刻存在。

## 5. 终点有任意多固定标签时的抽样

抽一个 $d$ 标签的均匀随机排列。自由标签只在前 $L$ 位出现时才可能取 1。对这部分标签使用第 2 至 3 节的 $L$ 位置联合律，未占满的位置补零，条件均值为 $d p_i/L$。两个标签同时在前 $L$ 位的概率为 $L(L-1)/[d(d-1)]$，而 $v(dp/L)$ 等于 $d/L$ 乘当前的 $a(p)$。这精确实现全部自由标签的均值和异项矩。

对每个固定标签，写
$$
 r_i=\lfloor k_i\rfloor,\quad f_i=k_i-r_i,\quad
 Y_i=G(k_i),\quad u_i=Y_i/k_i .
$$
其条件均值在前 $r_i$ 位为 $u_i$，第 $r_i+1$ 位为 $u_i f_i$，以后为零。$r_i=d$ 时不存在额外位置。均值为 $Y_i/d=p_i$。给定排列，按 $r_i$ 分组，各组与自由组独立。不同组的一对，若 $i$ 先固定，则 $i$ 的均值函数在另一标签可能取正值的全部位置上等于 $u_i$。在不同位置的有序对上求和时，减去相同位置的贡献 $u_i d p_j$，得到
$$
 (d^2p_i p_j-u_i d p_j)/[d(d-1)]=\lambda(k_i)p_i p_j.
$$

### 5.1 同一组所需的修正

若 $r_i=r_j=r$ 且 $f_i\ge f_j$，独立抛币会将相同位置的贡献算成 $u_i u_j(r+f_i f_j)$，比所需值小 $u_i u_j f_j(1-f_i)$。置
$$
 D(f,g)=\min(f,g)-fg .
$$
只在一个标签占据第 $r+1$ 位、另一个在前 $r$ 位时，给这对加上条件协方差
$$
 -u_i u_j D(f_i,f_j)/(2r).                                     \tag{9}
$$
两个方向各有 $r$ 种有序位置，刚好补上差额。其余异项条件协方差须为零。

用到的关键余量是 $u_i(1+f_i/(2r))\le1$。事实上 $(k-G)/G=(k-J)(k-h)/[k(J+j)-Jh]$，关于 $J$ 递减。将 $J$ 放大到 $r$，只须 $2r(k-h)\ge k(r+j)-rh$。其左减右在 $k=r$ 为 $r(r-2h+1)\ge0$，其后递增。

### 5.2 一个位置同时修正全部前位标签

若本组没有标签处在第 $r+1$ 位，或该位标签的 $f=0$，所有前位独立抽取即可。否则先对占该位的标签抽 $Z\sim\operatorname{Bernoulli}(f)$，再独立以概率 $u_i$ 保留 1。对同组前位 $j$ 定义删去事件 $D_j$，给定 $Z$ 的条件概率为
$$
 p_j^Z=\frac{1}{2r+f_j}
 \left[f_j+(Z-f)\frac{D(f,f_j)}{f(1-f)}\right].
$$
括号在 $[0,1]$ 内。写 $p_j=\mathbb E p_j^Z=f_j/(2r+f_j)$，本段局部记号 $p_j$ 表示删去概率。所有 $p_j^Z$ 都随 $Z$ 不减，且每个状态的和至多 $1/2$。对不同 $j,l$ 指定
$$
 \Pr(D_j D_l=1\mid Z)=p_j^Z p_l^Z\,\frac{p_j p_l}{\mathbb E p_j^Z p_l^Z}.
$$
分母为零时给零。该数不超过 $p_j^Zp_l^Z$。每对按该概率分配仅这两项发生的原子，余下的边际用单点补足，剩余质量给空集。各单点非负，因与它相邻的对概率之和至多其边际的一半。空集非负，因边际和至多 $1/2$。因此所有删去事件无条件两两独立，同时 $\operatorname{Cov}(Z,D_j)=D(f,f_j)/(2r+f_j)$。

把 $1-D_j$ 独立地以概率 $u_j(1+f_j/(2r))$ 保留。所得均值为 $u_j$，与第 $r+1$ 位的条件协方差正是 (9)，前位间仍不相关。分组完成后，只有前 $\lceil k_0\rceil$ 位可以取 1。第 4 节的传递保持这一支撑限制，证明了 (2)。

## 6. 任意实目标的一个显式预算范围

对第 1 节原表参数，若同时有
$$
             n\ge32d^2,\quad 2h-2\le J\le2h,\quad 100\le L\le k_0,  \tag{10}
$$
则 $C(d,n)=E(d,n)=b/n$。这里 $k_0=d\alpha/(1+d\beta)\ge d-1$ 且 $2h\le d$。当 $L=d$ 时条件 $L\le k_0$ 排除了有限预算。整个论证也适用于通过下面直接数值条件和第 1 节条件的参数。

置 $\eta=1-b,\ u=1-\beta,\ \theta=\eta/u,\ t_0=\gamma/\alpha$，并记
$$
 g(t)=\frac{\eta-u t}{1-2t},\quad
 H(t)=t g(t)=t-\mu(t),\quad
 b_*=\max_{0\le t\le\theta} H(t)
   =u\left(\frac{1-\sqrt{1-2\theta}}2\right)^2\le\eta^2/u.
$$
选 $\sigma=d b_* /(n-d/2),\ T=(\eta+\sigma)/(u+2\sigma)$。这里 $T<1/2$。在[单锚点约化](ROWS_ZH.md)第 1 节所用的水位上，至多 $d$ 个坐标的总损失不超过 $d(b_*+\sigma/2)=n\sigma$。故只需在 $[0,T]^d$ 上求二元律，锚点补齐，多个高标签再按该笔记第 2 节拆开。该拆分所需的 $2bn\ge d+1,\ 4b(n-1)\ge n+d-1$ 在 (10) 下成立。

先对 $t\le t_0$ 使用 (2)。其协方差为
$$
 V=b\operatorname{diag}t-\beta tt^\top-HH^\top.
$$
令 $d$ 个目标都相同，半正定性给出 $d t[\beta+g(t)^2]\le b$。特别在 $t=\theta/3$ 处得到
$$
 d\eta^3\le(27/4)b u(1-2\theta/3)^2 .                           \tag{11}
$$
若还有 $t>t_0$，此时 $-\sigma\le g(t)<-\beta$。只要 $d(\beta+\sigma^2)/2\le b$，同一半正定标量条件也成立。

逐个加入剩下的坐标。对已有的至多 $d-1$ 个正目标，令 $S=\sum_i t_i,\ R=n-S,\ z=\sum_i H_i/R$。由 $\sigma/2\le b_*$ 知 $|z|\le\sigma$。给定已有二元向量 $B$，对新坐标 $t$ 用概率
$$
 \mu(t)-t\sum_i\left[\frac1R+
   \frac{(g(t)+z)(g(t_i)+z)}{b(1-\mathcal F)}\right](B_i-\mu(t_i)),
 \qquad
 \mathcal F=\frac{\sum_i t_i g(t_i)^2+(\sum_i H_i)^2/R}{b}.       \tag{12}
$$
这正是用交叉协方差行 $-\beta t\,t_{\rm old}^\top-H(t)H_{\rm old}^\top$ 乘以 $V^{-1}$ 得到的线性回归，直接相乘即可验证。已有协方差的两个负项经 $\operatorname{diag}(bt_i)^{-1/2}$ 归一化后，迹之和至多 $(d-1)/d$。故 $V\succeq b\operatorname{diag}t/d$，且
$HH^\top\preceq(1-1/d)(b\operatorname{diag}t-\beta t t^\top)$。求一次逆即得 $\mathcal F\le1-1/d$。零坐标无需放入。

因此只须验证下面一组直接条件，其中还要求 $n\ge 3d/2,\ \sigma\le\eta$ 以及上述两个拆分不等式。
$$
 \frac d2(\beta+\sigma^2)\le b,\qquad
 \frac{d}{n-d/2}+\frac{2d^2\sigma(\eta+\sigma)}b
                   \le\min(b,1-\sigma).                        \tag{13}
$$
因为 (12) 的改动绝对值不超过 $t$ 乘 (13) 第二式左端，而 $bt\le\mu(t)\le(1+\sigma)t,\ t<1/2$。故 (12) 合法，每步同时恢复全部异项矩。总数不超过 $d\le n$。

在 (10) 下 $d\ge100,\ u\ge 99/100,\ \sigma\le1.02 d\eta^2/n\le\eta/100$。直接得 (13) 第一式。由 (11) 估算第二式的左端不超过
$$
 1.01d/n+2(1.02)(1.01)(27/4)d^2/n<1/2 .
$$
从而得到上界 $b/n$。原稿的每个合法分支均为下界，故也自动确定了包络的值。证毕。

**限制。** (10) 有关于 $J$ 的实质性限制。换支附近可能有 $J<2h-2$ 或 $J>2h$，一般预算下还可能没有足够的名额逐一加入 $t>t_0$ 的标签。仅凭本页不能宣布全表闭合。
