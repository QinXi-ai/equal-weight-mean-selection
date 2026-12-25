# 偏移两点舍入和任意质量的统一维数界

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)  
> 第 7.2 节请使用[中心化替换证明](universal_high_center_ZH.md)。

**工作定理。** 取原稿式 (110)、(111) 的分支包络 $E(d,n)$，$E(d,1)=1$。则
$$
 \boxed{\quad d\ge60^3=216\,000,\qquad n\ge1
       \quad\Longrightarrow\quad C(d,n)=E(d,n).\quad}                 \tag{1}
$$
定理允许任意实质量、任意欧氏几何和分支相等。核心是三个估计。单方向检验失败会迫使低组计数的方差小于 $10.72$。例外标签使用相对于剩余组加权均值的离差，给出准确的回归余量。随后将每个条件计数在两个可偏移的位置附近舍入，按条件均值分配修正幅度。每个固定大小层只需[两个对比方向](TWO_CONTRASTS_ZH.md)。

本文所有小数均为有理数。常数用[有理区间程序](guard_shifted.py)核对。上一版 $200^3$ 的路线见[共享校正量](SHARED_LAYERS_ZH.md)。第 1 至 3 节的维数估计只用于得到定量假设，其余部分可单独用于其他参数。

## 1. 水位与二元目标

记 $r=d^{1/3}\ge60,\ N=r^2$。$n=1$ 显然。$2\le n<10$ 用[早期的正单纯形区间](EXPLICIT_ONSET_ZH.md)，$10\le n<4N/3$ 用[水位起点证明](WATER_ONSET_ZH.md)。后者右端除以 $r^3$，以 $a=4/3$ 上包为 $a^{3/2}/2+3a/(2r)+(12/5)\sqrt a/N+9/r^3<1$。以下 $n\ge4N/3$。置
$$
 \begin{gathered}
 b=nE(d,n),\quad \eta=1-b,\quad \beta=b/n,\quad
 u=1-\beta,\quad \theta=\eta/u,\quad\kappa=u-2\eta,\qquad z=N/n,\\
 g(t)=(\eta-ut)/(1-2t),\qquad h(t)=t g(t).
 \end{gathered}
$$
由[低组方差证明](PROJECTIONS_ZH.md)有 $0<\theta<1/2,\ (d+1)\theta\le n$。如[上一版第 1 节](SHARED_LAYERS_ZH.md)，取合法上层 $\lfloor x N\rfloor,\ x=.63$，用分支根式得
$$
 r\eta\le
 \frac{x^2+xz/(2r)+\sqrt{x[1-(x-1/N)z+xz^2/(4N)]}}{x-2/N}
 \le1.90-.38z .
$$
第二步用 $z^2\le z$ 及平方根在 1 处的切线，再验两个端点。故
$$
 r\theta\le1.91,\quad b\ge .968,\quad \beta\le1/N,\quad\kappa\ge.936 .
$$

把 $d+1$ 个原标签的目标计数记为 $x_i$，总和为 $n$。用[水位构造](ANCHOR_PRECISION_ZH.md)取 $0\le\sigma\le\eta/(1-2\theta)$，令 $\tau=(\eta+\sigma)/(u+2\sigma)\le2\theta(1-\theta)$。低组 $t_i=x_i\le\tau$ 取 $g_i=g(t_i)$，高组 $x_j>\tau$ 取 $g_j=-\sigma$，使 $\sum x_i g_i=0$。有
$$
  \tau\le .062,\quad |g_i|,\sigma\le g_+=.034,\quad
  p_i=t_i(1-g_i)\le(1+g_+)\tau<1/4\quad(i\text{ 在低组}).
$$
全低时由凹性只能是全体等于 $\theta$，均匀无放回抽取即可。以下有高标签，低组补零至 $d$ 个。记
$$
 \begin{gathered}
 T=\sum t_i,\quad A=n-T,\quad h_i=t_i g_i,\quad H=\sum h_i=\sigma A,
 \quad P=T-H,\quad C=TA/n,\quad V=b C-H^2,\\
 F=(\sum_{\rm low} t_i g_i^2+H^2/A)/b,\qquad J_0=J(bn-1),
 \end{gathered}
$$
其中 $J$ 为[单方向判据](CONTRAST_ZH.md)的系数，$J_0>.21$。$T\le d\theta$ 由 $h$ 的凹性得到。若
$$
             1-F\ge(\eta+\sigma)^2/(4b^2J_0),                    \tag{2}
$$
则按[水位起点证明第 2 节](WATER_ONSET_ZH.md)直接将所有标签拆成二元份并固定总数为 $n$。这里只用到 $2(1+g_+)\tau<1,\ (\beta+g_+^2)/b^2<1$ 和 (2)。$T=0$ 时此式自动成立。之后只需考虑 (2) 失败且 $T>0$。

目标是实现低组二元律
$$
 \begin{aligned}
 \mathbb E B_i&=p_i,\qquad
 \Sigma=\operatorname{Cov} B=b\operatorname{diag} t-\beta t t^\top-hh^\top,\\
 W_{ij}&=\mathbb E B_iB_j=t_i t_j(u-g_i-g_j)\qquad(i\ne j).
 \end{aligned}                                                   \tag{3}
$$
有 $\operatorname{diag}\Sigma=(p_i(1-p_i))_i$，因为 $t_i(u-2g_i)=\eta-g_i$。若余下计数 $Z=n-\sum B_i$ 落在 $[0,A/(4\tau)]$，高组用容量 $x_j/\tau$ 作[实容量超几何拆分](HYPERGEOMETRIC_ZH.md)第 2、3、7 节。具体而言 $\mathbb E Z=(1+\sigma)A,\ \operatorname{Var}Z=V,\ \mathbb E Z(Z-1)=(u+2\sigma)A(A-\tau)$。拆分后的交叉矩由 $\mathbb E[B_i Z]=t_i A(u-g_i+\sigma)$ 得到，高组阶乘矩矩阵为 $(u+2\sigma)(x_{\rm high}x_{\rm high}^\top-\tau\operatorname{diag}x_{\rm high})$。加回均值后，高组的对角线额外项为 $b\operatorname{diag}x_{\rm high}$。因此原始计数误差矩恰为 $b(\operatorname{diag}x-xx^\top/n)$。只有一个高标签时直接给它 $Z$ 即可。

## 2. 单方向检验失败的代价

记
$$
 G=H/T,\quad s=T/n,\quad\chi=1-s,\quad U=H^2/C,\quad
 w=b-U=V/C,\qquad \Xi=\sum t_i(g_i-G)^2.
$$
有 $w=\Xi+b(1-F)$。令 $l$ 为 $t(g(t)+\sigma)^2$ 在 $[0,\tau]$ 上的最大点。由[精确异质项界](SHARED_LAYERS_ZH.md)第 2 节，
$$
 \tau=\frac{l(3-2l)}{1+2l},\qquad
 \eta+\sigma=\frac{3-2l}{2}(g(l)+\sigma),\qquad
 4\Xi+T(G-g(l))^2\le3w .                                       \tag{4}
$$
该证明只需 $l<\theta$，这里用 $l/\tau\le(1+2\tau)/(3-2\tau)<1/2$ 即可。为明确适用范围，等量低组方差非负给出 $dl(g(l)+\sigma)^2-n\sigma^2\le b$。将最大项与各标签项之差求和，上界为 $b(1-F)$。而 $t(g(t)-g(l))^2$ 至多为相应差值的三倍，故 $\Xi+T(G-g(l))^2\le3b(1-F)$。

把 (2) 的失败代入 (4)，得到
$$
 w+T(G-g(l))^2\le4b(1-F)<(\eta+\sigma)^2/(bJ_0).
$$
从而 $U>.945$。还可在右侧保留 $g(l)$。设 $v=\sqrt C(g(l)-G)$，$a=9/(4bJ_0)$。因 $\sqrt C(G+\sigma)=\sqrt U$，有
$$
 V+Tv^2<a(\sqrt U+v)^2 .
$$
实际上无需提前知道 $T>a$。先用 $U=C(G+\sigma)^2\le4g_+^2T$ 得 $T>.945/(4g_+^2)>a$。于是配方并用 $U=b-V/C$，
$$
         V<\frac{aU}{1-a/T},\qquad
         \boxed{\quad V<\frac{a b}{1+a/A}\le\frac9{4J_0}<10.72 .\quad}       \tag{5}
$$
本式省去了上一版中小高组、稀疏低组和大方差的单独构造。

下面还要用
$$
               T>.39N,\qquad C>.20N,\qquad H>26 .                \tag{6}
$$
若 $q=T/N\le.39$，由 $G\le g(T/d)\le\eta-\kappa T/d$ 有
$$
 U\le q(1.90-.38z-.936q)^2/(1-qz).
$$
右端关于 $z$ 凸，在 $z=0,1$ 两端关于 $q$ 都递增，而 $q=.39$ 处均小于 $.945$。若 $s\le1/2$，$q(1-qz)$ 随 $q$ 递增，所以 $C/N>.39(1-.75\cdot.39)>.20$。若 $s>1/2$ 且 $C/N\le.20$，则 $s(1-s)\le.20z$ 迫使 $s>1-.246z$，因为 $.246(1-.246z)>.20$。这又给出
$$
 r\sigma=s\sqrt{U/(C/N)}>(1-.246z)\sqrt{.945/.20}
       >\frac{1.90-.38z}{1-2(1.91/60)},
$$
最后一步在 $0,.75$ 检验。与 $\sigma\le\eta/(1-2\theta)$ 矛盾。由 $H^2=CU$ 得到第三个下界。

## 3. 总方差与加权平方和

写 $\bar t=T/d,\ H_*=dh(\bar t),\ P_*=T-H_*,\ V_*=bC-H_*^2$，
$$
 \delta_* =.70/N,\qquad D_V=V-V_*\ge0,\qquad B_*=V-1/4+\delta_* .
$$
用 $\phi(v)=\{v\}(1-\{v\})$。有
$$
 V_*\ge\max(\phi(P_*),1/4-\delta_*),\qquad
 B_*\ge D_V,\qquad
 V\ge\phi(P)+(1-1/(2H))D_V.                                    \tag{7}
$$
第一项的整数检验由[等量方差证明](PROJECTIONS_ZH.md)第 2 节。为得精细下界，令 $k=\lfloor P_*+1/2\rfloor$，$a=P_*-k+1/2$。取 $j=k-1,k$ 两条该文式 (9)，按 $1-a,a$ 加权。它们适用，因为 $k\ge bT-1/2$，$k+1\le T-H+1.5<d\theta\le n$，且 $(k+1)/(db+k+1)\le\theta$。这保证相应平方的零点均在可用范围，正如该文式 (9) 的推导。两个平方底数之差为 $1-\bar t$，于是
$$
 V_*\ge1/4-a(1-a)+\frac{k-1}{k}\frac{(1-\bar t)^2}{1-2\bar t}a(1-a)
     \ge1/4-1/(4k)>1/4-\delta_* .
$$
最后用 $|P-P_*|=D_V/(H_*+H)$。这也给出 $V>0$。

定义 $Y_i=-H(g_i-G)$，则
$$
 \sum t_iY_i=0,\qquad E=\sum t_iY_i^2=H^2\Xi,\qquad
 (\Sigma\mathbf1)_i=t_i(V/T+Y_i).
$$
有
$$
     E\le e b B_*,\quad e=.768,\qquad
     E\le e b D_V\quad\text{若 }V\le1/4+\delta_* /(1-ce),\quad c=1.11 .     \tag{8}
$$
事实上由有理函数的差分，
$$
 H_*-H=\frac{\kappa}{(1-2\bar t)^2}\sum\frac{(t_i-\bar t)^2}{1-2t_i},
 \qquad \Xi\le\sum t_i(g_i-g(\bar t))^2\le(\eta+\sigma)(H_*-H).
$$
最后一步用 $\kappa\tau/(1-2\tau)=\eta+\sigma$。由 (4)，
$$
 E\le\frac{H(\eta+\sigma)}2D_V
   \le\frac34[U+\sqrt{U\chi(3w-4\Xi)}]D_V .                      \tag{9}
$$
若 $E\le(3/4)UB_*$ 已足够，否则 $\Xi>3B_* /(4C)$，所以 $\chi(3w-4\Xi)\le.75/T$。用 $U\le b$ 即得 (8) 的第一式。对第二式直接用 $\chi(3w-4\Xi)\le3V/T$。

## 4. 例外坐标的选择和准确回归

只考虑 $t_i>0$ 的标签，零标签最后补回。设 $I$ 为例外标签，$J$ 为其余低标签。初始 $I$ 为空。记
$$
 \begin{gathered}
 M=\sum_I t_i,\quad T_0=T-M,\quad s_I=\sum_I t_iY_i,\quad
 E_c=\sum_I t_iY_i^2+s_I^2/T_0,\quad
 y=E_c/(bB_*),\\
 G_0=\sum_J t_i g_i/T_0,\qquad
 Y_i^0=-H(g_i-G_0)=Y_i+s_I/T_0\quad (i\in J).
 \end{gathered}
$$
若 $B_*=0$ 取 $y=0$。有 $\sum_J t_i(Y_i^0)^2=E-E_c$。每当存在 $i\in J$ 满足
$$
      |Y_i^0|>\delta\sqrt{B_+},\quad
      \delta=.065,\quad B_+=\max(B_*,f_0^2),\quad f_0=.18 ,
$$
就把它移入 $I$，重算 $G_0$。增加量恰为 $[T_0/(T_0-t_i)]t_i(Y_i^0)^2$。因此整个过程中
$$
          M\le\frac{b y B_*}{\delta^2 B_+}\le y/\delta^2,\qquad
          0\le y\le e,\qquad T_0>1200 .                         \tag{10}
$$
可逐步使用该界，因为现有 $T_0>1200$ 时移去一个标签仍有正的余组质量。过程终止后每个 $|Y_i^0|\le\delta\sqrt{B_+}$。由 $G_0\le\eta-\kappa T_0/d$ 得 $G_0\le.0266$。

### 4.1 例外组的具体抽样

取 $X=B_I$。写 $m=(1+g_+)M,\ \xi=(\beta+g_+^2)M/b$。则
$$
 \Sigma_{II}\succeq b(1-\xi)\operatorname{diag} t_I,\qquad
 \left|\frac{W_{ij}}{p_i p_j}-1\right|\le(\beta+g_+^2)/b^2 .
$$
下面取 $q=2$，令
$$
 \begin{aligned}
 d_0&=\sqrt{12m}+12,\qquad d_1=\sqrt{15m/2}+9+m,\qquad L=2m+d_0,\\
 U_0&=d_0/2+2\sqrt{2L},\qquad U_1=d_1/2+2\sqrt{2L}.
 \end{aligned}
$$
把 $g_i/g_+$ 的正负两侧各分成两段，每段按 $2p_i$ 两两独立激活，各段独立。由[双侧计数引理](BALANCED_CAP_ZH.md)第 1、3 节，激活数至多 $L$，激活数和归一化权重和的偏差分别至多 $d_0,d_1$。如[共享校正量第 6.1 节](SHARED_LAYERS_ZH.md)，用匹配实现激活后的公平符号相关性。确实，$\ell$ 个激活点的完全图可分成至多 $\ell$ 个匹配，给每个匹配长度 $(\beta+g_+^2)/b^2$ 的互斥区间。总长度小于 1。边在自己区间内按所需相关绝对值命中，命中的两点使用相同或相反的公平符号。各块符号取两两独立，由双侧计数引理第 2 节同时控制计数和归一化权重和。每种块权重平方和至多 $2L$，故取激活且符号为正的坐标为 1 时，所得例外律满足 (3) 在 $I$ 上的全部矩，且
$$
 \left|\sum_I(X_i-p_i)\right|\le U_0,\qquad
 \left|\sum_I g_i(X_i-p_i)\right|\le g_+U_1 .                   \tag{11}
$$
此处使用的符号引理只要求块间相关为零。

给定 $X=x$，令
$$
 v=\Sigma_{II}^{-1}(x-p_I),\quad Q_x=t_I^\top v,\quad G_x'=h_I^\top v,\qquad
 q_i^x=p_i+(\Sigma_{JI}v)_i=t_i[1-\beta Q_x-(1+G_x')g_i].
$$
置 $P_x=\sum_J q_i^x,\ P_0=T_0(1-G_0),\ R_x=|x|+P_x-P$，其中 $|x|$ 为例外计数。空例外时所有回归项取零。将 $\Sigma_{II}v=x-p_I$ 分别按 1 和 $g_i/g_+$ 求和，得二阶线性系统。除以 $b$ 后系数阵与单位阵的最大绝对行和距离至多 $\xi<1$。因此
$$
 \begin{gathered}
 z_*=\max(U_0,U_1)\xi/(1-\xi),\quad
 |Q_x|\le Q_+=(U_0+z_*)/b,\quad |G_x'|\le G_+'=g_+(U_1+z_*)/b,\\
 \mathbb E(G_X')^2=h_I^\top\Sigma_{II}^{-1}h_I
           \le v_g^2:=g_+^2 M/[b(1-\xi)],\qquad \epsilon=\beta Q_++g_+G_+',\\
 |P_x-P_0|\le\epsilon T_0,\quad R_x=\beta A Q_x-HG_x',\quad
 |R_x|\le\epsilon A.                                          \tag{12}
 \end{gathered}
$$
最后两项使用 $R_x=(\Sigma\mathbf1)_I^\top v$ 及 $H=\sigma A$。在后续各层中将实现 $\mathbb E[B_J\mid X=x]=q^x$，这就保证了所有跨组矩。

### 4.2 回归方差的封闭公式

记 $W=\mathbb E R_X^2,\ V'=V-W$。以下计算仅涉及给定半正定协方差矩阵的投影，允许先用实随机变量表示这些矩。$\Sigma$ 半正定由 $F\le1$ 或 (4) 得到。将总数变量记为 $S$，记投影前的向量 $U_I=B_I-t_I S/T$，$a_I=(t_iY_i)_{i\in I}$。由 (3)，
$$
 \operatorname{Cov}(U_I,S)=a_I,\qquad
 K:=\operatorname{Cov}U_I
       =b(\operatorname{diag}t_I-t_I t_I^\top/T)-a_Ia_I^\top/H^2 .
$$
第一项的逆为 $(\operatorname{diag}(1/t_I)+\mathbf1\mathbf1^\top/T_0)/b$。设 $D_c=b-E_c/H^2>0$，$m_I=t_I/T$。一次秩一求逆给出
$$
 \begin{aligned}
 W_0&=a_I^\top K^{-1}a_I=E_c/D_c,\qquad
 \delta_c=m_I^\top K^{-1} a_I=s_I/(T_0 D_c),\\
 D_0&=m_I^\top K^{-1}m_I
   =M/(bTT_0)+s_I^2/(b H^2 T_0^2 D_c),\\
 V'&=\frac{V-W_0}{(1+\delta_c)^2+D_0(V-W_0)} .                   \tag{13}
 \end{aligned}
$$
最后一行可将 $S=a_I^\top K^{-1}U_I+$ 正交余项代入 $B_I=U_I+m_I S$，或在联合逆中代换 $U_I=B_I-m_I S$ 读取 $S^2$ 的系数。这里 $W_0\le eB_* /(1-eV/H^2)<V$。

得到
$$
                      W\le c y B_*,\qquad c=1.11.               \tag{14}
$$
为核查，取 $D_-=1-y V_{\max}/H^2,\ V_{\max}=10.72$。由 $s_I^2\le ME_c$、(10) 及 $D_c\ge bD_-$，有
$$
 |\delta_c|\le \frac{yB_*}{\delta\sqrt{B_+}T_0D_-},\qquad
 D_0\le M/(bTT_0)+\delta_c^2/H^2 .
$$
取 $t_+=\max(V_{\max}/\sqrt{V_{\max}-1/4},(1/4+f_0^2)/f_0)$，则 $V/\sqrt{B_+}\le t_+$，用 $V/\sqrt{V-1/4}$ 在所需区间上的端点即可。式 (13) 给出 $W\le W_0+V[2|\delta_c|+\delta_c^2+D_0V]$，因为分母不超过 1 时 $W\le W_0$。除以 $yB_*$ 并略放宽为
$$
 \frac{W}{y B_*}\le\frac1{D_-}+\frac{2t_+}{\delta bT_0D_-}
 +\frac{t_+^2}{\delta^2}\left[\frac1{bTT_0}
       +\frac{y(1+V_{\max}/H^2)}{bT_0^2D_-^2}\right]\le1.102553 .
$$
若 $yB_*=0$ 则 $I$ 为空，直接成立。

### 4.3 条件整数方差

可给每个例外状态指定方差 $V_x\ge\max(1/5,\phi(P_x))$，且 $\mathbb E V_X=V',\ V_x\le10.72$。当 $V'\ge1/4$ 统一取 $V_x=V'$。其余情形由 (7)、(8)、(14)，
$$
 B_*<\delta_* /(1-ce),\qquad V'\ge1/4-\delta_*,
 \qquad W\le ce D_V,\quad W<\delta_* ce/(1-ce).
$$
记 $s_0$ 为 $P$ 到最近整数的带符号差。若 $|s_0|\le.45$，则
$$
 \max(1/5,\phi(P_x))\le1/4-(.05-|R_x|)_+^2 .
$$
由 Jensen 及 $\sqrt W+\sqrt{\delta_*}<.05$，其期望至多 $V'$。若 $|s_0|>.45$，用[分段二次估计](EFFECTIVE_DIMENSION_ZH.md)第 5 节，
$$
 \max(1/5,\phi(P+v))\le\phi(P)+(\operatorname{sign}(s_0)-2s_0)v+.12v^2 .
$$
这里 $1/(2|s_0|)-1<.12$，右端的全局最小值大于 $1/5$。取 $v=R_X$ 后 $\mathbb E v=0$，且 $1.12W\le1.12ce D_V\le(1-1/(2H))D_V$，故期望仍至多 $V'$。在所需下界和 $1/4$ 间按同一比例插值即得 $V_x$。

## 5. 每个计数层只需一个线性修正

现在只看余组 $J$，所需的随机大小记为 $k$。条件于 $x$，它应有均值 $P_x$、方差 $V_x$。下列 $\mathcal T$ 为余组的总阶乘矩，$D_i$ 为余组未修正的边权行和。
$$
 \begin{gathered}
 D=u-2G_0,\quad D'=D-(\eta-G_0)/T_0,\quad
 \mathcal T=\sum_{i\ne j\in J}W_{ij}=T_0^2 D',\\
 D_i=\sum_{j\in J,\ j\ne i} W_{ij}
       =t_i[(u-G_0)T_0-\eta-(T_0-1)g_i].
 \end{gathered}
$$
这里 $0<D'\le D$，因为 $G_0\le\eta$，且 $D\ge1-1/3600-2(.0266)$. 又 $\mathcal T=\mathbb E[P_X(P_X-1)+V_X]$。确实 $\operatorname{Var}(P_X)=\mathbf1^\top\Sigma_{JI}\Sigma_{II}^{-1}\Sigma_{IJ}\mathbf1$，$\mathbf1^\top\Sigma_{JJ}\mathbf1-\operatorname{Var}(P_X)=V'$，因为 $\sum_J B_i$ 和总数对 $B_I$ 做回归时的残差相同。

设 $\omega_i=t_i/T_0$，解下面的线性方程
$$
 (1-2\omega_i)Z_i+\bar Z=Y_i^0,\qquad \bar Z=\sum_J\omega_i Z_i .       \tag{15}
$$
其左侧在以 $t_i$ 加权的内积下正定，因 $o=\max\omega_i\le\tau/T_0<1/2$。对每个状态和计数层选一个实数 $\ell$，令
$$
 w_i=\frac1D\left[\ell Z_i+\frac{Y_i^0-Z_i}{H}\right],\qquad
 W_{ij}^{xk}=D t_i t_j(1+w_i+w_j),\quad i\ne j.                       \tag{16}
$$
允许同一 $x,k$ 对应多个带权子状态，符号 $\ell$ 亦可依赖子状态。原矩为 $\ell=1/H$ 的情形。由 (15)，修正后的行和为
$$
 D_i+t_i T_0Y_i^0(\ell-1/H) .
$$
行和增量之和为零，因此每层的边权总和都是 $\mathcal T$。在每层用[线性边权判据](LINEAR_CLIQUE_ZH.md)，使异项原始矩等于 $k(k-1)W_{ij}^{xk}/\mathcal T$，边际由 $k$ 倍的行和除以 $\mathcal T$ 给出。只需
$$
 \begin{aligned}
  \mathbb E[k\ell\mid X=x]&=T_0 m_x,\qquad
       m_x=\frac{P_x/T_0^2+D'(1+G_x')}{H},\\
  \mathbb E[k(k-P_X)\ell]&=T_0 B_0,\qquad
       B_0=D'\left(1-\frac{\mathbb E R_XG_X'}H\right)+\frac{V'}{H T_0^2}.
 \end{aligned}                                                       \tag{17}
$$
验证第一式时，将 $P_xD_i+t_i T_0 Y_i^0(T_0m_x-P_x/H)$ 展开，得到 $\mathcal T q_i^x$。验证第二式时，由 $\mathbb E G_X'=0,\ \mathbb E |X|G_X'=\sum_I h_i$ 及 $P_X=P+R_X-|X|$，有
$$
 \frac{\mathcal T}{H T_0}-\mathbb E[(P_X-1)m_X]=B_0 .
$$
故 (17) 给出 $\mathbb E[k(k-1)\ell]=\mathcal T/H$，按 (16) 混合后余组的全部异项矩恰为 $W_{ij}$。这将许多行和条件化为每个状态一个标量条件和一个全局条件。

## 6. 允许两位置偏移的整数舍入

设
$$
 f=\sqrt{\max(f_0^2,B_*(1-cy))},\quad
 h_0=\gamma f,\quad \gamma=.9969,\qquad
 a_x=(1+P_x/P_0)/2.
$$
有 $\mathbb E a_X=1$。选择 $\Lambda\ge1$ 使
$$
 \frac{f |m_x|}{D a_x}\le\Lambda,\quad
 \frac{|B_0|}{D}+\frac{f^2}{D^2\Lambda}\mathbb E\frac{m_X^2}{a_X}
           \le\Lambda .                                            \tag{18}
$$
另有 $f_0|m_x|/(Da_x)\le.28$。具体上界在第 7 节。令 $\sigma_x=h_0m_x/(D\Lambda a_x)$，取符号 $J_x=\pm1$，条件均值为 $\sigma_x$。对 $\zeta=1,-1$ 分别作如下构造，
$$
        k\ell=\frac{T_0 D\Lambda a_x}{h_0}J_x,\qquad
        \mathbb E[k\mid x,J_x]=P_x+\zeta h_0(J_x-\sigma_x).          \tag{19}
$$
因此 $\mathbb E[k\ell\mid x]=T_0m_x$，而 $\mathbb E[k(k-P_X)\ell]/T_0=\zeta D\Lambda\mathbb E[a_X(1-\sigma_X^2)]$。由 (18)，后一个量的两种取值包住 $B_0$。只需按同一比例混合这两种构造即可实现 (17)。

### 6.1 在保持条件均值时补足方差

先把 (19) 的实数位置按相邻整数舍入。由 (7)、(14)，若 $f>f_0$，则
$$
 V'\ge1/4+f^2-\delta_*\ge1/4+h_0^2 ,
$$
因为 $\gamma^2\le1-\delta_*/f_0^2$。初次舍入产生的方差不超过 $h_0^2(1-\sigma_x^2)+1/4\le V_x$。

若 $f=f_0$，两位置间距小于 1，且 $|\sigma_x|\le.28$。落在同一相邻整数区间时，初次舍入的方差为 $\phi(P_x)$。若两位置分居整数 $j$ 两侧，写 $v=P_x-j$。舍入后 $(k-j)^2=|k-j|$，取条件平均得到方差
$$
 h_0(1-\sigma_x^2)+\zeta\sigma_x v-v^2
       \le f_0+\sigma_x^2/4<1/5\le V_x.
$$
两种情形均可先在原来的两个位置上各加独立的公平符号乘 $\sqrt{V_x}$，再做相邻整数舍入，这时方差至少为 $V_x$。在这两种舍入之间按状态选混合比例，即有准确条件方差，且 (19) 未改变。所有层号均满足
$$
        |k-P_x|\le 2h_0+\sqrt{V_x}+1\le 3\sqrt{10.72}+1<10.83=:s_d .
$$
由 (12)，$\epsilon\le.332170$，故
$$
 k\ge(1-G_0-\epsilon)T_0-s_d>700,\qquad
 (1-\epsilon)A-s_d\le n-k-|x|\le(1+g_++\epsilon)A+s_d\le A/(4\tau).
$$
左侧余量为正。这同时处理了原始计数上限与高组拆分。

## 7. 各层的统一估计

在下面的外包中，将 (6)、(10) 中的 $T,C,H,T_0$ 替换为下界，将 $G_0$ 替换为上界，$D$ 用下界。所有分母均正。设 $p=1-G_0$，
$$
 \lambda_-=p-\epsilon-s_d/T_0,\quad
 \lambda_+=1+g_++\epsilon+s_d/T_0,\quad a_-=1-\epsilon/(2p).
$$
有 $a_x\ge a_-$，$\lambda_-\le k/T_0\le\lambda_+$。还需要
$$
 \frac{a_x}{k/T_0}\le K_1=\frac{a_-}{\lambda_-},\quad
 \frac{a_x^2}{k/T_0}\le
 K_2=\frac{1+\epsilon^2/[4p(p-\epsilon)]}{p}
              \frac{p-\epsilon}{\lambda_-}.                      \tag{20}
$$
确实令 $u_x=P_x/T_0$，则 $(1+u_x/p)/(2(u_x-s_d/T_0))$ 随 $u_x$ 递减，在 $p-\epsilon$ 取上界。第二式用
$a_x^2/u_x=[1+(u_x-p)^2/(4p u_x)]/p$。这样条件均值偏差对能量的影响只从二次项开始。将 $p$ 换为下界时 $K_1,K_2$ 均增大，可将 $K_1$ 写成 $(1/(2p))(1+(p+s_d/T_0)/\lambda_-)$ 来看。

### 7.1 满足 (18) 的选择

设 $V_{\max}=10.72,\ v_R=\sqrt{cyV_{\max}}$，并写
$$
 \begin{aligned}
 B_1&=1+v_Rv_g/H+V_{\max}/(D H T_0^2),\\
 b_1&=\frac{1+G_+'+(1+g_++\epsilon)/(D T_0)}{H a_-},\\
 b_2&=\frac{f^2}{H^2 a_-}
 \left[\left(1+\frac{1+g_+}{D T_0}\right)^2+
 \left(v_g+\frac{\sqrt{V_{\max}}+\sqrt M}{D T_0^2}\right)^2\right],\\
 \Lambda&=\max\left(f b_1,\frac{B_1+\sqrt{B_1^2+4b_2}}2\right).
 \end{aligned}                                                      \tag{21}
$$
由 (12)、(14)，$|B_0|/D\le B_1,\ |m_x|/(Da_x)\le b_1$。又 $\operatorname{Var}|X|\le bM$，$P_X=P+R_X-|X|$，所以 $\sqrt{\operatorname{Var}P_X}\le\sqrt{V_{\max}}+\sqrt M$。将 $m_X$ 的平方平均写成均值平方加方差，再用 $D'\le D$ 得 $f^2\mathbb E(m_X^2/a_X)/D^2\le b_2$。因此 (18) 成立。

### 7.2 能量和极差

由 (15) 得 $\bar Z=\sum\omega_i^2 Z_i$。在 $\|\cdot\|_\infty$ 下有 $\|Z\|_\infty\le\|Y^0\|_\infty/(1-3o)$。在 $\|z\|_t^2=\sum_J t_i z_i^2$ 下，正定性给出 $\|Z\|_t\le\|Y^0\|_t/(1-2o)$。由 (16)，设 $q=\ell/D,\ h=1/(DH)$，则
$$
\bar w=\sum\omega_i w_i=(q-h)\bar Z,\qquad
\sum\omega_i^2 w_i-\bar w=h\sum\omega_i^2Y_i^0 .
$$
末项一般非零。以下使用[逐层中心化引理](universal_high_center_ZH.md)第 2 节的式 (1)。本档 $t_i\le.062<1/3$，故由 $D=\kappa\sum_i\omega_i/(1-2t_i)$ 得 $h\|Y^0\|_\infty\le1$。另有 $o<1/3$。后续分档使用同一引理时，低目标的上限见[高维条件](universal_high_center_ZH.md)与[第四至七档逐段复核](REVIEW_SHIFT_CENTER_ZH.md)。令
$$
 \begin{gathered}
 A_w=\left(\Lambda K_1+\frac{3of}{D H}\right)
         \frac{\delta}{\gamma\sqrt{1-cy}(1-3o)},\qquad
 R=\frac{(1+o)A_w}{1-2o A_w},\\
 E_2=\left(\frac{\Lambda\sqrt{K_2}+3of\sqrt{\lambda_+}/(D H)}
                {(1-2o)(1-2o A_w)\gamma}\right)^2
                   \frac{e-y}{1-cy}.
 \end{gathered}                                                     \tag{22}
$$
由 (19)、(20) 及 $\sqrt{B_+}/f\le1/\sqrt{1-cy}$ 有 $(|q|+3oh)\|Y^0\|_\infty/(1-3o)\le A_w$，且本档 $2oA_w<1$。因此对线性边权用 $x_i=\omega_i,\ r_i=(w_i-\bar w)/(1+2\bar w)$ 时，逐层引理给出 $\max|r_i|\le R$ 及
$$
 \|r\|_t\le\frac{(|q|+3oh)\|Y^0\|_t}{(1-2o)(1-2oA_w)} .
$$
再用 $\|Y^0\|_t^2=E-E_c\le b B_*(e-y)$、$\sqrt{k/T_0}\,|q|\le\Lambda\sqrt{K_2}/h_0$ 得 $(k-1)\sum\omega_i r_i^2\le E_2$。这里保留了 $a_x^2/(k/T_0)$，只将 $3o$ 所在的小项另用 $\lambda_+$ 控制。该推导修正了旧版的加权平均等式，式 (22) 的常数保持不变。

### 7.3 区间核验与结论

用[线性边权界 (3)](LINEAR_CLIQUE_ZH.md)，其中 $M$ 换成 $X=\tau\lambda_+$，能量上界是 $E_2$，$k$ 下界为 $\lambda_-T_0$。令 $d_0=1-X-(1-2X)R$，$\rho=X(1+2R)/(1+R)$。只需 $R,X<1/2,\ E_2<d_0$，且
$$
 \begin{gathered}
 S_{\min}=\lambda_-T_0[1-X(1+R)/(1-\rho/(\lambda_-T_0))]>10/7,\\
 d_y^*=\left(\frac{\rho}{1-\rho}\right)^2 < .4J_2(S_{\min}),\qquad
 d_z^*=\frac{4R^2}{d_0(d_0-E_2)}+\frac{d_y^*}{\lambda_-T_0}
                                      <4J_2(S_{\min}),
 \end{gathered}
$$
其中 $J_2$ 是[双方向定理](TWO_CONTRASTS_ZH.md)第一行的系数，取 $K=k$。这还保证所有层边际小于 1，因而余组标签数大于 $k$。

[有理程序](guard_shifted.py)把 $[0,.768]$ 等分成 768 个闭区间。对 $[l,h]$ 取 $M\le h/\delta^2,\ T_0\ge.39(3600)-h/\delta^2$，用 $h$ 求 (11) 至 (14)、(20) 和 (21) 中递增项的上界。取 $f\le\sqrt{V_{\max}(1-cl)}$，并用 $(e-l)/(1-cl)$ 估计 (22) 末项，因为 $ce<1$。平方根用整数平方根双向外包。在每段上先确认分母正，再逐项向外估计。所得各列上界如下，最大值可来自不同区间。

| $W/(yB_*)$ | 匹配总时长 | $\epsilon$ | $f b_1$ | $\Lambda$ | $R$ | $E_2/d_0$ | $d_y^*$ | $d_z^*$ | $d_z^*/(4J_2)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.102553 | .666228 | .332170 | .634101 | 1.066831 | .237583 | .947827 | .012795 | .707812 | .886273 |

另有 $f_0 b_1<.28,\ S_{\min}>600$。所有层均能分解。依次按例外状态、(19) 的符号与层、固定大小子集抽样，即得到 (3) 的同一个联合律。第 1 节拆回高组后给出所求上界。分支包络本身为下界，故 (1) 成立。

## 8. 正单纯形起点

由[分支比较](TWO_MASS_ALL_BUDGETS_ZH.md)第 5 节，当
$$
 R_n=n-1+\max_{2\le p\le n-1,\ p\in\mathbb Z}
           \{p+\sqrt{(n-1)p(n-p)}\},\qquad \lceil R_n\rceil\ge216\,000
$$
时，准确起点为 $\lceil R_n\rceil$。起点以上由 (1) 和分支比较，前一格只需严格的分支下界。特别地 $n\ge5567$ 时固定 $p=2821$ 即可。在 $n=5567$ 处有 $5566\cdot2821\cdot2746>(215999-5566-2821)^2$，随后左侧对应的根式分支递增。此前写出的 $3600$ 漏计了主项 $n^{3/2}/2$ 中的系数。此处仍有未在 (1) 内的有限维数需要处理。

## 9. 有理检查

[重算程序](audit_shifted.py)先运行[统一区间检查](guard_shifted.py)。然后用两个可交换类型表示 $J$，在每层上直接由两个整数端点与相邻舍入的混合构造第一个类型的计数，另一个类型取补。样例中的例外律通过零个、一个、两个命中的显式概率恢复。程序按原始边权和原始误差矩核对最终混合，不依赖第 7 节各层的存在性判据。平方预算换支处取 $s=76,80,100,154,252$，$n=s^2,\ d=(s^3+3s^2-2)/2$，直接验证根式等号。另取 $(d,n)=(216000,5776),(220000,5776),(216000,7500)$，以整数平方根给出对应分支的有理上包，逐个合法分支检查。后一组仅检验代入上包系数时的公式和整数律。

日志中共有 78 个轮廓、102 次剥离、240 个状态、2,504 个条件层和 9,872 个带权整数原子，按类型检验 936 个原始误差矩条目及相应的低组阶乘矩。16 例有 $V'<1/4$，其中 10 例同时剥离了例外标签。有限样例与解析证明的适用范围分别记录。
