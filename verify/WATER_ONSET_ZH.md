# 水位恒等式与正单纯形区间

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**工作定理。** 对所有整数 $n\ge10$，任意实质量和任意欧氏几何，
$$
 \boxed{d+1\ge\tfrac12n^{3/2}+\tfrac32n+\tfrac{12}{5}\sqrt n+2+\tfrac{20}{\sqrt n}
 \quad\Longrightarrow\quad C(d,n)=E(d,n)=\frac{d+1-n}{dn}.}      \tag{1}
$$
本页用[单方向逆协方差判据](CONTRAST_ZH.md)和水位方程加强[原来的上界](ANCHOR_PRECISION_ZH.md)。水位估计还可在相邻层分支一侧使用。

## 1. 用水位条件估计平方和

记 $m=d+1,\ \beta=b/n,\ \eta=1-b,\ u=1-\beta,\ \theta=\eta/u<1/2,\ a=1-2\theta>0$。先允许 $m\theta\le n$。对 $m$ 个非负目标 $x_i$，$\sum x_i=n$，取
$$
 0\le \sigma\le\sigma_*=\eta/a,\quad
 \tau=(\eta+\sigma)/(u+2\sigma),\quad
 g_i=\begin{cases}(\eta-u x_i)/(1-2x_i),&x_i\le\tau,\\
                   -\sigma,&x_i>\tau,\end{cases}
 \qquad \sum_i x_i g_i=0.
$$
存在性见[水位证明第 1 节](ANCHOR_PRECISION_ZH.md)。令 $y=\sigma/\sigma_*$，有
$$
 \boxed{ F:=\frac1b\sum_i x_i g_i^2
 \le \frac{n\sigma(\eta-a\sigma)}b
 = B[1-4(y-1/2)^2],\qquad B=\frac{n\eta^2}{4ba}. }            \tag{2}
$$

证明如下。对 $x=x_i\le\tau$ 记 $f(x)=x(g_i+\sigma)$，$v(x)=ux/(1-2x)$，则
$$
    f(x)-\theta\sigma=(\theta-x)(v(x)-\sigma),\qquad
    g_i=\eta-a v(x).
$$
对高标签定义 $f(x_i)=0$。若 $0<\sigma<\sigma_*$，令 $t=\sigma/(u+2\sigma)<\theta$，$f(t)=\theta\sigma$。对每个坐标，
$$
 f(x_i)[g_i-(\eta-a\sigma)]
 \le -\frac{a\theta\sigma}{\theta-t}\,[f(x_i)-\theta\sigma].      \tag{3}
$$
对高标签左边为零，右边非负。对低标签，令 $L=\theta\sigma/(\theta-t)$，只需
$$
 [f(x)-L(\theta-x)](v(x)-\sigma)\ge0.
$$
当 $x\le t$ 时 $f(x)\le\theta\sigma\le L(\theta-x)$，两因子皆非正。当 $t\le x\le\theta$ 时两因子皆非负，$\theta<x\le\tau$ 时亦然。加总用 $\sum f(x_i)=n\sigma$ 和 $\sum f(x_i)g_i=bF$，右边总和非正，得到 (2)。$\sigma=0$ 时所有非零目标都有 $g_i=0$。$\sigma=\sigma_*$ 时，$f(x_i)\le\theta\sigma_*$，低标签仅在 $\theta$ 取等，故全体为 $\theta$ 且 $F=0$。

更一般地，当低标签数至多 $d$、$d\theta\le n$ 时，只在低标签上求和可再减去
$$
     \frac{a\theta\sigma^2(n-d\theta)}{b(\theta-t)}
$$
这一项。式 (1) 的证明不使用这个额外余量。

## 2. 同时抽取全部标签

从现在起 $b=(m-n)/(m-1),\ \theta=n/m$，令
$$
 \tau_*=2\theta(1-\theta),\qquad P_*=(1+\sigma_*)\tau_*,
 \qquad S_0=bn-1 .
$$
对 $S\ge10/7$ 用[单方向判据](CONTRAST_ZH.md)中的 $J(S)$。足够验证
$$
 2P_*<1,\quad \frac{\beta+\sigma_*^2}{b^2}<1,\quad S_0>10/7,\qquad
 B(1-4w^2)+D_2(a+\tfrac12+w)^2\le1\quad(-1/2\le w\le1/2),
 \quad D_2=\frac{\eta^2}{4b^2a^2 J(S_0)}.                       \tag{4}
$$
事实上，[拆分证明第 1.1 节](ANCHOR_PRECISION_ZH.md)只用前两项，将每个原标签的 $(x_i(1-g_i),bx_i)$ 拆为 $(p_l,D_l)$，满足
$$
 p_l(1-p_l)=D_l-\frac{\beta+g_i^2}{b^2}D_l^2,\quad
 \sum_{l\in i}p_l=x_i(1-g_i),\quad \sum_{l\in i}D_l=bx_i.
$$
每个 $D_l<1/2$。低标签用 $D_l=bx_i\le b\tau_*$，高标签用小根，因系数严格小于 1，$D_l<1/2$ 对所有 $0<p_l<1$ 均成立。设 $D=\operatorname{diag}(D_l)$，$z_l=g_i/b$。于是 $\sum p_l=n,\ \sum D_l=bn,\ \mathbf1^\top Dz=0,\ z^\top Dz=F$。目标协方差
$$
 V=D-\frac{D\mathbf1\mathbf1^\top D}{bn}-Dzz^\top D
$$
具有上述二元对角元，且 $S=\operatorname{tr}V\ge bn-(1+F)\max_lD_l>S_0$，因为下式保证 $F<1$。取 $w=y-1/2$，(2)、(4) 给出
$$
       \frac{(\eta+\sigma)^2}{4b^2(1-F)}\le J(S_0)\le J(S).
$$
因此 $V$ 在 $\mathbf1^\perp$ 上正定，逆二次型为 $D^{-1}+zz^\top/(1-F)$。向量 $z/\sqrt{1-F}$ 的极差平方不超过 $4J(S)$。应用单方向判据得到总数固定为 $n$ 的二元联合律。合并原标签，偏差是 $-x_i g_i$，将偏差外积加回协方差得 $M=bQ$。

## 3. 全部预算的外包

固定 $n$，只须在 (1) 的实数端点 $m$ 验证 (4)。增大 $m$ 会减小 $\theta,\eta,\sigma_*,B$ 并增加 $b,S_0$。第二个二次项可以写成 $(\eta/b)^2(1+y/a)^2/[4J(S_0)]$，对每个固定 $y$ 也递减。另有 $\beta/b^2=1/(bn)$。

为消去首项相减，写 $x=1/\sqrt n$，
$$
 r=\tfrac{24}5+4x+40x^2,\quad D=1+3x+rx^2,\quad
 L=D-2x,\quad M=D-4x,\qquad Q=LM .
$$
此处 $D,M,Q$ 为标量。则 $m=D/(2x^3),\ b=L/(D-2x^3),\ \theta=2x/D,\ a=M/D$。直接展开得
$$
 \begin{aligned}
 B&=\frac{(1-x^2)^2}{(1-2x^3/D)Q},\\
 \frac{1-B}{x^2}
 &=\frac{2r+1+(r^2-1)x^2-2xQ/D}{(1-2x^3/D)Q},\\
 \frac{D_2}{x^2}&=\frac{(1-x^2)^2D^2}{Q^2 J(S_0)}.
 \end{aligned}
$$
在 $[0,317/1000]$ 上二分，直到各段通过。对 $D,L,r$ 用端点，$M=1-x+rx^2$ 逐项包住。取 $\theta$ 和 $\sigma_*$ 的上界检查 $\theta<1/4,\ 2P_*<1,\ b>1/2,\ 2x^2+\sigma_*^2/b^2<1$。用 $1/S_0=x^2/(b-x^2)$ 检查区域并向下估计 $J(S_0)$。取 $(1-B)/x^2$ 与 $B/x^2$ 的下界，取 $D_2/x^2$ 与 $a$ 的上界，再精确最大化
$$
      (D_2/x^2)(a+1/2+w)^2-4(B/x^2)w^2
$$
的上包二次式。这里 $a+1/2+w>0$，最大值在 $0\le w\le1/2$ 取得。包含 0 的那一段对 $B/x^2$ 下包时也只需右端的 $x^2$。各端点比较均为有理数。[程序](guard_water_onset.py)得到 1,000 段，最大深度 13。故 (4) 成立，正单纯形均匀目标和原稿 $j=n-1$ 分支给出反向不等式。

## 4. 对起点的意义

记 $R_n=n-1+\max_{2\le p\le n-1,\ p\in\mathbb Z}(p+\sqrt{(n-1)p(n-p)})$。结合[相邻层比较](TWO_MASS_ALL_BUDGETS_ZH.md)得
$$
 \lceil R_n\rceil\le T_n\le
 \left\lceil \tfrac12 n^{3/2}+\tfrac32n+\tfrac{12}{5}\sqrt n+2+20/\sqrt n\right\rceil-1 .
$$
该显式估计适用于尚未单独确定起点的预算。已有整列证书或[大维数定理](SHARED_LAYERS_ZH.md)给出准确起点时，使用准确值。式 (1) 本身没有消除换支附近的全部缺口。
