# 水位起点的一个纯代数加强

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

对所有整数 $n\ge4$ 和 $d\ge1$，有
$$
 \boxed{\quad d+1\ge \frac12 n^{3/2}+\frac32 n+2\sqrt n+2
       \ \Longrightarrow\ 
       C(d,n)=E(d,n)=\frac{d+1-n}{dn} .\quad} \tag{1}
$$
这是[原水位起点](WATER_ONSET_ZH.md)的一个较短的独立上界。该文使用的余项为 $12\sqrt n/5+2+20/\sqrt n$，预算从 10 起。本页改用[固定总数几何](UNIVERSAL_GEOMETRY_ZH.md)第 10.1 节第二条和第 13.2 节的拆分，直接证明式 (1)。它无需 1,000 个水位起点区间，也不以全表闭合为前提。它只给充分起点，准确起点仍需处理较小的维数。

## 1. 拆分与水位

设 $m=d+1,\ b=(m-n)/(m-1),\ \eta=1-b,\ \beta=b/n,\ u=1-\beta$，则 $\theta=\eta/u=n/m$。令 $a=1-2\theta$。在式 (1) 的范围内 $\theta<2/7$。事实上把 $x=1/\sqrt n$ 代入右端 $m_0$，有
$$
 2x^3m_0-7x=(1-2x)^2+4x^3>0 .
$$
于是 $b>1/2$、$bn>1$、$a>0$，并且
$$
 \sigma_*=\eta/a=u\theta/(1-2\theta)\le u(1-\theta)<b,\qquad
 \beta+\sigma_*^2<b^2 .
$$
后一个不等式用
$(b^2-\beta)/u^2=(1-\theta)^2+(1-\theta)(1-2\theta)/(n-1)$。

对任意目标 $x_i\ge0,\ \sum_{i=1}^m x_i=n$，按[水位恒等式](WATER_ONSET_ZH.md)第 1 节选择 $\sigma\in[0,\sigma_*]$，令
$$
 \tau=\frac{\eta+\sigma}{u+2\sigma},\qquad
 g_i=\begin{cases}
      (\eta-u x_i)/(1-2x_i),& x_i\le\tau,\\
      -\sigma,&x_i>\tau,
     \end{cases}
 \qquad \sum_i x_i g_i=0.
$$
该节的平方和估计只用 $m\theta\le n$，这里取等。写 $v=\sigma/\sigma_*-1/2$，则
$$
 F=\frac1b\sum_i x_i g_i^2\le B(1-4v^2),\qquad
 B=\frac{n\eta^2}{4ba}.
$$

为明确拆分对 $4\le n<12$ 也成立，简述所需论证。每个正目标拆成若干份，令各份均值 $p_l$ 和对角量 $D_l$ 满足
$$
 \sum_{l\in i}p_l=x_i(1-g_i),\qquad \sum_{l\in i}D_l=b x_i,\qquad
 p_l(1-p_l)=D_l-c_iD_l^2,\qquad c_i=(\beta+g_i^2)/b^2<1.
$$
低目标直接取一份，$D_l=b x_i<1/2$。高目标以
$D(p)=(1-\sqrt{1-4c_i p(1-p)})/(2c_i)$ 作小根。它在 $[0,1]$ 上凹，$D(0)=0,\ D'(0)=1,\ D(p)\le\min(p,1-p)$，且 $D((1+\sigma)\tau)=b\tau$。设总均值 $p=(1+\sigma)x_i$。当 $p\le1$，比值 $D(p)/p$ 递减，故 $D(p)\le b x_i$。当 $p>1$，取 $\lfloor p\rfloor$ 个 1 和尾数，$D$ 之和至多 $p/3<b x_i$，因为 $\sigma<b,\ b>1/2$。相反，均分成足够多份使 $D$ 之和趋于 $p>b x_i$。在这两种拆分间线性插值，得到所需两种总量，去掉零份后 $0<p_l<1,\ 0<D_l<1/2$。因此无需假定 $2(1+\sigma_*)\tau_*<1$。

## 2. 一个标量不等式

取 $D=\operatorname{diag}(D_l),\ d_0=D\mathbf1,\ h_l=g_i/b$。固定总数为 $n$ 的目标协方差是
$$
 V=D-d_0d_0^\top/(bn)-Dhh^\top D .
$$
有 $\sum D_l=bn>1,\ \sum D_l h_l=0,\ \sum D_l h_l^2=F$，以及 $1/(bn)+h_l^2=c_i<1$。因此[固定总数判据](UNIVERSAL_GEOMETRY_ZH.md)第 10.1 节第二条只需
$$
 F<1,\qquad \frac{(\eta+\sigma)^2}{b^2(1-F)}
              \le 1-(2bn-1)^{-2}.
$$
记 $J=[1-(2bn-1)^{-2}]/4,\ C_2=\eta^2/(4b^2a^2J)$。以下在实数端点 $m=m_0$ 对所有实数 $v$ 证明
$$
 B(1-4v^2)+C_2(a+1/2+v)^2<1. \tag{2}
$$
这即给出所需条件，因为物理范围 $-1/2\le v\le1/2$ 中最后一项为正。合并各份后，目标偏差为 $-x_i g_i$，加回该偏差的外积即得原始误差矩 $b(\operatorname{diag}x-xx^\top/n)$。正单纯形给出反向下界。

实际只需固定 $n$ 在实数端点 $m=m_0$ 核对式 (2)。对于物理范围内每个 $v$，增大 $m$ 时 $b,a,J$ 递增，$\eta$ 递减，因此 $B$ 和 $(\eta/b)^2[1+(1/2+v)/a]^2/(4J)$ 都递减。端点只用于标量比较，标签个数始终取整数。

## 3. 直接因式分解

二次式的余量可用
$$
 \Delta=4(1-B)-\frac{C_2}B[1+4Ba(1+a)]
       =\frac{(1-B)(4B-C_2)-BC_2(2a+1)^2}{B}.
$$
若 $\Delta>0$，第一式给出 $B<1$，第二式给出 $4B>C_2$。对 $v$ 配方，式 (2) 左端在实轴上的最大值为 $1-B\Delta/(4B-C_2)<1$。

在 $m=m_0$ 记
$$
 \begin{gathered}
 D_0=1+3x+4x^2+4x^3,\quad L=D_0-2x,\quad M=D_0-4x,\quad P=D_0-2x^3,\\
 K=L-x^2P=(1-x^2)(1+x+4x^2+2x^3),\quad U=L+K,\quad t=(1-x^2)^2 .
 \end{gathered}
$$
这些分母在 $0<x\le1/2$ 均为正。代入得到
$$
 b=L/P,\quad a=M/D_0,\quad J=LK/U^2,\quad
 B=tD_0/(PLM),\quad C_2/B=x^2PD_0U^2/(L^2MK).
$$
直接展开有
$$
 \begin{aligned}
 PL^3MK\,\Delta
 &=4L^2K(PLM-tD_0)-Px^2U^2[PLD_0+4t(M+D_0)]\\
 &=x^4(1+x)^5(1+4x^2)\,G(x),\\[2mm]
 G(x)&=80+64x+503x^2-3x^3-4x^4-1932x^5-2968x^6\\
 &\quad-3400x^7-800x^8+1152x^9+560x^{10}
       -368x^{11}-320x^{12}-64x^{13}.
 \end{aligned}
$$
所有负项的绝对值之和至多为 $(8789/16)x^2$，只须对每项 $x^j$ 用 $x^2/2^{j-2}$。故
$$
 G(x)\ge80-(741/16)x^2\ge4379/64>0 .
$$
这给出 $\Delta>0$ 和式 (1)。

## 4. 对接高维各档

令 $r=d^{1/3},\ z=r^2/n$。要处理 $r\ge R,\ n\le r^2/z_0$，只需验证
$$
 \sqrt{z_0}\,[2z_0(R^3-1)-3R^2]\ge R^3+4Rz_0 .
$$
这是式 (1) 在最大预算处的端点检验，除以 $R^3$ 后随 $R$ 增大而更容易满足。[标准库核验](universal_high_water_check.py)逐行检查括号为正并平方比较，覆盖 $R=8,9,10,12,15,18,20,25,30,60$ 的十档。第 30 档同时检查 $2/3$ 和 $.666$ 两种分界，共 11 个接缝。它还在 25 个互异整数处用有理数重算清分母后的等式。两侧次数至多为 24，因此该项检验足以证明多项式恒等。见记录。

~~~text
python -I -S -B universal_high_water_check.py
~~~
