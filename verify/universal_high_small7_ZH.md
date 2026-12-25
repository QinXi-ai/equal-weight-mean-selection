# 第七档的 52 个区域只需十次小方差比较

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

[第七档水位](REVIEW_R7_ZH.md)的 52 个区域内，若余组残差方差 $V'<1/4$，有

$$
 W=V-V'\le .67D_V,\qquad
        \mathbb E\max(.215,\phi(P_X))\le V'.
 \tag{1}
$$

沿用[统一小方差证明](universal_high_small_ZH.md)的符号、例外组的矩和剥离界。本页可以独立替换[第七档原小方差部分](review_band7_small.py)的 2,154 个叶盒。水位、上端空域和余组的几何条件仍由[第七档完整核验](review_r7_check.py)负责。第八档及以上的 $1/2$ 结论见[另证](universal_high_small8_ZH.md)，本页只对第七档取 $.67$。

## 1. 输入

以下常数由[第七档清单](review_r7_check1.json)的 104 份配对回执按方向向外取整得到。$N=r^2$，$7\le r\le8$，实际接受的每个区域满足

$$
 \begin{gathered}
 T/N\ge .462,\quad C/N\ge .233,\quad U\ge .552,\quad
 b\ge .78,\quad \eta\ge .158,\quad H/r\ge .40,\\
 (\eta-g_i)/(\eta+\sigma)\le S=.573,\qquad
 \delta_\nu\le .618,\qquad e_\nu\le .863 .
 \end{gathered}
$$

这里的 $\delta_\nu$ 取各区域实际给出的水位缺口系数。记 $R$ 为区域左端，$\widehat\Delta=\delta_\nu/R^2\ge\Delta_s=\delta_\nu/r^2$，故 $0\le D_V\le B=V-1/4+\Delta_s<8.5$。这里用各片的缺口逐点缩放，不把公共上界 $.618/r^2$ 当成实际剥离的输入。$\delta_\nu$ 的回执向上取整，若实际使用的系数更小，则在 $\Delta_s$ 和 $\widehat\Delta$ 中均用未取整值。

32 片取 $(\widehat c,\widehat\lambda)=(.175,.10)$，20 片取 $(.185,.29)$。在 $0\le y\le.863$ 两端代入，均有
$\widehat c^2(1-\widehat\lambda y)\ge .175^2(1-.20 y)$。所以统一证明式 (2) 可取 $c=.175,\ \lambda=.20,\ f=.19$。

## 2. 四段上界

令 $a=H(\eta-G)/U$。沿用[第八档附证](universal_high_small8_ZH.md)第 2 节的两条关系，得到
$0\le a\le S/(1-S)<2$，
$Y_i/U\le S-(1-S)a$ 和 $T\eta^2\ge4aU$。对 $l\le B\le h,\ x\le a\le z_a$，只需代入

$$
 \begin{aligned}
 u_b&=\max(.552,\ .78-(1/4+h)/(.233\cdot49)),\\
 T_b&=\max(.462\cdot49,\ 4xu_b/.22^2),\qquad
 \bar t_b=\max(.462/8,T_b/512),\\
 A&=\min\left(z_a,\frac12-\bar t_b+\frac{1/4+h}{2u_bT_b}
               +\sqrt{\frac{(1-2\bar t_b)(1/4+h)}{u_b T_b}}\right),\\
 j&=\max(.28,\ S-(1-S)A),\qquad \rho=(A+j)/2 .
 \end{aligned}
$$

$A$ 是 $a$ 的上包。式中 $j$ 是函数 $j(a)=\max(.28,S-(1-S)a)$ 的下包，$\rho$ 是 $(a+j(a))/2$ 的上包。使用统一证明式 (5) 即得下表。第一行直接取 $D'=D_V,\ p=\rho$，其余三行取 $D'=B,\ p=y_b$。所有比值均向上取整至百万分位。

| $B$ | $a$ 的分点 | 上包对象 | 各段上包 |
|---|---|---|---|
| $[0,.06]$ | $0,.39,.44,.48,2$ | $W/D_V$ | $.665639,\ .669872,\ .634395,\ .664037$ |
| $[.06,.5]$ | $0,.45,2$ | $W/B$ | $.647215,\ .767984$ |
| $[.5,3]$ | $0,.56,2$ | $W/B$ | $.599766,\ .952390$ |
| $[3,8.5]$ | $0,.75,2$ | $W/B$ | $.607900,\ .890799$ |

用统一证明式 (2) 取 $m_b$。同时核对 $T_0\ge T_b-(1-.158)m_b$ 和 $M/T\le(1-.158)m_b/T_b$，在十段上一律得到
$$
 T_0\ge5.205707,\qquad M/T\le.796232 .
$$
后三行的最大值 $w$ 都满足 $(1-w)l>.618/49$，于是 $V'=1/4+B-\Delta_s-W>1/4$。若 $V'<1/4$，只剩第一行，除 (1) 的第一式外还得到 $T_0\ge10.741451,\ M/T\le.525513$。$D_V=0$ 时例外组为空，结论也成立。这些数值只对本页的 52 个分片输入成立。较早的全域预检以另一组常数独立得到 $T_0\ge2.515544,\ M/T\le.880888$。

## 3. 整数方差

取 $k=.215$ 和 $q=1/(4k)-1$。由于 $H\ge 7\cdot .40$，

$$
 (1+q)\,.67\le1-\frac{1}{2H},\qquad
 .19+(1/4-.19)(.64)^2\le k .
$$

在 $d_0=1/2-2k,\ 1/2$ 两端检查
$k+q(1/2-d_0)^2\le1/4-4(.618/49)d_0$，中间由凸性成立。因此统一证明第 6 节同样给出 (1) 的第二式。例外组支撑、斜率及条件符号律的要求保持原样。

[标准库复算](universal_high_small7.py)先核对回执摘要、参数及配对的水位表，再做上述比较，见记录。

~~~text
python -I -S -B universal_high_small7.py
~~~
