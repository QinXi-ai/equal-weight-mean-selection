# 任意预算下所有低标签的整数方向

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**定理。** 设 $d,n\ge4$，取 $nE(d,n)\le b<1$。[投影定理](PROJECTIONS_ZH.md)中指定的均值 $\mu$ 和协方差 $V$ 满足
$$
 \boxed{\qquad w^\mathsf T V w\ \ge\ \phi(w^\mathsf T\mu),
 \qquad \phi(y)=\{y\}(1-\{y\})\qquad} \tag{1}
$$
对所有支撑在低标签上的整数向量 $w$ 同时成立。若所有高标签上的系数相同，减掉该公共整数后仍可使用 (1)。特别地，单锚点时系数任意。与[先前的整数方向结论](INTEGER_PROJECTIONS_ZH.md)相比，此处去掉了阈值和维数的额外限制。

这里的检验对应于所有整数 $j$ 的非负多项式 $(w^\mathsf T K-j)(w^\mathsf T K-j-1)$。一般的非负二次多项式未必是这些多项式的非负组合。文末给出了四个低标签以内的例外，此时可以直接恢复二元联合律。

## 1. 缩放

沿用记号
$$
 \eta=1-b,\quad u=1-b/n,\quad \alpha=1+b/n,\quad
 \kappa=2b-\alpha,\quad \theta=\eta/u,\quad
 g(t)=\frac{\eta-u t}{1-2t},\quad h(t)=t g(t),\quad \mu(t)=t-h(t).
$$
有 $\kappa>0,\ 0<\theta<1/2,\ (d+1)\theta\le n$。全低情形为均匀无放回抽样。否则至多 $d$ 个低标签，目标为 $0\le t_i\le\theta$，补零到 $d$ 个。不同低标签协方差非正，把 $w$ 拆为正负部分并用 $\phi(x-y)\le\phi(x)+\phi(y)$，即可只考虑 $w_i\in\mathbb Z_{\ge0}$。该标量不等式也可由两个独立相邻舍入之差的整数方差下界得到。

令
$$
 U=\sum w_i t_i,\quad W=\sum w_i^2t_i,\quad H=\sum w_i h(t_i),\quad
 T=\sum_{i:w_i>0}t_i .
$$
所求均值为 $U-H$，方差为 $v=b(W-U^2/n)-H^2$。若有反例，可设 $U>0,\ v<1/4$ 且有整数 $j\ge1$ 使
$$
 F_j(H)=v+(U-H-j)(U-H-j-1)<0. \tag{2}
$$
事实上均值非负，$j=0$ 的不等式由不同标签的乘积矩非负以及 $w_i^2\ge w_i$ 得到。

**端点 $H=0$ 总是通过 (2) 的非负检验。** 把未计入 $T$ 的权重 $n-T$ 放在整数 0。从整数变量的方差下界有 $W-U^2/n\ge n\phi(U/n)$。写 $U=kn+s,\ 0\le s<n$。当 $\theta\le s\le n-\theta$ 时使用 $bs(1-s/n)\ge\phi(s)$，见投影定理第 2 节。当 $U$ 到某个非零 $kn$ 的距离 $\delta<\theta$ 时，
$$
 W-U^2/n=\sum_{w_i>0}(w_i-k)^2t_i+k^2(n-T)-\delta^2/n
       \ge\theta-\theta^2/n.
$$
乘以 $b$ 后得到 $\theta(1-\theta)\ge\phi(U)$。若 $U<\theta$，则 $j\ge1$ 已足够。

**缩放后的等质量目标。** 定义
$$
 r=W/U,\qquad z=\left(\frac{\sum\sqrt{w_i}t_i}{U}\right)^2,\qquad
 A=zU,\quad t=A/d,\quad P=d\mu(t),\quad
 V_*=bA(1-A/n)-A^2g(t)^2 .
$$
在概率权重 $w_i t_i/U$ 下，$r$ 和 $\sqrt z$ 分别为 $w_i$ 与 $1/\sqrt{w_i}$ 的均值。因此 $0<z\le1,\ rz\ge1$。Cauchy 不等式两次给出 $A\le T$ 和 $\sum w_i t_i^2/U\ge A/d$。由 $g$ 凹且递减有 $0\le H\le U g(t)$。因 (2) 对 $H$ 仿射，负值必在上端点仍出现。乘以 $z^2$ 后，必须有
$$
 \mathcal F=V_*+(P-jz)(P-(j+1)z)+b A(rz-1)<0 . \tag{3}
$$

投影定理已给出 $V_*\ge\phi(P)$，故开区间 $(jz,(j+1)z)$ 必含唯一整数 $a$，且 $P$ 在该区间内。确实，区间若位于某一单位整数区间内，端点乘积的绝对值至多为 $\phi(P)$。记
$$
 l=a-jz,\qquad h_0=(j+1)z-a,\qquad l+h_0=z .
$$
必有 $|P-a|<1/2$。例如 $P=a-D,\ D\ge1/2$ 时，$(l-D)(h_0+D)\le(l-D)\le(1-D)$，更精确地
$$
 D(1-D)-(l-D)(h_0+D)=D(1-l)-(l-D)h_0\ge(2D-l)(1-l)\ge0 .
$$
另一侧对称。特别地 $1\le a\le n$。以下先设 $d\ge5$。

## 2. 整数权重给出的余量

设 $c=1-1/\sqrt2$。正整数 $w$ 满足 $w^{-1/2}\ge1-c(w-1)$，由凸函数过 $1,2$ 的割线在外侧得到。取平均后
$$
 rz-1\ge(1-z)\left(\frac z{c(1+\sqrt z)}-1\right)
 \ge(1-z)\left(\frac{707}{1000}-\frac32(1-z)\right)
 \quad(2/3\le z\le1). \tag{4}
$$
第二步因为 $z/(1+\sqrt z)$ 凹，在区间两端代入即可。

若 $a=1$，则 $1/(j+1)<z<1/j$。改用过 $j,j+1$ 的割线，记 $J=j(j+1), K=2j+1$，有
$$
 2J(1/j-z)\le 4(j+1)(1-\sqrt{j/(j+1)})(r-j)
 \le4(2-\sqrt2)(r-j)\le bd(r-j).
$$
最后用 $b>1/2,\ d\ge5$。因 $\sqrt{2J}\ge j+1$，
$$
 bd(K-r)-2zJ\le(bd-2)\sqrt{2J}.
$$
又 $Kz\le3$，$2\kappa d(d-3)\ge(bd-2)^2$。后者是第一个分支的非负判别条件，其关于 $b$ 的凹二次式顶点为 $2(d-2)/d-(d-3)/(dn)>1$。把 (3) 除以 $z^2$，令 $B=d-2zU>0$，得到
$$
 \frac{B\mathcal F}{z^2}
 =\frac Jd B^2-\left[b(K-r)-\frac{2zJ}d\right]UB
               +\kappa(d-zK)U^2\ge0 .
$$
末步用上述上界和两项算术几何平均，排除 $a=1$。

## 3. 内部整数与相邻两条分支

现设 $2\le a<n$。先证明只需考虑下列两条平方界均成立的情况。设 $m=a-1,a$，$x=dbt/(1-t)$，所用界为
$$
 V_*+(P-m)(P-m-1)\ \ge\
 \frac{(1-t)^2}{1-2t}\frac m{m+1}(x-m-1)^2 . \tag{5}
$$
将两端乘以 $1-2t$，差是
$$
 \left[d(d-2m-1)\kappa-\frac m{m+1}(db-m-1)^2\right]t^2 .
$$
记 $p=a+1$，$q=1/n$。若 $2p\le d$ 且
$$
 b\le b_{\rm mid}(p,q)=\frac{p[2(d-p)-(d-2p+1)q]}{2d(p-1)}, \tag{6}
$$
两个方括号都非负。因为 (6) 是相应凹二次式的顶点，关于 $p$ 递减，而 $b$ 不小于各合法分支的较小根。

由 $d\theta\ge P>a-1/2=p-3/2$，有
$$
 b<1-(p-3/2)(1-q)/d.
$$
这里用 $1-bq\ge1-q$。当 $d\ge5p-4$，此上界不超过 (6)，因为
$$
 (2n-p)(d-2p+1)-2(p-1)^2-(p-1)(n-1)\ge0
$$
对 $n\ge p$ 成立。若 $d\ge1344$，由[小阈值估计](INTEGER_PROJECTIONS_ZH.md)第 5 节 $\theta\le1/6$，于是 $p<d/6+3/2$，已属上述范围。

**剩余参数的有理区间证明。** [integer_guard.py](integer_guard.py) 覆盖 $5\le d<1344$，$p\ge3,\ d<5p-4,\ p\le\lfloor d/2\rfloor+1$。最后一个上界来自 $P\le d\theta<d/2$。若 $2p\le d$，只须检查 $b>b_{\rm mid}(p,q)$ 的区域。程序也允许 $2p>d$。

在 $q\in[q_0,q_1]\subset[0,1/\max(p,4)]$ 上，取 $b$ 的有理下界 $b_0$。使用所有 $2\le i\le\min(p,\lfloor d/2\rfloor)$ 的合法分支在 $q_0$ 的值，以整数平方根向上包住被减根式。较小根随 $q$ 递增，因为凹二次式在固定正 $b$ 时随 $q$ 下降，根式在此范围为实数。若 $2p\le d$，再和 $b_{\rm mid}(p,q_1)$ 取最大。记 $m_0=p-3/2$。只需考虑
$$
 m_0<A\le d(1-b_0)/(1-b_0 q_1).
$$
程序先用 $q_0=0$ 的少数合法分支排除明显空区间。其余在 $2b_0>1+b_0q_1$ 时，对上述范围的一个子区间 $[s,h_1]$ 取
$$
 V_*\ge b_0\min_{y=s,h_1} y(1-y q_1)-
 \min\left\{h_1-m_0,\ 
 h_1\frac{1-b_0-(1-b_0 q_1)s/d}{1-2s/d}\right\}^2.
$$
第一项用凹性，在程序中先要求正下界。第二项用 $P>m_0$ 以及 $g$ 的单调性。若下界达到 $1/4$ 则 (3) 已矛盾，否则继续细分。共 271,213 对 $(d,p)$，其中 267,053 对由初步范围排除，余下检查了 4,234 个 $q$ 区间和 2,763 个方差区间。所有预算包括无界尾部由闭区间覆盖。这证明了在 (3) 下可用 (5)。

**用 (5) 排除负值。** 按 $\lambda=(1+l-h_0)/2$ 与 $1-\lambda$ 对 (5) 取平均。两项平方的中心相差 1，故
$$
 \mathcal F\ge C\frac{1-z^2}{4}-(1-C)l h_0+bA(rz-1),
 \qquad C=\frac{a-1}{a}. \tag{7}
$$
用了 $\lambda(1-\lambda)=l h_0+(1-z^2)/4$。可以把 $C$ 增至 $(1-t)^2(a-1)/[(1-2t)a]$。若 $z^2\le (a-1)/a$，用 $l h_0\le z^2/4$ 即得矛盾。

故 $z>\sqrt{(a-1)/a}\ge1/\sqrt2$，由 $jz<a<(j+1)z$ 和 $a/z<a+1$ 得 $j=a$。令 $e=1-z$，则 $l=ae,\ h_0=1-(a+1)e,\ A\ge P>az$。由 (4)、(7)，$\mathcal F/e$ 的下界为
$$
 C(2-e)/4-(1-C)a[1-(a+1)e]
       +b_0 a(1-e)(707/1000-3e/2). \tag{8}
$$
下表每行取 $b_0\le b$，代入 (8) 的常数、一次及二次系数均为正。

| 参数 | $C$ | $b_0$ |
|---|---:|---:|
| $a\ge3$ | $(a-1)/a$ | $1/a$ |
| $a=2,\ d\ge8$ | $1/2$ | $531/1000$ |
| $a=2,\ 5\le d\le7$ | $8/15$ | $1/2$ |

第二行用 $j=1$ 分支在 $d=8,\ q=0$ 的下界 $(12-\sqrt{60})/8$，该分支在 $q=0,\ d\ge8$ 随 $d$ 递增，可对 $[2(d-2)-\sqrt{2(d-2)(d-3)}]/d$ 求导。第三行用 $t>2z/7>1/5$。这排除了全部内部整数。

## 4. 唯一剩余整数 $a=n$

此时 $P=n-D,\ \theta\le D<1/2$，且 $D<l,\ j\ge n$。由 $\phi(P)$ 下界
$$
 \mathcal F\ge D(1+h_0-l)-l h_0+bA(rz-1).
$$
先设 $\theta\ge1/6$。由 $z^2/4>V_*\ge D(1-D)\ge5/36$ 得 $z>\sqrt5/3$。有 $l/n\le1-z$ 以及 $(1-z)+l/n\le1-3z/4<7/15$。故由 (4)
$$
 rz-1\ge(l/n)(7/10-3l/(2n)).
$$
代入 $D\ge1/6,\ h_0\le1-l-l/n,\ bA\ge(n-l)/2$ 得
$$
 \mathcal F\ge
 \frac13-\left(\frac{59}{60}+\frac1{6n}\right)l+
 \left(1-\frac1{10n}\right)l^2+\frac{3l^3}{4n^2}>0 .
$$
其中替换 $h_0$ 用到 $D-l<0$，前三项对 $n\ge4$ 判别式为负。

若 $\theta<1/6$，设 $E=n-T,\ e=n-A$，则 $\theta\le E\le e\le D<1/2$。由 $A g(t)\le\eta(d\theta-A)/(1-2\theta)\le e/4$，
$$
 z^2/4>V_*\ge e[(5/6)(1-1/8)-1/32]> (2/3)e.
$$
所以 $e<3z^2/8,\ H\le e/(4z)<1/10$。回到真实的 $v<1/4$，有 $W-U^2/n<(1/4+1/100)/(5/6)<8/25$。

取 $k$ 为 $U/n$ 的最近整数。由 $U\ge A>n-1/2$ 知 $k\ge1$。在 $I=\{w_i>0\}$ 上置 $s_i=w_i-k$，记
$$
 R=\sum_I |s_i|t_i,\quad B=k^2 E+\sum_I s_i^2t_i,\quad
 \delta=kn-U=kE-\sum_I s_i t_i .
$$
于是 $|\delta|\le\min(B,n/2)$，$B/2\le B-\delta^2/n<8/25$。先得 $B<1$，再用 $B-B^2/n<8/25$ 得 $R\le B<2/5$。所以 $|\delta+H|<1/2$。

若 $\delta+H<0$，
$$
 v-\phi(U-H)=bB+\delta+u\delta^2+(1+2\delta)H\ge0 ,
$$
因为 $bB+\delta\ge(bk^2+k)E-\eta R>0$。若 $\delta+H\ge0,\ k\ge2$，令 $H_T=\sum_I h(t_i)\le E/4$，则 $H\le kE/4+\theta R$。故
$$
 v-\phi(U-H)=bB-\delta+u\delta^2-(1-2\delta)H
 \ge(bk^2-5k/4)E-(\eta+\theta)R\ge0 .
$$
这里 $bk^2-5k/4\ge5/6$，$\eta+\theta\le2E$。

若 $\delta+H\ge0,\ k=1$，则 $0\le n-U+H\le E+H_T\le5E/4<1/2$。故 $\phi(U-H)\le\phi(T-H_T)$。由 $W-T\ge3(U-T)$，
$$
 v-[bT(1-T/n)-H_T^2]\ge
 [b(3-(U+T)/n)-\eta(H+H_T)](U-T)\ge0.
$$
最后用 $U\le n+B$、$T\le n$ 和子集投影定理即得结论。

## 5. 四个低标签以内的全部二次检验

在四维二元立方体上，函数为次数至多二的多项式，当且仅当它与次数 3、4 的五个 Walsh 字符正交。取这五行为矩阵 $M$。非负锥 $\{v\ge0:Mv=0\}$ 的极射线在正支撑上的零空间维数为 1，否则可双向小扰动。因 $M$ 的秩为 5，支撑至多六列。若少于六列，可补列至秩为 5 且恰有六列，不改变零空间维数。

[程序](integer_guard.py) 穷举 $\binom{16}6=8008$ 种六列子集，整系数消元并保留非负射线。全部 56 条不同的极射线都正比于 $(w^\mathsf T B-j)(w^\mathsf T B-j-1)$，其中 $w_i\in\{-1,0,1\}$。投影定理已给出这些方向的非负性。由有限维分离定理，指定矩属于 16 个二元点的矩凸包，且总数自动不超过 $n\ge4$。少于四个标签可补零。这同时处理了 $d=4$。
