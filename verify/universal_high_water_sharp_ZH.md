# 从单方向判据推出更早的正单纯形充分起点

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**结论。** 对所有整数 $n\ge7$，有

$$
 \boxed{\quad d+2\ge\frac{n^{3/2}}2+\frac{3n}2+\frac{33\sqrt n}{32}
      \quad\Longrightarrow\quad
      C(d,n)=E(d,n)=\frac{d+1-n}{dn}.\quad}
 \tag{1}
$$

这是[前一个充分起点](universal_high_water_ZH.md)的加强。这里使用[固定总数几何](UNIVERSAL_GEOMETRY_ZH.md)第 21 节及其公共参数核验。结论不依赖整表闭合。式 (1) 只是统一充分界，准确的包络起点见[精确分支](envelope_exact.py)。例如 $n=100$ 时，原充分起点为 $d=671$，式 (1) 为 $d=659$，[逐预算射线](universal_simplify_ZH.md)为 $d=658$，包络的实际起点为 $d=649$。

## 1. 水位和归一化

令 $w=\sqrt n$，先证 $w\ge11$。写

$$
 d_0=\tfrac12 w^3+\tfrac32 w^2+\tfrac{33}{32}w-2,\qquad
 b=(d+1-n)/d,\quad \eta=1-b,\quad \beta=b/n,\quad
 \theta=n/(d+1),\quad T=bn,\quad P=5/4.
$$

$\,d_0$ 只作实数比较端点。实际维数仍取整数。因 $d\ge d_0>5n$ 且 $\theta\le2/11$，有 $\eta=\theta(1-\beta)\le2/11$，$b\ge9/11,\ T\ge99$。

采用[一元水位判据](universal_simplify_ZH.md)第 1、2 节的 $g,s,t,W$。未解决的情形有 $s>0,\ 0<t<\theta$，且

$$
 W\le ns g(t),\qquad s=\frac{dtg(t)}{n-dt}.
$$

定义 $y=s/\eta,\ G=g(t)/\eta$。将 $t=ny/[d(G+y)]$ 代入 $g$ 的定义，得到

$$
 dG(1-G)=y[1+(d-2n)G],\qquad 0<G<1 .
 \tag{2}
$$

故 $y<d/(d-2n)<5/3$。于是
$\beta+\max(\eta,s)^2\le1/121+(10/33)^2<(9/11)^2$，二元拆分成立。

由 $1/G\ge4(1-G)$ 得

$$
 G\le 1-\frac{(d-2n)y}{d-4y}
 \le 1-\frac{(d_0-2n)y}{d_0-4y}
 \le M-a y,\qquad
 M=1+\frac{d_0-2n}{(d_0-2)^2},\qquad
 a=\frac{d_0(d_0-2n)}{(d_0-2)^2}.
 \tag{3}
$$

第二步用 $4y<2n$。最后一步是关于 $y$ 的凹函数在 $1/2$ 处的切线。这样 $W$ 可用 $n\eta^2 y(M-a y)$ 上包，其中 $M-a y\ge0$ 只要求在实际水位处成立。

## 2. 化为四次式

在 [几何 (53)、(54)](UNIVERSAL_GEOMETRY_ZH.md) 中取 $e=\eta$。因 $T\ge81$，可取

$$
 H=\frac43+\frac{19}{6T}\ \ge\ \frac43+\frac{19}{2T^{5/4}},
 \qquad v_*=\frac{4b^2/[\eta^2(1+y)^2]-H}{T+P},\quad
 C=P+\frac{5-P}{1+3v_*/2}.
$$

若 $v_*<0$，此处不用截断。分母正，$C$ 比截断后的 5 大，仍是可用上包。由 (3) 只需验证

$$
 4(T+P)y(M-a y)+H(1+y)^2+C(1-y)^2\le \frac{4b^2}{\eta^2}.
 \tag{4}
$$

只须在 $d=d_0$ 对所有 $y\ge0$ 证明 (4)。事实上，对固定的实际 $y$，$v_*$ 随 $d$ 递增，因为 $b^2/[\eta^2(T+P)]$ 递增且 $H/(T+P)$ 递减，故 $C$ 递减。将 (4) 除以右端，$y(M-a y)\ge0$ 且 $(T+P)\eta^2/b^2$、$H\eta^2/b^2$、$C\eta^2/b^2$ 均递减。因此从端点可传到实际维数。

以下 $b,T,\eta,H$ 均取 $d_0$ 处的值。令

$$
 R=\frac{4b^2}{w^2\eta^2},\qquad S=b+\frac P{w^2},\qquad
 h=\frac{H}{w^2},\qquad l=\frac P{w^2},\qquad
 J=S-\tfrac32 h,\qquad K=\frac{15S}{4w^2}.
$$

其中 $J>0$。将 (4) 的右端减去左端再除以 $w^2$，乘上 $J(1+y)^2+3R/2>0$，得到四次式

$$
 \mathcal B(y)=
 [R-4S y(M-a y)-h(1+y)^2-l(1-y)^2]\,[J(1+y)^2+3R/2]
 -K(1-y^2)^2 .
 \tag{5}
$$

## 3. 由一致凸性消去水位

设

$$
\begin{gathered}
 D=16w^3+48w^2+33w-64=32d_0,\qquad
 L=D+32-32w^2,\qquad V=D-64w^2,\\
 Z=(D-64)^2+32V,\qquad U=2DV,\qquad
 B=1536\, w^4(w^2-1)^2D L(D-64)^2 .
\end{gathered}
$$

均为正。记 $B^2\mathcal B(y)=\sum_{i=0}^4 c_i y^i$。有 $b=L/D$，
$R=L^2/[256w^2(w^2-1)^2]$，$a=DV/(D-64)^2$，$M=Z/(D-64)^2$。因此 $B$ 能分别清掉 (5) 两个方括号的分母，每个 $c_i$ 都是次数至多 40 的多项式。置

$$
 q=\sum_{i=0}^4 c_i Z^iU^{4-i},\qquad
 r=\sum_{i=1}^4 i c_i Z^{i-1}U^{4-i},\qquad
 Q=4c_2 q U^2-r^2.
$$

由于 $Z,U$ 次数不超过 6，$q,r,Q$ 的次数分别至多为 64、58、116。[整数核验](universal_high_water_sharp.py)给出

$$
 c_2>0,\qquad c_3>0,\qquad c_4>0,\qquad Q>0
 \qquad(w\ge11).
 \tag{6}
$$

具体地，用 $w=11,12,\ldots$ 的整数点值作 Newton 前差分，按已知次数加一处恢复每个多项式，再把下降阶乘基转到 $w-11$ 的普通幂基。三个 $c_i$ 各有 41 个正系数，$Q$ 有 114 个正系数，其余系数为零，四个常数项均为正。另用下一点确认高阶差分为零，并在 7 个整数处复代。结果中 $Q$ 的实际次数为 113。覆盖整个实半轴的是系数符号，非单点代入。

取 $y_0=M/(2a)=Z/U>0$。因 $B^2\mathcal B''(y)\ge2c_2$ 在 $y\ge0$ 上成立，直接配方得

$$
 B^2\mathcal B(y)\ge
 \frac q{U^4}+\frac r{U^3}(y-y_0)+c_2(y-y_0)^2
 \ge\frac{Q}{4c_2 U^6}>0.
$$

这给出 (4)，从而证明 $n\ge121$ 的全部情形。

## 4. 其余 114 个预算

对 $7\le n\le120$，首个满足 (1) 的整数为

$$
 d_n=\left\lfloor\frac{48n+\lfloor\sqrt{n(16n+33)^2-1}\rfloor}{32}
       \right\rfloor-1.
$$

程序同时核对 $(32(d_n+1)-48n)^2<n(16n+33)^2\le(32(d_n+2)-48n)^2$ 以及两侧平方前的符号。对每个 $d_n$ 用[切线损失](universal_simplify_ZH.md)式 (5)，对 $d_n+1$ 用该文第 5 节的向上延伸。分别共 529 和 527 段，均用完整分式在插值节点上交叉核对。两种检验都只依赖 $d,n$ 以及公共定理，不读取整表或原几何清单。

在本目录执行下列命令即可重建第 3、4 节的算术证明。程序只使用 Python 标准库和同目录的[一元检验程序](universal_simplify.py)。

~~~text
python -I -S -B universal_high_water_sharp.py
~~~
