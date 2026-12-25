# 预算 4 至 11 的无穷尾段只需八个端点

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

设 $n$ 为预算，$d$ 为维数。对下表各列的所有整数 $d\ge D_n$，任意实质量、任意欧氏点集都有
$$
                    C(d,n)=E(d,n)=\frac{d+1-n}{dn}.
$$

| $n$ | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 本文充分起点 $D_n$ | 10 | 14 | 18 | 22 | 26 | 30 | 34 | 39 |
| 精确起点 $T_n$ | 9 | 12 | 16 | 19 | 23 | 26 | 30 | 34 |
| 可省去的旧权重文件数 | 2 | 6 | 6 | 10 | 10 | 15 | 37 | 45 |

这条证明只用[几何判据](UNIVERSAL_GEOMETRY_ZH.md)第 6、10.1、13.2、24.1 节和八组整系数运算。$T_n\le d<D_n$ 仍须另证。对照[原计划](baseline_plan1.json)和[历史重放记录](shm_baseline_full1.jsonl)，可省去 **131 份权重文件、329,829,094 个压缩字节、2,953,078 条计数律**。这里按文件统计其完整内容，包括第 4 列中有覆盖重叠的两个旧文件。原始数据未作任何删除或改动。

## 1. 两个端点可放宽到什么程度

沿用[水位证明](universal_high_water_ZH.md)的计数尺度。令
$$
 m=d+1,\quad b=\frac{m-n}{d},\quad T=bn,\quad \eta=1-b,\quad
 u=1-b/n,\quad \theta=n/m=\eta/u .
$$
表中起点均满足 $m>2n,\ b\ge5/8,\ T\ge14/5$，这些条件随着维数增大仍成立。对所有目标 $x_i\ge0,\ \sum_{i=1}^m x_i=n$，取[水位恒等式](WATER_ONSET_ZH.md)第 1 节的 $\sigma,\tau$，令
$$
 g(x)=\frac{\eta-ux}{1-2x},\qquad
 g_i=\begin{cases}g(x_i)&x_i\le\tau,\\-\sigma&x_i>\tau,\end{cases}
 \qquad \sum x_i g_i=0,\qquad F=\frac1b\sum x_i g_i^2 .
$$
水位的存在性及 $\tau\le 2\theta(1-\theta)<1/2$ 只用 $m\theta=n,\theta<1/2$。

设有 $e,s,W\ge0$ 使 $-s\le g_i\le e$，且 $bF\le W$。本文使用下列充分条件
$$
 e,s\le 3b/5,\qquad
 \boxed{\quad \frac{nes}{b}\le\frac35\quad\text{或}\quad
                        \frac Wb+\frac{(e+s)^2}{b^2}<1 .\quad}                 \tag{1}
$$

先说明它为何足够。由 $1/T+(3/5)^2<1$，所有 $(b/n+g_i^2)/b^2<1$。因 $\sigma\le s<b$ 时可直接使用[几何判据](UNIVERSAL_GEOMETRY_ZH.md)第 13.2 节拆分，得到总对角量 $T$ 和 $h_l=g_i/b\in[-s/b,e/b]$ 的二元问题。这里仅需在有高标签时检查 $\sigma\le s$，无高标签时直接用低标签单份。低标签满足 $bx_i<1/2$，所有拆分份的对角量不超过 $1/2$。该问题的对比强度为 $\sum_l D_l h_l^2=F$。

若 $nes/b>3/5$，由 (1) 第二个条件取 $\mu=e/b,\nu=s/b$。此时 $T\mu\nu>1/2,\ \mu+\nu\le\sqrt{1-F}$，故第 10.1 节第一条可用。

若 $nes/b\le3/5$，把 $e/b,s/b$ 两端放大到 $T\mu\nu=3/5$。具体地，暂将两端按大小排列，置
$$
 \mu=\max\{e/b,s/b,\sqrt{3/(5T)}\},\qquad \nu=3/(5T\mu).
$$
必要时把整个对比向量翻号。由于原端点乘积不超过 $3/(5T)$，较小端确实也被覆盖。函数 $a+3/(5Ta)$ 在 $a\ge\sqrt{3/(5T)}$ 上递增，故
$$
 \delta=\mu+\nu\le 3/5+1/T\le67/70,\qquad
 v=\frac{(3/5)(2/5)}{\delta^2}\ge\frac14 .
$$
另有 $T\nu/\delta=(3/5)/(\mu\delta)\ge(3/5)/\delta^2\ge2v$，$T\mu/\delta$ 更大。故第 6 节式 (6) 可用。两种情形下，合并拆分份得到误差矩 $b(\operatorname{diag}x-xx^\top/n)$。正单纯形给出反向下界。

## 2. 两变量约化及随维数单调

由[几何判据](UNIVERSAL_GEOMETRY_ZH.md)第 24.1 节，只须在 $0\le y\le t\le\theta$ 上取
$$
 \begin{aligned}
 H&=yg(y)+(d-1)tg(t),& N_0&=n-y-(d-1)t,\\
 e&=g(y),& s&=H/N_0,\\
 W&=yg(y)^2+(d-1)tg(t)^2+sH .
 \end{aligned}                                                          \tag{2}
$$
为说明该约化对小预算仍适用，若无高标签，严格凹性使所有目标相等。若 $\sigma=0$，则所有正目标的 $g_i=0$，可取 $e=s=W=0$ 并删去零目标。其他情形将低标签补零到 $d$ 个。函数 $f(x)=x(g(x)+\sigma)$ 在 $[0,\tau]$ 严格凹，其最大点不超过 $\theta$。记上升支逆为 $\ell$，则 $G=g\circ\ell$ 递减且凹，故 $aG(a)$ 凹，并且 $g(x)\le G(f(x))$。将最小的低目标记为 $y$，对其余 $d-1$ 个低标签的 $f$ 取平均，再取 $\ell$ 得 $t$。若 $y\le t$，由 $\sum_{\rm low} f(x_i)=n\sigma$ 和 Jensen 不等式得 (2) 的 $s=\sigma,\ e\ge\max g_i,\ W\ge bF$。若 $y>t$，对全部 $d$ 个低标签取平均后作同样的逆，所得 $t'\le y$，改取 $y=t=t'$ 即可。以上推导不依赖预算下限。

固定预算，将 $\theta$ 暂记为 $z$，置 $y=zY,\ t=zZ$，其中 $0\le Y\le Z\le1$。则
$$
 g(zq)=\frac{(n-1)z}{n-z}\frac{1-q}{1-2zq},\quad
 H=zYg(zY)+(n-2z)Zg(zZ),\quad N_0=n(1-Z)+z(2Z-Y).
$$
**固定 $Y,Z$ 时，$e,s,W$ 都随 $z$ 非减。** 首先 $g(zq)$ 非减，$H$ 中两项均非减，后者用 $z(n-2z)$ 递增。由于 $N_0'/N_0\le1/z$，第一项除以 $N_0$ 后仍非减。对第二项除以 $N_0$ 后，若非恒零，取对数导数得到
$$
 \frac{n(1-Z)}{z N_0}+\frac1{n-z}
   +\frac{2Z}{1-2zZ}-\frac2{n-2z}
 \ \ge\ \frac{1-Z}{z}+2Z-\frac2{n-2z}>0.
$$
这里 $N_0\le n,\ 0<z<1/2,\ n\ge4$。故 $s$ 非减，进而由 (2) 得 $W$ 非减。增大维数会使 $z$ 减小、$b$ 增大。因此每个预算只需在 $d=D_n$ 核验 (1)。

## 3. 八个端点的直接整系数证明

在这八个端点，$e\le 1-b\le3b/5$。令 $w=(y+(d-1)t)/d$。由 $xg(x)$ 凹，$s\le dwg(w)/(n-dw)$，故 $s\le3b/5$ 只需
$$
              3b(n-dw)(1-2w)-5dw(\eta-uw)>0.
$$
乘正数 $dn$ 后所得二次式首项系数为正，$4AC-B^2$ 的八个值依次为 $14976,200000,847584,2476656,5880320,12177216,22860000,55267839$。

最后核验 (1) 的二选一条件。取 $t=\theta a,\ y=\theta a r$，$0\le a,r\le1$，置
$$
 \begin{gathered}
 P=m-n,\quad Y=nar,\quad Z=na,\quad N=mn-Y-(d-1)Z,\\
 R=m-2Y,\quad L=m-2Z,\quad c=m(n-1),\quad D=dnNRL,\\
 E=c(n-Y)NL,\quad G=c(n-Z)NR,\quad
 S=c[Y(n-Y)L+(d-1)Z(n-Z)R],\\
 W_0=YE^2+(d-1)ZG^2+S^2N=mnSG+Y(E+S)(E-G).
 \end{gathered}
$$
因此 $E=eD,\ S=sD,\ W_0=mWD^2$。正分母清除后要证的多项式为
$$
 P_n(a,r)=
 \begin{cases}
 3P D^2-5nd ES & n=4,\\
 mP^2D^2-dP W_0-md^2(E+S)^2 & n=5,\ldots,11.
 \end{cases}
$$
对相邻两端 $(i,j)=(0,7),(7,8),(8,10)$，令 $a=(i+jX)/(10+10X),\ r=Y'/(1+Y')$。直接展开
$$
       (10+10X)^6(1+Y')^4 P_n(a,r).
$$
每个多项式中 $X^k(Y')^l,\ 0\le k\le6,\ 0\le l\le4$ 的 35 个系数均严格为正。两条无穷边分别使用对应最高次系数，角点使用双最高次系数。因此这 24 个多项式严格覆盖整个闭方形，完成证明。

[核验程序](finite_branch_review_small.py)仅使用标准库及[已有稀疏多项式类](finite_branch_review_audit.py)。第一条命令核验数学证明，第二条另按随包清单核算可省去的权重文件。两条命令都不读取权重内容。见运行记录。

~~~text
python -B finite_branch_review_small.py
python -B finite_branch_review_small.py --inventory
~~~
