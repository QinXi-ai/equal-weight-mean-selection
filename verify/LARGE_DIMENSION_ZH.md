# 充分大维数的整表公式，预算一致

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

## 1. 工作定理

令 $E(d,n)$ 为[原稿](https://doi.org/10.5281/zenodo.23590264)式 (110)–(111) 的标量及相邻层分支下界的最大值，预算 1 取 1。以下给出工作证明
$$
 \boxed{\quad \exists d_*\ \ \forall d\ge d_*\ \ \forall n\ge1,\qquad C(d,n)=E(d,n).\quad}\tag{1}
$$
几何与实质量均不受额外限制。这里 $d_*$ 与预算无关。证明没有计算出 $d_*$，故 (1) 和已逐行完成的有限证书之间仍可能有许多维数。本文不据此断言所有有限维数均已解决。

下界是原稿的标量和相邻层见证。上界只需在 $m=d+1$ 个标签上对所有目标计数 $x$ 构造合法整数计数律，使 $M\preceq bQ(x)$，其中 $b=nE(d,n)$。原尺度和约化见[阈值笔记第 1 节](THRESHOLD_LIFT_ZH.md)。

这里采用分组构造直接处理接近正单纯形的目标。论证不依赖准确起点定理、次项估计或起点之前的假设。相反，准确起点是本文的推论。

第 4、5 节中高组总目标占正比例的分支另有[直接分层证明](DIRECT_SPARSE_ZH.md)。它沿用下面的参数估计和谱余量，用有限维分离、例外标签的条件均值和至多四个条件计数层实现全部低标签矩。

反设有一列 $d\to\infty$ 和预算 $n=n(d)$ 使 (1) 失败。$n=1$ 已知，故设 $n\ge2$。令 $r=d^{1/3}$，$N=r^2$。若沿子列 $n/N\to0$，则 $n(n/m)^2\to0$，由[分组引理](BLOCKS_ZH.md)第一种情形得到正单纯形的精确上界，包括预算有界的情形。这个系数不超过 $b$，因为它在 $d\ge2n$ 时是 $p=n$ 分支。故可设存在固定常数 $a>0$ 满足
$$
 n\ge aN . \tag{2}
$$
此后所有一致估计的常数可以依赖 $a$。

## 2. 参数和截断水位

记
$$
 \eta=1-b,\quad u=1-b/n,\quad
 \theta=\eta/u,\quad \kappa=u-2\eta,\quad\alpha=1+b/n.
$$
有 $\eta\asymp1/r$，$\theta\asymp1/r$，$\kappa=1+O(1/r)$。以下直接由相邻层公式核对。令 $p=j+1$，$D_j=d-2p+1$，$\beta_j=nL(d,n,j)$。则
$$
 1-\beta_j=\frac{p^2-d+pD_j/(2n)
       +\sqrt{pD_j[(d-p)(1-p/n)+pD_j/(4n^2)]}}{d(p-1)} .
 \tag{3}
$$
取 $c_*=\min(1/10,a/4)$，令 $p=\lfloor c_*N\rfloor$ 得上界 $O(1/r)$。若 $p\ge c_*N$，前两项 $p^2-d$ 已给出 $\gtrsim1/r$ 的下界。若 $2\le p<c_*N$，则 $p/n\le1/4$，对充分大的 $r$，平方根至少为 $0.8d\sqrt p$，由 $(0.8\sqrt p-1)/(p-1)\gtrsim p^{-1/2}$ 得到所需下界。标量分支也满足此下界。另有 $m\theta\le n$，因为当 $d\ge2n$ 时 $p=n$ 为正单纯形分支，当 $d\le2n-1$ 时标量系数不小于正单纯形系数。

对 $0\le t<1/2$ 定义
$$
 \mu(t)=bt+\frac{\kappa t^2}{1-2t},\qquad
 g(t)=\frac{\eta-u t}{1-2t},\qquad h(t)=t g(t)=t-\mu(t).
$$
令
$$
 \tau=\frac{\eta+\sigma}{u+2\sigma},\qquad
 \theta\le \tau\le T_c=2\theta(1-\theta),
$$
选择 $\sigma\ge0$ 使所有拟用均值之和为 $n$。当 $x_i\le\tau$ 时均值用 $\mu(x_i)$，其余用 $(1+\sigma)x_i$。在截断点两式相同。零水位 $\sigma=0$ 时均值和不超过 $n$。取 $\bar\sigma=(uT_c-\eta)/(1-2T_c)$ 时，低于 $(1+\bar\sigma)x_i$ 的损失逐项至多
$$
 (u+2\bar\sigma)\max_{0\le t\le T_c}\frac{t(T_c-t)}{1-2t}
 =\frac{\kappa\theta^2}{1-2T_c}.
$$
该最大值在 $t=\theta$ 处取得，直接对比的分子差为 $(t-\theta)^2$。因 $m\theta\le n$，有 $n(uT_c-\eta)\ge m\kappa\theta^2$，故上端均值和至少为 $n$。连续性给出所需水位 $\sigma\in[0,\bar\sigma]$。特别地 $\sigma=O(1/r)$。

令 $t_i$ 表示不超过 $\tau$ 的低目标，$T=\sum t_i$，$P=\sum\mu(t_i)$，$H=T-P$。高组目标为 $A=n-T$，且
$$
 H=\sigma A,\qquad P=n-(1+\sigma)A. \tag{4}
$$
以下按子列分两种情况。

## 3. 高组总目标占比趋于零

设 $A/n\to0$。由 $h$ 凹且 $h(\theta)=0$ 及 $H\ge0$，低组平均目标不超过 $\theta$，故
$$
 (1-o(1))n=T\le m\theta\le n.
$$
此时 $n\asymp N$。若有 $k$ 个低标签，则由 $h''(t)=-2\kappa/(1-2t)^3$ 和 $h'(\theta)=-u\theta/(1-2\theta)$ 得
$$
 0\le H\le\frac{u\theta}{1-2\theta}(k\theta-T)
                 -\kappa\sum_{\rm low}(t_i-\theta)^2.
$$
又 $k\theta-T\le n-T=A=o(n)$，所以 $\sum_{\rm low}(t_i/\theta-1)^2=o(m)$。所有高标签的目标均大于 $\theta$。

将目标补零到 $m'=\lfloor n/\theta\rfloor\ge m$ 个标签，取 $\theta'=n/m'$。此时 $m'/m\to1$ 且 $\theta'/\theta\to1$。正单纯形系数 $b'=(m'-n)/(m'-1)\le b$。有 $n(\theta')^2=O(1)$。给定 $\epsilon>0$，充分靠后时原标签中低于 $(1-\epsilon)\theta'$ 的必为低标签且低于 $(1-\epsilon/2)\theta$。由上式这些标签只有 $o(m)$ 个，新补的零标签也是 $o(m)$ 个。因此可用[分组引理](BLOCKS_ZH.md)第二种情形，得到 $M=b'Q$。补入的零目标必有零计数，故原目标已解决。这里没有假设 $m'-1$ 已达到正单纯形对所有目标的起点。

## 4. 高组总目标占比有正下界

以下设 $A\ge c n$，$c>0$ 固定。至少有一个高标签。把低目标补零至 $d$ 个。只须实现二元计数 $B_i$，使总数不超过 $n$，均值 $p_i=\mu(t_i)$，协方差为
$$
 V_{\rm low}=b\operatorname{diag}t-(b/n)tt^{\mathsf T}-hh^{\mathsf T},
 \quad h_i=t_i-p_i .\tag{5}
$$
对角正是 $p_i(1-p_i)$。高组补齐预算，由 (4)、(5) 即得合并后的矩阵等号。又 $A/\tau\ge4n$ 最终成立，故[实容量引理第 2、3、7 节](HYPERGEOMETRIC_ZH.md)允许把合并计数条件拆开。具体地，$R=n-\sum B_i$ 有 $\mathbb E R=(1+\sigma)A,\ \mathbb E(R)_2=(u+2\sigma)A(A-\tau)$。给定 $R$ 以容量 $x_i/\tau$ 拆开，条件均值为比例分配，平均条件协方差为 $b A(\operatorname{diag}w-ww^{\mathsf T})$，其中 $w_i=x_i/A$。这恰好恢复了高组块所缺的矩，且只需实容量引理的纯解析部分。以下只讨论 (5)。

定义
$$
 \mathcal F=\frac1b\left(\sum_i t_i g(t_i)^2+\frac{H^2}{n-T}\right)
  =\frac1b\left(\sum_i t_i[g(t_i)+\sigma]^2-n\sigma^2\right).\tag{6}
$$
第二式用 (4)。先证 $\mathcal F\le1$，并定位何时接近等号。

对给定 $\sigma$，令 $l$ 为 $f(t)=t[g(t)+\sigma]^2$ 在 $[0,\tau]$ 上的最大点。因为
$$
 f(t)=(u+2\sigma)^2\frac{t(\tau-t)^2}{(1-2t)^2},
$$
内部最大点满足 $\tau-3l+2\tau l+2l^2=0$，唯一且 $l=\tau/3+O(\tau^2)$。一致地有
$$
 l\asymp1/r,\qquad dl\le(2/3+o(1))n,\qquad
 f(l)-f(t)\ge c_1 \tau (t-l)^2 . \tag{7}
$$
第二式由 $m\theta\le n$。第三式可把 $t$ 除以 $\tau$，函数值除以 $\tau^3$。所得函数在 $[0,1]$ 上连同前两阶导数收敛到 $x(1-x)^2$，它在 $1/3$ 有唯一最大值且二阶导数严格为负。最大点附近由二阶导数界、其余区间由紧性给出统一的正常数。

### 4.1 等目标的一维不等式

对 $|T'-dl|=O(r)$，令 $P'=d\mu(T'/d)$，$H'=T'-P'$，
$$
 V'=b T'(1-T'/n)-(H')^2 .
$$
有
$$
 V'\ge\phi(P'),\qquad V'\ge1/4-O(1/N),\qquad
 \phi(x)=\{x\}(1-\{x\}). \tag{8}
$$
取 $j=\lfloor P'\rfloor,\ p=j+1$。此时 $p\asymp N$，$p\le n$ 且 $2p\le d$，因为 $dl\le(2/3+o(1))n$。设 $w=T'/d,\ S_j=(d-1)b/D_j,\ s_j=bj/D_j,\ \delta_j=jp/(dD_j)$。用 $(d-2T')P'=bdT'-\alpha(T')^2$ 展开得到
$$
 V'-\phi(P')=\frac{dD_j}{1-2w}\big[(2S_j-\alpha)w^2-2(s_j+\delta_j)w+\delta_j\big].
$$
由于 $2S_j-\alpha=\kappa+4s_j>0$，方括号在实轴上的非负条件为
$$
 \delta_j\kappa-(bj/D_j-\delta_j)^2\ge0,\qquad \delta_j=jp/(d D_j).
$$
作为 $b$ 的函数，左侧是凹二次式，其较小根正是 $\beta_j$，故 $b\ge\beta_j$。还须排除越过较大根。其顶点为
$$
 b_{\rm mid}=\frac{p[2n(d-p)-D_j]}{2dn j}
           =1-p/d+O(1/N).
$$
而 $p/d=l+O(1/N)\le(2/3+o(1))\theta$，$b=1-u\theta$，故 $b<b_{\rm mid}$。这证明第一式。

第二式不需要将包络换成实数层号的最大值。$P'$ 对 $T'$ 的导数为 $1+O(1/r)$，故 $P'$ 所在的相邻两个半整数对应的 $T'$ 与当前点相距 $O(1)$。在这两端第一式给出 $V'\ge1/4$。又 $H'=O(r)$，其对 $T'$ 的前两阶导数分别为 $O(1/r), O(1/d)$，故 $V'$ 的二阶导数为 $O(1/N)$。线性插值误差至多为 $O(1/N)$，得 (8)。

### 4.2 谱余量

在全部 $d$ 个低目标均取 $l$ 时，(8) 的非负性给出
$$
 d l g(l)^2 +\frac{[dl g(l)]^2}{n-dl}\le b .
$$
左侧是 $dl[g(l)+s]^2-ns^2$ 对实数 $s$ 的最大值。因此取 $s=\sigma$ 并用 (6)、(7)，有
$$
 1-\mathcal F\ \ge\ c_2 r^{-1}\sum_i(t_i-l)^2\ \ge 0.\tag{9}
$$

去掉零坐标。令 $w_i=(\sqrt{b/n}\,t_i,h_i)^{\mathsf T}$，$a_i=\sqrt N\,w_i/p_i$，则 $a_i$ 一致有界，$p_i=O(1/r)$。注意
$$
 G=I_2-\sum_i w_i w_i^{\mathsf T}/(b t_i),\qquad
 G_{11}=1-T/n\ge c,\qquad \det G=(1-T/n)(1-\mathcal F).
$$
故 $G\succeq0$ 且最小特征值至少为 $c(1-\mathcal F)$，因为最大特征值不超过 1。又 $p_i(1-p_i)=bt_i-\|w_i\|^2=bt_i[1+O(1/N)]$。于是
$$
 N I_2-\sum_i \frac{p_i}{1-p_i}a_i a_i^{\mathsf T}=N G+O(1). \tag{10}
$$
误差界使用 $\sum_i\|w_i\|^2/(b t_i)\le2$。

沿子列若 $N(1-\mathcal F)\to\infty$，则 (10) 满足[有谱余量的二元计数引理](TWO_SCORES_ZH.md)的条件。确有 $P=O(N)$，$P\le(1-c)n$，$n\gtrsim N$，$d=N^{3/2}$。应用该引理即得 (5) 和总数限制。

## 5. 余量只有 $O(1/N)$ 时

余下沿子列有 $N(1-\mathcal F)=O(1)$。由 (9)，保留补零项时
$$
 \sum_{i=1}^d(t_i-l)^2=O(1/r),\qquad
 T=dl+O(r)\asymp N,\quad P=T+O(r).
$$
因 $g$ 在这段的导数一致有界，
$$
 0\le\sum_i t_i g(t_i)^2-H^2/T
 \le\sum_i t_i(g(t_i)-g(l))^2=O(1/N).
$$
结合 (6) 可得拟定总方差
$$
 V=b T(1-T/n)-H^2=O(1).
$$
因 $1-T/n\ge c$ 且 $H\ge0$，有 $H\asymp r$。由 $H/T=g(l)+O(1/N)$、$\sigma=H/(n-T)$ 得
$$
 H[g(l)+\sigma]=b+O(1/r),\qquad
 g(l)+\sigma=\frac{(u+2\sigma)(\tau-l)}{1-2l}=2l+O(1/N),
 \quad 2Hl=1+O(1/r). \tag{11}
$$
第一项中 $H/T-g(l)$ 的界来自上一个加权平方和和 $T\asymp N$。

记 $\bar t=T/d,\ P_0=d\mu(\bar t),\ H_*=T-P_0$，置
$$
 D=2H\sum_{i=1}^d(t_i-\bar t)^2=O(1).
$$
直接通分并用 $\sum(t_i-\bar t)=0$ 得
$$
 P-P_0=\frac{\kappa}{(1-2\bar t)^2}
        \sum_{i=1}^d\frac{(t_i-\bar t)^2}{1-2t_i}
       =(1+O(1/r))D/(2H).
$$
故
$$
 \begin{aligned}
 V-[bT(1-T/n)-H_*^2]&=(1+O(1/r))D,\\
 V&\ge\phi(P)+(1-O(1/r))D,\\
 V&\ge1/4+(1-O(1/r))D-O(1/N),
 \end{aligned}\tag{12}
$$
其中后两式用 (8) 及 $\phi$ 的 Lipschitz 界。

令 $c_i$ 为 (5) 的第 $i$ 行之和。对正坐标有
$$
 c_i/p_i=F(t_i),\qquad
 F(t)=\frac{b(1-T/n)-H g(t)}{1-g(t)},\qquad
 F'(t)=H+O(1).
$$
导数界在 $[0,\tau]$ 一致。由 $H/T=g(l)+O(1/N)$ 和 $V=O(1)$，有 $F(l)=O(1/r)$。因此 $a_i^*=c_i/p_i-V/P$ 一致有界，$\sum_i(a_i^*)^2=O(r)$。加权平均使平方和最小，由 (7)、(11) 可知
$$
 \begin{aligned}
 \sum_i p_i(a_i^*)^2
 &\le \sum_i p_i [F(t_i)-F(\bar t)]^2\\
 &\le (3l+O(1/N))(H+O(1))^2\sum_{i=1}^d(t_i-\bar t)^2\\
 &\le(3/4+O(1/r))D .
 \end{aligned} \tag{13}
$$
这里 $p_i\le t_i(1+O(1/r))\le3l+O(1/N)$。

对不同坐标的原始二阶矩 $U_{ij}$，令 $b_i'=r|t_i-l|$，故 $\sum_i (b_i')^2=O(r)$。由 (5)，
$$
 \frac{U_{ij}}{p_i p_j}
 =1-\frac{b/n+g(t_i)g(t_j)}
              {(1-g(t_i))(1-g(t_j))}
 =1-\frac1P+\frac{O(1/r)+O(b_i'+b_j')}{N}. \tag{14}
$$
确实 $b/n+g(l)^2=b/T+O(1/(rN))=1/P+O(1/(rN))$，第一步用 $V=O(1)$ 和 $H/T=g(l)+O(1/N)$。再用 $\max|g(t_i)|=O(1/r)$ 和 $|g(t_i)-g(l)|=O(b_i'/r)$ 即得。

现在应用[稀疏二元计数引理](RARE_SLICE_ZH.md)。为免预算 $n$ 远大于 $N$，在该引理内部用 $n'=\min(n,\lceil C_8 N\rceil)$ 作为预算和尺度，其中固定 $C_8$ 足够大使 $P\le C_8 N/2$。有 $n'\asymp N$，且 $P/n'$ 远离 0 和 1。式 (12) 至 (14) 验证了引理其余条件。得到总计数至多 $n'\le n$ 的精确二元律。恢复零坐标并按第 4 节拆开高组后即得到所需上界。

## 6. 量词

从任何假定的反例序列 $d\to\infty$ 出发，若 $n/N$ 沿子列趋于零，用分组引理。否则 (2) 成立。此时若 $A/n$ 沿子列趋于零，则第 3 节处理该子列。否则沿子列 $A/n$ 有正下界。此时若 $N(1-\mathcal F)$ 无界，可取趋于无穷的子列，用第 4 节。若有界则第 5 节直接适用。每条子列均得到矛盾，故 (1) 成立。

**正单纯形起点推论。** 依[相邻层代数比较](TWO_MASS_ALL_BUDGETS_ZH.md)第 5 节，取
$$
 R_n=n-1+\max_{2\le p\le n-1,\ p\in\mathbb Z}
                   (p+\sqrt{(n-1)p(n-p)}).
$$
在所有 $d\ge\lceil R_n\rceil$，包络等于正单纯形分支，在 $\lceil R_n\rceil-1$ 处有严格更高的合法分支。由于 $R_n\to\infty$，充分大 $n$ 时 (1) 在起点及其后全部维数都可用。因此一般质量的准确起点最终恰为 $\lceil R_n\rceil$，无需先获得起点的两项渐近展开。

结论只给出某个统一维数以上的每一格均精确相等。要从这里得到无条件全表，还需消除这个未知的维数下限，或用能覆盖其以下全部行的方法补齐。
