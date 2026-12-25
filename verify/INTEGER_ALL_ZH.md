# 全参数阈值矩的任意整数方向

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**工作定理。** 令 $d,n\ge4$ 为整数，$nE(d,n)\le b<1$，$\sum_{i=1}^{d+1}x_i=n$，$x_i\ge0$。对[阈值构造](THRESHOLD_LIFT_ZH.md)在真实目标上指定的均值 $\mu$ 和协方差 $V$，有
$$
 \boxed{\quad w^\mathsf T Vw\ge\phi(w^\mathsf T\mu),
 \qquad \phi(y)=\{y\}(1-\{y\}),\qquad w\in\mathbb Z^{d+1} .\quad} \tag{1}
$$
这里可同时给不同高标签赋不同整数权重。等价地，所有整数 $j$ 和所有整数 $w$ 的二次检验 $(w^\mathsf TK-j)(w^\mathsf TK-j-1)$ 全部非负。

这个结论没有构造联合律。它也没有要求每个投影的两个相邻整数都能由合法计数达到。当可达集合有间隙时，间隙两端形成的乘积可能给出额外检验。

## 1. 记号

令
$$
 \beta=b/n,\quad u=1-\beta,\quad\eta=1-b,\quad
 \theta=\eta/u,\quad D=1-2\theta,\quad \kappa=uD,\quad
 g(t)=\frac{\eta-ut}{1-2t},\quad h(t)=t g(t).
$$
由[投影定理](PROJECTIONS_ZH.md)，$0<\theta<1/2,\ (d+1)\theta\le n$。低标签 $t_i=x_i\le\theta$ 用 $h_i=h(t_i)$，记 $H=\sum_{\rm low}h_i$。高标签为 $x_i=\theta+X\omega_i,\ h_i=-H\omega_i$，$\omega_i$ 非负且和为 1，$X$ 为总盈余。取
$$
 \mu=x-h,\qquad V=b\operatorname{diag}x-\beta xx^\mathsf T-hh^\mathsf T,\qquad
 U=V+\mu\mu^\mathsf T .
$$
$V\mathbf1=0,\ \mathbf1^\mathsf T\mu=n$，故系数同时加一个整数或全部反号均不影响 (1)。全低情形由均匀无放回抽样解决。其余 $X>0$，用凹函数 $h$ 在 $\theta$ 的切线得到
$$
 s=H/X\le\eta/D,\qquad
 \frac{b-2\beta\theta}{1+s}\ge D. \tag{2}
$$
这里 $\sum_{\rm low}(\theta-t_i)\le X$，且 $b-2\beta\theta=D+\eta$。

下文使用[低标签整数方向定理](INTEGER_ALL_LOW_ZH.md)。它已处理只有一个高标签、或全部高标签系数相同的情形。

## 2. 一个奇整数向量引理

令 $V_r$ 为至多 $d$ 个低标签的协方差主块，写 $V_r(v,w)=v^\mathsf T V_r w$。则
$$
 V_r(w,w-\mathbf1)\ge0\qquad(w\in\mathbb Z^r). \tag{3}
$$
等价地，奇整数向量的二次型值至少为全 1 向量的值。

**证明。** 补零至 $d$ 个目标。因非对角元非正，$w-\mathbf1/2$ 逐坐标取绝对值只会使二次型减小。减去 $\mathbf1/2$ 的二次型值后，只需证 $V_r(m,m+\mathbf1)\ge0$，其中 $m_i$ 为非负整数。置
$$
 A_i=t_i(\sqrt\beta,g(t_i)),\quad S_1=\sum A_i,\quad
 y=\sum_i(m_i+1/2)A_i,\qquad L(t)=y\cdot(\sqrt\beta,g(t))/b.
$$
所求量即 $b\sum_i t_i m_i(m_i+1)-\|y\|^2+\|S_1\|^2/4$。用 $\|S_1/2-\lambda y\|^2\ge0$，只需找到 $\lambda\in[0,1]$ 使
$$
 \sum_i b t_i[(2m_i+1-\lambda)L(t_i)-m_i(m_i+1)]
 \le(1-\lambda^2)\|y\|^2. \tag{4}
$$
事实上左端等于 $2\|y\|^2-\lambda S_1\cdot y-b\sum_i t_i m_i(m_i+1)$。

可设 $y\ne0$，取 $\ell\in(0,\theta]$ 最大化 $tL(t)^2$，记 $S=L(\ell)>0$。等目标的协方差半正定给出 $d\ell(\beta+g(\ell)^2)\le b$，故
$$
 d b\ell S^2\le\|y\|^2,\qquad
 L(t)\le S(3-t/\ell)/2\quad(0\le t\le\theta).
$$
第二式用 $L$ 的凹性和最大点处的导数。若 $\ell=\theta$，左导数 $L'(\ell)\ge-S/(2\ell)$，仍给出同一上界。

若 $S\le2/3$，取 $\lambda=1$，因 $L(t)\le1$，式 (4) 左端每项都非正。否则取 $\lambda=1/(2S)$，写 $k=m_i+1/2,\ z=t_i/\ell$。逐项只需
$$
 f(z)=z[(2kS-1/2)(3-z)/2-k^2+1/4]\le S^2-1/4. \tag{5}
$$
右侧乘 $db\ell$ 不超过 (4) 右端。$f$ 是凹二次式。顶点非正时 $z\ge0$ 上最大值为 0。顶点为正时 $3kS>k^2+1/2$，且
$$
 S^2-1/4-f(1)=(S-k)^2,\qquad
 \max_{\mathbb R} f-f(1)=\frac{k^2(S-k)^2}{4kS-1}.
$$
对 $k\ge3/2$ 由顶点条件得 $4kS-1\ge k^2$，对 $k=1/2$ 用 $S>2/3$。由此得 (5) 和 (3)。

## 3. 只保留两种高标签权重

固定低标签、各系数及 $\sum_{\rm high}\omega_i w_i$。均值投影不变，方差只依赖 $\sum_{\rm high}\omega_i w_i^2$ 且单调递增。用该均值两侧最近的可用系数作线性插值使二阶矩最小。相同系数合并，所有零权重的高标签都可归入目标为 $\theta$ 的低组。若只剩一个正权重，用低标签整数定理即可。

把两个剩余高标签的系数平移成 $0,l$，$l\ge1$ 为整数。用 $w$ 表示其余至多 $d-1$ 个低标签的系数。令
$$
 T=\sum t_i,\quad X=n-T-2\theta,\quad Y=X+H,\qquad
 R=\sum w_i t_i,\quad L=\sum w_i h_i,\quad J=V_r(w,w),\quad v_\theta=\theta(1-\theta).
$$
把盈余的比例 $a\in[0,1]$ 给系数为 $l$ 的标签。全方向的均值 $P$ 和方差 $v$ 满足
$$
 P=R-L+l(\theta+aY),\qquad
 v= b\left(\sum w_i^2t_i+l^2(\theta+aX)\right)
 -\beta(R+l(\theta+aX))^2-(L-laH)^2 .
$$
两端由低标签整数定理成立。作为 $P$ 的函数，$v$ 的二次项系数为 $-c=-(\beta+s^2)/(1+s)^2\in(-1,0)$。在 $a=0$ 处的值和沿区间向内的导数分别为
$$
 v_0=l^2v_\theta+J-2\beta\theta lR,\qquad
 g_0=\frac{l(b-2\beta\theta)-2(\beta R-sL)}{1+s}. \tag{6}
$$
在另一端改用 $l\mathbf1-w$ 即得同一公式。

若两端都满足 $v_0+g_0^2/4\ge1/4$，则全段 $v+(v')^2/4\ge1/4$，因为此函数二阶导数为 $-2c(1-c)$。对任意整数 $j$，若 $v+(P-j)(P-j-1)$ 在内部取得极小值，该处 $v'=1-2(P-j)$，故极小值非负。因端点已通过，这就足够了。

## 4. 长区间的端点条件

记 $k=\beta\theta R,\ W=\sum w_i^2t_i$。有
$$
 J\ge2\beta\theta W,\qquad k^2\le v_\theta J/2,\qquad
 X(\beta R-sL)=V_r(w,\mathbf1)-2k\le J-2k . \tag{7}
$$
第一式先用 $|w|$ 减小二次型，再按[投影定理第 3 节](PROJECTIONS_ZH.md)的有效和证明，以 $d-1$ 代 $d$。写 $A=(\sum|w_i|t_i)^2/W$，下界为 $W[b-\beta A-A g(A/(d-1))^2]$，括号由该文式 (6) 至少为 $2\beta\theta$。零情形直接成立。第二式用 $R^2\le TW,\ T\le n-2\theta$。末式用 (3)。注意 $W\ge R$，所以 $J\ge2k$。由 (2)、(6)、(7)，
$$
 g_0\ge lD-2(J-2k)/Y. \tag{8}
$$

**当 $l=1,\ Y\ge D$。** 令 $e=J-2k\ge0$。用 $g_0^2\ge2Dg_0-D^2$ 得
$$
 v_0+g_0^2/4\ge v_\theta+D^2/4+e(1-D/Y)\ge1/4 .
$$

**当 $l\ge2$。** 若 $v_0\ge1/4$ 即可。否则由 (7)
$$
 v_0\ge l^2v_\theta+2k^2/v_\theta-2lk\ge l^2 v_\theta/2 .
$$
故 $l^2v_\theta<1/2$，特别 $\theta<1/6$，且
$$
 k\le\frac{l v_\theta+\sqrt{v_\theta(1/2-l^2v_\theta)}}2,\qquad
 J-2k=v_0-l^2v_\theta+2(l-1)k<\frac14+\frac{l-1}{4l}.
$$
最后一步用根式至多 $1/(4l)$。若 $Y\ge2$，则 $lD>\sqrt{l^2-2}$，(8) 给出 $g_0>1$。对 $l=2$ 用 $\sqrt2-3/8>1$，对 $l\ge3$ 用 $\sqrt7-1/2>1$。两端均适用这些判断。

## 5. 短区间

只剩 $Y<D$ 或 $\theta<1/6,\ Y<2$。这里回到全标签，令
$$
 r=\max_{\rm high}|h_i|/x_i,\qquad
 K=\sum_{i:x_i>0} h_i^2/x_i\le H(\eta+r),\qquad \gamma=11/20 .
$$
先证
$$
 r\le1/3,\qquad b/2-K\ge1/8,\qquad
 \gamma[b(1-\gamma/n)-K]\ge1/4. \tag{9}
$$

若 $Y<D$，用 (2) 得
$$
 H\le\frac{\theta Y}{1-\theta},\quad X\ge\frac{DY}{1-\theta},\qquad
 r\le\frac H{\theta+X}\le\frac{\theta D}{\theta(1-\theta)+D^2}\le\frac13 .
$$
最后一步的差为 $(1-3\theta)^2$。于是 $K\le K_0=\theta D(\theta+1/3)/(1-\theta)$。用 $b=(1-\theta)/(1-\theta/n)$ 和 $n\ge4$，式 (9) 的后两项只须检验
$$
 \frac{1-\theta}2-K_0-\frac18\ge0,\qquad
 \gamma\left[\frac{(1-\theta)(1-\gamma/4)}{1-\theta/4}-K_0\right]-\frac14\ge0 .
$$
分别乘 $24(1-\theta)$ 和 $1200(4-\theta)(1-\theta)$，得到
$$
 9-29\theta+4\theta^2+48\theta^3,\qquad
 1077-3934\theta+1317\theta^2+5500\theta^3-1320\theta^4 .
$$
在 $[i/8,(i+1)/8]$，$i=0,1,2,3$，各自的 Bernstein 系数全正。下方程序按有理数重算。若 $\theta<1/6,\ Y<2$，有 $r\le s\le1/4,\ H\le1/2,\ K\le5/24,\ b\ge5/6$，直接代入即得 (9)。

从全系数向量 $w$ 减去 $\sum_i w_i x_i/n$ 的最近整数，记
$$
 \delta=\sum w_i x_i,\quad B=\sum w_i^2 x_i,\quad L_w=\sum w_i h_i,\quad
 P=\delta-L_w,\qquad v=bB-\beta\delta^2-L_w^2.
$$
有 $|\delta|\le\min(B,n/2)$，$L_w^2\le KB$。可设 $v<1/4$。因 $v\ge(b/2-K)B$，先得 $B<2$。凹函数 $y\mapsto (b-K)y-\beta y^2$ 在 $\gamma,2$ 两端均至少为 $1/4$，由 $v$ 的下界知 $B<\gamma$。反号后 $0\le P\le(1+r)B<1$，只需检验
$$
 F(w)=v+P(P-1)=bB+u\delta^2-\delta+(1-2\delta)L_w\ge0 .
$$

写 $w=w^+-w^-$，$T_\pm=\sum w_i^\pm x_i,\ L_\pm=\sum w_i^\pm h_i$。有 $F(w^+)\ge0$。确实，$U_{ij}=x_ix_j(u-h_i/x_i-h_j/x_j)\ge0$ 对 $i\ne j$ 成立，零目标项取零。低标签 $U_{ii}=\mu_i$，高标签
$$
 U_{ii}-\mu_i=(x_i-\theta)[u x_i-(1-2x_i)s]\ge0
$$
由 (2) 得到。再用非负整数的平方不小于自身即可。

由 $\sum(w_i^-)^2x_i\ge T_-$ 得
$$
 F(w)-F(w^+)\ge T_-[b+1-2uT_++uT_-+2L_+]-(1-2\delta)L_- .
$$
当 $\delta\le1/2$，用 $L_+\ge-rT_+,\ L_-\le\eta T_-$，右侧至少为
$$
 T_-[2b-2(b+r-\beta)T_++\kappa T_-]\ge0.
$$
当 $\delta>1/2$，用 $L_\pm\ge-r T_\pm$，右侧至少为
$$
 T_-[1+b+r-2(u+2r)B]\ge0 .
$$
这里 $T_++T_-\le B<11/20,\ b\ge1/2,\ r\le1/3,\ u\le1$。至此完成 (1)。

## 6. 复核范围

前两项核验所引用的有限参数部分。第三项复算一元界和代数式，两个一元多项式在指定细分下的最小 Bernstein 系数分别为 $47/48,1409/128$。还对 2,648 个有理目标和方向组合抽查原始投影，其中 232 个进入短区间。样例数量不代表解析证明的范围。

第三项还独立检查了低标签定理的两处有限计算。四维二元锥用五阶子式恢复核向量，得到同样的 56 条极射线。对 271,213 对 $(d,p)$，改由分支二次式在顶点左侧的符号二分得到 $b$ 的下界，266,995 对直接排除。余下 4,218 对分别取 $q=1/n$ 的整个尾区间 $[0,1/N]$ 及 $n<N$ 的合法整数预算，共单列 86 个预算，最大的 $N$ 是 103。令 $b_0$ 为所用下界，$q_1$ 为区间上端，$M=p-3/2$。把
$$
 b_0 A(1-q_1 A)-1/4-A^2 g_0(A/d)^2
$$
乘 $(d-2A)^2$，用四次 Bernstein 系数判号，其中 $g_0(t)=[1-b_0-(1-b_0q_1)t]/(1-2t)$。必要时在靠近 $M$ 的一段改用 $A-M$ 代替 $A g_0$，由凹性只查两端。两段在同一个有理点衔接。这个做法独立于原检验的根式取整以及对 $q,A$ 的递归划分。
