# 用条件计数层统一处理高组和接近均匀的目标

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**工作定理。** 对原稿中的所有有限预算、任意实质量和任意欧氏几何，
$$
             \boxed{\quad d\ge 8\,000\,000\,000,\quad n\ge1
                  \ \Longrightarrow\ C(d,n)=E(d,n).\quad}          \tag{1}
$$
此处给出[第一版显式上界](EFFECTIVE_DIMENSION_ZH.md)的加强。维数常数从 $10^{15}$ 改为 $2000^3$。两个变化是直接对剩余计数舍入，以及按剩余方差逐个选择例外标签。正文所用小数全是有理数。对各组常数的向外取整检验见[脚本](guard_four_layers.py)。

## 1. 所用的有限引理和基本参数

以下沿用第一版证明中的[水位与低组二元矩](EFFECTIVE_DIMENSION_ZH.md)第 1、3 节及[条件行恒等式](EFFECTIVE_DIMENSION_ZH.md)第 6 节式 (13)，逐项给出新门槛所需的范围。其余依赖为[显式正单纯形区间](EXPLICIT_ONSET_ZH.md)、[低子集的整数方差界](PROJECTIONS_ZH.md)第 2 节、[实容量拆分](HYPERGEOMETRIC_ZH.md)第 2、3、7 节、[两两独立上限](PAIR_CAP_ZH.md)、[例外标签](EXCEPTIONAL_ZH.md)和[固定大小分解](ENERGY_CLIQUE_ZH.md)，以及其中的有限引理。

令 $r=d^{1/3}\ge2000,\ N=r^2$。预算 1 显然。若 $2\le n<N$，由 $n^{3/2}/2+45n<d+1$ 前述正单纯形区间适用。此后 $n\ge N$。置
$$
 b=nE(d,n),\quad \beta=b/n,\quad \alpha=1+\beta,\quad
 \eta=1-b,\quad u=1-\beta,\quad \kappa=u-2\eta,\quad\theta=\eta/u .
$$
有 $(d+1)\theta\le n$。取合法上层 $p=\lfloor aN\rfloor,\ a=0.63$，用分支根式及 $d-2p+1\le d$ 得
$$
 r\theta\le
 \frac{a^2+a/(2r)+\sqrt{a(1+a/(4N))}}{(a-2/N)(1-1/N)}<1.90 .
$$
故 $b\ge1-1.90/r,\ \kappa>0.998$。设 $g(t)=(\eta-u t)/(1-2t),\ H(t)=t g(t),\ \mu(t)=t-H(t)$。用第一版的连续水位，选 $\sigma\ge0$、$\tau=(\eta+\sigma)/(u+2\sigma)\in[\theta,2\theta(1-\theta)]$，使低标签 $t_i\le\tau$ 取均值 $p_i=\mu(t_i)$、高标签 $x_j>\tau$ 取均值 $(1+\sigma)x_j$ 时全部均值之和为 $n$。水位的存在只用 $(d+1)\theta\le n$、$0<\theta<1/2$。若全低，则全体相同且等于 $\theta$，直接均匀无放回选取。

设存在高标签，低标签补零到 $d$ 个。记
$$
 T=\sum t_i,\quad A=n-T,\quad h_i=H(t_i),\quad H=\sum h_i=\sigma A,\quad
 P=\sum p_i=T-H,\quad C=T(1-T/n),\quad V=bC-H^2.
$$
$H(t)$ 凹给出 $T\le d\theta\le1.90N$。对于 $t\in[0,\tau]$，
$$
 \begin{gathered}
 \tau\le3.8/r,\quad |g(t)|\le1.91/r,\quad 0\le\sigma\le1.91/r,\quad
 |g'(t)|<1.008,\qquad \kappa\le-H''(t)/2<1.012 .
 \end{gathered}                                                   \tag{2}
$$
此处 $\sigma=-g(\tau)$。合并全部高标签为锚点，只须实现低组的二元向量 $B$，满足
$$
 \mathbb EB_i=p_i,\quad
 \Sigma=\operatorname{Cov}(B)=b\operatorname{diag}t-\beta t t^\top-hh^\top,
 \qquad \sum B_i\le n .                                          \tag{3}
$$
对角等于 $p_i(1-p_i)$。令 $Z=n-\sum B_i$，有
$$
  s=\mathbb EZ=(1+\sigma)A,\qquad \operatorname{Var} Z=V,\qquad
  \mathbb E(Z)_2=(u+2\sigma)A(A-\tau).                            \tag{4}
$$
在满足容量条件时按 $x_j/\tau$ 拆分锚点，高组条件均值按 $x_j/A$ 比例。由 (4) 得平均组内协方差的系数为 $s-\mathbb E(Z)_2/(A/\tau-1)=bA$。因此合并时的误差矩等式 $M=bQ$ 也在拆分后保持。只有一个高标签时无需拆分。

零边际以后仅在比较等量轮廓时补回。写
$$
 \lambda=1/\alpha,\quad a_i=t_i(g_i+\beta),\quad \rho_i=a_i/p_i,\quad
 W_{ij}=\lambda(p_i p_j-a_i a_j),\qquad g_i=g(t_i).
$$
$W_{ij}$ 是 (3) 的异项原始矩。由 (2)，
$$
 p_i\le3.81/r,\qquad |\rho_i|\le1.92/r,\qquad
 \left|W_{ij}/(p_i p_j)-1\right|\le5/N .                         \tag{5}
$$
若 $A\ge n/100$，则 $A/\tau\ge4n$，任何 $0\le Z\le n$ 都可按实容量拆分。若 $A<n/100$，第 4 节另行处理。

**稀疏激活。** 在任一子组按 $2p_i$ 两两独立地选出活动位置，若活动数至多 $L$ 且 $2L(5/N)<1$，第一版第 3 节的公平符号匹配给出全部所需二元矩。具体地，对任一活动集，给每对分配长度为 $|W_{ij}/(p_i p_j)-1|$ 的可测集，共端点的集互斥，贪心分配成立。用同一均匀数得到匹配，对命中边用完全正相关或完全负相关的公平符号，块间独立。正号记 1。若 $P\le N/24$，两两独立上限定理给出 $L=\lceil 2P\rceil+1<n$，已经完成 (3)。此时 $A\ge n/100$，因为否则 $P>0.989n$。下文设 $P>N/24$，故 $C>0$。

## 2. 离散层所需的两个加权平方和

令 $c=\Sigma\mathbf1$，定义
$$
 \begin{gathered}
 \Xi=\sum t_i(g_i-H/T)^2,\qquad F=(\sum t_i g_i^2+H^2/A)/b,\qquad w=V/C,\\
 e_i=c_i/p_i-V/P,\qquad E_0=\sum p_i e_i^2,\qquad
 \bar\rho=\sum p_i\rho_i/P,\quad E_1=\sum p_i(\rho_i-\bar\rho)^2 .
 \end{gathered}
$$
有 $w=\Xi+b(1-F)$。取 $t(g(t)+\sigma)^2$ 在 $[0,\tau]$ 上的最大点 $l$。由 $\tau-3l+2\tau l+2l^2=0$，先用 $l\le\tau$ 代右侧 $l/\tau=(1+2l+2l^2/\tau)/3$，再代一次得 $1/3\le l/\tau<0.334$。特别地 $l<\theta$。沿用第一版的精确因式分解，
$$
 l(g(l)+\sigma)^2-t(g(t)+\sigma)^2
 =(u+2\sigma)^2\frac{(t-l)^2}{(1-2t)^2}
 \left[\frac{(\tau-l)^2}{l(1-2l)^2}-t\right]\ge0.327\tau(t-l)^2 .
$$
低组等量取 $l$ 时的方差下界保证 $dl(g(l)+\sigma)^2-n\sigma^2\le b$。求和后有
$$
 0.327\tau\sum(t_i-l)^2\le b(1-F),\quad
 \Xi\le\sum t_i(g_i-g(l))^2\le 3.11 b(1-F),\quad
 \Xi\le0.757 w .                                                 \tag{6}
$$
所以 $V\ge0$，等号由第 5 节排除。又 $0.665\tau\le g(l)+\sigma\le0.67\tau$。

本证明利用下面的**精确比例**：
$$
 \begin{aligned}
 \rho_i-\bar\rho&=\frac{\alpha(g_i-H/T)}{(1-g_i)(1-H/T)},\\
 e_i&=\ell(\rho_i-\bar\rho),\qquad
 \ell=\frac{b(1-T/n)-H}{\alpha}.
 \end{aligned}                                                    \tag{7}
$$
第一式由 $p_i=t_i(1-g_i)$，第二式由 $c_i/p_i=[b(1-T/n)-H g_i]/(1-g_i)$。因此 $E_1\le1.004\Xi$，$E_0=\ell^2 E_1$。当 $A\ge n/100$ 时，$C>N/2400$，由 $V+H^2=bC$，
$$
               E_1+E_0/V\le1.004(0.757)(b+1/C)<0.761           \tag{8}
$$
在 $V>0$ 时成立。

## 3. 统一的层内充分条件

采用[例外标签笔记](EXCEPTIONAL_ZH.md)第 2 至 4 节。例外集 $I$ 可以为空，余下正边际构成 $J$。先抽 $I$ 的向量 $X$，再给每个状态 $x$ 的 $J$ 组指定回归均值 $q^x$、总均值 $P_x$ 和条件方差 $V_x$。令 $P_0=\sum_Jp_i$，层号 $k$ 是 $J$ 的总数。若没有例外，$P_0=P_x=P,\ q^x=p,\ V_x=V$。要求各层 $k>100$ 且 $|x|+k\le n$。

给定条件层律，在其中位数判据中若 $\inf_t\mathbb E(|k-t|\mid x)\ge h_x>0$，则可用系数
$$
              |c_{xk}|\le P_x(k_+-1)/(k_-h_x) .                 \tag{9}
$$
$k_-,k_+$ 是该状态最小和最大层号。这一条只用该笔记式 (7) 中的加权中位数推导，允许用任何给出该绝对偏差下界的律。对一般方差 $V_x\ge\max(1/5,\phi(P_x))$，其中 $\phi(t)=\{t\}(1-\{t\})$，用该文的等概率两点再相邻舍入。得到至多四个层，且
$$
       h_x\ge1/5,\quad h_x^2\ge V_x-1/4,\qquad
                  |k-P_x|\le\sqrt{V_x}+1 .                      \tag{10}
$$

沿用第一版式 (13) 和随后的层内配平。为明确尺度，以下 $\widetilde v_i$ 表示在 $J$ 上按 $p_i$ 去平均，$\bar\rho$ 现在也只在 $J$ 上计算。设
$$
 y_i=P_0p_i(1-\bar\rho\rho_i),\quad z_i=P_0p_i\widetilde\rho_i,\quad
 Y=\sum_J y_i,\quad\omega_i=y_i/Y,\qquad
 \mathcal T_x=P_x^2-P_x+V_x,\quad\mathcal T=\mathbb E\mathcal T_X .
$$
记 $R_x=|x|+P_x-P,\ L_x=a_I^\top\Sigma_{II}^{-1}(x-p_I)$，空集时均取零。把第一版式 (13) 代入层内配平的右端，得
$$
 \begin{aligned}
 U_i={p_i\over\lambda y_i}\bigg[
 c_{xk}\big(\widetilde e_i+\lambda\widetilde\rho_i
          \mathbb E[(R_X+V_X/P_X)L_X]\big)
 -\lambda\widetilde\rho_i\bigg(
       {\mathcal T\over P_x}L_x-\mathbb E[(P_X-1+V_X/P_X)L_X]\bigg)\bigg].
 \end{aligned}                                                   \tag{11}
$$
无例外时 $U_i=c_{xk}p_i e_i/(\lambda y_i)$。有 $P_0p_i/(\lambda y_i)<1.00001$。范数写为 $\|v\|_p^2=\sum_J p_i v_i^2$。

本页第 4 至 6 节将验证所有正概率状态和层满足
$$
 \boxed{\quad P_0>N/24,\quad |k/P_0-1|<0.0032,\quad
        \|U\|_\infty<0.0332,\qquad \|U\|_p^2+E_1<0.798 .\quad}    \tag{12}
$$
其中 $E_1$ 一直是全部正标签的原始平方和。第 7 节用 (12) 完成联合律。

## 4. 无需抽取例外标签的两个区域

**高组很小，$A<n/100$。** 此时 $n<1.92N,\ P>0.989 n,\ V>0.91 A$。因为 $\sum_i t_i(t_i-\theta)/(1-2t_i)\le0$，将分母换成 $1-2\theta$ 不会使和增加，所以 $\sum t_i^2\le\theta T$，进而
$$
 \sum(t_i-\theta)^2\le\theta(d\theta-T)\le\theta A .
$$
由 (2)、(7) 得
$$
      E_1\le1.004\sum t_i g_i^2\le 7.45 A/N,\qquad
      |\ell|\le 1.91 A/r .                                       \tag{13}
$$

当 $A\le1$，直接令 $Z$ 只取 $0,1,2$，记 $G=\mathbb E(Z)_2$ 为 (4) 右端。三个概率依次为
$$
          1-s+G/2,\quad s-G,\quad G/2 .
$$
有 $G\ge0$，$(u+2\sigma)(1-\tau)=u+\sigma-\eta\le1+\sigma$，故 $G\le s$。若 $s>1$，则 $A>1/(1+\sigma)$，第一项为 $[V+(s-1)(s-2)]/2>0$。若 $s\le1$ 它显然非负。绝对偏差最小值是 $\min(s,1-s+G,2-s)$。中间一项至少为
$$
  1-[1+1.91/r+(1+3.82/r)(3.8/r)]A+(1-1/N)A^2>0.74.
$$
所以对层号 $k=n-Z$ 可取 $h_x=0.74 A$。若至少有两个高标签，则总容量 $A/\tau\ge2$。对 $Z=2$ 按容量 $b_j=x_j/\tau$ 直接取一对有序标签 $(i,j)$，概率为 $b_i(b_j-\mathbf1_{i=j})/[(A/\tau)(A/\tau-1)]$，正好给出所需拆分。$Z=0,1$ 显然。

当 $A>1$，使用 (10)，因 $V\ge0.91 A$，可取其跨度 $h_x\ge0.81\sqrt A$。此时 $s\ge A\ge\sqrt V$，故舍入前的 $Z$ 就非负，且 $Z\le s+\sqrt V+1$，从而 $4Z\le A/\tau$。可用纯解析的实容量拆分。

以上两段都有 $|k-P|\le\sqrt A+2,\ |k/P-1|<0.001$，由 (9) 有 $|c_{xk}|\le1.003P/h_x$。利用 $|\ell|/h_x\le1.91\sqrt{1.92/100}/0.74$，(7)、(11)、(13) 给出
$$
          \|U\|_\infty<0.001,\qquad \|U\|_p^2+E_1<0.17 .
$$
这一步只须控制真实的剩余计数 $Z$。当 $A$ 很小时，要求高组能分配全部 $n$ 个计数会失去可用的容量。

**高组 $A\ge n/100$ 且 $w\ge0.006$。** 有 $V\ge10$。取 (10) 的层，$h_x^2\ge0.975V$。因 $V\le T\le1.001P$ 且 $n-P\ge n/100$，层号正且不超过 $n$，$|k/P-1|<0.0025$，所以 $|c_{xk}|\le1.006P/h_x$。用 $|\ell|/\sqrt V\le1/\sqrt{0.006}$ 及 (7)、(8)，
$$
          \|U\|_\infty<0.026,\qquad \|U\|_p^2+E_1<0.795 .
$$
两种区域均满足 (12)。

## 5. 当 $A\ge n/100,\ 0\le w<0.006$ 时保留整数余量

由 (6) 及 Cauchy，
$$
 \left|H(g(l)+\sigma)-H^2/C\right|\le H\sqrt{3.11w/T}
 \le\sqrt{3.11w}.
$$
用 $H^2/C=b-w$ 和第 2 节对 $g(l)+\sigma$ 的估计，得
$$
  1.27<H\tau<1.71,\quad H>668,\quad C>0.111N,\quad P>0.110N .
$$
这里 $H^2\le C$，且 $P\ge (1-1.91/r)T$。以下还用到
$$
          |\ell|>0.998H,\quad \sqrt V/|\ell|<0.078,\quad
          V/P<0.0061 .                                          \tag{14}
$$

设 $\bar t=T/d,\ H_*=dH(\bar t),\ P_*=T-H_*,\ V_*=bC-H_*^2,\ D=V-V_*\ge0$。由 $\bar t\le\theta$ 及低子集的整数方差界，$V_*\ge\phi(P_*)$。另有
$$
 V_*\ge 1/4-3/N,\qquad
 V\ge\phi(P)+0.999D .                                            \tag{15}
$$
第一条沿用第一版第 4 节的相邻半整数插值。具体地，$H\le H_*\le2\theta(d\theta-T)$ 确保总目标 $T$ 左右 2 以内均能使用低子集不等式。$P_*$ 对总目标的导数至少为 $b$，故包围 $P_*$ 的两个半整数所对应的总目标相距至多 $1/b$，在那里 $V_*\ge1/4$。在这段内 $H_*\le4r$，$V_*''\le4(1.012)(4r)/d$，线性插值误差至多为该上界乘 $1/(8b^2)$。第二条用 $|P-P_*|=D/(H_*+H)$ 和 $\phi$ 的 Lipschitz 性。由此也排除了 $V=0$。

写
$$
                    B_*=V-1/4+3/N\ge D .
$$
所需的关键界为
$$
        E_0\le0.776 B_*,\qquad V<16\ \Longrightarrow\ E_0\le0.77D . \tag{16}
$$
若 $V\ge16$，第一条直接由 (8) 得到。若 $V<16$，由 $w<16/(0.111N)$ 重新用本节首式得 $H\tau<1.521$。由精确的有理余项，
$$
 \begin{aligned}
 H_*-H&=\frac{\kappa}{(1-2\bar t)^2}
                        \sum\frac{(t_i-\bar t)^2}{1-2t_i},\\
 \Xi&\le\sum t_i(g_i-g(\bar t))^2
              \le\frac{\kappa\tau}{1-2\tau}(H_*-H).
 \end{aligned}
$$
由 (7) 有 $E_0\le H^2\Xi/(1-1.91/r)^3$，再用 $D\ge2H(H_*-H)$，得 (16)。

## 6. 按剩余方差选择例外标签

### 6.1 选取规则和总质量

取常数 $c_*=1.03,\ \delta=0.028$。起初 $I$ 为空。每次用
$$
 E_I=\sum_{i\in I}p_i e_i^2,\qquad f^2=\max(0.04,B_*-c_*E_I)
$$
重算阈值。若 $I$ 外有 $|e_i|>\delta f$ 的标签，加入任意一个，直到没有这样的标签。令 $M=\sum_Ip_i,\ E_J=E_0-E_I$，$y=E_I/B_*$，若 $B_*=0$ 则取 $y=0$。由 (16)，$0\le y\le0.776$。有
$$
 M\le m(y):=\frac{y}{\delta^2\sqrt{1-c_*y}}<2220,\qquad
 \frac{E_J}{f^2}\le\frac{0.776-y}{1-c_*y}.                       \tag{17}
$$
对第一条，加入一项时 $p_i<\Delta E_I/(\delta^2 f^2)$，累加是递增函数的左端和，至多为 $\delta^{-2}\int_0^y (1-c_*v)^{-1}\,dv$。此积分至多为 $y/\sqrt{1-c_*y}$，比较导数即可。$B_*=0$ 时无例外。第二条直接代入 (16)。

令 $P_0=P-M>0.109N$。在 $J$ 上取中心后有
$$
 \|\widetilde e\|_p^2\le E_J,\qquad
 \max_J|\widetilde e_i|\le(0.028+0.000214)f .                    \tag{18}
$$
确实 $|\bar e_J|\le\sqrt{M E_I}/P_0$，而 $E_I/f^2\le y/(1-c_*y)$。

### 6.2 抽取例外标签并限制回归量

将 $[-2/r,2/r]$ 均分 40 个子区间，端点按固定规则归类。按各标签 $\rho_i$ 所在区间分组，各组独立以 $2p_i$ 作两两独立激活，在组质量为 $m'$ 时激活数至多 $2m'+2$。激活总数至多 $2M+80$，故第 1 节的符号匹配可以在**全部**活动标签上一起执行。所得 $X$ 满足 $I$ 的全部矩，且每组的成功数也至多 $2m'+2$。

记 $D_p=\operatorname{diag}(p_I)$，$D_p^{-1}\Sigma_{II}-I_{\rm id}$ 的绝对行和由 (5) 至多为 $3.81/r+5M/N<0.0047$。所以 $\Sigma_{II}$ 正定，$(\Sigma_{II}D_p^{-1})^{-1}$ 与单位阵之差的最大绝对列和小于 $0.0048$。令
$$
 Q_x=p_I^\top\Sigma_{II}^{-1}(x-p_I),\qquad
 L_x=a_I^\top\Sigma_{II}^{-1}(x-p_I).
$$
有
$$
 |Q_x|\le1.02M+81,\qquad |L_x|\le L(y):=(2.06m(y)+160)/r,\qquad
 \mathbb E L_X^2\le1.005(1.92/r)^2 M .                           \tag{19}
$$
说明如下。未经求逆修正时，总数差的绝对值至多 $M+80$。对于 $\rho^\top(x-p_I)$，每个区间内同号，绝对值最大为 $a$、最小为 $b'$ 的组至多贡献 $(2a-b')m'+2a$。有 $a\le1.92/r,\ a-b'\le0.1/r$。求逆的两个额外误差分别至多 $0.0048(3M+80)$ 与它乘 $1.92/r$。最后一条由对称矩阵 $D_p^{-1/2}\Sigma_{II}D_p^{-1/2}$ 的谱下界和 $\operatorname{Cov}X=\Sigma_{II}$ 得到。

照例外组笔记令
$$
 q^x=p_J+\Sigma_{JI}\Sigma_{II}^{-1}(x-p_I),\quad
 P_x=\sum_J q_i^x,\qquad R_x=|x|+P_x-P .
$$
由 $q_i^x/p_i-1=-(1-\lambda)Q_x-\lambda\rho_i L_x$，用 (19) 中 $m(y)$ 代替 $M$ 统一上界，得
$$
 |q_i^x/p_i-1|\le(5m(y)+390)/N<0.003 .                            \tag{20}
$$
在例外集的每一项上，$|e_i|>\delta f$，因 $f$ 从未增加。由 $V\le f^2/(1-c_* y)+1/4$ 可得
$$
 \frac{V}{P\delta f}\le
 \frac1\delta\left[\sqrt{\frac{0.0061}{P(1-c_*y)}}+\frac{1/4}{0.2P}\right]<0.01 .
$$
所以用 $c_i=p_i(e_i+V/P)$ 和同一谱界，
$$
     W_*:=\mathbb E R_X^2=c_I^\top\Sigma_{II}^{-1}c_I\le1.03 E_I .
                                                                    \tag{21}
$$
空的例外组一切回归量取零。

### 6.3 保住相邻整数的不等式

置 $V'=V-W_*$。若 $V'\ge1/4$，取 $V_x=V'$。若 $V'<1/4$，由 (16)、(21) 有
$$
 B_*<15/N,\qquad W_*<12/N,\qquad V'>0.24999 .
$$
此时 $\mathbb E\max(1/5,\phi(P_X))\le V'$。为证，令 $s_0$ 是 $P$ 到最近整数的带符号差。若 $|s_0|\le0.45$，用 $P_X=P+R_X-|X|$，左端至多 $0.45(0.55)+\sqrt{W_*}<0.24999$。若 $0.45<|s_0|\le1/2$，对每个 $v$ 有
$$
 \max(1/5,\phi(P+v))\le\phi(P)+(\operatorname{sign}s_0-2s_0)v+0.12v^2 .
$$
这是第一版第 5 节的分段直线证明，因 $1/(2|s_0|)-1<0.12$，且右端在实轴的最小值大于 $1/5$。取 $v=R_X$，用 $\mathbb E R_X=0$ 和 $1.12W_*\le 1.12(1.03)(0.77)D<0.999D$ 即可。此处 $D=0$ 时最后的比较取等号。故可在 $\max(1/5,\phi(P_x))$ 和 $1/4$ 之间用同一比例插值，使 $\mathbb E V_X=V'$。

取 (10) 的层。在两种情况下
$$
                h_x^2\ge0.99998 f^2 .                           \tag{22}
$$
若 $f^2=0.04$，由 $h_x\ge0.2$ 直接得到。否则 $V'\ge1/4$，用 $h_x^2\ge V'-1/4\ge f^2-3/N$ 即可。另有 $V_x\le\max(V,1/4)\le0.0061P_0$，因 $w<0.006$ 及 $P/P_0\le0.110N/(0.110N-2220)$。由 (9)、(10)、(20) 得
$$
  |k/P_0-1|<0.0032,\qquad |c_{xk}|\le 1.004 P_0/h_x.
$$
第二条在同一状态上用 $k_\pm=P_x+O(\sqrt{V_x}+1)$，误差绝对值至多 $\sqrt{V_x}+1$。由 $P_0\le P\le1.9N$，
$$
 |x|+k\le P+2(2220)+80+0.003(1.9N)+\sqrt{0.0061(1.9N)}+1<n ,
$$
因为 $n-P\ge A\ge n/100$。最小层号显然大于 100。

### 6.4 回归误差只需一个乘数

在 $J$ 上再次中心化不改变 (7) 的比例，即 $\widetilde e_i=\ell\widetilde\rho_i$。若 $I$ 非空，最后一次加入前的 $f$ 至少与最终值一样大，因此
$$
            f/|\ell|\le(3.84/r)/\delta .                         \tag{23}
$$
空集时式 (11) 中含 $L$ 的项全消失，无须用 (23)。由 (14)、(19)、(20) 和 Cauchy，
$$
 \frac{|\mathbb E[(R_X+V_X/P_X)L_X]|}{|\ell|}
 \le 0.078(1.92/r)\sqrt{1.005m(y)}+0.00001 L(y).
$$
确实 $\sqrt{W_*}\le\sqrt V$，且 $V/(0.997P_0|\ell|)\le0.078\sqrt{0.0061/P_0}/0.997$。又
$$
 \frac1{P_0}\left|\frac{\mathcal T}{P_x}L_x
            -\mathbb E[(P_X-1+V_X/P_X)L_X]\right|\le 1.014L(y).
$$
此处期望中减去常数 $P_0-1$ 乘以 $L_X$，其期望为零。第一项所需系数至多为 $[(1.003)^2+0.0061/P_0]/0.997$，余下至多为 $0.003+0.0061/(0.997P_0)$。

由 (11)、(22)、(23)，有 $|U_i|\le D(y)|\widetilde e_i|/f$，其中
$$
 D(y)=1.00001\left\{1.0041\left[1+0.078(1.92/r)\sqrt{1.005m(y)}
       +0.00001 L(y)\right]+1.014 L(y)\frac{3.84}{r\delta}\right\}.
$$
利用 (17)、(18)，只需验证
$$
              D(y)^2\frac{0.776-y}{1-1.03y}<0.793,\qquad
              0.028214D(y)<0.0332 .                              \tag{24}
$$
[检验器](guard_four_layers.py)在 $r=2000$ 上把 $[0,0.776]$ 分成 776 段，每段用右端的 $D(y)$ 和左端的递减分式。平方根向上取有理界。对更大 $r$，各上界都不增。又 $E_1\le1.004(0.757)w<0.0046$。故 (12) 成立。

## 7. 从层内条件到全体矩

对每个状态和层，解
$$
 (1-2\omega_i)v_i+\sum_{j\in J}\omega_jv_j=U_i .
$$
算子在权重 $\omega$ 下自伴，下界为 $1-2\max\omega_i$。由 (5)、(12)，$\max\omega_i<2\cdot10^{-8}$。又 $\sum\omega_i U_i=0$，故 $\sum\omega_i v_i=\sum\omega_i^2 v_i$。用 $\max(y_i/p_i)/\min(y_i/p_i)\le[1+(1.92/r)^2]/[1-(1.92/r)^2]$ 换算范数即得
$$
           \|v\|_\infty<0.034,\qquad \|v\|_p^2+E_1<0.799 .
$$
按[例外组笔记第 3 节](EXCEPTIONAL_ZH.md)，略去共同的正因子后，要分解到 $k$ 元完全图的边权为
$$
 b_i b_j(1-\langle s_i,s_j\rangle),\qquad
 b_i=y_i(1+v_i),\qquad s_i=\frac{(z_i/y_i,v_i)}{1+v_i}.
$$
于是
$$
 \begin{aligned}
 R^2&:=\sum_{a=1}^2\max_i s_{ia}^2
 \le\frac{(3.84/r)^2/[1-(1.92/r)^2]^2+0.034^2}{0.966^2}<0.00125,\\
 \frac{k\max b_i}{\sum b_i}&<4/r,\qquad
 \frac{k\sum b_i\|s_i\|^2}{\sum b_i}
    \le \frac{1.004}{0.966}\left(E_1+\|v\|_p^2\right)<0.831 .
 \end{aligned}
$$
后两条用 $\sum b_i/Y\ge1-0.034\max\omega_i$，以及 $|z_i/y_i|\le|\widetilde\rho_i|/[1-(1.92/r)^2]$。对 $\rho$ 先限制在 $J$ 再取加权平均，只会减小平方和。

用[固定大小判据](ENERGY_CLIQUE_ZH.md)取 $l_0=32,\ R^2=0.00125$，得到该文 $D<1,\ v<1,\ \Omega<1.104$。将 $b_i$ 同除以最大值。该判据中的两个最大代价之和至多 $2+2\Omega kR^2<k$，所以只要
$$
       (1.104)(0.831)+(32+1)(4/r)\ \le\ \frac{15366}{15625}<1 .
$$
这就完成了每一层的分解。例外组笔记式 (4)、(5) 的求和恢复同一个联合律的全部边际、组内乘积和跨组乘积，故 (3) 成立。按第 1 或 4 节拆回高标签得到 $M=bQ$。原稿的合法分支给出相同下界，证明 (1)。

## 8. 覆盖和检验范围

沿用[相邻层比较](TWO_MASS_ALL_BUDGETS_ZH.md)第 5 节，若
$$
 R_n=n-1+\max_{2\le p\le n-1,\ p\in\mathbb Z}\{p+\sqrt{(n-1)p(n-p)}\},
 \qquad \lceil R_n\rceil\ge 8\,000\,000\,000,
$$
则一般几何的正单纯形起点为 $\lceil R_n\rceil$。例如对 $n\ge6\,400\,000$，取 $p=\lfloor n/2\rfloor$ 即满足。连同[有限行判定](FINITE_REDUCTION_ZH.md)，全表只剩这一门槛以下有限个维数的判定问题；它们没有在此执行完毕。

[常数检查](guard_four_layers.py)使用标准库有理数和向上取整的平方根。它检查各组数值不等式及 (24) 的区间覆盖。[换支重算](audit_four_layers.py)另取 $n=s^2,\ d=(s^3+3s^2-2)/2$，其中 $s=2530,3000,10000$。此时正单纯形与上层 $p=s(s+1)/2$ 的分支相等，接触质量 $t=1/(s+1)$ 给出 $V=1/4$。在接触点、非齐次扰动、含一至两个例外标签的情形以及小高组上，按两个余下类型的组计数直接解出每个整数层的律。把它们加回去逐项检验原始误差矩和同组阶乘矩。日志有 57 个轮廓、345 个状态与层的组合、1,360 个带权组计数。独立的条件矩和舍入检查另见已有记录。数学存在性证明仍须连同引用的引理一起阅读。
