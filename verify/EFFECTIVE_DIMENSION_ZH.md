# 任意实质量、任意预算的显式维数上界

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**工作定理。** 以原稿的分支包络记 $E(d,n)$，预算 1 时取 1。则
$$
 \boxed{\qquad d\ge10^{15},\quad n\ge1\quad\Longrightarrow\quad C(d,n)=E(d,n).\qquad} \tag{1}
$$
这里不排除换支邻域、正单纯形起点前后或特别大的预算。维数常数保守。它把[先前统一结论](LARGE_DIMENSION_ZH.md)中未定的存在量词改成了显式充分条件。第 8 节有精确常数重算。本页只依赖下列笔记中的有限结论，不引用它们的渐近推论。

* [连续目标约化](THRESHOLD_LIFT_ZH.md)第 1 节、[低子集的整数方差界](PROJECTIONS_ZH.md)第 1、2 节和[高组拆分](HYPERGEOMETRIC_ZH.md)中总容量至少为四倍预算的部分。
* [正单纯形区间](EXPLICIT_ONSET_ZH.md)、[候选高标签的矩恒等式](TWO_CHOICES_ZH.md)第 2 至 4 节及[激活和随机匹配](ACTIVATION_ZH.md)第 2 节。
* [有上限的两两独立律](PAIR_CAP_ZH.md)、[例外标签和四层构造](EXCEPTIONAL_ZH.md)及[固定大小分解](ENERGY_CLIQUE_ZH.md)。后一个结论用到[带权两两独立](WEIGHTED_CAP_ZH.md)、[多种输出](CATEGORICAL_ZH.md)等有限引理。

## 1. 基本参数与水位

记 $r=d^{1/3}\ge10^5,\ N=r^2,\ m=d+1$。若 $n<N/2$，有 $n^{3/2}+10n< m$。预算 1 显然，其余由显式正单纯形结论和对应分支下界得到 (1)。此后设 $n\ge N/2$。令
$$
 b=nE(d,n),\quad \beta=b/n,\quad \alpha=1+\beta,\quad \eta=1-b,\quad
 u=1-\beta,\quad \kappa=u-2\eta,\qquad \theta=\eta/u .
$$
由低子集笔记，$n/(2n-1)<b<1,\ m\theta\le n$。取合法上层 $p=\lfloor0.45N\rfloor$，写 $D=d-2p+1$。用这一支下界的根式即得
$$
 \eta\le\frac{p^2-d+pD/(2n)+\sqrt{pD[(d-p)(1-p/n)+pD/(4n^2)]}}{d(p-1)}
 \le\frac{(0.45N)^2/d+0.45+\sqrt{0.45N(1+0.45/N)}}{0.45N-2}.
$$
故 $\theta\le2/r,\ b\ge1-2/r,\ \kappa>0.99995$。第二个估计乘 $r$ 后，右端的每个上界均在 $r=10^5$ 最坏。

目标补零至 $m$ 个，$x_i\ge0,\sum x_i=n$。记
$$
 g(t)=\frac{\eta-u t}{1-2t},\quad H(t)=t g(t),\quad\mu(t)=t-H(t).
$$
选择 $\sigma\ge0$ 使以 $\tau=(\eta+\sigma)/(u+2\sigma)$ 截断后，低标签 $t_i=x_i\le\tau$ 取均值 $\mu(t_i)$，高标签取均值 $(1+\sigma)x_i$，全部均值和为 $n$。可取
$$
 \theta\le\tau\le 2\theta(1-\theta)\le4/r .
$$
确实在 $\sigma=0$ 时均值和至多 $n$。在 $\tau=2\theta(1-\theta)$ 时，相对 $(1+\sigma)t$ 的最大扣减量为 $(u+2\sigma)\theta^2$，在 $t=\theta$ 取得。此时 $\sigma=(u+2\sigma)\theta$，故扣减总量至多 $n\sigma$。用连续性即可。若所有标签均低，则由 $H$ 的严格凹性与 $H(n/m)\le0$ 得全部相同且 $n/m=\theta$，直接用均匀子集。

设有高标签。低标签补零至 $d$ 个，记
$$
 T=\sum t_i,\quad A=n-T,\quad H=\sum H(t_i)=\sigma A,\quad
 p_i=\mu(t_i),\quad P=\sum p_i=T-H .
$$
由凹性得 $T\le d\theta\le 2N$。以下常用
$$
 |g|\le2.001/r,\quad |g'|\le1.0002,\quad
 -H''(t)=2\kappa/(1-2t)^3,\quad
 \kappa\le-H''(t)/2\le1.0003 .                                \tag{2}
$$
这里 $g$ 单调，两端绝对值至多 $\eta/(1-2\theta)$。用 $\delta=1/2048$ 按 $A/n$ 分两种情形。

## 2. 若 $A<\delta n$，用一次匹配实现正单纯形系数

令 $m'=\lfloor n/\theta\rfloor\ge m$，把原目标补零到 $m'$，$\theta'=n/m'$。只需证明在新维数上对这批目标可用 $b'=(m'-n)/(m'-1)\le b$。因为 $n\le d\theta/(1-\delta)$，写 $R=\theta'/(1-\theta')$，有
$$
 \theta'\le\theta/(1-4/r^3),\qquad R<2.01/r,\qquad nR^2<8.01 .
$$

先控制相对新阈值的总亏量。从 $H(t)=u t(\theta-t)/(1-2t)$ 及 $H=\sigma A\ge0$ 得
$$
 \sum_i(\theta-t_i)^2\le \theta(d\theta-T).
$$
这是因为 $\sum_i t_i(t_i-\theta)/(1-2t_i)\le0$ 且每项满足
$t_i(t_i-\theta)/(1-2t_i)\ge t_i(t_i-\theta)/(1-2\theta)$，从而 $\sum t_i^2\le\theta T$。由 Cauchy 及 $d\theta\le n$，亏量和至多 $\sqrt{d\theta(d\theta-T)}\le\sqrt{n A}$。高标签本来不亏，补入零和将阈值提高所额外付出的总量至多 $n-m\theta\le A$。故 $\sum_{i=1}^{m'}(\theta'-x_i)_+\le n(\sqrt\delta+\delta)$。

使用[显式正单纯形证明](EXPLICIT_ONSET_ZH.md)第 2、3 节的真实目标与抽样权重，所有量使用 $m',\theta'$。该文低位置参数满足 $x_i/\theta'=y_i+R D_i$ 和 $D_i\le1-y_i=:z_i$。故 $\sum z_i<0.023m'$。记 $t=(n-2)/(m'-2)$，$a_j\le2z_j$ 为激活引理的稀有概率。将显式证明第 5 节式 (7) 的最后一项删去，所得 $d^F_{ij}$ 正好控制所需的余项 $F_{ij}$，该节逐行估计给出
$$
 d^F_{ij}\le8R+2R^2,\qquad t\sum_{j\ne i}a_jd^F_{ij}\le20R+17R^2 .
$$
这些估计只用 $R\le1/79,\ m'\ge392000,\ m'R\ge4900$ 及第 3 节的权重公式，未用该文的式 (2)。共同负相关项可直接加上 $R^2$ 的逐对上界，因为 $|D_i v_i|\le b_i$ 逐格成立。于是[激活引理第 2 节](ACTIVATION_ZH.md)式 (3) 的左侧至多
$$
 48R+37R^2+4t R^2\sum z_j\le 48R+37R^2+4(8.01)(0.023)<(1-8R)^2.
$$
该引理右侧取 $\omega=1$ 时至少为 $(1-8R)^2$。一次匹配就实现全部所需修正。恢复原计数得到 $M=b'Q$，补零坐标的计数必为零。

## 3. 若 $A\ge\delta n$，先看低组的谱余量

此时 $A/\tau\ge4n$。只须实现低组二元计数 $B_i$，总数不超过 $n$，满足
$$
 \mathbb EB_i=p_i,\quad
 \Sigma=\operatorname{Cov}(B)=b\operatorname{diag}t-\beta tt^\top-hh^\top,
 \qquad h_i=H(t_i).                                               \tag{3}
$$
对角恰为 $p_i(1-p_i)$。高组合并为一个锚点时由预算补齐即得 $M=bQ$。锚点计数 $Z$ 有 $\mathbb EZ=(1+\sigma)A$ 和 $\mathbb E(Z)_2=(u+2\sigma)A(A-\tau)$，所以用实容量 $x_i/\tau$ 拆开即可。

删去零项后令
$$
 \lambda=1/\alpha,\quad a_i=t_i(g_i+\beta),\quad
 \rho_i=a_i/p_i,\quad W_{ij}=\lambda(p_i p_j-a_i a_j)\quad(i\ne j),
 \qquad g_i=g(t_i).
$$
$W_{ij}$ 即 (3) 的异项原始矩。由 (2) 有
$$
 p_i\le4.01/r,\quad |\rho_i|\le2.01/r,\quad
 |W_{ij}/(p_i p_j)-1|\le7/N .                                    \tag{4}
$$

**小总量。** 若 $P\le N/32$，用[两两独立上限](PAIR_CAP_ZH.md)按 $2p_i$ 激活，大小至多 $L=\lceil2P\rceil+1$。每个激活位置取公平符号，正号表示计数 1。给定激活集，对每对要求符号相关为 $W_{ij}/(p_i p_j)-1$。为每条边在单位区间分配长度为该绝对值的集合，遇到共同端点则要求集合互斥，按任意次序贪心分配。因 $2L(7/N)<1$，每一步都有余位。用同一个均匀数得到匹配，命中边用所需正负号完全相关，块间独立，其余各点独立。积分后精确恢复 (3)，且 $L<n$。此论证也适用于任一小总量子组。

以下 $P>N/32$。令 $c=\Sigma\mathbf1$，定义
$$
 \begin{gathered}
 C=T(1-T/n),\qquad V=\mathbf1^\top\Sigma\mathbf1=bC-H^2,\qquad
 \Xi=\sum t_i(g_i-H/T)^2,\qquad
 F=\big[\sum t_i g_i^2+H^2/A\big]/b,\\
 e_i=c_i/p_i-V/P,\qquad E_0=\sum p_i e_i^2,\qquad
 \bar\rho=\sum p_i\rho_i/P,\qquad E_1=\sum p_i(\rho_i-\bar\rho)^2 .
 \end{gathered}
$$
直接有 $V/C=\Xi+b(1-F)$。为得到相对余量，取 $f(t)=t(g(t)+\sigma)^2$ 在 $[0,\tau]$ 上的最大点 $l$。由 $\tau-3l+2\tau l+2l^2=0$ 有 $l\le0.3334\tau<\theta$。补回零坐标，利用精确因式分解
$$
 f(l)-f(t)=(u+2\sigma)^2\frac{(t-l)^2(\zeta-t)}{(1-2t)^2},
 \qquad \zeta=\frac{(\tau-l)^2}{l(1-2l)^2},
$$
右侧至少为 $0.332\tau(t-l)^2$。由低子集的整数方差界，全部 $d$ 个低目标取 $l$ 时 $b dl(1-dl/n)\ge[dl g(l)]^2$。等价地，$dl[g(l)+s]^2-ns^2\le b$ 对所有 $s$ 成立。代入 $s=\sigma$，注意 $bF=\sum f(t_i)-n\sigma^2$，得
$$
 0.332\tau\sum(t_i-l)^2\le b(1-F),\qquad
 \Xi\le\sum t_i(g_i-g(l))^2\le 3.02 b(1-F),\qquad
 \Xi\le0.752 V/C .                                                \tag{5}
$$
此外 $V>0$。否则由 (5) 有所有 $t_i=l$ 且 $V=0$。第 4 节中对等目标方差的下界将直接排除这种情形，那一段无需预设 $V>0$。

作为 $g_i$ 的函数，$\rho_i=(g_i+\beta)/(1-g_i)$，$c_i/p_i=[b(1-T/n)-H g_i]/(1-g_i)$。由导数界、$p_i=t_i(1-g_i)$ 和中心化使平方和减小，
$$
 E_1\le1.001\Xi,\qquad E_0\le1.001\max(1,H^2)\Xi,\quad
 \max|e_i|\le6,\qquad E_1+E_0/V<0.754 .                         \tag{6}
$$
第三个界用 $H\le\sqrt{2N}$，最后一个用 $V+H^2=bC,\ C\ge\delta N/32$。

## 4. 总方差小于 40000 时，保留整数约束的余量

本节设 $0\le V<40000$。首先 $H^2/C=b-V/C>0.736$。用 $H$ 在 $\theta$ 处的切线得 $H\le(u^2\theta/\kappa)(n-T)$。如果 $T/n\ge0.94$，则 $n\theta^2\le 8/0.94$，从而 $H^2/C\le8.01(0.06)/0.94^2<0.736$。所以 $T/n<0.94$。这又给出 $H^2/C>0.997$。若 $T\le0.16N$，则 $H\le2T/r$ 给出 $H^2/C\le4(0.16)/(1-0.32)<0.997$。因此
$$
 T>0.16N,\quad C>0.0096N,\quad V/C<0.00042,\quad H>9000,\quad
 \sqrt{E_1}<0.018 .                                               \tag{7}
$$
由 (5) 及 Cauchy，
$$
 H[g(l)+\sigma]\le H^2/C+H\sqrt{3.02 V/(CT)}<1.036 .
$$
由于 $g(l)+\sigma=(u+2\sigma)(\tau-l)/(1-2l)\ge\kappa(1-0.3334)\tau$，有 $H\tau<1.556$。

用同一总目标下的等量轮廓作比较。设 $\bar t=T/d,\ H_*=dH(\bar t),\ P_*=T-H_*,\ V_*=bC-H_*^2,\ D=V-V_*$。注意 $\bar t\le\theta$。由 (2)、(6) 中不含 $1/V$ 的界和上面的 $H\tau$ 估计，
$$
 \begin{aligned}
 P-P_*&=H_*-H\ge\kappa\sum_{i=1}^d(t_i-\bar t)^2,\\
 D&=(H_*+H)(P-P_*)\ge2H(P-P_*),\\
 E_0&\le1.001 H^2(1.0002)^2\tau\sum(t_i-\bar t)^2\le0.785 D.
 \end{aligned}                                                    \tag{8}
$$

记 $\phi(t)=\{t\}(1-\{t\})$。低子集的整数方差界给出 $V_*\ge\phi(P_*)$。在 $T$ 的左右距离 2 内，同样的不等式都能用。事实上 $H\le H_*\le2\theta(d\theta-T)$，所以 $d\theta-T>2$。在这段内，$P_*$ 对总目标的导数为 $\mu'(\bar t)\ge b$。取包围 $P_*$ 的相邻两个半整数，其对应总目标间的距离不超过 $1/b$，两端的 $V_*$ 都至少为 $1/4$。中间
$$
 \frac{d^2 V_*}{d T^2}\le -2H_* H''(\bar t)/d\le 4(1.0003)(4r)/d .
$$
线性插值误差上界取此数乘以区间长度平方的 $1/8$，故 $V_*\ge1/4-3/N$。这也排除了上一节的 $V=0$。由 $\phi$ 的 Lipschitz 性，最终有
$$
 V\ge\phi(P)+0.999 D,\qquad V\ge 1/4+D-3/N,\qquad E_0\le0.785D. \tag{9}
$$
特别是第一式中的误差随 $D$ 一起消失，适用于严格接触等号。

## 5. 例外标签先抽取

使用[例外组笔记](EXCEPTIONAL_ZH.md)的符号 $I,J,X,q^x,P_x,R_x,V',V_x$。若 $V\ge40000$，令例外集 $I$ 为空，仅有一个状态，$J$ 为所有正边际，$P_x=P,\ V_x=V$。若 $V<40000$，取
$$
 I=\{i: |e_i|>0.006\sqrt V\},\quad J=I^c,\quad
 E_I=\sum_I p_i e_i^2,\quad E_J=E_0-E_I .
$$
$J$ 在此处只含正边际。由 (9) 有 $m_I=\sum_Ip_i<22000$。用第 3 节的小总量构造抽出例外向量 $X$，$|X|\le44002$。记 $P_0=\sum_J p_i$，$D_p=\operatorname{diag}(p_I)$。$D_p^{-1}\Sigma_{II}-I_{\rm id}$ 的绝对行和至多 $4.01/r+7m_I/N<0.00006$。相似的对称矩阵也有相同的谱界，故 $\Sigma_{II}$ 正定。给定 $X=x$，取
$$
 q^x=p_J+\Sigma_{JI}\Sigma_{II}^{-1}(x-p_I),\quad
 P_x=\sum_J q_i^x,\quad R_x=|x|+P_x-P .
$$
利用 $(\Sigma_{II}D_p^{-1})^{-1}$ 的绝对列和至多 $1.001$ 和 (4)，得
$$
 |q_i^x/p_i-1|\le1.001(7/N)(44002+22000)<0.00005 .             \tag{10}
$$
回归给出 $\mathbb E R_X=0$ 且
$$
 W_*=\mathbb E R_X^2=c_I^\top\Sigma_{II}^{-1}c_I\le1.001 E_I .
$$
这里用 $c_i=p_i(e_i+V/P)$，$\sqrt V/(0.006 P)\le200/(0.006 P)$ 和上述谱界。空的例外集按零处理。

置 $V'=V-W_*$。由 (9)，$V'\ge0.214V$，且 $V'\ge1/4+0.214D-3/N$。若 $V'\ge1/4$，取 $V_x=V'$。其余情况有 $D<16/N,\ V'>0.2499$。此时
$$
 \mathbb E\max\{1/5,\phi(P_X)\}\le V'.                            \tag{11}
$$
为证此式，令 $f$ 为 $P$ 到最近整数的带符号距离。若 $|f|\le0.46$，用 $P_X=P+R_X-|X|$ 及周期性，左边至多 $0.46(0.54)+\sqrt{W_*}<0.2499$。若 $0.46<|f|\le1/2$，对任意实数 $v$ 有
$$
 \max\{1/5,\phi(P+v)\}\le\phi(P)+(\operatorname{sign} f-2f)v+0.1 v^2 .
$$
确实，$s^2+\phi(s)=\max_{j\in\mathbb Z}[(2j+1)s-j(j+1)]$。对 $f>0$ 每条直线与 $f+v+v^2/(2f)$ 作差，最大差为 $(2f-1)j(j+1)\le0$。负号时取反。由 $1/(2|f|)-1\le0.1$ 得所需方差项，右边全局最小值大于 $1/5$。取 $v=R_X$ 再用 $1.1 W_*\le0.999D$ 得 (11)。故在 (11) 内的随机量与 $1/4$ 间用同一比例插值可令 $\mathbb E V_X=V'$。

对每个状态用例外组笔记式 (6)、(7) 的四层舍入。以 $h_x$ 为其中的最大跨度参数，则 $h_x\ge1/5,\ h_x^2\ge V_x-1/4$。小方差情形：
$$
 h_x\ge0.17\sqrt V,\qquad E_J/h_x^2\le0.786 .                  \tag{12}
$$
第一步用 $h_x^2\ge\max(0.04,0.214V-1/4)$，其中 $V'<1/4$ 时第二项非正。第二步用 $E_J\le0.785D-E_I$ 和 $h_x^2\ge D-1.001E_I-3/N$，得到 $E_J\le0.785(h_x^2+3/N)$。当 $V'<1/4$ 时后一跨度不等式的右端亦非正。

两种方差下，所有层号均在 $P_x\pm(\sqrt{V_x}+1)$ 内。由 $P_0>N/32-22000$、(10)、$V\le T\le(1.001)P$，有 $V_x\le\max(V,1/4)\le1.002P_0$，从而 $|k/P_0-1|\le0.00005+\sqrt{1.002/P_0}+1/P_0<0.0002$。同时
$$
 |x|+k\le P+44002+0.00005(2N)+\sqrt{1.001(2N)}+1<n ,
$$
最后一步用 $n-P\ge\delta n\ge\delta N/2$。由该笔记式 (7) 可选配平系数 $c_{xk}$ 满足 $|c_{xk}|\le1.001P_0/h_x$。

## 6. 在条件边际中消去共同平移

对 $J$ 上的数组记 $\bar v=\sum_J p_i v_i/P_0,\ \widetilde v_i=v_i-\bar v$，本节 $\bar\rho$ 也只在 $J$ 上取平均。设 $\|v\|_p^2=\sum_J p_i v_i^2$。写
$$
 \mathcal T_x=P_x^2-P_x+V_x,\quad \mathcal T=\mathbb E\mathcal T_X,\quad
 \mathcal T w_i=\mathbb E[\mathcal T_X q_i^X/P_X],\qquad
 d_i=\sum_{j\in J,\ j\ne i}W_{ij}-\mathcal T w_i .
$$
关于例外组引入的条件边际，定义一个实随机量
$$
 L_X=a_I^\top\Sigma_{II}^{-1}(X-p_I).
$$
若 $I$ 为空，令其为零。由 (4)、前节的逆矩阵界，
$$
 |L_x|\le(2.01/r)\,1.001(44002+22000)<1.34,\quad
 \mathbb E L_X=0,\quad \sqrt{\mathbb E L_X^2}
 \le(2.01/r)\sqrt{22000(1.001)}<0.0031 .
$$
由于 $\Sigma_{ij}/p_i=-(1-\lambda)p_j-\lambda\rho_i a_j$ 对跨组标签成立，中心化后只有 $L_X$ 的贡献：
$$
 q_i^x/p_i-P_x/P_0=-\lambda\widetilde\rho_i L_x .
$$
于是有两条精确式
$$
 \begin{aligned}
 d_i/p_i&=\widetilde e_i+
   \lambda\widetilde\rho_i\,\mathbb E[(R_X+V_X/P_X)L_X],\\
 \frac{\mathcal T}{p_i}\left(\frac{q_i^x}{P_x}-w_i\right)
  &=-\lambda\widetilde\rho_i\left[
       \frac{\mathcal T}{P_x} L_x-\mathbb E[(P_X-1+V_X/P_X)L_X]\right].
 \end{aligned}                                                     \tag{13}
$$
第一式先从全体异项行和扣掉 $\mathbb E[|X|q_i^X]$ 和 $\mathcal T w_i$，得
$e_i+V/P-\mathbb E[(R_X+V_X/P_X)q_i^X/p_i]$，再用 $\sum_J d_i=0$。第二式同样以行和为零消掉常数。依据这些恒等式，回归误差只需乘 $\|\widetilde\rho\|_p$，无需再付出 $\sqrt{P_0}$ 的因子。

在小方差情形，第一行的期望绝对值至多
$0.0031\sqrt V+1.34 V/(0.99995P_0)<0.0032\sqrt V$，用 Cauchy 和 $\mathbb E V_X=V'\le V$。第二行的方括号绝对值至多 $1.35P_0$，因为 $\mathcal T/(P_x P_0)<1.001$，期望中可减去常数 $P_0-1$，再用 (10)。

现在照例外组笔记式 (4)、(5) 配平每一层。设
$$
 y_i=P_0p_i(1-\bar\rho\rho_i),\quad z_i=P_0p_i\widetilde\rho_i,\quad
 Y=\sum_J y_i,\quad \omega_i=y_i/Y,\qquad
 u_i=\frac{\mathcal T(q_i^x/P_x-w_i)+c_{xk} d_i}{\lambda y_i}.
$$
由 (4)，$P_0 p_i/(\lambda y_i)<1.0001,\ \max\omega_i<10^{-11}$。小方差时由 (12)、(13)，
$$
 |u_i|\le1.0001\left[\frac{1.001}{h_x}|\widetilde e_i|
                                      +1.37|\widetilde\rho_i|\right].
$$
有 $|\bar e|\le\sqrt{m_I E_I}/P_0\le\sqrt{22000 V}/P_0$，因为 $\sum p_i e_i=0$。故 $\|u\|_\infty<0.038$，且
$$
 \|u\|_p\le1.0001[1.001\sqrt{0.786}+1.37(0.018)]<0.915 .
$$
当 $V\ge40000$，直接有 $u_i=c_{xk}p_i e_i/(\lambda y_i)$，此时 $h_x^2\ge V-1/4$，由 (6) 得 $\|u\|_\infty<0.031,\ \|u\|_p^2+E_1<0.76$。合起来两种情形都有
$$
 \|u\|_\infty<0.038,\qquad \|u\|_p^2+E_1<0.84 .                 \tag{14}
$$

## 7. 给每个整数层一个联合律

层内线性方程为
$$
 (1-2\omega_i)v_i+\sum_j\omega_j v_j=u_i .
$$
算子在权重 $\omega$ 下自伴且下界为 $1-2\max\omega_i$，故可逆。由 $\sum\omega_i u_i=0$ 得 $\sum\omega_i v_i=\sum\omega_i^2 v_i$。因此
$$
 \|v\|_\infty\le\frac{\|u\|_\infty}{1-3\max\omega_i}<0.039,\qquad
 \|v\|_p^2+E_1<0.842.                                          \tag{15}
$$
后一式用 $\max(y_i/p_i)/\min(y_i/p_i)\le[1+(2.01/r)^2]/[1-(2.01/r)^2]$ 换算范数。

略去共同正倍数，待分解边权是
$$
 b_i b_j(1-\langle s_i,s_j\rangle),\quad
 b_i=y_i(1+v_i),\quad
 s_i=\frac{(z_i/y_i,v_i)}{1+v_i}.
$$
由 (4)、(15)，
$$
 R_{\rm c}^2=\sum_{\ell=1}^2\max_i s_{i\ell}^2<0.0018,\qquad
 \frac{k\max b_i}{\sum b_i}<4.2/r,\qquad
 \frac{k\sum b_i\|s_i\|^2}{\sum b_i}
 \le\frac{1.001}{0.961}\left(E_1+\|v\|_p^2\right)<0.878 .         \tag{16}
$$
具体地，$\max\omega_i\le4.02/(rP_0)<(2.01/r)^2$。故 $|\sum\omega_i v_i|=|\sum\omega_i^2 v_i|\le0.039\max\omega_i$，给出 $\sum b_i=Y(1+\sum\omega_i v_i)\ge P_0^2[1-3(2.01/r)^2]$。另有 $|z_i/y_i|\le|\widetilde\rho_i|/[1-(2.01/r)^2]$，平方和分子将 $1/(1+v_i)$ 以 $1/0.961$ 控制，再用 $k/P_0<1.0002$ 即可。

[固定大小分解判据](ENERGY_CLIQUE_ZH.md)取 $l_0=500,\ R^2=0.0018$，代入有 $D<1,\ v<1,\ \Omega<1.055$。将所有权重除以 $\max b_i$；两个最大绝对值的和至多 $2+2\Omega kR^2<k$，因为 $k>100$。所以该判据式 (2) 左右移项再除以总权重后，只需
$$
 1.055(0.878)+(500+1)(4.2/r)\le0.947332<1 .
$$
于是每个正质量状态与层上都有所需子集分解。由[例外组笔记第 3 节](EXCEPTIONAL_ZH.md)的配平恒等式，按给定的层概率和例外组概率组合起来，给出同一个合法二元律，满足全部 (3)。第 3 节的锚点与高组拆分得上界，原稿分支见证给下界，证明 (1)。

## 8. 复核与剩余问题

[重算脚本](audit_effective.py)按有理数检查以上各组常数，包括从 $T/n<0.94$ 到 $T>0.16N$ 所需的第二次估计。另按原始矩计算 848 个条件行与 2,512 个状态项，直接求逆核对 (13)。完整重算还包括四层舍入、分组、秩一余量、带权上限、激活及双候选的检查。这些是算术检查及回归测试。证明所需的矩存在性、对所有目标的一致界和分支拼接仍靠上述数学论证。

由[相邻层的代数比较](TWO_MASS_ALL_BUDGETS_ZH.md)第 5 节，对 $R_n=n-1+\max_{2\le p\le n-1,\ p\in\mathbb Z}\{p+\sqrt{(n-1)p(n-p)}\}$，只要 $\lceil R_n\rceil\ge10^{15}$，起点即为 $\lceil R_n\rceil$。例如 $n\ge 2\cdot10^{10}$ 时取 $p=\lfloor n/2\rfloor$ 已满足该条件。

本结论尚未覆盖 $d<10^{15}$ 的全部行。每一行仍含无穷多预算。
