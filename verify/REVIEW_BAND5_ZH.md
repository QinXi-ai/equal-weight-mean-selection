# 第五档的补零费用与水位检验

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)  
> 以[共同中心及替代参数](REVIEW_CENTERED_ZH.md)和[余组中心校勘](REVIEW_SHIFT_CENTER_ZH.md)为准。

研究 $125\le d\le215$ 的剩余整数对。记 $r=d^{1/3},\ N=r^2,\ \alpha=1/r,\ z=N/n,\ b=nE(d,n),\ \beta=b/n,\ \eta=1-b,\ u=1-\beta,\ \kappa=u-2\eta$。以下假设存在一个极值反例，使用[极值交换](ANCHOR_SHIFT_ZH.md)及[等量轮廓](REVIEW_LAYERS_ZH.md)第 3 节的记号。通过水位、唯一高标签和小方差检查的区域，还须证明例外组抽样和余组构造才能进入有限表。

## 1. 区域和初步常数

从 [原缺口表](remaining_v4.csv) 减去 [第 20 版](finite_bridge_complete_20.csv) 后，核对记录有 183 格，均在 $5\le r\le6,\ .787\le z\le.856$。程序按整数立方比较边界。

采用[第六档第 2 节](REVIEW_BAND6_ZH.md)的分支和导数估计，改用 $[a,h]=[1/6,1/5],\ [x,z_+]=[.787,.856],\ [l,j]=[.60,.72]$，逐盒核对 $25l>3,\ jz_+<1,\ 2jh<1$。另由正单纯形方案得到 $E_0=r\eta\le(n-1)/N\le1/x-a^2$。两者取小，得到
$$
 \begin{gathered}
 E_*\le1.7063078018,\qquad E_0\le1.2267031234,\qquad
 \eta\le.2360155147,\qquad \theta=\eta/u\le.2443831954,\\
 2(1-\theta)^2\ge1.141913511,\qquad
 \sigma_*=\eta/(1-2\theta)\le.4616588393,\qquad J\ge.2498686397.
 \end{gathered}
$$
还有 $\beta+\sigma_*^2<b^2,\ 3b>1+\sigma_*,\ (\eta+\sigma_*)^2<4b^2J$。由[固定总数几何](UNIVERSAL_GEOMETRY_ZH.md)第 13.1 和 13.2 节，可用二元拆分及单方向失败条件。此处 $H>1$ 就足够保证等量插值需要的整数层。确实 $\bar t=T/d\le\theta<1/4$ 时，
$$
 d\theta-P_*=\frac{1-(2-u)\bar t}{u\bar t}H_*>\tfrac32,\qquad H_*\ge H>1.
$$
所以 $k=\lfloor P_*+1/2\rfloor$ 满足 $k+1\le d\theta$。

## 2. 每一个补零位都有费用

设存在 $j+1$ 个高标签。极值支持至多 $d+1$ 点，故低组补至 $d$ 个标签时有至少 $j$ 个零。在 $t_i/T$ 概率下写 $X=\eta-g_i,\ D=\eta+\sigma,\ m=\eta-G,\ x_*=\eta-g(T/d),\ q=x_*(D-m)/(D-x_*)$。由于 $X=\kappa t_i/(1-2t_i)$，得到
$$
 \mathbb E\frac1X\le\frac1{x_*}-\frac{j}{\kappa T}.
$$
展开 $\mathbb E[(D-X)(X-q)^2/X]\ge0$ 时，倒数矩的系数为 $Dq^2$。保留这一项，与原等量轮廓的第二矩上界比较，得到
$$
             bF\le\lambda U'-\frac{j(\eta+\sigma)q^2}{\kappa}.             \tag{1}
$$
这里 $T'=dq/(\kappa+2q),\ t'=T'/N,\ \chi'=1-zt',\ g'=g(T'/d),\ U'=T'(g')^2/\chi',\ \sigma'=T'g'/(n-T'),\ \lambda=\sigma/\sigma'$。所有轮廓变量仍用补至 $d$ 位的定义。

在一个有理盒内，$\alpha\in[a,h],\ z\in[x,z_+],\ t'\in[l,v]$。以 $E_-,E_+$ 夹 $E_0$，以 $s_-,s_+$ 夹 $r\sigma$，其他量也以下标 $-,+$ 表示外包。由 $E_0\ge u l$，可取
$$
 u_-\le\frac{1-z_+h^2}{1-a l z_+h^2},\qquad
 \tau_-\le\frac{a(E_-+s_-)}{1-xa^2 b_-+2a s_-}.
$$
记两个单方向失败给出的上界为 $b-bF<\delta$，$B_-=b_- -\delta>0$，$U'\le\min(U'_+,b)$，并取
$$
 L\le\max\{B_-/b_-,B_-/U'_+\},\qquad
 \epsilon=\frac{a^3(E_-+s_-)\kappa_- l^2}{(1-2al)^2}.
$$
由 $q=\kappa\alpha t'/(1-2\alpha t')$，式 (1) 给出 $j\epsilon<\min(b_-,U'_+)-B_-$。同时
$$
             1-\lambda\le1-L-j\epsilon/b_+.                          \tag{2}
$$
事实上，用 $U'\le b$ 得 $\lambda\ge1-\delta/b+j\epsilon/b$。若 $U'_+\le b_-$，还可用 $\lambda\ge (B_-+j\epsilon)/U'_+$。两者即得 (2)。

对 $t=T/N$，按等量轮廓式 (2) 取同一个向上舍入的系数
$$
 L_0\ge\frac{\sqrt{(1-lx)/l}(1-2al)}{u_-+2a s_-},\qquad
 t_+\ge v+(1-L)L_0 .
$$
于是 $t\le t_+-j\epsilon L_0/b_+$。若每个非最大标签至多 $c$ 且 $j/r\le D_h$，最大标签 $A_*$ 满足
$$
 \frac{n-A_*}N\le t_++hD_h\left(c-\frac{\epsilon L_0}{h^2 b_+}\right)_+ .       \tag{3}
$$
在上式中减去的量可向下舍入。仅用式 (1) 收紧整数 $j$ 会丢失 (3) 中的改进。

## 3. 支持数、最大标签和低组的核

继续使用[第六档第 3 节](REVIEW_BAND6_ZH.md)的两条整数上界。再以 Jensen 得到 $G\le g(T/(d-j))$。若 $G\ge G_-$ 且 $2hE_+<1-z_+h^2 b_+$，则
$$
 \frac{T}{d-j}\le t_0=\frac{hE_+-G_-}{1-z_+h^2b_+-2G_-},\qquad
 \frac jr\le\frac{(1-al/t_0)_+}{a^2}.
$$
对这个弱上界可取下整。若已知 $j=0$，全部非最大标签都至多 $\tau$。否则用式 (3) 代替[极值交换](ANCHOR_SHIFT_ZH.md)第 2 节中的 $t_2$。设 $1/A_*\le I$，当前最大尾标签 $w\le c$。若 $w\ge e$，式 (2) 中的左边至少为
$$
 e\left[2b_-\left(1-\frac{I}{1+eI}\right)-\kappa_+ c\right]
$$
（只在方括号为正时使用），右边至多
$$
 h E_++\sqrt{b_+\left(\frac{I}{1+eI}-xa^2\right)_+
                    \left(1-\frac{4b_- e}{1+eI}\right)_+}.
$$
因此可以二分收紧 $c$，直到 $c<\tau_-$，得到唯一高标签 $A_*=n-T$。

在低组再用精确恒等式
$$
 \sum_{i=1}^d \frac{(t_i-\bar t)^2}{1-2t_i}
   =\frac{(H_*-H)(1-2\bar t)^2}{\kappa}
   \le L_*=\frac{t_+}{a^2}\frac{(1-2al)^2}{\kappa_-}
    \left(\frac{hE_+-(1-z_+h^2 b_+)al}{1-2al}-G_-\right)_+ .
$$
它来自 $t g(t)$ 在 $\bar t$ 的切线差，并且 $H_*-H=T(g(\bar t)-G)$。所以普通方差至多 $h^3L_*$。保留最大尾标签对应的单项，用 $\bar t\le t_+h=:v_+$ 得到
$$
       w\le v_+-L_*+\sqrt{L_*(1-2v_++L_*)}.
$$
该根对 $v_+<1/2$ 和 $L_*\ge0$ 均不减。随后使用[额外费用](REVIEW_AFFINE_ZH.md)和比例二分求 $S,g_f$。低标签上 $g_i\le\eta$，逐叶核验 $-hE_+g_f\le xa^2 b_-$，即可保证所有低标签间 $\beta+g_i g_j\ge0$。

[主入口](review_band5.py)调用[轮廓检验](review_band7.py)中的第五档选项和[交换检验](review_band6_anchor.py)。[全域水位记录](review_band5_probe14.log)共 12,904 个叶盒，排除 2,622 个，最大深度 24，体积 $23/5000$。向外取整得到
$$
 \begin{gathered}
 T/N\ge.5,\quad C/N\ge.138757,\quad U\ge.385934,\quad H/r\ge.277620,
 \quad b\ge.763984,\quad\kappa\ge.498906,\\
 \tau\le.345159,\quad\sigma\le.337394,\quad\Delta N\le.566098,\quad
 S\le.726265,\quad g_f\ge-.113647,\quad w\le.285131 .
 \end{gathered}
$$
交叉非负是逐叶结论，不能把来自不同叶的最差端点重新混合来推导。改用第 21 版的 178 个剩余整数对时，仍在以上矩形内。

## 4. 小方差的二次修正

改用[小方差推导](REVIEW_LAYERS_ZH.md)第 5 至 7 节的字母。取 $D=V-V_{\rm eq},\ B=V-1/4+\Delta,\ \Delta N\le.566098$，$d,d_*$ 分别表示 $P,P_*$ 到最近半整数的距离，本节的 $d$ 只用于这个距离。取 $k_0=.208,\ q_0=1/(4k_0)-1$。$D=0$ 时无需回归损失，以下设 $D>0$。设 $H\ge H_-$， $\Delta\le\delta$。从原来的 $P_*=P-D/(H+H_*)$ 及等量插值得
$$
 \begin{aligned}
 V&\ge1/4-4\Delta d_*(1-d_*)+D\\
  &\ge1/4-4\delta d(1-d)+(1-2\delta/H_-)D.
 \end{aligned}                                                        \tag{4}
$$
确实 $d_*(1-d_*)$ 恰是原相邻插值系数，而 $w(1-w)$ 在 $[0,1/2]$ 上是 1-Lipschitz。设 $s_0$ 为 $P$ 到最近整数的带符号差。若 $|s_0|\le2k_0$，对 $d\in[1/2-2k_0,1/2]$ 只需在两端核验
$$
 1/4-k_0-q_0(1/2-d)^2-4\delta d(1-d)\ge0 ,
$$
因为导数为 $(1-2d)(q_0-4\delta)$。若 $|s_0|\ge2k_0$，令 $p=P-\lfloor P\rfloor,\ t=D/(H+H_*)$，则 $p\ge2k_0$。用 $\phi(P_*)=\max_j(P_*-j)(1-P_*+j)$ 中的 $j=\lfloor P\rfloor$，即使 $P_*$ 越过了整数，仍有
$$
 V\ge\phi(P)-(1-2p)t-t^2+D
   \ge\phi(P)+\left(1-\frac{1-4k_0}{2H_-}-\frac{B_1}{4H_-^2}\right)D
$$
其中 $D\le B\le B_1$。因而每盒的充分条件为
$$
 \frac WD\le 4 k_0\max\left\{1-\frac1{2H_-},
    \min\left(1-\frac{2\delta}{H_-},
              1-\frac{1-4k_0}{2H_-}-\frac{B_1}{4H_-^2}\right)\right\}.       \tag{5}
$$
最大值中的第一项是旧的共同下界。结合原第 5.2 节的二次上包得 $\mathbb E\max(k_0,\phi(P_X))\le V'=V-W$。取 $f_0=.18$ 并要求 $|\sigma_X|\le.63$ 时，$f_0+(1/4-f_0)\sigma_X^2\le k_0$。

保留[小方差推导](REVIEW_LAYERS_ZH.md)第 6.1 节的带符号损失上界及第 6.2 节的两种总质量估计。第 7 节的前缀检验要求逐次剥离，下面的同一中心极大划分无需此项。由 $aU+Y_i\le(1+a)S U$ 且 $0\le S\le1$，还有
$$
 \frac{Y_i}{U}\le S,\qquad
 \frac{E_c}{UB}\le\frac{E}{UB}\le(1+a)S\frac QB,\qquad Q=H(H_*-H).
$$
后一式来自 $\sum t_i(Y_i+Q/T)^2/(aU+Y_i)\le Q$。以 $a\le(\sqrt{1+E_0^2/(U z)}-1)/2$ 及 $Q/B\le1/2$ 得 $y\le.625$。名义切点 $.179$，名义衰减率 $.25$。实际切点 $c$ 和衰减率 $f$ 在 $y=0,.625$ 两端满足
$$
        c(1-fy)\ge .179(1-y/4),\qquad c^2(1-fy)\ge .179^2(1-y/4).
$$
$(c,f)=(.185,.29)$ 满足两式。总质量界只需第二式。第 7 档第 4 节关于实际缺陷上包与区域缺陷上包取交的论证仍然适用。

[无前缀程序](review_band45_noprefix.py)从水位重算的[默认后端记录](review_band45_noprefix2.log)与[标准库记录](review_band45_noprefixF2.log)均有 1,031 叶，排除 161 叶，最大深度 26，体积 $1449/40000$。有 $T_0\ge1.914821,\ M/T\le.863579$。当 $V'<1/4,\ D>0$ 时，$W/D\le.770784$，对各自叶盒的式 (5) 右边之比至多 $.998731$。最大损失和最小目标未必取自同一盒。损失结论要求例外组有给定的二元矩。[旧 174 叶记录](review_band5_small1.log)只用于追溯原计算。

## 5. 从有符号位移同时限制例外组和余组

以下是[余组程序](review_band5_signed.py)新增的充分条件。写 $\mu=\sum_I t_i/U,\ w_i=t_i/U,\ w=T/U,\ T_0=T-\mu U$，$s=\sum_I t_iY_i/T_0$，$Z_i=Y_i+s$，$yB=E_c/U,\ z_JB=(E-E_c)/U$。设剥离切点 $c_* \in[c,C]$，于是 $i\in I$ 时 $|Z_i|\ge c$，$i\in J$ 时 $|Z_i|\le C$。直接展开有
$$
 \begin{gathered}
 \sum_I w_i Z_i=ws,\qquad \sum_I w_i Z_i^2=J_2=yB+ws^2,\\
 \sum_J w_i Z_i=0,\qquad \sum_J w_i Z_i^2=z_JB.
 \end{gathered}
$$
若 $\nu=\sum_{I:Z_i<0}w_i$，则
$$
        2 c\nu\le\sum_I w_i |Z_i|-ws\le\sqrt{\mu J_2}-ws .               \tag{6}
$$

令 $A\ge a,\ a_0\le a,\ K=A+S-(1-S)a_0$，其中 $S$ 是 $(\eta-g_i)/(\eta+\sigma)$ 的上界。对正质量有 $0<A+Y_i/U\le K$。由 $q=Q/T,\ aU-q=H(\eta-g(T/d))>0$，切线估计给出
$$
 \sum_i\frac{t_i(Y_i+q)^2}{AU+Y_i}\le Q,\quad
 \sum_i\frac{t_i}{AU+Y_i}\le\frac{T}{AU-q}.
$$
后一式由前式展开而得。再次展开并令 $D=A-s/U$，得到
$$
 \sum_i \frac{w_i Z_i^2}{D+Z_i/U}
 \le Q+\frac{(Ts-Q)^2}{TAU-Q}.                                          \tag{7}
$$
右边关于 $Q$ 递增，导数为 $[T(AU-s)/(TAU-Q)]^2$。可将 $Q$ 替换为 $\bar D/(1+\sqrt{1+\bar D/H_+^2})$，这里 $\bar D$ 上包 $H_*^2-H^2$。若换后分母下界非正，就只使用 (6)。$D$ 是余组以 $w_i$ 为权的分母均值，故 $0<D\le K$。

式 (7) 左边的余组贡献至少为 $z_J B/\min(K,D+C/U)$，例外组贡献至少为 $J_2/K$。若 $D>c/U$，还有改进
$$
 \sum_I \frac{w_i Z_i^2}{D+Z_i/U}\ge
 \frac{J_2}{K}+\frac{c^2}{D^2-c^2/U^2}
 \left[\mu D(1-D/K)+\frac{J_2}{KU^2}-\frac{ws}{U}\right]_+.             \tag{8}
$$
证明使用恒等式
$$
 \frac{v^2}{D+v/U}=
 \frac{c^2(D-v/U)}{D^2-c^2/U^2}
 +\frac{D^2(v^2-c^2)}{(D^2-c^2/U^2)(D+v/U)}.
$$
最后一项非负，可将其分母的 $D+v/U$ 换成 $K$，求和并合用原来的 $J_2/K$ 即得 (8)。在一个小区间上以两个端点的较小值下包 $D(1-D/K)$。

将 $|s|\le U_+\sqrt{\mu_+y_+B_1/(T_-(T_- - U_+\mu_+))}$ 的对称区间分成若干份。每份由 (6) 至 (8) 求出 $\nu,z_J$ 上界。若某次检验要求 $\nu\ge\nu_0$，仅保留上界至少为 $\nu_0$ 的份。将这些份的并集外包为 $[s_-,s_+]$，还可利用
$$
 \begin{aligned}
 C_1&=\sum_I w_i g_i=\mu G-(w-\mu)s/H,\\
 C_2&=\sum_I w_i g_i^2=\mu G^2-2G(w-\mu)s/H+
                              [yB-(w-\mu)s^2]/H^2 .
 \end{aligned}
$$
由此收紧[第六档第 7 节](REVIEW_BAND6_ZH.md)的 $|C_1|, C_2$，以及在 $g_i\in[l,h]$ 上的端点分配总量 $(C_1-\mu l)/(h-l)$。所有改进都与原来独立有效的界取交。用 [逐项程序](review_band5_signed_checks.py)从未缩放的低标签重新计算各个矩，第一后端验证 712 组轮廓，30,712 个标签，1,424 个有理区间。位移为正的有 259 组，位移为负的有 453 组。样本核对不替代整片证书。

标准库分数复算得到相同的四项计数及两类位移数量。

## 6. 每个例外状态分别选择振幅

沿用[第六档](REVIEW_BAND6_ZH.md)第 7 至 9 节与[仿射层](REVIEW_AFFINE_ZH.md)第 4 节。只在原单位斜率判据通过时使用本节。令 $p_0=1-G_0\ge p,\ P_0=p_0T_0,\ \delta_X=(P_X-P_0)/T_0,\ a_X=1+\min(\delta_X,\delta_X/4)/p_0,\ t=1/P_0$。写 $\lambda=D'/D,\ W=G'_X$，则
$$
  \frac{H m_X}{D}=\lambda(1+W)+\frac{p_0+\delta_X}{DT_0}.
$$
设 $q_{\min}\le a_X,\ L\le\mathbb E a_X\le1,\ b_2\ge\mathbb E[f^2m_X^2/(D^2a_X)]$，$\bar\Lambda$ 为原来的统一振幅，$b_1$ 为原来的逐点上界，故 $h=f b_1 q_{\min}\ge f|m_X|/D$，且 $h\le\bar\Lambda q_{\min}$。这里最后一个 $h$ 界利用程序中 $b_1$ 的定义，单用 $b_1\ge |m_X|/(Da_X)$ 不够。

取 $1\le\Lambda_*\le\bar\Lambda$，令
$$
   \Lambda_X=\max(\Lambda_*,f|m_X|/(D a_X)),\qquad
   c_X=\frac{f m_X}{D\Lambda_X},\qquad A=a_X+t(k-P_X).
$$
用 $k\ell=J T_0D\Lambda_X A/f$。对固定 $X$，原来的两种整数律都满足 $\mathbb E[AJ\mid X]=c_X$，因此第一个条件矩不变。下端律的第二矩仍是 $tV'\mathbb E[m_X/(Da_X)]$。对上端律逐个状态选择
$$
      a_X\sigma_X+t f(1-\sigma_X^2)=c_X,\qquad |\sigma_X|\le1.
$$
设 $v\ge\|W\|_2,\ D_\delta\ge\|\delta_X\|_2$，$P_b\le T_0$。保留原来的斜率检验量
$$
 J_0=\lambda_{\min}\left(1-\frac{vD_\delta}{p q_{\min}}\right)
       -\frac{\bar\Lambda\sqrt{U_+T_-\chi_+}}{pP_bq_{\min}}\ge0 .
$$
由 $\mathbb E(1/a_X)\ge1,\ |\mathbb E(W/a_X)|\le vD_\delta/(p q_{\min})$ 以及 $\Lambda_X\le\bar\Lambda$，
$$
        \mathbb E[\Lambda_X\sigma_X]\ge f J_0/H .
$$
将[仿射层式 (3)](REVIEW_AFFINE_ZH.md)乘以 $\Lambda_X$ 后取平均，得到第二矩的下界
$$
   \Lambda_*L-\frac{b_2}{\Lambda_*}+\frac{V'J_0}{P_0 H}.
$$
令 $V'_-\le V'$，$P_{0,+}\ge P_0,\ H_+\ge H$，并取 $B_\star\ge |B_0|/D$。在原二次根中把 $B_\star$ 换成 $B_\star-V'_-J_0/(P_{0,+}H_+)$，再与 1 取大即可选择 $\Lambda_*$。其中 $V'_-\!=[B_0^{\rm box}(1-y_1)+1/4-\Delta]/(1+d_b)$，$B_0^{\rm box}$ 表示剥离盒中 $B$ 的下端。两种整数律以同一比例混合实现两个矩。因为 $\Lambda_X\ge1$，原符号均值和整数半径的上界继续有效。

令 $l=k/T_0,\ d=s_d/P_b,\ \widehat A(l)=\min(l/p,1+(l-p+3d)/(4p))$。有逐层估计
$$
   \Lambda_X A\le\max\left\{
       \max(\Lambda_*,h)\widehat A(l),\
       \frac{h l}{\max(pq_{\min},l-d)}\right\}.                         \tag{9}
$$
事实上 $\delta_X\ge0$ 时 $a_X\ge1$，第一项足够。否则 $A=l/p_0,\ a_X=(p_0+\delta_X)/p_0$，且 $p_0+\delta_X\ge\max(p q_{\min},l-d)$，得到第二项。用式 (9) 除以 $l$，或平方后除以 $l$，只需核对端点以及 $p+d,\ p q_{\min}+d$ 两个分界。前一项是非负仿射函数，其平方除以 $l$ 凸。后一项的平方除以 $l$ 在分界右侧正比于 $l/(l-d)^2$，单调递减。由此只需把原程序中的 $A$ 上包换成式 (9) 右侧除以 $\bar\Lambda$。

[主入口](review_band5_state.py)与[逐原子核验](review_band5_state_checks.py)使用上述公式。默认后端和标准库后端各验证 428 对状态，其中 247 对有正的 $J_0$。两种整数律共 13,673 个有理原子，有 9,973 个原子的上包严格改善。

## 7. 唯一高标签只需要非负整数计数

若已证明唯一高标签，令其目标为 $A_h=n-T$。取低组之外全部剩余的计数
$$
       K_h=n-|X|-k=A_h+H-R_X-(k-P_X).
$$
若 $A_h\in[A_-,A_+],\ |R_X|/A_h\le\epsilon_A,\ |k-P_X|\le s_d,\ H\ge H_-$，则
$$
 \epsilon_A+\max\left\{\frac{s_d-H_- -1}{A_-},\frac{s_d-H_- -1}{A_+}\right\}<1
          \quad\Longrightarrow\quad K_h>-1.
$$
因 $K_h$ 是整数，已有 $K_h\ge0$。各低标签计数非负，自动有 $K_h\le n$。误差坐标之和恒为零，所以低组的误差二阶矩确定全部其余条目。这里无须再将高标签总数拆分到多个标签，原[实容量条件](RANGE_COST_ZH.md)不再使用。该改动只由[单高标签入口](review_band5_single.py)启用。

## 8. 余组中的符号和坐标极值

使用[偏移层](SHIFTED_LAYERS_ZH.md)式 (15) 至 (17)，令 $x_i=t_i/T_0,\ o\ge\max x_i,\ v_i=H(G_0-g_i)/f$。此节中的 $Z_i$ 是式 (15) 的未知量除以 $f$，$\mathbb E_x$ 表示按 $x_i$ 取平均。记 $U_v\ge\max|v_i|,\ V_v\ge\mathbb E_x v_i^2$，则
$$
 (1-2x_i)Z_i+\bar Z=v_i,\qquad \bar Z=\mathbb E_x Z,\quad
 0\le\bar Z=\frac{\mathbb E_x[v_i/(1-2x_i)]}{1+\mathbb E_x[1/(1-2x_i)]}
 \le Z_+=\min\left\{\frac{o\sqrt{V_v}}{2(1-2o)},\
              \frac{f_+V_v}{P_b H_-\kappa_-(1-2o)^2}\right\}.              \tag{10}
$$
$v_i$ 随 $x_i$ 递增，均值为零，故分子非负。第一条上界用 $\mathbb E_x(v_i)_+\le\sqrt{V_v}/2$。第二条上界用 $v_i\mapsto x_i$ 的导数至多 $f_+/(P_b H_-\kappa_-)$ 和 $x_i\mapsto1/(1-2x_i)$ 的导数至多 $2/(1-2o)^2$，将分子写作两份独立拷贝差的乘积期望的一半。

在一个计数比例段 $l=k/T_0\in[l_-,l_+]$ 中记 $L_0=\Lambda_X A/l,\ M_0=f/(D H)$，取 $L\ge L_0,\ L_2\ge\sqrt{l} L_0,\ M\ge M_0$。无状态变化时 $\Lambda_X$ 统一取 $\bar\Lambda$。记 $w_i=J L_0 Z_i+M_0(v_i-Z_i)$，令 $r_i=(w_i-\bar w)/(1+2\bar w)$。展开得
$$
 r_i=\frac{(J L_0-2M_0 x_i)v_i-2(J L_0-M_0)(1-x_i)\bar Z}
            {(1-2x_i)(1+2(J L_0-M_0)\bar Z)} .
$$
写 $b_z=2(L+M)Z_+,\ d_z=(1-2o)(1-b_z)$。当 $d_z>0$ 时，
$$
 \begin{aligned}
 \delta_z&=\frac{2o M U_v+b_z}{d_z},\qquad P_z=\frac{L U_v}{d_z},\\
 |r_i|&\le P_z+\delta_z,\qquad
 (-Jr_i)_+\le P_z(-v_i)_+/U_v+\delta_z,\\
 (k-1)\mathbb E_x r_i^2&\le\left(1-\frac1{k_+}\right)
      \left(\frac{L_2+2oM\sqrt{l_+}}{d_z}\right)^2T_0\mathbb E_x v_i^2.
 \end{aligned}                                                         \tag{11}
$$
最后一项来自 $\|Z\|_{2,x}\le\|v\|_{2,x}/(1-2o)$ 及 $Z_i-v_i=2x_iZ_i-\bar Z$。投影到常数的正交补后，第二项只需 $2o\|Z\|_{2,x}$。其中 $T_0\mathbb E_x v_i^2=U z_J B/f^2$。

在[线性边权](LINEAR_CLIQUE_ZH.md)中写 $X_i=kx_i,\ X\ge\max X_i,\ R\ge\max|r_i|,\ Z_i^{\rm e}=r_i/[1-X_i+(1-2X_i)r_i]$。取 $Y=(-v_i)_+/U_v$。若 $v_i\le0$ 且 $Y\in[l,h]$，则
$$
 X_i\le X(l)=\min\left\{X,l_+\frac{u(l)}{\kappa_-+2u(l)}\right\},
 \qquad u(l)=(\eta_+-G_{0,-}-l U_v f_-/H_+)_+ .
$$
于是 $(-Jr_i)_+$ 至多 $\min(R,\delta_z+P_z h)$。程序对 $[0,1]$ 等分六段，分别把 $X(l)$ 和这个上界代入 $Z_i^{\rm e}$ 的相应端点。若 $v_i>0$，仅需按 $X$ 和 $\min(R,\delta_z)$ 另算一次。$J=-1$ 时还可用
$$
   \rho_i\le\max\left\{X\frac{1+2\delta_z}{1+\delta_z},\
                  X(0)\frac{1+2R}{1+R}\right\}.
$$
当 $J=1,\ \delta_z<R$ 时，$Z_i^{\rm e}$ 分母在 $[-R,-\delta_z)$ 上不小于 $1-X(0)+(1-2X(0))r$，在整个区间上不小于 $1-X+(1-2X)r$。取连接前者在 $-R$ 的值和后者在 $-\delta_z$ 的值的直线 $a+br$。它在 $[-R,-\delta_z]$ 上不超过前者，在 $[-\delta_z,R]$ 上不超过后者。若 $b>0$，用[第六档第 12 节](REVIEW_BAND6_ZH.md)的 Hermite 上包，取
$$
              E_Z\le\frac{E a}{(a-bR)(a+bE/((k_+-1)R))}.
$$
最后，若 $Z_i^{\rm e}\in[-u,v]$，式 (57) 的第一项和中心项可用任意平移。记 $c=a_0+B_0/T_b^{5/4}$，$w=\max(u,v)$。最小化 $c\max_i|Z_i^{\rm e}-t|^2+5t^2$ 的区间上包时，取 $t$ 指向绝对值较大的端点且 $|t|=\min(|u-v|/2,cw/(c+5))$，这是在零与中点之间作二次配方。对两种符号分别检验，必须同时通过。

[程序](review_band5_weight.py)与[原始边权重算](review_band5_weight_checks.py)使用上述公式。默认后端及标准库后端均核对 462 个轮廓、924 个符号、69,552 个坐标和 462 个仿射分母。

## 9. 对同一份抽样律作单侧估计

沿用[固定条件加权均值](REVIEW_NO_DUMMY_ZH.md)的潜变量。记 $p_i=t_i(1-g_i)$，$\ell\le g_i\le g$，$z_i=(g_i-\ell)/(g-\ell)$，$c_i=h(1-z_i)+z_i$，其中 $0<h\le1$。每个潜状态的条件边际 $r_i$ 已满足 $\sum c_i r_i=\sum c_i p_i$。用[单侧带权上限](WEIGHTED_CAP_ZH.md)的两两独立抽样得到
$$
    h\Delta_l+\Delta_u<2,\quad
    \Delta_l=\sum(1-z_i)(X_i-p_i)\ge-L,\qquad
    \Delta_u=\sum z_i(X_i-p_i)\ge-U_1,
$$
其中 $L\ge\sum(1-z_i)p_i,\ U_1\ge\sum z_i p_i$ 按[仿射层第 3.1 节](REVIEW_AFFINE_ZH.md)外包。给定回归行 $r+s g_i$，写 $x=r+s\ell,\ y=r+sg,\ q=\max(0,x/h,y)$。直接有
$$
   x\Delta_l+y\Delta_u\le 2 q+(hq-x)L+(q-y)U_1.                 \tag{12}
$$
反向界只要把 $x,y$ 同时变号再用 (12)。两次计算、所有回归行、矩形的所有角点均使用同一份抽样律。这里只在固定条件加权均值的检验已通过时使用单侧改进。未通过时回退到原有构造。带虚号的潜状态不能直接沿用 (12)。

对[联合回归矩形](REVIEW_BAND6_ZH.md)第 6 节的四行，分别记 $-W_-\le W\le W_+$，$-\epsilon_-\le\delta_X=-(\beta Q+G_0W)\le\epsilon_+$，$\beta Q-\sigma W\le\epsilon_A$。于是 $a_X\ge 1-\epsilon_-/p$，$P_X/T_0\in[p-\epsilon_-,1-G_{0,-}+\epsilon_+]$。第 7 节的 $K_h$ 只需要 $R_X/A_h\le\epsilon_A$，故这一行仅用上界。第 6 节的逐点估计改用
$$
     |\lambda(1+W)|\le 1+\max(W_+,W_--2),\qquad 0\le\lambda\le1 .
$$
选择倾斜参数时的评分只影响搜索顺序。必须整份保留所选参数下的各行估计。[单侧程序](review_band5_cap.py)保留各回归行绝对值，[方向程序](review_band5_direction.py)进一步区分正负向。

## 10. 在每个负例外质量区间过滤位移

沿用第 5 节。由所有正例外满足 $Z_i\ge c$，
$$
   (\mu c-ws)_+\le\sum_{i\in I:Z_i<0} w_i(c-Z_i).
$$
用 Cauchy，再将平方和扩大至 $I$ 得到
$$
 (\mu c-ws)_+^2\le\nu(J_2-2cws+\mu c^2),\qquad
 (\mu c+ws)_+^2\le(\mu-\nu)(J_2+2cws+\mu c^2).                 \tag{13}
$$
后一式用 $-Z_i$ 代入前一式。每个有理位移段 $[l,h]$ 给出 $\nu$ 上下界，只保留与当前负例外质量区间相交的段。分母上界为零且分子下界也为零时不给新约束。合并保留的段后，由 $G_0=G+s/H$ 收紧 $G_0$ 的上下界。另设 $p_*\le T/U-\mu\le P_*$，$u_-\le U/b\le u_+$，$u_-\ge1/2$，则[第六档第 7 节](REVIEW_BAND6_ZH.md)交叉项中的
$$
   (2U/b-1)G(C_1-\mu G)=-(2U/b-1)(T/U-\mu)s/T
   \le
   \begin{cases}
     -(2u_--1)p_* l/T_+,& l\ge0,\\
     -(2u_+-1)P_* l/T_-,& l<0.
   \end{cases}
$$
同时将 $yB-US^2/T_0=yB-(T/U-\mu)s^2$ 用 $y_1 B_1-p_*\max(0,l,-h)^2$ 上包。这些改进在[有符号程序](review_band5_signed2.py)中与原上界取交。

第一套核对和标准库分数复算均覆盖 11,296 个原子、56,480 个线性式、1,424 个位移区间及 4,272 个交叉项。其中 188 个原子的带权偏差小于 $-2$。方向核对及分数复算在 192 个有理轮廓的 11,007 个原子上，从未缩放的回归方程重新计算四个量。上述逐项样本仅检验新增不等式。

## 11. 符号受限时的振幅与能量

第 6 节中若 $\Lambda_X>\Lambda_*$，则 $c_X=a_X\operatorname{sign}(m_X)$。下端律的符号均值为 $c_X/a_X$，上端律取根 $\sigma_X=\operatorname{sign}(m_X)$。两端律均可只用符号 $J=\operatorname{sign}(m_X)$。于是 $J=-1$ 的层在 $\Lambda_X>\Lambda_*$ 时必有 $m_X<0$，由 $p_0+\delta_X>0$ 得
$$
    |H m_X/D|\le (W_--1)_+,\qquad
    \Lambda_X\le \Lambda_-=
       \min\left\{\bar\Lambda,\max\left(\Lambda_*,
       \frac{f(W_--1)_+}{H_- q_{\min}}\right)\right\}.
$$
最后一式也包含 $\Lambda_X=\Lambda_*$。将 $\Lambda_-\widehat A(l)$ 与原上包取小即可，两项各自的上确界分别在端点和分界核对。

对 $J=1$，由第 8 节的定义，
$$
    w_i=(L_0-2M_0x_i)Z_i+M_0\bar Z,\quad
    d_+=(1-2o)(1-2MZ_+),\quad L_-=(q_{\min}-s_d/(pP_b))_+/l_+ .
$$
因 $\Lambda_X\ge1$，有 $L_0\ge L_-$，零斜率时也成立。当 $d_+>0$ 时，将 $w$ 正交投影到常数的正交补，有
$$
 \begin{aligned}
 |r_i|&\le \frac{\max(L,2Mo)U_v+2\max(L,M)Z_+}{d_+},\\
 (-r_i)_+&\le \frac{L(-v_i)_++(2Mo-L_-)_+U_v+2LZ_+}{d_+},\\
 (k-1)\mathbb E_x r_i^2&\le
   \left(1-\frac1{k_+}\right)
   \frac{\max(L_2,2Mo\sqrt{l_+})^2}{d_+^2}T_0\mathbb E_x v_i^2.
 \end{aligned}
$$
前两式用第 8 节的 $r_i$ 展开式，末式另用 $\|Z\|_{2,x}\le\|v\|_{2,x}/(1-2o)$。[分符号程序](review_band5_sign.py)对每个符号保留自己的能量、半径、坐标极值和边权估计，两边都通过时才使用。有理核对及标准库复算各验证 69,552 个正向坐标、924 个正向范数和 22,910 个负向振幅。在 947 个强制符号的样本中，729 个强制取负号。

第 23 版核对给出第五档剩余 104 格。单独的局部探针即使全部通过，也不进入整数覆盖。

## 12. 零均值余组的尖锐倒数矩

使用第 5 节的字母，设 $Z_i\le C$ 在余组上成立，取真实最大值 $C>0$。记 $w_0=T_0/U$，按 $w_i/w_0$ 取平均。于是 $\mathbb EZ=0,\ v=\mathbb EZ^2=z_JB/w_0$。若最大值为零，全组都为零。其余情况用 $C-Z$ 加权，条件均值为 $-v/C$。由 $D+Z/U>0$ 和 Jensen，
$$
      D-\frac v{UC}>0,\qquad
      \mathbb E\frac{C-Z}{D+Z/U}\ge \frac C{D-v/(UC)}.
$$
将分子写成 $C+UD-U(D+Z/U)$，再用 $Z^2/(D+Z/U)=UZ-U^2D+U^2D^2/(D+Z/U)$，得到
$$
   \sum_J\frac{w_i Z_i^2}{D+Z_i/U}
      \ge\frac{z_J B}{(D+C/U)(1-z_J B/(T_0 D C))}.
$$
若 $Z$ 只有两个值且较大者为 $C$，上式等号成立。令 $L$ 上包左边，$u\ge D+C/U,\ v_+\ge T_0DC$，有
$$
      z_J B\le\frac{L u v_+}{v_++Lu}.                                 \tag{14}
$$
右边对三项均不减。取 $u=\min(K,D_++C_+/U_-)$，其中 $C_+$ 可用切点上界。用 (7) 的右边减去 (8) 的左边下包即可给出 $L$。

[程序](review_band5_moment.py)及[逐样本核对](review_band5_moment_checks.py)在默认后端和标准库复算均重算 13,685 个坐标、2,086 个区间，343 个二点分布全部取等号。另行重放第 5 节的 712 个轮廓。

## 13. 整数参数下的等量方差

给定 $R\le d^{1/3}\le S,\ x\le d^{2/3}/n\le z$，先枚举 $R^3\le d\le S^3,\ (xn)^3\le d^2\le(zn)^3$ 的全部整数对。在所用范围内 $R x>1$，故 $1\le n<d$ 已涵盖全部可能。每一对用[相邻分支公式](TWO_MASS_ALL_BUDGETS_ZH.md)下包 $b=nE(d,n)$。记 $D_p=d-2p+1$，按根号向上、商向下舍入取
$$
  b_0\le\max\left(1-\frac{n-1}d,\ \max_{2\le p\le\min(n,\lfloor d/2\rfloor)}
    \frac{p(2n(d-p)-D_p)-\sqrt{pD_p(4n(d-p)(n-p)+pD_p)}}
          {2 n d(p-1)}\right).
$$
设 $q=T/n=1-\chi,\ c=n/d,\ u_0=1-b_0/n,\ \eta_0=1-b_0$。$H_*=T[\eta-u T/d]/(1-2T/d)$ 对 $b$ 递减，且 $H_*\ge H>0$，所以
$$
 V_{\rm eq}\ge
 \frac{b_0 n q(1-q)(1-2cq)^2-n^2 q^2(\eta_0-u_0 c q)^2}{(1-2cq)^2}.
$$
在 $[0,1]$ 上对 $\chi$ 等分 384 段，每段用四阶 Bernstein 基展开分子和分母，逐一验证分母系数为正。分式由相应的系数比作凸组合。对相交网格和全部整数对取最小值，再与原下界取大，得到 $V_{\rm eq}\ge v\ge v_0=1/4-\Delta$。这一枚举仅针对 $d,n$，各标签质量仍是实数。

对每个 $\chi$ 区间再用 $C=n\chi(1-\chi)$、$G^2=U\chi/(n(1-\chi))$、$\sigma^2=U(1-\chi)/(n\chi)$ 收紧相应的几何量。由 $U=b-V/C$ 反馈至 $H^2=UC$。设 $H^2\le h_2$，$B_0\le B\le B_1$，$B_1>0$。若 $v>v_0+B_1$ 即排除。否则令 $\lambda=1-(v-v_0)/B_1$。对 $B>0$，
$$
  \frac Q B=
  \frac{(V-V_{\rm eq})/B}
       {1+\sqrt{1+[(V-V_{\rm eq})/B]\,B/H^2}}
       \le \frac{\lambda}{1+\sqrt{1+\lambda B_0/h_2}}.           \tag{15}
$$
这里 $Q=H(H_*-H)$，且 $(V-V_{\rm eq})/B\le\lambda$。分式对这一比值递增。$B=0$ 时 $Q=0$，取比值为零即可。程序在每个 $\chi$ 区间与原 $Q/B$ 分段相交，同时用 (15) 收紧 $a$ 的上界。

[程序](review_band5_integer.py)及[独立核对](review_band5_integer_checks.py)在默认后端与标准库复算均核对了 54 个整数对、2,066 个相邻分支、1,296 个多项式值和 1,296 个几何区间。所用判据包括原二次式根的大小比较、原分子分母的直接计算及 (15) 的有理平方比较。[合表脚本](review_joint_cover.py)还会核对日志中列出的整数对恰好覆盖整个矩形。

第 25 版核对的第五档缺口为 91 格。

## 14. 小计数层上利用正坐标的质量下界

按第 8 节，$v_i=H(G_0-g_i)/f$，$\sum_J t_i v_i^2=U z_J B/f^2\le E_v$。对 $v_i>0$ 令
$$
 A(v)=(1-b_+-G_{0,+}+f_-v/H_+)_+ .
$$
由 $\eta-g_i=\kappa t_i/(1-2t_i)\ge A(v_i)$，有
$$
 \frac{v_i^2 A(v_i)}{\kappa_++2A(v_i)}\le t_i v_i^2\le E_v .
$$
左边在 $v\ge0$ 上递增或保持不变。从 $[0,U_v]$ 二分八次，当且仅当左端表达式严格超过 $E_v$ 时缩小上端，得 $(v_i)_+\le u_+$。和式 (11) 同样展开得到
$$
    (Jr_i)_+\le \min(R,\delta_z+P_z u_+/U_v).
$$
若 $U_v=0$，直接取 $r_i=0$。另一侧仍用 $R$。

对任一符号，已知 $-u\le r_i\le v$，$u,v<1/2$，$\mathbb E_x r=0$ 且 $x_i\le o$。记 $A=1-2u,\ B=1+2v$，取 $\sqrt{AB}$ 的正有理下包 $c$，若该下包小于 $A$ 则取 $c=A$。令
$$
 Y_i=x_i(1+2r_i+c),\quad Z_i=x_i(1+2r_i-c).
$$
于是
$$
 Y_iY_j-Z_iZ_j=4c\,x_i x_j(1+r_i+r_j),\qquad
 \sum_iY_i=1+c,\quad \max_i Y_i\le o(B+c).
$$
设 $M=\lfloor(1+c)/(o(B+c))\rfloor-1$ 和 $q=\max\{(c-A)/(c+A),(B-c)/(B+c)\}$，则 $|Z_i|\le qY_i$。若 $3\le k\le K$，只要
$$
          2M\ge3K+1,\qquad q^2(KM-K-1)\le M-K-1,                       \tag{16}
$$
就满足[两个乘积之差的团分解](CLIQUE_ZH.md)第 1 节。两式都在最大计数处最严格。这里允许两种符号分别取 $c,M,q$，但两种均须通过。$k=2$ 直接取非负边权即可。

[程序](review_band5_clique.py)先检验 $u=v=R$，失败时再用正坐标上界检验两种符号。默认核对与标准库复算各验证 2,772 条边、69,552 个坐标，594 层满足充分条件。另有 1,706 组范围通过，其中 658 组由非对称估计新增。

## 15. 整数分支对初始几何和回归的限制

对第 13 节每对整数，令 $b_+=\min(1,b_0+10^{-8})$ 并向上舍入。由[全预算两质量公式](TWO_MASS_ALL_BUDGETS_ZH.md)第 1 节，验证
$$
 b_+\ge\max\{n/(2n-1),1-(n-1)/d\},\quad
 [p(2n(d-p)-D_p)-2nd(p-1)b_+]_+^2
 \le pD_p[4n(d-p)(n-p)+pD_p]
$$
即可确认 $b\le b_+$。$10^{-8}$ 是尝试的余量，每个分支都要独立核验。对所有整数对及其上下包取极值，得到 $b,\beta=b/n,\kappa=2b-1-\beta$ 的初值。

第一次检查 $P$ 前先用 $T=n(1-\chi),\ C=n\chi(1-\chi),\ U=b-V/C,\ H^2=CU$ 和第 13 节的等量方差下界更新几何量。由 $H\eta=U(a+\chi)$ 及 $y\le(1+a)S/2$ 得
$$
 a_-\gets\max\left(a_-,2y_0/S-1,(1-b_+)\sqrt{C_-/U_+}-\chi_+\right),\qquad
 q=\min(\chi_+,\max(\chi_-,a_-)).
$$
对 $a_-\ge0$，函数 $(a_-+\chi)^2/\chi$ 在 $q$ 处最小，于是
$$
       T\ge U_-\frac{(a_-+q)^2}{\eta_+^2q},\qquad
       H\ge U_-\frac{a_-+\chi_-}{\eta_+}.
$$
对[第六档第 6 节](REVIEW_BAND6_ZH.md)的联合回归矩形，将传入的 $m,c,e$ 均乘以 $\min(1,U_+/b_-)$。这是因为回归中的三项真实矩均是归一化矩 $\mu,C_1,C_2$ 乘以 $U/b$。该步保留原有分母与正性检验。

[程序](review_band5_exact.py)、默认核对及分数复算分别验证 1,296 组几何和 192 组回归轮廓的 11,007 个原子。

## 16. 在每个有符号区间选取一个公用回归损失

沿用第 5 节，$V=B+1/4-\Delta,\ L=V-yB,\ s=s_I/T_0,\ \mu=M/U$。由[Schur 补公式](REVIEW_LAYERS_ZH.md)第 1 节，$V'=L/d_0$，其中
$$
   d_0-1=\frac{2s}{b}+\frac{\mu UL}{bTT_0}
           +\frac{s^2}{bU}-\frac{yB}{bC}.                              \tag{17}
$$
对第 10 节保留的位移 $s\in[l,h]$，以 $b_h=b_-$（$h\ge0$）或 $b_h=b_+$（$h<0$）取
$$
 d=\min\left\{d_{\rm old},
 \left[
 \frac{2h}{b_h}+
 \frac{\mu_+U_+(1/4-\Delta+B_1(1-y_0))}
 {b_- T_-(T_- -\mu_+ U_+)}
 +\frac{\max(l^2,h^2)}{b_- U_-}-\frac{y_0B_0}{b_+ C_+}
 \right]_+\right\}.
$$
这里 $T_->\mu_+ U_+$，$d_{\rm old}$ 是原先的非负公用上界。若没有划分位移，先用第 5 节对称区间。选取 $d$ 后有 $d_0\le1+d$，且整个盒所选参数的上下界都能用同一 $d$。真实 $d_0-1$ 可以为负。按实际 $y,B$ 选取
$$
 f^2=\max\left\{f_0^2,\frac{B(1-y)-\Delta-d/4}{1+d}\right\}.
$$
因此 $f>f_0$ 时 $V'\ge1/4+f^2$，其余情况仍须核验小方差判据。两种情况都有
$$
 \max(V-V',V-1/4-f^2)\le\frac{yB+Vd}{1+d}.
$$
这给出了有符号损失下的支撑半径估计。[程序](review_band5_penalty.py)、默认核对及分数复算分别从原始 Schur 补验证 2,375 组，其中 1,145 组位移为负，906 组可取 $d=0$。

第 28 版核对的第五档缺口为 75 格。以上抽样核对与最低段诊断均不计入整数证书。该诊断仍有计数下界、边权范围及精度检查未通过。第五次四维计算与第三次的区域重合，运行至 4,000 叶后为释放计算资源而停止，无整片结论。

## 17. 不使用最小正质量的单坐标约束

记 $Z_i=Y_i+s$ 如第 5 节。将 (7) 用于真实 $a$，但仍用分母上包 $A$ 的 (8) 下包例外组费用 $I_-$。设 $a_-\le a,\ Q\le Q_+$ 且 $T_- U_-a_->Q_+$。对 $s\in[l,h]$，取 $p\le Ts\le q$ 并记
$$
 L=Q_++\frac{\max\{(p-Q_+)^2,(q-Q_+)^2\}}{T_-U_-a_- -Q_+}-I_- .
$$
由 (7) 对 $Q$ 的单调性和 $\sum_I t_i Z_i^2/(aU+Y_i)\ge I_-$，$L$ 上包 $\sum_J t_i Z_i^2/(aU+Y_i)$。若 $L<0$ 就排除。否则对任一余组正质量，用 $aU+Y_i=H\kappa t_i/(1-2t_i)$ 得
$$
 \frac{Z_i^2}{H\kappa+2(aU-s+Z_i)}
       =\frac{t_i Z_i^2}{aU+Y_i}\le L.
$$
设 $K=H_+\kappa_++2(U_+A-l)$。若 $K\le0$ 就排除，因为 $aU-s$ 是余组上 $aU+Y_i$ 的加权均值。于是
$$
             |Z_i|\le L+\sqrt{L(L+K)} .                                \tag{18}
$$
分母下界不为正时保留旧切点。将右端与旧切点取小后也能在 (14) 中使用。对第 10 节保留的每段取上包，再除以 $f_-$，得到第 8、11 节可共用的 $U_v$。

[单坐标程序](review_band5_endpoint.py)和[直接重算](review_band5_endpoint_checks.py)分别在默认后端和标准库后端验证 46,142 个坐标和 2,848 个区间。该组人为放宽切点的 1,424 个区间有改善，原切点下无新增。对第 29 版尚余的第五档 71 格，不能据此直接扣减。

在原最低段诊断的七组参数上，若把 $\chi$ 等分为 48 段，加入单坐标约束与未加入均排除 292 盒并通过其余 44 盒。新约束在 113 个位移区间中有 4 个收紧切点，没有改变这批盒的通过数。[诊断程序](review_band5_screen.py)复用向外舍入的水位常数，仅用于比较。它不调用体积检验，输出不能计入证书。

## 18. 同一整数对上的振幅和等量方差

对第 15 节的整数分支区间，先在每对 $(d,n)$ 上求 $n(1-b)^2$ 的上下包，再跨整数对取两端为 $\lambda_-,\lambda_+$。由 $H\eta=U(a+\chi)$ 和 $C=n\chi(1-\chi)$，
$$
 F_{\lambda_-/U_+}(\chi)\le a\le F_{\lambda_+/U_-}(\chi),\qquad
 F_w(p)=\sqrt{wp(1-p)}-p .
$$
$F_w$ 凹，下界在区间两端取得，上界在 $p_*=(1-1/\sqrt{1+w})/2$ 截到区间后取得。若 $p_*$ 在内部，最大值为 $(\sqrt{1+w}-1)/2$。可用 $p<1/2$ 和 $w(1-2p)^2\ge4p(1-p)$ 判定 $p\le p_*$。该约束同时用于初始区间和几何反馈中的每个小段。

对第 13 节的四次分式，再把 $b_0$ 换成第 15 节的上界 $b_+$。若在 $\chi\in[l,h]$ 上有
$$
       1-b_+\ge(1-b_+/n)(n/d)(1-l),
$$
则 $H_*(b_+)\ge0$，所以用 Bernstein 系数比的最大值上包 $V_{\rm eq}$。若符号检查不通过，则仅用 $b_+ n \max_{[l,h]}p(1-p)$。这样得到 $V_{\rm eq}\le v^+$。当 $B_0>0$，有
$$
 \lambda=\left[1-\frac{(v^+-v_0)_+}{B_0}\right]_+,\qquad
 \frac QB\ge\frac{\lambda}{1+\sqrt{1+\lambda B_1/H_-^2}}.              \tag{19}
$$
因为 $(V-V_{\rm eq})/B\ge\lambda$，仍用式 (15) 中的单调性即可。$B_0=0$ 时保留零下界。

[程序](review_band5_jointgeom.py)、核对及标准库复算各验证 1,080 组参数和 5,940 个平方比较。其中 1,054 组改进振幅上界，925 组的 (19) 为正。以第 17 节同一组最低段参数为例，以下全部为使用同一批舍入常数的诊断。

| $\chi$ 等分数 | 方法 | 排除 | 通过 | 剩余 |
|---|---|---:|---:|---:|
| 10 | 第 16 节 | 54 | 8 | 8 |
| 10 | 第 18 节 | 55 | 9 | 6 |
| 16 | 第 16 节 | 91 | 21 | 0 |
| 16 | 第 18 节 | 93 | 19 | 0 |

第 30 版第五档缺口为 69 格。

## 19. 对余组大小为一和二的层直接构造

对 [偏移层](SHIFTED_LAYERS_ZH.md) 式 (15) 至 (17)，只要能保证 $k\ge1$，就可将小计数层与 $k\ge3$ 的层分开。按第 8 节定义，设 $L\ge\Lambda_X A/l,\ l=k/T_0$，$M\ge f/(D H)$，$D=1-\beta-2G_0$。记 $P\le T_0\le T_+$ 和 $D_-\le D$。

若 $k=1$，第 $i$ 行和除以 $t_iDT_0$ 恰为
$$
     1-\frac{\eta-g_i}{D T_0}+J\frac{\Lambda_X A}{l}v_i.
$$
这是将原始行和 $D_i$ 与改变量 $t_iT_0 H(G_0-g_i)(\ell-1/H)$ 相加的结果。若 $\gamma\ge\max_i(\eta-g_i)$，只需 $\gamma/(D_-P)+L U_v\le1$。此时以各行和除以所有行和之和作为取单点的概率。异项二阶矩均为零，正好满足因子 $k(k-1)$。

若 $k=2$，边权本身归一化后即为选取无序对的概率。由第 8 节
$$
 w_i=\frac{(J L_0-2 M_0 x_i)v_i-(J L_0-M_0)\bar Z}{1-2x_i},\quad
 0\le\bar Z\le z_+=\frac{oU_v}{2(1-2o)} .
$$
当 $J=-1$，分子中的末项非负。当 $J=1$，末项下包为 $-Lz_+$。因此
$$
 2\max\left\{(L+2oM)U_v,\ \max(L,2oM)U_v+Lz_+\right\}\le 1-2o
$$
足以保证 $1+w_i+w_j\ge0$。两种小层的行边际都保持 $k$ 倍行和除以总行和，故原式 (17) 的混合条件不变。

每种小层均把 $l$ 限入 $[k/T_+,k/P]$ 与原区间的交集，按第 6 节的分界点找 $L$ 的上界。其余层令 $k\ge3,\ l\ge3/T_+$，继续原检验。若原下界无法保证 $k\ge1$，仍须细分。[小层入口](review_band5_tiny.py)单独启用此改动。第六档第五片未使用此改动。

[原始行和核对](review_band5_tiny_checks.py)在默认后端及分数复算分别重建 7,310 条行和与 63,500 条边。436 个单点层、318 个双点层符合上述充分条件。

第 19 节诊断和第 18 节诊断在 70 盒中均有六盒未通过。本节改进在这组诊断中未增加通过数。

## 20. 回归矩形的三顶点检验

对第 9 节的同一份抽样律，约束为 $\Delta_l\ge-L,\ \Delta_u\ge-U_1,\ h\Delta_l+\Delta_u\le2$。在 $(\Delta_l+\Delta_u,\ell\Delta_l+g\Delta_u)$ 坐标下，其所在三角形有三个顶点
$$
 \left(-L-U_1,-\ell L-gU_1\right),\quad
 \left(\frac{2+U_1}{h}-U_1,\ell\frac{2+U_1}{h}-gU_1\right),\quad
 \left(2+hL-L,g(2+hL)-\ell L\right).
$$
对任一回归系数矩形 $[l,r]\times[u,v]$，在给定顶点 $(x,y)$ 上取
$$
          \max(lx,rx)+\max(uy,vy).
$$
对三个顶点取大，与对四个矩形角点分别用 (12) 后取大相同。负向使用系数矩形整体取负。可先用每个 $h$ 的七个方向评分，再按原来同分时的次序逐个验证对应抽样律，选第一个验证通过的 $h$。候选评分不保证其抽样律可行，必须实际检查。

[三顶点程序](review_band5_plan.py)及[核对](review_band5_plan_checks.py)在默认后端和分数后端各检查 2,100 个有向矩形、2,196 个倾斜系数及 1,500 组可行性筛选。同一批 70 盒的每个结果都和角点检验相同。共 32 次请求、256 个候选，三顶点入口检验了 77 个候选的抽样律。本次运行耗时 4.41 秒，原入口 3.80 秒，两次未控制其他任务负载，不能据此断言提速。

第七次四维计算触发了原方差上界 $e/(1-\beta m-e)$ 的负分母断言。第 15 节用 $U/b$ 缩放回归矩形后，回归可逆性不再自动保证这个未缩放分母的正性。[抽样律入口](review_axis_latent.py)在分母不正时退出该候选，留给后续检验或细分。第七次计算不计入覆盖。第 21 节的证书没有使用第 15 节的缩放。

## 21. 第五档第一片整区间证书

取 $23/4\le r\le47/8,\ .7951\le z\le.8230$，使用第 1 至 13 节。第 5 节中将位移划为八段。对 $B,y,x,\chi$ 四维同时剖分，$x$ 是实际例外质量与质量上界的比。各叶检查均使用有理数并对根号向外舍入。通过叶与排除叶的体积之和等于初始四维盒体积。

[完整日志](review_band5_axis_grid6.log)中，水位为 2,298 叶、排除 190 叶、最大深度 13、体积 $279/1351250$。整数筛选逐一考虑矩形内 19 对整数。四维验证 7,833 叶，排除 2,130 叶，最大深度 21，向上舍入精度比为 $.999999$，体积
$$
 \frac{4670279640463238870329918832306443}{4132812500000000000000000000000000}.
$$

| 基准 | 验证前 | 覆盖 | 余数 |
|---|---:|---:|---:|
| 第 25 版有限表 | 91 | 10 | 81 |
| 第 32 版有限表 | 68 | 9 | 59 |
| 第 16 版全部来源合表 | 21 | 3 | 18 |

第一片覆盖表按第 25 版保存 9 个闭区间，复算已有文件时可以把输出文件参数换为短横线。对第 16 版全部来源，净增为 $(192,41),(193,41),(199,42)$。其他路线此后独立覆盖其中部分格时，合并只能按并集计数。

## 22. 第二片覆盖全部较高维数缺口

对 $5.89\le r\le5.97,\ .8055\le z\le.8086$ 使用第 1 至 16、18、20 节，位移等分八段。第 17、19 节的可选判据均未使用。此矩形只有 $(205,43),(211,44),(212,44)$ 三对整数。

[完整日志](review_band5_axis_grid9.log)中水位有 276 叶，排除 21 叶，深度 10，体积 $4/283575$。轴验证 1,597 叶，排除 345 叶，深度 17，向上舍入精度比 $.999996$，体积
$$
      \frac{9853973241045565271923262260267905879}{10841281250000000000000000000000000000}.
$$
按第 25 版，两片共证 13 格，第二份合表压成 12 段。按第 34 版共证 12 格。按全部来源第 16 版共证 6 格，余 15 格，均有 $d\le187$。旧宽区间计算至 27,500 叶后停止，未计入覆盖。

## 23. 第三片将第五档剩余维数压到 162

取 $5.5\le r\le5.75,\ .8146\le z\le.8229$，仍按第 22 节的路线，矩形中有九对整数。

[第三片日志](review_band5_axis_grid8.log)中水位共 1,151 叶，排除 66 叶，深度 12，体积 $83/632500$。轴共 9,157 叶，排除 2,484 叶，深度 23，向上舍入精度比 $.999996$，体积
$$
 \frac{693697393899805250114272615993701777}{605000000000000000000000000000000000}.
$$
按第 25 版三片合计覆盖 91 格中的 22 格，覆盖表压成 21 段。按第 37 版为 68 格中的 20 格。按全部来源第 16 版共证 21 格中的 12 格，新增 $(167,37),(168,37),(174,38),(180,39),(186,40),(187,40)$，余九格。

第十次计算在对称回归路径触发元组长度断言。原抽样律返回七项，带符号的方向抽样律返回十项。[轴检验](review_band6_slope.py)已将未触发的八项分支改为七项，取 $E_+=E$ 及 $W_{\rm core}=W_-=W$，保留十项分支原来的单边值。该失败日志不计入覆盖。

## 24. 第四片与对称回退核对

沿用第 22 节的方法，在 $5.31\le r\le5.46,\ .8244\le z\le.8304$ 检验 $(150,34),(155,35),(156,35),(162,36)$。回退使用第 23 节末尾的对称上界。[检查脚本](review_band6_score_checks.py)直接调用原七项抽样律和有向十项抽样律，检查扩展后三个方向的值，并拒绝两个无效格式。默认后端和分数后端各检验 189 组。

[第四片](review_band5_axis_grid11.log)的水位共 1,136 叶，排除 37 叶，深度 12，体积 $1/16107$。四维检验共 12,370 叶，排除 3,486 叶，深度 25，向上舍入精度比 $.999994$，体积
$$
 \frac{618728244402351313352926213969752831}{543906250000000000000000000000000000}.
$$
[四片合表](review_band5_joint4.csv)按第 25 版有限表共覆盖 26 格、25 段。按第 42 版有限表为 68 格中的 24 格。按全部来源第 16 版为 21 格中的 16 格。对全部来源第 18 版增加三格，余 $(127,30),(132,31),(138,32),(144,33)$。

## 25. 第五档清零

[固定整数对方法](REVIEW_BAND4_ZH.md)把水位中的相邻分支、预算、唯一高标签的质量同时夹紧。对上述四对分别重算水位、小方差和四维轴检验。固定对合表还包括 $(150,34),(156,35)$ 两次独立验证，与第四片重叠。

并集核对按第 18 版计，原先七格全部通过，$125\le d\le215$ 的八个分段均无剩余。第十二次宽区间以精度比约 $1.02743$ 失败，第十三次三对整数的联合试算在三个目标均已有固定对证书后，于 10,500 叶停止。两次均未计入覆盖。

四片统一使用第 4 节的新小方差估计，固定轴内部也已换用相同的无前缀入口。详见[同一中心证明与依赖清单](REVIEW_CENTERED_ZH.md)。
