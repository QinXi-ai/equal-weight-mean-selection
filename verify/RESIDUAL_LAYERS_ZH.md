# 剥离质量与余组能量的联合估计

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**工作定理。** 对任意实质量和任意欧氏几何，含换支等号，原稿式 (110)、(111) 的分支包络满足
$$
 \boxed{d\ge 30^3=27000,\quad n\ge1\quad\Longrightarrow\quad C(d,n)=E(d,n)}. \tag{1}
$$
因此正单纯形起点公式适用于 $n\ge1356$。本文给出[偏移两点舍入](SHIFTED_LAYERS_ZH.md)的加强。关键是用剥离后的实际离差约束余组能量。这样可以同时限制回归放大量与固定大小子集的极差。

下面保留前文各随机变量的定义，给出所有改变的常数与推导。所有小数均为有理数。参数由[二维区间检验](guard_local_mass.py)与[三维区间检验](guard_residual.py)核对。证明使用的连续目标约化、双方向判据与混合构造分别见[阈值矩](THRESHOLD_LIFT_ZH.md)、[正负各一个方向](TWO_CONTRASTS_ZH.md)及[前文](SHIFTED_LAYERS_ZH.md)第 5 至 7 节。

## 1. 临界轮廓的必需条件

记 $r=d^{1/3}, N=r^2$。预算 1 直接成立，$2\le n<10$ 用[显式起点](EXPLICIT_ONSET_ZH.md)，$10\le n<1.5N$ 用[水位起点](WATER_ONSET_ZH.md)。后一充分条件除以 $d$ 的右侧至多
$a^{3/2}/2+3a/(2r)+(12/5)\sqrt a/N+9/d<1$，其中 $a=1.5$。以下 $n\ge1.5N$。置
$$
 \alpha=1/r,\quad z=N/n,\quad b=nE(d,n),\quad \eta=1-b,\quad
 \beta=b/n,\quad u=1-\beta,\quad \theta=\eta/u,\quad\kappa=u-2\eta,\quad
 g(t)=\frac{\eta-ut}{1-2t},\qquad h(t)=t g(t).
$$
对 $a=.63,.68,.73,.78,.82$，上层 $p=\lfloor aN\rfloor$ 合法。记 $v=p/N,\ D=1-2v\alpha+\alpha^3$，由[分支根式](EFFECTIVE_DIMENSION_ZH.md)第 1 节，
$$
 r\eta\le
 \frac{v^2-\alpha+vz\alpha D/2+
    \sqrt{vD[(1-v\alpha)(1-vz)+vDz^2\alpha^2/4]}}{v-\alpha^2}.
$$
在 $0\le\alpha\le1/30,\ 0\le z\le2/3$ 上，程序将 $v$ 夹在 $a-\alpha^2$ 和 $a$ 之间，对各项取区间端点。对五个上包取最小，记每盒的结果为 $L$，得到
$$
 r\eta\le L\le1.90-.35z,\quad r\theta\le1.91,\quad b>.936,\quad\kappa>.87.
$$

仍按[前文第 1 节](SHIFTED_LAYERS_ZH.md)选水位 $\sigma\le\eta/(1-2\theta)$，分界 $\tau=(\eta+\sigma)/(u+2\sigma)\le2\theta(1-\theta)<.12$。低组目标 $t_i\le\tau$ 取 $g_i=g(t_i),\ h_i=t_i g_i,\ p_i=t_i-h_i$，高组取 $g_i=-\sigma$，使 $\sum_i x_i g_i=0$。全低时均匀抽样。其余情形将低组补零为 $d$ 个，置
$$
 T=\sum t_i,\quad A=n-T,\quad H=\sum h_i=\sigma A,\quad
 P=T-H,\quad C=TA/n,\quad V=b C-H^2,\quad
 F=(\sum t_i g_i^2+H^2/A)/b .
$$
目标为前文式 (3) 的低组二元矩，及 $0\le Z=n-\sum B_i\le A/(4\tau)$。
有 $T\le d\theta,\ |g_i|,\sigma<.074$。因此 $2(1+.074)\tau<1,\ \beta+.074^2<b^2$。取 $J_0=J(bn-1)>.21$，其中 $J$ 为[单方向系数](CONTRAST_ZH.md)。若
$$
                    1-F\ge(\eta+\sigma)^2/(4b^2J_0),             \tag{2}
$$
则按[水位起点第 2 节](WATER_ONSET_ZH.md)直接拆分并固定计数。以下设 (2) 失败，此时 $T>0$。

### 1.1 方差、总量和水位

记 $G=H/T,\ s=T/n,\ U=H^2/C,\ w=b-U=V/C,\ \Xi=\sum t_i(g_i-G)^2$。沿用前文式 (4) 的 $l$，因 $l/\tau\le(1+2\tau)/(3-2\tau)<1/2$，有
$$
 4\Xi+T(G-g(l))^2\le3w,\qquad
 \eta+\sigma=\frac{3-2l}{2}(g(l)+\sigma),\qquad w=\Xi+b(1-F).
$$
故 $w\le4b(1-F)<(\eta+\sigma)^2/(bJ_0)$。每盒写 $u_0=1-z_{\max}\alpha_{\max}^2$，
$S=L/(1-2\alpha_{\max}L/u_0)$，则 $r\sigma\le S$。有
$$
 U> U_0=1-L\alpha_{\max}
      -\frac{\alpha_{\max}^2(L+S)^2}{.21(1-L\alpha_{\max})}>.84 ,
$$
其中 $U_0$ 可再向下舍入。$T\ge U/(2\cdot.074)^2>9/(4bJ_0)$，所以前文式 (5) 的配方给出 $V<9/(4J_0)<10.72$。

令 $t=T/N$。由 $G\le g(T/d)$，
$$
 U\le\frac{t}{1-tz}\left(\frac{L-u_0 t}{1-2\alpha_{\max}t}\right)^2.           \tag{3}
$$
在 $0\le t\le .45$ 上，$L>3t$，上包递增。代入 $.38$ 时右端小于 $U_0$，故 $t>.38$。若 $s\le1/2$，则 $C/N=t(1-tz)>.28$。若 $s>1/2$，反设 $C/N\le.30$，用 $.415(1-.415z)>.30$ 及 $s^2Uz/(1-s)=s(r\sigma)^2$，有
$$
  1-.415z<s\le\min(1.91z,S^2/(S^2+U_0 z)).
$$
这里用 $r\sigma=s\sqrt{U/(C/N)}$。对每盒把必要的 $s$ 区间向外扩，再分 48 段。每段用 $t=s/z$ 的下、上界 $t_-,t_+$ 及 $s$ 上界 $s_+$，验证
$$
 L<u_0 t_-+(1-2\alpha_{\max}t_+)\sqrt{U_0(1-s_+)/t_+}.
$$
这与 (3) 矛盾。故已知 $C/N>.28$，再以 $U\ge b-10.72/(.28N)$ 在 (3) 中排除 $t\le.45$。在 $s\le1/2$ 的情形也得到 $C/N>.30$。于是
$$
 T>.45N\ge405,\quad C>.30N\ge270,\quad
 U>.895,\quad H>15.5,\quad r\sigma<1.55.
$$
最后一项用 $s=1-C/T<1-.30/1.91$。由 $z+(1.90-.35z)^2\le3.61$ 和 $z+1.55^2<3.61$ 得
$$
 |g_i|,\sigma\le g_c:=\sqrt{3.61/900-\beta}\le g_+:=1.90/30,\qquad
 \beta+g_c^2=3.61/900=:\pi .                                      \tag{4}
$$
式 (4) 中的 $\beta$ 是当前轮廓的实际值。

## 2. 离差与剥离

记 $\bar t=T/d,\ H_*=dh(\bar t),\ V_*=bC-H_*^2,\ D_V=V-V_*$。取固定常数
$$
 \Delta=.61/900,\quad B=V-1/4+\Delta,\quad f_0=.18,\quad
 B_+=\max(B,f_0^2),\quad e=.785.
$$
令 $\phi(v)=\{v\}(1-\{v\})$。前文式 (7) 适用，因为最近整数 $k$ 满足
$k\ge bT-1/2>1/(4\Delta)$ 且 $H>2$。得到
$$
           0\le D_V\le B,\qquad V\ge\phi(P)+(1-1/(2H))D_V.       \tag{5}
$$
写 $Y_i=-H(g_i-G)$，$E=\sum t_iY_i^2=H^2\Xi$，$d_v=3V-4E/U\ge0$。前文式 (9) 化为
$$
 E\le\tfrac34 U(1+\sqrt{d_v/(UT)})D_V,\qquad E\le eUB.           \tag{6}
$$
第二式只需在 $E>3UB/4$ 时考虑，此时 $d_v<.75$，直接代入即可。

以空集 $I$ 开始，记余组为 $J$。每步更新
$$
 M=\sum_I t_i,\quad T_0=T-M,\quad s_I=\sum_I t_iY_i,\quad
 E_c=\sum_I t_iY_i^2+s_I^2/T_0,\qquad y=E_c/(UB),\quad Y_i^0=Y_i+s_I/T_0.
$$
只处理正目标。若某个 $i\in J$ 满足 $|Y_i^0|>\delta(y)\sqrt{B_+}$，其中 $\delta(y)=.12(1-y/4)$，则移入 $I$。每次 $E_c$ 增加 $t_i(Y_i^0)^2T_0/(T_0-t_i)$，且 $\sum_J t_i(Y_i^0)^2=E-E_c$。因 $1/\delta(y)^2$ 递增，左端点和不超过积分，得到
$$
 m:=M/U\le m_*(B,y):=\frac{B}{B_+}\frac{y}{.12^2(1-y/4)},\quad
 y\le e,\quad T_0\ge405-m>335 .                                  \tag{7}
$$
归纳中移走一个标签不会使余组为空。记 $x=m/m_*(B,y)$，$z_J=(E-E_c)/(UB)$。若 $B=0$，取 $x=y=z_J=0$，若 $y=0$ 取 $x=0$。三维区间用 $(B,y,x)$，其中 $0\le x\le1$。程序变量 M 表示 $m$ 的上包。需用实际质量下界时保留 $M=Um$。

## 3. 例外状态与回归

### 3.1 在同一分布下控制两个线性和

按前文第 4.1 节抽取 $X=B_I$。每个 $p_i\le(1+.074)\tau<1/4$。用 $g_i/g_c$ 分箱，激活和匹配时取
$$
 m_1=(1+g_+)m,\quad d_0=\sqrt{12m_1}+12,\quad
 d_1=\sqrt{15m_1/2}+9+m_1,\quad L_1=2m_1+d_0,\qquad
 U_0'=d_0/2+\tfrac53\sqrt{2L_1},\quad
 U_1'=d_1/2+\tfrac53\sqrt{L_1}.
$$
这里的 $10/3$ 符号常数来自[双侧计数引理](BALANCED_CAP_ZH.md)第 2 节的零相关情形。两个坏事件的并概率至多 $4\exp(-50/9)<1/60$，其平方根小于 $1/(2\sqrt{15})$，故分离仍成立。

激活点的匹配总时长至多 $\pi L_1/b^2<1$，因为相对异项修正为
$-(\beta+g_i g_j)/((1-g_i)(1-g_j))$。命中边在权重和中的块权重为 $g_i\pm g_j$。同号时取差，异号同签时取和，绝对值均不超过 $g_c$。异号反签时 $|g_i g_j|\le\beta$，故
$(|g_i|+|g_j|)^2\le g_c^2(1+\beta/g_c^2)^2<2g_c^2$。最后一步以 $\beta\le(2/3)/900$、$g_c^2=\pi-\beta$ 核对。因而权重块平方和至多 $g_c^2L_1$，计数块平方和至多 $2L_1$。所得联合律满足所需的一、二阶矩及
$$
 \left|\sum_I(X_i-p_i)\right|\le U_0',\qquad
 \left|\sum_I g_i(X_i-p_i)\right|\le g_c U_1'.
$$

给定例外状态 $X=\omega$，如前文式 (12) 取
$v=\Sigma_{II}^{-1}(\omega-p_I),\ Q_\omega=t_I^\top v,\ G'_\omega=h_I^\top v$，
$q_i^\omega=t_i[1-\beta Q_\omega-(1+G'_\omega)g_i]$，
$P_\omega=\sum_J q_i^\omega,\ P_0=T_0(1-G_0),\ G_0=\sum_Jh_i/T_0$，
$R_\omega=|\omega|+P_\omega-P$。将两个回归方程按 $1,g_i/g_c$ 求和，系数阵与单位阵的最大绝对行和距离至多 $\xi=\pi m/b$。于是
$$
 \begin{aligned}
 L'&=\max(U_0',U_1')\xi/(1-\xi),&
 Q_+&=(U_0'+L')/b,& G'_+&=g_+(U_1'+L')/b,\\
 |Q_\omega|&\le Q_+,& |G_\omega'|&\le G'_+,&
 \mathbb E(G'_X)^2&\le v_g^2=g_+^2m/[b(1-\xi)].
 \end{aligned}
$$
用 $s_I^2\le M E_c T_0/T$，令 $T_b=405,\ P_b=T_b-m$，则
$$
 \begin{aligned}
 \lambda&=\sqrt{m yB/(T_bP_b)},&
 |G_0|&=|G+s_I/(HT_0)|\le G_b=\min(g_+,1/\sqrt{T_b}+\lambda/15.5),\\
 |P_\omega-P_0|&\le\epsilon T_0,& \epsilon&=\beta Q_++G_bG'_+,\\
 |R_\omega|&=|\beta A Q_\omega-HG'_\omega|\le\epsilon_A A,&
 \epsilon_A&=\beta Q_++g_+G'_+ .
 \end{aligned}                                                       \tag{8}
$$
这里 $G^2=U(1-s)/T$。后续矩恒等式只需要余组的条件均值为 $q^\omega$。

### 3.2 回归方差的分母

记 $W=\mathbb ER_X^2,\ V'=V-W$。令 $L=V-yB$，有精确式
$$
 V'=\frac{L}{1-yB/(bC)+2s_I/(bT_0)+M L/(bTT_0)+s_I^2/(bUT_0^2)}.       \tag{9}
$$
代入前文式 (13) 即得。也可将矩阵 $F_I$ 的两列取为 $t_i,t_iY_i$，写
$$
 A_I=F_I^\top\operatorname{diag}(1/t_I)F_I=
 \begin{pmatrix}M&s_I\\s_I&E_c-s_I^2/T_0\end{pmatrix},\quad
 N_I=\begin{pmatrix}(bT-V)/T^2&-1/T\\-1/T&1/H^2\end{pmatrix},\qquad
 a_I=(V/T,1)^\top .
$$
则 $\Sigma_{II}=b\operatorname{diag}t_I-F_IN_IF_I^\top$，总数协方差列为 $F_Ia_I$，故
$W=a_I^\top(bI-A_IN_I)^{-1}A_Ia_I$。行列式为 $b^2(T_0/T)$ 乘 (9) 的分母。展开二阶逆得到同一式。

因 $M=Um,\ U/b\le1,\ s_I^2\le M E_cT_0/T$，将最后两项的上包相加，用 $L+yB=V$，得到
$$
 d_b=2\lambda+\frac{mV}{T_bP_b},\qquad
 V'\ge\frac{L}{1+d_b},\qquad W\le\frac{yB+Vd_b}{1+d_b}.             \tag{10}
$$
$d_b$ 始终用固定 $T_b=405$ 定义。选择舍入步长
$$
                  f^2=\max\{f_0^2,L/(1+d_b)-1/4\}.                \tag{11}
$$
这个选择允许用 $d_b$ 的上下界，同时控制 $f$ 与 $B/f^2$。特别地当 $f>f_0$ 时 $V'\ge1/4+f^2$。

### 3.3 小方差的整数条件

如前文第 4.3 节，必要的是能取 $V_\omega\ge\max(1/5,\phi(P_\omega))$，使 $\mathbb E V_X=V'$。若 $V'\ge1/4$ 则统一取 $V'$。若 $V'<1/4$，首先证明
$$
           B<.00427,\qquad W\le1.08 yB\le1.08 eD_V.               \tag{12}
$$
事实上由 (7)、(10)，设 $M_b=e/[.12^2(1-e/4)]$，
$c_1=1/[.12\sqrt{(1-e/4)T_b(T_b-M_b)}]$。则
$$
 d_b\le yB(2c_1/\sqrt{B_+}+c_1^2 V/B_+)\le yB L_b,\qquad
 L_b=2c_1/f_0+c_1^2(1/4+f_0^2)/f_0^2 .
$$
所以 $B<\Delta/[1-e(1+L_b/4)]<.00427$。再代入 (10) 得 $W\le yB(1+VL_b)<1.08 yB$，零乘积时取非严格号。用 $d_v\le3V$ 代入 (6) 第一式得到 $E\le eUD_V$，故 (12) 成立。

令 $v$ 为 $P$ 到最近整数的带符号差，$c=1.08$。有 $V'\ge1/4-\Delta$，
$W<ce\Delta/(1-ce)$。若 $|v|\le.40$，以 $1/4-(.10-|R_X|)_+^2$ 上包 $\max(1/5,\phi(P_X))$，用 Jensen 及 $\sqrt W+\sqrt\Delta<.10$ 即得期望至多 $V'$。其余情形用[分段二次上包](EFFECTIVE_DIMENSION_ZH.md)第 5 节，
$$
 \max(1/5,\phi(P+w))\le\phi(P)+(\operatorname{sign}(v)-2v)w+c_v w^2,
 \qquad c_v=\begin{cases}.25&.40\le|v|<.44,\\ .137&.44\le|v|\le.50.\end{cases}
$$
两个系数均不小于 $1/(2|v|)-1$，右侧最小值至少 $1/5$。代入 $R_X$ 后，第二段用 $1.137ce<1-1/(2H)$ 及 (5)，第一段用 $V-\phi(P)\ge D_V+.06^2-\Delta$ 及 $(1.25ce-1)D_V\le.06^2-\Delta$。两者均有 $\phi(P)+(1+c_v)W\le V$。因 $P_X=P+R_X-|X|$ 且 $|X|$ 为整数，期望条件成立。在下包与 $1/4$ 之间按同一比例插值即可。

## 4. 给定剥离量后，余组还可能有多少能量

写 $a=H(\eta-G)/U$。由 $4\Xi+T(G-g(l))^2\le3w$ 得
$TC(G-g(l))^2\le d_v$。注意 $H(G+\sigma)=U$，故
$$
 \begin{aligned}
 0\le a&\le\tfrac12+\tfrac32\sqrt{d_v/(UT)},\\
 V+d_v&=4bC(1-F)<10.72(1+\sqrt{d_v/(UT)})^2.                     \tag{13}
 \end{aligned}
$$
第二行用 (2) 的失败及 $U\le b$。取 $D=.895\cdot405$，将 $UT$ 换为 $D$，解关于 $\sqrt{d_v/D}$ 的二次不等式给出代码中的 peak 上界。此外
$$
 d_v=.75-3\Delta+[3-4(y+z_J)]B.                                 \tag{14}
$$
这给出第二个上界，假设 $z_J\ge z_0$ 时可以直接将右端的 $z_J$ 换为 $z_0$。

### 4.1 一个有符号的差分恒等式

设 $q=H(H_*-H)/T\in[0,B/(2T)]$。有 $aU+Y_i=H(\eta-g_i)>0$，
$U-Y_i=H(g_i+\sigma)\ge0$。对正目标有
$$
 \sum_{t_i>0} t_i(Y_i+q)^2
        \left[1+\frac{U-Y_i}{aU+Y_i}\right]
 \le (a+1)UH(H_*-H)\le(a+1)UB/2 .                               \tag{15}
$$
事实上 $Y_i+q=H(g(\bar t)-g_i)$。用 $\eta-g_i=\kappa t_i/(1-2t_i)$ 化简，每个正目标贡献为
$$
  (a+1)UH\frac{\kappa(t_i-\bar t)^2}{(1-2\bar t)^2(1-2t_i)} .
$$
补入零目标的非负项后，求和用前文式 (9) 上方的凹性差分即得。此处只用 (15) 的弱不等式。

式 (15) 方括号中 1 的贡献为 $E+Tq^2\ge E$。考虑其余部分。此前任意一步的重心移动量至多 $\lambda$，因为 $M,E_c$ 递增且 $T_0$ 递减。令
$$
 l_0=(\delta(y)\sqrt{B_+}-\lambda)_+,\quad
 h_0=\delta(y)\sqrt{B_+}+\lambda,\qquad
 c_0=\frac{(l_0-B/(2T_b))_+^2}{(a+l_0)(1+l_0)}.
$$
若分子与分母同时为零取 $c_0=0$。剥离时的阈值均不小于最后的阈值，故 $i\in I$ 时 $|Y_i|\ge l_0$，余组 $i\in J$ 时 $|Y_i|\le h_0<U$。对 $i\in I$，
$$
 (Y_i+q)^2\frac{U-Y_i}{aU+Y_i}\ge c_0(U^2-Y_i^2).
$$
当 $|Y_i|\ge U$ 时直接成立，其余只需用 $U\le1$ 与
$(v-B/(2T_b))_+^2/[(a+v)(1+v)]$ 对 $v\ge0$ 递增。对 $J$ 用
$(U-Y_i)/(aU+Y_i)\ge(U-h_0)/(aU+h_0)$，再由中心化得到 $\sum_J t_i(Y_i+q)^2\ge E-E_c$。合并，注意 $I$ 的贡献也非负，得到
$$
 \boxed{z_J\le\left(\frac{a+1}{2}-y-c_0(U^2m/B-y)_+\right)
                   \frac{a+h_0/U}{a+1}}.                        \tag{16}
$$
在 $B=0$ 时直接使用 $z_J=0$。另有 $H(\eta-g_i)\le a+h_0$，所以
$$
       \max_{i\in J}t_i\le t_+:=\min\left(\tau,
                  \frac{a+h_0}{\kappa H+2(a+h_0)}\right).       \tag{17}
$$

### 4.2 用条件上界作有限次二分

对每个闭盒取 $a$ 的上包时，先给出假设 $z_J\ge z_0$，再用 (13)、(14)。式 (16) 中 $c_0$ 用下包，成本中的 $U^2m/B-y$ 用 $.895^2m_{\min}/B_{\max}-y_{\max}$。两因子非负时相乘，若括号上包为负，则该假设不可能。于是给定 $z_0$ 即得到一个条件上界 $f(z_0)$。先取 $z_0=0$，还可取 $z_J\le e-y$。随后若 $f(z_0)<z_0$ 则把上界缩至 $z_0$，否则上界可缩至 $\min(\text{旧上界},f(z_0))$。每步的有效性只用这两种情形，不需要假设某个根唯一。程序做 9 步后用 (14) 的下包与 (13) 的上包再作一次排除。(17) 始终使用无条件的 $a$ 上包。

## 5. 余组联合实现

余组边权为 $t_i t_j(u-g_i-g_j)$。照[前文式 (15) 至 (19)](SHIFTED_LAYERS_ZH.md)令
$D=u-2G_0,\ D'=D-(\eta-G_0)/T_0$，使用 $a_\omega=(1+P_\omega/P_0)/2$，
以 (11) 的 $f$ 同时代替该文的 $h_0,f$，即令 $\gamma=1$。其余线性方程、偏移符号与两种方向的混合比例均不改变。前文第 6.1 节的舍入适用，当 $f>f_0$ 时由 (10) 得 $V'\ge1/4+f^2$，而 $f=f_0$ 时由下述 $f_0 b_1<.28$ 足够。每个余组层号 $k$ 满足
$$
 |k-P_\omega|\le s_d:=1+2f+\sqrt{\max(V,1/4)} .
$$
这里 $V<1/4$ 时可能有 $V_\omega>V$。为同时涵盖两种情况，下文及程序均以 $\sqrt{\min(10.72,B_{\max}+1/4)}$ 为噪声上包。

为列清区间检验，记 $D_b=1-\beta-2G_b$，
$p=1-G_b,\ \lambda_-=p-\epsilon-s_d/P_b,\ \lambda_+=1+G_b+\epsilon+s_d/P_b,\ a_-=1-\epsilon/(2p)$。此处 $s_d$ 取上述统一上包。用 (8) 检查
$$
 \epsilon_A+s_d/270<1,\qquad
 4\tau(1+g_++\epsilon_A+s_d/270)<1.
$$
因 $A\ge C>270$，各层余数 $n-|\omega|-k$ 合法。将前文式 (20)、(21) 中的 $T_0,D,g_+,M$ 分别换为 $P_b,D_b,G_b,m$，其余用 (8)、(10) 的上包，具体为
$$
 \begin{aligned}
 K_1&=a_-/\lambda_-,&
 K_2&=\frac{1+\epsilon^2/[4p(p-\epsilon)]}{p}\frac{p-\epsilon}{\lambda_-},\\
 B_1&=1+\frac{\sqrt W v_g}{15.5}+\frac{V}{15.5D_bP_b^2},&
 b_1&=\frac{1+G'_++(1+G_b+\epsilon)/(D_bP_b)}{15.5 a_-},\\
 b_2&=\frac{f^2}{15.5^2 a_-}\left[
       \left(1+\frac{1+G_b}{D_bP_b}\right)^2+
       \left(v_g+\frac{\sqrt V+\sqrt m}{D_bP_b^2}\right)^2\right],&
 \Lambda&=\max\left(f b_1,\frac{B_1+\sqrt{B_1^2+4b_2}}2\right).
 \end{aligned}
$$
这样 (18) 中两个矩约束都可满足。设 $o=t_+/P_b$。由前文第 7.2 节的两种范数估计，$\|Y^0\|_\infty\le\delta(y)\sqrt{B_+}$ 且 $\|Y^0\|_t^2=UBz_J\le Bz_J$，故取
$$
 \begin{aligned}
 A_w&=(\Lambda K_1+3of/(15.5D_b))
            \frac{\delta(y)\sqrt{\max(1,B/f^2)}}{1-3o},\quad
 R=\frac{(1+o)A_w}{1-2o A_w},\\
 E_2&=\left(\frac{\Lambda\sqrt{K_2}+3of\sqrt{\lambda_+}/(15.5D_b)}
                    {(1-2o)(1-2o A_w)}\right)^2 z_J\frac B{f^2}.
 \end{aligned}
$$
这里 $B/f^2$ 可取 $B/f_0^2$，也可在分母为正时取
$(1+d_b)/(1-y-(\Delta+d_b/4)/B)$。区间上包 $f$ 时用 (11) 和 $d_b$ 的下包。至此只需[线性边权判据式 (3)](LINEAR_CLIQUE_ZH.md)，取 $X=t_+\lambda_+$，层号下界 $k_b=P_b\lambda_-$，其余同前文第 7.3 节。

程序从 $[0,10.72-1/4+\Delta]\times[0,e]\times[0,1]$ 出发，只有整盒不等式成立或整盒排除后才接受。其余闭盒对半分割。整数平方根和分母 $10^{12}$ 的有理数作外包。1,460 个叶盒含 353 个排除盒，总体积 $147950677/18000000$。各列上包可来自不同盒。

| $m$ | 匹配时长 | $\epsilon$ | $\epsilon_A$ | $f_0b_1$ | $\Lambda$ | $R$ | $E_2/d_0$ | $d_y^*$ | $d_z^*$ | $d_z^*/(4J_2)$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 67.824435 | .850017 | .423706 | .518574 | .121801 | 1.108383 | .292729 | .837122 | .016926 | .791205 | .999914 |

这里 $d_0=1-X-(1-2X)R$。$k_b>175$，迹下界超过 162。每个固定大小层均可实现，再混合各层并按[高组实容量拆分](HYPERGEOMETRIC_ZH.md)拆回高标签，得到前文式 (3) 以及原始误差矩 $b(\operatorname{diag}x-xx^\top/n)$。这给出所求上界，原稿各分支给出下界，故 (1) 成立。

## 6. 起点与独立核验

记
$$
 R_n=n-1+\max_{2\le p\le n-1,\ p\in\mathbb Z}
       \{p+\sqrt{(n-1)p(n-p)}\}.
$$
凡 $\lceil R_n\rceil\ge27000$，[分支比较](TWO_MASS_ALL_BUDGETS_ZH.md)与 (1) 确定准确起点 $T_n=\lceil R_n\rceil$。前一格只依赖严格的分支下界。对 $n=1356$，固定 $p=696$ 有 $1355\cdot696\cdot660>(26999-1355-696)^2$，此后这一支递增。对 $n=1355$，即使用连续上包 $R_n\le n^{3/2}/2+3n/2-1$ 也不足以调用本维数界。此前 $60^3$ 的证明对应的预算门槛为 5567。

[重算程序](audit_residual.py)先检查两个起点的整数比较，再做二维与三维有理检验。之后在 $s=37,38,40,47,68,81$ 的换支点 $d=(s^3+3s^2-2)/2,\ n=s^2$ 取准确根式系数，另在四组邻近参数上取经过逐支验证的有理上包。余组设两种可交换质量，每层用整数端点和相邻舍入直接还原两组计数，复算全部原始误差矩。数据见日志，共 120 个轮廓、140 次剥离、332 个例外状态、3,293 层、13,004 个带权整数原子、1,352 个原始矩条目。11 例 $V'<1/4$，其中 6 例同时有剥离。最初两个样例配置分别误把未过阈值的坐标列为例外、在正单纯形侧使用锚点太小的轮廓，均由断言检出。新样例按实际阈值和临界区条件选择，原始日志保留。有限轮廓只核对构造和代数。
