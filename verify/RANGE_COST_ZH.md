# 以同一余组中心剥离，并按坐标估计方差损失

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**工作定理。** 对原稿式 (110)、(111) 的包络，任取实质量、欧氏几何及正整数预算，包括两条分支恰相等的情形，
$$
                 d\ge20^3=8000\quad\Longrightarrow\quad C(d,n)=E(d,n).     \tag{1}
$$
从而正单纯形准确起点的公式至少对 $n\ge588$ 成立。这里是[余组能量证明](RESIDUAL_LAYERS_ZH.md)的加强版，以下称其为前文。只需补上 $20\le r=d^{1/3}\le30$。这一段由有理区间运算完成。本文列出解析推导、计算的变量范围与调用的判据。所有小数都当作有理数。

## 1. 基本量与参数

沿用[水位和偏移舍入](SHIFTED_LAYERS_ZH.md)第 1 节。置
$$
 N=r^2,\quad b=nE(d,n),\quad\eta=1-b,\quad\beta=b/n,\quad u=1-\beta,\quad
 \kappa=u-2\eta,\quad g(t)=\frac{\eta-ut}{1-2t},\quad h(t)=tg(t).
$$
水位为 $\sigma$，阈值 $\tau=(\eta+\sigma)/(u+2\sigma)$。低组目标 $t_i\le\tau$，$g_i=g(t_i)$，$h_i=t_i g_i$，$p_i=t_i-h_i$。高组取 $g_i=-\sigma$。用零补足低组至 $d$ 个。记
$$
 \begin{gathered}
 T=\sum t_i,\quad A=n-T,\quad C=TA/n,\quad H=\sum h_i=\sigma A,\quad
 P=T-H,\quad V=bC-H^2,\quad F=(\sum t_i g_i^2+H^2/A)/b,\\
 G=H/T,\quad U=H^2/C,\quad \chi=C/T,\quad \bar t=T/d,\qquad
 H_*=d h(\bar t),\quad D_V=H_*^2-H^2,\\
 a=H(\eta-G)/U,\qquad q=H(H_*-H)/T,\quad Y_i=H(G-g_i),\quad
 E=\sum t_iY_i^2 .
 \end{gathered}
$$
$E$ 不带自变量时表示能量。小预算、全低、$H=0$ 以及
$1-F\ge(\eta+\sigma)^2/(4b^2J(bn-1))$ 由[水位核查](REVIEW_LAYERS_ZH.md)第 3、4 节及其引用的前置结果处理。以下仅看该单方向检验失败的情形，$H>0$。目标是二元向量 $B_i$ 满足
$$
  \mathbb E B_i=p_i,\qquad
  \operatorname{Cov}B=b\operatorname{diag}t-\beta tt^\top-hh^\top,\qquad
                 0\le n-\sum B_i\le 2A/(3\tau).                 \tag{2}
$$

分 $R\le r\le R'$ 两档，$(R,R')=(20,25),(25,30)$。按[水位脚本](review_local_mass.py)的表取下列外包。表中的 $T/N,C/N,H/r,U,b,\kappa$ 给下界，其余给上界。$z$ 表示 $N/n$，$g_+$ 控制所有 $|g_i|$，$\pi$ 控制所有 $\beta+g_i^2$。

| $R$ | $z$ | $T/N$ | $C/N$ | $H/r$ | $U$ | $b$ | $\kappa$ | $g_+$ | $\pi$ | $\tau$ | $\sigma$ | $\delta_*$ | $e$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|20|.685|.55|.33|.54|.85|.91|.82|.089|.008|.115|.052|.46|.79|
|25|.673|.56|.34|.56|.89|.927|.85|.073|.0053|.095|.04|.44|.78|

用表值乘 $R^2,R^2,R$ 得 $T_b,C_b,H_b$。令 $\beta_+=z_{\max}/R^2\ge1/n$，
$\Delta=\delta_*/R^2,\ B=V-1/4+\Delta,\ B_+=\max(B,f_0^2),\ f_0=.21$。由水位核查第 4 节和前文式 (5)，
$$
 0\le2Tq\le D_V\le B,\qquad E\le eUB,\qquad
 V\ge\phi(P)+(1-1/(2H))D_V,\qquad \phi(v)=\{v\}(1-\{v\}).
 \tag{3}
$$
取固定 $\Delta$ 大于等于逐点容差只会增大 $B$。另外 $G\le g(\bar t)$，令 $t=T/N,\ h_b=H_b/R$，得
$$
 r\eta\ge ut+\frac{H/r}{t}-\frac{2(H/r)}r
 \ge 2\sqrt{(1-\beta_+)h_b}-2h_b/R .
$$
第二步用 $H/r\le\sqrt2$（$H^2\le C\le T<2N$）以及右侧关于 $h_b$ 递增。右端向下舍入后除以 $R'$ 记为 $\eta_0$。于是 $U\le b\le U_+=1-\eta_0$，且 $\bar t\ge T_b/(R^2R')$。

## 2. 使用全部更小的等量目标

令 $\ell$ 为 $v(g(v)+\sigma)^2$ 在 $[0,\tau]$ 上的最大点。由 $\tau\ge\eta$ 和 $\tau=\ell(3-2\ell)/(1+2\ell)$，有 $\ell\ge\ell_0=\eta_0/3$。设
$$
 q_0=\frac{3-2\ell_0}{1+2\ell_0},\qquad
 \mathfrak d=q_0 V-(1+q_0) E/U,\qquad
 L=\frac{(3/2-\ell_0)^2}{(1+2\ell_0)J(\,b_-/\beta_+-1\,)} .
$$
$b_-$ 为表中下界。程序对 $q_0$ 始终使用同一个准确分数。由[异质项比值](SHARED_LAYERS_ZH.md)第 2 节，$\sum t_i(g_i-g(\ell))^2\le q_0 b(1-F)$，所以
$$
 TC(G-g(\ell))^2\le\mathfrak d,\qquad
 1+a\le(3/2-\ell_0)(1+\sqrt{\mathfrak d/(UT)}) .
$$
再由 $V+\mathfrak d=(1+q_0)bC(1-F)$、$\eta+\sigma=(3/2-\ell)(g(\ell)+\sigma)$、$\sqrt C(G+\sigma)=\sqrt U$ 和 $U=b-V/C\le b-V/T$，
$$
 V+\mathfrak d<L\left(\sqrt{1-V/(bT)}+\sqrt{\mathfrak d/(bT)}\right)^2 .
$$
视作 $\sqrt{\mathfrak d}$ 的二次式。$L<bT$，判别式除以 4 为 $L-V$，故
$$
 V<L,\qquad
 \mathfrak d\le\left(\frac{L/\sqrt{bT}+\sqrt{L-V}}{1-L/(bT)}\right)^2 .
 \tag{4}
$$

还有一个对大能量有用的界。对 $0<\lambda<1$ 设 $t'=(1-\lambda)\bar t$。因 $\bar t\le\eta/u$，可用[等量投影](PROJECTIONS_ZH.md)第 2 节，$dt'g(t')^2\le b(1-dt'/n)$。这样
$$
 \chi+\frac qU+\frac{\lambda(a-q/U)}{1-2(1-\lambda)\bar t}
 =\frac{H g(t')}U\le
 \sqrt{\left(\chi+\frac V{UT}\right)
       \left(\chi+\frac{\lambda}{1-\lambda}\right)} .
$$
等号是 $g(t')$ 的直接差分。把右端用算术平均上包，再对 $\lambda/(1-\lambda)$ 取
$\sqrt{(1-2\bar t)(V-2Tq)/(UT)}$，得到
$$
 \boxed{\displaystyle a\le\frac12-\bar t+\frac V{2UT}
               +\sqrt{\frac{(1-2\bar t)(V-2Tq)}{UT}} .}          \tag{5}
$$
与 (4) 同时使用。保留 $q$ 使后面允许的离差越大时，$a$ 的上界越小。

## 3. 同一中心的剥离

只看正目标。记 $I$ 为例外组，$J$ 为余组。设
$$
 \begin{gathered}
 M=\sum_I t_i,\quad m=M/U,\quad T_0=T-M,\quad s_I=\sum_I t_iY_i,\qquad
 E_c=\sum_I t_iY_i^2+s_I^2/T_0,\\
 Y_i^0=Y_i+s_I/T_0,\qquad y=E_c/(UB),\qquad
 z_J=(E-E_c)/(UB)=\sum_J t_i(Y_i^0)^2/(UB).
 \end{gathered}
$$
$B=0$ 时取空例外组和 $y=z_J=0$，所有离差为零。以下先设 $B>0$。在 $J\ne\varnothing$ 的全部划分中最大化
$$
 \Phi(y)-m,\qquad
 \Phi(y)=\frac B{B_+}\frac{y}{.13^2(1-y/4)} .
$$
有限集上极大值存在，空例外组的值为零。故 $m\le\Phi(y)\le e/[.13^2(1-e/4)]$，于是 $T_0\ge T_b-U_+\Phi(e)>2\tau$，可任意添删一个点。令
$$
             c=.13(1-y/4)\sqrt{B_+}.
$$
函数 $\Phi$ 凸且 $\Phi'(y)=B/c^2$。将 $i\in J$ 移入 $I$，$E_c$ 增加 $t_i(Y_i^0)^2T_0/(T_0-t_i)$。反向移出 $i\in I$ 时 $E_c$ 减少 $t_i(Y_i^0)^2T_0/(T_0+t_i)$。两次都用当前 $y$ 处的支撑线与最优性比较，得
$$
    i\in I\ \Longrightarrow\ |Y_i^0|\ge c,\qquad
    i\in J\ \Longrightarrow\ |Y_i^0|\le c .                     \tag{6}
$$
两边的中心相同。由 $s_I^2\le ME_c T_0/T$，设
$$
 P_b=T_b-U_+m,\quad \lambda_b=\sqrt{\frac{myB}{T_b P_b}},\quad
 L_0=(c/U_+-\lambda_b)_+,\qquad L_1=c/U_-+\lambda_b ,
$$
则 $|s_I|/(UT_0)\le\lambda_b$，$I$ 上 $|Y_i|/U\ge L_0$，$J$ 上 $|Y_i|/U\le L_1$。$U_-$ 是表中下界。程序内 $x=m/\Phi(y)$，分母为零时取 $x=0$。

## 4. 每个例外标签的代价

令 $\rho=Tq/B\in[0,1/2]$。保留前文式 (15) 中的准确右端，
$$
 E+Tq^2+\sum_{t_i>0}t_i(Y_i+q)^2\frac{U-Y_i}{aU+Y_i}
          \le (1+a)U B\rho .                                    \tag{7}
$$
所有分式非负，$aU+Y_i=H(\eta-g_i)>0$，$U-Y_i=H(\sigma+g_i)\ge0$。用 $UB$ 除两端。对 $J$ 的分式和，用加权均值 $-s_I/T_0$ 给出下界
$$
 \xi z_J+k_2 v^2,\qquad
 \xi=\frac{(1-L_1)_+}{a+L_1},\quad v=|q-s_I/T_0|,\qquad
 k_2=\frac{\xi T_0}{UB}.
$$
对 $I$ 上任一点有 $w_i=|Y_i+q|\ge(c-v)_+$。当 $|Y_i|<U$ 时
$$
 (Y_i+q)^2\frac{U-Y_i}{aU+Y_i}
 \ge(U^2-Y_i^2)\frac{w_i^2}{(aU+w_i)(U+w_i)}
 \ge(U^2-Y_i^2)\frac{(c-v)_+^2}{(aU+c)(U+c)} .
$$
第一步使用 $Y_i\le w_i$，第二步用分式单调递增。若 $|Y_i|\ge U$，首尾不等式也成立。求和并用 $\sum_I t_iY_i^2\le yUB$，得下界 $k_1(c-v)_+^2$，其中
$$
 k_1=\frac{(m/B-y/U^2)_+}{(a+c/U)(1+c/U)} .
$$
再对 $v$ 取最小值，可从 (7) 的右侧扣除 $c^2 k_1 k_2/(k_1+k_2)$。程序用 $c$ 的下界同时代替分子和 $k_1$ 中的 $c$，这等价于一开始只用较小的切点推导此式。还可单独对 $I$ 用 $|Y_i|\ge U L_0$，如前文式 (16) 保留另一项下界。合并为
$$
 \begin{aligned}
 c_*&=\max\left(\frac{c^2 k_1 k_2}{k_1+k_2},\
         \frac{(L_0-B/(2TU))_+^2}{(a+L_0)(1+L_0)}(U^2m/B-y)_+\right),\\
 z_J&\le\big[(1+a)\rho-y-c_*\big]\min\left(1,\frac{a+L_1}{a+1}\right).
 \end{aligned}                                                    \tag{8}
$$
两项为零时第一分数取零。第二种费用仅使用例外组，允许丢弃 $k_2v^2$。对 $1-2\rho$ 取端点
$(0,1,3,6,12,22,36,56,84,120,160,208,256)/256$。每段用 (4)、(5) 上包 $a$，用 (8) 排除负的上界或记录该段上界。在所有可能段上取最大，再与 $e-y$ 取小。最后用
$$
 \mathfrak d=q_0(1/4-\Delta)
        +[q_0-(1+q_0)(y+z_J)]B
$$
的下包同 (4) 比较。若 $B=0$，直接用 $z_J=0$，区间程序只会取正的 $B$ 上端点，且 $m=y=x=0$ 的边界不会因 (8) 而被排除。

还有三个同时可用的量。余组有 $aU+Y_i\le aU_++c+U_+\lambda_b=:a_1$，故
$$
  \max_J t_i\le t_+=\min\{\tau,a_1/(\kappa H+2a_1)\}.
$$
令 $m_-=\sum_{i\in I,\,Y_i<0} t_i/U$。若 $L_0\ge a$，则 $m_-=0$。否则只保留 (7) 中负例外的分式，得
$$
 m_-\le\min\left(m,\frac{[(a+1)/2-y]B(a-L_0)}
                {U^2(L_0-B/(2TU))_+^2(1+L_0)}\right).
$$
分母为零时只取 $m$。最后由 $g_i=G(1-Y_i/(U\chi))$，在 $Y_i\ge0$ 的例外上
$$
 |g_i|\le\omega=\min\left(g_+,\max\{\sigma,\sqrt{U_+/T_b}(1-L_0)_+\}\right).
$$

## 5. 激活和匹配

记 $g_c=\min(g_+,\sqrt{\pi-\beta})$，这里 $\beta$ 是实际值。设
$$
 c_1=\omega m+(g_+-\omega)m_-,\qquad
 c_2=\omega^2m+(g_+^2-\omega^2)m_-,\qquad
 w=(1+\sigma)U_+m,\quad w_g=(1+\sigma)U_+c_1 .
$$
后两者分别上包 $\sum_I p_i,\sum_I p_i|g_i|$。将 $g_i/g_c$ 在 $[-1,1]$ 等分为四箱。每箱用[双侧计数界](TWO_SIDED_WEIGHTS_ZH.md)式 (2) 按 $2p_i$ 两两独立激活，各箱独立。$2p_i\le2(1+\sigma)\tau<1$。箱内边际之和为 $2w_j$ 时，激活数偏差至多 $\sqrt{2w_j}+2$。因此计数和归一化权重和的偏差分别至多
$$
 d_0=\sqrt{8w}+8,\qquad d_1=\sqrt{5w}+6+w .
$$
后式也控制绝对权重的偏差。事实上各箱端点绝对值至多 $(1,.5,.5,1)$，和为 3，平方和为 $5/2$。用上端点或下端点乘激活数再作 Cauchy 估计，箱宽另贡献至多 $w$。激活点数和绝对权重总量分别至多
$$
             L_a=2w+d_0,\qquad L_g=2w_g+g_+d_1 .
$$

激活后的公平符号需有相关 $-(\beta+g_i g_j)/[(1-g_i)(1-g_j)]$。其绝对值同时不超过两端的
$u_i=(\beta+g_+|g_i|)/b^2$。在每个水平 $v$ 上，对 $u_i\ge v$ 的 $l$ 个点从 0 编号，将边按两编号之和模 $l$ 分成 $l$ 个匹配。按相邻水平之差分配时长，每边至少可用 $\min(u_i,u_j)$，总时长等于各激活点的 $u_i$ 之和。未用到的时间留空。也可统一按 $\pi/b^2$ 分配。故只需
$$
        \min\{\pi L_a,\beta L_a+g_+ L_g\}/b^2\le1 .              \tag{9}
$$
选中配对的两点用同号或反号，其余块间用两两独立符号。块计数权重的平方和至多 $2L_a$。块的 $g_i$ 权重平方和至多 $\min(g_+^2 L_a,2g_+L_g)$。第二项用两项平方上界，第一项按前文第 3.1 节分情况。唯一需要额外检查的是异号相减时 $|g_i g_j|\le\beta$，这时 $(|g_i|+|g_j|)^2\le g_c^2(1+\beta/g_c^2)^2<2g_c^2$。

应用[公平符号同时控制两个和](REVIEW_LAYERS_ZH.md)第 2.1 节的常数 $2.8$，将激活且符号为正者取 1。则例外向量 $X$ 的矩为 (2) 在 $I$ 上的限制，且
$$
 \begin{aligned}
 \left|\sum_I(X_i-p_i)\right|&\le s_0=d_0/2+1.4\sqrt{2 L_a},\\
 \left|\sum_I g_i(X_i-p_i)\right|&\le s_1=
 \min(g_+d_1/2,w_g+L_g/2)+1.4\min(g_+\sqrt{L_a},\sqrt{2g_+L_g}).
 \end{aligned}
$$

## 6. 回归、层号与固定大小抽样

用前文第 3 节的 $Q_\omega,G'_\omega,P_\omega,R_\omega,V',W$，其中 $\omega$ 作为下标表示例外状态，$W=\mathbb E R_X^2$。因为 $M=Um\le bm$，$|\sum_I t_i g_i|\le b c_1$，$\sum_I t_i g_i^2\le b c_2$，二行回归式取绝对值后由
$$
 \begin{pmatrix}1-\beta m&-c_1\\-\beta c_1&1-c_2\end{pmatrix}
 \binom{Q_+}{G'_+}=\binom{s_0}{s_1}/b,\qquad
 v_g^2=\frac{c_2}{1-\beta m-c_2}
$$
给出 $|Q_\omega|\le Q_+,\ |G'_\omega|\le G'_+,\ \mathbb E(G'_X)^2\le v_g^2$。程序检查对角、行列式及最后的分母严格为正。逆阵非负，也可由非负矩阵的几何级数看出所有误差系数可各自上包。方差界用 $\Sigma_{II}\succeq b(1-\beta m-c_2)\operatorname{diag}t_I$。

置 $G_0=G+s_I/(HT_0)$，则
$$
 -U_+\lambda_b/H_b\le G_0,\quad |G_0|\le G_b=\min(g_+,\sqrt{U_+/T_b}+U_+\lambda_b/H_b),
 \qquad\epsilon=\beta Q_++G_bG'_+,\quad \epsilon_A=\beta Q_++\sigma G'_+ .
$$
如前文式 (8) 至 (11)，$|P_\omega-P_0|\le\epsilon T_0$，$|R_\omega|\le\epsilon_A A$。选
$$
 \begin{gathered}
 d_b=2\lambda_b+\frac{mV}{T_bP_b},\qquad
 f^2=\max\{f_0^2,(V-yB)/(1+d_b)-1/4\},\\
 V'\ge \frac{V-yB}{1+d_b},\qquad
 W\le r_R^2=\min\{V,(yB+Vd_b)/(1+d_b)\}.
 \end{gathered}
$$
$d_b$ 是主动选择的量，使用固定 $T_b,P_b$。程序中的 dmin 只下包所选的 $d_b$。若 $V'\ge1/4$，取 $V_\omega=V'$。若 $V'<1/4$，由[小方差证明](REVIEW_LAYERS_ZH.md)第 5 节，可在 $[\max(.215,\phi(P_\omega)),1/4]$ 选 $V_\omega$ 使平均为 $V'$。该证明只用质量界和 (3)，此处的 $\Delta,m$ 满足其要求。

按[偏移舍入](SHIFTED_LAYERS_ZH.md)式 (15) 至 (21) 取 $h_0=f$。为给出精确的代码对应，写 $p=1-G_b,\ D_b=1-\beta-2G_b,\ a_-=1-\epsilon/(2p)$，$p^+=1+U_+\lambda_b/H_b$。取
$$
 \begin{aligned}
 b_1&=\frac{1+G'_++(p^++\epsilon)/(D_bP_b)}{H_ba_-},\qquad
 B_1=1+\frac{r_Rv_g}{H_b}+\frac{V}{D_b H_b P_b^2},\\
 b_2&=\frac{f^2}{H_b^2a_-}
 \left[\left(1+\frac{p^+}{D_bP_b}\right)^2+
 \left(v_g+\frac{\sqrt V+\sqrt m}{D_bP_b^2}\right)^2\right],\\
 \Lambda&=\max\{f b_1,(B_1+\sqrt{B_1^2+4b_2})/2\}.
 \end{aligned}
$$
两符号位置的均值偏移参数满足 $|\sigma_\omega|\le\zeta_*=\min(1,f b_1)$。在 $f=f_0$ 时检查 $f_0 b_1\le.35$，跨整数的初次方差至多 $f_0+(1/4-f_0)\sigma_\omega^2\le.215$。在 $f>f_0$ 时 $V_\omega=V'\ge1/4+f^2$。因此初次相邻整数舍入均不超所需方差。补足方差时，独立公平符号的幅度只需
$\sqrt{(V_\omega-f^2(1-\sigma_\omega^2))_+}$。由 $V_\omega\le1/4+f^2+r_R^2$，对所有层有
$$
 |k-P_\omega|\le s_d=
 1+\min\{ f(1+\zeta_*)+\sqrt{1/4+f^2\zeta_*^2+r_R^2},
              2f+\sqrt{\max(V,1/4)}\}.
$$
程序中用于第二项的 $V$ 上包至少为 $1/4$。检查
$\epsilon_A+s_d/C_b\le1,\quad (3/2)\tau(1+\sigma+\epsilon_A+s_d/C_b)\le1$，就有 (2) 的高组计数限制。

最后设 $\lambda_-=p-\epsilon-s_d/P_b,\ \lambda_+=p^++\epsilon+s_d/P_b$。$k/T_0$ 介于这两值之间。用 $K_1=a_-/\lambda_-,\ K_2=a_-^2/\lambda_-$，即[偏移舍入](SHIFTED_LAYERS_ZH.md)式 (20)，对 $p,\epsilon$ 的单调性见[核查](REVIEW_LAYERS_ZH.md)第 1 节。置 $o=t_+/P_b$。由该舍入证明第 7.2 节，线性边权中的极差参数和能量可取
$$
 \begin{aligned}
 A_w&=(\Lambda K_1+3of/(D_bH_b))\frac{.13(1-y/4)\sqrt{\max(1,B/f^2)}}{1-3o},\\
 R_w&=\frac{(1+o)A_w}{1-2o A_w},\qquad
 E_2=\left(\frac{\Lambda\sqrt{K_2}+3of\sqrt{\lambda_+}/(D_bH_b)}
                {(1-2o)(1-2o A_w)}\right)^2U_+ z_J B/f^2 .
 \end{aligned}
$$
这里保留 $\sum_J t_i(Y_i^0)^2=UBz_J$ 中的 $U$。记 $X_b=t_+\lambda_+$，$k_b=P_b\lambda_-$。按[线性团判据](LINEAR_CLIQUE_ZH.md)式 (3) 验证每层，唯一改变是设
$$
   d_\pm=1-X_b\pm(1-2X_b)R_w,\quad
   \gamma=X_b(1+2R_w)/(1+R_w),\quad d_y^*=(\gamma/(1-\gamma))^2 ,
$$
把该式的 $d_z$ 上包换成
$$
 d_z^*=\left(\frac{R_w}{d_-}+\frac{R_w}{d_+}\right)^2
                  \frac{d_-}{d_--E_2}+\frac{d_y^*}{k_b}.
$$
由 $Z_i=r_i/[1-kx_i+(1-2kx_i)r_i]$ 对 $r_i$ 递增，且 $|Z_i|$ 对 $kx_i$ 递增，直接取两端即得。用[双方向定理](TWO_CONTRASTS_ZH.md)任选可行一行，检验 $d_z^*$ 和 $d_y^*\max(1,K_0/k_b)/\omega$ 均不超过 $4J_2(S_{\min})$。迹下界 $S_{\min}=k_b[1-X_b(1+R_w)/(1-\gamma/k_b)]$。程序检查所有分母、严格正定条件和适用范围。于是余组计数层可实现。混合后由[偏移舍入式 (17)](SHIFTED_LAYERS_ZH.md)得到 (2) 的所有矩。

高组容量取 $x_j/\tau$，总容量 $A/\tau$ 至少为当前高组计数的 $3/2$ 倍，满足[实容量判据](SHARP_CAPACITY_ZH.md)式 (2)。按水位证明第 1 节拆回高标签即得误差矩 $b(\operatorname{diag}x-xx^\top/n)$。原稿分支给出反向不等式，得到 (1)。

## 7. 证书与起点

[有理程序](guard_range_cost.py)对 $[0,L-1/4+\Delta]\times[0,e]\times[0,1]$ 中的 $(B,y,x)$ 递归对半分割，$L$ 向上舍入。每个叶盒只有在整盒排除或通过全部检验时才接受。平方根用整数平方根按分母 $10^{10}$ 向外包围，所有临界比较均用分数。新旧证明衔接点 $r=30$ 包含在两份证明中。

| $R$ | 叶盒 | 其中排除 | 最大深度 | 匹配时长上界 | $\epsilon$ 上界 | $R_w$ 上界 | $E_2/d_-$ 上界 | 双方向判据最大占比上界 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|20|3893|1214|20|.998563|.521248|.346741|.804348|.999979|
|25|153|22|10|.880688|.390414|.317678|.823056|.994271|

核验日志另含[独立矩重建](audit_range_cost.py)。132 个匹配算例覆盖 6,351 个时段和 10,626 对边。156 个质量轮廓含 6 个精确换支点和 4 组附近的有理上包。直接还原 404 个例外状态、3,232 个计数层、12,784 个整数原子及 1,712 个原始矩条目。10 例 $V'<1/4$，其中 4 例有例外坐标。前两次样例缺少最后这种组合，保留其日志。这里的样例只检查代数和构造，连续区间覆盖依靠上述证明与整盒验证。

如前文第 6 节，设
$$
 R_n=n-1+\max_{2\le p\le n-1,\ p\in\mathbb Z}
       \{p+\sqrt{(n-1)p(n-p)}\}.
$$
$n=588,p=306$ 给出 $587\cdot306\cdot282>(7999-587-306)^2$。固定该 $p$ 后相应分支递增。故 $n\ge588$ 时 $\lceil R_n\rceil\ge8000$，从而 $T_n=\lceil R_n\rceil$。前一维的严格下界由[分支比较](TWO_MASS_ALL_BUDGETS_ZH.md)直接给出。$n=587$ 时实变量上包 $n^{3/2}/2+3n/2-1$ 已不超过 7999，故仅凭此维数门槛不能再向下推一步。
