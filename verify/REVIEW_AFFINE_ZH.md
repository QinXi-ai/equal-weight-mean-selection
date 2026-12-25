# 对仿射层修正和尾标签交换的独立复核

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**复核结论。** 我对照 [12 档证明](ANCHOR_SHIFT_ZH.md)，逐项检查了 [水位程序](guard_spread_water.py) 与 [仿射程序](guard_affine_shift.py) 的增量。下列推导支持修正后的判据，包括最大尾目标的附加交换项、两种激活、斜率的两个检查和层内估计。本文是增量复核。参数盒是否已全部通过，应另以修正后程序的完整运行结果为准。

首轮检查提到的三个风险，当前程序已有对应处理。

1. 只由 $g_i\ge g_f$ 得到的 $s=(-g_f)_+$ 不足以推出负权重上的 $|g_i|\le sY_i/U$。两个回归能量式都保留了原水位上包 $\sigma_+$，只有绝对值、匹配与平移用 $s$。
2. 计算潜变量的正向质量时，例外质量 $m$ 是上界。把正例外权重的上界改为 $o_c=\max(o_p,g_f)$，使其乘在 $m$ 上的系数非负。对 $G$ 的上界也先与 $g_f$ 取大。
3. 仿射斜率的下界中允许余组权重均值 $G_0$ 为负。用 $G_0$ 的下界 $G_L=\max(g_f,G_{\min}-U_+\lambda_b/H_b)$，取
$$
        \lambda_{\min}=1-\frac{\eta_+-\min(0,G_L)}{D_b P_b}.
$$
在本档 $g_+\le .19,\ \beta_+\le.751/100,\ P_b\ge3$，所以 $\lambda_{\min}>0$。

## 1. 最大尾标签的交换

用 $B_*=nC(d,n)$ 表示真实极值，$\kappa_*=2B_*-1-B_*/n$。尾目标补零到 $d$ 个，最大者为 $x=t_i$，$\bar t=T/d$，$\delta^2=d^{-1}\sum(t_j-\bar t)^2$，$s=(n-1)/d$，$e_i=\mathbb E K_i-B_*x$。由[交换式 (34)](FINITE_BRIDGE_ZH.md)，当 $K_i\ge2$ 时至少 $d-n+1$ 个尾计数为零，且 $(x-t_j)e_j\ge0$。对所有尾标签求和，得到
$$
 (1-s)[\kappa_*x^2-(1-2x)e_i]
 \le\kappa_*[(x-\bar t)^2+\delta^2]+2e_i(x-\bar t).
$$
因此
$$
 [1-s(1-2x)-2\bar t]e_i
   \ge\kappa_*[2x\bar t-\bar t^2-\delta^2-sx^2].             \tag{1}
$$
只在 $s\le s_+<1$ 时使用附加项。分母至少为 $(1-s)(1-2x)>0$。用 $R=d^{1/3}$、$\alpha=1/R\in[a,h]$、$N=R^2$、$N/n\in[z_-,z_+]$，得到
$$
 \max(0,a/z_+-h^3)\le s\le h/z_- -a^3.
$$
$z_-=0$ 时直接不用此项。先前水位估计给出 $T/N\ge l$，故 $\bar t\ge t_0=al$。等量低组的 $H_*=d h(\bar t)$ 满足
$$
 H_*-H=\frac{\kappa}{(1-2\bar t)^2}
        \sum_j\frac{(t_j-\bar t)^2}{1-2t_j},
 \qquad H_*-H\le\frac V{2H}.
$$
若 $H/R\ge H_-$，就有
$$
                    \delta^2\le\frac{h^4(1-2t_0)^2V_+}{2\kappa_-H_-}.
$$
这解释了程序中四次方的来源。若待检上端为 $c$，二分正在排除的目标满足 $x\ge x_0$，则 (1) 右端的中括号除以 $x$ 后，关于 $\bar t\le x$ 递增，替换后关于 $x$ 为凹函数
$$
            2t_0-\frac{t_0^2+\delta_+^2}{x}-s_+x .
$$
只取 $\max(t_0,x_0)$ 和 $c$ 两端的较小值，再与 0 取大。分母上界为 $1-s_-(1-2c)-2t_0$。乘以 $2(1-c)\kappa_-$ 后，就是 extra 的下界。由[两坐标交换式 (29)](UNIVERSAL_GEOMETRY_ZH.md)，先按 $B_*$ 除两端，带有 $e_i\ge\kappa_*E$ 的左侧下界对 $B_*$ 的导数为 $[1-x^2+2(1-x)E]/B_*^2>0$。因此用 $b$ 代替 $B_*$ 仍然安全。对 $x/(\eta+\sigma)$ 二分时，给 extra 的输入也应换成物理值的下界，程序已经这样做了。

## 2. 截断费用和参数回代

以权重 $t_i/T$ 取期望，设 $u_i=Y_i/U,\ v=q/U,\ L=(1+a)S-a$。有 $\mathbb E u=0,\ u_i\le L$ 及 $a-v=H(\eta-g(\bar t))/U>0$。由[原费用 (6)](ANCHOR_SHIFT_ZH.md)
$$
 \mathbb E\frac{(u+v)^2}{a+u}\le v,\qquad
 \mathbb E\frac1{a+u}\le\frac1{a-v}.
$$
因此对任意实数 $\theta$，
$$
 0\le\mathbb E\frac{(L-u)(u+\theta)^2}{a+u}
 \le (a+L)\left(v+\frac{(\theta-v)^2}{a-v}\right)-\mathbb E u^2-\theta^2.
$$
取 $\theta=(a+L)v/(L+v)$，得到 $\mathbb E u^2\le(a+L)Lv/(L+v)$。若 $L+v=0$，则 $u$ 恒为零。恢复记号，
$$
     y+z_J\le(1+a)S\rho\frac L{L+v}.
$$
其中 $L\le S-(1-S)a_{\min}$，$v\ge\rho_- B_0/(T_+U_+)$。这给出程序中的 uj 和 vj。原式 $y\le(1+a)S/2$ 还给出 $a\ge 2y/S-1$。

每次回代只用以下恒等式或其单调推论
$$
 U=b-V/C,\quad \chi=1-T/n,\quad T\eta^2=U(a+\chi)^2/\chi,
 \quad H\eta=U(a+\chi),\quad C=H^2/U.
$$
对固定 $a_-$，$(a_-+\chi)^2/\chi$ 先减后增，在 $a_-$ 截入 $\chi$ 区间的位置取最小。以此下包 $T\eta^2$ 后，既可除以 $\eta_+^2$ 下包 $T$，也可除以 $(R\eta)_+^2$ 下包 $T/N$。每一轮先验 $T\le T_+$、$0<\chi_+$ 及区间一致性。$U_+$ 除使用 $b_+$ 外，另减去 $V_-/T_+$，因为 $C\le T$。在 $R\le12$ 的本档，$T\le d\eta/(1-\beta)<1.92N<280$，所以原本使用 435 和 $2\cdot15^2$ 的两个位置可换成 280 和 $2\cdot12^2$。

## 3. 潜变量与两两独立的条件抽样

目标边际 $p_i=t_i(1-g_i)$，异项协方差为 $-p_i p_j K_{ij}$，其中
$$
 K_{ij}=\frac{\beta+g_i g_j}{(1-g_i)(1-g_j)}\ge0 .
$$
下面令 $g_f\le g_i\le g$。把 $(\sqrt\beta,g_i)/(1-g_i)$ 沿着 $(\sqrt\beta,g_*)$ 和 $(g_*,-\sqrt\beta)$ 这两个正交单位方向投影，$g_*=\max_{i\in I}g_i$。第一列非负来自核非负，第二列非负来自 $g_*\ge g_i$。第一列平方不超过 $\pi/b_-^2$。对第二列，$g_i<0$ 时用向量模平方上包 $\beta+(-g_f)_+^2$，$g_i\ge0$ 时用 $(g_*-g_i)/(1-g_i)\le g_*$，可上包为 $\beta$。记列平方上界为 $R_1^2,R_2^2$，$R^2=R_1^2+R_2^2$。以概率 $R_j^2/R^2$ 选第 $j$ 列，并把所选列乘 $R/R_j$，零列可略。于是只需逐分支构造一项 $-p_i p_j a_i a_j$，$0\le a_i\le R\le1$。若 $R$ 又向上取整，这里可先用未取整的比率混合，再以取整上界做后续估计。

固定 $h\in(0,1]$，令
$$
 z_i=(g_i-g_f)/(g-g_f),\quad c_i=h+(1-h)z_i,\quad
 w_t\ge\sum c_i p_i,\quad p_t\ge\max c_i p_i,\quad p_*\ge\max p_i .
$$
取 $d_i=c_i p_i a_i,\ Z=\sum d_i\le Rw_t$。

* 若 $Z=0$，直接取条件边际 $r_i=p_i$。若 $0<Z\le h(1-p_*)$，只抽一个点，概率 $d_i/Z$，指示量为 $Y_i$，令 $r_i=p_i+(Z Y_i-d_i)/c_i$。有 $0\le r_i\le1$，加权边际总和固定，异项协方差正确。
* 其余情形取 $2p_t\le \rho\le h(1-p_*)$，检查
$$
                      R^2 w_t+p_t+\rho^2/(4w_t)\le\rho .       \tag{2}
$$
取 $v_i=d_i/\rho$，另加哑标签，$q_0\in[0,1]$，$v_0=\rho q_0(1-q_0)/Z$，$A=Z/\rho+v_0>1$。取 $q_i(1-q_i)=v_i(A-v_i)$ 的小根。因 $Z>\rho$，函数 $Z+\rho^2/(4Z)$ 递增。由 (2)
$$
 v_i(A-v_i)\le v_i A\le
       \frac{c_i p_i}{\rho^2}\left(R^2 w_t+\frac{\rho^2}{4w_t}\right)
       \le \frac{c_i p_i}{\rho}\left(1-\frac{c_i p_i}{\rho}\right).
$$
故 $0\le v_i\le q_i\le c_i p_i/\rho\le1/2$。其中 $v_i\le q_i$ 用 $v_i\le R p_t/\rho\le1/2$ 及 $A\ge1$。哑标签也满足 $v_0(A-v_0)=q_0(1-q_0)$ 且 $v_0\le1/4$。从 0 到 1 改变 $q_0$，其余边际连续且两端相同，可把总边际调到整数。它大于 1，因为 $\sum_{i\ne0}q_i\ge Z/\rho>1$。由[固定总数定理](FIXED_SIZE_ZH.md)取 $\gamma=1$ 得二元向量 $Y$，异项协方差为 $-v_i v_j$。令
$$
       r_i=p_i+\frac{\rho}{c_i}(Y_i-q_i).
$$
有 $0\le r_i\le1$，$\sum c_i(r_i-p_i)=-\rho(Y_0-q_0)$，异项协方差恰为所求。

最后在每份条件边际下用[双侧带权偏差](TWO_SIDED_WEIGHTS_ZH.md)的两两独立抽样。由条件期望，一、二点矩全部正确，且
$$
 D_c=\sum c_i(X_i-p_i),\qquad
 |D_c|\le d_0=\rho+\max(3,\sqrt{w_t+\rho}+5/4).
$$
若全程只用第一种构造，可取 $\rho=0$。即便只在部分列使用第一种构造，较大的 $\rho$ 仍可用于所有列。

### 3.1 倾斜权重的外包

记 $w\ge\sum p_i$，$L_+\ge\sum p_i z_i$，$L_-\ge\sum p_i(1-z_i)$。以 $m$ 表示例外归一化质量的上界，$\bar m$ 表示真实值，$m_-$ 是负例外归一化质量的上界，$y_b$ 上包 $By$。有
$$
 \left|\sum_I\frac{t_i}{U}(g_i-G)\right|\le\sqrt{\bar m y_b}/H .
$$
因此 $\sum_I(t_i/U)(g_i-g_f)$ 可用以下三者的最小值
$$
 (g-g_f)m,\quad (\max(G_+,g_f)-g_f)m+\sqrt{m y_b}/H_b,\quad
 (o_c-g_f)m+(g-o_c)m_- .
$$
反向 $\sum_I(t_i/U)(g-g_i)$ 可用 $(g-g_f)m$ 和 $(g-G_{\min})m+\sqrt{m y_b}/H_b$ 的较小者。乘以 $(1-g_f)U_+/(g-g_f)$ 得 $L_+,L_-$。这就是 upmass、lomass，允许将正因子继续向上取整。另由 $g-g_i\ge\kappa t_i$，令 $\alpha=(1-h)/(g-g_f)$，可用 $(1-g_f)\max_{0\le t\le t_{\max}}t(1-\kappa_-\alpha t)$ 上包 $p_t$。二次式在截入区间的顶点取最大。

令 $\Delta_i=X_i-p_i$。用 $c_i=h+(1-h)z_i=1-(1-h)(1-z_i)$ 和 $\Delta_i\ge-p_i$ 分别给出
$$
 -\min(w,d_0+(1-h)L_-)\le \sum\Delta_i
                     \le (d_0+(1-h)L_+)/h .
$$
在 $hg\ge g_f$ 时，利用两式 $g_i=g c_i-(hg-g_f)(1-z_i)=(g_f/h)c_i+(g-g_f/h)z_i$，得到
$$
 -|g_f|d_0/h-(g-g_f/h)L_+\le\sum g_i\Delta_i
               \le g d_0+(hg-g_f)L_- .
$$
对应同一份抽样律。选择多个 $h$ 的结果时保留整对偏差和回归量，未对两个方向各取不同最小值。

### 3.2 原匹配法的两项改进

权重激活时，可以把负例外的一箱单独按其激活计数界处理，另外三箱用同一个平方和估计。两种方法都上包同一份分箱律，可以取小。公平符号阶段的第二种上界先截断到 $\min(g_i,o_p)$，再按截断后的单身系数与配对差值排序。还原时只有负例外可能改变，付出 $(g-o_p)L_n$。若使用未截断的一种上界，则按未截断的系数排序。两者择一即可。

## 4. 两个斜率检查

这里 $T_0$ 表示余组质量，$P_b\le T_0$。用[偏移舍入 (17)](SHIFTED_LAYERS_ZH.md) 的 $D,D',m_x,B_0,P_x,P_0,R_x,G'_x,V'$ 和 $p_0=P_0/T_0\ge p$。记
$$
 \delta_x=(P_x-P_0)/T_0,\quad
 a_x=1+\frac{\min(.92\delta_x,.48\delta_x)}{p_0},
 \quad a_x\ge q_{\min}>0,\quad \lambda=D'/D\ge\lambda_{\min}>0.
$$
取 $s=.7,\ t=s/P_0$，使用斜率时已检验 $f>f_0$，故各状态共用 $V'\ge1/4+f^2$。令 $a=a_x,\ c=fm_x/(D\Lambda)$，$|c|\le a$。层内振幅为 $A=a+t(k-P_x)$。

**上端律。** 由连续性在 $[-1,1]$ 选 $\sigma$ 满足
$$
                   a\sigma+t f(1-\sigma^2)=c .
$$
两端值为 $\pm a$，不需要对导数另作假设。取均值为 $\sigma$ 的符号 $J$。给定它以后，整数 $k$ 的均值为 $P_x+f(J-\sigma)$，方差为 $\nu=V'-f^2(1-\sigma^2)\ge1/4$。可把相邻整数律与向外跨过均值加减 $\sqrt\nu$ 的两个整数端点律混合。其半径小于等于 $\sqrt\nu+1$。写 $D_k=k-P_x$。逐项展开得
$$
 \mathbb E[AJ\mid x]=c,\quad
 \mathbb E[D_k^2 J\mid x]=\sigma[V'-2f^2(1-\sigma^2)],
$$
$$
 \mathbb E[D_k A J/f\mid x]=
 a-\frac{c^2}a+\frac{[tf(1-\sigma^2)]^2}{a}+\frac{tV'\sigma}f.     \tag{3}
$$
因 $V'$ 与状态无关，最后一项只需 $\mathbb E\sigma\ge0$。由 $\mathbb E a\le1$、$\mathbb E G'_X=0$ 和 Cauchy，
$$
 \mathbb E(1/a)\ge1,\qquad
 \mathbb E(G'_X/a)=\mathbb E[G'_X(1-a)/a]\ge
 -\frac{.92\,v_g(\sqrt V+\sqrt m)}{pP_b q_{\min}}=:-P_* .
$$
丢掉 $m_x$ 中正的 $P_x/T_0^2$ 项，得
$$
 \mathbb E\sigma\ge
 \frac f{H\Lambda}\lambda(1-P_*)-\frac{sf}{P_0q_{\min}} .
$$
若第一条 slope_ok 通过，由其右侧为正且 $\lambda_{\min}>0$ 知 $1-P_*>0$。又
$$
 \frac H{P_0}\le\frac{\sqrt{U_+\chi_+T}}{p(T-U_+m)}
      \le\frac{\sqrt{U_+\chi_+T_b}}{pP_b},
$$
因为 $\sqrt T/(T-U_+m)$ 递减。于是 $\mathbb E\sigma\ge0$。在 (3) 中乘 $\Lambda$ 并取平均，旧版的 $\Lambda\mathbb E a-b_2/\Lambda$ 下界继续成立，覆盖 $B_0/D$。

**下端律。** 另取条件于 $x$ 独立的符号 $J$ 和整数 $k$，分别指定均值 $c/a$ 与 $P_x$，后者方差为 $V'$。仍有 $\mathbb E[AJ\mid x]=c$，且
$$
 \Lambda\mathbb E[D_k AJ/f]=
    tV'\mathbb E[m_X/(Da_X)]
    \le\frac{s V_+ b_1}{pP_b}.
$$
第二条 slope_ok 将这个量上包到 $\lambda_{\min}(1-r_Rv_g/H_b)$ 以下。其左侧为正，故右侧非负。由 $B_0$ 的定义和 Cauchy，右侧是 $B_0/D$ 的下界。两端律再按同一系数混合，取 $k\ell=J T_0D\Lambda A/f$，即可实现两个目标矩。

使用斜率时有 $|\sigma|\le\min(1,f[b_1+s/(pP_bq_{\min})])$。上端律由 $\nu=V'-f^2(1-\sigma^2)$ 得到程序中的两种半径界。下端律可直接用 $1+\sqrt{V'}$，它也不超过上述两种上包。没有斜率时回到原有两方向舍入，使用 $f_0 b_1\le.35$ 的小方差判据。

## 5. 按计数比例分段

令 $l=k/T_0>0,\ d=s_d/P_b,\ u=l-p$。此处 $s$ 取 $.7$ 或 0。若 $s=.7$，利用 $|l-p_0-\delta_x|\le d$ 得
$$
 0<A\le1+\frac1p\min\{su,\ .92u+(.92-s)d,\ .48u+(s-.48)d\}.
$$
正性由 $A\ge1-s-.22|\delta_x|/p_0>.08$。上界先用真实的 $p_0$ 推导，再将 $p_0$ 换成下界 $p$，因为每个分式都可写成 $1-\theta+(\theta l+c)/p_0$ 且 $c\ge0$。若 $s=0$，用 $1+\min(.92(u+d),.48(u+d))/p$。分段点至多是 $p\pm d$。单段上包 $\widehat A(l)$ 为仿射函数，所以 $\widehat A/l$ 单调或常数，$\widehat A^2/l$ 凸，均可只看端点。整段先试一次，必要时各子段分别检验。

线性团能量的系数是 $k-1$，故保留 $(k-1)/k\le1-1/(l_+T_+)$ 正确。用[线性团记号](LINEAR_CLIQUE_ZH.md)，令 $X\ge k\max_i x_i$，$\sum_i x_i r_i=0,\ 1+2r_i>0$。则
$$
 B_{\rm edge}=\sum y_i\rho_i=k\sum x_i^2(1+2r_i)
    \le X\sum x_i(1+2r_i)=X.
$$
所以 $\sum D_i=k(1-B_{\rm edge})/(1-B_{\rm edge}/k)\ge k(1-X)$。这支持把几何判据中的质量下界从 $k(1-\rho)$ 提高到 $k(1-X)$，其余仍使用原来的逐点 $\rho$。

## 6. 独立有理核验

[局部脚本](review_affine_checks.py)用 Fraction 重新计算交换、费用、潜变量和仿射混合的原始矩，不导入主程序及其复算程序。见记录。共 960 个交换恒等式、216 个倒数费用恒等式、63 个单点潜变量异项、324 个带哑标签的固定大小潜变量异项、1,482 个仿射状态矩。样例不替代上面的解析推导或整盒覆盖。

~~~text
python -B review_affine_checks.py
~~~
