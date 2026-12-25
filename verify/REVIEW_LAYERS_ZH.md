# 偏移舍入与剩余能量证明的独立核查

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)  
> 第 7 节中的贪心前缀收紧不用于发布证明，参见[共同中心](REVIEW_CENTERED_ZH.md)。

本页记录对[偏移两点舍入](SHIFTED_LAYERS_ZH.md)、[水位失效后的参数](guard_local_mass.py)和[剩余能量区间判据](guard_residual.py)的独立核查。第 3 至 7 节还给出可在更小维数使用的水位与条件整数方差估计。**这些局部估计单独使用时只涵盖所列环节。** 降低统一维数界还需要例外组抽样、余组分解、所有计数层的方差和支撑条件同时通过。

## 1. 审读结果与代数核查

1. 对 $d\ge216000$ 的定理，推断准确起点的预算阈值应为 $5567$。旧值 $3600$ 在该处算错。对维数 $27000$，对应预算为 $1356$。在两个分界预算分别取 $p=2820,696$ 做整数平方比较即可。预算再减一时，实变量最大值 $n^{3/2}/2+3n/2-1$ 已经不够。后一个分界用 $\lfloor n/2\rfloor$ 也不够。分别固定见证 $p$ 后，相应分支随预算递增。
2. 设 $P$ 为 $\beta+\max_i g_i^2$ 的上界，$g$ 为 $\max_i|g_i|$ 的上界。回归的两条方程若按绝对行和使用 $\xi=PM/b$，权重应以 $g_*=\min(g,\sqrt{P-\beta})$ 归一化。此处 $\beta$ 是真实值。若直接使用全局 $g$，可能出现 $\beta+g^2>P$。匹配的两点权重方向异号且符号相反时，必有 $|g_i g_j|\le\beta$，此时归一化块权重绝对值至多 $1+\beta/g_*^2$，需另核对该比值。水位脚本中 $P=3.61/900$ 时，$g_*=\sqrt{P-\beta}$。
3. 设 $\rho=M/U$，$T_*$ 为 $T$ 的固定下界。舍入振幅如需同时使用分母增量的上、下包，可选
   $d_*=2\sqrt{\rho yB/[T_*(T_*-\rho)]}+\rho V/[T_*(T_*-\rho)]$。
   这需要 $T_*>\rho$。脚本中的下包针对主动选取的 $d_*$，不能直接给真实回归分母取下界。例外质量归一为 $\rho$ 后，代价项中 $UM/B$ 变为 $U^2\rho/B$。
4. 审读了[两个对比方向](TWO_CONTRASTS_ZH.md)及其[线性团分解](LINEAR_CLIQUE_ZH.md)。延拓中 $s_i/b\le D_i$ 和 $D_i<1/3$ 足以分别排除固定内点处对角解消失与发散。删去趋于确定的边际后，保持同一 $K$ 即可。逐项平方矩阵里的正负项分别用半正定序，和负特征空间迹配对时用正、负特征值绝对值之和相等。代入团权重后的归一化保持 $k\max x_i<1/2$ 和半正定余量时，两次秩一求逆与两项极差的 Cauchy 上界相容。对第 1 节引用的单方向定理、固定总数零系数情形、水位分拆、实容量四倍预算拆分以及第 4 节引用的两两独立激活也逐式核对过。
5. 在 $d\ge27000$ 的三个区间变量中，条件二分若在试探值 $z$ 下得到上界 $f<z$，可排除该试探值及更大者。若 $f\ge z$，真实值小于 $z$ 时自动小于等于 $f$，其余由条件估计保证。故采用 $\min(\text{旧上界},f)$ 有效。二分无需假设真实可行集为区间。对第二个舍入比值可直接用
   $K_2=(1-\epsilon/(2p))^2/(p-\epsilon-s)$，其中 $s=s_d/T_0$。关于 $\epsilon$ 单调不减，关于 $p$ 的导数符号由 $-(2p^2-3p\epsilon+2\epsilon^2+2\epsilon s)<0$ 决定。

[符号核验程序](review_layers.py)独立以有理函数恒等式检查分支根、异质项差分、剥离量、回归、每层行和、跨层修正和 $K_2$。可使用以下简化的回归推导。只看例外标签 $I$，记 $F$ 的两列为 $t_i,t_iY_i$，
$$
 A=\begin{pmatrix}M&s_I\\s_I&E_c-s_I^2/T_0\end{pmatrix},
 \quad D=\begin{pmatrix}(bT-V)/T^2&-1/T\\-1/T&1/H^2\end{pmatrix},
 \quad v=(V/T,1)^\top.
$$
于是 $\Sigma_{II}=b\operatorname{diag}t_I-FDF^\top$，总数的协方差列为 $Fv$，且 $A=F^\top\operatorname{diag}(1/t_I)F$。故 $W=v^\top(bI-AD)^{-1}Av$。直接展开行列式与伴随矩阵得
$$
 \begin{aligned}
 L&=V-E_c/U,\quad
 d_0=1-E_c/(bH^2)+2s_I/(bT_0)+M L/(bTT_0)+s_I^2/(bUT_0^2),\\
 \det(bI-AD)&=b^2 T_0d_0/T,\qquad
 v^\top\operatorname{adj}(bI-AD)Av=b^2T_0(Vd_0-L)/T .
 \end{aligned}
$$
于是 $V'=V-W=L/d_0$。设 $A_{\rm high}=n-T,\ \mu=-s_I/T_0,\ v_0=UV-E_c$，另有
$$
 \frac b{V'}=\frac1{A_{\rm high}}+\frac1{T_0}+\frac{(U-\mu)^2}{v_0}.
$$
这条式子只在 $v_0>0$ 下使用。再剥离一点，写 $x=Y_i-\mu\ne0$，$\Delta E=t_i T_0 x^2/(T_0-t_i)$，则
$$
 \Delta(b/V')=\frac{\Delta E\,[U-\mu+v_0/(T_0x)]^2}{v_0(v_0-\Delta E)} .
$$

### 1.1 较小预算的直接简化

在 $d\ge27000,\ 2\le n\le3d^{2/3}/2$，只用[水位恒等式](WATER_ONSET_ZH.md)第 1、2 节即可。正单纯形系数给出 $\theta\le n/(d+1)$。当 $n<500$，可取 $b\ge53/54,\ \sigma_*\le1/52,\ \tau_*\le1/27$。拆分后 $\max D_i<.076,\ F<.19$，实际迹 $S\ge2(53/54)-2(.076)>1.8$，故 $J(S)>.007$，极差修正小于 $.06$。当 $n\ge500$，可取 $b\ge.95,\ A=1-2\theta\ge.9,\ J(bn-1)>.20$，且 $n\eta^2\le(3/2)^3$。令 $y=\sigma/\sigma_*$，则要检验的两项之和至多
$$
 \frac{(3/2)^3}{4(.95)(.9)}[1-4(y-1/2)^2]
 +\frac{(.05)^2}{4(.95)^2(.20)}(1+y/.9)^2
 \le \frac{2295}{2306}<1 .
$$
两档均满足拆分所需的 $2(1+\sigma_*)\tau_*<1$ 和 $(\beta+\sigma_*^2)/b^2<1$。

## 2. 两个可独立使用的激活加强

### 2.1 两个零相关符号和

给两组实数权重 $a,b$。存在同一两两独立公平符号律，使两个归一化和同时满足
$$
 |\langle a,s\rangle|\le c_0\|a\|_2,\qquad
 |\langle b,s\rangle|\le c_1\|b\|_2
$$
其中 $(c_0,c_1)$ 可取 $(2.8,2.8),(3.1,2.64),(3.3,2.6)$ 或互换。

先在独立公平符号下考察 $F=\sum_{i<j}d_{ij}s_i s_j$，$\sum d_{ij}^2=1$。有 $\mathbb EF=0,\ \mathbb EF^2=1,\ \mathbb EF^4\le15$，最后一式见[双侧计数引理](BALANCED_CAP_ZH.md)。对任一线性和 $L$，$|L|$ 的非平凡布尔 Fourier 次数至少为二。若 $\partial_i$ 表示固定第 $i$ 位为两个符号所得差的一半，则由字符正交性
$$
 \operatorname{Var}|L|\le\tfrac12\sum_i\mathbb E(\partial_i|L|)^2\le\tfrac12\mathbb E L^2.
$$
故 $\mathbb E|L|\ge\|L\|_2/\sqrt2$。取平方边权和至少 $1/2$ 的一个二分割，存在性由随机二分得出。翻转一侧符号并用三角不等式可知 $\mathbb E|F|$ 至少为交叉部分绝对值的期望。对交叉部分先条件于一侧用线性和估计，再对绝对系数向量的范数用 Jensen，另一侧再用一次线性和估计，得 $\mathbb E|F|\ge 1/(2\sqrt2)$。

令 $m=\mathbb E F_+=\mathbb E F_-$，$A=\mathbb E F_+^2$。正负两侧分别用 Hölder 有 $15m^2\ge A^3+(1-A)^3$。再由 Cauchy，
$$
 \Pr(F>0)\ge\frac{m^2}A\ge
 \frac1A\max\left\{\frac1{32},\frac{A^3+(1-A)^3}{15}\right\}>.04058 .
$$
在 $A=.77005$ 左侧用第一项，右侧用递增的第二项。

对方差为一的符号线性和 $L$ 及标准正态 $G$，令 $f(x)=(x-u)_+^3$。由于 $f''$ 凸，$w\mapsto[f(x+\sqrt w)+f(x-\sqrt w)]/2$ 在 $w\ge0$ 凸。其导数为 $\frac14\int_{-1}^1 f''(x+t\sqrt w)\,dt$，由对称性不减。逐坐标以独立正态代换符号，用 Jensen 得 $\mathbb E f(L)\le\mathbb E f(G)$。于是
$$
 \Pr(|L|>c)\le 2 I_3(u)/(c-u)^3,\quad I_j(u)=\mathbb E(G-u)_+^j,\quad u<c.
$$
这里 $I_0(u)=\Pr(G>u)$。记 $\varphi$ 为正态密度，分部积分给 $I_1=\varphi(u)-uI_0$，$I_j=(j-1)I_{j-2}-u I_{j-1}$。由 $I_{26}>0$ 求 $I_0/\varphi(u)$ 下界，再以 $\pi>3.14$ 和指数函数 17 阶截断求密度上界。三组分别用 $(u_0,u_1)=(1.8,1.8),(2.2,1.6),(2.4,1.5)$，两个失败概率之和依次小于 $.040529,.040347,.040533$。所以每个 $F$ 都在某个允许的点为正。对所有 $d_{ij}$ 用分离得零相关，最后作整体符号反转对称化。少于两个符号的情形直接成立。

### 2.2 平移分箱

给 $z_i\in[-1,1]$、边际 $p_i$ 和 $m=\sum p_i>0$。取整数 $k\ge2,\ w=2/k$。用间隔 $w$ 的网格对 $z_i$ 分箱，并在 $\pm1$ 截断。能选择平移量 $c$，使所在区间的左右端 $\ell_i,u_i$ 满足
$$
 \sum p_i(z_i-\ell_i)\le wm/2,\qquad \sum p_i(u_i-z_i)\le wm/2 .
$$
事实上 $\sum p_i((z_i-c)\bmod w)$ 的周期平均是 $wm/2$，各连续段斜率为 $-m$，间断处只向上跳，故存在下穿平均值的位置。取此位置，端部裁切只会改善两项。

至多有 $k+1$ 段。各段分别以 $2p_i$ 为边际激活。若每段满足 $|A_j-2m_j|\le a\sqrt{m_j}+b$，其中 $m_j$ 是段内边际之和，则总激活数偏差和加权偏差的上界可取
$$
 d_0=a\sqrt{(k+1)m}+b(k+1),\qquad
 d_1=a\sqrt{\frac{(k+1)(k+2)m}{3k}}
      +b\frac{(k+1)^2-\mathbf1_{2\mid k}}{2k}+\frac{2m}{k}.
$$
上侧加权偏差至多 $\sum_j u_j(A_j-2m_j)+wm$，下侧同理用 $\ell_j$。端点向量的绝对值和及平方和是平移量的凸函数，核对一个周期两端即有上述常数。用原双侧计数引理时 $a=\sqrt3,b=3$，取 $k=3$ 即得 $d_0=\sqrt{12m}+12,\ d_1=\sqrt{20m/3}+8+2m/3$。若调用每段 $\sqrt{2m_j}+2$ 的更强结论，则直接替换 $a,b$。

## 3. 水位失败时的等量轮廓

沿用[偏移两点舍入](SHIFTED_LAYERS_ZH.md)的 $r=d^{1/3},N=r^2,t_i,T,A,C,H,G,U,F,\eta,u,\kappa,\sigma,\tau$。假定单方向检验失败，且 $G>0$。若 $\sigma=0$，每个正质量的 $g_i$ 为零，$F=0$，预备常数已排除此情形。否则 $G=\sigma A/T>0$。低组补零至 $d$ 个，$\bar t=T/d$，$g_*=g(\bar t)\ge G$。

按 $t_i/T$ 取概率，令 $X=\eta-g_i\in(0,D]$，$D=\eta+\sigma$。记 $m=\eta-G,\ x_*=\eta-g_*$。有
$$
 \mathbb E X=m,\qquad
 \mathbb E (1/X)\le\frac{d-2T}{\kappa T}=\frac1{x_*}.
$$
这是因为 $\eta-g_i=\kappa t_i/(1-2t_i)$，去掉零质量只使不等式加强。对非负量 $(D-X)(X-q)^2/X$ 取期望，选 $q=x_*(D-m)/(D-x_*)$，得
$$
 \Xi\le T D(G+\sigma)\frac{g_*-G}{g_*+\sigma},\qquad
 bF=U+\Xi\le n\sigma(\eta-q).
$$
令 $t'=q/(\kappa+2q)\le\bar t$，则 $g'=g(t')=\eta-q$。设 $\gamma=(\bar t-t')/(\tau-t')$。代入可知
$$
 d(1-\gamma)t'(g'+\sigma)=n\sigma .
$$
这说明上述二阶上界正对应比例 $1-\gamma$ 的等量低位和比例 $\gamma$ 的阈值位置，仅作为矩的上界，不要求这两个数乘 $d$ 后是整数。

令 $T'=dt',\ \sigma'=T'g'/(n-T'),\ \lambda=\sigma/\sigma'$。于是 $0<\lambda\le1$。由[低组等量方差](PROJECTIONS_ZH.md)第 2 节，
$$
 U'=\frac{T'(g')^2}{1-T'/n}\le b,\quad
 b-\frac{(\eta+\sigma')^2}{4bJ(bn-1)}<bF\le\lambda U'.
 \tag{1}
$$
此处 $U'$ 表示等量轮廓的 $U$。为避免混淆，回归后的计数方差始终写成 $V'$。

作缩放 $\alpha=1/r,\ z=N/n,\ x=T'/N,\ t=T/N,\ E_0=r\eta,\ s=xz,\ \chi=1-s,\ w=r g'/\chi$。则
$$
 \begin{gathered}
 w=\frac{E_0-u x}{(1-2\alpha x)\chi},\qquad r\sigma'=sw,\qquad
 U'=x\chi w^2,\\
 t-x=\frac{(1-\lambda)(1-2\alpha x)\sqrt{U'\chi/x}}{u+2\sigma},\qquad
 U=U'\lambda^2\frac{1-z(t-x)/\chi}{1+(t-x)/x}.
 \tag{2}
 \end{gathered}
$$
第一条给出 $w\le E_0/(1-2\alpha x)$，因 $(d+1)\theta\le n$ 蕴含 $zE_0\le u$。第二行来自 $\gamma=(1-\lambda)\chi/(\chi+\lambda s)$ 及 $H=\sigma(n-T)$。

## 4. 有理区间验证

[水位脚本](review_local_mass.py)中，每档取 $r\ge R$。小预算 $n<10$ 用早期正单纯形条件，$10\le n<N/z_{\max}$ 用[水位起点](WATER_ONSET_ZH.md)。之后 $\alpha\in[0,1/R],z\in[0,z_{\max}],x\in[0,2]$。最后一项用 $T'\le T\le d\theta$ 及 $r\eta\le1.90$。表内 $T/N,C/N,U,H/r,b,\kappa$ 是下界，$P$ 控制 $\beta+\max_i g_i^2$。$P,\max|g_i|,\tau,\sigma,\Delta N,e$ 均是上界。$g_i$ 包括高标签。所有小数均为有理数。

| $R$ | $z_{\max}$ | $T/N$ | $C/N$ | $U$ | $H/r$ | $b$ | $\kappa$ | $\max\lvert g_i\rvert$ | $P$ | $\tau$ | $\sigma$ | $\Delta N$ | $e$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|8|.797|.43|.17|.43|.29|.797|.58|.203|.047|.265|.19|.68|.91|
|9|.772|.46|.22|.53|.35|.819|.626|.181|.034|.24|.16|.60|.87|
|10|.751|.49|.25|.60|.40|.834|.665|.166|.028|.215|.13|.55|.846|
|12|.728|.51|.28|.70|.45|.858|.71|.142|.020|.185|.10|.51|.82|
|15|.706|.53|.31|.78|.50|.884|.765|.116|.0135|.15|.075|.49|.805|
|18|.692|.54|.32|.83|.525|.90|.80|.099|.0097|.13|.06|.47|.80|
|20|.685|.55|.33|.85|.54|.91|.82|.089|.008|.115|.052|.46|.79|
|25|.673|.56|.34|.89|.56|.927|.85|.073|.0053|.095|.04|.44|.78|
|30|.666|.57|.35|.91|.57|.939|.875|.061|.0038|.08|.033|.42|.78|

### 4.1 单个合法相邻层的根式

在 $\alpha\in[a,h],z\in[z_0,z_1]$ 上，脚本选择一个有理数 $y$，取最近整数 $p$ 逼近 $yN$。记 $v=p/N,\ D_v=1-2\alpha v+\alpha^3$。有 $|v-y|\le h^2/2$，$.54\le v\le.95$，$2\le p\le\min(n,\lfloor d/2\rfloor)$。分支给出
$$
 E_0\le\frac{v^2-\alpha+vz\alpha D_v/2+\sqrt{R(v)}}{v-\alpha^2},\quad
 R(v)=v D_v[(1-\alpha v)(1-vz)+vD_v z^2\alpha^2/4].
$$
在 $0\le\alpha\le1/8,\ 0\le z\le.8$，右端对 $\alpha,z$ 都递减。确实 $D_v$ 和根式括号对 $\alpha$ 均递减。分子对 $\alpha$ 的导数至多 $-1+vz/2$，加上 $2\alpha$ 乘原分式仍为负。对 $z$ 只需 $\alpha\sqrt{R(v)}<v(1-v\alpha-z\alpha^2/2)$。这些端点界在程序的 preliminary 中核对。

于是取 $\alpha=a,z=z_0$。以有理 $Q>0$ 将根号上包为 $(Q^2+R(v))/(2Q)$。所得分子多项式二阶导的下界记为 $c$。对分子作线性插值，误差至多 $(-c)_+(h^2/2)^2/2$。分母是正的仿射函数，因此两个端点分式最大值加上这一余量除以分母最小值，即为可用的 $E_0$ 上界。

### 4.2 排除与保留

式 (1) 的必要条件是 $b<U'+(\eta+\sigma')^2/(4bJ)$。在 $x$ 的一个区间中，对右端先用 $E_0,\alpha,z$ 的上界和 $u,b,J$ 的下界。在 $xz_1<1$ 时，将左减右乘 $(1-2hx)^2(1-z_1 x)^2$，得到四次多项式。两个端点值、两个端点导数及中点值决定其五个 Bernstein 系数，全正则排除。若 $xz_1$ 可能达到 1，仍有式 (2) 给出的 $w$ 界。由 $U'\le b$ 还可得 $r\sigma'\le z\sqrt{x/\chi}$。

令 $\delta$ 上包 $(\eta+\sigma')^2/(4bJ)$，$b_-$ 下包 $b$，$B_-=b_- -\delta$，$U'_+$ 上包 $U'$。$U'_+\le B_-$ 时排除。其余用 $\lambda\ge\max(B_-/b_-,B_-/U'_+)$。由式 (2) 得到 $t-x$ 的上包。$t(1-zt)$ 为凹二次式，两端给出 $C/N$ 的下界，$U$ 用式 (2) 和 $b-V/C$ 两项下界的较大者。

令 $\ell$ 仍为 $v(g(v)+\sigma)^2$ 的最大点。$\tau=\ell(3-2\ell)/(1+2\ell)$，且 $\ell<\theta$，因为后式右端对 $\ell$ 递增，在 $\theta$ 处大于 $2\theta(1-\theta)$。[异质项比值](SHARED_LAYERS_ZH.md)第 2 节中的准确上界为 $q=(3-2\ell)/(1+2\ell)$。记 $d_v=3V-4E/U$，$E=\sum t_iY_i^2$，$Y_i=-H(g_i-G)$。令 $P_*=(1.5-\ell)^2/J(bn-1)$。由失效条件和 $(1+q)=4/(1+2\ell)$，
$$
 V<\frac{P_*}{1+2\ell+P_*/(bA)},\qquad
 V+d_v<P_*\big(1+\sqrt{d_v/(UT)}\big)^2 .
$$
第一项同偏移证明式 (5) 配方，使用 $T>P_*/b$。第二项用 $V+d_v=4bC(1-F)$，这里保留系数 4。两条界里的 $P_*$ 都不超过 $10.72$。

同偏移证明式 (7)，$k=\lfloor P_{\rm eq}+1/2\rfloor$，$\bar t=T/d$，$P_{\rm eq}=T-dh(\bar t)$。保留原插值式中的 $(1-\bar t)^2/(1-2\bar t)$，得到
$$
 V_{\rm eq}\ge\frac14-\Delta,\qquad
 \Delta=\frac14\left[\frac1k-\left(1-\frac1k\right)\frac{\bar t^2}{1-2\bar t}\right]_+.
$$
这里 $k\ge bT+\kappa T\bar t/(1-2\bar t)-1/2$。使用表列容差后 $B=V-1/4+\Delta\ge D_V=V-V_{\rm eq}$。若 $E>3UB/4$，则 $d_v<3/4$。保留偏移证明式 (9) 中的 $(1.5-\ell)/2$ 得
$$
 E\le e UB,\qquad
 e\ \ge\ \max\left(\frac34,\frac{1.5-\ell}{2}\left[1+\sqrt{\frac{.75}{UT}}\right]\right).
$$

## 5. $r\ge15$ 的小方差估计

使用第 4 节 $R=15$ 的常数。以下取 $\Delta=.49/N$，$B=V-1/4+\Delta$，$D=D_V$，$y=E_c/(UB)$。若实际剥离用较大的容差，例如固定 $.49/225$，以下界仍成立。设 $m=M/U$，且
$$
 m\le m(y)\min(1,B/.18^2),\qquad m(y)=\frac{y}{.12^2(1-y/4)} .
$$
这只要求剥离时的切点至少 $.12(1-y/4)\sqrt{\max(B,.18^2)}$。因 $m(.805)<70<T$，全程合法。若 $B=0$，则 $D=E=M=W=0$，直接按相邻整数检验。以下设 $B>0,V'<1/4$。

### 5.1 回归时保留例外组的带符号和

令 $s=s_I,\ T_0=T-M,\ z=s/U,\ r_0^2=m/(TT_0)$。由 $s^2\le ME_c T_0/T$ 和 $W=E_c/U+V'(d_0-1)$，其中 $d_0$ 见第 1 节，
$$
 W(1-r_0^2/4)\le yB+\frac{z_+}{2T_0}+\frac{r_0^2}{16}.
 \tag{3}
$$
事实上分母里的 $s^2$ 项与 $-M E_c/(bUTT_0)$ 相加非正，而 $V=V'+W$，$U\le b$。再用原来的 Cauchy 即得
$$
 \frac W B\le\frac{(\sqrt y+\sqrt{r_0^2/B}/4)^2}{1-r_0^2/4}.
 \tag{4}
$$
还有更强的带符号估计。令 $a=H(\eta-G)/U,\ \rho=(a+1)/2,\ q=H(H_{\rm eq}-H)/T\in[0,D/(2T)]$。有
$$
 \rho U D\ \ge\sum_{t_i>0}t_i (Y_i+q)^2\frac{(1+a)U}{aU+Y_i}.
 \tag{5}
$$
原因是 $aU+Y_i=H(\eta-g_i)$，右侧恰好是 $(1+a)UH$ 乘各正目标处 $h$ 的切线亏量之和。补回零目标只会使亏量增大。

对余组用 Jensen 合并到 $-s/T_0$，因 $(Y+q)^2/(aU+Y)$ 凸。把右端中的分式写为 $1+(U-Y)/(aU+Y)$。第一项和为 $E_c+Tq^2$。假定 $s\ge0$。例外组的第二项由 Cauchy 至少为
$$
 \frac{(Us-E_c)_+^2}{\rho^2U^2 M}.
$$
这是因为 $\sum_I t_i(Y_i+q)(U-Y_i)\ge Us-E_c$，且 $(U-Y_i)(aU+Y_i)\le\rho^2U^2$。余组合并项同样至少为 $U^2(s-D/2)_+^2/(\rho^2U^2 T_0)$。若 $M=0$ 则跳过该估计。合并后
$$
 z_+\le \frac{eB}U+\rho\sqrt{(\rho D-yB)mT_0/T}.
$$
当 $s<0$ 此式直接成立。代入 (3)，对 $\sqrt{\rho B-yB}$ 配方，得到
$$
 \frac WB\le
 \frac{\rho+e/(2UT_0)+(1+\rho^2) r_0^2/(16B)}
 {1-r_0^2/4}.
 \tag{6}
$$
当 $y\le.60$，(4) 给 $W/B<.778$。当 $B\ge.16$，(4) 给 $W/B<.935$，与 $V'<1/4$ 要求 $W>B-\Delta$ 矛盾。余下 $y>.60,\ B<.16$，故 $d_v\le.75+.60(.16)$，$\rho\le.75(1+\sqrt{d_v/(UT)})$。此时 (6) 给 $W/B<.874$。于是总有 $W\le.88B$，$B\le.49/(.12N)$。

### 5.2 逐坐标限制与整数余量

当 $Y_i\ge0$，由 (5) 和 $t_i/(aU+Y_i)=1/(H\kappa+2(aU+Y_i))$，得
$$
 Y_i\le D/2+\sqrt{D(H\kappa/2+aU)+D^2/4}=:h_* .
$$
将分母上包为 $aU+h_*$，得 $E/(UD)\le (a+h_*/U)/2$。这里 $H^2\le1.91 U N,\ \kappa\le1,\ a\le1/2+1.5\sqrt{3V/(UT)}$。使用 $B\le.49/(.12N)$，有 $E\le.60UD$。再对 (4) 用 $D$ 替换分母中的 $B$ 及 $y$ 的定义，质量上界仍成立，因为 $D\le B$。所得 $W\le.76D$ 已经足够。[有理核验](review_local_small.py)继续迭代两次，得到更小的界。

取 $k_0=.215,\ t=2k_0=.43,\ q_0=1/(4k_0)-1$。设 $s_0$ 为 $P$ 到最近整数的带符号差，$v=R_X$。则 $\mathbb E v=0,\ \mathbb E v^2=W$，而 $\phi(P_X)=\phi(s_0+v)$。有
$$
 \max(k_0,\phi(s_0+v))\le
 \begin{cases}
 k_0+q_0(s_0+v)^2,& |s_0|\le t,\\
 \phi(s_0)+(\operatorname{sign}s_0-2s_0)v+q_0v^2,& |s_0|\ge t.
 \end{cases}
$$
逐条用 $\phi(w)=\max_{j\in\mathbb Z}(w-j)(1-w+j)$，两边作差并对 $v$ 配方即可。第一条用 $k_0+q_0t^2=.25-.07^2,\ \Delta<.07^2$ 和 $V\ge.25-\Delta+D$。第二条用 $V\ge\phi(P)+(1-1/(2H))D$。由于 $(1+q_0).76<1-1/(2H)$，两条取期望后均至多 $V'=V-W$。所以可以在该下限和 $1/4$ 间插值出精确条件方差。若小步长取 $f_0\in[.18,.21]$ 且 $|\sigma_x|\le.35$，两位置分居整数两侧时的方差至多 $f_0+(1/4-f_0)\sigma_x^2\le.215$。

## 6. $8\le r\le15$ 的小方差估计

各档令 $\Delta=\delta/N$，$B=V-1/4+\Delta$，$\delta$ 用第 4 节对应的 $\Delta N$ 上界。设剥离使用[剩余能量证明](RESIDUAL_LAYERS_ZH.md)第 2 节规则，将初始切点 $.12$ 换成 $c_*$，衰减率不大于 $1/4$，且 $f_0\ge.18$。则在 $V'<1/4$ 时，
$$
             \mathbb E\max(.215,\phi(P_X))\le V'.
$$
这里假定例外组已实现给定二元矩，$P_X$ 取相应的线性回归。条件方差的期望可在这个下界与 $1/4$ 间精确插值。各档的充分条件和[有理验证](review_local_small10.py)结果如下。$T_0$ 和 $M/T$ 的界对整个剥离过程有效。

| $r$ | $c_*$ 下界 | $T_0$ 下界 | $M/T$ 上界 | $V'<1/4$ 时 $W/D$ 上界 | 叶盒数 |
|---:|---:|---:|---:|---:|---:|
| $[8,9]$ | .15 | 2.633375 | .905892 | .674415 | 1084 |
| $[9,10]$ | .13 | 2.407838 | .935378 | .721265 | 1390 |
| $[10,15]$ | .12 | 3.036504 | .944950 | .751530 | 693 |

### 6.1 逐坐标上界和投影

继续记 $D=D_V,\ y=E_c/(UB),\ m=M/U,\ r_0^2=m/(TT_0),\ s=s_I$。若 $D=0$，则 $E=0$，无剥离，$W=0$。以下设 $B\ge D>0$。由 $E\le eUB<UV$，$UV-E=bH^2(1-F)$，正目标上的协方差矩阵正定，回归公式适用。剥离时始终有
$$
 m\le\frac{y}{c_*^2(1-y/4)}\min(1,B/.18^2).
 \tag{7}
$$
实际剥离若用更大容差，将 $B$ 换成 $\widehat B\ge B$，其右端等于
$E_c/[U c_*^2(1-E_c/(4U\widehat B))\max(\widehat B,.18^2)]$，只会减小。用 (7) 归纳时，每次移走一个标签前先有 $T_0\ge1>\tau$，因此可以完成该步再对新前缀使用估计。

设 $a=H(\eta-G)/U\le A_+$ 且 $Y_i\le u_* U$。可先用 $u_*=1$，再以第 5.2 节上界 $h_*/U$ 改进。对 $u_*\le j\le1$，在 (5) 两侧约去 $(a+1)U$，放宽分母，再乘 $(A_++j)U$，得
$$
 \rho_j UD\ge\sum_{t_i>0} t_i(Y_i+q)^2
       \left[1+\frac{jU-Y_i}{A_+U+Y_i}\right],
 \qquad \rho_j=(A_++j)/2 .
$$
因此可取
$$
 y_D=\rho_{u_*}\ge E_c/(UD),\qquad
 y_B=\min(y_D,e,.75+.1875/B)\ge y .
$$
最后一项只用 $4E/U\le3V$。对 $D'=D,B$ 分别取 $y'=y_D,y_B$。沿用第 5.1 节的合并与 Cauchy 估计，若 $s\ge0$，则
$$
 \rho_jUD-E_c\ge
 \frac{(jUs-E_c)_+^2}{\rho_j^2U^2 M}
 +\frac{j^2U^2(s-D/2)_+^2}{\rho_j^2U^2T_0}.
$$
取 $L=\max(y'/j,1/2)$，将两个正部共同下包为相应系数乘 $(s-LD')_+$。于是
$$
 \frac{s_+}{U}\le\frac{LD'}{U}
    +\frac{\rho_j}{j}\sqrt{(\rho_jD'-E_c/U)mT_0/T}.
$$
代入 (3) 并配方，和 (4) 合用可得
$$
 \frac{W}{D'}\le\frac1{1-r_0^2/4}\min\left\{
  \left(\sqrt{y'}+\frac{\sqrt{r_0^2/D'}}4\right)^2,\quad
  \rho_j+\frac{L}{2UT_0}
  +\left(1+\frac{\rho_j^2}{j^2}\right)\frac{r_0^2}{16D'}
 \right\} .
 \tag{8}
$$
取 $j=1,u_*$ 两种值。若 $M=0$ 则直接取 $W=0$。分母正性在每个保留的盒内核对。

### 6.2 四维区间与质量

使用真实参数 $\alpha=1/r,\ z=N/n,\ t=T/N,\ B$。范围取 $[1/r_{\max},1/r_{\min}]\times[0,z_{\max}]\times[t_{\min},2]\times[0,10.5]$。写 $\chi=1-zt,\ c=t\chi,\ E_0=r\eta,\ v=rG=\sqrt{U\chi/t}$。先用第 4.1 节上包 $E_0$，由 Jensen 与 $zE_0\le u$，
$$
 0<v\le\frac{E_0-ut}{1-2\alpha t},\qquad
 \frac{v}{\chi}\le\frac{E_0}{1-2\alpha t}.
$$
第一式的右端随 $t$ 递减。第二式若保留 $(E_0-ut)/\chi$，这一项也随 $t$ 递减。程序据此结合
$$
 U=b-\frac{\alpha^2V}{c}=\frac{t v^2}{\chi}=c(v/\chi)^2,\qquad
 E_0\ge ut+(1-2\alpha t)\sqrt{U\chi/t},
$$
给 $U$ 和 $E_0$ 取双侧界。$c$ 的最大值包括二次式顶点，最小值在端点。对 $a=E_0\sqrt{t\chi/U}-\chi$，先上包 $E_0\sqrt{t/U}$ 为 $L_0$，再把 $L_0^2/4$ 截到 $\chi$ 区间求最大值。$H\kappa=\sqrt{cU}\kappa/\alpha$ 用于上包 $h_*/U$，其中 $D\le B$。

除直接用 (7) 外，还要保留 $U/T$ 与 $a$ 的联系。置 $p=1-\chi$，$\rho=(1+a)/2=(p+\chi E_0/v)/2$，$\bar y=\min(e,\rho)$。由 $y\le\bar y$，
$$
 \frac MT\le
 \frac{\alpha^2 v^2}{\chi}
 \frac{\bar y}{c_*^2(1-\bar y/4)}\min(1,B/.18^2).
$$
右端关于 $v,E_0,p$ 分别递增。在 $\rho<e$ 的段内，对 $v,p$ 的导数符号分别由
$2\rho(1-\rho/4)-(\rho-p/2)>0$ 与 $1/2-\rho^2/4>0$ 给出。故可以用各自上界。若所得 $M/T\le f<1$，$T_0\ge T(1-f)$，再用
$$
 r_0^2\le\min\left(\frac{m}{TT_0},\frac{f}{UT_0}\right),\qquad
 \frac{r_0^2}{D'}\le
 \frac{y'}{c_*^2(1-y_B/4)\max(B,.18^2)TT_0}.
$$
以 (8) 先给 $W/B$ 上界 $w$。若 $(1-w)B>\Delta$，便与 $V'<1/4$ 矛盾。其余盒验证 $W/D<4k_0(1-1/(2H))$，$k_0=.215$。

### 6.3 半整数附近的修正

小维数时 $\Delta$ 可能大于 $.07^2$。记 $d_0$ 为 $P$ 到最近半整数的距离，$d_*$ 为 $P_{\rm eq}$ 到最近半整数的距离。第 4.2 节插值中 $a(1-a)\le d_*$，故
$$
 V_{\rm eq}\ge1/4-4\Delta d_*,\qquad
 V\ge1/4-4\Delta d_0+(1-2\Delta/H)D ,
$$
因为 $d_*\le d_0+D/(2H)$。在第 5.2 节第一种情形，$d_0=1/2-|s_0|\in[1/2-2k_0,1/2]$。函数
$1/4-k_0-q_0(1/2-d_0)^2-4\Delta d_0$
凹且两端非负。第二种情形仍由 $V\ge\phi(P)+(1-1/(2H))D$ 保证。两种情形都有足够的 $(1+q_0)W$ 余量，结论成立。

## 7. 连续剥离与前缀质量

第 6 节的质量上界 (7) 使用了阈值和捕获能量。可以同时使用第 5.1 节的带权切线差。本节给出一个独立于标签顺序的前缀估计。

### 7.1 连续化

把每个正目标看成长度为 $t_i$ 的一段，依剥离顺序首尾相接，再接余组。令 $Y(s)$ 在对应段上恒为 $Y_i$，积分区间为 $[0,T]$。设
$$
 \mu(s)=\frac1{T-s}\int_s^T Y,\qquad
 E_c(s)=\int_0^sY^2+(T-s)\mu(s)^2 .
$$
端点处 $E_c$ 与原来的捕获能量完全一致。在一段内
$$
 E_c'(s)=(Y(s)-\mu(s))^2,\qquad
 (Y(s)-\mu(s))'=\frac{Y(s)-\mu(s)}{T-s}.
$$
因此一段的起点通过剥离条件后，段内每个位置也满足。分割只用于积分，无需实际拆开标签。令 $B_+=\max(B,.18^2)$，$y(s)=E_c(s)/(UB)$。若实际阈值采用较大的容差或较小的衰减率，仍有
$$
 |Y(s)-\mu(s)|\ge c_*(1-y(s)/4)\sqrt{B_+}.
$$
固定一个已剥离的前缀 $M=pT$，并设 $y(M)\le y_B<1$，$g=1-y_B/4$。对 $1/(1-y(s)/4)$ 求导，得到
$$
 \frac1{1-y(s)/4}\le\frac1g-\frac{c_*^2(M-s)}{4U}.
$$
这里已用 $B_+\ge B$。对正数倒数用 Jensen，得
$$
 \int_0^M|Y-\mu|
 \ge c_* M\sqrt{B_+}\,\frac{g}{1-g c_*^2M/(8U)} .
 \tag{9}
$$

### 7.2 前缀的正交对比

定义 $\epsilon(s)=\operatorname{sign}(Y(s)-\mu(s))$，$s\le M$，以及
$$
 h(s)=\int_0^s\frac{\epsilon(v)}{T-v}\,dv,\qquad
 f(s)=
 \begin{cases}
  \epsilon(s)-h(s),&0\le s\le M,\\
  -h(M),&M<s\le T .
 \end{cases}
$$
对任意可积 $Y$ 交换积分次序，$\int Y f=\int_0^M|Y-\mu|$。固定已选符号后，对常量作同一运算可知 $\int f=0$。对 $(T-s)h(s)^j$ 求导，$j=2,4$，展开即得
$$
 \int f^2=M,\qquad
 \int f^4=M+4\int_0^M h^2-2(T-M)h(M)^2.
$$
记 $L=-\log(1-p),\ w=|h(M)|,\ u=-\log(1-s/T)$。在 $u$ 坐标下，$h$ 是斜率绝对值为一的折线，故 $|h(s)|\le\min(u,L+w-u)$。将平方上界乘 $Te^{-u}$ 积分，在 $r_1=(L+w)/2$ 处换支，得
$$
 \frac1T\int f^4\le G(w)=9p-16r_1e^{-r_1}+(8w-6w^2)(1-p).
$$
因此有下表的常数 $\nu_p$，满足 $\int(f^2-p)^2\le M\nu_p$。

| $p$ | .05 | .10 | .20 | .30 | .40 | .50 | .60 | .70 | .80 | .90 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\nu_p$ | .951 | .904 | .819 | .750 | .709 | .72 | .82 | 1.07 | 1.64 | 2.89 |

[四阶矩程序](review_peel.py)以 $L=2\operatorname{atanh}(p/(2-p))$ 的前 96 项和几何尾界给出 $L_-,L_+$。在 $[0,L_+]$ 上等分 128 段。对 $r_1e^{-r_1}$ 在两个可能端点用 21 阶 Taylor 下界，内部没有极小值。因为 $G''=4(2-r_1)e^{-r_1}-12(1-p)\ge-16$，每段取两端上界的最大值再加两倍段长的平方即可。

### 7.3 用带权切线差限制质量

写 $Q=H(H_{\rm eq}-H)$，$q=Q/T$。第 5.1 节 (5) 约去 $(a+1)U$ 后保留原切线差，有 $\int(Y+q)^2/(aU+Y)\le Q$。用 Cauchy，
$$
 \left(\int Y f\right)^2\le
 Q\int (aU+Y)f^2\le Q\left[aUM+\sqrt{E_c(M)\,M\nu_p}\right].
$$
最后一步用 $\int Y=0$，并在 $M$ 以后将 $Y$ 替换为 $\mu(M)$。这不改变 $\int Y(f^2-p)$，替换后的平方积分为 $E_c(M)$。与 (9) 合并，得到前缀质量 $pT$ 的必要条件
$$
 c_*^2 M\left(\frac{g}{1-g c_*^2 M/(8U)}\right)^2
 \le\frac QB\min(1,B/.18^2)
 \left(aU+\sqrt{\frac{y_BBU\nu_p}{M}}\right).
 \tag{10}
$$
如果式 (10) 失败，因为可在每段内部截取前缀，总剥离质量严格小于 $pT$。使用多个 $p$ 时无需假定判据本身单调。

第 3 节 $\Xi$ 的上界还可直接写为
$$
 \frac EU\le\frac{(a+1)Q}{1+Q/(UT)},\qquad
 \frac QB=\frac{D/B}{1+\sqrt{1+(D/B)B/(CU)}} .
$$
这是将 $H(G+\sigma)=U$、$H(g_*-G)=Q/T$ 代入。$Q/B$ 关于 $D/B$ 递增，关于 $B$ 递减。可用 $D=T^2(g_*^2-G^2)$ 上包 $D/B$，以 $1$ 封顶。上包 $aU$ 时，另取 $E_0\sqrt{t\chi U}-\chi U$ 并优化 $\chi U$。

### 7.4 随维数变化的切点

若剥离的初始切点 $c_*\ge\min(.12,1/r)$，在 $\alpha\in[a_0,h]$、$t\in[l,m]$ 的盒中
$$
 T\ge l/h^2,\qquad c_*^2 T\ge l\min(.12,h)^2/h^2.
$$
式 (7) 除以 $T$ 后、式 (8) 中的 $r_0^2,r_0^2/D'$ 上界以及式 (10) 均只需要这两项的下界。程序中的 $\min(.12,h)$ 总与 $l/h^2$ 配对使用。在 $a_0=0$ 时采用 $Y_i/U\le1$ 和 $D/B\le1$。另用
$a\le1/2+(3/2)\sqrt{3V/(UT)}$。其余步骤同第 6 节，最后用当前盒中 $H$ 的下界核对 $W/[D(1-1/(2H))]<.86$。

**统一结论。** 用第 4 节 $R=8$ 一档，在 $r\ge8$ 全域取 $\Delta=.68/N$，其余剥离条件同第 6 节。共 21,516 个叶盒，其中 89 个排除。每个剥离前缀有 $T_0\ge1.282497$ 和 $M/T\le.974263$。若 $V'<1/4$ 且 $D>0$，
$$
 \frac{W}{D(1-1/(2H))}\le .859922<.86 .
$$
特别地，第 6 节条件方差期望结论适用于上述随维数变化的切点。该比例上界没有检验例外组抽样或余组分解的支撑条件。

## 8. 核验入口与边界

~~~text
python -B review_layers.py
python -B review_local_mass.py
python -B review_centered_upper.py
~~~

第一项需要 SymPy。第二项检查水位参数，第三项使用现行分档并禁用旧前缀收紧。水位程序可把所需 $R$ 作为命令行参数，例如只核对 15。区间程序的通过条件、排除条件和分箱选择均使用有理数。参见[小方差日志](review_local_small1.log)与[分档记录](review_local_small10_2.log)。较早的统一前缀结果不用于当前证明。以上独立核查未重复运行全表的有限质量网格证书。
