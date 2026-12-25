# 用潜变量抽样和按总计数改变的层修正覆盖千维以上

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**工作定理。** 给定任意正整数预算 $n$，在任意欧氏几何和任意实目标下，
$$
             d\ge1000\quad\Longrightarrow\quad C(d,n)=E(d,n).
$$
本篇补上 $10\le r=d^{1/3}\le12$。更高维由[唯一高标签证明](ANCHOR_SHIFT_ZH.md)和其引用的各档组成。两个新步骤分别控制剥离的低标签和余组。前一步用两个非负方向实现负相关，同时限制每个抽样状态的偏差。后一步允许同一状态在不同整数总数上使用不同的校正幅度。两者都保持所有指定的一、二阶矩。

## 1. 目标与统一常数

设 $b=nE(d,n),\ \beta=b/n,\ \eta=1-b,\ \kappa=2b-1-\beta,\ N=r^2,\ z=N/n$。沿用[唯一高标签证明](ANCHOR_SHIFT_ZH.md)第 1 至 3 节的记号。若存在反例，可在仿射无关极值支持上取真实极值 $B_*=nC(d,n)>b$ 和同一份最近计数律。用[水位与等量轮廓](REVIEW_LAYERS_ZH.md)第 3、4 节及第 10 档局部常数，小预算 $z>.751$ 已解决。其余预算先试单方向判据。只需处理失败的情形，在其极值支持上另构造计数向量 $K$，使
$$
  K_i\in\mathbb Z_{\ge0},\qquad \sum K_i=n,\qquad
 \mathbb E[(K-x)(K-x)^\mathsf T]=b(\operatorname{diag}x-xx^\mathsf T/n).
 \tag{1}
$$
这会使原极值几何的平均误差严格小于其最近误差，排除反例。原稿的各合法分支给出反向不等式。

本档取 $e=.846,\ \Delta=.55/r_b^2$，其中 $r_b$ 为当前维数段左端。统一 $r\eta\le1.90$ 和 $1-\beta\ge1-.751/100$ 给出 $T<1.92 N<280$。记
$$
 \begin{gathered}
 \chi=1-T/n,\ C=T\chi,\ H=\sum t_i g_i,\ G=H/T,\quad U=H^2/C,\quad V=bC-H^2,\quad B=V-1/4+\Delta,\\
 \bar t=T/d,\quad g(t)=\eta-\kappa t/(1-2t),\quad H_*=Tg(\bar t),\quad
 Y_i=H(G-g_i),\quad E=\sum t_iY_i^2,\quad a=H(\eta-G)/U .
 \end{gathered}
$$
此处单独的 $E$ 表示能量，包络始终写 $E(d,n)$。用[同一中心剥离](RANGE_COST_ZH.md)的定义，$\Phi'(y)=B/c^2$，本档取
$$
 B_+=\max(B,.21^2),\qquad
 \Phi(y)=\frac B{B_+}\frac{y}{.161^2(1-.29y)},\qquad
 c=.161(1-.29y)\sqrt{B_+}.
$$
取 $\Phi(y)-m$ 的最大者。$m=\sum_{i\in I}t_i/U$，$I$ 表示例外，$J$ 表示余组，$T_0=T-Um$，$s_I=\sum_I t_iY_i$，$E_c=\sum_I t_iY_i^2+s_I^2/T_0$，$y=E_c/(UB),\ z_J=(E-E_c)/(UB)$。分母退化的 $B=0$ 有 $E=0$，此时 $I$ 取空，$m=y=z_J=0$。全程 $y+z_J\le e$。由 $.161^2(1-.29e)\ge .12^2(1-e/4)$，有原小方差证明所需质量界。[有理数计算](review_local_small10_2.log)对 $10\le r\le15$ 共 693 个叶盒、88 个排除，得到小方差时 $W/D_V\le.751530<301/400$。这里回归损失 $W$、等量方差损失 $D_V$ 及 $V'$ 的定义均沿用[小方差证明](REVIEW_LAYERS_ZH.md)第 6 节。

## 2. 用同一个极值支持同时限制尾目标和能量

[水位程序](guard_spread_water.py)沿用前一档式 (1) 至 (4) 的外包和二分，在每个留下的水位盒内证明只有最大目标在高组。以下只列新增限制。全部端点替换和导数方向另见[独立复核](REVIEW_AFFINE_ZH.md)第 1 至 2 节。

把尾目标补零到 $d$ 个。写 $x=t_i$ 为最大尾目标，$\mathcal V=d^{-1}\sum_j(t_j-\bar t)^2,\ s=(n-1)/d,\ e_i=\mathbb E_*K_i-B_*x$。星号期望取原极值上的最近计数。将[尾部交换式 (34)](FINITE_BRIDGE_ZH.md)在尾标签内求和，保留 $\sum_j(x-t_j)^2$ 并舍去 $-2\sum_j(x-t_j)e_j$，得
$$
 [1-s(1-2x)-2\bar t]e_i
  \ge (2B_*-1-B_*/n)(2x\bar t-\bar t^2-sx^2-\mathcal V).
 \tag{2}
$$
在已证 $s<1$ 时，左边系数至少为 $(1-s)(1-2x)>0$。由等量损失的有理恒等式有 $\mathcal V\le(1-2\bar t)^2V/(2d\kappa H)$。设 $\bar t\ge t_0,\ \mathcal V\le\mathcal V_+,\ s\le s_+$，则 (2) 右侧中括号除以 $x$ 后的下界为 $2t_0-(t_0^2+\mathcal V_+)/x-s_+x$。在当前检验区间取两端较小者，与零取大。用左侧系数的上包作分母，把所得 $2(1-x)e_i/x$ 下界放回[两坐标交换式 (29)](UNIVERSAL_GEOMETRY_ZH.md)。该式两边先除以 $B_*$ 再降到 $b$，单调性见其第 15.2 节。仅最大尾目标需要 (2)，其余尾目标继承最大值上界。

以 $t_i/T$ 取期望，设 $u_i=Y_i/U,\ q=H(H_*-H)/T,\ v=q/U,\ \rho=Tq/B,\ j=(1+a)S-a$。$S$ 是水位盒得出的 $(\eta-g_i)/(\eta+\sigma)$ 上包。由[前一档式 (6)](ANCHOR_SHIFT_ZH.md)和 $a-v=H(\eta-g(\bar t))/U>0$，
$$
 \mathbb E u=0,\qquad u\le j,\qquad
 \mathbb E\frac1{a+u}\le\frac1{a-v}.
$$
在 $(j-u)(u+l)^2/(a+u)\ge0$ 中取 $l=(a+j)v/(j+v)$，得
$$
       y+z_J\le (1+a)S\rho\,\frac{j}{j+v}.                    \tag{3}
$$
若 $j+v=0$，则 $u=0$。在 $1-2\rho$ 的每个子段同时保留此界、原费用和 $bC(1-F)<(1+a)^2(1-V/280)/(4J_0)$。令 $a_-$ 为所得下界与原 Jensen 下界及 $2y_0/S-1$ 的最大值。由 $T\eta^2=U(a+\chi)^2/\chi$，把 $a_-$ 截入 $\chi$ 的区间即得右端下界。分别除以 $\eta_+^2,(r\eta)_+^2$，下包 $T,T/N$。连同 $U=b-V/C,\ H\eta=U(a+\chi),\ C=H^2/U$，反馈两轮，重算费用。区间程序内的 dmin 始终下包按选定的 $T_b$ 定义的 $d_b$。

## 3. 例外组的两条构造

令 $p_i=(1-g_i)t_i$。要实现的例外边际是 $p_i$，异项协方差是 $-(\beta+g_i g_j)t_i t_j$。水位逐盒验证 $\beta+g_i g_j\ge0$。可以沿用[反号匹配](ANCHOR_SHIFT_ZH.md)第 4 节，另把负例外箱单独估计。或把 $g_i$ 截至正例外上界 $o_p$ 后排序再选块符号，恢复时多付 $(g_+-o_p)L_n$。第二种独立构造如下，完整不等式见[复核第 3 节](REVIEW_AFFINE_ZH.md)。

令 $g_*$ 是全低组最大的 $g_i$，有 $g_*\ge G>0$。将向量 $(\sqrt\beta,g_i)/(1-g_i)$ 旋转成两个非负分量
$$
 \frac{\beta+g_*g_i}{(1-g_i)\sqrt{\beta+g_*^2}},\qquad
 \frac{\sqrt\beta(g_*-g_i)}{(1-g_i)\sqrt{\beta+g_*^2}}.
$$
两列的逐列最大值平方和至多为 $R^2=\pi/b_-^2+\beta_++(-g_f)_+^2$。按列上界平方的比例抽一列，并除以选择概率的平方根。只需在同一组边际下实现一项 $-v_i v_j$，$0\le v_i\le Rp_i$。程序检查 $R\le1$。

设 $h\le c_i\le1,\ W_c=\sum c_i v_i,\ \mu_c\ge\sum c_i p_i,\ p_*\ge\max p_i,\ D_*\ge\max c_i p_i$。若 $0<W_c\le h(1-p_*)$，以概率 $c_i v_i/W_c$ 抽一个标签，令 $r_i=p_i-v_i+(W_c/c_i)\mathbf1_{\{i\text{被抽中}\}}$。$W_c=0$ 时取 $r_i=p_i$。否则寻找
$$
 2D_*\le \rho_c\le h(1-p_*),\qquad
 R^2\mu_c+D_*+\frac{\rho_c^2}{4\mu_c}\le\rho_c .               \tag{4}
$$
令 $u_i=c_i v_i/\rho_c,\ A_0=W_c/\rho_c>1$。加一虚号，取 $q_0\in[0,1],\ u_0=q_0(1-q_0)/A_0,\ A=A_0+u_0$。取 $q_i(1-q_i)=u_i(A-u_i)$ 的小根。由 (4) 及 $W_c+\rho_c^2/(4W_c)$ 在 $W_c\ge\rho_c$ 递增，$u_i\le q_i\le c_i p_i/\rho_c\le1/2$。总边际随 $q_0$ 连续，两端相差 1，可选成整数，且大于 1。由[固定大小定理](FIXED_SIZE_ZH.md)的 $\gamma=1$ 情形，得到总数固定、协方差异项为 $-u_i u_j$ 的二元律 $Y$。取
$$
       r_i=p_i+\frac{\rho_c}{c_i}(Y_i-q_i).
$$
两种构造都给出 $0\le r_i\le1,\ \mathbb Er_i=p_i,\ \operatorname{Cov}(r_i,r_j)=-v_i v_j$。前一种的加权和不变，后一种的加权和只差虚号，偏差至多 $\rho_c$。

给定 $r$ 后用[加权两两独立抽样](TWO_SIDED_WEIGHTS_ZH.md)式 (1)，合成各列后即有正确矩。取 $h=.15,.20,\ldots,1$ 且 $hg_+\ge g_f$，以 $g_i$ 在 $[g_f,g_+]$ 内的相对位置把 $c_i$ 从 $h$ 线性插到 1。由加权偏差 $\rho_c+\max(3,\sqrt{\mu_c+\rho_c}+5/4)$ 得到例外计数及权重的偏差对。各选择保留同一份律，回归仍用[同一中心剥离](RANGE_COST_ZH.md)第 6 节的二行线性方程。

## 4. 在每个条件状态内按层号修正

用[偏移舍入](SHIFTED_LAYERS_ZH.md)式 (15) 至 (17) 的 $D,D',m_\omega,B_0,P_\omega,P_0,G'_\omega,V'$。写 $\delta_\omega=(P_\omega-P_0)/T_0,\ p_0=P_0/T_0$，置
$$
 a_\omega=1+\min(.92\delta_\omega,.48\delta_\omega)/p_0,\qquad
 k\ell=\frac{T_0D\Lambda}f
       \left(a_\omega+\frac{t(k-P_\omega)}{P_0}\right)J .
 \tag{5}
$$
$\Lambda$ 用[有符号的中心移动](SIGNED_SHIFT_ZH.md)第 5 节同时替换这两个系数所得的值。默认 $t=0$，仍可用两种反向偏移。仅在整盒 $f>.21$ 且[两个斜率条件](REVIEW_AFFINE_ZH.md)第 4 节通过时取 $t=.7$。这时各状态的方差均为 $V'\ge1/4+f^2$。

取 $\xi=fm_\omega/(D\Lambda)$，在 $[-1,1]$ 求 $a_\omega s+(tf/P_0)(1-s^2)=\xi$。两端值包住 $\xi$。选符号 $J$ 均值为 $s$，条件整数层 $k$ 的均值为 $P_\omega+f(J-s)$，方差固定为 $V'-f^2(1-s^2)\ge1/4$。相邻整数律与外层两整数律混合即可。式 (5) 给出第一个所需矩 $\mathbb E[k\ell\mid\omega]=T_0m_\omega$。第二个所需矩的条件贡献除以 $T_0D\Lambda$ 为
$$
 a_\omega-\frac{\xi^2}{a_\omega}
 +\frac{[tf(1-s^2)/P_0]^2}{a_\omega}
 +\frac{tV's}{fP_0}.
$$
第一个斜率检验保证 $\mathbb Es\ge0$，因此平均达到或超过 $B_0/(D\Lambda)$。再令 $J,k$ 条件独立且均值分别为 $\xi/a_\omega,P_\omega$，保持方差 $V'$ 和第一个矩，第二个斜率检验保证平均不超过目标。混合后即得[式 (17)](SHIFTED_LAYERS_ZH.md)。小方差始终用 $t=0$ 的原方法。日志里 small 列的最大值还包含 $t=.7$ 的盒，只有 $t=0$ 时要求该量不超过 $.35$。

按 $\lambda=k/T_0$ 估计括号内的正振幅。在 $p\pm s_d/P_b$ 分段后，振幅上界为仿射函数，每段的振幅除以 $\lambda$ 为单调或常量，平方后除以 $\lambda$ 为凸，只需验端点。能量中保留 $(k-1)/k$。对[线性边权](LINEAR_CLIQUE_ZH.md)，$\sum x_i r_i=0$ 给出 $B_{\rm edge}=k\sum x_i^2(1+2r_i)\le k\max_i x_i$，故可用 $k_b(1-X)$ 下包对角总量。其余几何检验照上一档。程序检查每个层号与高标签余量，固定总数后余组和锚点全部满足 (1)。

## 5. 精确区间和独立核对

[重放入口](replay_affine.py)独立核对十段在 $(1/r,z)$ 上的总面积 $751/60000$。[水位](guard_spread_water.py)与[余组](guard_affine_shift.py)分别使用有理叶盒并核对体积。以下数字取自修正后运行。每个叶盒对可用几何判据取小，最后一列为一段内这些比值的最大上包。

| $r$ | $z$ | 水位盒 | 余组盒 | 余组排除 | 判据比值上界 |
|---|---|---:|---:|---:|---:|
|10–12|0–.13|13470|1012|68|.999874|
|10–12|.13–.25|7144|1303|77|.999997|
|10–12|.25–.425|14492|636|59|.999928|
|10–12|.425–.55|7921|758|60|.999996|
|10–12|.55–.615|8056|532|49|.999956|
|10–12|.615–.67|4311|812|56|.999993|
|10–12|.67–.70|2310|1360|68|.999976|
|10–10.5|.70–.73|1193|1329|73|.999978|
|10.5–12|.70–.73|1193|507|58|.999346|
|10–12|.73–.751|1517|1634|95|.999973|

共 61,607 个水位盒，其中 6,408 个排除，9,883 个余组盒，其中 663 个排除。复核改正了负权重能量系数、空箱时的质量上包和 $G_0<0$ 时 $D'/D$ 的下界。第 12 档与本档各自的修正后完整输出与修正前一致。标准库 Fraction 全程重放与 gmpy2.mpq 的206 行区间输出在统一大整数显示后相同。两者共用一套区间公式。

局部有理检验核对 278 组交换与调和平均、1,474 个潜变量异项、20,628 个旋转恒等式、8,856 组仿射矩和 22,950 个振幅上界。另一套独立检验另行核对局部公式。原始矩重建在 147 个轮廓上展开 343 个例外状态、2,315 个计数层、9,236 个整数原子、1,519 个原始矩条目。72 个轮廓使用斜率，其中 49 个有例外，另有 9 个小方差例子。样例核对具体构造，连续覆盖由证明和区间重放承担。

## 6. 准确起点

取 $n=137,p=74$，有 $136\cdot74\cdot63-(1000-137-74)^2=11511>0$。固定这个 $p$ 所得分支随 $n$ 递增。$n=136$ 的实变量上包尚未超过 999。由[起点推论](RANGE_COST_ZH.md)第 7 节，
$$
 \boxed{\displaystyle T_n=\left\lceil n-1+\max_{2\le p\le n-1,\ p\in\mathbb Z}
       \{p+\sqrt{(n-1)p(n-p)}\}\right\rceil \quad(n\ge137).}
$$
