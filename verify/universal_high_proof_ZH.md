# 高维证明的前提、分段和依赖

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**核查范围。** 第 2 至 5 节整理 $r=d^{1/3}\ge10$ 的上界。第 1.1 节另列 $7\le r\le10$ 的连续分段、各自的小方差证明和[中心化校勘](universal_high_center_ZH.md)。各档以原来的分段证明和有理区间重放为依据。本页另核对引理之间传递的常数、覆盖域和代数恒等式。原 $C(d,n)\ge E(d,n)$ 的构造不变。

## 1. 闭区间的分工

置 $N=r^2,\ z=N/n$。预算 $n\le3$ 见[基础列](universal_base3_proof_ZH.md)。$n\ge4$ 时各档的 $z\ge z_0$ 统一由[纯代数水位起点](universal_high_water_ZH.md)处理。以下各行只需 $0<z\le z_0$，程序在左端额外包含极限 $z=0$。同一端点选任一档均可，邻档的 $z_0$ 不必相等。

| $r$ | $z_0$ | 主证明 | 分段水位叶盒 | 余组叶盒 | 判据比值上界 |
|---|---:|---|---:|---:|---:|
|10–12|.751|[仿射层](AFFINE_SHIFT_ZH.md)|61,607|9,883|.999997|
|12–15|.728|[锚点交换](ANCHOR_SHIFT_ZH.md)|13,280|11,456|.999992|
|15–18|.706|[带符号移动](SIGNED_SHIFT_ZH.md)|4,688|39,128|.999999|
|18–20|.692|[预算分段](SECTOR_COST_ZH.md)|2,152|4,250|.999935|
|20–25|.685|[同一中心](RANGE_COST_ZH.md)|统一档|3,893|.999979|
|25–30|.673|[同一中心](RANGE_COST_ZH.md)|统一档|153|.994271|
|30–$\infty$|.666|[剩余能量](RESIDUAL_LAYERS_ZH.md)|统一档|1,460|.999914|

统一水位表取自[水位核查](REVIEW_LAYERS_ZH.md)第 4 节和[重放](shm_high1_12_review_local_mass.log)。最后三行的相应统一水位叶盒数为 1,610、1,617、1,979。前四行另用 10、6、5、5 个子区域，$10\le r\le12$ 的 $.70\le z\le.73$ 又按 $r=10.5$ 分开。重复的水位计算不计入余组叶盒。本表记录的比值是各叶盒选用其充分判据后取的最大上包，未要求同一判据在整档都成立。

第 30 档使用 $z_0=.666$，这使它也可接入统一水位表。原[局部参数程序](guard_local_mass.py)接受 $z\le2/3$，其 110 个盒和[原回执](shm_high1_6_guard_local_mass.log)可作交叉核验。第 30 档余组程序实际只需要
$$
 T\ge405,\ C\ge270,\ H\ge15.5,\ U\ge.895,\ b\ge.936,\ \kappa\ge.87,\quad
 \beta\le(2/3)/900,\quad |g_i|\le1.90/30,\quad
 \beta+g_i^2\le3.61/900,\quad \tau\le.12,\quad V\le10.72 .
$$
统一水位表第 30 行逐项蕴含这些界。固定剥离容差 $.61/900$ 可由逐点容差 $.42/r^2$ 放宽，$.78\le.785$。因此第 30 档本身覆盖到无穷。第 60 档[768 段回执](shm_high1_5_guard_shifted.log)是重叠核验。它的[公共舍入引理](SHIFTED_LAYERS_ZH.md)仍然需要。

### 1.1 第七至第九档的衔接

[全表工作稿](FULL_TABLE_ZH.md)第 8 节的 77,881 个矩形采用 $d=729$ 分界，因此只要求从 $r=9$ 起连续覆盖。[第九档](REVIEW_R9_ZH.md)在 $[9,9.4]$ 和 $[9.4,10]$ 上分别用 15、12 片覆盖至 $z=.772$。[第八档](REVIEW_R8_ZH.md)的四条带以 $8,8.125,8.375,8.625,9$ 为端点，共 72 片，依次覆盖至 $z=.789,.786,.780,.775$。这四个分界和第九档的 $.772$ 均已核对可接入纯代数起点，见第八档复算及水位复算。若 $V'<1/4$，这两档分别用[第八档补证](universal_high_small8_ZH.md)和[统一小方差证明](universal_high_small_ZH.md)，得 $W\le D_V/2$。

[第七档](REVIEW_R7_ZH.md)在 $7\le r\le8$ 用 52 片覆盖 $0\le z\le.81$，另有 61 个水位叶排除 $.81\le z\le.823$。再往上由[原水位起点](WATER_ONSET_ZH.md)与小预算列处理。[前置重放](review_r7_pre1.log)核验了最后两步及原小方差的 2,154 叶。[完整入口](review_r7_check.py)同时核对全域前置、[共同分片](review_r7_continuous.py)和[加强分片](review_r7_low.py)的参数与回执。两种入口都用分片的未取整常数 $\delta_\nu=\min((\Delta N)_+,.76)$，取 $\widehat\Delta=\delta_\nu/R^2$，其中 $R$ 是分片左端。

在这 52 片上可改用[十次小方差比较](universal_high_small7_ZH.md)，只在推质量上界时将容差减到 $\delta_\nu/r^2$。得到 $T_0\ge5.205707,\ M/T\le.796232$，且 $V'<1/4$ 时 $W\le.67D_V$，足以作相邻层插值。这里按第七档的界计算，不套用 $r\ge8$ 的 $1/2$ 系数。原前置中的 $T_0\ge2.515544,\ M/T\le.880888,\ W\le.693829D_V$ 使用较宽的全域常数，仍可独立使用。

具体在[单位斜率程序](review_band6_slope.py)中，两个第七档入口都安装[公用回归损失](review_r8_signed.py)，同一外层盒取 $d_{\min}=d_b$。若开启单位斜率，必有
$$
 B_0(1-y_1)>\widehat\Delta+d_b/4+f_0^2(1+d_b),\qquad f_0=.19,
$$
其中 $B_0$ 是 $V-1/4+\widehat\Delta$ 的盒下端，$y_1$ 是分片费用比例的盒上端。故 $V'\ge[B_0(1-y_1)+1/4-\widehat\Delta]/(1+d_b)>1/4+f_0^2$。当 $V'<1/4$ 时只能走零斜率，程序另验符号均值绝对值至多 $.64$，与 $.19+(.25-.19)(.64)^2\le.215$ 相接。分片水位还给出 $\tau<1/3$，故校勘后的中心化引理适用。由此可将连续证明从 $d=729$ 延伸至 $d=343$。这条备选路线和第 8 节的有限表净补格数不重复相加。

## 2. 进入水位区间之前

令 $b=nE(d,n),\eta=1-b,\beta=b/n,u=1-\beta,\kappa=u-2\eta,\theta=\eta/u$。由[等量投影](PROJECTIONS_ZH.md)第 1、2 节，$0<\theta<1/2,\ (d+1)\theta\le n$，且任一 $t\in[0,\theta]$ 的等量低组方差至少为相应的整数方差下界。按[水位构造](WATER_ONSET_ZH.md)第 1 节选择 $\sigma,\tau$。在低组取 $g_i=(\eta-u t_i)/(1-2t_i)$，高组取 $-\sigma$，有 $\sum x_i g_i=0$。

先使用[统一水位脚本](review_local_mass.py)的 preliminary。该步骤只用合法相邻层和 $r,z$ 的范围，不假定单方向失败。它给出 $r\eta\le1.90,\ b>.80,\ \theta<1/4$，并检验
$$
 2(1+\sigma_*)\,2\theta(1-\theta)<1,\qquad \beta+\sigma_*^2<b^2,
 \qquad \sigma_*=\eta/(1-2\theta).
$$
所以[正目标拆分](universal_high_water_ZH.md)和[固定总数几何](UNIVERSAL_GEOMETRY_ZH.md)第 10.1 节第二条可先用。设
$$
 F=\sum_i x_i g_i^2/b,\qquad
 J_*=\frac{1-(2bn-1)^{-2}}4 .
$$
全低目标只能为均匀轮廓，可直接无放回抽样。若低组 $H=\sum t_i g_i=0$，高组质量为正，则 $\sigma=0$ 且正低目标全在 $\theta$，故 $F=0$，由 preliminary 的极差检查通过。其余只需考虑
$$
 b(1-F)<\frac{(\eta+\sigma)^2}{4bJ_*},\qquad H>0 .                \tag{1}
$$
这里正端点严格不等式也包含 $F\ge1$，后续的等量替代和异质项估计会给出 $F<1$。

第 10、12 档直接对 $J_*$ 取外包。第 15 档余组取较小的 $[1-1/(bn)]/4$。第 15、18 档的分段水位、第 18 档及更高档的余组和统一水位脚本都可用
$$
 j(v)=\tfrac{14}{15}t^2(1/2-3t/4+t^2),\qquad
 t=.7-v,\qquad v=1/(bn-1).
$$
因 $bn\ge4$，有 $j(v)\le j(0)=.21266<12/49\le J_*$。单调性由 $1-9t/4+4t^2>0$ 得到。故这些程序用到的失败条件均由式 (1) 推出。若沿此顺序组织证明，只需要旧 $j$ 的数值外包和双方向论证中实际调用的代数部分，初始单方向成功分支已由几何判据处理。

## 3. 水位到余组的常数

写 $T=\sum t_i,\ A=n-T,\ C=TA/n,\ G=H/T,\ U=H^2/C,\ V=bC-H^2$，低组补零至 $d$ 个。由 $h(t)=tg(t)$ 凹及 $H>0$，有 $T/d<\theta$。因此
$$
 T/N\le \frac{1.90}{1-z_0/R^2}<2 .
$$
第 10、12、15 档分别有 $T<280,435,620$。这三个常数用于从 $V$ 反推 $U/b$。不要在 $r$ 无界的档位使用有限上端点。

[等量替代](REVIEW_LAYERS_ZH.md)第 3 节取 $T'\le T$。程序三维盒的第三坐标是 $T'/N$。真实 $T/N$ 的上界需加入守恒式给出的增量。取 $m=\eta-G,\ D=\eta+\sigma,\ x_*=\eta-g(T/d)$，则 $0<x_*\le m<D$。以 $t_i/T$ 为概率，$X=\eta-g_i$ 满足 $\mathbb E(1/X)\le1/x_*$。对 $(D-X)(X-q)^2/X$ 用 $q=x_*(D-m)/(D-x_*)$ 可得 $\operatorname{Var}(X)\le(D-m)(m-q)$，所以 $bF\le n\sigma(\eta-q)$。令 $t'=q/(\kappa+2q)$，等量替代的 $T'=dt'$ 和 $\lambda=\sigma/\sigma'$ 满足
$$
 0<\lambda\le1,\qquad
 U=\lambda^2 U'\frac{1-(T-T')/(n-T')}{1+(T-T')/T'} .
$$
由此恢复 $T,C,U,H$ 的界。把 $D$ 和 $m$ 还原为原有记号后，$U'$ 的必要条件就是四次 Bernstein 排除式。未能排除的区间仍需逐盒核对下界和上界。第 10、12 档还在原极值支持上使用交换式。此时反例必须给出**同一个极值支持和同一份最近计数律**，因此逐点交换和尾方差界可同时使用。构造推出矛盾的计数律无须与最近计数律相同。若 $(n-1)/d<1$ 尚未证实，则第 10 档尾方差交换的额外下界取零，见[水位程序](guard_spread_water.py)的 extra。

设 $\ell_-$ 是异质项最大点的下包。第 10 至 25 档将式 (1) 中的系数下包为 $J_0$，以
$$
 L=\frac{(3/2-\ell_-)^2}{(1+2\ell_-)J_0}
$$
向上取整作为余组方差上界。令 $q_0=(3-2\ell_-)/(1+2\ell_-)$，$\mathfrak d=q_0 V-(1+q_0)E/U$，[同一中心](RANGE_COST_ZH.md)第 2 节得到
$$
 V+\mathfrak d<L\left(\sqrt{1-V/(bT)}+\sqrt{\mathfrak d/(bT)}\right)^2.
$$
$L<bT$，作为 $\sqrt{\mathfrak d}$ 的二次式，其判别式为 $4(L-V)$。故 $V<L$，并可用该节式 (4) 代价上界。此处 $E=\sum t_iH^2(G-g_i)^2$ 表示能量。记固定容差 $\widehat\Delta=\delta_\nu/r_b^2$，$r_b$ 为当前区域左端。第 10 档拆成两条的区域中，第二条须用 $r_b=10.5$。余组变量为 $(V-1/4+\widehat\Delta,y,x)$，其中 $x$ 是例外质量占其上界的比例。完整体积为
$$
              (L-1/4+\widehat\Delta)e_\nu .
$$
[接缝核验](universal_high_seams.py)由日志体积反求 $L$，分别把打印的 $b_-,\ell_-$ 与两者加 $10^{-6}$ 代入，给出宽度小于 $10^{-4}$ 的夹逼。26 个分段均在相应区间内，且满足 $10^{-10}$ 格点约束。第 20、25、30 档没有这两项打印精度损失，可直接精确重算体积。见记录。

## 4. 剥离、激活和回归的接合

**相邻整数下界。** 等量方差需用[式 (9)](PROJECTIONS_ZH.md)，该式在原笔记第 4.1 节由第 2 节推出。令 $P_*=T-dh(T/d),\ k=\lfloor P_*+1/2\rfloor$。因 $H>2$，
$$
 k\ge bT-1/2>1,\qquad k+1\le T-H+3/2<d\theta\le n,\qquad
 d\theta\le db\theta/(1-\theta).
$$
故 $p=k,k+1$ 两个平方的零点 $p/(db+p)$ 均不超过 $\theta$，足以使用该式。令 $a=P_*-k+1/2$，加权后保留 $a(1-a)$，得到[小方差引理](universal_high_small_ZH.md)第 6 节所用的半整数距离界。

**质量界。** 第 10 至 25 档使用[同一中心剥离](RANGE_COST_ZH.md)第 3 节，第 30 档使用[顺序剥离](RESIDUAL_LAYERS_ZH.md)第 2 节。两条都给 $\widehat m=M/U\le\Phi(y)$。在极大化势函数时，$T_b-U_+\Phi(e_\nu)>2\tau$ 先保证余组不会因一次移动变空。若 $B=0$ 或 $E=0$，取空例外组，退化比例取零。用当前水位档 $\nu$ 的 $\Delta_s=\delta_\nu/r^2$ 代替固定剥离容差，只限于分析小方差。此时 $B_s=V-1/4+\Delta_s$，有 $E\le e_\nu U B_s$ 和 $D_V\le B_s$。保持同一个例外组，原质量上界随 $B$ 增大而减小，故仍可用 $B_s$。特别是第 12 档无需把 $.51/144$ 和 $.55/r^2$ 强行排出大小顺序。详见[单变量证明](universal_high_small_ZH.md)。

**激活。** 低组 $2p_i\le2(1+\sigma)\tau<1$。用 $g_c=\min(g_+,\sqrt{\pi-\beta})$ 归一化时，$\beta=b/n$ 取实际值，$\pi$ 是 $\beta+g_i^2$ 的统一上界。第 15 至 25 档在可能出现异号相减时需要 $(1+\beta/g_c^2)^2<2$。接缝核验用 $\beta_+$ 和 $\pi,g_+$ 的保守下包核对。第 30 档取 $\pi=3.61/900,\ \beta_+=(2/3)/900$，也满足同一比较。第 10、12 档的核非负由每个水位盒内的 $-g_+g_f\le\beta_-$ 推出。合并盒后保留该结论，不能随意把来自不同盒的 $g_f$ 和 $\beta_-$ 拼接重证。取第 10 档的潜变量方案时，旋转可使用所有低标签中的最大 $g_i$，见[仿射层](AFFINE_SHIFT_ZH.md)第 3 节和[独立复核](REVIEW_AFFINE_ZH.md)第 3 节。所有要同时限制的线性和都取自同一抽样律。

**回归。** 设 $T_0=T-M,\ m=M/U,\ y=E_c/(U\widehat B)$，$T_b,U_+$ 为当前已选的确定性界。用 $P_b=T_b-U_+m$，定义
$$
 d_b=2\sqrt{\frac{my\widehat B}{T_bP_b}}+\frac{mV}{T_bP_b},\quad
 V'\ge\frac{V-y\widehat B}{1+d_b},\quad
 f^2=\max\left(f_0^2,\frac{V-y\widehat B}{1+d_b}-\frac14\right).
$$
程序的 dmin 只下包主动选取的 $d_b$。带符号的真实回归分母可更小。每次局部更新 $T_b$ 后，在计算 $f$ 的两侧界时保持同一 $T_b$。若 $f>f_0$，则 $V'\ge1/4+f^2$。若 $V'<1/4$，有 $f=f_0$，[小方差引理](universal_high_small_ZH.md)给出 $W\le D_V/2$ 及可行的精确条件方差。

## 5. 层内校正与高组

第 10 档使用层号斜率 $.7$ 时，先检查整个盒 $f>.21$，且两个斜率条件都通过。设 $D=u-2G_0$，$\lambda=D'/D$。程序给 $\lambda$ 的下界为
$$
 1-\frac{\eta_+-\min(0,G_{0,-})}{D_b P_b}.
$$
该下界严格为正，因为 $P_b\ge3$，分子至多 $2g_+\le.332$，$D_b\ge1-.751/100-2(.166)>.66$。因此第一条斜率条件允许反推其另一因子为正。取状态振幅 $a$、$s=.7/P_0$、$c=fm_X/(D\Lambda)$，上端律选择 $\xi\in[-1,1]$ 使 $a\xi+sf(1-\xi^2)=c$。设 $J$ 是条件均值为 $\xi$ 的符号，$Z=k-P_X$，则
$$
 \mathbb E[(a+sZ)J\mid X]=c,\qquad
 \mathbb E[Z(a+sZ)J/f\mid X]
  =a-c^2/a+[sf(1-\xi^2)]^2/a+sV'\xi/f .
$$
下端律令符号和整数层条件独立，第一矩不变，第二矩为 $sV'c/(af)$。这两条符号恒等式对接[仿射层复核](REVIEW_AFFINE_ZH.md)第 4 节的两侧估计。若斜率回到零，才使用 $f_0b_1\le.35$ 的校验。故第 10 档回执中部分 small 大于 $.35$ 不影响小方差分支。第 12 至 25 档直接通过 $.35$，第 30 档通过 $.28$。

余组边际与边权由[偏移舍入](SHIFTED_LAYERS_ZH.md)式 (15) 至 (17) 还原。**中心化需采用[校勘后的证明](universal_high_center_ZH.md)**。若 $\bar w$ 表示 $\omega$ 加权均值，正确关系是 $\bar w=(\ell/D-1/(DH))\bar Z$。校勘保持原 $3o$ 系数，每档均有 $\max t_i\le\tau<1/3$。各叶盒另验 $3o<1,\ 2oA_w<1$，进而可用同一组极差和能量上界。[线性边权](LINEAR_CLIQUE_ZH.md)、[两方向](TWO_CONTRASTS_ZH.md)和所用的[切片](SLICE_PRECISION_ZH.md)、[锚点](ANCHOR_PRECISION_ZH.md)充分判据按各档程序选择。统一比值上包只汇集已通过的叶盒。

最终令 $J=n-\sum_{\rm low}B_i$。单个高标签直接取 $J$。若有多个高标签，程序保证 $0\le J\le2A/(3\tau)$，第 30 档给更强的 $J\le A/(4\tau)$。取 $W_h=A/\tau\ge3J/2$。当 $J\ge3$，[实容量引理](SHARP_CAPACITY_ZH.md)式 (2) 的左减右在 $W_h=3J/2$ 为
$$
 J[3(J-2)^2-(J-3)^2]>0,
$$
并随 $W_h$ 递增。$J=0,1,2$ 直接可取。用每个高标签的实容量 $x_j/\tau$ 条件拆分。已由低组的矩确定
$$
 \mathbb E J=(1+\sigma)A,\quad
 \mathbb E[J(J-1)]=(u+2\sigma)A(A-\tau),\quad
 \mathbb E[B_i J]=t_iA(u-g_i+\sigma).
$$
代回条件拆分公式，任意异项的原始误差矩为 $-\beta x_i x_j$，对角为 $b x_i-\beta x_i^2$。这在原极值支持上已足以排除严格反例。无须主张每个任意轮廓均满足极值交换式。

## 6. 核验边界与入口

* [高维清单](high_fraction1.json)和[域核验](high_domains.py)负责冻结输入和分段覆盖。与本页直接相关的余组回执为[第 10 档](shm_high1_31_replay_affine.log)、[第 12 档](shm_high1_0_guard_anchor_shift.log)、[第 15 档](shm_high1_1_guard_signed_shift.log)、[第 18 档](shm_high1_2_guard_sector_cost.log)、[第 20、25 档](shm_high1_3_guard_range_cost.log)、[第 30 档](shm_high1_4_guard_residual.log)。
* [代数核验](universal_high_algebra.py)用 SymPy 在有理函数域中另验 30 个恒等式，覆盖等量传递、相邻层平方、判别式、整数上包、调和平均、仿射两个端点和高组还原，见记录。
* [接缝脚本](universal_high_seams.py)、[小方差脚本](universal_high_small.py)和[解析起点脚本](universal_high_water_check.py)只需标准库。前者检查接缝，后两者各自证明文中列出的标量估计。[中心化脚本](universal_high_center_check.py)另需 SymPy，其中有限样本只作回归检查。
* 上述独立检查没有重新实现水位、激活、费用以及固定大小几何的所有区间引擎。每个区间叶盒的正确性仍取决于对应解析论证和原程序，完整重放与本页的交叉核对各自承担不同部分。

~~~text
python -I -S -B universal_high_water_check.py
python -I -S -B universal_high_small.py
python -I -S -B universal_high_small7.py
python -I -S -B universal_high_small8.py
python -I -S -B universal_high_seams.py
python -B universal_high_algebra.py
python -B universal_high_center_check.py
~~~
