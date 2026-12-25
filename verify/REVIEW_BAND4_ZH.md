# 固定整数对的水位与轴向验证

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)  
> 以[共同中心及替代参数](REVIEW_CENTERED_ZH.md)和[余组中心校勘](REVIEW_SHIFT_CENTER_ZH.md)为准。

对第 18 版的有限缺口，[已核合表](review_band4_cover2.csv)中有七个完整格。$(121,29)$ 属第四档，$(127,30),(132,31),(138,32),(144,33)$ 与[第五档四片](review_band5_joint4.csv)合并后，该档剩余为零。另外两个固定格 $(150,34),(156,35)$ 与第四片重叠。下文第 1 至 3 节给出这七格的证据，第 4 节以后是低维加强。

## 1. 整数预算和相邻分支

取 $r=d^{1/3},N=r^2,z=N/n,b=nE(d,n)$。给定 $(d,n)$ 后，用整数立方找 $R\le r<R'=R+10^{-4}$，再把 $R^2/n$ 向下、$R'^2/n$ 向上取整到 $10^{-10}$，记为 $x,z_+$。[相邻分支](review_band5_exact.py)计算 $b\in[b_-,b_+]$，区间宽度至多 $10^{-8}$。另在[合表程序](review_band4_cover.py)用整数平方不等式逐支复核。具体地，对 $2\le j\le\min(n,\lfloor d/2\rfloor)$ 置
$$
 D=d-2j+1,\quad A=j[2n(d-j)-D],\quad
 Q=jD[4(d-j)n(n-j)+jD].
$$
检查 $[A-2nd(j-1)b_+]_+^2\le Q$，并检查 $b_+\ge\max(1-(n-1)/d,n/(2n-1))$。下端要么不超过线性分支，要么对某一支 $A-2nd(j-1)b_-\ge0$ 且平方至少为 $Q$。

[水位入口](review_band4_water.py)取
$$
 \eta_+=1-b_-,\quad\beta_+=b_+/n,\quad
 \theta_+=\eta_+/(1-\beta_+),\quad
 \sigma_*=\eta_+/(1-2\theta_+),\quad
 J_0=\tfrac14[1-(2b_-n-1)^{-2}].
$$
其中 $J_0$ 向下舍入。每格先验 $2(1-\theta_+)^2\ge1,\ \beta_++\sigma_*^2<b_-^2,\ 3b_->1+\sigma_*,\ (\eta_++\sigma_*)^2<4b_-^2J_0$。由[固定总数几何第 13 节](UNIVERSAL_GEOMETRY_ZH.md)得二元拆分。下文沿用[第五档](REVIEW_BAND5_ZH.md)的等量插值。该处只需 $\bar t\le\theta_+<2/5$，因为 $[1-(2-u)\bar t]/(u\bar t)>3/2$ 等价于 $\bar t<1/(2+u/2)$，且 $0<u\le1$。各水位叶另验 $H>1$。

记 $a=1/R',h=1/R$。在[水位外包](review_band7.py)中以 $R'(1-b_-)$ 向上取整为 $E_+$，以 $R(1-b_+)$ 向下取整加强 $E_-$，取 $u\ge 1-b_+/n$，并将 $b$ 的上下包和整数分支求交。只剖分 $T'/N\in[0,2]$。相邻分支、$r,z$ 和所有低标签实质量均保留各自的外包。早期调试的 $J_0$ 在 $(1/n)/(2b_- -1/n)$ 中误将 $1/n$ 换成了 $\beta_+$，已修正。旧试算不计入结果。下列七格均用修正后的公式重新计算。

## 2. 唯一高标签时保留交换分母

先沿用[第五档第 2 节](REVIEW_BAND5_ZH.md)估计额外高标签数，得到唯一高标签 $A_*=n-T$。设 $T'/N\ge l,T/N\le r_+$，则
$$
 T_+=r_+/a^2,\quad A_-=n-T_+,\quad A_+=n-l/h^2.
$$
程序检查 $0<A_-\le A_+$。取最大尾目标 $t=\max_i t_i\in[e,c]$，令 $I=1/(A_-+e)$，$\eta_-\le\eta\le\eta_+$，$s_-\le\sigma\le s_+$。只对这个最大者使用[附加交换项](REVIEW_AFFINE_ZH.md)第 1 节，再将所证的上界用于整个尾组。由[第六档](REVIEW_BAND6_ZH.md)及[锚点式 (2)](ANCHOR_SHIFT_ZH.md)，左侧除去 $t$ 后下包为
$$
 L(e,c)=2b_\diamond(1-I)-\kappa_+c+\operatorname{extra}(e,c),
 \quad b_\diamond=\begin{cases}b_-&I\le 1,\\b_+&I>1.\end{cases}
$$
右侧上包为
$$
 \eta_+ +\sqrt{b_+[I-1/n]_+
                   [1-4b_-e/(1+e/A_-)]_+}.
$$
若 $eL$ 严格大于该上包，整段 $[e,c]$ 排除。还可将交换式除以 $\eta+\sigma$。令 $v=t/(\eta+\sigma)$，试探 $v\ge v_0$ 时取 $e=v_0(\eta_-+s_-)$。由于
$$
 \frac1{A_*+t}-\frac1n=\frac{\sigma^2}U\frac{1-t/T}{1+t/A_*},
$$
可取
$$
 w=\sqrt{\frac{b_+}{U_-}
       [1-4b_-e/(1+e/A_-)]_+\frac{[1-e/T_+]_+}{1+e/A_+}}-1 .
$$
只要 $v_0 L>1+\max(ws_-/(\eta_++s_-),ws_+/(\eta_-+s_+))$，就可把 $v$ 的上端移到 $v_0$。两种二分各 11 步，交替三轮。回代得
$$
 S=\min(1,\kappa_+v_+/(1-2c)),\qquad
 g_f=\max\{(1-S)\eta_- - S s_+,(\eta_--(1-b_-/n)c)/(1-2c)\}.
$$
每个水位叶还验 $-\eta_+g_f\le b_-/n$，保证低标签配对符号。完整实现在[交换程序](review_band6_anchor.py)的固定预算分支。

## 3. 第一轮完整证书

本节保留首轮重放的参数和输出，供核对水位及轴盒。首轮小方差的前缀假设不能直接用于同一最终中心。当前小方差与替换后的逐叶重放见第 11 节。

每个整数对顺序验证初步条件、水位、小方差、四维轴盒。[主入口](review_band4_axis.py)使用名义切点 $.16$、真实切点 $.185$、衰减 $.29$、位移八段。小方差的体积为
$$
 (1/R-1/R')(z_+-x)(2-T'_0)\,10.5
$$
其中 $T'_0$ 表示从水位汇总得到的 $T/N$ 下界。轴盒取 $(B,y,x_m,\chi)$，$x_m$ 是实际例外质量与上包之比。水位支只选固定整数对，不使用新区间外的导数界或其他整数预算。每格均验四维叶体积之和恰等于初始体积，原始有理数和净覆盖见核查记录。

| $(d,n)$ | 水位叶 | 小方差叶 | 轴叶 | 轴排除 | 轴深度 | 小方差比上包 | 轴精度比上包 |
|---|---:|---:|---:|---:|---:|---:|---:|
| [121,29](review_band4_remote_121_29_1.log) | 62 | 34 | 13830 | 3996 | 27 | .997996 | 1.000000 |
| [127,30](review_band4_remote_127_30_1.log) | 61 | 30 | 4976 | 1467 | 23 | .997982 | .999991 |
| [132,31](review_band4_remote_132_31_1.log) | 62 | 30 | 7793 | 2214 | 24 | .987432 | 1.000000 |
| [138,32](review_band4_remote_138_32_1.log) | 62 | 29 | 4224 | 1212 | 22 | .985970 | .999991 |
| [144,33](review_band4_remote_144_33_1.log) | 59 | 27 | 2536 | 820 | 20 | .981092 | .999988 |
| [150,34](review_band4_remote_150_34_1.log) | 58 | 25 | 1842 | 633 | 17 | .986655 | .999978 |
| [156,35](review_band4_remote_156_35_1.log) | 58 | 25 | 1476 | 488 | 16 | .967175 | .999986 |

轴精度比的原始有理数逐叶要求 $\le1$。日志显示 1.000000 仅表示向上舍入至百万分位的结果。宽度为 $1/320$ 的四份第二次计算与此处覆盖重复。参数核对检查全部 11 份成功日志的原始整数对和计算参数。[复算程序](review_band4_replay.py)的 check 模式复核结构和参数，replay 模式重算所有叶，并逐行比较除运行时间、进度和缓存统计外的信息。重放命令示例如下。

~~~text
python -B review_centered_bridge.py replay review_centered_bridge1.json fixed-121-29
~~~

第一轮的 110,27 在深度 64 仍有精度比约 1.00604 的小盒，未计入结果。

## 4. 利用有限支持收紧水位

写 $c=n/d,\ u=1-b/n,\ \eta=1-b,\ \theta=\eta/u,\ \kappa=u-2\eta$。本节验证 $0<\theta\le n/(d+1)<c<1/2$。在给定水位 $\sigma$ 下，记
$$
 \tau=\frac{\eta+\sigma}{u+2\sigma},\qquad
 w=\frac{1-\sqrt{1-2\tau}}2,\qquad
 g(t)=\frac{\eta-ut}{1-2t}.
$$
对每个低目标 $0<t\le\tau$，有
$$
 t(g(t)+\sigma)=(u+2\sigma)\left(w^2-\frac{(t-w)^2}{1-2t}\right).
$$
若有高标签，低目标数至多 $d$。水位处满足 $n\sigma=\sum_{\rm low}t_i(g_i+\sigma)$，所以
$$
 c\sigma\le (u+2\sigma)w^2,\qquad
 p(w,\theta):=2cw-(2c+1-2\theta)w^2-c\theta\le0.                 \tag{1}
$$
这里用了 $\tau=2w(1-w)$。先将水位从 $0$ 增加到 $\eta/(1-2\theta)$，相应的 $w$ 增加至 $\theta$。因 $p(\theta,\theta)=\theta(1-2\theta)(c-\theta)>0$，右端点处有高标签时，低组的总贡献严格小于 $n\sigma$。若无高标签，凹函数 $t g(t)$ 的 Jensen 界及 $\theta\le n/(d+1)$ 给出总和非正。与零水位处的非负性结合，连续性保证可取 $w\le\theta$。无高标签的零点还迫使所有正目标等于 $\theta$，由固定总数定理覆盖。

在 $0\le w\le\theta$ 上，$p$ 对 $w$ 的导数至少为 $2(1-2\theta)(c-\theta)>0$，对 $\theta$ 的导数为 $2w^2-c<0$。$b$ 增大时 $u,\theta$ 同时减小。故以 $b_-$ 计算 $u_+,\theta_+$，将
$$
 \frac{c-\sqrt{c(1-2\theta_+)(c-\theta_+)}}{2c+1-2\theta_+}
$$
向上舍入为 $w_+$，另验 $0<w_+<\theta_+$ 和 $p(w_+,\theta_+)\ge0$，即得
$$
 \sigma\le\min\left\{\frac{\eta_+}{1-2\theta_+},
                    \frac{u_+w_+^2}{c-2w_+^2}\right\}=:\sigma_+ .
$$
[有限支持程序](review_band4_peak.py)直接验证 $\beta_++\max(\eta_+,\sigma_+)^2<b_-^2,\ 3b_->1+\sigma_+,\ (\eta_++\sigma_+)^2<4b_-^2J_0$。因此可用[固定总数几何第 13.2 节](UNIVERSAL_GEOMETRY_ZH.md)的拆分及第一条单方向排除。此项检查通过第 18 版的全部 47 对，尚需分别验证后续条件。

## 5. 配对符号所需的倒数矩余量

沿用[第五档第 2 节](REVIEW_BAND5_ZH.md)的 $D=\eta+\sigma,\ X_i=\eta-g_i,\ q=\kappa(T'/d)/(1-2T'/d)$。展开该节式 (1) 时，除补零费用外，每个正的低目标还给出一项
$$
 t_i\frac{(D-X_i)(X_i-q)^2}{X_i}
 =\frac{(D-X_i)(X_i-q)^2}{\kappa+2X_i}.
$$
这些项的和小于水位程序所取的 $\mathcal R=\min(U'_+,b_-)-B_-$。若 $U'_+>b_-$，使用 $bF>b-\delta,\ U'\le b$，故余量小于 $\delta=b_--B_-$。若 $U'_+\le b_-$，使用 $bF>B_-$ 即可。

假设某对满足 $\beta+g_i g_j<0$，取 $g_f\le g_i<0<g_j$。则 $X_j<z=\eta_+-\beta_-/(-g_f)$。在 $0<z<\min(D_-,q_-)$ 时，只要
$$
           (D_--z)(q_--z)^2\ge\mathcal R(\kappa_++2z),
$$
这一坐标已超过余量，故坏对不存在。[交换程序](review_band6_anchor.py)仅在第 2 节的端点乘积不能直接给出符号时使用这一步。试算对 $(94,24),(89,23)$ 给出完整水位。另有同时计两坐标的试算，其余九对均未通过。下文正式证据只使用前一种判据。

## 6. 用固定整数的四次式直接验证方差缺陷

水位已给出 $H>1$，因此只需处理 $H_{\rm eq}\ge H>1$。取 $q=T/n,\ c=n/d,\ D=1-2cq>0$，有
$$
 \begin{aligned}
 DH_{\rm eq}(b)&=nq[1-b-(1-b/n)cq],\\
 DP_{\rm eq}(b)&=nq[b-(1+b/n)cq],\\
 V_{\rm eq}(b)&=bnq(1-q)-H_{\rm eq}(b)^2.
 \end{aligned}
$$
这里 $0\le q\le1$。因 $H_{\rm eq}$ 对 $b$ 递减，若 $D(H_{\rm eq}(b_-)-1)\le0$ 则排除。其余情形在实际轮廓处有 $V_{\rm eq}(b)\ge V_{\rm eq}(b_-)$。每个子区间选一个整数 $j$，在 $v=b_-,b_+$ 两端检验四次式
$$
 D^2[V_{\rm eq}(b_-)-1/4+\delta]-4\delta[DP_{\rm eq}(v)-jD]^2\ge0.       \tag{2}
$$
用 Bernstein 系数逐项下包。右边的平方对 $v$ 凸，故两端已足够。把 $j$ 改为实际 $P_{\rm eq}(b)$ 的最近整数只会使式 (2) 更易成立。若 $d_*$ 是 $P_{\rm eq}$ 到最近半整数的距离，便得到 $V_{\rm eq}\ge1/4-4\delta d_*(1-d_*)$。

[四次式程序](review_band4_delta.py)遇到 $b_-=1-(n-1)/d$ 时，先用第 1 节的整数平方比较证明 $b_-$ 也是上包，再令 $b_+=b_-$。例如 $(55,16)$ 在 $q=11/16$ 恰好达到半整数，直接保留 $10^{-8}$ 的区间宽度会错失此等号。默认后端和标准库后端均在 $\delta=.01$ 下通过 47 对。[加强入口](review_band4_refine.py)对每个指定整数对重新验证所用的 $\delta$，才将缩放缺陷上界收紧至原值与 $\delta R'^2$ 的较小者。四对小方差试算使用 $\delta=.0001$。

## 7. 在位移段上保留两个矩

本节至第 9 节使用[第五档第 5 节](REVIEW_BAND5_ZH.md)的记号。设 $w_i=t_i/U,\ Z_i=Y_i+s,\ d_0=A-s/U,\ 0<x_i=d_0+Z_i/U\le K$。在例外组 $I$ 上，$|Z_i|\ge c$。记 $\mu=\sum_I w_i,\ L=\sum_I w_iZ_i,\ J=\sum_I w_iZ_i^2$。则
$$
 \begin{aligned}
 S_I&=\sum_I w_iZ_i^2/x_i
   =J/K+\sum_I w_i(K-x_i)Z_i^2/(Kx_i),\\
 M&=\sum_I w_i(K-x_i)x_i
   =\mu d_0(K-d_0)+(K-2d_0)L/U-J/U^2,\\
 N&=\sum_I w_i(K-x_i)Z_i=(K-d_0)L-J/U,\\
 N'&=c[\mu(K-d_0)-L/U]\le\sum_I w_i(K-x_i)|Z_i|.
 \end{aligned}
$$
分别对 $Z_i, |Z_i|$ 用权重 $w_i(K-x_i)$ 的 Cauchy 不等式，得到
$$
                  KS_I\ge J+\max(|N|,N')^2/M.                           \tag{3}
$$
若 $M=0$，相应分子必为零，这一项取零。[有理区间计算](review_band4_cauchy.py)同时保留原有的倒数矩及余组代价下界。[细分程序](review_band4_fine.py)按 $B,y,\mu$ 最大相对宽度，将非空位移段再分 2、4、8 或 16 段，子段的每个上包都与父段上包取交。默认后端和标准库后端各检查 712 个轮廓和 1,424 个区间，其中 1,361 个改善 $J/K$，890 个改善余组代价。

## 8. 负例外和余组坐标

将 $A$ 换成实际参数 $a$，令 $K=(1+A)S_{\rm cap}$，$A$ 仍为 $a$ 的上包。于是 $x_i=(H/U)(\eta-g_i)$，且 $w_i/x_i=1/[H(\kappa+2X_i)]$，其中 $X_i=\eta-g_i$。对任意 $\lambda\ge0$，
$$
 KS_I=J+2\lambda N-\lambda^2 M+
           \sum_I w_i(K-x_i)(Z_i-\lambda x_i)^2/x_i.                   \tag{4}
$$
令 $Q_+$ 为第五档式 (7) 右边的上包。取 $\lambda=[N_-]_+/M_+$，若 $M_+=0$ 则先验 $[N_-]_+=0$ 并取 $\lambda=0$。余组的 $KS_J$ 及式 (4) 的末项合计至多
$$
              W=KQ_+-J_- -[N_-]_+^2/M_+ .
$$
若 $W<0$ 即排除。对于 $Z_i\le-c$ 的例外，
$$
 X_i\le X_+=\eta_+-G_--(c+s_-)/H_\diamond,\qquad
 x_i\le x_+=\min(K,H_+X_+/U_-),
$$
其中分母在 $c+s_-\ge0$ 时用 $H_+$，否则用 $H_-$。若 $X_+\le0$，该例外不存在。若 $x_+<K$，每个这样的例外在末项中至少消耗
$$
             (K-x_+)c^2/[H_+(\kappa_++2X_+)] .
$$
该下界大于 $W$ 时无负例外，其他情形可将负例外总质量上包收紧到 $Wx_+/[(K-x_+)c^2]$。

令 $L_0=W/K,\ J_0=H_+\kappa_++2(U_+A-s_-)$。每个余组坐标满足 $Z_i^2\le L_0(J_0+2Z_i)$，故 $|Z_i|\le L_0+\sqrt{L_0(L_0+J_0)}$。余组的加权均值为零，所以
$$
 t_iZ_i^2\le U_+z_JB_1(1-t_i/T_{0,+}).
$$
左侧以 $Z_i\ge H_\diamond[G_--\eta_++\kappa_-t_i/(1-2t_i)]+s_-$ 的正部下包，此处按括号内符号取使乘积最小的 $H_\diamond$，二分缩短 $t_i$ 的上界。

若已证无负例外，则所有例外满足 $g_i\le G_+-(c-s_+)/H_\diamond$。此时[程序](review_band4_active.py)试用收紧后的支撑高端，并重算相应的一阶、二阶矩。回归仍用原 $b$，仅将旋转端点的分母改为 $1-$ 新高端。新高端至少为 $|g_f|+10^{-8}$。只调用独立的混合判据，若失败则恢复原有高端及判据。

## 9. 直接枚举相容的整数计数

[整数计数程序](review_band4_counts.py)只在原精度估计未过时启动。设 $P\le T_0\le T_+,\ l=k/T_0\in[l_-,l_+]$。逐个枚举
$$
 \lceil l_-P\rceil\le k\le\lfloor l_+T_+\rfloor,\qquad
 \max(l_-,k/T_+)\le l\le\min(l_+,k/P)=:r_k.
$$
空区间直接舍去。把原先正比于 $l_+$ 的 $X$ 上包乘以 $r_k/l_+$ 后向上舍入，计数上包取实际的 $k$。其余振幅、能量和符号条件保留原有保守端点。每个相容整数均通过，才接受该盒。默认后端和标准库后端各检查 1,424 个区间及 30,602 个计数，97 个区间收紧了余组坐标上界，5 个区间证实无负例外。

## 10. 冻结输入和重放

[首份清单](review_band4_bridge1.json)列出 76 个文件的 SHA256 和 12 个重放作业，覆盖第五档全域的小方差、四片轴盒及第 3 节七对。按 [v18](remaining_v18.csv) 独立算共有 8 格，含该版第五档剩余的 7 格。第 5 档四片对于更早基准的 26 格覆盖，使用 [v4](remaining_v4.csv) 减去[第 25 版覆盖](finite_bridge_complete_25.csv)单独核验。两组口径分别去重。

~~~text
python -B review_band4_bridge.py check review_band4_bridge1.json
python -B review_band4_bridge.py replay review_band4_bridge1.json R5-small fixed-156-35
python -B review_band4_bridge.py replay review_band4_bridge1.json
~~~

第一条命令校验输入哈希、参数、体积和集合关系。第二条只重跑指定的作业，第三条重新计算全部作业。每次重放都逐行比较剔除耗时、进度和缓存统计后的输出。已逐叶复算 R5-small 和 156,35。分别重跑的 12 个作业都已返回通过记录，包括 [R5-small](review_band4_bridge_replay_R5-small.log)、[第 6 片](review_band4_bridge_replay_R5-grid6.log)、[第 9 片](review_band4_bridge_replay_R5-grid9.log)、[第 8 片](review_band4_bridge_replay_R5-grid8.log)、[第 11 片](review_band4_bridge_replay_R5-grid11.log) 及 [121](review_band4_bridge_replay_fixed-121-29.log)、[127](review_band4_bridge_replay_fixed-127-30.log)、[132](review_band4_bridge_replay_fixed-132-31.log)、[138](review_band4_bridge_replay_fixed-138-32.log)、[144](review_band4_bridge_replay_fixed-144-33.log)、[150](review_band4_bridge_replay_fixed-150-34.log)、[156](review_band4_bridge_replay_fixed-156-35.log)。

第一版 110,27 加强试算在 12,500 叶处主动停止，原因是以下两种更强方法均已得到整格证书。该中止记录和仅含十进制失败盒的任何诊断均不参与覆盖。

| $(d,n)$ 和方法 | 水位叶 | 小方差叶 | 轴叶 | 轴排除 | 轴深度 |
|---|---:|---:|---:|---:|---:|
| 110,27 细分 | 218 | 36 | 43,833 | 12,303 | 32 |
| 110,27 逐整数 | 218 | 36 | 16,739 | 4,712 | 28 |

这两次试算沿用早期小方差入口，未纳入当前轴向证明。$(110,27)$ 与 $(94,24)$ 都由固定总数几何路线单独处理，下面的清单不含这两对。

## 11. 同一中心下的正式证据

保持实际切点 $.185$、衰减 $.29$ 及 $f_0=.18$，改用名义切点 $.179$ 的总质量界。见[同一中心证明与依赖清单](REVIEW_CENTERED_ZH.md)。[替换后重放程序](review_centered_fixed.py)在每次固定轴计算里重新验证该对的全部小方差盒。除小方差的两行外，所有稳定输出须与第 3 节的相应原始记录相同。$(155,35)$ 的轴向证明来自第五档第四片。

~~~text
python -B review_centered_bridge.py check review_centered_bridge1.json
python -B -u review_centered_fixed.py 121,29
~~~
