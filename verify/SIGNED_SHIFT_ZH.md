# 用例外标签的符号限制中心移动

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

以下证明在[预算分段法](SECTOR_COST_ZH.md)和[同一中心剥离](RANGE_COST_ZH.md)的基础上覆盖 $15\le r=d^{1/3}\le18$。加上已有的较高维结果，得到工作定理
$$
 d\ge3375,\qquad n\in\mathbb Z_{\ge1}\qquad\Longrightarrow\qquad C(d,n)=E(d,n).
$$
这里允许任意实质量和欧氏几何。以下按同一中心剥离笔记的符号列出改动。以 $z_J$ 记余组的相对能量，$z=N/n,\ N=r^2$ 始终是预算比。文中的有限小数表示精确有理数。

## 1. 局部常数与切点

仍取 $b=nE(d,n),\ \eta=1-b,\ \beta=b/n,\ \kappa=2b-1-\beta$。低组按水位选定，$G=H/T,\ U=H^2/C,\ Y_i=H(G-g_i),\ V=bC-H^2$。取[水位核查](REVIEW_LAYERS_ZH.md)第 4 节的 $R=15$ 档和[水位参数程序](guard_sector_water.py)。把 $0\le z\le .706$ 依次在 $.24,.425,.57,.64$ 处分段。水位盒内若 $1/r\ge\alpha_-,\ T/N\le t_+$，则
$$
 G^2=U(1-T/n)/T,\qquad
 G\ge G_{\min}=\alpha_-\sqrt{U_-(1-t_+z_+)_+/t_+}.
$$
各段内对这个下界取小。通过原单方向检验者仍直接完成。对其余情形再用[几何定理](UNIVERSAL_GEOMETRY_ZH.md)第 10.1 节第三条，其总对角质量为 $bn$，所以可在极值和能量估计中取
$$
       J_0=\tfrac14(1-z_+/(15^2 b_-)).
$$
满足该条即可结束。其余情况用同一中心笔记式 (4)、(5)，其中 $J_0$ 改用上述下包。这里 $T\le d\theta\le 1.91N<620$，因为 $r\eta\le1.90,\ 1-\beta\ge1-.706/225$。故若当前盒 $B\ge B_0$，有
$$
 \frac{U}{b}=1-\frac{V}{bC}\le1-\frac{B_0+1/4-\Delta}{620}.
$$
以此改进预算分段笔记第 2 节的 $V-E/U$ 检验。

取 $\Delta=.49/225,\ e=.805,\ B=V-1/4+\Delta,\ B_+=\max(B,.21^2)$。对例外集 $I$ 和余组 $J$ 写
$$
 \begin{gathered}
 M=\sum_I t_i,\quad m=M/U,\quad T_0=T-M,\qquad
 s_I=\sum_I t_iY_i,\quad s=s_I/T_0,\\
 E_c=\sum_I t_iY_i^2+T_0s^2,\quad E=\sum_i t_iY_i^2,\quad
 y=E_c/(UB),\quad z_J=(E-E_c)/(UB).
 \end{gathered}
$$
$B=0$ 按同一中心笔记的约定处理。最大化 $\Phi(y)-m$ 时用
$$
 \Phi(y)=\frac B{B_+}\frac{y}{.14^2(1-.29y)},\qquad
 c=.14(1-.29y)\sqrt{B_+}.
$$
仍有 $\Phi'(y)=B/c^2$，故 $m\le\Phi(y)$，在例外组上 $|Y_i+s|\ge c$，在余组上 $|Y_i+s|\le c$。对 $0\le y\le e$，$.14^2(1-.29y)\ge .12^2(1-y/4)$，所以第 5 节的[小方差估计](REVIEW_LAYERS_ZH.md)仍适用。该估计只需 $m$ 的上界。盒中记 $P_b=T_b-U_+m_1$，$\lambda_b=\sqrt{m_1 y_1 B_1/(T_b P_b)}$，有 $|s|\le U\lambda_b$。上下标 0、1 分别指当前闭盒的下、上端点，$U_\pm$ 指整段的外包。

## 2. 由负例外本身的费用反推中心

沿用
$$
 a=H(\eta-G)/U,\qquad q=H(H_*-H)/T,\qquad \rho=Tq/B\in[0,1/2].
$$
在同一中心笔记式 (8) 的十二段中按各自保留的区间分别取 $a$ 和 $(1+a)\rho$ 的上包，最大值记为 $A$ 和 $D$。允许忽略负的余量。令
$$
 w_i=t_i/U,\quad u_i=Y_i/U,\quad v=q/U,\quad
 S=\sum_I w_i u_i=sT_0/U^2,\quad e_I=\sum_I w_i u_i^2.
$$
由同一中心笔记式 (7) 有
$$
 \sum_I w_i(u_i+v)^2\frac{1-u_i}{a+u_i}
       \le B(D-y)/U^2 .
$$
对 $\sum_I w_i(u_i+v)(1-u_i)$ 用 Cauchy，保留其符号，得
$$
 |(1-v)S+vm-e_I|\le L=\frac{1+A}{2U_-}\sqrt{B_1(D-y_0)m_1}.
$$
这是因为 $(1-u_i)(a+u_i)\le(1+a)^2/4$。又由 $s_I^2\le M E_cT_0/T$，
$$
 e_I\ge \frac{yB}{U^2}\frac{T_0}{T}\ge e_0=\frac{y_0 B_0 P_b}{U_+^2T_b},\qquad
 v\le v_+=B_1/(2T_b U_-).
$$
所以 $-s/U\le\min\{\lambda_b,U_+(v_+m_1+L-e_0)_+/[P_b(1-v_+)]\}$。把该下移上包记成 $d_-$。若 $c_0>U_+\lambda_b$，则负例外必满足 $Y_i+s\le-c_0$，故对负例外可用 $L_n=(c_0/U_+-d_-)_+$ 下包 $|Y_i|/U$。不满足严格分离条件时保留 $L_0=(c_0/U_+-\lambda_b)_+$。

在预算分段笔记第 2 节的两项超额费用里，基准费用仍用 $L_0$。负例外的实际费用和该点已计费用的上包改用 $L_n$，同时用 $D$ 代替 $(1+A)/2$。这一步给出 $m_-=\sum_{i\in I,\,Y_i<0}w_i$ 的初始上包。

## 3. 对同一个中心逐段计费

当 $c_0>U_+\lambda_b$ 且 $m_1>0$，把 $[-U_+\lambda_b,U_+\lambda_b]$ 等分为八个闭区间。给定 $s\in[l,h]$，设
$$
 h_p=c_0-h,\qquad h_n=c_0+l,\qquad
 q_-=\frac{y_0 B_0}{(1+A)2\cdot18^2},\quad q_+=B_1/(2T_b).
$$
有 $q_-\le q\le q_+$，下界使用 $y\le(1+a)\rho,\ T<2N$。正、负例外分别满足 $Y_i\ge h_p,\ Y_i\le-h_n$。把式 (7) 中的余量用 $U$ 除，逐点费用变成 $w_i$ 乘
$$
 U_i=(Y_i+q)^2\frac{U-Y_i}{aU+Y_i}.
$$
正例外上
$$
 U_i\ge p_*(1-Y_i^2/U^2),\qquad
 p_*=\frac{(h_p+q_-)^2}{(A+h_p/U_-)(1+h_p/U_-)} .
$$
确实 $Y_i\le U$，分出 $1-Y_i^2/U^2$ 后余下分式关于 $Y_i$ 递增，这里 $q_-\le\min(AU_-,U_-)$。负例外上若 $h_n/U_+\ge A$，直接令 $m_-=0$。否则
$$
 U_i\ge n_*=\frac{(h_n-q_+)_+^2(1+h_n/U_+)}{A-h_n/U_+}.
$$
于是全体例外费用至少为
$$
 p_*(m_0-y_1B_1/U_-^2)+\delta m_-,
 \qquad \delta=n_*-p_*(1-h_n^2/U_+^2)_+ .
$$
不存在负例外时可令 $n_*=0$。上式允许 $\delta<0$。

若 $h\le0$，则 $-\sum_Iw_iY_i\ge s_r=-hP_b/U_+$。由正例外的下界与负例外的 $Y_i>-AU_+$，以及对 $\sum_Iw_i(h_p-Y_i)$ 只保留负例外再用 Cauchy，分别得
$$
 m_-\ge\max\left\{\frac{h_pm_0+s_r}{h_p+AU_+},
              \frac{(h_pm_0+s_r)^2}{y_1B_1+2h_p s_r+h_p^2m_0}\right\}.
$$
第二个分式对 $m_0,s_r$ 均递增，可先对真实 $m,-\sum_Iw_iY_i$ 写出它，再同时换成下界。分母为零或 $m_0=0$ 时只用零下界。

取 $\xi=(1-L_1)_+/(A+L_1),\ L_1=c_1/U_-+\lambda_b$，这里 $c_1$ 是切点上包。余组费用至少是
$$
 \xi B z_J+\xi P_b\operatorname{dist}([l,h],[0,q_+])^2/U_+.
$$
因此
$$
 (1+\xi)Bz_J+\delta m_-\le
 (D-y_0)B_1-\xi P_b\operatorname{dist}([l,h],[0,q_+])^2/U_+
              -p_*(m_0-y_1B_1/U_-^2).
$$
同时 $n_*m_-\le (D-y_0)B_1$。将这些约束与第 2 节的上界合并，排除不相容的区间。对每个留下的区间，按 $\delta$ 的符号选择 $m_-$ 的相应端点以最大化 $z_J$，再跨区间分别取最大值。$B_0=0$ 时可用 $z_J\le1$。

## 4. 分开激活两种例外

令 $g$ 上包全体 $|g_i|$，$\pi$ 上包 $\beta+g_i^2$。负例外 $g_i\in[G_{\min},g]$ 单独成一箱。其余例外有
$$
 -\sigma\le g_i\le o_p=\min(g,G_+(1-L_0)_+),\qquad |g_i|\le\omega
$$
其中 $G_+$ 是分段上包，$\omega$ 沿用同一中心笔记第 4 节并可与 $\max(\sigma,o_p)$ 取小。把 $[-\sigma,\omega]$ 以间距 $d_x=(\omega+\sigma)/3$ 平移分箱。至多共有五箱。

取 $w=(1+\sigma)U_+m_1,\ w_n=U_+m_{-,+}$。因负例外 $g_i>0$，该箱 $\sum p_i\le w_n$。用[预算分段笔记](SECTOR_COST_ZH.md)第 3 节的 $\mathcal D$。计数偏差取五个单位系数得 $d_0$，负箱另有单独偏差 $d_n=\max(2,\sqrt{2w_n}+5/4)$。对于权重偏差 $d_1$，取该文三组平移端点向量（间距数改成三）分别附加一个 $g$，对 $\mathcal D$ 取大，再加
$$
                    d_x w+[2(g-G_{\min})-d_x]_+ w_n .
$$
这是因为平移部分按半宽估计加权平均，负箱按全宽，激活概率为 $2p_i$。于是激活标签数、其中负例外数和绝对权重和分别至多
$$
 L=2w+d_0,\qquad L_n'=\min(L,2w_n+d_n),\qquad
 L_g=\omega L+(g-\omega)L_n'.
$$

匹配时，每个激活点都可用高度 $u_a=\pi/b_-^2$。对非负 $Y_i$ 的点，还可用
$$
 u_b=\min\left\{u_a,\max\left(\frac{\beta_++g o_p}{b_-(1-o_p)},
          \ \beta_++\sigma^2,\ \sigma g/b_-,\ \beta_+/b_-\right)\right\}.
$$
分别对应两端均正、均负及异号。异号时分子的绝对值取两项的大者，分母至少 $b_-$。故匹配总时长还可用 $u_b L+(u_a-u_b)L_n'$。另保留同一中心笔记式 (9) 的两个选择。每个配对块有权重平方至多 $g_i^2+g_j^2+2\beta$，因为做差用 $g_i g_j\ge-\beta$，做和用 $g_i g_j\le-\beta$。所以符号步骤中块权重平方和另可用
$$
 (\beta_++\omega^2)L+(g^2-\omega^2)L_n'.
$$
其余偏差估计与前文相同。

回归式中需要上包 $|\sum_I t_i g_i|/U$ 和 $\sum_I t_i g_i^2/U$。若 $g_i<0$，注意 $0\le Y_i/U\le1$ 且 $g_i=G-(G+\sigma)Y_i/U$，故 $|g_i|\le\sigma Y_i/U$。第二个量可再用
$$
 e_2=o_p^2m_1+(g^2-o_p^2)m_{-,+}+\sigma^2 y_1B_1/U_-^2 .
$$
第一个量可再用 $\sqrt{m_1 e_2}$，以及正负两部分总模的较大者，即
$\max\{o_p m_1+(g-o_p)m_{-,+},\ \sigma\sqrt{m_1 y_1 B_1}/U_-\}$。

## 5. 修正每个状态的层振幅

沿用[同一中心笔记](RANGE_COST_ZH.md)第 6 节。状态为 $\omega$，令 $p_0=P_0/T_0,\ \delta_\omega=P_\omega/T_0-p_0$，有 $p_0\ge p=1-G_b$，$|\delta_\omega|\le\epsilon$。把[偏移舍入](SHIFTED_LAYERS_ZH.md)式 (19) 中的 $a_\omega$ 改为
$$
 a_\omega=1+\lambda_\omega\delta_\omega/p_0,\qquad
 \lambda_\omega=\begin{cases}.85,&\delta_\omega\le0,\\1/2,&\delta_\omega>0.\end{cases}
$$
其最小值至少为 $a_-=1-.85\epsilon/p$。由 $\mathbb E \delta_\omega=0$，$\sqrt{\operatorname{Var}P_\omega}\le\sqrt V+\sqrt m$，
$$
 \mathbb E a_\omega
   =1-\frac{.35}{2P_0}\mathbb E|P_\omega-P_0|
   \ge L=1-\frac{.35(\sqrt V+\sqrt{m_1})}{2pP_b}.
$$
以新 $a_-$ 代入 $b_1,b_2$。将 $|B_0|/D$ 的上包记作 $B_*$，取
$$
 \Lambda=\max\left\{f b_1,\ \frac{B_*+\sqrt{B_*^2+4b_2 L}}{2L}\right\}.
$$
于是 $\Lambda\mathbb E a_\omega-b_2/\Lambda\ge B_*$，两种偏移的凸组合仍准确给出式 (17) 的混合矩。程序同时核验 $L>0,\ a_->0$ 和小步长时 $f_0 b_1\le.35$。其余计数上下界不变。

写 $d_s=s_d/P_b$，$\lambda_-=p-\epsilon-d_s$。在余组边权和能量的估计中使用
$$
 K_1=\frac{1-.85\epsilon/p}{\lambda_-},\qquad
 K_2=\max\left\{\frac{(1-.85\epsilon/p)^2}{\lambda_-},
            \frac1{p-d_s},\frac{(1+\epsilon/(2p))^2}{p+\epsilon-d_s}\right\}.
$$
对给定 $p_0$，$a_\omega/(p_0+\delta_\omega-d_s)$ 分段递减，平方分子对应的比值分段凸，故只需检查所列端点。把 $p_0$ 下包时，第一个平方比值的导数符号由 $-1+.85(3t-2t^2)$ 上包，$t=\epsilon/p_0$，且 $-1+9\cdot.85/8<0$。一次分子的相应上包为 $-1+.85(2t-t^2)<0$。其余端点直接递减。

同一中心笔记的 $A_w$ 中以 $.14(1-.29y)$ 替代原系数。最后除六个双方向判据外，可用[几何定理](UNIVERSAL_GEOMETRY_ZH.md)第 11 节式 (17) 的 A、E、F、G、H 行，均取平移零，下包 $T_c=k_b(1-\gamma)$。各行的适用条件与 $X,Y$ 的上包同预算分段笔记第 4 节。由此实现每层的抽样，回到偏移舍入式 (17) 和高组拆分，所得计数误差矩是 $b(\operatorname{diag}x-xx^\top/n)$。反向不等式由分支构造给出。

## 6. 证书和起点

[有理程序](guard_signed_shift.py)对每个预算段独立生成水位上下包，再覆盖 $(B,y,m/\Phi(y))$ 的闭盒。没有剥离的零分母处将比值定义为零。程序一并核对体积及外向取整。下表的判据占比是每个盒内各可用判据取最小值后，再对整段取上界。所有列均直接取自精确日志。

| $z$ | 水位盒 | 余组盒 | 其中排除 | 匹配时长上界 | $\epsilon$ 上界 | 判据占比上界 |
|---|---:|---:|---:|---:|---:|---:|
| $[0,.24]$ |1142|8251|1581|.999985|.534082|.999999|
| $[.24,.425]$ |1046|14549|2107|.999960|.537464|.999983|
| $[.425,.57]$ |1178|6033|1285|.999861|.513970|.999957|
| $[.57,.64]$ |641|3625|959|.995878|.497905|.999906|
| $[.64,.706]$ |681|6670|1528|.999794|.514500|.999977|

合计 4,688 个水位盒、39,128 个余组盒，其中 7,460 个余组盒排除。局部重算检验 631 个有符号点群、5,780 组端点配对和 13,104 组振幅界。构造重算使用 4 个准确换支点、5 组预算的有理包络上界，共 128 个轮廓，348 个例外状态、2,662 个计数层、10,540 个整数原子、1,444 个原始矩条目。18 例为小方差，其中 9 例同时有例外坐标。这两份复核可合用[同一个入口](audit_signed_shift.py)，独立的样例不承担区间覆盖。

令 $p=170,n=323$，则
$$
 (n-1)p(n-p)-(3375-n-p)^2=69\,296>0 .
$$
固定该 $p$ 后下界关于 $n$ 增加，$n=322$ 时实变量上包已不超过 $3374$。由同一中心笔记第 7 节，得到
$$
 T_n=\left\lceil n-1+\max_{2\le p\le n-1,\ p\in\mathbb Z}
 \{p+\sqrt{(n-1)p(n-p)}\}\right\rceil\qquad(n\ge323).
$$
