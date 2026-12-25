# 第 6 档的剩余整数格与两条交换界

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)  
> 以[共同中心及替代参数](REVIEW_CENTERED_ZH.md)和[余组中心校勘](REVIEW_SHIFT_CENTER_ZH.md)为准。

以下只研究 $216\le d\le342$ 的剩余部分。用 [第 7 档](REVIEW_BAND7_ZH.md) 的 $r=d^{1/3},\ N=r^2,\ z=N/n,\ \alpha=1/r,\ b=nE(d,n),\ \eta=1-b,\ \beta=b/n,\ u=1-\beta$。依次使用两条单方向判据、极值交换、小方差估计和余组回归。第 1 至 4 节给出整个剩余区域的前三项证明。余组回归只对完整通过的盒计数。

## 1. 整数范围

[整数程序](review_band6_cover.py)从 [原缺口表](remaining_v4.csv) 中取本档所有正整数对，逐格减去相应版本的有限表，核对
$$
              (764n)^3\le10^9d^2\le(819n)^3.
$$
因此只需 $6\le r\le7,\ .764\le z\le.819$。有限表的 第 16 版、第 17 版、第 18 版 分别留下 284、276、221 格。以第 18 版为基准，对每个 $j=\lfloor 8r\rfloor$ 计算 $\lfloor10^4 z\rfloor$，得到下表。各区间上端已向上取整。

| $r$ | 格数 | $z$ 外包 |
|---|---:|---|
| $[6,6.125)$ | 27 | $[.7847,.8182]$ |
| $[6.125,6.25)$ | 25 | $[.7837,.8103]$ |
| $[6.25,6.375)$ | 26 | $[.7813,.8078]$ |
| $[6.375,6.5)$ | 26 | $[.7793,.8049]$ |
| $[6.5,6.625)$ | 29 | $[.7763,.8018]$ |
| $[6.625,6.75)$ | 29 | $[.7739,.7985]$ |
| $[6.75,6.875)$ | 29 | $[.7717,.7932]$ |
| $[6.875,7)$ | 30 | $[.7702,.7911]$ |

## 2. 相邻分支

沿用[第 7 档第 5 节](REVIEW_BAND7_ZH.md) 的 $D,W,\Phi$。取 $[a,h]=[1/7,1/6],\ [x,z_+]=[.764,.819]$，最近整数 $p$ 对应的 $v=p/N$ 在 $[l,j]=[.63,.73]$。程序逐盒核验 $[y-h^2/2,y+h^2/2]\subseteq[l,j]$，并检查 $36l>3,\ jz_+<1,\ 2jh<1$，故分支合法。令
$$
 \begin{aligned}
 D_+&=1-2al+h^3,\qquad
 W_+=(1-al)(1-xl)+jD_+z_+^2h^2/4,\\
 E_*&=\frac{j+z_+hD_+/2+\sqrt{D_+W_+/l}}{1-h^2/l}
      \le1.6472554443.
 \end{aligned}
$$
分子丢弃 $-\alpha$ 后除以 $v$，就得到 $\Phi\le E_*$。验算
$$
 \begin{gathered}
 -2l+3h^2<0,\qquad 1-jz_+-hz_+^2 D_+/2>0,\\
 h\sqrt{jD_+W_+}<l(1-hj-jD_+z_+h^2/2),\qquad
 -1+jz_+ D_+/2+2hE_*<0.
 \end{gathered}
$$
由同一导数公式知 $\Phi$ 关于 $\alpha,z$ 均递减。按原分子插值和切线上界，等分 $\alpha$ 为 32 片，得
$$
 \eta\le.2062621285,\quad r\eta\le1.2723312751,\quad
 \theta=\eta/u\le.2110638307,\quad J\ge.2499471522,\qquad
 4\theta(1-\theta)(1+\sigma_*)\le.9038041102,
$$
其中 $\sigma_*=\eta/(1-2\theta),\ J=[1-(2bn-1)^{-2}]/4$。又有 $\beta+\sigma_*^2<b^2,\ (\eta+\sigma_*)^2<4b^2J,\ bn\ge5/2$。因此二元拆分、对角条件和 $H=0$ 的排除成立。

## 3. 高标签的整数上界

假设两个单方向判据均失败。在一个小盒中写 $\alpha\in[a,h],\ z\in[x,z_+],\ E_-\le E_0=r\eta\le E,\ s_-\le s=r\sigma\le s_+,\ b_-\le b\le b_+$。保留[第 7 档第 2 节](REVIEW_BAND7_ZH.md) 的水位反馈和 $U=H^2/C$ 下界。若高标签有 $h'+1$ 个，则由[极值交换第 2 节](ANCHOR_SHIFT_ZH.md)
$$
           \frac{h'}r\le\frac{N b(1-F)}{b+s^2/z}.
$$
用第一条单方向判据失败来上包分子，并将 $s$ 在分子、分母中保留为同一变量，得到
$$
 \frac{h'}r< q_1=\frac{(E+s_*)^2}{4b_-J_-(b_-+s_*^2/z_+)},
 \qquad
 s_*=\min(s_+,\max(s_-,b_-z_+/E)).
$$
极值点由 $(E+s)^2/(b_-+s^2/z_+)$ 的导数符号给出。再用第二条单方向判据失败，得到
$$
 \frac{h'}r<q_2=
 \frac{Pz_++[c_0(E+s_+)^2+c_1\max((E-s_-)^2,(s_+-E_-)^2)]/(4b_-)}
 {(1+Pxa^2/b_+)(b_-+s_-^2/z_+)}.
$$
这里 $P=5/4,\ c_0=4/3+(19/2)(z_+h^2/b_-)^{5/4},\ c_1=P+(15/4)/(1+3v_-/2)$，且 $v_-=4xU_-/(E+s_+)^2$ 可用，因为 Cauchy 不等式给出 $bF\ge H^2/T+H^2/(n-T)=U$。令 $q$ 为 $\min(q_1,q_2)$ 的有理上包。$h'$ 是整数且 $r\le1/a$，故
$$
              h'/r\le\min(q,h(\lceil q/a\rceil-1)).
$$
即使 $q/a$ 恰是整数，严格不等式也排除了这个端点。

[高标签检验](review_band6_anchor.py)用此数代替原交换中的 $D_h$。先做七轮粗估，再做最多八轮各九次二分。只接受 $t_{\max}<\tau_-$ 的盒。因此唯一高标签就是 $A_*=n-T$。随后使用[最大尾标签额外费用](REVIEW_AFFINE_ZH.md)和比例二分，逐叶检验 $-g_+g_f\le xa^2b_-$。程序[水位入口](review_band6.py)只在调用期间替换第 7 档的根式、粗界和高标签检验，在 finally 中恢复。

宽度 $.016$ 的 GMP 记录和 [Fraction 记录](review_band6_smallF2.log) 均有 4,624 个叶盒，排除 457 个，最大深度 15，体积 $11/4200$。向外舍入得到
$$
 \begin{gathered}
 T/N\ge.537500,\quad C/N\ge.168187,\quad U\ge.505678,\quad
 H/r\ge.325485,\quad b\ge.793737,\quad \kappa\ge.565871,\\
 \tau\le.309560,\quad \sigma\le.258573,\quad \Delta N\le.478413,\quad
 S\le.612975,\quad g_f\ge-.066715,\quad t_{\max}\le.238948 .
 \end{gathered}
$$
此外逐叶核验 $H/r>2h$，故有物理下界 $H>2$。仅由合并表的 $.325485$ 乘以 6 无法推出此项。

## 4. 小方差与实际切点

在本节 $a$ 恢复为费用中的参数。沿用[第 7 档第 9 节](REVIEW_BAND7_ZH.md)，
$$
   a\le a_+=\frac{\sqrt{1+E^2/(U_-x)}-1}2,\qquad
   E_c/(UB)\le(1+a_+)S_+/2\le2511812941/5000000000<.503 .
$$
取 $B=V-1/4+\Delta$，$\Delta N\le.479$。名义切点 $.16$，衰减率 $.25$。实际切点 $c$ 和衰减率 $f$ 只须满足 $c\ge.16,\ c^2(1-.503f)\ge.16^2(1-.503/4)$，因为两侧对真实费用比 $y\in[0,.503]$ 为仿射函数。$(c,f)=(.185,.29),(.18,.29)$ 均满足。实际盒的缺陷上包与全域上包可取交集，理由见第 7 档第 4 节。

在 $[1/7,1/6]\times[.764,.819]\times[.5375,2]\times[0,10.5]$ 使用[四维程序](review_band6_small.py)，得到 167 个叶盒，排除 24 个，最大深度 20，体积 $1287/64000$。有 $T_0\ge2.090129,\ M/T\le.891983$，且当 $V'<1/4,\ D_V>0$ 时
$$
       W/D_V\le.644387<129/200=4(.215)(1-1/(2\cdot 2)).
$$
$D_V=0$ 时直接有 $W=0$。故在例外组具有指定二元矩且 $V'<1/4$ 时，$\mathbb E\max(.215,\phi(P_X))\le V'$。默认后端见 GMP 记录中的 .16 项，[Fraction 重放](review_band6_smallF2.log)只检查了 $.16$。未通过的 $.15$ 不计入证明。

标准库复算可在命令前执行下列设置。所有核验均需保留断言。

~~~powershell
$env:COLT_FRACTION='1'
~~~

## 5. 固定剥离盒后再交换

[余组入口](review_band6_axis.py)沿用[第 7 档](REVIEW_BAND7_ZH.md)第 5、6、8、9 节的等量方差四角筛选、几何缓存和例外组均值判据。后续各项可按程序逐层加入。下标 $-,+$ 表示当前盒有效下界、上界。记 $r\in[R,R'],\ z\in[x,z_+]$，取 $n_-=R^2/z_+,\ n_+=(R')^2/x$，$A=n-T,\ A_\pm=n_\pm\chi_\pm$。

在固定 $B\le B_1$ 的盒内，[局部交换](review_band6_exchange.py) 用 $2H(H_*-H)\le B_1$ 把[仿射复核第 1 节](REVIEW_AFFINE_ZH.md)的尾目标方差上界收紧为
$$
             \delta^2\le\frac{B_1(1-2\bar t_-)^2}{2\kappa_-H_-R^3}.
$$
这里 $H_-$ 是实际尺度下界。令 $t_*$ 是最大尾目标。对 $\ell\le t_*\le c$，保留原 extra 下界，有
$$
 \begin{gathered}
 \frac1{A+t_*}-\frac1n=\frac{\sigma^2}U\frac{1-t_*/T}{1+t_*/A},\\
 D_* t_*\le\eta+Q_*\sigma,\qquad
 D_*=2b_-\left(1-\frac1{A_-+\ell}\right)-\kappa_+ c+\mathrm{extra},\\
 Q_*^2=\frac{b_+}{U_-}\left(1-\frac{4b_-\ell}{1+\ell/A_-}\right)_+
                   \frac{(1-\ell/T_+)_+}{1+\ell/A_+}.
 \end{gathered}
$$
第二式源于[两坐标交换](ANCHOR_SHIFT_ZH.md)式 (2)，用于 $A_->1$。先对 $t_*$ 二分，再对 $t_*/(\eta+\sigma)$ 二分。可取
$$
 \sigma_-\ge0,\quad
 \sigma_-=\max\left\{\frac{H_-}{A_+},\frac{\sqrt{U_-T_-/\chi_+}}{n_+}\right\},\qquad
 \eta+\sigma\ge(1+a_-)\frac{\sqrt{4xU_-}}{R'} .
$$
最后一式来自 $\eta+\sigma=(1+a)U/H$ 及 $C\le n/4$。对比例二分时按比例乘以 $\eta+\sigma$ 下界确定物理下端 $\ell$。取得的上界再传回 $S,g_f,t_{\max}$，在三轮几何回代前各做一次。失去正性或区间一致性时保留先前的界。

## 6. 分段列和联合回归

令 $l=g_f,\ e=\eta_+=1-b_-,\ g\ge\max(e,|l|),\ \beta_0=b_-x/(R')^2,\ v=\beta_+$。若 $\beta_0+gl\ge0$，可用[无哑标签构造第 8 节](REVIEW_NO_DUMMY_ZH.md)的联合上界。把 $g_i\in[l,e]$ 均分八段，每段 $[L,H]$ 取
$$
       D_j=\min\left(D,(1-L)\min\left(t_{\max},\frac{e-L}{\kappa_-+2(e-L)}\right)
              \left[h+(1-h)\frac{H-l}{g-l}\right]\right).
$$
这是 $c_i p_i$ 的上界，因为 $t_i=(\eta-g_i)/(\kappa+2(\eta-g_i))$。对[上端旋转](REVIEW_AXIS_ZH.md)和[下端旋转](REVIEW_NO_DUMMY_ZH.md)四列，$\bar L$ 取各自未舍入且用真实 $\beta$ 的列最大值上界。上端两列分别用 $\sqrt{\beta+g^2}/b_-$、$\sqrt\beta(g-l)/((1-l)\sqrt{\beta+g^2})$，下端两列用 $[l,e]$ 上实际公式的最大值。它们与列和的乘积由对应的 $z_0$ 上包，故可取下表中的 $\lambda_j$ 并与 1 取小。

| 列 | $L_i/\bar L$ 的上界 $\lambda_j$ | $L_i$ 的下界 |
|---|---|---|
| 上端第一列 | $b_-(v+gH)/((1-H)(v+g^2))$ | $(\beta_0+gl)/((1-l)\sqrt{v+g^2})$ |
| 上端第二列 | $(1-l)(g-L)/((1-L)(g-l))$ | 0 |
| 下端第一列，$l<0$ | $b_-(H-l)/((1-H)(e-l))$ | 0 |
| 下端第二列，$l<0$ | 1 | $\min((\beta_0+l^2)/(1-l),(\beta_0+le)/b_-)/\sqrt{v+l^2}$ |
| 下端第一列，$l\ge0$ | $b_-H/((1-H)e)$ | $l/(1-l)$ |
| 下端第二列，$l\ge0$ | $b_-/(1-H)$ | $\sqrt{\beta_0}/(1-l)$ |

这些公式由各列的端点单调性直接得到，首列的 $(\beta+gH)/(\beta+g^2)$ 也关于 $\beta$ 递增。程序[逐列分段](review_band6_bins.py)在同一旋转内搜索混合概率，检查两列的实际候选值。

[联合回归](review_band6_joint.py)沿用[轴复核第 2 节](REVIEW_AXIS_ZH.md)的 $a_*,d_*,c_*,\delta_*$ 和上下包 $a,d,c,c_n,\delta$，共同分母 $\mathcal D=b_-\delta$。两个对角系数的分子下界均可取 $\mathcal D/b_+$，因为 $a_*/\delta_*,d_*/\delta_*\ge1$。令
$$
       x_0=b_-x/(R')^2,\qquad z_0=\min(\beta_+,b_-z_+/R^2)
$$
则 $x_0\le b_-/n\le z_0$。对 $\beta_*Q+\theta W$，两个分子为
$$
   \frac{b_-}{n}\frac{\delta}{\delta_*}(d_*+\theta c_*),\qquad
   \frac{b_-}{n}\frac{\delta}{\delta_*}c_*+
                  \theta\mathcal D\,\frac{a_*}{b_*\delta_*}.
$$
其中 $\delta\le d_*\delta/\delta_*\le d$，$-c_n\le c_*\delta/\delta_*\le c$。两处分别取 $\theta\in[G_L,G_+]$、$\theta\in[-\sigma_+,-\sigma_-]$，后者可用 $\sigma_-=H_-x/((R')^2\chi_+)$。对矩形检查角点的理由同轴复核。带宽偏差始终来自同一份通过检验的律。

逐项算术核对覆盖 1,920 个联合回归系数、271,180 个列和边际对。2,306 组长列，1,798 组短列，较旧判据多通过 392 组。这部分核对不代替整盒验证。

## 7. 回归的真实二阶矩

本节用 $G=H/T$，$W=G'_X$，$\delta_X=(P_X-P_0)/T_0=-(\beta Q+G_0W)$。用星号表示真实回归系数，$\Delta_*=a_*d_*-\beta c_*^2$。保留例外质量 $\mu=\sum_I t_i/U\in[m_0,m]$，并记
$$
 C_1=\sum_I t_i g_i/U,\quad C_2=\sum_I t_i g_i^2/U,\quad
 w=U/b,\qquad
 a_*=1-\beta w\mu,\quad c_*=w C_1,\quad d_*=1-w C_2.
$$
以 $c,e$ 上包 $|C_1|,C_2$，$w_-=U_-/b_+,\ w_+=\min(1,U_+/b_-)$。取 $a=1-\beta_+w_+m,\ d=1-w_+e,\ \Delta=ad-\beta_+ w_+^2c^2$。以下仅当 $a,d,\Delta$ 均正时使用。由[回归式 (12)](SHIFTED_LAYERS_ZH.md)和 $\operatorname{Cov}(X)=\Sigma_{II}$，将 $S_0,S_1$ 的协方差代入两行系数，得到
$$
 \beta\mathbb E Q^2=d_*/\Delta_*-1,\qquad
 \mathbb E Q W=c_*/\Delta_*,\qquad
 \mathbb E W^2=a_*/\Delta_*-1 .
$$
于是可令 $v^2\ge\mathbb E W^2,\ D_\delta^2\ge\mathbb E\delta_X^2$，其中
$$
 v^2=a/\Delta-1,\qquad
 D_\delta^2=\beta_+(d/\Delta-1)+2\beta_+|G_0|_+ w_+ c/\Delta+|G_0|_+^2 v^2 .
$$
二者均可与旧上界取小。再令 $S=\sum_I (t_i/U)Y_i$。由同一中心的剥离定义，
$$
 C_1=\mu G-S/H,\qquad
 C_2=\mu G^2-2GS/H+(yB-US^2/T_0)/H^2,\qquad
 |S|\le\sqrt{\mu y B}.
$$
由 $R_X=\beta(n-T)Q-HW$，
$$
 \begin{aligned}
 -\mathbb E[R_XW]\Delta_*/H
   &=a_*w C_2+\beta w^2 C_1^2-G C_1\\
   &\le w C_2-G C_1\\
   &=-(1-w)\mu G^2+(2w-1)G(C_1-\mu G)+w(yB-US^2/T_0)/H^2 .
 \end{aligned}
$$
中间一步使用 $C_1^2\le\mu C_2$。若 $w_-\ge1/2$，取
$$
       G(C_1-\mu G)\le
       \min\left(\sqrt{m y B}/T_-,\,G_+ c,\, c^2/(4m_0)\right)
$$
并在 $m_0=0$ 时删去最后一项。换成同盒的有理上端，丢弃 $-US^2/T_0$，将所得右端与 0 取大后除以 $\Delta$，得到 $C_+\ge-\mathbb E[R_XW]/H$。可再与 $r_Rv/H_-$ 取小，其中 $r_R^2\ge\mathbb E R_X^2$。在 [式 (17)](SHIFTED_LAYERS_ZH.md) 中从而可取
$$
     |B_0|/D\le B_{\rm up}
       =\max(1+C_+,\,r_Rv/H_--1)+V_+/(D_-H_-P_b^2).
$$
此处 $P_b\le T_0,\ D_-\le D=1-\beta-2G_0$。

## 8. 单位斜率

令 $p_0=1-G_0\ge p>0,\ P_0=T_0p_0$。对每个例外状态取
$$
       a_X=1+\min(\delta_X,\delta_X/4)/p_0,\qquad
       q_{\min}=1-\epsilon/p>0,\quad
       L=1-\frac{3D_\delta}{8p}.
$$
由 $\mathbb E\delta_X=0$ 有 $a_X\ge q_{\min},\ L\le\mathbb E a_X\le1$。写 $M_X=H m_X/D,\ \lambda=D'/D$，则由[式 (17)](SHIFTED_LAYERS_ZH.md)
$$
 M_X=\lambda(1+W)+(p_0+\delta_X)/(D T_0),\qquad
 \bar M=\mathbb E M_X=1+b/(DT_0)\le M_+=1+b_+/(D_-P_b).
$$
故 $\|M_X-\bar M\|_2\le v+D_\delta/(D_-P_b)$。还可利用
$$
 \mathbb E\frac{M_X^2}{a_X}=
       \bar M^2(2-\mathbb E a_X)+\mathbb E\frac{(M_X-\bar M a_X)^2}{a_X}.
$$
乘以 $f^2/H^2$ 后得到可用的 $b_2$ 上界
$$
 \frac{f^2}{H_-^2}
 \min\left\{
   \frac{M_+^2+(v+D_\delta/(D_-P_b))^2}{q_{\min}},\
   M_+^2(2-L)+
   \frac{[v+(1/(D_-P_b)+M_+/p)D_\delta]^2}{q_{\min}}
 \right\}.
$$
令 $b_1\ge\max |m_X|/(Da_X)$ 沿用逐点估计，取
$$
 \Lambda\ge\max\left(f b_1,\frac{B_{\rm up}+\sqrt{B_{\rm up}^2+4Lb_2}}{2L}\right).
$$
用[仿射层第 4 节](REVIEW_AFFINE_ZH.md)的两条斜率检验，把 $s=.7$ 换为 $s=1$，$P_*$ 换为 $vD_\delta/(p q_{\min})$。这是因为 $|1-a_X|\le|\delta_X|/p$。两式均通过且已保证 $f>f_0$ 时用单位斜率，未通过时取 $s=0$。无斜率时仍依靠第 4 节 $\max(.215,\phi(P_X))$ 的检验和 $f_0 b_1\le.64$。

单位斜率时层内振幅为 $A=a_X+(k-P_X)/P_0$。若 $\delta_X\le0$，则 $A=k/P_0>0$。若 $\delta_X\ge0$，则 $A\ge1-s_d/P_0>0$，这里 $|k-P_X|\le s_d$，由程序的 $p-\epsilon-s_d/P_b>0$ 即知。对 $l=k/T_0$，
$$
       A\le\min\left(\frac lp,\ 1+\frac{(l-p)/4+3s_d/(4P_b)}p\right).
$$
故 $K_1=\sup A/l\le1/p$，且第二项开始起作用的分界为 $l=p+s_d/P_b$。每段 $A^2/l$ 仍用仿射上包平方除以 $l$ 的凸性在两端检验。无斜率时按原证明取 $1+\min(l-p+s_d/P_b,(l-p+s_d/P_b)/4)/p$。

## 9. 以同一整数区间实现两种符号律

取单位斜率，符号均值为 $\sigma_X$，已知 $|\sigma_X|\le\zeta\le1$。给定符号 $J=\pm1$，上端律需要均值 $P_X+t,\ t=f(J-\sigma_X)$，方差 $\nu=V'-f^2(1-\sigma_X^2)\ge1/4$。下端律用 $t=0,\nu=V'$。两种情形都满足
$$
   |t|\le t_+=f(1+\zeta),\qquad
   \nu+t^2\le v_+=V_++2f^2\zeta(1+\zeta).
$$
选 $[\lceil P_X-s_d\rceil,\lfloor P_X+s_d\rfloor]$，左右端点距离 $P_X$ 分别为 $l,h\ge s_d-1$。两端点的混合可实现方差 $(l+t)(h-t)$。先取 $s_d=1+\sqrt{v_+}$，该方差至少为 $v_+-t^2\ge\nu$。再与相邻整数律混合即得准确方差。也可试满足下式的半整数 $s_d$，在实际核验后取两者较小值
$$
      s_d\ge1+t_+,\qquad s_d(s_d-1)\ge v_++t_+.
$$
确实，$2s_d$ 为整数时 $l+h\ge2s_d-1$，且 $s_d-1\le l,h\le s_d$。端点乘积至少为 $(s_d+|t|)(s_d-1-|t|)\ge\nu$。取这两种方差的混合只改变整数层的支撑，仿射律的两个矩条件保持不变。

[斜率程序](review_band6_slope.py) 实现第 7、8 节，[半整数程序](review_band6_partition.py) 另加入第 9 节。用 GMP 和 Fraction 重算 1,720 组回归矩，1,684 组改进了交叉项。2,600 组整数律含 41,571 个有理原子，其中 638 组采用半整数半径。计算从 $(S_0,S_1)$ 的原始协方差重求二次型，再对整数律逐原子重算均值、方差和仿射层的两个矩条件。

## 10. 在同一轴盒内细分 $\chi$

令 $\chi=1-T/n$。在[原轴检验](guard_axis_shift.py)尚未通过的盒上，可把 $\chi\in[\chi_-,\chi_+]$ 再二分。设一段为 $[l,h]$，原物理量的上、下包带下标 $+, -$。由于 $T/N=(1-\chi)/z$，取
$$
 t_l=\max((T/N)_-,(1-h)/z_+),\qquad
 t_h=\min(T_+/(R')^2,(1-l)/x).
$$
这里 $T_+$ 的存储约定为 $(R')^2(T/N)_+$。收紧 $T_-\ge t_l R^2,\ T_+\le t_h(R')^2$ 后，使用
$$
 C\ge T_-l,\quad H\ge\sqrt{C_-U_-},\quad
 \frac{\sqrt{U_-l/t_h}}{R'}\le G\le
   \frac{\sqrt{b_+h/t_l}}R,\quad
 \sigma\le\frac{z_+}{R}\sqrt{\frac{b_+t_h}l}.
$$
再由 $G\le g(T/d)$ 得 $a\ge\kappa_-t_lH_-/(R'b_+(1-2t_l/R'))$。若 $t_l>t_h$ 或更新后 $T_->T_+$，排除此段。其余在更新后的盒内独立完成原三轮回代与余组核验。每次从原始轮廓的上下包计算子区间，用完恢复。所有子段均通过时才接受原盒，且程序核对接受子段的长度之和。[分段公式](review_band6_chi.py) 与[区间程序](review_band6_partition.py)仅在本次调用内有效。

正式验证在每个例外盒尝试 $h=1,.75,.6,.5,.45,.4,.35,.3$ 的八份倾斜参数，必要时仍可用旧的带哑标签构造。$h$ 在此处指第 6 节的权重参数。探针和带有 FAIL 的日志均不计入整数覆盖。

## 11. 上端第一片

第 20 版整数比较留下 172 格。对 $r\in[6.75,7],\ z\in[.7702,.7898]$，宽度 $.005$，切点 $.185$，衰减率 $.29$，[第 5 条正式记录](review_band6_axis_partition5.log)有水位叶盒 15,257 个，排除 531，最大深度 16，体积 $7/33750$。轴盒从 $[0,V_{\max}-1/4+\Delta]\times[0,e_+]\times[0,1]$ 开始。通过 1,131 叶，含 134 个排除盒，最大深度 15，体积
$$
               \frac{5475350740485144038779}{2025000000000000000000}.
$$
精度比上界 $.999914$，$R\le.433584,\ X\le.286023$。第 10 节的分段使 768 个原先未过的盒获得证明，包括 746 个精度比障碍。后续节的边权改进未用于此片。

覆盖日志以 $r_-^3\le d\le r_+^3,\ (z_-n)^3\le d^2\le(z_+n)^3$ 逐格验证，得到可合并输入的 31 段、31 格。本档此时余 141 格，全部 $r<6.75$。

~~~text
python -B review_band6_partition.py 4 6.75 7 .7702 .7898 .005 .185 .29 54 10500 mean
~~~

第一个参数 4 是 $\chi$ 最多细分层数。仅核对时使用横线，以尚不存在的 CSV 路径替代横线即可另存覆盖表。

## 12. 用零均值改进线性边权的能量界

本节使用[线性边权](LINEAR_CLIQUE_ZH.md)的变量，$x_i=t_i/T_0,\ \sum x_i=1,\ \sum x_i r_i=0$。为避免与剥离参数混淆，边权中的 $B$ 写作 $B_{\rm e}$。设 $k_-\le k\le k_+$，$X\ge k\max x_i,\ R\ge\max |r_i|,\ E\ge(k-1)\sum x_i r_i^2$，其中 $k_-\ge2,\ 0<R<1/2,\ 0<X<1/2$。记
$$
 A=1-X,\quad C=1-2X,\quad d_\pm=A\pm CR,\quad q=X(1+2R)/(1+R).
$$
改进后的核心不等式为
$$
        E_Z\le \mathcal E=
         \frac{E A}{d_-\left(A+\dfrac{C E}{(k_+-1)R}\right)} .        \tag{1}
$$
确实，$1+2r_i>0$，故 $Z_i$ 分母至少是 $A+C r_i$。令 $v=\sum x_i r_i^2$，$t=v/R\le R$。在 $[-R,R]$ 上，$f(w)=w^2/(A+Cw)$ 的三阶导为 $-6A^2C/(A+Cw)^4<0$。在 $-R$ 插值、在 $t$ 处取值和切线的二次 Hermite 多项式是全段上包，因为余项符号由 $f'''(\xi)(w+R)(w-t)^2$ 决定。二次式的期望只看前两个矩。改用均值零、方差 $v$ 的两点律 $-R,t$ 后上包取等，故
$$
        \sum x_i f(r_i)\le
        \frac{t R^2/d_-+R t^2/(A+Ct)}{R+t}
           =\frac{vA}{d_-(A+Cv/R)} .
$$
乘以 $k-1$，右端对 $(k-1)v$ 及 $k$ 分别单调递增，得到 (1)。此处 $v=0$ 时结论也成立。

令 $l=k/T_0\in[l_-,l_+]$，$T_0\le T_+-U_-m_0$，可取 $k_+=\lfloor l_+(T_+-U_-m_0)\rfloor$。当前余组有 $|g_i-G_0|\le w$，$w=c(1-f y_0)\sqrt{\max(B_1,f_0^2)}/H_-$ 用实际切点 $c$ 和衰减率 $f$。由 $t_i=(\eta-g_i)/(\kappa+2(\eta-g_i))$ 可得
$$
 \begin{aligned}
 L&=(\eta_--G_{0,+}-w)_+,\quad Q=(\eta_+-G_{0,-}+w)_+,\\
 \rho_i&\ge q_0=l_-\frac{L}{\kappa_++2L}\frac{1-2R}{1-R},
 \qquad X\gets\min\left(X,l_+\frac{Q}{\kappa_-+2Q}\right).
 \end{aligned}
$$
再由 $y_i=x_i(1+r_i)$ 及余组至多 $d$ 个标签，
$$
       B_{\rm e}=k\sum_i y_i^2-k\sum_i x_i^2 r_i^2
         \ge B_-:=\max\left(q_0,\frac{k_-}{(R')^3}-\frac{XE}{k_--1}\right).
$$
此处 $R'$ 是 $d^{1/3}$ 的上端。上包也可收紧。$\sum_i x_i(1+2r_i)=1$，且该概率下 $g_i$ 的均值至少为 $G_{0,-}-2c_g$，其中
$$
       c_g^2=\frac{EU_+z_{J,+}B_1}{(k_--1)H_-^2P_b}
$$
来自 Cauchy 和 $\sum x_i(g_i-G_0)^2=U z_J B/(H^2T_0)$。$g\mapsto(\eta-g)/(\kappa+2(\eta-g))$ 凹且递减，所以
$$
       B_{\rm e}=l\sum x_i(1+2r_i)t_i\le
       B_+:=\min\left(X,l_+\frac{(\eta_+-G_{0,-}+2c_g)_+}
            {\kappa_-+2(\eta_+-G_{0,-}+2c_g)_+}\right).
$$

在[固定总数第 23.1 节](UNIVERSAL_GEOMETRY_ZH.md)式 (57) 中保留有限 $k$ 的系数。若 $\mathcal E<1$，令 $j(x)=x/(1-x)$，
$$
 \begin{aligned}
 c_x&=\frac{(1-1/k_+)(1-B_-/k_+)}{1-\mathcal E},\qquad
 c_y=(1-1/k_+)(1-B_-),\\
 d_y&=c_y[j(q)-j(q_0)]^2,\qquad
 y_0'=\frac{c_y}{k_-}\max\{j(B_+)-j(q_0),j(q)-j(B_-)\}^2,\\
 X_2&=c_x[(R/d_-+R/d_+)/2]^2+y_0',\quad
 l_2=c_x[(R/d_--R/d_+)/2]^2,\quad X_e=\mathcal E/(1-\mathcal E),\\
 T_b&=k_-(1-B_+)/(1-B_+/k_-).
 \end{aligned}
$$
这是由于 $a_{\rm e}/(1-E_Z)\le c_x$，$kb'\le c_y$，$Y_i=j(\rho_i)-j(B_{\rm e})$。$k(1-B_{\rm e})/(1-B_{\rm e}/k)$ 对 $k\ge2$ 递增、对 $B_{\rm e}$ 递减。对角项有
$$
 D_i=\frac{kx_i[1+r_i-kx_i(1+2r_i)]}{1-B_{\rm e}/k}
 \le\frac{u(1+R-u(1+2R))}{1-B_+/k_-},\qquad
 u=\min\left(X,\frac{1+R}{2(1+2R)}\right).
$$
当该值至多 $1/2$、$T_b>4$ 时，即可将上面六个量代入式 (58)。[程序](review_band6_edge.py)只在原判据尚未通过时使用此节，也把高标签计数的 $s_d/C_-$ 换成 $s_d/\max(C_-,\chi_-R_{\min}^2/z_+)$，因为高标签质量 $n-T=n\chi\ge C$。

逐项复算的 600 组边权均通过 (1) 的直接核对。满足 $\mathcal E<1$ 的 598 组含 34,822 个坐标，均核对了原始逆矩阵的中心偏移、坐标范围和能量。474 组满足第 23.1 节的充分条件。剩余样本未通过这个充分条件。

切换到标准库分数后，第二后端结果也逐项相同。

## 13. 第二条整片证书

在 $13/2\le r\le27/4,\ .7777\le z\le.7999$ 上继续使用半整数半径和 $\chi$ 分段，尚未启用第 12 节的改进。精确命令如下。

~~~text
python -B review_band6_partition.py 4 6.5 6.75 .7777 .7999 .005 .185 .29 54 11500 mean
~~~

[第二片日志](review_band6_axis_partition6.log)中水位验证共 29,915 叶，其中排除 1,493 叶，最大深度 17，体积 $37/146250$。轴验证共 2,184 叶，其中排除 313 叶，最大深度 17，体积 $45838865955074016352893/16900000000000000000000$。精度比向上取到百万分位至多 $0.999988$。

按第 20 版冻结的有限表，覆盖核对给出第二片新增 41 格，合第一片的 31 格共计 72 格，压成 64 段。尚余 100 格，均位于 $6\le r<13/2$。

## 14. 第三条整片证书

在 $25/4\le r\le13/2,\ .7793\le z\le.8056$ 上启用第 12 节的改进。保留第 20 版作为可复算基准，同时用第 22 版重新核对整数缺口。

[第三片日志](review_band6_axis_edge7.log)中水位验证共 4,244 叶，其中排除 196 叶，最大深度 14，体积 $263/812500$。轴验证共 6,522 叶，其中排除 913 叶，最大深度 19，体积 $88010776760206404046827/31250000000000000000000$。精度比向上取到百万分位至多 $0.999998$。

第 20 版核对给出第三片新增 48 格，三片共计 120 格，压成 94 段。第 22 版核对给出第三片新增 45 格，三片共计 114 格，余 46 格，分别在 $[6,49/8)$ 和 $[49/8,25/4)$ 各 23 格。

## 15. 第四条整片证书

在 $49/8\le r\le25/4,\ .7837\le z\le.8103$ 上继续使用第 12 节。

[第四片日志](review_band6_axis_edge9.log)中水位验证共 16,305 叶，其中排除 568 叶，最大深度 16，体积 $19/109375$。轴验证共 6,238 叶，其中排除 896 叶，最大深度 19，体积 $165739576934561328621047/60025000000000000000000$。精度比向上取到百万分位至多 $0.999996$。

第 20 版核对给出第四片新增 25 格，四片共计 145 格，压成 109 段。第 23 版核对给出第四片新增 23 格，四片共计 137 格，余 14 格全部在 $[6,49/8)$。

## 16. 第五片通过并清空第六档

取 $6\le r\le49/8,\ .7894\le z\le.8148$，仍用本页第 1 至 4 节的水位、唯一高标签和小方差证明，保留 $f_0=.19$、$y\le.503$。在第 5 至 12 节基础上，使用[有符号位移和回归](REVIEW_BAND5_ZH.md)第 5 至 11 节。位移分十段，$B,y,x,\chi$ 同时剖分，其中 $x$ 是实际例外质量除以质量上界。叶盒按体积有理求和，整片总量须等于初始盒的四维体积。第五档第 12 节以后的改进不用于此证书。

[第五片完整日志](review_band6_axis_joint1.log)中水位验证 2,242 叶，排除 148 叶，最大深度 13，体积 $127/735000$。四维验证 8,784 叶，排除 2,098 叶，最大深度 21，体积
$$
     \frac{3296977390914735926212919407475081}{3000000000000000000000000000000000}.
$$
精度比向上取到百万分位为 $1.000000$。程序用未截断的有理数核验 $\mathrm{ratio}\le1$，没有据此声称存在严格的统一余量。水位和轴的五片合计分别为 67,963 叶与 24,859 叶，其中排除 2,936 叶与 4,354 叶。

| 基准 | 初始缺口 | 前四片 | 第五片新增 | 尚余 |
|---|---:|---:|---:|---:|
| 第 23 版 | 151 | 137 | 14 | 0 |
| 第 31 版 | 109 | 99 | 10 | 0 |

[第五份合表](review_band6_cover5.csv)固定使用第 23 版，共 120 个闭区间，逐一展开恰为 151 个不同整数对。与该版有限表及原有证明合用，$216\le d\le342$ 不再有缺口。第 20 版的 27 个剩余格不能全部归给第五片。对同一缺口另启的旧三维验证在 5,000 叶后停止，未计入合表。复算合表时可把输出文件参数换成短横线。

本档采用总质量界。强制禁用贪心前缀后的程序与本档原有输出一致，见[同一中心证明及统一重放](REVIEW_CENTERED_ZH.md)。单独核验第六、七档使用以下命令。

~~~text
python -B review_band67_bridge.py check review_band67_bridge1.json
python -B -u review_band67_bridge.py replay review_band67_bridge1.json
~~~
