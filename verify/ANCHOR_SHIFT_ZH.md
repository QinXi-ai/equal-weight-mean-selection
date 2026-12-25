# 用极值交换压缩低标签并限制余组的方差

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

对所有正整数预算和任意欧氏几何，得到以下工作定理
$$
                   d\ge1728\quad\Longrightarrow\quad C(d,n)=E(d,n).
$$
本篇补上 $12\le r=d^{1/3}\le15$。[有符号的中心移动](SIGNED_SHIFT_ZH.md)及其引文处理 $r\ge15$。大预算、换支点和相邻分支相等时均保留。下文有限小数均为准确分数。

关键改变是只需处理**假设存在严格反例时的一个极值支持**。在该支持上，交换不等式把每个非锚点的目标压到水位截断点以下。再利用同一个上界限制剥离的费用，保证激活时的配对全取反号。

## 1. 从极值到两个同时可用的交换界

用[同一余组中心](RANGE_COST_ZH.md)的符号。$N=r^2,\ z=N/n,\ b=nE(d,n),\ \beta=b/n,\ u=1-\beta,\ \eta=1-b,\ \kappa=u-2\eta$。小预算 $z>.728$ 和初步水位检验由[水位核查](REVIEW_LAYERS_ZH.md)第 3、4 节 $R=12$ 这一行处理。以下 $n\ge12$。

假设 $B_{\rm true}=nC(d,n)>b$。由[联合驻点](ADJACENT_COUNTS_ZH.md)第 1 节，可取仿射无关的极值支持、正目标总和 $n$ 和**同一份**最近整数计数律，支持大小至多 $d+1$。取最大目标为 $A_*$，任一其他目标记为 $x$。由[极值交换](FINITE_BRIDGE_ZH.md)式 (33)、(36)，
$$
 4bA_*x\le A_*+x,\qquad x\le1/(2b),\qquad
 2bx-\kappa x^2\le\eta+\sqrt{b(1/A_*-1/n)}.                       \tag{1}
$$
最后一式只在已经保证 $A_*>1/(2b)$ 时使用。

还有更强的[两坐标交换式](UNIVERSAL_GEOMETRY_ZH.md) (29)
$$
 \left(2b-\kappa x-\frac{2b}{A_*+x}\right)x
 \le\eta+\sqrt{b\left(\frac1{A_*+x}-\frac1n\right)
                         \left(1-\frac{4bx}{1+x/A_*}\right)}.   \tag{2}
$$
其来源是两点交换给出的一个 $|Q|\le1$，满足 $\mathbb E[QK_i]=-B_{\rm true}x,\ \mathbb E[QK_0]=B_{\rm true}A_*$。向误差方向 $K_i/x-K_0/A_*$ 与 $K_i+K_0-x-A_*$ 投影，两方向正交。用 $(1-Q)(K_i-1)\le K_i(K_i-1)$ 后，左侧还可多保留非负项 $2(1-x)(\mathbb E K_i-B_{\rm true}x)$。丢弃它并将两侧先除以真实系数，左侧移入 $-\eta$ 后随系数增大，右侧根项递减，故可在 $b$ 上检验。这里允许任意尾标签出现重复。

在这个极值支持上重新以 $b$ 构造计数律。若其误差矩为 $b(\operatorname{diag}x-xx^\top/n)$，在同一几何上取误差平方的平均，便与最近误差的极值 $B_{\rm true}>b$ 矛盾。新律无须支撑在原来的最近计数上。

## 2. 唯一高标签与逐点上界

低目标记 $t_i$，其余目标称高标签。定义
$$
 \begin{gathered}
 g(t)=(\eta-u t)/(1-2t),\quad g_i=g(t_i),\quad
 \tau=(\eta+\sigma)/(u+2\sigma),\quad
 T=\sum_{\rm low}t_i,\quad H=\sum_{\rm low}t_i g_i=\sigma(n-T),\\
 C=T(1-T/n),\quad G=H/T,\quad U=H^2/C,\quad
 bF=\sum_{\rm low}t_i g_i^2+(n-T)\sigma^2,\quad V=bC-H^2 .
 \end{gathered}
$$
高标签的 $g_i$ 取 $-\sigma$。无高标签、$H=0$ 或原单方向通过的情形已解决。对其余情形，使用[固定总数几何](UNIVERSAL_GEOMETRY_ZH.md)第 13 节的二元拆分和 10.1 第二条。对角总量为 $bn$，各个 $1/(bn)+g_i^2/b^2<1$。因此只需考虑
$$
 b(1-F)<\frac{(\eta+\sigma)^2}{4bJ},\qquad
                   J=\tfrac14[1-(2bn-1)^{-2}].                 \tag{3}
$$
于是[预算分段](SECTOR_COST_ZH.md)第 1 节的等量替代、四次 Bernstein 排除和上下包全都可用这个 $J$。在 $\alpha=1/r\in[\alpha_-,\alpha_+],\ z\in[z_-,z_+]$ 的盒内，以 $\mu=z_+\alpha_+^2$ 上包 $1/n$，下包取 $J_0=[1-(\mu/(2b_- -\mu))^2]/4$。先前 $R=12$ 的统一外包也仍然成立。

设高标签有 $h+1$ 个。以 $L=\max_{0\le t\le\tau}t(g(t)+\sigma)^2$ 记峰值。[异质项界](SHARED_LAYERS_ZH.md)第 2 节给出 $dL\le b+n\sigma^2$，而
$$
 bF+n\sigma^2=\sum_{\rm low} t_i(g_i+\sigma)^2\le(d-h)L .
$$
所以 $(h/d)(b+n\sigma^2)\le b(1-F)$。由 $4J\ge1-1/(bn)$ 得
$$
 \frac hr\le
 \frac{(r\eta+r\sigma)^2}{b(1-1/(bn))(b+(r\sigma)^2/z)}.        \tag{4}
$$
记 $E_\pm,s_\pm$ 分别外包 $r\eta,r\sigma$。取 $b_-,E_+,z_+,\mu$ 后，右端关于 $r\sigma$ 在 $s_*=\min(s_+,b_-z_+/E_+)$ 达到所需上包，记作 $D_h$。

[水位程序](guard_anchor_water.py)先用 $T/N\le t_+$ 和 $x\le c_x$，得到
$$
       (n-A_*)/N\le t_2=t_++\alpha_+D_h c_x .
$$
从 $c_x=1/(2b_-)$ 开始，若 $2b_-(1-z_+t_2)>\mu$，则 $A_*>1/(2b_-)$ 且
$$
 1/A_*\le I=\mu/(1-z_+t_2),\qquad
 \sqrt{b(1/A_*-1/n)}\le\alpha_+ z_+\sqrt{b_+t_2/(1-z_+t_2)}.
$$
以 $\kappa_+=2b_+-1-z_-\alpha_-^2 b_-$ 上包 $\kappa$。由 (1) 可同时用 $1/(4b_--I)$ 和第二条不等式右端除以 $2b_--\kappa_+c_x$ 上包 $x$。最多迭代七次。再用 (2)，以 $2b_--\kappa_+c_x-2b_+ I$ 下包左侧系数，右侧的最后一因子用 $(1-4b_- x/(1+c_x I))_+$。当左侧系数为正时左增右减，七次二分给出上包，至多重复六轮。程序只保留 $c_x<\tau_-$ 的盒。故唯一高标签就是 $A_*=n-T$。达不到严格间隙时自动分盒，不丢掉任何可能的轮廓。

现在 $\sqrt{b(1/A_*-1/n)}=\sigma\sqrt{b/U}$，上面的 $I$ 改用 $t_+$。令 $v=x/(\eta+\sigma)$。对 (2) 除以 $\eta+\sigma$ 后，右边至多为
$$
 1+\frac{\sigma}{\eta+\sigma}
 \left[\sqrt{\frac{b_+}{U_-}
   \left(1-\frac{4b_- v\,\alpha_-(E_-+s_-)}{1+c_x I}\right)_+}-1\right].
$$
用 $s_-/(E_++s_-),s_+/(E_-+s_+)$ 两端取大。做四轮，每轮九次二分。二分只在中点的左侧下界大于等于右侧上界时移动上端点。若左侧系数非正，不会移动上端点。每轮可用 $\alpha_+(E_++s_+)v_+$ 缩小 $c_x$。最终取
$$
 \begin{aligned}
 S&=\min(1,\kappa_+v_+/(1-2c_x)),\\
 g_f&=\max\left((1-S)\alpha_- E_- - S\alpha_+s_+,
                \frac{\alpha_-E_--c_x}{1-2c_x}\right).
 \end{aligned}
$$
由 $\eta-g_i=\kappa t_i/(1-2t_i)$ 即得
$$
      (\eta-g_i)/(\eta+\sigma)\le S,\qquad g_f\le g_i\le g_+ .
$$
每个水位盒另验 $-g_+g_f\le z_-\alpha_-^2 b_-$，故任意两个低标签有 $\beta+g_i g_j\ge0$。这是局部检验，合并多盒后只需保留核非负的结论。

## 3. 由目标截断得到的附加代价

除下列改动外，沿用[同一余组中心](RANGE_COST_ZH.md)第 1 至 6 节和[有符号的中心移动](SIGNED_SHIFT_ZH.md)第 1 至 5 节。取
$$
 \Delta=.51/144,\quad B=V-1/4+\Delta,\quad B_+=\max(B,.21^2),\quad e=.82 .
$$
因 $r\eta\le1.90,\ u\ge1-.728/144$，有 $T\le d\eta/u<1.92N<435$。故在所有 $V-E/U$ 的检验中 $U/b\le1-V/435$。式 (3) 给出
$$
  V-E/U=bC(1-F)<\frac{(1+a)^2}{4J_0}(1-V/435).
                                                                    \tag{5}
$$
低组补足至 $d$ 个，令
$$
 \begin{gathered}
 \bar t=T/d,\quad H_*=d\bar t g(\bar t),\quad
 Y_i=H(G-g_i),\quad E=\sum t_iY_i^2,\quad
 a=H(\eta-G)/U,\quad q=H(H_*-H)/T,\quad\rho=Tq/B,\\
 M=\sum_I t_i,\quad m=M/U,\quad T_0=T-M,\quad
 s=\sum_I t_iY_i/T_0,\quad E_c=\sum_I t_iY_i^2+T_0s^2,\\
             y=E_c/(UB),\qquad z_J=(E-E_c)/(UB).
 \end{gathered}
$$
最大化 $\Phi(y)-m$，取
$$
 \Phi(y)=\frac{B}{B_+}\frac{y}{.156^2(1-.29y)},\qquad
 c=.156(1-.29y)\sqrt{B_+}.
$$
仍有 $\Phi'(y)=B/c^2$。例外标签 $i\in I$ 满足 $|Y_i+s|\ge c$，余组 $J$ 满足反向不等式。$m\le\Phi(y)$，且 $.156^2(1-.29e)\ge.12^2$，故可直接用[小方差](REVIEW_LAYERS_ZH.md)第 6 节式 (7) 的质量界，那里只需这个界。$B=0$ 时 $E=0$，取空例外组，$y=z_J=m=0$。其余情形 $0\le \rho\le1/2$。

记 $w_i=t_i/U,\ u_i=Y_i/U$。因为 $H(\eta+\sigma)=U(1+a)$，由第 2 节有
$$
           0<a+u_i\le (1+a)S,\qquad u_i\le1\quad (t_i>0).
$$
对[同一余组中心](RANGE_COST_ZH.md)式 (7) 约去共同因子，得到
$$
              \sum_i w_i\,\frac{(Y_i+q)^2}{a+u_i}\le\rho B .     \tag{6}
$$
仍对 $1-2\rho$ 使用该文式 (8) 的十二段。在第 $j$ 段上有 $a\le a_j,\ \rho\le r_j$，令 $K_j=(1+a_j)S$。则
$$
 (y+z_J)B+\sum_i w_i(Y_i+q)^2\left[\frac{K_j}{a_j+u_i}-1\right]_+
                  \le K_jr_j B.                                 \tag{7}
$$
理由是 $K_j/(a+u_i)\ge1$，且 $\sum w_i(Y_i+q)^2\ge E/U$。用 (7) 的 $y+z_J\le K_jr_j$、原始费用和 (5) 排除不可能的段。对余下的段取
$$
        A=\max_j a_j,\qquad K=(1+A)S,\qquad D_S=\max_j(K_j r_j).
$$
由于 $(1+a)/(a+u_i)$ 随 $a$ 递减，(7) 的左端仍可用 $K,A$ 构成的相应项，下界同时有效。右端用 $D_SB$。这样保留了同一段内两项乘积的限制。原方法中不乘 $S$ 的费用仍可同时使用，尤其是中心负移界、两项负例外额外费用。对 $Y_i<0$ 的新费用也可直接代入带符号的下界 $L_n$。

### 3.1 对中心区间分别计费

写 $B_0,B_1,y_0,y_1,m_0,m_1$ 为盒端点，$c_0,c_1$ 为切点外包，$T_b,H_b,U_\pm$ 为当前预算段的界。取
$$
 P_b=T_b-U_+m_1,\qquad \lambda_b=\sqrt{m_1 y_1 B_1/(T_bP_b)}.
$$
只在 $c_0>U_+\lambda_b$ 时用以下分离估计。按[有符号的中心移动](SIGNED_SHIFT_ZH.md)第 3 节将 $[-U_+\lambda_b,U_+\lambda_b]$ 等分为八段。若 $s\in[l,h]$，则正例外有 $Y_i\ge h_p=c_0-h$，负例外有 $-Y_i\ge h_n=c_0+l$。令
$$
 \begin{aligned}
 j_*&=(K-A)_+,\qquad q_+=B_1/(2T_b),\\
 q_-&=\min\{y_0B_0/((1+A)2\cdot15^2),AU_-,j_*U_-\},\\
 p_*&=\frac{(h_p+q_-)^2}{(A+h_p/U_-)(j_*+h_p/U_-)}\quad(j_*>0).
 \end{aligned}
$$
首个下界用 $T<2N,\ y\le(1+A)\rho$。$j_*=0$ 时取 $p_*=0$。正例外的额外费用除以 $w_i$ 至少为 $p_*(j_*^2-u_i^2)$。在 $0\le u_i<j_*$ 时，约去 $j_*-u_i$ 后只需 $(Y_i+q_-)^2/[(A+Y_i/U_-)(j_*+Y_i/U_-)]$ 随 $Y_i$ 递增，这正是 $q_-$ 的两个截断条件。其余情形下界非正。

若 $h_n/U_+\ge A$，没有负例外。否则负例外费用除以 $w_i$ 至少为
$$
 n_*=(h_n-q_+)_+^2\frac{(K-A+h_n/U_+)_+}{A-h_n/U_+}.
$$
之前的逐点基准至多为 $p_*(j_*^2-(h_n/U_+)^2)_+$。在 $0<j_*\le1$ 时可再上包为 $p_*(1-(h_n/(j_*U_+))^2)_+$。令 $\delta$ 为 $n_*$ 减去该上包，$m_-=\sum_{i\in I,Y_i<0}w_i$。令 $L_1=c_1/U_-+\lambda_b,\ \xi=(K-A-L_1)_+/(A+L_1)$。与原有符号估计相同，得到
$$
 \begin{aligned}
 (1+\xi)Bz_J+\delta m_-
 &\le (D_S-y_0)B_1-\xi P_b\operatorname{dist}([l,h],[0,q_+])^2/U_+\\
 &\qquad -p_*(j_*^2m_0-y_1B_1/U_-^2).
 \end{aligned}
$$
同时保留 $s$ 非正时的两个 $m_-$ 下界。对负例外还可逐段用 (7)，即 $n_j m_-\le(K_jr_j-y_0)B_1$，其中
$$
          n_j=(h_n-r_j B_1/T_b)_+^2
                  \left[\frac{K_j}{a_j-h_n/U_+}-1\right]_+ .
$$
只对 $a_j>h_n/U_+$ 的段求上包，其余段直接有 $m_-=0$。把各段上包取最大，就是程序的 `cap2`。总费用中 $\delta$ 可为负，按其符号选 $m_-$ 的可行端点后跨中心段取大。

### 3.2 将负例外质量与余组能量联立

即使不分中心，也可取 $h_n=(c_0-U_+\lambda_b)_+$。以此计算 $n_j$，得
$$
 z_J\le\max_j\left\{K_jr_j-y_0-\frac{n_j}{B_1}m_-\right\}.       \tag{8}
$$
若 $a_j\le h_n/U_+$，该段 $m_-=0$，所以斜率可任取，程序用 99。粗盒检验失败时，将 $m_-$ 从 0 到当前上包等分为五段。各小段在 (8) 用质量左端取 $z_J$ 的上界，在回归时用质量右端。负数上界排除该段和之后的段。

另外由 (5) 取 $a$ 的下界 $a_-$，同时使用 Jensen 给出的 $a\ge H\kappa\bar t/[U(1-2\bar t)]$。令 $\chi=1-T/n$。恒有
$$
         a+\chi=\eta\sqrt{T\chi/U},\qquad
         T\ge 4aU/\eta^2,\qquad G=\eta\chi/(\chi+a) .
$$
由此下包 $T$、上包 $G$，再用 $g_i=G(1-u_i/\chi)$ 上包正例外上的 $g_i$。在按盒选定更好的 $T_b$ 后，回归时的 $P_b$ 和 $\lambda_b$ 使用同一个新值。程序里的 `dmin` 下包的是以这个 $T_b$ 和实际 $m,y,B,U$ 选取的 $d_b$，不需要把真实 $T$ 当成上界。

## 4. 把计数和权重排在同一序列

沿用[平移分箱](SECTOR_COST_ZH.md)第 3 节及[分开激活](SIGNED_SHIFT_ZH.md)第 4 节。将负例外放在 $[G_{\min},g_+]$ 内一箱。余下例外的区间为 $[g_f,o_p]$，用两个等宽间距平移，裁切后至多三箱。若 $o_p<g_f$，该部分为空。写 $c_g=(-g_f)_+$，以 $w=(1-g_f)U_+m_1$ 上包例外概率总和，$w_n=U_+m_{-,+}$ 上包负例外的概率总和。激活用 $2p_i=2(1-g_i)t_i$。计数激活偏差 $d_0$ 可取四箱一起估计，也可将三箱的估计加上负例外单箱偏差。对权重激活偏差 $d_1$ 使用原文公式，改用新端点和间距。匹配、回归的上界中，低标签 $g_i$ 的下界可从 $-\sigma$ 换成 $-c_g$。控制高标签误差时仍用真实水位的上包。取 $L=2w+d_0$、$L_g,\omega,w_g$ 如前。

由于 $\beta+g_i g_j\ge0$，匹配边都用反号。每条边定向使计数、平移后权重的系数为 $(0,-|g_i-g_j|)$。单身点的系数为 $(1,g_i+c_g)$。按第二系数递增先排所有配对，再补任意数目的 $(0,0)$，最后按第二系数递增排所有单身。两个系数序列同时递增。第二序列除以 $g_++c_g$ 后落在 $[-1,1]$。用[反周期符号](REVIEW_ACTIVATION_ZH.md)第 3 节，任一递增的 $[-1,1]$ 序列都能由同一前缀保证控制。

块数至多 $\lfloor L\rfloor$，程序检查 $L<129$。取 $\max(1,\lfloor L\rfloor)\le j\le128$ 中最小的已验 $h(j)$，补足到 $j$ 个符号，记偏差界为 $h$。去掉虚号，再扣除平移，得到实际符号偏差 $h,(g_++2c_g)h$。每个块使用同一公平符号，块间两两独立，故所有匹配边矩和非匹配边矩正确。最后选激活且符号为正者。例外计数和、加权和相对期望的偏差分别不超过
$$
 s_0=(d_0+h)/2,\qquad
 s_1=\min\{d_1/2,w_g+L_g/2\}+(g_++2c_g)h/2 .
$$

另有两种小质量选择。

* $w\le4$ 时可把全部例外放在一箱内，取 $d_s=\max(2,\sqrt{2w}+5/4),\ L_s=2w+d_s$。若 $\pi L_s/b_-^2\le1$，则匹配可行。取相应补位后的 $h_s$，有 $s_0=(d_s+h_s)/2$。选中点数至多 $(L_s+h_s)/2$，且 $-c_g\le g_i\le g_+$，故 $s_1=g_+(L_s+h_s)/2+c_g w$ 足够。
* $w\le1$ 时直接取每一对的原子概率为 $W_{ij}=t_i t_j(1-\beta-g_i-g_j)$。有 $0\le W_{ij}\le p_i p_j$，上界由核非负得，下界由 $1-\beta>2g_+$ 得。用单点补齐各边际，再用空集补齐总概率。各概率非负，取 $s_0=2,\ s_1=2g_++c_g w$。

余组回归、偏移舍入和固定大小抽样照[有符号的中心移动](SIGNED_SHIFT_ZH.md)第 5 节，偏移系数仍为 $.85$ 和 $.5$，用六条双方向判据与[几何判据](UNIVERSAL_GEOMETRY_ZH.md)式 (17) 的 A、E、F、G、H 行。唯一高标签取剩下的计数，程序仍检查原有的非负和容量限制。由[偏移舍入](SHIFTED_LAYERS_ZH.md)式 (17) 得到低组所有一、二阶矩，固定总数给出其余条目。这样就得到第 1 节所需的矛盾。反向不等式由原稿的合法分支下界给出。

## 5. 复算与整列起点

[区间程序](guard_anchor_shift.py)先拼接水位常数，再覆盖 $(B,y,m/\Phi(y))$ 的闭盒，分母为零时第三个量定义为零。水位与余组两次均核对体积。下表来自第一套精确算术。每个盒内各可用几何判据取最小比值，表中再对整段取最大上包。

| $z$ | 水位盒 | 余组盒 | 其中排除 | 匹配时长上界 | $\epsilon$ 上界 | 判据比值上界 |
|---|---:|---:|---:|---:|---:|---:|
| $[0,.24]$ |2046|2979|664|.999982|.486787|.999895|
| $[.24,.425]$ |2119|1821|247|.999954|.468160|.999992|
| $[.425,.57]$ |2177|1356|105|.999960|.452716|.999989|
| $[.57,.64]$ |1155|857|119|.999208|.426825|.999828|
| $[.64,.695]$ |2281|3310|144|.999538|.446143|.999967|
| $[.695,.728]$ |3502|1133|78|.993525|.404840|.999810|

合计 13,280 个水位盒、11,456 个余组盒，其中 1,357 个余组盒排除。第二套精确算术是标准库 Fraction 对**同一程序**的重放。除引擎名和大整数的显示外，两份记录的 114 行完全一致。首次复核另含小方差 149 个叶盒，其中 20 个排除，$W/D_V\le .779642<2107/2700$。局部核查另含 9,900 次峰值比较、8,160 次逐点费用检查、760 次符号系数检查和 570 个小质量原始矩。

[独立矩重建](audit_anchor_shift.py)覆盖六段，在换支点与包络附近的 132 个质量轮廓上直接还原 342 个例外状态、2,341 个计数层、9,284 个整数原子和 1,452 个原始矩条目。15 例落入小方差，其中 7 例有例外坐标。例子只作构造核验，连续覆盖由区间检验和解析推导给出。

取 $n=202,p=108$，有
$$
          (n-1)p(n-p)-(1728-n-p)^2=29\,828>0 .
$$
该 $p$ 只作越过门槛的见证，无须是该格最大分支。固定它后根式随预算上升，$n=201$ 的实变量上包不超过 $1727$。按[起点推论](RANGE_COST_ZH.md)第 7 节，得到
$$
 \boxed{\displaystyle
 T_n=\left\lceil n-1+\max_{\substack{2\le p\le n-1\\p\in\mathbb Z}}
                \{p+\sqrt{(n-1)p(n-p)}\}\right\rceil\qquad(n\ge202).}
$$

复算使用普通 Python，不开优化。默认在装有 gmpy2 时用 mpq，否则直接用 Fraction。只做一次全量重放和局部检验时，无须安装 gmpy2。两份复算记录的比对需要两种引擎。
