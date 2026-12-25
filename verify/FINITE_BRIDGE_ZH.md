# 一个遗漏位置的回归与中等维数的预算区间

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)  
> 请先读第 62 节及第 48 张表的复算说明。旧表数据和中间边界仅在所述子问题内有效。

## 1. 结果

**当前并表见第 62 节。** [第 48 表](finite_bridge_complete_48.csv) 在 $29\le d\le1000$ 上有 1612 个互不重叠的预算段，每一维都有一条无界尾。原始 [v4](remaining_v4.csv) 的 2596 个待解格中，本路线覆盖 2221 格。[逐格证据索引](finite_bridge_provenance_48.csv)给出文件名及行号。[一键复核包](finite_bridge_evidence_1.zip)包含计算所需的代码和证书。下文第 1 至 61 节按发现顺序列出分批结果，重叠处只取并集。

本页把[逐个固定标签](FROZEN_ZH.md)第 1 节的核心联合律从 $L\ge100$ 扩到 $L\ge7$，允许 $h\ge4$。核心变化是用 $L-1,L$ 两种候选集。小候选集只有一个位置被遗漏。用固定总数抽样时的临时标签做回归，能在这个位置同时补上所有冻结时刻产生的协方差。

结合[允许负系数的传递](SIGNED_CORE_ZH.md)，可以用一批单变量有理区间代替部分低标签多重集网格。对 $29\le d\le1000$，本页的[逐段证书](finite_bridge_cells.csv)有 9,933 条，合并为[3,805 个预算区间](finite_bridge_bands.csv)。其中 665 个区间的右端无界，其余区间共 3,044,946 个格子。这是按本构造单独统计的覆盖量，可以和其他证明重叠。

| $d$ | 本构造给出 $C(d,n)=E(d,n)$ 的预算 |
|---:|---|
| 29 | $n\ge22$ |
| 30 | $n\ge21$ |
| 31 | $n\ge25$ |
| 32 | $n\ge35$ |
| 33 | $n=25$ 或 $n\ge59$ |
| 34 | $24\le n\le33$ 或 $n\ge209$ |
| 35 | $26\le n\le48$ |
| 36 | $26\le n\le88$ |
| 37 | $25\le n\le630$ |
| 38、39 | $n\ge27$ |
| 40 | $n\ge33$ |
| 50 | $n\ge46$ |
| 60 | $n\ge53$ |
| 80 | $n\ge56$ |
| 100 | $54\le n\le160$ |
| 300 | $116\le n\le130,\ 146\le n\le236$ 或 $n\ge327$ |
| 1000 | $277\!:\!312,\ 329\!:\!386,\ 416\!:\!522,\ 588\!:\!855,\ 1081\!:\!2886$ 或 $n\ge15068$ |

表末的冒号表示含端点的整数区间。这里仍有 $2h-2\le J\le2h$ 的实质性限制，尤其是相邻分支换支附近有缺口。第 8 节单独写出用于原问题的充分条件。第 2 至 7 节处理核心联合律，所有小数都表示精确有理数。

## 2. 核心问题与短程传递

写 $j=h-1,\ L=2h+e,\ e\in\{-1,0\}$，$L-1\le J\le L$。第 7 节直接验证 $7\le L\le100$，第 62 节将同一验证扩至 $L=256$，已涵盖本表所用的全部这类核心。若要把一般引理继续用于 $L>256$，可调用[原证明](FROZEN_ZH.md)。令
$$
 c=\frac1{J+1},\quad R=hJ,\quad P=Rc,\quad D=j(J-1),\quad C=jh(J^2-1),
 \qquad A(k)^2=R^2-C/k,\qquad G(k)=R-D/k.
$$
此处 $k$ 是[原证明](FROZEN_ZH.md)中的 $K(k_{\rm old})=1-1/k_{\rm old}$。令 $\rho=1-1/L$，$B=A(\rho)/L,\ g=G(\rho)/L$。目标是对任意 $L$ 个 $0\le y_i\le g$ 同时实现二元变量的边际 $y_i$ 及异项协方差 $-v_i v_s$，其中
$$
 v_i=\frac{B-\sqrt{B^2-4y_i(g-y_i)}}2.
$$
一旦完成该目标，沿原证明第 4 至 5 节的长程传递、排列和分数位置修正即可得到该文式 (2)。那些步骤只用到 $L\ge2h-1,\ J\le L$ 及端点 $A>G$。

取 $\ell_1=L-1,\ell_2=L$。记 $b_i=\ell_i-1,\rho_i=b_i/\ell_i$，令权重 $w_1+w_2=1$ 满足
$$
 \sum_i\frac{w_i}{\ell_i+1}=c,\qquad
 K=\left(\sum_i\frac{w_i}{\rho_i}\right)^{-1},
 \quad \pi_i=w_i K/\rho_i,\qquad p=\pi_1,\quad q=\pi_2.
$$
则 $\rho_2=\rho,\ K=p\rho_1+q\rho_2,\ \rho-K=p/[L(L-1)]$。先设 $0<L-J<1$。端点的结论由有限维概率单纯形的紧性和连续性取得，边际取值同时按 $g$ 等比例移动即可。

把 $k$ 从 $\rho$ 降到 $K$，边际放大为 $Y_i=L y_i$，相异乘积矩放大为 $U_{is}=L(L-1)\mathbb E X_i X_s$。对自由坐标，令
$$
 f_k(Y)=\frac{A(k)-\sqrt{A(k)^2-4Y(G(k)-Y)}}2,\qquad
 s_i=\frac{f_k(Y_i)}{A(k)},\qquad u_i=Y_i-Rs_i .
$$
自由坐标之间仍取 $k(Y_iY_s-f_k(Y_i)f_k(Y_s))$。在起点先冻结所有 $y_i\ge y_c=.76$ 的坐标，之后自由坐标在 $[0,y_c]$ 移动，碰到上端时即冻结。冻结记录为 $k_i=K+t_i(\rho-K)$ 及当时的 $Y_i,s_i,u_i$，其中 $0\le t_i\le1$。自由坐标取当前的 $k_i=k$。相异乘积矩规定为
$$
 U_{is}=\min(k_i,k_s)u_i u_s+R k_i u_i s_s+R k_s u_s s_i+C s_i s_s. \tag{1}
$$
若 $k_i\ge k_s$，右侧等于
$$
 [k_iY_i-(k_i-k_s)R s_i]Y_s-k_s A(k_s)^2 s_i s_s.
$$
这正是[有符号传递式 (4)](SIGNED_CORE_ZH.md)中取 $a_i=-s_i$。导数平方恒等式适用于两种符号。两个坐标都冻结时，(1) 保持不变。

下面的标量检验给出整段 $G(k)>L y_c$ 以及 $A(k)>G(k)$。固定记录后，用[有符号传递式 (5)](SIGNED_CORE_ZH.md)和[原证明第 4 节](FROZEN_ZH.md)对尚自由坐标的个数归纳。上端点由再冻结一个坐标处理，下端点的 $Y=f_k(Y)=0$ 使导数平方中的对应分量消失。内点 Hessian 半正定给出导数平方中的矩阵主块半正定。因此只要对每组记录及剩余自由边际在 $k=K$ 实现 (1)，便可传回起点。到终点仍自由的坐标也记成 $t_i=0$。

## 3. 两种候选集的矩

以下用 $a\in\{1,2\}$ 标记两种候选集类型，$i,s$ 标记坐标。定义
$$
 \begin{gathered}
 T_a=\sqrt{h(\ell_a+1-h)/\ell_a},\quad
 Y^*_a=h b_a/(\ell_a+1),\quad Z^*_a=T_a b_a/(\ell_a+1),\\
 V=K A(K)c,\qquad d_*=Y^*_2-Y^*_1,\quad
 r_a=Y^*_a-KP,\quad H_0=\sum_a\pi_a(Z^*_a)^2,\\
 N_a=\frac{VZ_a^*-r_a Z_{3-a}^*}{H_0},\qquad
 \epsilon_1=-q,\quad \epsilon_2=p.
 \end{gathered}
$$
有 $r_a=\epsilon_a d_*,$ $\sum\pi_a N_a^2=1$，$Z_a^*=VN_a+r_a N_{3-a}$。这些来自[两种候选集等式 (4)、(5)](TWO_SIZES_ZH.md)，只需 $H_0=V^2+pq d_*^2$。

先按 $w_a$ 抽候选集类型，再均匀无放回挑 $\ell_a$ 个候选。对每个坐标写 $r=s_i/c,\ k_t=k_i,\ u=u_i,\ t=t_i$，并指定一个实参数 $w$，可逐坐标选取。若它是小候选集唯一遗漏的坐标，取边际 $O_i=t u/L$。在候选集内取边际 $m_{ai}$ 及负相关系数 $z_{ai}$，满足
$$
 \begin{aligned}
 b_a m_{ai}&=k_t u-\mathbf1_{a=1}\,O_i+Y_a^* r+\epsilon_a w,\\
 b_a z_{ai}&=Z_a^* r+\epsilon_a N_{3-a}w.                         \tag{2}
 \end{aligned}
$$
每种候选集内的目标异项协方差为 $-z_{ai}z_{as}$。第 5、6 节将保证
$$
 0\le m_{ai}\le1,\qquad 0\le z_{ai}\le
 \psi_{T_a}(m_{ai}),\qquad
 \psi_T(y)=\frac{T-\sqrt{T^2-4y(1-y)}}2.                         \tag{3}
$$
对 $t=0$ 的自由坐标不要求 $u\ge0$，此时 $O_i=0$。对其余坐标有 $0<u/L\le y_i\le1$。

把 $M_{ai}=b_a m_{ai}+\mathbf1_{a=1}O_i$，$Z_{ai}=b_a z_{ai}$，$Q_i=k_i u_i+K R s_i$。按 $\pi$ 加权有
$$
 \sum_a \pi_a M_{ai}=Q_i,\qquad
 \sum_a\pi_a(M_{ai}M_{as}-Z_{ai}Z_{as})
   =Q_i Q_s-K^2 A(K)^2s_i s_s .                                 \tag{4}
$$
直接代入 (2) 即得，所有含 $w$ 的项都消掉。实际放大后的均值为
$$
 \sum_a w_a\ell_a m_{ai}+w_1O_i=(Q_i-pO_i/(L-1))/K=Y_i .
$$
若遗漏坐标和其余坐标独立，放大乘积矩等于
$$
 \frac{Q_i Q_s-K^2 A(K)^2 s_i s_s-p O_iO_s}{K}.
$$
用 $\rho-K=p/[L(L-1)]$ 及 $K A(K)^2=K R^2-C$，它减去 (1) 正好是
$$
 (\rho-K)\,u_i u_s\,D(t_i,t_s),\qquad D(a,b)=\min(a,b)-ab .        \tag{5}
$$
故只需在小候选型中，当 $s$ 被遗漏且 $i$ 为候选时，令
$$
 \operatorname{Cov}(X_i,X_s\mid\text{候选集})
   =-\tau_i (u_s/L)\,D(t_i,t_s),\qquad
 \tau_i=\frac{K u_i}{2(L-1)(L-2)}.                               \tag{6}
$$
两个方向各有 $L-1$ 种有序位置。乘以 $w_1$ 后，(6) 恰好减去 (5)。该修正仅涉及 $0<t_i,t_s<1$ 的坐标，所以参与者的原始边际都恰为 $.76$。

## 4. 用临时标签实现全部遗漏协方差

给定候选集，按[秩一激活](ACTIVATION_ZH.md)构造 (3) 所需的联合律。每种候选大小都满足 $\max_{l\in\mathbb Z} l(\ell_a+1-l)=h(\ell_a+1-h)$，所以把候选边际补足到整数后，凹性给出 $\sum\psi_{T_a}(m)\le T_a$。用互补的临时标签对把和补到等号，再用[固定总数定理](FIXED_SIZE_ZH.md)得到主变量 $Y$。下文 $Y$ 只在本节表示这些二元主变量。对任意保留坐标 $i$，独立地以概率 $\lambda_i=z_{ai}/\psi_{T_a}(m_{ai})$ 保留 $Y_i$，否则用独立的同边际二元变量刷新。零分母时直接取确定值。

大候选型无需别的步骤。小候选型只有遗漏坐标 $s$。若 (6) 全零，遗漏坐标单独抽取。否则写 $T=T_1,\ m_i=m_{1i},\ \phi_i=\psi_T(m_i)$。对 $0<t_i<1$ 的 $M$ 个候选，下面的标量检验保证
$$
 .76\le m_i\le .89,\qquad \lambda_i>0,\qquad
 u_i/L\le .58,\qquad (L-1)\tau_i/\lambda_i\le .35.                \tag{7}
$$
亦有 $u_s/L\le .58$。令
$$
 a_i=\frac{\tau_i}{\lambda_i}(u_s/L) D(t_i,t_s),\qquad a=\sum_i a_i.
$$
其余候选取 $a_i=0$。记主律中临时标签的一组选定指标为 $H$，其边际为 $m_j$，写 $D_H=\sum_H T\phi_j>0$。给定主变量，用下式作为遗漏坐标取 1 的概率，之后对候选坐标才做独立刷新。
$$
 P_s=O_s-\sum_{i\ {\rm 候选}}\frac{a_i}{T\phi_i}(Y_i-m_i)
        +\frac a{D_H}\sum_{j\in H}(Y_j-m_j).                     \tag{8}
$$
零分子时略去对应项。主律的协方差是 $\mathrm{diag}(T\phi)-\phi\phi^\top$。式 (8) 的系数向量与 $\phi$ 正交，故每个候选和 $P_s$ 的协方差是 $-a_i$。刷新后即为 (6)。候选间的边际、乘积矩始终不变。

### 4.1 选择临时标签

记 $f(y)=T\psi_T(y)$，$D_*=T^2-\sum_{\mathrm{候选}}f(m_i)$。这里 $T^2\ge2$，令 $v=f(1/2)\le.293$，则 $T^2(4v-1)=4v^2$。由 $L-1\le4T^2-2$ 和 $f(1/2)-f(y)\ge(y-1/2)^2$，
$$
 D_*\ge2v-4v^2+M(.26)^2\ge .24+.0676M.                          \tag{9}
$$
其中 $v\in[1/4,.293]$。记 $C_-=\sum_H m_j/D_H,\ C_+=\sum_H(1-m_j)/D_H$。

若 $D_*\ge f(.26)+f(1/2)$，先加一个边际 $.26$ 的临时标签，之后用补到整数的标签和若干互补对完成固定总数律。只选第一个临时标签为 $H$，则 $C_-\le1/.74,\ C_+\le1/.26$。当 $M\ge4$ 时由 (9) 必在此情形，因为 $f(.26)\le.216$。

否则 $1\le M\le3$。先补一个边际 $y_0$ 使总和为整数。若 $y_0\in[.24,.76]$，就选它为 $H$。否则剩余的 $f$ 总量为 $D_*-f(y_0)>0$，小于 $2 f(1/2)$。取一对互补标签恰好补足并选这对为 $H$。用 $f(.24)\le.204$，两种选法都满足
$$
 C_\pm\le C_M=\max\{1/.24,\ 1/(.036+.0676 M)\}.                  \tag{10}
$$
这里 $f(a)$ 的常数上界直接代入 $T^2=2$ 即得，因为 $T\psi_T(a)$ 随 $T$ 递减。需要时可另加边际为 1 的确定坐标使固定总数至少 2。

### 4.2 条件概率的两端

由 $f(m)\ge m(1-m)$ 以及 $D(t_i,t_s)\le t_s(1-t_s)$，要使 $0\le P_s\le1$，只须
$$
 \frac{.35M}{L-1}\left(\frac1{.76}+C_-\right)\le1,\qquad
 \frac{.35M}{L-1}\left(\frac1{.11}+C_+\right)\cdot .215\le1.
$$
这里对 $0\le u\le.58$ 用了 $\max_{0\le t\le1} ut(1-t)/(1-ut)=(1-\sqrt{1-u})/(1+\sqrt{1-u})<.215$。第一种选法直接取 $M\le L-1$。第二种取 $L-1\ge6$ 并代入 (10) 的三个值，两式均严格小于 1。由此 (8) 产生合法的二元抽样。

## 5. 自由坐标的两个候选参数

当 $t=0$ 时，(2) 是[两种候选集式 (5)](TWO_SIZES_ZH.md)的改写，取该文的 $u=K Y_i,\ v=K f_K(Y_i)$，辅助函数为 $r+w/d_*$。本页用 $\ell_1=L-1$，所以 $e=0$ 时小候选数改成了 $2h-1$。以下逐项说明使用该文第 5 至 6 节所需的附加条件。

记 $\mathcal P=KP,\ \mathcal A=K A(K),\ \mathcal G=K G(K),\ E=\mathcal P^2-V^2,\ E_a=(Y_a^*)^2-(Z_a^*)^2$。置
$$
 D_a=\frac{\ell_a+1-2h}{b_aT_a},\quad d_0=\frac{\mathcal P-j}{V},\qquad
 s_a=\frac{N_{3-a}-N_a d_0}{N_{3-a}-D_a},\qquad k_a=1-D_a^2 .
$$
此处 $s_a,k_a$ 是两种类型的标量，和冻结记录分开。用[守卫](finite_bridge_core.py)的 terminal 核对
$$
 \begin{gathered}
 \mathcal A>\mathcal G>\mathcal P,\quad V,N_1,N_2>0,\quad
 N_1>N_2\mathcal G/\mathcal A,\quad N_1 T_2>1,\quad |d_0|<1,\\
 -\sum_a\pi_a b_a r_a(1-T_aN_{3-a})>0,\qquad s_1,s_2>0,\\
 s_2 E_1>s_1 E_2,\quad k_2s_2>k_1s_1,\quad Z_2^*>D_2s_2E/(2j),\\
 \mathcal P<K L y_c<\min(\mathcal G,b_2),\qquad
 (\mathcal G-KL y_c)(Z_1^*-D_1s_1\mathcal P)>
               \mathcal A(d_0Z_1^*-D_1s_1V).                  \tag{11}
 \end{gathered}
$$
核对首个加权不等式时，将左侧乘 $H_0/(pq d_*)$ 化为 $VZ_1^*Z_2^*+d_*(p b_1 T_1 Z_1^*+q b_2 T_2 Z_2^*)-H_0$ 后取界。

由于 $D_1\le0\le D_2$，上述条件在 $0\le u\le\mathcal P$ 可直接按两种候选集第 6 节取根。$D_1=0$ 时该处的 $Z_1^* R+D_1 s_1 X$ 等于 $Z_1^*R\ge0$，同样够用。对 $\mathcal P<u\le K L y_c$，用 $v/u\ge(\mathcal G-u)/\mathcal A$，(11) 最后一式保证该文的 $R=(v-d_0u)/(V-d_0\mathcal P)>0$ 及 $Z_1^*R+D_1s_1 X>0$。由凹性又有 $R\le1,\ X=u-\mathcal P R\ge0$。此时 $Z_2^*R+D_2s_2 X>0$。由 $\sum\pi_a k_a s_a^2=1-d_0^2,\ \sum\pi_a s_a=1$ 得 $k_2 s_2>1-d_0^2$，从而该文的 $F_2(f_0)\le0$ 仍成立。取根左端有 $0\le m_2\le u\le K L y_c<b_2$，这里沿用该文尚未除以 $b_2$ 的边际。故相同的取根证明给出 (3)。不需 $m_2\le Y_2^*$，因为本页 $\ell_2\le2h$。

## 6. 冻结坐标的显式参数

计算只需下列两个闭区域。第一类取 $t=1,\ y_c\le y\le G(\rho)/L$。第二类取 $0\le t\le1,\ y=y_c$。记 $u=L y-P r$，沿用第 3 节的 $k_t,r$。先在 (2) 中令 $w=0$，得到 $m_a^0,z_a^0$。置
$$
 F_a(w)=m_a(1-m_a)-z_a(T_a-z_a),\qquad
 A_a=b_a[2m_a^0-1+(T_a-2z_a^0)N_{3-a}].
$$
暂取 $F_2(w)=0$ 的根
$$
 D_2'=\frac{b_2^2 F_2(0)}p,\qquad
 w=\frac{2D_2'}{A_2+\sqrt{A_2^2+4p(1-N_1^2)D_2'}}.             \tag{12}
$$
下式用于稳定验证 $F_1(w)\ge0$。写 $\delta=L-J$，并定义
$$
 \begin{aligned}
 W_0&=k_t\frac{1-\delta}{q}\frac{L(L-3)+2h}{L(L-1)^2},\\
 \mathcal D&=-\frac{D+k_t u}{L-1}-b_1+2(k_t u+Y_1^* r)-t u/L.
 \end{aligned}
$$
代入 (2) 后按 $\pi_a$ 加权，$w^2$ 系数由于 $\sum\pi_a N_a^2=1$ 消掉。用
$$
 K(P^2-c^2 A(K)^2)=j(2P-h),\qquad
 (P^2-c^2 A(k_t)^2) r(1-r)+(G(k_t)-2P r)u-u^2=0,
$$
以及 $p b_1+q b_2-K G(K)=pq W_0/k_t$，得到
$$
 b_1^2 F_1(w)=u[q W_0+t\mathcal D/L]-q(A_2-A_1)w .              \tag{13}
$$
这里已经使用 $F_2(w)=0$。另有
$$
 A_2-A_1=-1+2t u/L+VZ_1^* Z_2^*/H_0+
             d_*\,[L+q(Z_2^*)^2/H_0].
$$

守卫在两类区域均检查 $u>0,\ D_2'>0,\ A_2>0$、根式可取、$2z_a<T_a$，且 $\mathcal D>0$ 和 (13) 非负。$z_2>0$ 来自 (12) 和 (2)。故 $m_2\in[0,1]$，取较小根即得 $z_2=\psi_{T_2}(m_2)$。若 $z_1\ge0$，则 (13) 直接给 $m_1\in[0,1]$ 及 (3)。

第一类允许 $z_1<0$。遇到这种情况将 $w$ 从 (12) 减至首次 $z_1=0$。所取根是 $F_2$ 从 0 起的第一个正根，故全段 $F_2\ge0$，且 $0\le2z_2<T_2$。此时
$$
 m_1=y-r\left[\frac{T_1}{L N_2}-\frac{h}{L(J+1)}\right] .
$$
程序检查括号为正且 $m_1>0$，故 $m_1\le1$。第二类程序直接检验 (7) 和 $z_1>0$。为加强区间界，对 $\lambda_i$ 还可用
$$
 \frac{z_1}{\psi_{T_1}(m_1)}\ge1-\frac{6 F_1(w)}{5 m_1(1-m_1)} .
$$
因为 $m_1\ge .76$ 时 $m_1(1-m_1)<1/5,\ T_1^2\ge2$，所以 $\psi_{T_1}(m_1)/T_1<1/8$，对 $F_1=(\psi-z_1)(T_1-\psi-z_1)$ 直接取界即可。

## 7. 统一有理区间检验

[finite_bridge_core.py](finite_bridge_core.py) 使用向外舍入的 $192$ 位二进制有理区间。变量为 $x=1/L\in[1/100,1/(8+e)]$ 及 $\delta\in[0,1]$，第一类另有 $y\in[.76,1]$，第二类另有 $t\in[0,1]$。程序中的 $H=h/L$，$b_a,T_a,Z_a^*,V,H_0$ 分别除以 $L,\sqrt L,\sqrt L,\sqrt L,L$，$d=Ld_*$。对两个端点使用
$$
 \frac{\delta}p=\frac{(L-1)^2+(L-3)(1-\delta)}{(L-1)^2},\qquad
 \frac{1-\delta}q=\frac{(L-1)^2+(L-3)(1-\delta)}{(L+1)(L-2)}.
$$
为明确程序中 F20 的缩放，置 $J'=1+(1-\delta)x$，并写
$$
 \begin{aligned}
 D_g&=(1-G(k_t)/L)/(p x),\qquad
 D_y=(h/(L+1)-P/L)/(p x^2)=H(\delta/p)/[(1+x)J'],\\
 S_2&=D_y r-(1-t)(u/L)/(1-x)^2.
 \end{aligned}
$$
此时 $m_2^0=y+p x^2 S_2$。由接触关系 $A(k_t)^2 c/L^2=H[G(k_t)/L-P/L]$ 及 $f_{k_t}(Ly)(A(k_t)-f_{k_t}(Ly))=Ly(G(k_t)-Ly)$ 有
$$
 \frac{F_2(0)}{p x}
  =D_g(y-Hr+Hcr^2)+Hx D_y r(1-cr)
    -\frac{Hx(\delta/p)(1-H/(1+x))r^2}{(1+x)J'}
    +x(1-2y)S_2-p x^3 S_2^2 .
$$
这在 $p=0$ 处也取连续值。根式检查中 $w,A_2,A_2-A_1,W_0,\mathcal D$ 分别乘以 $\sqrt L,L^{-3/2},L^{-1/2},L,1/L$。每次要么用整个盒的外包得证，要么把它精确二分。区间代码只使用整数及有理比较。

| 区域 | $e=-1$ | $e=0$ |
|---|---:|---:|
| 自由坐标终点 (11) | 228 | 157 |
| 起初就冻结的高边际 | 1,205 | 463 |
| 途中冻结的 $.76$ 边际 | 10,951 | 6,460 |

三个区域合计 19,464 个叶盒，详见守卫记录。由第 3、4 节得到所有记录的终点律，第 2 节传回 $\rho$。这完成 $7\le L\le100$ 的核心联合律。

## 8. 原表的可检验预算段

取合法相邻分支 $h=j+1\ge4,\ 2h\le d,\ h\le n$，$b=nL(d,n,h-1)$。本节的 $L$ 仍表示核心的两个候选数中较大者。令 $z=1/n,\ X=db$，且
$$
 \begin{gathered}
 \beta=b z,\quad \alpha=1+\beta,\quad \gamma=\alpha-b,\quad
 u=1-\beta,\quad \eta=1-b,\quad \theta=\eta/u,\quad
 k_0=d\alpha/(1+d\beta),\\
 J=\frac{(d-h)X-jh}{h(d-h)-j X},\qquad G_0=d\gamma .
 \end{gathered}
$$
取 $L\in\{2h-1,2h\}$ 且 $L-1\le J\le L\le k_0$。依[两种候选集第 2 节](TWO_SIZES_ZH.md)，$A(1-1/k_0)=X,\ G(1-1/k_0)=G_0$。检查 $b<1,\ 2b>1+\beta,\ \theta<1/2,\ d z\theta<1$。令
$$
 w=\frac{\theta}{1+\sqrt{(1-2\theta)(1-d z\theta)}},\qquad
 T=2w(1-w),\qquad
 \sigma=\frac{d z u w^2}{1-2d z w^2}=\frac{uT-\eta}{1-2T}.
$$
检查 $T<1/2,\ 2d z w^2<1$。对至多一个原标签大于 $T$ 的情形，取该标签为锚，全都不超过 $T$ 时任选锚即可。其余情形有两个以上标签大于 $T$，直接按[有符号传递第 2 节](SIGNED_CORE_ZH.md)用水位连续性。该步的扣减标签数不超过 $d-1$。因此这里无需额外要求 $(d+1)T<n$。

**拆分高组。** 检查下列任选一组成立。第一组来自[逐个拆分](ROWS_ZH.md)第 2 节。第二组用该文第 6 节 $A_0\le A\theta/\tau$，高组至少两个时低标签数至多 $d-1$，故 $A/\tau\ge n/\theta-(d-1)$。然后用[实容量精确门槛](SHARP_CAPACITY_ZH.md)。
$$
 \begin{array}{ll}
 2b\ge(d+1)z,\quad 4b(1-z)\ge1+(d-1)z,\\[2pt]
 W=1/\theta-(d-1)z\ge1+z,\quad
               4(1-2z)W(W-1-z)\ge(1-3z)^2 .
 \end{array}
$$

**加入其余低标签。** 当 $\sigma\le\beta$，已有的长程传递加本页核心就足够。当 $\sigma>\beta$，记
$$
 a_T=(\sigma-\beta)T/b,\quad
 \ell_T=(1+X z)T+(X+hJ)a_T/k_0,\quad
 m_T=\ell_T-hJ a_T/L .
$$
用第 2 节的 $B,g$，检查
$$
 G_0/k_0\ge1-g,\quad m_T\ge1-g,\qquad
 (1-m_T)(m_T+g-1)\ge B^2 a_T .                                  \tag{14}
$$
最后取整数 $r_*\le\lfloor k_0\rfloor$ 且 $r_*>L$，令 $f_*=\min(1,k_0-r_*)$，要求
$$
 \left(1+\frac{f_*}{2(r_*-L)}\right)
             \max\{\ell_T,G_0/r_*\}\le1 .                         \tag{15}
$$
这些是[有符号传递第 4 至 6 节](SIGNED_CORE_ZH.md)的直接充分条件。具体而言，(14) 对 $(t,a)$ 三角形的线性和凹函数逐顶点取界，保证前 $L$ 个位置翻转后的系数可用 (3) 所构造的核心律。对同一末段整数部分的普通标签，$G(k)$ 随 $k$ 递增，故接受率不超过 $G_0/r_*$，分数部分不超过 $f_*$。额外标签用 $\ell_T$。可参与删去修正的位置数至少 $r_*-L$，即得 (15)。其他整数段直接沿用逐个固定标签的删去构造。所有可能入选者都在前 $\lceil k_0\rceil$ 位。由 $k_0-G_0=(k_0-J)(k_0-h)/(k_0-1)\ge0$ 及 $n=X k_0/(X+G_0-k_0)$，有 $\lceil k_0\rceil\le n$。

由此对所有 $0\le t_i\le T$ 同时得到[单锚点式 (3)](ROWS_ZH.md)的二元律。剩余计数给锚，需要时再拆分高组，得计数误差矩阵等号。合法分支为下界，故上界一经证明就有 $C(d,n)=E(d,n)=b/n$。无需事先断定此分支是唯一最大分支。

### 8.1 精确端点与无界尾

由分支方程
$$
 jX^2-h[2(d-h)-(d-2h+1)z]X+h(d-h)(d-h+1)=0
$$
及接触条件 $c=1-d\mu(h/(X+h))/h$，得到本节的 $J$ 公式。反解给出有理函数
$$
 X(J)=\frac{h((d-h)J+j)}{d-h+jJ},\qquad
 z(J)=\frac{2X-d-j(X-h)^2/[h(d-2h+1)]}{X}.
$$
$X(J)$ 对 $J$ 递增，$J\le d$ 时 $X\le X(d)=d-h+1$。而 $z$ 对 $X$ 的导数为 $[(d-h)(d-h+1)/X^2-j/h]/(d-2h+1)>0$，所以取到的正是较小根。因而 $L-1\le J\le L$ 可用两个有理端点逐段确认。对每个预算段 $[n_0,n_1]$ 把 $z$ 放入 $[1/n_1,1/n_0]$，无界尾取下端 0。用两端的 $X$ 的整数平方根界，再按前述充分条件用闭区间作有理外包。只有全部通过的段才写入清单。

## 9. 核对与边界

[原始公式重算](finite_bridge_audit.py)核对 80 组核参数、946 个边际、7,296 个有序位置对求和，含 12 次 $z_1=0$ 截断。另外用 36 个具有真实固定总数分布的有理例子、144 个分组计数原子复算隐藏标签回归，代入原表的分支与水位 844 次。第一次重算发现终点的加权正性式少了一个缩放因子，已经改为 (11) 下方的消元式并重新计算。统一结论依赖整个区间覆盖和本页的传递论证。有限个代入仅用于复核代数。

~~~text
python -B finite_bridge_core.py
python -B finite_bridge_audit.py
python -B finite_bridge_rows.py check finite_bridge_cells.csv finite_bridge_bands.csv
~~~

守卫日志、独立重算、逐段清单重放。复算时沿用原始清单，合并检查统一见第 62 节。

至此只使用了一个遗漏位置的构造。下文用随总计数改变的边际和协方差进入换支带，两个方法的清单分开保存。

## 10. 换支带的第二个构造

第 2 至 7 节令最大的候选数 $L$ 紧贴 $J$，需要 $2h-2\le J\le 2h$。现在将 $L$ 改成较大的整数 $m\ge 2h-1$，只要求 $J\le m$ 及下文的连续检验。目标仍是在 $m$ 个位置上同时实现
$$
 \mathbb E B_i=y_i,\qquad
 \Sigma=\operatorname{Cov}(B)=\operatorname{diag}D-vv^\top,\quad
 D_i=y_i(1-y_i)+v_i^2,
 \qquad v_i=\frac{B-\sqrt{B^2-4y_i(g-y_i)}}2,\quad 0\le y_i\le g.
 \tag{16}
$$
本节后 $B$ 单独出现时是形状参数，$B_i$ 是二元计数。以 $a=B^2,\ d_0=1-g$ 记
$$
 g=\frac{(m-h)J+m(h-1)}{m(m-1)},\qquad
 a=\frac{h[(m-h)J^2+(h-1)m]}{m^2(m-1)} .
$$
即第 2 节的 $g,B$ 取 $L=m$。假设 $0<g<1,\ a>1$。第 8 节的外部判据仍可用，因为[长程传递第 4、5 节](FROZEN_ZH.md)只需终点的 (16)、$m\ge2h-1,\ J\le m\le k_0$ 及 $A>G$。后者在两端成立，沿途由凹性成立。额外标签翻转后通过独立刷新减小其负相关系数，故第 8 节式 (14)、(15) 不变。

本构造的关键是先抽总数。总数给定后，把全部异项矩的调整归为一组线性方程，每层恰好只需处理两个方向。若其中一个方向超出[固定总数的双方向界](TWO_CONTRASTS_ZH.md)，就把它改成条件均值的波动，再解同一个线性方程。

## 11. 整数方差与逐标签偏差

记
$$
 P=\sum y_i,\quad S=\sum v_i,\quad T=\sum D_i,\quad
 V=T-S^2,\qquad
 R_i=\frac{v_i^2}{D_i},\quad R_\Sigma=\sum_i R_i,\quad
 \phi(t)=\{t\}(1-\{t\}).
$$
$D_i=0$ 时取 $R_i=0$。要实现 (16) 至少要有 $V\ge\phi(P)$。先检查全部 $y_i$ 相等的情形。令 $q=v/y$，则 $y=(g-Bq)/(1-q^2)$。对 $0\le l\le m-1$ 要求
$$
 m(m-1)(g-Bq)^2-2ml(g-Bq)+l(l+1)(1-q^2)\ge0 .                  \tag{17}
$$
左侧除以 $1-q^2$ 即总数多项式 $(N-l)(N-l-1)$ 的指定期望。$l=0$ 直接成立。若 $l\ge(m-1)g$，左侧关于 $q$ 的二次项系数为正，零点处右导数非负，且 $q=0$ 对应独立 Bernoulli，所以成立。其余 $l$ 的判别式除以 $4l$，写 $z=l+1$，得到
$$
 (z-h)Q(z),\qquad
 Q(z)=z^2+(h-1-2mg)z+m^2a/h .
$$
程序检查 $Q$ 在 $z\le h-1$ 递减、$Q(h-1)\ge0,\ Q(h+1)\le0$。若 $1+(m-1)g>h+1$，另检查 $Q(1+(m-1)g)\le0$。凸性即给出全部整数判别式非正。端点 $h\pm1$ 的 $Q$ 随 $J$ 递增，因为 $J>h+1$。结合 $P\in[0,m]$ 得等量时的 $V\ge\phi(P)$。

**先排除偏离较大的标签。** 置 $x_i=Bv_i/y_i$，零点取连续值 $g$。设
$$
 y(x)=\frac{g-x}{1-x^2/a},\qquad
 u(x)=\frac{x}{d_0+x},\qquad
 R(x)=\frac{(g-x)x^2}{(a-x^2)(d_0+x)} .
$$
则 $0\le x_i\le g,\ y_i=y(x_i),\ D_i=y_i(d_0+x_i),\ R_i=R(x_i)$，当 $D_i>0$ 时 $v_i/D_i=u(x_i)/B$。由 $B>1$ 及 $g<1$，有 $v_i\le\min(y_i,1-y_i)$。令 $u_+=\max u(x_i)$。若
$$
 R_\Sigma\le \frac{1+\sqrt{1-u_+^2/a}}2 ,
$$
由[尖锐小系数判据](UNIVERSAL_GEOMETRY_ZH.md)已有 (16)。零标签上的连续值只会加强该充分条件。其余情形 $R_\Sigma>1/2$，故 $S\ge B R_\Sigma>B/2$。用 $T=BS+d_0 P$，有 $V=S(B-S)+d_0P$。保持 $P$ 不动，把 $y_i$ 替换成平均值时，$v$ 的凹性使 $S$ 上升，故 $V$ 降低。刚证明的等量整数方差给出一般情形的
$$
                         V\ge\phi(P).                            \tag{18}
$$

**量化偏差。** $R$ 的唯一内点最大值记为 $R_*=R(x_*)$。事实上导数在 $(0,g)$ 的符号是
$$
 x^3/a-2x^2+(1-4d_0)x+2d_0(1-d_0)
$$
的符号。在 0 为正，在 $g$ 为负，在正无穷为正，另有一个负根，故 $(0,g)$ 恰有一个单根。用正根的式子
$$
 x_*=\frac{1-4d_0+\sqrt{1+8d_0+8x_*^3/a}}4
$$
逐次缩小包含区间。又由驻点处
$(g-x_*)^{-1}(d_0+x_*)^{-1}=2a/[x_*(a-x_*^2)]$，
得 $\frac{d}{dJ}\log R_*$ 与 $ma-hJx_*$ 同号。符号确定时可以在一个 $J$ 端点估计 $R_*$ 的上界。

把 $R_*-R(x)$ 通分，利用 $x_*$ 是分子的二重根，得到
$$
 R_*-R(x)
 =\frac{(x-x_*)^2[(1-R_*)x+aR_*d_0/x_*^2]}{(a-x^2)(d_0+x)} .     \tag{19}
$$
给定所有 $x_i\in[x_-,x_+]$，从 $[0,g]$ 起步。取
$$
 \begin{aligned}
 R^+&=m R_*,\qquad f=\frac{1+\sqrt{1-u(x_+)^2/a}}2,\\
 c&=\min\left\{1-R_*,\frac{(1-R_*)x_-+aR_*d_0/x_*^2}{x_-+d_0}\right\}.
 \end{aligned}
$$
若 $R^+\le f$ 即完成。否则在尚未覆盖的情形 $f<R_\Sigma\le R^+$，式 (19) 给出
$$
 \sum_i (x_i-x_*)^2\le M^2:=a(R^+-f)/c .                       \tag{20}
$$
于是可以与 $[x_*-M,x_*+M]$ 相交再迭代。本页程序做 12 轮，只有 $0<x_-\le x_+<g$ 才继续。所有结论只使用外包，不要求迭代收敛。

## 12. 总量与一个零和方向

以下内积范数 $\|z\|_D^2=\sum_i D_i z_i^2$，$\operatorname{osc}z=\max z_i-\min z_i$。程序使用
$$
 \begin{gathered}
 D_*=\frac{1}{4(1-R_*)},\qquad
 L_y=\frac a{a-g^2},\qquad
 L_u=\frac{d_0}{(d_0+x_*)(d_0+x_-)},\\
 y_*=y(x_*),\quad y_-=y(x_+),\quad y_+=y(x_-),\quad
 z=u(x_*),\quad Z=M L_u\sqrt{D_*}.
 \end{gathered}
$$
这里 $D_i(1-R_i)=y_i(1-y_i)$，故 $D_i\le D_*$。由 $y$ 的反函数导数或直接求导，$|y'|\le L_y$。例如令 $q=x/B$，则 $|dy/dx|=(1-2gx/a+x^2/a)/(1-x^2/a)^2\le1/(1-x^2/a)$。直接作差得 $|u(x_i)-z|\le L_u|x_i-x_*|$。所以
$$
 y_i\in[y_-,y_+],\quad \sum (y_i-y_*)^2\le L_y^2M^2,\qquad
 \|u-z\|_D\le Z,\qquad \operatorname{osc}u\le\sqrt2\,M L_u .       \tag{21}
$$
因为 $\|u\|_D^2=aR_\Sigma$，三角不等式给出
$$
 t_-=\frac{\sqrt{af}-Z}z\le\sqrt T\le
 t_+=\frac{\sqrt{aR^+}+Z}z,\qquad
 S/B\le H=\frac{R^++Z\sqrt{R^+/a}}z .
$$
最后一步用 $zBS=\sum D_i u_i z$。要求 $t_->0$，记 $T_\pm=t_\pm^2$。

令 $q_i=D_i/T,\ \bar u=\sum q_i u_i,\ \Lambda_i=(D_i-Sv_i)/V$。量 $q_i$ 是概率权重，$\sum\Lambda_i=1$。记
$$
 w_i=\sqrt{T/(aV)}\,D_i(u_i-\bar u),\quad
 A_i=\frac{\Lambda_i-q_i}{D_i}=-\frac{S}{BV}(u_i-\bar u).
$$
二者分别满足 $\sum w_i=0,\ \sum D_i A_i=0$。由 (21) 知
$$
 \begin{aligned}
 V&=T(1-R_\Sigma+\|u-\bar u\|_D^2/a),\\
 v_-&=T_-(1-R^+)\le V\le v_+=T_+(1-f+Z^2/a),\\
 \sum_i\frac{w_i^2}{D_i}&\le W=\frac{Z^2}{a(1-R^+)+Z^2},\qquad
 \operatorname{osc}(w_i/D_i)\le O=\frac{\sqrt2\,M L_u}{\sqrt{a(1-R^+)}},\\
 \max_i|A_i|&\le A_1=H(M L_u+Z/t_-)/v_-,\qquad
 \|A\|_D\le A_2=HZ/v_- .
 \end{aligned}                                                    \tag{22}
$$
要求 $0<v_-\le v_+<1/2$。直接代入有
$$
                 \Sigma-V\Lambda\Lambda^\top=C(D)-ww^\top,
 \qquad C(D)=\operatorname{diag}D-DD^\top/T .                      \tag{23}
$$

## 13. 三个相邻总数与有界回归

取最近整数 $k$，写 $P=k+s f_0,\ 0\le f_0\le1/2,\ s\in\{-1,1\}$。抽取 $l\in\{-1,0,1\}$ 使
$$
 \pi_\pm=(V+f_0^2\pm f_0)/2,\qquad \pi_0=1-V-f_0^2,\qquad
 N=k+s l,\quad \delta=N-P .
$$
由 (18) 及 $V<1/2$，概率均非负，$\pi_0>0,\pi_+>0$。有 $\mathbb E\delta=0,\ \mathbb E\delta^2=V,\ |\delta|\le3/2$。定义
$$
 \zeta=s\begin{cases}
   -1 &l=-1,\\
   -f_0(1-f_0)/\pi_0 &l=0,\\
   1-f_0^2/\pi_+ &l=1.
 \end{cases}
$$
由 $\pi_+\ge f_0,\ \pi_0>1/4$，得 $|\zeta|\le1$。且 $\mathbb E\zeta=0,\ \mathbb E\delta\zeta=V$。记 $\nu=\mathbb E\zeta^2$，则
$$
 \begin{aligned}
 \nu-V&=\mathbb E(\zeta-\delta)^2
   = f_0^2\pi_-\left(1+\frac{\pi_-}{\pi_+}+\frac{4\pi_-}{\pi_0}\right)\\
 &\le b_\nu=\left(\frac1{512}+\frac{(v_+-1/4)_+}{8}\right)
                 \left(2+\frac{2v_+}{3/4-v_+}\right).
 \end{aligned}
$$
这里用 $f_0(1/2-f_0)\le1/16$。给定 $N$ 取条件边际
$$
 p_i=y_i+D_i b_i,\qquad b_i=\delta/T+A_i\zeta .
$$
总和恰为 $N$，平均恰为 $y_i$。若把 $\zeta$ 换成 $\delta$，条件边际的协方差就是 $V\Lambda\Lambda^\top$。现在只多出 $(\nu-V)(D_i A_i)_i(D_i A_i)_i^\top$。结合 (23)，所需的平均条件协方差恰是
$$
 C(D)-w'w'^\top,\qquad
 w'=\sqrt{1+(\nu-V)S^2/(VT)}\,w .
$$
因此在 (22) 中对新方向 $w'$，可以把 $W,O$ 分别乘以 $1+b_\nu/v_-$ 和 $\sqrt{1+b_\nu/v_-}$，以下仍称放大后的量为 $W,O$。

## 14. 只解对角方程即可配平整张矩阵

给定正向量 $D$，置 $T=\sum D_i,\ q=D/T,\ U_q=I-q\mathbf1^\top$。先记一个后文会重复用到的线性引理。若 $\max q_i\le Q<1/2,\ \beta_*=1-2Q$，则对任意实向量 $F$，方程
$$
 (1-2q_i)\chi_i+q_i\bar\chi=F_i,\qquad
              \bar\chi=\sum_i q_i\chi_i                              \tag{24}
$$
有唯一解，且
$$
 \|\chi\|_D\le\|F\|_D/\beta_*,\qquad
 |\bar\chi|\le\left|\sum q_i F_i\right|+2Q\,\|\chi\|_D/\sqrt T,\qquad
 |\chi_i|\le (|F_i|+Q|\bar\chi|)/\beta_* .
 \tag{25}
$$
这里需要带权范数的下界。置 $E=\sum q_i(Q-q_i)\chi_i^2$，将 (24) 乘 $q_i\chi_i$ 求和，减去 $\beta_*\sum q_i\chi_i^2$，得到
$$
 2E+Q\bar\chi^2-\bar\chi\sum q_i(Q-q_i)\chi_i
 \ \ge\ 2E+Q\bar\chi^2-|\bar\chi|\sqrt{Q E}\ \ge0 .
$$
由 Cauchy 得第一式和可逆性。把 (24) 直接按 $q$ 平均得第二式，因为左侧为 $(1+\sum q_i^2)\bar\chi-2\sum q_i^2\chi_i$。第三式由原方程直接取界。

定义 $D'_i=D_i(1+\chi_i)$，直接展开有
$$
 \begin{aligned}
 \operatorname{diag}\big[U_q\operatorname{diag}D'U_q^\top-C(D)\big]_i
     &=D_i[(1-2q_i)\chi_i+q_i\bar\chi],\\
 U_q\operatorname{diag}D'U_q^\top
     &=C(D')+z'z'^\top,\qquad
 z'=\sqrt{T'}(q'-q),\quad T'=\sum D'_i,\quad q'=D'/T' .
 \end{aligned}                                                       \tag{26}
$$
第二式在 $D'>0$ 使用。若 $|\bar\chi|\le b_0<1,\ \max|\chi_i|\le e_0<1$，则 $T'\ge T(1-b_0)$，且
$$
 \max_i |z'_i|/D'_i\le\frac{e_0+b_0}{(1-e_0)\sqrt{T'}},\qquad
 \sum_i (z'_i)^2/D'_i\le\frac{\|\chi\|_D^2}{T'(1-e_0)} .            \tag{27}
$$
这来自 $z'_i=D_i(\chi_i-\bar\chi)/\sqrt{T'}$。

**用于三层条件律。** 取
$$
 F_i=(1-2y_i)b_i-D_i(b_i^2-\mathbb E b_i^2).
$$
这里期望针对第 13 节的三个层。由 (23) 及第 13 节的条件均值协方差公式，$D_i F_i$ 恰为 $p_i(1-p_i)$ 减去 $C(D)-w'w'^\top$ 的第 $i$ 个对角元。解 (24) 后给定 $N$ 使用
$$
                  U_q\operatorname{diag}D'U_q^\top-w'w'^\top .       \tag{28}
$$
由 (26) 其对角正确，且零行和。又 $\mathbb E F=0$，故 $\mathbb E\chi=0,\ \mathbb E D'=D$。对 (28) 取平均，得到精确的 $C(D)-w'w'^\top$。结合条件边际即可恢复 (16) 的所有目标矩。下文检验每层都存在所需概率律。

**量化条件参数。** 取
$$
 \begin{gathered}
 B_1=\frac{3}{2T_-}+A_1,\qquad B_2=\sqrt{\frac{9}{4T_-}+A_2^2},\qquad
 E_*=\max(1-2y_-,2y_+-1),\\
 Q=D_*/T_-,\qquad \beta_*=1-2Q>0 .
 \end{gathered}
$$
有 $\max|b_i|\le B_1,\ \|b\|_D\le B_2$，后一式用 $\sum D_i A_i=0$。故
$$
 \begin{aligned}
 p_i&\in[y_--D_* B_1,y_++D_*B_1]\subset(0,1),\\
 \max|F_i|&\le B_1 E_*+D_* B_1^2=:U,\qquad
 \|F\|_D/\beta_*\le
   [E_* B_2+D_* B_1(3/(2t_-)+A_2)]/\beta_*=:C_2,\\
 \left|\sum D_i F_i\right|&\le
   \tfrac32|1-2y_*|+2L_y M\sqrt{D_*}\,B_2+D_*B_2^2=:C_1 .
 \end{aligned}                                                       \tag{29}
$$
区间严格位于 $(0,1)$ 是要检验的条件，故实际各层的整数 $N$ 自动合法。范数界使用
$|b_i^2-\mathbb E b_i^2|\le B_1(3/(2T)+|A_i|)$；求和界中二次部分是两个非负和之差，各自都不超过 $D_* B_2^2$。一次部分先提出 $1-2y_*$，其余用 (21) 与 Cauchy。同样的推导在二次项中只保留 $b_i^2$，给出 $\sum p_i(1-p_i)\ge T_--D_*R^+-C_1$。

程序取
$$
 b_0=C_1/T_-+2Q C_2/t_-,\qquad e_0=(U+Q b_0)/\beta_*
$$
并检查二者小于 1。由 (25) 至 (27)，(28) 成为 $C(D')-w'w'^\top+z'z'^\top$，且两个方向都有显式界。

## 15. 在固定总数层上减少第二个方向

本节重新以 $D,w,z,p$ 表示当前层的参数。要得到二元向量，边际为 $p$，总数固定等于整数 $\sum p_i$，协方差目标为
$$
        C(D)-ww^\top+zz^\top,\qquad \sum w_i=\sum z_i=0,           \tag{30}
$$
且已经有正确的对角。设 $D_i\ge L D_i^{\rm orig}$，其中原始对角来自 (16)；实际计算中 $w=w'$ 始终不动，$W,O$ 使用第 13 节末尾更新后的界。另有
$$
 \max |z_i|/D_i\le R_z,\qquad \sum z_i^2/D_i\le Z_2^2,\qquad
 \sum p_i(1-p_i)\ge s_0,\qquad p_i\in[l_0,h_0]\subset(0,1).
$$

**直接检验。** 要求 $A=W/L<1,\ s_0>10/7$。在 $\mathbf1^\perp$ 上 $C(D)$ 的逆二次型是 $X=\operatorname{diag}(1/D_i)$。先减 $ww^\top$ 后仍正定，逆二次型为 $X+vv^\top$，其中 $v=Xw/\sqrt{1-w^\top Xw}$。再加上 $zz^\top$，逆二次型为 $X+vv^\top-uu^\top$，其中
$$
 u=\frac{(X+vv^\top)z}{\sqrt{1+z^\top(X+vv^\top)z}} .
$$
这些式子允许把逆矩阵对零和空间之外的部分任意选取，向量多出的常数方向在限制二次型时消失。因 $w$ 零和，$w_i/D_i^{\rm orig}$ 的范围含 0，故同时乘以各自的 $D_i^{\rm orig}/D_i\le1/L$ 后极差至多为 $O/L$。于是
$$
 \operatorname{osc} v\le B_+=\frac{O}{L\sqrt{1-A}},\qquad
 \operatorname{osc} u\le B_-=2R_z+B_+ Z_2\sqrt{A/(1-A)} .           \tag{31}
$$
第二式对 $v^\top z$ 用带权 Cauchy。检查[双方向判据第 1 节](TWO_CONTRASTS_ZH.md)的六组选项，若任意一组满足
$$
 B_+^2\le4J(s_0),\qquad
 B_-^2\max(\lfloor m/2\rfloor,K_0)\le4\omega J(s_0)
$$
就直接得到 (30)。这里可以同时取补，故固定总数与其补数二者较小者不超过 $\lfloor m/2\rfloor$。$\sum p_i(1-p_i)$ 在取补时不变。

**若第二个方向过大。** 用相等概率取两种新边际 $p_i\pm z_i$，把 $zz^\top$ 变成均值的协方差。对子律使用式 (24)，右端为 $F_i=\pm(1-2p_i)z_i/D_i$；两解互为相反数。正如 (26) 至 (28)，子律使用 $U_q\operatorname{diag}D'U_q^\top-ww^\top$。因为
$$
 (p_i\pm z_i)(1-p_i\mp z_i)
 =p_i(1-p_i)-z_i^2\pm(1-2p_i)z_i ,
$$
子律对角正确，其平均加回均值波动后正好是 (30)。每个子律总数不变，仍是 (30) 的形式。

以下为程序 absorb 的一致更新。设 $\underline T\le\sum D_i,\ \max D_i\le\overline D$。记
$$
 \begin{gathered}
 Q=\overline D/\underline T,\quad \beta_*=1-2Q>0,\quad
 E=\max(1-2l_0,2h_0-1),\qquad \sigma=\min(h_0-l_0,E),\\
 b_0=(\sigma+2QE/\beta_*) Z_2/\sqrt{\underline T},\qquad
 e_0=(E R_z+Q b_0)/\beta_* .
 \end{gathered}
$$
由 $\sum z_i=0$，将 $1-2p_i$ 减去区间中心后，绝对值不超过 $\sigma$。因此 $|\sum D_i F_i|\le\sigma\sqrt{\sum D_i} Z_2$。再用 $\|F\|_D\le E Z_2$，得到 (25) 中对应的两界 $b_0,e_0$。检验两者小于 1 后，置
$$
 \begin{aligned}
 l'_0&=l_0-\overline D R_z,\qquad h'_0=h_0+\overline D R_z,\qquad
 s'_0=s_0-\sigma\sqrt{m\overline D}\, Z_2-\overline D Z_2^2,\\
 \underline T'&=\underline T(1-b_0),\qquad
 \overline D'=\overline D(1+e_0),\qquad L'=L(1-e_0),\\
 R'_z&=\frac{e_0+b_0}{(1-e_0)\sqrt{\underline T'}},\qquad
 Z'_2=\frac{E Z_2}{\beta_*\sqrt{\underline T'(1-e_0)}} .
 \end{aligned}
$$
最后两界就是 (27)。初次进入本节时，按第 14 节取 $L=1-e_0,\ \underline T=T_-(1-b_0),\ \overline D=D_*(1+e_0)$，并按 (27) 以 $C_2$ 代替 $\|\chi\|_D$。每次二分后重新检验 (31)。只有有限次内全部通过才接受该区间，因此不需要极限分布或概率收敛假设。各子律合并，先得到每个固定总数的条件律，再由第 13 节得到 (16)。

## 16. 第一批换支区间及复核

[换支程序](finite_bridge_switch.py)的 search-cores 取 $7\le H\le90$，$h=H$ 或 $H+1$，$m=2H+i$。搜索时用下列两组参数定位相邻分支
$$
 J_-=2H+e,\qquad J_+=2H-\frac{He}{H-1+e},\qquad
 2e+\frac{e^2}{H-1}=\frac{i}{H+i}.
$$
候选端点在 $2^{-32}$ 网格内侧取整。这些式子仅用于选区间。验算时直接使用每个有理闭区间的 $h,m,J$，核对第 11 至 15 节的全部条件，无需假设这两支确实是最大支。程序沿用 [outward.py](outward.py) 的 192 位二进制有理外包。缩小 $x_-$、$x_+$ 区间时，$c$ 的下界由 $x_-$ 处及无穷远处的两个值给出。第 11 节的上界 $u(x_+)$ 还可与 $g$ 取小。程序把每步所用的上、下界分别向外舍入。

[核心参数清单](finite_bridge_switch_cores.csv)得到 $9\le h\le91$ 的 5,750 个区间，按第 15 节实际需要二分的次数如下。

| 二分次数 | 0 | 1 | 2 | 3 |
|---:|---:|---:|---:|---:|
| 核心参数区间数 | 3,584 | 2,126 | 27 | 13 |

用第 8 节的外部条件取 $L=m$，并以清单中的 $J$ 区间替换原来的 $[L-1,L]$。在 $29\le d\le1000$ 得[换支预算证书](finite_bridge_switch_cells.csv) 88,496 条，涉及 933 个不同的维数。[合并换支区间](finite_bridge_switch_bands.csv)共 6,309 段，其中 121 个无界尾，其余共 5,071,179 格。与第 1 节取[并集](finite_bridge_union.csv)后共有 3,932 段，786 个无界尾，比第一种构造多 121 个无界尾。这里的新增量仅相对于第 1 节，不扣除其他论文或笔记的既有覆盖。

| $d$ | 两种构造的联合覆盖 |
|---:|---|
| 76 | $43\le n\le116$ 或 $n\ge2533$ |
| 91 | $n=50$ 或 $n\ge59$ |
| 100 | $53\le n\le185$ 或 $n\ge1710$ |
| 150 | $75\le n\le182$ 或 $n\ge301$ |
| 300 | $116\le n\le133,\ 142\le n\le251$ 或 $n\ge301$ |
| 1000 | $268\!:\!269,\ 274\!:\!317,\ 324\!:\!394,\ 408\!:\!537,\ 570\!:\!900,\ 1017\!:\!3527$ 或 $n\ge7681$ |

[独立代入](finite_bridge_switch_audit.py)从未缩放的 $A,G$ 开始，直接重算 22,326 个整数判别式，11 组非齐次有理条件律的 1,012 个加权原始矩。后者有 8 组确实落在第 11 节谱判据未覆盖的情形。含平方根的二分子律在 90 位十进制精度下另验 20,811 个混合矩和 13,095 个逆矩阵作用分量，绝对容差 $10^{-68}$。有理区间覆盖本身不依赖这些抽查。

在本目录中运行以下命令，第一条重验并集所用的前置清单。

~~~text
python -B finite_bridge_rows.py check finite_bridge_cells.csv finite_bridge_bands.csv
python -B finite_bridge_switch.py check finite_bridge_switch_cores.csv finite_bridge_switch_cells.csv finite_bridge_switch_bands.csv finite_bridge_union.csv
python -B finite_bridge_switch_audit.py
~~~

核心检验记录、预算搜索记录、重放记录、独立复核记录。搜索时会跳过一部分未通过的盒，程序只断言所列区间。清单之间仍有未由这两种方法解决的预算。

## 17. 保留标签位置和总数移动方向

本节仍用第 10 至 15 节的条件律。将第 8 节前区额外标签的检验扩充为两个任选条件，同时在第 11 至 15 节直接估计带符号的回归量。后者只用于[扩展清单](finite_bridge_extension_cores.csv)中标为 fine 的区间；标为 basic 的区间仍用第 11 至 15 节的原始界。

### 17.1 额外标签较弱时的直接构造

保留式 (15)。在 (14) 之外还允许下列条件，$m=L,\ a=B^2$。
$$
 \begin{gathered}
 0<m_T<1,\quad B^2a_T\le g\,m_T(1-m_T),\quad
 (4m-1)B^2a_T^2\le m_T(1-m_T),\\
 \max\{(m-1)R_*+1/(4m),1/4\}\le (1+\sqrt{1-g^2/a})/2 .
 \end{gathered}                                                      \tag{32}
$$
对[有符号传递第 6 节](SIGNED_CORE_ZH.md)的三角形，另两顶点 $a_i=0$，此时 $m_i=\ell_i\in[0,1]$ 由 (15) 保证。两不等式右端减左端为凹函数，故每个额外标签满足同样的界。对应负相关系数的绝对值为 $v_i=B a_i$，写 $D_i=m_i(1-m_i)+v_i^2$。第一行保证
$$
 v_i\le\min(m_i,1-m_i),\qquad Bv_i/D_i\le g,\qquad v_i^2/D_i\le 1/(4m).
$$
常量坐标直接删去。前 $m$ 位若有任何额外标签，普通标签仍有 $Bv_i/D_i=u_i\le g$ 及 $v_i^2/D_i\le R_*$，固定位置按零系数计。于是第二行正好蕴含[带符号的秩一判据](UNIVERSAL_GEOMETRY_ZH.md)所需条件。若前区没有额外标签，使用第 10 至 15 节。其余排列及删去修正保持不变。

### 17.2 缩小坐标范围

设 $f(t)=(1+\sqrt{1-u(t)^2/a})/2$，当 $x_*\le t\le g$ 时有
$$
 -a f'(t)\le L_f=\frac{g d_0}{2(d_0+x_*)^2\sqrt{1-g^2/a}} .
$$
若某 $x_i<x_*$，且最大值 $t=\max_jx_j\ge x_*$，这两个标签不同，按 (19) 分别计算损失。未由第 11 节秩一判据解决时
$$
 c(x_i-x_*)^2+c(t-x_*)^2\le a(R^+-f(t))
 \le a(R^+-f(x_*))+L_f(t-x_*).
$$
若 $t<x_*$，单用 $f(t)\ge f(x_*)$ 即可。两种情形均有
$$
 c(x_i-x_*)^2\le a(R^+-f(x_*))+L_f^2/(4c).
$$
若右端为负，$t\ge x_*$ 时仅对最大值应用同一配方即得矛盾，$t<x_*$ 时同样不可能。否则此式改进 $x_-$。程序每轮都与 (20) 给出的范围取交。

### 17.3 根据总数移动方向检验

由 (21)、(22) 及 $zBS=\sum D_i u_i z$ 有
$$
 \bar u\in[z-Z/t_-,z+Z/t_-],\qquad
 H_0=\frac{1-v_+/T_--Z\sqrt{R^+/a}}z\le S/B\le H .
$$
下界用 $R_\Sigma\ge1-V/T$ 和 Cauchy。要求 $H_0>0$。程序把 $[x_-,x_+]$ 均分成十段，在每段分别计算 $y_i,D_i,u_i$ 和
$A_i\in-[H_0/v_+,H/v_-](u_i-\bar u)$ 的区间，且将 (22) 中 $A_1$ 所用的 $M L_u$ 换成 $\max\{u(x_+)-z,z-u(x_-)\}$。

在第 13 节中，$\zeta$ 与 $\delta$ 同号并同时为零或同时非零。非零时
$$
                   1/2\le|\delta/\zeta|\le3/2 .
$$
具体地，$l=-1$ 时为 $1+f_0$，$l=0$ 时为 $\pi_0/(1-f_0)$，$l=1$ 时为 $(1-f_0)/(1-f_0^2/\pi_+)$，代入 $\phi(P)\le V<1/2$ 即得。对同一层记 $\epsilon=\operatorname{sign}\delta$，零时任选一号。由 $|\zeta|\le1$，
$$
 \epsilon b_i\in
 [\min\{0,1/(2T_+)+A_i\},\ \max\{0,3/(2T_-)+A_i\}] .
$$
两个符号各自检验一次。用 (29) 得 $\bar\chi$ 的绝对值界 $b_0$ 和范数界 $C_2$。在每个坐标区间使用
$$
 F_i=(1-2y_i)b_i-D_i b_i^2+D_i[V(1/T+A_i)^2+(\nu-V) A_i^2],\qquad
 \chi_i=(F_i-q_i\bar\chi)/(1-2q_i).
$$
最后一项来自 $\mathbb E b_i^2$，其中 $\mathbb E\delta\zeta=V$。平方展开中的交叉项 $2VA_i/T$ 不能省略。逐坐标检验时，$b_i$ 的凹二次式以两端点的较小值为下界，其线性部分与顶点值取小为上界。要求 $1+\chi_i>0$。

将这一步的 $D'$ 作为第 15 节的原始对角，令 $e$ 为所有 $1+\chi_i$ 与 1 的最小下界。用 $W/e$ 及 $O/e$ 控制两个量，第二个界还可与
$$
 \sqrt{\frac{1+b_\nu/v_-}{a(1-R^+)}}
 \operatorname{osc}\left(\frac{u_i-\bar u}{1+\chi_i}\right)
$$
取小，极差采用所有坐标段的共同上、下界。因 $|\bar\chi|<1$，式 (27) 中第一项可按 $(\chi_i-\bar\chi)/(1+\chi_i)$ 关于 $\chi_i$ 递增逐段算两端点，第二项用 $e$ 代替 $1-e_0$。初始总量的下界和迹下界均沿用第 14 节。

### 17.4 固定总数下的二分

每一步先验 $D>0,\ L>W$，则 (30) 在零和空间正定。由其行和为零，任意对角元均为正，而按构造对角是 $p_i(1-p_i)$，故 $0<p_i<1$。因此可以直接将边际区间裁至 $[0,1]$。同时维护
$$
 \left(\sum_i(p_i-y_*)^2\right)^{1/2}\le U,\qquad
 U_{\rm init}=L_y M+\sqrt{D_*}\,B_2,\qquad U'=U+\sqrt{\overline D}\,Z_2 .
$$
初值由 (21) 和 $\|b\|_D\le B_2$ 得到，更新使用 $\sum z_i^2\le\overline D Z_2^2$。因此
$$
 \left|\sum_i(1-2p_i)z_i\right|\le 2U\sqrt{\overline D}\,Z_2.
$$
在第 15 节计算 $b_0$ 和 $s'_0$ 时以这条式子替代原先使用 $\sigma$ 的界。又
$$
 D_i(1-D_i/T)=p_i(1-p_i)+w_i^2-z_i^2
 \le 1/4+D_i W/L .
$$
故当分母为正时，$\overline D$ 还可与 $1/[4(1-\overline D/\underline T-W/L)]$ 取小。程序每次二分后用两轮这个界。

### 17.5 新增预算段

[扩展检验器](finite_bridge_extension.py)逐一重验 586 个核心参数区间和 18,064 条[预算记录](finite_bridge_extension_cells.csv)，每个记录都与前两种方法及本批此前的记录不相交。[新增覆盖](finite_bridge_extension_bands.csv)涉及 943 个维数、5,844 段，其中 30 段是无界尾，其他段共 2,146,200 格。[三种方法合并](finite_bridge_expanded.csv)共 3,965 段，816 个无界尾。例子如下。

| $d$ | 三种构造的联合覆盖 |
|---:|---|
| 68 | $n\ge41$ |
| 79 | $n\ge47$ |
| 100 | $53\le n\le205$ 或 $n\ge878$ |
| 150 | $74\le n\le190$ 或 $n\ge281$ |
| 300 | $116\le n\le134,\ 141\le n\le255$ 或 $n\ge295$ |

第 16 节清单通过后，在本目录运行如下命令。

~~~text
python -B finite_bridge_extension.py check finite_bridge_extension_cores.csv finite_bridge_extension_cells.csv finite_bridge_extension_bands.csv finite_bridge_expanded.csv
python -B finite_bridge_switch_audit.py finite_bridge_extension_cores.csv
~~~

早期搜索的逐坐标区间少计了 $2VA_i/T$。补回后对全部 586 个核心区间重验，预算覆盖不变，单个核心所需最大二分次数从 6 变为 5。以更正后的完整重放为准。额外独立检查从直接计算的方差差值出发，以有理数核对第 17.3 节的每坐标公式和 (25) 的带权范数界。

## 18. 用极值几何限制最大两个目标

本节转向较小的预算。此时即便有第 2 至 17 节的核心联合律，第 8 节要求的额外标签接受率也可能超过 1。可以直接考察原问题若有严格反例，其极值支持的两个最大目标必须落在哪里。以下分别用 $b$ 表示选定的合法下界分支在计数尺度的值，$B=nC(d,n)$ 表示假定更大的真实极值。第 10 至 17 节的形状参数 $B$ 在本节不再使用。

### 18.1 交换与尾部的重复

设 $B>b>n/(2n-1)$。采用[联合驻点和交换不等式](ADJACENT_COUNTS_ZH.md)第 1 节的仿射无关极值支持及同一份最近计数律。记目标为 $x_i$，总和 $n$，随机计数为 $K_i$。用
$$
 b_1=B/n,\quad \eta_B=1-B,\quad k_B=2B-1-B/n,\quad
 \mu_i=\mathbb E K_i=B x_i+e_i,\quad
 R_i=\mathbb E K_i(K_i-1)=k_B x_i^2-(1-2x_i)e_i .
$$
有 $e_i\ge0$，整张误差矩等于 $B(\operatorname{diag}x-xx^\top/n)$。对任意两标签及正数 $a,c$，
$$
 2\,\mathbb E\min(a K_i,c K_j)\le a e_i+c e_j,\qquad
 4B x_i x_j\le x_i+x_j .                                        \tag{33}
$$
第二式对 $a=1/x_i,\ c=1/x_j$ 的绝对差使用 Cauchy 即得。故至多一个目标大于 $1/(2b)$。若有，称它为锚点，记 $x_0=A$，其余均满足 $x_i\le1/(4b-1/A)$。

取 $a=c=1$，则 $\mathbb E|K_i-K_j|\ge B(x_i+x_j)$。展开二阶矩给出
$$
 \mathbb E[(K_i-K_j)^2-|K_i-K_j|]
 \le (x_i-x_j)[k_B(x_i-x_j)+2(e_i-e_j)] .                       \tag{34}
$$
加入零目标也成立，因 $K_j=0$ 时右端为 $R_i+e_i$。令 $T=n-A$，选最大尾目标 $x_i=x$，简记 $e_i=e,\ R_i=R,\ \mu_i=\mu$。尾部补足至 $d$ 个。对 (34) 在尾内对 $j$ 求和。左端各项非负，凡 $K_i\ge2$，至少有 $d-n+1$ 个尾计数为零。由此
$$
 \begin{aligned}
 (d-n+1)R
 &\le k_B\sum_j(x-x_j)^2+2e(dx-T)-2\sum_j(x-x_j)e_j\\
 &\le k_B x(dx-T)+2e(dx-T).
 \end{aligned}
$$
代入 $R$ 得
$$
 [d-n+1+2x(n-1)-2T]e\ \ge\ k_B x[T-(n-1)x] .                   \tag{35}
$$
这条估计容许尾标签计数超过 1。

### 18.2 大锚点给出的两个上界

首先，点态有
$$
 2\min(K_i,K_0/A)\ge2K_i-K_i(K_i-1)-2(1-K_0/A)_+ .
$$
分别看 $K_i=0,1,2$ 和 $K_i\ge3$ 得证。代入 (33) 并用 $2(1-y)_+=1-y+|1-y|$，令 $r_B=\sqrt{B(1/A-1/n)}$，得
$$
 2Bx-k_B x^2+2(1-x)e=2\mu-e-R
 \le\eta_B+\mathbb E|1-K_0/A|\le\eta_B+r_B .                     \tag{36}
$$
左侧随 $B$ 递增，右侧随 $B$ 递减，因为 $A\ge1/(2b)$。故可用 $b$ 代替 $B$。

另一条上界保留了锚点和尾标签的交叉矩。令
$$
 s=\mu_0/A-1,\quad v=r_B^2-s^2=\operatorname{Var}K_0/A^2,\quad
 w=Bx-R,\quad Z=\mu+R-w^2,\quad C=1-(1+B)x+R .
$$
以下只在 $0<x<1/2$ 使用，所以 $0\le R\le k_B x^2<Bx$，$0<w<1$，$Z>0$。对任意 $q\ge0$ 取 $a=1,\ c=1/r,\ r=\mu_0+q A$。这次用点态式
$$
 2\min(K_i,K_0/r)\ge2K_i-K_i(K_i-1)-2K_i(1-K_0/r)_+ .
$$
把 (33) 乘以 $r$ 并代入右边，得到
$$
 r(2\mu-e-R)-e_0-(r\mu-\mathbb E K_iK_0)
     \le \mathbb E[K_i|K_0-r|]\le A\sqrt{(\mu+R)(v+q^2)} .
$$
有 $\mathbb E K_iK_0=x\mu_0+A\mu-(1+B/n)xA$。左侧除 $A$ 后为 $L-C s+w q$，其中 $L=2\mu-e-R-\eta_B-b_1x$。取 $q=w\sqrt{v/Z}$，再对 $s,\sqrt v$ 用 Cauchy 得
$$
 \boxed{\quad L\le C s+\sqrt{vZ}\le r_B\sqrt I,\qquad
 I=C^2+Z=(1-x)^2-(1-2x)Bx+(3-2x)R+e .\quad}                     \tag{37}
$$
这里 $C+w=1-x$。式 (33) 中的 $e$ 必须保留在 $L$ 和 $I$ 的推导中。

### 18.3 区间上排除过大的尾标签

记 $\kappa=2b-1-b/n$，给定 $A\in[a,c]$、$a\ge1/(2b)$、$T_-=n-c$，希望证明 $x\le z$。程序先用 (33) 得上界 $u=1/(4b-1/a)$。令 $r=1-b+\sqrt{b(1/a-1/n)}$。由 (36) 及 $x\le u<1$，
$$
 2bx-\kappa x^2\le r .
$$
因此若 $2bz-\kappa z^2\ge r$ 即得结论。若 $b^2>\kappa r$，还可将 $u$ 与 $r/(b+\sqrt{b^2-\kappa r})$ 取小。

若 $z<x\le u$ 仍可能，令 $\Delta=d-n+1+2u(n-1)-2T_-$。当 $T_->(n-1)u$ 时，(35) 保证 $\Delta>0$ 且 $e\ge k_B z(T_--(n-1)u)/\Delta$。以此代入 (36)，可在下式成立时排除整个区间。
$$
 [r-2bz+\kappa z^2]\max(0,\Delta)<2(1-u)\kappa z[T_--(n-1)u] .
$$

在 $u<1/2$ 时另可使用 (37)。对所检验的小段 $[z,u]$，选
$$
 E=\begin{cases}
 \min\{z/2,z(T_--(n-1)u)/\Delta\},&T_->(n-1)u,\ \Delta>0,\\
 0,&T_-\le(n-1)u.
 \end{cases}
$$
其余情形已矛盾，且 $e\ge k_B E$。令 $h'=2-1/n,\ q'=1/B\in[1,1/b]$。在 $e=k_B E$ 处，
$$
 \begin{aligned}
 L/B&=h'x-(h'-q')x^2+2(1-x)(h'-q')E+1-q',\\
 I/B&=(1-x)^2q'-(1-2x)x+(3-2x)(h'-q')x^2
        +[1-(3-2x)(1-2x)](h'-q')E .
 \end{aligned}                                                      \tag{38}
$$
第一式随 $q'$ 递减，随 $x$ 递增，后者使用 $E\le x/2$。取 $x=z,q'=1/b$ 得下界 $L_0$。第二式对 $q'$ 仿射，对 $x$ 凸，因二阶导数为 $2q'+4+(6-12x-8E)(h'-q')>0$。故取四角最大值得 $I_0$。记 $r_0=1/a-1/n$，检验
$$
 L_0>0,\quad 4(1-u)L_0\ge r_0[1-(3-2u)(1-2u)],\qquad L_0^2>r_0 I_0 .
$$
中式保证 $(L/B)^2-r_0 I/B$ 在 $e\ge k_B E$ 对 $e/B$ 递增，允许分别使用 (38) 的端点界。故与 (37) 矛盾。程序先检查整个最大尾区间，需要时在相对位置 $1/8$、$1/2$ 处分为三段，每段按自身端点再验。

## 19. 有最大质量限制时的水位上界

### 19.1 两个标量条件

本节用合法下界 $b$ 直接构造计数律。设 $b\ge(d+1-n)/d$，$\eta=1-b,\ \beta=b/n,\ u=1-\beta,\ \theta=\eta/u,\ \kappa=u-2\eta>0$，则 $(d+1)\theta\le n$。按[水位构造](ANCHOR_PRECISION_ZH.md)取
$$
 g(t)=\frac{\eta-ut}{1-2t},\quad
 0\le\sigma\le\eta/(1-2\theta),\quad \tau=\frac{\eta+\sigma}{u+2\sigma},\quad
 g_i=\begin{cases}g(x_i),&x_i\le\tau,\\-\sigma,&x_i>\tau,\end{cases}
 \qquad \sum_i x_i g_i=0,\quad F=\frac1b\sum_i x_i g_i^2 .
$$
若无高标签，$xg(x)$ 严格凹和总和条件迫使所有坐标都等于 $\theta=n/(d+1)$。用均匀无放回计数即得。否则低标签至多 $d$ 个。令 $w=(1-\sqrt{1-2\tau})/2$，有 $w\le\theta$ 和
$$
 n\sigma=\sum_{\rm low} x_i(g_i+\sigma)\le d(u+2\sigma)w^2 .
$$
所以 $[2+(d/n)(1-2\theta)]w^2-2w+\theta\ge0$。左侧在 $\theta$ 处严格为负，故 $w$ 至多为较小根。这正是第 8 节的 $w$，继而得到第 8 节 $T,\sigma$ 对真实水位 $\tau,\sigma$ 的上界，分别记作 $\tau_+,\sigma_+$。

设 $bn>1$，检验
$$
 c_*=\frac{\beta+\sigma_+^2}{b^2}<1,\qquad
 1+\sigma_+\le 2b(1+\sqrt{1-c_*}) .                              \tag{39}
$$
若另有
$$
 J=1-(2bn-1)^{-2},\qquad
                     bF+\frac{(\eta+\sigma)^2}{bJ}\le b ,         \tag{40}
$$
则存在误差矩等于 $bQ$ 的合法计数律。证明使用[固定总数第 10.1 节第二条](UNIVERSAL_GEOMETRY_ZH.md)。

具体地，在高标签处写 $p=(1+\sigma)x,\ c=(\beta+\sigma^2)/b^2$，令 $D(q)$ 为 $D-cD^2=q(1-q)$ 的小根。此函数在 $[0,1]$ 上凹，端点为零，且最大值 $1/[2(1+\sqrt{1-c})]<1/2$。在 $q=(1+\sigma)\tau$ 处有 $D(q)=b\tau$，由边界等式和 $b\tau<1/2$ 得到；边界等式也保证此处 $q\in(0,1)$。若 $p<1$，由 $D(q)/q$ 递减可知 $D(p)\le bx$。若 $p\ge1$，先取 $\lfloor p\rfloor$ 个 1 和一个余数，$D$ 之和至多为其最大值，依 (39) 不超过 $b/(1+\sigma)\le bx$。将 $p$ 平分为足够多份时，因 $D(q)/q\to1$ 且 $p>bx$，$D$ 之和严格大于 $bx$。两种分配补零到同一长度再连续插值，得到 $\sum q=p,\ \sum D(q)=bx$。这里允许常量 1，删去后将固定总数相应减小即可。

每个低标签直接用 $q=x_i(1-g_i), D=bx_i$。各临时二元坐标令 $h_l=g_i/b$，其中 $i$ 是原标签。删除常量后 $\sum D_l=bn,\ \sum D_lh_l=0,\ \sum D_lh_l^2=F$。用 $d_D=(D_l)_l,\ v=(D_lh_l)_l$ 写目标协方差
$$
           V=\operatorname{diag}D-d_Dd_D^\top/(bn)-vv^\top .
$$
有 $D_l<1/2,\ V_{ll}=q_l(1-q_l)$；由 (40) 有 $F<1$。又 $1/(bn)+h_l^2\le1$，高标签用 (39)，低标签的正上端用 $b^2-\eta^2-\beta=\kappa>0$。由 (40) 得 $\operatorname{osc}(h)^2/(1-F)\le J$。固定总数定理给出联合律。合并各原标签、补回常量，方差加偏差外积正好是 $bQ$。

### 19.2 一个受限均值包络

保留全部低标签，并允许一起保留部分高标签。假设保留的 $m$ 个目标都不超过 $M\ge\tau$，和为 $T$。记 $N=mM-T$。不妨设 $F>0$，否则各个正目标的 $g_i$ 为零，可以用 $\sigma=0$，并直接使用 (40)。若 $\sigma=0$，水位也自动给出 $F=0$。以下 $n\sigma>0$，于是 $N>0$。

对 $0\le t< M,\ t\le\tau$ 置
$$
 z=\frac{t}{M-t},\qquad H=1+(1-2M)z,\qquad
 G(z)=\eta-\frac{\kappa M z}{H}=g(t),\qquad Y(z)=z(G(z)+\sigma).
$$
有 $H>0,\ Y''=-2\kappa M/H^3<0$。对 $Y$ 的上升支取反函数 $z(y)$，则 $G(z(y))$ 递减且凹。事实上
$$
 G''Y'-G'Y''=2\kappa M(u+2\sigma)(\tau-M)/H^3\le0 .
$$
所以 $y\mapsto y(G(z(y))+\sigma)$ 也凹。端点用连续性。下降支同一个 $y$ 对应较小的 $G$，只会减小乘积。

取权重 $(M-x_i)/N$，权重为零的位置略去。在低标签上取 $z_i=x_i/(M-x_i),\ y_i=Y(z_i)$，其余取 $z_i=y_i=0$。则 $\sum (M-x_i)y_i=n\sigma$。设 $\ell/(M-\ell)=z(n\sigma/N)$，由 Jensen 有
$$
 \begin{aligned}
 bF+n\sigma^2
 &=\sum_{\rm low} x_i(g_i+\sigma)^2
 \le n\sigma(g(\ell)+\sigma),\\
 \frac{\ell}{M-\ell}
 &\le \frac1N\sum (M-x_i)z_i\le T/N .
 \end{aligned}
$$
第二行先在上升支的反函数上用凸性，该反函数给出可能的较小 $z$。故 $\ell\le T/m$，又 $F>0$ 给出 $\ell<\theta$，从而
$$
 \boxed{\quad
 bF\le n\sigma g(\ell),\qquad
 B_\ell=\frac{mM-T}{M-\ell}\le m,\qquad
 \sigma=\frac{B_\ell\ell\,g(\ell)}{n-B_\ell\ell} .\quad}            \tag{41}
$$
最后等式来自 $Y(z(n\sigma/N))=n\sigma/N$，分母严格正。若只知道有至多 $d$ 个低标签，单独保留低标签、补零到 $d$ 个即可用 $B_\ell\le d$。

### 19.3 从连续目标到四次多项式

用 $B_\ell$ 的上界代入 (41) 的 $\sigma$，再验 (40) 的充分条件
$$
             bJ(b-n\sigma g(\ell))-(\eta+\sigma)^2\ge0 .            \tag{42}
$$
若只知 $T\ge T_-$，对 $0\le\ell\le\min(\theta,T_-/m)$ 用 $B_\ell\le(mM-T_-)/(M-\ell)$，其余区间用 $B_\ell\le m$。两段都写作
$$
  \sigma=\frac{N\ell\,g(\ell)}{A-C\ell},\qquad
  (N,A,C)=(mM-T_-,nM,n+mM-T_-)\ \text{或}\ (m,n,m).
$$
区间内部 $A-C\ell>0$，可能为零的右端 $\theta$ 不属于 $F>0$ 所需范围。以 $(A-C\ell)^2(1-2\ell)^2$ 乘 (42)，得到四次多项式。

[几何检验器](finite_bridge_geometry.py)取第 8.1 节小根的外包，将 $b$ 向下取到 $2^{-52}$ 网格，记为 $b_-$。下界分支不小于正单纯形值通过根式清分母精确比较。取 $\theta_+=\min\{n/(d+1),(1-b_-)/(1-b_-/n)\}$。以 $(1-b_-/n)(\theta_+-\ell)/(1-2\ell)$ 上包 $g(\ell)$，其余直接用 $b_-$。由 (42) 通过时 $b-n\sigma g(\ell)\ge0$，这些替换均为充分条件。在第 19.1 节 $w$ 的上界随 $\theta$ 递增，$\sigma_+$ 可使用 $(1-b_-/n)(\tau_+-\theta_+)/(1-2\tau_+)$，由第 8 节含 $w^2$ 的表达式可见这是上界。锚点交换和 $M$ 也一律向充分条件一侧取界。

程序在 $[\ell_0,\ell_1]$ 代 $\ell=(\ell_0+\ell_1 r)/(1+r)$，乘以 $(1+r)^4$ 并清去正的整数分母。得到的五个系数全非负则原式成立。否则将 $r\ge0$ 分成 $[0,1]$ 和 $[1,\infty)$，后一段取倒数，两段都通过 $r=s/(1+s)$ 化回非负半轴再检验。拒绝未通过的区间不会给出不可行结论。

## 20. 预算格的完整证明与复核

先在 (41) 中用 $B_\ell\le d$。通过 (42) 的格子记作 whole，不需要任何核心参数。否则分以下情形。

* 若所有目标都不超过 $1/(2b_-)$，在 (41) 中取全部 $d+1$ 个目标，$M=1/(2b_-),\ T_-=n$。
* 其余情形有唯一最大目标 $A>1/(2b_-)$。对 $A\in[a,c]$，在 (41) 只保留锚点外的 $d$ 个目标，取 $M=\max\{\tau_+,1/(4b_--1/a)\},\ T_-=n-c$。锚点一定属于高标签。如果 $T_->dM$，该区间不可能。程序也可用第 18.3 节将其余所有目标限制在 $z=(\alpha-b)/\alpha$ 以内，程序的 $z$ 使用向下取整的值。两个判据都未通过时将锚点区间二分。
* 只要尾标签全部不超过 $z$，即可用[逐个固定标签](FROZEN_ZH.md)式 (2) 的普通标签构造。核心来自本页第 2 至 7 节或第 10 至 17 节，并检查 $L\le k_0\le n$。故尾计数至多 $n$，余数全部给最大标签。这里无需实际目标的高组拆分，也没有额外标签。

每一类都得到 $M_{\rm err}=bQ$，与极值 $B>b$ 矛盾。结合所选分支本身是原表下界，结论就是 $C(d,n)=E(d,n)=b/n$。只用到上界反证中的联合驻点，所以没有把任意固定目标当成极值目标。

在 $29\le d\le512$ 的[新清单](finite_bridge_anchor_cells.csv)共 26,672 格、480 个维数，逐格剔除了第 17 节的覆盖。4,713 格用 whole，另 21,959 格使用交换，其中 18,487 格用原核心，3,472 格用换支核心。[合并清单](finite_bridge_anchor.csv)保留第 17 节在 $d>512$ 的全部记录，共 4,875 段，816 个无界尾。下表仅列入这四种方法。

| $d$ | 联合覆盖 |
|---:|---|
| 68 | $16\le n\le17,\ 26\le n\le36$ 或 $n\ge40$ |
| 100 | $21\le n\le23,\ 32\le n\le47,\ 51\le n\le205$ 或 $n\ge878$ |
| 150 | $28\le n\le32,\ 40\le n\le69,\ 74\le n\le190$ 或 $n\ge281$ |
| 300 | $44\le n\le54,\ 62\le n\le134,\ 141\le n\le255$ 或 $n\ge295$ |
| 512 | $63\le n\le82,\ 91\le n\le116,\ 118\le n\le132,\ 134\le n\le157,\ 160\le n\le201,\ 208\le n\le299,\ 319\le n\le690$ 或 $n\ge864$ |

前置条件是第 9、16、17 节的核心区间和联合清单已重放。几何检验器从这些清单读取区间，重新求每一格的参数和上界。程序里浮点根式仅供搜索猜测分支，不参与重放。运行命令如下。

~~~text
python -B finite_bridge_geometry.py check finite_bridge_anchor_cells.csv finite_bridge_anchor.csv
python -B finite_bridge_geometry_audit.py
~~~

完整重放、独立算术检查。后者从原始矩展开 2,000 组交换恒等式，检验 6,900 个点态最小值不等式、300 组水位导数、全部 26,672 格与正单纯形分支的精确比较，并在 359 个四次多项式上各取 5 个有理点与未清分母的原式核对。早期试算曾在式 (37) 左端遗漏 $e$，据此产生的试算文件 finite_bridge_cross 不作为证书。更正后仅以本节链接的 anchor 清单为准。

## 21. 在接触点独立保留固定个数的候选

这里直接构造锚点以外 $d$ 个标签的二元联合律。每个标签的目标为 $x$，尾部最大值另由第 18 至 20 节及下文的交换式限制。取相邻下界 $b$，仍有 $X=db,\ j=h-1,\ \alpha=1+b/n,\ \kappa=2b-\alpha$。要求边际 $\mu=x(b-\alpha x)/(1-2x)$，异项乘积为
$$
      x\mu(x')+x'\mu(x)-\alpha xx'.
$$
以下 $P=d\mu$，$U$ 为异项乘积放大 $d(d-1)$ 倍。令
$$
 \begin{gathered}
 x_*=\frac h{X+h},\quad g=1-2x_*,\quad u=x/x_*-1,\quad G=1-2x=g+(g-1)u,\\
 L=1-\frac{u^2}{G}=\frac{(1+u)(g-u)}G,\qquad
 M=1+u-L=\frac{gu(1+u)}G,\\
 D_0=\frac{jh}{d-2h+1},\qquad H_0=h+2D_0,\qquad
 p=\frac{h+H_0g}{2},\qquad v=p+D_0.
 \end{gathered}
$$
和第 8 节相同，$p=hJ/(J+1)$。相邻方程给出 $d\kappa=D_0(X/h-1)^2$。代入 $\mu=bx+\kappa x^2/(1-2x)$ 及异项乘积，恰有
$$
 P=pL+vM,\qquad
 U=(2jp-jh)LL'+jv(LM'+ML')+jH_0 MM' .                          \tag{43}
$$
撇号指另一标签。取所有标签目标相同，则对总计数的相邻整数约束恰为
$$
          \Pi_j=U(x,x)-2jP(x)+jh=jh(1-L)=jh\,u^2/G .            \tag{44}
$$
这给出接触点的值和导数同时为零。它也是下面分解必须保留的条件。

**第一种抽样。** 在 $d$ 位中均匀选 $k$ 个位置，$k\in\{j,h\}$。各选中位置独立以 $L(x)$ 的概率保留。在 $0\le x\le 2x_*(1-x_*)$ 即 $-1\le u\le g$，有 $0\le L\le1$。放大后的矩为 $kL$ 和 $k(k-1)LL'$。在接触点总数恒为 $k$。以 $s\in(0,1)$ 的概率采用这种抽样。

**第二种抽样。** 以 $t=1-s$ 的概率，在 $d$ 位中均匀选 $h<m\le\min(d,n)$ 个候选。写 $K=1-1/m$，
$$
 a=k+(p-k)/t,\qquad V_1=v/t,\qquad
 \mathcal D_m(a)=Ka^2-2ja+jh.
$$
剩余样本放大后的目标均值是 $aL+V_1M$，异项矩在式 (43) 中把 $p,v,H_0$ 换为 $a,V_1,H_0/t$。候选内取边际和异项协方差
$$
 \begin{gathered}
 Y=yL+y_1M,\quad W=wL+w_1M,\qquad
 \operatorname{Cov}(B_i,B_l)=-W_iW_l\quad(i\ne l),\\
 y=a/m,\quad y_1=V_1/m,\quad
 w=\sqrt{(y-j/(m-1))^2+\frac{j(m-h)}{m(m-1)^2}},\qquad
 w_1=\frac{(y-j/(m-1))y_1}{w}.
 \end{gathered}                                                    \tag{45}
$$
候选均匀无放回，因此只需 $mY$ 和 $m(m-1)(YY'-WW')$ 为上述剩余矩。$LL'$ 和 $LM'+ML'$ 的系数已由 (45) 配平。$MM'$ 的系数要求
$$
 \boxed{\quad t\mathcal D_m\big(k+(p-k)/t\big)
       =\frac{v^2(m-h)}{mH_0} .\quad}                            \tag{46}
$$
确实，$m(m-1)w^2=\mathcal D_m(a)$，而
$K\mathcal D_m(a)-(Ka-j)^2=j(m-h)/m$。将 (46) 乘 $t$，令
$$
 A=\mathcal D_m(k),\quad B=\frac{v^2(m-h)}{mH_0}-2(Kk-j)(p-k),
 \quad C=K(p-k)^2 .
$$
程序检验 $A>0,\ B^2-4AC>0$ 以及 $t=(B+\sqrt{B^2-4AC})/(2A)\in(0,1)$。只要 (45) 对所有候选目标可实现，两种抽样混合即给出 (43)。总计数至多 $m$，剩余计数都给锚点。这个构造没有要求 $m$ 是 $J$ 的相邻整数。

## 22. 负秩一曲线的整段检验

本节给出[整段检验器](finite_bridge_thin.py)中 curve 的证明。对 (45) 写
$$
 A(u)=gy+(gy_1-y)u,\quad C(u)=gw+(gw_1-w)u,\qquad
 Y=(1+u)A/G,\quad W=(1+u)C/G .
$$
逐项验 $G>0,\ C>0,\ A\ge C,\ G\ge (1+u)(A+C)$，从而 $0\le W\le\min(Y,1-Y)$。令
$$
 H=A[G-(1+u)A]+(1+u)C^2,\qquad Z=H-m(1+u)C^2,
 \qquad D=Y(1-Y)+W^2=\frac{(1+u)H}{G^2}.
$$
因此 $H>0$。记 $R=W^2/D=(1+u)C^2/H,\ r=W/D=CG/H$，零标签取右端的连续值。单个 $R$ 在所有标签上的上界记作 $R_*$，用检验 $Z-cH\ge0$ 取得 $R_*=(1-c)/m$ 的向上外包，并要求 $mR_*<1,\ (m-1)R_*\ge1/2$。

### 22.1 先处理曲线两端

对一个指定标签，将其余 $m-1$ 个 $R$ 换成 $R_*$。记 $Q/H=1-(m-1)R_*-R(u)$，则
$$
 Q=[Z+(m-1)(1-mR_*)H]/m,\qquad
        4Q(H-Q)\ge C^2G^2 .                                      \tag{47}
$$
后一式是待验条件。因 $1-Q/H\ge1/2$，它保证 $R_\Sigma=\sum R_i\le f(r(u))$，其中 $f(r)=(1+\sqrt{1-r^2})/2$。若 (47) 在全区间成立，就对 $r$ 最大的标签使用[尖锐小系数判据](UNIVERSAL_GEOMETRY_ZH.md)。

否则选一个中心段 $[-a_0,a_0]$，用 $r_+$ 上包中心段的 $r$，在两侧外段同时检验
$$
                     (47),\qquad Q+(f(r_+)-1)H\ge0 .             \tag{48}
$$
如果有任一标签在外段，且最大 $r$ 也在外段，用前一式。如果最大 $r$ 在中心段，对任一外段标签用后一式，仍得尖锐小系数判据。故只需处理全部标签都在中心段的情形。两个检验都保留，以免错误地假设最偏离中心的标签也使 $r$ 最大。

区间程序使用两端的三次多项式系数。固定 $e=-1$ 或右端，代 $u=ez/(1+z)$，乘 $(1+z)^3$，则 $Z$ 的四个系数是
$$
 Z(0),\quad 3Z(0)+e Z'(0),\quad 3Z(e)-e Z'(e),\quad Z(e).
$$
由于等量时总数方差 $V$ 满足 $m(1+u)Z=G^2 V$，在 $u=0$ 由 (44) 与第一种抽样的零导数得到 $V(0)=(a-j)(h-a),\ V'(0)=(2h-1-2a)V_1$。这些恒等式先代入再做区间运算。$H$ 用 $Z+m(1+u)C^2$ 恢复。将 $C^2G^2$ 乘 $(1+z)^6$ 时，四个一次因子之外还要有 $(1+z)^2$。检验外段只需平移到 $z\ge a_0/(|e|-a_0)$。多项式系数不全非负时递归将参数 $z/(1+z)$ 二等分，只有两个子段都证得非负才接受。

### 22.2 等量与不等量的整数方差

在中心段验证 $0<Y<1,\ W>0,\ D>0$，并用多项式比给出各自的闭区间。对相同次数的非负参数齐次式，分母系数严格正时，比值落在逐项系数比的范围。另验
$$
 J_1=G Y'=\frac{y_1G^2+(y_1-y)u(2g+(g-1)u)}G>0,\qquad
 -\tfrac12\frac{d^2W}{dY^2}
 =\frac{g^2(wy_1-yw_1)}{J_1^3}\ge c_1,\qquad 2(m-1)W_-c_1\ge1 .
$$
令 $P_c=\sum Y_i,\ S=\sum W_i,\ T=\sum D_i,\ V=T-S^2$。把每个 $Y_i$ 都换成平均值 $\bar Y$，记对应的和及方差为 $S_e,V_e$。由强凹性 $S_e-S\ge c_1\sum(Y_i-\bar Y)^2$。故
$$
 V-V_e=(1-1/m)(S_e^2-S^2)-\sum(Y_i-\bar Y)^2+\sum(W_i-\bar W)^2\ge0 .
$$
等量时写 $\ell=j+b_0$，要验 $\Pi_\ell=m(m-1)(Y^2-W^2)-2\ell mY+\ell(\ell+1)\ge0$。将原式 (44) 中的相邻整数对移动 $b_0$，再扣去第一种抽样，得到
$$
 \begin{aligned}
 tG^2\Pi_\ell={}&[b_0(2h-1+b_0-2p)-s(k-\ell)(k-\ell-1)-2b_0v u] G^2\\
 &+[jh-2b_0D_0-2sk(\ell+1-k)]u^2G-sk(k-1)u^4 .                   \tag{49}
 \end{aligned}
$$
只需要 $\ell$ 是 $mY$ 可能的整数部分。$\ell=j$ 时先约去 $u^2$，两侧按单项式的符号向下取系数，再检查整个半段。由 (49) 得 $V_e\ge\phi(P_c)$，不等量结论随之成立。

### 22.3 三层条件律

其余步骤只用第 12 至 15 节的对角配平。以 $r_i=W_i/D_i,\ \bar r=S/T,\ z_i=r_i-\bar r$ 表示，(23) 中的零和向量和回归系数可写成
$$
 w_i=\sqrt{T/V}\,D_i z_i,\qquad A_i=-S z_i/V.
$$
令 $r_-,r_+$ 是中心段上的界，$\Delta=r_+-r_-$。未被尖锐小系数判据覆盖时，$f=f(r_+)<R_\Sigma\le R^+=mR_*<1$。故可用
$$
 \begin{gathered}
 T_-=\max(mD_-,f/r_+^2),\qquad
 T_+=\min(mD_+,R^+/r_-^2),\qquad Z_0=\sqrt{T_+}\Delta/2,\\
 v_-=T_-(1-R^+),\qquad v_+=T_+(1-f+Z_0^2).
 \end{gathered}
$$
$T_->T_+$ 时无需继续。这里 $Z_0$ 来自区间宽度控制方差，$\sum D_i z_i^2\le T\Delta^2/4$，而 $V=T(1-R_\Sigma+\sum D_i z_i^2)$。验证 $0<v_-\le v_+<1/2$。按第 13 节取 $\lambda=1+b_\nu/v_-$，则可在第 14 至 15 节使用
$$
 \begin{gathered}
 W_{\rm bd}=\lambda Z_0^2/(1-R^++Z_0^2),\quad
 O=\Delta\sqrt{\lambda/(1-R^+)},\quad
 A_1=\sqrt{T_+-v_-}\,\Delta/v_-,\quad
 A_2=\sqrt{T_+-v_-}\,Z_0/v_- .
 \end{gathered}
$$
第 14 节式 (29) 中取 $D_*=D_+$，将 $C_1$ 替换为 $E_*\sqrt{T_+}B_2+D_*B_2^2$，一次部分直接用 Cauchy。其余完全沿用第 14 至 15 节，具体调用见[程序的 slice_bound](finite_bridge_rotate.py)。由此构造的每层总数为整数而且所有候选都是二元变量。

## 23. 一个更紧的锚点交换界与预算段

仍用式 (33) 的真实极值 $B$、锚点 $A$、尾目标 $x>0$。下面的交换界也在[一般几何证明](UNIVERSAL_GEOMETRY_ZH.md)中讨论。存在一个 $|Q|\le1$ 的随机变量使
$$
                    \mathbb E QK_i=-Bx,\qquad \mathbb E QK_0=BA .
$$
事实上，有界随机变量得到的两矩组成中心对称紧凸集，其支持函数是 $\mathbb E|aK_i+cK_0|$。$a,c$ 异号时由 (33) 下界为 $B(|a|x+|c|A)$，同号时用 $\mu_i\ge Bx,\ \mu_0\ge BA$ 也成立。由分离定理即得所需点。令 $Z=B-\mathbb E Q$，因为 $(1-Q)K_i\le1-Q+K_i(K_i-1)$，
$$
               2Bx+e-R-\eta_B\le Z .
$$
将 $Q$ 投影到 $K_i/x-K_0/A$ 及 $K_i+K_0-x-A$。二者正交，二阶矩分别为 $B(1/x+1/A)$ 及 $B(A+x)(1-(A+x)/n)$。由 $\mathbb E Q^2\le1$，在 $A+x<n$ 有
$$
        \left(Z-\frac{2Bx}{A+x}\right)^2
       \le B\left(\frac1{A+x}-\frac1n\right)
                    \left(1-\frac{4BAx}{A+x}\right).              \tag{50}
$$
在 $A+x=n$，第二个变量恒为零，从内积也得 (50)。

若 $A\ge a\ge2,\ 0<z<x\le u<1/2$，除以 $B$ 后，(50) 左侧被平方的量至少为
$$
      L=2z-(2-1/n-1/b)z^2+1-1/b-2z/(a+z).
$$
这里代入 $R=k_Bx^2-(1-2x)e$，舍去非负的 $2(1-x)e$，并用 $2-2(2-1/n-1/B)x-2A/(A+x)^2>0$。右侧除以 $B^2$ 后至多为 $(1/(a+z)-1/n)(1/b-4az/(a+z))$。如 $a+z\ge n$ 已不可能，否则检查 $L>0$ 且 $L^2$ 严格超过此界。单格可把这个检验和第 20 节的全部几何检验并用。

**整段统一的锚点。** 要覆盖 $n\in[n_0,n_1]$，以 $X$ 的区间下界除以 $d$ 再向下取整为 $b$。若 $n_0>(d+1)/(2b)$，则必有唯一锚点。取 $u=1/(2b)$，交替更新 $a=n_0-du,\ u=1/(4b-1/a)$ 四轮，$u$ 可向上取整。每一轮都由 (33) 得 $A\ge a+n-n_0$，尾标签不超过 $u$。于是
$$
 1/(A+z)-1/n\le1/(a+z)-1/n_0
$$
在 $a+z<n_0$ 成立。将上面 $L$ 里的 $2-1/n$ 换为 2 仍给出下界。类似地，(36) 中 $\kappa$ 可换成 $2b-1$，根号用 $b(1/a-1/n_0)$。式 (38) 取 $E=0$ 时，$L/B$ 中用 $2-1/n_0$，$I/B$ 中用 2，再按第 18.3 节检查。三者任一能限制所有尾标签 $\le z$ 即可。若 $n_1=\infty$，按第 8.1 节使用 $1/n=0$ 作闭区间端点。

第 21 节的天然截断点可取 $z=(1-g^2)/2$ 的下界。若另记了更小的有理 $z$，就在该范围重验所有曲线。第 21 至 23 节的推导只在区间程序通过的参数上给出充分条件，未通过的参数仍需其他构造。

## 24. 一个只需检验到总数 2 的负秩一判据

换支处的第二个整数约束很紧。第 21 节在主接触处不损失任何余量，但在另一个接触处，独立删去可能损失过多。以下先证明一个独立的二元联合律命题，再把它用于一份同时达到两个接触的子律。

**引理。** 设 $m\ge3$，要求二元边际为 $q_i$，异项协方差为 $-w_iw_j$。若
$$
 \begin{gathered}
 0\le w_i\le q_i\le1,\qquad (m-2)w_i\le1-q_i,\\
 F=1-\sum_i q_i+\sum_{i<j}(q_iq_j-w_iw_j)\ge0 ,
 \end{gathered}                                                     \tag{51}
$$
则存在所需联合律。末式对所有合法分布都是必要条件，因为它等于总数 $N$ 的 $(N-1)(N-2)/2$ 的期望。

**证明。** 定义
$$
       r_i=\frac{w_i}{1-q_i+w_i},\qquad d_i=q_i-w_i .
$$
在 $q_i=1,w_i=0$ 时取 $r_i=0$。有 $0\le r_i\le1/(m-1)$，且
$q_i=r_i+(1-r_i)d_i,\ w_i=r_i(1-d_i)$。先把所有 $d_i$ 同时换成 $b_i=\theta d_i,\ 0\le\theta\le1$，令新参数为 $p_i,c_i$。任何实现这些新参数的二元向量都可用独立概率 $(d_i-b_i)/(1-b_i)$ 把零改成一，恢复 $q_i,w_i$。$b_i=1$ 时保持不动。

令 $\delta=\sum r_i-1$。若 $\delta\le0$，在 $\theta=0$ 时只需至多一个成功，边际就是 $r_i$。以下设 $\delta>0$。新参数的异项矩为
$$
 U_{ij}=r_i b_j+r_j b_i+(1-r_i-r_j)b_i b_j\ge0.
$$
记 $D=\sum b_i,\ T=\sum_{i<j}(1-r_i-r_j)b_i b_j$。现在 (51) 左端变成 $-\delta(1-D)+T$。它在 $\theta=0$ 为负，在 $\theta=1$ 非负，故可取一个零点。此时 $T=\delta(1-D)\ge0$，并且
$$
 \begin{aligned}
 p_i-\sum_{j\ne i}U_{ij}
 &=r_i(1-D+b_i)-\delta b_i-\sum_{j\ne i}(1-r_i-r_j)b_i b_j\\
 &\ge(r_i-\delta)(1-D+b_i)\ge0 .
 \end{aligned}
$$
末步用 $\sum_{j\ne i}r_j\le1$。于是每一对同时成功的原子取质量 $U_{ij}$，只有第 $i$ 个成功的原子取上式左端。各质量相加为 1，由构造边际和异项矩均正确。再做独立增补即证。只有增补前的总数至多为 2。

## 25. 同时接触两个相邻的整数约束

### 25.1 显式候选律

从合法相邻分支 $h$ 出发，置 $H\in\{h-1,h\}$，两个接触分别对应 $H,H+1$。本小节暂以 $m=H+1,\ j=H-1$ 表示候选数和第一个整数约束的下端。令
$$
 x_0=\frac{H}{X+H},\quad x_1=\frac{H+1}{X+H+1},\quad
 g=1-2x_0,\quad u=x/x_0-1,\quad G=1-2x,\qquad
 L_i=1-\frac{(x-x_i)^2}{x_i^2G},\quad M=1+u-L_0 .
$$
在这 $m$ 个均匀候选上要求边际 $Y$ 和异项协方差 $-WW'$，选
$$
 mY=aL_0+vM,\qquad Y+W=L_1 .                                     \tag{52}
$$
因为 $L_0,M$ 张成 $x$ 和 $x^2/G$，后一式仍在同一二维函数空间中。等量时
$$
 \Pi_H=mH[(1-Y)^2-W^2]=mH(1-L_1)(1-Y+W),
$$
自动在 $x_1$ 的函数值和导数为零。为了让 $\Pi_j$ 在 $x_0$ 也满足这两个条件，只需解出 $a,v$。写
$$
 d_1=1-x_0/x_1=\frac{1+g}{2m},\quad \delta=d_1^2/g,\quad
 V_1=2d_1(1-d_1)/g-(1-g)d_1^2/g^2 .
$$
则 $L_1$ 在 $u=0$ 处值为 $1-\delta$，导数为 $V_1$。代入 $\Pi_j=mH(2YL_1-L_1^2)-2jmY+jH$ 得
$$
 a=H-\frac{H\delta(2-m\delta)}{2(1-H\delta)},\qquad
 w=1-\delta-a/m,\qquad
 v=\frac{mH V_1 w}{1-H\delta}.                                   \tag{53}
$$
程序检验 $1-H\delta>0,\ j<a<H,\ w,v>0$。把 $W$ 写成 $wL_0+w_1M$，两接触条件中的第一组也给出式 (45) 的 $w,w_1$，这里用 $h=H$。因此放大后的异项矩为
$$
 U_-=(2ja-jH)L_0 L'_0+jv(L_0 M'+ML_0')+c MM',
 \qquad c=\frac{j(m-H)v^2}{m\mathcal D_m(a)} .                    \tag{54}
$$
其中 $\mathcal D_m$ 使用 $j=H-1$。本节还要求 $x_1$ 严格位于核验范围内，且该范围包含 $[0,z]$。

### 25.2 对任意异质标签使用稀疏引理

取补变量，即遗漏事件的边际 $q=1-Y$，系数 $W$。由 $q-W=1-L_1\ge0$，另验 $W\ge0,\ (m-2)W\le Y$。只余式 (51) 的 $F\ge0$。所有坐标的下标现用 $i,l$。对中心段写
$$
 D_i=1-L_0(x_i)=u_i^2/G_i,\quad b_0=jv,\quad
 \epsilon=b_0^2/c-2ja+jH,\qquad \xi_i=M_i-b_0D_i/c .
$$
将式 (54) 减去 $j(mY_i+mY_l)$ 再加 $jH$，得到的两标签多项式等于
$$
 j(H-a)(D_i+D_l)+c\,\xi_i\xi_l-\epsilon D_iD_l .
$$
它在所有无序对上求和恰为 $m(m-1)F$。程序验 $\epsilon\ge0$，利用
$2\sum_{i<l}\xi_i\xi_l\ge-\sum_i\xi_i^2$ 和 $2\sum_{i<l}D_iD_l\le(m-1)\sum D_i^2$。故只要中心段的每个 $u$ 满足
$$
 (m-1)[2j(H-a)G-\epsilon u^2]-c[g+(g-b_0/c)u]^2\ge0,             \tag{55}
$$
就得到全部标签都在中心段的结论。这里已提出非负因子 $u^2/G^2$。

若有标签 $i$ 落在中心段以外，把包含它的所有项提出。记 $f_0$ 为整个区间上 $q+W$ 的下界，$\eta_i=W_i/Y_i$，在 $x_i=0$ 用连续值。则
$$
 \begin{aligned}
 F={}&Y_i[1-\sum_{l\ne i}(q_l+\eta_i W_l)]
         +\sum_{\substack{a<b\\ a,b\ne i}}(q_a q_b-W_aW_b),\\
 \sum_{\substack{a<b\\ a,b\ne i}}(q_a q_b-W_aW_b)
 &\ge\frac{(m-2)f_0}{2}\sum_{l\ne i}(q_l-W_l).
 \end{aligned}
$$
后一式用每项的两个交叉乘积 $(q_a-W_a)(q_b+W_b)$ 与交换 $a,b$ 后的平均。分段上包指定外段的 $Y_i\le Y_+,\ \eta_i\le\eta_+$。若 $Y_+>0$，令 $\lambda=(m-2)f_0/(2Y_+)$，只需对其余标签的整个区间检验
$$
       1/(m-1)+(\lambda-1)(1-L_1)-(1+\eta_+)W\ge0 .               \tag{56}
$$
对 $Y_i=0$ 也直接成立。这样只用若干单变量的二次多项式就控制了所有非均匀边际。由第 24 节得到遗漏事件的联合律，取补后即得 (52)。

### 25.3 与第二份候选律混合

恢复第 21 节的主分支 $h,\ j=h-1$，第一份子律有 $H+1$ 个候选，第二份有 $m$ 个候选，二者都不超过 $n,d$。以下用 $L,M$ 表示以 $x_*=h/(X+h)$ 为中心的基函数。第一份子律在这组基下记为
$$
 P_-=a_-L+v_-M,\qquad U_-=(2ja_--jh)LL'+jv_-(LM'+ML')+c_-MM'.
$$
这是因为在主接触处也有 $\Pi_j=\Pi'_j=0$。$H=h$ 时直接用 (53)、(54)。$H=h-1$ 时，$a_-=P_-(x_*),\ v_-=x_*P_-'(x_*)$，且 $Y+W=L$ 使 $YY'-WW'$ 的 $MM'$ 项消失，故 $c_-=0$。

以 $s$ 为第一份子律的概率，令
$$
 (a,v_2,c_2)=\frac{(p,p+D_0,jH_0)-s(a_-,v_-,c_-)}{1-s}.
$$
第二份候选律取 (45) 中 $V_1=v_2$，此时最后一个系数的配平等价于
$$
       \mathcal D_m(a)c_2-\frac{j(m-h)}m v_2^2=0 .                \tag{57}
$$
[双接触检验器](finite_bridge_twin.py)在 $(0,1)$ 内以相反的严格符号夹住根。若预算本身取一个区间，两端符号分别对所有参数成立，故对每个预算都存在一个在该根区间内的 $s$，无需唯一性或单调性。对根的外包再验全部条件。

第二份子律的实现使用第 22 节。相邻多项式在 $\ell=j$ 时满足
$$
 G^2\Pi_j=u^2[2j(h-a)G+(2ja-jh)u^2-2jv_2g u(1+u)+c_2g^2(1+u)^2].
 \tag{58}
$$
对 $\ell=j+r$ 再加 $r[(2h-1+r-2a-2v_2u)G^2-2(v_2-a)u^2G]$。第二个接触处改用下述证明，以免直接取区间界丢失接触等式。

令 $L_*=H$ 或 $H+1$ 是不同于 $h$ 的另一个接触，记 $\ell=L_*-1,\ x'=L_* /(X+L_*)$。原矩 (43) 直接展开为
$$
 \begin{aligned}
 (1-2x)\Pi_\ell^{\rm orig}
 &=\ell L_*(1-x/x')^2+\Delta x^2,\\
 \Delta&=\frac{(d-1-2\ell)j}{h(d-2h+1)}(X-h)^2
             -\frac{\ell}{L_*}(X-L_*)^2 .
 \end{aligned}                                                     \tag{59}
$$
在 $X>\max(h,L_*)$ 时，$(X-h)/(X-L_*)$ 单调，只需在相应端点验 $\Delta\ge0$。若 $H=h$，第一份子律的 $\Pi_\ell^-$ 恰为 $\ell L_*(1-L_1)(q+W)$。检验 $2s\le1$ 即足以从 (59) 扣去 $s\Pi_\ell^-$。若 $H=h-1$，第一份子律在自己的低接触 $H$ 用式 (58)，括号内的二次式记作 $B(u)$。在它自己的坐标 $u=x/x'-1$ 上验 $s B(u)\le\ell L_*G$，同样可扣去。由此第二份子律的全部整数约束得到验证。混合两个子律恢复精确的 (43)，给出原表相应预算的等号。

## 26. 把双接触法延伸到较短的行

### 26.1 允许外段系数为负

第 25 节的第一份候选律仍按原式定义。记 $Y_1=Y(x_1), W_1=W(x_1)$，验
$W_1=1-Y_1>0$。若某个标签的 $W(x)<0$，先将该标签换成 $x_1$。所有出现这个情况的标签都这样换，各自保留不同的候选位置。对换后的非负系数按第 25.2 节构造。最后给定这些二元变量，对每个换过的位置独立地以条件概率
$$
      Y(x)+\frac{W(x)}{W_1}(B_1-Y_1)
$$
取得一，其中 $B_1$ 是该位置现有的成功指示量。对 $W(x)<0$，条件概率落在 $[0,1]$ 等价于
$$
   Y(x)+W(x)=L_1(x)\ge0,\qquad
   W_1[1-Y(x)]+Y_1 W(x)\ge0 .
$$
前者由 $z\le2x_1(1-x_1)$ 保证，后者乘正分母后直接验。这个操作将边际恢复为 $Y(x)$，每个交叉协方差中该位置的系数乘 $W(x)/W_1$，因而恢复所有异项矩。对第一份候选律，只在换后的标签上用式 (51)。式 (55)、(56) 允许在更大范围上检验。

第二份候选律在 $x=0$ 删除确定为零的坐标，其余全域验 $0<Y<1,\ |W|\le\min(Y,1-Y)$。式 (47)、(48) 的外段检验适用于 $|r|$，因为[尖锐小系数判据](UNIVERSAL_GEOMETRY_ZH.md)允许任意符号。中心段上仍须验 $W>0$。中心段可不对称地取 $[-a_-,a_+]$，两侧各自重验 (47)、(48)。式 (49)、(58) 的整段整数多项式可以在更大的对称区间验。

### 26.2 稀疏判据中保留平方和

对 $H\le6$，沿用第 25.2 节的记号，置
$$
      B_i=(m-1)D_i[2j(H-a)-\epsilon D_i].
$$
保留总和的平方，得
$$
 2m(m-1)F\ \ge\ \sum_i(B_i-c\xi_i^2)+c\Big(\sum_i\xi_i\Big)^2.
$$
验 $b_0>c$，则 $u_i\le0$ 时 $\xi_i=u_i[g+(g-b_0/c)u_i]/G_i\le0$。左半段验
$B_i\ge (m-1)c\xi_i^2/m$，右半段验 $B_i\ge2c\xi_i^2$。令 $L$ 为负部总量，$U$ 为正部总量。若 $L=0$，右端已经非负。若 $L>0$，至多有 $m-1$ 个正项，右端至少为
$$
 c\left[(L-U)^2-\frac{L^2}{m}+\frac{U^2}{m-1}\right]
 = c\left(\sqrt{\frac{m-1}{m}}L-\sqrt{\frac m{m-1}}U\right)^2 .
$$
于是左侧的点态条件可比 (55) 更宽松。外段仍按 (56) 检查。

### 26.3 从单点余量得到所有标签的二次偏差界

以下回到第 22 节的第二份候选律。设 $U=1+u,\ N=UC^2$，故 $R=N/H$。先在已验证的多项式 $Z-cH$ 上二分，提高 $c$ 的下界并重新取 $R_*=(1-c)/m$ 的上包。任取两个定数 $r_0,y_0$。程序用 $R$ 的导数试探参考点，再把 $r,Y$ 的近似值舍入为这两个定数。以下检验无需参考点唯一或为真极值。

令 $\varepsilon=1/50000$，在整个中心段验证
$$
 \begin{aligned}
 U(CG-r_0H)^2&\le k_rG^2[(R_*+\varepsilon/m)H-N],\\
 H(UA-y_0G)^2&\le k_yG^2[(R_*+\varepsilon/m)H-N].
 \end{aligned}                                                     \tag{60}
$$
用 $R_*H-N=[Z-(1-mR_*)H]/m$ 计算常数和一次项，避免在接触处大数相消。先除以 $G^2H>0$，再对所有标签求和。若 $R_\Sigma>f=f(r_+)$ 才需进入本节，故
$$
 \sum_iD_i(r_i-r_0)^2\le Z_a^2=k_r(mR_*-f+\varepsilon),\qquad
 \sum_i(Y_i-y_0)^2\le M^2=k_y(mR_*-f+\varepsilon).
$$
因此可将第 22.3 节的 $D_+$ 与 $1/[4(1-R_*)]$ 取小，将 $T_-$ 与下式取大
$$
      my_0(1-y_0)-|1-2y_0|\sqrt m\,M-M^2+D_- f .
$$
这是因为 $D_i(1-R_i)=Y_i(1-Y_i)$，且 $\sum D_iR_i\ge D_-f$。由 Cauchy 得
$$
 |\bar r-r_0|\le Z_a/\sqrt{T_-},\qquad
 \operatorname{osc}(r_i)\le \min(r_+-r_-,Z_a\sqrt{2/D_-}) .
$$
仅在中心化的方差界 $\sum D_i(r_i-\bar r)^2$ 中，才把 $Z_a$ 与
$\sqrt{T_+}(r_+-r_-)/2$ 取小，所得值代替第 22.3 节的 $Z_0$。固定参考点的偏差界不可用这个较小值替代。

### 26.4 分别处理每一层

第 14 节的 $C_1$ 可取
$$
 \tfrac32|1-2y_0|+2M\sqrt{D_+}B_2+D_+ B_2^2 .
$$
这是将 $Y_i-y_0$ 的二范数直接控制为 $M$。第 17.4 节使用 $U_{\rm init}=M+\sqrt{D_+}B_2$。把中心段分十份，分别外包 $Y_i,D_i,r_i$，将 $r_i-\bar r$ 与刚求得的振幅界相交。空交集的坐标段不可能出现。其余按 $A_i=-S(r_i-\bar r)/V$，保留符号分别执行第 17.3 节的两次检验，尤其保留
$$
        \mathbb E b_i^2=V(1/T+A_i)^2+(\nu-V)A_i^2 .
$$
程序为[自适应区间](finite_bridge_tight.py)和[逐段重放](finite_bridge_tight_rows.py)。若第 23 节不足以排除过大的尾目标，还可对段内每个整数 $n$ 分别使用[一般几何](UNIVERSAL_GEOMETRY_ZH.md)第 18、19 节的加权占用与离差判据。验算器必须取得 exchange，不能把几何检验器的其他返回值当作单锚点结论。

## 27. 第五至第七批清单

依次在先前已证预算段的补集上增加新记录。段端点均为整数，右端为空表示从左端起对所有更大整数都成立。有界格数只统计本批右端有限的记录，闭合的无界尾另计。合并段数允许下降，多条旧记录之间的空隙补齐后会并为一段。维数大于 512 的先前记录仍在合并表内。

|批次|新记录|涉及维数|新增有界格|新增无界尾|合并后段数|合并后无界尾数|
|---|---:|---:|---:|---:|---:|---:|
|[固定数保留](finite_bridge_thin_1.csv)|10432|420|1342069|62|[4371](finite_bridge_thinned_1.csv)|878|
|[双接触](finite_bridge_twin_1.csv)|1867|417|290874|9|[3596](finite_bridge_twinned_1.csv)|887|
|[五个重点维数](finite_bridge_target_1.csv)|172|5|172|0|[3592](finite_bridge_targeted_1.csv)|887|
|[离差几何与双接触](finite_bridge_front_1.csv)|6|4|6|0|[3593](finite_bridge_fronted_1.csv)|887|

五个重点维数的合并表本身给出 $d=50,64,100,125,150$ 分别从 $n=21,23,30,35,39$ 起的连续尾。这些起点只表示目前已证的范围。另有独立几何清单时，必须按 $(d,n)$ 取并集，不能直接相加。

离差几何另补 $d=68,n=22$，$d=100,n=29$，$d=300,n=60,61$，$d=512,n=87,88$，后三行各自接到无界尾。分离参考点误差和中心化误差后，对较早清单重新做了重点格重放及双接触重放。新六格见重放及独立验算。

在本目录依次执行以下命令。保留 Python 的断言。各批合并由第 62 节统一核对。每条 check 都重算分支、几何及构造参数，检查与前表不相交和合并表一致。最后的[独立代入程序](finite_bridge_mixture_audit.py)从原始矩恢复混合权重，再验两个端点的异项矩和一部分稀疏律的原子。此项用于发现代数和实现错误，整段证明依据上文与有向舍入重放。

~~~text
python -B finite_bridge_thin.py check finite_bridge_thin_1.csv finite_bridge_thinned_1.csv
python -B finite_bridge_twin.py check finite_bridge_thinned_1.csv finite_bridge_twin_1.csv finite_bridge_twinned_1.csv
python -B finite_bridge_tight_rows.py check finite_bridge_twinned_1.csv finite_bridge_target_1.csv finite_bridge_targeted_1.csv
python -B finite_bridge_tight_rows.py check finite_bridge_targeted_1.csv finite_bridge_front_1.csv finite_bridge_fronted_1.csv
python -B finite_bridge_mixture_audit.py finite_bridge_thin_1.csv finite_bridge_twin_1.csv finite_bridge_target_1.csv finite_bridge_front_1.csv
~~~

## 28. 在固定总数的每一层消去公共偏移

第 26 节把全部层交给式 (24) 时，共同移动会同时放大 $|\chi_i|$ 与 $|\bar\chi|$，但式 (27) 中实际出现的是 $\chi_i-\bar\chi$。本节只改变取界方式，联合律仍由第 13 至 15 节构造。

### 28.1 已知层总数给出的偏差和迹

记 $P=\sum Y_i$。从第 26 节有 $|P-my_0|\le\sqrt m\,M$。第 13 节中的层总数 $N$ 是整数，且 $|\delta|=|N-P|\le3/2$。列出所有可能的 $N$，把每个 $N$ 对应的 $\delta$ 区间与 $[-3/2,3/2]$ 相交。程序只接受所有非空情形都满足 $1\le N\le m-1$ 的记录。区间还可分段检验，两段共用端点。由第 17.3 节有 $\zeta\in\delta[2/3,2]\cap[-1,1]$。

设
$$
 \mu=(N-\delta)/m,\qquad e_i=Y_i-\mu,\qquad
 M_c^2=M^2-m(\mu-y_0)^2,\qquad \sigma=(m-1)/m .
$$
则 $\sum e_i^2\le M_c^2,\ |e_i|\le\sqrt\sigma M_c$。后一式来自 $\sum e_i=0$。若新的坐标范围给出较小的 $r_+$，就用第 26.3 节的 $f(r_+)$ 更新 $M$，重复有限轮。其依据是只需处理 $R_\Sigma>f(\max_i r_i)$ 的情形。

在任一固定总数层上，只要
$$
        \Big(\sum (p_i-N/m)^2\Big)^{1/2}\le U ,
$$
就有 $|p_i-N/m|\le\sqrt\sigma U$ 和
$$
       s_0=\sum p_i(1-p_i)\ \ge\ N(1-N/m)-U^2.                     \tag{61}
$$
在第 15 节的二分中保持这个中心 $N/m$ 不动，按第 17.4 节更新 $U$。检验双方向判据时，固定总数与补数的较小者已知，故可用 $\min(N,m-N)$ 代替 $\lfloor m/2\rfloor$。

### 28.2 平移对角方程

记 $b=\delta/T,\ K_0=(\delta^2-V)/T^2$。取任意参考量 $D_0$ 及标量 $\eta$。令 $\psi_i=\chi_i-\eta$，则 (24) 的右端变成 $E_i=F_i-(1-q_i)\eta$。记
$$
 L_i=(1-2Y_i)\zeta-D_i[2(\delta\zeta-V)/T+(\zeta^2-\nu) A_i].
$$
直接展开得到
$$
 E_i=-2b e_i+L_i A_i-(D_i-D_0)K_0+
       (1-2\mu)b-D_0 K_0-(1-q_i)\eta .                           \tag{62}
$$
若 $\|E\|_D/\beta_*\le C$，由 (25)
$$
  \|\psi\|_D\le C,\quad |\bar\psi|\le C/\sqrt{T_-},\quad
  \max(|\psi_i|,|\psi_i-\bar\psi|)\le C/\sqrt{D_-}.
$$
最后一个界用 $\sum D_i(\psi_i-\bar\psi)^2\le\sum D_i\psi_i^2$。因此
$$
 \begin{aligned}
 T'&\ge T_-(1+\eta-C/\sqrt{T_-}),\\
 1+\chi_i&\in[1+\eta-C/\sqrt{D_-},\,1+\eta+C/\sqrt{D_-}],\\
 R_z&\le C/(a\sqrt{D_-T'}),\qquad Z_2\le C/\sqrt{aT'} ,
 \end{aligned}                                                     \tag{63}
$$
其中 $a$ 是 $1+\chi_i$ 的正下界。每次都检验所需下界为正。对于 $w'$ 向量使用第 17.3 节的 $W/a,O/a$，因为每个坐标除以 $1+\chi_i$，而初始的零和保证极差跨过零。$\eta$ 可随未知的 $P$ 以及层总数而变。取界时引入这一辅助标量不会改变 (24) 的真实解或 (28) 的期望。

**第一种界。** 取 $D_0=\mu(1-\mu)/(1-R_*)$ 和
$\eta=[(1-2\mu)b-D_0K_0]/\sigma$。设 $G_i=R_*-R_i\ge0$，则
$$
  (1-R_*)(D_i-D_0)=(1-Y_i-\mu)e_i-D_iG_i
                  =(1-Y_i-\mu)e_i-D_0G_i-(D_i-D_0)G_i .
$$
由第二个等式和 $\sum G_i\le mR_*-f$ 得
$$
 \|D-D_0\mathbf1\|_2\le
 J=\frac{\max_i|1-Y_i-\mu| M_c+D_0(mR_*-f+\varepsilon)}{1-R_*}.
$$
常数取 $D_0$ 的正上包，程序中 $\mu\in(0,1)$。由 (62) 中最后三项消去常数，及 $\|q-\mathbf1/m\|_D\le\sqrt{D_+}J/T_-$，可用
$$
 \begin{aligned}
 U&= M_c+|b|J+|\zeta|\sqrt{D_+} A_2,\\
 \|E\|_D&\le 2|b|\sqrt{D_+}M_c+\max_i|L_i|A_2+
      \sqrt{D_+}J(|K_0|+|\eta|/T_-).
 \end{aligned}
$$
这里 $A_2\ge\|A\|_D$，$U$ 的不等式对 $p=Y+bD+\zeta(D_iA_i)_i$ 作正交中心化。实现见[按层中心化](finite_bridge_center.py)。

### 28.3 割线界

把中心段上的 $D,r$ 视作 $Y$ 的函数，合法性来自第 22.2 节的 $Y'>0$。令
$$
 D_0=D(\mu),\quad
 \eta=\frac{(1-2\mu)b-D_0K_0}{1-D_0/T},\quad
 D_i-D_0=d_i e_i,\qquad -\frac S V[r_i-r(\mu)]=k_i e_i .
$$
若 $e_i=0$，用导数定义这两个斜率。将中心段分为 32 个闭区间，以第 22.2 节的多项式比外包 $Y,D,r,\mathrm dD/\mathrm dY,\mathrm dr/\mathrm dY$。对任一割线，写作从 $t=0$ 到 1 的导数积分，自变量为 $\mu+t e_i$。把积分均分为六份，第 $j$ 份约束
$|Y-\mu|\le j\sqrt\sigma M_c/6$，只用与其有交的闭区间取导数界。六个区间的算术平均给出割线界。记两个割线的绝对值上界为 $d_*,r_*$，后者指 $r$ 的割线本身，不含 $-S/V$。

令 $k$ 是全体 $k_i$ 的一个公共近似，$\rho\ge\max|k_i-k|$。加权去均值算子记作 $\mathcal P_D$。因 $A=\mathcal P_D(k_i e_i)_i$，有正交分解
$$
   A-ke=\mathcal P_D((k_i-k)e_i)_i-k\bar e_D\mathbf1,\qquad
   \bar e_D=T^{-1}\sum(D_i-D_0)e_i .
$$
用 $|\bar e_D|\le d_*M_c^2/T$，得
$$
       \|A-ke\|_D\le J_A=M_c\sqrt{D_+\rho^2+(k d_*M_c)^2/T_-} .
$$
现在 (62) 化为 $E_i=[-2b+d_i(\eta/T-K_0)+kL_i]e_i+L_i(A_i-ke_i)$。逐项保留符号，可取
$$
 \begin{aligned}
 U&=\max_i|1+b d_i+\zeta D_i k|M_c+|\zeta|\sqrt{D_+}J_A,\\
 \|E\|_D&\le
    \max_i|-2b+d_i(\eta/T-K_0)+kL_i|\sqrt{D_+}M_c+\max_i|L_i|J_A .
 \end{aligned}                                                     \tag{64}
$$
另外有 $\sum D_i(r_i-\bar r)^2\le D_+r_*^2 M_c^2$ 和 $\operatorname{osc}r\le\sqrt2 r_* M_c$。还可列出两个不同标签的区间组合。若它们各自的 $(Y-y_0)^2$ 下界之和大于 $M^2$，则不可能同时出现。其余组合上取 $|r_i-r_j|$ 的最大外包来限制极差。这一步包含两标签落入同一区间的情形。实现见[割线检验](finite_bridge_gradient.py)。

### 28.4 固定总数下的统一更新

在第 15 节的 (30) 中，另记 $D_{\min}>0$ 为当前所有 $D_i$ 的下界，$\overline D$ 为上界。由 $z_i^2\le D_i Z_2^2$ 得
$$
     D_i\ge p_i(1-p_i)/(1+Z_2^2),\qquad
     \sum D_i\ge (s_0-\overline D Z_2^2)/\sigma .
$$
第二式用 $\sum D_i^2\ge(\sum D_i)^2/m$ 后对 (30) 取迹。将这两个界与现有的下界取大，再按第 17.4 节缩小 $\overline D$。有
$$
  R_z\le Z_2/\sqrt{D_{\min}},\qquad
  \operatorname{osc}(z_i/D_i)\le \sqrt{2/D_{\min}}\,Z_2 .
$$
故 (31) 中的 $2R_z$ 可以与后一界取小。二分时除原更新外，用 $D_{\min}(1-e_0)$ 更新 $D_{\min}$，每个子层按 (61) 重算迹。只接受有限次直接检验通过的记录。

## 29. 六条小维数无界尾

在第 27 节最后一张表的补集上，[六条尾部记录](finite_bridge_tail_1.csv)分别从下表的预算起对所有更大整数成立。这里 $n$ 的起点只是这份清单给出的充分界，继续压低时可逐段并入。

|$d$|35|36|37|44|45|46|
|---|---:|---:|---:|---:|---:|---:|
|$n$ 起点|39424|11392|2524|6912|10496|5568|
|$h$|5|6|6|6|6|7|
|$H$|5|5|5|6|6|6|
|$m$|11|11|11|12|13|13|

[合并表](finite_bridge_tailed_1.csv)共 3599 段、893 条无界尾。逐段重放及直接代入见区间日志和独立矩检查，后者包括 $1/n=0$ 的闭端点。检查命令如下。

~~~text
python -B finite_bridge_tight_rows.py check finite_bridge_fronted_1.csv finite_bridge_tail_1.csv finite_bridge_tailed_1.csv --gradient
python -B finite_bridge_mixture_audit.py finite_bridge_tail_1.csv
~~~

## 30. 接通有限段与无界段

对 $d=35,36$，用第 28.3 节在先前有限段和无界段之间补入 [285 段](finite_bridge_gap_1.csv)，共 50571 格。由此得到的[合并表](finite_bridge_gapped_1.csv)中，$d=35$ 已证 $20\le n\le48,\ 77\le n\le125,\ n\ge205$，$d=36$ 已证 $n\ge20$。见整段重放和独立代入。

另在第 27 节五个重点维数之后的表上，针对 $47\le d\le180$ 新增 [917 段](finite_bridge_tight_1.csv)，共 32419 个有界格、六个此前未证的无界尾。这份清单采用第 26 节和第 28 节的充分条件逐个尝试，至少有一个重放成功才予接受。单独使用第 26 节不足以重放其中的 $d=52,58\le n\le59$。合并采用第二次逐段重放和独立代入。独立代入在 $x_1$ 先检验 $\lvert q-W\rvert$ 的舍入误差再代回精确等式 $q=W$。数值抽检不影响区间证明。

上述两张合并表按集合取并，得到[完整预算段清单](finite_bridge_complete_1.csv)。其中 $29\le d\le512$ 的每一维都有至少一条无界尾。结合[一般几何](UNIVERSAL_GEOMETRY_ZH.md)的加强条件，另有 [两个单格](finite_bridge_min_1.csv) 接通 $d=300,n\ge59$ 和 $d=512,n\ge86$。其[合并清单](finite_bridge_complete_2.csv)为 3525 段和 899 条无界尾，见重放及独立矩检查。其中 $d>512$ 保留的既有记录也计入总数。

~~~text
python -B finite_bridge_tight_rows.py check finite_bridge_tailed_1.csv finite_bridge_gap_1.csv finite_bridge_gapped_1.csv --gradient
python -B finite_bridge_tight_rows.py check finite_bridge_targeted_1.csv finite_bridge_tight_1.csv finite_bridge_tightened_1.csv --basic --blend
python -B finite_bridge_tight_rows.py check finite_bridge_complete_1.csv finite_bridge_min_1.csv finite_bridge_complete_2.csv --minimum
python -B finite_bridge_mixture_audit.py finite_bridge_gap_1.csv finite_bridge_tight_1.csv finite_bridge_min_1.csv
~~~

## 31. 同时覆盖一整段预算的几何检验

给定 $d$ 和预算下端 $n_0$，在当前段给出真实值 $B$ 的公共下界 $b$，且 $bd\ge d+1-n_0,\ 2b>1+b/n_0,\ bn_0>1$。对第 19 节的水位法只用固定的 $b$。本节证明一次下端检验如何控制区间内其余预算，不需要将中间的每个点转成几何单格。

### 31.1 水位部分

记 $\eta=1-b$，$\theta_n=\eta/(1-b/n)$ 随 $n$ 不增。第 19.1 节的
$$
        w_n=\frac{\theta_n}{1+\sqrt{(1-2\theta_n)(1-d\theta_n/n)}}
$$
也随 $n$ 不增。于是 $\tau_0$ 取 $2w_{n_0}(1-w_{n_0})$ 的上包即可。检验 $\tau_0<1/2$，用 $\sigma_0=(\tau_0-\eta)/(1-2\tau_0)$ 检查 (39)，其中 $\beta\le b/n_0$。这是因为实际水位满足 $\sigma=((1-b/n)\tau-\eta)/(1-2\tau)\le\sigma_0$。

设保留的 $m$ 个坐标都 $\le M$，总量至少为 $\alpha n$，其中 $M\ge\tau_0,\ 0\le\alpha\le1$。若 $\alpha n>mM$，这类目标不存在。其余情形在第 19.3 节的均值参数 $0\le t\le\theta_n$ 上有
$$
 g_n(t)=\frac{1-b-(1-b/n)t}{1-2t},\qquad
 n\sigma\ \le\
 \begin{cases}
 \dfrac{(mM-\alpha n)t g_n(t)}
       {M-(1-\alpha)t-mMt/n},&t\le\alpha n/m,\\[5pt]
 \dfrac{mt g_n(t)}{1-mt/n},&t\ge\alpha n/m .
 \end{cases}                                                       \tag{65}
$$
在有效域两项分别随 $n$ 不增，因为 $g_n(t)$ 不增、分母不减，第一项分子中的 $mM-\alpha n$ 也不增。若两段的切换点越过 $t$，就在 $t=\alpha n/m$ 处比较，两式相等。式 (65) 仅在相应的分母为正时使用，端点可按第 19.3 节的交叉乘法检验。于是 $\sigma$ 和 $n\sigma g_n(t)$ 都可用 $n_0$ 的同式控制。因 $J_n=1-(2bn-1)^{-2}$ 不减，(40) 的充分条件只需在 $n_0$ 检验。以上并未对最优的真实水位作单调性假设。

### 31.2 极值交换部分

先对全部标签 $\le1/(2b)$ 的情形用 $(m,M,\alpha)=(d+1,1/(2b),1)$。其余由 (33) 可取唯一锚点，记最大目标为 $A$。若 $A\le n/4$，对尾部取 $(d,1/(2b),3/4)$。若 $n/4\le A\le qn$，取
$$
   (m,M,\alpha)=\big(d,\max\{\tau_0,(4b-4/n_0)^{-1}\},1-q\big).
$$
这里 $1/2\le q<1$，程序另验 $M<1/2$。以上两次保留尾部时，锚点都大于 $1/(2b)>\tau_0$，因此所有低坐标都被保留。

最后 $A\ge qn$。取 $a=qn_0\ge2$。则 $1/(A+z)-1/n\le1/a-1/n_0$，而第 23 节中 $L$ 的下界和右侧第二因子可直接把 $A$ 换成 $a$。在 $0<z<1/2$ 时只需
$$
 L=2z-(2-1/b)z^2+1-1/b-\frac{2z}{a+z}>0,\qquad
 L^2>(1/a-1/n_0)\left(\frac1b-\frac{4az}{a+z}\right).               \tag{66}
$$
第二因子若为负则由 (33) 已不可能有超过 $z$ 的尾目标，否则直接用 (50)。选 $q$ 只用有理数试探，任何一组全部通过即可。该判据与第 23 节完整预算段的判据并用。

### 31.3 避免稀疏子律的相消

延用第 25 节的 $m=H+1,\ j=H-1,\ d_1=(1+g)/(2m)$，$W=wL_0+w_1M$。由 (54) 有 $\epsilon=jH(H-a)^2$。验 $q+W\ge f_0$ 时用 $q+W=1-L_1+2W$，乘 $G$ 后最低三项系数依次是
$$
  d_1^2+(2w-f_0)g,\qquad
  -2d_1(1-d_1)+2g w_1+(2w-f_0)(g-1),\qquad
  (1-d_1)^2+2(gw_1-w) .
$$
在 (56) 中写 $e=1+\eta_+$，$b_1=1/H-ew$，则乘 $G$ 后等价于
$$
    (\lambda-1)[d_1-(1-d_1)u]^2+
    g b_1+[(g-1)b_1-egw_1]u+e(w-gw_1)u^2\ge0 .
$$
两处都只改变多项式的计算顺序。第二份候选律使用第 22 节原始的三层估计，仍逐一检验有可能成为 $\lfloor mY\rfloor$ 的整数，主接触和次接触按第 25.3 节。

### 31.4 两个预算范围的衔接

[整段程序](finite_bridge_large.py)枚举每一维的预算段，检验时由端点的有向舍入根区间重算分支的全部充分条件。搜寻时只用浮点数提出 $h$ 的候选。起点 $n_0$ 逐一验 $(n_0-1)^3<8d^2\le n_0^3$。重放要求逐段无空隙，每行最末的右端必须为空。若某段退化为单格，还允许改用第 23 节的单格判据重算。

[下端补段程序](finite_bridge_lower.py)从 $125(n_1-1)^3<343d^2\le125 n_1^3$ 的整数 $n_1$ 开始，至 $n_0-1$ 为止。该程序对同一段上所有候选律只验一个公共参数区间，几何部分按每个整数预算使用第 18 至 23 节的判据，始终用该段公共的 $X$ 外包和公共的 $z$。只有实际通过的记录才进入合并表。

## 32. 以算术均值处的回归值为参考

继续使用第 28 节的记号。$D_0=D(\mu)$，$\mathcal J=d_*M_c$，且 $q_i=D_i/T$。令
$$
 A_0=-\frac S V[r(\mu)-\bar r],\qquad A_i=A_0+k_i e_i.
$$
由 $\sum D_i A_i=0$ 及第 28.3 节对 $k_i-k$ 的估计，
$$
 |A_0|\le M_c\left(\rho\sqrt{D_+/T_-}+\frac{|k|\mathcal J}{T_-}\right).
$$
又因 $\sum e_i=0$，从各 $d_i$ 中减去斜率上下界的中点，得
$$
 |T-mD_0|\le\tfrac12\operatorname{osc}(d_i)\sqrt m\,M_c.
$$
此处以及下文的极差均可用公共包围区间的长度代替。

记
$$
 \begin{aligned}
 b_0&=\delta/T+\zeta A_0,\\
 K(A)&=(\delta^2-V)/T^2+2(\delta\zeta-V)A/T+(\zeta^2-\nu)A^2,\\
 \eta&=[(1-2\mu)b_0-D_0K(A_0)]/(1-D_0/T).
 \end{aligned}
$$
对每个坐标，在原区间内保留 $Y_i$ 的所在小段。给定这个小段后，分别在从 $\mu$ 到 $Y_i$ 的割线上取五个等长子段，按第 28.3 节的积分论证用其中各段的导数界重新外包 $d_i,k_i$。于是
$$
 \begin{aligned}
 p_i-(\mu+D_0 b_0)&=U_i e_i,\qquad
 U_i=1+d_i b_0+\zeta D_i k_i,\\
 E_i&=J_i e_i,\\
 J_i&=-2b_0+d_i(\eta/T-K(A_0))\\
 &\quad+k_i\big[(1-2Y_i)\zeta-
 D_i(2(\delta\zeta-V)/T+(\zeta^2-\nu)(A_i+A_0))\big].
 \end{aligned}                                                       \tag{67}
$$
第二个等式由第 28.2 节中 $E_i=F_i-(1-q_i)\eta$ 直接作差，使用 $K(A_i)-K(A_0)$ 的因式分解。对 $p$ 去均值是正交投影，因此 (61) 中可取 $U=M_c\max_i|U_i|$，且
$$
        \|\psi\|_D\le C=M_c\max_i\sqrt{D_i}|J_i|/\beta_* .
$$
按 $q_i$ 加权平均式 (24) 的平移版本给出
$$
 (1-\sum q_i^2)\bar\psi=\sum q_i E_i+
                         2\sum q_i^2(\psi_i-\bar\psi).
$$
第一项的绝对值不超过 $\operatorname{osc}(D_i J_i)\sqrt m M_c/(2T)$，因为 $\sum e_i=0$。第二项中用
$\|q-\bar q\mathbf1\|_q\le\|q-\mathbf1/m\|_q\le\sqrt{D_+/T}\,\mathcal J/T$，
这里 $\bar q=\sum q_i^2$ 且 $\|v\|_q^2=\sum q_i v_i^2$。第二项的绝对值因而不超过 $2\sqrt{D_+/T}\,\mathcal J C/(T\sqrt T)$。分母可用 $1-D_+/T$ 作下界。对 $\bar\psi$ 的这个界可和第 28.2 节的界同时使用。

最后逐段求
$$
 1+\chi_i=1+\eta+\frac{J_i e_i-q_i\bar\psi}{1-2q_i},\qquad
 \chi_i-\bar\chi=\frac{J_i e_i-(1-q_i)\bar\psi}{1-2q_i}.
$$
把后一式绝对值除以本段 $1+\chi_i$ 的正下界以及 $\sqrt{T'}$ 的正下界即得半径界，其余按第 28.4 节。实现见[回归偏移](finite_bridge_offset.py)。

## 33. 小维数的衔接记录

[按层中心化](finite_bridge_center_1.csv)相对第 27 节最后一张合并表有 1222 段，涉及 18 个维数，包括 141416 个有界格和 4 条无界尾。它和第 30 节的清单有重叠，合并时先取集合并。随后用第 28.3 节再补 [262 格](finite_bridge_short_1.csv)，用第 32 节再补 [79 格](finite_bridge_offset_1.csv)，后一批恰为 $d=35,\ 126\le n\le204$。这些清单中使用的加强几何来自[一般几何证明](UNIVERSAL_GEOMETRY_ZH.md)与[最小目标回代程序](universal_geom_min_guard.py)。[合并结果](finite_bridge_complete_5.csv)中 $29\le d\le49$ 各行均包含 $n\ge20$，其中 $d=35$ 包含 $n\ge17$。

|批次|区间重放|原始矩代入|
|---|---|---|
|中心化|通过|1706 个端点|
|割线|通过|262 个端点|
|回归偏移|通过|79 个端点|

~~~text
python -B finite_bridge_tight_rows.py check finite_bridge_fronted_1.csv finite_bridge_center_1.csv finite_bridge_centered_1.csv --center --basic
python -B finite_bridge_tight_rows.py check finite_bridge_complete_3.csv finite_bridge_short_1.csv finite_bridge_complete_4.csv --minimum --gradient
python -B finite_bridge_tight_rows.py check finite_bridge_complete_4.csv finite_bridge_offset_1.csv finite_bridge_complete_5.csv --minimum --offset
python -B finite_bridge_mixture_audit.py finite_bridge_center_1.csv finite_bridge_short_1.csv finite_bridge_offset_1.csv
~~~

## 34. 维数 513 至 999 的统一起点

对每个整数 $513\le d\le999$，下界分支在全部
$$
                    n\ge\left\lceil \frac75 d^{2/3}\right\rceil
$$
上是精确的。证明分三批。第 31 节的[上段清单](finite_bridge_large_1.csv)共 7316 段，逐行从 $\lceil2d^{2/3}\rceil$ 接至无穷。其下的[有限补段](finite_bridge_lower_1.csv)共 6880 段，覆盖 24113 格，剩下 37 个单格。最后的[单格清单](finite_bridge_cut_1.csv)均取 $m=n-1$。其中 $d=583,n=98$ 时 $X=490$，切换点处按[双接触](finite_bridge_twin.py)的 secondary_contact 用有理数比较两个平方。三批取并后各行起点复查均满足上式。向上取整后 $n/d^{2/3}$ 可以超过 $7/5$。

|批次|区间重放|原始矩代入|
|---|---|---|
|无界上段|通过|14518 个端点|
|有限补段|重放及残格|12500 个端点|
|最后单格|通过|37 个端点|

~~~text
python -B finite_bridge_large.py check 513 999 finite_bridge_large_1.csv finite_bridge_large_bands_1.csv 2
python -B finite_bridge_lower.py check 513 999 finite_bridge_lower_1.csv finite_bridge_lower_bands_1.csv 2
python -B finite_bridge_tight_rows.py check finite_bridge_lower_bands_1.csv finite_bridge_cut_1.csv finite_bridge_cut_bands_1.csv --minimum
python -B finite_bridge_mixture_audit.py finite_bridge_large_1.csv finite_bridge_lower_1.csv finite_bridge_cut_1.csv
~~~

[第六张合并表](finite_bridge_complete_6.csv)共 1450 段，含 972 条无界尾，逐行覆盖 $29\le d\le999$ 的某个无界尾，另保留 $d=1000$ 的既有结果。第 34 节的统一起点只断言在本节所列的维数区间成立。

## 35. 以单坐标的谱约束寻找端点

在 remaining_v1.csv 的预算段中，去掉第六张合并表已覆盖的部分。[候选程序](finite_bridge_frontier.py)对每个 $(H,m)$ 先估算第 26 节外段单坐标检验允许的最大 $z$，把其附近的若干值向下取整到 $2^{-16}$ 的网格。取整只产生建议值，重放直接读取有理数 $z$ 并检验全部条件。采用第 26、28、32 节的任一判据通过即可。

|维数|检查预算|新增格|涉及维数|区间重放|原始矩代入|
|---|---:|---:|---:|---|---|
|32 至 100|248|[30](finite_bridge_frontier_1.csv)|26|通过|通过|
|101 至 512|2097|[941](finite_bridge_frontier_2.csv)|410|通过|通过|

这两批维数不相交，相对第六张表共补 971 格。[第八张合并表](finite_bridge_complete_8.csv)有 1552 段、972 条无界尾。与其他独立文件合并仍须按 $(d,n)$ 去重。

~~~text
python -B finite_bridge_tight_rows.py check finite_bridge_complete_6.csv finite_bridge_frontier_1.csv finite_bridge_complete_7.csv --minimum --all
python -B finite_bridge_tight_rows.py check finite_bridge_complete_6.csv finite_bridge_frontier_2.csv finite_bridge_augmented_2.csv --minimum --all
python -B finite_bridge_mixture_audit.py finite_bridge_frontier_1.csv finite_bridge_frontier_2.csv
~~~

## 36. 在两个最大计数的每个整数点上检验交换

### 36.1 归一化与其余标签

第 18 节的严格反例若存在，具有同一份满足矩方程与交换的计数律。下文只在 $B>b>n/(2n-1)$、$A\in[a,c]$、$a\ge2$、最大尾目标 $x\in[z,u]$、$0<z\le u<1/2$ 的情形使用。定义
$$
 q=1/B,\quad r_0=2-1/n,\quad r=r_0-q,\quad
 \langle H\rangle=\mathbb E H/B .
$$
$\langle 1\rangle=q$，且由 (33) 和独立抽样给出
$$
 q_-\le q\le q_+,\qquad q_-=\max\{1,4az/(a+z)\},\quad q_+=1/b .
$$
写 $r_-=r_0-q_+,\ r_+=r_0-q_-$。令 $k=K_i,\ l=K_0$ 分别为最大尾标签与锚点的计数，$m=n-k-l,\ I=\mathbf1_{k\ge1}$。其余 $D=d-1$ 个尾标签的目标为 $y_j\le x$，和为 $S=n-A-x$。用小写 $\epsilon=e_i/B$、$\epsilon_j=e_j/B$，记
$$
 E=\sum_j\epsilon_j,\qquad R=\sum_j R_j/B,\qquad
 F(y)=\frac{y^2}{1-2y}.
$$
于是 $\langle m\rangle=S+E$，$0\le\epsilon_j\le rF(y_j)$，且
$$
 R_j/B=r y_j^2-(1-2y_j)\epsilon_j .
$$
从[一般几何证明](UNIVERSAL_GEOMETRY_ZH.md)第 19、22 节，在水位构造尚未成功的目标盒上取得
$$
 T=n-A\le T_+,\quad
 \sum_{\rm tail}(y-T/d)^2\le V_*,\quad
 \sum_{\rm tail}F(y)\le Z,\quad
           \epsilon/r\ge e_- .
$$
这里含最大尾目标的和单独记作 $\sum_{\rm tail}$。$Z$ 使用 $A\sigma=(1-b')T-(2b'-1-b'/n)\sum_{\rm tail}F(y)$ 及 $\sigma$ 的下界，$b'$ 是水位检验中的合法系数，允许取 $\max(b,(d+1-n)/d)$。$e_-$ 取该文式 (44) 右侧除以其正分母后与零的较大值。设
$$
 U=Z-F(z),\quad S_+=T_+-z,\quad e_+=F(u).
$$
立即有 $\sum_j F(y_j)\le U$，$E\le rU$，$\epsilon+E\le rZ$ 和 $\epsilon\le re_+$。若 $U<0$ 或 $e_->\min(e_+,Z)$ 则矛盾。其余情形
$$
 L=\min\left\{uS_+,T_+^2/d+V_*-z^2,\frac{US_+}{S_++2U}\right\}
          \ \ge\ \sum_j y_j^2 .
$$
最后一项由权重 $y_j/S$ 对 $y/(1-2y)$ 用 Jensen 得到，$S=0$ 时直接取零或沿用前两界。

### 36.2 保留重复发生在哪个计数点

对每一个其余标签有
$$
 2I K_j\le 2\min(k,K_j)+K_j(K_j-1).
$$
求和并用 (33) 得
$$
           2\langle I m\rangle\le D\epsilon+E+R.                    \tag{68}
$$
左端保留 $k,l$ 的整数值。右端先有 $E+R\le 2xE+rL$。还有一族利用全部水位信息的界。对任意 $0\le\tau<1$，
$$
 E+R\le \tau E+rL_\tau,\qquad
 L_\tau=\min\left\{(1-\tau)U+\frac{D\tau^3}{27(1-\tau)},
                   (1-2v)^2 U+2v^2 S_+\right\},                   \tag{69}
$$
其中 $v\ge0$ 任取，只需 $4v-2v^2/u\le\tau$。

**证明。** 令 $f_j=\epsilon_j/r\in[0,F(y_j)]$。待上界的逐项表达式为 $y^2+(2y-\tau)f$，关于 $f$ 仿射。当 $f=F(y)$ 时其值为 $(1-\tau)F(y)$。当 $f=0$ 时
$$
 y^2-(1-\tau)F(y)=(\tau-2y)F(y)\le \frac{\tau^3}{27(1-\tau)}
$$
由 $0\le y\le\tau/2$ 上 $(\tau-2y)y^2$ 的最大值在 $y=\tau/3$ 得证，$y>\tau/2$ 时左侧非正。对于第二个界，直接有
$$
 (1-2v)^2 F(y)+2v^2y-y^2=\frac{2y(y-v)^2}{1-2y}\ge0 .
$$
当 $y>0$ 时，$(1-2v)^2 F(y)+2v^2 y\ge(1-\tau)F(y)$ 等价于 $\tau\ge4v-2v^2/y$，由 $y\le u$ 成立。零目标的每项均为零。逐项相加即得 (69)。

程序中取 $\tau=0,1/20,\ldots,14/20$。在 $U,S_+>0$ 时先取 $v=U/(S_++2U)$，当 $\tau<2u$ 再用 $u-\sqrt{u(u-\tau/2)}$ 的非负下界截断。每次都单独核对 $4v-2v^2/u\le\tau$。

### 36.3 有限个线性矩约束

将第 23 节的随机变量 $Q$ 再随机化为 $t\in\{-1,1\}$，使给定原计数的条件均值不变。以下各行给出原子函数 $P_j(k,l,t)$ 及右侧 $C_j$。前五行满足 $\langle P_j\rangle=C_j$，其余行满足 $\langle P_j\rangle\le C_j$。

|$P_j$|$C_j$|
|---|---|
|$(k-x)^2$|$x(1-x/n)$|
|$(l-A)^2$|$A(1-A/n)$|
|$(k-x)(l-A)$|$-Ax/n$|
|$tk$|$-x$|
|$tl$|$A$|
|$(2I-2x)m-Dk+L$|$-Dx-2xS+r_0L$|
|$n-l+Z$|$n-A+r_0Z$|
|$-k-e_-$|$-x-r_0e_-$|
|$-m$|$-S$|
|$k+e_+$|$x+r_0e_+$|
|$(1-2x)m+L$|$(1-2x)S+r_0L$|
|$m+U$|$S+r_0U$|
|$(2I-\tau)m-Dk+L_\tau$|$-Dx-\tau S+r_0L_\tau$|

第六行来自 (68)，第七至第十行是对 $\epsilon,E$ 的上下界。第十一行用 $\sum_j(1-2y_j)\epsilon_j\le r\sum_j y_j^2$，第十二行用 $E\le rU$。最后一行对每个 $\tau$ 使用 (68)、(69)。这里的常数项取期望时都要乘以 $q$。

取整数乘子 $\lambda$，前五项不限号，余下各项非正。定义
$$
 \mathcal D(A,x)=\lambda\cdot C-\langle\lambda\cdot P\rangle .
$$
任何可行律都必须满足 $\mathcal D\le0$。浮点线性规划只用于建议乘子，最终按下节对区间上的所有整数点验 $\mathcal D>0$。

### 36.4 用同一份律从盒角移动到真实参数

固定真实极值律及 $q$。把 $\mathcal D$ 中的 $L,Z,e_-,e_+,U,L_\tau$ 视作整个盒的常数。记
$$
 K=\langle k\rangle-qx,\qquad J=\langle l\rangle-qA,\qquad
 \Delta=x-z,\quad \Gamma=A-a.
$$
由前述不等式
$$
 \begin{aligned}
 -(q_+-1)u+r_-e_- &\le K\le -(q_--1)z+r_+e_+,\\
 (q_--1)(n-c)-r_+Z &\le J\le(q_+-1)(n-a)-r_-e_-,\\
             0&\le E\le r_+\min(U,Z-e_-).
 \end{aligned}
$$
从 $(a,z)$ 先移动 $A$ 再移动 $x$。逐行对 $C_j-\langle P_j\rangle$ 作差，得到 $\Delta B_j+\Gamma H_j$，两列依次为

|行|$B_j$|$H_j$|
|---|---|---|
|1|$1-(x+z)/n+2K+q\Delta$|$0$|
|2|$0$|$1-(A+a)/n+2J+q\Gamma$|
|3|$J-A/n$|$K+q\Delta-z/n$|
|4|$-1$|$0$|
|5|$0$|$1$|
|6|$-D+2z+2E$|$2z$|
|7|$0$|$-1$|
|8|$-1$|$0$|
|9|$1$|$1$|
|10|$1$|$0$|
|11|$2z-1+2E$|$-(1-2z)$|
|12|$-1$|$-1$|
|各 $\tau$|$-D+\tau$|$\tau$|

用表中每项独立的区间与乘子符号，得到 $\lambda\cdot B,\lambda\cdot H$ 的下界 $B_-,H_-$。令
$$
 \omega=\min(0,B_-)(u-z)+\min(0,H_-)(c-a).
$$
于是 $\mathcal D(A,x)\ge\mathcal D(a,z)+\omega$。只须在盒角检查
$$
 C_*=\lambda\cdot C(a,z)+\omega>0,\quad
 \lambda\cdot P(k,l,t;a,z)<b C_* \quad (k,l\ge0,\ k+l\le n,\ t=\pm1).
$$
相加后 $\langle\lambda\cdot P(a,z)\rangle<qb C_*\le C_*$，所需矛盾成立。程序在每个 $k,t$ 固定后，将 $b C_*-\lambda\cdot P$ 清分母化为关于 $l$ 的整系数二次式。验 $l=0,n-k$，若二次项为正且顶点在区间内部，再验最靠近顶点的两个整数。因此该检验覆盖整个计数三角形。程序见[整数对偶](finite_bridge_atomic.py)及[逐格重放](finite_bridge_atomic_rows.py)。

## 37. 与整数对偶配合的水位矩上界

在水位部分单独记 $b'=\max\{b,(d+1-n)/d\}$，$\eta=1-b'$，$\kappa=2b'-1-b'/n$，
$$
 g(y)=\eta-\frac{\kappa y}{1-2y},\qquad h(y)=y g(y),\qquad
 g_i=\max\{g(y_i),-\sigma\}.
$$
本节只在 $a\ge2,\ u<1/2$ 的盒上应用。低标签有 $g_i=g(y_i)$，锚点是高标签。沿用第 36 节的 $F(y)=y^2/(1-2y)$，另记水位能量
$$
       W=A\sigma^2+\sum_{\rm tail}y_i g_i^2.
$$
水位构造失败给出若干标量必要条件 $W+H\sigma^2+J\sigma+P>0$ 和 $\sigma>s_0$。其系数使用[一般几何证明](UNIVERSAL_GEOMETRY_ZH.md)第 19 至 22 节。设 $T=n-A$，$T_-\le T\le T_+$。记 $Z$ 为 $\sum_{\rm tail}F(y_i)$ 的上界。

### 37.1 只有锚点是高标签

可对任意 $t\in[0,1/2)$ 写
$$
 D_t(y)=h(t)+h'(t)(y-t)-h(y)=
 \frac{\kappa(y-t)^2}{(1-2t)^2(1-2y)}\ge0,\qquad
 y(g(y)-g(t))^2=(\eta-g(y))D_t(y).
$$
以 $K_*=\eta-g(u)$ 统一控制第二式的系数。由 $\sum h(y_i)=A\sigma$，逐项展开并求和得
$$
 W\le A\sigma^2+(2g(t)-K_*)A\sigma+
       (K_*h'(t)-g(t)^2)(n-A)+dK_*[h(t)-t h'(t)] .               \tag{70}
$$
在每个必要条件中代入 (70) 后，关于 $A$ 是仿射式。故它在 $A=a,c$ 中至少一个端点为正。两端点均给出关于 $\sigma$ 的开口向上二次式。若在当前下界 $s$ 处两个式子都非正，可把 $s$ 提高到它们右根的较小值的下包。各个必要条件给出的下界可同时使用。每次提高后
$$
 Z\le(\eta T_+-a s)/\kappa,\qquad
   \sum_{\rm tail}(y_i-T/d)^2\le
       \left(Z-\frac{T_-^2}{d-2T_-}\right)(1-2T_-/d)^2 .          \tag{71}
$$
第一式来自水位平衡，第二式在 $t=T/d$ 的恒等式中用 $1/(1-2y_i)\ge1$。若括号为负，则该盒不可能。取切点 $t$ 只需是合法有理数。程序尝试最多四次，用 $T$ 的中点 $\widehat T$ 和当前 $Z$ 产生建议值
$$
     \frac{u\widehat T-(1-2u)Z}{du-(1-2u)(\widehat T+2Z)} ,
$$
分母非正即结束，截到 $[0,\widehat T/d]$ 后在 $2^{-16}$ 网格上取整。这一建议来自尾目标只取 $u,t$ 时的两矩等式。(70) 自身对任意数量的不同目标成立。

### 37.2 在盒上允许第二个高标签

若 $g(u)+s_0\ge0$，只有锚点能是高标签。否则分两步处理。

先假设存在第二个高标签，则最大尾目标 $x$ 也是高标签。真实水位截点 $\tau$ 满足 $\theta\le\tau<x\le u$。若 $\theta\ge u$ 就已矛盾。否则删除锚点和这个最大尾标签后，仍保留所有低标签。对余下 $d-1$ 个标签使用第 19.3 节，取 $M=u,\ T_-^{\rm rem}=\max(0,n-c-u)$。这里直接使用 $\tau\le u$，即使预先得到的 $\tau_+$ 大于 $u$，第 19.2 节的证明仍然适用。若该检验通过，只余单高情形。此时 $\sigma\ge-g(x)\ge-g(z)$，可从 $\max\{s_0,-g(z)\}$ 开始第 37.1 节的更新。

若未排除多个高标签，仍有
$$
 \sum_{\rm tail}\min\{F(y_i),(\eta+\sigma)y_i/\kappa\}
              =(\eta T-A\sigma)/\kappa .
$$
因 $y_i\le u$，未截断矩与截断矩之比至多为
$$
       \rho=\max\left\{1,\frac{\kappa u}{(1-2u)(\eta+s_0)}\right\}.
$$
故 $Z$ 可取 $\rho(\eta T_+-a s_0)/\kappa$ 和 $T_+u/(1-2u)$ 的较小者。再用 (71) 的第二式，其证明只用未截断矩的上界。任何情形下还可用 $\sum(y_i-T/d)^2\le\max_{T_-\le T\le T_+}T(u-T/d)$。这些界返回第 36 节，允许在粗下界 $s_0$ 不足以保证单高时继续检验。程序见[联合水位与计数](finite_bridge_joint.py)。

## 38. 整数对偶在第 32 至 100 行的重放

相对[第八张合并表](finite_bridge_complete_8.csv)，有三批记录。前三列分别给出取样参数、整数乘子及相应的重放日志。乘子文件对每格先给出使用的中心化方法，其后各行依次给出 $a,c,z,u$ 及第 36.3 节各行对应的整数乘子。

|取样参数|乘子|重放|单格|参数矩形|整数原子检验次数|
|---|---|---|---:|---:|---:|
|[第 3 批](finite_bridge_atomic_rows_3.csv)|[整数表](finite_bridge_atomic_duals_3.csv)|通过|7|521|178938|
|[第 4 批](finite_bridge_atomic_rows_4.csv)|[整数表](finite_bridge_atomic_duals_4.csv)|通过|13|969|617100|
|[第 6 批](finite_bridge_atomic_rows_6.csv)|[整数表](finite_bridge_atomic_duals_6.csv)|通过|12|1475|570302|

第 6 批还使用第 37 节。第 4、6 批均涉及 $(95,26),(97,27)$，所以共补 **30 个不同预算**，均在 [remaining_v4.csv](remaining_v4.csv) 内。取并后得到[第九张合并表](finite_bridge_complete_9.csv)，共 1573 段、972 条无界尾。第 1、2 批是早期搜索的局部输出，不用于合表。

第 36.4 节的逐段重放直接读取整数，不需线性规划软件。重放从整个锚点范围开始，重新构造每个分割，要求用到的矩形和乘子表中的矩形集合相等。另做了两类复核。

第一类按第 27 节直接代入取样律的矩，见第 3 批、第 4 批和第 6 批。

第二类沿用水位和尾部边界，专门核对整数乘子及清分母的实现。[枚举程序](finite_bridge_atomic_audit.py)以原始矩表重建每个不等式。对 $K,J,E,q,A,x$ 的 64 个端点组合分别估计两列位移系数。对 $t=\pm1,\ I=0,1$ 分别以六个点插值出二元二次式，然后在 $k,l\ge0,\ k+l\le n$ 上按真实 $I$ 逐个代入。因而这一复核没有用关于 $l$ 的顶点化简。共检验 1366340 个原子，见第 3、4 批和第 6 批。

~~~text
python -B finite_bridge_atomic_rows.py check finite_bridge_complete_8.csv finite_bridge_atomic_rows_3.csv finite_bridge_atomic_duals_3.csv finite_bridge_atomic_bands_3.csv
python -B finite_bridge_atomic_rows.py check finite_bridge_complete_8.csv finite_bridge_atomic_rows_4.csv finite_bridge_atomic_duals_4.csv finite_bridge_atomic_bands_4.csv
python -B finite_bridge_atomic_rows.py check finite_bridge_complete_8.csv finite_bridge_atomic_rows_6.csv finite_bridge_atomic_duals_6.csv finite_bridge_atomic_bands_6.csv --joint
python -B finite_bridge_mixture_audit.py finite_bridge_atomic_rows_3.csv finite_bridge_atomic_rows_4.csv finite_bridge_atomic_rows_6.csv
python -B finite_bridge_atomic_audit.py finite_bridge_atomic_shapes_1.csv finite_bridge_atomic_duals_3.csv finite_bridge_atomic_duals_4.csv
python -B finite_bridge_atomic_audit.py finite_bridge_atomic_extra_1.csv finite_bridge_atomic_duals_6.csv --joint
~~~

## 39. 继续沿 101 至 728 行下移

先在 [remaining_v4.csv](remaining_v4.csv) 中取 $513\le d\le728$ 范围的 1285 个预算，用第 35 节的端点建议和原有的水位、取样构造复核。新增 [778 格](finite_bridge_frontier_3.csv)，涉及全部 216 行。见区间重放及778 个端点、2334 个异项矩代入。得到[第三批端点合并表](finite_bridge_fronted_3.csv)。

$101\le d\le512$ 另有 [17 个单格](finite_bridge_atomic_rows_5.csv)，均通过第 36、37 节。见[整数乘子](finite_bridge_atomic_duals_5.csv)、811 个矩形重放、独立矩代入和2480134 个整数原子枚举。这里的[试探输入](finite_bridge_atomic_viable_2.csv)只用于枚举复核时恢复分支号。

~~~text
python -B finite_bridge_tight_rows.py check finite_bridge_complete_9.csv finite_bridge_frontier_3.csv finite_bridge_fronted_3.csv --minimum --all
python -B finite_bridge_mixture_audit.py finite_bridge_frontier_3.csv
python -B finite_bridge_atomic_rows.py check finite_bridge_complete_8.csv finite_bridge_atomic_rows_5.csv finite_bridge_atomic_duals_5.csv finite_bridge_atomic_bands_5.csv --joint
python -B finite_bridge_mixture_audit.py finite_bridge_atomic_rows_5.csv
python -B finite_bridge_atomic_audit.py finite_bridge_atomic_viable_2.csv finite_bridge_atomic_duals_5.csv --joint
~~~

## 40. 两种候选大小分别采用负秩一律

沿用第 21 节的 $j=h-1,\ p,\ v=p+D_0,\ c=jH_0$。在 $d$ 个尾位置中均匀抽取 $M$ 个候选，$h<M\le\min(n,d)$。固定 $j<a<h$ 和参数 $V$，按 (45) 用 $M,a,V$ 代替 $m,a,V_1$ 得到 $Y,W$。若候选内可实现该二元律，则候选外取零后的放大一阶、异项矩等于
$$
 \begin{aligned}
 P&=aL+V M_x,\\
 U&=(2ja-jh)LL'+jV(LM_x'+M_x L')+C_M(a,V) M_xM_x',\\
 C_M(a,V)&=\frac{j(M-h)V^2}{M\mathcal D_M(a)},\qquad
 \mathcal D_M(a)=(1-1/M)a^2-2ja+jh .
 \end{aligned}                                                       \tag{72}
$$
这里 $M_x=1+u-L$ 是第 21 节的第二个特征函数。上式由均匀候选集的一、二阶包含概率及 (45) 直接展开。

取两个候选数 $m,r$。第一型的参数为有理数 $A,V$ 和 $C=C_m(A,V)$。选择实数 $t>0$，把第二型参数设为
$$
 a=p+t(p-A),\quad v_1=v+t(v-V),\quad c_1=c+t(c-C).
$$
为使 $c_1=C_r(a,v_1)$，只须解
$$
              \mathcal D_r(a)c_1-\frac{j(r-h)}r v_1^2=0 .          \tag{73}
$$
对每条记录在给定有理区间的左右端验严格异号，再用有向舍入二分包住一个根。无需根的唯一性。程序验证所取小区间内 $t>0,\ j<a<h,\ c_1>0$。以概率 $t/(1+t)$ 取第一型，否则取第二型，式 (72) 的三个参数按权重恰好平均为 $p,v,c$，从而恢复式 (43)。每一型中总接受数均不超过 $n$。

第 22、26、28 或 32 节的秩一判据逐型单独验证。只把主接触恒等式代入，其余整数层逐个检验，不省略次接触。几何部分使用同一个 $z$。搜索可以放宽候选数作数值诊断，正式重放在两型上都要求 $M\le n$。程序见[参数方程与曲线](finite_bridge_pair_rank.py)、[重放和原始矩代入](finite_bridge_pair_rank_rows.py)。直接代入另从分支的根式恢复 $X$、按二分法求 (73)，在五个目标上逐一验一阶矩及全部 25 个异项公式。整段目标的证明来自上述恒等式和区间检验。

第一批[八格](finite_bridge_pair_rank_rows_1.csv)只用最小目标水位加强。它们是 $(59,19),(60,19),(64,20),(69,21),(73,22),(78,23),(87,25),(92,26)$。见[几何类型](finite_bridge_pair_rank_duals_1.csv)、重放与 200 个矩代入。

第二批[十三格](finite_bridge_pair_rank_rows_2.csv)另用[整数对偶](finite_bridge_pair_rank_duals_2.csv)。其中 $n=13$ 覆盖第 33、34、35 行。见1007 个矩形重放及 325 个矩代入和259460 个原子枚举。

~~~text
python -B finite_bridge_pair_rank_rows.py check finite_bridge_fronted_3.csv finite_bridge_pair_rank_direct_1.csv finite_bridge_pair_rank_rows_1.csv finite_bridge_pair_rank_duals_1.csv finite_bridge_pair_rank_bands_1.csv
python -B finite_bridge_pair_rank_rows.py check finite_bridge_fronted_3.csv finite_bridge_pair_rank_joint_1.csv finite_bridge_pair_rank_rows_2.csv finite_bridge_pair_rank_duals_2.csv finite_bridge_pair_rank_bands_2.csv
python -B finite_bridge_atomic_audit.py finite_bridge_atomic_shapes_1.csv finite_bridge_pair_rank_duals_2.csv --joint
~~~

[第十一张合并表](finite_bridge_complete_11.csv)共 1592 段、972 条无界尾。按 [remaining_v4.csv](remaining_v4.csv) 的 2596 格逐项核对，第八张合并表与它没有交集，第十一张合并表覆盖其中 846 格。其他构造与本表的交集需要另行核对。

## 41. 整数对偶在大维数的五个补格

沿用第 36、37 节的方法，先得到[第 522、539、582 行](finite_bridge_atomic_rows_7.csv)的 $n=87,89,94$，再得到[第 655、720 行](finite_bridge_atomic_rows_8.csv)的 $n=102,109$。第一批有 53 个矩形、444436 个计数原子及原始矩代入。第二批有 58 个矩形、631782 个计数原子及原始矩代入。

~~~powershell
foreach ($i in 7,8) {
    python -B finite_bridge_atomic_rows.py check finite_bridge_fronted_3.csv "finite_bridge_atomic_rows_$i.csv" "finite_bridge_atomic_duals_$i.csv" "finite_bridge_atomic_bands_$i.csv" --joint
    python -B finite_bridge_mixture_audit.py "finite_bridge_atomic_rows_$i.csv"
    python -B finite_bridge_atomic_audit.py finite_bridge_atomic_viable_3.csv "finite_bridge_atomic_duals_$i.csv" --joint
}
~~~

[第十二张合并表](finite_bridge_complete_12.csv)仍是 1592 段、972 条无界尾，覆盖 [remaining_v4.csv](remaining_v4.csv) 中的 851 格。

## 42. 保持二阶包含概率的分组抽样

### 42.1 在选定的组内强制抽取若干个候选

在 $d$ 个尾标签中取 $m$ 个候选，$1<m<d$。指定一个含 $1\le k<d$ 个标签的组。组可以依赖于整个目标向量。在不改变任何一个标签及任何一对不同标签的包含概率的条件下，可以保证组内抽中数 $J$ 至少为
$$
                 L(k)=\left\lfloor\frac{mk-\max(m,k)}{d-1}\right\rfloor . \tag{74}
$$
如果 $k=d$ 则当然有 $J=m$，沿用式 (74) 作保守下界即可。

为证此点，先计算均匀不放回抽样下的组内抽中数均值与方差
$$
       \mu=\frac{mk}{d},\qquad v=\mu\left(1-\frac{k}{d}\right)\frac{d-m}{d-1}.
$$
取 $b=\min(k,m)$。当 $k\le m$ 时 $\mu-v/(b-\mu)=m(k-1)/(d-1)$，当 $k\ge m$ 时它等于 $k(m-1)/(d-1)$。这给出 (74) 中的最大值。令 $a=\max(0,m+k-d,L(k))$。原超几何律的支持和上式分别给出 $a\le\mu$ 和 $v\le(\mu-a)(b-\mu)$。原分布只取整数，故 $v\ge\{\mu\}(1-\{\mu\})$。保持均值固定，将支持在 $\lfloor\mu\rfloor,\lceil\mu\rceil$ 的律与支持在 $a,b$ 的律混合，可以得到恰好方差 $v$。若两个端点重合，使用确定律。

给定 $J$ 后，组内均匀取 $J$ 个，组外独立均匀取 $m-J$ 个。每个标签的包含概率由 $\mathbb E J$ 确定，每一对不同标签的包含概率由 $\mathbb E[J(J-1)]$、$\mathbb E[(m-J)(m-J-1)]$ 或 $\mathbb E[J(m-J)]$ 确定，故仍精确为 $m/d$ 和 $m(m-1)/(d(d-1))$。当组或补组只有一个标签时，省去不存在的同组标签对。

### 42.2 把一个外段条件转为整组条件

沿用第 25 节的混合。内段截止值为 $z_0$，第 22、26、28、32 节的适用条件原样验算。几何检验暂缓到下节。另取 $z_0<z<1/2$，在 $[0,z]$ 上重验稀疏子律。第二份候选律采用第 22 节的 $H,N=(1+u)C^2,\ R=N/H,\ r=CG/H$。取有理数 $R_*,C_0$，在整段上验证
$$
\begin{gathered}
 H>0,\qquad |W|\le\min(Y,1-Y),\qquad R\le R_*,\qquad C_0\ge1/2,\\
 4(C_0+R)(1-C_0-R)\ge r^2.                                    \tag{75}
\end{gathered}
$$
零目标直接删除，其他目标有 $0<Y<1$，否则 $W=0$ 与 $H>0$ 矛盾。若 $\delta=(m-1)R_*-C_0>0$，取 $2\le L<m$，令
$$
        R_L=R_*-\frac{\delta}{L-1},\qquad
        k_L=\min\{k:L(k)\ge L\}.                                 \tag{76}
$$
若至少 $k_L$ 个标签满足 $R\le R_L$，以这些标签为指定组，采用 (74)。对于任意一个抽中的标签 $i$，其余 $m-1$ 个中至少 $L-1$ 个来自该组，故
$$
    \sum_j R_j\le R_i+(m-L)R_*+(L-1)R_L
                = R_i+C_0\le\frac{1+\sqrt{1-r_i^2}}2 .
$$
对 $|r_i|$ 最大的标签应用[带符号的尖锐小系数判据](UNIVERSAL_GEOMETRY_ZH.md)即可。每个候选集内的边际和异项矩只依赖对应的目标，因而 (74) 保持的包含概率足以恢复全部所需矩。每次最多接受 $m\le n$ 个。只在内段沿用原整数层证明，在扩大后的区间直接验证 (75)。

### 42.3 反例的顺序统计量和水位矩

对每个 $z$ 取若干个递增的 $L$，以有向舍入多项式验证
$$
      R(y)\le R_L\quad(0\le y\le l_L\ \text{或}\ s_L\le y\le z).
$$
其中 $l_L$ 递增或持平，$s_L$ 递减。若最大尾目标不超过 $z$，而上述抽样均未成功，则每个阈值的两端合计最多有 $k_L-1$ 个标签。因此降序排列时，第 $k_L$ 位及以下均不大于 $s_L$，升序排列时，第 $k_L$ 位及以上均不小于 $l_L$。这些弱不等式包含了全部可能的反例。

对降序第 $i$ 位，按阈值表的正序读上界 $b_i$，按反序读下界 $a_i$。若最大尾目标至多 $u\le z$，再将每个上界和 $u$ 取小。令 $T=n-A$，与 $\sum a_i\le T\le\sum b_i$ 及水位区间相交，得到 $t_-\le T\le t_+$。若区间为空，或有 $a_i>b_i$，该区间不含反例。当某个 $z$ 的总量条件已排除整个锚点区间，交换检验的起点可以提高到该 $z$。

为上界 $\sum F(y_i)$ 及 $\sum y_i^2$，其中 $F(y)=y^2/(1-2y)$，从向量 $(a_i)$ 出发，按降序位置依次填满到 $b_i$，在总量达到 $t_+$ 时停止。每个前缀和均达到
$$
          \min\left(\sum_{i\le j}b_i,\ t_+-\sum_{i>j}a_i\right).
$$
由弱主序和两个函数的凸增性即得上界。下界只保留上界约束，把总量 $t_-$ 以 $y_i=\min(t,b_i)$ 均分，凸性保证最小。若这个下界超过水位给出的上界则排除，否则与既有上界取小。再用 $\sum y_i^2-t_-^2/d$ 和第 37 节的方差估计，代入原交换判据。实现见[多项式判据](finite_bridge_strata.py)、[顺序统计量](finite_bridge_strata_guard.py)和[精确重放](finite_bridge_strata_rows.py)。

初筛编号 1 至 4 的分组试算误把式 (74) 的最大值写成了最小值，已停用。它们没有参与任何合并表。正式重放从编号 5 开始，另对每个 $k_L$ 直接验证 $v\le(\mu-L)(b-\mu)$。

### 42.4 分组抽样的四批证书

[独立复核](finite_bridge_strata_audit.py)按整数阶乘矩直接检查每个 $1\le k\le d$ 的混合可行性和三种标签对的包含概率。在原始 $y$ 坐标上用普通 Bernstein 系数及 de Casteljau 剖分重验 (75)、(76)，与主检验的齐次变换分开。另把每格最大端点的顺序统计量展开到逐标签，重算前缀和、两种矩及下方水位；随机的 1000 次额外对照见第六批日志。这些对照用于审计实现，连续区间仍用本节的代数界证明。

| 维数 | 附加格 | 端点 | 阈值 | 全部组大小 | 重放 | 原始矩 | 独立复核 |
|---|---:|---:|---:|---:|---|---|---|
| 32–100 | [2](finite_bridge_strata_rows_5.csv) | 20 | 269 | 166 | 5 | 5 | 5 |
| 101–225 | [23](finite_bridge_strata_rows_6.csv) | 230 | 3081 | 4171 | 6 | 6 | 6 |
| 226–512 | [136](finite_bridge_strata_rows_7.csv) | 1360 | 18400 | 51456 | 7 | 7 | 7 |
| 513–728 | [128](finite_bridge_strata_rows_8.csv) | 1280 | 17419 | 79513 | 8 | 8 | 8 |

第 5 批的两格为 $(66,20),(100,27)$，另验[157 个对偶矩形](finite_bridge_strata_duals_5.csv)和全部 82684 个计数原子。其余三批不使用整数对偶。每批同号的 JSON 文件给出全部有理端点和阈值，例如[第六批](finite_bridge_strata_profiles_6.json)。不依赖原浮点搜索的重放命令为

~~~powershell
foreach ($i in 5,6,7,8) {
    python -B finite_bridge_strata_rows.py check finite_bridge_complete_12.csv $i
    python -B finite_bridge_mixture_audit.py "finite_bridge_strata_rows_$i.csv"
    python -B finite_bridge_strata_audit.py $i
}
python -B finite_bridge_strata_audit.py water
~~~

[第十三张表](finite_bridge_complete_13.csv)和[第十四张表](finite_bridge_complete_14.csv)各为 1592 段、972 条无界尾。与 [remaining_v4.csv](remaining_v4.csv) 逐格相交依次为 1138 和 1140 格。

## 43. 保持二阶包含概率，同时控制一串顺序统计量

### 43.1 递归抽样引理

把 $d$ 个标签按任意给定的顺序排列。存在一个取 $m$ 个标签的律，保持均匀抽样的一、二阶包含概率，且每次抽中的索引 $s_1<\cdots<s_m$ 都满足 $s_j\le i_j$。确定性上界 $i_j$ 由以下递推给出。

若 $m=1$ 则 $i_1=d$，若 $m=d$ 则 $i_j=j$。其他情形令
$$
   k=\max\left(1+\left\lceil\frac{d-1}{m}\right\rceil,
                     \left\lceil\frac{d-1}{m-1}\right\rceil\right).
$$
由 (74) 可知这是能强制至少抽中一个的最小组大小，且 $k\le d-m+1$，因为这个上限已能强制抽中一个。令 $i_1=k$，其余 $i_j$ 取子问题 $(d-k,m-1)$ 的相应上界加 $k$。

在前 $k$ 个标签上按第 42 节选出 $J\ge1$ 个标签。独立地在剩下 $d-k$ 个标签上按递归律抽 $m-1$ 个，然后从后者均匀删去 $J-1$ 个。给定 $J$ 时，每个剩余标签、每对剩余标签的包含概率与在后段均匀取 $m-J$ 个完全一致，因为两次的包含概率相乘后中间的 $m-1$ 消去。给定 $J$ 时前后两段独立，故第 42 节的全部矩计算仍然成立。先把前段一个标签和后段原来的 $m-1$ 个合并，按归纳假设得到 $s_j\le i_j$。每次用前段多取的标签替换后段删去的一个标签，只会让有序索引逐位减小。这证明递归断言，且对每个非增权重序列同时给出 $\sum_j D_{s_j}\ge\sum_jD_{i_j}$。

[显式分布枚举](finite_bridge_sequence_audit.py)在 $2\le m\le d\le13$ 的全部情形直接计算混合分布，逐坐标及标签对验包含概率，逐个支撑点验索引。合计 12774 个支撑点。

### 43.2 只在有外段标签时支付损失

沿用 $[0,z_0]$ 上的内段证明和 $[0,z]$ 上的稀疏律。给第二份候选律取有理参数 $0<t<z_0$、$\alpha,\beta>0$、$R_*$。在全区间重验 $H>0$ 和 $|W|\le\min(Y,1-Y)$，并以有向舍入多项式验证
$$
 D(y)=R_*-R(y)\ \ge\ 
       \alpha(t-y)_+^2+\beta(y-t)_+^2 \qquad (0\le y\le z).      \tag{77}
$$
设 $f(q)=(1+\sqrt{1-q^2})/2$。用 (75) 的最后一式分别验证
$$
 \begin{array}{ll}
 f(r(y))-R(y)\ge C_{\rm in}, & 0\le y\le z_0,\\
 D(y)\ge (m-1)R_*-C_{\rm in}, & z_0\le y\le z,\\
 f(r(y))-R(y)\ge C_u, & z_0\le y\le u,
 \end{array}                                                       \tag{78}
$$
其中 $C_{\rm in},C_u\ge1/2$，第三行对清单中每个 $z_0<u\le z$ 分别验证。第二行直接通分检验。

若抽中的标签全部属于内段，适用原构造。否则，对任意一个内段标签，可用一个抽中的外段标签在 (78) 第二行提供的损失偿付第一行所需的缺口。对任意抽中的外段标签 $i$，只需 $\sum_{j\ne i} D(y_j)\ge\delta=(m-1)R_*-C_u$。若 $\delta\le0$，整个区间已经覆盖。若 $\delta>0$，分别以两种顺序使用第 43.1 节。按目标升序记为 $y^\uparrow$，降序记为 $y^\downarrow$。对升序采用权重 $(t-y)_+^2$，外段标签在这个权重上为零。对降序采用权重 $(y-t)_+^2$，去掉最大的一个权重足以支付任意指定标签的删除。故所有仍未覆盖的向量同时满足
$$
   \sum_{j=1}^m(t-y^\uparrow_{i_j})_+^2<\delta/\alpha,\qquad
   \sum_{j=2}^m(y^\downarrow_{i_j}-t)_+^2<\delta/\beta.             \tag{79}
$$
两种排序可以选用不同抽样律，任一种成功都足以恢复所需矩。

### 43.3 反例的总量和方差上界

写 $i_{m+1}=d+1,\ g_j=i_{j+1}-i_j,\ a=i_1-1,\ b=i_2-1$。设最大尾目标属于 $[\ell,v]\subseteq[z_0,u]$。各段上的最大偏差由段首给出，(79) 和 Cauchy 不等式给出
$$
 (d-a)t-\sqrt{\frac{\delta}{\alpha}\sum_{j=1}^m g_j^2}+\ell-t
 \ \le T\le\
 bv+(d-b)t+\sqrt{\frac{\delta}{\beta}\sum_{j=2}^m g_j^2}.
$$
左端的 $\ell-t$ 来自最大尾目标的必有正偏差。再令
$$
   P_-=\frac{\delta}{\alpha}\max_{j\ge1}g_j,\qquad
   P_+=b(v-t)^2+\frac{\delta}{\beta}\max_{j\ge2}g_j.
$$
直接逐段求和可得 $\sum_i(y_i-t)^2\le at^2+P_-+P_+$，减去 $(T-dt)^2/d$ 即为方差界。另用恒等式
$$
 F(y)-F(t)-F'(t)(y-t)=\frac{(y-t)^2}{(1-2y)(1-2t)^2}
$$
得
$$
 \sum_i F(y_i)\le dF(t)+F'(t)(T-dt)+
       \frac{at^2+P_-/(1-2t)+P_+/(1-2v)}{(1-2t)^2}.
$$
因为在 $[0,t]$ 上 $(y-t)^2/(1-2y)$ 递减，最前面 $a$ 个低端标签的每个贡献不超过 $t^2$。其余界直接由 (79) 得出。把它们与第 37 节的上界取小，继续几何检验。实现见[递归判据](finite_bridge_sequence.py)和[有理数重放](finite_bridge_sequence_rows.py)。

### 43.4 逐格证书与计数

每格的有理参数和端点见同号的 JSON 文件，例如[第一批](finite_bridge_sequence_profiles_1.json)。[独立脚本](finite_bridge_sequence_audit.py)固定组的上端点后直接搜索满足二阶矩的最小组大小，并用原始坐标上的 Bernstein 系数重验 (77)、(78)。整数对偶逐点恢复后在所有整数计数上代入。

| 批号 | 格数 | 递归位置 | 端点 | 整数矩形 | 整数原子 | 重放 | 原始矩 | 独立复核 |
|---|---:|---:|---:|---:|---:|---|---|---|
| 1 | [15](finite_bridge_sequence_rows_1.csv) | 560 | 313 | 0 | 0 | 1 | 1 | 1 |
| 2 | [18](finite_bridge_sequence_rows_2.csv) | 1215 | 377 | 0 | 0 | 2 | 2 | 2 |
| 3 | [13](finite_bridge_sequence_rows_3.csv) | 1279 | 273 | 0 | 0 | 3 | 3 | 3 |
| 4 | 1 | 27 | 21 | 0 | 0 | 4 | 4 | 4 |
| 5 | [1](finite_bridge_sequence_rows_5.csv) | 24 | 21 | 43 | 27950 | 5 | 5 | 5 |
| 6 | [3](finite_bridge_sequence_rows_6.csv) | 90 | 62 | 217 | 212482 | 6 | 6 | 6 |

第 4 批的 $(100,27)$ 已由第 42 节证明，故不重复计入。第 5、6 批得到 $(85,24),(112,29),(117,30),(123,31)$。第一至三批合入[第十五张表](finite_bridge_complete_15.csv)，再合入第 5、6 批得到[第十六张表](finite_bridge_complete_16.csv)。总计新增 50 格。重放如下。

~~~powershell
python -B finite_bridge_sequence_audit.py small
foreach ($i in 1,2,3,4,5,6) {
    $previous = if ($i -le 4) {13} else {14}
    python -B finite_bridge_sequence_rows.py check "finite_bridge_complete_$previous.csv" $i
    python -B finite_bridge_mixture_audit.py "finite_bridge_sequence_rows_$i.csv"
    python -B finite_bridge_sequence_audit.py $i
}
~~~

### 43.5 递归法的另三批计数对偶

| 批号 | 格数 | 递归位置 | 端点 | 整数矩形 | 整数原子 | 重放 | 原始矩 | 独立复核 |
|---|---:|---:|---:|---:|---:|---|---|---|
| 7 | [11](finite_bridge_sequence_rows_7.csv) | 428 | 230 | 720 | 1077598 | 7 | 7 | 7 |
| 8 | [11](finite_bridge_sequence_rows_8.csv) | 692 | 230 | 246 | 1114782 | 8 | 8 | 8 |
| 9 | [4](finite_bridge_sequence_rows_9.csv) | 390 | 83 | 43 | 397104 | 9 | 9 | 9 |

第 10 批没有新增格。[第十七张合并表](finite_bridge_complete_17.csv)覆盖 [remaining_v4.csv](remaining_v4.csv) 中的 1216 格，余 1380 格。只计本文列出的构造，其他路线的交集需另算。

~~~powershell
foreach ($i in 7,8,9) {
    python -B finite_bridge_sequence_rows.py check finite_bridge_complete_16.csv $i
    python -B finite_bridge_mixture_audit.py "finite_bridge_sequence_rows_$i.csv"
    python -B finite_bridge_sequence_audit.py $i
}
~~~

## 44. 先抽取高目标组，再回归其余候选

这一节对第 25 节的第二份候选律重建联合分布。候选数仍然为 $m\le n$，在 $d$ 个尾标签上均匀抽取，无需依赖第 42、43 节的分组设计。给定候选集，要求的一阶和异项矩为 $Y_i$ 及 $Y_iY_j-W_iW_j$。将 $y_i>z_0$ 的候选称为高组，个数记为 $k$，其余称为低组，所有目标均不超过 $z$。

### 44.1 高组计数的三种范围

令 $D_i=Y_i(1-Y_i)+W_i^2,\ R_i=W_i^2/D_i,\ r_i=W_i/D_i$。用第 22 节的有向舍入多项式，在 $[0,z]$ 验证 $H>0,\ |W_i|\le\min(Y_i,1-Y_i),\ R_i\le R_*$，并在 $[z_0,z]$ 验证
$$
 W_i\ge0,\quad R_i\le Q<R_*,\quad r_i(1-Y_i)\le M,\quad
             r_iY_i\le P,\quad 1-Y_i\le q_* .                    \tag{80}
$$
目标为零时仍按连续值计算界，再删除确定为零的坐标。稀疏子律照常在 $[0,z]$ 全域重验。取整数 $1\le K<m$，要求 $KQ\le1/2$。

若 $k=0$，直接用原来 $[0,z_0]$ 上的内段证明。若 $k>K$，对任意指定候选，其余 $m-1$ 个中至少 $K$ 个在高组，故其余 $R_i$ 之和至多为
$$
    C=(m-1-K)R_*+KQ .
$$
在 $[0,z]$ 上逐项验 $C\ge1/2$ 和式 (75) 的最后一项，将 $C_0$ 换成 $C$ 即可。余下只须处理 $1\le k\le K$。

### 44.2 高组只需一维回归

记高组为 $J$，令 $L=\sum_{i\in J}R_i\le kQ\le1/2$。先用[尖锐小系数判据](UNIVERSAL_GEOMETRY_ZH.md)在高组生成所需边际和异项矩的二元向量 $B_J$。当 $k>2$ 且 $kq_*\le1$ 时使用一个更稀疏的显式分布。令 $q_i=1-Y_i$，恰有两个遗漏 $i,j$ 的概率为 $q_iq_j-W_iW_j$，恰有一个遗漏 $i$ 的概率为 $q_i$ 减去涉及它的所有双遗漏概率。最后以剩余质量取零个遗漏。式 (80) 和 $\sum q_i\le1$ 保证这三个层次的概率均非负，展开可得同样的矩。

定义随机变量
$$
    X=\frac{\sum_{i\in J} r_i (Y_i-B_i)}{1-L}.
$$
高组协方差为 $\operatorname{diag}(D_i)-W_J W_J^\mathsf T$，故
$$
 \mathbb E X=0,\qquad \mathbb E(XB_i)=-W_i,\qquad
 \mathbb E X^2=\frac L{1-L}\le \Gamma_k=\frac{kQ}{1-kQ}.            \tag{81}
$$
若使用稀疏高组，令 $s=2$，否则取 $s=k$。根据 (80)，每个出现的 $X$ 都在
$$
              -\frac{kM}{1-kQ}\le X\le\frac{sP}{1-kQ}.          \tag{82}
$$
这里用到高组中只有遗漏的标签会对 $X$ 作正贡献。

### 44.3 低组的回归系数与精确配平

把 (82) 分成闭区间，端点重合处可任选相邻区间。每段指定正有理数 $\beta$。要求给定任意 $X=x$ 时，低组可以实现边际 $Y'_i=Y_i+xW_i$ 和异项协方差 $-\beta W_iW_j$。这一步的验证见下节。

另对每个 $k$ 取有理参数 $a,b,c$，满足
$$
 c\ge0,\quad a\ge1+(1+c)\Gamma_k,\qquad
                      \beta(x)\ge a+bx-cx^2 .                    \tag{83}
$$
最后一式逐段检查端点和落在段内的顶点。于是 $\mathbb E\beta(X)\ge1+\mathbb E X^2$。令 $\lambda=(1+\mathbb E X^2)/\mathbb E\beta(X)\in(0,1]$。给定高组，以概率 $\lambda$ 采用所验证的低组律，其余概率用相同边际的独立低组律。因此实际条件协方差为 $-\lambda\beta(X)W_iW_j$。

低组的一阶矩由 (81) 得到。一个高组坐标和一个低组坐标的异项矩等于
$$
      \mathbb E[B_i(Y_j+XW_j)]=Y_iY_j-W_iW_j .
$$
两个低组坐标的异项矩为
$$
   Y_iY_j+(\mathbb E X^2-\lambda\mathbb E\beta(X))W_iW_j
   =Y_iY_j-W_iW_j.
$$
这样用一维变量 $X$ 即可恢复所有异项矩，没有要求高组标签可交换。

### 44.4 每个回归段只验两端

固定 $\beta$ 后，低组在单个回归端点采用第 22 节的曲线，把 $A$ 换为 $A+xC$、把 $C$ 换为 $\sqrt\beta C$。重验 $H>0$ 与 $|\sqrt\beta W_i|\le\min(Y'_i,1-Y'_i)$，再成立于 $[0,z_0]$ 的上包记为 $R_i'\le R_x$。取 $C_x=\max\{1/2,(m-k-1)R_x\}$，代入 (75) 的末式，即得该端点所有低组标签同时满足 $\sum R_i'\le f(|r_j'|)$。两端可以取不同的 $R_x$。

回归段内部，一阶界是仿射的，分母
$$
     D'_i(x)=(Y_i+xW_i)(1-Y_i-xW_i)+\beta W_i^2
$$
是正凹函数，恒零标签已删除。因此 $R'_i(x)=\beta W_i^2/D'_i(x)$ 和 $|r_i'(x)|=\sqrt\beta |W_i|/D'_i(x)$ 都是凸函数。$f$ 在 $[0,1]$ 上凹且递减，故 $\sum R'_i(x)-f(|r_j'(x)|)$ 是凸函数。每个端点的非正性可推出整段非正性，完成条件律验证。

实现见[单高组及端点检验](finite_bridge_condition.py)、[回归参数和闭区间检验](finite_bridge_regression.py)、[有理数据重放](finite_bridge_regression_rows.py)。[独立复核脚本](finite_bridge_regression_audit.py)按原始坐标重建 Bernstein 系数，对回归段的两个端点重新检验。另有显式稀疏回归的精确核对，共 300 组、1950 个标签、9400 个分支。初版随机对照生成器没有把样本限制在 $L<1/2$ 的区间，修正测试输入后得到此记录，未改动判据或正式清单。

### 44.5 首批 269 个补格

每格的两个端点不同。CSV 中的 cap 是低组截止值 $z_0$，实际用于最终几何检验的 $z$ 位于同号 JSON 的第一个有理参数。每批都通过全部回归端点复核，五批均未使用整数对偶。第 226 至 728 行已有通常内段而尚未覆盖的 247 个格子全部通过。

| 维数 | 新增格 | 高组大小总数 | 回归区间 | 参数 | 重放 | 原始矩 | 独立复核 |
|---|---:|---:|---:|---|---|---|---|
| 101–225 | [21](finite_bridge_regression_rows_1.csv) | 98 | 600 | [1](finite_bridge_regression_profiles_1.json) | 1 | 1 | 1 |
| 226–375 | [70](finite_bridge_regression_rows_2.csv) | 219 | 1581 | [2](finite_bridge_regression_profiles_2.json) | 2 | 2 | 2 |
| 376–512 | [65](finite_bridge_regression_rows_3.csv) | 121 | 567 | [3](finite_bridge_regression_profiles_3.json) | 3 | 3 | 3 |
| 513–728 | [112](finite_bridge_regression_rows_4.csv) | 160 | 660 | [4](finite_bridge_regression_profiles_4.json) | 4 | 4 | 4 |
| 32–100 | [1](finite_bridge_regression_rows_5.csv) | 5 | 35 | [5](finite_bridge_regression_profiles_5.json) | 5 | 5 | 5 |

在 [第十八张合并表](finite_bridge_complete_18.csv) 中，$(96,26),(101,27),(300,58),(512,85)$ 已经覆盖。相对[第十七张表](finite_bridge_complete_17.csv)，逐项核对无丢失，新增 269 格。按 [remaining_v4.csv](remaining_v4.csv) 的 2596 格计，其中已有 1485 格，余 1111 格。

~~~powershell
python -B finite_bridge_regression_audit.py algebra
foreach ($i in 1,2,3,4,5) {
    python -B finite_bridge_regression_rows.py check finite_bridge_complete_17.csv $i
    python -B finite_bridge_mixture_audit.py "finite_bridge_regression_rows_$i.csv"
    python -B finite_bridge_regression_audit.py $i
}
~~~

## 45. 把内段的中心区间一直验到右端点

当 (47) 在主接触附近失效后，若在右端始终不再成立，要求中心左右两边均能回到 (47) 会放弃一些内段证明。第 22 节的论证允许中心区间直接取 $[-w_-,r]$，其中 $r$ 是 $2z_0/(1-g)-1$ 的向上外包。此时只有 $[-1,-w_-]$ 一个外段，只需在此验 (47)、(48)。右侧的所有点都在中心区间内。

实现见[单侧中心区间](finite_bridge_closed.py)。它为策略加上 +closed 后缀。[区间判据](finite_bridge_thin.py)在这一分支强制中心右端点与原区间右端点相等，且 $0<w_-<1$，中心段的符号、曲率、整数方差和条件层检验原样保留。外包整数多项式仍在宽度 $\max(w_-,r)$ 的对称区间验证。原策略仍逐一检查左右两个外段。

单侧内段配合第 44 节，先在全部低组上验至 $z_0$，再用 (80) 至 (83) 覆盖至独立确定的 $z$。单独的 shape 清单只供选择参数，不构成预算格的证书。

### 45.1 单侧内段的整格证书

三份初筛清单覆盖原先缺少通常内段的 442 个目标，按维数分为 32 至 100、101 至 325、326 至 728。以下为只需基础交换检验的三个非空批次。第 6、10 批没有新增格。三批均以[第十八张表](finite_bridge_complete_18.csv)为参照，合并时在第 46 节之后加入。

| 维数 | 新增格 | 高组大小总数 | 回归区间 | 参数 | 重放 | 原始矩 | 独立复核 |
|---|---:|---:|---:|---|---|---|---|
| 226–325 | [16](finite_bridge_regression_rows_7.csv) | 107 | 1569 | [7](finite_bridge_regression_profiles_7.json) | 7 | 7 | 7 |
| 326–445 | [75](finite_bridge_regression_rows_8.csv) | 395 | 3694 | [8](finite_bridge_regression_profiles_8.json) | 8 | 8 | 8 |
| 446–728 | [83](finite_bridge_regression_rows_9.csv) | 242 | 1340 | [9](finite_bridge_regression_profiles_9.json) | 9 | 9 | 9 |

~~~powershell
foreach ($i in 7,8,9) {
    python -B finite_bridge_regression_rows.py check finite_bridge_complete_18.csv $i
    python -B finite_bridge_mixture_audit.py "finite_bridge_regression_rows_$i.csv"
    python -B finite_bridge_regression_audit.py $i
}
~~~

## 46. 在 $h=n$ 一侧直接混合两条仿射曲线

### 46.1 固定 $n$ 个候选后的矩

取 $2\le n<d$，令
$$
 b=\frac{d+1-n}{d},\qquad
 \alpha=1+\frac bn,\qquad
 \mu(y)=\frac{y(b-\alpha y)}{1-2y},\qquad
 \ell=\frac{d(n-1)}{n(d-1)}\alpha .
$$
用 $X=db=d+1-n$ 作为下界。所有证书另验 $2b>\alpha$。对 $n\ge2$，这一条件蕴含 $d>2n-1$，故 $1-\ell=(d+1-2n)/(n^2(d-1))>0$，且 $\ell>0$。对两个不同标签，所需异项矩有分解
$$
 y\mu(y')+y'\mu(y)-\alpha yy'
   =\frac{\mu(y)\mu(y')-(\alpha y-\mu(y))(\alpha y'-\mu(y'))}{\alpha}.
$$
从 $d$ 个尾标签中均匀无放回地取恰好 $n$ 个候选。定义
$$
 U(y)=\frac dn\mu(y),\qquad V(y)=\frac dn(\alpha y-\mu(y)).
$$
在候选集内所需边际为 $U$，所需异项矩为 $(UU'-VV')/\ell$。乘以候选的一阶包含概率 $n/d$ 或二阶包含概率 $n(n-1)/(d(d-1))$ 即得原矩。此处撇号表示另一标签的值。候选律最多接受 $n$ 个。

### 46.2 两分支的构造

取有理数 $|t|<1,\ |\rho|<1,\ f>0$。定义
$$
 c=\sqrt{1-\ell},\qquad s=\frac1{\sqrt{\ell(1-t^2)}},\qquad
 W=s(V-tcU),\qquad Z=\frac{s(cU-tV)}{\sqrt{1-\rho^2}}.
$$
先对整个候选集抽同一个随机变量 $\xi$。令 $\xi=f$ 的概率为 $1/(1+f^2)$，$\xi=-1/f$ 的概率为 $f^2/(1+f^2)$。则 $\mathbb E\xi=0,\ \mathbb E\xi^2=1$。每个分支使用边际与负秩一系数
$$
                Y=U+\xi Z,\qquad C=W+\rho\xi Z .                  \tag{84}
$$
若在每个分支能同时实现所有边际 $Y$ 和异项矩 $YY'-CC'$，那么平均后边际为 $U$，异项矩为
$$
 \begin{aligned}
  \mathbb E(YY'-CC')
   &=UU'+(1-\rho^2)ZZ'-WW' \\
   &=UU'+\frac{(1-\ell)UU'-VV'}{\ell}
     =\frac{UU'-VV'}{\ell}.
 \end{aligned}                                                     \tag{85}
$$
第二步由两乘积展开交叉项相消得到。这一恒等式既没有使用相邻整数接触，也没有要求两个分支的权重相等。

### 46.3 整段重放

在两条曲线上分别用第 42 节的 $R=C^2/[Y(1-Y)+C^2]$、$r=C/[Y(1-Y)+C^2]$，各取独立的 $R_*$。在共同区间 $[0,z]$ 按 (75) 验证 $H>0,\ |C|\le\min(Y,1-Y),\ R\le R_*$ 及
$$
    4(C_0+R)(1-C_0-R)\ge r^2,\qquad C_0=\max\{1/2,(n-1)R_*\}.
$$
这给出每一分支的尖锐小系数判据。零目标按极限检验并删除。最终以 $X=d+1-n$ 对所有超出 $z$ 的情形使用水位和交换证明。搜索时按 $h=n$ 选择目标格，核验只依赖合法下界 $X$、以上矩证书和整格几何证明。

[重放程序](finite_bridge_branch.py)把形如 $y(A+By)/(1-2y)$ 的函数改写到参考点 $1/4$，用参数 $a=A/2+B/8,\ \dot a=2a+B/8$ 储存。[独立复核](finite_bridge_branch_audit.py)在原始区间上重建普通 Bernstein 系数，另以 $v=\dot a/2-a,\ A=4(a/2-v),\ B=16v$ 逆代两条曲线，逐项恢复一阶的两个系数和异项矩的四个双线性系数。各残差的向外舍入区间均包含零且宽度小于 $2^{-120}$。精确相等本身来自 (84)、(85) 的代数恒等式，区间回代用于检查实现。若出现整数对偶，逐原子重验其全部整数计数。

### 46.4 合并与重放

首四批共 283 格，每格采用两条曲线，均未使用整数对偶。第 5 批没有新增格。参照表均为第十八张表。四批共 566 条曲线通过逐系数独立核验。

| 批号 | 维数 | 新增格 | 整格重放 |
|---|---|---:|---|
| 1 | 512 | [1](finite_bridge_branch_rows_1.csv) | 1 |
| 2 | 513–728 | [166](finite_bridge_branch_rows_2.csv) | 2 |
| 3 | 326–511 | [98](finite_bridge_branch_rows_3.csv) | 3 |
| 4 | 226–325 | [18](finite_bridge_branch_rows_4.csv) | 4 |

[第十九张表](finite_bridge_complete_19.csv)合入第 46 节，覆盖 [remaining_v4.csv](remaining_v4.csv) 中的 1768 格。[第二十张表](finite_bridge_complete_20.csv)再合入第 45.1 节，新增 174 格，覆盖 1942 格，余 654 格。分别有 1721、1613 个区间，均有 972 条无界尾。这里的余数仅针对本文件路线。与后续各路线汇总的 remaining_v7.csv 相交，第二十张表覆盖其中的 24 格。整段比较程序逐段验证旧表包含于新表，包含无穷远端，另核对新增部分全部属于第四版缺口清单。结果见第十九张表及第二十张表。

~~~powershell
foreach ($i in 1,2,3,4) {
    python -B finite_bridge_branch.py check finite_bridge_complete_18.csv $i
    python -B finite_bridge_branch_audit.py $i
}
~~~

### 46.5 中低维的整数对偶

在第 44、46 节中继续用第 36、37 节的几何证明处理尚未排除的矩形。第 44 节的两批参照第十八张表，第 46 节第 6 批参照第二十张表。三批共 12 格，合入第二十张表后得到[第二十一张表](finite_bridge_complete_21.csv)。相对 remaining_v8.csv 新增 $(71,21),(113,29),(118,30),(124,31),(130,32),(141,34),(166,38),(178,40),(204,44),(216,44),(217,46),(224,47)$。按 [remaining_v4.csv](remaining_v4.csv) 的 逐段比较，覆盖 1954 格。

| 方法与批号 | 新增格 | 回归区间 | 整数矩形 | 整数原子 | 重放 | 原始矩 | 独立复核 |
|---|---:|---:|---:|---:|---|---|---|
| 第 44 节第 11 批 | [10](finite_bridge_regression_rows_11.csv) | 665 | 525 | 820862 | 11 | 11 | 11 |
| 第 44 节第 12 批 | [1](finite_bridge_regression_rows_12.csv) | 58 | 127 | 64262 | 12 | 12 | 12 |
| 第 46 节第 6 批 | [1](finite_bridge_branch_rows_6.csv) | 0 | 37 | 76590 | 6 | 6 | 6 |

~~~powershell
foreach ($i in 11,12) {
    python -B finite_bridge_regression_rows.py check finite_bridge_complete_18.csv $i
    python -B finite_bridge_mixture_audit.py "finite_bridge_regression_rows_$i.csv"
    python -B finite_bridge_regression_audit.py $i
}
python -B finite_bridge_branch.py check finite_bridge_complete_20.csv 6
python -B finite_bridge_branch_audit.py 6
~~~

## 47. 正交变换与分支内的高组回归

式 (84) 中保持 $Y$ 不变。任取有理 $w$，令 $a=(1-w^2)/(1+w^2),\ s=2w/(1+w^2)$，把负秩系数替换为
$$
              C=(a+\xi s)W+\rho(\xi a-s)Z.                       \tag{86}
$$
$a^2+s^2=1$，且在 $L^2$ 中 $1,\xi$ 正交归一，故 $a+\xi s,\ \xi a-s$ 同样正交归一。于是 $\mathbb E CC'=WW'+\rho^2ZZ'$，(85) 仍成立。$w=0$ 时即为第 46 节。非零 $w$ 可调节两条曲线各自的约束余量。

在每条曲线上分别选用第 46.3 节的直接判据或第 44 节的高组回归。使用回归时令 $m=n$，对该分支的 $[0,z_0]$ 先验第 46.3 节的直接判据。随后在 $(z_0,z]$ 区分高组个数，逐数检验 (80) 至 (83)。两条曲线的群组阈值可以各自选取，因为在给定 $\xi$ 后单独生成每个分支的联合律。只有最终的尾目标上界 $z$ 必须一致。

[参数与重放](finite_bridge_turn_regression.py)在 $(215,44)$ 的[两分支](finite_bridge_turn_rows_1.jsonl)中对一条曲线使用全段判据，另一条曲线验 12 种高组计数和 94 个回归区间。几何重放有 16 个整数对偶矩形，原始坐标核验覆盖 33120 个整数原子。两分支的变换还经过原先证书回代。

### 47.1 第二十二张表

| 方法与批次 | 新增格 | 回归区间 | 整数矩形 | 整数原子 | 重放 | 独立复核 |
|---|---:|---:|---:|---:|---|---|
| 第 45 节第 14 批 | [2](finite_bridge_regression_rows_14.csv) | 316 | 67 | 175218 | 14 | 14 |
| 第 45 节第 15 批 | [3](finite_bridge_regression_rows_15.csv) | 491 | 62 | 201692 | 15 | 15 |
| 第 46 节第 7 批 | [4](finite_bridge_branch_rows_7.csv) | 0 | 147 | 381678 | 7 | 7 |
| 第 47 节第 1 批 | [1](finite_bridge_turn_rows_1.jsonl) | 94 | 16 | 33120 | 1 | 1 |

[第二十二张表](finite_bridge_complete_22.csv)共 1619 段和 972 条无界尾，新增 10 格。相对 [remaining_v4.csv](remaining_v4.csv)，正式逐段比较为 1964 格。remaining_v9.csv 中尚未包含这些结果的有 $(229,46),(238,49),(242,48),(259,52),(269,52),(273,54)$ 六格。其余格子与别的路线有重合。两份双接触混合律的独立代入见第 14 批和第 15 批。

~~~powershell
foreach ($i in 14,15) {
    python -B finite_bridge_regression_rows.py check finite_bridge_complete_21.csv $i
    python -B finite_bridge_mixture_audit.py "finite_bridge_regression_rows_$i.csv"
    python -B finite_bridge_regression_audit.py $i
}
python -B finite_bridge_branch.py check finite_bridge_complete_21.csv 7
python -B finite_bridge_branch_audit.py 7
python -B finite_bridge_turn_regression.py check finite_bridge_complete_21.csv 1
python -B finite_bridge_turn_regression.py audit finite_bridge_complete_21.csv 1
~~~

## 48. 把所有较高目标化为一个公共参数

本节允许先选 $M>n$ 个候选。候选中若没有特殊标签，沿用旧内段证明。若有 $k\ge1$ 个特殊标签，先确定其中恰好取 $j$ 个，再从其余 $M-k$ 个标签中抽取不超过 $n-j$ 个。这两种构造在每个候选集上满足同一套矩方程。最终计数仍然不超过 $n$。

### 48.1 切线上的一个额外点

记 $b=X/d,\ \alpha=1+b/n,\ \kappa=2b-\alpha$，取相邻分支的合法 $X$。写 $F(y)=y^2/(1-2y),\ \mu(y)=by+\kappa F(y)$，给每个尾标签赋予一对参数 $v(y)=(y,\mu(y))$。所需一阶矩是第二分量，异项矩是双线性形式
$$
       P((x,a),(y,c))=xc+ya-\alpha xy.
$$
在旧内段 $[0,t]$ 之外再取一个端点 $t<z<1/2$，要求
$$
 L=1-\frac{(z-t)^2}{t^2(1-2z)}>0,\qquad
 \lambda=1/L,\qquad v_*=\lambda v(z).
$$
对 $t<y\le z$ 定义
$$
 b_*(y)=\frac{y(y-t)(1-2z)}{\lambda z(z-t)(1-2y)},\qquad
 a_*(y)=\frac{y-\lambda z b_*(y)}t,\qquad
 c_*(y)=\frac{(y-t)^2}{t^2(1-2y)}.                               \tag{87}
$$
三者非负。特别地 $(y-t)/(1-2y)$ 随 $y$ 增大，故 $\lambda z b_*(y)\le y$。代入得
$$
    a_*+b_*+c_*=1,\qquad
    v(y)=a_* v(t)+b_* v_*+c_* v(0).
$$
第二式只需在坐标 $y,F(y)$ 上验证。$v_*$ 是原点到 $v(z)$ 的射线与 $v(t)$ 处切线的交点。称类型 $v_*$ 为特殊标签。它的两分量按同一倍数放大，使用时总是按这对参数计算矩。

随机改派上述三种类型。未超过 $t$ 的标签保留原样。一旦各标签改派两两独立，则平均后原始边际和每一对异项矩准确恢复。这里无需同标签的二次参数平均等于先平均再平方。最终生成的尾标签计数均为二元变量。

### 48.2 使改派后的特殊标签总数有确定上限

对给定的正整数 $J$，把 $b_*(y)$ 分到 $((j-1)/J,j/J]$，记本组的上端点为 $p=j/J$。对本组 $s$ 个标签先取两两独立、边际均为 $p$ 的指示量。$p=1$ 时全选。其余情形令 $q=1+(s-1)p$，可以使每次选中总数不超过 $\lceil q\rceil$。具体地令 $u=\lfloor q\rfloor$，把总数 $H$ 按 $H\mathbb P(H)$ 加权后，以权重 $sp$ 在 $u,u+1$ 之间线性插值，使此加权分布的均值为 $q$。未用的概率放在 $H=0$。这一步保留 $\mathbb EH=sp,\ \mathbb E[H(H-1)]=s(s-1)p^2$。因原来的二项分布也有这两个矩且整数上 $(H-u)(H-u-1)\ge0$，零层余量非负。$s=1$ 和 $q$ 为整数时同样成立。给定总数后均匀选出这些标签，故各指示量两两独立。

各组独立。选中的标签再独立地以 $b_*(y)/p$ 的概率成为特殊标签。未成为特殊标签的按 (87) 的其余两个概率重新归一化后独立改派。这样得到所需的两两独立类型。特殊标签总数 $N$ 满足
$$
            N\le\sum_{\rm groups} s p+
                  \sum_{\rm groups:\,p<1}(2-p).                 \tag{88}
$$
空组也可支付第二项。$b_*(y)$ 在 $[t,z]$ 上递增。为每个可出现的组取 $l\ge t$，使 $b_*(l)\le (j-1)/J$。对任意 $0\le a<t$ 令
$$
  C=\max_{\rm groups}\frac{p(1-2l)}{(l-a)^2},\qquad
  D_a(y)=\frac{(y-a)^2}{1-2y}.
$$
因 $D_a$ 在 $[t,z]$ 上递增，组内每个 $p\le C D_a(y)$。若第 37 节已给出 $\sum y_i\ge T_-,\ \sum F(y_i)\le Z$，则
$$
 \sum_{\rm groups}sp\le C\sum_i D_a(y_i)
  \le C\left[(1-2a)^2 Z-2a(1-a) T_-+d a^2\right].              \tag{89}
$$
可以选使 (88)、(89) 右端最小的一种分组和切点，再向下取整得到 $N_+$。只需要存在一种达到该上界的改派律。

### 48.3 先选多于预算数的候选

给定改派后的类型，在 $d$ 个尾标签中抽取 $M$ 个，$n<M<d$。用第 42 节在普通标签组上强制保留标签，候选中的特殊标签数 $k$ 满足
$$
 k\le\min\left\{N_+,M-
     \left\lfloor\frac{M(d-N_+)-\max(M,d-N_+)}{d-1}\right\rfloor\right\}. \tag{90}
$$
若 $N_+=0$ 则 $k=0$，若 $N_+=d$ 直接取 $k\le M$。选样的一阶和二阶包含概率仍分别为 $M/d$ 和 $M(M-1)/(d(d-1))$。当实际 $N<N_+$，也可先指定 $d-N_+$ 个普通标签使用 (90)。

对每个已选候选集，目标边际为改派后第二分量的 $d/M$ 倍，异项矩为改派后的 $P$ 乘 $d(d-1)/(M(M-1))$。若 $k=0$，将第 25 节的两项混合构造直接用在这 $M$ 个标签内。其参数仍按原 $d,n$ 计算，两份子律挑选的候选数仍是 $H+1,m\le n$。只有均匀抽样的母集大小从 $d$ 变为 $M$。由第 25.3 节的放大矩公式，一阶分母从 $d$ 变成 $M$，二阶分母从 $d(d-1)$ 变成 $M(M-1)$，恰好是本节所需的条件矩。

## 49. 给定特殊标签总数后的低组抽样

### 49.1 消去高低间的协方差

对一对参数 $(x,\mu)$ 定义
$$
 U=\frac dM\mu,\qquad V=\frac dM(\alpha x-\mu),\qquad
 \ell=\frac{d(M-1)}{M(d-1)}\alpha,\qquad a=1-\ell^{-1},\quad b_1=\ell^{-1}.
$$
以下逐格验证 $\ell>1$。候选内期望边际为 $U$，异项矩为 $(UU'-VV')/\ell$，需要的负协方差核为 $A=aUU'+b_1VV'$。这里只用撇号表示另一标签。特殊标签的 $U,V$ 记为 $p,v$。取
$$
 w=ap^2+b_1v^2,\qquad G=a pU+b_1vV,\qquad
 D=p(1-p)-(k-1)w>0 .
$$
令 $J$ 为 $k\ge1$ 个特殊标签中实际接受的个数。要求
$$
             \mathbb E J=kp,\qquad \operatorname{Var}J=kD .       \tag{91}
$$
$k=1$ 用 Bernoulli 律。$k\ge2$ 时清单给出三个不同整数，属于 $[0,\min(k,n)]$。每个整数 $j$ 的概率以其余两个 $u,v'$ 表示为
$$
           \frac{(kp-u)(kp-v')+kD}{(j-u)(j-v')}.
$$
这是二次插值基在目标矩上的值。逐项验证正性后即为 (91) 的概率律。给定 $J=j$ 均匀接受 $j$ 个特殊标签，独立生成低组的条件律。特殊标签的边际为 $p$，两个不同特殊标签同时接受的概率为 $p^2-w$。

低组在给定 $j$ 时的目标边际、负协方差核为
$$
         Y_j=U+\frac{kp-j}{D}G,\qquad
         A_j=A+\frac kD GG'.                                    \tag{92}
$$
平均边际为 $U$，且 $\mathbb E[(J/k)Y_J]=pU-G$。两低组边际的乘积在平均后多出 $kGG'/D$，恰由 $A_j$ 的新增项抵消。这就恢复了所有类型的矩。

### 49.2 把低组抽取数限制在剩余预算内

给定 $j$，从 $T=M-k$ 个低组标签中均匀无放回选 $2\le L<T$ 个，且 $L+j\le n$。令
$$
 \delta=\frac{T(L-1)}{L(T-1)},\qquad
 B=\frac{A_j-(1-\delta)Y_jY_j'}{\delta}.
$$
经包含概率换算，实际需实现边际 $(T/L)Y_j$，异项协方差为 $-(T/L)^2B$。在基 $(U,V)$ 下把 $B$ 的对称矩阵记成 $\left(\begin{smallmatrix}r&s\\s&u\end{smallmatrix}\right)$。核验 $u>0,\ s^2/u-r>0$。取
$$
 W=\frac TL\left(\frac s{\sqrt u}U+\sqrt u\,V\right),\qquad
 Z=\frac TL\sqrt{s^2/u-r}\,U .
$$
则 $WW'-ZZ'=(T/L)^2B$。每层选有理参数 $|\theta|<1$，以相等概率选取两条曲线中的一条
$$
 Y_\pm=\frac TL Y_j\ \pm\frac{Z-\theta W}{\sqrt{1-\theta^2}},\qquad
 C_\pm=\frac{W-\theta Z}{\sqrt{1-\theta^2}}.                      \tag{93}
$$
各自生成边际 $Y_\pm$、异项协方差 $-C_\pm C_\pm'$。展开平均后恢复 (92) 所需矩。每条曲线都按第 46.3 节在原始低组区间 $[0,t]$ 上验证，候选数在该判据中换成 $L$。全部尾计数至多为 $L+j\le n$。

### 49.3 实现和复核

[特殊标签数量与整格几何](finite_bridge_single_guard.py)在 $J=1,2,3,4,5,6,8$ 和 $a=i t/32,\ 0\le i\le31$ 中尝试 (88)、(89)。$Z$ 向上、$T_-$ 向下外包，线性式的三个系数全部向上外包。几何检验应用于最大尾目标 $x$。当 $t\le x\le z$ 的盒内已知 $k$ 不超过证书的层数，使用本节构造。$x>z$ 的部分仍须独立排除。若特殊标签上界不足，整个盒可以继续用原交换判据。原低组的 $x\le t$ 情形直接用第 25 节。

[条件矩程序](finite_bridge_single.py)对所有整数 $1\le k\le K$ 的每个条件支撑点逐项核验。独立复核在原始坐标上重建 (93) 的 Bernstein 系数，直接对两次候选的抽取概率、特殊计数的全部层、两个符号求和，核对高组边际和高高异项矩、低组边际和高低异项矩的各两个系数、低低异项矩的四个双线性系数。恢复式残差均用第 46.3 节的精度要求，代数证明来自 (87)、(91) 至 (93)。[清单读写和重放](finite_bridge_single_rows.py)仅在搜索阶段使用浮点建议。初次批量启动时参数顺序错误，未产生证书，纠正入口后重新独立生成以下各批。

### 49.4 首批整格证书

各批以 [第 22 表](finite_bridge_complete_22.csv) 为旧结论。第 1、2、3、5、7 批并入 [第 23 表](finite_bridge_complete_23.csv)。逐格差集 共增加 89 格，原有有界段与无界段全部保留。每个新增格覆盖任意实质量与几何。低维的七格为 $(83,23),(88,24),(93,25),(94,25),(98,26),(99,26),(100,26)$。

| 批次 | 维数范围 | 通过格 | 正特殊数层 | 条件整数支撑点数 |
|---|---:|---:|---:|---:|
| single1 | 141–166 | 23 | 278 | 811 |
| single2 | 167–193 | 27 | 372 | 1089 |
| single3 | 194–225 | 32 | 506 | 1486 |
| single5 | 45–100 的十个试点 | 1 | 9 | 26 |
| single7 | 45–99 | 6 | 55 | 159 |
| single6 | 226–275 | 42 | 843 | 2487 |
| single4 | 101–140 | 27 | 270 | 783 |

第 6 批并入 [第 24 表](finite_bridge_complete_24.csv)，第 4 批并入 [第 25 表](finite_bridge_complete_25.csv)，分别新增 42 格和新增 27 格。包括第 23 表的 89 格在内，本节七批一共得到 158 个互异格，2333 个正特殊数层、6841 个条件整数支撑点、13682 条曲线。第 25 表有 1610 段，含 972 条无界尾。在 remaining_v12.csv 的 376 格中，交集为 158 格。第 4 批额外核验覆盖 459 个切线代入和 3336 个抽样上界代入。

每批可把下面命令里的 single1 改成相应批号。第一条验整格、区间证书与几何。第二条反推所有矩的系数。第三条另验原始混合律。第四条是针对 (87) 至 (90) 的有理数回归检查，补充覆盖舍入端点、整数分布和包含概率。

~~~text
python -B finite_bridge_single_rows.py check finite_bridge_complete_22.csv single1
python -B finite_bridge_single_rows.py audit finite_bridge_complete_22.csv single1
python -B finite_bridge_mixture_audit.py finite_bridge_regression_rows_single1.csv
python -B finite_bridge_single_audit.py single1 single2 single3 single5 single7 single6
~~~

[额外核验程序](finite_bridge_single_audit.py) 独立检查 (90) 的整数上界。若特殊数无放回抽样变量为 $Q$，必有 $Q\ge b_0=\max(0,N+M-d)$。除确定性情形外，把均值为 $\mathbb E Q-b_0$ 的变量 $Q-b_0$ 作一次大小偏置，偏置分布要求的 $Q$ 的均值为
$$
       \frac{\mathbb E Q^2-b_0\mathbb E Q}{\mathbb E Q-b_0}.
$$
其上取整恰好等于 (90)。六批复核记录 覆盖 131 格、2227 个切线代入、26293 个不同的抽样上界代入和 7946 个组计数律。此项对实现作有限抽查，连续变量的证明仍由上述恒等式和外包不等式给出。

## 50. 移动切线接触点

把第 25 节给出的内段上端记为 $t_0$。第 48 节的切线接触点 $t$ 有两处用途。一处是 $k\ge1$ 条件曲线必须在 $[0,t]$ 上成立。另一处是 $k=0$ 时必须有在 $M$ 个候选内、覆盖 $[0,t]$ 的无条件结论。将两项分开后可以独立地选择 $t$。

* 若 $t\le t_0$，直接调用原内段结论。降低接触点会放大特殊标签的参数，却也缩短条件曲线所需的验证区间。
* 若 $t>t_0$，先单独验证第 44 节的高组回归内段，设其终点为 $t_1\ge t$。零特殊标签时按同一内段构造在 $M$ 个候选内使用第 25 节两项混合律，正组候选数 $m$ 和稀疏组候选数 $H+1$ 保持不变。第 44 节中高组回归在选出 $m$ 个候选后实施，只涉及候选内部的坐标和原来的确定常数。将外层母集从 $d$ 改成 $M$ 只改变均匀包含概率，恢复第 48.3 节的条件矩。全表外部几何仍逐格独立验证。

同时锐化 (88)。若 $p$ 约分后的分母为 $b_p$，则 $\lceil 1+(s-1)p\rceil-(1+(s-1)p)\le1-1/b_p$。因此每个 $p<1$ 的组可把附加项 $2-p$ 改为 $2-p-1/b_p$。空组支付该非负附加项仍安全。该改动只用于 [移动接触点的清单](finite_bridge_slide.py)，原有各批保持原来的上界。

### 50.1 首批计数

[第 26 表](finite_bridge_complete_26.csv) 在 [第 25 表](finite_bridge_complete_25.csv) 上增加四格。

* single9 使用第 49 节和第 37 节的整数对偶，补 $(166,37),(172,38),(193,42)$。共有 56 个正特殊数层、165 个条件支撑点、507 个对偶矩形。独立核验直接遍历了 832530 个整数原子。
* slide2 取 $t=t_0+9/1000$，补 $(95,25)$。验证了一个内段回归组、17 个回归区间、7 个正特殊数层和 20 个条件支撑点。

补充核验覆盖四格。相对 remaining_v14.csv，四格均此前未被覆盖。single9 的两条命令使用第 23 表作基线。slide2 使用第 25 表。

~~~text
python -B finite_bridge_single_rows.py check finite_bridge_complete_23.csv single9
python -B finite_bridge_single_rows.py audit finite_bridge_complete_23.csv single9
python -B finite_bridge_slide.py check finite_bridge_complete_25.csv slide2
python -B finite_bridge_slide.py audit finite_bridge_complete_25.csv slide2
python -B finite_bridge_mixture_audit.py finite_bridge_regression_rows_slide2.csv
python -B finite_bridge_single_audit.py single9 slide2
~~~

### 50.2 用第二个切线三角形处理零特殊数

还有一种扩大内段的办法。外层候选数为 $M$，外层接触点为 $t>t_0$。当外层没有特殊标签时，在 $M$ 个候选内均匀选取 $n<M_2\le M$ 个。任选 $u\ge t$ 使第 48.1 节里的 $L(t_0,u)>0$。用接触点 $t_0$ 和端点 $u$ 的三角形改派这 $M_2$ 个候选上的目标，令 $p=b_*(t;t_0,u)$。所有改派的特殊标签概率都不超过 $p$。第 48.2 节的单组构造及独立稀释保证新的特殊数满足
$$
                    k_2\le \lceil1+(M_2-1)p\rceil.                  \tag{94}
$$
新特殊数为零时只需原内段。为正时验证从 1 到 (94) 右端的全部条件曲线。第二次选择之后的矩使用 $d/M_2$ 和 $d(d-1)/(M_2(M_2-1))$ 的放大倍数。对该均匀子集求平均，两个倍数恰好恢复为 $d/M$ 和 $d(d-1)/(M(M-1))$。这就给出了第一个三角形的零特殊数分支所需的完整内段。

这里的 $u$ 只用于确定第二个三角形的顶点，可能严格大于内段上端 $t$。这样可以在降低 (94) 的同时选择更容易验证的条件曲线。[第二层检验](finite_bridge_nested.py) 使用精确有理数重新计算 (94)，并调用同一套正特殊数层验证。

### 50.3 左移、右移与内层三角形批次

[第 27 表](finite_bridge_complete_27.csv) 的增量为 12 格。[第 28 表](finite_bridge_complete_28.csv) 的增量为 20 格。后四批共记录 24 份合格证书，$(111,28),(172,38),(193,42)$ 已有此前的单点构造，$(185,40)$ 在两批中重复。新增数已扣除这四项。第 28 表与 remaining_v14.csv 相交 36 格。首两批的计数回归检查验证 12 格，后四批的计数回归检查验证 24 份证书和 11 个内层同概率组。

| 批次 | 基线表编号 | 证书数 | 正特殊数层，内外合计 | 条件支撑点 | 其他核验 |
|---|---:|---:|---:|---:|---|
| single10 | 23 | 1 | 11 | 32 | 18 个整数对偶矩形，15660 个原子 |
| slide4 | 25 | 11 | 147 | 430 | 全批左移 $15/1000$ |
| slide1 | 25 | 7 | 67 | 194 | 12 个回归组，738 个区间 |
| slide3 | 25 | 6 | 81 | 237 | 10 个回归组，655 个区间 |
| slide5 | 26 | 9 | 210 | 612 | 内层 106 个正特殊数层 |
| slide6 | 27 | 2 | 42 | 122 | 内层 24 个正特殊数层 |

重放时依第 50.1 节命令替换批号和基线编号。各格所有内外层及回归的精确参数均在对应的 profiles 清单中。例见 [slide5 的有理数证书](finite_bridge_regression_profiles_slide5.json)。

## 51. 同时允许两种特殊类型

单个特殊类型必须沿 $v(z)$ 的方向放大 $\lambda$ 倍。当 $z$ 与 $t$ 相距较远时，放大会使候选内边际超过 1，或者让给定特殊数的整数方差过小。我们把 $[t,z]$ 分成两段，分别使用两个相邻的三角形。从这里起两种特殊类型可以出现在同一次候选抽样中。

### 51.1 相邻三角形

固定 $0<t<u<z<1/2$。令 $s=\min(z,tu/(2t-u))$，若 $u\ge2t$ 则取 $s=z$。取
$$
 A=\left(1-\frac{(u-t)^2}{t^2(1-2u)}\right)^{-1},\qquad
 B=\left(1-\frac{(z-s)^2}{s^2(1-2z)}\right)^{-1}
$$
且验证两分母为正。特殊类型分别为 $A v(u)$ 和 $B v(z)$。在 $[t,u]$ 使用 (87)，把其中的 $z$ 换成 $u$。在 $[u,z]$ 取两种特殊类型和原点，概率依次为
$$
 a(y)=\frac{y(z-y)(1-2u)}{Au(z-u)(1-2y)},\qquad
 b(y)=\frac{y(y-u)(1-2z)}{Bz(z-u)(1-2y)},\qquad
 1-a(y)-b(y).                                                     \tag{95}
$$
前两项非负。最后一项乘 $1-2y$ 是一个二次多项式，程序验证两端及可能的内部最小点。分别在坐标 $y,F(y)$ 上代入即得 $a A v(u)+b B v(z)=v(y)$。两种三角形在 $y=u$ 给出相同的类型分布。

用第 48.2 节给 $t<y\le u$ 的改派分组，另给 $u<y\le z$ 开一个上界为 1 的组。后一组每项都用 $D_a(y)\ge D_a(u)$ 支付。两段改派均得到两两独立的类型，候选内两种特殊标签的总数仍有 (90) 的上界。程序逐一验证所有非负整数配对 $(k_1,k_2)$ 满足 $1\le k_1+k_2\le K$ 的情形。两类均为零时使用第 50 节的内段结论。

### 51.2 逐组更新条件边际和协方差

在基 $v=(U,V)^\top$ 中写当前边际为 $h^\top v$，异项负协方差核为 $v^\top Q v'$。初始值为 $h=(1,0)^\top$ 和 $Q=\operatorname{diag}(a,b_1)$，沿用第 49.1 节记号。取当前处理的一类，其在该基中的向量为 $v_*$，标签数为 $k$。定义
$$
 p=h^\top v_*,\quad G=Qv_*,\quad D=p(1-p)-(k-1)v_*^\top G.
$$
验证 $0<p<1,\ D>0$ 后按 (91) 取总数 $J$，均匀选出其中 $J$ 个。给定 $J=j$，对所有尚未处理的标签作同一更新
$$
 h\longleftarrow h+\frac{kp-j}{D}G,\qquad
 Q\longleftarrow Q+\frac{k}{D}GG^\top.                            \tag{96}
$$
证明只依赖 $\mathbb E[J-kp]=0$ 和 $\mathbb E[(J-kp)^2]=kD$。更新后的边际在取平均后保持原值，两个更新边际的乘积多出 $k(v^\top G)(v'^\top G)/D$，恰由核的第二项抵消。与已处理组的交叉矩由 $\mathbb E[(J/k)(kp-J)/D]=-1$ 得到。对第二组重复此步骤可逐层恢复所有矩。两组处理顺序可依配对选择，零个标签的组直接跳过。

最后从 $T=M-k_1-k_2$ 个普通候选中均匀选 $L$ 个，验证 $2\le L<T,\ L+j_1+j_2\le n$。将第 49.2 节的 $Y_j,A_j$ 换成最终 $h^\top v,v^\top Qv'$ 即可。每条曲线的区间检验仍只涉及 $[0,t]$。

### 51.3 证书和重放

[两类型检验](finite_bridge_pair.py)反向求和核对每种类型的一阶矩、每一有序高高组合、每一高低组合的两个系数、低低组合的四个系数。对同组异项矩，权重为 $j_i(j_i-1)/(k_i(k_i-1))$。对不同组则为 $j_1j_2/(k_1k_2)$。普通组条件抽样的包含概率另乘 $L/T$ 或 $L(L-1)/(T(T-1))$，最后乘最外层包含概率。由此独立检验递推的实现，避免只在更新后的基上逐项比对。

[第 29 表](finite_bridge_complete_29.csv) 的新增 6 格来自以下三批，全部以第 28 表为基线。

* slide7 补 $(161,36)$，共 25 个正特殊数层，其中内层 17 个，73 个条件支撑点。
* slide8 补 $(113,28),(131,31),(143,33),(149,34)$，共 91 个正特殊数层，其中内层 64 个，265 个条件支撑点。
* pair1 独立覆盖 $(90,24),(149,34)$。其中 $(149,34)$ 与 slide8 重合。两格共 79 个有序类型计数组合、902 条外层条件曲线，零特殊数时另用内层 11 个正特殊数层、31 个条件支撑点。

七份证书的额外回归测试包括 (95) 中两坐标的 50 个精确代入及 7 个内层同概率组。两类表格的重放分别使用第 50.1 节的命令和下列命令。

~~~text
python -B finite_bridge_pair_rows.py check finite_bridge_complete_28.csv pair1
python -B finite_bridge_pair_rows.py audit finite_bridge_complete_28.csv pair1
python -B finite_bridge_mixture_audit.py finite_bridge_regression_rows_pair1.csv
python -B finite_bridge_single_audit.py slide7 slide8 pair1
~~~

## 52. 单独处理最大尾标签

在最大尾目标 $x\in[l,r]$ 的几何盒内，若全体已有总量下界 $T_-$ 和水位矩上界 $Z$，则删去最大标签后，其余 $d-1$ 个标签满足
$$
       \sum_{\rm rest} y_i\ge (T_--r)_+,\qquad
       \sum_{\rm rest} F(y_i)\le Z-F(l).
$$
若右端为负即可排除该盒。否则在其余标签上重做 (88)、(89)，最大标签独立改派并至多贡献一个特殊标签。把新的上界加 1 与原上界取较小值，再代入 (90)。这是因为可以在两种改派中任选一个。有相同最大值时固定其中一个即可。检验程序对 pairx 前缀的清单使用这一项。

若单靠第 37 节前的水位上界给出的 $x$ 上限过高，可以直接用 [Joint](finite_bridge_joint.py) 的截断水位和二阶矩改进。即使不调用最后的整数对偶，这一步也能显著缩短区间。例如 $(85,23)$ 的早期候选终点为 $0.31075$，现用 $0.28675$，使两个特殊类型的条件矩均可实现。每份清单的终点都另行重放。单格搜索得到的阈值没有被视为单调性定理。

[第 30 表](finite_bridge_complete_30.csv) 以第 29 表为基线，增加 6 格。slide9 证明 $(119,29),(125,30),(137,32)$，核验 71 个正特殊数层、207 个整数支撑点、637 个整数对偶矩形和 649634 个原子。pairx2 证明 $(69,20),(74,21),(85,23)$，覆盖 143 个类型计数组合和 1704 条曲线，未用整数对偶矩形。六份清单的计数核验 另验了 75 次第二三角形的代入。

## 53. 同时回归两个整数总数

### 53.1 构造和核验

第 51 节递推要求在给定第一组总数后，第二组仍能逐个条件支撑点实现指定方差。也可以直接设计两个总数的联合分布。令 $k_1,k_2>0$，初始边际及负协方差为 $h,Q$，类型向量为 $v_i$。写 $p_i=h^\top v_i,\ w_{ij}=v_i^\top Qv_j,\ m_i=k_i p_i$，两维总数向量 $J$ 的目标协方差为
$$
 W_{ii}=k_i\bigl(p_i(1-p_i)-(k_i-1)w_{ii}\bigr),\qquad
 W_{12}=W_{21}=-k_1 k_2 w_{12}.
$$
逐项核验 $W\succ0$。在整数矩形 $0\le j_i\le k_i$ 内提出至多六个支撑点。在坐标
$$
   1,\ j_1,\ j_2,\ j_1j_2,\ j_1(j_1-1),\ j_2(j_2-1)
$$
上解目标矩方程。当 $k_i=1$ 时删去恒零的对应阶乘项。使用点数与保留方程数相等的可逆方阵。其元素均为整数，[程序](finite_bridge_joint_pair.py) 精确求出有理逆阵，用外包算术代入目标矩，验证每一概率严格为正。浮点线性规划仅提出支撑点。给定两个总数后在各组独立地均匀接受相应数目的标签。

令 $G$ 为两列分别是 $k_i Qv_i$ 的矩阵。普通标签的边际系数和负协方差矩阵取
$$
              h_j=h+GW^{-1}(m-j),\qquad Q_j=Q+GW^{-1}G^\top.       \tag{97}
$$
显然 $\mathbb E h_J=h$。又有
$$
 \mathbb E[(h_J-h)(J-m)^\top]=-G,\qquad
 \mathbb E[(h_J-h)(h_J-h)^\top]=GW^{-1}G^\top .
$$
前者恢复高低异项矩，后者被 $Q_j-Q$ 抵消。接下来按第 51.2 节对普通组抽取 $L$ 个候选，验证每条条件曲线以及 $j_1+j_2+L\le n$。联合支撑方案在清单中以顺序号 2 表示，仍按第 51.3 节对所有原始矩独立求和。

### 53.2 第 31 表

[第 31 表](finite_bridge_complete_31.csv) 以第 30 表为基线，增加 9 格。slide10 补 $(68,20),(72,21),(73,21),(78,22)$，共有 30 个正特殊数层、86 个条件支撑点。pairx3 补 $(80,22),(84,23),(96,25),(102,26),(120,29)$。共 270 个类型计数组合，其中 46 个使用 (97)。外层核验 3030 条曲线，另有一份内层三角形含 6 个正特殊数层和 17 个支撑点。额外复核 覆盖了 9 份清单、125 次第二三角形代入和 20 次单独取出最大标签的计算。两批均未使用整数对偶矩形。

合表的次序与搜索时的旧表编号分开记录。第 30 表的 slide9 重放用第 28 表，pairx2 用第 29 表。第 31 表的两批重放均用第 29 表。

~~~text
python -B finite_bridge_slide.py check finite_bridge_complete_29.csv slide10
python -B finite_bridge_slide.py audit finite_bridge_complete_29.csv slide10
python -B finite_bridge_pair_rows.py check finite_bridge_complete_29.csv pairx3
python -B finite_bridge_pair_rows.py audit finite_bridge_complete_29.csv pairx3
python -B finite_bridge_mixture_audit.py finite_bridge_regression_rows_pairx3.csv
python -B finite_bridge_single_audit.py slide10 pairx3
~~~

## 54. 按已接受的特殊标签数调节协方差

### 54.1 条件协方差的平均值

在第 51.2 节的最后一个高组上，先固定之前各组的总数。记本组总数为 $J$，条件均值为 $\bar j$。更新后的普通组边际系数 $h'_j$ 随 $j$ 改变，(96) 的负协方差核 $Q'$ 与 $j$ 无关。对本组各个支撑点用同一有理数 $\gamma$，以
$$
        \beta_j=1+\gamma(j-\bar j)>0,\qquad
        Q'_j=\beta_j Q'                                      \tag{98}
$$
替换负协方差核，保持所有条件均值。因为 $\mathbb E\beta_J=1$，对普通组两标签的原始矩有
$$
   \mathbb E[h'_J(h'_J)^\top-Q'_J]
     =\mathbb E[h'_J(h'_J)^\top]-Q'.
$$
其余矩只用到给定 $J$ 后的边际，因而也保持不变。每个支撑点分别验证新的低组曲线。这一步允许把一部分负协方差转移到余量较大的条件事件。

内层单类型清单的支撑行从 5 项扩展为 6 项时，末项记录 $\gamma$。外层双类型递推的最后一个分组结点从 2 项扩展为 3 项时也记录 $\gamma$。读取时要求同一分组所有支撑点共用该值，核验正性和均值，再从接受概率恢复所有原始矩。旧清单按 $\gamma=0$ 处理。[单类型程序](finite_bridge_single.py) 和 [双类型程序](finite_bridge_pair.py) 均支持这两种情形。

搜索还可以变更零特殊数内段的接触点、接触类型和证明方法。重放从清单及策略名取出新的数据，重新核验内段和 $M_2\le M$。试探日志不参与证明。

### 54.2 第 32 至 34 表

下表中的“基线”指搜索与重放使用的旧表编号。合并时再与前一版完整表取并集。曲线数和同时回归次数按每批完整清单计，包括不同批对同一格的独立验证。

| 合入表 | 批次 | 基线 | 格数 | 类型数组合 | 同时回归 | 外层曲线 | 内层三角形 |
|---|---|---|---|---|---|---|---|
| [32](finite_bridge_complete_32.csv) | pairx4 | 30 | 5 | 260 | 102 | 2622 | 5 |
| [33](finite_bridge_complete_33.csv) | pairx5 | 31 | 2 | 108 | 57 | 1034 | 2 |
| 33 | pairx6 | 31 | 3 | 162 | 15 | 1896 | 0 |
| [34](finite_bridge_complete_34.csv) | pairx7 | 31 | 8 | 402 | 102 | 4336 | 3 |
| 34 | pairx8 | 32 | 2 | 119 | 73 | 1136 | 2 |

- 第 32 表较第 31 表增 5 格，为 $(91,24),(92,24),(97,25),(108,27),(126,30)$。
- 第 33 表增 5 格，为 $(67,20),(70,20),(75,21),(86,23),(103,26)$。pairx5 在内层两次使用 (98)。
- 第 34 表增 8 格，为 $(62,19),(63,19),(64,19),(79,22),(81,22),(89,24),(109,27),(114,28)$。pairx7 的 $(86,23)$ 已在第 33 表，$(114,28)$ 则由 pairx7 和 pairx8 共同覆盖。pairx8 在外层两次使用 (98)。

三次额外计数核验分别覆盖 5 份、5 份、10 份 清单。重放命令以 pairx8 为例，其他批号配上表对应的基线。

~~~text
python -B finite_bridge_pair_rows.py check finite_bridge_complete_32.csv pairx8
python -B finite_bridge_pair_rows.py audit finite_bridge_complete_32.csv pairx8
python -B finite_bridge_mixture_audit.py finite_bridge_regression_rows_pairx8.csv
python -B finite_bridge_single_audit.py pairx4 pairx5 pairx6 pairx7 pairx8
~~~

## 55. 从整数支撑反推最少标签数

### 55.1 各组代价的最小值

第 48 节中，某组有 $s\ge1$ 个标签，每个被标记的概率至多 $p$。先生成边际为 $p$ 的两两独立标记，再按每个标签的真实概率独立稀释。该组特殊数不超过 $\lceil 1+(s-1)p\rceil$，且空组的特殊数为零。因此若要容许 $j$ 个特殊标签，至少需要
$$
  s_p(0)=0,\qquad s_p(1)=1,\qquad
  s_p(j)=2+\left\lfloor\frac{j-2}{p}\right\rfloor\quad(j\ge2). \tag{99}
$$
最后一式用严格不等式 $(s-1)p>j-2$。若一组中所有标签均满足 $y\ge l$，则每个标签至少消耗 (89) 中的 $D_a(l)=(l-a)^2/(1-2l)$，其中 $0<a<t\le l$。给定一组分箱 $[(l_i,p_i)]$，若特殊数至少为 $q$，则
$$
 \sum_i D_a(y_i)
 \ \ge\
 \min_{\substack{\sum j_g=q\\j_g\in\mathbb Z_{\ge0}}}
       \sum_g s_{p_g}(j_g)D_a(l_g).                             \tag{100}
$$
实有特殊数大于 $q$ 时，任选其中 $q$ 个即可。右端用逐组动态规划求精确最小值。对 $y\in[t,u]$ 按第一三角形的标记概率分箱，用有理二分得到每箱 $l_g$ 的下界，最后一箱取 $p=1$ 并吸纳全部 $y>u$。不同分箱对应可分别采用的标记律，任意一组分箱能排除 $q$ 已经足够。

记 $N_*$ 为满足 (90) 的上界至多 $K$ 的最大整数 $N$。程序也逐一验证所有 $0\le N\le N_*$。把 (100) 的 $q$ 取为 $N_*+1$，若右边严格超过
$$
   (1-2a)^2 Z-2a(1-a)T_-+d a^2,
$$
即可选取一种标记律，把总特殊数限制到 $N_*$。也按第 52 节删去最大标签，在余下 $d-1$ 个标签中排除 $q=N_*$。比较时使用 $2^{40}$ 放大，(100) 各项单价向下取整，水位上界的三个系数向上取整，$Z$ 向上、$T_-$ 向下取整。

[实现](finite_bridge_count_dp.py) 只在前述较快上界不足时调用。[独立复核程序](finite_bridge_count_dp_audit.py) 正向枚举组大小，检查 (99) 及各组的两两独立分布，对每一种分箱穷举小规模整数分拆，另按正向转移核对给定格所用的完整界。

### 55.2 第 35 表

[第 35 表](finite_bridge_complete_35.csv) 较第 34 表增 3 格。pairx9 使用第 33 表重放，覆盖 $(57,18),(58,18)$，共 98 个类型数组合、22 次同时回归和 1072 条曲线。pairk2 使用第 34 表重放，覆盖 $(53,17)$，共 54 个类型数组合、1 次同时回归和 652 条曲线。三格通过额外计数核验。整数支撑审计 覆盖 1484 次分组分布、56 次小规模穷举和 62 个整数界。

~~~text
python -B finite_bridge_pair_rows.py check finite_bridge_complete_33.csv pairx9
python -B finite_bridge_pair_rows.py audit finite_bridge_complete_33.csv pairx9
python -B finite_bridge_pair_rows.py check finite_bridge_complete_34.csv pairk2
python -B finite_bridge_pair_rows.py audit finite_bridge_complete_34.csv pairk2
python -B finite_bridge_count_dp_audit.py pairk2
python -B finite_bridge_single_audit.py pairx9 pairk2
~~~

## 56. 第 36 和 37 表

前述两种特殊类型的分组允许更大的整数总数。逐格增加候选集和所验证的特殊数层数，并在第 54 节中加密 $\gamma$ 的试探值，得到以下完整清单。选择参数时的浮点计算在重放中全部省略。

| 批次 | 重放基线 | $(d,n)$ | 第一层候选数 $M$ | 最高特殊数 | 类型数组合 | 同时回归 | 外层曲线 | (98) 使用次数 |
|---|---|---|---|---|---|---|---|---|
| pairx10 | 34 | $(76,21)$ | 31 | 8 | 44 | 17 | 420 | 2 |
| pairx12 | 35 | $(115,28)$ | 40 | 12 | 90 | 8 | 1154 | 9 |
| pairx13 | 36 | $(104,26)$ | 38 | 11 | 77 | 31 | 834 | 15 |

[第 36 表](finite_bridge_complete_36.csv) 较第 35 表增加一格，[第 37 表](finite_bridge_complete_37.csv) 在此基础上增加两格。三格的内层三角形分别覆盖 6、6、7 个正特殊数层。额外计数复核见 第 36 表 和 第 37 表。截至第 37 表，与 remaining_v4 的 2596 格交集是 2203 格。在 $101\le d\le225$ 尚余的 93 格全部满足 $h=n$。这里的计数只使用本系列表，其他分支的独立证书应另取并集。

~~~text
python -B finite_bridge_pair_rows.py check finite_bridge_complete_34.csv pairx10
python -B finite_bridge_pair_rows.py audit finite_bridge_complete_34.csv pairx10
python -B finite_bridge_pair_rows.py check finite_bridge_complete_35.csv pairx12
python -B finite_bridge_pair_rows.py audit finite_bridge_complete_35.csv pairx12
python -B finite_bridge_pair_rows.py check finite_bridge_complete_36.csv pairx13
python -B finite_bridge_pair_rows.py audit finite_bridge_complete_36.csv pairx13
python -B finite_bridge_single_audit.py pairx10 pairx12 pairx13
~~~

## 57. 扩大第一层候选集和第 38 至 41 表

较大的候选集会增加所需覆盖的特殊数层数，也能改善特殊类型条件概率及其方差余量。第 39、40 表的两格分别取 $M=46,44$。第 41 表中整数对偶补上尾目标较大、单凭水位和计数界还无法排除的几何盒。下表统计按清单直接重放得到。

| 表 | 批次 | 重放基线 | 新格 | 类型数组合 | 同时回归 | 外层曲线 | (98) 使用次数 |
|---|---|---|---|---|---|---|---|
| [38](finite_bridge_complete_38.csv) | pairx14 | 37 | $(98,25)$ | 65 | 27 | 674 | 7 |
| [39](finite_bridge_complete_39.csv) | pairx15 | 37 | $(99,25)$ | 104 | 5 | 1392 | 16 |
| [40](finite_bridge_complete_40.csv) | pairx16 | 37 | $(82,22)$ | 119 | 21 | 1534 | 21 |
| [41](finite_bridge_complete_41.csv) | pairx17 | 38 | $(87,23),(88,23),(93,24)$ | 328 | 26 | 4378 | 63 |

增量核验见 38、39、40 和 41。最后一批额外核验了 78 个矩形和 47350 个整数原子。四批分别通过 15、16、17、18 号计数复核。

~~~text
python -B finite_bridge_pair_rows.py check finite_bridge_complete_38.csv pairx17
python -B finite_bridge_pair_rows.py audit finite_bridge_complete_38.csv pairx17
python -B finite_bridge_mixture_audit.py finite_bridge_regression_rows_pairx17.csv
python -B finite_bridge_single_audit.py pairx14 pairx15 pairx16 pairx17
~~~

## 58. 允许多个高标签的水位能量界

### 58.1 截断后仍然成立的点态不等式

沿用第 37 节记号，在一个 $y_i\le u<1/2$ 的盒中设 $\sigma\ge s\ge0$ 已知。取 $0\le t<1/2$，令 $v=g(t)$，$p=h'(t)$，$q=h(t)-tp$。已知 $g_i=\max\{g(y_i),-\sigma\}$。以下选取 $K$ 使
$$
          y_i(g_i-v)^2\le K(q+p y_i-y_i g_i).                 \tag{101}
$$
在未截断情形直接取 $K\ge\eta-g(u)$ 即可。事实上，用 $y$ 代替 $y_i$，把 (101) 的右边减去左边并乘 $(1-2y)^2$，可得
$$
     \frac{\kappa(y-t)^2}{(1-2t)^2}
             \bigl[K(1-2y)-\kappa y\bigr]\ge0.
$$
若 $g(u)<-s$，记 $\tau_s=(\eta+s)/(\kappa+2(\eta+s))$。当 $y\in[\tau_s,u]$ 时，$g_i$ 落在 $[g(y),-s]$。给定 $y$，(101) 右边减去左边是 $g_i$ 的凹二次式，只需检验两端。在 $g_i=-s$ 这一端，差值是 $y$ 的仿射函数，在 $\tau_s$ 处已由未截断情形覆盖。故只要 $q+(p+s)u>0$，取
$$
      K=\max\left\{\eta-g(u),\
           \frac{u(s+v)^2}{q+(p+s)u}\right\}                 \tag{102}
$$
即可。在分母非正时放弃这个切点。若 $g(u)\ge-s$，则全体尾标签均未截断，无需第二项。

### 58.2 递推与重放

利用水位平衡 $\sum_{\rm tail}y_i g_i=A\sigma$，对 (101) 求和给出
$$
      W\le A\sigma^2+(2v-K)A\sigma+(Kp-v^2)(n-A)+dKq.       \tag{103}
$$
把 (103) 代入与第 37.1 节相同的水位失败必要条件，对 $A$ 的两个端点用开口向上的二次式提高 $\sigma$ 下界。每次更新都保留原下界。若得到 $s\ge-g(u)$，转入第 37.1 节的单高估计。否则把第 37.2 节的截断比率界中的 $s_0$ 换成 $s$。同时保留旧的尾部矩上界，取两个合法上界的较小值。

[实现](finite_bridge_water_clipped.py) 在原有联合水位检验需要考虑多高标签时调用。[独立代数复核](finite_bridge_water_clipped_audit.py) 在四点比较清分母后的两个三次式，核验截断区间两个端点，并在三点比较 (103) 代入必要条件后的二次式。提高下界时也检验对应的两个二次式在新旧下界处均不为正。重放仍按每格完整的几何覆盖、原始矩和连续曲线进行。

### 58.3 第 42 和 43 表

[第 42 表](finite_bridge_complete_42.csv) 较第 41 表增两格。pairw1 以第 40 表为重放基线，对 $(71,20),(77,21)$ 分别验证到 13、14 个特殊标签，共 223 个类型数组合、71 次同时回归、54 次 (98) 和 2684 条外层曲线。另有水位复核及计数复核。其中 $(71,20)$ 还由原先第 37 节水位法配合 65 个整数对偶矩形独立覆盖，见以第 39 表为基线的 pairx18 和复核，未重复计数。

[第 43 表](finite_bridge_complete_43.csv) 较第 42 表增一格。pairw2 以第 42 表为重放基线，对 $(83,22)$ 验证到 15 个特殊标签，共 135 个类型数组合、34 次同时回归、38 次 (98) 和 1720 条外层曲线。另见水位复核及计数复核。两批均不需要整数对偶矩形。

~~~text
python -B finite_bridge_pair_rows.py check finite_bridge_complete_40.csv pairw1
python -B finite_bridge_pair_rows.py audit finite_bridge_complete_40.csv pairw1
python -B finite_bridge_pair_rows.py check finite_bridge_complete_42.csv pairw2
python -B finite_bridge_pair_rows.py audit finite_bridge_complete_42.csv pairw2
python -B finite_bridge_water_clipped_audit.py pairw1 pairw2
python -B finite_bridge_single_audit.py pairw1 pairw2 pairx18
~~~

## 59. 允许条件核在两个方向上分别变化

第 54 节只按比例调整整个负协方差矩阵。仍在最后一个高组上，给定之前各组总数后，改取
$$
     Q'_j=(1+\gamma(j-\bar j))Q'
           +(j-\bar j)\begin{pmatrix}0&\chi\\ \chi&\zeta\end{pmatrix}.          \tag{104}
$$
同一组的支撑点共用有理数 $\gamma,\chi,\zeta$。沿用 (98) 的正倍数条件。附加项逐项平均均为零，因此任意两个普通标签的原始矩仍然正确。各支撑点上还要分别构造并验证末层的分布，平均等式本身不足以证明可实现性。双类型递推的最后一组记录有五项时，后三项依次为这三个参数。

若末层额外选取 $\rho,f,w$，用第 47 节的不等概率分支。令 $Y,C,Q$ 表示等概率变换后的中心、负向量和正向量，$P=Q/\sqrt{1-\rho^2}$，$c=(1-w^2)/(1+w^2)$，$s=2w/(1+w^2)$。对 $f>0,|\rho|<1$，令 $\xi$ 分别以 $1/(1+f^2), f^2/(1+f^2)$ 的概率取 $f,-1/f$。两分支取
$$
       Y_\xi=Y+\xi P,\qquad
       C_\xi=(c+\xi s)C+\rho(\xi c-s)P .
$$
因为 $\mathbb E\xi=0,\mathbb E\xi^2=1$，有 $\mathbb E Y_\xi=Y$ 且
$$
     \mathbb E[Y_\xi Y_\xi^\top-C_\xi C_\xi^\top]
          =YY^\top-CC^\top+QQ^\top .
$$
七项叶结点的末三项依次记录 $\rho,f,w$，四项叶结点使用原等概率分支。独立矩复核直接将两个分支按其各自概率累加。

### 59.1 第 44 和 45 表

[第 44 表](finite_bridge_complete_44.csv) 相对第 43 表新增 $(72,20)$。[第 45 表](finite_bridge_complete_45.csv) 相对第 44 表新增 $(78,21)$。后者有两份构造，其中较大候选集可以省去整数对偶。表中 $K$ 为外层需要验证的最高特殊标签总数。

| 清单 | 重放基线 | $(d,n)$ | $(M,K)$ | (104) 次数 | 不等概率叶 | 外层曲线 | 整数对偶矩形 |
|---|---:|---|---|---:|---:|---:|---:|
| pairv2 | 42 | $(72,20)$ | $(44,14)$ | 3 | 0 | 1402 | 0 |
| pairv6 | 44 | $(78,21)$ | $(48,14)$ | 1 | 2 | 1438 | 50 |
| pairv7 | 44 | $(78,21)$ | $(51,16)$ | 2 | 2 | 1870 | 0 |

pairv6 的 50 个矩形共含 25300 个整数原子。第 44 表的补充核验见整数计数、水位、切线及候选抽样。第 45 表相应为整数计数、水位、切线及候选抽样。

## 60. 同时回归时允许每个支撑点使用不同的协方差倍数

沿用第 53 节的两个总数。将支撑点扩充为 $(j_1,j_2,\beta)$，其中 $\beta$ 是正有理数。允许同一对总数携带不同的 $\beta$。给定此支撑点，保留 (97) 的 $h_j$，把负协方差矩阵改为
$$
      Q_{j,\beta}=\beta\bigl(Q+GW^{-1}G^\top\bigr).
$$
除原有总数矩方程外再要求
$$
                     \sum_{j,\beta}p_{j,\beta}\beta=1.                 \tag{105}
$$
于是普通标签间边际乘积的平均仍由 $W$ 决定，负协方差矩阵的平均也保持不变。高低异项矩只取决于 $(j,h_j)$，两高标签的矩只取决于总数。故加上 (105) 就足以恢复第 53 节的全部矩。对每个支撑点仍逐条核验第 49.2 节的低组曲线和预算上界。

[浮点搜索](finite_bridge_joint_pair.py)先筛掉低组不可行的点，在线性规划中添加 $\beta$ 行。取可逆方阵时需至多七个支撑点。若某组只有一个标签，仍删去恒为零的组内阶乘矩。[有理重放](finite_bridge_pair.py)的顺序号为 3，逐点读取有理倍数，重新求逆和计算概率，核验所有方程及概率正性。独立复核直接对两个分支和各支撑点累加原始矩。

[第 46 表](finite_bridge_complete_46.csv) 以第 45 表为基线，新增四格。四格共同使用 pairv8，合计 512 种类型数组合、386 次同时回归，其中 320 次使用 (105)，共 5876 条外层曲线。四格均无需整数对偶。$M_2,K_2$ 是第 50.2 节零特殊数内段的第二层候选数与验证层数。

| $(d,n)$ | $(M,K)$ | $(M_2,K_2)$ | $z$ |
|---|---|---|---:|
| $(61,18)$ | $(48,15)$ | $(48,12)$ | 0.33000 |
| $(62,18)$ | $(57,15)$ | $(57,14)$ | 0.33780 |
| $(66,19)$ | $(50,16)$ | $(27,4)$ | 0.32430 |
| $(67,19)$ | $(48,12)$ | $(48,10)$ | 0.32905 |

补充证据包括有理重放、原始矩代入、整数计数、水位和切线及抽样。

## 61. 同时限制特殊标签总数和第二类特殊标签数

### 61.1 改派时的两种计数界

第 51 节将 $y>u$ 的标签在特殊总数上按 1 计。这里仍保留该上界。将 $A v(u)$ 和 $B v(z)$ 分别称为第一类、第二类。由 (95) 和 $B\ge1$，第二类的改派概率为
$$
    b(y)=\frac{g_B(y)}B,\qquad
    g_B(y)=\frac{y(y-u)(1-2z)}{z(z-u)(1-2y)} .
$$
在 $[u,z]$ 上 $g_B$ 从零递增至 1。先按第 48.2 节对 $g_B$ 分组并将边际稀释到 $b$。给定未成为第二类的标签，若 $b<1$，独立以 $a(y)/(1-b(y))$ 的概率将其改派为第一类，其余改派为零。$b=1$ 时无需第二步。这样每个标签的改派边际均为 (95)，任意一对标签的最终类型仍独立。对 $t<y\le u$ 的第一类改派独立操作。因为对 $y>u$ 的总数上界已按 1 计，第二类的分组和总数分组可以各自选择。针对最大尾标签的扣除也可分别进行，所扣除的标签按 1 计。

[第二类计数程序](finite_bridge_second_count.py)对 $J=1,2,3,4,5,6,8$ 使用等宽概率分组。每个组的下端点用有理二分保守地向下取，令 $a=i u/32$，$0\le i<32$，按 (89) 和第 50 节的整数余量求界。原总数仍可用第 55 节的整数动态规划。每次以两种上界同时通过为准。

### 61.2 在两层抽样中保持包含概率

记 $U(d,M,N)$ 为 (90) 右侧的上界，端点按第 48.3 节单独定义。给定 $1\le K_B<K<M$，令
$$
 N=\max\{s:U(d,M,s)\le K\},\qquad
 N_B=\max\{b:U(N,K,b)\le K_B\}.
$$
逐格核验 $K\le N$、$K_B\le N_B$ 以及所有 $2\le k\le K$ 下 $U(N,k,N_B)\le K_B$。用上节上界保证真实特殊数不超过 $N$、真实第二类数不超过 $N_B$。先在 $d$ 个标签中选一个包含全部真实特殊标签的 $N$ 元集合，再在其中指定一个包含全部真实第二类标签的 $N_B$ 元子集。补入的标签仍保留各自的真实类型。

外层先按第 42 节选出 $M$ 个候选中的特殊集合数 $k\le K$。条件于 $k$，在 $N$ 元集合中用同样的前两矩方法选出 $k$ 个，其中来自 $N_B$ 元子集的数目至多为 $K_B$。$k\le1$ 时直接均匀选即可。其余 $M-k$ 个从外部均匀抽取。每一组内给定数目再均匀选取，组间条件独立。按真实类型读取后，两个受控数目都只会减小。

具体地，以 $s=(N_B,N-N_B,d-N)$ 表示三组大小，$J_i$ 表示对应入选数。两层都匹配超几何的前两矩，因而
$$
 \mathbb E J_i=\frac{M s_i}d,\qquad
 \mathbb E[J_i(J_j-\mathbf 1_{i=j})]
        =\frac{M(M-1)s_i(s_j-\mathbf 1_{i=j})}{d(d-1)}.                 \tag{106}
$$
例如对于前两组，将条件阶乘矩
$k(k-1)s_i(s_j-\mathbf 1_{i=j})/(N(N-1))$ 对 $k$ 取平均即可。与第三组交叉时使用 $\mathbb E[k(M-k)]$。故每个标签和每对不同标签的包含概率与均匀抽样相同。[独立复核](finite_bridge_second_count_audit.py)在三组原始坐标上枚举两层总数律的乘积，对九个有序组对直接核算 (106)。清单中各行仅把第二类数目超过 $K_B$ 的连续前缀记为空，重放恢复 $K_B$ 并逐项检查该条件。

### 61.3 第 47 表

[第 47 表](finite_bridge_complete_47.csv) 相对第 46 表新增 $(63,18),(73,20)$。清单 pairb2 的重放基线是第 45 表。两格合计验证 196 个类型数组合，按 (106) 排除另 91 个组合。132 次同时回归中有 83 次使用 (105)，外层共 2254 条曲线。两格均无整数对偶。

| $(d,n)$ | $M$ | $(K,K_B)$ | $(N,N_B)$ | $(M_2,K_2)$ | $z$ |
|---|---:|---|---|---|---:|
| $(63,18)$ | 45 | $(16,6)$ | $(22,7)$ | $(44,11)$ | 0.34075 |
| $(73,20)$ | 49 | $(15,7)$ | $(22,9)$ | $(49,12)$ | 0.32855 |

两格均通过有理重放、原始矩代入、第二类抽样、整数计数、水位和切线及抽样。

在 $(78,21)$ 上，pairb1 以第 44 表为基线，用 $M=50$、$(K,K_B)=(15,14)$、$(N,N_B)=(23,20)$ 也得到了无整数对偶的证书。见重放、原始矩、第二类抽样、整数计数、水位和切线及抽样。该格已计入第 45 表，未再次累加。

### 61.4 第 48 表与 $(68,19)$

取 $h=H=11$，内段原截止点 $t_0=3627/16384$。第 51 节的两个三角形用
$$
        t=t_0+12/1000,\qquad u=t+41/1000,\qquad z=1347/4000 .
$$
外层 $M=40$，取 $(N,N_B)=(25,7)$、$(K,K_B)=(15,5)$。第二类抽样有七个总数原子。原本 135 个非零类型数组合中，55 个被第二类上限排除，余下 80 个都在清单中。若两类都没有入选，在 40 个候选内均匀选出 $M_2=30$ 个，按第 50.2 节对内段端点 $u_2=t_0+34/1000$ 使用单类型改派。所需内层特殊数至多 10，每一层分别给出整数支撑与条件曲线。内层也允许 (104) 及不等概率旋转，仍用同一平均恒等式。内层记录的前五项为 $j,L,\theta,R,S$，六项时附加 $\gamma$，八项时附加 $\gamma,\chi,\zeta$，十一项时再附加 $\rho,f,w$。

较密网格只用于寻找内段建议值。证明使用有理重放、独立曲线和原始矩、代入检查、第二类抽样、整数计数、水位和切线及抽样。共 30 次同时回归，10 次使用 (105)，958 条外层曲线，另有内层 29 个整数支撑点对应的 58 条曲线。[第 48 表](finite_bridge_complete_48.csv) 由第 47 表增加此格。

## 62. 第 48 表的证明索引与复核

### 62.1 结论与计数

对 [第 48 表](finite_bridge_complete_48.csv) 每行的整数预算 $n$，第三列空白表示上端无穷，结论为 $C(d,n)=E(d,n)$。这里保留真实质量与几何的原量词。每一维的有限段及无界段互不重叠。覆盖范围可用两种口径描述。

* 对所有 $29\le d\le1000$，共 1612 个区间。972 个区间右端无界，每一维恰有一个。其余 640 个有界区间内共 8454 个整数格。
* 与 [v4](remaining_v4.csv) 的 2596 格求交，本路线给出 2221 格。其中 2211 格在采用的原始清单中各出现一次，10 格各出现两次。剩余 375 格应与其他证明分支合并后另行判断。[索引](finite_bridge_provenance_48.csv)用文件名和从 1 开始的行号标记全部原始来源，CSV 表头也计一行。

### 62.2 按证明用途查找解析引理

| 用途 | 解析步骤 | 重放对象 |
|---|---|---|
| 选取合法下界 | 第 8.1 节用较小根，正单纯形用 $X=d+1-n$。严格反例只需超过所选合法下界，无需预先断言其为唯一最大支 | 原始行的 $d,n,h$，接触范围，预算端点 |
| 早期直接构造 | 第 2–7 节用两个候选数得到终点律，第 10–17 节在换支区间改用整数总数回归。第 8 节把终点律传回实际参数，并处理额外标签和高组拆分 | cells、switch、extension 的原始区间和核心清单 |
| 缩减几何范围 | 第 18–20 节对假设的严格极值用[联合驻点与交换](ADJACENT_COUNTS_ZH.md)和[水位构造](ANCHOR_PRECISION_ZH.md)。第 23、31、36、37、58 节补充交换、整段单调性、整数对偶与水位矩上界 | 最大目标、最大尾目标的闭区间覆盖，使用对偶时检查全部整数原子 |
| 给定最大尾目标上限后的二元律 | 第 21–35、40 节把一阶和异项矩分配给候选律，按[带符号小系数判据](UNIVERSAL_GEOMETRY_ZH.md)及整数层验证。第 42–47 节用前两矩抽样、顺序统计量、高组回归及正交分支扩展区间 | thin、twin、tight、large、lower、atomic、pair_rank、strata、sequence、regression、branch、turn |
| 更靠近换支处的条件构造 | 第 48–61 节用一个或两个三角形改派类型，候选集保留一阶和二阶包含概率，给定特殊数后实现条件矩。零特殊数调用单独的内段证书 | single、slide、pair 的整数支撑、条件曲线、几何盒以及计数界 |

第 18 节以后的交换条件只对假设存在的严格极值使用。若几何部分已由水位排除，便无需候选律。其余情形由几何部分保证尾目标落在经核验的区间内，在这个区间上构造尾标签二元律，锚点取剩余计数。给定不同目标时允许使用不同的分组及条件律。证明不要求某个浮点搜索器能为所有目标同时找到参数。

### 62.3 大 $L$ 的实际依赖

早期单遗漏构造用到的 $L$ 最小为 9，最大为 124，初始清单有 3069 条 $L>100$ 的记录。[独立范围检查](finite_bridge_foundation_audit.py)在 $x=1/L\in[1/256,1/100]$ 上再次运行第 7 节相同的六个区间检验，新增 1764 个叶盒。因此本表的这些终点律已经直接覆盖。第 10–17 节的换支构造有自己的终点律和连续参数证书，无须使其 $m$ 满足单遗漏构造的 $m\in\{2h-1,2h\}$。

两种终点律都用[逐个固定标签第 4–5 节](FROZEN_ZH.md)的解析传递、排列和分数位置修正，以及[有符号传递第 2–5 节](SIGNED_CORE_ZH.md)的水位、微分和矩恒等式。令 $r$ 为长程传递中的候选数，$k=1-1/r$，则
$$
 A(k)^2-G(k)^2=\frac{(h-1)(J-1)^2}{k^2}\bigl(hk-h+1\bigr),
 \qquad r-G(k)=\frac{(r-J)(r-h)}{r-1}.
$$
对 $r\ge L\ge2h-1,\ L\ge J$，前式严格为正，后式非负，且 $G(k)>0$。短程的 $r\ge L-1>h$ 仍保证前式严格为正。长程中同一整数段的普通标签在 $r_i=\lfloor k_i\rfloor$ 处满足 $r_i\ge2h-1$，可用原分数位置修正。额外标签所在末段用第 8 节 (14)、(15) 或第 17 节的加强判据。实际参与位置数至少为 $r_*-L$，分数余量至多为 $f_*$，所以这些逐段条件已保证删去后的保留率不超过 1。旧证明以 $k_0\ge4h$ 推出同一上界的估计在此不再需要。一般命题若另取 $L>256$，仍须引用旧证明或另外验证。

端点复核使用原始二次多项式
$$
 P(X,z)=(h-1)X^2-h[2(d-h)-(d-2h+1)z]X+h(d-h)(d-h+1).
$$
给定接触区间 $[a,c]$，令 $X_-=X(a),X_+=X(c)$，使用第 8.1 节的有理反函数。程序核对 $\partial_XP(X_+,z_+)<0$、$P(X_-,z_-)\ge0$ 及 $P(X_+,z_+)\le0$。因 $P$ 随 $z$ 增加，且在该矩形内对 $X$ 严格递减，较小根在整个预算段都处于 $[X_-,X_+]$。无界端取 $z_-=0$。核验日志覆盖 138452 个接触区间，其中 816 条右端无界，下端、上端的等号分别出现 36、35 次。另核对了 4713 个仅用几何证明的格子。

### 62.4 计算证据与边界

[冻结程序](finite_bridge_freeze.py)列出每个批次实际使用的旧表和全部重放命令。重放基线有时早于并入时的上一张表。第 47 表的运行日志含 274 条命令和摘要比对。第 48 表的[运行日志](finite_bridge_replay_result_2.log)含 277 条命令，摘要比对逐一核验 494 个文件的内容、全部命令、44 个显式并集和 48 张表的继承关系。其余四张表由对应的逐行守卫直接构成。

另外做了三项独立检查。

1. [初始接触域和大候选数](finite_bridge_foundation_audit.py)使用上述二次多项式重算端点。
2. [二次数域核验](finite_bridge_field_audit.py)以 $X$ 的判别式构造有序实二次数域，按普通二次矩重新求解条件概率。在联合回归中先正交化两列总数。对末层的平方根按带符号 Gram 矩阵消去，逐项检查平均后的全部一阶及异项矩。日志含 44 批、265 条记录、7485 种条件计数组合、33501 个叶结点、1340 个联合总数律，其中 413 个使用 (105)。低组曲线在连续区间内的可实现性仍由原有区间守卫和 Bernstein 复核验证。14 个使用独立回归内段的实例，其内段由该回归的原守卫验证。
3. [原始清单重建](finite_bridge_raw_union.py)完全跳过各张中间并表，从 104 份清单的 175850 条记录扫描所有起点和有限右端的后一整数，直接重建第 48 表。同时用整数平方比较核验普通接触的根区间、正单纯形下界和预算条件。重建及逐格来源复核与表中每个有限端点和无界端点一致。

这些计算核验有限清单、标量不等式及相应的代数恒等式。联合驻点、极值交换、固定总数抽样、传递和分离论证仍须使用表内所引解析引理。程序未对全部解析证明作形式化验证。覆盖数字只统计本路线，并不将其他方法的成果归入第 48 表。

### 62.5 一键复核

本目录已包含 [finite_bridge_evidence_1.zip](finite_bridge_evidence_1.zip)。包内含原始 [277 项重放包](finite_bridge_replay_bundle_2.zip)、冻结日志和上述三项检查。使用启用断言的 Python 3.11 或 3.12，复核环境与可选依赖见[复现说明](../README.md)。gmpy2 可加快二次数域运算。工作目录需要能创建临时文件，运行时无需联网。

~~~text
python -B finite_bridge_evidence_1.zip audit
python -B finite_bridge_evidence_1.zip full 2
~~~

第一条核对冻结记录并重做三项独立检查，见核验记录。第二条额外从头执行全部 277 条命令，见打包后完整重放。末尾的数字是允许的并发进程数，可按机器调整。包的生成入口为 [finite_bridge_reproduce.py](finite_bridge_reproduce.py)。在本目录也可以分别执行以下命令。

~~~text
python -B finite_bridge_freeze.py verify finite_bridge_replay_bundle_2.zip finite_bridge_replay_result_2.log
python -B finite_bridge_foundation_audit.py
python -B finite_bridge_field_audit.py
python -B finite_bridge_raw_union.py finite_bridge_provenance_48.csv
~~~
