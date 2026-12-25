# 固定总均值和总二阶矩的联合实现约化

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

以下工作定理将一类连续、非齐次的二元矩问题严格化成至多一个四格分布和一组可交换标签。支撑上限在约化时保留。它也精确指出，若把参数范围放得太宽，哪些边界会无解。

## 1. 结论

给定 $s\ge 1,\ 0<\gamma\le 1,\ \lambda>0$。考虑
$$
 0\le p_i\le\gamma,\quad A\ge\gamma,\qquad
 a_i=\frac{A-\sqrt{A^2-4p_i(\gamma-p_i)}}2,\quad
 S=\sum_i a_i,\quad P=\sum_i p_i,\quad G=S(S-A).
$$
令 $U_{ii}=p_i$ 且 $U_{ij}=\lambda(p_i p_j-a_i a_j)$，$i\ne j$。目标是同时实现均值 $p$ 和原始二阶矩 $U$。若 $N$ 为二元标签的计数之和，应有
$$
 \mathbb E N=P,\qquad \mathbb E[N(N-1)]=\lambda(P^2-\gamma P-G).      \tag{1}
$$

**工作定理。** 固定 $P,G,\lambda,\gamma,s$，假设 $G\ge-\gamma^2/4$，只考虑 $S\ge A/2$ 的部分。记
$$
 S_0=(\gamma+\sqrt{\gamma^2+4G})/2 .
$$
每个 $(p,U)$ 都在同样参数、$A=\gamma$ 的 $(p,U)$ 的凸包中。因此，对任意指定的二元支撑，若这些边界点全能实现，内部也能用同一支撑实现。支撑可要求 $N\le n$，也可限制在若干指定总数。$G=0$ 时这里取的是 $S=A$ 的分支。

边界只需验证有限多个点。第 5 节给出它们的完整列表，在支撑仅由总数限制时还可将每点的联合问题化成一个四格分布和至多四个一维舍入。结论不要求 $P$ 是整数，也不要求总计数固定。

## 2. 用 $S^2$ 作隐变量

证明只需说明任意关于 $p,U$ 的线性泛函在某个 $A=\gamma$ 处取得最小值。参数域紧，因 $A\le 2S\le s\gamma$。若参数域非空但没有 $A=\gamma$ 的点，下文的极小值论证同样会导致矛盾。

对 $A>\gamma$ 的点，冻结所有 $p_i=0,\gamma$ 的坐标。它们的 $a_i=0$，与活动坐标之间的乘积矩为均值的线性函数。下文只用活动坐标，$S,G$ 不变。活动坐标至少两个，因为每个 $a_i<A/2$。写
$$
 r=S^2,\quad z_i=a_i/S,\quad f_i=z_i(1-z_i),\quad
 C(z)=\operatorname{diag}z-zz^\mathsf T .
$$
令 $C'_z(g)=\operatorname{diag}g-zg^\mathsf T-gz^\mathsf T$。由 $AS=r-G$ 有
$$
 \sum z_i=1,\qquad p_i(\gamma-p_i)=r f_i-G z_i,
 \qquad U=(1-\lambda\gamma)\operatorname{diag}p+
          \lambda[pp^\mathsf T+r C(z)-G\operatorname{diag} z]. \tag{2}
$$
最后一式在对角及非对角上都成立。令
$$
 T_i=r(1-2z_i)-G=S(A-2a_i)>0,\quad
 d_i=\frac{\gamma-2p_i}{A-2a_i},\quad
 \zeta_i=\frac{r f_i}{T_i},\quad H=\sum_i\zeta_i,\qquad y_i=\zeta_i/H.
$$
关于 $z_i,r$ 的方程组光滑可解，因为对角导数 $T_i$ 为正而 $\sum f_i/T_i>0$。此外 $A>\gamma$ 时，由 $G\ge-\gamma^2/4$ 得 $2S>A$，因而这些扰动仍在所需分支。记 $\mathcal H=\mathbf 1^\perp$，$D=\operatorname{diag}(d_i)$，
$$
 B=(I-y\mathbf1^\mathsf T)D.
$$
沿 $v\in\mathcal H$ 求导，
$$
 r'=S d^\mathsf T v/H,\qquad S z'= Bv.                         \tag{3}
$$
在内积 $\sum_i v_i w_i/y_i$ 下，$I-y\mathbf1^\mathsf T$ 为正交投影。由 $(A-2a_i)^2=(\gamma-2p_i)^2+A^2-\gamma^2$ 知 $|d_i|<1$，故 $B$ 为严格压缩。

## 3. 构造同时消去全部二阶项的正定方向平均

给定概率向量 $w$，令
$$
 R(w)=\sum_i w_i(e_i-z)(e_i-z)^\mathsf T,\quad
 M(w)=\sum_{j\ge0} B^j R(w)(B^\mathsf T)^j,\quad
 g(w)=B M(w)d/H .                                             \tag{4}
$$
级数收敛。矩阵 $M$ 半正定，像在 $\mathcal H$ 中，且 $M-BMB^\mathsf T=R(w)$。$\sum g_i=0$。又 $R(z)=C(z)$，对零和向量 $g$ 有 $R(g)=C'_z(g)$。

关键是存在每项正的概率向量 $w$，使
$$
                         w+g(w)=z.                            \tag{5}
$$
为此对每个 $j$ 考虑 $w=e_j$，记 $x_k=B^k(e_j-z),\ u_k=d^\mathsf T x_k$。由 $x_{k+1,i}=d_i x_{k,i}-y_i u_k$，有
$$
 2 y_i x_{k+1,i}u_k=d_i^2 x_{k,i}^2-x_{k+1,i}^2-y_i^2 u_k^2.
$$
沿 $k$ 求和得到
$$
 2\zeta_i g_i(e_j)
 =(\mathbf1_{i=j}-z_i)^2-(1-d_i^2)M(e_j)_{ii}-y_i^2 d^\mathsf T M(e_j)d .
$$
对 $i\ne j$，$M(e_j)_{ii}\ge z_i^2>0$ 且 $A/S\le 2$，故
$$
 g_i(e_j)<\frac{z_i^2}{2\zeta_i}
          =z_i\frac{A/S-2z_i}{2(1-z_i)}\le z_i .
$$
于是列向量为 $z-e_j-g(e_j)$ 的矩阵每列和为零且非对角项严格为正。其与足够小正数的乘积加上单位矩阵是严格正的列随机矩阵。有严格正的平稳概率向量 $w$，由线性性正好满足 (5)。对它，$R(w)$ 在 $\mathcal H$ 上正定，因向量 $e_i-z$ 张成 $\mathcal H$。所以 $M=M(w)$ 在 $\mathcal H$ 上也正定。

## 4. 同一平均下每个矩的二阶变化都是零

将 $M=\sum_\ell v_\ell v_\ell^\mathsf T$ 分解为零和方向的外积和，记 $\mathscr D$ 为在该点沿这些方向的二阶导数之和的一半。设 $h=\mathscr D z,\ c=\mathscr D r$。由 (3) 有
$$
 \sum_\ell r'_\ell z'_\ell=g(w),\qquad
 r\sum_\ell z'_\ell (z'_\ell)^\mathsf T=BMB^\mathsf T .
$$
用乘积法则对 (2) 求导，在活动块上得到
$$
 \frac{\mathscr D U}{\lambda}
 =M-BMB^\mathsf T+c C(z)+C'_z(g(w))+rC'_z(h)-G\operatorname{diag}h
 =(1+c)C(z)+r C'_z(h)-G\operatorname{diag}h .
$$
第二步用 (4)、(5)。对角元必为零，故 $T_i h_i=-(1+c) f_i$。因 $\sum h_i=0$ 且 $\sum f_i/T_i>0$，只能有 $c=-1,\ h=0$。据此
$$
                \mathscr D p=0,\qquad \mathscr D U=0,\qquad
                \mathscr D r=-1 .                            \tag{6}
$$
冻结的行列亦成立。对任一线性泛函 $L(p,U)$，$L+\epsilon r$ 在 $A>\gamma$ 处不能取极小值，因为在该点应用 $\mathscr D$ 得 $-\epsilon<0$。极小值只能在 $A=\gamma$ 处，令 $\epsilon\downarrow0$，由凸分离即得第 1 节。

## 5. 有限边界与预算

若 $A=\gamma$ 则 $a_i=\min(p_i,\gamma-p_i)$ 且 $\sum a_i=S_0$。以下给出带标签的枚举办法，允许中点重归类。先把标签分为小组 $a_i=p_i$ 和大组 $a_i=\gamma-p_i$，设大组有 $l$ 个。两组的 $a_i$ 总和为
$$
 U_s=(S_0+P-l\gamma)/2,\qquad U_b=S_0-U_s.
$$
只取 $0\le U_s\le (s-l)\gamma/2,\ 0\le U_b\le l\gamma/2$ 的分组。每一组是在 $[0,\gamma/2]$ 中的定和切片，独立取其顶点。组内不同标签的乘积分别是零、$\lambda\gamma(\gamma-a_i-a_j)$，跨组为 $\lambda a_i(\gamma-2a_j)$。它们对每组的整组变量分别仿射，所以这些顶点对已经足够。

每组顶点至多有一个严格中间值。把所有中点归到小组，删去零概率标签后，只有三类。
* 小标签的 $p_i$ 之和记为 $u$。它们两两不能同时出现。
* 至多一个特殊大标签，写成 $p=q=\gamma-v$，$0<v<\gamma/2$。
* $h$ 个普通标签，均值皆为 $\gamma$。

没有特殊标签时取 $q=v=0$。小组总数和特殊标签计数分别记为 $I,J$。设 $c=0$ 若 $q=0$，否则 $c=\lambda u(\gamma-2v)$。四格 $(11,10,01,00)$ 的概率必须是
$$
                   c,\quad u-c,\quad q-c,\quad 1-u-q+c .
$$
若有负数，该边界不可实现。给定 $I=1$，按 $p_i/u$ 独立挑出小组的一个标签。令 $R$ 为普通标签总数，须满足
$$
 \mathbb E R=h\gamma,\quad
 \mathbb E R(R-1)=h(h-1)\lambda\gamma^2,\quad
 \mathbb E RI=h\lambda\gamma u,\quad \mathbb E RJ=h\lambda\gamma q . \tag{7}
$$
要求 $N\le n$ 时，对每个正概率格只准 $0\le R\le\min(h,n-I-J)$。这些条件充要，因为给定 $R$ 后均匀挑选普通标签即可恢复全部矩。对四格内的条件均值，式 (7) 的三个线性约束至多剩一个自由度。固定条件均值后，每格的最小阶乘矩由相邻整数舍入给出，最大由两端点给出，两者之间可任意混合。故这是分段线性的有限检验。

## 6. 局限

本定理证明的是**固定 $P,G$ 时全体参数可实现的充要边界检验**。若某个边界无解，仅表示允许 $A$ 一直降低到 $\gamma$ 的全体参数不能一起通过。原表只在指定的 $A=b$ 处请求构造，故这种无解不会构成反例。例如当 $S_0$ 较大时，边界可能出现小组总均值 $u>1$。此时各小标签互斥，已经不可能同时匹配。需要在到达该边界之前使用更强的限制或改变传递路径。

[有理检查](audit_total_slice.py)直接解出 $M,w$ 的有限线性系统，经 Schur 补检查正定性。另从 $a_i(A-a_i)=p_i(\gamma-p_i)$ 和 $A=S-G/S$ 重新求导，核对 $\mathscr D r$ 和每一个非对角矩。它没有把第 4 节的微分结论当作输入。运行记录覆盖 2 到 7 个坐标，每档五个有理样例。全参数结论依赖上述解析证明。
