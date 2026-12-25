# 稀疏标签的直接分层证明

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

本页将[例外标签与分层判据](EXCEPTIONAL_ZH.md)用于稀疏标签。证明给出两种充分条件，分别处理总方差趋于无穷和有界两种情形。它们适用于矩核恰为两个乘积之差的情况，不限制标签总数和最小正边际。文末把它们代回[统一维数结论](LARGE_DIMENSION_ZH.md)。这里仍有渐近量词。

## 1. 记号

沿一列参数，给定二元变量目标
$$
  \mathbb E B_i=p_i>0,\qquad
  W_{ij}=\mathbb E B_i B_j=\lambda(p_i p_j-a_i a_j)\quad(i\ne j).
$$
允许有符号的 $a_i$。$\Sigma$ 由这些矩确定，$P=\sum p_i,\ c=\Sigma\mathbf1,\ V=\sum c_i$，令
$$
 \rho_i=a_i/p_i,\quad \rho=\sum_i p_i\rho_i/P,\qquad
 e_i=c_i/p_i-V/P,\quad E_0=\sum_i p_i e_i^2,\quad
 E_1=\sum_i p_i(\rho_i-\rho)^2 .
$$
本页两个定理都假设
$$
 P\to\infty,\quad P\le(1-\delta)n,\quad
 \max p_i=o(1),\quad \lambda=1+o(1),\quad \max|\rho_i|=o(1)     \tag{1}
$$
其中 $\delta>0$ 固定。结论都是充分靠后有同一个联合律实现全部矩并使 $\sum B_i\le n$。

在任意保留组 $J$ 上，采用[有限判据第 3 节](EXCEPTIONAL_ZH.md)的 $P_0,S_0,y,z,Y$。只要 $P_0/P\to1$，就一致有
$$
 y_i=(1+o(1))P p_i,\quad Y=(1+o(1))P^2,\qquad
 z_i/y_i=\frac{\rho_i-S_0/P_0}{1-\rho_i S_0/P_0}=o(1).
$$
若行和修正为 $b'$，令 $u_i=b'_i/(\lambda y_i)$，$\omega_i=y_i/Y$，用范数 $\|r\|_p^2=\sum_{i\in J} p_i r_i^2$。求解
$$
              (1-2\omega_i)g_i+\sum_j\omega_jg_j=u_i .          \tag{2}
$$
直接消去公共标量，得 $\|g\|_\infty\le 3\|u\|_\infty$ 对充分靠后成立。又在权重 $\omega$ 下，左端的算子自伴且下界为 $1-2\max\omega_i=1-o(1)$。由于 $\omega_i=(1+o(1))p_i/P$，有
$$
                    \|g\|_p\le(1+o(1))\|u\|_p .               \tag{3}
$$

只须在每个正权重分支上一致有
$$
 k/P\to1,\qquad \|g\|_\infty=o(1),\qquad
 \|g\|_p^2+E_1\le 1-\delta'                                   \tag{4}
$$
其中 $\delta'>0$ 固定。事实上，用 $r_i=y_i(1+g_i)$ 作正权重，用 $(z_i/r_i,g_i/(1+g_i))$ 作两个分数。最大项趋于零，$\sum r_i/(k\max r_i)\to\infty$。加权平方和除以权重和再乘 $k$ 不超过 $(1+o(1))(\|g\|_p^2+E_1)$，因为对 $J$ 用自身的加权平均 $S_0/P_0$ 只会降低平方偏差。由[加权平方和分解定理式 (3)](ENERGY_CLIQUE_ZH.md)可实现各层。

## 2. 总方差趋于无穷

**定理 A。** 除 (1) 以外，设
$$
 V\to\infty,\quad V=o(P^2),\quad
            \max_i |e_i|=o(\sqrt V),\qquad E_1+E_0/V\le1-\epsilon
                                                                    \tag{5}
$$
有固定 $\epsilon>0$。则结论成立。

**证明。** 不取例外标签，使用[四层舍入](EXCEPTIONAL_ZH.md)令 $Q=P,U=V$。层号为 $P+O(\sqrt V+1)$，故在预算内。由式 (7)，转移系数满足 $|c_k|\le(1+o(1))P/\sqrt V$。此时 $b'_i=c_k p_i e_i$，代入 (2)、(3) 直接得到 $\|g\|_\infty=o(1),\ \|g\|_p^2\le(1+o(1))E_0/V$。利用 (4) 完成证明。

## 3. 总方差有界，允许少数较大的行偏差

**定理 B。** 除 (1) 以外，假设
$$
 \lambda=1+O(1/P),\qquad \max|\rho_i|=O(P^{-1/2}),\qquad
 E_1=o(1),\quad V=O(1).
$$
取 $D\ge0$，有固定 $\epsilon>0$，满足
$$
 E_0\le(1-\epsilon)D,\qquad
 V\ge\phi(P)+(1-o(1))D,\qquad V\ge1/4+(1-o(1))D-o(1).            \tag{6}
$$
其中 $\phi(x)=\{x\}(1-\{x\})$。则结论成立。最后一个减去的 $o(1)$ 无须是 $o(D)$。

### 3.1 例外组及其精确矩

由前提 $D=O(1)$。令 $I=\{i:|e_i|>P^{-1/16}\}$，$J=I^c$，则
$$
 m_I=\sum_{i\in I}p_i=O(P^{1/8}),\qquad
 \max_{i\ne j}|W_{ij}/(p_i p_j)-1|=O(1/P).
$$
因此满足[例外组判据 (2)](EXCEPTIONAL_ZH.md)，得到 $X$ 的精确律，$|X|=O(P^{1/8})$。记 $E_I=\sum_I p_i e_i^2,\ E_J=E_0-E_I$。

在 $I$ 上令 $D_p=\operatorname{diag}p_I$。矩阵 $D_p^{-1}\Sigma_{II}$ 与单位矩阵之差的最大绝对行和是 $O(\max p_i +m_I/P)=o(1)$。相似的对称形式 $D_p^{-1/2}\Sigma_{II}D_p^{-1/2}$ 正定且全部特征值为 $1+o(1)$。对 (3) 中的条件均值用 $\Sigma_{II}^{-1}=(D_p^{-1}\Sigma_{II})^{-1} D_p^{-1}$，或转置后的列和界，得到
$$
 \max_{i\in J}|q_i^x/p_i-1|=O(P^{-7/8}),\qquad
 |P_x-P_0|=O(P^{1/8}) .                                      \tag{7}
$$
具体地，$\Sigma_{iI}D_p^{-1}$ 每项为 $O(p_i/P)$，而 $(\Sigma_{II}D_p^{-1})^{-1}$ 绝对列和有界，$\|x-p_I\|_1=O(P^{1/8})$。所有条件边际都在 $(0,1)$。用 $c_i=p_i(e_i+V/P)$ 得
$$
 W_*=\mathbb E R_X^2=c_I^\mathsf T\Sigma_{II}^{-1}c_I
        \le(1+o(1))E_I .                                     \tag{8}
$$
这里 $V/P=o(P^{-1/16})$，所以误差相对于 $E_I$ 一致。$I$ 为空时两边同为零。

### 3.2 不丢失临界点的整数方差

令 $V'=V-W_*$。若 $V'\ge1/4$，每个状态都取 $V_x=V'$。若 $V'<1/4$，由 (6)、(8) 知沿这样的子列 $D=o(1)$ 且 $V'=1/4-o(1)$。以下证明
$$
                   \mathbb E\max\{1/5,\phi(P_X)\}\le V'.       \tag{9}
$$
设 $f$ 是 $P$ 到最近整数的带符号距离。若 $|f|$ 与 $1/2$ 相隔固定正距离，则由 $P_X=P+R_X-|X|$，$\phi$ 的周期性、Lipschitz 性和 (8)，左侧至多 $\max\{1/5,\phi(P)\}+o(1)$，严格小于 $V'$。

其余只须处理 $|f|\to1/2$。取固定 $0<\eta<\epsilon/2$。此时对所有实数 $v$，
$$
 \max\{1/5,\phi(P+v)\}
 \le \phi(P)+(\operatorname{sign}(f)-2f)v+\eta v^2 .           \tag{10}
$$
事实上 $x^2+\phi(x)=\max_{j\in\mathbb Z}[(2j+1)x-j(j+1)]$。对 $0<f\le1/2$，逐条一次式比较得 $(f+v)^2+\phi(f+v)\le f+v+v^2/(2f)$，因为差的最大值为 $(2f-1)j(j+1)\le0$。负号情形对称。故 (10) 中 $\phi$ 的部分只需 $\eta\ge1/(2|f|)-1$，最终成立。右侧的全局最小值为 $\phi(P)-(1-2|f|)^2/(4\eta)$，最终超过 $1/5$。代入 $v=R_X$，左侧期望至多 $\phi(P)+\eta W_*\le V-W_*$，最后一步用 $(1+\eta)W_*\le(1-o(1))D$，也包括 $D=0$。经子列得到 (9)。

由 (9)，在 $\max\{1/5,\phi(P_x)\}$ 与 $1/4$ 间用同一比例插值，使平均为 $V'$，即可得到条件方差。因而所有 $V_x$ 一致有界且至少 $1/5$。按[四层舍入](EXCEPTIONAL_ZH.md)取跨度 $h_x$，层号为 $P_x+O(1)$。由 (1)、(7) 和 $|X|=O(P^{1/8})$，均满足 $2\le k\le n-|x|$。又有
$$
 h_x\ge1/5,\qquad
                      E_J/h_x^2\le 1-\epsilon'                \tag{11}
$$
其中 $\epsilon'>0$ 一致。若 $D\to0$，比值趋于零。若 $D$ 有正下界，则 $V'\ge1/4$，每个 $h_x^2\ge V'-1/4\ge D-E_I-o(1)$，而 $E_J\le(1-\epsilon)D-E_I$。用 $D$ 的有界性及子列原理得 (11)。

### 3.3 配平条件行和

沿用[有限判据式 (4)](EXCEPTIONAL_ZH.md)中的 $D_i,T,w_i,d_i$。注意 $D_i$ 是 $J$ 内的边权行和。由跨组项的相对误差 $O(1/P)$ 和 (7)，
$$
 \frac{D_i}{p_i}=P_0-1+e_i+O(P^{-7/8}),\qquad
 \frac{T w_i}{p_i}=\mathbb E[(P_X-1+V_X/P_X)q_i^X/p_i]
                           =P_0-1+O(P^{-3/4}).
$$
第二式用 $\mathbb E q_i^X=p_i$ 及 $\mathbb E P_X=P_0$，交叉误差至多 $O(P^{1/8-7/8})$。故
$$
    d_i/p_i=e_i+O(P^{-3/4}),\qquad
    T|q_i^x/P_x-w_i|/p_i=O(P^{1/8}).
$$
由 (7) 及 $T\asymp P^2$ 得第二项。对转移系数有 $|c_{xk}|\le(1+o(1))P/h_x$。因此 (2) 中的右端向量满足
$$
 |u_i|\le (1+o(1))|e_i|/h_x+O(P^{-3/4}).
$$
在 $J$ 上 $\max |e_i|\le P^{-1/16}$，故 $\|g\|_\infty=o(1)$。由 (3) 及 $\sqrt P P^{-3/4}=o(1)$，得 $\|g\|_p^2\le E_J/h_x^2+o(1)$。现在 (11) 完成 (4) 的核对，故所有层都能分解。第 3 节连同[有限判据](EXCEPTIONAL_ZH.md)得到同一联合律。

## 4. 回到原表

采用[统一维数证明](LARGE_DIMENSION_ZH.md)第 1 至 4 节的符号。只须替换高组量 $A=n-T\ge c_0 n$ 时的低组实现。写 $r=d^{1/3},\ N=r^2,\ T=\sum t_i,\ p_i=t_i(1-g_i),\ g_i=g(t_i),\ H=\sum_i t_i g_i$，$b\to1$。低组 $t_i=O(1/r),\ g_i=O(1/r)$，$P=O(N)$ 且 $P\le(1-c_0)n$。删去零目标。取
$$
 \lambda=1/(1+b/n),\qquad a_i=t_i(g_i+b/n),\qquad
 \rho_i=(g_i+b/n)/(1-g_i).
$$
这些参数精确给出 (1) 的矩核，且 $|\rho_i|=O(1/r)$，允许部分 $a_i<0$。

若 $P$ 有界，对全体标签直接用[例外组判据 (2)](EXCEPTIONAL_ZH.md)，因为相对误差一致为 $O(1/N)$，计数上限为 $O(1)$，而 $n\to\infty$。若 $P\to\infty$，只须处理如下两种子列。

### 4.1 $V\to\infty$

置
$$
 \Xi=\sum_i t_i(g_i-H/T)^2,\qquad
 F=\frac1b\left(\sum t_i g_i^2+\frac{H^2}{n-T}\right).
$$
精确地有
$$
 V=bT(1-T/n)-H^2,\qquad
 \Xi+b(1-F)=V/[T(1-T/n)] .                                    \tag{12}
$$
由[统一维数证明式 (7)、(9)](LARGE_DIMENSION_ZH.md)中 $g$ 的一致 Lipschitz 界和 $t_i=O(1/r)$，
$$
 \Xi\le\sum_i t_i(g_i-g(l))^2\le C r^{-1}\sum_i(t_i-l)^2
                              \le C'(1-F).
$$
这里和原证明一样把低组补零至 $d$，零项不影响 $\Xi$。故 $\Xi/[\Xi+b(1-F)]\le1-\delta_1$，其中 $\delta_1>0$ 固定。

现在 $\rho_i$ 是 $g_i$ 的函数，导数为 $1+O(1/r)$，故 $E_1\le(1+O(1/r))\Xi$。又
$$
 c_i/p_i=\frac{b(1-T/n)-H g_i}{1-g_i}.
$$
其关于 $g_i$ 的导数绝对值至多 $(H+1)(1+O(1/r))$。所以 $\max |e_i|=O(1)$，$E_0\le(1+O(1/r))(H+1)^2\Xi$。由 $V\le bT=O(P)$，并且 $(2H+1)/(V+H^2)=o(1)$，得到
$$
 E_1+E_0/V\le (1+o(1))\Xi(1+H^2/V)
   =(1+o(1))\,\frac{b\Xi}{\Xi+b(1-F)}\le1-\delta_1/2 .
$$
这验证定理 A。

### 4.2 $V=O(1)$

这时 $P\to\infty,\ H=O(T/r)$，由 (12) 及 $1-T/n\ge c_0$ 知 $T\gtrsim N$，从而 $P\asymp T\asymp N$。式 (12) 还给出 $\Xi=O(1/N),\ N(1-F)=O(1)$。因此[统一维数证明第 5 节式 (11) 至 (13)](LARGE_DIMENSION_ZH.md)可用，直接给出 (6)，取任意固定 $0<\epsilon<1/4$。其余假设由 $E_1=O(\Xi)$、$P\asymp N$ 和本节开头的界得到。这验证定理 B。

以上给出统一维数证明中稀疏部分的一条替代路线。它避开了该部分原先的傅里叶局部展开和不动点论证。高组目标占比趋零的分组步骤以及全局维数门槛仍需另行处理。本页没有给出任意 $d,n$ 都满足条件的结论。
