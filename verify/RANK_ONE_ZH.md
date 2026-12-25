# 一项负相关的联合实现，显式谱余量

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

更新见[动态分组与双状态递归](RANK_RESERVE_ZH.md)。把本页第 5 节换成该证明后，下列系数可用更小的 $13/22$。本页保留系数 $2/3$ 的独立推导。

## 1. 定理

设二元变量的目标均值为 $p_i\in(0,1)$，另有任意实数 $a_i$。令
$$
 D_i=p_i(1-p_i)+a_i^2,\qquad
 \rho_i=\frac{a_i^2}{D_i},\qquad
 r_i=\frac{|a_i|}{D_i},\qquad c=\frac23.
$$
若
$$
 |a_i|\le\min(p_i,1-p_i),\qquad
 \boxed{\ \sum_i\rho_i+c\max_i r_i^2\le1\ },                   \tag{1}
$$
则同一个二元向量 $B$ 可以满足
$$
 \mathbb E B_i=p_i,\qquad
 \operatorname{Cov}(B_i,B_j)=-a_i a_j\quad (i\ne j).           \tag{2}
$$
允许 $a_i$ 有不同符号。常量坐标可在定理之外加入。这里没有规定二元变量的总数，尤其不能据此直接解决任意有限预算。

所需协方差为 $\operatorname{diag}D-aa^{\mathsf T}$，半正定的必要条件正好是 $\sum_i\rho_i\le1$。本结论在此以外支付 $c\max_i r_i^2$ 的余量。此前版本只得到 $c=24/25$。新的边界论证在两侧各选至多一个例外坐标，使用同一个四格分布同时处理各对二阶矩。全篇是解析工作证明。

## 2. 降到一张等式曲面

按坐标数归纳。零系数坐标独立抽取，负系数坐标先作二元翻转。于是可设 $0<a_i\le\min(p_i,1-p_i)$。此时 $0<r_i\le1$，令 $A_0=1/\max_i r_i$，$h_i=A_0 r_i$，所以 $0<h_i\le1$，至少一个 $h_i=1$。定义
$$
 f_i(A,p_i)=\frac{A-\sqrt{A^2-4h_i^2p_i(1-p_i)}}{2h_i},
 \qquad A\ge1 .
$$
原 $a_i$ 是 $f_i(A_0,p_i)$，因为
$$
 a_i(A_0-h_i a_i)=h_i p_i(1-p_i),\qquad
 h_i a_i/A_0=\rho_i\le1/2.
$$
条件 (1) 等价于 $\sum h_i f_i(A_0,p_i)+c/A_0\le A_0$。

固定 $h$ 后，让 $p$ 变遍整个单位立方体。取使
$\sum_i h_i f_i(A,p_i)+c/A\le A$ 的最小 $A\ge1$。这是连续函数，因左侧连续并随 $A$ 递减，右侧严格递增。以下记 $a_i=f_i(A,p_i)$。这些新参数仍满足 (1)，因为 $a_i\le\min(p_i,1-p_i)$ 且在正坐标上 $r_i=h_i/A$。原来的点上 $A\le A_0$。只须实现新参数，最后各坐标独立地以原系数与新系数之比保留原值，其余时候用同均值的独立伯努利变量刷新，即恢复原系数。

若有 $p_i$ 为 0 或 1，则该坐标恒定，其余坐标保留 (1)，由归纳假设完成。若立方体内部有 $A=1$，则 $\sum\rho_i\le1/3$，并有某 $h_i=1$，从而 $a_i=\min(p_i,1-p_i)$。第 5 节处理这整个边界。余下 $A>1$ 有
$$
 a_i(A-h_i a_i)=h_i p_i(1-p_i),\qquad
 \sum h_i a_i=A-c/A .                                      \tag{3}
$$

## 3. 二次检验的内点极小值

由有限维分离，只需对任何在二元点上非负的二次式
$F(B)=b+\ell^{\mathsf T}B+B^{\mathsf T}Q B$，证明
$$
 L(p)=b+\ell^{\mathsf T}p+p^{\mathsf T}Qp-a^{\mathsf T}Qa\ge0 .
$$
可设 $Q$ 对称且对角为零，平方项归入一次项。若某处为负，取充分小的 $\epsilon>0$，使 $L(p)-\epsilon\|p\|^2$ 的所有极小点仍有 $L<0$。由上节和第 5 节，这样的极小点必在开立方体内且 $A>1$。

以下在极小点处求导。沿任意方向 $v$ 用撇号表示导数，写
$$
 t_i=A-2h_i a_i>0,\quad d_i=h_i(1-2p_i)/t_i,\quad
 u_i=a_i/t_i,\quad T=\operatorname{diag}(d_i),\quad
 s=1+c/A^2+h^{\mathsf T}u .
$$
方程 (3) 光滑，$s>0$，且 $t_i^2=h_i^2(1-2p_i)^2+A^2-h_i^2$，故 $|d_i|<1$。两次微分得
$$
 \begin{aligned}
 a'&=Tv-u A',\qquad A'=h^{\mathsf T}Tv/s,\\
 a''_i&=-2g_i-u_i A'',\qquad
 g_i=[h_i(v_i^2-(a'_i)^2)+a'_i A']/t_i,\\
 s A''&=-2 h^{\mathsf T}g+2c(A')^2/A^3 .
 \end{aligned}
$$
此处的二阶项保留了 $c/A$ 的导数。定义
$$
 \lambda=\frac{u^{\mathsf T}Qa}{s},\quad
 l_i=\frac{(Qa)_i-\lambda h_i}{t_i},\qquad
 W=Q+2\operatorname{diag}(h_i l_i).
$$
直接得到
$$
 a^{\mathsf T}l=\lambda(1+c/A^2),\quad
 Wa=A l+\lambda h,\qquad a^{\mathsf T}Wa=2A\lambda .       \tag{4}
$$
因此恰有
$$
 \frac12 L''=v^{\mathsf T}Wv-
      (a'-aA'/A)^{\mathsf T}W(a'-aA'/A) .                   \tag{5}
$$
为核对，代入二阶导数后，右侧配方前为
$v^{\mathsf T}Wv-(a')^{\mathsf T}Wa'+2l^{\mathsf T}a'A'+2\lambda c(A')^2/A^3$。
由 (4) 及 $h^{\mathsf T}a'=(1+c/A^2)A'$，所有额外的 $(A')^2$ 系数刚好抵消。

## 4. 压缩与矛盾

令 $z=(u+a/A)/s$，则
$$
 B_*v=a'-aA'/A=(I-zh^{\mathsf T})Tv,\qquad
 0<h^{\mathsf T}z=\frac{h^{\mathsf T}u+1-c/A^2}{s}<1 .
$$
在内积 $\sum h_i v_i w_i/z_i$ 下，$I-zh^{\mathsf T}$ 自伴，特征值在 $[0,1]$，而 $T$ 严格压缩。因此 $B_*^j v\to0$。由 (5) 及极小点二阶条件，
$$
 v^{\mathsf T}Wv-(B_*v)^{\mathsf T}W(B_*v)\ge\epsilon\|v\|^2 .
$$
向量依次取 $B_*^j v$ 并求和，得 $W$ 正定。由 (4)，$\lambda>0$。对 $W$ 使用 Cauchy，
$$
 (A l_i+\lambda h_i)^2=(Wa)_i^2
 \le W_{ii}\,a^{\mathsf T}Wa=4A\lambda h_i l_i .
$$
故 $A l_i=\lambda h_i$ 对每个 $i$ 成立。于是
$a^{\mathsf T}l=\lambda(1-c/A^2)$，与 (4) 矛盾。这排除了负的极小值。

## 5. $A=1$ 的边界与两组互斥事件

在开立方体内各个 $a_i>0$。写
$$
 u_i=p_i/a_i,\quad v_i=(1-p_i)/a_i,\quad
 u_i,v_i\ge1,\quad \rho_i=1/(1+u_iv_i).
$$
只需构造有界实变量 $Y_i\in[-u_i,v_i]$，使 $\mathbb E Y_i=0$，不同坐标的 $\mathbb E Y_iY_j=-1$。给定这些变量后，按 $p_i+a_iY_i$ 独立抛币即可。反过来，若已有所需二元律，取 $Y_i=(B_i-p_i)/a_i$ 就给出这样的有界变量。

从空的两组 $I,J$ 和 $t=s=0$ 开始。始终记
$$
 t=\sum_{i\in I} t_i,\quad t_i=1/(1+v_i),\qquad
 s=\sum_{j\in J}s_j,\quad s_j=1/(1+u_j).
$$
逐个从尚未取走的标签中选择符合任一条件者，直至无法继续。

* 若 $(1-3s)u_i\le1$，允许把 $i$ 归入 $I$。
* 若 $(1-3t)v_i\le1$，允许把 $i$ 归入 $J$。

若两种操作均可，任选一种。由于某端点等于 1，至少取走一个标签。不变量为
$$
 t+s-3ts\le\sum_{i\in I\cup J}\rho_i,\qquad 0\le t,s\le1/3.  \tag{6}
$$
例如增加 $I$ 时，左侧增加 $(1-3s)t_i\le\rho_i$，因为 $(1-3s)(1+u_i v_i)\le1+v_i$。操作前若还有标签，已花总量严格小于 $1/3$，所以 $s<1/3$。用新的总量仍不超过 $1/3$ 即得新 $t\le1/3$。增加 $J$ 对称。余集 $R$ 若非空就有
$$
 u_i>1/(1-3s),\quad v_i>1/(1-3t),\qquad
 \sum_{i\in R}\rho_i\le(1-3t)(1-3s)/3.                       \tag{7}
$$

两组各取至多一个标签。记两组是否取到标签为 $(U,V)$，记 $P=1-t-s+2ts$。同时定义信号 $X$。

| $(U,V)$ | 概率 | $X$ |
|---|---|---|
| $(0,0)$ | $P$ | $x=(t-s)/P$ |
| $(1,0)$ | $t(1-2s)$ | $-1/(1-2s)$ |
| $(0,1)$ | $s(1-2t)$ | $1/(1-2t)$ |
| $(1,1)$ | $2ts$ | 0 |

若 $U=1$，按 $t_i/t$ 选择组内标签。若 $V=1$，按 $s_j/s$ 选择。给定 $(U,V)$ 时两次选择相互独立。零概率的分支略去。令 $I_i,J_j$ 为单个标签入选的指示，取
$$
 Y_i=I_i/t_i-1\quad(i\in I),\qquad
 Y_j=1-J_j/s_j\quad(j\in J).
$$
均在规定范围内且均值为 0。同组因互斥而乘积期望为 $-1$。跨组用 $\mathbb E I_iJ_j=2t_is_j$ 得到同样结论。由表有 $\mathbb E X=0,\mathbb E UX=-t,\mathbb E VX=s$，故 $\mathbb E Y_iX=-1$ 对两组所有坐标成立。

若 $R$ 为空，证明已毕。否则令
$$
 L^2=\frac{1+\mathbb E X^2}{P}
     =x^2+\frac{1+t/(1-2s)+s/(1-2t)}P .
$$
对 $i\in R$，除 $(0,0)$ 外的各格取 $Y_i=X$，由 (7) 合法。在 $(0,0)$ 这一格取 $Y_i=x+L Z_i$，其中 $Z_i$ 均值为零，不同指标乘积期望为 $-1$，区间为
$$
 [-u_i',v_i'],\qquad u_i'=(u_i+x)/L,\qquad v_i'=(v_i-x)/L .
$$
如此对余集内的不同坐标有 $\mathbb E Y_iY_j=\mathbb E X^2-PL^2=-1$，对已经取走的坐标仍保留与 $X$ 的乘积矩。以下核对可在严格更少标签上调用归纳。

### 5.1 余集不等式

对 $0\le t,s<1/3$ 有
$$
 \left(\frac1{1-3s}+x\right)^2\ge L^2,\qquad
 1-(1-3t)x\ge (1-3t)(1-3s)L^2 .                              \tag{8}
$$
两条式子还可互换 $t,s$ 并令 $x\mapsto-x$。由于 $|x|<1$，有 $u_i',v_i'\ge1$。假定 $x\ge0$，由 $L^2-x^2\ge1$ 及 (7)，
$$
 \begin{aligned}
 L^2+(u_i+x)(v_i-x)
 &\ge 1+u_iv_i[1-(1-3t)x]\\
 &\ge (1+u_iv_i)(1-3t)(1-3s)L^2.
 \end{aligned}
$$
第二步还用了 (8) 左边不超过 1。若 $x<0$，交换两组即可。于是 $\sum_{i\in R}1/(1+u_i'v_i')\le1/3$。取 $p'_i=u_i'/(u_i'+v_i')$、$a'_i=1/(u_i'+v_i')$，则 $r_i'=(u_i'+v_i')/(1+u_i'v_i')\le1$，故 (1) 成立。归纳所得二元律转回 $Z$ 即可。

**(8) 的纯整数证法。** 令 $t=z/(1+3z),s=w/(1+3w)$，并写
$$
 A_1=1+3z,\ B_1=1+3w,\ M=1+2z+2w+5zw,\ U_0=(1+z)(1+w),
 \quad D=A_1 B_1 U_0+z B_1^2(1+z)+w A_1^2(1+w).
$$
有 $P=M/(A_1B_1),\ x=(z-w)/M,\ L^2-x^2=D/(MU_0)$。把两式左减右分别乘 $MU_0$ 和 $A_1B_1M^2U_0$。所得多项式按 $z$ 次数为行、$w$ 次数为列，从零次开始的系数矩阵依次为
$$
 \begin{pmatrix}
 0&2&17&33&18\\0&6&65&126&63\\0&0&44&93&45
 \end{pmatrix},\qquad
 \begin{pmatrix}
 0&2&14&30&18\\0&12&89&202&129\\5&64&305&596&366\\
 17&158&565&892&480\\12&108&351&480&225
 \end{pmatrix}.
$$
均为非负数。(8) 得证。独立的[整数展开与信号复算](audit_score.py)还包括 441 对参数和 256 组有理变量的逐对矩检查。

### 5.2 保留的旧证法，仅适用于 $c=24/25$

只在本节把各个坐标翻到较小概率，记新的均值为 $q_i\in(0,1/2]$，相应系数记为有符号的 $v_i$。令
$$
 H=\{i: |v_i|\ge q_i/2\},\qquad S=\sum_{i\in H}q_i .
$$
由第 2 节，至少一个 $|v_i|=q_i$，故 $H$ 非空。又 $v_i^2/[q_i(1-q_i)+v_i^2]\ge q_i/4$ 在 $H$ 上成立，所以 $S\le4/25$。

先在 $H$ 内抽一个至多含两个标签的集合 $J$。对每对 $i\ne j$ 赋予双点事件概率 $P_{ij}=q_i q_j-v_i v_j\in[0,2q_i q_j]$，单点概率 $s_i=q_i-\sum_{j\ne i}P_{ij}\ge q_i(1-2S)$，空集概率 $P_0\ge1-S$ 补足。定义信号
$$
 X(J)=
 \begin{cases}
 0,& |J|=2,\\
 -v_i/s_i,& J=\{i\},\\
 (\sum_{i\in H} v_i)/P_0,& J=\varnothing .
 \end{cases}
$$
则 $\mathbb E X=0,\ \mathbb E[\mathbf1_{i\in J} X]=-v_i$。定义
$$
 L=\sqrt{(1+\mathbb EX^2)/P_0}.
$$
有 $|X|\le25/17$，空集信号 $|X_0|\le4/21$，并且
$$
 \mathbb E X^2\le S/(1-2S)+S^2/(1-S),\qquad L\le4/3 .       \tag{6}
$$
最后一式直接取 $S=4/25$ 向上估计。

给定 $J$ 后，在剩余坐标上使用均值 $q_i+v_i X$，这些量在 $[0,1]$，因为 $|v_i|<q_i/2$ 且 $q_i\le1/2$。非空事件时独立抽。空集时要求用新参数
$$
 \hat q_i=q_i+v_i X_0,\qquad \hat v_i=L v_i .
$$
它们仍满足 (1)。事实上 $\min(\hat q_i,1-\hat q_i)\ge(19/21)q_i$，有 $|\hat v_i|/\min(\hat q_i,1-\hat q_i)\le14/19$。均值翻到较小侧后，用 $z/(1-p+p z^2)\le2z/(1+z^2)$ 对 $0\le z\le1,\ p\le1/2$ 成立，得到
$$
 \max\hat r_i\le\frac{2(14/19)}{1+(14/19)^2}=\frac{532}{557}.
$$
又 $\hat q_i(1-\hat q_i)\ge(19/21)^2 q_i(1-q_i)$ 且 $L\ge1$，故
$$
 \sum\hat\rho_i+c\max\hat r_i^2
 \le\frac1{25}\left(\frac{28}{19}\right)^2
       +\frac{24}{25}\left(\frac{532}{557}\right)^2<1 .
$$
因此在空集事件上用严格较少标签的归纳假设即可。余下两标签的协方差为
$(\mathbb E X^2-P_0 L^2)v_i v_j=-v_i v_j$。跨组协方差由信号的一阶矩得到，组内部分由双点事件给出。至此归纳完成。

## 6. 与全表的距离

在形式极限 $1/n=0$ 的单锚点低标签问题中，$p_i=t_i-h_i$、$a_i=h_i$、$D_i=bt_i$，故 (1) 成为 $\sum_i t_i g_i^2/b+(2/3)\max_i(g_i/b)^2\le1$，其中 $g_i=h_i/t_i$。它给出无需最小质量假设的充分条件。有限预算的低标签另有 $-(b/n)tt^{\mathsf T}$，还要保证计数总和不超预算。有限预算中可在两候选方法的条件二元步骤使用本定理。临界等号处一般不能直接丢掉 (1) 的余量。

[精确代数核验](audit_rank_one.py)对微分方程、配方、压缩以及边界概率表进行有理复算。
