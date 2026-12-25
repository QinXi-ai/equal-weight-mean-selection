# 在保持计数支撑的条件下传递二阶矩

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

固定标签数 $s$，可用的二元向量组成任意非空集合 $\mathcal B\subseteq\{0,1\}^s$。例如允许 $\sum B_i\le n$。取三个参数 $A>\gamma>0,\lambda>0$，定义
$$
 a(y)=\frac{A-\sqrt{A^2-4y(\gamma-y)}}2,\qquad
 U_{ij}(p)=\lambda[p_i p_j-a(p_i)a(p_j)]\quad(i\ne j).
$$
对角元按 $U_{ii}=p_i$ 处理。以下不需要 $a(y)\ge0$。称一组参数在指定的立方体上可实现，是指对每个边际向量 $p$，都有支撑在同一指定集合 $\mathcal B$ 内的概率律实现这些一、二阶矩。

## 1. 沿一条显式曲线传递

**工作定理。** 固定 $q\in(0,1]$，常数 $c<1/2$ 与 $U_*>0$。在闭区间 $A_1\le A\le A_0$ 内令
$$
 \gamma=q+c(1-c)A^2/q,\qquad
 \lambda=\frac{U_*}{q^2-c^2A^2}.                              \tag{1}
$$
要求 $A>\gamma>0$ 且分母为正。若 $A_1$ 在 $[0,q]^s$ 上可实现，则整个区间在这个立方体上都可实现。总预算限制保留，因为证明从头至尾只用 $\mathcal B$ 上的分离二次式。若端点 $A_1=\gamma(A_1)$，其余处仍有严格不等式，则相同结论成立。

在整段上 $a(q)=cA$，最高边际两两相遇的概率保持 $U_*$。特别地，当 $\lambda,\gamma$ 不动而 $A$ 增大时，在 $[0,\gamma]^s$ 上的可实现性始终保留，这是 $c=0$ 的情形。对 $c\ne0$，两个形状参数和相遇概率的系数会同时改变。

## 2. 两个精确的微分式

考虑在 $\mathcal B$ 上非负的二次式，用 $B_i^2=B_i$ 化简到
$F(B)=b+\ell^\mathsf T B+B^\mathsf T Q B$，其中 $Q$ 对称且对角为零。代入指定矩，
$$
 L=b+\ell^\mathsf T p+\lambda(p^\mathsf T Qp-a^\mathsf T Qa).
$$
这里及下文的 $a$ 不带参数时是各坐标 $a(p_i)$ 组成的向量。记
$$
 t_i=A-2a_i,\quad D=\operatorname{diag}\{(\gamma-2p_i)/t_i\},\quad
 w_i=2(Qa)_i/t_i,\qquad W=Q+\operatorname{diag}w .
$$
由 $t_i^2=(\gamma-2p_i)^2+A^2-\gamma^2$，有 $\|D\|<1$。
由 $a_i(A-a_i)=p_i(\gamma-p_i)$ 两次求导，有
$$
 \frac{\nabla_p^2 L}{2\lambda}=W-DWD,\qquad Wa=A w/2 .        \tag{2}
$$
具体地，$a_i'=D_{ii}$，$t_i a_i''=-2(1-D_{ii}^2)$，而 $D$ 的非对角项均为零。若 $L$ 对某些自由坐标 $I$ 的 Hessian 半正定，对应的主块 $W_{II}$ 也半正定。事实上把 (2) 在该主块上左右同乘 $D_{II}^j$ 并从 $j=0$ 求和即可。

保持 $p$ 固定，沿任意光滑参数轨道，以点表示轨道导数。用实函数 $u,v,z$ 写成
$$
 \dot\lambda=-u\lambda,\qquad \dot\gamma=u\gamma-vA,\qquad
 \dot A=A(u-z)/2,\qquad
 C=\begin{pmatrix}u&-v\\-v&z\end{pmatrix}.
$$
则对每个 $p$ 都有第二个恒等式
$$
 \boxed{\quad
 \dot L/\lambda=-\operatorname{tr}\left(W
       [\,p\ \ a\,] C [\,p\ \ a\,]^\mathsf T\right).\quad}      \tag{3}
$$
证明用 $t_i\dot a_i=p_i\dot\gamma-a_i\dot A$ 和
$$
 p^\mathsf T Qp-a^\mathsf T Qa
    =p^\mathsf T Wp-\gamma w^\mathsf T p+(A/2)w^\mathsf T a .
$$
代入并使用 (2) 的第二式即可。特别地，$u=1,v=r,z=r^2$ 时，右边就是
$-(p-ra)^\mathsf T W(p-ra)$。$r$ 可以为负。

## 3. 极小值原理

令参数沿时间从 $A_0$ 走向 $A_1$，取 $C\succeq0$。只要在 $p_i=0,q$ 两端都满足
$$
 C(p_i,a_i)^\mathsf T=0,                                      \tag{4}
$$
就可以从终点的可实现性推出起点的可实现性。若起点有某个 $F$ 使 $L<0$，在时间区间 $[0,T]$ 和立方体上极小化 $L-\epsilon t$。取 $\epsilon>0$ 使得原来的负值严格小于 $-\epsilon T$，故极小值不在终点。极小点在所有未碰边界的坐标 $I$ 上满足二阶必要条件。由 (2)，$W_{II}\succeq0$。由 (4)，(3) 右边只用这个主块，所以固定 $p$ 的时间导数 $\dot L\le0$，与 $\dot L\ge\epsilon$ 矛盾。若所有坐标都碰到边界，(3) 直接给 $\dot L=0$。最后用有限维凸分离得到所需联合律。该证明也允许终点只有连续性。

对 (1)，令 $\dot A=-A/2$。记 $D_0=q^2-c^2A^2>0$，取
$$
 (u,v,z)=\frac1{D_0}(c^2A^2,cAq,q^2).
$$
直接求导给出第 2 节的轨道方程。$C$ 是半正定秩一矩阵，且 $a(0)=0$、$a(q)=cA$，故 (4) 成立。至此证明第 1 节。相同证明可用于固定矩形域，只要各坐标端点分别满足 (4)。

## 4. 对阈值矩的意义

给定 $n,b$，写 $\beta=b/n,\alpha=1+\beta$。取 $A_0=b,\gamma_0=\alpha-b,\lambda_0=1/\alpha$。在低目标区间 $[0,\theta]$ 上，$p=\mu(t)$ 单调地把该区间映满 $[0,\theta]$，$a=\alpha t-p$，相异标签的目标乘积正是 $U$。在 (1) 中取
$$
 q=\theta,\qquad c=\frac{\theta}{n},\qquad U_*=\theta(1-b).
$$
于是只要在沿 (1) 降低 $A$ 后的某一点能统一实现二元低标签矩，就可以回到原问题。若相应条件只在低标签数不超过预算时成立，也不会自动获得其余标签数的结论。

**限制。** 本定理允许从更强的负相关传回较弱的负相关。它不保证一直走到 $A=\gamma$ 时仍有概率律。例如在该端点，边际都等于 $\gamma/2$ 的二元变量两两相遇概率为零，必须满足 $s\gamma/2\le1$。另一个困难是不同齐次目标同时达到相邻层等号时，任何能保持两个不同非零比值 $p/a(p)$ 的半正定 $C$ 都只能为零。由此不能把导数恒等式当作全表证明。
