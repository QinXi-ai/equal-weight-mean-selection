# 固定总数的二元联合分布与两个秩一项

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

## 1. 工作定理

设 $k\ge2$ 是整数，$0<\gamma\le1$。置
$$
 \lambda=\frac{k-1}{k-\gamma},\quad
 r=\lfloor k/\gamma\rfloor,\quad f=k/\gamma-r,\quad
 q=\gamma(1+f)/2,\quad w=\lambda q\gamma f .
$$
假定
$$
 1-2q+w\ge0,\qquad r=k\ \Longrightarrow\ 1-2q+w=0 . \tag{1}
$$
例如 $\gamma\le1/2$、$\gamma=1$ 或 $k/\gamma$ 为整数均适用。

给定任意个数 $m$ 的标签，$0\le p_i\le\gamma$，$\sum p_i=k$。若存在实数 $A\ge\gamma$ 满足
$$
 a_i=\frac{A-\sqrt{A^2-4p_i(\gamma-p_i)}}2,\qquad \sum_i a_i=A, \tag{2}
$$
则存在**同一个**二元向量 $B$ 的概率律，满足
$$
 \sum B_i=k,\qquad
 \mathbb E B_i=p_i,\qquad
 \mathbb E B_iB_j=\lambda(p_i p_j-a_i a_j)\quad(i\ne j). \tag{3}
$$
特别地，$\gamma=1$ 给出固定总数、非对角协方差为 $-a_i a_j$ 的结论。一般时非对角协方差为 $-(1-\lambda)p_i p_j-\lambda a_i a_j$。式 (2) 使用较小根。定理的前提可以直接判定，因为左侧的和随 $A$ 不增，而右侧严格递增。解存在当且仅当 $\sum_i\min(p_i,\gamma-p_i)\ge\gamma$。若存在则解唯一，且关于 $p$ 连续。

## 2. 二次式与内部极小值

令 $\mathcal P$ 为满足前提的 $p$ 的集合。它是紧多面体。记 $\mathcal L_p$ 为用 (3) 代入二元多项式的线性泛函，常数 1 取 1，$B_i^2$ 按 $B_i$ 处理。对每个 $i$ 有
$$
 \sum_{j\ne i}\mathcal L_p(B_iB_j)
 =\lambda[p_i(k-p_i)-a_i(A-a_i)]=(k-1)p_i .
$$
因此可以在二次式中加上 $(\sum B_i-k)$ 乘任意仿射式而不改变泛函的值。用有限维分离，只要证明任何在总数为 $k$ 的二元点上非负的二次式 $F$ 都有 $\mathcal L_p(F)\ge0$。

反设某处取负。取充分小的 $\epsilon>0$，在 $\mathcal P$ 上极小化
$$
 \mathcal L_p(F)-\epsilon\sum_i p_i^2. \tag{4}
$$
选择 $\epsilon$ 使每个极小点都有 $\mathcal L_p(F)<0$，例如使 $\epsilon m$ 小于已知负值的绝对值。先讨论极小点满足 $A>\gamma$ 的情形。固定其中所有 $p_i=0,\gamma$ 的坐标。其余指标记为 $I$，$a_i>0$，且 $A=\sum_I a_i$。至少有三个这样的指标，因为 $a_i\le\gamma/2$。任意足够小的零和扰动都可在 $I$ 上双向进行，式 (2) 由隐函数定理给出光滑函数。固定指标的 $a_i=0$ 始终为零。

在该面上，把 $\mathcal L_p(F)$ 写成仿射函数加
$$
 \lambda(p_I^\mathsf T Qp_I-a_I^\mathsf T Q a_I),
$$
其中 $Q$ 对称且对角为零。固定坐标与活动坐标之间的项均为仿射。加上 $2(\sum_i B_i-k)\sum_{i\in I}z_i B_i$，化简平方项后，$Q_{ij}$ 在不同的活动指标上增加 $z_i+z_j$。因此 $Q a_I$ 改变
$$
 \operatorname{diag}(A-2a_i) z+\mathbf1\, a_I^\mathsf T z .
$$
此映射可逆。事实上 $A-2a_i>0$，先除以对角再乘 $a_I^\mathsf T$ 即知核为零。故可在极小点处选取一个固定表示，使
$$
 Q a_I=0 . \tag{5}
$$
此后不随扰动更改表示。

令 $v$ 是活动坐标上的零和向量，$Jv$ 表示 $a_I$ 沿此方向的导数。由 (4) 的二阶必要条件和 (5)，
$$
 v^\mathsf T Qv-(Jv)^\mathsf T Q(Jv)\ \ge\ (\epsilon/\lambda)\|v\|^2 . \tag{6}
$$
二阶导数中含 $a_I''$ 的项因 (5) 消失。以下证明 (6) 不可能。

## 3. 一个严格压缩的线性算子

只写活动坐标。令
$$
 t_i=A-2a_i,\quad r_i=\frac{\gamma-2p_i}{t_i},\quad
 u_i=\frac{a_i}{t_i},\quad R=\operatorname{diag}(r_i),\quad h=1+\sum u_i.
$$
有 $t_i^2=(\gamma-2p_i)^2+A^2-\gamma^2$，所以 $\max_i|r_i|<1$。微分 $a_i(A-a_i)=p_i(\gamma-p_i)$ 和 $\sum a_i=A$ 得
$$
 dA=r^\mathsf T v/h,\qquad Jv=R v-u\,dA .
$$
将 $Jv$ 沿 $a$ 投回零和空间 $\mathcal H$，置
$$
 B_*v=Jv-(a/A)dA=(I-z\mathbf1^\mathsf T)R v,\qquad
 z=(u+a/A)/h .
$$
由 (5)，在 (6) 中可用 $B_*v$ 替代 $Jv$。向量 $z$ 每项严格为正且和为 1，故 $I-z\mathbf1^\mathsf T$ 是内积 $\sum_i v_i w_i/z_i$ 下到 $\mathcal H$ 的正交投影。$R$ 在同一内积的算子范数小于 1，所以 $B_*^j v\to0$。对 (6) 依次代入 $B_*^j v$ 并求和，得到
$$
 v^\mathsf T Qv\ge(\epsilon/\lambda)\|v\|^2\qquad(v\in\mathcal H).
$$
但 $\mathbf e_i-a/A$ 是非零的零和向量，由 (5) 和 $Q_{ii}=0$，它的二次型为零。矛盾。故 (4) 的极小值只能在 $A=\gamma$ 上取得。

## 4. 边界上的实际概率律

当 $A=\gamma$，每个 $a_i=\min(p_i,\gamma-p_i)$。把坐标分为小组和大组，分别满足 $p_i=a_i$ 和 $p_i=\gamma-a_i$。中点可任选。设大组有 $l$ 个坐标，$u=\sum_{\rm small} a_i/\gamma\in[0,1]$。于是
$$
 k/\gamma=l-1+2u.
$$
小组内的不同标签乘积为 0，大组内为 $\lambda\gamma(\gamma-a_i-a_j)$，跨组为 $\lambda a_i(\gamma-2a_j)$，其中 $i$ 小、$j$ 大。因此在固定两个组和各自的 $a$ 总和后，全部目标矩对每一组的向量分别仿射。每组的参数在 $[0,\gamma/2]$ 的固定和切片中。其顶点至多有一个坐标严格介于两个端点之间。对两个切片独立作凸分解，足以解决一对顶点。

忽略零坐标并允许把 $a_i=\gamma/2$ 的坐标归入任一组。顶点的非零结构如下。

* 若 $0<u<1/2$，小组有一个非零 $a=\gamma u$，大组有一个 $a=\gamma/2$ 和一个 $a=\gamma(1/2-u)$，其余 $a=0$。把中点划给小组。
* 若 $1/2<u<1$，小组有 $a=\gamma/2,\gamma(u-1/2)$，大组有 $a=\gamma(1-u)$，其余 $a=0$。
* 当 $u=0,1/2,1$，总共恰有两个中点，非零的其余坐标全为 $p_i=\gamma$。指定一个中点为下文的单个标签。

三种情形均化为 $r-1$ 个普通标签 $p_i=\gamma$、一组小标签总均值 $q$、一个单独标签均值 $q$。小组内至多取一个。令 $I,J$ 为小组计数和单独标签的指示，取
$$
 \Pr(1,1)=w,\quad \Pr(1,0)=\Pr(0,1)=q-w,\quad
 \Pr(0,0)=1-2q+w .
$$
式 (1) 和 $0\le w\le q$ 保证合法。若 $I=1$，按小标签的 $p_i/q$ 选一个，独立于 $J$。在 $r-1$ 个普通标签中均匀选 $k-I-J$ 个。该数非负，且不超过 $r-1$，因为 $r\ge k$，在 $r=k$ 时 (1) 排除了 $(0,0)$。

小标签和单独标签的乘积矩为 $\lambda p_i\gamma f$，与 (3) 相同，因为单独标签满足 $\gamma-2a_j=\gamma f$。其他矩由固定总数、普通标签的置换对称性及第 2 节的行和唯一确定。具体地，先由均值和求普通标签均值，再由每个特殊标签的行和求其与普通标签的乘积，最后由普通标签行和求其两两乘积。若只有一个普通标签，最后一步省略。故整个边界可实现，和第 2 节中的负极小值矛盾，定理得证。

## 5. 与整表的关系

令 $\beta=b/n,\ \alpha=1+\beta,\ \gamma=\alpha-b,\ \lambda=1/\alpha$。对低标签取
$$
 p_i=\mu(x_i),\qquad a_i=\alpha x_i-p_i .
$$
则 $a_i(b-a_i)=p_i(\gamma-p_i)$，且相异标签的目标乘积为 $\lambda(p_i p_j-a_i a_j)$。若 $0\le x_i\le\theta$，则 $p_i\le\theta<\gamma$，$a_i\ge0$，且 $b-2a_i>0$。最后一点由 $p_i( \gamma-p_i )\le\gamma^2/4<b^2/4$ 及在零点取较小根的连续性得到。这里 $k=n$，式 (2) 中的 $A$ 取 $b$。

只要能把其余标签分成若干临时二元标签使 (2) 完整成立，分组后就有真实的联合矩。此举要求全部低标签的 $\sum a_i\le b$。在单锚点的困难区域，$\sum a_i$ 可以超过 $b$，所以这一结论还没有给出全表上界。下文另行研究带锚点的扩展。

[有理核验](audit_fixed_size.py)检查二次式表示、投影、边界混合和原始低标签公式。内部的极小值排除是解析论证。
