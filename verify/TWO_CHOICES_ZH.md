# 一般正单纯形起点的尖锐首项

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

## 1. 工作定理

用 $T_n$ 表示最小维数，使所有 $d\ge T_n$ 都有
$$
 C(d,n)=\frac{d+1-n}{nd}.
$$
此处允许任意实质量和任意欧氏几何。以下给出一个构造性工作证明，
$$
 \boxed{\quad
 T_n=\tfrac12 n^{3/2}+O\!\left(n^{5/4}\sqrt{\log n}\right).
 \quad}\tag{1}
$$
特别地 $T_n/n^{3/2}\longrightarrow 1/2$。这个结果只确定一般起点的首项。还未推出每个 $n$ 的准确起点，也未推出全部起点之前的相邻层上界。

下界只用相邻层见证。令 $p=j+1$，对 $2\le p\le n-1$，$d\ge2n-1$，把正单纯形系数 $(d+1-n)/d$ 代入相邻层较小根的二次式，得其不小于相邻层系数的充要条件为
$$
 d\ge n-1+p+\sqrt{(n-1)p(n-p)}.
$$
详见[两种质量笔记第 5 节](TWO_MASS_ALL_BUDGETS_ZH.md)。仅取 $p=\lfloor n/2\rfloor$ 已给出所需首项，不依赖该笔记的两质量上界。

上界使用 [连续阈值构造](THRESHOLD_LIFT_ZH.md) 第 1 至 3 节。记
$$
 m=d+1,\quad \theta=n/m,\quad \eta=(n-1)/(m-1),\quad
 c=\theta\eta,\quad b=1-\eta,\quad \rho=n/(m-n).
$$
设 $n$ 足够大，
$$
 h_n=n^{-1/4}\sqrt{\log n},\qquad
 m\ge(1/2+C h_n)n^{3/2} \tag{2}
$$
其中绝对常数 $C$ 最后取足够大。以下所有大 $O$ 常数均能与 $m,n,C$ 无关，只使用 $\theta\le 2/\sqrt n$。涉及谱余量时，先固定辅助常数，再选 $C$，最后令 $n$ 充分大。

## 2. 低标签的两个参数

取 $L=\lceil h_n^{-1/2}\rceil$，在 $[0,\theta]$ 等距作 $L+1$ 条切线。端点 $(\theta,\eta)$ 可以并入权重为零的高标签，零端点按[三端点笔记第 1 节](CLUSTER_ZH.md)由第一条切线上的正端点恢复。只需处理相邻切线的交点。

对交点标签 $i$，把伯努利计数目标和辅助矩参数写成
$$
 a_i=x_i/\theta,\quad f_i=z_i/\eta,\quad
 y_i=(a_i+f_i)/2,\quad D_i=(a_i-f_i)/(2\rho).
$$
若交点来自归一化切点 $l,j$，两者相差 $1/L$，令 $v=1-\theta(l+j)$。直接代入切线公式得
$$
 \begin{aligned}
 y_i-D_i&=(1-2\theta)lj/v,\\
 1-y_i-D_i&=(1-l)(1-j)/v,\\
 D_i-y_i(1-y_i)-\rho^2D_i^2&=(1-2\theta)(j-l)^2/(4v^2).
 \end{aligned}\tag{3}
$$
因此 $0\le D_i\le\min(y_i,1-y_i)$，$y_i,1-y_i\ge1/(4L)$ 对充分大的 $n$ 成立。为看最后一个下界，可用
$D_i=(1-\theta)(l+j-2lj)/(2v)$，其中 $l+j-2lj$ 在这个等距网格上最小为 $1/L$。又因 $D_i\le2y_i(1-y_i)$，由平方差公式得到
$$
 \frac{D_i^2}{y_i(1-y_i)}\le\frac14+O(h_n).\tag{4}
$$
这一步决定了首项常数。只有一个中间点的粗网格在右边给出的是 1。

记低标签集合为 $I$，高标签集合为 $H$，真实高标签比例 $w$ 固定。$e_i$ 为原标签空间的单位向量。对低标签定义
$$
 R_i=e_i-w,\qquad B_i=w+y_iR_i,\qquad U_i=D_iR_i .
$$
对高标签 $g$ 设 $B_g=e_g$，$U_g=0$。用 $P=\sum B_\ell$、$D_{\rm sum}=\sum U_\ell$ 表示总向量。目标参数满足
$$
 x=\theta(P+\rho D_{\rm sum}),\quad z=\eta(P-\rho D_{\rm sum}),\quad
 \mu=\theta(P+D_{\rm sum}/(m-1)).
$$

令 $\mathcal F=\mathbb E(KK^{\mathsf T}-\operatorname{diag}K)$，$V_w=\operatorname{diag}w-ww^{\mathsf T}$，记 $\operatorname{sym}(ab^{\mathsf T})=ab^{\mathsf T}+ba^{\mathsf T}$。要实现的虚拟阶乘矩等价于
$$
\begin{aligned}
 \mathcal F/c
 &=\sum_{\ell\ne j}B_\ell B_j^{\mathsf T}
   -\rho^2\sum_{i\ne j\in I} U_i U_j^{\mathsf T}\\
 &\quad+\sum_{i\in I}\left[
    D_i\operatorname{sym}(R_iw^{\mathsf T})-(1-y_i+D_i)V_w
    \right].
\end{aligned}\tag{5}
$$
前两个求和为有序对。核对时，低标签的 $(\mu_i-bx_i)/c=y_i-D_i$，高标签部分是各有一个单位再加 $\sum_i(1-y_i+D_i)w$。连续阈值构造中第 $i$ 个低点校正系数除以 $c$ 后为 $D_i-y_i(1-y_i)-\rho^2D_i^2$。把这些代入并展开各自的平方项即可得到 (5)。

## 3. 两个候选高标签与抽样位置

每个低标签 $i$ 独立地按 $w$ 有放回抽取两个候选 $g_{i1},g_{i2}$。允许两者相同。条件于全部候选，令
$$
 Y_i=(e_{g_{i1}}+e_{g_{i2}})/2,\quad
 r_i=e_i-Y_i,\quad b_i=Y_i+y_i r_i,\quad
 A_{ia}=\frac{D_i}2r_i-\frac{1-y_i}2(e_{g_{ia}}-Y_i).
$$
高位置的 $b_g=e_g$。每个低位置有三个可能的输出，即自己、候选一、候选二。即使两候选相同，也先在三个不同的输出格上做运算，再把它们映回原标签。下文中 $b_i,r_i,A_{ia}$ 在这三个输出格上的表示由同样的公式定义。特别地 $b_i$ 三个概率为 $y_i,(1-y_i)/2,(1-y_i)/2$，$A_{i1}$ 为
$$
 \big(D_i/2,-(1-y_i+D_i)/4,(1-y_i-D_i)/4\big),
$$
$A_{i2}$ 交换后两个格。

从 $m$ 个位置均匀无放回取 $n$ 个，记位置指示为 $S_\ell$。高位置若入样，直接输出自身。低位置若入样，按下文指定的联合律输出一个标签。于是总计数自动是 $n$，每个低标签只可能取 0 或 1。

记 $t=(n-2)/(m-2),\ u=1-t$。为候选 $g=g_{ia}$ 选择一个概率向量 $W_{ia}$，支撑在高位置 $g$ 和那些也把 $g$ 列为候选的其他低位置上，且不含 $i$。令
$$
 L_{ia}=(W_{ia}^{\mathsf T}S-t)/u,\qquad
 p_i=b_i+\sum_{a=1}^2A_{ia}L_{ia}.\tag{6}
$$
$p_i$ 是低位置 $i$ 入样后的条件输出概率。由 $-t/u\le L_{ia}\le1$，$t/u<1$ 和 (3) 可知每个格的概率都非负。第一格的最小值至少是 $y_i-D_it/u$，另外两个格的最小值至少是 $(1-y_i-D_i)(1-t/u)/4$。和为 1。

条件于 $i$ 入样，$\mathbb E L_{ia}=1/(m-1)$。条件于 $i,j$ 均入样，写 $\mathbb E_{ij}$ 表示该条件期望，则
$$
 \mathbb E_{ij}L_{ia}=W_{ia,j},\qquad
 \mathbb E_{ij}L_{ia} L_{jb}=W_{ia,j}W_{jb,i}
 +\frac{t}{u}\frac{(m-2)\langle W_{ia},W_{jb}\rangle-
 (1-W_{ia,j})(1-W_{jb,i})}{m-3}. \tag{7}
$$
这两式是剩余 $m-2$ 个位置的均匀抽样公式。单位置结果给出全部期望，平均候选后就是 $\mu$。

## 4. 配置对所需的平均协方差

对两个入样的不同低位置 $i,j$，设 $C_{ij}(S)$ 为给定抽样集合后两个三格输出向量的协方差矩阵。每个输出向量为三个单位向量之一。令 $\Delta_i=p_i-b_i$。要求
$$
 \mathbb E_{ij} C_{ij}(S)=-\rho^2D_iD_j r_i r_j^{\mathsf T}+F_{ij},\tag{8}
$$
其中
$$
\begin{aligned}
 F_{ij}={}&-\mathbb E_{ij} \Delta_i\Delta_j^{\mathsf T}\\
 &+\sum_a W_{ia,j}A_{ia}(e_{g_{ia}}-b_j)^{\mathsf T}
 +\sum_b W_{jb,i}(e_{g_{jb}}-b_i)A_{jb}^{\mathsf T}.
\end{aligned}\tag{9}
$$
第二行中，带正系数的 $e_g$ 确实是对方可输出的一格。若两格同名，可任选其中一格。每个 $F_{ij}$ 都是零行和、零列和，且取 $F_{ji}=F_{ij}^{\mathsf T}$。

**为何足够。** 先把每个输出格合并回原标签空间。对一对低位置展开 $p_i p_j^{\mathsf T}$ 并加 (8) 时，$\Delta_i\Delta_j^{\mathsf T}$ 项消失。由 (7)，单次扰动 $A_{ia}$ 乘到 $b_j$ 上的系数为 $W_{ia,j}$。式 (9) 把这个 $b_j$ 替换成 $e_{g_{ia}}$。若 $j$ 是高位置，有正系数时原来就有 $b_j=e_{g_{ia}}$。将 $j\ne i$ 全部相加，权重和为 1。因此固定候选后的阶乘矩除以 $c$ 等于
$$
 \sum_{\ell\ne j}b_\ell b_j^{\mathsf T}
 -\rho^2\sum_{i\ne j\in I}D_iD_j r_i r_j^{\mathsf T}
 +\sum_{i,a}\operatorname{sym}(A_{ia} e_{g_{ia}}^{\mathsf T}).\tag{10}
$$
不同低位置的候选独立，故前两项平均后就是 (5) 的前两项。每个位置的 $Y_i$ 均值为 $w$，协方差为 $V_w/2$，并且
$$
 \sum_a A_{ia}e_{g_{ia}}^{\mathsf T}
 =D_i r_iY_i^{\mathsf T}-(1-y_i)(\operatorname{diag}Y_i-Y_iY_i^{\mathsf T}).
$$
取期望再对称化，正好给出 (5) 的最后一行。这也解释了为什么用两个候选。只取一个候选并把所有剩余计数交给它，会多出 $(1-y_i-D_i)V_w$。

## 5. 选择影响范围，控制全部余项

设 $\delta=n^{-1/2}\log n=h_n^2$。对高位置 $g$，记 $N_g$ 为把 $g$ 列入候选的低位置集合，$s_g=|N_g|$。每个低位置至多属于两个集合。

* 若 $s_g\le\sqrt n$，则 $W_{ia}$ 只取高位置 $g$。当 $S_g=0$ 且 $|N_g\cap S|\le A\log n$ 时称该组可用。
* 若 $s_g>\sqrt n$，则 $W_{ia}$ 均匀分布在 $\{g\}\cup(N_g\setminus\{i\})$ 的 $s_g$ 个位置上。当 $|N_g\cap S|\le A s_g\delta$ 时称该组可用。

这里 $S$ 同时表示入样位置集合，$A$ 为足够大的绝对常数。入样低位置的两候选所在组均可用时称该位置可用，所有可用位置组成 $\mathcal A(S)$。这些额外区分只用于构造协方差。**所有**入样低位置始终使用 (6) 规定的条件边缘概率。

对任意一对低位置，记 $P_{ij}=\mathbb P_{ij}(i,j\in\mathcal A)$。有一致估计
$$
 P_{ij}=1-O(n^{-1/2}),\qquad
 \max_{i\in\mathcal A}\|p_i-b_i\|_\infty=O(\delta).\tag{11}
$$
证明如下。指定 $i,j$ 入样后，一组中除二者以外的入样数达到 $k$ 的概率至多
$\binom{s_g}k t^k\le(e s_g t/k)^k$，因为任意 $k$ 个剩余位置一起入样的概率至多为 $t^k$。在两类阈值中分别减去两个指定位置，$A$ 取大后此上界都小于 $n^{-3}$。小组的高位置入样概率为 $t=O(n^{-1/2})$。每一对至多涉及四组，故第一式成立，不需要对全部组做并集界。第二式直接用两种 $W$ 的定义，小组可用时 $L_{ia}=-t/u$，大组时 $W_{ia}^{\mathsf T}S=O(\delta)$。

以下用 $\|\cdot\|_\infty$ 表示矩阵最大元素绝对值。在每个抽样集合上有
$$
 \max_{i\in\mathcal A}\ \sum_{j\in\mathcal A\setminus\{i\}}\|F_{ij}\|_\infty=O(\delta).\tag{12}
$$
逐项说明如下。

1. 对可用 $i$，每个 $W_{ia}$ 落在其余可用低位置上的总质量至多 $A\delta$。小组的这一质量是 0。反向求和 $\sum_{j\in\mathcal A,b}W_{jb,i}$ 也至多 $4A\delta$，因为低位置 $i$ 属于至多两个组，每个候选列表中同组至多出现两次。这处理 (9) 的第二行和 (7) 右侧的首项。
2. 对任意位置 $\ell$，$\sum_{j\in\mathcal A,b}W_{jb,\ell}=O(\log n)$。低位置已在上一步处理。高位置若在小组中，被可用低位置提名的次数至多 $2A\log n$。在大组中每次权重为 $1/s_g$。故对固定 $i,a$ 求和，$\sum_{j\in\mathcal A,b}\langle W_{ia},W_{jb}\rangle=O(\log n)$。乘以 (7) 中的 $O(t)$ 就是 $O(\delta)$。
3. 式 (7) 最后一项的绝对值逐对为 $O(t/m)$，每行至多 $n$ 项。各个 $A_{ia}$、$e_g-b_j$ 的元素绝对值至多 1。由此得到 (12)。

于是可把全部所需的条件协方差放在可用位置之间。具体地，若 $i,j\in\mathcal A$，请求
$$
 C_{ij}(S)=-\rho^2 D_iD_j r_i r_j^{\mathsf T}+G_{ij},\qquad
 G_{ij}=\frac{F_{ij}-(1-P_{ij})\rho^2D_iD_j r_i r_j^{\mathsf T}}{P_{ij}} .\tag{13}
$$
否则令 $C_{ij}(S)=0$。取 $\mathbb E_{ij}$ 即得 (8)。因 $n\rho^2=O(1)$，由 (11) 和 (12)，
$$
 \max_{i\in\mathcal A}\sum_{j\in\mathcal A\setminus\{i\}}\|G_{ij}\|_\infty\le C_0 h_n^2\tag{14}
$$
对绝对常数 $C_0$ 成立。每个 $G_{ij}$ 仍为零行和、零列和。

## 6. 余项的概率实现

这里和下一节固定 $S$ 与所有候选。不可用位置按 (6) 独立取样，并独立于其他位置。只需在可用位置上构造联合律。由 (3) 和 (11)，每个 $p_i$ 的三个输出概率都至少为 $\zeta=1/(16L)$。

设 $\omega=K h_n$，$K$ 为足够大的绝对常数。取混合权重 $\omega$ 来实现余项 $G_{ij}/\omega$，条件均值仍为 $p_i$。在 $[0,1]$ 上给每对 $i,j$ 分配一个长度
$$
 \ell_{ij}=\|G_{ij}\|_\infty/(\omega\zeta^2)
$$
的可测集合。要求有共同端点的边所占集合互不相交。由 (14) 和 $L^2=O(1/h_n)$，选 $K$ 足够大可使每个顶点关联的总长度不超过 $1/2$。逐边贪心即可分配，因为两端已占用长度之和至多 $1-2\ell_{ij}$。零长度边忽略。

抽一个均匀数，它命中的边形成匹配。每条命中边用联合表 $p_i p_j^{\mathsf T}+G_{ij}/(\omega\ell_{ij})$，其余位置独立。各对和未匹配位置相互独立。联合表非负，且行和、列和正确。积分即得期望协方差 $G_{ij}/\omega$。

## 7. 共有的负相关项

以剩余权重 $1-\omega$ 实现 (13) 的第一项除以 $1-\omega$。先只做二元事件，取值 1 表示输出自身，0 表示在两个候选中等概率选择。最后再独立修正每个位置的边缘概率。

**分组二元引理。** 假定有至多 $n$ 个位置，参数 $(y_i,D_i)$ 来自上述 $L$ 类。记
$$
 \Lambda=\frac{\rho^2}{(1-\omega)^3}.
$$
若对于某个固定 $c_0>0$，
$$
 n\Lambda\max_i\frac{D_i^2}{y_i(1-y_i)}\le1-c_0 h_n,\tag{15}
$$
则对充分大的 $n$ 存在二元变量 $Z_i$，其均值为 $y_i$，不同位置的协方差为 $-\Lambda D_i D_j$。

**证明。** 合并参数相同的位置，在每个非空组内用额外虚拟位置补到至少 $N_*=\lceil L^4\rceil$ 个，组大小记为 $N_a$。事件构造完毕后把补入的位置忘掉。总位置数至多 $n+L N_*=n+o(nh_n)$。组计数的目标均值为 $N_a y_a$，目标协方差为
$$
 V=\operatorname{diag}\{N_a[y_a(1-y_a)+\Lambda D_a^2]\}
        -\Lambda vv^{\mathsf T},\qquad v_a=N_aD_a.
$$
由加权 Cauchy 不等式与 (15)，
$$
 V\succeq (c_0 h_n/2)\operatorname{diag}\{N_a y_a(1-y_a)\}\succeq I/4
$$
对充分大的 $n$ 成立。末式用 $h_n N_*/L$ 趋于无穷。取中心实向量为均值加 $(V-I/4)^{1/2}$ 乘以独立公平正负号向量。第 $a$ 坐标偏离均值至多 $\sqrt{L V_{aa}}\le\sqrt{L N_a}$，而两端距离至少 $N_a/(4L)$。由 $N_a\ge L^4$ 可知这些实坐标都在 $[0,N_a]$ 内。

条件于实向量，各组独立做均值不变的相邻整数舍入，增加的方差至多 $1/4$。故组间协方差已准确，组内方差不超过 $V_{aa}$。改为在 $0,N_a$ 间按同一条件均值舍入时，总方差为 $N_a^2y_a(1-y_a)\ge V_{aa}$。各组独立地用固定权重混合这两种舍入，得到准确的全部二阶矩。最后组内均匀选取相应数量的互异位置即得结论。确实，组内对称后不同两位的协方差为 $(V_{aa}-N_a y_a(1-y_a))/(N_a)_2=-\Lambda D_a^2$，组间也逐对正确。证毕。

由 (4)，$n\rho^2\le(1/2+C h_n-n^{-1/2})^{-2}$，且 $\omega=K h_n$。先固定第 6 节的 $K$，再取 (2) 中的 $C$ 足够大，(15) 即成立。

利用二元引理并在失败时独立均匀选择候选，得到边缘概率 $b_i$，协方差 $-\Lambda D_iD_j r_i r_j^{\mathsf T}$。再对每个位置以概率 $\omega$ 独立改用概率向量
$$
 b_i+(p_i-b_i)/\omega .
$$
这是合法概率向量，因为由 (11) 元素变化量为 $O(h_n^2/\omega)=O(h_n)=o(1/L)$。这样边缘概率变为 $p_i$，协方差乘 $(1-\omega)^2$。最后与第 6 节的余项律按权重 $1-\omega,\omega$ 混合。这两个律的边缘概率相同，混合后恰好得到 (13)，无需再作额外修正。

## 8. 结论与验证范围

每个位置实际输出一个标签。由 (8) 至 (10)，候选平均后实现 (5) 以及目标均值。按第 2 节恢复零端点，分别仿射插值恢复全部真实低质量，便有 $M=bQ$。若没有高标签，均匀无放回抽样已直接实现等号。正单纯形提供相同的下界。结合 (2) 对所有更大维数的一致性与第 1 节的相邻层下界，得到 (1)。

[核对程序](two_choices.py) 用标准库有理数直接枚举小规模候选列表，检查 (3) 和 (10) 到原始虚拟二阶矩的恢复。在小样例中也枚举全体提议子集，用不同 $W$ 验算 (7) 至 (10) 中平均协方差的补偿。其目的在于排查代数错误。小参数下条件协方差未必可行，大参数的可行性由第 5 至 7 节证明。这里没有给出进入渐近区的最小 $n$，也不据此代替有限预算证书。
