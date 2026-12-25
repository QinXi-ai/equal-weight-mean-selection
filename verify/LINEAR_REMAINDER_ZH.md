# 任意质量下正单纯形起点的线性余项

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

## 1. 结论

记 $T_n$ 为最小维数，使每个 $d\ge T_n$ 都有 $C(d,n)=(d+1-n)/(nd)$。对一般质量和任意欧氏几何，存在一个绝对常数 $C$，使充分大整数 $n$ 满足
$$
 \boxed{\ \tfrac12 n^{3/2}+\tfrac32 n-1-O(n^{-1/2})
 \ \le\ T_n\ \le\ \tfrac12 n^{3/2}+C n.\ } \tag{1}
$$
两边取整按整数维数理解。因而 $T_n=\tfrac12n^{3/2}+\Theta(n)$。本节的工作证明不确定上界中 $n$ 的最优系数。

下界沿用[两候选构造第 1 节](TWO_CHOICES_ZH.md)。函数 $p+\sqrt{(n-1)p(n-p)}$ 在 $p_*=(n+\sqrt n)/2$ 取到 $(n+n^{3/2})/2$，距 $p_*$ 不超过 1 的区间上其二阶导数为 $O(n^{-1/2})$。取最近整数给出 (1) 的下界。

上界沿用两候选构造的第 2 至 4 节，包括式 (3) 至 (10) 的定义和恒等式。替换切线网格、条件相关性的分配方式和分组舍入证明。记
$$
 e=n^{-1/2},\quad m=d+1,\quad
 m\ge \tfrac12n^{3/2}+C n,\quad
 \theta=n/m\le2e,\quad \rho=n/(m-n).
$$
所有大 $O$ 常数可独立于 $m,n,C$ 选取，只用 $\theta\le2e$ 和 $n$ 充分大。以下先固定构造中的常数，最后选择 $C$。

## 2. 只在临界质量附近加密

取 $k$ 为满足 $2^{1-k}\le e$ 的最小正整数。归一化切点为
$$
 \tfrac12\pm2^{-r},\qquad 1\le r\le k.
$$
含端点 $0,1$。相邻切点间共有 $L=2k-1=O(\log n)$ 类交点。对应参数 $(y,D)$ 满足
$$
 y,1-y\ge1/10,\qquad
 \frac{D^2}{y(1-y)}\le\frac14+O(e^2). \tag{2}
$$
确实，对一对相邻切点 $l,j$ 记 $q=(l+j)/2,\ \Delta=j-l,\ v=1-\theta(l+j)$。由公式
$$
 y=q-\frac{\theta[l(1-l)+j(1-j)]}{2v},\qquad
 D-y(1-y)=\rho^2D^2+\frac{1-2\theta}{4v^2}\Delta^2
$$
以及 $q\in[1/8,7/8]$ 得第一式。记 $W=y(1-y)$，$0\le D\le 2W$，所以
$$
 \frac{D^2}{W}\le W+3(D-W)
 \le \tfrac14-(y-\tfrac12)^2+\tfrac34(1+O(e))\Delta^2+O(e^2).
$$
中央区间 $\Delta\le e$。其余区间 $\Delta=2|q-1/2|/3$，并有 $(y-1/2)^2\ge (q-1/2)^2/2-O(e^2)$，得到 (2)。结论适用于全体虚拟低位置。零端点按[三端点构造](CLUSTER_ZH.md)第 1 节恢复，右端点归入高位置。

## 3. 条件边缘与每对位置的可用事件

条件于候选列表。继续令 $s_g$ 为将 $g$ 列为候选的低位置数。$s_g\le1/e$ 时 $W_{ia}$ 集中于高位置 $g$，否则在 $\{g\}\cup (N_g\setminus\{i\})$ 上均匀。这里 $g=g_{ia}$，$N_g$ 为相应低位置集合。总是使用原式 (6) 的条件输出概率 $p_i$。它和基准概率 $b_i=(y_i,(1-y_i)/2,(1-y_i)/2)$ 均有三个分量。令
$$
 a_i(S)=\min_{\ell=1,2,3}\frac{p_{i,\ell}(S)}{b_{i,\ell}}\in[0,1].
$$
给定 $i,j$ 这两个不同低位置均入样，任何 $W_{ia}$ 在 $j$ 上的权重都至多 $e$。记 $t=(n-2)/(m-2),\ u=1-t$，则
$$
 \mathbb E_{ij}|L_{ia}|\le
 [\mathbb E_{ij}(W_{ia}^{\mathsf T}S)+t]/u\le(e+2t)/u=O(e).
$$
由基准概率各分量至少 $1/20$ 和 $A_{ia}$ 有界，得到
$$
 1-\mathbb E_{ij}a_i a_j
 \le\mathbb E_{ij}[(1-a_i)+(1-a_j)]=O(e). \tag{3}
$$
该式对全部入样情形取期望。

另定义只用来分配余项的可用事件。取绝对常数 $B=80$。小组 $s_g\le1/e$ 需 $S_g=0$ 且 $|N_g\cap S|\le B$，大组需 $|N_g\cap S|\le B s_g e$。入样低位置的两组均满足要求时，将此位置放进 $\mathcal A$。记 $P_{ij}=\mathbb P_{ij}(i,j\in\mathcal A)$。有
$$
 P_{ij}\ge1/2,\qquad
 \max_{i\in\mathcal A}\|p_i-b_i\|_\infty=O(e). \tag{4}
$$
因为 $\mathbb E_{ij}|N_g\cap S|\le 2+t s_g\le 2+3e s_g$，由 Markov 不等式每组超过其人数阈值的概率至多 $5/B$。每对至多涉及四组，每个小组的高位置入样概率为 $t\le3e$。由并集界得到第一式。可用的小组上 $W_{ia}^{\mathsf T}S=0$，可用的大组上 $W_{ia}^{\mathsf T}S\le Be+1/s_g$，故第二式成立。

对原式 (9) 的 $F_{ij}$，逐个抽样集合有
$$
 \max_{i\in\mathcal A}\sum_{j\in\mathcal A\setminus\{i\}}\|F_{ij}\|_\infty=O(e). \tag{5}
$$
这里及以下矩阵范数均指最大元素绝对值。对可用 $i$，从 $W_{ia}$ 流向其余可用低位置的总权重至多 $Be$。反向总权重 $\sum_{j\in\mathcal A,b}W_{jb,i}$ 至多 $4Be$，因 $i$ 至多属于两个组，每一组的候选可重复两次。对任一高位置 $g$，$\sum_{j\in\mathcal A,b}W_{jb,g}\le2B+2$，其中小组用可用时的人数上限，大组用单项权重 $1/s_g$。于是固定 $i,a$ 后，$\sum_{j\in\mathcal A,b}\langle W_{ia},W_{jb}\rangle=O(1)$。在原式 (7) 中，权重乘积每行之和为 $O(e)$，重叠项还乘 $O(t)$，最后每对 $O(t/m)$ 一行至多 $n$ 项。$A_{ia}$ 以及原式 (9) 其余向量均有界，得 (5)。

## 4. 共同的二元负相关

取 $\omega=K e$，$K$ 是待定绝对常数。对所有入样的低位置，先构造二元变量，要求均值 $y_i$，不同位置的协方差为
$$
 -\Lambda D_iD_j,\qquad \Lambda=\rho^2/(1-\omega).
$$
以下证明充分条件为
$$
 n\Lambda\max_i\frac{D_i^2}{y_i(1-y_i)}\le1-c_0 e \tag{6}
$$
其中 $c_0$ 可取任意固定正数，$n$ 足够大。

将相同参数的入样低位置分组，在每个非空组内补入虚拟位置至至少 $N_*=\lceil 200L\rceil$ 个。记组大小为 $N_a$，总数至多 $n+O(L^2)$。组计数的目标协方差为
$$
 V=\operatorname{diag}\{N_a[W_a+\Lambda D_a^2]\}
       -\Lambda zz^{\mathsf T},\qquad
 W_a=y_a(1-y_a),\qquad z_a=N_aD_a.
$$
有 $V\succeq I/4$。具体地，由 $W_a\ge9/100$，分母均为正，且
$$
 \begin{aligned}
 \Lambda\sum_a\frac{N_a^2D_a^2}{N_a[W_a+\Lambda D_a^2]-1/4}
 &\le \Lambda\sum_a\left(\frac{N_a D_a^2}{W_a}+O(1)\right)\\
 &\le n\Lambda \max_i(D_i^2/W_i)+O(L^2/n)<1 .
 \end{aligned}
$$
最后用 $\Lambda=O(1/n)$，$L^2/n=o(e)$ 和 (6)。对角矩阵减一个外积的判据由 Cauchy 不等式直接得到。这一步在每个组的分母内预留 $1/4$，避免按最小组大小统一折损。

将均值向量加上 $(V-I/4)^{1/2}$ 乘以独立公平符号向量，得到实数中心。第 $a$ 坐标偏离均值不超过 $\sqrt{L N_a}\le N_a/10$，故落在 $[0,N_a]$ 内。按原构造第 7 节独立地在相邻整数舍入与两端舍入之间混合，保持条件均值，补足各组的方差，得到所需组间二阶矩。组内均匀选取互异位置并去掉虚拟位置，即得二元变量。无入样低位置时跳过本步。

将二元的 1 映到自身，0 则独立等概率分到两个候选，得到边缘 $b_i$。随后每个位置独立地以概率 $a_i$ 保持原输出，以概率 $1-a_i$ 改用
$$
 (p_i-a_i b_i)/(1-a_i).
$$
后者只在 $a_i<1$ 时使用，依定义非负且和为 1。由此得到真实边缘 $p_i$，条件协方差矩阵等于 $-\Lambda a_i a_j D_iD_j r_i r_j^{\mathsf T}$，其中 $r_i=(1,-1/2,-1/2)$ 表示三个输出格上的向量。把这套方案用于权重 $1-\omega$，对每一对取条件平均后贡献 $-\rho^2\mathbb E_{ij}(a_i a_j)D_iD_j r_i r_j^{\mathsf T}$。

## 5. 补足余项并选择常数

仅在 $i,j\in\mathcal A$ 的配对上，给余下权重 $\omega$ 的方案指定条件协方差 $G_{ij}/\omega$，其中
$$
 G_{ij}=\frac{F_{ij}-(1-\mathbb E_{ij}a_i a_j)
           \rho^2 D_iD_j r_i r_j^{\mathsf T}}{P_{ij}} .
$$
其他不同位置的条件协方差取零。由 (3) 至 (5) 及 $n\rho^2=O(1)$，每个可用位置关联的 $\sum_j\|G_{ij}\|_\infty\le C_1 e$。$C_1$ 独立于 $K$。这些矩阵行和、列和均为零。可用位置真实概率的各分量由 (4) 至少为 $\zeta=1/40$。给每条边分配长度 $\|G_{ij}\|_\infty/(\omega\zeta^2)$，选择 $K\ge2 C_1/\zeta^2$。任一顶点上的总长度不超过 $1/2$，故可逐边在单位区间上贪心分配互不冲突的可测集合。抽取一个均匀数，在命中的匹配上对每条边使用联合表 $p_i p_j^{\mathsf T}+G_{ij}/(\omega\ell_{ij})$，$\ell_{ij}$ 是该边的长度。所有分量非负，边缘正确，零长度边不参与。不同边与未匹配的位置独立。与第 4 节方案按上述概率混合，两套方案都具有相同的条件边缘 $p_i$。取 $\mathbb E_{ij}$ 得到原式 (8) 所需的协方差，因而恢复原式 (5) 的全部虚拟阶乘矩。

最后由 (2) 得
$$
 n\Lambda\max_i(D_i^2/W_i)\le
 \frac{1/4+O(e^2)}
 {(1-Ke)\,[1/2+(C-1)e]^2}.
$$
取 $4(C-1)>K+2$，再令 $n$ 充分大，即满足 (6)，可用 $c_0=1$。全部估计同时适用于更大 $m$。沿用[连续阈值插值](THRESHOLD_LIFT_ZH.md)恢复真实目标后有 $M=bQ$，正单纯形给出等值下界，证明 (1)。

本证明保留了两候选构造中针对所有高质量分布的平均步骤。常数 $C$ 的存在由上述不等式给出。本结果不指定进入渐近区的最小预算，有限预算另有精确证书。
