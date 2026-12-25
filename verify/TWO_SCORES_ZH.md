# 有谱余量时的稀疏二元计数

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

## 1. 引理

尺度 $N\to\infty$，有 $k=O(N^{3/2})$ 个位置，正数 $p_i\le C/\sqrt N$，$\sum p_i=P\le C N$。给出一致有界的二维实向量 $a_i$。设整数预算 $n\ge cN$，$P\le(1-c)n$，其中 $c>0$ 固定。若
$$
 N I_2-\sum_i\frac{p_i}{1-p_i}a_i a_i^{\mathsf T}
 \succeq L_N I_2,\qquad L_N\longrightarrow+\infty, \tag{1}
$$
则充分大 $N$ 时，存在总数不超过 $n$ 的二元计数律，满足
$$
 \mathbb E X_i=p_i,\qquad
 \operatorname{Cov}(X_i,X_j)=-p_i p_j a_i^{\mathsf T}a_j/N \quad(i\ne j). \tag{2}
$$
特别地，允许 $p_i$ 任意接近零。任意固定维数的向量也可使用同一证明，此处只需两维。

关键是将误差压到每对 $O(p_i p_j/N^2)$，并把这一级精度的修正预先放入小块的概率分布，再用不动点定理精确配平。这样不会以 $N^{-1/2}$ 的相对比例损失谱余量。

## 2. 可调的小块分布

固定一个之后将选得足够大的绝对常数 $M$。在参数长方体内取
$$
 |w_i/p_i-1|\le N^{-3},\qquad
 z_{ij}=z_{ji}\in[-M,M]\quad(i\ne j).
$$
令 $D=\operatorname{diag}(w_i(1-w_i))$，$H_{ij}=w_i w_j z_{ij}/N^2$，$H_{ii}=0$，$B=D+H$。记 $v$ 是以 $w_i a_i^{\mathsf T}$ 为各行的矩阵，取 $u=B^{-1}v$，将其第 $i$ 行转置写作 $u_i$。因为 $\|D^{-1}H\|_{\infty\to\infty}=O(M/N)$，故
$$
 u_i=a_i/(1-w_i)+O(M/N)
$$
一致成立，特别是对任意固定 $M$，充分大 $N$ 下 $\max_i\|u_i\|$ 有独立于 $M$ 的上界。

用以下随机匹配产生协方差为 $B$ 的二元向量。每条无序边独立地以 $A/N^2$ 的概率提议，$A\ge16(M+1)$ 固定。若提议边的 $\sum_{ij}p_i p_j$ 超过 $C_1 A$，丢弃所有提议。否则只保留其两端皆无其他提议的边。$C_1$ 是足够大的固定常数。给定指定边提出，其他提议的权重和期望至多 $A P^2/(2N^2)$，故由 Markov 不等式，超过界的条件概率至多 $1/4$。提议边共端点冲突的条件概率为 $O(Ak/N^2)=o(1)$。于是匹配 $\mathcal M$ 中每条边的保留概率 $\ell_{ij}$ 介于 $A/(2N^2)$ 与 $A/N^2$ 之间。此分布不依赖于 $w,z$。

给定匹配，各块独立。每个位置均值为 $w_i$，匹配边的两点共同取 1 的概率为 $w_i w_j+H_{ij}/\ell_{ij}$。相应二元联合表非负，因改变不超过 $w_i w_j/8$ 且 $w_i,w_j=o(1)$。记条件协方差为 $B_{\mathcal M}$，则 $\mathbb E B_{\mathcal M}=B$。设
$$
 V_{\mathcal M}=u^{\mathsf T}B_{\mathcal M}u,\qquad
 b_i^{\mathsf T}=(B_{\mathcal M}u)_{i,\cdot}.
$$
由提议权重的截断和 $u_i$ 的一致界，对全部匹配有
$$
 V_{\mathcal M}=\sum_i\frac{p_i}{1-p_i} a_i a_i^{\mathsf T}
                  +O(1+M+A),\qquad
 \|b_i\|\le C_2 w_i .
$$
第一式中的对角部分由 $\sum w_i=O(N)$ 和 $u_i$ 展开得到，匹配边引起的偏移至多常数乘保留边的权重和。于是 $S_{\mathcal M}=NI_2-V_{\mathcal M}\succeq0$，因为 (1) 中的 $L_N$ 可以超过任意固定常数。另有
$$
 \mathbb E b_i=w_i a_i,\qquad
 \mathbb E\|b_i/w_i-a_i\|^2=O(A N^{-3/2}).
 \tag{3}
$$
确实，$\mathbb E b_i$ 由 $Bu=v$ 得到。相对其确定的对角部分，$b_i/w_i$ 在 $i$ 与 $j$ 配对时改变 $O(w_j)$，故方差至多常数乘 $(A/N^2)\sum_j w_j^2=O(A N^{-3/2})$。

## 3. 二维平滑加权

先固定匹配，令 $Y=\sum_i u_i(X_i-w_i)$。取支撑在充分小固定圆盘内的光滑实偶函数的自卷积 $w_0(t)$，归一到 $w_0(0)=1$。用非负核
$$
 K(Y)=\int_{\mathbb R^2} w_0(t)
           \exp(-t^{\mathsf T} S_{\mathcal M}t/2+i t^{\mathsf T} Y)\,dt
$$
给小块分布加权后归一化。非负性来自将傅里叶变换的实平方与协方差为 $S_{\mathcal M}$ 的高斯律卷积，允许该协方差奇异。

下面核对[一维平滑加权](SMOOTH_TILT_ZH.md)在这里需要的相对误差。对每个独立块的中心化贡献 $Y_b$，$\|Y_b\|$ 有一致界，各块的 $\mathbb E\|Y_b\|^2$ 之和为 $O(N)$。设 $\Phi(t)=\mathbb E e^{i t^{\mathsf T}Y}$，$\Psi(t)=\Phi(t)e^{-t^{\mathsf T}S_{\mathcal M}t/2}$。对固定方向按一维对数展开，由 $V_{\mathcal M}+S_{\mathcal M}=NI_2$，在支撑上
$$
 \begin{aligned}
 |\Psi(t)|&\le e^{-c_2N\|t\|^2},\\
 |\Im\Psi(t)|&\le C_3 N\|t\|^3 e^{-c_2N\|t\|^2},\\
 |\Re\Psi(t)-e^{-N\|t\|^2/2}|
 &\le C_3(N\|t\|^4+N^2\|t\|^6)e^{-c_2N\|t\|^2}.
 \end{aligned}
$$
因此 $\mathbb E K(Y)=(2\pi/N)(1+O(1/N))$。除以这一归一化因子后，积分中插入 $tt^{\mathsf T}$ 的结果为 $I_2/N+O(N^{-2})$。这里用 $\int\|t\|^j e^{-c_2N\|t\|^2}dt=O(N^{-1-j/2})$。

写 $Z_i=X_i-w_i$，在 $i$ 的块内插入 $Z_i$，对应的因子 $\mathbb E[Z_i e^{it^{\mathsf T}Y_b}]/\mathbb E[e^{it^{\mathsf T}Y_b}]$ 实部为 $O(w_i\|t\|^2)$，虚部为 $t^{\mathsf T}b_i+O(w_i\|t\|^3)$。因为 $\mathbb E|Z_i|\le2w_i$，而分母模长至少 $1/2$，这些误差对小 $w_i$ 一致。类似地，在同一块内插入 $X_i X_j$ 时，所有改变量均带有因子 $O(w_i w_j)$。积分后得到均值改变 $O(w_i/N)$，同块两点协方差改变 $O(w_i w_j/N)$。不同块的两插入因子的乘积实部为 $-(t^{\mathsf T}b_i)(t^{\mathsf T}b_j)+O(w_i w_j\|t\|^4)$，虚部为 $O(w_i w_j\|t\|^3)$。积分并减去均值偏移的乘积，得不同块协方差为
$$
 -b_i^{\mathsf T}b_j/N+O(w_i w_j/N^2).
$$

这些局部展开的常数独立于 $M,A$，因为只使用了对任意固定 $M,A$ 最终一致的 $u_i$ 上界、相对乘积概率上界和核函数的固定支撑。

## 4. 配平并限制总数

对每个固定匹配，加权后的位置均值为 $w_i'$。令 $\delta=C_4/N$，在每个位置独立地以概率 $\delta$ 将输出换成均值为 $(w_i-(1-\delta)w_i')/\delta$ 的新 Bernoulli 变量。取 $C_4$ 足够大，此均值非负且为 $O(w_i)$，所以合法。这样每个匹配下均值均为 $w_i$，协方差乘 $(1-\delta)^2$。不同位置的条件协方差为
$$
 (B_{\mathcal M})_{ij}-b_i^{\mathsf T}b_j/N
 +O(w_i w_j/N^2)+\mathbf1_{\{ij\in\mathcal M\}}O(w_iw_j/N).
$$
平均后，由 (3) 和 Cauchy 不等式，$b_i^{\mathsf T}b_j/N$ 与 $w_i w_j a_i^{\mathsf T}a_j/N$ 的平均差为 $O(A w_i w_j/N^{5/2})$。最后一项平均后为 $O(A w_i w_j/N^3)$。二者对任意固定 $A$ 都是 $o(w_i w_j/N^2)$。

若总数超过预算，将整个样本换成零向量。这一步对单点和两点联合概率的影响分别至多为 $O(w_i N e^{-c_3 n})$ 和 $O(w_i w_j N e^{-c_3 n})$。为核对相对误差，先固定匹配。加权分布相对于未加权的小块分布密度至多 $C_5 N$，因为 $K$ 有界且归一化因子与 $1/N$ 可比。施加相同的独立输出替换后保留该支配关系。在未加权的替换后分布上，位置仍按大小至多 2 的块独立，均值 $w_i(1+O(1/N))$，两点联合概率至多 $C_6 w_i w_j$。指定至多两位置选中后，忽略它们所在至多两个块，总数的条件尾概率仍然指数小。确实，剩余均值至多 $(1-c/2)n$，每块取值 $U\in[0,2]$ 满足 $\mathbb E e^{tU}\le\exp[(e^{2t}-1)\mathbb E U/2]$，取足够小的固定 $t>0$ 即得结论。

记最终的均值为 $F_i$、不同位置的原始二阶矩为 $G_{ij}$。因此
$$
 \begin{aligned}
 F_i&=w_i+O(w_i N e^{-c_3n}),\\
 G_{ij}&=w_i w_j\left[1-\frac{a_i^{\mathsf T}a_j}N+
                  \frac{z_{ij}+\epsilon_{ij}}{N^2}\right],
 \qquad |\epsilon_{ij}|\le C_7 .
 \end{aligned}
$$
常数 $C_7$ 可独立于固定的 $A,M$ 选取。矩随 $w,z$ 连续变化，因为提议和保留规则仅依赖给定的 $p$，加权和替换概率均连续，归一化因子严格正。

在第 2 节的长方体上使用映射
$$
 w_i'=w_i+p_i-F_i,\qquad
 z_{ij}'=z_{ij}+\frac{N^2}{w_i w_j}
       \left[p_i p_j(1-a_i^{\mathsf T}a_j/N)-G_{ij}\right].
$$
先取 $M>C_7+1$，再取 $A=16(M+1)$，最后取充分大的 $N$。因为 $p_i p_j/(w_i w_j)=1+O(N^{-3})$，右边 $|z_{ij}'|\le C_7+O(N^{-1})$。第一项也留在原盒内。由 Brouwer 不动点定理得到全部均值和乘积矩的精确等式。样本总数始终不超过 $n$，故 (2) 成立。
