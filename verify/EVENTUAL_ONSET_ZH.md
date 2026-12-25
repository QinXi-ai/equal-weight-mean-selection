# 充分大预算下的一般质量准确起点

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

## 1. 工作定理

令 $T_n$ 是最小维数，使每个 $d\ge T_n$ 都有 $C(d,n)=(d+1-n)/(nd)$。令
$$
 R_n=n-1+\max_{p\in\{2,\ldots,n-1\}}
        \left[p+\sqrt{(n-1)p(n-p)}\right].
$$
下面给出的工作证明得到
$$
 \boxed{\qquad T_n=\lceil R_n\rceil\quad\text{对所有充分大的整数 }n.\qquad} \tag{1}
$$
目标允许任意实质量，几何任意。最大化只须检查 $(n+\sqrt n)/2$ 两旁最近的合法整数。这里没有给出“充分大”的有效起始值，不从 (1) 和若干有限列推断中间所有预算。定理也未确定正单纯形起点之前每个维数的值。

下界用[相邻层见证](TWO_MASS_ALL_BUDGETS_ZH.md)第 5 节。在 $d=\lceil R_n\rceil-1$ 上，取最大化的 $p$，对应的合法相邻层给出严格超过正单纯形的系数。以下只证上界。由[起点次项定理](SECOND_TERM_ZH.md)，若存在无穷多个预算有反例，可沿一列 $n\to\infty$ 取
$$
 \lceil R_n\rceil\le d\le\tfrac12 n^{3/2}+\tfrac32 n+O(\sqrt n).
$$
取 $m=d+1$ 个标签，目标计数 $x_i=np_i\ge0,\ \sum x_i=n$，按需补零。记
$$
 r=\sqrt n,\quad \theta=n/m,\quad b=(m-n)/(m-1),\quad
 u=1-b/n,\quad \eta=1-b=u\theta,\quad
 \kappa=u-2\eta,\quad\alpha=1+b/n .
$$
此处 $r$ 与[稀疏计数引理](RARE_SLICE_ZH.md)内部的整数层号无关。连续最大值给出 $d_0=r^3/2+3r^2/2-1$，且 $d_0-O(1/r)\le R_n\le d_0$。因此 $d=d_0+O(r)$，$\theta=2/r+O(1/r^2)$。

要排除反例，只须在每个目标上给出 $M\preceq bQ(x)$ 的计数律。把 $x_i>\theta$ 的标签称为原高标签，数量为 $H_0$。其余标签取 $z_i=x_i/\theta$。考察
$$
 \mathcal L=\theta\left[H_0+\sum_{x_i\le\theta}(z_i-1/2)^2\right].\tag{2}
$$
沿子列可设 $\mathcal L$ 趋于无穷或有界。

## 2. 离开临界区域时，次项证明有额外余量

设 $\mathcal L\to\infty$。仍用[起点次项定理](SECOND_TERM_ZH.md)的二进网格和两候选构造。这里逐项说明原来需要 $d\ge d_0+C r$ 的地方怎样替换。

低标签插值可局部完成。在两个相邻切点之间，曲线在两端点和两条切线交点的三角形内。除最左与最右端外，每个切点又在其左右两个交点之间的线段上。故一个坐标只需使用当前段和相邻段的交点，另在首尾两段允许相应的外端点。左端零点先换成第一段的交点，最后用[零端点恢复](CLUSTER_ZH.md)。右端点归为虚拟高位置。对第 $i$ 个原低标签产生的任一交点，若其中点为 $q$，由切点到 $1/2$ 的距离逐次减半，得
$$
 |z_i-1/2|\le 4|q-1/2|+O(1/r)
                 \le 4|y_i-1/2|+O(1/r).
$$
中央段及相邻段处由其宽度 $O(1/r)$ 得到同样结论。若右端点被选，直接用高位置的贡献 1 控制。记虚拟高位置数量为 $M_0$，虚拟低位置偏差 $h_i=y_i-1/2$。于是每个需处理的端点配置都满足
$$
 \theta \left(M_0+\sum_{\rm virtual\ low} h_i^2\right)
 \ge c\mathcal L-O(1)\longrightarrow\infty ,
$$
因为 $\theta m/r^2=1$。若真实目标没有高位置，则所有坐标相同，直接由均匀无放回取样得到等号。

在次项定理式 (9) 中保留负项。式 (10) 后的 Young 不等式只须使用 $c_0\sum h_i^2$ 的一半，剩下的可保留。非可用但入样的每个低位置没有贡献 $1/4$，且 $h_i^2\le1/4$，故对某个固定 $c_1>0$ 可写成
$$
 V\le n/4-W+Z/8+C_2 eY+C_3(1+R),\qquad
 W=U/4+c_1\sum_{i\in S\ {\rm low}}h_i^2 ,
$$
其中 $e=1/r$，$U$ 为入样高位置数，其余记号同次项定理。取 $c_1\le1$ 使异常集合时右端也非负。给定任意两个低位置入样，有 $\mu=\mathbb E_{ij} W\to\infty$，并且 $\operatorname{Var}_{ij} W\le \mu$，因为剩余是无放回抽样，系数非负且有界。次项定理的 (11) 仍成立。取相同的小组界常数 $\beta$，得 $C_2 e\mathbb E_{ij}Y\le\mu/2+O(e)$。

取 $\lambda=\rho^2=n^2/(m-n)^2,\ \omega=K/n$。这里不需次项证明的 $C\sqrt n$ 附加维数。由 $d\ge d_0-O(1/r)$ 直接得
$$
 (1-\omega)/\lambda\ \ge\ n/4+n\theta/4-C_4(1+K).
$$
对于任意固定 $K$，充分大 $n$ 时 $C_4(1+K)+\mu/2+O(e)\le3\mu/4$。于是
$$
 \mathbb E_{ij}(3\mu/4-W)_+\le 4\operatorname{Var}_{ij}W/\mu\le4 .
$$
再用次项定理 (6)、(11)，得到 $\mathbb E_{ij}(V-(1-\omega)/\lambda)_+=O_\beta(1)$，常数独立于 $K$，结论对所有端点、候选列表和指定位置对一致。故可原样应用次项定理第 5、6 节来选择 $K$，完成精确修正和插值。此区域不可能有反例。

## 3. 临界区域只需实现一组稀疏的二元计数

以下设 $\mathcal L$ 有界。由 (2)，$H_0=O(r)$，原低标签总目标为 $n/2+O(r)$。后者由 Cauchy 不等式得出，因为 $\theta\sqrt{m\sum(z_i-1/2)^2}=O(r)$。原高组总目标为 $n/2+O(r)$，至少有一个原高标签大于 $1/2$。

对 $t<1/2$ 定义
$$
 \mu(t)=bt+\frac{\kappa t^2}{1-2t},\qquad
 g(t)=\frac{\eta-u t}{1-2t},\qquad t-\mu(t)=t g(t).
$$
选择 $\sigma\ge0$ 使以下均值总和为 $n$。目标小于 $1/2$ 时用 $\min(\mu(x_i),(1+\sigma)x_i)$，其余用 $(1+\sigma)x_i$。相应截断点为 $\tau=(\eta+\sigma)/(u+2\sigma)$。

这里可以使 $\theta\le\tau\le T_c=2\theta(1-\theta)$。为核对存在性，零水位时均值和不超过 $n$。令 $\bar\sigma=(uT_c-\eta)/(1-2T_c)$，则
$$
 n(uT_c-\eta)=m\kappa\theta^2,\qquad
 (1-\sqrt{1-2T_c})/2=\theta .
$$
因此[单锚点约化第 1 节](ROWS_ZH.md)的最大损失估计即使按全部 $m$ 个标签计算也足够，在 $\bar\sigma$ 处均值和不小于 $n$。用连续性取水位。此处只使用损失公式，直接由原高组的总目标保证至少存在一个未截断的高标签。

把 $x_i\le\tau$ 的目标记为 $t_i$，补零到 $d$ 项，其余合为一个高组。用以下量记低组的总目标、均值和偏差，以及高组总目标
$$
 T=\sum_i t_i,\quad P=\sum_i \mu(t_i),\quad H=T-P,\quad A=n-T .
$$
新增低标签和补零的总数至多 $H_0$，故
$$
 T=n/2+O(r),\qquad
 \sum_{i=1}^d(t_i-\theta/2)^2=O(1/r).
$$
写 $\bar t=T/d,\ D=r\sum_i(t_i-\bar t)^2=O(1)$，$P_0=d\mu(\bar t),\ H_*=T-P_0$。直接通分得
$$
 P-P_0=\frac{\kappa}{(1-2\bar t)^2}
           \sum_i\frac{(t_i-\bar t)^2}{1-2t_i}
       =(1+O(1/r))D/r .\tag{3}
$$
同时
$$
 H_*=\eta T-\frac{\kappa T^2}{d-2T}
     =(r-1)/2+O(1/r),\qquad H=(r-1)/2+O(1/r).
$$
确实，写 $T=r^2/2+s r,\ s=O(1)$，用 $\eta=2/r-6/r^2+O(r^{-3})$、$\kappa=1-4/r+O(r^{-2})$，前项为 $r+2s-3+O(1/r)$，后项为 $r/2+2s-5/2+O(1/r)$。水位条件给出 $\sigma=H/A=1/r+O(1/r^2)$，因此
$$
 \tau=3/r+O(1/r^2),\qquad
 0\le t_i\le3/r+O(1/r^2).
 \tag{4}
$$

只须求二元低计数 $B_i$，总数 $J\le n$，一、二阶矩为
$$
 p_i=\mu(t_i),\qquad U_{ij}=\frac{\kappa}2
   \left(t_i\frac{t_j}{1-2t_j}+t_j\frac{t_i}{1-2t_i}\right)\quad(i\ne j).
 \tag{5}
$$
给出这样的律后，高组计数为 $n-J$，由 (5) 得合并后的 $M=bQ$。各高标签 $x_i>\tau$，实数容量 $x_i/\tau$ 的总和 $A/\tau\asymp n^{3/2}$，充分大时至少为 $2n$。故可按[实数容量引理](HYPERGEOMETRIC_ZH.md)条件拆分，与[单锚点笔记第 6 节](ROWS_ZH.md)中 H 分支相同，得到全部目标的精确误差矩。

## 4. 整数层条件与方差

由 (5)，拟定的低计数协方差矩阵是
$$
 b\operatorname{diag}t-\frac bn tt^{\mathsf T}-h h^{\mathsf T},
 \quad h_i=t_i-p_i .
$$
因此总方差为
$$
 V=b T(1-T/n)-H^2,\qquad V_0=b T(1-T/n)-H_*^2 .
$$
上节展开给出 $V_0=O(1)$，且
$$
 V-V_0=(H+H_*)(P-P_0)=(1+O(1/r))D .\tag{6}
$$

下面核对两个不同的下界。对实数 $j$，置 $p=j+1,\ D_j=d-2j-1$。仅考虑 $j=n/2+O(r)$，此时 $D_j\asymp d$。令
$$
 S_j=\frac{(d-1)b}{D_j},\quad s_j=\frac{bj}{D_j},
 \quad \delta_j=\frac{jp}{dD_j}.
$$
由 $(d-2T)P_0=bdT-\alpha T^2$ 得
$$
 \begin{aligned}
 F_j^0 &:=V_0+(P_0-j-1/2)^2-1/4\\
 &=D_j[P_0-d(S_j\bar t-\delta_j)]\\
 &=\frac{d D_j}{1-2\bar t}
   \big[(2S_j-\alpha)\bar t^2-2(s_j+\delta_j)\bar t+\delta_j\big].
 \end{aligned} \tag{7}
$$
方括号中二次式的首项系数为 $\kappa+4s_j=1+O(1/r)$。其最小值为 $[\delta_j\kappa-(s_j-\delta_j)^2]/(2S_j-\alpha)$。代入正单纯形系数，有
$$
 \delta_j\kappa-(s_j-\delta_j)^2
 =\frac{j(n-p)}{n d^2 D_j^2}
 \big[(d+1-n-p)^2-(n-1)p(n-p)\big]. \tag{8}
$$

取 $j=\lfloor P_0\rfloor$。此时 $p$ 是合法整数，在 $d\ge\lceil R_n\rceil$ 时 (8) 非负，故 $V_0\ge\phi(P_0)$，其中 $\phi(x)=\{x\}(1-\{x\})$。$\phi$ 在实线上为 1-Lipschitz。结合 (3)、(6)，得
$$
 V\ge\phi(P)+(1-O(1/r))D .
$$
再取实数 $j=P_0-1/2$，此时只知道 $d\ge d_0-O(1/r)$，且 $d_0$ 是相应连续最大值。因此 (8) 方括号的负部至多是 $O(1/r)O(d)=O(r^2)$。代入 (7) 得 $F_j^0\ge-O(1/n)$，因为 $j(n-p)/(ndD_j)=O(n^{-2})$。所以
$$
 V\ge1/4-O(1/n)+(1-O(1/r))D .\tag{9}
$$
两处不同的 $j$ 分别处理了总数须为整数的限制和近半整数处的舍入方差。第一个下界没有与 $D$ 无关的损失。

## 5. 逐个标签的剩余条件

去掉补入和原有的零目标，记 $c_i$ 为拟定协方差的行和。由上节的矩阵公式，
$$
 \frac{c_i}{p_i}=f(t_i),\qquad
 f(t)=\frac{b(1-T/n)-H g(t)}{1-g(t)} .
$$
在 $0\le t\le\tau$ 上，
$$
 f(t)=rt/2-1/2+O(1/r),\qquad
 f'(t)=\frac{[H-b(1-T/n)]\kappa}{(1-2t)^2(1-g(t))^2}
          =r/2+O(1).
$$
以上估计一致。令 $a_i^*=c_i/p_i-V/P$，即按权重 $p_i$ 中心化 $f(t_i)$。由 $\sum(t_i-\theta/2)^2=O(1/r)$ 可得 $\sum_i(a_i^*)^2=O(r)$。利用加权平均使平方和最小以及 (4)，还有
$$
 \begin{aligned}
 \sum_i p_i(a_i^*)^2
 &\le\sum_i p_i [f(t_i)-f(\bar t)]^2\\
 &\le (3/r+O(r^{-2}))(r/2+O(1))^2\sum_i(t_i-\bar t)^2
 \le(3/4+O(1/r))D.
 \end{aligned} \tag{10}
$$
最后的求和可包含补零项，右侧只会更大。

最后设 $b_i'=|rt_i-1|$，则 $\sum_i(b_i')^2=O(r)$。因为 $p_i/t_i=1-g(t_i)=1+O(1/r)$、$h_i/p_i=(2-rt_i)/r+O(1/n)$，对任意不同标签都成立
$$
 \begin{aligned}
 \frac{U_{ij}}{p_i p_j}
 &=1-\frac bn\frac{t_i t_j}{p_i p_j}
           -\frac{h_i h_j}{p_i p_j}\\
 &=1-\frac1P+\frac{O(1/r)+O(b_i'+b_j')}{n}.
 \end{aligned}
$$
这里用了 $P=n/2+O(r)$。所有误差不依赖最小正 $t_i$。现已验证[稀疏二元计数引理](RARE_SLICE_ZH.md)全部条件，包括 (10) 中严格小于 1 的系数。故存在总数不超过预算的精确二元律，满足 (5)。按第 3 节拆开高组即得要求的上界。

无论 (2) 沿子列趋于无穷还是有界都推出矛盾。因此对所有充分大预算，全部 $d\ge\lceil R_n\rceil$ 的正单纯形上界成立，与下界合并得到 (1)。
