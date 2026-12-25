# 小块独立分布的二阶矩修正

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

本文给出[起点次项证明](SECOND_TERM_ZH.md)所用的概率引理。$n$ 是尺度参数，所有常数可依赖于下文固定的概率下界和范数界。向量维数为 2 时，矩阵块范数取最大元素绝对值，改用等价的固定维数范数只改变常数。

## 1. 引理

有至多 $n$ 个位置。每个位置 $i$ 有三个输出，边缘概率 $p_i$ 的每个分量均至少为固定的 $\zeta>0$。只保留前两个输出的指示变量，记其 $2\times2$ 协方差为 $\Sigma_i$。任意两位置间的协方差块只要知道左上 $2\times2$ 的值，就可以由零行和、零列和唯一补成三格矩阵。记
$$
 D=\operatorname{diag}(\Sigma_i),\qquad
 B=D+H,\quad H_{ii}=0,\quad H_{ji}=H_{ij}^{\mathsf T},\quad
 r_i=\sum_{j\ne i}\|H_{ij}\|,\quad R_1=\sum_i r_i .
$$
设 $\max_i r_i=o(1)$，$v$ 为分块向量且 $\max_i\|v_i\|$ 一致有界。取 $\lambda>0$，其中 $c n\le\lambda^{-1}\le C n$，$c,C$ 为正的绝对常数。令
$$
 u=B^{-1}v,\qquad V=v^{\mathsf T}B^{-1}v,\qquad
 L=(V-\lambda^{-1})_+ .
$$
当 $n$ 足够大时，存在各边缘恰为 $p_i$ 的联合分布，并且对于 $i\ne j$，
$$
 \operatorname{Cov}(X_i,X_j)
   = H_{ij}-\lambda v_i v_j^{\mathsf T} + E_{ij},\tag{1}
$$
其中 $X_i$ 表示前两格的指示向量，且
$$
 \|E_{ij}\|\le C_*
 \left[
 \frac{1+L+\sqrt{R_1(r_i+r_j)}}{n^2}
 +\frac{\|H_{ij}\|+r_i r_j}{n}
 \right]. \tag{2}
$$
引理中的 $C_*$ 对位置数、向量和满足条件的各矩阵一致。它只要求 $\max_i r_i$ 低于一个固定阈值，不要求其具体收敛速度。式 (1) 在这里允许误差。主证明通过第二个匹配分布将其精确消去。

## 2. 带小扰动的匹配分布

$\Sigma_i$ 的最小特征值有只依赖 $\zeta$ 的正下界。事实上若将 $a\in\mathbb R^2$ 补成 $(a_1,a_2,0)$，单位置的方差是所有无序格对上的 $p_{i,k}p_{i,l}(a_k-a_l)^2$ 之和。故 $\|\Sigma_i^{-1}\|$ 一致有界，$B$ 正定，并且用分块最大行和范数作 Neumann 展开，有 $\max_i\|u_i\|=O(1)$。

给每条非零边 $ij$ 独立地以概率 $q_{ij}=A\|H_{ij}\|$ 提议。$A$ 为充分大的固定常数。只保留两端都没有其他提议的边，产生匹配 $\mathcal M$。保留概率 $\ell_{ij}$ 满足 $q_{ij}/2\le\ell_{ij}\le q_{ij}$，因为每端提议概率之和为 $o(1)$。对保留的边取三格联合表
$$
 p_i p_j^{\mathsf T}+\widetilde H_{ij}/\ell_{ij},
$$
其中波浪号表示零行和、零列和补全。$A$ 选得足够大，每个格的概率至少为对应乘积概率的一半。未命中的位置独立按 $p_i$ 抽取。条件于匹配，所有单位置和双位置块之间独立。

记条件协方差为 $B_{\mathcal M}$。则 $\mathbb E B_{\mathcal M}=B$。每个双位置块的概率至少为乘积概率的一半，边缘不变，故 $B_{\mathcal M}\succeq D/2$，且所有块大小有界，$B_{\mathcal M}\preceq C_0 I$。以下记
$$
 a=B_{\mathcal M}u,\qquad V_{\mathcal M}=u^{\mathsf T} B_{\mathcal M}u .
$$
有 $\mathbb E a_i=v_i,\ \mathbb E V_{\mathcal M}=V$，并且
$$
 \begin{aligned}
 &\max_i\|a_i\|\le C_0',\qquad
 \mathbb E\|a_i-v_i\|^2=O(r_i),\\
 &\|\mathbb E a_i a_j^{\mathsf T}-v_i v_j^{\mathsf T}\|
       =O(\|H_{ij}\|+r_i r_j),\quad i\ne j,\\
 &\operatorname{Var}(V_{\mathcal M})=O(R_1).
 \end{aligned}\tag{3}
$$
前两行来自 $a_i-\Sigma_i u_i$ 只在位置 $i$ 命中时非零且有界。两位置同时命中，要么它们配对，要么两条不同提议边同时出现。后者概率至多为 $A^2 r_i r_j$。最后一式可逐个揭示独立提议变量。改变单条提议最多影响这条边和两个端点各一条保留边，因而 $V_{\mathcal M}$ 改变至多常数。揭示提议的条件期望鞅在这一步的条件方差至多是常数乘 $q_{ij}(1-q_{ij})$。按正交增量求和即可。

## 3. 一维平滑加权

本节先固定 $\mathcal M$。记 $Z_i=X_i-\mathbb E X_i$，此处期望针对第 2 节的条件分布。令
$$
 Y=\sum_i u_i^{\mathsf T}Z_i,\qquad
 s=(\lambda^{-1}-V)_+,\qquad D_0=V_{\mathcal M}+s .
$$
有 $c_1 n\le D_0\le C_1 n$。这是因为 $B,B_{\mathcal M}$ 一致正定且有界，$V_{\mathcal M}$ 与 $V$ 均与 $\|u\|_2^2$ 可比，$V+s\ge\lambda^{-1}$，且 $\|u\|_2^2=O(n)$。

选一个非零、实、偶、光滑函数 $h$，支撑在充分小的固定区间 $[-\delta/2,\delta/2]$ 内。取 $w=h*h$ 并归一化使 $w(0)=1$。将条件分布按
$$
 K_s(Y)=\int_{-\delta}^{\delta}w(t)e^{-st^2/2} e^{itY}\,dt
$$
加权，再归一化。$K_0(x)$ 是实数 $\int h(t)e^{itx}dt$ 的平方乘以正常数，因此非负。取独立标准正态 $G$，有 $K_s(x)=\mathbb E K_0(x+\sqrt{s}G)\ge0$。这一选择也适用于 $s=0$ 和纯离散的 $Y$。

写 $Y$ 为独立块贡献 $Y_b$ 之和。每个 $Y_b$ 中心化且绝对值一致有界。记 $\phi_b(t)=\mathbb E e^{itY_b}$，$\Phi=\prod_b\phi_b$。取 $\delta$ 足够小，有 $|\phi_b(t)|\ge1/2$，同时
$$
 \begin{aligned}
 \Re\log\phi_b(t)&=-\tfrac12 t^2\operatorname{Var}Y_b+
       O(t^4\operatorname{Var}Y_b),\\
 \Im\log\phi_b(t)&=O(|t|^3\operatorname{Var}Y_b).
 \end{aligned}
$$
由正弦、余弦在零处展开以及 $\mathbb E|Y_b|^r\le C_r\operatorname{Var}Y_b$（$r\ge2$）可得，取连续且在零处为零的对数。于是区间内
$$
 \begin{aligned}
 |e^{-st^2/2}\Phi(t)|&\le e^{-c_2 n t^2},\\
 |e^{-st^2/2}\Im\Phi(t)|&\le C_2 n|t|^3 e^{-c_2n t^2},\\
 \left|e^{-st^2/2}\Re\Phi(t)-e^{-D_0t^2/2}\right|
 &\le C_2(n t^4+n^2t^6)e^{-c_2n t^2}.
 \end{aligned} \tag{4}
$$
最后一项分别使用指数实部的均值定理和 $|1-\cos x|\le x^2/2$。又 $w(t)=1+O(t^2)$。把 (4) 积分，用 $\int |t|^j e^{-c_2 n t^2}\,dt=O(n^{-(j+1)/2})$，得
$$
 \mathbb E K_s(Y)=\sqrt{2\pi/D_0}\,[1+O(n^{-1})]>0,\qquad
 \frac{\int t^2 w(t)e^{-st^2/2}\Phi(t)\,dt}{\mathbb E K_s(Y)}
 =D_0^{-1}+O(n^{-2}). \tag{5}
$$

任一块内有界实随机变量 $U$，其贡献因子
$$
 \psi_U(t)=\frac{\mathbb E[U e^{itY_b}]}{\phi_b(t)}
$$
的实部为 $\mathbb E U+O(t^2)$，虚部为 $t\mathbb E[U Y_b]+O(|t|^3)$。使用 (4) 至 (5) 可知，任一单块一、二阶矩改变至多 $O(1/n)$。若 $i,j$ 在不同块，分别插入 $\psi_{Z_i},\psi_{Z_j}$。两者乘积的实部为 $-t^2 a_i a_j^{\mathsf T}+O(t^4)$，虚部为 $O(|t|^3)$，因为 $\mathbb E[Z_iY_b]=a_i$。乘以 (4) 的虚部再积分，除以归一化因子后的贡献为 $O(n^{-2})$。均值偏移的乘积也为 $O(n^{-2})$，故新协方差为
$$
 -a_i a_j^{\mathsf T}/D_0+O(n^{-2}).
$$

## 4. 精确恢复边缘，平均匹配

加权后的三格边缘为 $p_i'=p_i+O(1/n)$。以固定概率 $\delta'=C_3/n$ 在每个位置独立更换输出，替换分布为 $(p_i-(1-\delta')p_i')/\delta'$。由边缘下界可选 $C_3$ 使其合法。这样新边缘恰为 $p_i$，不同位置的协方差乘 $(1-\delta')^2$。故条件于匹配，全部不同位置的协方差块可写成
$$
 (B_{\mathcal M})_{ij}-\frac{a_i a_j^{\mathsf T}}{V_{\mathcal M}+s}
 +O(n^{-2})+\mathbf 1_{\{ij\in\mathcal M\}}O(n^{-1}). \tag{6}
$$
匹配内部的估计只用单块矩变化界和 $a_i a_j^{\mathsf T}/D_0=O(n^{-1})$。

置 $D_1=V+s=\max(V,\lambda^{-1})$，$\Delta=V_{\mathcal M}-V$。精确恒等式
$$
 \frac1{V_{\mathcal M}+s}
 =\frac1{D_1}-\frac{\Delta}{D_1^2}
       +\frac{\Delta^2}{D_1^2(V_{\mathcal M}+s)}
$$
可在全部匹配上使用。由 (3)，最后项乘以 $a_i a_j^{\mathsf T}$ 后取期望是 $O(R_1/n^3)=O(n^{-2})$。因为 $\mathbb E\Delta=0$，中间项用 Cauchy 不等式估计为
$$
 O\big(\sqrt{R_1(r_i+r_j)}/n^2\big).
$$
首项由 (3) 和 $|1/D_1-\lambda|\le C_4 L/n^2$ 处理。将 (6) 取平均，边缘恒定，不引入额外协方差。利用 $\ell_{ij}\le A\|H_{ij}\|$ 即得 (1) 和 (2)。
