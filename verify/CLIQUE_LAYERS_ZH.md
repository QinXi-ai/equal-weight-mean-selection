# 跨计数层同时实现全部一阶与二阶矩

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

给定 $0<p_i\le1,\ 0\le a_i\le p_i,\ \lambda>0$，目标为
$$
 \mathbb E B_i=p_i,\qquad
 \mathbb E B_iB_j=W_{ij}=\lambda(p_i p_j-a_i a_j)\ (i\ne j),
 \qquad B_i\in\{0,1\},\qquad \sum_i B_i\le n .                 \tag{1}
$$
零边际可先删去，最后恢复。下文给出一个一般判据和一个只需控制振幅的推论。在原题中令 $\alpha=1+b/n,\ A=b,\ \gamma=\alpha-b,\ \lambda=1/\alpha$，$p_i=\mu(t_i),\ a_i=\alpha t_i-p_i$。公式对[单锚点任务](ROWS_ZH.md)及满足同样假设的虚拟边际适用。多高标签还须能把合并的计数拆开。

## 1. 层间转移

设 $P=\sum p_i,\ S=\sum a_i,\ D_i=\sum_{j\ne i}W_{ij},\ T=\sum_i D_i$。假定 $T>0$。任选支撑在 $\{0,2,\ldots,n\}$ 的概率律 $\pi$，要求
$$
 \sum_k k\pi_k=P,\qquad \sum_k k(k-1)\pi_k=T .
$$
下文层号 $k$ 只取 $k\ge2$ 且 $\pi_k>0$ 的项。置
$$
 \tau_k=\pi_k k(k-1)/T,\quad
 \Delta_i=D_i-(T/P)p_i .
$$
取对角为零的对称矩阵 $B'$，要求行和为 $\Delta$。置
$$
 W^{(k)}_{ij}=\tau_k(W_{ij}+c_k B'_{ij}),\qquad
 \sum_k \tau_k c_k=0,\qquad
 \sum_k\frac{\tau_k c_k}{k-1}=-P/T.                              \tag{2}
$$
若 $\Delta=0$，可直接取 $B'=0,\ c_k=0$，免去最后一式。

若每个 $W^{(k)}$ 都能分解成非负的 $k$ 元子集完全图，则 (1) 有解。确实，各层边权相加得到 $W$。因 $\sum_i\Delta_i=0$，各层质量恰为 $\pi_k$。各层给第 $i$ 个边际的总贡献为
$$
 \sum_k \tau_k\frac{D_i+c_k\Delta_i}{k-1}
       =\frac PT(D_i-\Delta_i)=p_i .
$$
补上质量 $\pi_0$ 的空集即成。特别地，在层数恰为二且 $k<l$ 时，两层未归一化的边际被唯一确定为
$$
 m_i^{(k)}=\frac{(l-1)p_i-D_i}{l-k},\qquad
 m_i^{(l)}=\frac{D_i-(k-1)p_i}{l-k}.
$$
这也给出了检验两层方案的必要条件，每个分量都在 $[0,\pi_k]$ 或 $[0,\pi_l]$ 内。

## 2. 最小化最大转移系数

若有至少两层，记 $x_k=1/(k-1)$，以 $\tau$ 为权取加权中位数 $m_x$。设
$$
 \delta=\sum_k\tau_k|x_k-m_x| .
$$
满足 (2) 的最小 $\max_k |c_k|$ 恰为 $P/(T\delta)$。由 $\sum\tau_k c_k=0$，将 $x_k$ 换成 $x_k-m_x$ 后的三角不等式给出下界。令 $c_k$ 在 $x_k>m_x$ 时取该下界的负值，在 $x_k<m_x$ 时取正值，在等号处选区间内的值使加权和为零，就取到下界。等价算法是将 $\tau$ 从最小的层开始分成各占一半的两段，跨过半数的那层按比例拆分。

## 3. 行和的精确解

作如下代换
$$
 Y=P^2-S^2,\qquad y_i=P p_i-S a_i,\qquad z_i=P a_i-S p_i .
$$
$T>0$ 保证 $P>S$，于是 $y_i>0,\ \sum y_i=Y,\ \sum z_i=0$。直接展开给出
$$
 W_{ij}=\frac{\lambda}{Y}(y_i y_j-z_i z_j).
$$
以下要求 $2\max y_i<Y$。令
$$
 u_i=\frac{\Delta_i Y}{\lambda y_i},\quad
 L=\frac{\sum_i y_i u_i/(Y-2y_i)}{1+\sum_i y_i/(Y-2y_i)},\quad
 g_i=\frac{u_i-L}{Y-2y_i},\quad
 B'_{ij}=\frac{\lambda}{Y}y_i y_j(g_i+g_j)\quad(i\ne j).
$$
令对角为零。由 $\sum_i y_i g_i=L$，得 $B'$ 的行和恰是 $\Delta$。对每层置 $q_i=c_k g_i y_i,\ r_i=y_i+q_i$，即
$$
 W^{(k)}_{ij}=\frac{\tau_k\lambda}{Y}
       (r_i r_j-z_i z_j-q_i q_j).                               \tag{3}
$$

**多层充分判据。** 逐层检查 $r_i>0$，并令
$$
 M_k=\left\lfloor\frac{\sum_i r_i}{\max_i r_i}\right\rfloor
                    -\mathbf 1_{\{\max r_i\ne\min r_i\}},\qquad
 R_k^2=\max_i(z_i/r_i)^2+\max_i(q_i/r_i)^2 .
$$
对 $k=2$ 要求 $R_k^2\le1$。对 $k\ge3$ 要求
$$
 2M_k\ge3k+1,\qquad
 R_k^2\le\frac{M_k-k-1}{k M_k-k-1}.
$$
全部通过就有 (1)。这是把[完全图分解定理](CLIQUE_ZH.md)的两个负项版本应用到 (3)。

## 4. 三层的统一振幅判据

现在假设 $0<A\le1,\ 0<\lambda\le1,\ \lambda(A+\gamma)=1$ 且
$$
             p_i^2-a_i^2=\gamma p_i-A a_i.                     \tag{4}
$$
这对原题真实低标签恒成立。记
$$
 V=T+P-P^2,\quad h=\lfloor P+1/2\rfloor,\quad e=P-h,\quad
 s=\lceil\sqrt{V+e^2}\rceil,\quad J=h+s,\qquad
 \rho_i=a_i/p_i,\quad \rho=S/P,\quad
 v=\max_i\frac{|\rho_i-\rho|}{1-\rho_i\rho}.
$$

**工作推论。** 若以下条件成立，则有 (1)，仅用总计数 $h-s,h,h+s$ 三层。
$$
 \begin{gathered}
 V\ge\max\{1/5,\ \{P\}(1-\{P\})\},\qquad
 h\ge3,\quad 2s\le h,\quad J\le n,\\
 C=\max_i y_i/Y\le1/(4J),\qquad v\le s/(24P).                   \tag{5}
 \end{gathered}
$$
$s=1$ 时最后一项可放宽到 $v\le1/(16P)$。因而总均值在整数处也可直接使用这一条件。$V$ 较大时允许的振幅随 $\sqrt V$ 增加。

**层权重。** 令 $w=(V+e^2)/s^2$，三个概率从小到大取
$$
                  (w-e/s)/2,\quad 1-w,\quad (w+e/s)/2 .
$$
因为 $s=1$ 时 $V\ge |e|-e^2$，$s\ge2$ 时 $V+e^2>(s-1)^2\ge s/2$，均为非负。它们给出所需均值和方差。最小层至少为 2。因 $V>0$，至少两层有正质量。

**转移系数。** 试取 $m_x$ 为三个可能的 $1/(k-1)$，即使某层取零权重也无妨。按 $k=h-s,h,h+s$ 的顺序，三个 $T\sum\tau_k|x_k-m_x|$ 分别为
$$
 \frac{P(s+e)+V}{h-s-1},\qquad
 \frac{s(h w+e)}{h-1},\qquad
 \frac{P(s-e)-V}{h+s-1}.
$$
第一项至少为 $s/2$。最后一项利用 $V\le s^2-e^2$ 得下界 $(s-e)(h-s)/(h+s-1)$，$s\ge2$ 时至少 $s/4$，$s=1$ 时至少 $1/3$。中项在 $s\ge2$ 时由 $h\ge4,\ w>1/4$ 得下界 $s/6$。在 $s=1$ 时 $w\ge |e|$，中项至少 $w\ge1/5$。故可取 $|c_k|\le6P/s$，在 $s=1$ 时可取 $|c_k|\le5P$。

**振幅。** 由 (4) 有
$$
 D_i/p_i=\lambda[P-\gamma-(S-A)\rho_i],\qquad
 V=\lambda[AP-S(S-A)]-(1-\lambda)P^2.
$$
因此 $|S-A|\le\sqrt P$。当 $S<A$ 时用 $A\le1\le\sqrt P$ 即足够。代入第 3 节的式子得到
$$
 \max_i |u_i|/Y=|S-A|v/P\le v/\sqrt P,\qquad \max_i|z_i|/y_i=v.
$$
又 $\sum y_i u_i=0$。记 $R=\sum_i y_i/(Y-2y_i)\le1/(1-2C)$。在 $L$ 分子中减去 $\sum y_i u_i/Y=0$，可知 $|L|\le(R-1)\max|u_i|/(R+1)\le C\max|u_i|/(1-C)$。由 $C\le1/16$，
$$
 \max_i|g_i|\le\frac{v}{(1-C)(1-2C)\sqrt P}\le \frac{5v}{4\sqrt P}.
$$
写 $b_0=\max_i|c_k g_i|$，当 $s\ge2$ 时 $b_0\le5/(16\sqrt P)$，当 $s=1$ 时 $b_0\le25/(64\sqrt P)$，均小于 $1/4$。故
$$
 \frac{\sum r_i}{\max r_i}\ge\frac{3}{5C}\ge12J/5\ge2J+1,\qquad
 R_k^2\le(16/9)(v^2+b_0^2).
$$
当 $s\ge2$ 时使用 $s^2\le h^2/4$ 本身不足以给出统一的 $v^2$ 界。这里用 $T\le P^2$ 得 $V\le P$，从而 $s^2\le(\sqrt{P+1/4}+1)^2\le3P$，最后一步用 $P\ge7/2$。于是
$$
 P R_k^2\le(16/9)(3/576+25/256)<1/4\le P/(2J+1).
$$
当 $s=1$ 时 $P\ge5/2$，可得
$$
 P R_k^2\le(16/9)(1/640+625/4096)<5/18\le P/(2J+1).
$$
对 $k\ge3$ 取 $M=2k$ 即满足第 3 节条件，因为对应的上界为 $1/(2k+1)$。$k=2$ 也已满足。由此得证。

## 5. 可核查范围

[两层加空集](two_cliques.py)和[多层](clique_layers.py)分别用有理数核对层质量、每个坐标的边际、每个异项矩及判据。两者在 $(d,n)=(9,4),(12,5),(26,9),(19,12)$ 的有理接触点及小扰动上分别有 24 和 16 次实算。这些小维数例子直接使用第 3 节判据，不要求满足第 4 节较保守的统一常数。代码在完全图分解处调用解析定理，不枚举全部子集。

本方法要求足够分散的正权重和受控的振幅。特别是当少数点的 $\rho_i$ 与主体相距过大时，即使它们的总质量很小，也可能违反条件。上面的充分条件本身没有覆盖整个参数表。
