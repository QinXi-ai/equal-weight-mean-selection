# 任意边际下两两独立计数的精确整数区间

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

设 $m>0$，$0\le a\le b$ 为整数。对任意有限个 $p_i\in[0,1]$，只要求 $\sum p_i=m$，以下两件事等价。

1. 总能取一份边际为 $p_i$ 的两两独立二元律，满足 $a\le\sum X_i\le b$。
2. 记 $L=m-a,\ U=b-m$，则
   $$
       L>0,\qquad LU\ge m,\qquad a=0\quad\text{或}\quad L\ge1 . \tag{1}
   $$

特别地 $U\ge1$ 总由 (1) 得出。$m=0$ 时只须 $a=0$。条件中的总能取是对任意标签数和所有边际而言，给定某一列边际时必要条件可以更弱。

## 1. 必要性和边界

取 $n>m$ 个相等的边际 $m/n$。两两独立使总数的方差为 $m(1-m/n)$。区间支撑意味着 $\mathbb E[(\sum X_i-a)(b-\sum X_i)]\ge0$，即 $LU\ge m(1-m/n)$。令 $n\to\infty$，结合 $a\le m\le b$ 即得前两项。

若 $a\ge1$ 而 $0<L<1$，取 $a-1$ 个恒为 1 的标签和两个边际 $1-\varepsilon,L+\varepsilon$，其中 $0<\varepsilon<1-L$。最后两个同时为 0 的概率为 $\varepsilon(1-L-\varepsilon)>0$，违反下端点。

若 $a=0$，则 (1) 等价于 $b\ge m+1$，已有[单侧计数证明](PAIR_CAP_ZH.md)。以下设 $a\ge1$。

## 2. 分离和固定计数投影

对任意在允许二元点上非负的多仿射二次式 $F(x)=f+\ell^\top x+x^\top Qx$，其中 $Q$ 对称且对角元为零，在立方体切片 $\sum x_i=m$ 取极小点。冻结其所有整数坐标，令 $f_1$ 为冻结的 1 的个数。仍把活动坐标上的极小点记为 $p$，其和为 $\nu=m-f_1$。没有活动坐标时极小值显然非负。

令 $\Sigma=\operatorname{Cov}X$，$\mathcal L(\Sigma)=\operatorname{diag}(\Sigma\mathbf1)-\Sigma$。只要在活动坐标上构造一份均值为 $p$、满足支撑且 $\mathcal L(\Sigma)\succeq0$ 的检验律即可。事实上 $Q$ 在零和子空间上半正定，故 $Q_{ij}=-\|v_i-v_j\|^2/2$，其中 $v_i$ 为某些实向量。取某个基准坐标 $j_0$，对 $e_i-e_{j_0}$ 使用该半正定型即得此表示。于是
$$
 \mathbb E F(X)-F(p)=\operatorname{tr}(Q\Sigma)
      =-\sum_d (v^{(d)})^\top\mathcal L(\Sigma)v^{(d)}\le0 .
$$
这里 $v^{(d)}$ 是所有 $v_i$ 的第 $d$ 个坐标组成的列。故极小值非负。对原始边际做有限维凸分离，便得到一份同时满足全部一阶和异项矩的二元律。

采用[投影抽样](WEIGHTED_CAP_ZH.md)第 2 节。给定 $q\in[0,1]^n$，$k=\lceil\sum q_i\rceil>0$，加一个哑坐标以补至整数 $k$ 后做固定大小投影。删除哑坐标后总数只取 $\lfloor\sum q_i\rfloor,\lceil\sum q_i\rceil$，且
$$
             \operatorname{Cov}X\preceq
                    \operatorname{diag}q-qq^\top/k .             \tag{2}
$$
因为在保留哑坐标时，投影矩阵逐项平方得到的 $M$ 半正定，$M\mathbf1=q_{\rm full}$，$\mathbf1^\top M\mathbf1=k$。由 Cauchy 再限制到原坐标得 (2)。边际和为零时直接取全零。还可用 $\operatorname{Cov}X=\operatorname{diag}q-M_{\rm old}$ 及 $M_{\rm old}\mathbf1\le q$。

## 3. 主情形的条件投影

令 $\gamma=U/L,\ \alpha=\gamma/(1+\gamma)$，$r(t)=\sum_i\min(p_i,(1-p_i)/t)$。先设 $r(\gamma)>L$，由连续性取 $0<\tau<1$ 使
$$
 \delta_i=\min(\tau p_i,(1-p_i)/\gamma),\qquad \sum\delta_i=L .
$$
未截断组 $N$ 满足 $\delta_i=\tau p_i$，截断组 $H$ 满足 $\delta_i=(1-p_i)/\gamma$，平局放在 $H$。有 $U\tau\ge UL/\nu\ge1$。测试律以概率 $1-\alpha,\alpha$ 选择正移和负移，条件均值分别为 $q^+=p+\gamma\delta,\ q^-=p-\delta$。它们的活动总数分别固定为 $b-f_1$ 和 $a-f_1$。

正移时 $H$ 全为 1，$N$ 按 $q_N^+=(1+\gamma\tau)p_N$ 投影，恰取 $B=b-f_1-|H|$ 个。严格不等式 $r(\gamma)>L$ 保证 $N$ 非空且 $B>0$。

负移时先对 $H$ 的补集用 (2)，边际为 $h_i=(1-p_i)/\alpha$。令 $R=\sum_H h_i,\ K=\lceil R\rceil$，所得补集数为 $Z$。于是
$$
 K\le b-a,\qquad
 s=a-f_1-|H|+Z\ \in[0,B] .
$$
第一式来自 $\sum_H(1-p_i)\le\gamma L=U$ 和 $U/\alpha=b-a$。第二式的下界来自 $\mathbb E s=\sum_N q_i^-\ge0$ 与 $s$ 仅取其期望相邻的整数，上界来自 $Z\le K\le b-a$。给定 $H$ 的结果，用边际 $(s/B)q_N^+$ 再在 $N$ 内固定大小投影。因 $q_N^-,q_N^+$ 成比例，平均后的边际恰是 $q_N^-$。

验证矩阵时，任取实列 $v$。$\mathcal L(\Sigma)\mathbf1=0$，故可先减去一个共同常数，使 $\sum_N p_i v_i=0$。于是负移时给定 $H$ 后，$N$ 的条件加权均值也总为 0。记
$$
 A=\sum_N p_i v_i^2,\quad D=\sum_H(1-p_i)v_i^2,\quad
 J=\sum_H(1-p_i)v_i,\quad P=\sum_H(1-p_i)\le U .
$$
按两状态取平均，状态内方差由 (2) 至多为 $A+D-J^2/(\alpha K)$。状态均值间的方差是 $\gamma(v^\top\delta)^2=J^2/\gamma$。若 $H$ 为空，所有涉及 $H$ 的项直接删除。否则
$$
 \operatorname{Var}(v^\top X)
 \le A+D+\left(\frac1\gamma-\frac1{\alpha K}\right)J^2
 \le A+D+\frac{L-1}{U}J^2
 \le A+LD .
$$
这里依次使用 $\alpha K\le U$ 与 $J^2\le PD$。两端的计数固定，故 $\Sigma\mathbf1=U\delta$。于是
$$
  v^\top\operatorname{diag}(\Sigma\mathbf1)v=U\tau A+LD\ge A+LD .
$$
这给出所需半正定性。

## 4. 位移较小的情形

若 $r(1)\ge1$ 且 $r(\gamma)\le L$，可选一个 $t>0$，使 $l=r(t)\in[1,L]$ 且 $u=tr(t)\in[1,U]$。若 $r(\gamma),\gamma r(\gamma)$ 均至少为 1，取 $t=\gamma$。若 $r(\gamma)<1$，则 $\gamma>1$，在 $[1,\gamma]$ 取 $r(t)=1$。若 $\gamma r(\gamma)<1$，由 $tr(t)$ 单调不减，在 $[\gamma,1]$ 取 $tr(t)=1$。

此时令 $\delta_i=\min(p_i,(1-p_i)/t)$，以概率 $1/(1+t),t/(1+t)$ 选均值 $p+t\delta,p-\delta$。正移时截断组 $H$ 全为 1，仅在 $N$ 投影。负移时 $N$ 全为 0，仅在 $H$ 的补集投影。因 $a,b$ 为整数，两个条件计数均值及其相邻整数都在 $[a,b]$ 内，已计入冻结坐标。两状态内方差的加权平均记为 $V$，有
$$
 \Sigma=V+t\delta\delta^\top,\qquad
 \mathcal L(V)\succeq-\operatorname{diag}(p_N,1-p_H).
$$
后一式由每个投影 $\operatorname{Cov}X=\operatorname{diag}q-M_{\rm old}$、$M_{\rm old}\succeq0$ 和 $M_{\rm old}\mathbf1\le q$ 得出。因 $u,l\ge1$，矩阵 $A_0=u\operatorname{diag}\delta+\mathcal L(V)$ 半正定。又 $A_0\mathbf1=u\delta$，故 Cauchy 给出 $A_0\succeq t\delta\delta^\top$，即 $\mathcal L(\Sigma)\succeq0$。

最后若 $r(1)<1$，采用[双侧计数](TWO_SIDED_WEIGHTS_ZH.md)第 2 节的两组稀有事件耦合。写 $m=z+x-y$，其中 $z$ 为整数，$x,y$ 是两组稀有事件均值和，$x+y<1$。$x>y$ 时所得总计数在 $[z-1,z+2]=[\lfloor m\rfloor-1,\lceil m\rceil+1]$，$x<y$ 时反向，仍为右边区间。两种区间均在 $[a,b]$ 内。若 $x=y$，则 $m=z$，可任选 $[z-1,z+2]$ 或 $[z-2,z+1]$ 中容得下的一种，此时 $L,U$ 均为整数且 $LU\ge m=a+L\ge2$。所用耦合本身已经两两独立。这完成充分性证明。

## 5. 对单位质量盒的直接用法

设 $m\in[(i-1)/k,i/k]$。单侧 $[0,\lceil i/k\rceil+1]$ 可用。对任意 $a\ge1$，令 $x=i-1-ak,\ y=bk-i$，若 $x,y\ge k$ 且
$$
  \min\{x(y+1)-(i-1)k,\ (x+1)y-ik\}\ge0 ,
$$
则整个闭区间都可用 $[a,b]$。这是因为 $(m-a)(b-m)-m$ 为凹函数。这里没有交叉项条件。

## 6. 独立的有理算术检查

[检查程序](review_count_sharp.py)从投影的全部正概率原子重新计算条件总数、边际、协方差和 $\mathcal L(\Sigma)$ 的半正定性。112 组检验律共 3,507 个原子，其中 109 组有两类活动坐标，108 组的 $H$ 补集均值非整数，16 组在 $LU=m$ 处，27 组有冻结的 1。另核验 2,808 个非零下端点质量盒的最小整数上端点。见记录。算例用于复核计算，任意实边际的结论由上述分离证明给出。
