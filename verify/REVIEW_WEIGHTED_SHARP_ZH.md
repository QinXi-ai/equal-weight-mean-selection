# 两两独立抽样的双侧带权界

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

给定有限个边际 $p_i\in[0,1]$ 和权重 $0\le c_i\le1$，令 $\mu=\sum c_i p_i$。存在边际为 $p_i$ 的两两独立二元律，使整个支撑上的每个点都满足
$$
              \left|\sum_i c_i X_i-\mu\right|
              \le \max(3,\sqrt\mu+1).                         \tag{1}
$$
同样可以将右端的 $\mu$ 换成 $\min(\mu,\sum c_i-\mu)$。相对[原双侧界](TWO_SIDED_WEIGHTS_ZH.md)，大均值处的加性常数由 $5/4$ 降至 $1$。这个大均值处的常数不能统一减小，见第 6 节。第 8、9 节进一步将小均值处的常数 3 降至 $20/7$。

## 1. 带权投影的两个矩阵界

去掉零权重，记 $C=\operatorname{diag} c$，$\mathcal L(T)=\operatorname{diag}(T\mathbf1)-T$。对任意给定边际 $q$，按权重非增排列做[前缀投影](WEIGHTED_CAP_ZH.md)第 2 节的抽样。令 $w=Cq,\ m=\sum_i w_i,\ T=\operatorname{Cov}(CX)$。则
$$
 \begin{aligned}
 \mathcal L(T)&\succeq-\operatorname{diag}w+ww^\top/m,\\
 T&\preceq\operatorname{diag}w-ww^\top/K,\qquad
 K=\int_0^1\left\lceil\sum_{i:c_i\ge t}q_i\right\rceil\,dt
       \le m+1 .                                               \tag{2}
 \end{aligned}
$$
分母为零时省略相应零向量项。第一式中，$T=C(\operatorname{diag}q-M)C$，其中 $M$ 半正定、逐项非负且 $M\mathbf1\le q$。因此 $D=\mathcal L(T)+\operatorname{diag}w=CMC+\operatorname{diag}(w-CMc)$ 半正定，$D\mathbf1=w$，由 Cauchy 得第一式。

为证明第二式，写 $I_t=\{i:c_i\ge t\},\ m_t=\sum_{I_t} q_i$。投影矩阵的前缀主块 $P_t$ 的秩为 $\lceil m_t\rceil$，因为谱在 $[0,1]$ 内且至多一个特征值严格介于 0 和 1。对任意实向量 $v$，令 $D_t=\operatorname{diag}(v_i)_{i\in I_t}$。有
$$
 \operatorname{Var}\left(\sum_{I_t}v_i X_i\right)
 =\sum_{I_t}q_i v_i^2-\operatorname{tr}[(P_t^{1/2}D_tP_t^{1/2})^2]
 \le \sum_{I_t}q_i v_i^2-\frac{(\sum_{I_t}q_i v_i)^2}{\lceil m_t\rceil}.
$$
左侧的中心化随机变量按 $t$ 积分即为 $v^\top C(X-q)$。由 Jensen 和积分形式的 Cauchy 得第二式。令 $k=\int_0^1\lfloor m_t\rfloor dt$，则还得到支撑保证
$$
           k\le\sum_i c_iX_i\le K,\qquad K-k\le1 .               \tag{3}
$$

## 2. 极小点与两种状态

按[原双侧界](TWO_SIDED_WEIGHTS_ZH.md)第 1 节的二次式分离，在保持 $\sum c_i p_i=\mu$ 的切片上极小化待检验的多仿射二次式，冻结整数坐标，仍以 $p$ 记活动边际，$\nu=\sum c_i p_i\le\mu$ 为其带权均值。只需给出均值为 $p$、满足支撑且
$$
                     \mathcal L(\operatorname{Cov}(CX))\succeq0 \tag{4}
$$
的检验律。检验律可以有相关。分离产生的最终二元律才需两两独立。冻结部分的偏差为零。

写 $L=\max(2,\sqrt\nu),\ r=\sum c_i\min(p_i,1-p_i)$。若 $r<1$，直接用原双侧界第 2 节的两组稀有事件构造，得到偏差至多 3。若 $1\le r\le L$，取 $\delta_i=\min(p_i,1-p_i)$，以等概率选 $p+\delta$ 和 $p-\delta$，各用一次前缀投影。每侧只有一组不确定，负移时对高边际组取补抽样。由 (2) 第一式，状态内平均拉普拉斯矩阵至少为 $-\operatorname{diag}(C\delta)$。状态间贡献为 $r\operatorname{diag}(C\delta)-(C\delta)(C\delta)^\top$。和矩阵半正定可直接由下述等价论证得到。令 $V$ 为状态内平均协方差，$D=r\operatorname{diag}(C\delta)+\mathcal L(V)$ 半正定，且 $D\mathbf1=rC\delta$，故 $D\succeq(C\delta)(C\delta)^\top$。支撑偏差不超过 $r+1$。

以下设 $r>L$，取 $0<\tau<1$ 使
$$
      \delta_i=\min(\tau p_i,1-p_i),\qquad \sum c_i\delta_i=L .
$$
记未截断组为 $N$，截断组为 $H$，平局放在 $H$。有 $L\tau\ge L^2/\nu\ge1$。以等概率选正移和负移，边际为 $p\pm\delta$。定义
$$
 \begin{aligned}
 A&=\sum_N c_i p_i,\quad P=\sum_H c_i(1-p_i),\qquad \tau A+P=L,\\
 B&=(1+\tau)A,\quad S=(1-\tau)A,\quad R=2P,\qquad B-S=2L-R.
 \end{aligned}
$$
正移时 $H$ 全为 1，$N$ 用 $(1+\tau)p_i$ 投影，故偏差在 $[L-1,L+1]$。负移时 $N$ 的目标边际为 $(1-\tau)p_i$，$H$ 的补集 $Y_i=1-X_i$ 的目标边际为 $2(1-p_i)$。两组的带权均值分别为 $S,R$。若 $H$ 为空，两侧直接投影，以下独立情形的论证即可。

对实列 $v$，写
$$
 D_N=\sum_N c_i p_i v_i^2,\quad J_N=\sum_N c_i p_i v_i,\qquad
 D_H=\sum_H c_i(1-p_i)v_i^2,\quad J_H=\sum_H c_i(1-p_i)v_i .
$$
在 (4) 的二次型中，状态间贡献为
$$
         L\tau D_N+L D_H-(\tau J_N+J_H)^2 .                    \tag{5}
$$
两组分别独立投影时，状态内平均贡献至少为 $-D_N-D_H$，故与上一段相同，令 $D=L\operatorname{diag}(C\delta)+\mathcal L(V)$ 即可得到 (4)。独立取法的支撑还需要另行检查。

## 3. 先抽高边际组的补集

若 $P\le L-1/2$，在负移时先抽 $H$ 的补集。记其带权数为 $Z$，依 (3) 有 $k_H\le Z\le K_H,\ K_H-k_H\le1$，并且 $K_H\le R+1\le2L$。

若 $S+K_H-R\le1$，让 $N$ 独立投影。负移下实际偏差为 $-L+(\sum_N c_i X_i-S)-(Z-R)$，下界由 $\sum_N c_i X_i\ge0$ 得到 $-L-1$，上界由 (3) 至多为 $-L+2$，故满足要求。

否则令 $s=S+Z-R$。由 $K_H-k_H\le1$ 知 $s>0$，由 $K_H\le2L$ 知 $s\le B$。给定 $H$ 后按 $p_i s/A$ 在 $N$ 投影。边际在 $[0,1]$ 内，平均后为 $(1-\tau)p_i$。此时负移的条件带权总均值固定，支撑偏差在 $[-L-1,-L+1]$。

对 (4) 的二次型可先将 $v$ 减去一个常数，使 $J_N=0$。正移和条件负移中 $N$ 投影的拉普拉斯贡献平均至少为 $-D_N$。负移条件均值向量的协方差记为 $V_0$，由于条件带权总均值固定，有 $V_0\mathbf1=0$，故 $\mathcal L(V_0)=-V_0$。在 $v$ 方向上，$N$ 的条件均值为 $s J_N/A=0$，只剩 $H$ 的投影。由 (2) 第二式，$v^\top V_0 v\le2D_H-4J_H^2/K_H$。代入 (5) 得 (4) 的二次型至少为
$$
 (L\tau-1)D_N+(L-1)D_H+(2/K_H-1)J_H^2\ge0 .
$$
最后用 $K_H\le2L,\ J_H^2\le P D_H\le L D_H$。

## 4. 先抽低边际组

下面设 $P>L-1/2$ 且
$$
             \tau\le \tau_0=\frac{2L-1}{2L^2-2L+1}.
$$
负移时先在 $N$ 用 $(1-\tau)p_i$ 投影，记其带权数为 $Z$。令 $s=R+Z-S\in[R-1,R+1]$，给定 $N$ 后在 $H$ 的补集用 $2(1-p_i)s/R$ 投影。确有 $R>2L-1$，且
$$
 \tau\le\tau_0\le\frac{2L-1}{2L+1}\le\frac R{R+2},\qquad
 2(1-p_i)\le\frac{2\tau}{1+\tau}\le\frac R{R+1}
$$
其中用到 $L\ge2$。故条件边际合法，平均后为 $2(1-p_i)$。条件带权总均值仍为常数，支撑满足要求。

在 (4) 中令 $J_H=0$。负移里第二次投影的拉普拉斯贡献至少为 $-2D_H$，条件均值的协方差在 $v$ 方向上只剩 $N$ 的投影，由 (2) 第二式至多为
$$
               (1-\tau)D_N-\frac{(1-\tau)^2 J_N^2}{S+1}.
$$
正移时保留 (2) 第一式中的秩一项，拉普拉斯贡献至少为 $-(1+\tau)D_N+(1+\tau)J_N^2/A$。两侧平均并代入 (5)，得到下界
$$
 (L\tau-1)D_N+(L-1)D_H+
 \left(\frac{1+\tau}{2A}+\frac{(1-\tau)^2}{2(S+1)}-\tau^2\right)J_N^2.
$$
用 $D_N\ge J_N^2/A$ 后，$J_N^2/A$ 的总系数为
$$
 L\tau-1+\frac{1+\tau}2+\frac{(1-\tau)S}{2(S+1)}-\tau^2 A
 =\tau P-\frac{1-\tau}{2(S+1)}\ge L\tau-\tfrac12>0 .
$$
故 (4) 成立。

## 5. 较大的 $\tau$

若 $\tau>\tau_0$，则 $2(L\tau-1)(L-1)\ge1-\tau$，直接使用原双侧界第 4 节的同一次投影。具体地，在负移时对 $N,H$ 的原始坐标按权重统一排序投影，正移不变。设正负两投影的矩阵为 $M^\pm$，令 $W=C(M^++M^-)C/2$。验证
$$
        D=L\operatorname{diag}(C\delta)-\mathcal L(W)\succeq0
$$
即可，因 $D\mathbf1=LC\delta$。两个对角块的二次型分别至少为 $(L\tau-1)D_N,(L-1)D_H$，第二块取补后使用相同的拉普拉斯矩阵。交叉块仅来自负移，行和不超过 $(1-\tau)c_i p_i/2$，列和不超过 $c_j(1-p_j)$，所以其双线性型绝对值至多 $\sqrt{(1-\tau)D_ND_H/2}$。上述关于 $\tau$ 的条件恰好使两块吸收交叉项。支撑由 (3) 直接得到，证明完毕。

## 6. 大均值时加性常数的必要性

取全部权重为 1。若希望统一得到 $\sqrt\mu+C$ 且 $C<1$，令 $\mu=k^2+1$，选足够大的整数 $k$ 使 $\sqrt{k^2+1}+C<k+1$。因均值为整数，支撑偏差至多 $k$，故方差至多 $k^2$。但任意足够多的等小边际，在两两独立下总数方差为 $\mu(1-\mu/n)>k^2$，矛盾。

## 7. 有理算术复算

[独立脚本](review_weighted_sharp.py)枚举 202 个不同的前缀投影律，直接从原子重算 (2) 的两个矩阵不等式和 (3) 的支撑区间。合成的 95 份检验律共有 5,107 个正概率原子，其中独立分组 57 份、先抽高边际组 21 份、先抽低边际组 5 份、统一投影 12 份。逐份核验均值、支撑及 (4) 的半正定性。另按参数计数，$\tau=\tau_0$ 有 13 份，$P=L-1/2$ 有 12 份，$L>2$ 有 23 份。见记录。

## 8. 容量为 1 的先行抽样

加强 (1) 为
$$
              \left|\sum_i c_i X_i-\mu\right|
              \le \max(20/7,\sqrt\mu+1).                        \tag{6}
$$
在第 2 节改取 $L=\max(13/7,\sqrt\nu)$。先设 $r\ge1$。当 $L\ge2$ 已经证明。其余只需重新处理第 4 节中 $13/7\le L<2,\ P>L-1/2,\ \tau\le\tau_0$ 的分支。

先证一个容量引理。若 $q_i\le1/2,\ \sum c_i q_i\le1/2$，则存在边际为 $q_i$ 的抽样且 $Z=\sum c_i X_i\le1$。在概率空间 $[0,1]$ 上按权重从大到小依次分配事件。给第 $i$ 个坐标分配测度 $q_i$ 的事件时，只能用当前负载不超过 $1-c_i$ 的位置。若位置不足，则测度超过 $1-q_i$ 的位置已有负载大于 $1-c_i$，且至少为 $c_i$。计入当前坐标，带权均值将超过
$$
           (1-q_i)\max(c_i,1-c_i)+q_i c_i\ge1/2
$$
产生矛盾。所得抽样满足 $\operatorname{Cov}(CX)\preceq\operatorname{diag}(Cq)$，因为 $(\sum c_i X_i v_i)^2\le Z\sum c_i X_i v_i^2\le\sum c_i X_i v_i^2$。

在负移时对 $N$ 应用容量引理。确有
$$
 q_i=(1-\tau)p_i\le(1-\tau)/(1+\tau)<1/2,\qquad
 S=\frac{1-\tau}{\tau}(L-P)\le(L-1)/2<1/2 .
$$
得到 $0\le Z\le1$。仍取 $s=R+Z-S$，对 $H$ 的补集按 $2(1-p_i)s/R$ 投影。条件边际的上限只须
$$
 1-S\le\frac{R(1-\tau)}{2\tau}
 \quad\Longleftrightarrow\quad
               \tau\le\frac{L}{L+1} .
$$
这由 $\tau\le\tau_0$ 及 $2L^3-4L^2+1\ge0$ 得出。后者在 $L=13/7$ 处严格为正，此后递增。下限由 $R>S$ 得出。条件带权总均值仍固定。第 4 节中 $N$ 先行抽样的方差界改成 $(1-\tau)D_N$，因此最终 $J_N^2/A$ 的系数改成 $\tau P-(1-\tau)/2\ge L\tau-1/2>0$。这就覆盖了所有 $r\ge1$。

## 9. 稀有事件的三种条件分布

设 $r<1$。将原坐标中 $p_i\le1/2$ 的事件和其余坐标的补事件分为两组，按带权均值从大到小记作 $a\ge b$，令其实际带权数为 $A,B$，故 $a+b<1$。所需偏差为 $|(A-a)-(B-b)|$。取 $\theta=6/7$。若 $a\le\theta$，两组各自使用[单侧带权上限](WEIGHTED_CAP_ZH.md)的两两独立律并令两组独立，偏差至多 $2+a\le20/7$。

以下设 $a>\theta$，故 $b<1/7$。将第二组按稀有事件概率大于 $1/3$ 或至多 $1/3$ 分为两部，实际带权数记为 $B_0,B_1$，均值为 $b_0,b_1$。用单侧带权上限抽出 $A$ 组，独立抽取 $B_0$ 组中各个事件。恒有 $A\le a+2,\ B_0\le3b_0$。写
$$
              T=A-a+\theta-(B_0-b_0).
$$
记 $B_1$ 部的边际为 $q_i$。给定上述结果，按以下规则抽取这一部。

* $T<0$ 时，用 $q_i$ 的前缀投影，所以 $B_1\le b_1+1$。
* $0\le T<2b_1$ 时，用 $q_i$ 的单侧带权上限，所以 $B_1\le b_1+2$。
* $T\ge2b_1$ 时，以概率 $1/3$ 用 $3q_i$ 的单侧带权上限，其余取全零。所以 $B_1\le3b_1+2$。

三种情形的条件边际均为 $q_i$。上侧偏差至多 $2+b$。下侧偏差在第一种情形至多 $a+1+2b_0\le2+b$，在后两种情形至多 $2+\theta$，后者直接由 $T$ 的定义得到。

现在验证 (4)。$A$ 组和 $B_0$ 部内部已两两独立，且所有跨部协方差为零。$B_1$ 部内取补不会改变其协方差。写 $w=Cq$，$D=\mathcal L(ww^\top)\succeq0$。上述三种情形中，$B_1$ 部的条件带权协方差的拉普拉斯矩阵分别至少为 $-D,0,2D$。第一项只用到任意两个指示量的乘积非负，第二、三项用到单侧上限给出的两两独立性。故只须
$$
                  \Pr(T\ge0)+2\Pr(T\ge2b_1)\ge1 .
$$
左边是阶梯函数 $\mathbf1_{T\ge0}+2\mathbf1_{T\ge2b_1}$ 的均值。该阶梯函数处处至少为 $3T-3T^2/4$，因为在中间段 $3T\le6b_1<1$，而二次式全局最大值为 3。由 $\mathbb E T=\theta,\ \operatorname{Var}T\le a+b_0<1$，左边至少为 $3\theta-3(\theta^2+1)/4=249/196>1$。这就给出 (4)，结合第 8 节和分离即得 (6)。

[第 8、9 节的复算](review_weighted_small.py)另行核验了 80 次容量装填、18 份条件投影共 759 个原子、21 份稀有事件检验律共 1,481 个原子。条件投影中有 8 份的低组无权总边际超过 1，有 6 份取到 $\tau=\tau_0$，稀有事件中有 7 份同时经过三种条件分布。每份合成检验律均直接从原子核验均值、支撑与 (4)。见复算记录。
