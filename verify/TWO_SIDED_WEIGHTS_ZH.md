# 任意二元边际的双侧带权偏差

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**工作定理。** 给定 $p_i\in[0,1]$，$0\le c_i\le1$，$\mu=\sum c_i p_i$。存在两两独立的二元向量 $X$，边际为 $p_i$，且在整个支撑上
$$
 \left|\sum c_iX_i-\mu\right|\le
 \max\{2+\min(\mu,1),\sqrt\mu+5/4\}\le\sqrt\mu+2.                 \tag{1}
$$
若全部非零权重均为 1，则可取
$$
 \left|\sum X_i-\mu\right|\le\max\{2,\sqrt\mu+5/4\},              \tag{2}
$$
这里略去权重为零的坐标。两式均可把右边的 $\mu$ 换成 $\min(\mu,\sum c_i-\mu)$，这是取补的结果。若只需较短的证明，第 3 节直接给出 $\sqrt\mu+2$。与[先前双侧估计](BALANCED_CAP_ZH.md)相比，不要求边际小于 $1/2$，并将平方根前面的系数降到 1。该首项不能降低，因为等小边际且 $\mu\to\infty$ 时计数标准差可以是 $(1-o(1))\sqrt\mu$。当 $\mu\downarrow0$ 时两个小边际必须可以同时出现，所以统一的 $\sqrt\mu+C$ 需要 $C\ge2$。

## 1. 对单个二次式只需一个检验分布

去掉零权重。对任意在所述支撑非负的多仿射二次式 $F(x)=f+\ell^\top x+x^\top Q x$，其中 $Q=Q^\top,\ Q_{ii}=0$，要证 $F(p)\ge0$。在 $[0,1]^n$ 中保持 $\sum c_i x_i=\mu$ 极小化 $F$，冻结极小点中达到 0 或 1 的坐标。其余边际改记为 $p$，总权重均值记为 $\nu\le\mu$。冻结部分对偏差没有影响，且上界关于均值非减。

记 $C=\operatorname{diag}c$。因为 $Q$ 在 $c^\perp$ 上半正定，$C^{-1}QC^{-1}$ 在零和子空间上半正定，又对角为零，所以存在实向量 $v_i$ 使
$Q_{ij}=-c_i c_j\|v_i-v_j\|^2/2$。例如取 $e_i-e_1$ 在后一二次型下的 Gram 表示。只有一个活动坐标时也成立。对实对称矩阵 $W$ 记 $\mathcal L(W)=\operatorname{diag}(W\mathbf1)-W$。

只要找到支撑合适、均值为 $p$ 的二元律，满足
$$
                   \mathcal L(C\operatorname{Cov}(X)C)\succeq0,   \tag{3}
$$
就有 $\mathbb E F(X)-F(p)=-\sum_k(v^{(k)})^\top
\mathcal L(C\operatorname{Cov}(X)C)v^{(k)}\le0$，其中 $v^{(k)}$ 收集各向量的第 $k$ 个坐标。因此极小值非负。在原边际处按所有多仿射二次式分离，就得到同一份两两独立律。检验 (3) 的分布本身可有相关。

## 2. 需要移动的量不到 1 时

设 $r=\sum c_i\min(p_i,1-p_i)$。当 $r<1$ 时，把 $p_i\le1/2$ 的组记为正组，其余取补作为负组，两组稀有事件的均值和分别记为 $a,b$，$a+b=r$。分别用[单侧上限](WEIGHTED_CAP_ZH.md)并让两组独立，得到原带权和的偏差小于 $2+\max(a,b)\le2+\min(1,\nu)$。此时 (3) 为零矩阵。

**无权时的加强。** 互换组别后可设 $a\ge b$，正组稀有概率为 $u_i$，负组为 $w_j$。$a=0$ 时直接结束。在各组内部用至多两个事件同时发生的分布，每个二元对取概率等于其边际之积，各单点概率由边际补齐。按以下方式耦合两组。

* 负组出现 $j,k$ 时，与正组单点 $i$ 配对，质量为 $w_j w_k u_i/a$。
* 负组单点 $j$ 与正组单点 $i$ 配对，质量为 $w_j u_i[1-(b-w_j)/a]$。负组单点剩余的概率为 $w_j(1-a)$，配正组空集。
* 正组单点剩余概率、正组双点概率都配负组空集。最后用两组均空补齐。

第一项与第二项加总给出所有跨组边际乘积 $u_i w_j$。正组单点 $i$ 被使用至多 $b u_i<(1-a)u_i$，不超过可用量 $u_i(1-a+u_i)$。所有非空状态的总概率不超过 $a+b$，所以最后一步合法。正组计数减负组计数在 $[-1,2]$，中心 $a-b\in[0,1]$，故偏差绝对值至多 2。这证明了小 $r$ 时的 (2)。

## 3. 两个相反的位移与分组投影

现在 $r\ge1$。取 $1\le L\le r$，选 $0<\tau\le1$ 使
$$
 \delta_i=\min(\tau p_i,1-p_i),\qquad \sum c_i\delta_i=L.
$$
当 $L=r$ 时取 $\tau=1$。以概率各半选边际 $q^\pm=p\pm\delta$。使用[前缀投影](WEIGHTED_CAP_ZH.md)第 2 节，按权重从大到小抽样。给定边际 $q$ 的投影协方差是 $\operatorname{diag}q-M$，其中 $M\succeq0,\ M\ge0$ 逐项成立，且 $M\mathbf1\le q$。每个前缀偏差的绝对值都小于 1，因此有
$|\sum c_i(X_i-q_i)|<1$。此外在取补后可用 $\widehat M$，其非对角元与 $M$ 相同，$\widehat M_{ii}=(1-q_i)^2,\ \widehat M\succeq0,\ \widehat M\mathbf1\le1-q$。这也可从包含临时坐标在内的互补投影直接读出。

令 $W=C(M^++M^-)C/2$，有
$$
 \mathcal L(C\operatorname{Cov}(X)C)=A-(C\delta)(C\delta)^\top,\qquad
 A=L\operatorname{diag}(C\delta)-\mathcal L(W).
$$
因 $A\mathbf1=LC\delta$，只须 $A\succeq0$，然后用 Cauchy 即得 (3)。

将未截断坐标记为 $N$，截断坐标为 $H$。总有
$$
 \mathcal L(W)_{NN}\preceq\operatorname{diag}(c_i p_i)_{N},\qquad
 \mathcal L(W)_{HH}\preceq\operatorname{diag}(c_i\delta_i)_{H}.       \tag{4}
$$
第一项使用 $W\succeq0,\ 0\le c_i\le1$ 与行和界。第二项用互补投影重新表示相同的拉普拉斯矩阵，因为 $1-p_i=\delta_i$ 在 $H$ 上成立。

**短证法。** 先取 $L=\min(r,\sqrt\nu)$。在两组上分别独立投影，故交叉块为零。此时 $L\tau\ge1$，因为 $L=r$ 时 $\tau=1$，其余情形 $\tau\ge L/\nu$。由 (4) 得 $A\succeq0$，总偏差小于 $L+2$。这已证明较简洁的统一上界 $\sqrt\mu+2$。

## 4. 两组使用同一个投影

取 $L=\min(r,\sqrt\nu+1/4)$，此时只需一次投影，舍入误差小于 1。若 $\tau=1$，正向位移使 $H$ 确定，负向位移使 $N$ 确定，交叉项仍为零。否则 $L=\sqrt\nu+1/4$，用 (4) 有
$$
 A_{NN}\succeq(L\tau-1)\operatorname{diag}(c_i p_i)_{N},\qquad
 A_{HH}\succeq(L-1)\operatorname{diag}(c_i\delta_i)_{H}.
$$
交叉块 $W_{NH}$ 的非负项仅来自负向位移。其行和至多 $(1-\tau)c_i p_i/2$，列和至多 $c_j\delta_j$，后者用互补投影。于是对实向量 $x,y$，
$$
 |x^\top W_{NH}y|^2\le\frac{1-\tau}{2}
       \left(\sum_N c_i p_i x_i^2\right)
       \left(\sum_H c_j\delta_j y_j^2\right).
$$
为使 $A\succeq0$，只须 $2(L\tau-1)(L-1)\ge1-\tau$。代 $\tau\ge L/\nu$，左减右再乘 $\nu$ 至少为
$$
 2(L^2-\nu)(L-1)-\nu+L=\tfrac38\sqrt\nu+\tfrac5{32}>0.
$$
故 (3) 成立，偏差绝对值小于 $L+1\le\sqrt\nu+5/4$。结合第 2 节和分离，定理得证。

## 5. 使用范围

把一般权重按最大值归一，再乘回即可。若有符号权重，用二元取补使其非负，相应更改均值。对任意有限输出，把各处代价减去该处最小值，以各处的最大极差为单位。按[单侧上限第 5 节](WEIGHTED_CAP_ZH.md)在保持各处期望代价不变时分解为至多两点的边缘律，再用 (1) 即可。由于新的二点代价可能具有正的下端点，活动部分的总均值至多为平移后的原总均值。

例外标签的每个激活分组，均值为 $2m_j$ 时可将原偏差 $\sqrt{3m_j}+3$ 改为 $\max(2,\sqrt{2m_j}+5/4)$。该定理本身只给一个线性和的双侧保证。

## 6. 复算

[有理脚本](audit_two_sided.py)直接枚举两侧投影的所有正概率原子，核对前缀误差、两个主块的矩阵不等式、交叉块行列和及由原始协方差恢复的拉普拉斯矩阵。对非平方数取不超过理论值的有理位移，另外检验该位移的充分条件。另枚举小总量时各组内及跨组的联合概率。日志记录了 225 组小总量耦合、6,552 个原子，162 对投影、4,965 个原子，后者中 60 对具有非零交叉块。
