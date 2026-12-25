# 线性修正的边权与固定大小抽样

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

设 $m>k\ge2$，$x_i>0$，$\sum x_i=1$。给定边权
$$
 W_{ij}=x_ix_j(1+r_i+r_j),\quad i\ne j,\qquad W_{ii}=0.
$$
目标是在大小恰为 $k$ 的子集上抽样，使两点同时入选的概率与 $W_{ij}$ 成正比。一般的正权重可先除以权重和。若 $\bar r=\sum x_i r_i$ 非零且 $1+2\bar r>0$，将 $r_i$ 换为 $(r_i-\bar r)/(1+2\bar r)$，只把所有边同时除以一个正数。以下 $\sum x_i r_i=0$，要求 $\min_i r_i>-1/2$。

## 1. 可逐项计算的充分判据

写
$$
 \begin{gathered}
 y_i=x_i(1+r_i),\quad z_i=r_i/(1+r_i),\quad
 \rho_i=k y_i(1-z_i^2),\quad B=\sum_i y_i\rho_i,\quad L=1-B/k,\\
 p_i=y_i(k-\rho_i)/L,\quad D_i=k y_i(1-\rho_i)/L,\quad
 Z_i=z_i/(1-\rho_i),\quad Y_i=1/(1-\rho_i)-1/(1-B),\\
 a=(k-1)L/k,\quad b=(k-1)(1-B)/k^2,\quad
 E_Z=a Z^\top D Z,\quad E_Y=bY^\top D Y,\quad h=Z^\top D Y .
 \end{gathered}
$$
$D$ 为对角阵。要求 $\max \rho_i<1,\ \max p_i<1$。再令
$$
 b'=\frac b{1+E_Y},\quad
 \Delta=1-E_Z+a b'h^2,\quad Z'=Z-b'hY,\qquad
 S=\sum_i p_i(1-p_i).
$$
若 $\Delta>0,\ S\ge10/7$，并且[双方向定理](TWO_CONTRASTS_ZH.md)表中至少有一行使
$$
           d_z:=\frac{a}{\Delta}(\operatorname{osc}Z')^2\le 4J(S),
 \qquad   d_y:=b'(\operatorname{osc}Y)^2\le 4J(S)\omega/K,                  \tag{1}
$$
其中 $K=\max(K_0,\min(k,m-k))$，则所求联合律存在。可以逐项用[有理程序](linear_clique.py)检查它。某一行不满足只是这个充分判据没有给出分解。

**证明。** 恒有
$$
 W_{ij}=y_i y_j(1-z_i z_j)\quad (i\ne j),\qquad
 \sum_i y_i=1,\quad \sum_i y_i z_i=0,\quad
 \sum_{i,j}W_{ij}=L .
$$
使异项原始矩等于 $k(k-1)W_{ij}/L$，固定大小时由行和得到唯一可能的边际 $p_i$。它们的和为 $k$。将对角填成 $p_i$，再减去 $pp^\top$ 得到候选协方差 $V$。记 $T=\sum D_i=k(1-B)/L$。展开给出
$$
 V=D-D\mathbf1\mathbf1^\top D/T-D(aZZ^\top-bYY^\top)D,\qquad
 Z^\top D\mathbf1=Y^\top D\mathbf1=0.                            \tag{2}
$$
也可先写 $V=D+k(k-1)(yy^\top-(yz)(yz)^\top)/L-pp^\top$，其中 $yz$ 是逐项乘积，然后将第一项积和最后一项积配方。

在 $D^{1/2}\mathbf1$ 的正交补上，先把恒等阵加上 $bD^{1/2}YY^\top D^{1/2}$，其逆等于恒等阵减 $b'D^{1/2}YY^\top D^{1/2}$。再扣除 $aD^{1/2}ZZ^\top D^{1/2}$ 的正定条件恰为 $\Delta>0$。由两次秩一求逆，
$$
         V_{\mathcal H}^{-1}=D^{-1}+(a/\Delta)Z'(Z')^\top-b' YY^\top
               \quad(\mathcal H=\mathbf1^\perp).
$$
故 (1) 足够。取补向量时协方差不变，边际和换为 $m-k$。

## 2. 供区间证明使用的界

置 $M=k\max x_i<1/2,\ R=\max |r_i|<1/2$，令
$$
 d_0=1-M-(1-2M)R,\quad q=M(1+2R)/(1+R),\quad
 E=(k-1)\sum_i x_i r_i^2 .
$$
有
$$
 \begin{aligned}
 \rho_i&\le q,\qquad p_i\le M(1+R)/(1-q/k),\\
 S&\ge k[1-M(1+R)/(1-q/k)],\\
 E_Z&=(k-1)\sum_i\frac{x_i r_i^2}{1-kx_i+(1-2kx_i)r_i}\le E/d_0,\\
 d_y&\le\frac1k\left(\frac q{1-q}\right)^2,\qquad
 d_z\le \frac{4R^2}{d_0^2(1-E/d_0)}+d_y\quad(E<d_0).
 \end{aligned}                                                   \tag{3}
$$
分母恒等式来自 $Z_i=r_i/[1-kx_i+(1-2kx_i)r_i]$。$d_y$ 使用 $b'\le b\le1/k$。对每对下标令 $z=Z_i-Z_j,\ y=Y_i-Y_j$，则由两项 Cauchy 不等式，
$$
 \frac{a(z-b'h y)^2}{1-E_Z+ab'h^2}
       \le \frac{a z^2}{1-E_Z}+b' y^2 .
$$
上界无需将 $Z$ 与 $Y$ 在求逆前分别放大。另有
$$
 E_Y=\frac{k-1}{kL}\left[(1-B)\sum_i\frac{y_i}{1-\rho_i}-1\right]
     \le\frac{q^2}{4(1-q)} .
$$
最后一步用凸函数 $1/(1-\rho)$ 在 $[0,q]$ 上的弦，得括号内至多 $B(q-B)/(1-q)$。

## 3. 核验

[独立重算](audit_two_contrasts.py)从未去平均的边权直接构造原始矩，再核对 (2)、受限逆、极差和能量上界。32 个矩阵在六组判据中分别有 32、28、30、32、31、32 个通过。另对其中八个矩阵检查 108 个逐坐标逆方差比较和 16 组二阶微分与迹恒等式。具体数字见日志。这些检查核对代数转换，所有矩阵的存在性依赖双方向定理的极小值证明。
