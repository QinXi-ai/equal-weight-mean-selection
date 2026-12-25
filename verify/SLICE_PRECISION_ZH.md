# 固定总数下的逆协方差判据

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

## 1. 工作定理

令 $0<p_i<1,\ \sum p_i=k\in\mathbb Z,\ s_i=p_i(1-p_i),\ S=\sum s_i\ge5/2$。给定对称矩阵 $V$，对角为 $s$，满足 $V\mathbf1=0$ 且在 $\mathcal H=\mathbf1^\perp$ 上正定。以下逆均在 $\mathcal H$ 上取，矩阵等式在该空间上的含义是二次型相等。若有实对角阵 $X$ 使
$$
  V_{\mathcal H}^{-1}= X+j(S)G,\qquad
  j(S)=a\left(1-\frac{5}{2S}\right)^2,\qquad
  G=ZZ^\top-YY^\top,                                             \tag{1}
$$
其中 $Z,Y$ 行数等于标签数，$\max_i\|Z_i\|\le1$，并且满足以下两种条件之一，
$$
 \begin{array}{c|cc}
 &a& Y\\ \hline
 \text{正项}&9/100&0\\
 \text{允许负项}&7/80& \max_i\|Y_i\|^2\le .04/K,\quad K\ge\max(k,64)
 \end{array}
$$
则有同一个二元向量，均值 $p$、协方差 $V$，并且**每次恰有 $k$ 个 1**。可在 $Z,Y$ 的所有行上分别加同一向量，因为这不改变限制在 $\mathcal H$ 上的二次型。边际为 0 或 1 时直接删掉确定坐标。

和[无总数约束的结论](PRECISION_ZH.md)不同，这里允许精度矩阵沿 $\mathbf1$ 方向发散。固定总数的约束也产生困难。例如 $k=1$ 时仅由各边际即可确定所有矩，不能直接向逆矩阵添加任意小的非零项。式 (1) 在方差总和接近 $5/2$ 时减小修正量，借助[固定总数引理](FIXED_SIZE_ZH.md)处理此边界。

下文只使用有理常数。记 $d_*=.29$。正项情形取 $(b,R,L_1,\rho)=(1,1,2,4)$，允许负项时取 $(1.004,1.001,2.02,4.013)$。这里 $b$ 仅表示本证明的算子范数界。

## 2. 对每个边际构造同一族矩阵

暂定 $p$，令 $j$ 从 0 变到 $j(S)$，解 (1) 的对角约束，要求 $X=\operatorname{diag}(1/D_i)$，$0<D_i\le d_*$。也用 $D$ 表示以 $D_i$ 为对角的矩阵。记
$$
 T=\sum D_i,\qquad B=D^{-1/2}VD^{-1/2},\qquad
 F=[Z\ \ Y],\qquad \tau=b/S+\rho j,\qquad r=d_*\tau.
$$
要证全过程中有解，且
$$
 S/b\le T\le\frac{S+d_*}{1-d_* j},\qquad
 \|B\|\le b,\qquad \max_i\|(D^{-1}VF)_i\|\le L_1 .                \tag{2}
$$
另有分解
$$
 I-B=G_+-G_-,\quad G_\pm\succeq0,\quad
 \|G_++G_-\|\le b,\qquad
 \sum_{\pm}\max_i (G_\pm)_{ii}/D_i\le\tau.                     \tag{3}
$$
所有矩阵算子范数均为欧氏范数。

$j=0$ 时在 $T\ge S$ 取 $D_i(1-D_i/T)=s_i$ 的小根，使 $\sum D_i=T$。存在性由左侧的根和连续递减及在 $T=S$ 处不小于 $S$ 得到。各根 $<d_*$，且 $V=D-D\mathbf1\mathbf1^\top D/T$。由固定总数引理的 $\gamma=1,\ A=\sqrt T,\ a_i=D_i/\sqrt T$ 情形，这一矩阵有真实联合律。

### 2.1 逆矩阵与连续延拓

先在存在正解且 $\max D_i\le d_*$ 的分支上验算。去掉负项 $-jYY^\top$，得到
$$
 B_0=P-jP Z_*(I+j Z_*^\top P Z_*)^{-1}Z_*^\top P,\quad
 P=I-ww^\top,\quad w=D^{1/2}\mathbf1/\sqrt T,\quad
 Z_*=D^{1/2}Z,\quad Y_*=D^{1/2}Y.
$$
这是在 $w^\perp$ 上求逆，故 $0\preceq B_0\preceq I$。在这一空间恢复负项，即
$$
 B=B_0+j B_0Y_*(I-jY_*^\top B_0Y_*)^{-1}Y_*^\top B_0 .
$$
先用 $B\succeq B_0$，因 $\operatorname{tr}(I-B_0)\le 1+jT$，得到 $T-S\le d_*(1+jT)$，即 (2) 的上界。整个过程可从 $j=0$ 延拓，也可先用正定逆的序关系得到 $B\succeq B_0$。设 $\omega=\max_i\|Y_i\|$。允许负项时由 $S\le k\le K$ 知 $\omega\le .025$ 且
$$
 \epsilon=j\omega^2 T
 \le (7/80)(.04)(1+d_*/64)/(1-d_*\,7/80)
 <.0038<.062^2,\qquad (1-\epsilon)^{-1}\le b .
$$
故中间逆始终正定。正项情形 $\epsilon=0$。由 $B\preceq b I$，有 $S\le bT$。

取 $G_+=I-B_0,\ G_-=B-B_0$。前者的对角除以 $D_i$ 至多 $1/T+4j$，因为 $\|(D^{-1/2} P Z_*)_i\|=\|Z_i-\sum D_j Z_j/T\|\le2$。此外
$$
 \max_i\|(D^{-1/2} B_0 Z_*)_i\|\le2,\qquad
 \max_i\|(D^{-1/2} B_0 Y_*)_i\|\le 2\omega+\sqrt\epsilon .
$$
第一式把 $PZ_*$ 右乘 $(I+j Z_*^\top P Z_*)^{-1}$。第二式还用到 $\|(I+j Z_*^\top P Z_*)^{-1}\sqrt j\, Z_*^\top P\|\le1/2$，这是标量 $x/(1+x^2)\le1/2$。故负项对角除以 $D_i$ 至多 $jb(.112)^2<.013j$，算子范数至多 $b\epsilon$。这里 $\|G_++G_-\|\le 1+\epsilon/(1-\epsilon)\le b$。又 $\|\sqrt j B_0 Z_*\|\le1$，所以恢复负项后，前两式的右端分别可用 $2+.112 b\sqrt\epsilon<2.007$ 和 $.112b<.113$。平方相加得 $L_1$ 界。无负项时直接用 2。至此得 (2)、(3)。

$\tau\le .402$，因为 $b/S+\rho j(S)$ 关于 $1/S\in[0,.4]$ 凸。若某 $D_i$ 达到 $d_*$，则 $s_i=D_i B_{ii}\ge d_*(1-d_*\tau)>1/4$，矛盾。又 $D_i\ge s_i/b$。对角约束的雅可比矩阵为 $-M,\ M=V\circ V$，其中 $\circ$ 为逐项乘积。若 $x^\top M x=0$，则 $\sum x_i v_i^2=0$ 对每个 $v\in\mathcal H$ 成立，取 $v=e_i-e_j$ 得 $x=0$，因为至少有三个坐标。因此可用隐函数定理继续，前述界保证不会在有限参数处失去解。对相同 $p,j$，在固定对角的正定矩阵上 $\log\det_{\mathcal H} V-j\operatorname{tr}(GV)$ 严格凹，任何满足 (1) 的解都是驻点。因此解唯一，包括定理输入未指定正对角时的情形。

### 2.2 到确定坐标的连续性

在 $\sum p_i=k,\ 0\le p_i\le1,\ S\ge5/2$ 上保持 $Z,Y$ 与 $K$ 固定。若一个 $p_i$ 趋于 0 或 1，由 $s_i\ge D_i(1-r)$ 得 $D_i\to0$。由 (2) 的公式取任意收敛子列的极限，删除这些行列后仍是剩余坐标同一参数的唯一解。故连续延拓成立。剩余总数若变小，原来的 $K$ 仍可用。

## 3. 极小点的二阶式

对标签数归纳。$S=5/2$ 时已由 $j=0$ 处理，出现确定坐标由上一节和归纳处理。取在所有 $k$ 元子集上非负的二次式
$$
 F_0(x)=c+\ell^\top x+x^\top Qx,\qquad
 \mathcal L(p)=c+\ell^\top p+p^\top Qp+\operatorname{tr}(QV).
$$
若某处取负，取足够小的 $\delta>0$，使 $\mathcal L(p)-\delta\|p\|^2$ 在第 2.2 节紧集上的极小点仍满足 $\mathcal L<0$。此点无确定坐标且 $S>5/2$。与无总数的证明一样，用 $x_i^2=x_i$ 改写二次式，在该点选定二次系数矩阵 $W=Q+\operatorname{diag}c'$，使
$$
 R_0=VWV,\qquad \operatorname{diag}R_0=0 .
$$
这利用了 $M$ 可逆。之后固定这一表示。记
$$
 H=D^{-1/2} R_0 D^{-1/2},\quad E=\operatorname{diag}(1-2p_i),\quad
 v=V D^{-1/2}t=D^{1/2}Bt,\quad d=\mathbf1^\top Ev .
$$
沿 $p+sv$ 对 $s$ 取导，$X'$ 是对角阵，$x'$ 是其对角向量，$j',j''$ 专指对 $S$ 的导数。由 $S'=d,\ S''=-2\|v\|^2$ 及求逆微分，
$$
 \begin{split}
 M x'&=-Ev-j'd\,\operatorname{diag}(VGV),\\
 \tfrac12\mathcal L''&=t^\top Ht+
 \operatorname{tr}\big[R_0(X'+j'dG)V(X'+j'dG)\big]
 +(j'\|v\|^2-j''d^2/2)\operatorname{tr}(R_0G).                  \tag{4}
 \end{split}
$$
$X''$ 的项由零对角消失。极小点必须对所有 $t$ 有 $\mathcal L''/2\ge\delta\|v\|^2$。$H=0$ 会使 (4) 恒为零，已不可能。故对称零迹的 $H$ 有负特征值，记其绝对值之和为 $A_-$。正特征值之和也为 $A_-$，且 $\|H\|\le A_-$。

## 4. 控制对角导数

记 $y=D^{3/2} x'$，它是 $t$ 的线性函数。以下给出算子范数界
$$
 \|y\|\le L\|t\|,\qquad
 L=b\left(1+\frac{br+bL_1R\,d_* j'T}{1-(2+b)r}\right).            \tag{5}
$$
置 $C=D^{-1/2}(I-B)D^{-1/2}$，$r_i=1-B_{ii}$。直接展开有
$$
 N=D^{1/2}(D^{-1}MD^{-1})D^{-1/2}
   =I-2\operatorname{diag}r_i+D K_0,\quad
 K_0=D^{1/2}(C\circ C)D^{1/2}.
$$
有 $\|K_0\|\le b\tau$。确实，将 $C=C_+-C_-$ 按 (3) 分开，对任意向量 $u$，逐项乘积的四个半正定项的二次型之和控制 $|u^\top K_0u|$。它们的和为 $(G_++G_-)\circ(C_++C_-)\preceq b\tau I$。因此 $\|N^{-1}\|\le [1-(2+b)r]^{-1}$。又 $r_i\le D_i\tau\le s_i$，第二步用 $s_i\ge D_i(1-r)$。于是 $1-2r_i\ge |1-2p_i|$，反解 $N$ 时先只用对角部分可得
$$
 \|N^{-1}E\|\le1+\frac{br}{1-(2+b)r}.
$$
由 (2)，$\|D^{-1/2}\operatorname{diag}(VGV)\|\le d_* L_1 b R\sqrt T$。这是因为 $\|D^{1/2} F\|_{\rm F}^2\le RT$，并且对第 $i$ 项用 $\|(D^{-1}VF)_i\|\le L_1$ 估计乘积的一边。再用 $|d|\le b\sqrt T\|t\|$，将 (4) 第一行左乘 $D^{-1/2}$ 即得 (5)。

## 5. 在负特征值所在空间求和

用 $t$ 依次取 $H$ 的负特征空间的一组标准正交基，对 (4) 求和。首项为 $-A_-$。其余各项的上界如下。

* 在 $\operatorname{tr}(R_0 X' V X')$ 中，$V$ 换为 $D$ 时为零。故原式等于 $-\operatorname{tr}[H\operatorname{diag}(y) C\operatorname{diag}(y)]$。在正负两项 $C_\pm$ 上分别求和，所得两个半正定矩阵各自至多 $L^2\max_i(C_\pm)_{ii}I$，因为 $\sum yy^\top\preceq L^2 I$。正、负特征值总量相等，所以此项之和至多 $A_-\tau L^2$。
* 交叉项中 $\operatorname{tr}(R_0 X' V G)$ 是 $t$ 的线性函数。其范数至多 $A_-L_1 R\sqrt T L$。确实把迹写为 $H$ 与 $\operatorname{diag}(y)(D^{-1}VF)\operatorname{diag}(I,-I) F^\top D^{1/2}$ 的乘积迹，使用两个 Frobenius 范数和 $\|H\|\le A_-$。由 $d$ 的线性函数范数界，这一项总共至多 $2 A_- j'b L_1 R T L$。
* 有 $|\operatorname{tr}(R_0 G)|\le A_- RT$，$|\operatorname{tr}(R_0 G V G)|\le A_- b R^2 T^2$。第一个用 $F$ 的 Frobenius 范数，第二个用 $\|B\|\le b$。又 $\sum d^2\le b^2 T,\ \sum\|v\|^2\le b^2 T$。

合起来只须
$$
 \tau L^2+2b L_1 R j'T L+b^3 R^2(j')^2T^3+
       b^2R(j'+|j''|/2)T^2 <1 .                                  \tag{6}
$$
取 $u=1/S,\ h=(1+d_*u)/(1-d_* j),\ c=5a(1-5u/2)$。则 $T\le h/u,\ j'=cu^2,\ j''=5a u^3(15u/2-2)$。在 $0\le u\le .4$ 分别作 1,600 段有理外包，[程序](guard_slice_precision.py)验证正项情形左侧小于 $.98$，允许负项时小于 $.96$。在每段上 $j,c$ 用左端，$u$ 用右端，$\tau$ 和绝对值用较大的端点值。故求和后严格为负，与二阶必要条件矛盾。由有限维分离得到第 1 节的联合律。

## 6. 使用方式

若精度矩阵已写成 $X+Z_1 Z_1^\top-Y_1Y_1^\top$，直接检查 $\max\|(Z_1)_i\|^2\le j(S)$ 及 $\max\|(Y_1)_i\|^2\le .04j(S)/K$。$j(S)>0$ 时将行向量除以其平方根即可。该结果只用于给定一层，不承担各层的边际匹配。
