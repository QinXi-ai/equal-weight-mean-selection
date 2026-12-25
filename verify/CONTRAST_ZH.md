# 固定总数下的单个对比方向

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

以下给出一条用于正单纯形起点的工作定理。它控制固定总数二元向量的逆协方差中一个指定方向。全文只涉及实际可同时实现的联合律。对比方向可任意平移并可有重复值。

## 1. 联合律判据

给定 $0<p_i<1,\ \sum p_i=k\in\mathbb Z$，令 $s_i=p_i(1-p_i),\ S=\sum s_i\ge10/7$。设 $V$ 对称，$\operatorname{diag}V=s,\ V\mathbf1=0$，在 $\mathcal H=\mathbf1^\perp$ 上正定。定义
$$
 t=\frac7{10}-\frac1S,\qquad
 J(S)=\frac{14}{15}t^2\left(\frac12-\frac34t+t^2\right).
$$
若存在实对角阵 $X$ 和实列向量 $z$ 使
$$
 (V|_{\mathcal H})^{-1}=X+J(S)zz^\top\quad\text{作为 $\mathcal H$ 上的二次型},
 \qquad \max z_i-\min z_i\le2,                              \tag{1}
$$
则存在二元向量 $B$，每次恰有 $k$ 个 1，且 $\mathbb EB=p,\ \operatorname{Cov}B=V$。允许删掉边际 0 或 1 的确定坐标。这里 $J(\infty)=10633/50000$。对多个方向可另用[一般判据](SLICE_PRECISION_ZH.md)。

## 2. 对角约束的解

平移使 $|z_i|\le1$。先固定 $p,z$，将系数 $j$ 从 0 连续增至 $J(S)$。记 $D=X^{-1}$，以下同一字母可表示对角阵，其对角元记作 $D_i$。设
$$
 T=\sum D_i,\quad \bar z=\sum D_i z_i/T,\quad a_i=z_i-\bar z,\quad
 R=\sum D_i a_i^2,\quad w=R/T,\quad m=1+\sqrt{1-w},\quad q=(1+jR)^{-1}.
$$
有 $0\le w\le1$ 及 $|a_i|\le m$，因为 $w+\bar z^2\le1$。在正对角解上受限求逆给出
$$
 V=D-D\mathbf1\mathbf1^\top D/T-jq Daa^\top D,\qquad
 B_0=D^{-1/2}VD^{-1/2},\quad G_0=I-B_0,\quad
 C=D^{-1/2}G_0D^{-1/2}=\mathbf1\mathbf1^\top/T+jq aa^\top .      \tag{2}
$$
于是 $0\preceq B_0,G_0\preceq I,\ \operatorname{tr}G_0=2-q,\ T\ge S$。

写 $u=1/S,\ r_i=1-s_i/D_i$。对给定 $i$，用下标 $-i$ 表示删掉该坐标后重新计算的均值与离差平方和。固定 $v_i=1$ 且 $\sum v_l=0$ 时，式 (1) 的最小二次型值为 $1/s_i$。其余坐标先取 $-D_l/(T-D_i)$，再在和为零的空间上最小化剩余一元线性泛函的平方加对角二次型，即得
$$
 \frac{r_i}{s_i}=\frac1{s_i}-\frac1{D_i}
 =\frac1{T-D_i}+\frac{j(z_i-\bar z_{-i})^2}{1+jR_{-i}}
 \le r_*:=\frac{u}{1-u/4}+4J(S)<1.                           \tag{3}
$$
这里 $T-D_i\ge S-s_i$。最后一个标量界由第 5 节验证。于是
$$
 0\le r_i\le r_*/4,\quad s_i\le D_i\le d_*:=1/(4-r_*),\qquad
 S\le T\le S+d_*(2-q),\qquad C_{ii}\le\tau:=u+m^2j q .         \tag{4}
$$

零系数处取 $D_i(1-D_i/T)=s_i$ 的较小根，选 $T\ge S$ 使根和为 $T$。根和关于 $T$ 连续非增，在 $T=S$ 不小于 $S$，故有解。[固定总数引理](FIXED_SIZE_ZH.md)取 $\gamma=1,\ A=\sqrt T,\ a_i'=D_i/\sqrt T$，满足 $A>1$ 和小根条件，给出实际联合律。$k\ge2$ 由 $S>1$ 推出。

约束的雅可比矩阵为 $-M$，$M=V\circ V$ 为逐项平方。若 $x^\top Mx=0$ 则 $\sum x_i v_i^2=0$ 对所有 $v\in\mathcal H$ 成立。取 $v=e_i-e_j$ 且使用至少三个坐标即得 $x=0$。所以 (3)、(4) 和隐函数定理保证连续延拓至 $j=J(S)$。任一满足 (1) 的 $V$ 都是固定对角、固定零行和下严格凹函数 $\log\det_{\mathcal H}V-j z^\top Vz$ 的驻点，故必是此解。沿 $p$ 趋于确定坐标的序列，(3) 迫使相应 $D_i\to0$。用 (2) 取收敛子列，再用唯一性，即得删去确定坐标后的连续性。

## 3. 二阶必要条件和符号

对坐标数归纳。在 $k$ 元子集上非负的任意二次式 $F(x)=c_0+\ell^\top x+x^\top Qx$，其拟定期望写为
$$
 L=c_0+\ell^\top p+p^\top Qp+\operatorname{tr}(QV).
$$
假如存在负值，在 $\sum p_i=k,\ 0\le p_i\le1,\ S\ge10/7,\ |z_i|\le1$ 的紧集上极小化 $L-\epsilon\|p\|^2$。$\epsilon>0$ 足够小时极小点仍有 $L<0$。确定坐标由归纳排除，$S=10/7$ 由零系数情形排除。把 $Q$ 加上一个对角阵并从 $\ell$ 减去该对角，使新矩阵 $W$ 满足
$$
 R_0=VWV,\quad \operatorname{diag}R_0=0,\qquad H=D^{-1/2}R_0D^{-1/2}.
$$
可解性来自 $M$ 可逆，改写不改变任何 $p,z$ 上的期望。之后固定该表示。

**收缩 $z$ 的符号。** 在极小点处可把 $z$ 改成 $\lambda z,\ 0\le\lambda\le1$。在 1 处从左取导得到 $-2j z^\top R_0z\le0$，因为 $X$ 的微分被零对角消去。所以
$$
                 z^\top R_0 z=a^\top R_0 a\ge0 .             \tag{5}
$$
下面对 $p$ 求导时固定原始 $z$。式中出现 $z$ 的双线性项可在该点改用 $a$，由 $V\mathbf1=R_0\mathbf1=0$ 保证。

取任意列向量 $b$，用方向 $v=V D^{-1/2}b$ 改变 $p$。记 $E=\operatorname{diag}(1-2p_i)$，$\delta=\mathbf1^\top E v$，$X'$ 的对角为 $x'$。$j',j''$ 表示 $J$ 对 $S$ 求导。沿此方向 $S'=\delta,\ S''=-2\|v\|^2$。由受限求逆的两次微分，
$$
 \begin{split}
 Mx'&=-Ev-j'\delta\operatorname{diag}(Vaa^\top V),\\
 \tfrac12 L''&=b^\top H b+
    \operatorname{tr}\{R_0(X'+j'\delta aa^\top)V(X'+j'\delta aa^\top)\}
    +(j'\|v\|^2-j''\delta^2/2)a^\top R_0 a.                    \tag{6}
 \end{split}
$$
必须有 $L''/2\ge\epsilon\|v\|^2$。因非零方向存在，$H$ 不能为零。它对角为零，故有负特征值，负特征值绝对值之和 $A_-$ 也是正特征值之和，$\|H\|\le A_-$。

## 4. 范数和迹的上界

把 $y=D^{3/2} x'$ 看成 $b$ 的线性函数。定义
$$
 K_0=D^{1/2}(C\circ C)D^{1/2},\qquad P=\operatorname{diag}(1-2r_i),
 \qquad A_*=\frac{d_*}{1-r_*/2}.
$$
有 $0\preceq K_0=G_0\circ C\preceq\tau I$，且
$$
 D^{-1/2}M D^{-3/2}=P+D K_0 .
$$
若 $U,W'$ 都是半正定压缩，则 $UW'+W'U=(U+W')^2-U^2-W'^2\succeq (U+W')^2-(U+W')\succeq-I/4$。用于 $P^{-1}D/A_*$ 与 $K_0/\tau$ 后有
$$
 \|(I+P^{-1}D K_0)^{-1}\|\le(1-A_*\tau/8)^{-1}.
$$
由 $r_i\le s_i$ 有 $\|P^{-1}E\|\le1$。又 $Va=qDa$，以及
$$
 \sum_b\delta^2\le\sum_i D_i(1-2p_i)^2\le S,\qquad
 \sum_b\|v\|^2\le\operatorname{tr}(VD^{-1}V)\le S ,
$$
其中 $b$ 可取任意标准正交组。第一式使用 $4s_i\ge r_i$。于是将 (6) 第一行乘 $P^{-1}D^{-1/2}$，再用 $\|D^{3/2}(a_i^2)_i\|\le d_* m\sqrt R$，可得
$$
 \|y\|\le L_*\|b\|,\qquad L_*=
 \frac{1+A_*m q^2 j'\sqrt{S R}}{1-A_*\tau/8}.                 \tag{7}
$$

在 (6) 第二行取 $b$ 为负特征空间的标准正交基求和。首项为 $-A_-$。其余项分别除以 $A_-$，上界如下。

* 对角微分的平方项等于 $-\operatorname{tr}(H\operatorname{diag}(y)C\operatorname{diag}(y))$，因为替换 $V$ 为 $D$ 时原迹为零。求和后与 $H$ 配对的是 $C\circ\sum_b yy^\top$，介于零和 $\tau L_*^2 I$ 之间。故上界为 $\tau L_*^2$。
* 交叉项用线性泛函 $\operatorname{tr}(R_0 X' Vaa^\top)=q(D^{1/2}a)^\top H\operatorname{diag}(a)y$。和 $\delta$ 配对后给出 $2m q j' \sqrt{SR} L_*$。
* 平方项使用 $a^\top V a=qR,\ 0\le a^\top R_0 a\le A_- R$，得 $(j')^2 S q R^2$。最后一项用 (5) 得 $(j'+(-j''/2)_+)SR$。

## 5. 二元有理区间检验

因此只需在 $0<u\le7/10,\ 0\le w\le1$ 验证
$$
 \tau L_*^2+2m q c u\sqrt{wH_*} L_*+c^2u q(w H_*)^2
       +(c+u f_+) w H_*<1,\qquad H_*=T/S,                     \tag{8}
$$
其中 $j'=cu^2,\ j''=-2u^3 f$，
$$
 c=\frac{14}{15}t(1-9t/4+4t^2),\quad
 f=c-\frac{u}{2}\frac{dc}{dt},\quad
 q=\frac{u}{u+j wH_*},\quad
 j'\sqrt{S R}=cu\sqrt{w H_*}.
$$
在 $u\in[l,h],\ w\in[x,y]$ 上，$j,c$ 取 $u=l$ 的上界。$dc/dt$ 的正下界取凸二次式的顶点 $3/16$ 截到 $t$ 所在区间。由 (4) 先取 $H_*\le H_0=1+2d_* h$，若 $l>0$ 再用
$$
 H_*\le 1+d_* h\left(1+\frac{J(1/l)yH_0}{l+J(1/l)yH_0}\right).
$$
对 $q$ 取 $h/(h+J(1/h)x)$。其余逐项向外取界。所有根号均用整数平方根加一后向上包住。[检验程序](guard_contrast.py)同时检查 $r_*<1,\ A_*\tau<8$，在 603 个闭矩形上验证 (8) 左端小于 $999/1000$。因此 (6) 在所取子空间的迹为负，矛盾。由有限维凸分离可得联合律。
