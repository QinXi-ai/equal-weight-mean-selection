# 由逆协方差保证二元联合实现

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**工作定理。** 令 $0<p_i<1$，$V\succ0$ 对称，$V_{ii}=p_i(1-p_i)$。若存在半正定矩阵 $J$，使
$$
 (V^{-1})_{ij}=J_{ij}\quad (i\ne j),\qquad J_{ii}\le1,             \tag{1}
$$
则存在同一个二元向量 $Y$，其均值为 $p$，协方差恰为 $V$。$J$ 可以有任意秩，非对角项可有任意符号。等价判据为
$$
 I+V^{-1}-\operatorname{diag}((V^{-1})_{ii})\succeq0 .
$$
因为可以给 $J$ 的对角元补到 1。此定理本身没有固定总计数或预算上限。

## 1. 变动均值时保持逆协方差的非对角部分

固定 $J$。对开立方体中的任意 $p$，令 $V=V(p)$ 为以下严格凹问题的唯一最优解，
$$
 \max_{V\succ0,\ V_{ii}=s_i=p_i(1-p_i)}
       \left\{\log\det V-\operatorname{tr}(JV)\right\}.
$$
对角矩阵可行，允许半正定时可行域紧，趋于奇异边界时目标趋于负无穷。因此最大值存在。最优性条件正是
$$
 V^{-1}=\operatorname{diag}(x_i)+J .
$$
给出的目标 $V$ 也满足该条件，故被此参数化命中。由 Schur 补，$(V^{-1})_{ii}\ge1/s_i$。所以 $x_i\ge3$。记 $D=\operatorname{diag}(D_i)$，$D_i=1/x_i$，则 $V\preceq D$，$H=D-V\succeq0$。归一化后写
$$
 G=D^{-1/2}HD^{-1/2},\quad r_i=G_{ii}=1-s_i/D_i,\quad
 0\preceq G\preceq I,\qquad 0\le r_i\le J_{ii}s_i\le s_i\le1/4 . \tag{2}
$$

$M=V\circ V$ 表示逐项乘积。它正定，因为 $V$ 正定时 $V\otimes V$ 正定且 $M$ 是主子阵。映射 $x\mapsto\operatorname{diag} V$ 的导数是 $-M$，故隐函数定理给出光滑性。

这一定义连续延拓到闭立方体。若若干 $s_i$ 趋于零，相应 $V$ 的行列由半正定性趋于零，且 $x_i\to\infty$。对其余坐标，$3\le x_i\le1/s_i$，可以沿子列取极限。对发散坐标作 Schur 补，有限部分的逆矩阵中校正项趋于零，故剩余协方差正好是较小问题的唯一解，$J$ 换成对应主子矩阵。极限唯一即得连续性。

## 2. 二次检验的二阶公式

对坐标数归纳，边界由上一节完成，一维由单个 Bernoulli 变量完成。固定在所有二元点上非负的二次式
$F(Y)=b+\ell^{\mathsf T}Y+Y^{\mathsf T}QY$，取 $Q$ 对称，令
$$
 L(p)=b+\ell^{\mathsf T}p+p^{\mathsf T}Qp+\operatorname{tr}(Q V(p)).
$$
有限维分离表明只需证 $L\ge0$。若有负值，取足够小的 $\epsilon>0$ 使 $\min (L-\epsilon\|p\|^2)$ 在 $L<0$ 处取得。极小点必在开立方体内。

在这个点给 $Q$ 增加一个对角矩阵，同时在一次系数中减去同一向量。由 $V_{ii}+p_i^2=p_i$，$L$ 在整个立方体上不变。因 $M$ 可逆，可以唯一选取增量，使新的矩阵 $W$ 满足
$$
 \operatorname{diag}(V W V)=0.                                \tag{3}
$$
之后固定 $W$。沿方向 $v$ 微分，令 $E=\operatorname{diag}(1-2p_i)$，$X'=\operatorname{diag}(x_i')$。有
$$
 x'=-M^{-1}Ev,\quad V'=-V X' V,\quad
 V''=2V X' V X' V-V X'' V .
$$
用 (3)，$X''$ 项消失，而且 $\operatorname{tr}(VWV X'D X')=0$。取 $H=\sum_\ell b_\ell b_\ell^{\mathsf T}$，便得
$$
 \tfrac12L''=v^{\mathsf T}Wv-\sum_\ell (B_\ell v)^{\mathsf T} W(B_\ell v),
 \qquad B_\ell=V\operatorname{diag}(b_\ell)M^{-1}E.            \tag{4}
$$
这一步的负号来自把 $V$ 写成 $D-H$。根据极小点二阶条件，(4) 至少为 $\epsilon\|v\|^2$。

## 3. 全部导数算子的共同压缩

证明
$$
 \sum_\ell B_\ell^{\mathsf T}D^{-1}B_\ell\prec D^{-1}.           \tag{5}
$$
因为 $VD^{-1}V\preceq V$，用 Schur 乘积定理，左端不超过
$$
 E M^{-1}(H\circ V) M^{-1}E .
$$
令
$$
 K=G\circ G,\quad T=\operatorname{diag}(1-2r_i),\qquad N=T+K .
$$
有 $M=DND$、$H\circ V=D(\operatorname{diag}r-K)D$，并且
$0\preceq K\preceq \operatorname{diag}r$。最后一式用 $G\circ(I-G)\succeq0$。

以下给出一个对角矩阵 $U=\operatorname{diag}u_i\succ0$，使
$$
 \operatorname{diag}r-K\preceq N U N,\qquad U E^2\prec D.       \tag{6}
$$
第一式乘上 $D$ 后即 $H\circ V\preceq M D^{-1} U D^{-1} M$，由第二式就有 (5)，包括 $E$ 有零元的情形。

当 $r_i>0$，取
$$
 u_i=\frac{r_i}{(1-2r_i)(1-3r_i)} .
$$
当 $r_i=0$，取 $u_i=D_i/2$。由 (2)，有 $D_i=s_i/(1-r_i)\ge r_i/(1-r_i)$ 和 $E_{ii}^2=1-4s_i\le1-4r_i$。由于
$$
 (1-2r_i)(1-3r_i)-(1-r_i)(1-4r_i)=2r_i^2 ,
$$
可得 (6) 第二式。第一式令 $P=TU$，使用
$$
 K+P K+K P=(I+P)K(I+P)-P K P\succeq-P\operatorname{diag}(r)P .
$$
展开 $NUN$ 并舍去 $KUK\succeq0$，只须逐坐标证明
$$
 (1-2r_i)^2 u_i(1-r_i u_i)-r_i\ge0 .
$$
$r_i=0$ 直接成立。其余情形左侧正好是 $r_i^2(1-4r_i)/(1-3r_i)^2$，由 (2) 非负。至此完成 (5)。

## 4. 排除极小值

由 (5) 存在 $\delta<1$ 使 $\sum_\ell\|B_\ell v\|_{D^{-1}}^2\le\delta\|v\|_{D^{-1}}^2$。将第 2 节的二阶不等式迭代 $k$ 次。所有长度为 $k$ 的算子乘积作用在 $v$ 上的平方范数之和至多 $\delta^k\|v\|_{D^{-1}}^2$。因此迭代最后一层即使 $W$ 尚不知正定，其二次型总和也趋于零。保留第一步的正项便得 $W\succeq\epsilon I$。但 $V$ 可逆，这与 (3) 矛盾。定理得证。

## 5. 对全表低标签的直接推论

低标签数记为 $s$。取计数尺度系数 $b$，阈值矩
$$
 p_i=t_i-h_i,\qquad
 V=b\operatorname{diag}t-(b/n)tt^{\mathsf T}-hh^{\mathsf T}.
$$
只保留正目标且假设 $0<p_i<1$，$V_{ii}=p_i(1-p_i)$。记
$$
 T=\sum t_i<n,\quad A=n-T,\quad H_0=\sum h_i,\quad
 g_i=h_i/t_i,\quad \sigma=H_0/A,\qquad
 \mathcal F=\frac1b\left(\sum_i t_i g_i^2+\frac{H_0^2}{A}\right).
$$
若 $\mathcal F<1$，两次秩一求逆给出
$$
 V^{-1}=\operatorname{diag}\frac1{bt_i}
 +\frac{\mathbf1\mathbf1^{\mathsf T}}{bA}
 +\frac{(g+\sigma\mathbf1)(g+\sigma\mathbf1)^{\mathsf T}}{b^2(1-\mathcal F)} .
$$
因此只要
$$
 \frac1{bA}+\frac{\max_i(g_i+\sigma)^2}{b^2(1-\mathcal F)}\le1 , \tag{7}
$$
全部低标签就有同一个二元联合律。该式是容易代入的版本，完整的 (1) 还允许重新选取对角元。

若 $s\le n$，总计数自然不超预算。只有一个高标签时，把余数给它就得到 $M=bQ$。多个高标签可在[整行证明](ROWS_ZH.md)的水位和拆分条件下恢复。若 $s>n$，仅由 (7) 还不能保证总计数不超过 $n$。在临界等号附近，(7) 也可能不成立。这两处仍须其他论证。

[代数复核](audit_precision.py)检查微分、共同压缩、标量恒等式和两次求逆。
