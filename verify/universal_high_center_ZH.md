# 偏移层权重的中心化校勘

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

[偏移两点舍入](SHIFTED_LAYERS_ZH.md)第 7.2 节式 (22) 的极差和能量上界均可保留。以下直接从该文式 (15)、(16) 推出它们。证明逐个状态、逐个层号成立，允许斜率、分段及不同的条件振幅。这里的小写 $a,b$ 只用于本页的标量比较。

## 1. 需要更正的等式

令 $x_i=\omega_i=t_i/T_0$，以横线表示按 $x$ 加权平均。写 $Y=Y^0$，$q=\ell/D$，$h=1/(DH)>0$。余组满足
$$
 \bar Y=0,\qquad (1-2x_i)Z_i+\bar Z=Y_i,\qquad
 w_i=qZ_i+h(Y_i-Z_i).
$$
所以 $\bar Z=\sum x_i^2 Z_i$，而
$$
 \bar w=(q-h)\bar Z,\qquad
 \sum x_i^2 w_i-\bar w=h\sum x_i^2Y_i .
$$
后一差通常严格为正。因为 $Y_i=H(G_0-g_i)$ 随 $t_i$ 严格递增，$\sum x_i^2Y_i$ 等于
$\frac12\sum_{ij}x_i x_j(x_i-x_j)(Y_i-Y_j)$，在正目标不全相等时为正。因此旧稿把 $\bar Z$ 的关系套给 $\bar w$ 的步骤须替换。以下不使用 $|\bar w|\le oA_w$。

## 2. 逐层的充分条件与上界

取 $\max_i x_i\le o<1/3$，$v=\|Y\|_\infty$。若 $v=0$ 则 $Z=w=0$，以下设 $v>0$。定义
$$
 a=|q|v,\qquad b=hv,\qquad A=\frac{a+3ob}{1-3o},\qquad
 z=\frac{o(a+b)}{2(1-2o)},\qquad R=\frac{(1+o)A}{1-2oA}.
$$
假设 $b\le1,\ 2oA<1$。则 $1+2\bar w>0$，且对 $r_i=(w_i-\bar w)/(1+2\bar w)$，
$$
 \boxed{\quad
 \|r\|_\infty\le R,\qquad
 \|r\|_t\le\frac{|q|+3oh}{(1-2o)(1-2oA)}\|Y\|_t
 \quad} \tag{1}
$$
其中 $\|u\|_t^2=\sum_i t_i u_i^2$。这个结论无需事先假设 $R<1/2$。后续具体几何判据另验其适用范围。

**前提 $b\le1$。** 只要每个余组 $t_i\le1/3$ 即可。令 $\kappa=1-\beta-2\eta$，则
$$
 1-\beta-2g_i=\frac{\kappa}{1-2t_i},\qquad
 D=1-\beta-2G_0=\kappa\sum x_i/(1-2t_i)\ge\kappa>0.
$$
于是 $|G_0-g_i|/D=\frac12|\,\kappa/[D(1-2t_i)]-1\,|\le1$。对 $r=d^{1/3}\ge8$ 的分段，余组 $t_i\le\tau\le.265$，见[水位核查](REVIEW_LAYERS_ZH.md)第 4 节、[余组能量](RESIDUAL_LAYERS_ZH.md)第 1 节和[偏移层](SHIFTED_LAYERS_ZH.md)第 1 节。较低档可直接用已证的逐点上界。这里控制 $b$ 时必须用真实 $v$，之后才给 $A$ 和能量作外包。

**中心。** 由 $\bar Y=0$，
$$
 \bar Z=\frac{\sum x_iY_i/(1-2x_i)}
               {1+\sum x_i/(1-2x_i)},\qquad
 |\bar Z|\le\frac{o v}{2(1-2o)} .
$$
分母至少为 2。分子可把乘在 $Y_i$ 上的 $1/(1-2x_i)$ 减去 1，所得系数在 $[0,2o/(1-2o)]$ 内，又 $\sum x_i(Y_i)_+=\sum x_i(-Y_i)_+\le v/2$。故 $|\bar w|\le z$。注意 $a+b=(1-3o)(A+b)$，于是 $2z\le o(A+b)$。若 $A\ge b$ 则 $2z\le2oA<1$，若 $A<b$ 则 $2z\le2o b<1$。

**极差。** 消去 $Z_i$ 得
$$
 (1-2x_i)(w_i-\bar w)
    =(q-2h x_i)Y_i-2(q-h)(1-x_i)\bar Z .
$$
$x/(1-2x)$ 和 $(1-x)/(1-2x)$ 都递增。因此
$$
 |r_i|\le\frac{a+2ob+2(1-o)z}{(1-2o)(1-2z)} .
$$
代入 $a=(1-3o)A-3ob$ 后有
$$
\begin{aligned}
 &(1-2o)(1-2oA)
  \left[R(1-2o)(1-2z)-a-2ob-2(1-o)z\right]\\
 &=o\left[A^2(1-o)(1-3o)+A(1-b)(1-o)^2
          +2Abo(1-2o)+bo(2-3o)\right]\ge0.
\end{aligned}
$$
即得式 (1) 第一项。

**能量。** 线性方程在 $t$ 加权内积下的最小特征值至少为 $1-2o$。利用 $\sum x_i^2 Z_i=\bar Z$ 得
$$
 \|Y-Z\|_t^2=4\sum t_i x_i^2 Z_i^2-3T_0\bar Z^2
 \le4o^2\|Z\|_t^2 .
$$
中心化不增大加权范数，所以只需将 $(|q|+2oh)/(1-2z)$ 上包为 $(|q|+3oh)/(1-2oA)$。交叉相乘后再乘 $v$，差为
$$
\begin{aligned}
 &(a+3ob)(1-2z)-(a+2ob)(1-2oA)\\
 &\quad=ob(1-2oA)+(1-3o)A(2oA-2z)\\
 &\quad\ge o\left[b(1-2oA)+(1-3o)A(A-b)\right].
\end{aligned}
$$
$A\ge b$ 时显然非负。$A<b\le1$ 时，右端至少为 $ob[1-(1-o)A]\ge0$。这证明式 (1)。

## 3. 接回原程序

式 (1) 中的 $A$ 可用任何 $A_w\ge A$ 替换，只需 $2oA_w<1$。写 $\lambda=k/T_0$，有
$$
 (k-1)\sum_i x_i r_i^2\le
 \left(1-\frac1k\right)
 \frac{(\sqrt{\lambda}|q|+3oh\sqrt{\lambda})^2\|Y\|_t^2}
      {(1-2o)^2(1-2oA_w)^2}.
$$
对同一条件层先分别外包 $|q|$ 与 $\sqrt\lambda|q|$。例如[偏移层](SHIFTED_LAYERS_ZH.md)式 (19)、(20) 给出 $\Lambda K_1/(\gamma f)$ 与 $\Lambda\sqrt{K_2}/(\gamma f)$，再用 $v\le\delta\sqrt{B_+}$、$\sqrt{B_+}/f\le1/\sqrt{1-cy}$ 和 $\|Y\|_t^2\le b_{\rm env} B_*(e-y)$，其中 $b_{\rm env}=nE(d,n)\le1$，即得原式 (22)。[余组能量](RESIDUAL_LAYERS_ZH.md)第 5 节与[同一余组中心](RANGE_COST_ZH.md)第 6 节取 $\gamma=1$ 并沿用各自的能量外包。[仿射层](AFFINE_SHIFT_ZH.md)按实际 $\lambda$ 所在子段取上界，可继续保留 $1-1/k$。以上均在原有 $3o$ 系数下成立，未放宽程序的接受条件。

[独立核验](universal_high_center_check.py)使用符号有理运算重算八条恒等式，另在 48 份有理轮廓、1,344 组有符号参数上核对旧等式的非零差和两项修正界，见记录。后者仅作有限回归，连续结论由本页式 (1) 的证明给出。

~~~text
python -B universal_high_center_check.py
~~~
