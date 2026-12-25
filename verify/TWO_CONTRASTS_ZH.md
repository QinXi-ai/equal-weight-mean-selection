# 固定总数下允许正负各一个对比方向

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

## 1. 联合实现

令 $0<p_i<1$，$\sum_i p_i=k\in\mathbb Z$，$s_i=p_i(1-p_i)$，$S=\sum_i s_i\ge10/7$。设 $V$ 对称，$\operatorname{diag}V=s$，$V\mathbf1=0$，在 $\mathcal H=\mathbf1^\perp$ 上正定。在下表中任选一行，取 $K\ge\max(k,K_0)$，令
$$
 u=1/S,\quad t=7/10-u,\quad J(S)=a t^2(1/2-3t/4+t^2).
$$

| $a$ | $\omega$ | $K_0$ | $J(\infty)$ | 证明所用闭矩形数 |
|---:|---:|---:|---:|---:|
| $22/25$ | $1/10$ | 1 | .200508 | 1256 |
| $43/50$ | $1/4$ | 20 | .195951 | 578 |
| $4/5$ | $2/5$ | 20 | .18228 | 417 |
| $18/25$ | $1/2$ | 12 | .164052 | 362 |
| $67/100$ | $3/4$ | 22 | .1526595 | 194 |
| $3/5$ | $1$ | 20 | .13671 | 171 |

**工作定理。** 若在 $\mathcal H$ 上有二次型恒等式
$$
 V_{\mathcal H}^{-1}=X+J(S)(zz^\top-yy^\top),\quad X\text{ 对角},
 \qquad \operatorname{osc}z\le2,\quad
 \operatorname{osc}y\le2\sqrt{\omega/K},                       \tag{1}
$$
则有二元向量 $B$，使 $\sum_iB_i=k$ 几乎处处，$\mathbb EB=p$，$\operatorname{Cov} B=V$。这里 $\operatorname{osc}$ 表示最大值减最小值。分别平移原始 $z,y$，可令 $|z_i|\le1,\ |y_i|\le\sqrt e$，其中 $e=\omega/K$。若取补后总数更小，也可直接对补向量应用本定理。

证明沿用[单方向证明](CONTRAST_ZH.md)的延拓和极小点思路。与[一般秩判据](SLICE_PRECISION_ZH.md)相比，这里只使用两个标量对比。保留正方向求逆产生的分母，并分开估计逐项平方里的不同符号，允许负方向的平方极差达到 $4J(S)/K$。

## 2. 对角约束和两次受限求逆

先固定 $p,z,y$，将系数 $j$ 从 0 连续增至 $J(S)$，取 $X=D^{-1}$，$D$ 为正对角阵。记
$$
 T=\sum_i D_i,\quad A=z-\mathbf1(D^\top_{\rm vec}z/T),\quad
 Y=y-\mathbf1(D^\top_{\rm vec}y/T),\quad
 R=A^\top DA,\quad L=Y^\top DY,\quad w=R/T,\quad m=1+\sqrt{1-w}.
$$
这里 $D_{\rm vec}$ 是 $D$ 的对角向量。于是 $w\le1,\ |A_i|\le m,\ |Y_i|\le 2\sqrt e,\ L\le eT$。定义
$$
 q=(1+jR)^{-1},\quad
 V_0=D-D\mathbf1\mathbf1^\top D/T-jq DAA^\top D,\quad
 v=Y-jq A(A^\top DY),\quad
 \ell=(1-jY^\top V_0Y)^{-1}.
$$
去掉负方向时 $V_0$ 是受限逆，加回后
$$
 V=V_0+j\ell Dvv^\top D,\qquad V_0\preceq V\preceq\ell V_0,\qquad
 VA=qDA+j\ell q(A^\top DY)Dv,\qquad VY=\ell Dv .                 \tag{2}
$$
这来自 $V_0Y=Dv$ 和秩一求逆公式。上界也可由 $V_0YY^\top V_0\preceq(Y^\top V_0Y)V_0$ 得到。

先在 $\max D_i\le1/3$ 的延拓段上工作。由 $V\succeq V_0$ 和 $\operatorname{tr}(I-D^{-1/2}V_0D^{-1/2})=2-q$ 得 $T\le S+(2-q)/3$。故
$$
 L\le L_0=\omega(1+2u/3)/\max(1,K_0u),\qquad
 \ell\le b=(1-jL_0)^{-1},\quad S/b\le T,\quad
 e\le e_*=\omega\min(u,1/K_0).
$$
这里用 $S\le k$，且 $jL_0<1$ 见第 5 节。令 $r_i=1-s_i/D_i$。在 $\sum h_i=0,\ h_i=1$ 中极小化逆二次型时，第一项约束指对所有坐标求和，第二项固定第 $i$ 坐标。去掉负方向只会增加最小值。用[单方向证明式 (3)](CONTRAST_ZH.md)及 $T-D_i\ge(S-s_i)/b$ 得
$$
 \frac{r_i}{s_i}\le\frac1{T-D_i}+4j\le r_*:=\frac{bu}{1-u/4}+4j<1.
$$
特别地 $r_i$ 可以为负。必有
$$
 s_i/b\le D_i\le d_*:=1/(4-r_*)<1/3,\qquad
 \frac TS\le H_0:=1+2d_*u,\qquad
 \frac TS\le H_*:=1+d_*u\left(1+\frac{jwH_0}{u+jwH_0}\right).
$$
末式用 $T\le S+d_*(2-q)$。固定 $u$ 时 $r_*$ 的上界随延拓系数单调，故第 5 节对终点的检验也适用于整个延拓段。

零系数时按单方向证明取使 $\sum D_i=T$ 的小根 $D_i(1-D_i/T)=s_i$，并用[固定总数定理](FIXED_SIZE_ZH.md)。此时 $D_i\le T(1-\sqrt{1-1/T})/2<1/3$，因 $T\ge10/7$。约束雅可比矩阵 $-M=-(V\circ V)$ 可逆，理由是 $\sum x_i h_i^2=0$ 若对所有 $h\in\mathcal H$ 成立，取 $h=e_i-e_j$ 得 $x=0$。上述严格界排除了延拓中断。固定对角、固定零行和时 $\log\det_{\mathcal H}V-j\operatorname{tr}[(zz^\top-yy^\top)V]$ 严格凹，输入矩阵为它的驻点，故等于延拓解。这也消除了原式中对 $X$ 符号的需要。坐标趋于确定时 $D_i\to0$，由 (2) 取子列极限及唯一性可得删除确定坐标后的连续性。删除坐标后仍可保留同一 $K$。

## 3. 极小点的迹和微分

按标签数归纳，反设有在所有 $k$ 元子集上非负的二次式，其拟定期望 $\mathcal L$ 取负值。在 $\sum p_i=k,\ 0\le p_i\le1,\ S\ge10/7$ 和第 1 节两个闭盒中极小化 $\mathcal L-\epsilon\|p\|^2$。取 $\epsilon$ 足够小，极小点仍有 $\mathcal L<0$。由归纳和零系数情形，$p$ 在超平面内为内点且 $S>10/7$。以下 $j=J(S)$。用 $B_i^2=B_i$ 重写二次式，使二次系数 $W$ 满足
$$
 R_0=VWV,\quad \operatorname{diag} R_0=0,\quad
 H=D^{-1/2}R_0D^{-1/2},\qquad G=AA^\top-YY^\top .
$$
可解性由 $M$ 可逆得到。之后固定二次式的表示。沿 $z,y$ 同时乘 $0\le\lambda\le1$，在 1 处取左导有 $-2j\operatorname{tr}(R_0G)\le0$。故
$$
               \operatorname{tr}(R_0G)\ge0 .                   \tag{3}
$$
沿 $p$ 求导时固定未经中心化的两向量。因为 $V\mathbf1=R_0\mathbf1=0$，在各式内可使用当前点的 $A,Y$。对任意方向参数 $h$ 令 $\xi=VD^{-1/2}h,\ E=\operatorname{diag}(1-2p_i),\ \delta=\mathbf1^\top E\xi$。沿 $p+s\xi$ 取导，$X'$ 为对角阵，对角向量记 $x'$。则
$$
 \begin{aligned}
 M x'&=-E\xi-j'\delta\operatorname{diag}(VGV),\\
 \tfrac12\mathcal L''&=h^\top Hh+
 \operatorname{tr}\{R_0(X'+j'\delta G)V(X'+j'\delta G)\}
 +(j'\|\xi\|^2-j''\delta^2/2)\operatorname{tr}(R_0G).
 \end{aligned}                                                 \tag{4}
$$
其中 $j',j''$ 为对 $S$ 的导数。极小点应有 $\mathcal L''/2\ge\epsilon\|\xi\|^2$。若 $H=0$，选 $\xi\ne0$ 即矛盾。故零迹矩阵 $H$ 的正、负特征值绝对值总和各为同一正数 $A_-$。

## 4. 分开处理正负方向

以下只用欧氏算子范数。设
$$
 h_0=\min\{\sqrt{jL_0}/2,\ jqH_*\sqrt{e_*w}/u\},\quad
 v_*=2\sqrt{e_*}+mh_0,\quad Y_*=b v_*,\quad Z_*=qm+Y_*h_0 .
$$
因 $jq|A^\top DY|\le jq\sqrt{RL}\le h_0$，有 $\|v\|_\infty\le v_*$，其中第一项用 $x/(1+x^2)\le1/2$。由 (2) 得
$$
 \|D^{-1}VA\|_\infty\le Z_*,\quad\|D^{-1}VY\|_\infty\le Y_*,
 \quad\|D^{-1/2}VA\|\le b q\sqrt R,\quad
 \|D^{-1/2}VY\|\le b\sqrt L .
$$
倒数第二项用 $\|D^{1/2}v\|\le\sqrt L$ 和 $1+jb L_0=b$。

令 $B=D^{-1/2}VD^{-1/2}$，
$$
 C_+=\mathbf1\mathbf1^\top/T+jq AA^\top,\quad C_-=j\ell vv^\top,\quad
 C=C_+-C_-,\quad G_\pm=D^{1/2}C_\pm D^{1/2},\quad B=I-G_++G_- .
$$
有 $\|G_+\|\le1,\ \|G_-\|\le b-1$，且两矩阵 $C_\pm$ 的对角上界分别为
$$
 \tau_+=bu+m^2jq,\qquad \tau_-=jb v_*^2.
$$
令 $P=\operatorname{diag}(1-2r_i)$，$K_1=D^{1/2}(C\circ C)D^{1/2}$。直接展开
$$
 D^{-1/2}MD^{-3/2}=P+D K_1,\qquad
 K_1=(G_+\circ C_++G_-\circ C_-)-2G_+\circ C_- .
$$
括号项和随后减掉的矩阵均半正定，范数各自至多 $\tau_++(b-1)\tau_-$ 和 $2\tau_-$。用 $A_*:=d_* /(1-r_*/2)$ 控制 $\|P^{-1}D\|$。对括号项应用单方向证明的反交换子下界 $UV+VU\succeq-I/4$，其中 $0\preceq U,V\preceq I$。对另一项直接用范数，得
$$
 \|(I+P^{-1}D K_1)^{-1}\|\le
 [1-A_*((\tau_++(b-1)\tau_-)/8+2\tau_-)]^{-1}.
$$
由 $r_i\le s_i$ 得 $\|P^{-1}E\|\le1$，也有 $\sum D_i(1-2p_i)^2\le S$。对任意标准正交组 $h$，由 $0\preceq B\preceq bI$ 有 $\sum_h\delta^2\le b^2 S$ 和 $\sum_h\|\xi\|^2\le b S$。式 (4) 的第一行左乘 $P^{-1}D^{-1/2}$，其中 $\operatorname{diag}(VGV)$ 的两项分别用一个逐坐标界和一个欧氏范数界，得到
$$
 \|D^{3/2}x'\|\le L_*\|h\|,\qquad
 L_*=\frac{b[1+A_* b c u\sqrt{H_*}(qZ_*\sqrt w+Y_*\sqrt{e_*})]}
 {1-A_*[(\tau_++(b-1)\tau_-)/8+2\tau_-]},\qquad j'=c u^2 .
$$

现在取 $H$ 的负特征空间的标准正交基，对 (4) 的第二行求和后除以 $A_-$。首项等于 $-1$。其余项如下。

1. 令 $a'=D^{3/2}x'$。对角微分的平方项为 $-\operatorname{tr}(H\operatorname{diag}(a')C\operatorname{diag}(a'))$。求和后 $C_\pm\circ\sum_h a'(a')^\top$ 都半正定且至多 $\tau_\pm L_*^2 I$。除以后贡献至多 $(\tau_++\tau_-)L_*^2$。
2. 交叉项中的 $\operatorname{tr}(R_0 X' VG)$ 对 $h$ 线性，其范数至多 $A_-L_*(Z_*\sqrt R+Y_*\sqrt L)$。例如正项为 $(D^{1/2}A)^\top H\operatorname{diag}(D^{-1}VA)a'$。再与 $\delta$ 的线性泛函配对。
3. 因 $GVG$ 半正定，有 $\operatorname{tr}(R_0GVG)\le A_-\operatorname{tr}(DGVG)$。右侧的迹为 $R A^\top VA+L Y^\top VY-2(A^\top VY)(A^\top DY)$。由 (2) 最后一个乘积为 $\ell q(A^\top DY)^2\ge0$，故迹至多 $b(qR^2+L^2)$。
4. 对最后一项用 $0\le\operatorname{tr}(R_0G)\le A_-(R+L)$，其中下界来自 (3)。

## 5. 统一有理数检验

令 $c=a t(1-9t/4+4t^2),\ f=c-(u/2)dc/dt$，于是 $j''=-2u^3 f$。将上节四项相加，只须
$$
 \begin{aligned}
 &(\tau_++\tau_-)L_*^2+
 2bcu\sqrt{H_*}(Z_*\sqrt w+Y_*\sqrt{e_*})L_*\\
 &\qquad +b^3 c^2 H_*^2u(qw^2+e_*^2)
 +(c+u f_+)(w+e_*)H_* b^2 <1 .                               \tag{5}
 \end{aligned}
$$
在 $u\in[l,h],\ w\in[x,y]$ 上用 $j(l),c(7/10-l)$ 表示按 $u=l$ 代入的上界，$dc/dt$ 用顶点 $3/16$ 截至相应区间所得的正下界。用 $L_0\le\omega(1+2h/3)/\max(1,K_0l)$，且 $q\le bh/(bh+j(h)x)$。对 $H_*$ 中的比例用 $jwH_0$ 的上界和 $u$ 的下界，若 $l=0$ 直接用 $H_0$，并且 $h_0$ 只取第一项。其余量按非负方向外包，根号由整数平方根向上包围。

[有理检验程序](guard_two_contrasts.py)在表列的 2,978 个闭矩形上证明 $jL_0<1,\ r_*<1$、$L_*$ 分母为正以及 (5) 左侧小于 $999/1000$。每行覆盖 $[0,7/10]\times[0,1]$，见日志。式 (4) 在所选子空间上求和为负，与极小点必要条件矛盾。由有限维凸分离得到第 1 节的联合实现。
