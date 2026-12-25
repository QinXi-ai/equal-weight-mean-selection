# 固定总数公式中出现负系数时的极小值

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

[固定总数定理](FIXED_SIZE_ZH.md)在 $a_i\ge0$ 时已给出实际分布。为拆分一个大标签，希望允许某些 $p_i>\gamma$，此时 $a_i<0$。下面证明一个关于该推广的内点定理。它没有断言全部边界可行。

## 1. 联合内点定理

固定整数 $k\ge2$ 和标签数 $m>k$。设 $0<\gamma<1$，$0<p_i<1$，$\sum p_i=k$，且存在 $A>\gamma$ 满足
$$
 t_i=\sqrt{A^2-4p_i(\gamma-p_i)},\qquad
 a_i=(A-t_i)/2,\qquad \sum a_i=A .
$$
记 $\lambda=(k-1)/(k-\gamma)$。在二元变量上规定 $\mathcal L(B_i)=p_i$、$\mathcal L(B_iB_j)=\lambda(p_i p_j-a_i a_j)$，其中 $i\ne j$。另有 $\mathcal L(1)=1$。给定任意固定二次式 $F$ 和 $\epsilon>0$，则
$$
 \mathcal L(F)-\epsilon\sum_i p_i^2                            \tag{1}
$$
在上述开域的 $(p,\gamma)$ 内没有局部极小值。这里 $p$ 在固定总和的超平面上变化。

**推论。** 在上述参数的紧区域中，若内点均有 $A>\gamma$ 且满足开域条件，矩连续到边界，则只要边界上有真实固定总数分布，内部必有相同结论。紧区域在超平面与 $\gamma$ 构成的空间中取内部和边界。对二元集合上非负的 $F$，将 (1) 的最小值放到边界，再令 $\epsilon\downarrow0$，即得所需分离不等式。

## 2. 固定 $\gamma$ 的二阶条件

记 $u_i=a_i/t_i$、$h=1+\sum u_i$。有
$$
 a_i/t_i-a_i/A=2a_i^2/(At_i)\ge0,\qquad h\ge2.
$$
所以关于 $A$ 的隐函数导数非零，局部解光滑。事实上令 $f(A)=\sum a_i(A)/A$，则
$-A f'(A)=\sum(a_i/t_i+a_i/A)\ge 2 f(A)$。从而 $A^2 f(A)$ 非增，$f(A)=1$ 的正解在 $A>\gamma$ 内至多一个。

用 $B_i^2=B_i$ 化简二次式。由于
$\sum_{j\ne i}\mathcal L(B_iB_j)=(k-1)p_i$，可加固定的 $(\sum B_i-k)$ 乘任意仿射式。和正系数证明一样，能在一个给定点选择表示
$$
 F=b+\ell^\mathsf T B+B^\mathsf T Q B,\qquad
 Q=Q^\mathsf T,\quad Q_{ii}=0,\quad Qa=0.                     \tag{2}
$$
事实上附加项让 $Qa$ 改变 $\operatorname{diag}(t_i)z+\mathbf1 a^\mathsf Tz$，该矩阵可逆，因为 $t_i>0$ 和 $h>0$。表示选定后在整个邻域内保持不动。

令
$$
 d_i=(\gamma-2p_i)/t_i,\quad R=\operatorname{diag}d_i,\qquad
 z_i=(u_i+a_i/A)/h,\qquad B_*=(I-z\mathbf1^\mathsf T)R .
$$
有 $|d_i|<1$、$\sum z_i=1$。写 $\mathcal H=\mathbf1^\perp$。在 (1) 对固定 $\gamma$ 的局部极小点，沿 $v\in\mathcal H$ 有
$$
 v^\mathsf T Qv-(B_*v)^\mathsf T Q(B_*v)
       \ \ge\ (\epsilon/\lambda)\|v\|^2.                      \tag{3}
$$
这是因为 $A'=\sum d_i v_i/h$、$a'=Rv-uA'$，故 $B_*v=a'-(a/A)A'$，使用 (2) 即得。若所有 $z_i\ge0$，算子在活动坐标上是加权正交投影乘严格压缩。下面同时处理其他情形。

## 3. 至多一个例外特征值

在 $\mathcal H$ 上，$B_*$ 的特征多项式为
$$
 \prod_i(x-d_i)\sum_i \frac{z_i}{x-d_i}.                      \tag{4}
$$
这是秩一行列式公式，完整空间另有因子 $x$，因为 $B_*$ 的像落在 $\mathcal H$ 内。重复极点先合并，$z_i=0$ 的项可删去相应的分式。由 $d_i$ 关于 $p_i$ 严格递减，负的 $z_i$ 的极点全在 $-\gamma/A$ 左侧，正的全在右侧。同一极点的非零留数同号。在同号相邻极点间各有一个实根。若有负留数，则最左负极点的左侧另有一个根，因为无穷远处该有理函数渐近于 $1/x$。连同重复或删去的极点已用尽次数。因此除最左侧可能出现的一个单根外，所有特征值都在 $(-1,1)$ 内。

若全部严格压缩，迭代 (3) 得 $Q$ 在 $\mathcal H$ 上正定，与非零向量 $e_i-a/A$ 的二次型为零矛盾。若例外特征值为 $-1$，将其特征向量代入 (3) 即矛盾。于是固定 $\gamma$ 的内点极小值只可能有一个例外根 $\xi<-1$，等价于
$$
 \sum_i \frac{z_i}{1+d_i}<0 .
$$

## 4. 例外根强制全部非对角元严格为负

令 $l_i=1/(d_i-\xi)>0$。由 (4)，$l^\mathsf T z=0$，在 $\mathcal H$ 上 $l^\mathsf T B_*=\xi l^\mathsf T$。令 $\mathcal H_0=\{v\in\mathcal H:l^\mathsf T v=0\}$。它消去了唯一例外根，故 $B_*^jv\to0$，再由 (3) 得 $Q$ 在 $\mathcal H_0$ 上正定。

由于 $h z_i-2a_i/A=2a_i^2/(At_i)$，与 $l_i$ 相乘并求和给出 $l^\mathsf T a<0$。于是 $x_i=e_i-a/A$ 满足 $l^\mathsf T x_i>0$，且由 (2) 有 $x_i^\mathsf T Q x_i=0$。不同 $i,j$ 的
$$
 x_i/(l^\mathsf T x_i)-x_j/(l^\mathsf T x_j)
$$
在 $\mathcal H_0$ 中且非零。若为零，$a$ 将支撑在 $i,j$ 上，和 $\sum a_i=A$、每项 $a_i<A/2$ 矛盾。因此该差向量的二次型严格为正，展开得 $Q_{ij}<0$。

## 5. 沿 $\gamma$ 排除最后一种内点

在同一个表示 (2) 中保持 $p$ 不变，沿着 $\gamma$ 增大的方向微分。由 $Qa=0$，(1) 的导数恰是
$$
 \frac{k-1}{(k-\gamma)^2}\,p^\mathsf T Qp<0.
$$
故联合参数下不可能有内点极小值。这也说明为何固定 $\gamma$ 的例外模式不能忽略，而让 $\gamma$ 参与变化会排除它。

## 6. 局限

在 $p_i=1$ 或 $A=\gamma$ 等边界上，没有普遍的可实现性。例如 $A=\gamma$ 时，所有 $p_i\le\gamma/2$ 的标签的两两乘积为零，这些边际总和必须不超过 1。若 $\gamma$ 在某个应用中是固定常数，还需在允许它增大的紧区域边界上作额外检验。第 1 节推论只给出了从边界向内部的传递。
