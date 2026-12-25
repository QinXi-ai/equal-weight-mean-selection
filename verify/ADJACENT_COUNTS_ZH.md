# 一般质量的极值必须在哪一步超出相邻计数

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)  
> 仅第 1 节供整表约化引用，后续是附加条件下的早期推导。

本页保留第 1 至 5 节。整表证明只用第 1 节的驻点与交换式。英文稿第 4 节结合外部舍入定理处理等号。

## 结论

记 $s=n/(2n-1)$，$b_d=nE(d,n)$，$E$ 为论文式 (111)。设 $n\ge4$，若 $nC(d,n)=b>b_d$，取一个仿射无关的极值支持，以及任一同时满足度量与目标驻点方程的最近计数概率律 $\pi$。则
$$
 \boxed{\ \exists i:\ \max_{K\in\operatorname{supp}\pi} K_i
                  -\min_{K\in\operatorname{supp}\pi} K_i\ge2.\ }
$$

等价地，若存在一个这种极值概率律，能在每个坐标上各用一对相邻整数，就已有 $C(d,n)=E(d,n)$。不同坐标的相邻整数允许各不相同。结论涉及同一个联合驻点律，不能把任意的最优取样、任意最近点或任意只满足一个方程的概率律代入。

例如 $(9,4)$ 的正单纯形和单位锚点都在上述排除范围内。一个超过 $1/6$ 的极值必须同时突破质量种数限制和这个计数限制。这里没有排除所有跨度至少 2 的接触。

## 1. 极值方程

支持约化和极限取正权重标签的方法与论文 J.2 相同。具体地，将最大化序列归一化到均值零、方差一，取至多 $d+1$ 个标签。权重趋于正数的点有界，消失权重对均值的贡献趋于零。极限存留标签上的合法选择在原序列中也合法，所以极限最小误差不低于上确界，方差至多一且不能为零。再作一次保均值最小方差约化，得到仿射无关极值。记其标签数为 $m\le d+1$，目标计数 $\lambda_i>0,\ \sum\lambda_i=n$。

在其中一个顶点为原点的坐标中，写其他目标为 $t$，Gram 矩阵为 $G\succ0$，其他计数为 $k$。考虑局部极大值为 0 的函数
$$
 \min_k\{(k-t)^\top G(k-t)-b\,\operatorname{tr}(GQ(t))\},\qquad
 Q(t)=\operatorname{diag}t-tt^\top/n .
$$
因目标在内部且 $G$ 正定，活跃梯度的凸包包含零，否则存在使每个活跃函数都增加的方向。于是有同一个最近计数律满足
$$
 \mathbb E[(K-\lambda)(K-\lambda)^\top]=bQ(\lambda),\qquad
 G(\mathbb E k-t)=(b/n)Gt-(b/2)\operatorname{diag}G . \tag{1}
$$
第一个式子从去掉原点的主块靠行和恢复。写 $z_i$ 为以外心为原点的顶点，$D=\sum_i(K_i-\lambda_i)z_i,\ \ell=\sum_i\lambda_i z_i$。由 $2Gc=\operatorname{diag}G$ 的外心坐标和 (1) 得
$$
 \mathbb ED=(b/n)\ell,\qquad \mathbb E[K_iD]=b\lambda_i z_i .
$$

令 $\mu_i=\mathbb E K_i,\ e_i=\mu_i-b\lambda_i$。对 $W=\alpha K_i-\gamma K_j$，$\alpha,\gamma>0$，按 $W$ 的符号在两坐标之间移动一份计数，最近性给出
$2W\langle D,z_i-z_j\rangle\le |W|\|z_i-z_j\|^2$。取期望并用顶点等范数，得
$$
 e_i\ge0,\qquad
 2\,\mathbb E\min(\alpha K_i,\gamma K_j)\le\alpha e_i+\gamma e_j. \tag{2}
$$
第一式令 $\gamma\downarrow0$ 即得。这里使用了补充材料中已知的交换不等式。

对任一标签，去掉它后的总目标 $a=n-\lambda_i$ 满足
$$
 a>1/s=2-1/n. \tag{3}
$$
否则其余标签 $h$ 分别以概率 $s\lambda_h$ 单独取一次，其余预算由该标签补齐，剩余概率只取该标签。展开尾部误差矩即为 $sQ$，与 $b>s$ 矛盾。另有 $b\le1$，且实际 $b<1$。若 $b=1$，独立抽样的每个合法计数都是最近点，这与把某个纯计数向另一个纯计数移动一步时平方范数的严格凸性矛盾。

## 2. 假定每个坐标只用两个相邻整数

令 $r_i=\min_{\operatorname{supp}\pi}K_i$，设 $Y_i=K_i-r_i\in\{0,1\}$，允许常数。定义
$$
 t_i=\lambda_i-r_i,\quad \delta_i=\mu_i-\lambda_i,\quad
 w(x)=b x(1-x/n),\quad \kappa=2b-1-b/n>0 .
$$
由 (1) 的对角与非对角分别得到
$$
 (1-2t_i)\delta_i=w(\lambda_i)-t_i(1-t_i),\qquad
 \mathbb E[(K_i-\lambda_i)(K_j-\lambda_j)]=-b\lambda_i\lambda_j/n<0. \tag{4}
$$

若 $r_i=0$，则 $(1-2\lambda_i)e_i=\kappa\lambda_i^2$，由 (2) 得
$$
 \lambda_i<1/2,\qquad
 \mu_i=b\lambda_i+\frac{\kappa\lambda_i^2}{1-2\lambda_i} . \tag{5}
$$
若 $r_i\ge1$，则 $t_i=1/2$ 不可能，因为此时 $\lambda_i\ge3/2$，由 (3) 得 $w(\lambda_i)\ge b(3/2)(1-3/(2n))>1/2$，而二元变量到 $1/2$ 的误差平方恒为 $1/4$。同理当 $t_i>1/2$ 时，(4) 给出 $\delta_i<0$，再用 $\operatorname{Var}Y_i\le1/4$ 得
$$
 \delta_i<-1/2 . \tag{6}
$$
当 $r_i\ge1,t_i<1/2$ 时 $\delta_i>0$，因为 $t_i\le0$ 时 (4) 右侧为正，$0<t_i<1/2$ 时 $w(\lambda_i)\ge w(1)>1/4$。

## 3. 至多一个坐标能有 $r_i\ge1$ 且 $t_i<1/2$

反设 $i,j$ 是两个这样的坐标。令 $h_i=1/2-t_i>0,\ h_j=1/2-t_j>0$。由于 $(Y_i-1/2)(Y_j-1/2)\ge-1/4$，代入 (4) 以及 $2h_i\delta_i=h_i^2+w(\lambda_i)-1/4$ 得
$$
 \frac{h_j}{2h_i}\big(w(\lambda_i)-1/4\big)
 +\frac{h_i}{2h_j}\big(w(\lambda_j)-1/4\big)
 +b\lambda_i\lambda_j/n\ \le\ 1/4. \tag{7}
$$

若 $\lambda_i,\lambda_j\ge1$，由 (3) 两个 $w$ 都不小于 $w(1)$，故左侧至少 $w(1)-1/4+b/n=b-1/4>1/4$。

余下设 $\lambda_i<1$。必有 $r_i=1$，否则误差平方大于 1 而 $w(\lambda_i)<1$。写 $\lambda_i=1-u,\ 0<u<1$。另一个坐标必有 $v=t_j>0$，否则 (4) 的乘积不可能为负。于是 $v<1/2$。令 $p_i=\mathbb E Y_i$，由 (4) 得
$$
 p_i=\frac{w(1-u)-u^2}{1+2u}\le w(1).
$$
又由 (3) 知 $w(\lambda_j)\ge w(1+v)$，且
$$
 w(1+v)-v(1-v)-(1-2v)w(1)
 =[b(3-4/n)-1]v+(1-b/n)v^2>0.
$$
故 $\delta_j\ge w(1)$。由 $K_i-\lambda_i=u+Y_i$ 和 $K_j-\lambda_j\ge-v$，(4) 的非对角式推出 $u\delta_j-vp_i<0$，从而 $v>u$。

现在 $0<u<v<1/2$，故 $h_i>h_j$ 且 $w(\lambda_j)\ge w(1+v)\ge w(1-u)>1/4$。由 $X\ge Y\ge0,\ R\ge1$ 时 $RX+Y/R\ge X+Y$，(7) 左侧至少
$$
 \frac{w(1-u)+w(1+v)-1/2}{2}+\frac{b(1-u)(1+v)}n
 =\frac{b[2+v-u-(u+v)^2/n]-1/2}{2}>1/4 ,
$$
因为 $b(2-1/n)>1$。矛盾。

## 4. 没有坐标能有 $r_i\ge1$ 且 $t_i>1/2$

假定存在这样的 $i$，由 (6) 及 $\mu_i\le r_i+1$，
$$
 \frac{e_i}{r_i}=\frac{(1-b)\mu_i+b\delta_i}{r_i}
 <\max\{1-b,\ 2-5b/2\}\le3/4. \tag{8}
$$
对任一其他坐标 $j$，因为 $K_i\ge r_i,\ K_j\le r_j+1$，在 (2) 中取 $\alpha=r_j+1,\ \gamma=r_i$ 就得到
$$
 \frac{e_i}{r_i}\ge\frac{\mu_j+b\lambda_j}{r_j+1}. \tag{9}
$$

凡 $r_j=0$ 的坐标都必须有 $\delta_j<0$。否则由 (5) 得 $\lambda_j\ge\theta=(1-b)/(1-b/n)$，故 (9) 右侧至少 $(1+b)\theta>1-b^2$。而 $1-b^2$ 同时大于 $1-b$ 和 $2-5b/2$，与 (8) 矛盾。

因 $\sum_j\delta_j=0$，由第 3 节和 (6)，只能有唯一一个 $r_j\ge1,\ t_j<1/2$ 的坐标承受正偏差，且 $\delta_j\ge-\delta_i>1/2$。若 $r_j\ge2$ 则 $\lambda_j>1$，因为 $\lambda_j\le1$ 会使误差平方至少 1 而 $w(\lambda_j)<1$。此时 (9) 右侧大于 $(r_j+1/2)/(r_j+1)\ge5/6$。故 $r_j=1$。

若 $\lambda_j\ge2/3$，(9) 右侧大于 $[1/2+(1+b)2/3]/2>3/4$，仍矛盾。若 $n=4$，(8) 的上界还小于 $4/7$，故同理 $\lambda_j<1/2$。另一方面
$$
 w(\lambda_j)\ge\delta_j^2\ge\delta_i^2\ge w(\lambda_i)-1/4 .
$$
当 $n\ge5$，
$$
 w(3/2)-w(2/3)=\frac{5b}{6}\left(1-\frac{13}{6n}\right)>1/4 .
$$
当 $n=4$ 有 $w(3/2)-w(1/2)=b/2>1/4$。由 (3) 知 $w(\lambda_i)\ge w(3/2)$，两个情形均矛盾。

## 5. 剩下的两类由一维不等式排除

若所有 $r_i=0$，用对角度量 $\operatorname{diag}(1-2\lambda_i)^{-1}$ 对 (1) 取迹。由二元性和 (5) 得
$$
 b=\frac{n(1+S)}{1+(2n-1)S},\qquad
 S=\frac1n\sum_i\frac{\lambda_i}{1-2\lambda_i}\ge(1-2n/m)^{-1}.
$$
从而 $b\le(m-n)/(m-1)\le b_d$。

否则只剩一个 $r_0=r\ge1$ 的锚点，$t_0<1/2$。记尾标签数 $k=m-1$，尾总目标 $a=n-\lambda_0$，尾计数总和 $J$，$j=n-r-1$。则
$$
 J\in\{j,j+1\},\qquad j+1/2<a<k/2 .
$$
(3)、(5) 给出 $\mathbb E J\ge ba>1$，故 $j\ge1$。由 (5) 和 Jensen，
$$
 \mathbb E J\ge m_*(b):=ba+\kappa a^2/(k-2a).
$$
将 $\mathbb E[(J-j)(J-j-1)]=0$ 展开，用 (1) 的 $\mathbb E(J-a)^2=bW,\ W=a(1-a/n)$，得到
$$
 bW+(2a-2j-1)m_*(b)-a^2+j(j+1)\le0. \tag{10}
$$
左侧关于 $b$ 严格递增。置 $z=(k-2j-1)/(2a-2j-1)>1$，利用 $(k-2a)m_*(b)=b(k-1)a+bW-a^2$，(10) 等价于
$$
 b\le\frac{j(k-j)+z(j-a)^2}{(k-1)a+zW}.
$$
这是两种质量证明第 2 节的换支值，至多 $b_k\le b_d$。矛盾，定理得证。
