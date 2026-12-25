# 用加权平方和控制固定大小子集分解

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

令 $k\ge3$，给出标签权重 $0\le y_i\le1$ 和实向量 $z_i$。所求为边权
$$
                 W_{ij}=y_i y_j(1-\langle z_i,z_j\rangle)          \tag{1}
$$
在 $k$ 元子集完全图上的非负分解。共同正的倍数对分解无影响，因而可把最大 $y_i$ 归一到 1。删去零权重坐标。下文使用
$$
 R^2=\sum_v\max_i z_{iv}^2,\qquad Y=\sum y_i,\qquad E=\sum y_i\|z_i\|^2 .
$$

## 1. 一般判据

选择整数 $l_0\ge2$，要求 $R^2<1$。置
$$
 L=1-1/l_0,\quad A=\frac1{(1-R^2)L},\quad B=\frac1{(1-R^2)L^2},
 \quad D=4A R^2,\quad
 u=\frac{B+4A^2R^2}{1-D},\qquad
 v=\frac{48}{11}\frac{4B R^2+D^2}{(1-D)^2}.
$$
只在 $D<1,\ v<1$ 时继续。记 $\Omega=u/(1-v)$，令 $c_{(1)},c_{(2)}$ 为 $|1-\Omega k\|z_i\|^2|$ 中最大的两项，缺项补零。

**工作定理。** 若
$$
                     Y-\Omega k E\ge l_0 k+c_{(1)}+c_{(2)},        \tag{2}
$$
则 (1) 有所求分解。$y_i=1$ 的确定性坐标无须计入两个最大项。若全都为 1，写 $m=Y,\ l=\lfloor m/k\rfloor$，只须 $l\ge l_0$ 且 $\Omega E\le l$。

因此在 $Y/k\to\infty,\ R\to0$ 时，只要
$$
                         kE/Y\le1-\epsilon                       \tag{3}
$$
对某个固定 $\epsilon>0$ 成立，就最终可以分解。确实取 $l_0=\lfloor\sqrt{Y/k}\rfloor$，则 $\Omega\to1$，$c_{(1)}+c_{(2)}\le 2+2\Omega kR^2=o(Y)$。这里控制的是平均平方大小。即使 $kR^2$ 趋于无穷，(3) 也可能成立。原来的[最大项判据](CLIQUE_ZH.md)仍可单独使用。

## 2. 先处理所有正权重相同的情形

设 $y_i=1$，$m\ge l_0k$。写 $h_{ij}=\langle z_i,z_j\rangle$，只使用不同标签的值。分解
$$
 \bar h=\frac{\sum_{i\ne j} h_{ij}}{m(m-1)},\qquad
 f_i=\frac{\sum_{j\ne i}h_{ij}-(m-1)\bar h}{m-2},\qquad
 H_{ij}=h_{ij}-\bar h-f_i-f_j .
$$
于是 $\sum f_i=0,\ \sum_{j\ne i}H_{ij}=0$。令
$$
 C=1/(1-\bar h),\quad
 \alpha=(1-1/l)\frac{m}{m-2},\quad
 \beta=(1-1/l)^2\frac{m-1}{m-3}.
$$

均匀排列 $m$ 个标签，取前 $kl$ 个，按排列顺序分成 $k$ 组，每组 $l$ 个。其余标签不选。对已分组的标签 $i$，记 $G$ 为所在组，$\bar f_G,\bar z_G$ 为组平均。置
$$
 e_i=-(C/\alpha)(f_i-\bar f_G),\quad
 r_i=\sqrt{C/\beta}(z_i-\bar z_G),\quad
 p_G(i)=(1+e_i)/l,\qquad s_G(i)=(r_i,e_i)/(1+e_i).              \tag{4}
$$
每组作为一个位置，输出是选中的标签。第 4 节将验证 $p_G>0$，它们和为 1 且 $\sum_{i\in G}p_G(i)s_G(i)=0$。用[多种输出定理](CATEGORICAL_ZH.md)可得到给定分组的联合律。不同组 $G,J$ 中两点的共同概率为
$$
 p_G(i)p_J(j)[1-\langle s_G(i),s_J(j)\rangle]
      =l^{-2}[1+e_i+e_j-\langle r_i,r_j\rangle].                 \tag{5}
$$
最后一个额外分量 $e_i$ 消去了两个边际相乘产生的二次项。

## 3. 精确计算分组平均

给定 $i,j$ 同时被分到组且在不同组，写 $\mathbb E_{ij}$ 表示条件平均。$G$ 中另 $l-1$ 个位置各自是其余 $m-2$ 个标签的均匀样本，$J$ 同理。因此
$$
 \mathbb E_{ij}(f_i-\bar f_G+f_j-\bar f_J)
 =(1-1/l)\left(1+\frac2{m-2}\right)(f_i+f_j)=\alpha(f_i+f_j).
$$
对双中心化的内积，只需保留核 $H$，因为常数和单标签项消失。将 $G\setminus\{i\}$ 的任一位置记为 $a$，将 $J\setminus\{j\}$ 的任一位置记为 $b$。由零行和，
$$
 \mathbb E_{ij}H_{aj}=\mathbb E_{ij}H_{ib}=-H_{ij}/(m-2),\qquad
 \mathbb E_{ij}H_{ab}=2H_{ij}/[(m-2)(m-3)].
$$
故
$$
 \mathbb E_{ij}\langle z_i-\bar z_G,z_j-\bar z_J\rangle
 =(1-1/l)^2
 \left[1+\frac2{m-2}+\frac2{(m-2)(m-3)}\right]H_{ij}
 =\beta H_{ij}.
$$
由于被分到不同组的概率为 $k(k-1)l^2/[m(m-1)]$，(5) 积分后得到
$$
        \Pr(i,j\text{ 均选中})=\frac{k(k-1)C}{m(m-1)}(1-h_{ij}).
$$
每次恰好选中 $k$ 个标签，乘回共同正因子就得到所需分解。这里允许 $l$ 不能整除 $m$，未分组位置的影响已经计入概率。

## 4. 每一个分组都满足多种输出定理的条件

对所有分组有 $C/\alpha\le A,\ C/\beta\le B$。令 $Z=\sum z_i$。$f_i$ 是 $z_i\cdot Z-\|z_i\|^2$ 减去其平均再除以 $m-2$。因为 $m\ge6$，
$$
 \sum f_i^2\le\left(\frac{m+1}{m-2}\right)^2 R^2 E\le4R^2 E,\qquad
 |f_i-f_j|\le\frac{2m+1}{m-2}R^2\le4R^2 .
$$
由此 $|e_i|\le D<1$，各条件概率严格为正。减去组均值不会增大平方和，故
$$
 \sum_G\sum_{i\in G}p_G(i)\|s_G(i)\|^2
 \le\frac{B E+4A^2 R^2 E}{l(1-D)}=u E/l .
$$
对每一分量的最大绝对值平方再求和，得到
$$
 \sum_w\max_{G,i\in G}|s_{G,w}(i)|^2
 \le \frac{4B R^2+D^2}{(1-D)^2}.
$$
由 $\Omega E\le l$ 得 $u E/l+v\le1$，这正是多种输出定理的充分条件。

## 5. 不同正权重

令 $a_i=1-\Omega k\|z_i\|^2$。先用[带权两两独立定理](WEIGHTED_CAP_ZH.md)选取集合 $S$，第 $i$ 个标签出现的概率为 $y_i$，两点同时出现的概率是乘积，要求
$$
                  \sum_{i\in S}a_i\ge\sum_i y_i a_i-c_{(1)}-c_{(2)}.
$$
这只用一个带权上限。把 $-a_i\mathbf1_{\{i\in S\}}$ 当作各位置代价即可。确定性标签没有极差。由 (2) 得
$$
 m=|S|\ge l_0 k,\qquad
 \Omega \sum_{i\in S}\|z_i\|^2\le m/k-l_0\le\lfloor m/k\rfloor .
$$
对每个 $S$ 应用前述等权结论，再平均便得到 (1)。

## 6. 用于可变计数层

[多层构造](CLIQUE_LAYERS_ZH.md)的式 (3) 在第 $k$ 层有两个负项。先把该层的 $r_i$ 除以 $\max r_i$ 当作 $y_i$，把该层的两个负项除以 $r_i$ 当作本页的向量 $z_i$，就可应用 (2)。不同的层可以分别选用不同判据。所有层的质量、预算和总边际仍由多层构造精确匹配。此处没有断言每组真实参数均通过检验。
