# 全表的阈值矩同时通过半正定与任意子集检验

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**定理。** 取任意整数 $d,n\ge4$，$m=d+1$，$b=nE(d,n)$。对任意 $m$ 个非负实目标 $x_i$，$\sum x_i=n$，[阈值构造](THRESHOLD_LIFT_ZH.md)指定的一、二阶矩具有以下性质。

1. 以拟定均值为中心的协方差矩阵半正定。
2. 对每个标签子集 $A$，拟定的子集总计数的一、二阶矩均由 $\{0,\ldots,n\}$ 上的某个概率律实现。如果 $A$ 全为低标签，支撑可缩到 $\{0,\ldots,\min(n,|A|)\}$。
3. 在低标签上，任意系数属于 $\{-1,0,1\}$ 的线性组合也满足所有相邻整数的二次不等式。

这些结论的常数恰为原稿的分支包络。每个子集可各自选取概率律。全表上界还需要能同时给出所有矩的同一个联合计数律，或者别的直接上界。本文不作这一推断。

## 1. 记号

令
$$
 \eta=1-b,\quad u=1-b/n,\quad\kappa=u-2\eta,\quad
 \theta=\eta/u,\quad
 g(t)=\frac{\eta-u t}{1-2t},\quad h(t)=t g(t),\quad \mu(t)=t-h(t).
$$
下文实际只用 $b\ge nE(d,n)$ 和 $b<1$。将 $s=n/(2n-1)$ 代入 $j=1$ 的凹二次式 $\delta(2s-1-s/n)-(s/(d-3)-\delta)^2$，其中 $\delta=2/[d(d-3)]$，结果严格为负。顶点 $2(d-2)/d-(d-3)/(dn)$ 在 $s$ 右侧，故较小根大于 $s$。因此 $0<\theta<1/2$，且 $m\theta\le n$，因为 $d\ge2n$ 时取 $p=n$ 分支，$d<2n$ 时用标量下界。另有
$$
 b=\frac{1-\theta}{1-\theta/n},\quad
 \mu(t)=bt+\frac{\kappa t^2}{1-2t},\quad
 g'(t)=-\frac{\kappa}{(1-2t)^2},\quad
 h''(t)=-\frac{2\kappa}{(1-2t)^3}.
$$

低标签 $t_i=x_i\le\theta$ 取损失 $h_i=h(t_i)\ge0$。若有高标签，设
$$
 H=\sum_{\rm low}h_i,\qquad
 X=\sum_{\rm high}(x_i-\theta),\qquad
 w_i=(x_i-\theta)/X,\qquad h_i=-H w_i\quad(i\text{ 为高标签}).
$$
拟定均值、协方差和原始二阶矩为
$$
 p=x-h,\qquad
 V=b\,\operatorname{diag}x-\frac bn xx^{\mathsf T}-hh^{\mathsf T},\qquad
 U=V+pp^{\mathsf T}. \tag{1}
$$
这里 $h$ 在矩阵式中表示列向量。$V\mathbf1=0$，$U\mathbf1=np$，低标签有 $U_{ii}=p_i$。全部标签都低时只能是均匀正单纯形目标，由均匀无放回抽样解决。以下设至少一个高标签。

对子集 $A$ 记 $T=\sum_A x_i,\ L=\sum_A h_i,\ P=T-L$。其拟定方差和整数下界检验式为
$$
 v=bT(1-T/n)-L^2,\qquad
 F_j(T,L)=v+(P-j)(P-j-1). \tag{2}
$$
要求所有整数 $j$ 都有 $F_j\ge0$，等价于 $v\ge\phi(P)$，其中 $\phi(y)=\{y\}(1-\{y\})$。关键在于，对固定的 $T,j$，$F_j$ 关于 $L$ 仿射，斜率是 $2j+1-2T$。

## 2. 全部低子集的整数下界

设 $A$ 全为低标签。补零到 $d$ 个，由凹性得 $L\le d h(T/d)$。若 $T\le\theta$，由 $g$ 单调有 $L\ge h(T)$。若 $T\ge\theta$，有 $L\ge0$。在下端点已经有 $F_j\ge0$。

* $L=h(T)$ 且 $T\le\theta$ 时，对应均值为 $\mu(T)$ 的二元变量。
* $L=0$ 且 $\theta\le T\le d\theta\le n-\theta$ 时，$bT(1-T/n)\ge\phi(T)$。在 $[\theta,1/2]$ 用 $b(1-T/n)\ge1-T$，在 $[1/2,n-1/2]$ 用下界 $1/4$，另一端对称。

若 $2T\le2j+1$ 已经足够。否则须检查上端点 $L=d h(T/d)$。只需考虑 $0\le j\le n-1$。$j=0$ 时，$F_0$ 是所有相异标签乘积矩之和，各项非负。具体地，对 $i\ne k$ 有 $U_{ik}=x_i x_k(u-h_i/x_i-h_k/x_k)$，零目标项按零解释，括号至少为 $\kappa$。

余下令 $p_0=j+1,\ D=d-2j-1$。因 $2j+1<2T\le2d\theta<d$，有 $D\ge1$，故 $p_0$ 合法。设 $t=T/d,\ q=1-2t$。直接展开
$$
 q F_j(dt,d h(t))=j p_0 q-2d b j t q+dD\kappa t^2. \tag{3}
$$
在相邻层系数 $\beta=nL(d,n,j)$ 处，$dD(2\beta-1-\beta/n)=j(d\beta-p_0)^2/p_0$，右端就是 $j[d\beta t-p_0(1-t)]^2/p_0$。将 $b$ 从 $\beta$ 增大时，式 (2) 在同一 $T$ 处的导数为
$$
 T(1-T/n)+(2T-2j-1)d\,\partial_b\mu(t)>0 .
$$
这一步同时避开了判别式大根的限制。因此上端点也通过。由仿射性得到所有低子集的结论。

记
$$
 V_d(t)=b d t(1-dt/n)-d^2 h(t)^2 .
$$
上文尤其给出 $V_d(t)\ge\phi(d\mu(t))\ge0$，$0\le t\le\theta$。

## 3. 全矩阵的半正定性

先取 $d$ 个低标签和一个合并锚点。低主块的非对角元非正，故只需检查非负实权重 $a_i$ 的二次型。记
$$
 R=\sum a_i t_i,\quad W=\sum a_i^2 t_i,\quad A=R^2/W.
$$
若 $R=0$ 直接成立。否则 $0<A\le\sum t_i\le d\theta$。Hölder 不等式给出
$$
 R^3\le d W\sum_i a_i t_i^2 .
$$
由于 $g$ 递减且凹，用权重 $a_i t_i/R$ 得
$$
 0\le\sum_i a_i h_i/R\le g\left(\sum_i a_i t_i^2/R\right)\le g(A/d).
$$
所以
$$
 a^{\mathsf T} V_{\rm low}a\ge b W-(b/n)R^2-R^2 g(A/d)^2
                 =(W/R)^2 V_d(A/d)\ge0. \tag{4}
$$
由零行和恢复锚点。这个推导还给出了每个实方向显式的同质量下界。

一般情形，在正坐标上 (1) 的 $V\succeq0$ 等价于 $\sum h_i^2/x_i\le b$。这是对角归一化后，$\sqrt{x}$ 与 $(h_i/\sqrt{x_i})_i$ 正交的结果。高标签的贡献满足
$$
 H^2\sum_{\rm high}\frac{w_i^2}{\theta+Xw_i}\le \frac{H^2}{\theta+X}.
$$
右侧正是将全部盈余集中于一个锚点，其余高标签降为 $\theta$ 时的贡献。低标签贡献保持不变。用刚证的单锚点情形即可。

## 4. 含一个阈值标签的方差下界

本节证明一个加强。若一个低子集含有至少一个 $x_i=\theta$，且大小至多 $d$，则
$$
 v\ge\theta(1-\theta). \tag{5}
$$
其余目标补零至 $d-1$ 个，平均为 $t$。用 $h$ 的凹性，上式只须验证
$$
 b(d-1)t\,[1-(2\theta+(d-1)t)/n]-(d-1)^2h(t)^2\ge0. \tag{6}
$$
左端等于
$$
 \frac{(d-1)^2}{d^2}V_d(t)+b(d-1)t(1/d-2\theta/n).
$$
若 $n\ge2d\theta$ 已成立。一般地，因 $m\theta\le n$，
$$
 \frac{bd}{d-1}(2d\theta/n-1)\le \frac{bd}{d+1}\le1-\theta.
$$
故 $V_d(t)\ge(1-\theta)t$ 也足够。

### 4.1 小阈值的纯解析证明

设 $\theta\le1/4$。证明 $V_d(t)\ge(1-\theta)t$。可设 $0<t<\theta$，其余由连续性。写 $T=dt,\ a=d\theta-T,\ P=d\mu(t),\ k=\lfloor P+1/2\rfloor$。要证
$$
 T g(t)^2\le b\left[\frac{d-1}{d}\left(1-\frac{m\theta}{n}\right)+\frac an\right]. \tag{7}
$$
若 $T<\theta/d$，方括号至少为 $(d-1)/d$，而 $Tg(t)^2\le\theta^3/d$，成立。其余情形方括号至少为 $a/(m\theta)$，因其作为 $1/n$ 的函数递减。若 (7) 失败，就有
$$
 1-\theta< m\theta\,t(\theta-t)/(1-2t)^2. \tag{8}
$$
当 $k\le3$，$bT\le P<7/2$，故 $T<14/3$。因 $\theta\le1/4$，有 $(\theta-t)/(1-2t)^2\le\theta$，(8) 右端至多 $(5/4)(14/3)/16<3/4$。若 $k+1>db\theta/(1-\theta)$，则 $d\theta<k+1$，从而 $a<3/2$。此时 (8) 右端至多 $(5/4)(3/2)\theta^2/(1-2\theta)^2<3/4$。两种情形均矛盾。

所以只剩 $k\ge4$ 且 $k+1\le db\theta/(1-\theta)$。分别取 $p_0=k,k+1$，$j=p_0-1$。对 (3) 使用第 2 节已经证明的非负性，代入 $t_0=p_0/(db+p_0)\le\theta$，便得到
$$
 (1-2t)F_j(dt,d h(t))\ge \frac{j}{p_0}[dbt-p_0(1-t)]^2 \tag{9}
$$
对所有 $0\le t\le\theta$ 成立。事实上左右之差是常数乘 $t^2$，且在 $t_0$ 处右端为零。

令 $z=P-k+1/2\in[0,1]$，用 $1-z,z$ 对这两条 (9) 取平均。$j/p_0\ge3/4$，两个方括号之差为 $1-t$，加权平方和至少为 $z(1-z)(1-t)^2$。左侧二次项的平均给出
$$
 V_d(t)\ge\frac14-z(1-z)+\frac{3(1-t)^2}{4(1-2t)}z(1-z)
 \ \ge\ t(1-t)\ \ge\ t(1-\theta).
$$
中间一步用 $z(1-z)\le1/4$ 和 $3(1-t)\ge16t(1-2t)$。后者化为判别式为负的二次式。与 (8) 的假定矛盾，得证。

### 4.2 剩余范围的有理数证明

余下 $\theta>1/4,\ n<2d\theta$，于是 $(d+1)/4<n<d$。若 $d\ge400$，取合法 $p_0=25$。对根式用 $\sqrt{A+B}\le\sqrt A+\sqrt B$，得到
$$
 b\ge \frac{25-625/d-5-25/n}{24}
 \ge\frac{20-625/400-25/100}{24}>\frac{3n}{4n-1}.
$$
这与 $\theta>1/4$ 矛盾。只需检查 $4\le d<400$ 的上述整数预算。

[projection_guard.py](projection_guard.py) 对每对参数取有理 $b_0\le b$，用整数平方根向上包住相邻层公式中的根式，并保留正单纯形下界。若 $\theta_0=(1-b_0)/(1-b_0/n)\le1/4$ 或 $2d\theta_0\le n$，前述解析论证已经适用。否则在 $[0,\theta_0]$ 检查
$$
 b_0[n-2\theta_0-(d-1)t](1-2t)^2-(d-1)n\,t[1-b_0-(1-b_0/n)t]^2\ge0. \tag{10}
$$
这是 (6) 除以 $(d-1)t/n$ 再乘 $(1-2t)^2$，并取 $b=b_0$。在所需的 $0\le t\le\theta$ 上，随 $b_0$ 增至 $b$，正项增加，非负的平方底数减小，因此检查有效。程序把 $t=\theta_0 y$ 代入三次式，检查 Bernstein 系数，必要时在正中二分，用整数运算完成。共检验 59,489 对参数，其中 49,301 对用小阈值，6,895 对用长预算，3,293 对用三次式，共 11,106 个闭子区间，最大二分深度 3。

## 5. 任意含高标签的子集

由取补集的对称性，只需处理两侧都含高标签的情形，并让 $L\ge0$。在 $A$ 内把全部高标签降为 $\theta$，记新的目标和为 $a$，原低标签损失和为 $H_0$。令 $\rho$ 是 $A$ 内的高权重和，则
$$
 T=a+\rho X,\qquad 0\le L=H_0-\rho H\le(1-\rho)H_0,\qquad
 X\le n-a-\theta.
$$
由 $X>0$，可以定义 $s=H_0/(n-a-\theta)$。于是 $0\le L\le s(n-\theta-T)$。$h$ 在 $\theta$ 处的切线给出
$$
 H_0\le\frac{\eta}{1-2\theta}(d\theta-a)
 \le\frac{\eta}{1-2\theta}(n-\theta-a),\qquad s\le\frac{\eta}{1-2\theta}.
$$
在固定 $T$ 下由仿射性只须检验损失的两个端点。$L=0$ 已在第 2 节处理。对 $L=s(n-\theta-T)$，改看补集。令 $R=n-T$，其均值和方差为
$$
 y=R+s(R-\theta),\qquad v(y)=bR(1-R/n)-s^2(R-\theta)^2,\qquad
 \theta\le R\le n-a .
$$
左端是均值 $\theta$ 的二元变量。右端对应目标和 $a$ 的全低子集的补集，故两端均满足整数下界。右端还由 (5) 得 $v\ge\theta(1-\theta)$。$v$ 为凹二次式，由此全段 $v\ge\theta(1-\theta)$。

写 $v''=-2c$，则 $c=(b/n+s^2)/(1+s)^2<1$，且
$$
 v'(\theta)=b(1-2\theta/n)/(1+s)\ge1-2\theta.
$$
所以沿整段都有
$$
 4v+(v')^2=4(1-c)[v-\theta(1-\theta)]
       +4\theta(1-\theta)+v'(\theta)^2\ \ge1 .
$$
若 $v(y)+(y-j)(y-j-1)$ 在内部取得最小值，则该处 $v'=1-2(y-j)$，最小值为 $v-1/4+(v')^2/4\ge0$。端点也已经验证。这就处理了所有子集。

## 6. 从不等式恢复每个投影

任意 $A$ 的原始二阶矩至多 $nP$，因为 $U\mathbf1=np$ 且相异标签项非负。若 $A$ 全低，另有 $U_{ik}\le p_i$。事实上 $U_{ik}=t_i t_k(u-g_i-g_k)\le t_i(1-g_i)=p_i$。由此二阶矩至多 $\min(n,|A|)P$。于是均值为 $P$ 的相邻舍入与在支撑区间两端的舍入分别给出最小、最大二阶矩，混合即可得到指定值。

对低标签上任意两个不交的子集，其总计数间的拟定协方差非正。因此二者之差的方差不小于两个方差之和。用 $\phi(s-t)\le\phi(s)+\phi(t)$ 即得第三条，后一个标量性质可对两个独立相邻舍入之差应用整数方差下界。

**适用边界。** 上述下界处理真实曲线上的阈值矩。它没有断言每个外包切线交点也通过同一检验，也没有断言多项式的每个 Bernstein 系数都是可实现的联合分布。

第二个脚本复用有理分支下界，用三次式的导数定位内部极小值，并在二次域内判号。它对同样的 3,293 个区间给出另一种精确验证。另有 21,408 个有理样例子集用于检查公式，数量与证明覆盖范围分开统计。
