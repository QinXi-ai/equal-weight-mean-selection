# 任意质量的正单纯形起点，前两项

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

## 1. 工作定理和证明路线

令 $T_n$ 为最小维数，使每个 $d\ge T_n$ 上，任意实质量、任意欧氏几何的尖锐系数均为 $C(d,n)=(d+1-n)/(nd)$。以下给出工作证明
$$
 \boxed{\qquad T_n=\tfrac12 n^{3/2}+\tfrac32 n+O(\sqrt n).\qquad} \tag{1}
$$
该结论与逐预算准确起点之间仍有量级至多 $\sqrt n$ 的余项。不在本定理中断言起点以前所有相邻层分支的上界。

[线性余项笔记](LINEAR_REMAINDER_ZH.md)第 1 节的下界为 $\tfrac12n^{3/2}+\tfrac32n-1-O(n^{-1/2})$。故以下只证上界。令 $e=n^{-1/2}$，$m=d+1$。只需处理
$$
 \tfrac12 n^{3/2}+\tfrac32 n+C\sqrt n\ \le\ m\ \le\ 2n^{3/2},\tag{2}
$$
其中 $C$ 为最后选定的充分大绝对常数。更大 $m$ 由[三端点定理](CLUSTER_ZH.md)或[线性余项笔记](LINEAR_REMAINDER_ZH.md)覆盖。所有估计适用于充分大的 $n$。

沿用[两候选构造](TWO_CHOICES_ZH.md)第 1 至 4 节，从固定的虚拟低标签和候选列表出发。在 $m$ 个位置中均匀取 $n$ 个，集合记为 $S$。每个入样高位置确定地输出自身，每个入样低位置有三个输出格，自身为格 0，候选为格 1 和格 2。两候选同名时仍先分格，最后再合并。设
$$
 \theta=n/m,\quad \rho=n/(m-n),\quad
 t=(n-2)/(m-2),\quad u=1-t,\quad \lambda=\rho^2 .
$$
于是 $\theta\le 2e$，$t=O(e)$，$\lambda\asymp n^{-1}$。用 $\mathbb E_{ij},\mathbb P_{ij}$ 表示给定两个指定的不同低位置 $i,j$ 均入样。所需边缘 $p_i$ 是原式 (6)。记
$$
 b_i=(y_i,(1-y_i)/2,(1-y_i)/2),\quad
 v_i=D_i(1,-1/2,-1/2),\quad
 \Delta_i=p_i-b_i .
$$
低位置两两的条件协方差 $C_{ij}(S)$ 只须满足原式 (8) 至 (9)
$$
 \mathbb E_{ij} C_{ij}(S)= -\lambda v_i v_j^{\mathsf T}+F_{ij} .\tag{3}
$$
$F_{ij}$ 在候选固定后为确定矩阵。下一步使用[小块抽样引理](SMOOTH_TILT_ZH.md)。它允许用一个共同的二次型控制全部不同位置的矩。我们会证明该二次型的主要修正是 $n\theta/4$，把它与 $\rho^{-2}$ 比较恰好给出线性项 $3n/2$。

使用[线性余项笔记第 2 节](LINEAR_REMAINDER_ZH.md)的二进网格，写 $h_i=y_i-1/2$。该节的证明还给出绝对常数 $c_0>0$ 使
$$
 y_i,1-y_i\ge1/10,\qquad D_i=\tfrac14+O(h_i^2+e^2),\qquad
 \frac{D_i^2}{y_i(1-y_i)}\le\tfrac14-c_0 h_i^2+O(e^2). \tag{4}
$$
事实上，非中央段中 $\Delta^2=4(q-1/2)^2/9$（此处 $\Delta$ 为网格宽度，$q$ 为中点），用 $(q-1/2)^2\le 2h_i^2+O(e^2)$，可在上界中保留 $c_0=1/5$。中央段的网格宽度不超过 $e$。

## 2. 可用位置和余项的局部界

固定 $\beta\in(0,1]$，后面选得充分小。记 $N_g$ 为把高位置 $g$ 列为候选的不同低位置集合，$s_g=|N_g|,\ Z_g=|N_g\cap S|$。每个低位置至多属于两个集合。若 $s_g\le\beta/e$ 称为小组，$W_{ia}$ 集中在高位置 $g=g_{ia}$。大组则让 $W_{ia}$ 在 $\{g\}\cup (N_g\setminus\{i\})$ 上均匀。按原式 (6) 定义 $p_i$，所有入样情形均使用这些边缘。

称 $S$ 正常，若所有组皆有 $Z_g\le B(\theta s_g+\log n)$，其中 $B$ 是足够大的固定常数。给定至多四个低位置入样时，异常概率至多 $n^{-10}$。事实上，除去指定位置后，至少 $k$ 个其余组员入样的概率至多 $\binom{s_g}k\theta^k\le(\exp(1)s_g\theta/k)^k$。取 $k$ 为超过阈值所需的剩余最少人数并对 $m$ 个组求和即得。若 $S$ 异常，令 $\mathcal A=\varnothing$。正常时，入样低位置中所有小组候选的高位置都未入样者组成 $\mathcal A$。记 $\chi_i$ 为 $i$ 至少有一个小组候选的指示，$P_{ij}=\mathbb P_{ij}(i,j\in\mathcal A)$。则
$$
 P_{ij}\ge1-O(e)(\chi_i+\chi_j)-n^{-10}\ge1/2. \tag{5}
$$

对入样低位置定义局部量
$$
 r_i=e+\sum_{\substack{a=1,2\\g_{ia}\ {\rm large}}}
       \frac{Z_{g_{ia}}+1}{s_{g_{ia}}}
       +e\sum_{\substack{a=1,2\\g_{ia}\ {\rm small}}} Z_{g_{ia}},
 \qquad R=\sum_{i\in S\ {\rm low}} r_i^2 .
$$
两次提名同一候选按两次计入。对任何固定正整数 $q$，在给定至多四个低位置入样且其中包含 $i$ 时，$\mathbb E r_i^q=O_\beta(e^q)$。这是因为 $Z_g$ 去掉指定位置后的 $q$ 阶阶乘矩不超过 $(\theta s_g)^q$，所以普通 $q$ 阶矩为 $O_q(1+(\theta s_g)^q)$。对任意 $i,j$，
$$
 \mathbb E_{ij}R=O_\beta(1),\qquad
 \mathbb E_{ij}r_i^2+\mathbb E_{ij}r_j^2=O_\beta(1/n). \tag{6}
$$
第一式按其余位置逐个条件入样求和。正常时 $\max_i r_i=O_\beta(e\log n)$。

为使用余项，定义确定的零对角分块矩阵，在不同低位置上取
$$
 H_{ij}=\frac{F_{ij}}{P_{ij}}
       -\left(\frac1{P_{ij}}-1\right)\lambda v_i v_j^{\mathsf T} .
 \tag{7}
$$
于是 $-\lambda v_i v_j^{\mathsf T}+H_{ij}$ 是 (3) 右侧除以 $P_{ij}$。以下有两个不同的行和估计
$$
 \sum_{j\ne i\ {\rm low}}\|H_{ij}\|=O(1),\qquad
 \|p_i-b_i\|+\sum_{j\in\mathcal A\setminus\{i\}}\|H_{ij}\|
       =O(r_i)\quad(i\in\mathcal A). \tag{8}
$$
第二个估计也适用于用 $F_{ij}$ 替换 $H_{ij}$。这里隐含常数可独立于 $\beta\le1$。如下逐项验证。

* 对可用位置，小组上 $W_{ia}^{\mathsf T}S=0$，大组上至多 $(1+Z_g)/s_g$，由原式 (6) 得到边缘估计。原式 (9) 中含 $W_{ia,j}$ 或 $W_{jb,i}$ 的项，对全部低位置求和有界，因每个位置至多属于两个组，每组提名次数至多两倍组大小。只对可用位置求和则为 $O(r_i)$，小组没有流向低位置的权重，大组使用 $Z_g/s_g$。
* 在原式 (7) 中，$W_{ia,j}W_{jb,i}$ 用上一项控制。重叠项带有 $O(t)$ 因子。对任一低位置或属于大组的高位置 $\ell$，$\sum_{j,b}W_{jb,\ell}$ 至多 4。对小组高位置 $\ell=g$，全体求和至多 $2s_g$，只对可用位置求和至多 $2Z_g$。相应的小组高位置只在 $W_{ia}$ 本身来自该小组时产生重叠。最后每对 $O(t/m)$ 的项对全体求和是 $O(e)$。这给出 $F$ 的两个行和界。
* 式 (7) 的额外项每对 $O(\lambda e)$，乘 $m$ 有界，乘 $n$ 则为 $O(e)$。由此得 (8)。对充分大 $n$ 可用位置所有边缘分量至少为 $\zeta=1/40$。

## 3. 需要控制的标量

取固定 $K>0$，令 $\omega=K/n$，为最后一步精确修正留出概率。在每个 $S$ 的可用位置上，以下矩阵和向量都只保留前两格。令
$$
 \Sigma=\operatorname{diag}(\operatorname{diag}p_i-p_i p_i^{\mathsf T})_{i\in\mathcal A},
 \quad B_0=\Sigma+H_{\mathcal A}/(1-\omega),\quad
 V=v_{\mathcal A}^{\mathsf T}B_0^{-1}v_{\mathcal A}.
$$
空集上取 $V=0$。这里 $\operatorname{diag}p_i-p_i p_i^{\mathsf T}$ 用前两个概率计算，等于完整三格协方差的左上块。记 $U$ 为 $S$ 中高位置数，另设
$$
 Z=\sum_{\substack{i,j\in S\ {\rm low}\\i\ne j}}\sum_{a=1}^2 W_{ia,j},
 \qquad Y=\sum_{g\ {\rm small}}Z_g^2 .
$$
我们将证明
$$
 V\le \frac n4-\frac U4+\frac Z8+C_2 e Y+C_3(1+R),\tag{9}
$$
其中 $C_2,C_3$ 可独立于 $\beta,K,C$ 选择，$n$ 的起始值可依赖这些固定常数。

先对正常 $S$ 证明。令 $q=\Sigma^{-1}v_{\mathcal A}$。用 (8) 和 $\max_{i\in\mathcal A}r_i=o(1)$，展开逆矩阵到一阶得到
$$
 V=\sum_{i\in\mathcal A}v_i^{\mathsf T}\Sigma_i^{-1}v_i
         -\sum_{i\ne j\in\mathcal A} q_i^{\mathsf T}H_{ij}q_j +O(1+R).
 \tag{10}
$$
确实，二次余项绝对值至多常数乘 $\|H_{\mathcal A} q\|_2^2=O(R)$，因为 $\|B_0^{-1}\|_2$ 有界。一次项把 $1/(1-\omega)$ 换成 1 的代价为 $O((K/n)\sqrt{nR})=O(1+R)$，其中 $n$ 可取大于 $K^2$。

单位置的精确式为
$$
 v_i^{\mathsf T}\Sigma_i^{-1}v_i
 = D_i^2\left(\frac1{p_{i,0}}+\frac1{4p_{i,1}}+\frac1{4p_{i,2}}\right).
$$
括号内的函数在概率单纯形内 $(1/2,1/4,1/4)$ 处导数沿切向为零。由 $p_i-b_i=O(r_i)$ 和 (4)，该式至多 $1/4-c_0 h_i^2+O(e^2+|h_i|r_i+r_i^2)$。另外 $q_i=(1,0)^{\mathsf T}+O(|h_i|+r_i+e^2)$，因为在 $p_i=b_i$ 时 $q_i=(D_i/[y_i(1-y_i)],0)^{\mathsf T}$。因此一次项中将 $q_i$ 换为 $(1,0)^{\mathsf T}$ 的总误差为 $O(\sum_{i\in\mathcal A}|h_i|r_i+1+R)$。

用 (5)、(7)、(8)，把 $H_{ij,00}$ 换为 $F_{ij,00}$ 的代价至多
$$
 O\!\left(e\sum_{i\in\mathcal A}r_i+1+e\sum_{i\in\mathcal A}\chi_i\right)
 =O(1+R+eY).
$$
其中 $e\sum r_i\le\sqrt R$，且 $\sum_{i\in\mathcal A}\chi_i\le\sum_{g\ {\rm small}}Z_g\le Y$。原式 (9) 的格 0 给出
$$
 -F_{ij,00}=\mathbb E_{ij}\Delta_{i,0}\Delta_{j,0}
 +\tfrac12 D_i y_j\sum_a W_{ia,j}+\tfrac12 D_j y_i\sum_b W_{jb,i}.
$$
最后两项的系数换成 $1/16$ 后，对有序对求和至多 $Z/8$。误差由 (4) 和权重的正反向行和界控制，为 $O(\sum_{i\in\mathcal A}|h_i|r_i+1+R)$。

剩下的 $\mathbb E_{ij}\Delta_{i,0}\Delta_{j,0}$ 用原式 (7) 控制。$W_{ia,j}W_{jb,i}$ 对可用位置求和为 $O(R)$，因为每项权重的两方向局部行和均为 $O(r_i)$。末项之和为 $O(n^2 t/m)=O(1)$。重叠项至多常数乘
$$
 t\sum_\ell\left(\sum_{i\in\mathcal A,a}W_{ia,\ell}\right)^2
 \le C_4 t\left(Y+\sum_{g\ {\rm large}} Z_g^2/s_g\right)
 = O(eY+1+R).
$$
这里小组集中于各自高位置，大组中任一位置最多属于两个组，每组每项权重为 $1/s_g$，且 $\sum_{g\ {\rm large}} Z_g^2/s_g\le\sum_{i\in S\ {\rm low}} r_i$。用 $c_0\sum h_i^2$ 吸收所有常数乘 $\sum|h_i|r_i$，其余只需常数乘 $R$。再用 $|\mathcal A|\le n-U$ 即得 (9)。异常情形中 $V=0$，(9) 仍成立。

## 4. 只对超额取条件期望

记高位置总数为 $M$。固定不同的低位置 $i,j$ 并令 $\nu=\mathbb E_{ij}U=(n-2)M/(m-2)$。从无放回抽样得 $\operatorname{Var}_{ij}U\le\nu$。另有
$$
 \begin{aligned}
 \mathbb E_{ij} Z&\le2n\theta+O(1),
 &\quad\operatorname{Var}_{ij} Z&=O_\beta(1),\\
 e\mathbb E_{ij}Y&\le C_5\beta\nu+O(e),
 &\quad e^2\operatorname{Var}_{ij}Y&=O(1).
 \end{aligned}\tag{11}
$$
这里 $C_5$ 独立于 $\beta$。对 $Z$，涉及指定两位置的项由每个位置的权重流入、流出总和有界而至多为常数。其余项每对入样率至多 $\theta^2$，总系数至多 $2m$。对 $Y$，除了包含指定位置的至多四个组，每组有 $\mathbb E_{ij}Z_g^2\le \theta s_g+\theta^2s_g^2\le6\beta$，其余四组二阶矩有界。再用 $\nu\asymp e M$ 即得期望界。

为核对两个方差界，去掉两个已指定的位置，其余入样指示记为 $S_a$。对非负系数的二次和 $\sum_{a<b} w_{ab} S_a S_b$，记最大边权为 $w_*$，最大关联权重和为 $w_1$。没有公共位置的两条边的指示乘积协方差非正，由无放回的四点概率不超过两个二点概率之积即得。同一条边及只共享一个位置的两条边对应的期望至多是 $\theta^2,\theta^3$，于是方差至多
$$
 O(m\theta^2 w_*w_1 +m\theta^3 w_1^2).
$$
$Z$ 的边权由两个方向的 $W$ 合并得到，故 $w_*=O(e/\beta),\ w_1=O(1)$。$Y$ 的边权来自各小组内的平方，故 $w_*=O(1),\ w_1=O(1/e)$。前者得到 $O_\beta(1)$，后者得到 $O(n)$。固定两位置后，$Z$ 附加线性项的系数总和有界，$Y$ 的线性系数非负且逐个有界，方差至多常数乘 $m\theta$。将线性、二次部分的方差之和乘 2 足以控制总方差，得 (11)。

现在选取充分小的固定 $\beta$ 使 $C_2 C_5\beta\le1/8$。由 (11)，
$$
 \mathbb E_{ij}(C_2 eY-U/4)_+=O(1).
$$
确实，将 $Y$ 换成其条件期望的平均代价有界，再用 $\mathbb E_{ij}(\nu/2-U)_+\le 2\operatorname{Var}_{ij}U/\nu\le2$。$\nu=0$ 时该项直接为零。结合 (6)、(9)、(11) 得
$$
 \mathbb E_{ij}\left(V-\frac n4-\frac{n\theta}4\right)_+=O_\beta(1).\tag{12}
$$
关键在于 (12) 对每对指定低位置分别成立。它允许部分抽样集合需要很大的修正量。

## 5. 从近似矩到精确矩

先令 $C\ge 5K+1$。由 (2) 和 $\omega=K/n$，
$$
 \frac{1-\omega}{\lambda}
 = (1-K/n)\frac{(m-n)^2}{n^2}
 \ge \frac n4+\frac{\sqrt n}{2}+C-4K
 \ge \frac n4+\frac{n\theta}4 .
$$
第一步用 $(m-n)^2/n^2\le4n$，并展开 (2) 下端的平方。因而在[小块抽样引理](SMOOTH_TILT_ZH.md)中，若把扰动和系数分别取为 $H_{\mathcal A}/(1-\omega)$ 与 $\lambda/(1-\omega)$，则该引理的 $L$ 满足 $\mathbb E_{ij}L=O_\beta(1)$。$(1-\omega)/\lambda\asymp n$，常数与 $K,C$ 无关。对正常集合，扰动行和不超过常数乘 $r_i$。非可用位置独立按 $p_i$ 输出。

在 $i,j\in\mathcal A$ 上，得到的条件协方差为
$$
 \frac{-\lambda v_i v_j^{\mathsf T}+H_{ij}}{1-\omega}+E_{ij}(S).
$$
由引理式 (2) 和 (6)，把误差在非可用边上延拓为零，有
$$
 \left\|\mathbb E_{ij} E_{ij}(S)\right\|
 \le C_6\big(n^{-2}+\|H_{ij}\|/n\big).\tag{13}
$$
具体地，$\mathbb E_{ij}r_i r_j=O_\beta(1/n)$。该引理的 $R_1\le C_7\sqrt{nR}$，故
$\mathbb E_{ij}\sqrt{R_1(r_i+r_j)}
\le\sqrt{\mathbb E_{ij} R_1\cdot\mathbb E_{ij}(r_i+r_j)}=O_\beta(1)$。
补全三格矩阵只损失固定常数。此时 $C_6$ 可依赖已经固定的 $\beta$，不依赖 $K,C$。

把上面的抽样律用于权重 $1-\omega$。由 (5)、(7)，其条件平均协方差乘以该权重后，相对 (3) 仅多出确定矩阵
$$
 J_{ij}=(1-\omega)\mathbb E_{ij}E_{ij}(S) .
$$
在余下权重 $\omega$ 上，边缘仍取 $p_i$。要求可用边上的条件协方差为 $-J_{ij}/(\omega P_{ij})$，其余为零。这些矩阵行和、列和均为零。每个 $S$ 中对可用位置 $i$，由 (13)、(5)、(8) 的第一个估计，
$$
 \sum_{j\in\mathcal A\setminus\{i\}}\frac{\|J_{ij}\|}{\omega P_{ij}}
 \le \frac{2 C_6}{K}\left(1+\sum_{j\ne i\ {\rm low}}\|H_{ij}\|\right).
$$
选 $K$ 为充分大的固定常数，使右侧不超过 $\zeta^2/2$。于是能按[两候选构造第 6 节](TWO_CHOICES_ZH.md)逐边分配匹配。具体地，给条件协方差为 $G_{ij}$ 的边分配长度 $\ell_{ij}=\|G_{ij}\|/\zeta^2$，共端点的集合不交。每个顶点的总长度至多 $1/2$，逐边时两端已占用的长度之和至多 $1-2\ell_{ij}$，故单位区间足够。抽取一个均匀数，在命中的匹配边上使用联合表 $p_i p_j^{\mathsf T}+G_{ij}/\ell_{ij}$，其余位置与不同边独立。零长度边不使用。由边缘下界，该表非负且满足准确边缘。该方案对每对的平均贡献恰好为 $-J_{ij}$。两套方案的边缘均为同一个 $p_i$，所以混合后严格满足 (3)。

取常数的顺序是先固定网格、正常集合阈值和 (9) 的常数，之后由 (11) 选择 $\beta$，再由 (13) 和匹配条件选 $K$，最后取 $C\ge5K+1$，令 $n$ 充分大。证明对全部候选列表一致，不要求列表的组大小随机集中。

## 6. 回到原问题

每个入样位置实际只输出一个标签，计数总和为 $n$。对固定候选，(3) 和原式 (6) 的条件边缘恢复[两候选构造式 (10)](TWO_CHOICES_ZH.md)。对独立候选取期望得到该文式 (5)，恰为虚拟端点所需的一、二阶矩。零端点恢复和[阈值插值](THRESHOLD_LIFT_ZH.md)给出全部真实目标上的 $M=bQ$，其中 $b=(m-n)/(m-1)$。没有高标签时所有质量相同，直接用均匀无放回抽样。正单纯形下界达到 $b/n$，故 (2) 及其以上全部维数的结论成立。结合第 1 节的下界得到 (1)。

(1) 的证明使用一致估计，无须规定可行的最小预算。实际小预算的准确起点仍用单独的有限证书验证。
