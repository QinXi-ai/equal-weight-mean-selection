# 取胜分支附近的精确值、稳定性与等号刚性

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)  
> 本文建立局部几何和对额外支持点的排除。英文稿使用外部舍入定理在第 4 节补足完整分类。

本文使用[共同约化](REVIEW_KKT_ZH.md)的计数尺度。取 $2\le p\le n,\ d\ge2p$，记 $k=p-1,\ D=d-2p+1$。令 $b=b_{d,p}$ 是
$$
 F_p(b)=(2-1/n)b-1-\frac{k(db-p)^2}{pdD}=0
$$
在 $(n/(2n-1),(d+1-p)/d]$ 中的唯一根。记
$$
 z=db-p,\quad h=db+p,\quad t_*=p/h,\quad
 \rho=\frac{z}{2pD-(2p-1)z},\quad H=2b-1-b/n.
$$
有 $0<z\le D,\ 0<t_*<1/2,\ \rho>0,\ H>0,\ dt_*<n$。标准见证有一个原点锚与 $d$ 个尾标签，尾目标各为 $t_*$，锚目标为 $n-dt_*$，尾部 Gram 矩阵为 $I+\rho\mathbf1\mathbf1^\mathsf T$。

**结论。** 若 $b$ 至少达到左邻分支 $b_{d,p-1}$，其中 $p=2$ 时左邻取标量值，则在 $t_*\mathbf1$ 的一个开邻域内，每个固定的异质目标都有下文 (2) 给出的锐系数，最优 Gram 矩阵在正比例意义下唯一。式 (3) 给出目标误差的精确二次亏损，式 (11) 控制几何形状的线性偏差。此部分无须全表上界。第 5 节另证，若任一满维极值单纯形的最近计数包含两层的全部子集，它就是相应的标准见证。含有这种同均值极值单纯形的极值分布不能再增加不同支持点。结论包括并列分支，未证明所有极值分布必满足上述局部条件或接触条件。

## 1. 两个非负平方项给出精确亏损

取任意尾目标向量 $t$ 满足
$$
 0<t_i<1/2,\quad a=\sum_i t_i<n,\quad L=2a-2p+1>0,
 \qquad s=a/d .
$$
记 $Q(t)=\operatorname{diag}t-tt^\mathsf T/n\succ0$。令
$$
 D_i=\frac L{1-2t_i},\qquad
 G(t)=\operatorname{diag}(D_i)+\mathbf1\mathbf1^\mathsf T,\qquad
 V(t)=\operatorname{tr}(G(t)Q(t)).
$$
对任意尾计数 $u_i\in\mathbb Z_{\ge0},\ q=\sum u_i\le n$，锚补足预算。用 $D_i(1-2t_i)=L$ 展开可得
$$
 (u-t)^\mathsf T G(t)(u-t)
 =N(t)+\sum_i D_i u_i(u_i-1)+(q-k)(q-p),\qquad
 N(t)=a^2-kp+\sum_iD_i t_i^2.                                    \tag{1}
$$
后二项均非负，故最近计数恰为所有 $k$ 元和 $p$ 元子集的指示向量。定义计数尺度的比值
$$
 \beta(t)=\frac{N(t)}{V(t)},\qquad
 V(t)=a(1-a/n)+\sum_i D_i t_i(1-t_i/n).                            \tag{2}
$$
下式在上面整个目标域内成立，不预设 $G(t)$ 对固定目标最优。
$$
 \boxed{\quad
 (b-\beta(t))V(t)=
 \frac{k h^2(s-t_*)^2}{p(1-2s)}
 +\frac{LH}{(1-2s)^2}\sum_i\frac{(t_i-s)^2}{1-2t_i}.
 \quad}                                                          \tag{3}
$$

证明如下。写 $c=1+b/n,\ \phi(v)=(cv^2-bv)/(1-2v)$。逐项相减有
$$
 N(t)-bV(t)=ca^2-ba-kp+L\sum_i\phi(t_i),\quad
 \phi(s)+\phi'(s)(v-s)-\phi(v)=
 \frac{H(v-s)^2}{(1-2v)(1-2s)^2}.
$$
对 $v=t_i$ 求和消去一次项。若所有目标等于 $s$，把第一式乘 $1-2s$ 得
$$
 d[cD-2b(d-1)]s^2+2kh s-kp=-\frac{k}{p}(hs-p)^2 .
$$
二次项等式等价于 $F_p(b)=0$，证得 (3)。特别地，$\beta(t)\le b$，取等当且仅当 $t=t_*\mathbf1$。此时 $D_i=1/\rho$，所以 $G(t)$ 与标准见证成比例。

## 2. 两层上的正概率

设 $b\ge b_{d,p-1}$。当 $p\ge3$ 时，$b\le(d+1-p)/d$ 位于左邻分支的递增区间，因此 $F_{p-1}(b)\ge0$。代入 $F_p(b)=0$ 得
$$
 (p-1)^2(D+2)z^2\ge p(p-2)D(z+1)^2
 \quad\Longrightarrow\quad
 [D+2(p-1)^2]z>2p(p-2)D .                                         \tag{4}
$$
末式在 $p=2$ 也成立。即使两分支并列，$p\ge3$ 时展开右边的常数 $p(p-2)D$ 仍为正，故末式严格。

在标准目标上，只用大小 $k,p$ 两层，给定层后在该层均匀选择。令层大小的均值为
$$
 \overline q=
 dt_*\,\frac{b-(1+b/n)t_*}{1-2t_*}
 =\frac{p[pD+(d-p)z]}{hD}.
$$
第二个等号由 $F_p(b)=0$。两层概率为
$$
 w_k=p-\overline q=\frac{p[pD-(p-1)z]}{hD}>0,\qquad
 w_p=\overline q-k=\frac{[D+p(p-1)]z-p(p-2)D}{hD}>0 .             \tag{5}
$$
第一项用 $z\le D$，第二项用 (4)。记随机指示向量为 $Y$，此处 $t=t_*\mathbf1$。由 $\mathbb E Y_i=\overline q/d$ 可知 $M=\mathbb E[(Y-t)(Y-t)^\mathsf T]$ 与 $bQ(t)$ 对角元相同。由 (1)–(3)，两矩阵之差与 $G(t)$ 配对的迹为零。因差矩阵的非对角元全相同而 $G(t)$ 的非对角元为一，得 $M=bQ(t)$。

## 3. 在整个邻域内显式构造最优矩阵律

仍取第 1 节的目标域。若要求 $M=\beta(t)Q(t)$，则指示变量所需的原始矩为
$$
 m_i=\frac{t_i[\beta(t)-(1+\beta(t)/n)t_i]}{1-2t_i},\qquad
 U_{ij}=t_i m_j+t_j m_i-(1+\beta(t)/n)t_i t_j\quad (i\ne j).       \tag{6}
$$
暂把这些数当作代入多项式的形式矩，规定 $\mathbb E Y_i=\mathbb E Y_i^2=m_i,\ \mathbb E Y_iY_j=U_{ij}$。把 (1) 取形式期望，左边为 $\beta(t)V(t)=N(t)$，故
$$
 2\sum_{i<j}U_{ij}-2k\sum_i m_i+kp=0 .                             \tag{7}
$$
设 $w_p=\sum_i m_i-k,\ w_k=1-w_p$。定义第 $p,k$ 层对标签 $i$ 的概率贡献
$$
 m_{pi}=\sum_{j\ne i}U_{ij}-(k-1)m_i,\qquad
 m_{ki}=m_i-m_{pi},\qquad
 \delta_{qi}=m_{qi}-qw_q/d\quad(q=k,p).
$$
由 (7)，$\sum_i\delta_{qi}=0$。设
$$
 U^{(q)}_{ij}=\frac{q(q-1)w_q}{d(d-1)}
       +\frac{q-1}{d-2}(\delta_{qi}+\delta_{qj}),\qquad
 R_{ij}=U_{ij}-U^{(k)}_{ij}-U^{(p)}_{ij}\quad(i\ne j),\qquad R_{ii}=0 .
$$
因 $\sum_{j\ne i}U^{(q)}_{ij}=(q-1)m_{qi}$，每行 $R$ 的和为零。令
$$
 c_q=\frac{d(d-1)}{q(d-q)},\qquad
 c'=\frac{d(d-1)(d-2)(d-3)}{p(p-1)(d-p)(d-p-1)}.
$$
对每个 $|A|=q\in\{k,p\}$ 定义
$$
 \mathbb P(Y=\mathbf1_A)=
 \binom d q^{-1}\left(w_q+c_q\sum_{i\in A}\delta_{qi}
       +\mathbf1_{q=p}\,c'\sum_{\{i,j\}\subset A} R_{ij}\right).    \tag{8}
$$
最后一项按无序异点对求和。该公式的充分正性条件可以逐层直接检查
$$
 \omega_q:=w_q-c_q q\max_i|\delta_{qi}|
      -\mathbf1_{q=p}\,c'\binom p2\max_{i<j}|R_{ij}|>0
 \qquad(q=k,p).                                                   \tag{9}
$$

为核对 (8)，令 $P_j=(q)_j/(d)_j$ 表示固定 $j$ 个不同标签都在均匀 $q$ 元子集中的概率，$(q)_j$ 为下降阶乘。一次修正对总质量贡献为零，对单点和点对的贡献分别为
$$
 c_q(P_1-P_2)\delta_{qi}=\delta_{qi},\qquad
 c_q(P_2-P_3)(\delta_{qi}+\delta_{qj})=
 \frac{q-1}{d-2}(\delta_{qi}+\delta_{qj}).
$$
二次修正只在 $q=p$ 使用。由 $R$ 的行和为零，它对总质量和单点均无贡献。固定异点对 $i,j$，无序边与该对交于两点、一点、零点时，对应的 $R$ 和分别为 $R_{ij},-2R_{ij},R_{ij}$。故二次修正对该点对贡献为 $c'(P_2-2P_3+P_4)R_{ij}=R_{ij}$。这就验证了 (6)。

标准目标处 (6) 由第 2 节的逐层均匀律实现，因此 $\delta_{qi}=R_{ij}=0$，(9) 由 (5) 严格成立。所有量连续，故 (9) 至少覆盖标准目标的一个开邻域。凡是 (9) 成立的目标，(8) 都给出全支持的两层概率律。对任何非零 Gram 矩阵 $G\succeq0$，用该律取平均得
$$
 \beta_G(t):=\min_{u\ge0,\ u\ \mathrm{integer},\ \sum u_i\le n}
 \frac{(u-t)^\mathsf T G(u-t)}{\operatorname{tr}(GQ(t))}
 \le\beta(t).                                                     \tag{10}
$$
由 (1) 右端可达，故 (2) 就是这一区域内逐个目标的精确最优值。原误差比须再除以 $n$。

## 4. 接近最优时的几何偏差

设 (9) 成立，记 $V_G=\operatorname{tr}(GQ(t))>0$。定义
$$
 \tau=\frac{\min\{\omega_k k(d-k)(d-k-1),\
                    \omega_p p(p-1)(d-p)\}}{d(d-1)(d-2)},\quad
 e=\frac{V_G[\beta(t)-\beta_G(t)]}{\tau},
$$
$$
 C_t=\max\left\{2,\ \max_i
 \frac{1+4\sum_{j\ne i}|k/(d-1)-t_j|}{1-2t_i}\right\},
 \qquad \alpha=\frac{\operatorname{tr}G}{\operatorname{tr}G(t)}>0.
$$
用 $\|\cdot\|_{\max}$ 表示逐项绝对值的最大值。则
$$
 \boxed{\quad
 \|G-\alpha G(t)\|_{\max}
 \le C_t e\left(1+\frac{d\|G(t)\|_{\max}}{\operatorname{tr}G(t)}\right).
 \quad}                                                           \tag{11}
$$
所以 (10) 取等当且仅当 $G$ 是 $G(t)$ 的正倍数。若 $\beta_G(t)\ge b-\eta$，则 (3) 的右端不超过 $\eta V(t)$，且 $e\le\eta V_G/\tau$。这分别控制目标偏离与在该目标下的几何偏离。

证明中必须区分 (8) 与均匀抽样。对每个两层原子令
$$
 f(A)=(\mathbf1_A-t)^\mathsf T G(\mathbf1_A-t)-\beta_G(t)V_G\ge0.
$$
在 (8) 下它的期望为 $\tau e$。对任一层的任一事件 $E$，若该层**均匀**概率乘 $\omega_q$ 至少为 $\tau$，则由 (8)、(9) 逐项下界，均匀条件平均满足 $0\le\mathbb E_{\rm unif}[f\mid E]\le e$。

固定不同的 $i,j,\ell$，在低层均匀选满足 $i,\ell\notin A,\ j\in A$ 的 $A$，令高层集合为 $A\cup\{i\}$。这正是高层在含 $i,j$ 而不含 $\ell$ 时的均匀条件分布。两事件的均匀概率乘对应 $\omega_q$ 正是 $\tau$ 定义中取最小值的两数。故下式的均匀条件平均绝对值不超过 $e$，
$$
 f(A\cup\{i\})-f(A)=G_{ii}-2(Gt)_i+2\sum_{j\in A}G_{ij}.            \tag{12}
$$
交换 $j,\ell$ 重算，两次平均之差为 $2(G_{ij}-G_{i\ell})$，所以 $|G_{ij}-G_{i\ell}|\le e$。由对称性，任意两个非对角元通过至多两次同行比较相连。记 $\gamma$ 为全部非对角元的平均，则 $|G_{ij}-\gamma|\le2e$ 对所有 $i\ne j$ 成立。

只保留低层 $i\notin A$、高层 $i\in A$ 的条件，事件概率更大。再次平均 (12) 得
$$
 \left|(1-2t_i)G_{ii}+2\sum_{j\ne i}(k/(d-1)-t_j)G_{ij}\right|\le e.
$$
将非对角元替换为 $\gamma$，用 $2(k-a+t_i)=-(1-2t_i+L)$，可得 $\|G-\gamma G(t)\|_{\max}\le C_t e$。取迹给出 $|\alpha-\gamma|\le dC_t e/\operatorname{tr}G(t)$，即证 (11)。这一推导只消耗至多三个指定标签的抽取概率，无须用最小单个原子概率作分母。

## 5. 已知完整的两层接触时，目标和几何都被确定

反过来，设任意满维极值单纯形有一个锚，使所有大小 $k,p$ 的尾标签子集都是最近计数，余数都给锚。这里不预设各尾目标小于 $1/2$，也不预设该分支胜出。仍要求 $d\ge2p,\ n\ge p\ge2$。

此时 (12) 对每个 $|A|=k,\ i\notin A$ 都为零。固定 $i$，比较相差一个标签的两集合可知这一行的非对角元相同。对称性令全体非对角元同为 $\gamma$。置 $G=\operatorname{diag}(D'_i)+\gamma\mathbf1\mathbf1^\mathsf T$，增量式化为
$$
 D'_i(1-2t_i)=\gamma L .
$$
因此任意计数的误差减去两层的公共值为
$$
 \sum_i D'_i u_i(u_i-1)+\gamma(q-k)(q-p).                         \tag{13}
$$
比较 $k-1$ 个不同尾标签得 $\gamma\ge0$。在 $p$ 层把另一个标签换成第 $i$ 个标签的第二次选择，得 $D'_i\ge0$。由 $G\succ0$，至多一个 $D'_i$ 为零，否则两个零坐标的差向量在 $G$ 下长度为零。

若 $\gamma=0$，则各 $t_i=1/2$，直接得到计数比 $n/(2n-1)<b$，与标准见证的下界矛盾。若 $L=0$，至少 $d-1$ 个 $t_i=1/2$，由其余目标严格正得 $a>(d-1)/2\ge p-1/2$，矛盾。若 $L<0$，则全部 $t_i>1/2$，也矛盾。于是 $\gamma,L>0$，所有 $t_i<1/2$，且 $G=\gamma G(t)$。

由 (3)，该极值单纯形达到的计数比不超过 $b$。而标准见证达到 $b$，所以必须 $t_i=t_*$ 且该分支胜出。这一判据不需要先假定完整两层以外的计数不是最近计数。也没有从某份概率律支撑在两层上推断每个子集都最近。

## 6. 标准见证不能嵌入更大的极值支持

先证一个组合不等式。设 $1\le j,\ d\ge2j+1$，向量 $y\in\mathbb R^d$ 的所有 $j$ 元子集和 $y(A)$ 都非负。则
$$
 \sum_i y_i^2\le\left(\sum_i y_i\right)^2,                          \tag{14}
$$
取等仅当 $y$ 是零向量或某个标准基向量的正倍数。事实上，对所有不交的有序 $j$ 元子集对 $A,B$ 求和 $y(A)y(B)$，得到 $\sum_{i\ne\ell}y_i y_\ell$ 乘一个正整数，故 (14) 成立。若所有子集和都为零，则通过单点交换得 $y=0$。否则取一个正和集合，等号要求其补集的所有 $j$ 元子集和为零。补集至少有 $j+1$ 个坐标，故其上全为零。以这些零坐标补足任一单点即知 $y_i\ge0$，再由等号知至多一个非零。

现在取一个极值分布，假定在它的固定均值概率多面体中有一个标准见证作为顶点。由[共球性质](REVIEW_SUPPORT_ZH.md)第 5 节的固定均值论证，任意同均值分布的方差均相同，均为极值分布，且全部支持共球。这部分只需极值性和正方差。故标准见证是取胜分支，原支持添加的选择不能比该见证的两层更近。

把标准见证的锚置于原点，以其余 $d$ 个顶点为基，缩放到 Gram 矩阵 $I+\rho\mathbf1\mathbf1^\mathsf T$。令任意一个原支持点的尾坐标为 $y$，记 $v=\sum_i y_i$。通过锚和各基向量的球面方程为
$$
 \sum_i y_i^2+\rho v^2=(1+\rho)v .                                \tag{15}
$$
选取该点一次，另选 $A$ 内的不同尾标签各一次，其余预算给锚。把误差与两层公共值比较，依据 (15) 和 $2t_*(1+d\rho)=1+(2p-1)\rho$，差为
$$
 \begin{cases}
 2y(A),& |A|=p-1,\\
 2[y(A)-\rho(v-1)],& |A|=p-2 .
 \end{cases}                                                      \tag{16}
$$
两行分别在原低层上替换一个锚和替换一个尾标签，都须非负。第一行与 (14)、(15) 给 $v=0$ 或 $v\ge1$。若 $v=0$，则 $y=0$。若 $v=1$，(14) 取等，故 $y$ 为标准基向量。

剩下 $v>1$。当 $p=2$ 时第二行取空集即矛盾。当 $p\ge3$，设 $j=p-2,\ J=\rho(v-1)>0$。由第二行，所有 $j$ 元子集和至少为 $J$，平均得 $dJ/j\le v$。将 (14) 用于 $y-(J/j)\mathbf1$，得到
$$
 \sum_i y_i^2\le v^2-2(d-1)vJ/j+d(d-1)J^2/j^2
 \le v^2-(d-1)vJ/j .
$$
由 (4) 与 $\rho$ 的定义，
$$
 \frac{(d-1)\rho}{p-2}>1+\rho .
$$
所以最后的上界严格小于 $v^2-(1+\rho)v(v-1)$，与 (15) 矛盾。故原支持的每个点都与标准见证的一个顶点重合。合并重合点后，由仿射无关性，概率也唯一。

## 7. 九维预算四的适用边界

对于 $(d,n)=(9,4)$，$p=3,4$ 并列，$b=2/3$。两处分离的标准尾目标分别为 $1/3$ 与 $2/5$，其 $\rho$ 分别为 $1/3$ 与 $1$。两层律 (5) 在 $p=3$ 时为 $(1/2,1/2)$，在 $p=4$ 时为 $(2/5,3/5)$。这两组目标分别由 (10)、(11) 给出唯一的最优几何，第 6 节排除了增加不同支持点。

[主稿](FULL_TABLE_ZH.md)第 5 节的中央盒中，尾块余量为 $(3/2)hh^\mathsf T$，$h_i=t_i-1/3$。满维正定的 $G$ 使余量的迹配对为 $(3/2)h^\mathsf T G h$，故取等必须全部 $t_i=1/3$。外盒的精确矩等式本身只给上界。除前述标准目标及已具备完整接触条件的情形外，本页没有对整个外盒作等号分类。第 10 节投影应用的条件与严格性见[投影推论](REVIEW_SUPPORT_ZH.md)第 1–4 节。

## 8. 复核

[有理检查程序](review_rigidity_check.py)调用[整数多项式类](review_kkt_check.py)逐项展开 11 个恒等式。另取 7 组分支参数，各检查标准目标和一个不等尾扰动，共 14 组。$(4,2),(6,3),(9,4)$ 合计枚举 792 个双层原子及 3226 个合法计数，直接验证误差矩、最小值与 (11) 的一组正定扰动。$(40,14)$ 的两个并列分支只检查矩公式、行和及 (9) 的正性，不枚举子集。见复核记录。一般性结论由本文解析推导给出。

~~~text
python -B review_rigidity_check.py
~~~
