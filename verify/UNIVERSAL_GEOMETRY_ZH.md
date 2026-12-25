# 负秩一协方差的尖锐小系数判据

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)  
> 请先读[依赖表](universal_geom_proof_guide_ZH.md)和第 42 节，再查具体引理。

本页是整表研究中的独立工作证明。它从[固定总矩切片](TOTAL_SLICE_ZH.md)出发，利用边界函数在极端点处的平方根增量，得到一个对任意二元边际、任意系数符号都有效的联合实现判据。证明不依赖此前的[常数 $13/22$](RANK_RESERVE_ZH.md)及其区间计算。用在整表上仍要解决有限预算的总和约束和另一项负相关。

**逐格证书的阅读顺序。** [证明依赖与复算索引](universal_geom_proof_guide_ZH.md)按清单列出每类格子所需的引理和检查。第 1 至 14 节给出协方差实现工具，第 15 至 24 节将真实极值的必要条件与固定总量的充分条件配合使用，第 25 至 41 节处理剩余的整数层构造和权重分配。第 42 节给出[统一重放程序](universal_geom_replay.py)和[记录核对程序](universal_geom_replay_audit.py)。本分支的原始登记汇总有 27 份清单、2,260 个互异 $(d,n)$，只统计本页方法覆盖的格。跨方法合并时仍须按 $(d,n)$ 去重。

| 逐格方法 | 清单数 | 互异格 | 主要依据 |
|---|---:|---:|---|
| cells、center_cells、frontier | 4 | 1,049 | 有限预算核心及水位、交换条件 |
| minimum | 1 | 1,115 | 最小目标的水位检验 |
| four | 3 | 63 | 第 25 节 |
| rotate 系列 | 19 | 33 | 第 26 至 41 节，按清单中的方法逐格选用 |

最后四个正单纯形格的证明分别见第 38.4 节 $(89,23)$、第 40.1 节 $(110,27),(74,20)$、第 41.3 节 $(94,24)$。只有 $(94,24)$ 的程序允许选择第 41 节的两个附加参数行。

## 1. 判据

给定 $0<p_i<1$ 和任意有符号实数 $c_i$，令
$$
 D_i=p_i(1-p_i)+c_i^2,\qquad
 r=\max_i |c_i|/D_i,\qquad R=\sum_i c_i^2/D_i .
$$
假设 $|c_i|\le\min(p_i,1-p_i)$。若
$$
 \boxed{\qquad R\le f(r):=\frac{1+\sqrt{1-r^2}}2 ,\qquad}       \tag{1}
$$
则存在同一个二元向量 $B$ 满足
$$
 \mathbb E B_i=p_i,\qquad \operatorname{Cov}(B_i,B_j)=-c_i c_j
 \quad(i\ne j).
$$
因为 $D_i-|c_i|=(p_i-|c_i|)(1-p_i-|c_i|)$，故 $r\le1$。当 $r>0$ 时，所需的 $1-R$ 是
$$
 1-f(r)=\frac{r^2}{2(1+\sqrt{1-r^2})}
       =\frac{r^2}4+O(r^4)\le\frac{r^2}2 .
$$
所以统一常数可以从 $13/22$ 降到 $1/2$，小系数时有更大的改进。第 4 节给出两种常数的尖锐性。本定理不限制 $B$ 的总计数。

当 $R\ge1/2$ 时，式 (1) 也可以写成 $4R(1-R)\ge r^2$，不需要对平方根作舍入。若 $R\le1/2$ 则 (1) 自动成立。

## 2. 带坐标权重的切片

先固定正数 $h_i\le1$，固定 $a_*\ge1$。考虑所有
$$
 A\ge a_*,\quad 0\le u_i\le h_i,\quad
 v_i=\frac{A-\sqrt{A^2-4u_i(h_i-u_i)}}2,\qquad
 S=\sum_i v_i=\frac{A+\sqrt{A^2-a_*^2}}2 .                     \tag{2}
$$
还可固定任意可行的 $\sum_i u_i$。记 $W_{ij}=u_i u_j-v_i v_j$，只取 $i\ne j$。

**切片引理。** 记 $z_i=v_i/S$。所有 $(u_i,W_{ij},z_i)$ 都在 $A=a_*$ 的这些向量的凸包中。由于 $h_i$ 固定，可以把各坐标 $u_i$ 除以 $h_i$，各异项 $W_{ij}$ 除以 $h_i h_j$ 后使用同一结论。保留 $z_i$ 是为了第 5 节的跨组乘积。

该引理是[固定总矩切片](TOTAL_SLICE_ZH.md)第 2 至 4 节的带权推广。为核对不同上端点和新的停点，下文保留证明。

设 $G=-a_*^2/4$，则 $S(S-A)=G$。参数域紧，因为 $0\le v_i\le h_i/2$，从而 $A\le 2S\le\sum h_i$。在 $A>a_*$ 处，冻结 $u_i=0$ 或 $h_i$ 的坐标。冻结时 $v_i=0$，与任一活动坐标的异项都是后者 $u_j$ 的线性函数。以下向量矩阵只在活动坐标上计算。每个 $v_i<A/2$ 且 $S>A/2$，故至少有两个活动坐标。

令 $r_0=S^2,\ z_i=v_i/S,\ f_i=z_i(1-z_i)$，以及 $C(z)=\operatorname{diag}z-zz^\mathsf T$。有
$$
 \sum z_i=1,\qquad u_i(h_i-u_i)=r_0 f_i-Gz_i,\qquad
 \widetilde W=uu^\mathsf T+r_0 C(z)-G\operatorname{diag}z .      \tag{3}
$$
这里 $\widetilde W_{ii}=h_i u_i$，异项正是 $W_{ij}$。取
$$
 T_i=r_0(1-2z_i)-G=S(A-2v_i)>0,\quad
 d_i=(h_i-2u_i)/(A-2v_i),\quad
 \zeta_i=r_0 f_i/T_i,\quad H=\sum\zeta_i,\quad y_i=\zeta_i/H .
$$
由 (3) 解 $z,r_0$ 的雅可比可逆，因所有 $T_i>0$ 且 $\sum f_i/T_i>0$。沿任一零和方向 $q$ 取 $u'=q$ 得
$$
 r_0'=S\,d^\mathsf Tq/H,\qquad S z'=Bq,\qquad
 B=(I-y\mathbf1^\mathsf T)\operatorname{diag}(d_i).
$$
$A>\max h_i$ 保证 $|d_i|<1$。前因子在内积 $\sum q_i q'_i/y_i$ 下为正交投影，所以 $B$ 严格压缩。

对任意概率向量 $w$，置
$$
 N(w)=\sum_i w_i(e_i-z)(e_i-z)^\mathsf T,\quad
 M(w)=\sum_{k\ge0}B^k N(w)(B^\mathsf T)^k,\qquad
 g(w)=B M(w)d/H .
$$
这些量线性依赖 $w$。有 $\sum g_i=0$，且存在严格正的 $w$ 使 $w+g(w)=z$。为证这一点，取 $w=e_j$，记 $x_k=B^k(e_j-z)$，$a_k=d^\mathsf T x_k$。关系 $x_{k+1,i}=d_i x_{k,i}-y_i a_k$ 给出
$$
 2\zeta_i g_i(e_j)=(\mathbf1_{i=j}-z_i)^2
 -(1-d_i^2)M(e_j)_{ii}-y_i^2 d^\mathsf T M(e_j)d .
$$
若 $i\ne j$，则 $M(e_j)_{ii}\ge z_i^2>0$。于是
$$
 g_i(e_j)<z_i^2/(2\zeta_i)=z_i\frac{A/S-2z_i}{2(1-z_i)}
 \le z_i .
$$
以 $z-e_j-g(e_j)$ 为第 $j$ 列的矩阵，列和为零，非对角严格正。乘一个充分小正数再加单位矩阵，得到严格正的列随机矩阵。其平稳概率向量即为所求 $w$。

取此 $w$，写 $M(w)=\sum q_\ell q_\ell^\mathsf T$，每个 $q_\ell$ 零和。用 $\mathcal D$ 表示沿所有 $q_\ell$ 的二阶导数之和的一半。记 $z_*=\mathcal D z,\ c_*=\mathcal D r_0$，$C'_z(x)=\operatorname{diag}x-zx^\mathsf T-xz^\mathsf T$。由 (3) 及 $M-BMB^\mathsf T=N(w)$ 得
$$
 \mathcal D\widetilde W
 =N(w)+c_* C(z)+C'_z(g(w))+r_0 C'_z(z_*)-G\operatorname{diag}z_*
 =(1+c_*)C(z)+r_0 C'_z(z_*)-G\operatorname{diag}z_* .
$$
第二步用了 $\sum g_i=0$ 及 $w+g(w)=z$。对角元因 $h_i u_i$ 为线性函数而全为零，故 $T_i z_{*,i}=-(1+c_*)f_i$。求和使用 $\sum z_{*,i}=0$ 即得 $c_*=-1,\ z_*=0$。因此 $\mathcal D \widetilde W=0$，并且 $\mathcal D r_0=-1$。

任意线性泛函 $L(u,W,z)$ 加上 $\epsilon r_0$ 后，在 $A>a_*$ 处不能达到极小值，因为 $\mathcal D(L+\epsilon r_0)=-\epsilon<0$。冻结坐标的行列亦为线性，且冻结的 $z_i=0$，不影响结论。令 $\epsilon\downarrow0$ 并用有限维分离，得切片引理。此处允许 $a_*=1$，因为严格压缩只在 $A>a_*$ 处使用。

## 3. 由边界的平方根增量排除负极小值

将 $c_i<0$ 的坐标先取补，最后再翻回。只需处理所有 $c_i\ge0$。允许常量坐标 $p_i=0,1$，这时 $c_i=0$，相应两个比值规定为零。如此延拓的 $R$ 连续，因为 $c_i^2/D_i\le c_i$。每个 $c_i/D_i$ 在 $D_i=0$ 处下半连续，所以 $r$ 下半连续，$f(r)$ 上半连续。满足 (1) 且 $0\le c_i\le\min(p_i,1-p_i)$ 的参数域紧。

反设定理失败，取最少的坐标数。单坐标总可实现。由二元原子的有限维凸分离，存在二次式
$$
 F(B)=b_0+\ell^\mathsf T B+B^\mathsf T Q B,
 \qquad Q=Q^\mathsf T,\quad Q_{ii}=0,
$$
在所有二元点非负，却使
$$
 L(p,c)=b_0+\ell^\mathsf T p+p^\mathsf TQp-c^\mathsf TQc
$$
在上述紧域的极小值严格为负。这里已把平方项移入一次项。以下只考察负极小点。

**每个坐标都能严格影响目标。** 去掉任意坐标，剩下的 $R,r$ 都不增加。由最小维数，余下的律可实现。故若 $c_i=0$，独立补回该坐标即得 $L\ge0$，矛盾。因此全部 $c_i>0$，且 $p_i\in(0,1)$。单独把 $c_i$ 置零使 $L$ 增加 $2c_i(Qc)_i$，结果非负，故
$$
                          (Qc)_i>0\quad\text{对每个 }i .         \tag{4}
$$

称 $c_i=\min(p_i,1-p_i)$ 的坐标为饱和，其余为自由。若有自由坐标且 (1) 不是等号，由连续性可略增该坐标的 $c_i$，借 (4) 严格减小 $L$。因此任何含自由坐标的负极小点满足 $R=f(r)$。

**可选一个有饱和坐标的负极小点。** 若 $r=1$ 已经如此。否则在切片引理中取
$$
 a_*=1,\quad A=1/r,\quad h_i=A c_i/D_i,\quad
 u_i=h_i p_i,\quad v_i=h_i c_i .
$$
有 $0<h_i\le1$ 且至少一个 $h_i=1$。因为 $v_i(A-v_i)=u_i(h_i-u_i)$，$v_i/A=c_i^2/D_i\le1/2$，它是较小根。又 $S=AR=(A+\sqrt{A^2-1})/2$，故满足 (2)。按引理，当前点的均值和异项矩是若干 $A=1$ 端点的凸组合。

端点上设 $p'_i=u_i/h_i,\ c'_i=v_i/h_i$。则 $c'_i(1/h_i-c'_i)=p'_i(1-p'_i)$，取较小根，因而 $0\le c'_i\le\min(p'_i,1-p'_i)$。在非常量坐标有 $c'_i/D'_i=h_i$，总和 $R'=\sum v_i=1/2$，故端点都在紧域。由于 $L$ 对均值和异项矩线性加常数，所有正权端点仍达到负极小值。上面的最小维数论证使这些端点没有常量坐标。因此至少一个 $h_i=1$ 确实给出饱和坐标。换成其中任一端点。

**饱和与自由不能共存。** 现在 $r=1$，如果还有自由坐标，则 $R=1/2$。饱和坐标不会有 $p_i=1/2$，因为单独这一项就耗尽 $R$，而其余各项都严格正。固定每个 $p_i$。在每个饱和坐标上有
$$
 \frac{\partial(c_i/D_i)}{\partial c_i}
 = \frac{p_i(1-p_i)-c_i^2}{D_i^2}>0 .
$$
同时把所有饱和 $c_i$ 减去 $\epsilon$，再把某个自由 $c_j$ 增加 $\epsilon^{3/4}$。对充分小的正 $\epsilon$，各坐标仍满足取值约束。未饱和处的原比值严格小于 1，饱和坐标有限，故有常数 $\delta>0$ 使
$$
 r_{\rm new}\le1-\delta\epsilon,\quad
 R_{\rm new}=1/2+O(\epsilon^{3/4}),\quad
 f(r_{\rm new})\ge1/2+\sqrt{\delta\epsilon}/2 .
$$
于是新点仍在紧域。另一方面
$$
 L_{\rm new}-L=-2(Qc)_j\epsilon^{3/4}+O(\epsilon)<0,
$$
与极小性矛盾。这一步必须在含有整段 $R\le f(r)$ 的域中取极小值。仅在 $R\le1/2$ 处取极小值无法利用该增量。

**全饱和情形可直接抽样。** 令 $I$ 为 $p_i=c_i$ 的坐标，$J$ 为 $1-p_i=c_i$ 的其余坐标。记 $t=\sum_I c_i,\ s=\sum_J c_i$，有 $t+s=R\le1/2$。先抽两个指示 $U,V$，其四格概率依次为
$$
 \Pr(11)=2ts,\quad \Pr(10)=t(1-2s),\quad
 \Pr(01)=s(1-2t),\quad \Pr(00)=1-t-s+2ts .
$$
若 $U=1$，在 $I$ 内按 $c_i/t$ 选一个置 1，其余置 0。若 $U=0$ 则该组全零。按 $V$ 同样在 $J$ 内选择置零者，其余置 1。两组在给定 $U,V$ 后独立，零概率分支略去。同组的稀有事件互斥，跨组的稀有事件共现概率为 $2c_i c_j$，所以原变量的所有异项协方差都是 $-c_i c_j$。这也与 $L<0$ 矛盾。定理得证。

## 4. 尖锐性与整表边界

**小系数首项不能低于 $1/4$。** 对奇数 $m\ge3$ 取 $p_i=1/2,\ c_i=1/(2\sqrt m)$。此时 $R=m/(m+1)$，$r^2=4m/(m+1)^2$，恰有 $R=f(r)$，且 $\operatorname{Var}\sum B_i=1/4$，已达到整数下界。给 $\sum B_i=(m\pm1)/2$ 各半概率、条件均匀抽取即可实现。将每个 $c_i$ 略增会破坏整数下界。令 $m$ 沿奇数趋于无穷即得首项的尖锐性。

**统一常数不能低于 $1/2$。** 取三个饱和坐标，$p_1=p_2=t/2,\ p_3=1-s$，其中 $t>1/2$，$s>0$ 足够小。则 $r=1,\ R=t+s$。前两事件互斥，却有 $\mathbb E[(B_1+B_2)(1-B_3)]=2ts>s$，不可能。取 $t+s$ 充分接近 $1/2$ 即得。这证明了形如 $R+c r^2\le1$ 的充分判据中最优统一常数恰为 $c=1/2$。

在形式极限 $1/n=0$ 的单锚点低标签问题中，$p_i=t_i-h_i,\ c_i=h_i,\ D_i=b t_i$，其中 $h_i=t_i g_i$。故 (1) 变为
$$
 \sum_i t_i g_i^2/b\le
 \frac{1+\sqrt{1-\max_i(g_i/b)^2}}2 .
$$
该式保留了全部坐标的加权平方和，但右侧仍使用最大比值。若有很小的例外标签，该比值可能大于其余坐标的典型值。有限预算还须处理另一项负相关及总计数限制。本文没有由秩一结论推断整表已经闭合。

## 5. 固定总数与两组对比

本节中 $h_i$ 改指对比系数。设 $0<p_i<1$，$\sum_i p_i=k$ 是整数，$d=(D_i)$ 各分量严格正，$T=\sum_i D_i$，$\sum_i a_i=0$。给定目标协方差
$$
 V=\operatorname{diag}(d)-dd^\mathsf T/T-aa^\mathsf T,\qquad
 V_{ii}=p_i(1-p_i),\qquad h_i=a_i/D_i .
$$
若另有 $p_i=0,1$ 且 $a_i=D_i=0$，则先删去，最后补回。

**两组定理。** 假设 $h_i$ 在两非空组 $I,J$ 上分别恒为 $h_I,h_J$。写
$$
 T_g=\sum_{i\in g}D_i,\qquad \tau_g=1/T+h_g^2,\qquad
 v=\mathbf1_I^\mathsf T V\mathbf1_I .
$$
若
$$
 v\ge1/4,\qquad T_g\ge 2v,\qquad D_i\tau_g\le1/2\quad(i\in g,\ g=I,J),             \tag{5}
$$
则存在同一个二元向量 $B$ 满足 $\sum B_i=k$、$\mathbb E B=p$ 及 $\operatorname{Cov}(B)=V$。

事实上 $V\mathbf1=0$，故 $v=T_g-\tau_g T_g^2$ 对两组均成立。记 $z_i=D_i/T_g$，对 $i\in I,j\in J$，
$$
 V_{ij}=-(1/T+h_I h_J)D_iD_j=-v z_i z_j.
$$
在每一组分别令 $A=1/\sqrt{\tau_g},\ c_i=D_i/A,\ S=\sum_{i\in g}c_i=T_g/A$。有
$$
 c_i(A-c_i)=p_i(1-p_i),\qquad c_i\le A/2,\qquad
 S(S-A)=-v,\qquad S/A=1-v/T_g\ge1/2 .
$$
因此 $A\ge a_*:=2\sqrt v\ge1$，且 $S$ 是较大根。组内异项原始矩为 $p_i p_j-c_i c_j$。以 $u_i=p_i,\ v_i=c_i$ 代入第 2 节，切片中的上端点权重全部取 1，固定该组 $\sum p_i$。将各组独立地按引理混合成 $A'=2\sqrt v,\ S'=\sqrt v$ 的端点。引理同时保留 $p_i$、组内异项原始矩及 $c_i/S=z_i$ 的期望。因两组的混合独立，跨组原始矩 $p_i p_j-v z_i z_j$ 的期望也被保留。

对任意一对端点，$c'_i=\sqrt v z'_i$，故跨组原始矩也等于 $p'_i p'_j-c'_i c'_j$。合并两组后满足
$$
 \sum p'_i=k,\qquad \sum c'_i=2\sqrt v=A',\qquad
 c'_i(A'-c'_i)=p'_i(1-p'_i),\qquad c'_i\le A'/2 .
$$
若 $k\ge2$，由[固定总数定理](FIXED_SIZE_ZH.md)的 $\gamma=1$ 情形得到所需的端点联合律。若 $k=1$，$c'_i\le p'_i$ 及 $\sum c'_i=A'\ge1$ 迫使 $c'_i=p'_i$，按 $p'$ 取一个即可。最后混合这些端点律。整个论证仅要求切片中的组均值和保持不变，最终二元向量的组计数仍可随机。

对比强度 $R=\sum D_i h_i^2$，$\delta=|h_I-h_J|$，$\sigma=T_I T_J/T$。由 $\sum D_i h_i=0$ 可得
$$
 R=\delta^2\sigma,\qquad v=\sigma(1-R).
$$
所以当 $1/2\le R<1$ 且 $4R(1-R)\ge\delta^2$ 时，自动有 $v\ge1/4$ 及 $T_g\ge\sigma\ge2v$。此时还需检查较小根条件 $D_i\tau_g\le1/2$。该条件由 $D_i\le1/2$ 推出，因为 $\tau_g=(T_g-v)/T_g^2\le1/(4v)\le1$。

仅就两组情形，$v\ge1/4$ 的统一门槛是尖锐的。取每组奇数个标签，组大小分别为 $m_I,m_J\ge3$，所有 $p_i=1/2$。指定 $0<v\le1/4$，取 $T_g=(m_g^2/4-v)/(m_g-1)$，令 $D_i=T_g/m_g$，再令 $R=1-v/\sigma,\ \delta=\sqrt{R/\sigma}$，用加权均值零确定两组 $h_g$。此时 $\sigma\ge1/2,\ R\ge1/2$，小根及组质量条件都满足。若 $v<1/4$，第一组计数的均值为半整数，方差不可能小于 $1/4$。若 $v=1/4$ 则定理适用。

## 6. 允许任意多个对比值的固定总数定理

保留第 5 节的 $p,d,T,a,h,V$，但允许 $h_i$ 取任意多个实值。令 $\mu,\nu>0$ 满足 $-\nu\le h_i\le\mu$，记
$$
 \delta=\mu+\nu,\qquad U=T\mu\nu,\qquad
 r=T\nu/\delta,\quad t=T\mu/\delta,\qquad
 v=\frac{U(1-U)}{\delta^2}.
$$
**定理。** 下列条件充分保证 $\sum B_i=k,\ \mathbb EB=p,\ \operatorname{Cov}B=V$ 有同一个二元联合律
$$
 \boxed{\quad v\ge1/4,\qquad r,t\ge 2v,\qquad D_i\le1/2\quad(\text{每个 }i).\quad}     \tag{6}
$$
这里 $U-\sum_i D_i h_i^2=\sum_i D_i(\mu-h_i)(h_i+\nu)\ge0$。若 $h$ 只取两个端点，$U$ 正是第 5 节的实际对比强度。若有中间值，本定理把每个标签同时分配给两个概率向量。只需检查两个端点给出的上界 $U$，会损失中间值带来的余量。

**如何选择端点。** 非零对比时不妨把 $a$ 整体翻号，使 $M=\max h_i\ge m=-\min h_i>0$。直接选
$$
        \mu=M,\qquad \nu=\max\left(m,\frac{M}{1+2TM^2}\right).
$$
此时 $r,t\ge 2v$ 自动成立。事实上令 $x=\nu/M\le1$，则 $r=Tx/(1+x)\le t$，
$$
 v=\frac{T x(1-TM^2 x)}{(1+x)^2},\qquad
 \frac{dv}{dx}=T\,\frac{1-(1+2TM^2)x}{(1+x)^3}.
$$
条件 $r\ge2v$ 等价于 $x\ge(1+2TM^2)^{-1}$。因此把较小端点从 $m$ 增至上述 $\nu$ 不会降低 $v$。特别地，若原端点已经满足 $4T M m(1-T M m)\ge(M+m)^2$，即使原端点有 $r<2v$，也可使用 (6)。若 $m\le M/(1+2TM^2)$，新的 $v=1/[4(1/T+M^2)]$，此时只须检查 $1/T+M^2\le1$ 和 $D_i\le1/2$。

若 $T\ge1$，一个更简明的充分条件是
$$
                  T^2\max_i h_i^2\le T-1,\qquad D_i\le1/2 .
$$
对非零对比取 $\mu=\nu=\max_i |h_i|$ 即得，因为 $v=T(1-U)/4$。若 $h=0$，可直接用[固定总数定理](FIXED_SIZE_ZH.md)。

### 6.1 两个可以重叠的概率向量

记 $C(z)=\operatorname{diag}z-zz^\mathsf T$，置
$$
 z_i=\frac{D_i(h_i+\nu)}{r\delta},\qquad
 w_i=\frac{D_i(\mu-h_i)}{t\delta}.
$$
它们各自非负、和为 1，且
$$
 d=r z+t w,\qquad a=\frac U\delta(z-w),\qquad
 V=r C(z)+t C(w)+v(z-w)(z-w)^\mathsf T.                         \tag{7}
$$
末式用 $rt/T=U/\delta^2$。这里 $z_i,w_i$ 可同时为正，通常没有相应的互斥分组。

### 6.2 只改变第一个概率向量

固定 $w,t,v$ 和 $\sum p_i=k$。考虑所有
$$
 r\ge 2v,\quad \sum z_i=1,\quad z_i\ge0,\quad
 D_i=r z_i+t w_i\le1/2,\quad 0\le p_i\le1,\qquad
 p_i(1-p_i)=V_{ii},
$$
其中 $V$ 按 (7) 定义。这是紧集，因为 $r+t=\sum D_i$ 至多为坐标数的一半。**该集合中的所有 $(p,pp^\mathsf T+V,z)$ 都在 $r=2v$ 端点的相应向量的凸包中。**

为证该主张，写 $R=r-v,\ S=t-v$。设 $R>v$，冻结所有 $z_i=0$ 处的 $p_i,z_i$。活动坐标至少两个，因为 $r>2v\ge1/2$。对任一活动坐标，
$$
 p_i(1-p_i)=R z_i(1-z_i)+S w_i(1-w_i)+v(z_i+w_i-2 z_i w_i)
           = D_i-R z_i^2-S w_i^2-2v z_iw_i .
$$
由 $r^2-R=(r-1/2)^2+v-1/4>0,\ t^2-S\ge0,\ rt\ge v$，右侧严格大于 $D_i(1-D_i)$。所以 $p_i\in(0,1),\ D_i<1/2$，不会触及这些边界。记
$$
 T_i=R(1-2z_i)+v(1-2w_i)=r-2Rz_i-2vw_i,\quad
 d_i'=\frac{\sqrt R(1-2p_i)}{T_i},\qquad f_i=z_i(1-z_i).
$$
由 $R/r\ge v/t$ 可得 $T_i\ge r-2R D_i/r\ge r-R/r>0$。展开得
$$
 \frac{T_i^2}R-(1-2p_i)^2=
 \frac{r^2}R-1+4\left(S-\frac{v^2}R\right)w_i(1-w_i)>0.         \tag{8}
$$
故 $|d_i'|<1$。在活动坐标上由对角方程和 $\sum z_i=1$ 光滑解出 $(z,R)$，因为 $T_i>0$ 且 $\sum f_i/T_i>0$。

对活动坐标的零和方向 $q$ 令 $p'=q$，定义
$$
 \zeta_i=R f_i/T_i,\quad H=\sum\zeta_i,\quad y_i=\zeta_i/H,\qquad
 B=(I-y\mathbf1^\mathsf T)\operatorname{diag}(d_i').
$$
微分给出
$$
 R'=\sqrt R\, (d')^\mathsf T q/H,\qquad \sqrt R\,z'=Bq .
$$
与第 2 节一样，$B$ 严格压缩。用该节的 $N(\pi),M(\pi),g(\pi)$，其中概率向量改记 $\pi$，$d$ 换成 $d'$。平稳向量论证中，对 $i\ne j$ 现在有
$$
 g_i(e_j)<\frac{z_i^2}{2\zeta_i}
          =z_i\frac{R(1-2z_i)+v(1-2w_i)}{2R(1-z_i)}\le z_i ,
$$
最后一步使用 $v\le R$。故仍有严格正的 $\pi$ 满足 $\pi+g(\pi)=z$。把 $M=M(\pi)$ 的方向延拓为冻结坐标处全零，取相应的 $\mathcal D$。设 $c_*=\mathcal D R,\ z_*=\mathcal D z$。展开 (7) 中所有依赖 $R,z$ 的项得到
$$
 \begin{aligned}
 \mathcal D(pp^\mathsf T+V)
 &=M-BMB^\mathsf T+c_* C(z)+C'_z(g(\pi))
     +R C'_z(z_*)+v C'_w(z_*)\\
 &=(1+c_*)C(z)+R C'_z(z_*)+v C'_w(z_*).
 \end{aligned}
$$
上式在全部行列上成立，包括 $z_i=0$ 但 $w_i>0$ 的坐标。此时涉及该行的 $v C'_w(z_*)$ 要保留。对角元为零，故 $T_i z_{*,i}=-(1+c_*)f_i$。由 $\sum z_{*,i}=0$ 得 $c_*=-1,\ z_*=0$。所有目标矩的二阶平均变化为零。任一线性泛函附加 $\epsilon R$ 后不能在 $R>v$ 处取极小值。由分离得 6.2 的主张。

### 6.3 两次传递后只剩一个秩一项

先使用 6.2 把 $r$ 降为 $2v$，再在每个端点上冻结新的 $z,r$，对称地把 $t$ 降为 $2v$。两步都保持 $\sum p_i=k$，并在凸组合意义下保持全部原始矩。末端令 $x=(z+w)/2$，得到
$$
 V=4v C(x),\qquad D_i=4v x_i\le1/2 .
$$
令 $A=2\sqrt v\ge1,\ c_i=A x_i$。则 $\sum c_i=A,\ c_i(A-c_i)=p_i(1-p_i)$，且 $c_i/A=x_i\le1/2$。由第 5 节最后的固定总数论证得到端点二元律，混合后证得 (6)。这些混合并不要求两个概率向量的非零位置互斥。

## 7. 独立算术复核

在本目录运行

~~~text
python -B universal_geom_audit.py
~~~

[核验脚本](universal_geom_audit.py)以有理数直接微分原方程 $v_i(A-v_i)=u_i(h_i-u_i)$ 以及 $S(S-A)=-1/4$。用一个有限线性系统重建方向协方差及平稳向量，检查半正定性、$\mathcal D r_0=-1$ 和全部异项二阶导数为零。记录通过 30 个非齐次切片的 210 个异项、200 组边界扰动、35 张饱和概率表的 329 个原子及 1,792 组符号翻转，另验算 499 个奇数等号参数。有限检验用于检查公式。紧致性、极小值论证和任意尺寸的结论依据正文。

扩展记录重跑上述各项，并把切片的一般常数改为 $S(S-A)=-a_*^2/4$，从 $v_i=S z_i$ 的乘积法则独立核对 $\mathcal D z_i=0$。新增 18 个 $a_*>1$ 的切片，覆盖 186 个异项和 90 个归一化分量。另用组内可交换的实际组计数概率律核对第 5 节的 10,553 个有理参数及 100 个奇数组等号参数。组内边际不等的情形依据切片证明。

第 6 节的[独立脚本](universal_geom_overlap.py)从对角方程直接微分，不代入预期的一阶导数。再用有理线性系统解方向矩阵，检验正定性、$\mathcal D R=-1,\ \mathcal D z=0$ 和原始矩的每个分量。记录通过 24 组重叠切片的 678 项，包含 6 组整数总均值及 12 组有冻结行的例子。另验算 75 组对比值到双概率向量及最后秩一矩的变换，最多有 13 个不同对比值。

## 8. 两个重叠的概率向量与一个单独的中间标签

有少数中间标签时，可以把其中一个标签单独列出。此时第 6 节的两个端点之间所需的直接系数可以严格小于 $1/4$。

### 8.1 充分条件

设 $e$ 是单独标签的单位向量，$z,w$ 是其余标签上的两个概率向量，在该标签上都取零。以下 $x^{\otimes 2}$ 表示 $xx^\mathsf T$。给定
$$
 V=r C(z)+t C(w)+b(z-w)^{\otimes 2}
             +c(z-e)^{\otimes 2}+d(w-e)^{\otimes 2},\qquad b,c,d>0 .
$$
写
$$
 \begin{gathered}
 v_1=b+c,\qquad v_2=b+d,\qquad R=r-v_1,\quad S=t-v_2,\\
 R_*=\frac{bc}d,\qquad S_*=\frac{bd}c,\qquad
 r_*=v_1+R_*,\qquad t_*=v_2+S_* .
 \end{gathered}
$$
**定理。** 若 $0\le p_i\le1,\ \sum p_i=k\in\mathbb Z,\ V_{ii}=p_i(1-p_i)$，且
$$
 r\ge r_*\ge1/2,\qquad t\ge t_*\ge1/2,\qquad
                        r z_i+t w_i\le1/2\quad(\text{每个 }i),      \tag{9}
$$
则存在固定总数 $k$ 的二元联合律实现 $p,V$。

记 $\alpha=\sqrt{R_*},\ \beta=\sqrt{S_*},\ \xi=\sqrt{cd/b}$，
$A=\alpha+\beta+\xi$。有 $\alpha\beta=b,\ \alpha\xi=c,\ \beta\xi=d$，以及
$$
            r_*=A\alpha,\qquad t_*=A\beta,\qquad A^2\ge r_*+t_*\ge1 .
$$
在单独标签上 $c+d=p_e(1-p_e)\le1/4$。不妨先假设 $c\le d$，则 $1/2\le r_*\le2b+c\le2b+1/8$，故 $b\ge3/16$，另一顺序同理。于是 $A\xi=c+d+cd/b\le1/3$。

### 8.2 沿一个概率向量下调系数

固定 $w,t,e,b,c,d$ 和 $\sum p_i=k$，考虑满足 (9) 和对角条件的紧集。和 6.2 一样，把 $r$ 降至 $r_*$ 时保留 $(p,pp^\mathsf T+V,z)$ 的凸组合。下面给出所需的三处不同计算。

**活动坐标与导数符号。** 在 $r>r_*$ 处令 $D_i=r z_i+t w_i$。冻结 $z_i=0$ 的全部位置，特别是 $e$。有 $r>1/2$，故至少两个活动位置。对活动位置，
$$
 p_i(1-p_i)=D_i-Rz_i^2-S w_i^2-2b z_i w_i .
$$
由于 $r_*\ge1/2$ 以及 $r_*^2=A^2 R_*$，有
$$
 r^2-R>r_*^2-R_*\ge0,\quad t^2-S\ge0,\quad
 rt>r_*t_*=A^2 b\ge b .
$$
因此 $p_i(1-p_i)>D_i(1-D_i)$，迫使 $D_i<1/2,\ 0<p_i<1$。导数分母
$$
 T_i=r-2R z_i-2b w_i
 \ \ge\ r-2D_i\max(R/r,b/t)>0 .
$$
这保证了 6.2 中的隐函数和方向微分公式，$v(1-2w_i)$ 在 $T_i$ 中换成 $v_1-2b w_i$。

**严格压缩。** 有
$$
 \frac{T_i^2}R-(1-2p_i)^2
 =\frac{r^2}R-1+
 4\left(S-\frac{b^2}R\right)w_i(1-w_i)+4\left(d-\frac{bc}R\right)w_i>0.
$$
后两项非负，因为 $RS\ge R_*S_*=b^2,\ R\ge bc/d$。

**平稳向量。** 沿用 6.2 的 $d_i',\zeta_i,H,B,M$。当 $R\ge v_1-2bw_i$ 时，$T_i\le2R(1-z_i)$，原估计给出 $g_i(e_j)<z_i$，其中 $e_j$ 是活动坐标的单位向量，$j\ne i$。在另一个分支 $R<v_1-2bw_i$ 时，用第 2 节恒等式及 $M(e_j)_{ii}\ge z_i^2$ 得
$$
              2\zeta_i g_i(e_j)\le(d_i')^2 z_i^2 .
$$
展开可见
$$
 2(1-z_i)T_i-(1-2p_i)^2
 =2r-1+2(v_1-R-2b w_i)z_i+4\big[S(1-w_i)+d\big]w_i>0.
$$
所以仍有 $g_i(e_j)<z_i$。此步允许 $R<v_1$，即沿较小根一侧继续传递。

其余步骤与 6.2 相同。在二阶公式中，用 $b C'_w(z_*)+c C'_e(z_*)$ 替换 $v C'_w(z_*)$，得到 $\mathcal D R=-1,\ \mathcal D z=0$ 及全部原始矩的二阶平均变化为零。分离后先把 $r$ 降至 $r_*$，再把 $t$ 降至 $t_*$。每次都冻结 $e$ 和当前另一个概率向量。

### 8.3 终点与适用范围

末端令 $x=\alpha z+\beta w+\xi e$，则 $\sum x_i=A$。由于 $C(e)=0$，可在 $e$ 处补写 $A\xi C(e)$，故
$$
 V=A\operatorname{diag}x-xx^\mathsf T .
$$
在通常位置 $A x_i=r_*z_i+t_* w_i\le1/2$，特殊位置 $A x_e=A\xi\le1/3$，故 $x_i\le A/2$。由第 5 节末端的固定总数论证得结论。

**如何应用到第 6 节的输入。** 设特殊标签的对比为 $s$，对角质量为 $l$。对其余标签按端点 $\mu,-\nu$ 分配，取
$$
 r z_i=D_i(h_i+\nu)/(\mu+\nu),\qquad
 t w_i=D_i(\mu-h_i)/(\mu+\nu).
$$
对这两列分别求和确定 $r,t>0$，并置
$$
 b=rt(1/T-\mu\nu),\qquad c=rl(1/T+\mu s),\qquad d=tl(1/T-\nu s).
$$
若 $s\in[-\nu,\mu]$ 且 $T\mu\nu<1$，则 $b,c,d>0$。由 $T=r+t+l,\ r\mu-t\nu+ls=0$，展开得到 8.1 的 $V$，同时
$$
 R-R_*=\frac{r^2(\mu+\nu)(\mu-s)}{T(1/T-\nu s)}\ge0,\qquad
 S-S_*=\frac{t^2(\mu+\nu)(s+\nu)}{T(1/T+\mu s)}\ge0 .
$$
因此只须检查 $r_*,t_*\ge1/2$ 和 $D_i\le1/2$（通常位置）。

**严格加强的例子。** 取 $z,w$ 分别在各自五个标签上均匀，两个支撑不相交。通常位置边际为 $1/4$，特殊位置为 $1/2$，故 $k=3$。取
$$
        r=t=35/32,\qquad b=3/16,\qquad c=d=1/8 .
$$
此时 $r_*=t_*=1/2$，(9) 取到下限。第 6 节的对应参数是 $T=1225/496$，通常位置取正负两种对比值，平方均为 $304/1225$，特殊位置取零，$D_e=35/124$。有 $U=19/31$，双端点判据的 $v=14700/61504<1/4$。第 8 节仍保证实现。

### 8.4 多个同值中间标签的剩余问题

若在 8.3 中将特殊标签改成一组相同对比 $s$ 的标签，记总对角质量为 $l$，其组内归一化质量为概率向量 $u$。假设 $u$ 的支撑与 $z,w$ 不交。用 $u$ 替换 $e$，并在 8.1 的 $V$ 中加上 $l C(u)$。在 $b,c,d>0,\ r\ge r_*\ge1/2,\ t\ge t_*\ge1/2$ 以及通常位置 $D_i\le1/2$ 下，可依然先后压低 $r,t$，因为 $u$ 的支撑始终冻结，活动坐标公式完全相同。此时不要求 $c+d\le1/4$。末端令 $y=(\alpha z+\beta w+\xi u)/A$，得到
$$
 V=A^2 C(y)-\Delta C(u),\qquad
 \Delta=A\xi-l=\frac{l^2(\mu-s)(s+\nu)}{1-T\mu\nu}\ge0 .
$$
与单独标签不同，后一项通常非零。写 $D=A^2 y-\Delta u$，$T'=\sum D_i$，则同一个矩阵也可写作
$$
 V=\operatorname{diag}D-DD^\mathsf T/T'
        +\frac{A^2\Delta}{T'}(y-u)(y-u)^\mathsf T .
$$
这把多标签情形归约为单个正秩一项。第 9 节为这个末端给出可检验的充分条件。

**核验。** [三组脚本](universal_geom_third.py)用有理数核对 50 组单独标签及多标签转化、15 个 $R<v_1-2bw_i$ 分支的 1,127 项原始矩导数和 12 个重叠输入的 444 项导数。还为 8.3 的例子独立给出五原子的组计数律，见记录。修改共享导数脚本后也重新运行了第 6 节原有检验。

## 9. 固定总数下的正秩一协方差校正

第 8 节末端的正秩一项在逆协方差中给出负号。本节按对角参数之和 $T$ 调整逆矩阵系数，二阶微分中关于 $T$ 的项合成一个平方项。下文 $D$ 为对角矩阵，其对角向量为 $d$。所有逆协方差等式均在 $\mathcal H=\mathbf1^\perp$ 上作为二次型使用。

### 9.1 判据

给定 $0<p_i<1,\ \sum p_i=k\in\mathbb Z,\ 0<D_i\le1/2$，令
$$
 T=\sum_i D_i\ge5/4,\qquad
 j=j(T)=\frac{16}{5T}\left(1-\frac{5}{4T}\right)^5 .
$$
若 $V\mathbf1=0,\ V_{ii}=p_i(1-p_i)$，在 $\mathcal H$ 上 $V$ 正定且
$$
               V_{\mathcal H}^{-1}=D^{-1}-jzz^\mathsf T,\qquad
               \max z_i-\min z_i\le1,                            \tag{10}
$$
则 $V,p$ 有固定总数 $k$ 的二元联合律。把 $j$ 换成任意 $[0,j(T)]$ 内的系数也可以，因为可以缩小 $z$。特别地 $T\ge14$ 时，允许系数达到 $2/T$。

**用于 8.4。** 设 $M=r_*+t_*,\ T'=M+l,\ v=c+d$。在中间组取指示向量 $z$。第 8 节的末端具有 (10) 的形式，系数是
$$
 j_0=\frac1l-\frac1{l+\Delta}=\frac1l+\frac1M-\frac1v .
$$
事实上 $v=M(l+\Delta)/(M+l+\Delta)$。也可以分别在组内零和方向和两个组间的方向上核对逆矩阵。$v=l-l^2(1/T+s^2)\le l$，又 $v\le M$，故
$$
            0\le j_0\le\min(1/l,1/M)\le2/T'.
$$
若原中间组中也有 $D_i\le1/2$，在两次切片后这些数没有改变，其他坐标仍满足同一上界。故 $T'\ge5/4,\ j_0\le j(T')$ 充分，特别是 **$T'\ge14$ 充分**。这一检验使用压低对角质量之后的 $T'$，不可直接换成原质量和。

### 9.2 参数与紧集

平移原始向量使 $0\le z_i\le1$。设
$$
 \zeta=z-\mathbf1\,d^\mathsf T z/T,\qquad
 w=\zeta^\mathsf T D\zeta/T,\quad m=(1+\sqrt{1-4w})/2,\quad
 c=Tj,\quad b=(1-cw)^{-1}.
$$
加权方差满足 $0\le w\le1/4$，$\max|\zeta_i|\le m$，因为方差至多为加权均值乘以 $1$ 减此均值。故 $b\in[1,5]$。直接求受限逆有
$$
 V=D-dd^\mathsf T/T+jb D\zeta\zeta^\mathsf T D,\qquad
 B=D^{-1/2}VD^{-1/2}=I-qq^\mathsf T+(b-1)ee^\mathsf T,
$$
其中 $q=D^{1/2}\mathbf1/\sqrt T,\ e=D^{1/2}\zeta/\sqrt{Tw}$。当 $w=0$ 或 $j=0$ 时，(10) 直接归约于[固定总数定理](FIXED_SIZE_ZH.md)，取 $A=\sqrt T,\ a_i=D_i/\sqrt T$。以下只需考虑 $w>0,\ T>5/4$。

允许 $0\le D_i\le1/2,\ 0\le p_i\le1$，在上式定义 $V$ 时保留 $V_{ii}=p_i(1-p_i)$，$\sum p_i=k$。连同 $T\ge5/4$ 和 $0\le z_i\le1$ 构成紧集。$V_{ii}\ge D_i(1-D_i/T)$，所以 $D_i=0$ 等价于 $p_i$ 确定。去掉这些坐标后参数公式不变。对坐标数归纳。若有不可实现者，存在二次式在全部给定总数的二元点上非负而拟定期望
$$
 L=b_0+\ell^\mathsf T p+p^\mathsf T Qp+\operatorname{tr}(QV)
$$
在某输入处严格负。在紧集上最小化 $L-\epsilon\|p\|^2$，$\epsilon>0$ 取到使极小点仍有 $L<0$。由归纳与零系数情形，极小点有所有 $0<D_i<1/2$，$p_i\in(0,1)$，且 $w>0,\ T>5/4$。这里 $D_i=1/2$ 会使 $V_{ii}>1/4$。

### 9.3 对角约束的雅可比

用 $X=D^{-1}$ 表示对角未知量。记 $u=1/T,\ h=-T^2j'(T),\ \eta=T^3j''(T)/2$。沿 $X$ 的直线，令 $x'$ 是 $X'$ 的对角向量，
$$
 G=D^{1/2}X'D^{1/2},\quad y=D^{3/2}x',\quad
 \alpha=q^\mathsf T G q=q^\mathsf T y/\sqrt T .
$$
则 $T'=-T\alpha,\ T''/2=Tq^\mathsf T G^2 q$，沿直线的 $j$ 的一阶、二阶系数分别为
$$
 \dot j=h\alpha/T,\qquad \ddot j/2=(\eta\alpha^2-h q^\mathsf T G^2q)/T.                 \tag{11}
$$
为改变 $p$，取方向 $v=VD^{-1/2}t=D^{1/2}Bt$，其中 $t$ 任意。记
$$
 C=\mathbf1\mathbf1^\mathsf T/T-j b\zeta\zeta^\mathsf T,\quad
 P=\operatorname{diag}(1-2D_i C_{ii}),\quad
 K=D^{1/2}(C\circ C)D^{1/2},\qquad E=\operatorname{diag}(1-2p_i).
$$
由 $V'=-V(X'-\dot j zz^\mathsf T)V,\ Vz=bD\zeta$，对角约束 $\operatorname{diag} V'=Ev$ 等价于
$$
 (P+DK)y=-EBt+(h\alpha/T)b^2 D^{3/2}(\zeta_i^2)_i.                    \tag{12}
$$
这里 $D^{-1/2}(V\circ V)D^{-3/2}=P+DK$。

有 $C_{ii}\le u$，由 $D_i(1-uD_i)\le1/4$ 及 $D_i\le1/2$ 知
$$
 D_i\le d_*=\frac1{2(1+\sqrt{1-u})},\quad P_{ii}\ge\sqrt{1-u},\quad
 \|P^{-1}D\|\le A_*=\frac{d_*}{\sqrt{1-u}},\quad \|P^{-1}E\|\le1 .
$$
最后一式用 $P_{ii}^2-E_{ii}^2=4p_i(1-p_i)(1-C_{ii})\ge0$。展开 $K=K_+-K_-$，其中常数项和 $\zeta_i^2\zeta_j^2$ 项组成 $K_+$，交叉项给出 $K_-$。二者均半正定，且
$$
 \|K_+\|\le u[1+(b-1)c b m^2],\qquad
 \|K_-\|\le 2u(b-1) .
$$
后者是 $2jbD^{1/2}\zeta\zeta^\mathsf T D^{1/2}/T$ 的范数。对两个半正定压缩 $U,W$，有 $UW+WU\succeq (U+W)^2-(U+W)\succeq-I/4$。用于 $P^{-1}D$ 和 $K_+$ 的归一化矩阵，得 $P^{-1}DK_+$ 的对称部分下界为 $-A_*\|K_+\| I/8$。又 $\|D^{3/2}(\zeta_i^2)_i\|\le d_* m\sqrt{Tw}$。因此定义
$$
 \begin{aligned}
 B_* &=1-A_*u\left[\frac{1+(b-1)c b m^2}8+2(b-1)+|h|b^2 m\sqrt w\right],\\
 L_* &= b/B_* .
 \end{aligned}
$$
由 9.5，$B_*>0$。将 (12) 左乘 $P^{-1}$，与 $y$ 作内积即知当 $t=0$ 时 $y=0$，故关于 $X$ 的对角雅可比可逆。通常有 $\|y\|\le L_*\|t\|$。隐函数定理保证在极小点附近，$X$ 是 $p,z$ 的光滑函数。

### 9.4 二阶式中的平方项

把 $Q$ 加上固定对角矩阵并从 $\ell$ 减掉该对角，不改变约束上的期望。藉由雅可比可逆，可唯一选取新矩阵 $W$ 使在当前点对任意 $X'$ 有 $\operatorname{tr}(WV')=0$（固定 $z$）。写
$$
 R_0=VWV,\qquad H=D^{-1/2}R_0D^{-1/2},\qquad g=e^\mathsf T H e .
$$
代入 (11)，该消去条件等价于
$$
 Hq=0,\qquad H_{ii}=h w g q_i^2,\qquad \operatorname{tr}H=h w g.
$$
其中第一式也直接来自 $V\mathbf1=0$。在紧集中允许把 $z$ 同时缩小。把 $z$ 换成 $\lambda z$，在 $\lambda=1$ 从左取导，$X'$ 的贡献已消失，故
$$
                     2j z^\mathsf T R_0 z=2cwg\le0,\qquad g\le0 .
$$
以下固定原始 $z$，沿 $p+s v$ 求二阶导数。消去条件使 $X''$ 的贡献为零，所以涉及 $X$ 的部分可沿 9.3 中的直线计算。记 $\Lambda=G-hw\alpha ee^\mathsf T$，由二次求逆得
$$
 \tfrac12 L''=t^\mathsf T Ht+\operatorname{tr}(H\Lambda B\Lambda)
                         +w(\eta\alpha^2-hq^\mathsf T G^2q)g .
$$
展开中 $\operatorname{tr}(H G^2)=h w g q^\mathsf T G^2q$ 正好消掉末项的一部分。剩下含 $e$ 的平方项、交叉项和常数倍 $\alpha^2g$ 合成
$$
 (b-1)\left(Ge-\frac hc\alpha e\right)^\mathsf T
        H\left(Ge-\frac hc\alpha e\right)
                  +w(\eta-h^2/c)\alpha^2 g .
$$
故记 $J=\operatorname{diag}(\zeta)(I-(h/c)qq^\mathsf T)$，有
$$
 \boxed{\qquad \tfrac12 L''
 =t^\mathsf T Ht-u y^\mathsf T Hy+u c b(Jy)^\mathsf T H(Jy)
                       +w(\eta-h^2/c)\alpha^2g .\qquad}       \tag{13}
$$
极小点要求 $L''/2\ge\epsilon\|v\|^2$。因此 $H$ 不为零，若它半正定，则 $g=0$ 导致零迹，矛盾。记负特征值绝对值总和为 $A_->0$，正特征值总和为 $A_+$。由 $g\in[-A_-,0]$ 和迹等式，
$$
 A_+\le[1+(-h)_+w]A_- .
$$
对负特征空间的一组标准正交基 $t$ 求和。首项给出 $-A_-$。由 $\sum yy^\mathsf T\preceq L_*^2 I$，第二项至多 $uL_*^2 A_-$。第三项至多 $u c b L_*^2\|J\|^2 A_+$。因 $\|\operatorname{diag}(\zeta)q\|^2=w$，展开 $J J^\mathsf T$ 得
$$
 c\|J\|^2\le c m^2 +w(h^2/c-2h)_+ .
$$
最后用 $\sum\alpha^2\le u L_*^2$，即知下式严格小于 1 足以给出矛盾
$$
 u L_*^2\left\{1+[1+(-h)_+w]b[c m^2+w(h^2/c-2h)_+]
                                      +w(h^2/c-\eta)_+\right\}.                 \tag{14}
$$

### 9.5 两个参数的有理区间检验

取 $x=5/(4T)\in[0,1],\ m\in[1/2,1]$，令 $w=m(1-m)$。有
$$
 \begin{gathered}
 u=4x/5,\quad c=\tfrac{16}5(1-x)^5,\quad
 h=\tfrac{16}5(1-x)^4(1-6x),\\
 h^2/c-2h=\tfrac{16}5(1-x)^3(6x-1)(1+4x),\qquad
 h^2/c-\eta=48(1-x)^3x^2 .
 \end{gathered}
$$
在 $x=1$ 用多项式的延拓值。将两个区间按中点递归二分。对每一矩形，$u,m$ 在右端取上界，$1-x,w$ 在相应左端取上界，$|1-6x|$ 取两端较大值。各平方根用 $2^{-48}$ 的整数倍向外包住。所有其他量用有理数运算。先对 $B_*$ 取正下界，再代入 (14) 取上界。[检验脚本](universal_geom_positive_guard.py)在 1,319 个闭矩形上给出 $B_*>0$ 及 (14) 小于 $999/1000$，见记录。故负特征空间上的二阶式之和严格负，证明 9.1。

[独立导数脚本](universal_geom_positive_audit.py)沿 $X+sX'$ 直接展开 9.2 的 $V$ 至二阶，逐项检查对角雅可比、对角修正后的一阶消去及 (13) 的协方差部分。第一次试算把求对角修正的转置雅可比用于前向导数，修正脚本后重跑。最终记录核对 27 个有理参数矩阵的 81 个扰动方向，包含 $h$ 两种符号。此项只检验求逆及微分恒等式，不要求这些辅助参数具有有理的二元边际。

## 10. 用重叠切片处理边界，固定正的逆矩阵系数

回到第 5、6 节的目标协方差
$$
 V=D-dd^\mathsf T/T-Dhh^\mathsf T D,\qquad
 d=D\mathbf1,\quad T=\sum D_i,\qquad \sum D_i h_i=0 .
$$
此处 $D$ 是对角矩阵，$0<D_i\le1/2,\ V_{ii}=p_i(1-p_i)$，$\sum p_i=k\in\mathbb Z$。记
$$
 R=\sum D_i h_i^2<1,\qquad
 \delta=\max h_i-\min h_i,\qquad j_{\rm in}=\delta^2/(1-R),\qquad
 \tau_i=1/T+h_i^2 .
$$

### 10.1 三个充分条件

以下任一条件均保证 $V,p$ 有固定总数 $k$ 的二元联合律。

1. 有 $\mu,\nu>0$ 使 $-\nu\le h_i\le\mu,\ \mu+\nu\le\sqrt{1-R}$ 且 $T\mu\nu\ge1/2$。
2. $T>1,\ \max_i\tau_i\le1$ 且 $j_{\rm in}\le 1-(2T-1)^{-2}$。
3. $T>1$ 且 $j_{\rm in}\le1-1/T$。

第一条特别允许实际对比强度 $R$ 较小而端点乘积 $T\mu\nu$ 大于 1。这种情形可有正的异项协方差。第三条有一个不需要知道 $D$ 的版本，见 10.5。

### 10.2 紧集及其边界

先证第一条。可扩大给定端点使 $\mu+\nu=\sqrt{1-R}$，不降低 $T\mu\nu$。令 $z_i=(h_i+\nu)/(\mu+\nu)$。以下按 $D,z$ 参数化，$0\le z_i\le1$，
$$
 \theta=d^\mathsf T z/T,\qquad \zeta=z-\theta\mathbf1,\qquad
 \sigma=\zeta^\mathsf T D\zeta,\qquad
 h=\frac{\zeta}{\sqrt{1+\sigma}},\qquad R=\frac{\sigma}{1+\sigma} .
$$
重建的 $\mu,\nu$ 分别为 $(1-\theta)/\sqrt{1+\sigma},\ \theta/\sqrt{1+\sigma}$。输入点满足这些式子。要求
$$
 U=\frac{T\theta(1-\theta)}{1+\sigma}\ge1/2 .
$$
必有 $T\ge2(1+\sigma)\ge2$，且
$$
  \tau_i\le 1/T+\max(\mu^2,\nu^2)<(\mu+\nu)^2=1-R,          \tag{15}
$$
因为 $2\mu\nu\ge1/T$。当 $D$ 正定时，在 $\mathcal H=\mathbf1^\perp$ 上的逆为 $D^{-1}+zz^\mathsf T$。

允许 $0\le D_i\le1/2,\ 0\le p_i\le1$。所有上列约束、对角约束及固定总均值给出紧集。若 $D_i=0$，对应 $p_i$ 确定，删去后参数不变。若 $D_i=1/2$，则由 (15) 有 $V_{ii}>1/4$，不可能。若 $U=1/2$，第 6 节中 $v=1/[4(\mu+\nu)^2]\ge1/4$ 且 $r,t\ge2v$，故已可实现。$R=0$ 时直接用固定总数定理。

与 9.2 相同，按坐标数归纳。若有不可实现者，取分离二次式的拟定期望 $L$，在紧集上极小化 $L-\epsilon\|p\|^2$，使极小点仍有 $L<0$。于是极小点有 $0<D_i<1/2,\ p_i\in(0,1),\ U>1/2,\ R>0$。以下固定原始 $z$。对角雅可比为 $-(V\circ V)$，它可逆。事实上若 $x^\mathsf T(V\circ V)x=0$，则 $V^{1/2}\operatorname{diag}(x)V^{1/2}=0$，故 $\sum_i x_i v_i^2=0$ 对所有零和 $v$ 成立。取 $v=e_i-e_j$，用至少三个坐标即得 $x=0$。因此可在总均值超平面内任意微扰 $p$，使 $X=D^{-1}$ 光滑改变。

### 10.3 逐坐标的压缩估计

记
$$
 \begin{gathered}
 C=\mathbf1\mathbf1^\mathsf T/T+hh^\mathsf T,\qquad
 G=D^{1/2}CD^{1/2},\qquad B_0=I-G=D^{-1/2}VD^{-1/2},\\
 \Lambda=\operatorname{diag}(\tau_i),\qquad Z=D\Lambda,\quad P=I-2Z,\quad
 E=\operatorname{diag}(1-2p_i),\\
 K=D^{1/2}(C\circ C)D^{1/2},\qquad
 N=D^{-1/2}(V\circ V)D^{-3/2}=P+DK,\qquad
 Y=N^{-1}E .
 \end{gathered}
$$
**关键估计为 $Y Y^\mathsf T\prec\Lambda^{-1}$。** 由 $0\preceq G\preceq I$ 可知
$0\preceq K=G\circ C\preceq\Lambda$。写 $B=\Lambda^{-1/2}K\Lambda^{-1/2}$，有 $0\preceq B\preceq I,\ B_{ii}=D_i\tau_i$。利用 $N\Lambda^{-1/2}=\Lambda^{-1/2}(P+ZB)$ 及 $P^2-\Lambda E^2=I-\Lambda$，
$$
 \Lambda^{1/2}(N\Lambda^{-1}N^\mathsf T-E^2)\Lambda^{1/2}
      =I-\Lambda+PBZ+ZBP+ZB^2Z.
$$
只须证明右侧正定。记 $F=I-4Z$，由 $D_i\le1/2$ 及 $\tau_i<1$ 知 $\|F\|\le1$，且
$$
 PBZ+ZBP=\tfrac14(B-F B F).
$$
因为 $F$ 与 $\Lambda$ 交换，只需证明 $\|(I-\Lambda)^{-1/2}B(I-\Lambda)^{-1/2}\|<4$。该范数等于 $\|B^{1/2}(I-\Lambda)^{-1}B^{1/2}\|$，故至多为
$$
 1+\operatorname{tr}\big[B\Lambda(I-\Lambda)^{-1}\big]
 =1+\sum_i\frac{D_i\tau_i^2}{1-\tau_i}.
$$
由 (15) 及 $R>0$，
$$
 \sum_i\frac{D_i}{1-\tau_i}
 =\frac{T+\sum_i D_i h_i^2/(1-\tau_i)}{1-1/T}
 \le\frac{T+1}{1-1/T}.
$$
因此范数至多为
$$
 1+\frac{T+1}{1-1/T}-T-(1+R)=\frac{2T}{T-1}-R<4 ,
$$
最后一步用 $T\ge2$。关键估计得证。

### 10.4 排除极小点

用对角修正把二次式改写为固定矩阵 $W$，使 $R_0=VWV$ 对角为零。可解性由对角雅可比可逆得到。设 $H=D^{-1/2}R_0D^{-1/2}$。对任意 $t$ 取方向 $v=V D^{-1/2}t$，令 $x'$ 为 $X'$ 的对角向量。固定逆矩阵对比项 $zz^\mathsf T$，沿 $p+s v$ 求导得
$$
 y=D^{3/2}x'=-Y B_0 t,\qquad
 \tfrac12 L''=t^\mathsf T Ht-\operatorname{tr}
       \big[H\operatorname{diag}(y) C\operatorname{diag}(y)\big].
$$
其中 $X''$ 项由 $R_0$ 的零对角消去。二次项 $\operatorname{tr}(R_0X'VX')$ 中用 $V=D-DCD$，第一项也因零对角消掉。极小点要求 $L''/2\ge\epsilon\|v\|^2$，故 $H\ne0$。

零迹矩阵 $H$ 的负特征值绝对值总和记为 $A_->0$。取负特征空间的标准正交基 $t$ 求和，首项是 $-A_-$。由 10.3 及 $\|B_0\|\le1$，
$$
 \sum_t y y^\mathsf T\preceq Y Y^\mathsf T\prec\Lambda^{-1},
 \qquad 0\preceq C\circ\sum_t y y^\mathsf T\prec C\circ\Lambda^{-1}=I.
$$
严格性来自 $C$ 的严格正对角。故第二项之和严格小于 $A_-$，矛盾。第一条得证。

### 10.5 对比极差和无需对角参数的版本

若只有一个对比值，则 $h=0$，固定总数定理直接适用。否则，证明第二条时不妨把 $h$ 整体翻号，令 $\mu=\max h_i\ge\nu=-\min h_i>0$，$\delta=\mu+\nu$。若 $U=T\mu\nu\ge1/2$，用第一条。若 $U<1/2$ 但 $4U(1-U)\ge\delta^2$，用第 6 节的端点选择。剩下的情形令 $s=\sqrt{1-\delta^2}$，$\theta=\nu/\delta\le1/2$。此时
$$
 U<(1-s)/2,\qquad
 T\theta(1-\theta)=U/\delta^2<1/[2(1+s)] .
$$
由 $\delta^2\le j_{\rm in}\le1-(2T-1)^{-2}$ 知 $T\ge(1+s)/(2s)$，故 $\theta(1-\theta)<s/(1+s)^2$，即 $\theta<s/(1+s)$。于是
$$
 U<\frac{1-s}2\le\frac{1-2\theta}{2(1-\theta)},\qquad
               \nu\le\frac{\mu}{1+2T\mu^2}.
$$
由第二条的 $\max\tau_i\le1$ 和第 6 节的扩大端点结论完成证明。第三条由 $1/T+\mu^2\le1/T+\delta^2\le1$ 及 $1/T\ge(2T-1)^{-2}$ 推出。

**不需要预先知道 $D$ 的推论。** 令 $S=\sum_i p_i(1-p_i)>1$。假定 $V\mathbf1=0$，在 $\mathcal H$ 上正定，且对角为 $p_i(1-p_i)$。若存在实对角阵 $X$ 和实向量 $z$ 使
$$
 V_{\mathcal H}^{-1}=X+zz^\mathsf T,\qquad
                (\max z_i-\min z_i)^2\le1-1/S,                 \tag{16}
$$
则固定总数联合律存在。事实上可严格缩小 $z$ 后再取极限。在固定边际处沿 $X+\lambda zz^\mathsf T,\ 0\le\lambda\le1$ 解对角约束。零系数处由 $D_i(1-D_i/T)=p_i(1-p_i)$ 的小根及 $\sum D_i=T$ 得解，选择 $T\ge S$。根和在 $T=S$ 不小于 $S$，随 $T$ 递减，且每个根小于 $1/2$。沿正对角解有 $T\ge S$，$D_i\ge p_i(1-p_i)>0$ 及 $1/T+h_i^2\le1/S+\lambda(\operatorname{osc}z)^2<1$，故 $D_i$ 不可能碰到 $1/2$。由 10.2 的可逆雅可比可延拓至 $\lambda=1$。固定对角、固定零行和上的严格凹函数
$$
                    \log\det_{\mathcal H} V-\lambda z^\mathsf T V z
$$
的驻点唯一，所以该解与给定 $V$ 一致。对极差等号先用 $\lambda<1$ 的解，取收敛子列，正对角与 $D_i\le1/2$ 界保证极限仍在 $\mathcal H$ 上正定，唯一性再次适用。以第三条实现各个逼近矩，最后用有限原子概率单纯形的紧致性。

[有理脚本](universal_geom_rescaling.py)以对角合同变换避开平方根，用 Schur 补检查 10.3 的两个正定矩阵，并核对分支选择。记录含 36 个矩阵，其中 3 个满足 $U>1$，2 个出现正异项协方差，另有 1,273 次较小端点扩展。

## 11. 同时有正负两个逆方向时，保留中心和能量信息

本节面向[线性修正边权](LINEAR_CLIQUE_ZH.md)的固定大小问题。若对比值的绝大部分靠近零，单独用最大值与最小值的差可能损失较大。下面同时保留最大绝对值、加权中心和加权平方和。证明中允许变更对角质量时中心随之移动。

### 11.1 可直接检验的条件

令 $D$ 为对角矩阵，$d=D\mathbf1,\ 0<D_i\le1/2,\ T=\sum D_i\ge5$，$0<p_i<1,\ \sum p_i=k\in\mathbb Z$。设 $V\mathbf1=0,\ V_{ii}=p_i(1-p_i)$，在 $\mathcal H=\mathbf1^\perp$ 上正定，且
$$
           V_{\mathcal H}^{-1}=D^{-1}+XX^\mathsf T-YY^\mathsf T .
$$
记 $\bar X=d^\mathsf T X/T,\ \sigma_X=\sum D_i(X_i-\bar X)^2$。在下表任选一行，取 $K\ge\max(K_0,\min(k,m_0-k))$，其中 $m_0$ 是标签数。

| 行 | $a$ | $B$ | $C$ | $L$ | $P$ | $c$ | $K_0$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| A | $7/5$ | $18$ | $8$ | $1/5$ | $0$ | $4/25$ | $40$ |
| B | $3/2$ | $35/2$ | $5$ | $13/100$ | $0$ | $4/25$ | $40$ |
| C | $13/10$ | $37/2$ | $12$ | $2/5$ | $0$ | $7/50$ | $40$ |
| D | $17/10$ | $33/2$ | $7$ | $1/4$ | $0$ | $2/5$ | $10$ |
| E | $13/10$ | $37/2$ | $11$ | $0$ | $5$ | $4/25$ | $40$ |
| F | $5/4$ | $75/4$ | $15$ | $0$ | $7$ | $7/50$ | $40$ |
| G | $31/20$ | $69/4$ | $6$ | $0$ | $4$ | $9/50$ | $40$ |
| H | $17/10$ | $33/2$ | $7$ | $0$ | $7$ | $2/5$ | $10$ |

**定理。** 如果对某实数 $l$ 有
$$
 \boxed{\begin{aligned}
 (a+B/T)\max_i |X_i-l|^2+C(\bar X-l)^2+(L+P/T)\sigma_X&\le1,\\
                 K(\operatorname{osc}Y)^2&\le c(1-5/T),
 \end{aligned}}                                                        \tag{17}
$$
则存在固定总数 $k$ 的二元联合律实现全部 $p,V$。

例如在线性边权笔记第 1 节中，用该文的参数取 $X=\sqrt{a_{\rm edge}/\Delta}\,Z'$，$Y=\sqrt{b'}\,Y_{\rm edge}$，有 $\bar X=0$。故在 $l=0$ 时首式为
$$
    \frac{a_{\rm edge}}{\Delta}
      \left[(a+B/T)\|Z'\|_\infty^2+(L+P/T)(Z')^\mathsf T D Z'\right]\le1 .
$$
非零 $l$ 有时更好，只需在一个实变量上极小化分段二次函数。该条件仍须检查 $D_i\le1/2$ 和 $T\ge5$。

若只使用原线性边权的粗界并有 $E_Z<1$，由同一配平方估计及 $Y_{\rm edge}$ 的 $D$ 加权均值为零，有
$$
 \|X\|_\infty^2\le\frac{a_{\rm edge}\|Z\|_\infty^2}{1-E_Z}+d_y,\qquad
 \sigma_X\le\frac{E_Z}{1-E_Z}.
$$
第二式使用 $(Z')^\mathsf T D Z'\le Z^\mathsf T D Z$，因为减去的投影系数 $b'=b/(1+E_Y)$ 满足 $b'Y_{\rm edge}^\mathsf T D Y_{\rm edge}<1$。这些界可直接代回 (17)。

### 11.2 参数化与边界

取任意 $-1\le z_i\le1,\ 0\le y_i\le1$。以下的中心和方差随 $D$ 一起变化，设
$$
 \begin{gathered}
 u=1/T,\quad \theta=d^\mathsf T z/T,\quad \zeta=z-\theta\mathbf1,\quad
 \sigma=\zeta^\mathsf T D\zeta,\quad w=\sigma/T\le1-\theta^2,\\
 F=a+Bu+C\theta^2+L\sigma+P w,\qquad j=1/F,\qquad
 f=\frac cK(1-5/T),\quad \chi=T f,\quad h=5c/K .
 \end{gathered}
$$
考虑 $V_{\mathcal H}^{-1}=D^{-1}+jzz^\mathsf T-f yy^\mathsf T$。它包含 (17) 的输入。事实上在 $X$ 非常量时，取
$$
 z=\sqrt{\frac{a+B/T}{1-C(\bar X-l)^2-(L+P/T)\sigma_X}}\,(X-l\mathbf1),
$$
由 (17) 可知分母严格正、$|z_i|\le1$，代入后 $\sqrt j\,z=X-l\mathbf1$。$X$ 为常量时直接取 $z=0$。对 $Y$ 平移后用第二个不等式确定 $y$，$f=0$ 时用 $y=0$。

定义
$$
 \begin{gathered}
 q_0=D^{1/2}\mathbf1/\sqrt T,\quad e=D^{1/2}\zeta/\sqrt\sigma,\quad
 q=(1+j\sigma)^{-1},\quad B_0=I-q_0q_0^\mathsf T-(1-q)ee^\mathsf T,\\
 \eta=y-\mathbf1\,d^\mathsf T y/T,\qquad r=D^{1/2}\eta/\sqrt T,\qquad
 v=B_0 r,\quad w_y=r^\mathsf T B_0 r,\quad b=(1-\chi w_y)^{-1}.
 \end{gathered}
$$
当 $\sigma=0$ 时省略含 $e$ 的投影。恒有 $\|r\|^2\le1/4,\ 0\le w_y\le1/4$。先限制 $5\le T\le K$，故 $0\le\chi\le c<4$。两次秩一求逆给出
$$
 \begin{gathered}
 B_1=D^{-1/2} V D^{-1/2}=B_0+\chi b\,vv^\mathsf T,\qquad
 d_0=j q\,\zeta^\mathsf T D\eta,\quad \eta_*=\eta-d_0\zeta,\\
 V=D-D(C_+-C_-)D,\quad C_+=u\mathbf1\mathbf1^\mathsf T+jq\,\zeta\zeta^\mathsf T,\quad
 C_-=f b\,\eta_*\eta_*^\mathsf T,\qquad
 V y=bD\eta_* .
 \end{gathered}                                                       \tag{18}
$$
同时 $V z=q D(\zeta+\chi b\,\zeta^\mathsf T D\eta\,\eta_*/T)$。这些无逆幂的公式在 $D_i=0$ 处仍连续。

记 $m=1+|\theta|,\ \tau=u+j q m^2$。由加权 Cauchy 不等式，
$$
      \tau\le u+1/(a+Bu)+1/C<1 .
$$
最后一步只需对凸函数检查 $u=0,1/5$ 两端。于是 $V_{ii}\ge D_i(1-\tau D_i)>D_i(1-D_i)$ 在 $D_i>0$ 时成立。因此对满足对角条件的输入，$D_i<\min(p_i,1-p_i)$，特别地 $T<K$。为避免在验证输入的 $T\le K$ 时循环使用这一结论，可直接用输入的正定性。在去掉正逆方向后，负逆方向的修正系数由正定性保证分母为正，故 (18) 保持 $C_-\succeq0$，上述 $\tau$ 界不含 $K$。于是 $T<K$ 也对原输入成立。

允许 $0\le D_i\le1/2,\ 0\le p_i\le1$，固定总均值并加上全部对角约束。上述集合紧。删去确定坐标时仍可用同一个 $K$。若 $T=5$，则 $f=0,\ j\le1/5$，按 10.1 的第三条即可，因为 $j(\operatorname{osc} z)^2\le4/5$。若 $\sigma=0$，则只需第 9 节，因 $Tf\le c\le(16/5)(1-5/(4T))^5$。由前文的归纳及分离，只需排除负的极小点 $0<D_i<1/2,\ 0<p_i<1,\ 5<T<K,\ \sigma>0$。所极小化的函数仍为拟定期望减去 $\epsilon\|p\|^2$。

### 11.3 对角导数及其上界

沿对角矩阵 $D^{-1}$ 的直线令 $G=D^{1/2}(D^{-1})'D^{1/2}$，记 $x_i=\sqrt{D_i}\,G_{ii}$，
$$
 \alpha=q_0^\mathsf T G q_0,\quad \beta=e^\mathsf T G e,\quad
 \gamma=q_0^\mathsf T G e,\qquad A=Bu+P w,\quad N=L\sigma+P w .
$$
直接微分得
$$
 T'=-T\alpha,\quad \theta'=-\sqrt w\,\gamma,\quad \sigma'=-\sigma\beta,\qquad
 F'=A\alpha-2C\theta\sqrt w\,\gamma-N\beta,\quad f'=-h\alpha/T .
$$
取 $p$ 的方向 $D^{1/2}B_1 t$。令 $E=\operatorname{diag}(1-2p_i),\ U=C_+-C_-$，
$P_0=\operatorname{diag}(1-2D_i U_{ii})$，
$K_1=D^{1/2}(U\circ U)D^{1/2}$。与 (12) 相同的微分给出
$$
 (P_0+D K_1)x=-E B_1 t+j^2 F' D^{-1/2}\operatorname{diag}((Vz)(Vz)^\mathsf T)
                         -h\alpha D^{-1/2}\operatorname{diag}((Vy)(Vy)^\mathsf T)/T.       \tag{19}
$$
本节以下各标量只用于取上界。置
$$
 \begin{gathered}
 \bar b=(1-\chi/4)^{-1},\quad R_*=\sqrt{A^2+4C^2\theta^2 w},\quad
 d_*=\tfrac12 j q\sqrt{\sigma},\quad m_y=\sqrt u+d_*m,\qquad
 m_z=m+\tfrac12\chi\bar b\,[\sqrt w+(1-q)m/2],\\
 \tau_-=\chi\bar b\,m_y^2,\qquad
 K_+=\min(\tau,u[1+2(1-q)]+j q(1-q)m^2)+(\bar b-1)\tau_-,\quad
 K_-=2\min((\bar b-1)\tau,\tau_-),\\
 A_*=[2\sqrt{1-\tau}(1+\sqrt{1-\tau})]^{-1}.
 \end{gathered}
$$
有 $|d_0|\le d_*/\sqrt u,\quad \sqrt u\|\eta_*\|_\infty\le m_y$。又
$$
 \|D^{-1}Vz\|_\infty\le q m_z,\qquad
 \|D^{-1/2}Vz\|\le q\bar b\sqrt{\sigma},\qquad
 \|D^{-1/2}Vy\|\le\bar b\sqrt T/2 .
$$
第一式用 $|\zeta^\mathsf T D\eta|/T\le\sqrt w/2$，以及
$\sqrt w\|\eta_*\|_\infty\le\sqrt w+(1-q)m/2$。第二式用 $\|v\|\le1/2$。将 $K_1$ 展开为两个同号平方项减去两倍交叉项，两部分均半正定。平方项的范数和至多 $K_+$，交叉项连同系数 2 的范数至多 $K_-$。确实，$D^{1/2}C_+D^{1/2}$ 是半正定压缩，$D^{1/2}C_-D^{1/2}$ 的范数至多 $\bar b-1$。与另一个因子作逐项乘积即可给出两种交叉界。对 $C_+$ 的逐项平方还可分别估计常数项、$\zeta_i\zeta_j$ 项和 $\zeta_i^2\zeta_j^2$ 项，得到 $K_+$ 中的另一个上界。

由 9.3 的对角估计，$\|P_0^{-1}E\|\le1,\ \|P_0^{-1}D\|\le A_*$。记
$$
 \begin{aligned}
 Q_z &=\bar b\,m_z(jq)^2\big[\sqrt w R_*+N m\big],&
 Q_y &=h\bar b^2 m_y\sqrt u/2,\\
 B_* &=1-A_*(K_+/8+K_-+Q_z+Q_y),&
 L_* &=\bar b/B_* .
 \end{aligned}
$$
这里 $Q_z$ 使用 $\sqrt\sigma |F'|\le[\sqrt w R_*+N m]\|x\|$，由 $q_0,e$ 正交可得。把 (19) 左乘 $P_0^{-1}$，对 $K_+$ 对应的矩阵用 9.3 的反交换子下界，其余项直接用范数。由 11.5 的 $B_*>0$，关于 $D^{-1}$ 的对角雅可比可逆，且 $\|x\|\le L_*\|t\|$。

### 11.4 完整的二阶式

用 9.4 的对角修正选定 $W$，使固定 $z,y$ 时 $\operatorname{tr}(WV')$ 在当前点对任意对角方向为零。令
$$
 H=D^{-1/2}VWVD^{-1/2},\quad g_z=e^\mathsf T H e,\quad
 g_y=r^\mathsf T H r,\quad \rho=\sigma j^2(Bu-L\sigma).
$$
一阶消去条件等价于
$$
 H_{ii}=\sigma j^2 g_z\big[A q_{0,i}^2-2 C\theta\sqrt w\,q_{0,i}e_i-N e_i^2\big]
                  -h g_y q_{0,i}^2,\qquad
 \operatorname{tr}H=\rho g_z-h g_y .
$$
可分别缩小 $z,y$。把 $z$ 替换为 $\lambda z$ 时，$\lambda^2 j$ 在 $\lambda=1$ 处的导数为 $2(a+Bu)j^2>0$。一侧必要条件给出 $g_z\ge0,\ g_y\le0$。

以下固定原始 $z,y$。设 $\mathcal L$ 是修正前后相同的拟定期望，写
$$
 J_z=(I-jN ee^\mathsf T)\operatorname{diag}\zeta
      +j\sqrt w\,e(A q_0^\mathsf T-2C\theta\sqrt w\,e^\mathsf T),\qquad
 J_y=\operatorname{diag}\eta-d_0 J_z .
$$
则沿 $p$ 的上述直线有
$$
 \begin{aligned}
 \tfrac12 \mathcal L''={}&t^\mathsf T Ht-u x^\mathsf T Hx
                  -j q(J_z x)^\mathsf T H(J_z x)\\
 &+\sigma j^2 g_z\big[A\alpha^2-2C\theta\sqrt w\,\alpha\gamma
                             +(Cw-N)\gamma^2-P w\,\alpha\beta\big]\\
 &+u\chi b(J_y x)^\mathsf T H(J_y x)
             +2h b\sqrt u\,\alpha\, r^\mathsf T H J_y x
             +(h^2 b w_y-h)\alpha^2g_y .                         \tag{20}
 \end{aligned}
$$
为核对此式，沿 $D^{-1}$ 的直线有
$$
 \begin{aligned}
 \theta''/2&=\sqrt w(q_0^\mathsf T G^2 e-\alpha\gamma),&
 \sigma''/2&=\sigma(e^\mathsf T G^2 e-\gamma^2),\\
 F''/2&=A(\alpha^2-q_0^\mathsf T G^2q_0)-P w\,\alpha\beta
       +C[w\gamma^2+2\theta\sqrt w(q_0^\mathsf T G^2e-\alpha\gamma)]
       +N(e^\mathsf T G^2e-\gamma^2),\\
 j''/2&=j^3(F')^2-j^2 F''/2,& f''/2&=h(q_0^\mathsf T G^2q_0-\alpha^2)/T .
 \end{aligned}
$$
设 $\Lambda_z=G-\sigma j^2F' ee^\mathsf T$，$\Lambda=\Lambda_z+h\alpha rr^\mathsf T$。两次求逆产生
$\operatorname{tr}(H\Lambda B_1\Lambda)-\sigma j''g_z/2+T f''g_y/2$。其中
$$
 \begin{aligned}
 \operatorname{tr}(H\Lambda_z B_0\Lambda_z)
   &=\operatorname{tr}(H G^2)-u x^\mathsf T Hx
                   -j q(J_z x)^\mathsf T H(J_z x)+\sigma j^3(F')^2g_z,\\
 \Lambda_z v&=\sqrt u J_y x,\qquad B_1 r=bv .
 \end{aligned}
$$
代入 $H_{ii}$ 消去 $\operatorname{tr}(H G^2)$ 所涉及的三种方向，便得 (20)。沿 $p$ 直线引入的 $(D^{-1})''$ 项因一阶消去条件为零。

### 11.5 范数和有理证书

由极小点二阶条件 $\mathcal L''/2\ge\epsilon\|D^{1/2}B_1 t\|^2$，$H$ 不能为零。令 $A_-,A_+$ 分别为负、正特征值的绝对值之和。因为 $g_z\le A_+,\ -g_y\le A_-/4$，
$$
     A_+\le R_0 A_-,\qquad R_0=\frac{1+h/4}{1-\rho_+}.
$$
下面的检验保证 $\rho_+<1$，故 $A_->0$。置
$$
 \begin{gathered}
 n_z=m+j\sqrt w\,R_*,\qquad n_y=\sqrt u+d_*n_z,\\
 \lambda_*=\max\left(A+Cw-N,\
 \frac{A+Cw-N+\sqrt{(A-Cw+N)^2+4C^2\theta^2 w}}2\right) .
 \end{gathered}
$$
有 $0\le jN\le1$，故 $\|J_z\|\le n_z,\ \sqrt u\|J_y\|\le n_y$。将 (20) 在负特征空间的一组标准正交基上求和。使用 $\sum xx^\mathsf T\preceq L_*^2 I$，首行之和至多
$[-1+L_*^2(u+j q n_z^2)]A_-$。第二行中关于 $\alpha,\gamma$ 的二阶矩阵的正特征值之和为 $\lambda_*$，因为其左上元 $A>0$。这里要允许两个特征值都为正。由
$$
 \alpha=\sqrt u\,q_0^\mathsf T x,\qquad
 \gamma=\sqrt u\,e^\mathsf T x,\qquad
 \sqrt{\sigma}\,\beta=e^\mathsf T\operatorname{diag}(\zeta)x
$$
及 $q_0,e$ 正交，前一个二次型的和至多 $uL_*^2\lambda_*$。另由 Cauchy 不等式，
$\sum |P w\,\alpha\beta|\le u L_*^2 P\sqrt w\,m$。所以第二行之和至多
$L_*^2 w j^2(\lambda_*+P\sqrt w\,m) A_+$。

最后一行的第一项之和至多 $L_*^2\chi b n_y^2 A_+$。第二项用 $\|r\|\le1/2$、$\|H\|\le R_0 A_-$，再将两个线性泛函 $q_0^\mathsf T x$ 和 $r^\mathsf T H J_y x$ 配对求和，得上界 $L_*^2 h b n_y\sqrt u\,R_0 A_-$。最后一项用 $g_y\le0$ 舍去含 $h^2$ 的非正部分，其余至多 $L_*^2 u h A_-/4$。因为 $R_0\ge1$，只需验证
$$
 L_*^2\left\{u+j q n_z^2+
 R_0\left[w j^2(\lambda_*+P\sqrt w\,m)+
      \bar b(\chi n_y^2+h n_y\sqrt u)+u h/4\right]\right\}<1 .               \tag{21}
$$
这样 (20) 在负特征空间的和就严格为负，矛盾。

**闭区间外包。** 令 $s=\sigma/(1+\sigma)\in[0,1],\ t=|\theta|\in[0,1]$。
对 $P=0$ 的行以 $u,s,t$ 为变量，$0\le u\le1/5$。对 $P>0$ 的行，在 $s\le1/2$ 时也如此。当 $s\ge1/2$ 时改用 $w,s,t$，其中 $0\le w\le1$，再用 $u=w(1-s)/s$。两组都用 $w\le1-t^2$ 去掉不可能的部分。记
$$
 f_0=a+Bu+C t^2+P w,\quad
 F_1=f_0(1-s)+L s,\quad G_1=F_1+s.
$$
则
$$
 j=(1-s)/F_1,\quad j q=(1-s)/G_1,\quad
 1-q=s/G_1,\quad d_*=\frac{\sqrt{s(1-s)}}{2 G_1}.
$$
当 $L=0$ 时直接用 $j=1/f_0$ 和 $\rho=B w j^2$，避免 $s=1$ 处的形式分母。$L>0$ 时用
$\rho=s[(1-s)B u-Ls]/F_1^2$。有 $cT/K\le c\min(1,1/(K_0 u))$，据此同时外包 $\chi$ 和 $h$。对 $\lambda_*$ 的较大特征值部分，使用对角元和非对角元绝对值的上界，另与迹的上界取较大者。各平方根用 $2^{-40}$ 的整数倍向外包住。每个未被排除的闭盒均要求 $B_*>0,\ \tau<1,\ \rho_+<1$ 及 (21) 小于 $999/1000$。

[有理区间脚本](universal_geom_mixed_guard.py)按上式验证。初次检验时对 $\lambda_*$ 仅使用较大特征值，漏掉第二个可能为正的特征值。修正为正特征值之和后，旧 B 行的 $C=6,\ L=11/100$ 不能通过，表中已用新常数替换。[独立微分脚本](universal_geom_mixed_audit.py)先加负逆方向、再加正逆方向，直接用有理二阶展开核对 (18)、(19)、一阶消去及 (20)。

最终区间记录的 A 至 H 行共用 55,642 个叶盒，其中 4,160 个由方差范围排除。其余各盒满足严格界，故 (20) 与二阶必要条件矛盾，完成 (17) 的联合实现证明。最终微分记录核对 32 个矩阵、64 个有理方向。微分记录仅检验恒等式，参数全域的标量不等式使用区间记录。

## 12. 两个对比值时，组计数的整数方差下界已经足够

沿用第 5 节，记 $d=(D_i)$，$D=\operatorname{diag}d$，$T=\sum D_i$，$d^\mathsf T h=0$，
$$
 V=D-dd^\mathsf T/T-(Dh)(Dh)^\mathsf T,\qquad
 V_{ii}=p_i(1-p_i),\qquad \sum p_i=k\in\mathbb Z .
$$
假定 $0\le p_i\le1,\ 0<D_i\le1/2,\ \tau_i=1/T+h_i^2\le1$，且 $h$ 只在两非空组 $I,J$ 内分别取常值。记 $P_I=\sum_I p_i$，$v=\mathbf1_I^\mathsf T V\mathbf1_I$，$\phi(a)=\{a\}(1-\{a\})$。

**定理。** 在这些假设下，存在固定总数 $k$、均值 $p$、协方差 $V$ 的二元联合律，当且仅当
$$
                             v\ge\phi(P_I).                       \tag{22}
$$
因 $P_J=k-P_I$，两个组的整数下界相同。必要性是对组计数 $N_I$ 取 $\mathbb E[(N_I-\lfloor P_I\rfloor)(N_I-\lfloor P_I\rfloor-1)]\ge0$。下面证充分性。

若 $h=0$，直接用第 5 节末段的固定总数构造，$A=\sqrt T\ge1$。否则可翻号使较大幅度为 $M>0$，另一幅度为 $m\in(0,M]$。若某组 $T_g=\sum_g D_i<2v$，按第 6 节把较小端点扩大至 $M/(1+2TM^2)$。新参数满足两组系数均至少为新 $v$ 的两倍，新 $v=1/[4(1/T+M^2)]\ge1/4$，已由 (6) 解决。因此可设 $T_I,T_J\ge2v$。若 $v\ge1/4$ 用第 5 节。若 $v=0$，则两组交叉协方差为零，$P_I,P_J$ 都是整数，且 $\tau_g=1/T_g\le1$，分别使用固定总数构造再独立合并即可。

### 12.1 将小于四分之一的方差保持到饱和端点

余下 $0<v<1/4$。在每组取 $A_g=1/\sqrt{\tau_g}\ge1,\ c_i=D_i/A_g,\ S_g=\sum_g c_i$，则
$$
 c_i(A_g-c_i)=p_i(1-p_i),\quad c_i\le A_g/2,\quad
 S_g=\frac{A_g+\sqrt{A_g^2-4v}}2 .
$$
第 2 节的切片仍可在 $A_g=1$ 处停下。确切地说，把 (2) 中根式内的 $a_*^2$ 换为 $4v$，但参数域及停点仍取 $A_g\ge1$。证明只用 $S_g(S_g-A_g)=-v$、$S_g>A_g/2$ 和 $A_g>1$ 处的严格压缩。每组取全部上端点权重为 1，保持组内均值和。由第 5 节的跨组公式，独立混合两组时保留全部原始矩，因为保留了 $z_i=c_i/S_g$ 的期望，跨组原始矩为 $p_i p_j-v z_i z_j$。

于是只须处理 $A_I=A_J=1$，记
$$
 r=\frac{1+\sqrt{1-4v}}2\in(1/2,1),\qquad S_I=S_J=r .
$$
每个 $p_i$ 或为 $c_i$，或为 $1-c_i$，两者相等时任意选一类。前者称为小标签，后者称为大标签。两组内的小、大标签分别以 $(s,t),(w,z)$ 记 $c_i$ 总和，有 $s+t=w+z=r$。若某组的大标签数为 $l$，其均值和为 $l+s-t$ 或 $l+w-z$。由 (22) 可得
$$
 |s-t|\le1-r\quad\text{或}\quad |s-t|=r .
$$
第一种情形等价于 $s,t\le1/2$，第二种情形是一类为空。对 $w,z$ 也成立。

### 12.2 最多六个原子

令 $U_1,V_1,U_2,V_2$ 表示两组内选一个小标签、缺一个大标签的指示变量，均值依次为 $s,t,w,z$。其余小标签均不选，未缺的大标签全选。给定指示变量，各类中按 $c_i$ 的比例独立选择稀有事件的具体标签，空类不需要抽取。需满足的同组指示乘积期望为 $2st,2wz$。跨组的乘积期望是两个均值相乘后，同号乘 $(2r-1)/r$，异号乘 $1/r$。这是因为跨组协方差为 $-v c_i c_j/r^2$，且 $v=r(1-r)$。

整数 $a=s-t+w-z$ 只能是 $0,\pm1$。若 $a=0$，则 $(w,z)=(t,s)$。记 $q=st(2r-1)/r$。下面给出指示变量的联合概率。

| $(U_1,V_1,U_2,V_2)$ | 概率 |
|---|---|
| $(1,1,1,1)$ | $q$ |
| $(1,1,0,0)$ | $st/r$ |
| $(0,0,1,1)$ | $st/r$ |
| $(1,0,0,1)$ | $s^2/r-q$ |
| $(0,1,1,0)$ | $t^2/r-q$ |
| $(0,0,0,0)$ | $1-r+q$ |

这些概率和为 1。第四项为 $s(1-2t)$，第五项为 $t(1-2s)$，由上面的二择均非负。若 $a=1$，两组不能同时属于 $|s-t|,|w-z|\le1-r$ 的情形，因为 $2(1-r)<1$。交换组后只能是
$$
 (s,t,w,z)=(r,0,1/2,r-1/2).
$$
此时 $(1,0,1,1),(1,0,0,0),(0,0,1,0)$ 的概率依次取 $r-1/2,1/2,1-r$。若 $a=-1$，同时交换小、大两类即可。每个原子均有 $U_1-V_1+U_2-V_2=a$。逐列相加即得四个均值及所有指定乘积。类内的稀有事件互斥，按比例选具体标签后，原标签的同组异项协方差均为 $-c_i c_j$，跨组也正是目标值。结合 12.1 的混合，(22) 得证。

[有理数重算](universal_geom_two_group.py)在 $r$ 和各类总概率取 $1/160$ 的整数倍时，枚举了 3,720 个可行端点，覆盖三个有符号总数。另将部分端点展开成不等概率的具体标签，逐项检查 3,048 个带标签原子的总数和合成矩，见日志。程序纳入 $r=1$ 的退化情形，证明中已单独处理。

## 13. 所有未解预算都可直接拆为固定总数的二元变量

本节保留[水位构造](WATER_ONSET_ZH.md)的记号，取 $d\ge4,\ n\ge12,\ b=nE(d,n)$。令
$$
 \beta=b/n,\quad u=1-\beta,\quad \eta=1-b,\quad
 \theta=\eta/u,\quad g(t)=\frac{\eta-ut}{1-2t}.
$$
由[投影证明第 1 节](PROJECTIONS_ZH.md)有 $b>n/(2n-1)$，$0<\theta<1/2$，$(d+1)\theta\le n$。

**约化。** 对任意目标 $x_i\ge0,\sum x_i=n$，可以选取水位 $0\le\sigma\le u(1-\theta)$，按 $\tau=(\eta+\sigma)/(u+2\sigma)$ 截断
$$
 g_i=g(x_i)\quad(x_i\le\tau),\qquad g_i=-\sigma\quad(x_i>\tau),
 \qquad \sum_i x_i g_i=0 .
$$
每个正目标可拆成有限个二元标签，指定均值 $p_l$ 和参数 $D_l$，使
$$
 \sum_{l\in i}p_l=(1-g_i)x_i,\qquad \sum_{l\in i}D_l=bx_i,
 \qquad p_l(1-p_l)=D_l-\left(\frac1{bn}+\frac{g_i^2}{b^2}\right) D_l^2,
 \qquad 0<D_l<1/2.                                             \tag{23}
$$
所有 $c_i=1/(bn)+g_i^2/b^2$ 严格小于 1。若这些二元标签能实现第 12 节形式的协方差，取 $h_l=g_i/b,\ T=bn$，合并回原标签即得 $M=bQ(x)$。这一步只给出约化，仍须证明相应的联合实现性。

### 13.1 统一水位上界

记 $a=1-\theta$。由 $b=n(1-\theta)/(n-\theta)$ 直接得
$$
 \frac{b^2-\beta}{u^2}
 =\frac{(1-\theta)[n-(n+1)\theta]}{n-1}
 =a^2+\frac{a(1-2\theta)}{n-1}>a^2 .
$$
所以 $\sigma\le ua$ 即足以使全部 $c_i<1$，因为正的 $g_i$ 不超过 $\eta=u\theta<ua$。若 $2a^2\ge1$，则原有上界 $\eta/(1-2\theta)\le ua$ 已经足够。余下在 $\sigma=ua$ 处检验 $\sum x_i g_i\le0$，结合零水位处的非负性及连续性即可。

此时 $\tau=1/(1+2a)<1/2$。若没有高标签，用 $t g(t)$ 的凹性和 $n/(d+1)\ge\theta$ 即可。若至少有一个高标签，低标签数至多 $d$。每个低标签有
$$
 x_i(g_i+\sigma)
 =u(1+2a)\frac{x_i(\tau-x_i)}{1-2x_i}
 \le\frac u4\big(\sqrt{2a+1}-\sqrt{2a-1}\big)^2 .
$$
所以只须 $d[1-\sqrt{4a^2-1}/(2a)]\le n$。当 $d\le n$ 自动成立，否则等价于
$$
                          4a^2 n(2d-n)\ge d^2 .                \tag{24}
$$

当 $d\ge120$ 时，取合法的相邻分支 $p=10$，其无穷预算系数为
$$
 b_\infty=\frac{10(d-10)-\sqrt{10(d-19)(d-10)}}{9d}
 \ge \frac{10(d-10)-(19/6)(d-29/2)}{9d}
 \ge\frac{9191}{12960}>\frac1{\sqrt2}.
$$
该支有限预算系数 $b_p\ge b_\infty$，由[有限判定第 1 节](FINITE_REDUCTION_ZH.md)的导数式即得。由[相邻支等式 (4)](THRESHOLD_LIFT_ZH.md)，$b_p>p/d$ 时 $2b_p-1-b_p/n$ 随分支系数增大，故 $2b-1-\beta\ge2b_\infty-1$。于是 $2a-1=(2b-1-\beta)/u\ge2b_\infty-1$，得到 $2a^2\ge1$。

对余下的 $12\le n<d<120$，[整系数程序](universal_geom_water.py)令 $D=d-2p+1$，对每个合法的 $p$ 以整数平方根向上包住
$$
 \sqrt{pD[4n(d-p)(n-p)+pD]} .
$$
用 $p[2n(d-p)-D]$ 减去上界后除以 $2nd(p-1)$，取最大得到 $b$ 的下界，进而得到 $a=(n-1)b/(n-b)$ 的下界。记录中 3,524 个参数由 $2a^2\ge1$ 覆盖，余下 2,254 个由 (24) 覆盖，合计 5,778 个整数对，证明所需的水位上界。

### 13.2 拆分时无需对单个高标签的均值设上限

低标签直接取 $(p_l,D_l)=((1-g_i)x_i,bx_i)$，由 $g$ 的定义满足 (23)，且 $D_l<1/2$。对高标签，令 $c=(\beta+\sigma^2)/b^2<1$，写
$$
 D(v)=\frac{1-\sqrt{1-4cv(1-v)}}{2c},\qquad 0\le v\le1.
$$
该函数凹，$D(0)=D(1)=0$，$D(v)\le\min(v,1-v)$，$D(v)/v$ 递减，且 $D'(0)=1$。在截断点 $v_*=(1+\sigma)\tau$ 有 $D(v_*)=b\tau$，因为 $g(\tau)=-\sigma$，$b\tau<1/2$，相应的二次方程也迫使 $0<v_*<1$。

对高标签置 $p=(1+\sigma)x_i>v_*$。若 $p\le1$，则 $D(p)\le pD(v_*)/v_*=bx_i$。若 $p\ge1$，利用 $\sigma<b$ 和 $b>1/2$ 得
$$
 D(\{p\})\le\min(\{p\},1/2)\le p/3 < bp/(1+\sigma)=bx_i.
$$
中间的不等式在 $1\le p\le3/2$ 用 $p-1\le p/3$，在 $p\ge3/2$ 用 $1/2\le p/3$。因此取 $\lfloor p\rfloor$ 个 1 加一个尾数，总均值为 $p$，而 $D$ 之和至多为 $bx_i$。另一方面平分为足够多的 $L$ 份时，$L D(p/L)\to p>bx_i$。将前一个向量补零至相同长度，在二者间线性插值，连续性给出恰好满足两个总量的拆分。删掉零份。若低端取到了等号，只有 $p\le1$ 才可能，此时 $p<1$，故不会留下均值为 1 的份。每个正份均有 $D_l<1/2$。

### 13.3 完整覆盖一类非齐次轮廓

若水位下所有正的低目标相同，高标签数目与各自大小任意，则 (23) 的全部 $h_l$ 至多取两个值。只有一种时因加权和为零，直接用固定总数定理。两种时记共同低目标为 $t$，低组均值和 $P$，目标和 $X$，损失和 $H=X-P$。由水位平衡有 $g(t)\ge0$，故 $t\le\theta$。低组标签数至多 $d$，由[投影证明第 2 节](PROJECTIONS_ZH.md)有
$$
                         bX(1-X/n)-H^2\ge\phi(P).
$$
左侧正是第 12 节的 $v$。所以这些轮廓都存在同一个整数计数律给出 $M=bQ(x)$，包括 $v<1/4$ 的情形。正的低目标有多个不同值且高标签存在时，本推论没有给出一般解。

## 14. 三个不同的水位低目标可以在固定总量下同时变动

这里允许临时标签的参数离开水位曲线，但保持总数、二元对角及全部一阶和二阶矩的凸组合。本节给出局部定理。把这些变动一直延伸到可解边界仍是一个问题。

### 14.1 三个标签上的线性化

沿用第 12 节，固定 $T>1$，置 $H_i=D_i h_i$。只变动三个标签，保持它们各自的二元对角条件，并保持 $\sum p_i,\sum D_i,\sum H_i$ 三个总量。定义
$$
 X_i=(1-2p_i,\ T-2D_i,\ -2H_i),\qquad
 [X,Y]=X_1Y_1-X_2Y_2/T-X_3Y_3 .
$$
在方括号内下标指三个分量。二元对角条件等价于 $[X_i,X_i]=1-T$。固定总量等价于固定 $X_1+X_2+X_3$，这里下标重新表示标签。写 $G_{ij}=[X_i,X_j]$。三个对角元固定，行和是各 $X_i$ 的线性函数，故三个异项也都是仿射函数。例如 $2G_{12}$ 等于前两行异项和减去第三行异项和。又
$$
 G_{ij}=1-T-2p_i-2p_j+2D_i+2D_j+
          4(p_i p_j-D_i D_j/T-H_i H_j) .
$$
所以三标签内的原始异项矩以及它们与其余冻结标签的原始异项矩，全部都是三标签变量的仿射函数。

### 14.2 局部变动的充分条件

设三个 $X_i$ 线性无关，$B=G^{-1}$。假定每个 $B_{ii}\ne0$，写 $s_i=\operatorname{sign} B_{ii}$，令
$$
 C_{ij}=\begin{cases}s_i/B_{ij},&s_i=s_j,\\0,&s_i\ne s_j.\end{cases}
$$
二阶主子式 $B_{ii}B_{jj}-B_{ij}^2=(1-T)/\det G<0$，故分母有效，$C$ 的一阶和二阶主子式均严格为正。若 $s_i$ 有两种符号则已经有 $C\succ0$。

**三标签引理。** 若 $C\succ0$，则在上述固定总量和二元对角的约束内，任意充分小的欧氏球面上的点能凸组合出球心处的全部一阶和二阶矩，球心取给定的三标签参数。只需选用球面与约束集合相交的点。特别地，任何在球心严格成立的有限多个开条件都可保留。

**证明。** 取 $Y_i=\sum_j B_{ij} X_j$，有 $[Y_i,X_j]=\mathbf1_{i=j}$、$[Y_i,Y_j]=B_{ij}$。约束的微分满秩，因为若总量微分和三个对角微分间有线性关系，必有某个公共向量同时为三个 $X_i$ 的标量倍数，只能全为零。切空间恰由下式参数化，指标循环。
$$
 Z_i(\xi)=\xi_{i+1}Y_{i+1}-\xi_{i+2}Y_{i+2},\qquad \xi\in\mathbb R^3 .
$$
这给出三个线性无关切向，且 $\sum Z_i=0$、$[Z_i,X_i]=0$。取分解 $C=\sum_l\xi_l\xi_l^\mathsf T$。对任一 $i$，另两个标签记作 $j,k$，有
$$
 \sum_l[Z_i(\xi_l),Z_i(\xi_l)]
   =B_{jj}C_{jj}+B_{kk}C_{kk}-2B_{jk}C_{jk}=0 .               \tag{25}
$$
由光滑性，为每个 $Z(\xi_l)$ 取约束流形中的一条曲线，令 $\mathcal D$ 为沿这些曲线的二阶导数之和的一半。由 (25) 得 $[\mathcal D X_i,X_i]=0$，且 $\sum \mathcal D X_i=0$，即 $\mathcal D X$ 本身是切向。在任一约束内点极小值，梯度对所有切向为零。所以任意仿射函数加上 $-\epsilon\sum_i\|X_i\|_2^2$ 后，$\mathcal D$ 作用结果为 $-\epsilon\sum_{i,l}\|Z_i(\xi_l)\|_2^2<0$，与极小值矛盾。充分小的闭球内 $C\succ0$ 和其他开条件均保持，故最小值只能在球面上。令 $\epsilon\downarrow0$ 并用有限维分离，再用 14.1 的仿射性即得结论。这里 $\|\cdot\|_2$ 是普通欧氏范数。

### 14.3 全部水位低标签上的判据

对第 13 节任意三个不同的正低目标 $t_i$，令 $p_i=(1-g(t_i))t_i,\ D_i=b t_i,\ H_i=t_i g(t_i),\ T=bn$。此时三标签引理的条件自动成立。

先令 $A=-G/(T-1)$，其对角为 1。由 $[X_i-X_j,X_i-X_j]$ 直接展开得
$$
 A_{ij}=1+\frac{2\kappa(t_i-t_j)^2}{(T-1)(1-2t_i)(1-2t_j)}
       =1-q+q\cosh(\ell_i-\ell_j),\quad
 \ell_i=\log(1-2t_i),\quad q=\frac{\kappa}{T-1},\quad \kappa=2b-1-b/n .
$$
有 $0<q\le1/n$，因为 $b\le1$。$A$ 是三列 $1,\cosh\ell,\sinh\ell$ 用对角系数 $1-q,q,-q$ 形成的矩阵。三列线性无关，因为乘以 $e^{\ell_i}$ 后可逆地化为三个不同点的二次 Vandermonde 矩阵。故 $\Delta=\det A<0$，且 $X_i$ 线性无关。三个异项 $a=A_{12},b'=A_{23},c=A_{13}$ 都大于 1，故 $B_{ii}<0$。写 $R=(1/A_{ij})_{ij}$ 为逐项倒数。展开三阶行列式有
$$
 \det C=
 \frac{(T-1)^3\Delta^5 a^2(b')^2 c^2\det R}
 {(a^2-1)((b')^2-1)(c^2-1)(a-b'c)^2(b'-ac)^2(c-ab')^2}.
$$
因此只须 $\det R<0$。

令 $u(v)=1-q+q\cosh v$，$\psi(v)=\arccos(1/u(v))$。在 $v>0$ 上，
$$
 \psi'(v)=\frac{\sqrt{u(v)-1+2q}}{u(v)\sqrt{u(v)+1}},
 \qquad
 \psi''(v)>0\quad\Longleftrightarrow\quad
 u(v)^2+(3q-1)u(v)+2q-1<0 .
$$
在全部所需的距离上，利用 $1-2\tau=\kappa/(1-\beta+2\sigma)$、$\tau<1/2$ 和第 13 节的水位上界得
$$
 1\le u(v)\le1+\frac{2q\tau^2}{1-2\tau}
 \le1+\frac{3}{2(T-1)}\le 1+\frac3{11}.
$$
最后一步用 $n\ge12,\ b>1/2$。上述二次式随 $u\ge1,q>0$ 递增，在 $u=14/11,q=1/12$ 时仍严格为负。故 $\psi$ 严格凸，且 $\psi(0)=0$。将三点按 $\ell_i$ 排序，得
$$
 \psi(\ell_3-\ell_1)>\psi(\ell_2-\ell_1)+\psi(\ell_3-\ell_2).
$$
三角度都在 $(0,\pi/2)$，故 $R_{13}<R_{12}R_{23}-\sqrt{(1-R_{12}^2)(1-R_{23}^2)}$，即 $\det R<0$。这证明了 $C\succ0$。

[三标签核验](universal_geom_triples.py)直接从二元对角参数生成 $X_i$，核对了 480 个水位三元组的曲率、行列式、切向和漂移消失。又检查了 816 个一般三元组，其中 626 个对角有两种符号，100 个全正，82 个全负且通过，另有 7 个全负未通过本判据和 1 个奇异，见记录。后两类未被视为反例。这个局部引理没有保证所取端点继续留在水位曲线上，也没有证明每条变动路径都能到达第 12 节的两组边界。

## 15. 极值支持的仿射交换余量与两坐标的标量上界

本节直接研究原极值。采用[联合驻点和交换不等式](ADJACENT_COUNTS_ZH.md)第 1 节的仿射无关支持、真实极值 $B=nC(d,n)$ 以及**同一份**最近计数律。以下 $x_i>0$，$\sum x_i=n$，计数为 $K_i$。置
$$
 \begin{gathered}
 \mu_i=\mathbb E K_i,\quad e_i=\mu_i-Bx_i,\quad
 R_i=\mathbb E[K_i(K_i-1)]=\kappa x_i^2-(1-2x_i)e_i,\\
 \beta=B/n,\quad\alpha=1+\beta,\quad
 \eta=1-B,\quad\gamma=\eta+\beta,\quad\kappa=2B-\alpha .
 \end{gathered}
$$
在以外心为原点、外接球半径为 1 的坐标中记顶点为 $z_i$。定义
$$
 m=\sum_i x_i z_i/n,\qquad v=1-\|m\|^2,\qquad
 D=\sum_i(K_i-x_i)z_i .
$$
由驻点方程和最近性，
$$
 \begin{gathered}
 \mathbb E[(K-x)(K-x)^\mathsf T]=B(\operatorname{diag}x-xx^\mathsf T/n),\\
 \mathbb E D=B m,\quad \mathbb E[K_i D]=B x_i z_i,\quad
 \|D\|^2=B n v \quad\text{在每个支撑原子上}.
 \end{gathered}
$$
特别地，$e_i\ge0$，对任意两个不同标签和 $a,c\ge0$ 有
$$
                  \mathbb E|aK_i-cK_j|\ge B(a x_i+c x_j).        \tag{26}
$$

### 15.1 每个目标标签一个仿射非负量

记 $u_j=1-\langle m,z_j\rangle$，$d_{ij}=1-\langle z_i,z_j\rangle$，$s=1-1/n$。则
$$
 G_j=u_j-Bv+\langle D,s z_j-m\rangle\ge0.
$$
事实上单份交换 $i\to j$ 的半代价差为 $d_{ij}-\langle D,z_i-z_j\rangle$，在 $K_i>0$ 时非负。乘以 $K_i/n$ 后对 $i$ 求和，利用 $\|D\|^2=B n v$ 就是上式。因此
$$
 \begin{aligned}
 \mathbb E G_j&=\gamma u_j-\beta,\\
 P_{ij}:=\frac{\mathbb E[K_iG_j]}{B x_i}
 &=\frac{\mu_i}{B x_i}(u_j-Bv)+u_i-\frac1n-s d_{ij}\ge0.
 \end{aligned}                                                  \tag{27}
$$
例如若 $K_i$ 是二元的，必有 $B x_i P_{ij}\le\gamma u_j-\beta$。令
$$
 a_i=\alpha x_i-\mu_i,\qquad
 \Delta=B-\sum_i(\mu_i-x_i)^2/x_i .
$$
由协方差半正定知 $\Delta\ge0$。有恒等式
$$
 \boxed{\quad \sum_i a_i P_{ij}=(u_j-Bv)\Delta/B .\quad}       \tag{28}
$$
取 $R=\sum_i a_i K_i/x_i$。由 $\sum_i a_i=B,\ \sum_i a_i z_i=0$ 得
$\mathbb E R=\Delta,\ \mathbb E[RD]=0$，故 $\mathbb E[R G_j]=(u_j-Bv)\Delta$。这就是 (28)。

当锚点 $0$ 满足 $u_0<Bv$，而其余 $a_i\ge0$ 时，
$$
                       (Bv-u_0)\Delta\le -B a_0 P_{00}.
$$
只要 $x_i\le\gamma/\alpha$，由 $R_i\ge0$ 和 $e_i\ge0$ 就有 $a_i\ge0$，这里假定 $B>n/(2n-1)$。对于任意符号，令 $r_-,r_+$ 为 $a_i/x_i$ 的最小值和最大值，由 (27)、(28) 有
$$
 r_- n(\gamma u_j-\beta)\le(u_j-Bv)\Delta\le r_+ n(\gamma u_j-\beta).
$$
这几条式子不需要猜测 $u_0-Bv$ 与其余标签的符号是否相反。

### 15.2 消去度量的交换界

对任意不同标签 $i,0$，记其目标为 $x=x_i,\ A=x_0$。不要求 $K_i$ 或 $K_0$ 只取相邻整数。则
$$
 \boxed{\quad
 2Bx+e_i-R_i-\eta\ \le\
 \frac{2Bx}{A+x}+
 \sqrt{B\left(\frac1{A+x}-\frac1n\right)
           \left(1-\frac{4BAx}{A+x}\right)} .\quad}              \tag{29}
$$
根号内两个括号均非负。该式与[几何判据第 18 节](FINITE_BRIDGE_ZH.md)的其他交换式可以同时使用。

**证明。** 由 (26) 和 $e_i,e_0\ge0$，任意实数 $a,c$ 都满足
$$
           \mathbb E|aK_i+cK_0|\ge B|-a x+c A|.
$$
异号时用 (26)，同号时取绝对值内的均值即可。左侧是紧凸集 $\{(\mathbb E[QK_i],\mathbb E[QK_0]):|Q|\le1\}$ 的支撑函数，其中 $Q$ 是支撑原子上的实函数。因此存在**同一个** $Q$ 使 $\mathbb E[QK_i]=-Bx,\ \mathbb E[QK_0]=BA$。置 $Z=B-\mathbb E Q$。对任意非负整数 $k$，
$$
              (1-Q)(k-1)\le k(k-1).
$$
代入 $K_i$ 取期望，得到 $Z\ge2Bx+e_i-R_i-\eta$。

在随机变量的 $L^2$ 内积下取
$$
 U=K_i/x-K_0/A,\qquad W=K_i+K_0-x-A .
$$
由误差矩知
$$
 \begin{aligned}
 \mathbb E[UW]&=0,&
 \mathbb E U^2&=B(1/x+1/A),&
 \mathbb E W^2&=B(A+x)(1-(A+x)/n),\\
 \mathbb E[QU]&=-2B,&
 \mathbb E[QW]&=(A+x)Z-2Bx .
 \end{aligned}
$$
用 $\mathbb E Q^2\le1$，先投影到 $U$ 即有 $4BAx\le A+x$。再投影到 $W$ 得
$$
 \left(Z-\frac{2Bx}{A+x}\right)^2\le
 B\left(\frac1{A+x}-\frac1n\right)\left(1-\frac{4BAx}{A+x}\right).
$$
若 $A+x=n$，则 $W=0$，仍有 $Z=2Bx/(A+x)$。结合 $Z$ 下界证明 (29)。

检验 (29) 时左边可写成
$$
                     2Bx-\kappa x^2+2(1-x)e_i-\eta .
$$
当 $x<1$ 时可直接代入 $e_i$ 的下界。另可将 (29) 两侧除以 $B$，在 $B\ge b>n/(2n-1)$ 时，若 $e_i\ge\kappa E$ 且 $E\ge0$，左侧下界为
$$
 2x-(2-1/n-1/B)x^2+2(1-x)(2-1/n-1/B)E+1-1/B.
$$
它随 $B$ 增大而增大，右侧随 $B$ 增大而减小。因此可在已知下界 $b$ 上直接做有理比较。若 $4bAx>A+x$，该参数已经单独排除。

### 15.3 对全部尾标签加总重复次数

取尾标签补零至 $d$ 个，记 $T=n-A,\ X=\max_{i\ne0} x_i,\ E=\sum_{i\ne0}e_i$。在[几何判据式 (34)](FINITE_BRIDGE_ZH.md)中对所有无序尾对求和。每个 $K_i\ge2$ 的原子至少有 $d-n+1$ 个空尾标签，故左端至少为 $(d-n+1)\sum R_i$。展开右端并代入 $R_i$ 可得
$$
 (d-n+1-2T)E+2(n-1)\sum_{i\ne0} x_i e_i
                    \ge\kappa\left[T^2-(n-1)\sum_{i\ne0}x_i^2\right].
$$
特别地，当 $\kappa>0$，
$$
 [d-n+1-2T+2(n-1)X]E\ge\kappa T[T-(n-1)X] .
$$
若右端为正，这也给出锚点的相对均值偏移 $(\mu_0/A)-1=(\eta T-E)/A$ 的上界。

[独立算术核查](universal_geom_exchange.py)从相邻两层的均匀尾计数、度量 $I+\rho\mathbf1\mathbf1^\mathsf T$ 直接计算原子上的交换代价。再按 $K_0/K_i$ 的顺序和逆序分别填充一维权重，在二者间插值得到 $Q$，核对 (27) 至 (29) 的每个等式及不等式。记录包含 158 组有理参数，其中 35 组出现锚端与尾端的 $u_j-Bv$ 异号。共核查 474 个有序标签对，其中 39 个被检验标签允许重复。这里对每个支线只使用其相邻层等号几何，无需该支线同时是全表的最大分支。

## 16. 在交换界中保留整数距离

沿用 15.2 的记号。写 $S=A+x,\ d_0=1-2x$，下式中的 $V_i$ 是标量，并非计数方差。
$$
 V_i=e_i+R_i=\kappa x^2+2xe_i,\quad
 \lambda=(1-\beta)x-\eta,\quad M=B S(1-S/n).
$$
对任意 $0<h<S/(2x)$，记 $r=\operatorname{dist}(S+h d_0,\mathbb Z)$。则
$$
 \boxed{\quad
 \left[2h(1-x)(S/x-2h)-r^2/2\right]V_i
                  \le M-2hS\lambda+d_0^2 h^2-r^2 .\quad}         \tag{30}
$$
当 $2h$ 为整数时，左侧方括号中的 $-r^2/2$ 可直接去掉。检验时若方括号非负，可代入 $V_i$ 的任一下界，例如 $\kappa x^2$。此时代入后的两边关于 $B$ 都是仿射的。也可取 $h=(j+1/2-S)/(1-2x)$ 使 $r=1/2$，但仍须满足 $h$ 的范围。

**证明。** 将 15.2 中的 $Q$ 在 $K_i=0$ 时改为 1。再给定原子，按条件均值 $Q$ 抽一个 $\{\pm1\}$ 值的符号，仍记为 $Q$。此时
$$
 \mathbb E[QK_i]=-Bx,\quad \mathbb E[QK_0]\ge BA,\qquad
 Z=B-\mathbb E Q\ge L:=2Bx+e_i-R_i-\eta .
$$
令 $H=K_i-(1-Q)/2$，它是非负整数，且
$$
            \mathbb E[H(H+1)]=\mathbb E[K_i^2+QK_i]=V_i .
$$
故 $\Pr(H=0)\ge1-V_i/2$。对 $W=K_i+K_0-S$ 有
$$
 \begin{aligned}
 \mathbb E[W(Q+2(K_i-x))]&\ge S(Z-2\beta x),\\
 \mathbb E[(Q+2(K_i-x))^2]&=1-4Bx-4\beta x^2+4xZ .
 \end{aligned}
$$
展开 $\mathbb E[(W-h(Q+2(K_i-x)))^2]$，其上界中 $Z$ 的系数为 $-2hS+4h^2x<0$。代入 $Z\ge L$，并用
$$
 L-2\beta x=\lambda+(1-x)V_i/x,\qquad
 1-4Bx-4\beta x^2+4xL=d_0^2+4(1-x)V_i
$$
可得上界 $M-2hS\lambda+d_0^2h^2-2h(1-x)(S/x-2h)V_i$。另一方面，被平方的量为
$$
 K_i+K_0-(S+h d_0+2hH).
$$
当 $H=0$ 时平方至少为 $r^2$，当 $2h$ 是整数时每个原子都有此下界。结合即得 (30)。整数化重算在第 15 节的有理样例上又逐原子检查 1,093 组整数距离、真实平方和上述上界之间的大小关系。

## 17. 用占用数限制大目标总量，允许在水位以下截断

第 17.1 节仍在第 15 节的真实极值 $B$ 上工作。第 17.2 节以后转回可用于构造上界的系数 $b\le B$，两个系数不必相等。本节提供可接入[有限几何判据第 19 节](FINITE_BRIDGE_ZH.md)的解析不等式。覆盖哪些整数对仍以实际核验为准。

### 17.1 大于截断点的目标超额

设尾部的每个目标都不超过 $U$，取任意 $0<M<U\le3/2$。假定 $\kappa=2B-1-B/n>0$，并写
$$
 c=B-\kappa(M+U)/2,\quad q=M(B-\kappa M/2),\quad a=3/2-U,\qquad
                 c>0,\quad 0<q<1 .
$$
记 $E_*$ 是超出 $M$ 的尾标签的 $e_i$ 之和的任一上界。总能取 $E_*=(1-B)n$，也可用较弱的 $(1-b)n$。则
$$
 \begin{split}
 D_M&=\sum_{\rm tail}(x_i-M)_+,\\
 cD_M&\le 1-q+
 \begin{cases}
 0,&E_*\le q,\\
 \displaystyle\max\left(0,-\frac12+\frac q{4E_*}
                           +\left(\frac1{4q}-a\right)E_*\right),&E_*>q.
 \end{cases}                                                     \tag{31}
 \end{split}
$$
一个较简单的上界是 $cD_M\le1-q+\max(0,1/(4q)-a)E_*$。

**证明。** 设超出 $M$ 的尾标签有 $m$ 个，$E$ 为这部分的 $e_i$ 之和。$m=0$ 时显然。记 $Y$ 为该组中非零计数的标签数的期望。由 $\mathbf1_{K_i>0}\ge K_i-K_i(K_i-1)/2$ 及 $x_i^2\le(M+U)x_i-MU$，
$$
 Y\ge \sum_{x_i>M}\big[Bx_i-\kappa x_i^2/2+(3/2-x_i)e_i\big]
 \ge cD_M+q m+aE ,
$$
其中求和只限于尾部。另一方面，由 (26) 有 $2\mathbb E\min(K_i,K_j)\le e_i+e_j$。对组内无序对求和，左端至少是占用数的二阶阶乘矩，故 $Y(Y-1)\le(m-1)E$。因此
$$
 cD_M\le\tfrac12+\sqrt{(m-1)E+1/4}-qm-aE .
$$
在所有实数 $m\ge1$ 上求右侧的最大值。若 $E\le q$，最大值在 1 处，因 $a\ge0$ 至多为 $1-q$。否则在 $\sqrt{(m-1)E+1/4}=E/(2q)$ 处取到，等于 $\tfrac12-q+q/(4E)+(1/(4q)-a)E$。此式关于 $E>0$ 凸，故在 $[q,E_*]$ 上只须验端点，即得 (31)。

若只知 $B\ge b$，在 $U\le1/(2b)$ 时 $q$ 随 $B$ 递增，$c$ 的下界可由 $B=b,1$ 两端的最小值给出。使用简单版时，以 $q$ 的下界和 $c$ 的正下界代入即可。也可把尾标签分成几个区间 $[L,U]$，其中 $L\ge M$，在每段取 $c=B-\kappa(L+U)/2$ 和 $q=cM+\kappa LU/2$。若各段的 $c>0,\ 0<q<1,\ U\le3/2$，同一证明适用。把简单版除以各段的 $c$ 后，可将常数项求和，将 $E$ 的系数取最大值乘总预算 $E_*$。

若尾标签补足至 $d$ 个，目标和为 $T$，由
$$
                       \sum_{\rm tail}(M-x_i)_+=d M-T+D_M       \tag{32}
$$
就得到下一节需要的上界。没有剔除锚点时把 $d,T$ 换成全部标签数和 $n$。

### 17.2 任意截断点上的切线不等式

现在用 $b$ 重新定义 $\beta=b/n,\ u=1-\beta,\ \eta=1-b,\ \theta=\eta/u$。取第 13 节的平衡水位，并可要求 $\sigma\le\eta/(1-2\theta)$。这两个上限可以同时满足，因为在两者中较小的上限处平衡函数也已经非正。令
$$
 \Lambda=u+2\sigma,\quad \tau=(\eta+\sigma)/\Lambda,\quad
 w=\frac{1-\sqrt{1-2\tau}}2,\quad F=\frac1b\sum_i x_i g_i^2.
$$
有 $\tau=2w(1-w),\ w\le\theta$。以下取包含全部低标签的一个集合，称为尾部，也允许保留高标签。由平衡关系
$$
 \sum_{\rm tail} x_i(g_i+\sigma)=n\sigma,\qquad
 \sum_{\rm tail} x_i(g_i+\sigma)^2=bF+n\sigma^2.
$$
对任意 $M>0$，设 $N_M\ge\sum_{\rm tail}(M-x_i)_+$。在 $[0,\tau]$ 定义
$$
 G(x)=\frac{\tau-x}{1-2x},\qquad r(x)=xG(x),\qquad f(x)=r(x)G(x).
$$
在 $\tau$ 右边三者均定为 0。于是 $g_i+\sigma=\Lambda G(x_i)$。任取 $0<t< M,\ t\le w$，写
$$
 D_*=r(t)+(M-t)r'(t),\quad
 a=-r(t)^2 G'(t)/D_*,\qquad
 c=G(t)+(M-t)r(t)G'(t)/D_*.
$$
因为 $r'(t)\ge0$，故 $D_*>0,\ a>0$。则
$$
 f(x)\le a(M-x)_++c r(x)\quad(x\ge0),\qquad
 \boxed{\quad bF\le\Lambda^2 a N_M+n\sigma(\Lambda c-\sigma).\quad} \tag{33}
$$

**证明。** 在 $[0,\min(M,\tau)]$ 上，差 $a(M-x)+c r(x)-f(x)$ 乘 $(1-2x)^2$ 是至多三次的多项式。在 $t$ 处函数值和一阶导数为零，故只须检查区间两端。零处等于 $aM>0$，若 $M\ge\tau$，另一端也非负。若 $M<\tau$，则
$$
 c-G(M)=
 \frac{(M-t)^2(1-2\tau)[\tau-2(1-\tau)t]}
 {(1-2M)(1-2t)^3 D_*}\ge0.
$$
最后一步用 $t\le w$ 及 $\tau-2(1-\tau)w=2w^2(1-2w)>0$。这也保证 $x\in[M,\tau]$ 时 $c\ge G(x)$。所以不等式在整个区间成立。相加后即得 (33) 的第二式。实际上当 $M<\tau$ 时，$r(x)/(M-x)$ 在 $[0,M)$ 严格递增，因而只要 $t\le\tau/[2(1-\tau)]$，$D_*>0$ 和上述证明仍然有效。

### 17.3 多个截断点共用一个有效目标

以下设 $F>0$ 且低标签数不超过 $d$，故 $\sigma>0$。对每个指定的 $M>0$ 令
$$
                 \bar N_M=\max\left(N_M,\frac{n(2M-\theta)_+^2}{4M\theta}\right).
$$
则对任意有限多个截断点，存在同一个 $0<\ell\le w,\ \ell<\theta$，使
$$
 \begin{gathered}
 bF\le n\sigma g(\ell),\qquad
 D_\ell=\frac{n\sigma}{\ell(g(\ell)+\sigma)}\le d,\qquad
 \sigma=\frac{D_\ell\ell g(\ell)}{n-D_\ell\ell},\\
                       D_\ell(M-\ell)\le\bar N_M\quad\text{对所有截断点}.   \tag{34}
 \end{gathered}
$$
特别地取 $M=\theta$ 时补量为 $n/4$，取 $M\le\theta/2$ 时补量为零。若直接用 (33) 则任何 $M$ 都不需要补量。

**证明。** 设 $R=n\sigma/\Lambda=\sum r(x_i)$。因为 $r$ 在 $w$ 处取最大值 $w^2$，存在唯一 $\ell_d\in(0,w]$ 使 $d r(\ell_d)=R$。在 (33) 中取 $t=\ell_d$，让 $M\to\infty$，只保留补零到 $d$ 个的低标签，取 $N_M=d M$。若 $\ell_d<w$，有 $a=O(1/M)$，而 $f(t)=a(M-t)+c r(t)$，故 $\sum f(x_i)\le R G(\ell_d)$。若 $\ell_d=w$，则所有低标签均为 $w$ 并恰有 $d$ 个，结论也成立。

当 $M>w$ 时需要确保 $\bar N_M r(w)\ge R(M-w)$。由 $\sigma/\Lambda=(\tau-\theta)/(1-2\theta)$，令 $y=\theta/w\in[1,2)$，有
$$
 \frac{R(M-w)}{n r(w)}=
 \frac{2-y-2\theta/y}{1-2\theta}\left(\frac{M y}{\theta}-1\right)
 \le(2-y)\left(\frac{M y}{\theta}-1\right)
 \le\frac{(2M-\theta)_+^2}{4M\theta}.
$$
第一步用 $1/y\ge2-y$，第二步用 $M>w>\theta/2$ 并对二次式配方。故每个 $M$ 在 $[0,\min(M,w)]$ 内都存在唯一 $t_M$ 满足 $\bar N_M r(t_M)=R(M-t_M)$，因为左侧不减，右侧严格递减。若 $t_M<M$，用 (33) 的切线及该等式便有 $\sum f(x_i)\le R G(t_M)$。若 $t_M=M$，必有 $N_M=0$，所有尾标签均不小于 $M$，由 $G$ 递减也成立。

取 $\ell$ 为全部 $t_M$ 和 $\ell_d$ 的最大值。它仍在 $(0,w]$，并满足 $\sum f(x_i)\le R G(\ell)$，等价于 $bF\le n\sigma g(\ell)$。因此 $\ell<\theta$。由 $r$ 在 $[0,w]$ 上递增，有 $D_\ell=R/r(\ell)\le d$。同样地 $R(M-\ell)\le\bar N_M r(\ell)$。最后用 $\ell<\theta$ 及 $d\theta<n$ 整理 $\sigma$，得 (34)。

[有理核对](universal_geom_cap.py)在 532 个参数组上重算切线、双重根和截断端点，在 6,916 个点上核对差值，另检验 756 个补量及 9,720 个占用数上包，见日志。

## 18. 给锚点和普通标签取不同的交换权重

下面只在真实极值 $B$ 上使用第 15 节的必要条件。记锚点为 $0$，目标为 $A$，尾目标总和为 $T=n-A$，尾标签补零到 $d$ 个。固定目标最大的尾标签 $i$，令 $x=x_i\in(0,1/2)$、$e=e_i$，以及
$$
 E=\sum_{j\ne0,i}e_j,\qquad R=\sum_{j\ne0,i}R_j .
$$
这里 $\kappa>0$。对任意 $w\ge1$，令
$$
 j_0=\lfloor2w\rfloor,\qquad
 \lambda_w=\frac{2(j_0-w)}{j_0(j_0-1)} .
$$
则 $0<\lambda_w\le1$，且有
$$
 \boxed{\begin{aligned}
 n\big[2(1-1/n)Bx-\kappa x^2-(1-B)\big]
   &\le [w(d-1)-2n(1-x)]e+\lambda_w R,\\
 R &\le \kappa x(T-x)-(1-2x)E .
 \end{aligned}}                                                    \tag{35}
$$
例如在 $2n(1-x)\ge d-1$ 时，取 $w=2n(1-x)/(d-1)$ 就完全消去 $e$，同时 $\lambda_w\le1$。这个选择允许锚点的期望计数远大于 1。

### 18.1 加权交换的证明

记 $I=\mathbf1_{\{K_i>0\}}$。对整数 $k\ge0$ 有
$$
 2(k-w)_+\le\lambda_w k(k-1).
$$
事实上 $k=0,1$ 时左端为零，在 $k\ge2$ 比较相邻的 $2(k-w)/[k(k-1)]$，前者较大当且仅当 $k+1\ge2w$。故 $j_0$ 达到最大值。对每个普通尾标签 $j\ne i$，由 (26) 得
$$
 2\mathbb E[I K_j]\le 2\mathbb E\min(w K_i,K_j)+\lambda_w R_j
                  \le w e+e_j+\lambda_w R_j.
$$
对锚点则用权重 $n-1$。当 $K_i\ge1$，总数恒等式保证 $K_0\le n-1$，所以 $I K_0=\min((n-1)K_i,K_0)$，无需任何重复项。合并并用 $\sum e_j=n(1-B)$ 得
$$
 2n\mathbb E I-2\mu_i
 \le \big[(n-1)+w(d-1)-1\big]e+n(1-B)+\lambda_w R.
$$
代入 $\mathbb E I\ge\mu_i-R_i/2,\ \mu_i=Bx+e,\ R_i=\kappa x^2-(1-2x)e$ 即是 (35) 的第一行。第二行逐个使用 $x_j^2\le x x_j,\ 1-2x_j\ge1-2x$。若有补零标签，(26) 的相应项仍成立。

### 18.2 另外两种控制剩余误差的方法

置 $q=1/B,\ r(q)=2-1/n-q,\ e'=e/B,\ E'=E/B$。锚点的一维误差矩给出
$$
 E'\ge(q-1)T-\sqrt{q A T/n}-e'.                                  \tag{36}
$$
因为 $\mu_0-A=(1-B)T-e-E$，而其绝对值至多为 $\sqrt{B A T/n}$。

另一种方法只用剩余 $d-1$ 个尾标签。其占用数均值记作 $Y$，第 17.1 节给出
$$
 Y/B\ge (1-r(q)x/2)(T-x)+(3/2-x)E',\qquad
                 Y(Y-1)\le(d-2)B E'.                              \tag{37}
$$
只知 $B\ge b$ 时，可从 $E_0=0$ 递推一个与 $q$ 无关的下界。若 $x\le u$，$T\ge T_-$，取
$$
 y_s=\big(1-(1-1/n)u/2\big)(T_--u)_++(3/2-u)E_s,\qquad
 E_{s+1}=\max\left(E_s,\frac{y_s(b y_s-1)}{d-2}\right).
$$
这里 $d>2$，第二项可向下取整到任意固定分母。若该项为正，$Y/B\ge y_s>1/b$，所以 $Y(Y-1)/B\ge y_s(b y_s-1)$，从而始终有 $E_s\le E'$。

### 18.3 同时消去真实极值和整段目标

记 $q_*=1/b,\ r_*=r(q_*)>0$。考虑 $2\le a\le A\le c\le n$，$0<z\le x\le u<1/2$。令
$$
 T_-=\max(z,n-c),\quad T_+=\min(du,n-a),\quad
 M=\max_{T\in[T_-,T_+]} T(n-T)/n .
$$
若 $T_->T_+$ 已矛盾，否则 $M$ 在 $n/2$ 或离它最近的端点取得。先用 (29) 与 $R_i\ge0$ 得
$$
 e'\le e_+=\min\left\{
 \frac{(1-1/n)u^2}{1-2u},
 \frac{\sqrt{(1/(a+z)-1/n)(q_*-4az/(a+z))}
       -2z+r_*z^2-1+q_*+2z/(a+z)}{2(1-u)}\right\}.               \tag{38}
$$
若 $a+z>n$、$4az>q_*(a+z)$ 或第二项的分子为负，可以立即排除。这里已用 $2x-r(q)x^2+1-q-2x/(A+x)$ 随 $q$ 递减，随 $A,x$ 递增。对 $x$ 的导数至少为 $2-2(1-1/n)x-2/a>0$。根号也逐项取上界。

另有 $e'\ge e_-=0$，在 $T_->(n-1)u$ 时由[有限几何证明式 (35)](FINITE_BRIDGE_ZH.md)可改用
$$
 e_-=\frac{r_* z[T_--(n-1)u]}{d-n+1+2(n-1)u-2T_-}.
$$
若在这个分支中分母非正，则已经矛盾。若 $e_->e_+$ 也一样。

取第 18.2 节的任一 $E_s$，记
$$
 E_-(q)=\max\{E_s,(q-1)T_--\sqrt{q_* M}-e_+\},\qquad
 L=w(d-1)-2n(1-u).
$$
对任意 $w\ge1$，下面的不等式是反例存在的必要条件
$$
 \boxed{\quad n[2(1-1/n)z-r_*z^2+1-q_*]
 \ \le\ L\begin{cases}e_+,&L\ge0,\\e_-,&L<0\end{cases}
 +\lambda_w\left[r_* u(T_+-z)-(1-2u)E_-(q_*)\right].\quad}         \tag{39}
$$
证明时先将 (35) 除以 $B$，保留实际的 $q$，其余按上面的区间取界。左侧关于 $x$ 递增，右侧第一项的系数用 $x=u$ 再根据符号处理 $e'$。第二项用 $E'\ge E_-(q)$。将右侧移到左边，关于 $q$ 的各段斜率至多为
$$
 -n(1-z^2)+\lambda_w[u(T_+-z)+(1-2u)T_-]
 \le -n(1-z^2)+n(1-u)<0.
$$
因此可以在整式中同时取 $q_*$。只要有一个权重使 (39) 失效，即可排除目标盒。这里对各段斜率的检查很重要，因为单独用 $r_*$ 上包重复总数并不成立。

### 18.4 原始预算上的检验

[检验器](universal_geom_guard.py)沿用[有限几何程序](finite_bridge_geometry.py)的分支下包、水位四次式、无大锚点情形及已有交换式。在可能存在大锚点时，用 (38) 先缩短最大尾目标区间，再检查 (39)。试用的权重包括 $1,3/2,2,3,\max(1,2n(1-u)/(d-1))$。外层锚点二分和内层最大尾标签分段都必须覆盖整个闭区间。一次失败只表示当前方法没有证明该区间。

固定 $d,n,z$ 后，这个检验的结论为 **水位已给出联合律，或者最大尾目标不超过 $z$**。若要把它用于整表，还需接上对应的核心联合律。下面 172 个预算的这一几何条件已全部通过有理检验。

| $d$ | $n$ | $z$ |
|---:|---:|---:|
| 50 | 31 至 45 | $2832/10000$ |
| 64 | 27 | $276/1000$ |
| 64 | 81 至 227 | $262/1000$ |
| 80 | 47 至 51 | $255/1000$ |
| 90 | 48 至 51 | $2487/10000$ |

### 18.5 接入原核心后的新增预算

以 [第四批联合区间](finite_bridge_anchor.csv) 为基准，把 $z$ 取为 $1-b/(1+b/n)$ 的向下外包。使用[有限几何证明第 20 节](FINITE_BRIDGE_ZH.md)的普通标签核心，还要求 $k_0\le n$，并逐一验证原核心或换支核心的参数区间。[预算检验程序](universal_geom_cells.py)在第 18.4 节的几何条件之后重新检查这些量。两批合计得到 **403 个相对第四批新增的预算，涉及 211 个维数**。其中 386 格使用原核心，17 格使用换支核心。这些格子已经接上对应的联合律，依赖第四批所用核心区间及其证明。与其他后续预算清单合并时仍需按 $(d,n)$ 去重。

| 搜索维数 | 新格数 | 举例 | 清单与重放 |
|---:|---:|---|---|
| 32 至 140 | 258 | $d=32,\ 15\le n\le20$，$d=68,\ 23\le n\le25$，$d=100,\ 30\le n\le31$ | [第一批](universal_geom_cells1.csv)、日志 |
| 141 至 512 | 145 | $d=150,\ 38\le n\le39$，$d=200,\ n=47$，$d=260,\ n=56$ | [第二批](universal_geom_cells2.csv)、日志 |

[独立算术检查](universal_geom_guard_audit.py)从整数原子重算 52,000 个加权逐点不等式和 14,568 个相邻层检验，其中 373 个被考察标签可重复，另有 2,055 个占用数样例和 28,512 个区间端点或中点检验。对两个清单共 403 格，另用根式符号和平方直接比较 $X$ 与正单纯形值、$k_0$ 范围及 $J$ 区间反解出的两个端点，见独立复核。全部几何区间由上表两份重放负责。

~~~text
python -B universal_geom_guard.py
python -B universal_geom_cells.py check universal_geom_cells1.csv
python -B universal_geom_cells.py check universal_geom_cells2.csv
python -B universal_geom_guard_audit.py
~~~

## 19. 从水位构造的失败反推尾目标离散度

第 18 节分别做水位检验和极值交换。本节把两者放在同一目标盒上使用。要点在于，若水位界尚不足以构造联合律，尾目标就可能被迫靠近其平均值。这时[有限几何证明式 (35)](FINITE_BRIDGE_ZH.md)中舍去的一项不能再随意取为零。

### 19.1 一个保留离散度的恒等式

水位检验可使用任意满足
$$
 \max\{n/(2n-1),(d+1-n)/d\}\le b<B,\qquad
 \kappa=2b-1-b/n>0
$$
的系数。记 $\eta=1-b,\ J=1-(2bn-1)^{-2}$。本节取第 13 节的水位，写 $g(y)=\eta-\kappa y/(1-2y)$。假设已满足[有限几何证明式 (39)](FINITE_BRIDGE_ZH.md)的拆分条件。若尚不能由该文式 (40) 完成构造，在真实极值上必须有
$$
       b F+\frac{(\eta+\sigma)^2}{b J}> b .
$$
由 $-\sigma\le g_i\le\eta,\ \sum x_i g_i=0$ 得 $bF\le n\eta\sigma$。故若 $s_0\ge0$ 满足
$$
        n\eta s_0+\frac{(\eta+s_0)^2}{b J}\le b ,
$$
则 $\sigma>s_0$。沿用第 18 节的盒 $a\le A\le c,\ z\le x\le u$，若 $a\ge2,\ u<1/2,\ s_0+g(u)\ge0$，则只有锚点在高组。令 $t=T/d,\ T=n-A$，记 $y_j$ 为补零后 $d$ 个尾目标，$h(y)=y g(y)$，则
$$
  A\sigma=\sum_j h(y_j),\quad bF=A\sigma^2+\sum_j y_jg(y_j)^2.
$$
对 $0\le y<1/2$，设 $D_t(y)=h(t)+h'(t)(y-t)-h(y)$。直接展开得
$$
 \boxed{\qquad
 D_t(y)=\frac{\kappa(y-t)^2}{(1-2t)^2(1-2y)},\qquad
 y[g(y)-g(t)]^2=(\eta-g(y))D_t(y).\qquad}                          \tag{40}
$$
因此 $D:=\sum_j D_t(y_j)=Tg(t)-A\sigma\ge0$，特别有 $g(t)>0$。令 $g_u=g(u)$。先用区间 $[g_u,\eta]$ 的割线，再独立使用 (40)，得到两个上界
$$
 \begin{aligned}
 bF &\le A\sigma^2+(\eta+g_u)A\sigma-\eta g_u T,\\
 bF &\le A\sigma^2+Tg(t)^2+(\eta-g_u-2g(t))D \\
    &= A\sigma^2+(2g(t)+g_u-\eta)A\sigma+T g(t)(\eta-g_u-g(t)).
 \end{aligned}                                                     \tag{41}
$$
后一式同时给出以下离散度控制
$$
             \mathcal V=\sum_j(y_j-t)^2\le(1-2t)^2D/\kappa.          \tag{42}
$$
这里，即使 $g_u$ 为负也可以使用两条上界。

### 19.2 将上界换成 $\sigma$ 的下界

取 $T\in[l,r]=[\max(0,n-c),\min(du,n-a)]$，$g_-= \max(0,g(r/d)),\ g_+=g(l/d)$，故 $g_-\le g(t)\le g_+$。若 $g_+\le0$，该盒已经排除。对 (41) 第一式，用 $T=l,r$ 的较大常数项。对第二式，$\sigma$ 的一次项用 $g_+$，最后一项先在 $[g_-,g_+]$ 上最大化 $y(\eta-g_u-y)$，再将此最大值乘 $l,r$ 后取大。两式中 $A$ 取 $a,c$ 都检验。加上 $(\eta+\sigma)^2/(bJ)-b$ 后，每一式都得到两个开口向上的二次式，它们之中至少有一个在真实 $\sigma$ 处为正。

从 $s_0$ 开始。若一对二次式在当前 $s_0$ 处都非正，则 $\sigma$ 严格超过两式较大根中较小者。将该数向下取整后可提高 $s_0$。依次对 (41) 的两行这样处理，记最终下界为 $s_-$。再取 $h$ 在 $(l+r)/(2d)$ 处的切线，在 $l/d,r/d$ 上的较大值乘 $d$ 得 $W\ge Tg(t)$。若 $W\le a s_-$，则该盒不可能。否则 (42) 给出
$$
             \mathcal V\le V_*=(1-2l/d)^2(W-a s_-)/\kappa .
$$
此外，单个最大目标 $x\ge z$ 已保证 $\mathcal V\ge d(z-r/d)_+^2/(d-1)$，因为其余 $d-1$ 项的偏差之和是 $t-x$。

### 19.3 恢复求和交换式中遗漏的正项

现在回到真实极值 $B$，记 $\kappa_B=2B-1-B/n,\ f_j=e_j/\kappa_B,\ Z=\sum_{\rm tail} f_j$。水位仍使用前面的 $b$。特别有
$$
 0\le f_j\le\frac{y_j^2}{1-2y_j},\qquad
 Z\le Z_+=\frac{\eta r-a s_-}{\kappa}.
$$
因为 $R_j\ge0$，而 $\sum y_j^2/(1-2y_j)=(\eta T-A\sigma)/\kappa$。以下取 $n<d$，并可把 $l$ 增大到 $\max(l,z)$。令
$$
 H=d-n+1+2(n-1)u-2l>0,\qquad
 Z_-=\frac{[(1-(n-1)/d)l^2-(n-1)V_*]_+}{H} .
$$
若 $H\le0$ 则本检验跳过。将第 15.3 节第一条求和不等式除以 $\kappa_B$，用 $\sum y_j^2=T^2/d+\mathcal V$ 即得 $Z\ge Z_-$。因 $0\le f_j\le u^2/(1-2u)$，
$$
 \sum (f_j-Z/d)^2\le U_*=\frac{u^2}{1-2u}Z_+-\frac{Z_-^2}{d}.
$$
出现 $Z_- > Z_+$ 或 $U_*<0$ 即矛盾。否则
$$
 \begin{split}
 \sum (x-y_j)y_j&=T(x-t)-\mathcal V
              \ge L_0=\left[\min_{T=l,r} T(z-T/d)-V_*\right]_+,\\
 \sum (x-y_j)f_j&=(x-t)Z-\sum(y_j-t)(f_j-Z/d)
              \ge L_1=\left[(z-r/d)_+ Z_- - \sqrt{V_* U_*}\right]_+ .
 \end{split}                                                       \tag{43}
$$
两式能取正部是因为 $x$ 为**最大**尾目标。

在[有限几何证明第 18.1 节](FINITE_BRIDGE_ZH.md)对固定 $i$ 求和时，保留右端的
$$
 \sum_j (x-y_j)^2=x(dx-T)-\sum_j (x-y_j)y_j,
 \qquad -2\sum_j (x-y_j)e_j .
$$
代入 $R_i=\kappa_B x^2-(1-2x)e_i$ 整理得
$$
 [d-n+1+2(n-1)x-2T] f_i
 \ \ge\ x[T-(n-1)x]+\sum_j(x-y_j)(y_j+2f_j).
$$
由 (43) 与第 18 节的 $e_+\ge e_i/B$，得到整盒必须满足的条件
$$
 \boxed{\quad H e_+\ge (2-1/n-1/b)
        \left[\min_{x=z,u}x(l-(n-1)x)+L_0+2L_1\right].\quad}       \tag{44}
$$
这里可把 $e_+$ 中的 $b$ 和 (44) 右侧的 $b$ 进一步向下取整，只须保持 $2-1/n-1/b>0$。若方括号非正，(44) 自动成立。证明全程在构造水位和真实极值两套系数之间保留了 $\kappa,\kappa_B$ 的区别。

[加强检验器](universal_geom_spread.py)只在第 18 节检验尚未通过的目标盒上尝试本节条件。构造水位取 $b=\max\{b_-,(d+1-n)/d\}$，其中 $b_-$ 是原几何程序的分支向下外包。原程序的 $\theta_+$ 正好等于此 $b$ 对应的 $\theta$，而 $1-b_-/n\ge1-b/n$，故沿用原程序的拆分与水位上界仍然有效。

## 20. 一个逆方向时把二次项合成同一条线性泛函

第 11 节处理两个异号的逆方向。若只保留正号方向，可以把二阶导数中三项合并，利用它们对同一个一阶导数的依赖。这样允许更低的总对角质量和更大的方向强度。

### 20.1 结论

取第 11 节的固定总数输入，$T=\sum D_i\ge12/5,\ 0<D_i\le1/2$，在零和空间上
$$
 V^{-1}_{\mathcal H}=D^{-1}+XX^\mathsf T,\qquad
 \bar X=d^\mathsf T X/T,\quad \sigma_X=\sum D_i(X_i-\bar X)^2 .
$$
仍要求 $V\mathbf1=0,\ V_{ii}=p_i(1-p_i)$，$0<p_i<1,\ \sum p_i=k\in\mathbb Z$。记
$$
 (a,B,C,P)=(7/5,7,9/2,9/5).
$$
若存在实数 $l$ 满足
$$
 \boxed{\quad (a+B/T)\max_i |X_i-l|^2+C(\bar X-l)^2+(P/T)\sigma_X\le1,\quad}  \tag{45}
$$
则存在给定均值、协方差和固定总数的二元联合律。

### 20.2 参数、边界和导数

沿用 11.2 至 11.5 的参数，令 $f=L=0$，故 $\chi=h=0,\ b=\bar b=1$，本小节的 $b$ 仅为第 11 节的求逆记号。设 $|z_i|\le1$，写
$$
 u=1/T,\quad \theta=d^\mathsf T z/T,\quad \zeta_i=z_i-\theta,\quad
 \sigma=\sum D_i\zeta_i^2,\quad w=\sigma/T,\quad
 F=a+Bu+C\theta^2+P w,\quad j=1/F,\quad q=(1+j\sigma)^{-1}.
$$
与第 11 节相同，(45) 可以写成 $X-l\mathbf1=\sqrt j z$。当 $X$ 为常量时直接用固定总数结论。设 $m=1+|\theta|$，则
$$
 \tau=u+jq m^2\le u+\frac1{a+Bu}+\frac1C<1
$$
在 $0\le u\le5/12$ 成立，最后一步检查凸函数的两个端点即可。若
$$
                    F\ge4/[1-(u/(2-u))^2],                         \tag{46}
$$
则 $j(\operatorname{osc} z)^2\le 1-(2T-1)^{-2}$，由第 10.1 节第二条直接成立。这里 $h_i=\sqrt{jq}\,\zeta_i$，从而 $\max_i(1/T+h_i^2)\le\tau$，且 $1-\sum D_i h_i^2=q$。当 $u=5/12$ 时 (46) 总成立。因此紧集下边界、$D_i=0$ 的归纳以及内点必有 $\sigma>0$ 的论证均与第 11 节相同。对 $D_i=1/2$ 用 $\tau<1$ 排除。

用第 11 节的 $q_0,e,\alpha,\beta,\gamma,x$。以下 $\ell$ 是向量，与 (45) 的实数 $l$ 区分。记 $v=\theta^2+w=d^\mathsf T(z_i^2)_i/T$，
$$
 \ell_i=q_{0,i}\big[P(z_i^2-v)+2(C-P)\theta\zeta_i\big],
 \quad M=P\sqrt{v(1-v)}+2(C-P)|\theta|\sqrt w,\quad
 R=\sqrt{(Bu)^2+M^2}.
$$
有 $\ell^\mathsf T q_0=0$ 且 $\|\ell\|\le M$，因为 $0\le z_i^2\le1$。用 $z_i^2-v=\zeta_i^2-w+2\theta\zeta_i$，有
$$
 F'=(Bu+P w)\alpha-2C\theta\sqrt w\,\gamma-Pw\beta
    =\sqrt u\,(Bu q_0-\ell)^\mathsf T x .                         \tag{47}
$$
因此 $\sqrt\sigma |F'|\le\sqrt w R\|x\|$。第 11.3 节的雅可比估计可用
$$
 \begin{gathered}
 A_*=[2\sqrt{1-\tau}(1+\sqrt{1-\tau})]^{-1},\\
 K_+=\min\{\tau,\ u[1+2(1-q)]+j q(1-q)m^2\},\\
 B_*=1-A_*[K_+/8+m(jq)^2\sqrt w R],\qquad L_*=1/B_* .
 \end{gathered}
$$
在同一导数中，$J_z x=\operatorname{diag}(\zeta)x+j\sqrt{\sigma}\,e F'$。把 (47) 与 11.5 的原估计合并得
$$
 \|J_z\|\le n_z=m+j\sqrt w\,\min\{R,\sqrt{(Bu+P w)^2+4C^2\theta^2w}\}.
$$

### 20.3 二阶上界

一阶消去条件给出 $\operatorname{tr} H=\rho g_z,\ \rho=B w j^2,\ g_z\ge0$。在 (20) 的第二行有恒等式
$$
 (Bu+P w)\alpha^2-2C\theta\sqrt w\,\alpha\gamma
 +(C-P)w\gamma^2-Pw\,\alpha\beta
                  = \alpha F'+(C-P)w\gamma^2 .
$$
由 (47)，$\alpha F'/u$ 关于 $x$ 的二次型为 $Bu(q_0^\mathsf T x)^2-(q_0^\mathsf T x)(\ell^\mathsf T x)$。它的正特征值之和等于 $(Bu+\sqrt{(Bu)^2+\|\ell\|^2})/2$。故整行方括号的正特征值之和至多为
$$
              u\lambda_*,\qquad \lambda_*=(Bu+R)/2+(C-P)w.
$$
仍按 11.5 在负特征空间上求和。因 $\sum xx^\mathsf T\preceq L_*^2 I$，只需
$$
 \rho<1,\qquad B_*>0,\qquad
 \boxed{\quad L_*^2\left[u+j q n_z^2+
                 \frac{w j^2\lambda_*}{1-\rho}\right]<1 .\quad}     \tag{48}
$$
这些条件保证 $H$ 必有负特征值，且相应方向的二阶导数之和严格负，矛盾。

[精确区间程序](universal_geom_centered.py)取 $s=\sigma/(1+\sigma)$，在 $s\le1/2$ 用 $(u,|\theta|,s)$，在 $s\ge1/2$ 用 $(w,|\theta|,s)$，两侧用 $w+\theta^2\le1$。两个图中都可写 $jq=(1-s)/[(1-s)F+s]$ 与 $1-q=s/[(1-s)F+s]$，另用 $q(1-q)\le1/4$。若整盒满足 (46) 则无需检验 (48)。根式以 $2^{-48}$ 网格向外取整。结果共 5,379 个叶盒，其中 872 个直接排除，最大深度 20。剩余各盒上 (48) 的左侧小于 $24974367/25000000$，定理得证。

### 20.4 用于水位

恢复第 19 节的水位系数 $b$ 与能量 $F=\sum x_i g_i^2/b$。这时固定总数的总对角质量是 $T_D=bn$，并非尾目标总和。若 $T_D\ge12/5$，则除了原有的水位检验，还可用
$$
 \boxed{\quad
 \left(1+\frac{P}{T_D}\right)b F+
 \frac{(a+B/T_D)(\eta+\sigma)^2+C(\eta-\sigma)^2}{4b}\le b.\quad}   \tag{49}
$$
事实上此式保证 $F<1$。在二元拆分后用 $X_i=g_i/(b\sqrt{1-F})$，有 $\bar X=0,\ \sigma_X=F/(1-F)$。在 (45) 中取 $l=(\eta-\sigma)/(2b\sqrt{1-F})$ 即得。

将 (49) 左侧减 $b$ 后除以 $1+P/T_D$，可写成 $bF+H\sigma^2+J_1\sigma+J_0$，其中 $H>0$。在第 19.2 节做相同的开口向上二次式检验。还可直接沿用[有限几何证明第 19.3 节](FINITE_BRIDGE_ZH.md)的四次式检验，用 $n\sigma g(\ell)$ 上包 $bF$，再对 $\sigma$ 取闭区间两端。因二次式凸，只须检查零点 $J_0\le0$ 与四次式给出的上界端。一次系数 $J_1$ 可为负，不需要假设关于 $\sigma$ 单调。[水位程序](universal_geom_center_guard.py)同时保留了原有判据和 (49)。

### 20.5 第三批预算

在第 18.5 节两份清单和第四批联合区间之外，[第三批搜索与重放](universal_geom_center_cells.py)给出[另 91 个预算](universal_geom_center_cells1.csv)，涉及 79 个维数，其中 87 格用原核心，4 格用换支核心。新增格包括 $(32,14),(50,18),(68,22),(100,29),(140,36)$，见重放日志。三批相对第四批联合区间共新增 494 个不同的预算，其他后续方法也可能独立证明其中一些格子。

## 21. 由方向的原始二阶矩调节中心代价

### 21.1 固定总数判据

沿用第 20.1 节的固定总数模型，这次取 $T\ge5/2$，记
$$
 (a,B,C,P,d_0,r)=(4/3,19/2,5,5/4,3/2,5/4).
$$
对任意实数 $l$，设 $Y\ge\max_i|X_i-l|^2,\ Y>0$，以及
$$
 v_0=\frac{\sigma_X/T+(\bar X-l)^2}{Y}.
$$
则下列条件保证存在对应的固定总数二元联合律
$$
 \boxed{\quad (a+B/T^r)Y+\frac PT\sigma_X+
       \left(P+\frac{C-P}{1+d_0 v_0}\right)(\bar X-l)^2\le1.\quad}   \tag{50}
$$
当 $X$ 为常量时本来就可实现。中心系数至多为 5，在 $v_0=1/2$ 时为 $95/28$。

### 21.2 参数化

仍取 $|z_i|\le1$ 并沿用第 20 节的 $\theta,\zeta,\sigma,w,u,m,q_0,e$。这次用
$$
 v=\sum D_i z_i^2/T=w+\theta^2,\quad
 C_0=\frac{C-P}{1+d_0 v},\quad F=a+B u^r+P v+C_0\theta^2,\qquad
 j=1/F,\quad q=(1+j\sigma)^{-1}.
$$
令 $z=(X-l\mathbf1)/s$。当 $s^2=Y$ 时，$s^2 F$ 等于 (50) 左边。让 $s$ 增大，$s^2 F$ 连续增至无穷，故可取 $s\ge\sqrt Y$ 使 $X-l\mathbf1=\sqrt j\,z$。反过来，缩小 $z$ 时 $\lambda^2 j(\lambda z)$ 对 $\lambda>0$ 严格递增，因为
$$
 \frac{F(\lambda z)}{\lambda^2}=
 \frac{a+B u^r}{\lambda^2}+P v+\frac{(C-P)\theta^2}{1+d_0\lambda^2 v}
$$
严格递减。这保证一阶消去后仍有 $g_z\ge0$。

仍用 $\tau=u+jq m^2$，下文的闭盒检验在所有可行参数上给出 $\tau<1$，包括只用 (46) 的部分。当 $u=2/5$ 时 $a+B u^r\ge4/[1-(u/(2-u))^2]$。因此 §20 的紧集、边界和归纳步骤不变。

### 21.3 导数与新的秩一项

定义
$$
 U_i=q_{0,i}\zeta_i,\qquad W_i=q_{0,i}(z_i^2-v),\qquad
 A=rBu^r,\quad A_2=\frac{r+1}{2}A,\qquad
 t_*=\frac{d_0\theta}{1+d_0 v},\quad p_*=P-C_0\theta t_* .
$$
有 $U,W\perp q_0,\ \|U\|=\sqrt w,\ \|W\|\le\sqrt{v(1-v)}$。由 $d_0\theta^2\le d_0v$ 知 $P-(C-P)/4\le p_*\le P$，特别地 $p_*>0$。沿第 11.3 节的对角方向，设 $x_i=\sqrt{D_i} G_{ii}$，记
$$
 \begin{gathered}
 \alpha=\sqrt u\,q_0^\mathsf T x,\quad \Gamma=\sqrt u\, U^\mathsf T x,\quad
 \Xi=\sqrt u\, W^\mathsf T x,\quad
 \ell=2 C_0\theta U+p_* W ,\\
 M=2C_0|\theta|\sqrt w+p_*\sqrt{v(1-v)},\qquad R=\sqrt{A^2+M^2}.
 \end{gathered}
$$
则 $\theta'=-\Gamma,\ v'=-\Xi,\ u'=u\alpha$，故
$$
          F'=A\alpha-2C_0\theta\Gamma-p_* \Xi
             =\sqrt u\,(Aq_0-\ell)^\mathsf T x .                  \tag{51}
$$
一阶消去条件现在是
$$
 H_{ii}=\sigma j^2 g_z(A q_{0,i}^2-q_{0,i}\ell_i),\qquad
 \operatorname{tr}H=\rho g_z,\qquad \rho=r B u^{r-1} w j^2 .
$$
二阶求逆中的 $J_z x=\operatorname{diag}(\zeta)x+j\sqrt\sigma\,e F'$ 不变。直接用 (51) 得 $\|J_z\|\le m+j\sqrt w R$。另一方面，记 $\beta=e^\mathsf T G e$，则 $\Xi=w(\beta-\alpha)+2\theta\Gamma$，可将 $-p_* w\beta$ 部分并入 $(I-jp_* w e e^\mathsf T)\operatorname{diag}(\zeta)$，其范数至多为 $m$，因为 $0\le jp_* w\le1$。所以可用
$$
 n_z=m+j\sqrt w\min\big\{R,\sqrt{(A+p_* w)^2+4(C_0+p_*)^2\theta^2 w}\big\}.
$$
还可在 $\|J_z\|^2\le n_z^2$ 中将右侧与下式取小
$$
                  m^2+j^2 w R^2+2j\sqrt w(A\sqrt w+m M).
$$
这是展开 $J_z J_z^\mathsf T$ 后利用 $\operatorname{diag}(\zeta)q_0=U,\ \|\ell\|\le M$ 的结果。

沿 $D^{-1}$ 的直线，直接求导有
$$
 \theta''/2=\sum_i q_{0,i} U_i G_{ii}^2-\alpha\Gamma,\quad
 v''/2=\sum_i q_{0,i} W_i G_{ii}^2-\alpha\Xi,\quad
 u''/2=u(\alpha^2-q_0^\mathsf T G^2 q_0).
$$
又 $H_0(\theta,v)=P v+C_0\theta^2$ 的二阶微分除以 2 为 $C_0(d\theta-t_*\,dv)^2$。因此
$$
 F''/2=-\sum_i (A q_{0,i}^2-q_{0,i}\ell_i)G_{ii}^2
          +\alpha F'+(A_2-A)\alpha^2+C_0(\Gamma-t_* \Xi)^2.
$$
代入 11.4 的求逆公式，第一项与 $\operatorname{tr}(H G^2)$ 消去。于是二阶式为
$$
 \frac12\mathcal L''=t^\mathsf T Ht-u x^\mathsf T Hx-jq(J_z x)^\mathsf T H(J_z x)
 +\sigma j^2 g_z\big[\alpha F'+(A_2-A)\alpha^2+C_0(\Gamma-t_* \Xi)^2\big].
$$
与 20.3 相同，方括号的正特征值之和至多为 $u\lambda_*$，其中
$$
 \lambda_*=\frac{A_2+\sqrt{A_2^2+M^2}}2+
               C_0\left(\sqrt w+|t_*|\sqrt{v(1-v)}\right)^2 .
$$

### 21.4 更紧的雅可比界

这里仍用 11.3 的 $P_0,E,K_1,B_0$。因负逆方向为零，$K_1\succeq0$。取
$$
 K_+\ge\|K_1\|,\qquad
 A_*=[2\sqrt{1-\tau}(1+\sqrt{1-\tau})]^{-1},\quad
 Q_*=m(jq)^2\sqrt w R,\quad B_0'=1-A_*(K_+/8+Q_*).
$$
可取 $K_+=\min\{\tau,u[1+2(1-q)]+j q(1-q)m^2\}$，其中还可用 $q(1-q)\le1/4$。与 20.2 相同，由 (51) 知 (19) 的最后一个非零余项可以写成 $D y$，其中 $\|y\|\le Q_*\|x\|$。因此对任意满足微分方程的 $t,x$，有 $\|t\|\ge B_0'\|x\|$。

令 $\mathcal D=P_0^{-1}D$，则 $0\preceq\mathcal D\preceq A_* I$。不妨设 $\|x\|=1$，记 $h=x^\mathsf T\mathcal D x$。设 $\tau_i=1/T+jq\zeta_i^2$，则用二元对角条件有
$$
 1-(E_{ii}/P_{0,ii})^2
   =\frac{4D_i(1-\tau_i)(1-D_i\tau_i)}{(1-2D_i\tau_i)^2}
   \ge4(1-\tau)\mathcal D_{ii}.
$$
故 $\|P_0^{-1}Ex\|\le1-2(1-\tau)h$。又 $\|K_1-K_+ I/2\|\le K_+/2$ 以及 $\|\mathcal D x\|\le\sqrt{A_* h}$。将 (19) 左乘 $P_0^{-1}$ 再与 $x$ 作内积，得到
$$
 1\le[1-2(1-\tau)h]\|t\|+
       (K_+/2+Q_*)\sqrt{A_* h}-(K_+/2)h .
$$
用 $\|t\|\ge\max(0,B_0')$ 处理负的 $h\|t\|$ 项，对 $\sqrt h$ 配方，即可在 (48) 中改用
$$
 L_*=\frac1{B_*},\qquad
 B_*=\max\left(B_0',1-
    \frac{A_*(K_+/2+Q_*)^2}{2K_++8(1-\tau)\max(0,B_0')}\right).      \tag{52}
$$
这个推导允许先固定任一 $K_+$ 上界，再统一代入分子和分母。对区间内的所有 $\tau,A_*,Q_*$ 同理可先统一选上界。只要 $B_*>0$，就同时得到对角雅可比可逆及 $\|x\|\le L_*\|t\|$。

### 21.5 水位中的代入

取第 20.4 节的 $l$ 和 $Y=(\eta+\sigma)^2/[4b^2(1-F)]$。在 $T_D=bn\ge5/2$ 时得到
$$
 \left(1+\frac P{T_D}\right)b F+
 \frac{(a+B/T_D^r)(\eta+\sigma)^2+
            [P+(C-P)/(1+d_0 v_0)](\eta-\sigma)^2}{4b}\le b,\qquad
 v_0=\frac{4bF/n+(\eta-\sigma)^2}{(\eta+\sigma)^2}.                \tag{53}
$$
此式保证 $F<1$。整个左端对 $F$ 严格递增。事实上其导数为
$$
 b+\frac1n\left[P-\frac{(C-P)d_0}{(1+d_0v_0)^2}
                        \frac{(\eta-\sigma)^2}{(\eta+\sigma)^2}\right]
 \ \ge\ b+\frac{P-(C-P)/4}{n}>0 .
$$
故即使使用依赖 $v_0$ 的中心系数，也能直接代入 $F$ 的上界。若只用常数 $C=5$ 上包中心系数，则可以沿用第 20.4 节的二次式和四次式。

### 21.6 全域验证和独立微分

[有理区间程序](universal_geom_adaptive.py)沿用第 20.3 节的两个坐标图，先在所有可行盒上验证 $\tau<1$，再按 (46) 及 (48) 处理。这里 $L_*$ 用 (52)，$\rho,\lambda_*,n_z^2$ 用本节的估计。四次根用两次向外取整的平方根包住，每次均取 $2^{-48}$ 网格。$v(1-v)$ 的上界在 $v$ 的区间内取离 $1/2$ 最近的点。$p_*$ 的上界使用 $|\theta|$ 的下端和 $v$ 的上端，$C_0$ 的上界用 $v$ 的下端。整盒先固定 $K_+$ 和 $Q_*$ 的上界，再配方求 (52)。精确记录给出 92,860 个叶盒，其中 8,192 个为空或满足 (46)，最大深度 26。其余盒在 (48) 中的左端均严格小于 $19979991/20000000$，完成 (50) 的证明。

[独立微分脚本](universal_geom_adaptive_audit.py)从对角逆矩阵加秩一校正后直接求协方差的二阶展开，在展开点选择有理四次根，再以四次方恒等式提升到二阶。第 20、21 节各用 9 个矩阵和 27 个方向，逐项检查雅可比、对角消去、迹与二阶式，均通过复核。这些微分用的矩阵只用于核对代数恒等式。

~~~text
python -B universal_geom_centered.py
python -B universal_geom_center_cells.py check universal_geom_center_cells1.csv
python -B universal_geom_adaptive.py
python -B universal_geom_adaptive_audit.py
~~~

## 22. 自适应水位、最小尾目标与第四批预算

### 22.1 保持二次式的中心系数

仍令 $T_D=bn\ge5/2$，取 $e>0$ 使全部 $g_i\in[-\sigma,e]$。开始时可用 $e=\eta$，若另有更好的上界就相应改变 (53) 中的中心 $l$ 和半径 $\sqrt Y$，即把 (53) 内出现的 $\eta$ 全部换成 $e$。这里不改变 $g$ 本身。取 $\sigma_+\ge\sigma$，$H\ge a+B/T_D^{5/4}$。当 $T_D+P\ge C$ 时令
$$
 v_*=\max\left(0,\frac{4b^2/(e+\sigma_+)^2-H}{T_D+P}\right),\qquad
 C_*=P+\frac{C-P}{1+d_0v_*}.
$$
否则取 $C_*=C$。以下常系数二次式足以保证 (53)
$$
 \boxed{\quad
 \left(1+\frac P{T_D}\right)bF+
 \frac{H(e+\sigma)^2+C_*(e-\sigma)^2}{4b}\le b .\quad}             \tag{54}
$$
的确，设 (54) 等号解为 $F_0$，则 $0\le F\le F_0<1$。当 $T_D+P\ge C$ 时，整理得
$$
 v_0(F_0)=\frac{4b^2/(e+\sigma)^2-H}{T_D+P}
 +\left(1-\frac{C_*}{T_D+P}\right)\frac{(e-\sigma)^2}{(e+\sigma)^2}
 \ge v_*.
$$
从而 (53) 在 $F_0$ 处的左边至多为 $b$，再用 21.5 节的单调性即可。若 $T_D+P<C$ 则直接上包中心系数即可。

[自适应水位检验](universal_geom_adaptive_guard.py)对 $T_D$ 连作两次向下开平方给出 $H$。程序把 (54) 改写为 $bF+h\sigma^2+j\sigma+k\le0$，与 (49) 和原始判据同用于 19.2 节的下界。对直接覆盖的四次式优先用原式，其次用 (54)，当 $12/5\le T_D<5/2$ 时其次用 (49)。具体地，令
$$
 G(t)=(1-b/n)(\theta-t),\quad D(t)=(A-Ct)(1-2t),\quad S(t)=NtG(t).
$$
这里 $N,A,C$ 是[有限水位四次式](FINITE_BRIDGE_ZH.md)的参数。代入 $\sigma=S/D$ 与 $bF\le n\sigma g(t)$，清分母后须检验
$$
 -nNt(A-Ct)G(t)^2-h S(t)^2-j S(t)D(t)-k D(t)^2\ge0
$$
在给定区间成立，并检验 $k\le0$。两端即给出整个允许的 $\sigma$ 区间，理由同第 20.4 节。

### 22.2 整数距离和真实误差同时使用

沿用第 19 节的目标盒 $A\in[a,c],\ x\in[z,u]$，$x$ 为最大尾目标。令 $q=1/b_-$，$r_B=2-1/n-q>0$。以 (44) 的方括号为 $W_0$，乘在 $e_+$ 前的正数为 $H_0$，则真实极值处 $e_i/B\ge E:=r_B\max(0,W_0/H_0)$。再记
$$
 L=a+z,\quad U=\min(n,c+u),\quad
 M=\max_{L\le S\le U}S(1-S/n),\qquad
 \lambda_-=(q-1/n)z+1-q .
$$
若 $L>U$ 已经矛盾。取 $0<h<L/(2u)$，并取 $\rho$ 为仿射式 $A+h+(1-2h)x$ 在整个盒内到整数的最小距离。则在左侧方括号非负时，必须有
$$
 \begin{split}
 &\left[2h(1-u)(L-2hu)-u\rho^2/2\right](r_B z+2E)\\
 &\hspace{12mm}\le M-2h\min\{L\lambda_-,U\lambda_-\}
                    +q h^2(1-2z)^2-\rho^2 .                      \tag{55}
 \end{split}
$$
当 $2h$ 是整数时，可删去左侧的 $-u\rho^2/2$。证明时在第 16 节先用 $\rho^2\Pr(H=0)$ 作为平方期望的下界，再用 $\Pr(H=0)\ge1-V_i/2$。因此 (30) 可把距离换成 $\rho$，不需要假设 $V_i\le2$。将其除以 $B$，用
$$
 V_i/(Bx)\ge r_B z+2E,\quad \lambda/B\ge\lambda_-,\qquad
                     1\le1/B\le q
$$
即得 (55)。程序中选几个 $h$ 的有理候选，只影响检验成功率。

### 22.3 由离散度再估两个端点

用 19.2 节的 $V_*$，令 $l\gets\max(l,z)$，$g_0=(z-r/d)_+$。最大尾目标对 $\mathcal V$ 的贡献至少为 $g_0^2$，故 $\mathcal V\ge g_0^2$，而任一尾目标至少为
$$
             m=\max\left(0,l/d-\sqrt{V_*-g_0^2}\right).             \tag{56}
$$
这是因为只需估最小尾目标。当最大和最小相同时，$g_0=0$，结论仍成立。若 $m>0$，可在 (54) 中用 $e=g(m)$，若 $e\le0$ 则已与 $A\sigma>0$ 矛盾。把新的 (54) 加到 19.2 节的下界步骤即可更新 $V_*$，原 $g$ 的定义和 (41) 始终使用 $\eta$。程序将 $m$ 向下舍至 $1/4096$ 的倍数，至多回代三次。

另令 $f_{\max}(y)=y^2/(1-2y)$。因 $0\le f_j=e_j/\kappa_B\le f_{\max}(y_j)$，且
$$
 \sum f_{\max}(y_j)=(\eta T-A\sigma)/\kappa\le Z_+,\qquad
 0\le f_{\max}'(y)\le L_f=2u(1-u)/(1-2u)^2\quad (0\le y\le u),
$$
对 $f_{\max}$ 用两两差平方和恒等式，得到
$$
 \sum f_j^2\le S_2:=\min\left\{\frac{u^2 Z_+}{1-2u},
                   \frac{Z_+^2}{d}+L_f^2 V_*\right\},\qquad
 U_*=S_2-Z_-^2/d .
$$
若 $U_*<0$ 则矛盾。否则由 Cauchy 不等式，$\sum y_j f_j\le (T/d)Z+\sqrt{V_*U_*}$。将此代入第 15.3 节第一式并除以 $\kappa_B(d-n+1)$，得
$$
 (1-2T/d)Z\ge T^2/d-
        \frac{n-1}{d-n+1}\left(V_*+2\sqrt{V_*U_*}\right).
$$
因 $l\le T\le du<d/2$，换 $T$ 为 $l$ 后仍成立。以此更新 $Z_-$，再更新 $U_*$，即可用于 (43) 和 (44)。[最小目标检验](universal_geom_min_guard.py)至多做三轮，每一步都只用已证的界。

### 22.4 第四批清单

[第四批搜索与重放](universal_geom_frontier.py)在第 18.5、20.5 节的前三份清单和 [finite_bridge_anchor.csv](finite_bridge_anchor.csv) 之外，给出[另 555 格](universal_geom_frontier1.csv)，涉及 467 个维数。另跳过[水位起点](WATER_ONSET_ZH.md)的解析覆盖范围。552 格直接通过水位检验，余下 3 格用原核心接上几何检验。直接水位的行中 $h=0$ 表示正单纯形下界，正的 $h$ 表示相邻根，下三列留空。例子有 $(100,24),(300,55),(300,56),(512,83)$，见重放记录。四份清单合计 1,049 个互异预算，与其他后续方法统计时须取并集。

[独立复核](universal_geom_water_audit.py)不调用搜索代码，逐格用根式的符号和平方核对相邻分支、核心边界。对 552 个正单纯形水位格，取精确的 $b=(d+1-n)/d$，在五个点以原尺度计算 (54) 的清分母四次式，通过牛顿插值重构多项式，再用 Sturm 序列验证闭区间上严格正。还用 126 组有理输入的 3,593 个坐标检验 (40) 至 (42)、(56) 与误差平方和界。四份共涉及 481 个维数，476 格用原核心，21 格用换支核心，552 格用直接水位。记录中的有理样例仅用于复核恒等式及不等式，联合律定理的全域判据依赖第 20、21 节的区间证明。

~~~text
python -B universal_geom_frontier.py check universal_geom_frontier1.csv
python -B universal_geom_water_audit.py
~~~

## 23. 正负两个逆方向的加强判据

### 23.1 定理和线性边权的代入

设 $0<p_i<1,\ \sum p_i=k\in\mathbb Z$，$V\mathbf1=0,\ V_{ii}=p_i(1-p_i)$，$V$ 在 $\mathcal H=\mathbf1^\perp$ 上正定，且在该空间上
$$
 V_{\mathcal H}^{-1}=D^{-1}+XX^\mathsf T-YY^\mathsf T,\qquad
 0<D_i\le1/2,\qquad T=\sum D_i\ge T_0.
$$
仍记 $d=D\mathbf1,\ \bar X=d^\mathsf T X/T,\ \sigma_X=\sum D_i(X_i-\bar X)^2$。令 $K\ge\max(K_0,\min(k,m_0-k))$，$m_0$ 为坐标个数。取下表的一行。

| 行 | $a$ | $B$ | $C$ | $P$ | $c$ | $K_0$ | $T_0$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| A | $5/3$ | $8$ | $5$ | $2$ | $1/3$ | $10$ | $4$ |
| B | $9/5$ | $7$ | $5$ | $2$ | $9/20$ | $10$ | $4$ |
| C | $3/2$ | $43/5$ | $5$ | $9/5$ | $1/5$ | $12$ | $4$ |

若存在实数 $l$ 使
$$
 \boxed{\begin{aligned}
 (a+B/T^{5/4})\max_i|X_i-l|^2+C(\bar X-l)^2+(P/T)\sigma_X&\le1,\\
                   K(\operatorname{osc}Y)^2&\le c(1-T_0/T),
 \end{aligned}}                                                      \tag{57}
$$
则存在固定总数 $k$ 的二元联合律实现 $p,V$。

直接用于[线性边权](LINEAR_CLIQUE_ZH.md)时，设该文的
$$
 M=k\max_i x_i<1/2,\quad R=\max_i|r_i|<1/2,\quad
 E=(k-1)\sum_i x_i r_i^2,\quad
 d_\pm=1-M\pm(1-2M)R,\qquad q=M(1+2R)/(1+R).
$$
要求 $E<d_-$ 与 $M(1+R)/(1-q/k)\le1/2$。记
$$
 \begin{aligned}
 T_b&=k(1-M),& d_y&=(q/(1-q))^2,& X_e&=E/(d_--E),\\
 X_2&=\frac{(R/d_-+R/d_+)^2}{4(1-E/d_-)}+\frac{d_y}k,&
 l_2&=\frac{(R/d_--R/d_+)^2}{4(1-E/d_-)} .
 \end{aligned}
$$
若 $T_b\ge T_0$，以下即为充分条件
$$
 \boxed{\begin{aligned}
       (a+B/T_b^{5/4})X_2+C l_2+(P/T_b)X_e&\le1,\\
                      d_y\max(1,K_0/k)&\le c(1-T_0/T_b).
 \end{aligned}}                                                      \tag{58}
$$
式中允许把 $k$ 用其正下界替换，并将 $M,R,E$ 换成上界。后一说法对 $M,R$ 可直接从区间端点理解。函数
$$
        Z_i=\frac{r_i}{1-kx_i+(1-2kx_i)r_i}
$$
关于 $r_i$ 递增，绝对值关于 $kx_i$ 递增，所以 $Z_i\in[-R/d_-,R/d_+]$。取这个外包区间的中点 $s=(R/d_+-R/d_-)/2$，无须真实端点等于区间端点。

为核对 (58)，本段给[线性边权](LINEAR_CLIQUE_ZH.md)的同名字母加下标 $\mathrm e$。有 $B_{\mathrm e}=k\sum x_i^2(1+2r_i)\le M$，故 $T=k(1-B_{\mathrm e})/L_{\mathrm e}\ge T_b$，且 $D_i\le p_i\le M(1+R)/(1-q/k)$。在 (57) 取
$$
 X=\sqrt{a_{\mathrm e}/\Delta}\,(Z-b'hY_{\mathrm e}),\quad
 Y=\sqrt{b'}\,Y_{\mathrm e},\qquad
 l=\sqrt{a_{\mathrm e}/\Delta}\,s .
$$
由 $\bar X=0,\ 0<a_{\mathrm e}\le1,\ E_Z\le E/d_-$ 及 $\Delta=1-E_Z+a_{\mathrm e}b'h^2>0$ 得 $l^2\le l_2$。另由加权 Cauchy 不等式
$$
 \frac{a_{\mathrm e}(Z_i-s-b'hY_{\mathrm e,i})^2}
      {1-E_Z+a_{\mathrm e}b'h^2}
 \le\frac{a_{\mathrm e}(Z_i-s)^2}{1-E_Z}+b'Y_{\mathrm e,i}^2
 \le X_2 .
$$
最后一步用 $Y_{\mathrm e}$ 的 $D$ 加权均值为零及 $b'(\operatorname{osc}Y_{\mathrm e})^2\le d_y/k$。第 11.1 节已给出 $\sigma_X\le E_Z/(1-E_Z)\le X_e$。取 $K=\max(K_0,k)$ 即得 (58)。

### 23.2 参数化和边界

沿用第 11.2 节，令 $|z_i|\le1,\ 0\le y_i\le1$，取
$$
 r=5/4,\quad F=a+Bu^r+C\theta^2+P w,\quad j=1/F,\qquad
 f=(c/K)(1-T_0 u),\quad \chi=T f,\quad h=T_0 c/K .
$$
这里 $u=1/T,\ \theta=d^\mathsf Tz/T,\ \zeta=z-\theta\mathbf1,\ \sigma=\zeta^\mathsf TD\zeta,\ w=u\sigma$。同 11.2，(57) 中的输入均可写成逆矩阵 $D^{-1}+jzz^\mathsf T-f yy^\mathsf T$，只需将该节的 $a+Bu$ 换成 $a+Bu^r$，$L$ 取零。(18) 仍成立。下文区间验证给出 $\tau=u+jq(1+|\theta|)^2<1$，其中 $q=(1+j\sigma)^{-1}$。因此与第 11.2 节相同，满足对角约束时 $T<K$，紧集和删除确定坐标的归纳保持有效。

当 $T=T_0$ 时 $f=0$，用第 21 节的判据。确实 $C\ge5,\ P\ge5/4$，且
$$
                a+B/T_0^{5/4}\ge4/3+(19/2)/T_0^{5/4}.
$$
在 (50) 取同一中心即可。当 $\sigma=0$ 时按第 9 节，因为 $Tf\le c\le (16/5)(1-5/(4T_0))^5$。故若联合律不存在，仍可按第 11 节取 $T_0<T<K,\ \sigma>0$ 的内点极小值。这里的边界接续只使用了已经独立验证的单方向判据。

### 23.3 雅可比和二阶式

沿用第 11 节中 $B_1,r_y=D^{1/2}\eta/\sqrt T,\ b,w_y,d_0$ 的定义。本节用 $r_y$ 代替该节向量 $r$，避免与幂指数混淆。用第 21.3 节的 $U,W,\Gamma,\Xi,v$，并取
$$
 A=rBu^r,\qquad A_2=(r+1)A/2,\qquad
 \ell=2(C-P)\theta U+P W,\quad
 M=2(C-P)|\theta|\sqrt w+P\sqrt{v(1-v)},\qquad R=\sqrt{A^2+M^2}.
$$
这是第 21.3 节取中心分母恒等于一的情形，所以
$$
 \begin{aligned}
 F'&=\sqrt u(Aq_0-\ell)^\mathsf T x,\\
 F''/2&=-\sum_i (Aq_{0,i}^2-q_{0,i}\ell_i)G_{ii}^2
     +\alpha F'+(A_2-A)\alpha^2+(C-P)\Gamma^2 .
 \end{aligned}
$$
同时 $f'=-h\alpha/T,\ f''/2=h(q_0^\mathsf T G^2q_0-\alpha^2)/T$。故 (19) 仍成立。在 (19) 的范数上界中用下列量
$$
 \begin{aligned}
 m&=1+|\theta|,\qquad \bar b=(1-\chi/4)^{-1},\qquad
 d_*=\sqrt{jq(1-q)}/2,\qquad m_y=\sqrt u+d_*m,\\
 m_z&=m+\chi\bar b[\sqrt w+(1-q)m/2]/2,\qquad
 \tau_-=\chi\bar b\, m_y^2,\\
 K_+&=\min\{\tau,u(1+2(1-q))+jq(1-q)m^2\}+(\bar b-1)\tau_-,
 &K_-&=2\min\{(\bar b-1)\tau,\tau_-\},\\
 Q&=K_-+\bar b\,m_z(jq)^2\sqrt w R+h\bar b^2 m_y\sqrt u/2 .
 \end{aligned}
$$
其中 $K_+,K_-$ 与第 11.3 节相同，$Q$ 中的第二项使用 $\sqrt\sigma|F'|\le\sqrt w R\|x\|$。取
$$
 \begin{aligned}
 A_*&=[2\sqrt{1-\tau}(1+\sqrt{1-\tau})]^{-1},\qquad
 B_0'=1-A_*(K_+/8+Q),\\
 B_*&=\max\left\{B_0',1-\frac{A_*(K_+/2+Q)^2}
                               {2K_++8(1-\tau)\max(0,B_0')}\right\},
 \qquad L_*=\bar b/B_* .
 \end{aligned}                                                       \tag{59}
$$
这给出 $\|x\|\le L_*\|t\|$。证明是 21.4 节的配方，同时用 $\|B_1\|\le\bar b$，将该节配方中的 $\|t\|$ 换成 $\bar b\|t\|$。在此 $\tau_i=(C_+-C_-)_{ii}$ 可以是负数，仍有
$$
       (1-\tau_i)(1-D_i\tau_i)\ge(1-\tau)(1-2D_i\tau_i).
$$
对非负 $\tau_i$ 由 $\tau_i\le\tau$ 即得。对负值，左端减去 $1-2D_i\tau_i$ 为 $-\tau_i(1-D_i)+D_i\tau_i^2\ge0$。故其余配方不变，尤其无须对 $\tau_i$ 另加正性条件。

令 $H,g_z,g_y$ 如第 11.4 节。缩小 $z,y$ 仍分别给出 $g_z\ge0,\ g_y\le0$。一阶消去给出
$$
 H_{ii}=\sigma j^2 g_z(Aq_{0,i}^2-q_{0,i}\ell_i)-h g_y q_{0,i}^2,
 \qquad \operatorname{tr}H=\rho g_z-h g_y,\quad
 \rho=rBu^{r-1}w j^2 .
$$
对 $J_z x=\operatorname{diag}(\zeta)x+j\sqrt\sigma\,e F'$ 及 $J_y=\operatorname{diag}(\eta)-d_0 J_z$，(20) 现为
$$
 \begin{aligned}
 \tfrac12\mathcal L''={}&t^\mathsf T Ht-u x^\mathsf T Hx-jq(J_zx)^\mathsf T H(J_zx)\\
 &+\sigma j^2 g_z[\alpha F'+(A_2-A)\alpha^2+(C-P)\Gamma^2]\\
 &+u\chi b(J_y x)^\mathsf T H(J_y x)
    +2h b\sqrt u\,\alpha\, r_y^\mathsf T H J_y x
    +(h^2 b w_y-h)\alpha^2g_y .
 \end{aligned}                                                       \tag{60}
$$
这是 (20) 代入新的 $F',F''$ 所得。具体地，$\Lambda_z v_y=\sqrt u J_y x$ 中的 $v_y=B_0 r_y$，该等式仅用到 $F'$，故最后一行保持不变。第一行和第二行的消去与第 21.3 节相同。

### 23.4 标量检验

由第 21.3 节可取
$$
 \begin{aligned}
 n_z^2&=\min\left\{\left[m+j\sqrt w
     \min\left(R,\sqrt{(A+Pw)^2+4C^2\theta^2 w}\right)\right]^2,
         m^2+j^2wR^2+2j\sqrt w(A\sqrt w+mM)\right\},\\
 n_y&=\sqrt u+d_* n_z,\qquad
 \lambda_*=\frac{A_2+\sqrt{A_2^2+M^2}}2+(C-P)w .
 \end{aligned}
$$
于是 $\|J_z\|\le n_z,\ \sqrt u\|J_y\|\le n_y$，且 (60) 方括号的正特征值之和至多为 $u\lambda_*$。在负特征空间上加总，按第 11.5 节只需检验 $\tau<1,\ \rho<1,\ B_*>0$ 及
$$
 L_*^2\left[u+jq n_z^2+
  \frac{1+h/4}{1-\rho}
  \left(wj^2\lambda_*+\bar b(\chi n_y^2+h n_y\sqrt u)+u h/4\right)\right]<1 .
                                                                         \tag{61}
$$
其中 $K$ 未固定，统一用 $\chi\le c(1-T_0u)/\max(1,K_0u)$ 和 $h\le cT_0\min(u,1/K_0)$。[有理区间程序](universal_geom_pair.py)按第 21.6 节的双坐标图验证 (61)，不跳过任何可能的单方向分支。A 行记录和 B、C 行记录给出以下结果。各行均有 (61) 左端严格小于 $999/1000$，故 (60) 与二阶必要条件矛盾，(57) 得证。

| 行 | 叶盒 | 其中为空 | 最大深度 | 非空盒 (61) 左端的严格上界 |
|---|---:|---:|---:|---:|
| A | 17,114 | 526 | 19 | $99899551/100000000$ |
| B | 52,242 | 738 | 23 | $49949903/50000000$ |
| C | 16,830 | 710 | 21 | $24974999/25000000$ |

[独立微分](universal_geom_pair_audit.py)从两次秩一求逆出发，调换正负两项的操作顺序，直接计算二阶展开。三行各取 9 个矩阵和 27 个方向复核雅可比、对角消去、迹和 (60)，全部通过，见 A 行与 B、C 行。这些样例只检查恒等式。

~~~text
python -B universal_geom_pair.py
python -B universal_geom_pair_audit.py
~~~

### 23.5 保留线性边权中的总量和能量

可在 (58) 的基础上给出更紧的充分条件。以下 $M,R,E$ 都允许是上界。设层数 $k\ge2$ 为整数，已知 $t=1/k\in[t_0,t_1]$，没有层数上界时取 $t_0=0$。设
$$
 \alpha=1-M,\qquad \gamma=1-2M,\qquad
 s=1-B_{\mathrm e}\in[\alpha,1],\qquad
 U=1/T=t^2+t(1-t)/s .
$$
须有 $0\le M,R<1/2,\ M(1+R)/(1-qt_1)\le1/2$，并要求 $t_1(1-Mt_1)/\alpha<1/T_0$。$U$ 关于 $t\le1/2$ 递增、关于 $s$ 递减。此处准确的两个系数为
$$
      a_{\mathrm e}=(1-t)(1-t+st),\qquad b_{\mathrm e}=t(1-t)s .
$$

先将 $E_Z$ 的上界收紧为
$$
 \overline E=\frac{\alpha E}
 {d_-\big(\alpha+\gamma E t_0/((1-t_0)R)\big)}.                    \tag{62}
$$
当 $R=0$ 时直接取零。证明时以 $x_i$ 为概率，$r_i$ 为随机变量，记其均值为零、二阶矩为 $v$。取 $z=v/R$，$c_0=\alpha/\gamma>R$。函数
$$
 Q(r)=\frac{r^2}{\alpha+\gamma r}
      +\frac{c_0^2}{(c_0-R)(c_0+z)^2}
                \frac{(r+R)(r-z)^2}{\alpha+\gamma r}
$$
是二次多项式，因为合并后的分子在 $-c_0$ 处为零。它在 $[-R,R]$ 上界住第一项，且在 $-R,z$ 处取等。用同均值同二阶矩、支撑在 $-R,z$ 的分布求 $Q$ 的期望，得第一项的期望至多 $\alpha v/[d_-(\alpha+\gamma v/R)]$。因 $\alpha+\gamma r_i\le1-kx_i+(1-2kx_i)r_i$，将此式乘 $k-1$ 并使用 $(k-1)v\le E$ 与 $1/(k-1)\ge t_0/(1-t_0)$ 即得 (62)。以下要求 $\overline E<1$，记
$$
 e_*=\frac{\overline E}{1-\overline E},\quad
 c_z=\frac{R/d_+-R/d_-}{2},\quad
 L=\frac{c_z^2}{1-\overline E},\quad
 X_*=\frac{(R/d_-+R/d_+)^2}{4(1-\overline E)} .
$$

负逆方向取 $K=\max(k,K_0)$，用 $b'\le b_{\mathrm e}$ 即可把 (57) 第二行的判据比值上包为
$$
 \boxed{\quad
 \frac{d_y\max(1,K_0 t_1)}c
 \max_{s=\alpha,1}
 \frac{(1-t_1)s^2}{s-T_0t_1(1-t_1+s t_1)}.\quad}                 \tag{63}
$$
最后的分式关于 $s$ 为二次除正仿射的凸函数。看成 $t$ 的函数，其导数与 $T_0-s-T_0(1-s)(2t-t^2)$ 同号，后者至少为 $(T_0-1)s>0$，所以只取 $t_1$ 即可。

### 23.6 从四个端点控制正逆方向

在 (57) 取 $l=\sqrt{a_{\mathrm e}/\Delta}\,c_z$。利用 23.1 节的 Cauchy 不等式，第一行左端不超过
$$
 (a+B U^{5/4})(1-t)[(1-t+st)X_*+ts d_y]
              +C(1-t)(1-t+st)L+P U e_* .                         \tag{64}
$$
对固定 $t$，$U^{5/4}$ 与 $sU^{5/4}=s[t^2+t(1-t)/s]^{5/4}$ 均关于 $s$ 凸，后者为幂函数的透视变换，因此只须检验 $s=\alpha,1$。此时以 $t(t_1/s)^{1/4}/s$ 上包 $U^{5/4}$，得 $t$ 的三次多项式。

还可把两个逆方向对应到同一个标签。对 $\nu=(m,r)\in\{0,M\}\times\{-R,R\}$ 记
$$
 D_\nu=1-m+(1-2m)r,\qquad
 w_\nu=(1+r)/D_\nu,\qquad X_\nu=(r/D_\nu-c_z)^2/(1-\overline E).
$$
对每一个真实标签取 $m=kx_i,\ r=r_i$。其 $Z_i=r/D_\nu$，$Y_{\mathrm e,i}=w_\nu-1/s$。以 (64) 中的 $X_*,d_y$ 分别换为 $X_\nu,(w_\nu-1/s)^2$ 后，取上述四个角上的最大值仍是上界。事实上固定 $r$，$Z_i$ 和 $Y_{\mathrm e,i}$ 都关于 $1/D_\nu$ 仿射，故凸二次式只需检查两个 $m$ 端点。再固定 $m$，$Z_i$ 与 $w_\nu$ 均是同分母的一次分式，使用
$$
                  w_\nu=\frac{1+m Z_i}{1-m}
$$
即知仍只需检查两个 $r$ 端点。

取 $H\ge[t_1(1-Mt_1)/\alpha]^{1/4}$。将 $U^{5/4}$ 换成 $HU$，记结果为
$$
 \begin{aligned}
 P_\nu(s,t)={}&(a+BHU)(1-t)
      \left[(1-t+st)X_\nu+t(sw_\nu^2-2w_\nu+1/s)\right]\\
      &+C(1-t)(1-t+st)L+P U e_* .
 \end{aligned}                                                       \tag{65}
$$
本次检验附加 $a\ge BH t_1(1-t_1)$。由 $M(1+R)\le1/2$ 得 $q\le(1+2R)/[2(1+R)^2]\le1/2$，故 $w_\nu\le2$。直接求导得
$$
 \frac{s^3\partial_s^2 P_\nu}{2t(1-t)}
     =a+BH\left[t^2+(1-t)^2 X_\nu+t(1-t)(3/s-2w_\nu)\right]+P e_*
     \ge a-BH t(1-t)\ge0 .
$$
其中 $t=0$ 取极限。因此仍只需取 $s=\alpha,1$，各式都是 $t$ 的四次多项式。

对 (64) 的三次式和 (65) 的四次式，在 $[t_0,t_1]$ 上分别用 Bernstein 系数的最大值上包。次数为 $j$ 时，首末两个系数是端点值 $P(t_0),P(t_1)$，其内侧两个系数是 $P(t_0)+(t_1-t_0)P'(t_0)/j$ 和 $P(t_1)-(t_1-t_0)P'(t_1)/j$。四次式余下中间系数用中点值和权重 $(1,4,6,4,1)/16$ 解出。取两个上包中较小者作为正方向的判据比值。程序也允许把整数 $k$ 的范围分两段，不同段可选不同常数行。若正负两项的比值都不超过 1，便由 (57) 给出联合律。

[有理数程序](universal_geom_edge.py)中 `ratio(k,M,R,E,kmax)` 以 $k$ 为下界、可选的 $k_{\max}$ 为上界。未给上界时覆盖从首个允许整数直到无穷。四组例子均用真实整数 $k$，其余三个参数为上界，见重放结果。

| $k$ 下界 | $M$ | $R$ | $E$ | 两个判据比值的最大值上包 |
|---:|---:|---:|---:|---:|
| 10 | .23 | .30 | .26 | .829679 |
| 20 | .23 | .30 | .26 | .682680 |
| 36.35 | .2272 | .3338 | .2382 | .747679 |
| 10 | .25 | .33 | .25 | .996862 |

最后一行用 $10\le k\le15$ 和 $k\ge16$ 两段。[独立复核](universal_geom_edge_audit.py)从原始线性边权直接计算 $D,Z',Y$、两个逆方向、中心、极差与能量，核对 216 组矩阵和层数区间、648 组判据，其中 72 组的实际 $\max\rho_i>1/3$，均通过记录。

~~~text
python -B universal_geom_edge.py
python -B universal_geom_edge_audit.py
~~~

## 24. 保留一个最小目标的两变量水位检验

### 24.1 把所有目标压到三角域

取 $n\ge12$ 与合法下界 $b=nE(d,n)$，也可用合法的更小下界，只须满足 $(d+1)\theta\le n,\ \theta=(1-b)/(1-b/n)<1/2$ 及[有限水位第 19.1 节](FINITE_BRIDGE_ZH.md)的拆分条件。记 $\eta=1-b,\ \beta=b/n,\ \kappa=2b-1-\beta$，$T_D=bn\ge5/2$。用原水位方程
$$
 g(x)=\frac{\eta-(1-\beta)x}{1-2x},\quad
 \tau=\frac{\eta+\sigma}{1-\beta+2\sigma},\quad
 g_i=\begin{cases}g(x_i),&x_i\le\tau,\\-\sigma,&x_i>\tau,\end{cases}
 \quad \sum x_i g_i=0,\qquad bF=\sum x_i g_i^2 .
$$
以下联合实现条件只需检查
$$
                          0\le y\le t\le\theta .
$$
在此三角域上写 $m=d-1$，定义
$$
 \begin{gathered}
 H=yg(y)+mtg(t),\qquad N=n-y-mt,\qquad
 s=H/N,\qquad e=g(y),\\
 W=yg(y)^2+mtg(t)^2+sH.
 \end{gathered}                                                       \tag{66}
$$
恒有 $N\ge n-d\theta>0$。对任何非平凡水位轮廓，存在三角域上的一点使
$$
                    \sigma=s,\qquad \max_i g_i\le e,\qquad bF\le W .
                                                                         \tag{67}
$$
这一步同时允许多个高标签。

**证明。** 无高标签时由 $xg(x)$ 的严格凹性知是均匀轮廓，已解决。若 $\sigma=0$，所有正目标都有 $g_i=0$，可直接使用第 13 节拆分和固定总数定理。以下 $\sigma>0$。将低标签补零到 $d$ 个，记最小者为 $y$。令
$$
             f(x)=x(g(x)+\sigma),\qquad 0\le x\le\tau .
$$
该函数严格凹，两个端点为零，最大点 $w=(1-\sqrt{1-2\tau})/2\le\theta$。最后一个上界由 $\sigma\le\eta/(1-2\theta)$ 给出。记上升支反函数为 $\ell(a)$。则 $G(a)=g(\ell(a))$ 递减且凹，因在内部
$$
       G''(a)=\frac{g'' f'-g'f''}{(f')^3}\le0 .
$$
所以 $aG(a)$ 也凹。下降支的 $x$ 有 $g(x)\le G(f(x))$。取余下 $m$ 个低标签的 $f$ 平均，令
$$
           t=\ell\left(\frac{n\sigma-f(y)}m\right).
$$
于是 $n\sigma=f(y)+m f(t)$。这是因为所有低标签的 $f$ 之和为 $n\sigma$。又有
$$
 bF=\sum_{\rm low} f(x_i)g(x_i)
       \le f(y)g(y)+m f(t)g(t) ,
$$
其中只对余下的 $m$ 个应用 Jensen 不等式。若 $y\le t$，展开这两个式子即得 (66)、(67)。

若 $y>t$，改对全部低标签应用 Jensen 不等式，设 $t'=\ell(n\sigma/d)$。必有 $t'\le y$。确实，当 $y\ge w$ 时由 $t'\le w$ 成立，当 $y<w$ 时 $f(y)>f(t)$，故 $f(t')\le f(y)$，也得 $t'\le y$。于是 $\max g_i\le g(t')$。取 (66) 中的两个变量同时等于 $t'$，就得到 (67)。这也处理了一个或多个补零的标签。

### 24.2 清分母与有理重放

取 $P=5/4,\ H_1\ge4/3+(19/2)/T_D^{5/4}$。由第 21.5 节对 $F$ 的单调性及 (67)，充分条件是在三角域上验证
$$
 \left(1+\frac P{T_D}\right) W+
 \frac{H_1(e+s)^2+[P+(5-P)/(1+\tfrac32v)](e-s)^2}{4b}\le b,\qquad
                  v=\frac{4W/n+(e-s)^2}{(e+s)^2}.                   \tag{68}
$$
在 $e+s=0$ 处按连续性处理，此时 $W=0$。这一条件通过时也说明 $F<1$，可对所有二元标签使用 (50)。

令 $t=\theta z,\ y=t v_1$，则 $0\le z,v_1\le1$。取
$$
 D=N(1-2y)(1-2t),\quad L=eD,\quad S=sD,\quad E=WD^2,\quad
 U=(L+S)^2,\qquad V=(L-S)^2 .
$$
上式均为多项式。令
$$
 A=4b\big[bD^2-(1+P/T_D)E\big]-H_1U-PV .
$$
则 (68) 的清分母形式为
$$
            A[U+\tfrac32(4E/n+V)]-(5-P)UV\ge0.                     \tag{69}
$$
对 $z,v_1$ 的次数分别至多为 12 和 8。为核对此次数，$D,L,S$ 次数至多为 $(3,2)$，而
$$
            E=n S g(t)D + y(L+S)(L-g(t)D)
$$
来自 $W=n s g(t)+y(g(y)+s)(g(y)-g(t))$。$g(t)D$ 次数至多为 $(3,2)$，$L-g(t)D=\kappa(t-y)N$ 关于 $z$ 次数至多为 2，$L+S$ 关于 $v_1$ 次数至多为 1，所以 $E$ 次数至多为 $(6,4)$。

[程序](universal_geom_minimum.py)以有理数生成 (69)，转到双变量 Bernstein 基并按中点二分，若某个闭盒的全部系数非负，该盒通过。程序也实现了原单方向条件作为备用。重放时逐条检查分支资格和拆分条件，搜索阶段的采样不参与证明。[本批清单](universal_geom_minimum1.csv)从 remaining_v1.csv 取候选，共 1,115 个预算、550 个维数，均是 $h=0$ 的正单纯形分支 $b=(d+1-n)/d$。重放的 2,952 个叶盒均用 (69)，最大深度 11。维数 32 至 200 有 23 格，201 至 512 有 40 格，513 至 999 有 1,052 格。该计数相对输入缺口清单，和其他后续证明合并时仍应去重。

[独立程序](universal_geom_minimum_audit.py)不导入搜索、区间或多项式程序。它另取 $2^{-40}$ 网格下的四次根，以第二个能量恒等式在 $13\times9$ 个整数插值点上求 (69) 的正倍数。对每个变量分别用 Lagrange 插值，经 $z=q/(1+q)$ 化到正半轴并清分母。每次将正半轴分为 $[0,1]$ 及 $[1,\infty)$，后者先取倒数，两个子区间再用同一个分式变换。每个叶盒全部整系数非负。独立记录共 6,526 个叶盒，最大深度 12。全部正单纯形输入还满足 $2(1-\theta)^2\ge1$，可直接按 13.1、13.2 节得到拆分。

~~~text
python -B universal_geom_minimum.py check universal_geom_minimum1.csv
python -B universal_geom_minimum_audit.py
~~~

## 25. 用四个固定大小层直接实现尾部的矩

### 25.1 第二高目标和联合律的目标矩

沿用第 24 节的 $b,\eta,\beta,\kappa,\theta,g$。先用[有限水位检验](FINITE_BRIDGE_ZH.md)第 19 节和第 15 至 22 节的必要条件。全局水位检验失败时，若无大坐标的检验已通过，则严格反例的极值支撑上有锚点 $A>1/(2b_-)$。这里 $b_-$ 是下界分支的向下外包，$b=\max\{b_-,(d+1-n)/d\}$。设尾部有 $d$ 个目标 $x_i$，不足时补零。记 $x=\max x_i,\ y=\min x_i,\ T=n-A$。

先求第 19、22 节各水位二次式的共同必要下界 $\sigma>s_0\ge0$。若能证明 $x\le(\eta+s_0)/(1-\beta+2s_0)$，只剩锚点一个高目标。还有一个可补充的判据。按 $a\le A\le c$ 分段，用 (29)、(44) 等给出上界 $x\le M$。暂且假设 $x>\tau$，删去锚点和一个最大的尾标签。其余 $m=d-1$ 个标签包含全部低目标，且
$$
                   M\ge\tau,\qquad \sum_{\rm rem}x_i\ge L=(n-c-M)_+ .
$$
所以可在[有限水位第 19.2、19.3 节](FINITE_BRIDGE_ZH.md)直接取 $m,M,L$ 验证两段四次式。若成立，则假设 $x>\tau$ 被排除。这里允许 $M$ 小于无条件上界 $\tau_+$，因为本次假设本身给出 $M\ge\tau$。对已排除第二高目标的段取上界的最大值，另与 $\tau_+$ 取小。下文只处理 $x\le\tau<1/2$ 的情形。

令 $g_i=g(x_i)$。因锚点的水位为 $-\sigma$，有
$$
 t=T/d,\quad H_* = T g(t),\quad H=\sum_i x_i g_i=A\sigma,\quad
 \delta=H_*-H\ge0,\quad G=H/T,\quad h_i=G-g_i .
$$
特别地 $0<T<d\theta$。设
$$
 \begin{gathered}
 P=T-H,\qquad V=bT(1-T/n)-H^2,\qquad J=P(P-1)+V,\qquad
 D=H-b(1-T/n),\\
 U_0=1-\beta-2G,\qquad J=P(T-1)-TD .
 \end{gathered}
$$
构造尾部二元变量 $B_i$，令锚点计数为 $n-\sum_i B_i$。要求
$$
 p_i=\mathbb E B_i=x_i(P/T+h_i),\qquad
 W_{ij}=\mathbb E B_iB_j=x_i x_j(U_0+h_i+h_j),\quad i\ne j .
                                                                    \tag{70}
$$
事实上 $x_i(1-\beta-2g_i)=\eta-g_i$，因此 $\mathbb E(B_i-x_i)^2=b x_i(1-x_i/n)$。异项展开为 $\mathbb E[(B_i-x_i)(B_j-x_j)]=-\beta x_i x_j$。固定总数后所有含锚点的误差矩由行和自动确定。以下层数均不超过 $n$，保证锚点非负。还可得
$$
             \sum_{j\ne i}W_{ij}=x_i[J/T+(T-1)h_i].
$$
只在 $D>0,V\ge0,P>4$ 时使用下述判据。这些不等式在每个使用四层的盒内另行验证。

### 25.2 倾斜边权和四个整数层

以 $X_i=x_i/T$ 为概率，删去零概率项。取
$$
 c=\frac{\sum X_i h_i/(1-2X_i)}{1+\sum X_i/(1-2X_i)},\quad
 f_i=\frac{h_i-c}{1-2X_i},\qquad \sum X_i f_i=c .
$$
这里 $X_i<1/2$。对任意选定的实数 $\lambda$ 令
$$
 W^\lambda_{ij}=W_{ij}+\lambda x_i x_j(f_i+f_j),\qquad
 r_i=\frac{h_i+\lambda(f_i-c)}{U_0+2\lambda c}.                      \tag{71}
$$
新行和为 $x_i[J/T+(T-1+T\lambda)h_i]$，总和仍为 $J$。当 $U_0+2\lambda c>0$ 时，$W^\lambda$ 正比于 $X_iX_j(1+r_i+r_j)$，且 $\sum X_i r_i=0$。若第 23 节能在大小恰为 $k$ 的层实现这组边权，则该层异项概率为 $k(k-1)W^\lambda_{ij}/J$，边际为 $kx_i[J/T+(T-1+T\lambda)h_i]/J$。因此混合概率 $\pi$ 只需满足
$$
 \mathbb E_\pi k=P,\qquad \mathbb E_\pi k(k-1)=J,\qquad
 \mathbb E_\pi k\lambda=-D,\qquad \mathbb E_\pi k(k-1)\lambda=0 .
                                                                    \tag{72}
$$

取 $a,u>0,\ aP>D$，用 $\lambda=-a,u$ 两组。先对 $k\pi$ 分配总质量，再确定每组在 $k\pi$ 下的条件均值，分别为
$$
 \begin{array}{c|cc}
 \lambda & \sum k\pi & q=\sum k^2\pi/\sum k\pi\\ \hline
 -a & (uP+D)/(a+u) & 1+J/(P+D/u)\\
 u  & (aP-D)/(a+u) & 1+J/(P-D/a).
 \end{array}                                                       \tag{73}
$$
各组取相邻两个整数 $j,j+1$ 和 $l,l+1$ 包住对应的 $q$，并要求这些层在 $[2,n]$ 且满足上述边权判据。把各组的 $k\pi$ 按线性插值分给两层，逐层除以 $k$ 即得到 $\pi$。由 (73) 可逐项检查 (72)。余下质量放在零层。因支撑于 $j,j+1$、均值为 $q$ 的分布对 $1/k$ 的期望为 $(2j+1-q)/(j(j+1))$，零层质量非负的条件恰为
$$
 \boxed{\quad
 \frac{u\Pi_j}{j(j+1)}+\frac{a\Pi_l}{l(l+1)}
       \ \ge\ 2D\left(\frac1{j+1}-\frac1{l+1}\right),\qquad
 \Pi_j=V+(P-j)(P-j-1).\quad}                                       \tag{74}
$$
左边减右边等于 $(a+u)\pi_0$。各层倾斜量无需在不同目标轮廓间保持一致。

为避免在 $\Pi_j$ 附近损失精度，先消去 $H^2$ 再展开，得到
$$
 \begin{aligned}
 \Pi_j&=\frac{A_jT^2-2C_jT+j(j+1)}{1-2T/d}+(2T-2j-1)\delta,\\
 A_j&=\kappa+\frac{(2j+1)(1+\beta)-2b}d,\qquad
 C_j=j[b+(j+1)/d].
 \end{aligned}                                                       \tag{75}
$$
程序直接取分子二次式在 $T$ 区间上的最小值。对 (73) 的均值用 $J/P=P-1+V/P$ 作区间运算。若区间跨越多个整数，则对所有可能的相邻层同时核验 (74)。

### 25.3 利用最小目标收紧离散度

记 $\mathcal V=\sum_i(x_i-t)^2,\ \Xi=\sum_i x_i h_i^2$。令
$$
 L_t(v)=\frac{\kappa(v-t)^2}{(1-2t)^2(1-2v)}.
$$
由 $v g(v)$ 在 $t$ 处的切线差，以及 $v(g(v)-g(t))^2=(\eta-g(v))L_t(v)$，得
$$
 \begin{aligned}
 \delta&=\sum_i L_t(x_i),\qquad
 \mathcal V\le\delta(1-2t)^2(1-2y)/\kappa,\\
 \Xi&=\sum_i(\eta-g_i)L_t(x_i)-\delta^2/T\\
     &\le(\eta-g(x))\delta-\delta^2/T-(g(y)-g(x))L_t(y).
 \end{aligned}                                                       \tag{76}
$$
若 $y<t$，有 $L_t(x)\le\delta-L_t(y)$。因此划分最小目标区间后可同时降低其他目标的上界与 $\Xi$。具体地，$L_t(v)\le R$ 等价于
$$
   |v-(t-z)|\le\sqrt{z^2+z(1-2t)},\qquad z=R(1-2t)^2/\kappa.
$$
两端随 $z$ 增大而向外移动。对 $L\le T\le U,\ w\le\delta\le W$，先以 $z=W(1-2L/d)^2/\kappa$ 及 $t\in[L/d,U/d]$ 给出端点。再按 $y\le y_+<L/d$ 用 $L_{L/d}(y_+)$ 下包 $L_t(y)$，以 $W-L_{L/d}(y_+)$ 更新 $x$ 的上界。若 $y_+\ge L/d$ 只用零下界。截到 $x$ 上界 $x_+$ 时，(76) 末项扣除量可取 $C_y=(g(y_+)-g(x_+))_+$ 乘上述下界。

还可用 (44) 和第 22.3 节回代。令 $Z$ 沿用第 19.3 节的真实极值定义。由 $\sum x_i^2/(1-2x_i)=Tt/(1-2t)+\delta/\kappa$ 给出 $Z_+$。对 $z\le x\le u$，将 (44) 内未拆开的
$$
             2xT-T^2/d-(n-1)x^2
$$
先取 $T=L$，再取 $x=z,u$ 的较小值，因为 $T\le dx$。配合 $\mathcal V$、$Z$ 和 (43) 中 $L_1$ 的界，得到 $e_i/\kappa_B$ 的下界并代入 (29)。每轮只在通过排除时下调 $x_+$，见程序的 `cap`。

某些盒可直接用 (54)。令 $R(T)=g(t)/(1-T/n)$，以 $R_-,R_+$ 包住它。因 $d\theta<n$，$(\eta-(1-\beta)T/d)/(1-T/n)$ 递减，$1/(1-2T/d)$ 递增，两因子分别取端点即可。令 $H_+$ 为 $Tg(t)$ 的切线上界。由 $bF=H^2(1/T+1/(n-T))+\Xi$ 和 (76)，
$$
 bF\le H_+R_++(\eta-g(x_+)-2R_-)\delta+\delta^2/(n-U)-C_y,\qquad
 s_0\le\sigma\le (H_+-\delta)/(n-U).
$$
取 $e=g(y_-)>0$，按第 22.1 节以 $\sigma_+=(H_+-w)/(n-U)$ 固定常数 $C_*$。将此式代入 (54) 后关于 $\sigma$ 凸。在两个关于 $\delta$ 仿射的 $\sigma$ 端点上，又关于 $\delta$ 凸，故只查 $\delta=w,W$ 即可。

### 25.4 倾斜方向的二阶矩

以下期望均在概率 $X_i$ 下，写 $M_0=\max X_i$。有
$$
 0\le c\le \frac{\Xi}{T^2\kappa(1-2M_0)^2},\qquad
 e_2:=\mathbb E r^2\le
 \frac{\max\{|1+\lambda|,|1+\lambda/(1-2M_0)|\}^2}
      {(U_0+2\lambda c)^2}\frac{\Xi}{T}.                             \tag{77}
$$
第一式由 $\mathbb E h=0$，且 $1/(1-2X_i)$ 关于 $h_i$ 单调、Lipschitz 常数至多 $2/[T\kappa(1-2M_0)^2]$ 得到。用两个独立副本写协方差，再用分母至少为 2 即可。

第二式需要保留均值修正。设 $r_0=f-c$，则 $\mathbb E r_0=0$ 且
$$
 h=(1-2X)r_0+2c(1-X),\qquad
 c=\mathbb E(Xr_0)/(1-\mathbb E X).
$$
在加权均值为零的空间上，$r_0\mapsto h$ 为自伴算子。其二次型是
$$
 \mathbb E[(1-2X)r_0^2]-2\frac{(\mathbb E Xr_0)^2}{1-\mathbb E X}.
$$
上界为 $\mathbb E r_0^2$。下界由
$$
 (\mathbb E Xr_0)^2=(\mathbb E[(M_0-X)r_0])^2
 \le (M_0-\mathbb E X)\,\mathbb E[(M_0-X)r_0^2]
$$
得至少为 $(1-2M_0)\mathbb E r_0^2$。故逆算子的谱在 $[1,(1-2M_0)^{-1}]$。代入 (71) 得 (77)。

### 25.5 对每个层用第 23 节

本节使用[线性边权分解](LINEAR_CLIQUE_ZH.md)，其中的自变量取 $X_i,r_i$。设 $k_0\le k\le k_1,\ M=k_1 M_0<1/2$。把 $[y_-,x_+]$ 再划成有限个小区间，对每段用
$$
 r_i=\frac{[1+\lambda/(1-2X_i)]h_i
       -2\lambda c(1-X_i)/(1-2X_i)}{U_0+2\lambda c}
$$
作区间运算。先检验 $U_0+2\lambda c>0$ 及各段 $r_i>-1/2$。对 $m=kX_i$ 记
$$
 d_i=1-m+(1-2m)r_i,\quad Z_i=r_i/d_i,\qquad
 \rho_i=m(1+2r_i)/(1+r_i),\qquad B_{\rm e}=k\sum X_i^2(1+2r_i).
$$
$Z_i$ 随 $r_i$ 增大，$|Z_i|$ 随 $m$ 增大。故可用各小段的 $m$ 上界、$r_i$ 两端和零包住全部 $Z_i$，记作 $[z_-,z_+]$。$\rho_i$ 对两个变量都递增，将其包在 $[\rho_-,\rho_+]\subset[0,1)$。因 $B_{\rm e}\le M$，故 $1-B_{\rm e}/k\ge1-M_0$。程序逐段检验
$$
 m(1+r_i)<1-M_0,\qquad m[1+r_i-m(1+2r_i)]\le(1-M_0)/2.
$$
第二式对 $r_i$ 递增，对 $m$ 取凹二次式的最大值。这两条保证层边际小于 1、对角系数 $D_i\le1/2$。又有
$$
 \left|B_{\rm e}/k-1/d-\mathcal V/T^2\right|
    \le 2\sqrt{x\mathcal V e_2/T^3},
$$
因为 $\sum X_i r_i=0$，可对 $\sum X_i(X_i-1/d)r_i$ 使用 Cauchy 不等式。与 $[0,M]$ 相交后记 $B_{\rm e}\in[B_-,B_+]$。

将 $E_Z$ 上包为
$$
 \overline E=\min\left\{\frac{(k_1-1)e_2}{\min d_i},
 \frac{(k_1-1)(1-M)e_2}
 {(1-M-(1-2M)R)(1-M+(1-2M)e_2/R)}\right\},
$$
其中 $R$ 上包 $-\min r_i$，$R=0$ 时只取第一式。第二式使用 (62) 的二次上包，其证明只要求 $r_i\ge-R$，因为余项与 $(r_i+R)(r_i-e_2/R)^2$ 同号。两项都随 $e_2$ 递增。取
$$
 \begin{aligned}
 T_b&=\frac{k_0(1-B_+)}{1-B_+/k_0},&
 a_*&=\frac{(1-1/k_1)(1-B_-/k_1)}{1-\overline E},&
 b_*&=(1-1/k_1)(1-B_-),\\
 \omega&=(1-\rho_+)^{-1}-(1-\rho_-)^{-1},\qquad&
 y_*&=\max\{(1-\rho_+)^{-1}-(1-B_-)^{-1},\,
           (1-B_+)^{-1}-(1-\rho_-)^{-1}\}.
 \end{aligned}
$$
检验 $T_b>4,\ \overline E<1$。于是层总对角量至少 $T_b$，$a_{\rm e}/(1-E_Z)\le a_*,\ kb'\le b_*$。对第 23.1 节任意一行记 $H_b=a+B/T_b^{5/4}$。由该节 Cauchy 不等式，在某个实中心 $s$ 上检验
$$
 \begin{aligned}
 H_b[a_*\max(z_+-s,s-z_-)^2+b_*y_*^2/k_0]+5a_*s^2
       +\frac P{T_b}\frac{\overline E}{1-\overline E}&\le1,\\
 b_*\omega^2\max(1,K_0/k_0)&\le c(1-4/T_b).
 \end{aligned}                                                      \tag{78}
$$
这里的 $P,c$ 是该行常数。程序取 $s$ 为区间中点截到 $[H_bz_-/(5+H_b),H_bz_+/(5+H_b)]$ 内的值。满足任意一行即由 (57) 得所需层联合律。

### 25.6 证书和独立算术复核

[有理数程序](universal_geom_four.py)先验证分支资格、拆分条件和唯一高目标，再从 $0\le T\le\min(d\theta,n-1/(2b_-)),\ 0\le\delta\le\eta T_{\max}$ 开始划分。每个子盒先取 $Tg(t)$ 的切线上界 $H_+$ 和两个端点给出的下界，用 $\delta\le H_+-(n-U)s_0$ 截短区间。必要时继续划分最小目标。每个叶盒必须被必要条件排除，或由 (54) 给出联合律，或满足 (73) 至 (78)。在寻找 $a,u$ 时可以试探或二分，只有实际通过条件的振幅才用于证明。所有开平方和四次根均向充分条件方向外包。

| 清单 | 格数 | 主划分节点 | 最大深度 | 须用第二高排除的格数 |
|---|---:|---:|---:|---:|
| [第一批](universal_geom_four1.csv)及[重放](universal_geom_four1.log) | 34 | 18,228 | 17 | 0 |
| [第二批](universal_geom_four2.csv)及[重放](universal_geom_four2.log) | 14 | 19,446 | 20 | 8 |
| [第三批](universal_geom_four3.csv)及[重放](universal_geom_four3.log) | 15 | 25,657 | 22 | 1 |

三批共 63 个互异预算，均取 $h=0$ 的正单纯形下界。每格至少一个叶盒用到四层构造。日志中的 direct 和 layers 仅表示 (73) 中振幅的选取方式不同，带 y 的项是对最小目标进一步划分后的计数。与其他清单合并时需去重。

[独立程序](universal_geom_four_audit.py)用 Python 内置有理数，从原始误差矩生成 (70)，再直接构造每层的边和边际。它不导入区间程序，核对 (71) 至 (77)、层数分布、逆方向能量上界和混合后的所有边。对 63 格各取三组非均匀目标，共 189 个轮廓、756 个整数层。按相同目标压缩，计入类内和类间共 17,323,368 个有序标签对，详见记录。该复核检查恒等式，整格覆盖来自上面的区间证明。

~~~text
python -B universal_geom_four.py check universal_geom_four1.csv
python -B universal_geom_four.py check universal_geom_four2.csv
python -B universal_geom_four.py check universal_geom_four3.csv
python -B universal_geom_four_audit.py universal_geom_four1.csv universal_geom_four2.csv universal_geom_four3.csv
~~~

## 26. 三组秩二边核和最多六个整数层

### 26.1 把二次项在整数层之间重新分配

沿用第 25 节的 $X,h,f,c,U_0,J,P,D$。令 $e_i=h_i-f_i=c-2X_i f_i$。这里的 $e_i$ 仅是两个方向之差。取常数 $C\in\mathbb R,\ Q>0$，写 $N^2=C^2+Q$。给定实参数 $L$，定义
$$
 \ell_i=L f_i+e_i,\qquad
 v_i=\frac{(CL+Q)f_i+(L-C)e_i}N,\qquad
 \nu(L)=L^2-2CL-Q .
$$
相应的边核为
$$
 \begin{aligned}
 R^L_{ij}
 &=\frac{x_i x_j}{U_0}[(U_0+\ell_i)(U_0+\ell_j)-v_i v_j]\\
 &=W^{L-1}_{ij}+\nu(L)M_{ij},\\
 M_{ij}&=\frac{x_i x_j}{U_0 N^2}
            [Q f_i f_j-C(f_i e_j+f_j e_i)-e_i e_j].
 \end{aligned}                                                      \tag{79}
$$
这里 $i\ne j$，$W^{L-1}$ 为 (71)。关键是 $M$ 与层参数 $L$ 无关。第一行可直接代入第 23 节，第二行使混合后的额外矩能够精确抵消。

记 $S=\sum_{i\ne j}M_{ij}$。由 $\sum X_i h_i=0$ 和 (71) 可知 $\sum X_i^2 f_i=c$。令 $M_0=\max X_i$，$A=\sum x_i^2 f_i^2$，则
$$
 (Tc)^2\le M_0 A,\qquad
 \left(\sum x_i^2e_i^2\right)^{1/2}\le 3M_0\sqrt A .
$$
前者用 Cauchy 不等式与 $\sum X_i^2\le M_0$，后者代入 $e_i=c-2X_i f_i$。从而
$$
 U_0 N^2 S\le [-Q(1-M_0)+8|C|M_0+9M_0^2]\,A .
$$
对交叉项用了
$|\sum_{i\ne j}x_i x_j f_i e_j|\le (Tc)^2+|\sum x_i^2 f_i e_i|\le4M_0 A$。
以下要求
$$
                   Q(1-M_0)\ge 8|C|M_0+9M_0^2,                    \tag{80}
$$
因此 $S\le0$。按 (79)，$R^L$ 的有序边权总和为 $J+\nu(L)S$。

### 26.2 从参考三层到真实轮廓

先取任意有理参考值 $p>4,d_0>0,v_0$ 和某个整数 $m$。记 $J_*=p(p-1)+v_0$，取 $k_r=m+r$，$r=-1,0,1$。选择概率
$$
 \pi^*_{\pm1}=[v_0+(p-m)^2\pm(p-m)]/2,\qquad
 \pi^*_0=1-v_0-(p-m)^2
$$
并要求三项严格为正、$k_r\ge2$。这组概率给出均值 $p$ 和方差 $v_0$。写 $w_r=k_r\pi^*_r$。任选 $L_0$，其余两项解下列线性方程
$$
        \sum_r w_r L_r=p-d_0,\qquad
        \sum_r w_r(k_r-1)L_r=J_* .
$$
选 $C,Q$ 使 $\nu_r=L_r^2-2CL_r-Q$ 满足
$$
              \sum_r w_r\nu_r=\sum_r w_r(k_r-1)\nu_r=0.
$$
具体地，置 $\alpha_r=w_r(k_r-1)/J_*,\ \omega_r=(p\alpha_r-w_r)/d_0$，则
$$
 \begin{gathered}
 \sum\alpha_r=1,\quad\sum\omega_r=0,\quad
 \sum\alpha_r L_r=\sum\omega_r L_r=1,\\
 C=\tfrac12\sum\omega_r L_r^2,\qquad
 Q=\sum\alpha_r L_r^2-2C,\qquad
 \sum\alpha_r\nu_r=\sum\omega_r\nu_r=0 .
 \end{gathered}                                                       \tag{81}
$$
检验 $Q>0$ 和 $\nu_{-1}>0$。因 $w_r>0$ 且 $k_r$ 等距，必有 $\nu_1>0,\ \nu_0<0$。

对真实轮廓，改取
$$
        a_r=P\alpha_r-D\omega_r>0,\qquad
        q_r=1+J\alpha_r/a_r .                                       \tag{82}
$$
如第 25.2 节，用两个相邻整数 $j_r,j_r+1\in[2,n]$ 包住 $q_r$，取该两点上均值为 $q_r$ 的分布 $t_{rk}$。先写原始层系数 $\pi_{rk}=a_rt_{rk}/k$。则 $\sum_k k\pi_{rk}=a_r$，$\sum_k k(k-1)\pi_{rk}=J\alpha_r$。验证
$$
 \boxed{\quad
 \sum_r \left[\frac{\alpha_r\Pi_{j_r}}{j_r(j_r+1)}
                  +\frac{2D\omega_r}{j_r+1}\right]\ge0 .\quad}       \tag{83}
$$
左端正是 $1-\sum_{r,k}\pi_{rk}$，可用 (75) 验证。对每组两层，均要求 $R^{L_r}$ 可按固定大小抽样且边权总和严格正。实际的层概率取
$$
           \widehat\pi_{rk}=\pi_{rk}\,[J+\nu_r S]/J .
$$
余下质量仍给零层。为证余量非负，将 $k\mapsto1/k$ 在各相邻整数间线性插值为凸函数 $F_1$。由 (81)、(82) 有
$$
 \sum_r a_r\nu_r=\sum_r a_r\nu_r q_r=0,\qquad
 \sum_{r,k}\pi_{rk}\nu_r=\sum_r a_r\nu_r F_1(q_r)\ge0 .
$$
最后一步因为负系数只有 $r=0$，其余正系数的加权均值正好为 $q_0$。结合 $S\le0$ 即得 $\sum\widehat\pi_{rk}\le\sum\pi_{rk}\le1$。

层内异项概率为 $k(k-1)R^{L_r}_{ij}/(J+\nu_r S)$。混合后为 $\sum_r\alpha_r R^{L_r}_{ij}=W_{ij}$。边际混合后为 $\sum_r a_r\sum_{j\ne i}R^{L_r}_{ij}/J$。因 $\sum_r a_r(L_r-1)=-D,\ \sum_r a_r\nu_r=0$，按 (72) 正好为 $p_i$。这样，各层改变的二次项不会改变总边际或总异项矩。

### 26.3 固定大小的层检验

下面也允许把 $e$ 换为 $e+\mu f$，本节先取 $\mu=0$。一组核的第一、第二列可写成
$$
          U_0+\ell_i=U_0+h_i+(L-1)f_i,\qquad
          v_i=A f_i+B(h_i-f_i),
$$
其中 $A=(CL+Q)/N,\ B=(L-C)/N$。在概率 $X_i$ 下取均值。令
$$
 u=U_0+\bar\ell,\qquad a=\bar v/u,\qquad
 D_*=u-a\bar v,\qquad
 Y_i=1+\frac{\ell_i-\bar\ell-a(v_i-\bar v)}{D_*},\qquad
 t_i=\frac{v_i-\bar v-a(\ell_i-\bar\ell)}{D_*}.
$$
要求 $u,D_*>0$ 与 $Y_i>|t_i|$。则 $\sum X_iY_i=1,\ \sum X_it_i=0$。展开 (79) 的第一行，两列的差积恰为
$$
             (u^2-\bar v^2)(Y_iY_j-t_i t_j).
$$
故可用[线性边权分解](LINEAR_CLIQUE_ZH.md)，其中 $y_i=X_iY_i,\ z_i=t_i/Y_i$。相应原始输入为 $y_i(1-z_i)$ 及 $r_i=z_i/(1-z_i)$。因 $|z_i|<1$，所有实际边权严格正。

由 (77) 证明中的自伴算子，对任意实数 $a_0,a_1$ 有
$$
  \mathbb E_X[a_0h+a_1(f-c)]^2\le
  \max\{|a_0+a_1|,|a_0+a_1/(1-2M_0)|\}^2\,\Xi/T .
$$
对 $\ell-\bar\ell$ 与 $v-\bar v$ 分别应用，以三角不等式得到 $E_y=\mathbb E_X(Y-1)^2$ 和 $E_t=\mathbb E_X t^2$ 的上界。将 $x_i$ 分成小区间，用
$$
             f_i-c-h_i=\frac{2X_i h_i-2c(1-X_i)}{1-2X_i}
$$
逐段给出 $Y_i,t_i$ 的上下界。取 $m_i=kX_iY_i$，有
$$
 \rho_i=m_i(1-z_i^2),\qquad Z_i=\frac{z_i}{1-\rho_i},\qquad
 E_Z=(k-1)\sum_i\frac{X_i t_i^2}{Y_i-kX_i(Y_i^2-t_i^2)} .
$$
若 $M\ge\max m_i,\ M\le(1-M/k_0)/2$，则 $D_i\le p_i\le1/2$。因 $m_i<1/2$，$|Z_i|$ 随 $|z_i|$ 和 $m_i$ 均递增，$E_Z$ 分母随 $Y_i$ 及 $|t_i|$ 均递增。所以可取分段端点。另有
$$
 -2R-M_0 E_t\le B_{\rm e}/k-1/d-\mathcal V/T^2
       \le 2R+M_0 E_y,\qquad R=\sqrt{x\mathcal V E_y/T^3},
$$
这由 $B_{\rm e}/k=\sum X_i^2(Y_i^2-t_i^2)$ 展开并用 $\mathbb E_X(Y-1)=0$ 得到。与 $[0,M]$ 的 $B_{\rm e}$ 范围相交后，仍按 (78) 检验两条方向条件。

### 26.4 先条件化一个最小目标

设 $z$ 为一个最小目标，$g_z=g(z)$。用横线表示原尾部的量，删去该目标后仍以第 25 节无横线的记号表示余下尾部的量。余下的 $g_i$ 保持原值，$T=\bar T-z,\ H=\bar H-zg_z$，权重 $X,h,f$ 重新计算。设最小目标入选的概率 $q=z(1-g_z)$。若入选，由 (70) 必须使余下标签的条件边际为
$$
        p_i^{(1)}=x_i\frac{1-\beta-g_z-g_i}{1-g_z}
                  =x_i[P_1/T+h_i/(1-g_z)] .
$$
当 $q=0$ 时可用同一式作辅助计算。记
$$
 \begin{gathered}
 R=\frac{\beta T+g_zH}{1-g_z},\quad \zeta=1-q-R,\qquad
 P_1=\bar P+\zeta-1,\qquad
 P_0=\bar P-\frac{q\zeta}{1-q},\\
 m_1=\frac{J/(1-g_z)-(T-1)P_1}{T}
     =\frac{(\bar T-1)(g_z+\beta)-\bar D}{1-g_z},\qquad
 \lambda_1=m_1/P_1 .
 \end{gathered}                                                       \tag{84}
$$
在入选状态采用两层相邻整数，均值 $P_1$，上层不超过 $n-1$，两层都取 $W^{\lambda_1}$。只要 (78) 验证成功，条件边际由 (71) 给出。令 $\varphi(t)=\{t\}(1-\{t\})$，其中 $\{t\}$ 是小数部分。则
$$
 \begin{aligned}
 J_1&=P_1(P_1-1)+\varphi(P_1),&
 V_0&=\frac{\bar V-q\varphi(P_1)-q\zeta^2/(1-q)}{1-q},\\
 J_0&=P_0(P_0-1)+V_0=\frac{J-qJ_1}{1-q},&
 \mu&=-\frac{q\lambda_1 J_1}{(1-q)J_0},\\
 D_0&=\frac{D+qm_1}{1-q}+\mu P_0
     =\frac{D+q m_1[1-(J_1/P_1)/(J_0/P_0)]}{1-q}.
 \end{aligned}                                                       \tag{85}
$$
方差式直接对原尾计数在两状态上用全方差公式。未入选时，对 (82)、(83) 改用 $P_0,V_0,J_0,D_0$，并把 (79) 中的 $e_i$ 换为 $e_i+\mu f_i$。实际层概率的归一化分母仍是余下尾部的原始 $J$，因为平移前后的线性边 $W^\lambda$ 总和都为 $J$。具体地，未入选时的异项混合矩为
$$
            (J_0/J)\,W^\mu .
$$
入选时为 $(J_1/J)\,W^{\lambda_1}$。由 $\mu$ 的定义，按两状态概率加总即为 $W$。边际只须观察未入选时的线性倾斜总量为 $P_0\mu-D_0$，入选时为 $m_1$，按两状态加总等于 $-D$。与 (72) 一致。和删去的目标相连的异项已由 $p_i^{(1)}$ 实现。

使用 $\mu$ 平移时，(80) 的充分条件改为
$$
 Q(1-M_0)\ge 2|C|[(1+|\mu|)M_0+\epsilon]+\epsilon^2,\qquad
             \epsilon=3M_0+|\mu| .
$$
这是因 $\|x(e+\mu f)\|_2\le\epsilon\sqrt A$ 且 $\sum x_i(e_i+\mu f_i)=(\mu-1)Tc$。在 26.3 节把 $L$ 换为 $L+\mu$，$A$ 换为 $A+B\mu$，$B$ 保持不变。程序容许只在 $\mu$ 的区间两端作层检验。确实，固定轮廓的真实 $P_0,V_0,D_0$，将 $\mu$ 临时改为任一端点，所得整个未入选状态联合律的边际与异项分别关于该端点仿射。因此可在两端联合律之间插值到真实 $\mu$。入选时对 $\lambda_1$ 的端点检查同理。

未入选状态的 (83) 还可由原来的 (75) 收紧。设 $\Psi_j(s)$ 为整数 $k$ 上 $(k-j)(k-j-1)$ 的分段线性插值。则
$$
 (1-q)[V_0+(P_0-j)(P_0-j-1)]
               =\bar\Pi_j-q\Psi_j(P_1+1).
$$
$\Psi_j$ 非负且凸，取 $P_1+1$ 两个端点的最大值即为上界。至于余尾的离散度，以 $t'=T/(d-1)$ 记新均值，则
$$
 T g(t')-H=\bar\delta-L_{\bar t}(z)-(d-1)L_{\bar t}(t')
                \le\bar\delta-L_{\bar t}(z).
$$
故可用 (76) 重新估计第二小的目标。另按最大目标区间细分时，若其下端严格大于 $t'$ 的上界，还可从该损失中再扣除最大目标必占的 $L_{t'}(x)$，再估计第二小的目标。

### 26.5 允许使用零层余量的不对称二次修正

仍用 26.2 节的 $p,v_0,d_0,w_r,L_r,\alpha_r,\omega_r$，本节取 $\mu=0$。改选
$$
   0<h_*\le\min(w_{-1}L_{-1}^2,w_1L_1^2),\qquad
   \nu_r=h_*(1,-2,1)_r/w_r,\qquad Z_r=\pm\sqrt{L_r^2-\nu_r}.
$$
三个根号可独立选符号。这仍然保证 $\sum\alpha_r\nu_r=\sum\omega_r\nu_r=0$。定义
$$
 a=\sum_r\omega_r Z_r,\qquad b_0=\sum_r\alpha_r Z_r-a,\qquad
 \chi=\frac{Z_{-1}-aL_{-1}-b_0}{b_0\nu_{-1}},
$$
并要求 $b_0\ne0$。向量 $Z-aL-b_0\mathbf1$ 同时与 $\alpha,\omega$ 正交。因 $\sum\alpha_r=1,\sum\omega_r=0,\sum\omega_r L_r=1$，两行独立，故
$$
              Z_r=aL_r+b_0(1+\chi\nu_r).
$$
对每一组取
$$
      \ell_i=L_r f_i+\frac{Z_r-aL_r}{b_0}e_i,\qquad
      v_i=Z_r f_i+\frac{L_r-aZ_r}{b_0}e_i .
$$
用 $L_r^2-Z_r^2=\nu_r$ 展开 (79) 的第一行，第二行仍成立，共同修正矩阵变成
$$
 M_{ij}=x_i x_j\left[\chi(e_i+e_j)+\frac1{U_0}
 \left(f_i f_j-\frac a{b_0}(f_i e_j+e_i f_j)
                 +\frac{a^2-1}{b_0^2}e_i e_j\right)\right].           \tag{86}
$$
因而 (82) 的权重和总矩计算不变，26.3 节只须按新的两列计算中心化系数。此时 $S=\sum_{i\ne j}M_{ij}$ 可能为正，须额外控制它对总层质量的贡献。

有 $\sum x_i(T-x_i)e_i=-\sum x_i^2 h_i$，因为 $\sum X_i f_i=\sum X_i^2 f_i=c$。又因 $X_i$ 关于 $h_i$ 递增且 Lipschitz 常数至多 $(1-2y)^2/(T\kappa)$，由两个独立副本的协方差表示得
$$
              0\le\sum x_i^2 h_i\le (1-2y)^2\Xi/\kappa .
$$
沿用 26.1 节的 $A$，有 $A\le A_+=x[\Xi/(1-2M_0)^2+Tc^2]$，因为 (77) 证明给出 $\mathbb E_X(f-c)^2\le\Xi/[T(1-2M_0)^2]$。因此
$$
 \begin{aligned}
 B_*&=M_0-1+8M_0|a/b_0|
      +M_0[(a^2-1)/b_0^2]_++9M_0^2[(1-a^2)/b_0^2]_+,\\
 S&\le S_+:=2[-\chi]_+(1-2y)^2\Xi/\kappa +[B_*]_+ A_+/U_0 .
 \end{aligned}
$$
设第 $r$ 组的可用整数范围为 $[k_r^-,k_r^+]$。按 26.2 节仍有 $\sum_{r,k}\pi_{rk}\nu_r\ge0$。从 $1/k$ 中扣除在 $m$ 处的切线，余项为 $(k-m)^2/(km^2)$。切线总贡献因 (81) 为零。舍去中间组的非正项后可得
$$
    \sum_{r,k}\pi_{rk}\nu_r\le
    Z_+:=\sum_{r=\pm1}\nu_r a_r
       \max_{k=k_r^-,k_r^+}\frac{(k-m)^2}{km^2}.
$$
只要 (83) 的左端至少为 $S_+Z_+/J$，仍有 $\sum\widehat\pi_{rk}\le1$，零层补齐余量即可。检验时可将 (83) 左端合写为 $1+A_0J-2B_0P+2C_0D$，其中
$$
  A_0=\sum_r\frac{\alpha_r}{j_r(j_r+1)},\qquad
  B_0=\sum_r\frac{\alpha_r}{j_r+1},\qquad
  C_0=\sum_r\frac{\omega_r}{j_r+1}.
$$
对 $\delta$ 取两个端点，再乘 $1-2T/d$，得 $T$ 的二次式。程序在端点和区间内的驻点求下界。

### 26.6 重放与算术复核

[有理程序](universal_geom_rotate.py)沿用第 25 节的主划分。每个格子的清单写明 $d,n,h$、可用的构造和深度上限。rotate 使用 26.1 至 26.3 节，condition 还可用最小目标条件化，split 允许在条件化中划分最大目标，skew 还可用 (86)。候选层参数可由浮点筛选，所有接受均须用有理数和根式外包完整检验。可选的 [C++ 筛选](universal_geom_hint.cpp)只替代浮点预筛，重放不依赖编译器。

| 清单 | 格数 | 主划分节点 | 最大深度 | 备注 |
|---|---:|---:|---:|---|
| [首格](universal_geom_rotate1.csv)及[重放](universal_geom_rotate1.log) | 1 | 3,423 | 22 | $(169,37)$ 的 493 个叶盒用到 (79) |
| [第二批](universal_geom_rotate2.csv)及[重放](universal_geom_rotate2.log) | 4 | 22,622 | 26 | 4,645 个叶盒用到 (79) |
| [第三批](universal_geom_rotate3.csv)及[重放](universal_geom_rotate3.log) | 2 | 6,810 | 23 | $(145,33)$ 的 1,224 个叶盒用到 (79)，$(49,14)$ 用第 27 节 |

[独立核对](universal_geom_rotate_audit.py)用有理数直接展开 (79)，按有序对求和，把两列中的平方根消去后计算抽样归一化、各层矩和混合后的所有边。它还对条件化轮廓核对 (84)、(85)、标记点边和条件边，再重建原矩。记录共 247 个轮廓，其中 120 个使用条件化，余尾三组的相邻整数层合计 1,482 个，按类计数含 30,283,260 个有序标签对。

[不对称核独立复核](universal_geom_skew_audit.py)另选有理 $Z_r$，再由 $L_r^2-Z_r^2$ 反解参考分布，检查 (86)、切线界、二次式消去、总概率及全部矩。记录共 99 个轮廓，其中 $S>0$ 的 33 个，按类计数含 14,973,840 个有序对。这两项复核用于验证恒等式，各格覆盖依赖区间重放。

~~~text
python -B universal_geom_rotate.py check universal_geom_rotate1.csv
python -B universal_geom_rotate.py check universal_geom_rotate2.csv
python -B universal_geom_rotate.py check universal_geom_rotate3.csv
python -B universal_geom_rotate_audit.py
python -B universal_geom_skew_audit.py
~~~

## 27. 为小维度收紧两个水位界

### 27.1 第二高目标给出水位的上界

沿用第 25.1 节的锚点分段，第二高目标假设给出 $\tau<x\le M$。若 $M<1/2$，由 $g(\tau)=-\sigma$ 及严格单调性，
$$
                  s_0<\sigma\le s_*=-g(M).
$$
若 $s_*\le s_0$，这一段完成排除。其余情况按[有限水位第 19.2 节](FINITE_BRIDGE_ZH.md)取 $\ell$ 使得 $E=bF\le n\sigma g(\ell)$。把第 19 至 22 节已经验证过的各水位充分条件写成
$$
                     E+a\sigma^2+j\sigma+c\le0,\qquad a>0 .
$$
舍去 $c>0$ 的行，余下任一行只要满足
$$
            g(\ell)\le q_*=-\frac{a s_*^2+j s_*+c}{n s_*},
$$
即可在 $0,s_*$ 两端验证 $n\sigma g(\ell)+a\sigma^2+j\sigma+c\le0$，中间由凸性成立。取各行最大 $q_*$。若 $q_*\ge\eta$，所有 $\ell$ 均已覆盖。若 $0<q_*<\eta$，原四次式只须再验证
$$
           0\le\ell\le\frac{\eta-q_*}{1-\beta-2q_*}.
$$
若 $q_*\le0$ 则保留原区间 $[0,\theta]$。该缩短只用于排除第二高目标，后续唯一高的联合律仍用原目标区间。

### 27.2 在同一个四次式里保留尾目标和

第 25.3 节对 $T$ 和 $\delta$ 作分段。在任一子盒 $[L,U]\times[w,W]$ 上取同样的 $y_-,x_+,C_y$，要求 $e=g(y_-)>0$。记
$$
 A=\eta-(1-\beta)T/d,\quad B=1-2T/d,\quad R=n-T,\quad
 H_p=TA,\quad D_p=BR,\quad S=H_p-\delta B .
$$
整个子盒 $B,R$ 严格正。现在 $\sigma=S/D_p$。由 $E=nH^2/(TR)+\Xi$ 和 (76)，并合并 $\delta^2$ 项，
$$
 E D_p^2\le
 n(H_p-2\delta B)AR+\delta^2 B D_p+
 [(\eta-g(x_+))\delta-C_y]D_p^2=:\mathcal E .                         \tag{87}
$$
这一步保留了 $H$ 和 $R$ 中的同一变量 $T$。端点 $T=0$ 可以清分母后的多项式延拓处理。

写 $T=L u+U v$，其中 $u,v\ge0,\ u+v=1$。把 $H_p-wB$ 和 $D_p$ 都展开成二次齐次式，次数不足处乘 $u+v$。$D_p$ 的三个系数全正，故两式对应系数比值的最大值是 $\sigma_+$ 的可用取值。按第 22.1 节固定 $C_*$，以 $H_c$ 表示该节的常数 $H$。检验
$$
 4b^2 D_p^2-4b(1+P/(nb))\mathcal E
             -H_c(eD_p+S)^2-C_*(eD_p-S)^2\ge0 .                    \tag{88}
$$
它关于 $\delta$ 凹，只需代入 $w,W$。每次得到关于 $u,v$ 的四次齐次式，五个系数全非负即通过。在任何实际轮廓上，(87) 和 (88) 立即给出 (54)。

[有理程序](universal_geom_rotate.py)中，tight 在 rotate 上增加本节两项，high 在 skew 上增加本节两项，fine 还把末端的最小目标分段深度提高至九层。$(49,14)$ 的整格检验需先排除第二高目标，随后主盒及最小目标子盒共 1,552 次按水位通过，余下叶盒由容量和四层式处理。

## 28. 逐个整数验证各层

对第 25.2 节两组的 $q_-,q_+$，取各自允许的相邻整数 $j,j+1$ 和 $l,l+1$。设负、正振幅为 $a,u>0$，并记
$$
 \alpha=\frac{u/[j(j+1)]+a/[l(l+1)]}{a+u},\quad
 \zeta=\frac{u/(j+1)+a/(l+1)}{a+u},\quad
 \gamma=\frac{1/(l+1)-1/(j+1)}{a+u} .
$$
则 (74) 的余量为
$$
 \frac{u\Pi_j/[j(j+1)]+a\Pi_l/[l(l+1)]
      -2D[1/(j+1)-1/(l+1)]}{a+u}
             =1+\alpha J-2\zeta P+2\gamma D .
$$
因此可以把 (86) 后的二次式方法用于两组，同时保留 $\Pi_j,\Pi_l,D$ 对 $T,\delta$ 的依赖。乘以 $1-2T/d$ 后，关于 $\delta$ 仿射，关于 $T$ 次数至多为二。程序先对 $\delta$ 取端点，再对 $T$ 取端点和区间内的极小点。

若一组层的可能整数覆盖 $k_0,\ldots,k_1$，对每个 $k$ 独立检验 (78)，可在不同整数层选不同行和不同中心。固定振幅、参考参数与层间混合权的公式均保持不变。例如检验 $k=k_1$ 时，可用该层自己的 $T_b$ 和 $K_0/k$。single 在 tight 上启用这两项，single-fine 还细分最小目标，single-high 在 high 上启用这两项。只要每组每个实际可能的整数都通过，原混合矩恒等式直接成立。

[独立有理复核](universal_geom_tight_audit.py)不导入搜索程序，直接从误差平方和核对 (87)、(88) 以及两组余量，再用五阶差分验证次数。记录含 78 个轮廓、7,854 个坐标、6,825 个第二高水位样点、546 个四次式样点、858 个系数比值样点和 936 个两组余量恒等式。

| 清单 | 格数 | 主划分节点 | 最大深度 | 使用 (79) 的叶盒 |
|---|---:|---:|---:|---:|
| [第四批](universal_geom_rotate4.csv)及[重放](universal_geom_rotate4.log) | 3 | 3,411 | 22 | 0 |
| [第五批](universal_geom_rotate5.csv)及[重放](universal_geom_rotate5.log) | 2 | 8,442 | 22 | 1,653 |
| [第六批](universal_geom_rotate6.csv)及[重放](universal_geom_rotate6.log) | 5 | 19,759 | 22 | 8,181 |

~~~text
python -B universal_geom_rotate.py check universal_geom_rotate4.csv
python -B universal_geom_rotate.py check universal_geom_rotate5.csv
python -B universal_geom_rotate.py check universal_geom_rotate6.csv
python -B universal_geom_tight_audit.py
~~~

## 29. 在同一个整数大小上混合两种振幅

第 25 节只用了四个矩条件。把每一项记为 $(k,\lambda,X)$，其中 $k$ 为整数大小，$\lambda$ 为线性边权 (71) 的振幅，$X=k\pi\ge0$。条件等价于
$$
 \sum X=P,\quad \sum(k-1)X=J,\quad
 \sum X\lambda=-D,\quad \sum(k-1)X\lambda=0,\qquad
 \sum X/k\le1 .                                                      \tag{89}
$$
每一项独立用 (78) 检验。选 $m-r,m,m,m+s$ 四项，振幅依次为 $-a,-b_0,v,u$，其中 $r,s$ 正整数，$a,u>0,\ b_0,v\ge0,\ b_0+v>0$。记外侧权为 $X_-,X_+$，中间两项合计为 $X_0$、合计倾斜为 $Y_0$。设 $q=J-(m-1)P$，则
$$
 \begin{aligned}
 X_-&=\frac{(m-1)D-uq}{r(a+u)},&
 X_+&=\frac{(m-1)D+aq}{s(a+u)},\\
 X_0&=P-X_--X_+,&
 Y_0&=-D+aX_--uX_+.
 \end{aligned}                                                       \tag{90}
$$
确实，第二个矩减 $(m-1)$ 倍第一个矩给出 $sX_+-rX_-=q$，第四个矩减 $(m-1)$ 倍第三个矩给出 $suX_++raX_-=(m-1)D$。中间两项取 $(vX_0-Y_0)/(b_0+v)$ 与 $(b_0 X_0+Y_0)/(b_0+v)$。于是只需检验 $X_\pm\ge0$ 及
$$
    -b_0X_0\le Y_0\le vX_0,\qquad
    1-P/m-\frac{rX_-}{m(m-r)}+\frac{sX_+}{m(m+s)}\ge0.
$$
这五个量都是 $P,J,D$ 的仿射函数，都可清分母后用同一个二次式判据。程序称这一分支为 pivot。

## 30. 用大小加权把三个矩压到二维

令 $q=J/P,\ h=D/P$。这里 $h$ 是辅助比值，与清单上的下界分支编号无关。取一个整数 $m$，并在整个子盒内选定常数 $w>0$ 满足
$$
                wP\le J-(2m-1)P+m^2=V+(P-m)^2.                     \tag{91}
$$
给 $(q,h)$ 取一个矩形外包。对于每个角 $(q_j,h_j)$，定义
$$
 p_j=\frac{m^2}{2m-1+w-q_j},\quad J_j=p_j q_j,\quad
 v_j=J_j+p_j-p_j^2,\quad d_j=p_jh_j .
$$
在每个角分别用第 26.2 节的参考三层，代入 $p_j,v_j,d_j$，要求三个概率都严格为正。该角可以独立选择 $L_0,C,Q$，只须满足 (79) 至 (81) 及对应整数 $k=m-1,m,m+1$ 的层检验。所用 $X_i,h_i,f_i$ 与边权 $W$ 均来自同一个真实轮廓。

取任意凸系数 $\gamma_j$ 把 $(q,h)$ 表为四个角的凸组合。第 $j$ 角的原始层系数为
$$
                 \pi_{jk}=\gamma_j P\pi^*_{jk}/p_j .
$$
由 (91) 可得
$$
             \sum_{jk}\pi_{jk}
                  = P\sum_j\frac{\gamma_j}{p_j}
                  =\frac{(2m-1+w)P-J}{m^2}\le1 .                   \tag{92}
$$
以真实的 $J$ 作归一化分母，实际概率为 $\pi_{jk}(J+\nu_{jk}S_j)/J$。每角单独满足 $S_j\le0$，且三层上 $\pi_{jk}^*k\nu_{jk}$ 与 $(1,-2,1)$ 成正比例。故 $1/k$ 的凸性使实际总质量只减不增。总边际和异项矩按第 26.2 节计算，其中
$$
 \sum_{jk} k\pi_{jk}=P,\quad
 \sum_{jk} k(k-1)\pi_{jk}=P\sum_j\gamma_j q_j=J,\quad
 \sum_{jk} k\pi_{jk}(L_{jk}-1)=-P\sum_j\gamma_j h_j=-D .
$$
第四个条件 $\sum k(k-1)\pi_{jk}(L_{jk}-1)=0$ 及共同二次项的两个消去条件按每角独立成立。于是每角固定三个整数大小即可，余量补零层。程序称这一分支为 corners。

### 30.1 允许角点使用不对称修正

若把 (91) 右端再减去 $r>0$，则 (92) 留下至少 $r/m^2$ 的零层余量。每一角都可独立用 (86)。设 $P\le P_+$ 且 $J\ge J_->0$，在第 $j$ 角用 $k=m-1,m,m+1$，按 26.5 节取
$$
     S_{+,j}Z_{+,j}\le \frac{r p_j J_-}{m^2 P_+}.
$$
则该角的总质量增量至多
$$
   \frac{\gamma_j P}{p_j}\frac{S_{+,j} Z_{+,j}}{J}\le\frac{\gamma_j r}{m^2}.
$$
各角加总后仍可补足零层。程序 oblique 取 $r=1/400$，并使用第 31 节的离散度上界。

### 30.2 复核

第 29 节在 $(75,20)$ 通过[正式清单](universal_geom_rotate7.csv)及[重放](universal_geom_rotate7.log)，共 6,765 个主节点，最深 23 层，11,931 个叶盒使用 (90)。[独立程序](universal_geom_corner_audit.py)另取 643 组符合 (89) 的有理输入，其中 354 组 $r\ne s$，以及 264 个矩形的 3,168 个角点层。逐层按真实 $J$ 归一化后重建总质量、一阶和二阶矩，并核对每一角的二次项消去，见记录。

第 30 节在 $(181,39)$ 通过[正式清单](universal_geom_rotate8.csv)及[重放](universal_geom_rotate8.log)，共 1,953 个主节点，最深 24 层，387 个叶盒使用四角内插。两个清单均取正单纯形下界 $h=0$。

允许 30.1 节角点使用预留量后，$(133,31)$ 也通过[正式清单](universal_geom_rotate9.csv)及[重放](universal_geom_rotate9.log)，共 3,001 个主节点，最深 24 层，608 个叶盒使用四角内插。这里的角点计数合并了 (79) 与 (86) 的情况。

[逐角复核](universal_geom_premise_audit.py)核对全部树计数，并在回溯时删去未获接受的试探记录。608 个四角叶盒中，分别有 160、30、69、18、331 个叶盒在 0、1、2、3、4 个角采用了 (86)。合计 2,432 个角中有 1,546 个使用不对称修正，见复算记录。这是当前参数选择下的实际使用量，不能由此推断其必要性。

~~~text
python -B universal_geom_rotate.py check universal_geom_rotate7.csv
python -B universal_geom_rotate.py check universal_geom_rotate8.csv
python -B universal_geom_rotate.py check universal_geom_rotate9.csv
python -B universal_geom_corner_audit.py
python -B universal_geom_premise_audit.py --corners
~~~

## 31. 给极端坐标和能量保留一项均值修正

### 31.1 对其余 $d-1$ 个坐标用 Cauchy 不等式

任取某一个尾目标 $z$。式 (76) 中除这一项之外的各项满足
$$
 \delta\ \ge\ L_t(z)\left(1+\frac{1-2z}{d-1-2T+2z}\right).
$$
事实上其余坐标的偏差之和为 $t-z$，分母 $1-2x_i$ 之和为 $d-1-2T+2z$。括号内的比值随 $z$ 递减、随 $T$ 递增。已知 $z\le z_+$ 时取 $z_+,T=L$ 就可缩小第 25.3 节用于估计单个目标的损失上界。对最大目标用前一轮上界，对最小目标用 $U/d$。

### 31.2 能量修正

记 $M\ge x=\max_i x_i$，$M<1/2$。令 $r_i=(t-x_i)/(1-2x_i)$，则
$$
 \begin{aligned}
 Q&=\sum_i(M-x_i)r_i=(1-2M)(1-2t)\delta/\kappa,\\
 \Psi&=\sum_i(g_i-g(M))L_t(x_i)
     =\frac{\kappa^2}{(1-2t)^2(1-2M)}\sum_i(M-x_i)r_i^2.
 \end{aligned}
$$
第一式由 $\sum(t-x_i)=0$ 等价改写，第二式直接代入 $g$。在 (76)、(87) 中可用 $\Psi$ 的任意下界代替 $C_y$。Cauchy 不等式给出
$$
 \Psi\ge\frac{(1-2M)\delta^2}{dM-T}.
$$
也可先删去一个最小目标 $y$，用余项的共同均值，
$$
 \Psi\ge(g(y)-g(M))L_t(y)+
 \frac{\kappa^2[Q-(M-y)(t-y)/(1-2y)]^2}
 {(1-2t)^2(1-2M)[(d-1)M-T+y]} .
$$
分母为零时相应修正取零。对 $y\le y_+<L/d$，被扣项 $(M-y)(t-y)/(1-2y)$ 随 $y$ 递减、随 $t$ 递增。以区间端点包住中括号，再取到零的距离平方。两种修正下界取大即可。sharp 取本节两项并在第 29 节细分最小目标。

### 31.3 把一个标记点的条件矩放进四项公式

沿用第 26.4 节的条件化，允许标记一个最大目标。此时 $g_z$ 可以为负，(84)、(85) 都是代数恒等式，仍然成立。只要 $0\le q<1$、两种状态能各自实现，按两状态混合即可。程序对每个有符号乘积逐个取区间端点。使用最大目标时先处理 $x\le a$ 下的普通联合律，再将 $a\le x\le x_+$ 划分成小段逐个处理。删去标记点后以 $d-1$ 个剩余目标重算离散度，最大和最小目标各自的占用项仍按第 26.4 节扣除。

在未入选状态下，将 (90) 的输入换为 $P_0,J_0,D_0$。对每一项的实际振幅用 $\lambda+\mu$。固定轮廓时，$W^{\lambda+\mu}$ 的边和边际关于 $\mu$ 仿射，故程序 marked 只需对 $\mu$ 的两个端点检验。对式 (90) 最后的五个仿射量，代入 $q=J_0-(m-1)P_0=P_0(P_0-m)+V_0$，关于 $V_0,D_0$ 仿射，关于 $P_0$ 二次，可在盒上精确取下界。

还可固定四个实际振幅，把 $\mu$ 放到权重中。实际总倾斜要求为 $\mu P_0-D_0$，异项总倾斜为 $\mu J_0$。于是
$$
 \begin{aligned}
 X_-&=\frac{(m-1)D_0+(\mu-u)q}{r(a+u)},&
 X_+&=\frac{(m-1)D_0+(\mu+a)q}{s(a+u)},\\
 X_0&=P_0-X_--X_+,&
 Y_0&=\mu P_0-D_0+aX_--uX_+.
 \end{aligned}                                                       \tag{93}
$$
程序 residual 对 $\mu$ 的两个端点分别验证五个仿射量，插值后即可实现中间的实际权重。程序 maximum 与 residual 都允许对最大目标作上述分段处理。第 31.1 与 31.2 节的离散度恒等式用78 个有理轮廓核对。标记最小和最大目标各用 42 个轮廓核对 (84)、(85) 及原始矩消去，见独立记录。

程序 unified 允许在各叶盒选用本节的条件四项和第 30.1 节的四角内插。末端的最小目标区间分割到至多八层，层几何通常分成十二个标签小段。

## 32. 按总重复次数收紧最大尾目标

本节沿用第 19.3 节的真实极值 $B$ 和 $f_i=e_i/\kappa_B$。设 $x_i$ 是 $d$ 个尾目标，$x=\max x_i,\ y=\min x_i$。令
$$
 a_i=\frac{x_i^2}{1-2x_i},\qquad u_i=a_i-f_i,\qquad
 Z_*=\sum_i a_i=\frac{T^2}{d-2T}+\frac{\delta}{\kappa}.
$$
其中 $\kappa$ 仍来自构造联合律的下界 $b$。由[有限几何第 18.1 节](FINITE_BRIDGE_ZH.md)，真实律中 $R_i=\mathbb E K_i(K_i-1)=\kappa_B(1-2x_i)u_i$，故 $u_i\ge0$。与第 25 节层间倾斜方向的记号不同，这里的 $f_i$ 始终表示真实极值的误差。

将第 15.3 节第一式除以 $\kappa_B$，代入 $f_i=a_i-u_i$，用 $2x_i a_i=a_i-x_i^2$，得到
$$
 \boxed{\quad
 \sum_i [d-2T-(n-1)(1-2x_i)]u_i
           \le(d-2T)Z_*-T^2=(d-2T)\delta/\kappa .
 \quad}                                                             \tag{94}
$$
当 $d-2T>(n-1)(1-2y)$ 时，因所有 $u_i$ 非负，立刻有
$$
       \sum_i u_i\le\Delta_*=
       \frac{(d-2T)\delta}{\kappa[d-2T-(n-1)(1-2y)]}.
$$
这一界在 $\delta=0$ 时严格给出所有 $u_i=0$。

另取 $x_i=x$。第 19.3 节在 (44) 之前的求和式右端可精确写为
$$
 \begin{aligned}
 &x[T-(n-1)x]+\sum_j(x-x_j)(x_j+2f_j)\\
 &\qquad=2xT-(n-1)x^2-(1-2x)Z_*-2\sum_j(x-x_j)u_j .
 \end{aligned}
$$
由此得另一条下界
$$
 f_i\ge
 \frac{2xT-(n-1)x^2-(1-2x)Z_*-2(x-y)\Delta_*}
 {d-2T-(n-1)(1-2x)}.                                               \tag{95}
$$
对 $T\in[L,U],\ \delta\in[w,W]$，给最小目标取已证下界 $y_-$，以 $U,W,y_-$ 代入 $\Delta_*$ 作常数上界。$Z_*$ 中只将 $\delta$ 换成 $W$，保留 $T$。此时 (95) 分子对 $T$、$x$ 分别凹，分母是正仿射函数。故在 $x\in[z,u]$ 时，比较四个角的比值即可，因为分子减去任一常数乘分母仍分别凹。取该下界与零的较大值代入 (29) 和 (55) 即可继续排除大尾目标。程序 refined 仅在分母条件满足时启用本节，原有的最大目标上界在此之前已经验证。

### 32.1 正式清单的生成

[逐格有理检验](universal_geom_batch.py)使用与[重放程序](universal_geom_rotate.py)相同的整格方法。只有整棵主树通过、叶盒计数与二叉树恒等式一致时，才把该格按 $(d,n)$ 有序写入清单及对应的 PASS 记录。探索日志单独保存，深度或节点上限导致的未通过不表示反例。每一份清单均可由重放程序的 check 命令直接检验。可选的本地 C++ 批量预筛只提供参数候选，不能替代有理检验。

第 32 节的消元和亏损上界已在 78 个有理轮廓 上逐项重算，覆盖 7,854 个坐标。另有 $(206,43)$ 在[第十批清单](universal_geom_rotate10.csv)及[逐格记录](universal_geom_rotate10.log)中用 unified 通过，3,873 个节点，最大深度 23。该格没有用到 (94) 和 (95)。

## 33. 同时保留交换符号、整数计数和非零均值

沿用第 16 节的符号 $Q$，取 $x_i=x,\ x_0=A$。设
$$
 N=K_i+K_0,\quad H=K_i-(1-Q)/2,\quad S=A+x,\quad
 W=\mathbb E N-S,\quad V_i=e_i+R_i .
$$
本节 $H$ 是非负整数，和第 25 节的总偏移量不同。由第 16 节，
$$
 \begin{gathered}
 \mathbb E[H(H+1)]=V_i,\qquad \mathbb E H\le V_i/2,\qquad
 \mathbb E (N-S)^2=B S(1-S/n),\\
 \mathbb E[NH]\ \ge\ S(\mu_i-Bx/n-(1-B)/2)-(1-2x)W/2 .
 \end{gathered}
$$
最后一行由 $\mathbb E[NK_i]=Bx(1-S/n)+S\mu_i+xW$ 及 $\mathbb E[NQ]\ge B(A-x)$ 代入。一般 $W$ 不为零。

对整数 $j\ge0$ 及 $0\le t\le l=2j+1$ 的整数 $t$，逐原子都有两个连续整数之积非负。展开后得到
$$
 \begin{aligned}
 0&\le\mathbb E[(N-j-tH)(N-j-1-tH)]\\
 &\le B S(1-S/n)+(S-j)(S-j-1)+(2S-l+t(1-2x))W\\
 &\hspace{7mm}-2tS(\mu_i-Bx/n-(1-B)/2)+t(t+l)V_i/2 .
 \end{aligned}                                                       \tag{96}
$$
确实，含 $\mathbb EH$ 的项是 $t(l-t)\mathbb EH$，因 $l\ge t$ 可以代入上界。与第 16 节不同，此处允许平方中心偏离半整数，利用真实均值修正。

### 33.1 化为四角检验

取第 32 节的 $f_i=e_i/\kappa_B$，并令 $Z=\sum_{\rm tail}f_i,\ T=n-A$。由所有计数之和是 $n$，
$$
 W=(1-B)(T-x)-\kappa_B(Z-f_i),\qquad
 V_i=\kappa_B x(x+2f_i).
$$
写 $q=1/B,\ r=2-1/n-q,\ m=n-j,\ Y=T+(t-1)x$，以及
$$
 C=2m-1+t-2Y,\qquad D=2n-2T-(t+l-2)x .
$$
(96) 的上界除以 $B$ 后化成
$$
 \begin{aligned}
 0\le {}& q[m(m-1)+tn]-tn-2(m-1)T-2[(n-1)t-(m-1)]x\\
 &+r\left[Y^2+\frac{t(l-t)}2 x^2-CZ-(tD-C)f_i\right].
 \end{aligned}                                                       \tag{97}
$$
设 $L\le T\le U,\ w\le\delta\le W_+,\ z\le x\le u$，$F_-$ 是 (95) 的非负截断下界。取第 32 节的 $\Delta_*$ 上界，则
$$
 1\le q\le1/b,\quad F_-\le f_i\le\frac{u^2}{1-2u},\qquad
 \max\left(0,\frac{L^2}{d-2L}+\frac w\kappa-\Delta_*\right)\le Z
 \le\frac{U^2}{d-2U}+\frac{W_+}\kappa .
$$
对固定 $q,Z,f_i$，(97) 右端是 $(T,x)$ 的凸二次式，因为 $r\ge0$ 且 $0\le t\le l$。其最大值在四个角中取得。对每一角，依 $C,tD-C$ 的符号取 $Z,f_i$ 的端点，再检验 $q$ 的两个端点，给出的就是整个盒上该式的上界。若最大值严格为负，该盒不可能含有真实极值。程序 lattice 用近似值选 $j,t$，所有排除都只用上述有理比较。

[逐原子核对](universal_geom_lattice_audit.py)在第 15 节的 158 个有理例子上重算 474 个有序标签对，其中 39 对的测试坐标允许重复。另核对 (96)、(97) 的 2,894 个整数选择和 252 个盒内点。该程序还将每一盒的八次角点计算与 32 个顶点的穷举比较，见记录。

## 34. 让条件矩和原始矩使用同一个二次式

第 26.4 节中的标记目标取 $z$，令 $s=1+P_1$，则入选状态下的总层数均值为 $s$。用
$$
 \nu(s)=\lfloor s\rfloor(2s-\lfloor s\rfloor-1),\qquad
 \xi=q m_1\left[1-\frac{J_1/P_1}{J_0/P_0}\right]-z(g_z+\beta).
$$
因为入选状态的总层数取相邻整数，其二阶阶乘矩等于 $\nu(s)$。设 $F(P,J,D)=c+hP+aJ+tD$。式 (84)、(85) 蕴含
$$
 (1-q) F(P_0,J_0,D_0)
    = F(\bar P,\bar J,\bar D)+t\xi-q[c+h s+a\nu(s)].                \tag{98}
$$
其中第一项仍可用第 29 节的同一二次式判据。第二项按端点取下界。方括号是连续分段仿射函数，最大值只须在 $s$ 区间两端和区间内的整数上计算。$q$ 非负，故取其两个端点即可。若 (98) 非负，则 $F(P_0,J_0,D_0)\ge0$。该式可以对 (93) 的五个量分别使用，且标记最大值时也成立。

程序 joined 对第 31 节的独立条件矩边界和 (98) 取较强者。将层核检验中的 $[y,x]$ 分成 $k$ 段时，改用节点 $y+(x-y)i^2/[i^2+(k-i)^2]$，$0\le i\le k$。各段仍进行相同的区间运算。有理复核包括 336 项 (98) 的数值恒等式和分段上界，覆盖标记最大、最小目标两种情形。

### 34.1 增加被交换标签的整数系数

在 (96) 的两个因子中同时减去 $s K_i$，其中 $s$ 为任一整数。利用
$$
 \mathbb E[K_i H]=V_i-e_i/2,\qquad
 \mathbb E[K_i^2]=V_i+Bx,
$$
则 (96) 的上界增加
$$
 s^2(V_i+Bx)+sl\mu_i-2s[Bx(1-S/n)+xW+S\mu_i]+2st(V_i-e_i/2).
$$
在 (97) 的第一行增加 $s(s+1-2m)x$，并把第二行方括号换成
$$
 (Y+sx)^2+\frac{t(l-t)}2x^2
   -(C-2sx)Z-[tD+(s-1)C-2s(s+t-1)x]f_i .                           \tag{99}
$$
对 $T,x$ 仍为凸二次式，端点选择按新系数的符号进行。程序 signed 取 $s=0,\pm1$；focus 只取 $s=0,-1$。逐原子记录另核对 5,788 个 $s=\pm1$ 的整数选择。

### 34.2 删去极端点后的精确离散度

标记目标 $z$ 后，余下 $d-1$ 个坐标按自己的均值重算第 25 节的 $\delta$。由切线差恒等式，
$$
 \delta_{\rm rem}=\delta-L_{T/d}(z)
          \left(1+\frac{1-2z}{d-1-2T+2z}\right).
$$
在 focus 中按该式上包 $\delta_{\rm rem}$，再以 $(H-zg(z))/(T-z)$ 的区间与按余下均值给出的 $G$ 区间相交。标记最大值时还可在余下的 $\Xi$ 中扣除第 25.3 节已知的最小值贡献。对 (85) 的 $V_0$ 用 $\varphi(P_1)$ 在端点及区间内的整数、半整数上取界。对 $J_1/P_1$ 直接取端点，因为在 $a\le P_1\le a+1$ 时为单调递增的 $a[2-(a+1)/P_1]$，且整数处连续。只在两种条件状态都通过检验时使用。

### 34.3 正式重放

$(193,41)$ 和 $(187,40)$ 在[第十一批清单](universal_geom_rotate11.csv)及[逐格记录](universal_geom_rotate11.log)中通过 lattice，主树分别有 6,895 和 2,163 个节点，最深均为 23。两格使用第 32、33 节，没有用到第 34 节的改进。与其他分支合并时只计互异的 $(d,n)$。

~~~text
python -B universal_geom_lattice_audit.py
python -B universal_geom_corner_audit.py
python -B universal_geom_rotate.py check universal_geom_rotate10.csv
python -B universal_geom_rotate.py check universal_geom_rotate11.csv
~~~

## 35. 用锚点计数加强重复标签约束

沿用第 34.1 节，令
$$
 R=N-j-tH-sK_i,\quad g=t+s-1,\quad a=j+t+2s-2,\quad
 \lambda=\max\left(1,\frac a{g^2},\frac3{2g}\right).
$$
此处要求 $g>0,\ 0<a<n$。逐原子有
$$
 \boxed{\quad K_0 K_i(K_i-1)+\lambda R(R-1)\ \ge\ aK_i(K_i-1).\quad} \tag{100}
$$
只需考虑 $K_i\ge2,\ K_0<a$。令 $v=K_i-2\ge0,\ u=a-K_0\ge1$。由 $H\ge K_i-1$ 得 $-R\ge u+gv$，故只需
$$
 \lambda(u+gv)(u+gv+1)-u(v+2)(v+1)\ge0 .
$$
其关于 $v$ 的二次、一次和常数项依次是 $\lambda g^2-u,\ \lambda g(2u+1)-3u,\ u[\lambda(u+1)-2]$，逐项非负。

### 35.1 同一余量只用一次

重看[有限几何 (34)](FINITE_BRIDGE_ZH.md)对最大尾目标 $i$ 求和的证明。每当 $K_i\ge2$，正的尾计数至多有 $n-K_0-1$ 个。因此该求和左端至少为
$$
 (d-n+1) R_i+\mathbb E[K_0 K_i(K_i-1)]
     \ge (d-n+1+a)R_i-\lambda\mathbb E[R(R-1)] .
$$
令 $\mathcal G(f_i)$ 为 (97) 按 (99) 修改后的整个右端。在真实轮廓保持 $Z$ 不变时，把这个式子视为 $f_i$ 的仿射函数。由 (96) 有 $0\le\mathbb E[R(R-1)]/B\le\mathcal G(f_i)$。又 $R_i=\kappa_B[x^2-(1-2x)f_i]$。因此在 (95) 的推导中，令 $m=n-1-a$，得到
$$
 \begin{aligned}
 A f_i+\lambda\mathcal G(f_i)/r&\ge
     2xT-m x^2-(1-2x)Z_*-2(x-y)\Delta_* ,\\
 A&=d-2T-m(1-2x),\qquad r=\kappa_B/B .
 \end{aligned}                                                       \tag{101}
$$
式 (94) 及 $\Delta_*$ 不变，因为这里只加强最大尾目标的单项，而非总和。按 (95) 的四角法，取 (101) 右端除以 $A$ 的统一下界 $F_a$。令 $e$ 为原 (95) 给出的非负下界，故 $f_i\ge e$。再取
$$
 0<\xi\le\min\left\{\frac A\lambda,\ tD+(s-1)C-2s(s+t-1)x\right\}
$$
在整个盒内成立。第一项用下端点，第二项用四角。记右边第二项为 $K$。由 $\mathcal G(f_i)\ge0$ 及 $f_i\ge e$，
$$
 \mathcal G(e)=\mathcal G(f_i)+rK(f_i-e)
    \ \ge\ \frac{\xi\lambda}{A}\mathcal G(f_i)+r\xi(f_i-e)
    \ \ge\ r\xi(F_a-e).                                             \tag{102}
$$
这里的 $e,F_a,\xi$ 取盒内共同常数。当 $F_a>e$ 时，这比只检验 $\mathcal G(e)\ge0$ 强。减去 (102) 右端后，原有关于 $T,x$ 的凸性和关于 $1/B$ 的仿射性都仍成立。程序 debit 只在分母和 $\xi$ 的严格正性都验证通过时启用 (102)。

### 35.2 检查和复用

[逐原子算术核对](universal_geom_debit_audit.py)重算 184 组整数参数和 221,906 个计数原子，其中 161,078 个具有 $K_i\ge2,\ K_0<a$。另取 1,152 个有理点核对 (102) 的折算，见记录。

程序 staged 在同一 $T,\delta$ 盒内，用 $y_-=\lfloor16y\rfloor/16$ 作共同下界并复用 (95) 到 (102) 给出的上界。最后与每个子盒自己的离散度上界取小。缓存只复用同一个盒和同一个 $y_-$ 的证明。

## 36. 用迹缩小双方向判据的总量上限

在第 23.1 节的 (57) 中令 $m=m_0$，$0<k<m$，记 $A=k(m-k)/m$。原来要求 $K\ge\max(K_0,\min(k,m-k))$，现在可以取
$$
 K\ \ge\ \max\left\{K_0,\ 
      \min\left(k,m-k,A+1,A+\frac12+\frac{k}{m-k}\right)\right\}.      \tag{103}
$$
最后一项也可以对补变量使用。这里的 $T$ 始终为 (57) 的对角系数和。

**证明。** 只需在第 23.2 节的整个参数化中证明 $T<K$。在 (18) 中，$C_-\succeq0$，且
$$
 \operatorname{tr}(D C_+)=1+jq\sigma=1+\frac{j\sigma}{1+j\sigma}<2 .
$$
因此
$$
 \begin{aligned}
 T-\sum p_i(1-p_i)
 &=\sum D_i^2(C_+-C_-)_{ii}\\
 &\le\frac12\operatorname{tr}(DC_+)<1 .
 \end{aligned}
$$
由 $\sum p_i(1-p_i)\le A$ 即有 $T<A+1$。原来的 $T<\min(k,m-k)$ 仍然成立。在乘上负方向之前或之后，输入正定均保证 (18) 的 $C_-$ 半正定，无须预先假定 $T\le K$。内点极小值计算只取 $T\le K$ 的紧集，故其余各种函数上界保持不变。

再将 $C_+$ 两项分开。由 $D_i\le p_i$，$D_i\le1/2$，且 $T\ge4$，
$$
 \begin{aligned}
 T
 &<k-\sum p_i^2+\frac1T\sum D_i^2+\frac12\\
 &\le k-\left(1-\frac1T\right)\frac{k^2}{m}+\frac12
   =A+\frac{k^2}{mT}+\frac12 .
 \end{aligned}
$$
若 $T<A$ 已足够，否则用 $T\ge A$ 即得到 (103) 最后一项。删除确定坐标后，将它们以 $p_i=0$ 或 $1$、$D_i=0$ 补回，仍可对任一剩余的参数化点使用刚才的全体坐标论证。因此删除归纳可以固定同一个 $K$。

程序 trace 在单个整数层 $k$ 的 (78) 中，以
$$
 \max\left\{\frac{K_0}k,\ 
    \min\left(1,1-\frac km+\frac1k,1-\frac km+\frac1{2k}+\frac1{m-k}\right)
 \right\}
$$
替换第二条的 $\max(1,K_0/k)$，其中 $m$ 是当前该层使用的坐标数上界，含零占位。多个整数共用一次区间检验时保持原式。第一条、三行常数及 (61) 的区间证明不变。该替换也适用于 (79) 经过第 26.3 节化为相同逆方向输入后得到的两条检验。

[有理程序](universal_geom_trace_audit.py)检验 211 个层大小、2,627 种删除和 1,266 组双方向矩阵，见记录。其中 185 个层大小的系数严格缩小，还需考虑 (103) 的 $K_0$ 下限。

## 37. 在求逆之前变换协方差的两列

第 25 节采用的[线性边权](LINEAR_CLIQUE_ZH.md)第 1 节给出协方差
$$
 V=D-D\mathbf1\mathbf1^\mathsf T D/T
      -D(aZZ^\mathsf T-bYY^\mathsf T)D .
$$
本节 $T=\sum D_i$，$a,b$ 是该协方差的两个系数。为避免和尾部总量混淆，记 $T_x=\sum x_i$，$\eta,\kappa$ 仍使用构造尾部律的正单纯形下界。写
$$
 \begin{gathered}
 X_i=x_i/T_x,\quad m_i=kX_i,\quad z_i=r_i/(1+r_i),\quad
 y_i=X_i(1+r_i),\quad \rho_i=m_i(1+z_i),\\
 B=\sum y_i\rho_i,\qquad L=1-B/k,\qquad
 a=(k-1)L/k,\quad b=(k-1)(1-B)/k^2,\\
 Z_i=\frac{z_i}{1-\rho_i},\quad
 Y_i=\frac1{1-\rho_i}-\frac1{1-B},\qquad
 E_Z=a Z^\mathsf T D Z,\quad E_Y=bY^\mathsf T D Y .
 \end{gathered}
$$
两个向量的 $D$ 加权均值都是零。令 $\ell=b/a=(1-B)/(k-B)$。给定实数 $t$ 满足 $R=1-\ell t^2>0$，有
$$
 \widehat Z=Z-\ell tY,\quad \widehat Y=Y-tZ,\qquad
 \boxed{\quad
 aZZ^\mathsf T-bYY^\mathsf T
     =\frac aR\widehat Z\widehat Z^\mathsf T
        -\frac bR\widehat Y\widehat Y^\mathsf T .
 \quad}                                                             \tag{104}
$$
因此可在同一个协方差上调整两列，使负方向的极差减小，再用原来的两次秩一求逆和第 23 节。下面只对非负倾斜 $\lambda$ 取 $0\le t\le1/2$。

### 37.1 控制第一列能量

取 (71) 中 $c$ 的上界 $C$ 以及 $G$ 的下界 $G_-$。若
$$
                   \kappa T_x\ge2(\eta-G_-+C),
$$
则 $f_i$ 随 $x_i$ 不减。确实，固定真实轮廓的 $c,G,T_x$ 后，对 $(G-g(x)-c)/(1-2x/T_x)$ 求导并乘以正分母的平方，得到
$$
 \frac{\kappa(1-2x/T_x)}{(1-2x)^2}
       +\frac{2(G-g(x)-c)}{T_x}\ \ge\
 \kappa-\frac{2(\eta-G_-+C)}{T_x}\ \ge0 .
$$
这里用了 $T_x>4,\ 0\le x<1/2$。故 $r_i$、$z_i$、$\rho_i$、$Y_i$ 均随 $x_i$ 不减。用 $\sum X_i r_i=0$，得
$$
             Z^\mathsf T D Y=\frac{k}{L}\sum X_i r_i Y_i\ge0 .
$$
因此第一列的新能量至多为
$$
 \frac aR\widehat Z^\mathsf T D\widehat Z
      \le \frac{E_Z+\ell t^2 E_Y}{1-\ell t^2}.                       \tag{105}
$$
令 $\rho_i\in[\rho_-,\rho_+]$，用函数 $1/(1-\rho)$ 的弦给出
$$
 E_Y=\frac{k-1}{kL}\left[(1-B)\sum_i\frac{y_i}{1-\rho_i}-1\right]
      \le\frac{(\rho_+-B)(B-\rho_-)}{(1-\rho_-)(1-\rho_+)} .
$$
需将 $B$ 的区间先与 $[\rho_-,\rho_+]$ 相交，随后在交集内取最接近中点的 $B$ 计算右端。$E_Z$ 仍用第 25.5 节的上界。

### 37.2 两列的同段界

用 $B_-,B_+$ 表示交集两端，$\ell_-=(1-B_+)/(k-B_+)$，$\ell_+=(1-B_-)/(k-B_-)$。各段的两个坐标满足
$$
 \widehat Z_i=\frac{z_i-t\ell}{1-m_i(1+z_i)}+\frac{t}{k-B},\qquad
 \widehat Y_i=\frac{1-tz_i}{1-m_i(1+z_i)}-\frac1{1-B} .
$$
在 $m_i<1/2$、$-1<z_i<1$ 时，第一式的分式对 $z_i$ 递增，因为导数分子 $1-m_i(1+t\ell)>0$。先在下端取 $z_i$ 下界及 $\ell_+$，上端取 $z_i$ 上界及 $\ell_-$，再根据分子符号选 $m_i$ 端点。第二式的分式关于 $m_i$ 递增，关于 $z_i$ 的导数分子是 $m_i-t(1-m_i)$。故下端只需对最小 $m_i$ 取 $z_i$ 两端，反之亦然。设第二个分式的全体范围为 $[v_-,v_+]$，则
$$
 \operatorname{osc}\widehat Y\le v_+-v_-,\qquad
 \max_i|\widehat Y_i|\le
 \max\left\{v_+-\frac1{1-B_-},\frac1{1-B_+}-v_-\right\}.
$$
将这些量替换 (78) 的 $\omega,y_*$，以第一列新范围替换 $[z_-,z_+]$。对 (105) 用 $\ell_+$ 得到新上界 $\widehat E<1$，在 (78) 取
$$
 \widehat a_*=\frac{(1-1/k)(1-B_-/k)}
                    {(1-t^2\ell_+)(1-\widehat E)},\qquad
 \widehat b_*=\frac{(1-1/k)(1-B_-)}{1-t^2\ell_+}.
$$
第一条能量项也用 $\widehat E$，第二条使用第 36 节。程序 mixed 只在单个整数大小上尝试 $t\in\{1,2,4,6,8\}/16$。各层变换只用于证明同一个层协方差可实现，(72) 的混合方程保持不变。

[独立有理程序](universal_geom_mix_audit.py)在 180 个非均匀轮廓、900 次变换上逐项核对 (104)、(105) 和两列同段界，含 8,100 个矩阵元、2,700 次坐标检查，见记录。

### 37.3 整格检验

| 清单及逐格记录 | 方法 | 已核验的 $(d,n)$ | 主树节点 | 最深 |
|---|---|---|---:|---:|
| [第十二批](universal_geom_rotate12.csv)与[记录](universal_geom_rotate12.log) | focus | $(162,36)$ | 12,159 | 24 |
| [第十五批](universal_geom_rotate15.csv)与[记录](universal_geom_rotate15.log) | trace | $(100,25)$ | 1,991 | 20 |
| 同上 | trace | $(105,26)$ | 4,631 | 24 |
| 同上 | trace | $(116,28)$ | 2,755 | 23 |
| [第十七批](universal_geom_rotate17.csv)与[记录](universal_geom_rotate17.log) | mixed | $(84,22)$ | 33,085 | 26 |
| [第十八批](universal_geom_rotate18.csv)与[记录](universal_geom_rotate18.log) | mixed | $(79,21)$ | 37,697 | 26 |

~~~text
python -B universal_geom_debit_audit.py
python -B universal_geom_trace_audit.py
python -B universal_geom_mix_audit.py
python -B universal_geom_rotate.py check universal_geom_rotate12.csv
python -B universal_geom_rotate.py check universal_geom_rotate15.csv
python -B universal_geom_rotate.py check universal_geom_rotate17.csv
python -B universal_geom_rotate.py check universal_geom_rotate18.csv
~~~

### 37.4 主树分包与完整性

[并行程序](universal_geom_parallel.py)把同一个有理二分树分为每包 1 或 6 个节点的子任务。主进程先核验第二高目标和全局上界，再把已证明的上界交给各工作进程。非叶节点按原规则产生两个子盒，区间的公共端点保留在两侧。每包从一个根开始，若访问 $N$ 个节点、完成 $B$ 个叶盒、交回 $R$ 个未处理子树，则必须满足
$$
                         N=2B+R-1.
$$
这是因为每完成一个叶盒，待查数减少 1，每分裂一次则增加 1。主进程以排队和运行中的任务总数作 $R$ 检查同一恒等式，最终要求 $R=0$。每个用最小目标细分的主叶盒还须有至少一个二级叶盒，二级栈只有清空后才计入成功。单个失败叶盒、越过主树节点预算或中断都不会将该格列为通过。

在 $(82,21)$ 上，两进程与单进程的主树和二级叶计数相同。上表的清单都可以直接用单进程命令复算。浮点程序只建议候选参数，固定层与矩的最终判定仍用有理数。

## 38. 同时标记最小和最大的尾目标

### 38.1 两个标签的四种状态

设 $z=\min_i x_i$、$x=\max_i x_i$，且 $z<\bar T/d$，因此可取两个不同标签。横线表示原尾部，无横线表示同时删去这两个标签后的量。余下 $d-2$ 个目标沿用 (70)、(71)，因而
$$
 \begin{aligned}
 T&=\bar T-z-x,\qquad H=\bar H-zg_z-xg_x,\qquad P=T-H,\\
 D&=\bar D-z(g_z+\beta)-x(g_x+\beta),\qquad J=P(T-1)-TD .
 \end{aligned}
$$
令 $q_y=y(1-g_y)$、$e=1-\beta-g_z-g_x$。按 $z,x$ 的入选状态取概率
$$
 \rho_{11}=zxe,\qquad \rho_{10}=q_z-\rho_{11},\qquad
 \rho_{01}=q_x-\rho_{11},\qquad \rho_0=1-q_z-q_x+\rho_{11}.
$$
其中下标 $0$ 指 $00$。程序要求各项非负、$\rho_0>0$、$g_z,g_x<1$，且
$$
      \alpha_z=xe/(1-g_z),\qquad \alpha_x=ze/(1-g_x)
$$
均在 $[0,1)$ 内。这样 $\rho_{11}=q_y\alpha_y$ 对两个标记均成立。若 $z=0$ 也无须除以 $q_z$。

对每个非零状态 $s$，令 $\ell_s$ 为入选的标记个数，$S_s=\bar P+d_s$ 为含标记的总计数期望，$P_s=S_s-\ell_s$ 为余尾计数期望，$m_s=P_s\lambda_s$ 为余尾的总倾斜。条件于单独要求 $y\in\{z,x\}$ 入选时，所需总偏移和余尾总倾斜为
$$
 \begin{aligned}
 d_y&=1-q_y-\frac{\beta(\bar T-y)+g_y(\bar H-yg_y)}{1-g_y},\\
 m_y&=\frac{(T-1)(g_y+\beta)-D}{1-g_y}.
 \end{aligned}                                                       \tag{106}
$$
第一式由 (84) 立即得到，其中计数仍包含另一标记。第二式用的是同时删去两标记后的 $T,D$。事实上，余尾标签 $i$ 在此条件下的边际须为 $x_i(1-\beta-g_y-g_i)/(1-g_y)$。令 $p$ 是这些边际之和，则 $p=\bar P+d_y-1-\alpha_y$。其 $h_i$ 项的系数与 (71) 的行和相合，当且仅当 $[(T-1)p+Tm_y]/J=1/(1-g_y)$，即 (106) 的第二式。

任取常数 $d_{11},m_{11}$。分别求得
$$
 (d_{10},m_{10})=\frac{(d_z,m_z)-\alpha_z(d_{11},m_{11})}{1-\alpha_z},
 \qquad
 (d_{01},m_{01})=\frac{(d_x,m_x)-\alpha_x(d_{11},m_{11})}{1-\alpha_x}.
$$
于是两组条件边际都得到实现。每个 $s\ne0$ 取均值 $P_s$ 的两个相邻整数层，均用 $W^{\lambda_s}$。逐层检查 $4<k\le n-\ell_s$ 及 (78)。按 (85) 的仿射性，$\lambda_s$ 区间的两个端点足够。令 $J_s=P_s(P_s-1)+\varphi(P_s)$、$a_s=J_s/P_s$。在区间 $[j,j+1]$ 上 $a_s=2j-j(j+1)/P_s$，故跨整数时仍单调。

### 38.2 两个标记都未入选时的矩

以下求和均为 $s\ne0$。令 $C_*=\sum_s\rho_s d_s$。用总期望和全方差公式得
$$
 P_0=\bar P-C_*/\rho_0,\qquad
 V_0=\frac{\bar V-\sum_s\rho_s[\varphi(P_s)+d_s^2]-C_*^2/\rho_0}{\rho_0},
 \qquad J_0=P_0(P_0-1)+V_0.
$$
因为任一标记与余尾的交叉矩以及两标记间的异项均已实现，从含标记的阶乘矩等式扣除这些项后有 $\rho_0J_0+\sum_s\rho_s J_s=J$。记 $c_0=J_0/P_0$，取
$$
 \mu=-\frac{\sum_s\rho_s m_s a_s}{\rho_0 J_0},\qquad
 D_0=\frac{D+\sum_s\rho_s m_s(1-a_s/c_0)}{\rho_0}.                    \tag{107}
$$
在 $00$ 状态用 (93) 检验 $P_0,V_0,D_0$ 及平移 $\mu$。由 (107) 直接得
$$
 \rho_0 J_0\mu+\sum_s\rho_s m_s a_s=0,\qquad
 \rho_0(P_0\mu-D_0)+\sum_s\rho_s m_s=-D .
$$
这分别消去异项和边际的额外倾斜。与 (85) 相同，所有层的实际归一化分母都是余尾的 $J$。

还可把 (98) 应用于四个状态。令
$$
 \xi=\sum_s\rho_s m_s(1-a_s/c_0)-z(g_z+\beta)-x(g_x+\beta).
$$
若 $F(P,J,D)=c+hP+aJ+tD$，则
$$
 \rho_0F(P_0,J_0,D_0)
 =F(\bar P,\bar J,\bar D)+t\xi-
       \sum_s\rho_s[c+h S_s+a\nu(S_s)].                              \tag{108}
$$
等式中用含标记总层数 $S_s$，因为各状态内的总层数也只取相邻整数。方括号按第 34 节在分段端点取上界。

### 38.3 余尾几何与复核

以 $\bar t=\bar T/d,\ t=T/(d-2)$，则
$$
 Tg(t)-H=\bar\delta-L_{\bar t}(z)-L_{\bar t}(x)
   -\frac{\kappa(z+x-2\bar t)^2}{(1-2\bar t)^2(d-2-2T)} .
$$
这来自同时删去两个点后的切线差。程序对右侧给出上界，再用 (76)、(77) 估计剩余极值、离散度和能量。只有几何必要条件相互矛盾时才可以排除子盒。某个选择的条件概率、层数或权重不合格时，该构造仅返回未证。所有最大目标分段都成功后，才把相应的最小目标子盒计入通过。

[双标记有理区间程序](universal_geom_dual.py)的 double 方法用 (93)、(108) 验证 $00$ 状态。[独立有理算术检查](universal_geom_dual_audit.py)从逐坐标原始边权计算条件矩，再核对四状态混合、余尾异项、标记交叉矩、均值位移与 (108)。记录覆盖 112 组轮廓，其中 14 组 $z=0$、22 组 $g_x<0$，共核对 336 个联立恒等式、3,024 个边际与标记异项、8,176 个余尾异项。此项检查只复核矩公式。整格结论须以全树通过的清单和日志为准。

### 38.4 整格记录

第十九批的 [清单](universal_geom_rotate19.csv)与 [逐格记录](universal_geom_rotate19.log)给出 $(89,23)$，方法 double，主树 61,295 个节点，最深 26，二级叶盒中有 2,214 个使用双标记。同批的 $(74,20)$ 触及 85,000 节点预算，未计入该清单。

~~~text
python -B universal_geom_dual_audit.py
python -B universal_geom_rotate.py check universal_geom_rotate19.csv
~~~

## 39. 条件化后允许两组相邻大小互不重叠

在第 26.4 节或第 38 节的未选状态，简记条件矩为 $P,J,V,D$，平移为 $\mu$。对于实际振幅 $-a,u$ 的两组，记 $X$ 为组内 $\sum k\pi$，$Y$ 为组内 $\sum k(k-1)\pi$。解四个线性矩条件，得到
$$
 \begin{array}{c|cc}
  & (a+u)X & (a+u)Y \\ \hline
  -a & P(u-\mu)+D & (u-\mu)J\\
   u & P(a+\mu)-D & (a+\mu)J .
 \end{array}                                                        \tag{109}
$$
事实上两组的 $X$ 和 $Y$ 总和分别为 $P,J$，乘上实际振幅后总和分别为 $\mu P-D,\mu J$，恰是 (93) 的要求。程序取 $u>\mu$ 且 $a+\mu>D/P$，保证两组正质量。

在 $k\pi$ 下，组内大小期望为 $1+Y/X$。分别取包住这个均值的两组相邻整数 $i,i+1$ 及 $j,j+1$，用 (78) 逐层验证，层数可以完全不同。第一组概率之和是 $(2iX-Y)/[i(i+1)]$，第二组类似。故补足零层的充要条件为
$$
 \begin{aligned}
  0&\le a+u+A J-2B P+2C D,\\
  A&=\frac{u-\mu}{i(i+1)}+\frac{a+\mu}{j(j+1)},\quad
  B=\frac{u-\mu}{i+1}+\frac{a+\mu}{j+1},\quad
  C=\frac1{j+1}-\frac1{i+1}.
 \end{aligned}                                                       \tag{110}
$$
先在整个盒上外包两组均值，枚举可能的 $i,j$。对固定 $i,j$，(110) 关于 $\mu$ 仿射，检查两端即可。在每一端既可用 $J=P(P-1)+V$ 对 $P$ 的凸二次式取下界，也可用 (98) 或 (108) 回到原始矩。若选择最大目标分段后，所有更大分段已按从大到小的顺序通过，余下各段允许合用一个已验证的最大目标上界。

这里有两种不同的分段顺序。记 $x$ 为实际最大尾目标，初始 $L/d\le x\le x_+$。第 31.3 节先对 $x\le a$ 的部分用原联合律，后用标记最大标签的条件律逐段覆盖 $[a,x_+]$。[双标记程序](universal_geom_dual.py)的 pair 则从上端开始，二分后先压入左段，后压入右段，每次从栈顶取出。若在 $[a,b]$ 改用统一上界，则 $[b,x_+]$ 的分段都已通过，待处置的 $[a,b]$ 及栈中所有区间都包含在 $[L/d,b]$ 内。此时必须重新验证整个 $x\le b$ 的子域。两种调用都保持 $T,\delta$ 和最小目标的原区间，只增加一个最大值上界，并暂时禁止再次调用这两种分段。故这里不会循环援引待证命题。各区间端点同时保留在相邻两段。

[adjacent 的独立核算](universal_geom_adjacent_audit.py)用相邻整数层的实际概率检查 (109)、(110) 和平移插值。记录中共有 1,800 组参数，其中 1,139 组概率和不超过 1，包含 228 组四个大小互异的例子。另 661 组只核对负余量的计算。共核对整数分段和仿射插值 16,200 项。原生与 Python 参数建议核对中，两种实现对 8 个局部盒分别应用 double、adjacent，两种提议方式得到相同的通过状态和叶计数。局部盒来自探索日志中的十进制近似，仅作回归测试。

## 40. 用亏损的加权均值改进最大目标上界

仍用第 32 节的 $a_i,f_i,u_i$，设 $L\le T\le U,\ \delta\le W$。写
$$
 t=L/d,\quad D_*=d-2U,\quad N=n-1,\quad C_*=D_*-N,\qquad
 M=(1-2t)^2 W/\kappa .
$$
在本节取 $C_*>0,\ 0<t<1/2$。记 $v=\sum u_i$，当 $v>0$ 时取 $\bar y=\sum x_i u_i/v$。由 $0\le u_i\le a_i=x_i^2/(1-2x_i)$，零目标的权重为零。对正目标，函数 $s\mapsto(t/s-1)_+^2$ 凸且递减。由 Jensen 不等式、
$t\le T/d$ 和 (76) 得
$$
 v(t/\bar y-1)_+^2
 \le \sum_{x_i>0} (t/x_i-1)_+^2u_i
 \le \sum_i \frac{(x_i-T/d)^2}{1-2x_i}
 \le M .
$$
因此 $\sum x_i u_i\ge h(v):=tv/(1+\sqrt{M/v})$，在 $v=0$ 时取 $h(0)=0$。将 (94) 除以 $d-2T$，利用 $x_i<1/2$，再用 $D_*$ 替换分母，得到
$$
                  C_*v+2N h(v)\le D_*W/\kappa.                      \tag{111}
$$
左侧递增。以 (94) 的原上界起步，程序 jensen 用 15 轮有理二分给出 $v\le v_+$。具体地，对测试值 $v'>0$ 置 $H=D_*W/\kappa-C_*v'$，$G=2Ntv'-H$。若 $H<0$，或 $G>0$ 且 $v'G^2>MH^2$，则 $v'$ 不满足 (111)，可下调上界。

还须控制 (95) 的加权损失。设 $s=\sqrt{M/v}$，则 $h'(v)=t(1+3s/2)/(1+s)^2\le t$。因 $x\ge t$，函数 $xv-h(v)$ 在 $v\ge0$ 上递增。于是若最小目标已有下界 $y_-$，则
$$
 \sum_i(x-x_i)u_i\le (x-y_*)v_+,\qquad
 y_*=\max\left(y_-,\,\frac{t}{1+\sqrt{M/v_+}}\right).                \tag{112}
$$
$v_+=0$ 时左端为零。式 (112) 中的 $y_*$ 只用于 (95)、(101) 的损失项，不能当作每个 $x_i$ 的共同下界。$Z$ 的下界也可以把 $\Delta_*$ 换成 $v_+$。

### 40.1 整格记录

[第二十二批清单](universal_geom_rotate22.csv)与[记录](universal_geom_rotate22.log)给出 $(110,27)$，方法 jensen，128,781 个主树节点，最深 27，62,936 个主树叶盒经过最小目标细分。[有理轮廓核对](universal_geom_jensen_audit.py)生成满足 (94) 和逐项非负约束的亏损，再将 (111)、(112) 的实际程序上界与直接求和作比较。记录包括 720 组轮廓、62,800 个坐标、2,160 次损失比较，含 360 个最小值为零的轮廓。

[第二十三批清单](universal_geom_rotate23.csv)与[记录](universal_geom_rotate23.log)给出 $(74,20)$，方法 jensen，202,033 个主树节点，最深 27，99,302 个主树叶盒经过最小目标细分，二级双标记叶盒 83,262 个。第 19、21 批中较小的探索预算未完成该格。第 23 批将调度和复算的节点预算提高至 1,500,000，未改变任何不等式。

## 41. 求和时删除最低标签及两个附加参数行

### 41.1 只在交换求和中删去一项

设最大尾目标为 $x$，最小尾目标为 $z\le z_+<L/d$，两者属于不同标签。从[有限几何式 (34)](FINITE_BRIDGE_ZH.md)中对最大目标求和时，删去最低目标一项。此时每个 $K_i\ge2$ 的原子在保留的标签中至少有 $d-n+K_0$ 个空标签，只比第 35.1 节的下界少 1。因此 (95) 和 (101) 的推导可在求和部分用 $d'=d-1$、$T'=T-z$、$Z_*'=Z_*-a_z$。其中 $a_z=z^2/(1-2z)$。所有包含锚点、最大目标以及总计数的其他矩仍然使用原轮廓，特别是 (96)、(97)、(99) 全部保持不变。

写 $m=n-1$ 或 $m=n-1-a$ 分别对应 (95) 或 (101)，原分母与未外包分子为
$$
 A=d-2T-m(1-2x),\qquad
 N=2xT-mx^2-(1-2x)Z_*-2\sum_j(x-x_j)u_j .
$$
删去该项后，两者分别变成
$$
 \begin{aligned}
 A'&=A-1+2z\le A-1+2z_+,\\
 N'&=N-2xz+(1-2x)a_z+2(x-z)u_z\ \ge N-2xz_+ .
 \end{aligned}                                                       \tag{113}
$$
因 $f_i\ge0$，所以可以把 (95)、(101) 中的 $A$ 换成 $A-1+2z_+$，分子下界减 $2xz_+$。在 (102) 中也相应调整 $\xi$ 的上限。只对正分母使用这一检验。剩下的 $N$ 可按原来的全尾 (112) 控制，无须对子集重新建立亏损界。上述有理核对还包含 2,160 次 (113) 直接逐项求和的比较。

程序 trim 对 $z_+$ 向上取整至 $1/32$ 的整数倍，且仅在 $z_+<L/d$ 时使用删项。不同最小目标区间若共享按此规则外包的边界，就可以共享经验证的上界。原有的未删项上界仍然保留。

### 41.2 第 23 节的参数行 D 和 E

程序 extended 对线性边权及 (104) 的变换增加以下两行。第 23 节的边界条件仍满足，特别是 E 行在 $T_0=4$ 时与第 21 节的单方向系数相接。对每个固定大小的联合律独立选择行，混合的目标矩保持不变。

| 行 | $a$ | $B$ | $C$ | $P$ | $c$ | $K_0$ | $T_0$ | 叶盒 | 空盒 | 深度 | (61) 左端严格上界 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| D | $7/5$ | $183/20$ | $5$ | $7/4$ | $3/20$ | $12$ | $4$ | 32,339 | 1,219 | 23 | $49949991/50000000$ |
| E | $4/3$ | $19/2$ | $5$ | $17/10$ | $1/16$ | $12$ | $4$ | 42,798 | 1,558 | 24 | $49949969/50000000$ |

[原有有理区间程序](universal_geom_pair.py)只增加了两行参数，完整核验见[第 3 批记录](universal_geom_pair3.log)。独立微分核查每行各取 9 个矩阵和 27 个方向。本地回归检查在 9 个局部盒上比较 C++ 与纯 Python 的候选提议，精确层检查调用次数及结果均一致。启用 C++ 只加速提议。

### 41.3 第 24 批与使用范围

[第二十四批清单](universal_geom_rotate24.csv)和[逐格记录](universal_geom_rotate24.log)给出 $(94,24)$，方法 extended，主树 152,947 个节点，最深 27，74,945 个主叶盒按最小目标细分，其中二级双标记叶盒 72 个。

只有第 24 批使用本节的附加参数行。每一行先满足第 23.2 节的边界条件，内点检验的矩阵推导仍为第 23.3 节，随后以第 23.4 节的双坐标图区间程序逐盒核验 (61)。这一步给出 (57) 在 D、E 两行的有效性。实现中只把它们加到 ExtendedShape 的线性倾斜检验和 (104) 变换后的检验。一般二次边核仍用第 23 节原有的 A、B、C 三行，其他清单的固定层判据也保持原行集合。旧清单复算无须假设 D、E 成立。

~~~text
python -B universal_geom_pair.py D E
python -B universal_geom_pair_audit.py D E
python -B universal_geom_adjacent_audit.py
python -B universal_geom_jensen_audit.py
python -B universal_geom_rotate.py check universal_geom_rotate22.csv
python -B universal_geom_rotate.py check universal_geom_rotate23.csv
python -B universal_geom_rotate.py check universal_geom_rotate24.csv
~~~

## 42. 逐格清单的统一重放

[单命令入口](universal_geom_replay.py)使用固定的清单名和行数，按 $(d,n)$ 在清单内、清单间分别检查唯一性，并核验每行的下界分支和对应证明。早期方法和 four 各以整格为任务，rotate 在同一格内按第 37.4 节并行。全程只读清单，不使用旧日志作通过条件。

首轮完整重放覆盖截至第 22 批使用的 25 份清单，共 2,258 个互异格，涉及 968 个维度。其中 1,761 格取正单纯形分支，497 格取相邻整数层分支。1,049 个早期格、1,115 个 minimum 格、63 个 four 格、31 个 rotate 格分别核验。后两组合计 94 个整树，主节点 434,842 个，最深 27，经最小目标细分的主叶盒 170,090 个。[独立比对程序](universal_geom_replay_audit.py)重新计算 25 份输入文件的摘要，核对逐格键和完整树计数。比对记录显示 94 个树的各项计数均与各自原记录一致。重放不负责证明参数行的全域不等式，这些公用定理的复算入口见相应章节。

~~~text
python -B universal_geom_replay.py --files
python -B -u universal_geom_replay.py --jobs 2
python -B universal_geom_replay_audit.py universal_geom_replay2.log
~~~

第一行列出所需的脚本、清单、桥接表和可选预筛源码。并发数可以调整，单进程设为 1。若启用预筛，环境变量 COLT_GEOM_HINT 指向由 universal_geom_hint.cpp 编译的本地动态库。复算须保留 Python 断言。只运行部分清单时可用 --only 选择登记的短名，完成标志为 subset。

### 42.1 附加参数的复算入口

选中的清单中含有 extended 时，统一重放器会先核对 D、E 两个参数组与实际层判据逐项相同，包含常数 $C=5,T_0=4$。随后执行 [certify](universal_geom_pair.py) 的严格区间遍历和 [audit](universal_geom_pair_audit.py) 的独立矩阵微分检查。使用至少两个进程时两行可同时计算。日志中每行会保留参数值、叶盒数、空盒数、深度、严格上界和微分方向数。最后可用 [记录比对程序](universal_geom_replay_audit.py)核对输入摘要、原始逐格记录及[先前独立计算的两行区间证书](universal_geom_pair3.log)。前面的首轮重放只含第 22 批及以前的清单。

只需复算第 24 批和这两行时，可以执行

~~~text
python -B -u universal_geom_replay.py --jobs 2 --only rotate24
~~~

该命令核验的依赖仍包括第 23 节证明中已建立的公共引理。独立的有限矩阵微分检查仅作公式复核，(61) 的参数域覆盖由有理区间遍历承担。

### 42.2 完整的 27 份清单和公共前提

[第二轮重放](universal_geom_replay2.log)纳入第 23、24 批，共 27 份清单，2,260 个互异格，涉及 968 个维数。其中 1,763 格采用正单纯形下界，497 格采用相邻整数层下界。80 个工作进程耗时 978.12 秒。63 个 four 格和 33 个 rotate 格的 96 棵树共有 789,822 个主节点，最大深度为 27。394,959 个主叶盒中有 344,337 个按最小目标继续划分。独立比对记录逐表核对摘要和键，并确认 D、E 两个参数证书及 96 棵树的各项计数均与各批原记录相同。

~~~text
python -B ../reproduce.py full --only geometry --jobs 2
~~~

公共前提另由[前提复核程序](universal_geom_premise_audit.py)和原有的标量程序检查。分支及桥接复算重新检查每一格的下界合法性和水位拆分条件，重跑常规核心的 19,464 个叶盒及换支实际用到的 18 个区间。参数复算覆盖第 20、21、23、41 节的七组参数，共 259,562 个叶盒。入口复核另检查早期的 1,049 格及 96 棵树的单高标签条件。证明依赖、公共参数的其他复算和命令见[统一说明](universal_geom_proof_guide_ZH.md)。
