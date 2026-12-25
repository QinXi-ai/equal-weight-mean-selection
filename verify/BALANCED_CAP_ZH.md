# 两两独立抽样的双侧计数界与两个线性和

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

## 1. 双侧计数界

**引理。** 给定任意有限个边际 $0\le p_i\le1/2,\ \mu=\sum p_i$，存在两两独立的二元向量 $B$，满足
$$
                 \left|\sum B_i-\mu\right|\le\sqrt{3\mu/2}+3 .       \tag{1}
$$
这里只要控制一侧时，[加性常数为 2 的单侧结论](PAIR_CAP_ZH.md)更强。

**证明。** 固定支撑为满足 (1) 的所有二元点。对在该支撑非负的多仿射二次式 $F(x)=b+\ell^\top x+x^\top Qx$，其中 $Q$ 对称且对角为零，只要证明 $F(p)\ge0$。这是给定所有一阶与异项二阶矩的有限维凸分离。

在 $0\le x_i\le1/2,\ \sum x_i=\mu$ 上取极小点。冻结所有边际 0 和 $1/2$，在 $F$ 中代入这些常数。其余活动坐标以 $q$ 表示极小点边际，$\nu=\sum q_i$。先处理活动部分。若 $\nu<1$，用单侧两两独立上限给出总数至多 2 的律，它的二次式期望恰好是极小值。空集也如此。

若 $\nu\ge1$，由极小点的一、二阶条件，活动部分梯度为常数向量，$Q$ 在零和子空间上半正定。沿 $q/\nu$ 投影到该空间，得向量 $v_i$ 使 $\sum q_i v_i=0,\ Q_{ij}=-\|v_i-v_j\|^2/2$。确实把 $e_i-q/\nu$ 在该二次型下的像取作 $v_i$，再用 $Q_{ii}=0$ 即可。记 $t=\sum_i X_i-\nu$。展开得
$$
 F(X)-F(q)=a t+\left\|\sum X_i v_i\right\|^2-t\sum X_i\|v_i\|^2      \tag{2}
$$
其中 $a$ 是与 $X$ 无关的实数。先等概率取 $L=\pm\sqrt\nu$，令 $u=(1+L/\nu)q$，则 $0\le u_i\le1$。给定 $L$，用[投影抽样](WEIGHTED_CAP_ZH.md)第 2 节的律，得
$$
 \mathbb E X=u,\quad \operatorname{Cov}X=\operatorname{diag}u-M,\quad
 M\succeq0,\quad M\mathbf1\le u,\qquad |t-L|<1 .
$$
该律允许总均值非整数。条件下 $\sum u_i v_i=0$，且 $\mathbb E(t X\mid L)=L u+u-M\mathbf1$，因此
$$
 \mathbb E\bigg[\left\|\sum X_i v_i\right\|^2-t\sum X_i\|v_i\|^2\ \bigg|\ L\bigg]
 \le \sum_i [(M\mathbf1)_i-Lu_i]\|v_i\|^2
 \le \sum_i(1-L)u_i\|v_i\|^2 .
$$
取平均时 $\mathbb E[(1-L)u_i]=0,\ \mathbb E t=0$。由 (2) 得期望至多为极小值，且 $|t|\le\sqrt\nu+1$。

剩下有 $m$ 个冻结的公平坐标。独立于上述活动律，给它们单独取两两独立的公平符号，使符号和绝对值至多 $\sqrt m+2$。具体地，在包围 $\sqrt m$ 且与 $m$ 同奇偶的两个非负整数上混合，使平方均值为 $m$，再等概率选择正负，条件于和均匀选符号。上端取不超过 $m$ 的数，$m=0,1$ 直接做。对称性给出均值零、异项乘积均值零。换为二元变量，计数偏差至多 $\sqrt m/2+1$。跨组独立保证冻结的常数代入与积分相同。由于
$$
        \sqrt\nu+\sqrt m/2\le\sqrt{(3/2)(\nu+m/2)}=\sqrt{3\mu/2},
$$
得到全部计数满足 (1) 且二次式期望不超过 $F(p)$，故 $F(p)\ge0$。用于检验各个二次式的律可以不同，最后由分离得到同一份两两独立律。

## 2. 有小相关系数时同时控制两个线性和

给定 $l$ 个位置，两组实权重 $a,b$，以及对称的异项相关目标 $D_{ij}$。若
$$
                 \left(\sum_{i<j}D_{ij}^2\right)^{1/2}\le0.09 ,
                                                                    \tag{3}
$$
则存在公平符号的同一个联合律使 $\mathbb E s_i s_j=D_{ij}$，且
$$
           |\langle a,s\rangle|\le4\|a\|_2,\qquad
           |\langle b,s\rangle|\le4\|b\|_2 .                        \tag{4}
$$
**证明。** 取独立公平符号，令 $F=\sum_{i<j}c_{ij}s_i s_j,\ \sum_{i<j}c_{ij}^2=1$。有 $\mathbb EF=0,\ \mathbb EF^2=1,\ \mathbb EF^4\le15$。最后一条可逐坐标把公平符号换成独立标准正态，因为给定其余变量后 $F$ 仿射，替换只增加四次矩。正态二次式对角化后为 $\sum\lambda_i(g_i^2-1)$，$2\sum\lambda_i^2=1$，故四次矩为 $3+48\sum\lambda_i^4\le15$。

由 Hölder 得 $\mathbb EF_+\ge1/(2\sqrt{15})$。由符号的指数矩界，(4) 失败的概率至多 $4\exp(-8)$。因而去掉失败事件，余下的 $F_+$ 的不归一化期望至少为
$$
                 1/(2\sqrt{15})-2\exp(-4)>0.09 .
$$
有理检查可用 $\sqrt{15}<3.874$ 和 $\exp(4)>\sum_{j=0}^9 4^j/j!>54$。故在满足 (4) 的点上 $\max F>0.09\ge\sum c_{ij}D_{ij}$。对所有方向使用分离，得到所需乘积矩；再将符号与其整体反向等概率混合得到公平边际。

## 3. 在例外组上的应用

设 $0<p_i\le1/4$，$m=\sum p_i$，$|\rho_i|\le R$，希望实现异项原始矩 $W_{ij}$，且 $|W_{ij}/(p_i p_j)-1|\le\epsilon$。给定整数 $q\ge1$，将 $[-R,R]$ 的正侧和负侧各均分 $q$ 段。先每段独立地按边际 $2p_i$ 用 (1) 激活。令
$$
 d_0=\sqrt{6q m}+6q,\qquad
 d_1=\sqrt{6m\sum_{j=1}^q(j/q)^2}+3(q+1)+2m/q,\qquad
 L=2m+d_0 .
$$
激活集大小至多 $L$。若 $\epsilon L/\sqrt2\le0.09$，则给定任意激活集，在其中应用 (3)、(4)，权重取常数 1 和 $\rho$，目标取 $D_{ij}=W_{ij}/(p_i p_j)-1$。只在被激活且正号时令 $X_i=1$。由激活两两独立，所得 $X$ 满足均值 $p$ 与全部异项矩，并且
$$
 \big||X|-m\big|\le d_0/2+2\sqrt L,\qquad
 \left|\sum\rho_i(X_i-p_i)\right|\le R(d_1/2+2\sqrt L).           \tag{5}
$$
事实上第 $j$ 段激活数的偏差至多 $\sqrt{3m_j}+3$，$m_j$ 是段内边际总和。对总激活数用 Cauchy 即得 $d_0$。对归一化分数 $\rho_i/R$，在正侧第 $j$ 段减去下端 $(j-1)/q$，剩余部分所贡献的偏差至多 $[2m_j+\sqrt{3m_j}+3]/q$。负侧同理。每段总偏差因此至多 $(j/q)(\sqrt{3m_j}+3)+2m_j/q$，相加并用 Cauchy 得 $d_1$。条件符号部分再贡献 (4) 的一半。$R=0$ 时只用计数界。
