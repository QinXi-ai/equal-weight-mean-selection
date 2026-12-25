# 固定条件加权均值的负协方差混合

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**结论。** 对两列或任意有限列非负向量，若第 4 节的逐列概率下界之和不超过 1，可把目标异项协方差全部放在潜变量里，且每个潜状态的加权边际总和恰好等于原值。于是第 8 档仿射构造中的加权偏差可以取
$$
                  D_c=\max(20/7,\sqrt w+1)
$$
其中 $w\ge\sum c_i p_i$。这项没有虚号损失。若 $c_i=1$，还可在所有条件状态下共用[精确整数区间](REVIEW_COUNT_SHARP_ZH.md)。本文只给出一条充分判据，是否适用于某一预算段需要以对应程序重放。

## 1. 将问题分列

设 $p_i\in[0,1]$，$0<c_i\le1$，给定 $L_{ji}\ge0$。目标是二元向量的均值为 $p_i$，异项协方差为
$$
       -p_i p_k\sum_j L_{ji}L_{jk}\qquad (i\ne k).
$$
以概率 $\pi_j$ 选第 $j$ 列。在该列内令 $v_i=p_iL_{ji}/\sqrt{\pi_j}$。只需存在条件边际 $r_i\in[0,1]$，满足
$$
 \mathbb E r_i=p_i,\qquad
 \operatorname{Cov}(r_i,r_k)=-v_i v_k\quad(i\ne k),\qquad
 \sum_i c_i(r_i-p_i)=0\quad\text{处处成立}.                  \tag{1}
$$
若 $\sum\pi_j<1$，剩余概率直接令 $r=p$。在各潜状态下做两两独立二元抽样即得目标矩。单列在所有 $p_i>0$ 的位置为零时可省略。下文固定一列，省略 $j$。

取常数 $P>0,\ D\ge0$ 使
$$
 P\le\min_i c_i(1-p_i),\qquad D\ge\max_i c_i p_i .
$$
例如可用第 8 档的 $P=h(1-p_*),D=D_*$。写
$$
 r_*=\max_i L_i/\sqrt\pi\le1,\quad d_i=c_i v_i,\quad Z=\sum_i d_i .
$$
若 $0<Z\le P$，以概率 $d_i/Z$ 抽一个标签，指示量为 $Y_i$，令 $r_i=p_i-v_i+(Z/c_i)Y_i$。显然满足 (1)。若 $Z=0$，令 $r=p$。

## 2. 通过连续调节振幅获得整数总数

假定 $Z>P$。令
$$
 \rho_-=\max(2D,\ r_* Z+D(1-r_*^2)).
$$
若 $\rho_-<P$ 且
$$
      \left(Z^2-\sum_i d_i^2\right)
            (\rho_-^{-2}-P^{-2})\ge1,                           \tag{2}
$$
则对某个 $\rho\in[\rho_-,P]$，以下小根的和恰好为整数
$$
 q_i(\rho)(1-q_i(\rho))=\frac{d_i(Z-d_i)}{\rho^2},
 \qquad 0\le q_i(\rho)\le1/2 .
$$
确实，记 $a_i=L_i/\sqrt\pi,\ D_i=c_i p_i$。有
$$
 a_i Z+D_i(1-a_i^2)\le r_* Z+D(1-r_*^2)\le\rho
$$
因为 $Z>P\ge2D$ 且 $0\le a_i\le r_*\le1$。乘 $D_i$ 后得
$$
        d_i(Z-d_i)\le D_i(\rho-D_i).
$$
故小根存在，且 $q_i(\rho)\le D_i/\rho\le1/2$。记 $u_i=d_i/\rho,\ A=Z/\rho>1$，则 $u_i\le1/2$ 且 $q_i(\rho)\ge u_i$，因为 $u_i(A-u_i)\ge u_i(1-u_i)$。小根连续。两端作差时有
$$
 (q_i(\rho_-)-q_i(P))(1-q_i(\rho_-)-q_i(P))
              = d_i(Z-d_i)(\rho_-^{-2}-P^{-2}).
$$
第二因子位于 $[0,1]$，第一因子非负，故总和变化至少为 (2) 左边。介值定理给出整数总数 $k=\sum q_i(\rho)$，且 $k\ge A>1$。

取这样的 $\rho$。因 $u_i\le1/2<A/2$，$u_i$ 正是方程 $u_i(A-u_i)=q_i(1-q_i)$ 的小根。由[固定总数定理](FIXED_SIZE_ZH.md)取 $\gamma=1$，可得总数恒为 $k$、均值为 $q_i$、异项协方差为 $-u_i u_k$ 的二元律 $Y$。令
$$
                    r_i=p_i+\frac{\rho}{c_i}(Y_i-q_i).
$$
下界由 $\rho q_i\le c_i p_i$，上界由 $\rho\le P\le c_i(1-p_i)$ 得出。固定总数直接保证 (1) 的最后一个等式。

## 3. 只需两个端点的判据

实际列最大值和列和通常未知。设已给出
$$
       0<r_*\le R\le1,\qquad r_* Z/P\le M,\qquad y=D/P.
$$
若 $2y\le1,\ M+y\le1$，仅在 $t=1$ 和 $t=\max(1,M/R)$ 两个端点计算
$$
 s=\min(M,Rt),\quad u=t^2-y s,\quad
 q=\max(2y,s+y[1-(s/t)^2]).
$$
要求
$$
                      q^2(1+u)\le u .                            \tag{3}
$$
则所有允许的列都可用第 1 节或第 2 节。也可把 $q$ 换成较宽的 $\max(2y,s+y)$。

先证明 (3) 对所有 $t\ge1$ 成立。若 $1\le t\le M/R$，则 $s=Rt$，$q$ 是两个仿射函数的最大值。$\sqrt{u/(1+u)}$ 为凹函数，因为 $\sqrt{t^2-yRt}$ 的二阶导数非正，外层 $w/\sqrt{1+w^2}$ 在 $w\ge0$ 上递增且凹。因此端点充分。若 $t\ge\max(1,M/R)$，则 $s=M$。右边平方根关于 $t$ 的导数是
$$
 \frac{t}{\sqrt{t^2-yM}\,(1+t^2-yM)^{3/2}}
 \ \ge\ \frac1{(1+t^2)^{3/2}}\ \ge\ \frac1{2\sqrt2\,t^3}.
$$
左边 $q$ 的两项各自导数至多为 $2yM^2/t^3\le8/(27t^3)$，小于该下界。较宽的版本在此段为常量，结论也成立。

现在只考虑真实 $Z>P$，取 $t=Z/P$。有 $r_* t\le s$。由于 $s'+y(1-(s'/t)^2)$ 关于 $s'\in[0,t]$ 递增，
$$
 \rho_-/P\le q,\qquad
 (Z^2-\sum d_i^2)/P^2\ge t^2-r_*yt\ge u .
$$
第二式用到了 $\max d_i\le r_*D$。故 (3) 给出 $\rho_-<P$ 以及 (2)。该推导没有把不同真实列的最坏情况假作可以同时达到。

## 4. 用原始旋转列的界计算概率

写 $A_0=\max_i L_i,\ S_0=\sum_i c_i p_iL_i$，给定 $a_0\ge A_0^2,\ z_0\ge A_0 S_0,\ w\ge\sum c_i p_i$。第 8 档的两列可直接使用[轴旋转复核](REVIEW_AXIS_ZH.md)第 1 节的上包。可先令 $z_0\gets\min(z_0,a_0w)$。对任意候选 $\pi\in[a_0,1]$，
$$
             R=\min(1,\lceil\sqrt{a_0/\pi}\rceil_{\rm grid}),
             \qquad M=\frac{z_0}{\pi P}.
$$
这里的上取整指向上近似到有理网格。若 $z_0 w\le\pi P^2$，直接使用单点法，因为 $S_0^2\le A_0 S_0 w\le z_0w$。否则使用 (3)。

[概率计算](review_no_dummy.py)的 probability 函数按 $a_0,z_0,w,D,P$ 的顺序输入。若返回 None，说明没有用此判据证明可行。使用二分时只返回实际通过检查的概率，混合时的剩余概率按第 1 节处理。无需把近似的概率根当成准确临界点。可用当前有理环境的向上开方函数作为 root 传入。

通过后，条件两两独立抽样直接用[加强的双侧带权偏差](REVIEW_WEIGHTED_SHARP_ZH.md)式 (6)，因每个潜状态都有 $\sum c_i r_i=\sum c_i p_i$，得到开头的 $D_c$。原[联合回归](REVIEW_AXIS_ZH.md)第 2 节的角点公式保持不变。若 $c_i=1$，令 $m=\sum p_i,\ h_0=\max(1,\sqrt m)$。可直接用整数端点 $\max(0,\lfloor m-h_0\rfloor),\ \lceil m+h_0\rceil$。由[整数区间定理](REVIEW_COUNT_SHARP_ZH.md)，计数偏差至多 $\max(2,\sqrt w+1)$。

## 5. 有理重放

[独立脚本](review_no_dummy_checks.py)在 300 组原始列和不同边际上计算候选概率。62 组采用单点法，195 组长列共 13,409 个坐标，直接以原始列平方计算 (2) 并向外取整每个小根，验证两端之间确有一个整数。43 组未通过这条充分条件。另用十个标签均匀二子集显式检查 450 个潜状态和 450 个异项矩，见记录。算例不替代任意边际的证明。

~~~text
python -B review_no_dummy_checks.py
~~~

## 6. 例外组只按一个加权均值分段

使用[第 8 档程序](guard_axis_shift.py)的符号，令 $l=g_f,\ d=g-l>0,\ z_i=(g_i-l)/d,\ \mu=\sum_I t_i/U\le m$。保留一个对所有候选列相同的实参数
$$
                   Z_*=\sum_I(t_i/U)z_i .
$$
它的上界是第 8 档 upmass 公式中乘 $(1-l)U_+$ 前的值。记 $L\le Z_*\le H$。若从 $\mu$ 补质量到 $m$，补充项均取 $z=0$，则 $Z_*$ 不变。对非负凹函数 $F$，
$$
       \sum_I(t_i/U)F(z_i)\le m\max_{L/m\le u\le H/m}F(u).
$$
令 $c_i=h+(1-h)z_i$。分别取 $F(z)=1-l-dz,\ z(1-l-dz),\ (1-z)(h+(1-h)z),\ (1-l-dz)(h+(1-h)z)$，可以得到
$$
 \begin{aligned}
 \sum p_i&\le U_+((1-l)m-dL),\\
 \sum z_i p_i&\le U_+ H(1-l-dH/m),\\
 \sum c_i t_i(g-g_i)&\le U_+ dm\max_{u\in[L/m,H/m]}(1-u)(h+(1-h)u),\\
 \sum c_i p_i&\le U_+m\max_{u\in[L/m,H/m]}(1-l-du)(h+(1-h)u).
 \end{aligned}
$$
第二项使用 $1+l-2g>0$。另有 $\sum (1-z_i)p_i\le U_+(1-l)(m-L)$。这些最大值均可通过截入区间的二次式顶点求出，第三项直接改进旋转第二列的 $z_0$。对于第一列和回归界，记 $l_+=\max(l,0)$，由 $\mu\in[Z_*,m]$ 和弦线不等式，
$$
 \begin{aligned}
 \min(0,lm+dL)&\le\sum_I t_i g_i/U\le l_+m+(g-l_+)H,\\
 \sum_I t_i g_i^2/U&\le l^2m+(g^2-l^2)H .
 \end{aligned}
$$
最后一式用 $g\ge|l|$。程序将这些界与原回归界取交，并且在 $r+s g_i$ 两端同号时再加入非负计数给出的单侧限制。

每个 $Z_*$ 小段独立选择一对通过第 4 节检验的列概率及同一个 $h$。因为真实 $Z_*$ 在抽样前确定，各小段可选不同的 $h$。对每个小段先固定一份律，再对各小段的输出逐项取最大值。所有小段均须通过。见[局部试验](review_axis_latent.py)的 shapes 函数。

## 7. 点上界和沿低端的第二种旋转

以下取 $e=\eta_+=1-b_-\le g,\ 0<\beta_-\le\beta\le v=\beta_+$，其中 $b_-$ 是 $1-\eta$ 的下界。仍记 $l=g_f,\ d=g-l$。写
$$
 \alpha=(1-h)/d,\quad s=h-\alpha l,\quad c_i=s+\alpha g_i .
$$
只试 $s\ge0$ 的倾斜。因为 $g-g_i\ge\kappa_-t_i/(1-2t_i)$，$p_i=(1-g_i)t_i$，所以取 $A=\kappa_-\alpha$ 时有
$$
 c_i p_i\le(1-l)\left(t_i-\frac{A t_i^2}{1-2t_i}\right).
$$
括号内的函数在 $[0,T_{\max}]\subset[0,1/2)$ 上导数为 $1-2At(1-t)/(1-2t)^2$，随 $t$ 非增。若末端导数非负，直接代入 $T_{\max}$。否则最大值为
$$
 \frac{1-\nu}{2(1+\nu)},\qquad \nu=\sqrt{A/(A+2)} .
$$
计算 $\nu$ 时须向下开方。这个上界可直接用作第 1 节的 $D$。

记 $C_1,C_2$ 分别为 $\sum_I(t_i/U)g_i$ 和 $\sum_I(t_i/U)g_i^2$ 的非负上界。以下给出另一对列的 $(a_0,z_0)$。若 $l\ge0$，直接使用两列
$$
 A_i=\frac{g_i}{1-g_i},\qquad B_i=\frac{\sqrt\beta}{1-g_i}.
$$
它们的最大值均取 $g_i=e$，从而两组上界为
$$
 \left(\frac{e^2}{b_-^2},\frac{e U_+}{b_-}(s C_1+\alpha C_2)\right),
 \quad
 \left(\frac{v}{b_-^2},\frac{v U_+}{b_-}(hm+(1-h)H)\right).
$$

若 $l<0$ 且 $\beta_-+lg\ge0$，使用
$$
 A_i=\frac{\sqrt\beta(g_i-l)}{(1-g_i)\sqrt{\beta+l^2}},
 \qquad B_i=\frac{\beta+lg_i}{(1-g_i)\sqrt{\beta+l^2}} .
$$
两列非负，且 $A_i A_j+B_iB_j=(\beta+g_i g_j)/((1-g_i)(1-g_j))$。两列逐点随 $\beta$ 单调递增。第二列就 $\beta$ 求导的分子与 $\beta+2l^2-lg_i\ge\beta+l^2$ 同号，因此可以统一取 $\beta=v$。第一列随 $g_i$ 递增，第二列对 $g_i$ 的导数与 $v+l$ 同号，最大值取两端较大者。写 $D_v=v+l^2$。第一列可用
$$
 a_A=\frac{v(e-l)^2}{b_-^2 D_v},\qquad
 z_A=\frac{v(e-l)U_+}{b_-D_v}
       \min\{dH,(s-\alpha l)C_1+\alpha C_2-lsm\}.
$$
花括号内首项来自 $c_i\le1$，次项来自展开 $c_i(g_i-l)$。第二列可用
$$
 \begin{aligned}
 a_B&=\max\left\{\frac{D_v}{(1-l)^2},\frac{(v+le)^2}{b_-^2D_v}\right\},\\
 z_B&=\max\left\{\frac1{1-l},\frac{v+le}{b_-D_v}\right\}
       U_+m\max_{u\in[L/m,H/m]}[h+(1-h)u][D_v+ldu] .
 \end{aligned}
$$
最后一项再次使用第 6 节的补零和 Jensen 不等式，二次项系数 $(1-h)ld\le0$。即使 $g>e$ 也可用 $e$ 作为两列的实际坐标上端。可在这对列与原上端旋转之间择优，但第 4 节的混合检验必须在同一对列内同时通过。

[有理检查](review_shape_checks.py)逐个核对了 14,954 个列内积、1,142 个列上界和 2,284 个线性式，见记录。以下两条命令分别检验公式和局部参数盒。

~~~text
python -B review_shape_checks.py
python -B review_axis_latent.py
~~~

局部重放固定 $r\in[8,8.25]$、$z\in[.750,.763]$、水位步长 $.01$、分离参数 $.185,.29$ 和
$$
  (B,y,m)\in[1.241545,1.241558]\times[.291693,.291695]\times[.933594,.933601] .
$$
较早的 $D_c=\max(3,\sqrt w+5/4)$ 在 GMP 与 Fraction 下均给出上界 $1932947847/2500000000$。改用 $D_c=\max(3,\sqrt w+1)$ 后，GMP 与 Fraction 的上界同为 $3855740073/5000000000$。当前版本使用 $D_c=\max(20/7,\sqrt w+1)$，默认 GMP 与 标准库 Fraction 给出同一上界 $3855740073/5000000000$，并且 $W\le1.234426,\ \epsilon\le.188117$。标准库复算在运行脚本之前设置 `$env:COLT_FRACTION='1'`。最后一步加强没有进一步降低本盒的最大值。此核对仅限所列参数盒，不能由此推出第 8 档或第 7 档已闭合。
## 8. 较低振幅与逐坐标的联合上界

仍假设 $Z>P\ge2D$。可在第 2 节把下端改成
$$
           \rho_-=\max_i\{a_i Z+D_i(1-a_i^2)\}.
$$
这里 $a_i=L_i/\sqrt\pi,\ D_i=c_i p_i,\ d_i=a_iD_i$。若 $a_i>0$，任一 $\rho\ge\rho_-$ 给出 $u_i=d_i/\rho\le D_i/Z<1/2$。若 $a_i=0$ 则 $u_i=0$。仍有 $d_i(Z-d_i)\le D_i(\rho-D_i)$。当 $D_i/\rho\le1/2$ 时按第 2 节使用小根，当 $D_i/\rho>1/2$ 时自动有 $q_i\le1/2<D_i/\rho$。因而小根存在且 $u_i\le q_i\le D_i/\rho$。这证明第 3 节中的 $q$ 可以只取 $s+y(1-(s/t)^2)$，前提仍是 $2D\le P$。将 $a_i,D_i$ 分别上包成 $r_*,D$ 可得较简单的 $\rho_-\le r_*Z+D(1-r_*^2)$。

另设 $L_-\le\min_i L_i$，$p_*\ge\max_i p_i$。可取
$$
          P=h\left[1-p_*\left(1-\min(1,L_-/\sqrt\pi)\right)\right],
$$
因为 $P\le c_i(1-p_i)+d_i$。短列的 $r_i\le p_i+(Z-d_i)/c_i$，长列的 $r_i\le p_i+(\rho-d_i)/c_i$ 由 $q_i\ge u_i$ 得到。这两项都不超过 1。

设选定一个逐列上界 $\bar L$，满足 $L_i\le\bar L,\ \bar L^2\le a_0,\ \bar L\sum c_i p_iL_i\le z_0$。保留有限对 $(\lambda_j,D_j)$，使每个 $i$ 都有同一个 $j$ 满足 $L_i\le\lambda_j\bar L$ 和 $c_i p_i\le D_j$。取 $R\ge\bar L/\sqrt\pi,\ M\ge z_0/(\pi P)$，仍取 $s=\min(M,Rt),\ t=Z/P,\ y_j=D_j/P$。只须 $0\le\lambda_j\le1,\ 2y_j\le1,\ \lambda_j M+y_j\le1$，并在第 3 节两个端点核对
$$
 \begin{aligned}
 u&=t^2-s\max_j(\lambda_j y_j),\\
 q&=\max_j\{\lambda_j s+y_j(1-(\lambda_j s/t)^2)\},\qquad q^2(1+u)\le u .
 \end{aligned}
$$
确实 $a_i t\le\lambda_j s$，所以 $\rho_-/P\le q$，且 $\sum d_i^2/P^2\le s\max_j(\lambda_j y_j)$。在 $s=Rt$ 时，$q$ 是仿射函数的最大值。在 $s=M$ 时，每一项导数至多为 $2y_j(\lambda_jM)^2/t^3\le8/(27t^3)$。其余沿用第 3 节。被另一对同时上包的 $(\lambda_j,D_j)$ 可以去掉。

降低振幅的算术重放用 1,000 组列，473 组短列，230 组长列，长列中 12,587 个坐标有 1,079 个满足 $2D_i>\rho_-$。与原第 3 节判据相比，额外通过 137 组。逐坐标分段用于[第 6 档](REVIEW_BAND6_ZH.md)的可选余组改进。

~~~text
python -B review_no_dummy_strong.py
~~~
