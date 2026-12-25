# 在例外状态之间分配校正量

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**工作定理。** 令 $E(d,n)$ 为原稿中的标量分支和各合法相邻层分支的最大值，$E(d,1)=1$。在任意实质量、任意欧氏几何下，
$$
            \boxed{\quad d\ge 8\,000\,000,\quad n\ge1
                          \ \Longrightarrow\ C(d,n)=E(d,n).\quad}            \tag{1}
$$
本页给出[上一版](FOUR_LAYERS_ZH.md)的加强。以下小数均为有理数。主要变化是异质项的精确余量、条件行和之间的重新分配，以及只按同组极差估计的完全图分解。维数常数是 $200^3$。验证常数时使用[有理上界程序](guard_shared.py)，另有独立的矩检验。未处理到的较小维数仍须另证。

## 1. 分支、低组二元矩和剩余计数

沿用[显式维数证明](EFFECTIVE_DIMENSION_ZH.md)第 1 节的水位与[上一版](FOUR_LAYERS_ZH.md)第 1 节的合并锚点。令 $r=d^{1/3}\ge200,\ N=r^2$。预算 1 显然。若 $2\le n<N$，则 $n^{3/2}/2+45n<d+1$，由[正单纯形区间](EXPLICIT_ONSET_ZH.md)成立。以下 $n\ge N$，记
$$
 b=nE(d,n),\ \beta=b/n,\ \alpha=1+\beta,\ \eta=1-b,\ u=1-\beta,\ 
 \theta=\eta/u,\ \kappa=u-2\eta,\ \lambda=1/\alpha .
$$
有 $0<\theta<1/2,\ (d+1)\theta\le n$。写 $z=N/n,\ a=.63$，取合法上层 $\lfloor aN\rfloor$，由分支根式
$$
 \eta r\le
 \frac{a^2+az/(2r)+\sqrt{a[1-(a-1/N)z+az^2/(4N)]}}{a-2/N}
 \le 1.90-.38z,\quad r\theta\le1.90 .                         \tag{2}
$$
第一步按前述显式维数证明第 1 节用 $d-2\lfloor aN\rfloor+1\le d$ 并保留 $1-\lfloor aN\rfloor/n$。第二步用 $z^2\le z$ 和平方根在 1 处的切线。$\theta$ 界用切线常数项除以 $1-1/N$。故 $b\ge1-1.90/r,\ \kappa>.98$。

用 $d+1$ 个原标签并把目标计数记为 $x_i$，总和为 $n$。令
$$
 g(t)=(\eta-u t)/(1-2t),\qquad h(t)=t g(t),\qquad \mu(t)=t-h(t).
$$
取 $\sigma\ge0,\ \tau=(\eta+\sigma)/(u+2\sigma)\in[\theta,2\theta(1-\theta)]$，使低组 $t_i=x_i\le\tau$ 取均值 $p_i=\mu(t_i)$、高组 $x_j>\tau$ 取均值 $(1+\sigma)x_j$ 时合计为 $n$。存在性由水位引理得到。无高标签时全体相同，均匀抽取即可。有高标签时低组补零至 $d$ 个，写
$$
 T=\sum t_i,\quad A=n-T,\quad H=\sum h_i=\sigma A,\quad P=\sum p_i=T-H,
 \quad C=T(1-T/n),\quad V=bC-H^2,\qquad h_i=h(t_i).
$$
由凹性 $T\le d\theta\le1.9N$。低标签只须实现均值 $p$ 的二元律，满足
$$
 \begin{aligned}
 \Sigma&=\operatorname{Cov} B=b\operatorname{diag}t-\beta tt^\top-hh^\top,
          &\sum B_i&\le n,\\
 a_i&=\alpha t_i-p_i,\quad \rho_i=a_i/p_i,
          &W_{ij}&=\mathbb E B_iB_j=\lambda(p_i p_j-a_i a_j)\quad(i\ne j).
 \end{aligned}                                                     \tag{3}
$$
零边际做成常零，以下有分母时略去。$Z=n-\sum B_i$ 的均值 $s_Z=(1+\sigma)A$，方差 $V$，$\mathbb E(Z)_2=(u+2\sigma)A(A-\tau)$。若 $4Z\le A/\tau$，按[实容量拆分](HYPERGEOMETRIC_ZH.md)第 2、3、7 节在高组用容量 $x_j/\tau$。如上一版第 1 节所证，拆分后原始计数误差矩仍为 $M=bQ$。只有一个高标签则直接用 $Z$。后文对 $A\le1$ 的 $Z=2$ 单独处理。

记 $g_0=1.94/r,\ R=1.97/r,\ p_{\max}=3.84/r$。对低组有
$$
 \tau\le3.8/r,\quad |g_i|,\sigma\le g_0,\quad |\rho_i|\le R,\quad
 p_i\le p_{\max},\quad |W_{ij}/(p_ip_j)-1|\le5/N,\quad
 \kappa\le-h''(t)/2<1.11 .                                    \tag{4}
$$
用 $g(\tau)=-\sigma$，两端绝对值至多 $\eta/(1-2\theta)$。最后一条用 $\kappa=u(1-2\theta),\ 1-2\tau\ge(1-2\theta)^2$。

**稀疏情形。** 若 $P\le .095N$，用[两两独立上限](PAIR_CAP_ZH.md)按 $2p_i$ 激活，得活动数 $L\le2P+2$。在任一激活集上，完全图的边可分为至多 $L$ 个匹配。将顶点嵌入一个奇数阶循环群，以两端之和作颜色，若 $L$ 偶则对 $L-1$ 个顶点着色后把余下顶点与各色漏掉的点连起来。$L\le1$ 直接处理。每色使用一段长度 $5/N$ 的互斥时间，因为 $5L/N<1$。每条边在该段内用长度 $|W_{ij}/(p_i p_j)-1|$。用同一均匀数命中一个子匹配，命中边给相同或相反的公平符号，块间独立。激活且为正号时输出 1。所得异项原始矩即为 $W$。成功数不超过 $L<n$，而 $A\ge n-P/b>4n\tau$，可以拆分。以下 $P>.095N$。

## 2. 异质项的精确余量

置 $s=T/n,\ \chi=1-s,\ G=H/T,\ U=H^2/C,\ w=V/C=b-U$。定义
$$
 \Xi=\sum_i t_i(g_i-G)^2,\qquad
 F=\frac{\sum_i t_i g_i^2+H^2/A}{b},\qquad w=\Xi+b(1-F).
$$
令 $l$ 为 $t(g(t)+\sigma)^2$ 在 $[0,\tau]$ 的最大点，故
$$
 \tau=l(3-2l)/(1+2l),\quad 1-2\tau=(1-2l)^2/(1+2l),\quad
 g(l)+\sigma=2\tau(u+2\sigma)/(3-2l).
$$
这里 $l<\theta$，因为 $l/\tau=(1+2l)/(3-2l)<.36$。由[低组方差界](PROJECTIONS_ZH.md)第 2 节在等量 $l$ 的结论，关于 $\sigma$ 配方即有
$d l(g(l)+\sigma)^2-n\sigma^2\le b$。对 $0\le t\le\tau$，
$$
 l(g(l)+\sigma)^2-t(g(t)+\sigma)^2
 =(u+2\sigma)^2\frac{(t-l)^2}{(1-2t)^2}
          \left[\frac{4l}{(1+2l)^2}-t\right].
$$
用 $g(t)-g(l)=-\kappa(t-l)/[(1-2t)(1-2l)]$，将 $t(g(t)-g(l))^2$ 除以上式，去掉公因子后的比值在 $\tau$ 最大，等于 $(3-2l)/(1+2l)\le3$。上式对所有标签的和至多 $b(1-F)$，故
$$
              4\Xi+T(G-g(l))^2\le3w,\qquad \Xi\le3w/4 .        \tag{5}
$$
因而 $V\ge0$，第 5 节会排除零方差。

写 $\bar\rho=\sum p_i\rho_i/P,\ c_i=(\Sigma\mathbf1)_i$，并置
$$
 e_i=c_i/p_i-V/P,\quad E_0=\sum p_i e_i^2,\quad E_1=\sum p_i(\rho_i-\bar\rho)^2,
 \qquad \ell=(b\chi-H)/\alpha .
$$
由 (3)，
$$
 \rho_i-\bar\rho=\frac{\alpha(g_i-G)}{(1-g_i)(1-G)},\qquad
 e_i=\ell(\rho_i-\bar\rho),\qquad E_0=\ell^2 E_1 .              \tag{6}
$$
于是 $E_1\le\alpha^2\Xi/[b(1-G)^2]\le .773w$。若 $V>0$，有
$$
 \begin{aligned}
 E_0/V+E_1
 &\le \frac{3}{4}\frac{(H-b\chi)^2/C+w\alpha^2}{b(1-G)^2}\\
 &= \frac34\left(1+\frac{w[1+s(1+\beta)]}{T(1-G)^2}\right)
 \le \frac34(1+2.03/P).                                      \tag{7}
 \end{aligned}
$$
恒等式用 $G^2=U\chi/T$。估计单项时，由单调性只需检查 $t=0,\tau$。在 $\tau$ 处 $e=(b-w/(1-G))/(1+\sigma)$，绝对值至多 1。在 0 处若 $b\chi\ge H$，绝对值至多 $\eta/(1-G)$。否则 $H-b\chi\le H(1-G)$，因 $U\le b$，故
$$
 |e(0)|\le H(\eta-G)/b
 \le dG(\eta-G)^2/(\kappa b)\le 4d\eta^3/(27\kappa b)<1.05 .     \tag{8}
$$
倒数第二个不等式前用 $G\le g(T/d)\le\eta-\kappa T/d$。

## 3. 条件层和固定大小分解的通用检验

使用[先抽例外标签](EXCEPTIONAL_ZH.md)第 2、3 节。例外集 $I$ 的律为 $X$，状态概率为 $\pi_x$，余集为 $J$。$q^x$ 是回归边际，$P_x$ 是该状态的余组总均值，$V_x$ 是指定的条件方差。若 $I$ 为空，只有一个状态，$q^x=p,\ P_x=P,\ V_x=V$。下文写
$$
 P_0=\sum_{i\in J}p_i,\qquad
 \mathcal T_x=P_x^2-P_x+V_x,\qquad \mathcal T=\mathbb E\mathcal T_X .
$$
中心化记号 $\widetilde v_i$ 表示在 $J$ 上按 $p$ 去平均，下文的 $\bar\rho$ 改为该组的平均，但 $E_1$ 仍为全体标签的平方和。令
$$
 y_i=P_0p_i(1-\bar\rho\rho_i),\quad z_i=P_0p_i\widetilde\rho_i,
 \quad Y=\sum_{i\in J}y_i,\quad \omega_i=y_i/Y,\quad
 D_i=\sum_{j\ne i,\ j\in J}W_{ij}.
$$
给定 $x$ 后取层号 $k=\sum_{i\in J} B_i$ 的律 $\nu^x$。它有上述均值和方差且 $k>100,\ k+|x|\le n$。若 $V_x\ge\max(1/5,\phi(P_x))$，其中 $\phi(t)=\{t\}(1-\{t\})$，用[四层舍入](EXCEPTIONAL_ZH.md)第 4 节，有
$$
 h_x:=\inf_t\mathbb E_{\nu^x}|k-t|\ge\max(1/5,\sqrt{(V_x-1/4)_+}),
 \qquad |k-P_x|\le\sqrt{V_x}+1.
$$
对任意已选层律，由同文式 (7)，可取
$$
 \sum_k\nu_k^x k(k-1)c_{xk}=0,\quad
 \sum_k\nu_k^x k c_{xk}=-P_x,\qquad
 |c_{xk}|\le\frac{P_x(k_+-1)}{k_-h_x},                         \tag{9}
$$
这里 $k_\pm$ 是该状态的最大、最小层号。

在每个层内选零和的行和增量 $b_i^{xk}$，满足
$$
 \sum_{x,k}\pi_x\nu_k^x k(k-1)b_i^{xk}=0,\qquad
 \sum_k\nu^x_k k(D_i+b_i^{xk})=\mathcal T q_i^x.                \tag{10}
$$
无例外时可用 $b_i^{xk}=c_{xk}p_i e_i$。有例外时第 7 节另给取法。置 $U_i=b_i^{xk}/(\lambda y_i)$，解
$$
         (1-2\omega_i)v_i+\sum_j\omega_j v_j=U_i .
$$
按上述例外标签笔记的式 (5)，只需将
$$
       b_i' b_j'(1-\langle s_i',s_j'\rangle),\qquad
       b_i'=y_i(1+v_i),\quad s_i'=\frac{(z_i/y_i,v_i)}{1+v_i}
$$
在 $k$ 元子集完全图上非负分解。确实该边权乘 $\lambda/Y$ 就是 $W$ 加上行和增量对应的线性修正。再乘 $\pi_x\nu^x_k k(k-1)/\mathcal T$ 后，各层概率、$J$ 内全部异项矩和各条件边际由 (10) 恢复。第 6 节的回归给出跨组矩。

为使常数检验透明，以下给出[程序](guard_shared.py)中函数 $\mathrm{clique}$ 的所有上界。设已知
$$
     |k/P_0-1|\le\epsilon,\qquad \|U\|_\infty\le a_*,\qquad
                  \sum_Jp_i U_i^2+E_1\le B_*' .
$$
置 $R_0=(1+R^2)/(1-R^2),\ o=p_{\max}R_0/P_0$。则 $\max\omega_i\le o$。设
$$
 v_*=\frac{a_*}{1-3o},\quad B_v=\frac{B_*' R_0}{(1-2o)^2},
 \quad x_*=\frac{[2R/(1-R^2)]^2+v_*^2}{(1-v_*)^2}.
$$
如[上一版第 7 节](FOUR_LAYERS_ZH.md)所证，$\|v\|_\infty\le v_*,\ \sum p_i v_i^2+E_1\le B_v$。因 $\sum \omega_i U_i=0$，有 $\sum\omega_i v_i=\sum\omega_i^2 v_i$。所以 $\sum_a\max_i(s'_{ia})^2\le x_*$，且
$$
 \frac{k\max b_i'}{\sum b_i'}\le M_*=\frac{(1+\epsilon)p_{\max}(1+v_*)R_0}{1-v_*o},
 \quad
 \frac{k\sum b_i'\|s_i'\|^2}{\sum b_i'}\le
 E_*=\frac{(1+\epsilon)B_v R_0}{(1-v_*o)(1-R^2)^2(1-v_*)}.
$$
当 $x_*\le1/50$ 时，按[组内极差分解](RANGE_GROUPS_ZH.md)由 $x_*$ 求 $\Omega,v_0$，只须
$$
 \mathcal J:=\Omega E_*+
 \left[1+\frac2{1-v_0}+2\max\left\{\frac1{P_0(1-\epsilon)},\ \Omega x_*\right\}\right]M_*<1 .       \tag{11}
$$
此处不使用未归一化的两个最大代价。先把 $b_i'$ 除以其最大值，应用该文 (1)，再除以新的权重和，即得到这个充分条件。

## 4. 无例外的两个区域

以下用 $F_0=\alpha/(1-R^2)$，有 $P_0p_i/(\lambda y_i)\le F_0$。

**高组小，$A\le .04N$。** 有 $P\ge n-(1+g_0)A>.959N$，且
$$
 V\ge [b(1-.04)-g_0^2(.04N)]A>.80A .
$$
由 $H\ge0$，有 $\sum t_i(t_i-\theta)/(1-2t_i)\le0$。把分母换成 $1-2\theta$ 不会增大总和，所以 $\sum t_i^2\le\theta T$，从而 $\sum(t_i-\theta)^2\le\theta A$。故
$$
 E_1\le \frac{\alpha^2\tau\theta}{b^3(1-2\tau)^2}A<.33,\qquad |\ell|\le g_0 A .
$$
若 $A\le1$，用 $Z=0,1,2$ 三层，概率 $1-s_Z+G_Z/2,\ s_Z-G_Z,\ G_Z/2$，其中 $G_Z=\mathbb E(Z)_2$ 由第 1 节给出。由 $\tau<A$ 和 $(u+2\sigma)(1-\tau)\le1+\sigma$ 得 $0\le G_Z\le s_Z$。若 $s_Z>1$，则 $V>.80/(1+g_0)>1/4$，所以第一项 $[V+(s_Z-1)(s_Z-2)]/2$ 非负。其余情形更直接。层号为 $n-Z$，中位数绝对偏差最小值为 $\min(s_Z,1-s_Z+G_Z,2-s_Z)$，至少 $.73A$。对中间项用
$$
 1-s_Z+G_Z\ge1-[1+g_0+(1+2g_0)\tau]A+(1-1/N)A^2>.73 .
$$
若有至少两个高标签，$A/\tau>2$，对 $Z=2$ 直接按实容量 $a'_j=x_j/\tau$ 取一对有序标签，概率为 $a'_i(a'_j-\mathbf1_{i=j})/[(A/\tau)(A/\tau-1)]$，即得所需拆分。

当 $A>1$，用四层舍入，$h_x\ge\sqrt{V-1/4}\ge .73\sqrt A$。舍入前 $s_Z\ge A>\sqrt V$，整数舍入后 $0\le Z\le (1+g_0)A+\sqrt A+1\le A/(4\tau)$。两个区域都有 $|k-P|\le\sqrt A+2$。取
$$
 \epsilon=(\sqrt{.04N}+2)/(.959N),\qquad
 D_0=F_0\frac{1+\epsilon}{1-\epsilon}\frac{g_0\sqrt{.04N}}{.73}.
$$
由 (6)、(9)，第 3 节中可用 $a_*=2RD_0,\ B_*'=(1+D_0^2)\alpha^2\tau\theta(.04N)/[b^3(1-2\tau)^2]$。得 $\mathcal J<.478$。

**$A>.04N$ 且 $V\ge320$。** 用四层舍入。由 $V\le\min(T,A)$，层号和剩余计数均合法，拆分条件同上。因 $T\le P/b$，取
$$
 \epsilon=\sqrt{1/(bP)}+1/P,\qquad
 D_0=F_0\frac{1+\epsilon}{1-\epsilon}\sqrt{\frac{320}{320-1/4}} .
$$
由 (7) 至 (9)，可用 $a_*=1.05D_0/\sqrt{320},\ B_*'=D_0^2(3/4)(1+2.03/P)$。用 $P>.095N$ 得 $\mathcal J<.968$。

## 5. 临界区的质量下界和方差余量

以下 $A>.04N,\ V<320$。先证明
$$
 C>.159N,\quad w<.051,\quad U>.939,\quad T>.42N,\quad P>.415N,\quad H>77.1,\quad |\ell|>76.     \tag{12}
$$
由 $1/C=1/T+1/A$，有 $C/N>.095(.04)/(.095+.04)$。若 $C/N\ge t$，则 $U\ge b-320/(tN)$。用 $H\le g_0\min(T,A)$，$C\ge s\chi N$，得
$$
 C/N\ge \max(s\chi,\ q\max(s,\chi)^2)\ge q/(1+q)^2,\quad
 q=\frac{b-320/(tN)}{g_0^2 N}\in(0,1).
$$
最后一步令 $v=\max(s,\chi)$，在 $v=1/(1+q)$ 两侧分别用 $v(1-v)$ 与 $qv^2$。以最小 $b$ 和 $N$ 迭代四次即可得第一至三项。

若 $t=T/N\le .42$，由 (2) 和 $G\le\eta-\kappa T/d$，
$$
 U\le t(1.90-.98t-.38z)^2/(1-tz).
$$
右侧作为 $z$ 的函数为凸函数，到 $z=0,1$ 检查即可。两个端点关于 $t$ 在指定范围递增，在 $.42$ 处均小于 $.939$，矛盾。再用 $P\ge bT$ 及 $H^2=UC$ 得其余下界。

记 $\bar t=T/d,\ H_*=d h(\bar t),\ P_*=T-H_*,\ V_*=bC-H_*^2,\ D_V=V-V_*\ge0$。与[上一版第 5 节](FOUR_LAYERS_ZH.md)相同，
$$
 V_*\ge 1/4-3/N,\qquad V\ge \phi(P)+.993D_V,\qquad B=V-1/4+3/N\ge D_V .         \tag{13}
$$
确实 $H\le H_*\le2\theta(d\theta-T)$ 保证 $T$ 左右 2 以内可使用等量低目标方差界。$P_*'\ge b$，因此包围 $P_*$ 的两个半整数对应的总目标相距至多 $1/b$，两端 $V_*\ge1/4$。用 $H_*\le4r$ 和 $V_*''\le4(1.11)(4r)/d$，线性插值误差至多 $3/N$。又 $V_*\ge\phi(P_*)$，而 $|P-P_*|\le D_V/(2H)$。这也排除了 $V=0$。

**联合余量。** 关键是两项合起来满足
$$
             E_0\le .759D_V\ \text{或}\ E_0\le(3U/4b)B,\qquad
             E_0/B+E_1\le .759,                                \tag{14}
$$
其中当 $B=0$ 时 $E_0=0$，商按零处理。另有 $E_0\le .759D_V$ 在 $V'<1/4$ 时的用法将在下一节单独验证，不能从以上二选一直接推出。

由原始有理函数，
$$
 H_*-H=\frac{\kappa}{(1-2\bar t)^2}\sum_i\frac{(t_i-\bar t)^2}{1-2t_i},
 \qquad
 \Xi\le\sum_i t_i(g_i-g(\bar t))^2
 \le\frac{\kappa\tau}{1-2\tau}(H_*-H).
$$
这里 $\kappa/(1-2\tau)=u+2\sigma$。由 $H>b\chi$ 和 $H-b\chi\le H(1-G)$，有
$$
 E_0\le H^2\Xi/b\le\frac{H\tau(u+2\sigma)}{2b}D_V
 \le\frac3{4b}\left[U+\sqrt{U\chi(3w-4\Xi)}\right]D_V .          \tag{15}
$$
最后一步用 (5) 及 $H(G+\sigma)=U$。若 $E_0>(3U/4b)B$，则 $\Xi>3B/(4C)$，所以 $\chi(3w-4\Xi)\le3/(4T)$。用 $E_1\le .773w$，两种情况下均有
$$
 E_0/B+E_1\le .75+(.773-.75)w+\frac3{4b}\sqrt{.75/P}<.759 .
$$
这给出 (14)。若 $B=0$，(13)、(15) 直接成立。

## 6. 按剩余方差挑选例外标签

置 $c=1.155,\ \delta=.06,\ e=.759$。从空集 $I$ 开始，每步重算
$$
 E_I=\sum_{i\in I}p_i e_i^2,\quad f^2=\max(.04,B-cE_I).
$$
若还有 $|e_i|>\delta f$ 的标签，就移入 $I$。最后令 $M=\sum_I p_i,\ y=E_I/B$。$B=0$ 时取 $y=0$。与上一版第 6 节一样，加入各标签所允许的总质量是递增函数的左端和，故
$$
 \begin{gathered}
 0\le y\le e,\qquad M\le\delta^{-2}\int_0^y\frac{dv}{1-cv}
 \le m(y):=y B_m(y)<530,\qquad B_m(y)=\frac1{32\delta^2}\sum_{j=1}^{32}\frac1{1-c yj/32},\\
 P_0=P-M,\qquad
 \max_J|\widetilde e_i|/f\le\delta+\frac{\sqrt{m(y)y/(1-c y)}}{P_0},\qquad
 \frac{\sum_Jp_i\widetilde e_i^2}{f^2}+E_1\le\frac{e-y}{1-cy}.             \tag{16}
 \end{gathered}
$$
积分的上界是右端和。第一项中心化修正用 $|\bar e_J|\le\sqrt{ME_I}/P_0$。最后一项用中心化减小平方和，且 $\sum_Jp_i e_i^2=E_0-E_I$，再用 (14)。

### 6.1 抽到的例外状态和求逆

在 $[-g_0,g_0]$ 的正、负侧各按 $g_i$ 划 $q=8$ 段。按[双侧计数界](BALANCED_CAP_ZH.md)第 1、3 节逐段独立地用 $2p_i$ 两两独立激活。用 $m=m(y)$ 写
$$
 d_0=\sqrt{6qm}+6q,\quad d_1=\sqrt{m(q+1)(2q+1)/q}+3(q+1)+2m/q,
 \qquad L=2m+d_0 .
$$
激活数至多 $L$，且 $5L/N<1$。如第 1 节选取匹配。这里多做一步。每个命中的二点块或其余单点块只须一个公平符号。块间符号取两两独立，用双侧计数笔记第 2 节的零相关情形同时限制常数 1 与 $g_i/g_0$ 的两个符号和。因为每个块的权重是至多两个原权重的带符号和，平方和至多 $2L$。积分后例外 $X$ 的矩仍精确满足 (3)，且
$$
 |X|\le L,\quad
 \left|\sum_I(X_i-p_i)\right|\le U_0=d_0/2+2\sqrt{2L},\qquad
 \left|\sum_I g_i(X_i-p_i)\right|\le g_0 U_1=g_0(d_1/2+2\sqrt{2L}).
$$

令 $\xi=4.9m/N,\ S_2=(1+g_0)/[b(1-\xi)]$。由 $\sum_I t_i\le m/b$ 及 (3)，有
$$
 \Sigma_{II}\succeq b(1-\xi)\operatorname{diag}t_I
 \succeq S_2^{-1}\operatorname{diag}p_I,
 \qquad (\beta+g_0^2)m/b^2\le\xi<1.
$$
对状态 $x$ 令 $v=\Sigma_{II}^{-1}(x-p_I),\ Q'=t_I^\top v,\ G'=h_I^\top v$。将 $\Sigma_{II}v=x-p_I$ 分别按权重 1 和 $g_i/g_0$ 求和，得关于 $(Q',G'/g_0)$ 的二阶线性系统，除以 $b$ 后系数矩阵与单位阵之差的最大绝对行和至多 $\xi$。于是
$$
 \begin{aligned}
 z_0&=\max(U_0,U_1)\xi/(1-\xi),\qquad
 |Q'|\le Q_+=(U_0+z_0)/b,\quad |G'|\le G_+=g_0(U_1+z_0)/b,\\
 L_x&=a_I^\top v=G'+\beta Q',\quad |L_x|\le L_+=G_++Q_+/N,\qquad
 \mathbb E L_X^2\le l_v^2:=R^2 m S_2 .
 \end{aligned}                                                    \tag{17}
$$
最后一项用 $\operatorname{Cov}X=\Sigma_{II}$。回归
$$
 q^x=p_J+\Sigma_{JI}v,\quad P_x=\sum_J q_i^x,\quad R_x=|x|+P_x-P
$$
给出所有跨组矩。由 $q_i^x/p_i-1=-(1-\lambda)(Q'-G')-\lambda\rho_i L_x$，有
$$
                |q_i^x/p_i-1|\le\epsilon_0=(Q_++G_+)/N+R L_+<.03 .
                                                                    \tag{18}
$$
空例外时取求逆相关量为零。

### 6.2 回归的方差和整数跨度

记 $W_*=\mathbb E R_X^2=c_I^\top\Sigma_{II}^{-1}c_I$，这里 $c_I$ 是第 2 节协方差行和的限制。利用 $c_i=p_i(e_i+V/P)$ 和 (16)、(17)，
$$
 W_*\le S_2(\sqrt{E_I}+\sqrt M V/P)^2
        \le S_2(1+18\sqrt{B_m(e)}/P)^2 E_I\le c E_I .           \tag{19}
$$
当 $.251\le V<320$，由 $V/\sqrt{V-1/4}\le18$ 与 $M\le E_I B_m(e)/B$ 得到。$V<.251$ 时由 $M\le E_I/(.2\delta)^2$ 亦可。

令 $V'=V-W_*$。若 $V'\ge1/4$，取 $V_x=V'$。若 $V'<1/4$，由 (13)、(14)、(19) 有
$$
 B<3/[N(1-ce)],\qquad W_*<3ce/[N(1-ce)],\qquad V'\ge 1/4-3/N.
$$
此时还有 $E_0\le e D_V$。确实 (15) 中可直接用 $\chi(3w-4\Xi)\le 3V/T$，而 $V<1/4+3/[N(1-ce)]$，代入 (12) 足够。

证明 $\mathbb E\max(1/5,\phi(P_X))\le V'$。记 $s_0$ 为 $P$ 到最近整数的带符号差。由 $P_X=P+R_X-|X|$，若 $|s_0|\le .45$，
$$
 \max(1/5,\phi(P_X))\le1/4-(.05-|R_X|)_+^2.
$$
取期望用 Jensen，因 $.05-\sqrt{W_*}>\sqrt{3/N}$ 即可。若 $.45<|s_0|\le1/2$，对所有实 $u'$，由[分段直线估计](EFFECTIVE_DIMENSION_ZH.md)第 5 节
$$
 \max(1/5,\phi(P+u'))\le\phi(P)+(\operatorname{sign}s_0-2s_0)u'+.12(u')^2.
$$
因 $1/(2|s_0|)-1<.12$，右侧的全局最小值也大于 $1/5$。取 $u'=R_X$，用 $\mathbb E R_X=0$ 与 $1.12W_*\le1.12ce D_V\le .993D_V$ 即得。故可按同一比例在 $\max(1/5,\phi(P_x))$ 和 $1/4$ 间插值，得 $\mathbb E V_X=V'$。

用第 3 节的四层舍入，有
$$
 h_x^2\ge(1-3/(.04N))f^2,\qquad V_x\le320 .
$$
当 $f^2=.04$ 用 $h_x\ge1/5$。其余情形由 $V'\ge1/4$ 及 $V'-1/4\ge f^2-3/N$ 得。写 $s_d=\sqrt{320}+1<19$，则
$$
 |k/P_0-1|\le\epsilon=\epsilon_0+s_d/P_0,\qquad
 \frac f{P_0}|c_{xk}|\le C_+=\frac{(1+\epsilon_0)(1-\epsilon_0+s_d/P_0)}
 {(1-\epsilon_0-s_d/P_0)\sqrt{1-3/(.04N)}} .                      \tag{20}
$$
第一个式子给出 $k>100$。又 $|x|+k\le P+L+\epsilon_0(1.9N)+19<n$，用 $A\ge C>.159N$。同理 $Z\le(1+g_0)A+L+\epsilon_0(1.9N)+19\le A/(4\tau)$，可以拆分。

## 7. 例外状态间重新分配校正量

这是相对于上一版的关键变化。用 $S_0=\sum_J a_i,\ \ell_0=\lambda(b-S_0)$。令 $\langle\cdot\rangle$ 表示状态按 $\pi_x\mathcal T_x/\mathcal T$ 加权，原概率下的平均仍用 $\mathbb E$。定义
$$
   Z_x'=\frac{\ell_0}{\ell}+\frac{\lambda\mathcal T}{\ell P_x}L_x,
   \qquad \bar Z'=\langle Z_X'\rangle .
$$
由 $p_i^2-a_i^2=(\alpha-b)p_i-b a_i$，有
$$
 D_i/p_i=\lambda[P_0-(\alpha-b)+(b-S_0)\rho_i],\qquad
 \frac{\mathcal T q_i^x}{P_x}-D_i=-p_i\widetilde e_i Z_x' .
$$
第二式用 (18) 之前的 $q_i^x/p_i$ 公式、两侧的和为零以及 $\widetilde e_i=\ell\widetilde\rho_i$。又 $\mathbb E L_X=0,\ \mathbb E[|X|L_X]=\sum_I a_i$，于是
$$
              \bar Z'=1+\frac{\lambda}{\ell}
                         \mathbb E[(R_X+V_X/P_X)L_X].             \tag{21}
$$
现在任取一组实数 $a_x'$ 满足 $\langle a_X'\rangle=\bar Z'$。令
$$
 b_i^{xk}=p_i\widetilde e_i\big[-Z_x'+(1+c_{xk})a_x'\big].       \tag{22}
$$
由 (9)，$\sum_k\nu_k^x k(1+c_{xk})=0$，而 $\sum_k\nu_k^x k(k-1)(1+c_{xk})=\mathcal T_x$。这正好给出 (10)，无需 $a_x'$ 在各个状态相同。

为估计 (22)，取 $b_x'=f|Z_x'|/P_0$ 和 $C_1=f/P_0+C_+$，则可使
$$
 \frac f{P_0}\left|-Z_x'+(1+c_{xk})a_x'\right|
 \le D_1:=\max\{\max_x b_x',\ \langle b_X'\rangle+C_1|\bar Z'|\}
                                                               \tag{23}
$$
在全部状态和层上同时成立。若 $\bar Z'=0$，取 $a_x'=0$。否则按 $D_1-b_x'$ 的比例取 $a_x'$，使加权平均为 $\bar Z'$。由于平均余量至少 $C_1|\bar Z'|$，有 $C_1|a_x'|\le D_1-b_x'$，得证。故影响第二项的是按状态的平均绝对值。

### 7.1 可直接重算的常数

写 $l_-=1-\epsilon_0,\ l_+=1+\epsilon_0,\ d_0'=\epsilon_0+320/(l_-P_0^2),\ T_+=l_+^2+320/P_0^2$。由 (17) 至 (21) 和 Cauchy，
$$
 \begin{aligned}
 |\bar Z'|&\le Z_0:=1+\left(\sqrt{320c y}+\frac{320}{l_-P_0}\right)l_v/76,\\
 \max_x b_x'&\le f Z_0/P_0+(f/76)(T_+/l_-+d_0')L_+,\\
 \langle b_X'\rangle&\le f Z_0/P_0+(f/76)(l_++d_0')l_v .
 \end{aligned}                                                   \tag{24}
$$
第一行用 $W_*\le c E_I\le320cy$。后两行将 $Z_x'$ 写成 $\bar Z'$ 加上
$$
 \frac{\lambda}{\ell}\left[\frac{\mathcal T}{P_x}L_x-
          \mathbb E[(P_X-P_0+V_X/P_X)L_X]\right].
$$
这里 $\mathcal T/P_0^2\le T_+$。对加权平均，$\langle \mathcal T|L_X|/P_X\rangle=\mathbb E[\mathcal T_X|L_X|/P_X]\le l_+P_0l_v$，因 $V_x\le320<P_x$。这给出式 (24) 中不同的两种估计。

记 $D'=F_0 D_1$，计算时一律用 (24) 和 $Z_0$ 的上界，保证所用的 $D'\ge1$。由 (16) 和 (22)、(23)，可在 (11) 中用
$$
 a_*=D'\left(\delta+\frac{\sqrt{m(y)y/(1-cy)}}{P_0}\right),
 \qquad B_*'=D'^2\frac{e-y}{1-cy}.                              \tag{25}
$$
这一步同时保留了 $E_1$ 和 $E_0/B$ 共享的余量，避免重复增加 $E_1$。

### 7.2 区间覆盖

[程序](guard_shared.py)把 $[0,.759]$ 分为 759 个长度 $.001$ 的有理区间。对 $[t,y]$ 用右端计算递增的 $m,\xi,S_2,\epsilon_0$ 以及 (17) 至 (20) 的上界，取 $P_0\ge .415N-m(y)$。在 (23)、(24) 中用
$$
       f\le\sqrt{(320-1/4+3/N)(1-c t)}.
$$
右侧大于 $.2$。(25) 最后的递减分式用左端 $t$。其余量均按不等式向外取整。所有上界对 $r\ge200$ 都可取 $r=200$，其中 $r\theta,\ r g_0,\ N g_0^2,\ N\tau\theta$ 等先用已给出的统一界。结果列在下表，各列单独取上界，$\mathcal J$ 直接在各区间内核对。

| 区域 | $a_*$ | $B_*'$ | $x_*$ | $\mathcal J$ |
|---|---:|---:|---:|---:|
| $A\le .04N$ | .0105 | .413 | .00051 | .478 |
| $V\ge320$ 的未处理部分 | .0608 | .803 | .00462 | .968 |
| 临界区 | .0705 | .792 | .00620 | .953 |

故每个状态和层都满足 (11)。由 (10) 得到同一个联合律，按第 1、4、6 节拆回高组。由 $M=bQ$ 得原计数尺度的上界，原稿相邻层和标量分支给出下界，证明 (1)。

## 8. 正单纯形起点

沿用[所有预算的相邻层比较](TWO_MASS_ALL_BUDGETS_ZH.md)第 5 节，若
$$
 R_n=n-1+\max_{2\le p\le n-1,\ p\in\mathbb Z}
             \{p+\sqrt{(n-1)p(n-p)}\},\qquad \lceil R_n\rceil\ge 8\,000\,000 ,
$$
则任意实质量、任意几何的正单纯形起点为 $\lceil R_n\rceil$。下界只需在前一维用已知分支。特别地 $n\ge 64\,000$ 满足这个条件，取 $p=\lfloor n/2\rfloor$ 即可。其余起点仍可单独利用证书。这个推论只讨论从哪一维开始正单纯形对所有更高维数都最优。

## 9. 核验范围

[常数](guard_shared.py)与[独立重算](audit_shared.py)使用标准库整数和有理数。后者在 $n=s^2,\ d=(s^3+3s^2-2)/2$，$s=252,254,320,500,2000$ 上，取相等质量、正负扰动、至多三个例外标签。例外组用空集、单点、双点的显式律。然后按 (22) 真实选取随状态变化的系数，余组用两个可交换类型在每个整数层直接解出有理概率，回代检查原始计数误差矩及同组阶乘矩。这个检查覆盖了 90 个轮廓、255 个状态、905 个状态与层的组合、3,535 个带权原子。另有 5,049 项能量或极值恒等式、6,984 个组内极差检验。运行日志也包含上一版的组计数检验及分组平均公式的枚举。有限样例不替代第 1 至 7 节的存在性论证。
