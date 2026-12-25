# 允许负辅助系数的传递与完整目标区间

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

本页给出一个有显式参数范围的工作证明。它保留[逐个固定标签的构造](FROZEN_ZH.md)第 1 至 5 节，将第 6 节的 $32d^2$ 换成 $\tfrac72d^{2/3}$，还允许一部分更小的预算。核心是把超过旧区间上端的标签一开始就固定下来，让它与自由标签的交叉矩继续变化。终点仍只用一个随机排列。

## 1. 定理

沿用[前一构造第 1 节](FROZEN_ZH.md)。取合法相邻分支 $j=h-1$，$2h\le d,\ h\le n$，设
$$
 b=nL(d,n,j),\quad n/(2n-1)<b<1,\quad \beta=b/n,\quad\alpha=1+\beta,\quad
 \gamma=\alpha-b,\quad \kappa=2b-\alpha .
$$
用 $\mu(t)=bt+\kappa t^2/(1-2t)$ 定义
$$
 c=1-\frac{d}{h}\mu\left(\frac{h}{db+h}\right),\quad J=1/c-1,\quad
 L=\max(2h-1,\lceil J\rceil),\quad k_0=\frac{d\alpha}{1+d\beta}.
$$
若
$$
 \boxed{\quad 2h-2\le J\le2h,\qquad 100\le L\le k_0,\qquad
          \left[n\ge\frac72 d^{2/3}\quad\text{或}\quad 3 k_0\ge16h\right],\quad}       \tag{1}
$$
则对任意实质量与任意欧氏几何有 $C(d,n)=E(d,n)=b/n$。

以下先从原问题得到足够用的低标签区间，再证明传递和抽样，最后统一检查标量条件。公式 (1) 中 $J$ 的范围仍有实质限制。

## 2. 一个显式水位

令 $\eta=1-b,\ u=1-\beta,\ \theta=\eta/u$，取
$$
 w=\frac{\theta}{1+\sqrt{(1-2\theta)(1-d\theta/n)}},\quad
 T=2w(1-w),\quad \sigma=\frac{uT-\eta}{1-2T}.
$$
本页第 6 节会给出 $0<d\theta<n,\ T<1/2$ 以及
$$
 (d+1)T<n,\qquad n-d\theta>2n\theta .                            \tag{2}
$$
有 $\theta=2w-[2+(d/n)(1-2\theta)]w^2$，从而
$$
 n\sigma=d(u+2\sigma)w^2,\qquad u+2\sigma=\kappa/(1-2T).
$$
对任一标签，给定暂定水位 $\sigma$，均值 $(1+\sigma)t$ 因截在 $\mu(t)$ 以下所需扣除的最大量为 $(u+2\sigma)w^2$。具体地，$0\le t\le T$ 时两者之差为 $(u+2\sigma)t(T-t)/(1-2t)$，最大值在 $w$ 取得。$t>T$ 不扣。由 (2) 至少有一个标签大于 $T$，故总扣减量至多 $n\sigma$。

若仅有一个标签大于 $T$，直接把它取作锚点。否则按[单锚点约化](ROWS_ZH.md)第 1 节在 $[0,\sigma]$ 内用连续性得到使均值总和为 $n$ 的实际水位。至少两个高标签，高组目标 $A_{\rm high}$ 与实际截断点 $\tau$ 满足 $A_{\rm high}/\tau\ge(n-d\theta)/\theta>2n$，其中第一步用该笔记第 6 节的切线不等式。因此可以用[实容量拆分](HYPERGEOMETRIC_ZH.md)恢复所有高标签。用 (2) 保证锚点存在后，此处无需 $n>(d+1)/2$。

剩下的任务是为 $d$ 个 $0\le t_i\le T$ 同时实现
$$
 \mathbb EB_i=\mu(t_i),\qquad
 \mathbb EB_iB_l=\frac{\kappa t_i t_l}{2}
       \left(\frac1{1-2t_i}+\frac1{1-2t_l}\right),\quad i\ne l,
 \qquad \sum B_i\le n.                                           \tag{3}
$$
称 $t_i\le t_0=\gamma/\alpha$ 为普通坐标，$t_i>t_0$ 为额外坐标。这里的两类都是单锚点任务中的低标签。

## 3. 有额外坐标时的微分式

设
$$
 K=1-1/k,\quad R=hJ,\quad
 A^2=R^2-jh(J^2-1)/K,\quad G=R-j(J-1)/K.
$$
加下标 0 表示 $k=k_0$ 的值，因而 $A_0=db,\ G_0=d\gamma,\ K_0=(d-1)/(d\alpha)$。这里用放大后的边际 $P_i=d\mathbb E B_i$ 以及放大后的异项矩 $U_{il}=d(d-1)\mathbb EB_iB_l$。记
$$
 f(P)=\frac{A-\sqrt{A^2-4P(G-P)}}2.
$$
起点 $P_i=d\mu(t_i)$，$f(P_i)=d(\alpha t_i-\mu(t_i))$，代入 $K_0(P_iP_l-f_i f_l)$ 正好是 (3) 中的放大矩。

沿传递令 $k$ 从 $k_0$ 降到 $L$。普通自由坐标满足 $0\le P_i\le G$，它们彼此的异项矩保持 $K(P_iP_l-f_i f_l)$。碰到 $G$ 的坐标如前文一样固定。对每个额外坐标，一开始就固定 $Y_i=d\mu(t_i)$，记
$$
 a_i=\frac{\mu(t_i)-\alpha t_i}{b}>0,\quad f_0(Y_i)=-A_0 a_i.
$$
额外坐标之间的矩固定为 $K_0(Y_iY_l-A_0^2a_i a_l)$。对任一仍自由的普通坐标 $l$，规定
$$
 U_{il}=[K_0 Y_i+(K_0-K)R a_i]P_l+K A a_i f(P_l).               \tag{4}
$$
当 $l$ 也固定时，使用当时的 (4) 并保持不变。若一个普通坐标在 $k_i$ 固定，它与其他自由坐标的异项矩仍为 $K(k_i)G(k_i)P_l$。所有公式在固定时连续。

**极小值原理仍成立。** 把给定二次式的期望写为常数、自由边际的仿射项，以及
$$
 K(P^\top QP-f^\top Qf)+
 2\sum_{i,l}D_{il}\{[K_0Y_i+(K_0-K)R a_i]P_l+K A a_i f_l\}.
$$
仿射项的系数与当前时间无关，$Q$ 对称零对角，$D$ 以额外坐标为行、自由坐标为列。缩放已吸收到系数中。写 $v=D^\top a$，
$$
 w_l=\frac{2(Qf-A v)_l}{A-2 f_l},\qquad W=Q+\operatorname{diag} w,\qquad
 S_{ll}=\frac{G-2P_l}{A-2f_l}.
$$
则关于自由边际的 Hessian 为 $2K(W-SWS)$，此处 $S$ 为对角矩阵。以 $\dot K=-K$ 参数化，$r=R/A$，有 $\dot A/A=(1-r^2)/2,\ \dot G=G-R$。总期望 $\mathcal L$ 在固定自由边际时满足
$$
 \frac{\dot{\mathcal L}}{K}=-(P-rf)^\top W(P-rf).              \tag{5}
$$
为核对，先将左边写成
$$
 -P^\top QP+ f^\top Qf-2(Qf-A v)^\top\dot f+
 2R v^\top P-A(1+r^2)v^\top f .
$$
加上 $(P-rf)^\top Q(P-rf)$ 后，用 $Qf-A v=\operatorname{diag}(A-2f_l)w/2$ 及
$(A-2f_l)\dot f_l=P_l\dot G-f_l\dot A$，余式恰为 $-\sum_l w_l(P_l-rf_l)^2$。

由前文 $A>G$ 沿途成立，所以 $|S_{ll}|<1$。在极小点的内坐标上 $W-SWS$ 的主块半正定，迭代得 $W$ 的相应主块半正定。下端点有 $P=f=0$。所以 (5) 可原样代入[逐个固定的归纳](FROZEN_ZH.md)第 4 节，对所有可能的固定记录只须在终点构造联合律。选择分离式时将支撑限制为 $\sum B_i\le\lceil k_0\rceil$。由 $k_0-G_0=(k_0-J)(k_0-h)/(k_0-1)\ge0$ 和 $n=A_0 k_0/(A_0+G_0-k_0)$ 有 $k_0\le n$。

## 4. 终点的排列构造

现在 $K=K(L)$。设 $B=A(L)/L,\ g=G(L)/L$，$r_0=\lfloor k_0\rfloor,\ f_0^*=k_0-r_0$。取 $d$ 个坐标的统一随机排列。普通自由与已固定坐标的条件均值仍用前文第 5 节的值。额外坐标置
$$
 \ell_i=(Y_i+R a_i)/k_0,\qquad m_i=\ell_i-Ra_i/L .
$$
它的条件均值按位置安排如下。

| 位置 | 1 至 $L$ | $L+1$ 至 $r_0$ | $r_0+1$ | 更后 |
|---|---:|---:|---:|---:|
| 额外坐标 $i$ | $m_i$ | $\ell_i$ | $f_0^*\ell_i$ | 0 |

当 $k_0=d$ 时没有额外位置。该行条件均值的和为 $Y_i$。本页余下部分将保证 $k_0\ge4h$，并验证
$$
 0\le m_i\le1,\quad m_i\ge1-g,\quad
 B^2a_i\le(1-m_i)(m_i+g-1),\quad
 \ell_i\left(1+\frac1{2(r_0-L)}\right)\le1.                    \tag{6}
$$

**前 $L$ 个位置。** 对本区域内的普通自由坐标取条件边际 $P_l/L$，负相关系数 $f(P_l)/L$。额外坐标取条件边际 $m_i$，系数 $-B a_i$。对额外坐标先翻转，$1-m_i\in[0,g]$，由 (6) 知
$$
 B a_i\le \frac{(1-m_i)(m_i+g-1)}B
 \le \frac{B-\sqrt{B^2-4(1-m_i)(m_i+g-1)}}2.
$$
故可用前文第 2 至 3 节在 $L$ 个位置上的联合律。需要时用同边际的独立 Bernoulli 刷新，把系数缩到 $B a_i$，最后翻回。只在这些位置上的自由或额外坐标间指定协方差为两系数乘积的负值，其余位置补零。前区内的普通固定坐标另行抽样。

**同一整数段的分数位置。** 对普通固定标签仍按 $r_i=\lfloor k_i\rfloor$ 分组，额外标签归入 $r_0$ 组。$r<r_0$ 时用前文第 5 节的规则。同一 $r_0$ 组只对 $L+1$ 至 $r_0$ 这 $s=r_0-L$ 个位置和分数位置实施修正，前 $L$ 位不参与。对应条件均值系数 $u_i$ 为 $\ell_i$ 或 $G(k_i)/k_i$，记 $f_i=k_i-r_0$，额外标签用 $f_0^*$。对占据分数位置的组员与占据这 $s$ 个位置中之一的组员，要求条件协方差
$$
 -u_i u_l \frac{\min(f_i,f_l)-f_i f_l}{2s}.                     \tag{7}
$$
由 (6)，额外标签有 $u_i(1+f_i/(2s))\le1$。普通标签用 $G(k_i)<3h,\ r_0\ge4h,\ s\ge2h$ 即得同一条件。前文第 5.2 节的删去事件证明只用到可参与的前位数至多为分母中 $2s$ 的一半，故将该段的 $r$ 换成 $s$ 即可。未参与的普通固定坐标按各自边际独立抽取。各分组与前区联合律按给定排列条件独立。

## 5. 检查所有异项矩

设各标签在每个位置的条件均值向量为 $v_i$。在有序不同位置上求和，放大矩由
$$
 \Big(\sum v_i\Big)\Big(\sum v_l\Big)-\langle v_i,v_l\rangle
$$
再加上条件协方差之和给出。普通坐标之间的检查同前文，$r_0$ 组的 (7) 在两个方向各有 $s$ 个位置，补入的总量不变。

* 额外与自由坐标。重叠项是 $m_iP_l$，协方差总和为 $K A a_i f_l$。因为 $Y_i-m_i=K_0Y_i+(K_0-K)R a_i$，得到 (4)。
* 额外与固定普通坐标。后者在 $k_l$ 固定，写 $Y_l=G(k_l)$。若分数位置同组，(7) 把同位置重叠中的 $f_0^* f_l$ 改成 $f_l$。修正后的重叠为
  $$
  \frac{Y_l}{k_l}\,[k_l\ell_i-Ra_i]
   =Y_l[Y_i/k_0-(1/k_l-1/k_0)R a_i].
  $$
  这就是在 $k_l$ 时按 $f(G)=0$ 固定的 (4)。
* 两个额外坐标。经 (7) 修正后的重叠是
  $$
   L m_i m_l+(k_0-L)\ell_i\ell_l
   =Y_iY_l/k_0+(K_0-K)R^2 a_i a_l .
  $$
  前区协方差之和为 $-K A^2 a_i a_l$。由 $K A^2=K R^2-jh(J^2-1)$，合并给出初始固定的矩。

所有可能取 1 的标签仍在前 $\lceil k_0\rceil$ 位，传递后保持这一支撑限制。于是 (3) 成立。

## 6. 统一标量验证

先把 (6) 化到三个点。若 $T\le t_0$，无额外坐标。否则令 $a_T=(\sigma-\beta)T/b$，
$$
 \ell_T=[(A_0+G_0)T+(A_0+R)a_T]/k_0,\qquad m_T=\ell_T-R a_T/L.
$$
因为 $a(t)=(\mu(t)-\alpha t)/b$ 在 $[t_0,T]$ 上非负且凸，图像在三角形 $(t_0,0),(T,0),(T,a_T)$ 内。$\ell,m$ 均为 $(t,a)$ 的线性函数，$(1-m)(m+g-1)-B^2 a$ 是凹函数。因此只需验证
$$
 G_0/k_0>1-g,\quad
 \ell_T\left(1+\frac1{2(k_0-1-L)}\right)<1,\quad
 m_T>1-g,\qquad(1-m_T)(m_T+g-1)>B^2a_T .                        \tag{8}
$$
这里 $\ell_T$ 为三点中最大的 $\ell$，在 $a=0$ 的两点有 $G_0/k_0\le m=\ell$。若 $\sigma\le\beta$，程序将 $a_T$ 取零做额外的充分检验。

[统一检验器](guard_signed_core.py)按 $e=L-2h\in\{0,-1\},\ x=1/\sqrt h,\ z=h/k_0,\ \delta=L-J\in[0,1]$ 作向外取整的二进制有理区间检验。以下给出完整的归一化对应，以便复核程序。用小写带横线的量表示有限尺度，
$$
 \bar L=x^2L,\quad \bar J=\bar L-\delta x^2,\quad K_0=1-zx^2,
 \qquad \bar A=x^3 A_0,\quad\bar G=x^2 G_0 ,
$$
$$
 \bar A^2=[\bar J^2(1-z)+(1-x^2)x^2]/K_0,\qquad
 \bar G=[\bar J(1-z)+1-x^2]/K_0,\qquad
 W=\bar A+x\bar G,\quad \bar d=x^3 d=x^3+K_0 W .
$$
由 $A_0+G_0=d\alpha$ 得
$$
 u_0=zW-x=x d\beta,\qquad
 \beta=x^2 u_0/\bar d,\qquad D=x d/n=\bar d u_0/\bar A,\qquad
 n/d^{2/3}=\frac{\bar A}{u_0\bar d^{2/3}}.
$$
在实际参数上 $u_0>0$。程序用 $\omega=u_0/(zW)\in[0,1]$，并与 $1-x/(zW)$ 的区间界求交。先对 $1/4\le z\le50/(100+e)$ 的全域证明 $(7u_0/2)^3\bar d^2>\bar A^3$。故 (1) 下 $z\le1/4$。其余检验只在 $0\le z\le1/4$ 进行，若整个区间 $z>3/16$ 且同样的严格不等式成立则可跳过。

程序的 theta、w、V 分别为 $\theta/x,w/x,T/x$，记为 $\Theta,\bar w,V$。其余变换为
$$
 \begin{aligned}
 \Theta&=(\bar G-xu_0)/(\bar d u),&
 \bar w&=\Theta/[1+\sqrt{(1-2x\Theta)(1-D\Theta)}],\\
 V&=2\bar w(1-x\bar w),&
 \xi&=\frac{a_T}{x^2z}
 =\frac{\omega W V}{\bar A}\left(\frac{\bar d^2 u\bar w^2}
       {\bar A(1-2D x\bar w^2)}-x\right)_+,\\
 C&=(1-g)/x^2=\frac{\delta(1+e x^2/\bar L)}{2(\bar L-x^2)},&
 B_2&=x^2B^2=\frac{(\bar L-1)\bar J^2+(1-x^2)\bar L x^2}
                        {\bar L^2(\bar L-x^2)} .
 \end{aligned}
$$
于是程序中的 post 为 $\ell_T=z[W V+z(x\bar A+\bar J)\xi]$，front 为 $m_T/z=W V+[z(x\bar A+\bar J)-\bar J/\bar L]\xi$。由 $x\le zW$，有 $(1-g)/z\le x W C$。用后者代替前者可保守地检验 (8)，无需在 $x=z=0$ 处相除。式 (2) 检验为 $(D+x^3 u_0/\bar A)V<1,\ 1-D\Theta>2x\Theta$。

检验记录含 14 个预算区间盒与 3,951 个其余区间盒。另有[独立检查](audit_signed_core.py)按未缩放公式验证 240 个二次式的 7,920 项、1,710 个有序位置求和及五个原表参数。抽查用来识别公式抄录或缩放问题，统一不等式依据区间覆盖。用正常 Python 运行，不要用 -O。

由 (3) 用锚点补齐再拆分高组，得到 $C(d,n)\le b/n$，反向来自原稿中的合法相邻层下界。证毕。
