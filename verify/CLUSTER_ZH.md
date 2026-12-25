# 任意质量的正单纯形区间

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**工作定理。** 设 $n\ge2$ 为整数，标签上限 $m=d+1$。若
$$
m\ \ge\ n^{3/2}+10n ,
$$
则对全部实目标质量和欧氏几何，
$$
 C(d,n)=\frac{m-n}{n(m-1)}.
$$

下文证明更强的参数判据。证明是解析的，不调用有限预算的线性规划，也不使用实容量引理。结合相邻层下界，这把一般正单纯形最终起点的量级确定为 $\Theta(n^{3/2})$。此处的充分条件还没有确定尖锐的首项常数。对中小预算应优先使用另外的精确证书。

## 1. 三个端点只需考虑两种

采用 [连续阈值构造](THRESHOLD_LIFT_ZH.md) 的第 1 至 3 节，令
$$
 b=\frac{m-n}{m-1},\qquad \theta=\frac nm,\qquad
 \eta=1-b=\frac{n-1}{m-1},\qquad c=\theta\eta,\qquad
 \kappa=2b-1-b/n.
$$
假设 $m>2n$。对低标签曲线取两条端点切线，三个虚拟端点的 $(t,z)$ 是
$$
 (0,0),\qquad (\tau,\kappa\tau),\quad \tau=\frac{n}{2(m-n)},\qquad
 (\theta,\eta).
$$
最后一个端点可视作权重为零的高标签。

**去掉零端点。** 若一个低标签 $i$ 在第一条切线上，即 $z_i=\kappa t_i$，则 $\mu_i=b t_i$。把此坐标的计数逐份、独立地按高标签权重 $w$ 分配到高标签，原坐标置零。相应的线性映射 $R$ 将 $e_i$ 变为 $w$ 并保持其他坐标。实际新均值为 $R\mu$，原始二阶矩为
$$
 RUR^{\mathsf T}+\mu_i(\operatorname{diag}w-ww^{\mathsf T}).
$$
因为 $R(e_i-w)=0$ 且 $\mu_i=b t_i$，这恰好等于在同一个 $w$ 下把 $(t_i,z_i)$ 换为 $(0,0)$ 所需的矩。对多个标签依次操作即可。故只需处理所有低标签都是中间点的情形。此步在真实的 $w$ 上使用，不要求它和 Bernstein 取系数交换。

记中间点数为 $k$，剩余 $H=m-k\ge1$ 个高标签的权重为 $w_i$。令
$$
 p=\frac{\tau}{\theta}=\frac{m}{2(m-n)},\qquad
 q_0=1-p=\frac{\kappa\tau}{\eta},\qquad
 r=(p-1/2)^2=\frac{n^2}{4(m-n)^2}.
$$
在连续阈值构造式 (1) 中，$X=k\theta q_0,\ Y=k\eta p,\ d_i=cpq_0$ 对每个中间点成立。记 $(x)_2=x(x-1)$。代入后，对高标签需要的矩恰为
$$
\begin{aligned}
 \mathbb E K_i&=\theta\left(1+\frac{m-2}{2(m-1)}kw_i\right),\\
 \mathbb E(K_i)_2&=c(1/4-r)(k)_2w_i^2,\\
 \mathbb E K_iK_j&=c[1+k(w_i+w_j)/2+(1/4-r)(k)_2 w_iw_j]\quad(i\ne j).
\end{aligned}\tag{1}
$$

一旦高计数实现 (1)，且 $0\le J=n-\sum_i K_i\le k$，就在 $k$ 个中间标签中均匀选取 $J$ 个互异标签。所有其余矩由对称性、低计数二元性和 $U\mathbf1=n\mu$ 唯一确定。具体地，高行的剩余行和确定其与每个中间标签的交叉矩，总均值固定中间均值，中间行的剩余行和固定两个不同中间标签的交叉矩。$k=0,1$ 时跳过不存在的坐标对。

## 2. 把中间标签分给各高标签

让每个中间标签独立按 $w$ 选择一个高标签，得到组大小 $s_i=1+a_i$，其中 $a_i$ 为分配到高标签 $i$ 的中间标签数。于是 $\sum_i s_i=m$。条件于这些组大小，只要有计数律满足 $0\le J\le k$ 和
$$
\begin{aligned}
 \mathbb E K_i&=\theta\left(1+\frac{m-2}{2(m-1)}(s_i-1)\right),\\
 \mathbb E(K_i)_2&=c(1/4-r)(s_i-1)(s_i-2),\\
 \mathbb E K_iK_j&=c\left[\frac{(s_i+1)(s_j+1)}4-r(s_i-1)(s_j-1)\right],
\end{aligned}\tag{2}
$$
则取分组平均，由多项分布的前两阶乘矩立刻得到 (1)。分组仅用于产生高计数，最终中间标签在所有组之间统一置换。

## 3. 先固定跨组矩

在 $m$ 个位置上均匀抽取 $n$ 个位置，组内选中数记为 $V_i$。对抽中的 $n$ 个位置独立于抽样地放置一列随机符号。偶数 $n$ 时在正负各半的排列中均匀抽取，奇数 $n$ 时先在 $n+1$ 个位置上如此操作再去掉一个。各符号均值为零，两个不同符号的乘积期望为 $-1/Q$，其中 $Q=n-1$ 对偶数，$Q=n$ 对奇数。记第 $i$ 组被选位置的符号和为 $S_i$。

引入参数
$$
 t=\frac{n-2}{m-2},\quad u=1-t,\quad W=\frac{(m-n)_2}{(m-2)_2},\quad
 \gamma=\frac{n-2}{m-n},\quad \lambda=\frac{1+\gamma}2=\frac1{2u},
$$
$$
 \xi=\frac{n-2}{4(m-3)(m-n)},\qquad
 D=\sqrt{Q(r-\xi)/W},\quad
 B=m\xi+(r-\xi)(3-u/W).
$$
由于 $n^2(m-3)\ge(n-2)(m-n)$，$D$ 为实数。并且 $u/W=(m-3)/(m-n-1)\le2$，所以 $B\ge0$。本证明的参数判据为
$$
 \boxed{\quad 2D+7\gamma+4B/u\le1.\quad}\tag{3}
$$
在给定所有选中位置和符号后，组间独立，并规定每组高计数的条件均值为
$$
 F_i=\frac{V_i}{s_i}[1+\lambda(s_i-V_i)]
           +D\frac{s_i-V_i}{s_i}S_i.\tag{4}
$$
由 (3) 知 $0\le\lambda-D\le\lambda+D\le1$。故 $0\le F_i\le V_i$，且 $V_i=s_i$ 时 $F_i=1$。后面始终取 $0\le K_i\le V_i$，满组时固定 $K_i=1$。这样 $0\le V_i-K_i\le s_i-1$，自动保证 $J$ 的范围。

由 $\mathbb EV_i=\theta s_i$ 和 $\mathbb E V_i(s_i-V_i)=\theta b s_i(s_i-1)$，得到 (2) 的均值。对两个不同组，条件于两组各一个指定位置入样，其余 $n-2$ 个位置在 $m-2$ 个中均匀抽取。令 $X_i=s_i-V_i$。于是
$$
 \mathbb E X_i=u(s_i-1),\qquad
 \mathbb E X_iX_j=W(s_i-1)(s_j-1).
$$
对指定位置对求和，利用 $\lambda u=1/2$ 和 $\lambda^2(u^2-W)=\xi$ 得
$$
\begin{aligned}
 \mathbb E F_i F_j/c
 &=\mathbb E[(1+\lambda X_i)(1+\lambda X_j)-D^2 X_i X_j/Q
       \mid\text{两指定位置入样}]\\
 &= (s_i+1)(s_j+1)/4-r(s_i-1)(s_j-1).
\end{aligned}
$$
故跨组矩完全正确。

## 4. 组内阶乘矩的下端

固定一组，简写 $s,V,F$。目标是 $T_s=c(1/4-r)(s-1)(s-2)$。$s=1$ 直接取 $K=V$。下设 $s\ge2$。

给定 $V=v$ 和符号，均值为 $F$ 的相邻整数舍入使阶乘矩最小。这是因为 $(k)_2$ 在整数上的线性插值凸。为给其期望找上界，考虑一组辅助的 Bernoulli 变量，每个入样位置的成功概率为
$$
 P_\ell=y+D z\,\varepsilon_\ell,\qquad
 z=\frac{s-v}{s},\qquad y=\frac1s+\lambda z .
$$
概率都在 $[0,1]$，其和是 $F$。先设这些变量条件独立，平均阶乘矩为
$$
 I_s=\mathbb E\left[(V)_2(y^2-D^2 z^2/Q)\right].
$$
条件于本组两个指定位置入样，$X=s-V$ 满足 $\mathbb E X=(s-2)u$、$\mathbb E(X)_2=(s-2)(s-3)W$。代入即得
$$
 I_s-T_s=c(s-1)\left[\frac12+\frac{s-2}{s}B\right].\tag{5}
$$
可按以下两步展开核对。先有
$$
 I_s=\frac{c(s-1)}s\big[1+2\lambda(s-2)u+
 (\lambda^2-D^2/Q)(s-2)((s-3)W+u)\big].
$$
再利用 $\lambda^2 W=1/4-\xi,\ D^2 W/Q=r-\xi$ 以及 $\lambda^2(u-u^2)=(m-3)\xi$，即得 (5)。

**配对压低阶乘矩。** 在 $v$ 个位置中按与符号无关的顺序配出 $\lfloor v/2\rfloor$ 对。每对用同一个均匀数从相反方向决定成功，故联合成功率为 $(P_i+P_j-1)_+$。对与对之间、以及可能剩下的单个位置，条件独立。平均每个有向配对的联合成功率下降量记为 $R_v$。因为正正和负负的概率均为 $(1-1/Q)/4$，且 $Dz\le1/2$，
$$
\begin{aligned}
 R_v &\ge y^2-D^2 z^2/Q-(2y-1)_+-(1-1/Q)Dz/2\\
 &\ge \min(y,1-y)^2-Dz/2\\
 &\ge \frac{4-v}{4s}+A\frac{s-v}{s},\qquad
 A=\frac{1-2\gamma-2D}4.
\end{aligned}\tag{6}
$$
末步用 $v\ge2$ 和 $|2y-1|\le(v-2)/s+\gamma z$，再舍去平方的非负项。

仍在本组指定两位置入样的条件下取期望，记为 $\mathbb E_2$。令 $h_v=2\lfloor v/2\rfloor/(v)_2$，则 $h_v$ 单调不增，$h_v\ge1/s$，$1-h_v\le2h_v(v-2)$。由 (6)，
$$
 s h_v R_v\ge \frac12+h_v[A(s-v)-5(v-2)/4].
$$
右边中方括号关于 $v$ 单调不增，故它与 $h_v$ 的协方差非负。因为 $\mathbb E_2(V-2)=(s-2)t$，得到
$$
 s\,\mathbb E_2(h_V R_V)
 \ge\frac12+(s-2)\mathbb E_2 h_V\,[Au-5t/4]
 \ge\frac12+\frac{s-2}{s}B.
$$
最后一步恰用 (3) 与 $t/u=\gamma$。还原无条件期望，平均下降量为 $c\,s(s-1)\mathbb E_2(h_VR_V)$，足以抵消 (5)。相邻舍入的期望阶乘矩遂不超过 $T_s$。辅助配对只用来上界最小值，满组时实际的相邻舍入必为 1。

## 5. 组内上端与实际计数律

非满组在 $0,V$ 两端取值并保持条件均值 $F$，满组仍固定为 1。如此平均阶乘矩为
$$
 \mathbb E[(V-1)F]-(s-1)\mathbb P(V=s)
 = c s(s-1)/2-(s-1)\mathbb P(V=s).
$$
这里第一项同样通过指定两个位置入样得到。满组概率至多 $c$，因而上端至少为 $c(s-1)(s-2)/2\ge T_s$。在上下端两种条件律之间以固定权重混合，得到准确的 $T_s$，条件均值不变。各组独立使用各自的混合，故第 3 节的交叉矩保持不变。这就构造了 (2)。

## 6. 显式常数与检查

记 $z=n/(m-n)$。当 $m>2n$ 时，
$$
 u\ge1/(1+z),\quad W\ge1/(1+z)^2,\quad \gamma\le z,\quad
 m\xi\le z/4,\quad B\le z/4+z^2/2,\quad
 2D\le z(1+z)\sqrt n .
$$
因此只需
$$
 (\sqrt n+8)z+(\sqrt n+3)z^2+2z^3\le1.
$$
若 $m\ge n^{3/2}+10n$，则 $z\le1/(\sqrt n+9)$，直接代入即得。由第 1 节的恢复和连续阈值构造，真实目标上存在 $M=bQ$ 的计数律。均匀正单纯形给出同值下界，证毕。

[cluster.py](cluster.py) 用标准库按精确有理数独立检查抽样矩、分组平均、式 (5) 和配对下界。它也能以整数平方比较计算上面更紧的充分阈值。解析证明不依赖有限测试的覆盖。
