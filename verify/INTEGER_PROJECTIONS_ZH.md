# 任意整数方向的二次检验

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**定理。** 设 $d,n\ge4$，$n E(d,n)\le b<1$，$\theta=(1-b)/(1-b/n)\le1/6$。采用[投影定理](PROJECTIONS_ZH.md)式 (1) 的阈值矩。对低标签上任意整数向量 $w$，有
$$
 \boxed{\quad w^{\mathsf T} V w\ \ge\ \phi(w^{\mathsf T}p),\quad
          \phi(y)=\{y\}(1-\{y\}).\quad} \tag{1}
$$
若只有一个高标签，(1) 适用于全部标签上的整数向量。特别地，全部 $d\ge1344$ 及所有 $n\ge4$ 都满足本定理的参数条件。这个结论排除了任意取值范围的整数线性组合所产生的相邻整数二次障碍。一般的非负二次多项式仍需另外处理。

## 1. 有效目标和

设 $t_i$ 为至多 $d$ 个低目标，补零至 $d$ 个。记
$$
 \eta=1-b,\quad u=1-b/n,\quad
 g(t)=u(\theta-t)/(1-2t),\quad h(t)=t g(t),\quad \mu(t)=t-h(t).
$$
有 $b\ge5/6,\ (d+1)\theta\le n,\ 0\le g(t)\le\theta,\ \eta/(1-2\theta)\le1/4$。
低标签之间协方差非正，正负部分分别应用 (1) 后用 $\phi(x-y)\le\phi(x)+\phi(y)$ 即可，以下只考虑非负整数 $w_i$。单锚点时把所有系数减去锚点系数，方差不变，均值改变整数。

记 $I=\{i:w_i>0\}$，
$$
 T=\sum_I t_i,\quad U=\sum w_i t_i,\quad W=\sum w_i^2 t_i,\quad H=\sum w_i h(t_i).
$$
所求均值为 $U-H$，方差为 $V_w=b(W-U^2/n)-H^2$。可设 $U>0,\ V_w<1/4$。定义
$$
 a=U^2/W,\quad r=W/U,\quad e=n-a,\quad D=d\theta-a.
$$
则 $r\ge1,\ a\le T\le d\theta,\ U=ra,\ W=r^2a$。用投影定理式 (4) 及 $g(a/d)=u D/[d(1-2a/d)]$ 得
$$
 H\le r a g(a/d),\qquad
 V_w\ge r^2 V_d(a/d),\qquad
 a g(a/d)\le\frac{aD}{4(a+D)}\le\frac{ae}{4n}. \tag{2}
$$
其中 $V_d(t)=bdt(1-dt/n)-d^2 h(t)^2$。令 $L=ae/n$，特别有 $V_d(a/d)\ge L(b-L/16)$。

## 2. 小的有效总数

若 $a\le8,\ a\le n/2$，
$$
 V_w\ge W[b(1-a/n)-a\theta^2]\ge7 W/36.
$$
所以 $U\le W<9/7$。记 $\Delta=U-T$，$H_T=\sum_I h(t_i)$，$V_T=bT(1-T/n)-H_T^2$。由于 $w_i$ 为整数，$W-T\ge3\Delta$，且 $0\le H-H_T\le\eta\Delta$。于是
$$
 V_w-V_T\ge [b(3-2U/n)-2\eta^2 U]\Delta\ge\Delta.
$$
末步可用 $n\ge4,\ U<9/7$ 直接代入。两个均值相差至多 $\Delta$。由投影定理对 $I$ 的结论和 $\phi$ 的 Lipschitz 界得证。

## 3. 靠近预算上端的情形

先说明在第 2 节以外，只要 $a\le8$ 或 $D\le2$，就必有 $e<1$。若 $a\le8,\ a>n/2$，则 $n<16$，$L\le n/4<4$。当 $e\ge1$ 时 $L\ge1/2$，(2) 给出 $V_d\ge(5/6-1/4)/2>1/4$。若 $a>8,\ D\le2$，则 $a g(a/d)\le1/2$，当 $a\le n/2$ 时 $bL-1/4>1/4$。当 $a>n/2$ 且 $e\ge1$ 时，$V_d\ge5e/12-\min(e,2)^2/16>1/4$。均矛盾。

现在设 $e<1$。由 $L\ge3e/4$ 和 (2)，$V_d\ge9e/16$，故 $r^2 e<4/9$。再次代入
$$
 V_d\ge e[b(1-e/n)-e/16]\ge77e/108,
 \quad r^2e<27/77,\quad H\le re/4<1/10. \tag{3}
$$
取 $k$ 为 $U/n$ 的最近整数。令 $E=n-T\in[\theta,e]$，并写
$$
 z_i=w_i-k\ (i\in I),\quad A=\sum_I |z_i|t_i,\quad
 B=k^2 E+\sum_I z_i^2 t_i,\quad \delta=kn-U=kE-\sum_I z_i t_i.
$$
因为 $U\ge a>n-1$，有 $k\ge1$。由整数性 $|\delta|\le B$。又 $|\delta|\le n/2$，故
$$
 B/2\le B-\delta^2/n=W-U^2/n=r^2 L<27/77 .
$$
特别地 $B<1$。如 $B\ge2/5$，则 $B-\delta^2/n\ge B-B^2/n\ge9/25>27/77$。因此 $A\le B<2/5$，$|\delta+H|<1/2$。

若 $\delta+H<0$，则
$$
 V_w-\phi(U-H)=bB+\delta+u\delta^2+(1+2\delta)H\ge0.
$$
事实上 $bB+\delta\ge (bk^2+k)E-\eta A>0$，且 $1+2\delta>0$。

若 $\delta+H\ge0,\ k\ge2$，由 $H_T\le\eta(d\theta-T)/(1-2\theta)\le E/4$ 得 $H\le k E/4+\theta A$。所以
$$
 \begin{aligned}
 V_w-\phi(U-H)
 &=bB-\delta+u\delta^2-(1-2\delta)H\\
 &\ge bB-\max(\delta,0)-H\\
 &\ge (b k^2-5k/4)E-(\eta+\theta)A\ge0 .
 \end{aligned}
$$
最后一步用 $bk^2-5k/4\ge5/6,\ \eta+\theta\le2E,\ A<2/5$。

若 $\delta+H\ge0,\ k=1$，则
$$
 0\le n-U+H\le E+H_T\le5E/4<1/2.
$$
这里 $U-T\ge H-H_T$。故 $\phi(U-H)\le\phi(T-H_T)$。第 2 节同样的比较给出
$$
 V_w-V_T\ge [b(3-(U+T)/n)-\eta(H+H_T)](U-T)\ge0,
$$
因为 $U\le n+B,\ T\le n,\ H,H_T<1/10$。再用子集定理即得。

## 4. 中间区域的取整余量

只剩 $a>8,\ D>2$。对 $A\ge a$ 且 $d\theta-A\ge3/2$，记 $P_A=d\mu(A/d)$、$k_A=\lfloor P_A+1/2\rfloor$。有 $k_A\ge7$ 且 $k_A+1\le d\theta\le db\theta/(1-\theta)$。应用投影定理式 (9) 及其后两个相邻平方项的加权平均，将该处 $3/4$ 换成 $(k_A-1)/k_A$，得到
$$
 V_d(A/d)\ \ge\ \frac14\min\left(1,\frac{k_A-1}{k_A}\frac{(1-A/d)^2}{1-2A/d}\right)
 \ \ge\ \frac14\left(1-\frac1{k_A}\right). \tag{4}
$$
于是 (2) 给出 $r^2<k_a/(k_a-1)$。写 $\epsilon=r-1$。当 $\epsilon=0$ 时回到子集，故可设
$$
 0<\epsilon<1/[2(k_a-1)]\le1/12,\qquad
 a\epsilon<\frac{k_a+1/2}{2b(k_a-1)}\le3/4.
$$

**利用正整数间隙。** 令 $c=1-1/\sqrt2,\ s=(1-c\epsilon)^{-2}$。正整数 $v$ 满足 $1/\sqrt v\ge1-c(v-1)$，这是凸函数过 1 和 2 的割线在外侧的下界。用概率权重 $w_i t_i/U$ 取平均，得到 $\sum_I\sqrt{w_i}t_i\ge U/\sqrt s$。Cauchy 不等式进一步给出
$$
 \sum_i w_i t_i^2/U\ \ge\ U/(sd).
$$
令 $A=U/s$。由于 $0.292<c<0.294$ 和 $\epsilon<1/12$，
$$
 \tfrac{29}{50}\epsilon<s-1\le\tfrac58\epsilon,\qquad
 r-s\ge\tfrac35(s-1),\qquad 1/s>19/20 .
$$
特别地 $0<A-a\le(21/50)a\epsilon<1/2$，所以 (4) 适用于 $A$。由 $g$ 的凹性和单调性，$0\le H\le U g(A/d)$。

对固定的 $U,W,j$，$V_w+(U-H-j)(U-H-j-1)$ 关于 $H$ 仿射。$H=0$ 时 $V_w\ge bU(1-U/n)$，且 $\theta\le U\le d\theta$，故已成立。只需在 $H=U g(A/d)$ 证明 (1)。此时均值为 $s P_A$，方差为
$$
 s^2 V_d(A/d)+b A s(r-s).
$$
取 $j=\lfloor sP_A\rfloor$，置 $z=1/s$，$P=P_A$，$L_0=3bA/5$。除以 $s^2$ 后只须证明
$$
 F(z)=V_d(A/d)+(P-jz)(P-(j+1)z)+L_0(1-z)\ge0 .
$$
在 $z=1$ 由子集定理成立。$j\ge1$，若该凸二次式的顶点不小于 1，已经足够。否则顶点
$$
 z_*=\frac{(2j+1)P+L_0}{2j(j+1)}
$$
在 $(0,1)$ 内。在该处把平方配齐，
$$
 F(z_*)=V_d(A/d)-z_*^2/4+\frac{(z_*/2+L_0)^2}{(2j+1)^2}+L_0(1-z_*).
$$
右端作为 $z_*$ 的表达式在非负半轴上递减。用 1 代入下界，并注意 $P\ge z j>(19/20)j$，故
$$
 \frac{1/2+L_0}{2j+1}\ \ge\
 \frac{1/2+(19/40)j}{2j+1}\ \ge\frac{19}{80}>\frac1{2\sqrt7}.
$$
再用 (4) 得 $F(z_*)>0$，完成证明。

## 5. 一个显式维数

若 $d\ge1344$ 且 $\theta>1/6$，则 $n>(d+1)/6$，$b<5n/(6n-1)$。取 $p_0=64$ 的合法分支，将根式分开上界得到
$$
 b\ge\frac{64-8-4096/d-64/n}{63}
 \ge\frac{56-4480/1344}{63}>\frac{5n}{6n-1}.
$$
矛盾。这一显式维数用于任意整数方向的二次不等式，不是联合计数律的维数门槛。
