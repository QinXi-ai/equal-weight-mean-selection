# 按标签拆成临时二元计数

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

[固定总数定理](FIXED_SIZE_ZH.md)给出一个全参数的充分条件。该条件在没有高质量标签的整片区域内有效，也能处理某些有多个高质量标签的目标。以下 $d,n\ge4$，$b\ge nE(d,n),\ b<1$。令
$$
 \beta=b/n,\quad\alpha=1+\beta,\quad\gamma=\alpha-b,\quad
 T=\gamma/\alpha,\qquad
 a(t)=\frac{t(\gamma-\alpha t)}{1-2t},\qquad p(t)=\alpha t-a(t).
$$
有 $\theta=(1-b)/(1-\beta)<T<1/2$。对 $0\le t\le T$，$0\le p(t)\le\gamma$，$a(t)\ge0$，$a(t)(b-a(t))=p(t)(\gamma-p(t))$，且 $a(t)<b/2$。这些结论用 $b>\gamma$ 及 $p(t)=bt+(2b-\alpha)t^2/(1-2t)$ 直接得到。

**判据。** 对每个目标计数 $x_i\ge0$，令 $\delta_i=x_i-T\lfloor x_i/T\rfloor$。若
$$
 \sum_i a(\delta_i)\le b , \tag{1}
$$
则存在总数为 $n$ 的非负整数计数律精确满足 $M=bQ(x)$。这里不要求不同标签使用同一种质量。

**证明。** 把每个 $x_i$ 拆为若干 $T$ 和一个余量，所有临时标签质量 $t_j$ 都在 $[0,T]$。由 $a(T)=0$，此时 $\sum_j a(t_j)\le b$。把每一份再拆成足够多份等量的小份额，总和会趋于 $\gamma n>b$，因为 $a'(0)=\gamma$ 和 $b<1$。取有限次拆分使总和已经超过 $b$。在这两个分配之间补零至相同长度，并逐组线性插值。全部临时质量仍在 $[0,T]$，由连续性有一个分配恰好满足 $\sum a(t_j)=b$。于是 $\sum p(t_j)=n$。

应用固定总数定理，$k=n,\ A=b,\ \lambda=1/\alpha$。其边界条件成立。事实上 $\gamma<n/(2n-1)\le4/7$，$r\ge n+1$，且
$$
 1-2q+w=1-\gamma(1+f)+\lambda\gamma^2 f(1+f)/2
 \ge1-2\gamma+\lambda\gamma^2\ge5/49 .
$$
第一步用 $\lambda\gamma<4/7$ 得关于 $f$ 递减，第二步用 $\lambda\ge3/4$。所得临时二元向量的原始二阶矩为
$$
 U=b\operatorname{diag}t+\frac{pp^\mathsf T-aa^\mathsf T}{\alpha}.
$$
相异标签项由定理，主对角由 $a_i(b-a_i)=p_i(\gamma-p_i)$ 和 $p_i+a_i=\alpha t_i$。展开即为 $M=bQ(t)$。最后按原始标签合并计数。合并映射将 $\operatorname{diag}t$ 送到 $\operatorname{diag}x$，且每组质量和为原 $x_i$，故矩阵等号保留。

**连续区域。** 若所有 $x_i\le T$，则 (1) 自动成立。令标签数 $m=d+1$，有 $\theta\le n/m\le T$。用 $a$ 的凹性，
$$
 \sum_i a(x_i)\le m a(n/m)\le b .
$$
后一式等价于 $(\gamma-\alpha t)/(1-2t)\le\beta$ 在 $t=n/m$ 成立，即 $t\ge\theta$。因 $a(0)=a(T)=0$，端点取余不影响此结论。

**一维充分条件。** 不限制单个目标时，只需对所有满足 $0\le n-jT\le mT$ 的非负整数 $j$ 检验
$$
 m\,a((n-jT)/m)\le b.
$$
事实上令 $j=\sum_i\lfloor x_i/T\rfloor$，再用凹性即可。此条件可能不成立。对 $b=(m-n)/(m-1)$，$\theta=n/m$，方程 $a(t)=a(\theta)$ 的两个根为 $\theta$ 与 $\beta/\alpha$。因而只要 $\theta-T/m\le\beta/\alpha$，就能对整个目标单纯形使用本判据。

**范围说明。** (1) 是这种拆分的充分条件。由于 $a$ 在 $[0,T]$ 上凹，固定一组的总质量时，$\sum a$ 在至多一个分量不是端点的分配上取最小值，恰为 $a(\delta_i)$。所以在该判据不成立时，单靠这些非负 $a_i$ 的临时二元标签无法得到所需拆分。其他联合律仍可能可行。
