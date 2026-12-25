# 水位充分起点再降一段

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

对所有 $n\ge4$，记 $m=d+1$。沿用[高维水位证明](universal_high_water_ZH.md)的全部符号，有
$$
 \boxed{\quad m\ge m_1=\frac{n^{3/2}}2+\frac{3n}2+2\sqrt n+2
    -\frac{5n-\sqrt n}{n^{3/2}+5\sqrt n+20}
 \quad\Longrightarrow\quad C(d,n)=E(d,n)=\frac{m-n}{dn}.\quad}
$$
修正项严格介于 0 与 1 之间。令 $u=\sqrt n\ge2$，分母减分子为 $u(u-2)(u-3)+20>0$。在 $4\le n\le2000$ 的 1,997 个预算中，398 个预算的充分起点降低一个整数维数。最早的例子为 $n=6,7,10,11$，新起点分别为 $d=22,26,38,42$。这些是充分条件的改善，实际正单纯形起点可能更早。

只需重新验证[原证明](universal_high_water_ZH.md)第 1 至 3 节在实端点 $m_1$ 的两个条件。设 $x=1/\sqrt n$，置
$$
 N=1+5x^2+20x^3,\qquad
 D=N(1+3x+4x^2+4x^3)-(10-2x)x^4=2x^3 N m_1.
$$
首先 $D-7xN=N(1-2x)^2+x^3(4-10x+22x^2+80x^3)>0$，故仍有 $\theta<2/7$，相同的拆分与固定总数判据适用。其次令
$$
 L=D-2xN,\quad M=D-4xN,\quad P=D-2x^3N,\quad
 K=L-x^2P,\quad U=L+K,\quad v=(1-x^2)^2N^2 .
$$
由 $m_1>7n/2$ 得 $L,M,P,K>0$，其中 $K/P=b-1/n$。将原文第 3 节的 $D_0$ 换为 $D/N$ 并清去分母，得到
$$
 PL^3MK\,\Delta =
 4L^2K(PLM-vD)-Px^2U^2[PLD+4v(M+D)]=F(x).
$$
$F$ 的次数为 42。将 $x=y/[2(1+y)]$ 代入，乘 $[2(1+y)]^{42}$，所得多项式的 $y^6$ 至 $y^{42}$ 共 37 项系数全正，最小为 $2680059592704$，其余项为零。最高次系数 $38258512323674112>0$ 也给出 $F(1/2)>0$。故对 $0<x\le1/2$ 都有 $\Delta>0$。原文关于固定 $n$ 增大 $m$ 的单调性不变，证毕。

[直接整系数展开程序](finite_branch_review_water.py)和运行记录只用标准库及[已有稀疏多项式类](finite_branch_review_audit.py)，无需权重表。在本目录执行

~~~text
python -B finite_branch_review_water.py
~~~
