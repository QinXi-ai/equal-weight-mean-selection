# 前五行对所有预算的解析证明

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

对整数 $1\le d\le5,\ n\ge4$，令 $b=n/(2n-1)$ 当 $d\le3$，令 $b=nL(d,n,1)$ 当 $d=4,5$。则
$$
                         C(d,n)=E(d,n)=b/n .
$$
以下不使用极值驻点、权重表或四标签的枚举。配合[预算 2 和 3 的证明](universal_base3_proof_ZH.md)以及 $n=1$ 的恒等情形，得到前五行的全部预算。相对[原始清单](baseline_plan1.json)的第 4 至 11 列，标量、第四行和第五行共可少用 24 份文件，含 8,997 条计数律、921,289 个压缩字节。

## 1. 四个二元变量的初等判据

**引理。** 设四个二元变量的一阶及两两乘积矩已经指定，含 $B_i^2=B_i$。若对每个 $w\in\{-1,0,1\}^4$ 及整数 $j$，
$$
                  \mathbb E[(w^\top B-j)(w^\top B-j-1)]\ge0,                  \tag{1}
$$
则存在实现这些矩的同一个二元联合律。少于四个变量时补零即可。

**证明。** 二元立方体上次数至多二的非负多项式，只需检查其非负锥的极射线。令 $s_i=1-2B_i,\ \epsilon=\prod_{i=1}^4s_i$，记
$$
               v=(\epsilon s_1,\epsilon s_2,\epsilon s_3,\epsilon s_4,\epsilon).
$$
这是四维立方体到 $\prod_{i=1}^5 v_i=1$ 的五维符号点的双射。五个分量恰为全部次数 3 和 4 的 Walsh 字符。由字符正交性，非负多项式的 16 个取值归一到和为 1 后，次数至多二等价于这些取值作为权重使 $\mathbb E v=0$。极点支撑至多六个，否则六条线性等式允许非零双向扰动。

逐坐标乘一个乘积为 1 的符号向量，把最大权重 $A$ 移到全正点。剩余点有两类。恰有两个负号 $i,j$ 的点记权重 $e_{ij}$，恰有一个正号 $i$ 的点记为 $u_i$。设两类总质量分别是 $E,U$。每一坐标出现负号的概率都为 $1/2$，从而
$$
 U=A+1/4,\qquad E=3/4-2A,\qquad
                      \sum_{j\ne i} e_{ij}=1/4-A+u_i .
$$

* 若 $A<1/4$，则 $U>2A$，至少三个 $u_i$ 为正。剩余至多两条正权边，不可能使五个坐标的度都为正。
* 若 $A>1/4$，则全部 $u_i>0$。支撑限制迫使无边，故 $A=3/8,\ u_i=1/8$。这组权重正比于 $(\sum_{i=1}^5v_i)^2-1$。
* 若 $A=1/4$，则每条边 $ij$ 的权重可以同时分配给全正点、该边、$u_i,u_j$，按边加总恰好恢复所给权重。极点只需一条边。对应的四点恰是其余三个坐标同号的全部点，权重正比于 $(\sum_{k\ne i,j}v_k)^2-1$。

还原翻号后，两种平方内都是奇数个带符号坐标的和。约掉共同因子 $\epsilon$，平方内成为奇整数常数加上 $2w^\top B$，平方减 1 即为 (1) 左边多项式的四倍。故所有非负二次式的拟定期望非负，由有限维凸分离得到联合律。此推导也可直接替代[低标签整数方向证明](INTEGER_ALL_LOW_ZH.md)第 5 节的 8,008 种六列枚举。

## 2. 单高标签时的直接计数律

按[低维证明](LOW_ROWS_ZH.md)第 1 节的顶点约化，目标为 $m=d+1$ 个非负数 $x_i$，$\sum x_i=n$。只需给出合法整数计数 $K$，总和为 $n$，满足
$$
 M=\mathbb E[(K-x)(K-x)^\top]\preceq bQ,\qquad Q=\operatorname{diag}x-xx^\top/n .
$$
零目标允许保留。标量、相邻层下界已给出反向不等式。记
$$
 e=1/n,\quad u=1-b/n,\quad \eta=1-b,\quad \kappa=u-2\eta .
$$
$d=4,5$ 时，$b$ 是
$$
             (2-e)b-1=\kappa=\frac{(db-2)^2}{2d(d-3)}                       \tag{2}
$$
的较小根，$1/(2-e)<b<1$。$d=5$ 时 $b>.507,\ \kappa>.014$，直接检验 (2) 在 $.507$ 的符号即可。

令
$$
 \bar\sigma=\min(1/5,1/n),\qquad T=\frac{\eta+\bar\sigma}{u+2\bar\sigma}.
$$
$d\le3$ 时 $T=1/2$，$d=4,5$ 时 $T<1/2$。因 $n>m/2$ 至少一个目标大于 $T$。若只有一个，它作为锚点，其余 $d$ 个目标记为 $0\le t_i\le T$，$a=\sum t_i$。

当 $a\le 2-e$，以概率 $t_i/(2-e)$ 只取标签 $i$，余下概率不取低标签，以锚点补足，低块有 $M=Q/(2-e)$。这已处理 $d\le3$。以下 $a>2-e,\ d=4,5$。沿用[低维证明](LOW_ROWS_ZH.md)第 3 节的单标签和双标签律，简记
$$
 \begin{gathered}
 U=a-2,\quad D_i=1-2t_i,\quad f_i=t_i/D_i,\quad z=\sum f_i,\\
 D=a+(2a-3)z,\quad H=(2-e)D-2ea,\quad
 g=(D+2a-4)/H,\quad h=1+eg,\quad \xi=2(U+e)/H=g-h/2 .
 \end{gathered}
$$
此时 $2a-3>0,\ H>0,\ \xi>0$。取
$$
 p_i=t_i[h/2-\xi(z+1)-\xi U/D_i],\qquad
 p_{ij}=\xi t_it_j(D_i^{-1}+D_j^{-1}).
$$
与原推导相同，总概率为 1，低块 $M=gQ$。由 $\partial_Dg=-4(a-2+e)/H^2<0$ 和 $z\ge da/(d-2a)$ 得
$$
 g\le
 \begin{cases}
 (a^2+4a-8)/[a((6-e)a-8)]&d=4,\\
 (a^2+2a-5)/[a((4-e)a-5)]&d=5 .
 \end{cases}
$$
分母在 $e\le1/4,\ a>2-e$ 为正。将右侧从 $b$ 中减去，通分后的二次式由 (2) 有零判别式和正首项，故 $g\le b$。

只需为较小预算重新验证 $p_i\ge0$。有 $p_i=t_i Q_i/H$，
$$
 Q_i=2-U-4e+(1-2e)z-2U(U+e)/D_i .
$$
若 $U\le0$ 显然成立，覆盖全部 $d=4$。若 $U>0$，则 $d=5$，置 $B=2U(U+e)$，有
$$
 Q_i=2-U-4e-B+(1-2e-2B)f_i+(1-2e)\sum_{j\ne i}f_j .
$$
$U\le1/2-e$ 时第一项至少 $1-2e$，其余项非负。否则置 $\varepsilon=1/2-U\in(0,e)$。当 $n\ge5$ 时首项严格大于 $1-5e\ge0$。当 $n=4$ 时 $b=.6,\ T=.48$，从而 $U\le.4$，首项至少 $.08$。又
$$
 1-2e-2B\ge-4(e-\varepsilon),\qquad
 \sum_{j\ne i}f_j\ge\frac{2(2-\varepsilon)}{\varepsilon},
$$
后式用 $\sum_{j\ne i}t_j\ge2-\varepsilon$ 和凸性。由 $\varepsilon(e-\varepsilon)\le e^2/4$，只须
$$
            f_i\le\frac{2(1-2e)(2-e)}{e^2}.
$$
$n\ge5$ 时右侧至少 54，而 $f_i\le T/(1-2T)=(\eta+\bar\sigma)/\kappa<49.5$。$n=4$ 时两侧分别不超过 12 和等于 28。至此单高标签情形得证。

## 3. 多高标签时最多四个低标签

以下原目标至少两个大于 $T$。当 $d=4,5$，对 $0\le\sigma\le\bar\sigma$ 取
$$
 \tau=\frac{\eta+\sigma}{u+2\sigma},\qquad
 g(t)=\frac{\eta-ut}{1-2t},\qquad
 g_i=\begin{cases}g(x_i)&x_i\le\tau,\\-\sigma&x_i>\tau.\end{cases}
$$
在 $\sigma=0$ 时 $\sum x_i g_i\ge0$。在 $\bar\sigma$ 时低标签数至多 $d-1$，每个贡献满足
$$
 x_i(g_i+\bar\sigma)
 \le\frac{(\sqrt{u+2\bar\sigma}-\sqrt\kappa)^2}{4}.
$$
这由直接求极值或配方得到。右侧乘 $d-1$ 后至多 $n\bar\sigma$，逐项理由如下。

* $d=4,\ n\ge5$ 时 $u+2/n\le1.3$，故至多 $.975$。$d=5,\ n\ge6$ 时 $u+2/n\le1.25<(1+\sqrt{.014})^2$，故小于 1。
* $d=n=5$ 时 $b>.577,\ \kappa>.038$，$u+2/n\le1.3<(1+\sqrt{.038})^2$。
* $d=n=4$ 时 $b>.578,\ u<.856,\ \kappa>.011$，有 $3(\sqrt{1.256}-\sqrt{.011})^2/4<.8$。$d=5,\ n=4$ 时 $b=.6$，得等号 $.8$。

故可取 $\sigma$ 使总和为零。$d\le3$ 时 $\kappa=0$，直接取 $\tau=1/2$，低点在端点也约定 $g(t)=\eta$，并用 $\sigma=\eta\sum_{\rm low} x_i/\sum_{\rm high}x_i$ 平衡，此时无需限制 $\sigma\le\bar\sigma$。

设低目标为 $t_1,\dots,t_k$，$k\le d-1\le4$。当 $d\le3$ 时采用第 2 节单标签律即可精确得到 $M=bQ$ 的低块。对 $d=4,5$，要求低标签计数 $B_i$ 取二元值，原始矩为
$$
 \mu_i=t_i(1-g(t_i)),\qquad
 U_{ij}=\frac\kappa2\left(\frac{t_i t_j}{1-2t_i}
                          +\frac{t_i t_j}{1-2t_j}\right)\quad(i\ne j).
$$
这恰给 $M=bQ$ 的低块。异项协方差为 $-t_i t_j(b/n+g(t_i)g(t_j))\le0$，因为 $-1/n\le-\bar\sigma\le g(t_i)\le\eta<b$。

**任意子集都通过相邻整数方差界。** 对子集记 $A=\sum t_i,\ H=\sum t_i g(t_i)$，目标均值 $P=A-H$，目标方差 $V=bA(1-A/n)-H^2$。有 $A\le2$，且由凹性补零到 $d$ 个坐标得
$$
                     -A/5\le H\le A g(A/d).
$$
若 $A\le5/6$，则 $0\le P\le1$，由所有 $U_{ij}\ge0$ 直接得到 $V\ge P(1-P)$。若 $A\ge5/6$，考虑
$$
 F_j(H)=V+(P-j)(P-j-1)
       =bA(1-A/n)+(A-j)(A-j-1)+(2j+1-2A)H.
$$
$j\le0$ 仍由原始矩非负得到。$j\ge1$ 时该式关于 $H$ 仿射。在下端 $H=-A/5$，
$$
 V\ge\frac47 A(1-A/4)-A^2/25>1/4\qquad(5/6\le A\le2),
$$
其中用 $b\ge n/(2n-1),\ n\ge4$ 和端点比较，故 $F_j\ge0$。只有系数 $2j+1-2A<0$ 时须检验上端，这只能是 $j=1$。由 (2) 得
$$
      \boxed{\quad F_1(A g(A/d))
                 =\frac{[2-(b+2/d)A]^2}{2(1-2A/d)}\ge0 .\quad}
$$
分母严格为正，因为 $A\le(d-1)T<d/2$。

记 $\phi(z)=\{z\}(1-\{z\})$。以上给出 $V\ge\phi(P)$。任意带正负号的子集差，其方差至少是两部分方差之和，因为异项协方差非正。另有 $\phi(x-y)\le\phi(x)+\phi(y)$，可将两个独立相邻整数舍入相减得到。因此所有 (1) 成立。由第 1 节得到二元联合律，总数自动不超过预算。

## 4. 把合并锚点恢复到所有高标签

记 $A$ 为高标签总目标，$R=n-\sum_{\rm low}B_i$。由水位平衡和低块等号，有
$$
 \mathbb ER=(1+\sigma)A,\quad \mathbb ER^2=bA+vA^2,\qquad
          v=u+2\sigma,\quad v\tau=1+\sigma-b .
$$
$d\le3$ 时也成立。若 $n\ge d+1$，有 $2bn\ge d+1,\ 4b(n-1)\ge n+d-1$，均可用 $b\ge n/(2n-1)$ 直接验证。因此使用[整行证明](ROWS_ZH.md)第 2 节的逐个拆分。其证明只用这两式、上述高组矩以及高目标大于 $\tau$，在 $\tau=1/2$ 时仍成立。

还剩 $(d,n)=(4,4),(5,5),(5,4)$。令 $\theta=\eta/u$。由 $tg(t)$ 在 $\theta$ 处的切线，
$$
 \sigma A\le\frac{u^2\theta}{\kappa}(A-A_0),\qquad A_0=n-k\theta .
$$
且 $\tau-\theta=\kappa\sigma/(uv)$，故
$$
 A_0\le A\left(1-\frac{v(\tau-\theta)}{u\theta}\right)
       \le A(2-\tau/\theta)\le A\theta/\tau .
$$
给每个高标签实容量 $x_i/\tau\ge1$。总容量 $W=A/\tau\ge n/\theta-k$。前两格分别有 $W\ge5.1,6.4$，由 $b>.578,.577$ 检验。第三格若 $k\le3$，有 $W\ge5.5$。三者均满足[实容量超几何判据](SHARP_CAPACITY_ZH.md)的 $4(J-2)W(W-J-1)\ge J(J-3)^2$，对每个 $3\le J\le n$ 成立。$J=0,1,2$ 自动成立。故可在每个 $J=R$ 条件下按此判据分配高标签。记 $p_i=x_i/A$，条件均值为 $Rp$，平均条件协方差为
$$
 \left(\mathbb ER-\frac{\mathbb E[R(R-1)]}{W-1}\right)
           (\operatorname{diag}p-pp^\top)
        =bA(\operatorname{diag}p-pp^\top).
$$
这正好恢复从合并锚拆成各高标签所缺的误差矩。

最后 $(d,n,k)=(5,4,4)$ 只有两个高标签。令较小的比例为 $p\le1/2$。此时 $A\ge4-4(.48)=2.08$。需要给出条件均值为 $pR$、平均条件方差为 $bAp(1-p)$ 的整数拆分。两端点 $0,R$ 的平均方差足够大，验证相邻舍入的平均方差不超过目标即可。

* $p\le1/4$ 时由 $pR\le1,\ pA\ge\tau$ 得 $\mathbb E\phi(pR)=p\mathbb ER-p^2\mathbb ER^2\le bAp(1-p)$。
* $p\ge.28$ 时 $bAp(1-p)\ge.6(2.08)(.28)(.72)>1/4$。
* $1/4\le p\le.28$ 时，在 $R=0,1,2,3,4$ 逐段代入均得 $\phi(pR)\le1/4-(R-2)^2/30$。又
$$
 \mathbb E(R-2)^2=.85(A-2)^2+.6+2\sigma A(A-2)\ge.6 .
$$
故 $\mathbb E\phi(pR)\le.23<.234\le bAp(1-p)$。

在两个舍入方法间取固定混合概率即可。合并回全矩阵得到所需上界，证明完成。

## 5. 算术复核

[独立核验程序](finite_branch_review_low.py)直接展开上述平方和 Jensen 分式，检查 16 个符号点上的射线公式以及各有理端点。加上可选的清单参数，只另读[历史记录](shm_baseline_full1.jsonl)，不打开权重文件。见运行记录。

~~~text
python -B finite_branch_review_low.py
python -B finite_branch_review_low.py --inventory
~~~
