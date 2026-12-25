# 稀疏二元计数的精确二阶矩

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

以下引理用于处理正单纯形起点附近的临界目标。参数 $n$ 趋于无穷。常数可以依赖固定的上、下界和下述 $\delta$，与最小正概率无关。所有小量按所考虑的参数序列一致理解。

## 1. 引理

有 $k=O(n^{3/2})$ 个二元变量，拟定的均值 $p_i>0$ 和不同坐标的原始乘积矩 $U_{ij}=U_{ji}$。记
$$
 P=\sum p_i,\quad c_i=p_i+\sum_{j\ne i}U_{ij}-p_iP,\quad
 V=\sum c_i,\qquad a_i^*=\frac{c_i}{p_i}-\frac VP .
$$
若矩可实现，则 $c_i$ 是该坐标与总计数的协方差，$V$ 是总方差。令 $\phi(x)=\{x\}(1-\{x\})$。设有常数 $\delta>0$，参数 $0\le D=O(1)$，及非负数 $b_i$，满足
$$
\begin{aligned}
 &\max p_i=O(n^{-1/2}),\quad \delta n\le P\le(1-\delta)n,\quad 0\le V=O(1),\\
 &\max |a_i^*|=O(1),\qquad
 \sum_i (a_i^*)^2=O(\sqrt n),\qquad
 \sum_i p_i(a_i^*)^2\le (1-\delta)D,\\
 &V\ge\phi(P)+(1-o(1))D,\qquad V\ge\tfrac14+(1-o(1))D-o(1), \tag{1}\\
 &\sum_i b_i^2=O(\sqrt n),\qquad
 \left|\frac{U_{ij}}{p_ip_j}-1+\frac1P\right|
 \le \frac{o(1)+O(b_i+b_j)}n\quad(i\ne j).
\end{aligned}
$$
则充分大的 $n$ 上存在总数不超过 $n$ 的二元计数律，精确实现这些矩。零概率坐标在应用中先去掉。

以下先给出一个固定大小抽样的事实。再用可变总数拟合 $p_i,c_i$，最后在一个固定总数层上消去全部剩余误差。

## 2. 一个留有备用标签的固定大小抽样

令 $r$ 为 $P$ 的最近整数，$f=P-r\in[-1/2,1/2]$，平局任选。对正权重 $w_i$ 满足 $\sum w_i=r,\ w_i=p_i(1+O(1/n))$，独立地以概率 $2w_i$ 选中各标签，再条件于恰有 $2r$ 个入选。所得集合记为 $T$。标签够用，因为 $\max p_i=o(1)$。将 $T$ 均匀分成两半 $B,C$，各有 $r$ 个标签。记 $p_i^0=\mathbb P(i\in B)=\mathbb P(i\in C)$。则
$$
 p_i^0=w_i[1+O(1/n)],\qquad
 \frac{\mathbb P(i,j\in B)}{p_i^0p_j^0}=1-\frac1r+O(n^{-3/2}).
 \tag{2}
$$
任意至多四个不同标签同在 $T$ 的概率均与相应 $w_i$ 的乘积可比。

**推导。** 对参数 $q_i=2w_i$ 的独立 Bernoulli 变量 $I_i$，记 $W=\sum q_i(1-q_i)=2r+O(\sqrt n)$。将至多四个变量去掉后，其余变量之和在距其均值 $O(1)$ 的任一整数处的概率为 $(2\pi W)^{-1/2}(1+O(1/n))$。对保留的全体变量，条件于和为 $2r$，有
$$
 \operatorname{Cov}(I_i,I_j\mid\sum I=2r)
 =-\frac{q_i(1-q_i)q_j(1-q_j)}W+O(q_iq_j/n^2)\quad(i\ne j).
$$

为说明误差对小 $q_i$ 一致，记 $\Phi$ 为中心化独立和的特征函数。因 $|1-q_i+q_i e^{it}|^2=1-4q_i(1-q_i)\sin^2(t/2)$，在 $[-\pi,\pi]$ 有 $|\Phi(t)|\le e^{-c n t^2}$。在固定小邻域内对每个因子取对数，得到
$$
 |\Im\Phi(t)|\le C n |t|^3 e^{-c n t^2},\qquad
 |\Re\Phi(t)-e^{-Wt^2/2}|\le C(n t^4+n^2t^6)e^{-c n t^2}.
$$
这沿用[平滑加权笔记第 3 节](SMOOTH_TILT_ZH.md)的有界变量展开，也适用于去掉有限个变量。对距均值 $O(1)$ 的整数，反演积分中多一个 $e^{i\gamma t}$ 因子，$|\gamma|=O(1)$，实部改变的积分为 $O(n^{-3/2})$。这就得到局部概率估计。在和为均值的积分中插入 $I_i-q_i$ 对应的因子
$$
 \frac{q_i(1-q_i)(e^{it}-1)}{1-q_i+q_i e^{it}} .
$$
实部为 $O(q_i t^2)$，虚部为 $q_i(1-q_i)t+O(q_i |t|^3)$，在整个积分区间分母模长有统一正下界。一个因子给出条件均值偏移 $O(q_i/n)$。两个不同因子的乘积实部为 $-q_i(1-q_i)q_j(1-q_j)t^2+O(q_iq_j t^4)$，虚部为 $O(q_iq_j|t|^3)$，积分后再减去两个均值偏移的乘积给出所述协方差。由条件概率公式得 $\mathbb P(i\in T)=q_i(1+O(1/n))$ 及四点概率估计。对 $T$ 均匀分半后，两点的相对联合概率再乘 $1-1/(2r-1)$，即得 (2)。

**少数标签条件化的耦合。** 指定至多两个不同标签各自属于 $B$ 或 $C$。可以耦合原抽样和此条件抽样，使 $B$ 的改变位置数至多为绝对常数。对每个非指定标签 $l$，其改变概率至多 $C w_l/n$。

先使 $T$ 包含指定标签。固定大小的 $T$ 律在每个集合上的概率正比于选中标签赔率 $q_l/(1-q_l)$ 的乘积。同一标签集上，大小相邻的这两种乘积权重律存在包含耦合。事实上，首标签的入选概率随大小不减，因为其余赔率的初等对称和对阶数为对数凹序列。这一点也可从 $(1)$ 开始逐个卷积两项正序列 $(1,q_l/(1-q_l))$ 得到，卷积后相邻项的对数凹差展开为三个非负项。让首标签用同一均匀数决定是否入选。两边状态相同则递推，状态不同时其余大小相同，直接共用余下抽样。

逐个强制某标签入选。若它尚未入选，按上述耦合从其余位置删去恰好一个，已强制的标签不动。对非指定标签 $l$，被删去的概率至多相邻两个大小下的边缘概率差。二者均为 $q_l[1+O(1/n)]$，因为去掉至多两个标签后预算仍离均值 $O(1)$。故差为 $O(w_l/n)$。给 $T$ 作均匀分半时可先继承原分配，把被换出的标签的颜色给新标签。随后对每个指定颜色不符者，均匀选择一个尚未指定的异色位置交换。由置换对称性得到指定后的均匀分配。非指定标签 $l$ 在 $T$ 内的概率为 $O(w_l)$，交换时另一颜色至少有 $r-2$ 个可选位置，故此步也满足所述概率界。

## 3. 让总计数随样本改变

引入参数向量 $w,a$，限制在下述非空紧凸集内，其中 $M$ 为待定的充分大固定常数，记 $\|x\|_p^2=\sum p_i x_i^2$。
$$
 \begin{aligned}
 &\sum w_i=r,\quad |w_i-rp_i/P|\le M p_i/n,\\
 &\sum p_i a_i=0,\quad \max_i|a_i-a_i^*|\le M/n,\qquad
 \|a-a^*\|_p\le M\sqrt{D/n}.
 \end{aligned}\tag{3}
$$
为避免常数依赖循环，以下先给出对任意固定 $M$ 均可使用的估计。充分大 $n$ 的下限允许依赖 $M$。特别地 $\|a\|_p^2\le(1-\delta/2)D$，$\sum a_i^2=O(\sqrt n)$，$\max_i|a_i|=O(1)$，其中常数可独立于 $M$。

用第 2 节的 $B,C$，置
$$
 \alpha_i=a_i/(1-w_i),\qquad
 A=\sum_i\alpha_i(\mathbf1_{\{i\in B\}}-p_i^0).
$$
则 $\mathbb E A=0$，由 (2)
$$
 \operatorname{Var} A\le(1+O(n^{-1/2}))\|a\|_p^2
                     \le (1-\delta/3)D .
 \tag{4}
$$
为核对第一步，对角之和至多 $(1+O(n^{-1/2}))\|a\|_p^2$。非对角主项为 $-[(\sum p_i^0\alpha_i)^2-\sum(p_i^0\alpha_i)^2]/r$，正部至多 $O(n^{-3/2})\|a\|_p^2$。误差至多 $C n^{-3/2}(\sum p_i^0|\alpha_i|)^2=O(n^{-1/2})\|a\|_p^2$。又在每个样本上 $|A|=O(n^{3/4})$，由 $\sum a_i^2=O(\sqrt n)$ 和 Cauchy 不等式得到。

记 $\mathbb E_{B_i}$ 为给定 $i\in B$，$\mathbb E_{C_i}$ 同理。两项进一步估计为
$$
 \mathbb E_{B_i} A=a_i+O\left((|a_i|+\sqrt D)/n\right),\qquad
 \mathbb E_{B_i} A^2+\mathbb E_{C_i} A^2=O(D+a_i^2). \tag{5}
$$
第一式用 (2) 展开。$i$ 自身贡献为 $\alpha_i(1-p_i^0)=a_i+O(|a_i|/n)$。因 $\sum p_i a_i=0$，有
$|\sum p_i^0\alpha_i|\le C n^{-1/2}\sum p_i|a_i|=O(\sqrt D)$。
这里对固定 $M$ 取 $n$ 大到 $M/n\le n^{-1/2}$ 即可。非对角误差为 $O(n^{-3/2}\sum p_i|a_i|)=O(\sqrt D/n)$。第二式用第 2 节耦合，得条件化前后 $A$ 之差的均方至多 $C(a_i^2+\|a\|_p^2/n)$，再用 (4)。同理，给定至多两处颜色，均方改变为 $O(\sum_{\rm specified} a_i^2+D/n)$。

以下构造整数增量 $q$。先取一个充分小的固定概率 $\gamma>0$，在这部分独立地对 $f$ 作均值不变的相邻整数舍入。其余概率 $1-\gamma$ 则对
$$
 f+A/(1-\gamma)
$$
作均值不变的相邻整数舍入。暂记增量为 $q_0$。条件于 $B,C$，其均值为 $f+A$。无条件均值为 $f$。下面证明 $\operatorname{Var}q_0\le V$。

若 $|f|\le1/2-\eta$，其中 $\eta>0$ 是一个充分小的固定数，则
$$
 \operatorname{Var}q_0\le \gamma\phi(f)+(1-\gamma)/4
                  +\operatorname{Var} A/(1-\gamma)
 \le 1/4-\gamma\eta^2+(1-\delta/3)D/(1-\gamma)\le V
$$
对充分大 $n$ 成立。若 $|f|\ge1/2-\eta$，记 $\psi(x)=x^2+\phi(x)$，则
$$
 \psi(f+u)\le \psi(f)+\operatorname{sign}(f)u+u^2/(2|f|).
$$
确实，$\psi(x)=\max_{j\in\mathbb Z}[(2j+1)x-j(j+1)]$。当 $f>0$ 时，每条直线减去右端后关于 $u$ 的最大值为 $(2f-1)j(j+1)\le0$，负数情形按对称性得到。因此
$$
 \operatorname{Var}q_0\le\phi(P)+
 \frac{(1-\delta/3)D}{(1-2\eta)(1-\gamma)}\le V .
$$
$\gamma,\eta$ 可选为使最后一个分数中 $D$ 的系数严格小于 1 的正常数。两处比较分别使用 (1) 的两个方差下界，均包括 $D=0$ 的退化情形。

只在概率 $1-\gamma$ 的第二部分，在舍入后再加独立整值噪声，取值 $0,\pm L$，后两者等概率，条件方差为 $(V-\operatorname{Var}q_0)/(1-\gamma)$。取固定整数 $L$ 足够大即可。记新增量为 $q$，则 $\mathbb E q=f,\ \operatorname{Var} q=V,\ \mathbb E(q\mid B,C)=f+A$。有 $|q|=O(n^{3/4})$，故 $0\le r+q\le n$ 且 $|q|\le r$。若 $q>0$，从 $C$ 均匀加 $q$ 个标签到 $B$。若 $q<0$，从 $B$ 均匀删去 $-q$ 个。最终指示向量记为 $Y$，总数 $J=r+q$。其分布以至少 $\gamma/2$ 的概率保留原 $B$，因为第一部分的舍入取 0 的概率至少为 $1/2$。

## 4. 配平一阶矩和每行之和

记 $q_+=\max(q,0), q_-=\max(-q,0)$，$F_i=\mathbb E Y_i,\ G_i=\mathbb E [(J-P)Y_i]$。在固定参数下，给定 $B,C$ 后 $\mathbb E(q_\pm\mid B,C)$ 是 $A$ 的一致 Lipschitz 函数，因为相邻舍入给出分段线性插值。同样，$\mathbb E((q-f)q_\pm\mid B,C)$ 从 $A=0$ 到 $A=x$ 的改变量至多 $C_8(|x|+x^2)$，由对应二次增长函数的分段斜率界即得。噪声参数仅依赖整个抽样律，不依赖当前样本。由 (5) 得
$$
 \begin{aligned}
 F_i&=p_i^0\left[1+\frac{\mathbb E_{C_i}q_+-\mathbb E_{B_i}q_-}{r}\right]
     =p_i^0\left[\frac P r+O((|a_i|+\sqrt D)/n)\right],\\
 G_i&=p_i^0\left[\mathbb E_{B_i} A+
  \frac{\mathbb E_{C_i}(q-f)q_+-\mathbb E_{B_i}(q-f)q_-}{r}\right]\\
    &=p_i^0\left[a_i+\frac Vr+O((|a_i|+\sqrt D)/n)\right].
 \end{aligned}\tag{6}
$$
括号内用无条件期望替换相应的带颜色期望时，分子主项分别为 $f,V$。式 (5) 和无条件二阶矩界确保替换代价至多常数乘 $|a_i|+\sqrt D$，这里用到了 $|a_i|,D$ 一致有界。

在 (3) 的凸集上取如下连续映射
$$
 w_i'=w_i+\frac rP(p_i-F_i),\qquad
 a_i'=a_i+a_i^*-\frac{G_i-(V/P)F_i}{p_i}.
$$
连续性来自有限抽样权重和相邻舍入概率对实数均值的连续依赖。由于 $\sum F_i=P,\ \sum G_i=V$，两个和约束保持。用 (2)、(6)，有 $|w_i'-rp_i/P|\le C_9 p_i/n$，并有
$$
 |a_i'-a_i^*|
 \le C_{10}\frac{\sqrt D+|a_i|}{n}
       + C_{11}\frac{M|a_i|}{n}.
$$
式中最后一项来自将 $p_i^0$ 除以 $p_i$，仅依赖 $w$ 约束的半径。因此在 (3) 的 $w$ 约束取 $M_w$，$a$ 的两项约束取 $M_a$，上述最后一项中的 $M$ 是 $M_w$。先取 $M_w>C_9$，因为 $C_9$ 只用 $a$ 的一致界，独立于 $M_a$。随后取 $M_a$ 充分大，使
$$
 |a_i'-a_i^*|\le C_{14}(1+M_w)(\sqrt D+|a_i|)/n
$$
推出两个 $a$ 约束，$C_{14}$ 也独立于 $M_a$。确实，$\sum_i p_i (\sqrt D+|a_i|)^2=O(nD)$，故加权范数误差为 $O((1+M_w)\sqrt{D/n})$。再取充分大的 $n$ 确保第 3 节的估计。此映射连续地将非空紧凸集映入自身。由 Brouwer 不动点定理，存在参数使
$$
 \mathbb E Y_i=p_i,\qquad \mathbb E[(J-P)Y_i]=c_i .
 \tag{8}
$$

## 5. 剩余误差有零行和

固定第 4 节取得的参数。记 $P^0_{ij}=\mathbb P(i,j\in B)$。因为 $|B|=|C|=r$ 且在 $T$ 内均匀着色，$\mathbb P(i\in B,j\in C)=r P^0_{ij}/(r-1)$。直接分类得
$$
\begin{aligned}
 \frac{\mathbb E Y_iY_j}{P^0_{ij}}
 ={}&1-\frac{2\mathbb E_{B_i B_j} q_-}{r}
 +\frac{\mathbb E_{B_i C_j} q_+ +\mathbb E_{C_i B_j} q_+}{r-1}\\
 &+\frac{\mathbb E_{B_i B_j}(q_-)_2+\mathbb E_{C_i C_j}(q_+)_2}{r(r-1)} ,
\end{aligned}\tag{9}
$$
其中 $(x)_2=x(x-1)$。由第 3 节耦合及 Lipschitz 界，每个带颜色的 $q_\pm$ 期望与相应的无条件期望相差 $O(|a_i|+|a_j|+\sqrt{D/n})$。最后两项阶乘矩均有界。因此 (9) 为
$$
 1+\frac{2f}{r}+O((|a_i|+|a_j|+n^{-1/2})/n).
$$
同样，第 4 节第一行中的条件期望用耦合可将其误差界改为 $O((|a_i|+\sqrt{D/n})/n)$。结合 (2)、(8)、(9)，并以 $P$ 替换 $r$ 的分母，得
$$
 e_{ij}=U_{ij}-\mathbb E Y_iY_j,\qquad
 |e_{ij}|\le C_{15}\frac{p_i p_j}{n}(\epsilon_n+d_i+d_j),\qquad
 \sum_{j\ne i} e_{ij}=0 .\tag{10}
$$
这里 $\epsilon_n=o(1)$ 非负，$d_i=b_i+|a_i|$，$\sum_i d_i^2=O(\sqrt n)$。行和恒等式由 (8) 和二元变量的对角矩给出。

## 6. 固定大小层上的四点估计

设多重仿射二次式
$$
 Q(x)=q_0+\sum q_i x_i+\sum_{i<j}q_{ij}x_i x_j
$$
在所有总数至多 $n$ 的二元向量上非负，$q_{ji}=q_{ij}$。以下证明
$$
 \left|\sum_{i<j}e_{ij}q_{ij}\right|\le o(1)\,\mathbb E Q(\mathbf1_B), \tag{11}
$$
小量独立于 $Q$。

先将 $T$ 中的 $2r$ 个标签均匀配对，每对独立等概率选一个，所得集合正好具有 $B$ 的分布。固定无向匹配后用独立公平符号表示各对的选择。对两个不同的配对 $\{i,k\},\{j,l\}$，所得符号多项式相应的混合项系数为
$$
 \pm\Delta_{ij;kl}/4,\qquad
 \Delta_{ij;kl}=q_{ij}-q_{il}-q_{kj}+q_{kl}.
$$
任意次数至多二的非负公平符号多项式 $Q_0$ 有 $\|Q_0\|_2\le9\mathbb E Q_0$。为核对常数，按最后一个符号分解为 $g+\sigma h$，展开四次方并用 Cauchy 不等式，得 $\|g+\sigma h\|_4^2\le\|g\|_4^2+3\|h\|_4^2$。递推后 $\|Q_0\|_4\le3\|Q_0\|_2$，再用 $\|Q_0\|_2\le\|Q_0\|_1^{1/3}\|Q_0\|_4^{2/3}$ 得证。由正交性，所有不同对的 $\Delta$ 的平方和的平方根至多常数乘给定匹配后的 $Q$ 条件期望。允许每对的两个朝向和两对的两个顺序，只改变绝对常数。

记 $W_{ijkl}=\epsilon_n+d_i+d_j+d_k+d_l$。固定匹配后，这些权重在两条不同配对上的平方和至多
$$
 C_{16}\big(n^2\epsilon_n^2+n\sum_i d_i^2\big)=o(n^2).
$$
用 Cauchy 不等式控制 $\sum W_{ijkl}|\Delta_{ij;kl}|$，再平均匹配。任意四个不同的指定标签进入 $T$ 并按指定方式配成两对的概率至少为 $c p_i p_j p_k p_l/n^2$，由第 2 节四点概率及 $1/[(2r-1)(2r-3)]$ 得到。因此
$$
 \sum_{\rm distinct} p_i p_j p_k p_l W_{ijkl}|\Delta_{ij;kl}|
 \le o(n^3)\,\mathbb E Q(\mathbf1_B).\tag{12}
$$
把 $W_{ijkl}$ 换成 1，同理有 $O(n^3)\mathbb E Q(\mathbf1_B)$ 的界。

下面消去四个标签必须不同带来的限制。由 (10)，将 $q_{ij}$ 换成 $z_{ij}=q_{ij}-u_i-u_j$ 不改变 (11) 左侧或 $\Delta$。可取 $u$ 使 $\sum_{j\ne i} p_j z_{ij}=0$，因为相应方程的系数映射为
$$
 u\longmapsto ((P-2p_i)u_i+\sum_j p_j u_j)_i ,
$$
它在权重 $p$ 的内积下正定。置 $A_i=\sum_{j\ne i}p_j|z_{ij}|$，$p_{\max}=\max p_i$。固定 $i\ne j$，对 $\Delta_{ij;kl}$ 乘 $p_k p_l$ 并在 $k,l\notin\{i,j\},k\ne l$ 求和。第一项系数为 $(P-p_i-p_j)^2-\sum_{k\ne i,j}p_k^2$。第二项合计为
$$
 (P-p_i-p_j)p_j z_{ij}+\sum_{l\ne i,j}p_l^2 z_{il} ,
$$
第三项对称，末项合计为 $2p_i p_j z_{ij}$。所以充分大 $n$ 时
$$
 P^2 |z_{ij}|\le C_{17}\left(
 \sum_{k,l\ {\rm allowed}} p_k p_l|\Delta_{ij;kl}|+
 p_{\max}(A_i+A_j)\right). \tag{13}
$$
先乘 $p_i p_j$ 求和，以 (12) 的无权重版本得 $\sum p_i A_i=O(n)\mathbb E Q(\mathbf1_B)$，因为右侧含该量的相对系数至多 $O(p_{\max}/P)=o(1)$。再将 (13) 乘 $p_i p_j(\epsilon_n+d_i+d_j)$ 求和。第一部分由 (12) 在除以 $P^2$ 后至多 $o(n)\mathbb E Q(\mathbf1_B)$。第二部分相对 $\sum p_i A_i$ 的系数至多 $O((1+\max d_i)p_{\max}/P)=o(1)$，其中 $\max d_i=O(n^{1/4})$。结合 (10) 即得 (11)。

## 7. 精确可行性

对任一这样的 $Q$，目标矩下的线性泛函值为
$$
 \mathbb E Q(Y)+\sum_{i<j} e_{ij}q_{ij}
 \ \ge\ [\gamma/2-o(1)]\,\mathbb E Q(\mathbf1_B)\ \ge\ 0.
$$
第一步用到第 3 节保留下来的固定概率部分及 (11)。一阶和不同坐标二阶矩向量的可行域是有限个二元原子矩向量的凸包。若目标不在其中，线性严格分离将给出一个在全部合法原子上非负、在目标处严格负的上述 $Q$。矛盾。这就给出精确的计数律。
