# 用各组内的极差改进固定大小分解

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

这里把[变组长判据](VARIABLE_GROUPS_ZH.md)再加强。设 $k\ge3$，删掉零权重后将最大 $y_i$ 归一到 1。要求把 $W_{ij}=y_i y_j(1-\langle z_i,z_j\rangle)$ 非负分解成 $k$ 元子集完全图。记
$$
  x\ge\sum_v\max_i z_{iv}^2,\quad E=\sum_i y_i\|z_i\|^2,\quad Y=\sum_i y_i .
$$

**工作定理。** 取 $0\le x\le1/50$，定义
$$
 D=\frac{2x}{1-x},\quad
 v_0=\frac{12}{11}\frac{4x/(1-x)+D^2}{(1-D)^4},
 \quad u_0=(1-x)^2(1-D),\quad \Omega=\frac{1}{u_0(1-v_0)} .
$$
在 $y_i<1$ 的标签中取 $|1-\Omega k\|z_i\|^2|$ 的两个最大值，记为 $C_1,C_2$，缺项补零。若
$$
       Y-\Omega k E\ \ge\ (1+2u_0\Omega)k+C_1+C_2,               \tag{1}
$$
则所求分解存在。可用 $C_1+C_2\le2\max(1,\Omega k x-1)$ 及 $1+2u_0\Omega=1+2/(1-v_0)$。也可以对 $\Omega$ 和 $1+2u_0\Omega$ 同时使用相应的较大上界，并在抽样权重和代价中使用同一个 $\Omega$。若只用能量不等式，其左端随 $\Omega$ 增大而减小。

## 1. 分类输出只须控制同一个位置的极差

在[多种输出定理](CATEGORICAL_ZH.md)的符号下，将对每个分量的最大全局绝对值换成
$$
         R_v=\max_i\ \max_{a,b}|s_{iv}(a)-s_{iv}(b)|.
$$
这里 $a,b$ 必须是同一个位置 $i$ 的可能输出。只要
$$
            \sum_{i,a} p_i(a)\|s_i(a)\|^2+\frac{12}{11}\sum_v R_v^2\le1,       \tag{2}
$$
就有该文式 (1) 的全部联合概率。

确实，单个标量分量按该文第 1 节拆成单点或两点。两点为 $-u,v$ 时有 $u+v\le R$，故 $\rho\le uv\le R^2/4,\ r\le R$。各位置的平均 $\rho$ 至多为原来的二阶矩。因此两个最大极差再加 $13/22$ 倍的 $r_*^2$ 至多是 $(1/2+13/22)R^2$。取每个分量的混合概率为该分量在 (2) 中的贡献。去掉零分量，其余分量除以概率平方根后极差至多 $\sqrt{11/12}<1$，均值为零保证绝对值也至多 1。可应用同一标量定理，积分恢复全部分量。

## 2. 等权时的两个改进

沿用[等权分组](ENERGY_CLIQUE_ZH.md)第 2、3 节的原构造和平均公式。记 $m$ 为标签数，$l=\lfloor m/k\rfloor\ge3,\ L=1-1/l$，$E_S=\sum_{i=1}^m\|z_i\|^2$。不改变构造中的 $C,\alpha,\beta,e_i,r_i,p_G(i),s_G(i)$。第一个改进来自
$$
 f_i-f_j=\Big\langle z_i-z_j,\frac{\sum_{a\ne i,j}z_a}{m-2}\Big\rangle,
 \qquad
 \sum_i f_i^2=\frac1m\sum_{i<j}(f_i-f_j)^2\le x E_S .
$$
因此 $|f_i-f_j|\le2x$。组内减掉平均以后有 $|f_i-\bar f_G|\le 2xL$，所以 $|e_i|\le D$。用 $C/\alpha\le1/[(1-x)L]$ 和 $C/\beta\le1/[(1-x)L^2]$ 得
$$
 \sum_{G,i}p_G(i)\|s_G(i)\|^2
 \le \frac{E_S}{l(1-D)L^2}\left[\frac1{1-x}+\frac{x}{(1-x)^2}\right]
 =\frac{E_S}{l\,u_0 L^2}.                                     \tag{3}
$$
第二个改进是只在组内比较两个不同输出。令 $M_v=\max_i|z_{iv}|$。在同一组内有 $|r_{iv}-r_{jv}|\le2\sqrt{C/\beta}\,M_v,\ |r_{jv}|\le2\sqrt{C/\beta}\,L M_v,\ |e_i-e_j|\le D/L$。对 $r_{iv}/(1+e_i)$ 作差，再对最后一个分量 $e_i/(1+e_i)$ 作差，得到
$$
 R_v\le\frac{2 M_v}{\sqrt{1-x}\,L}
                 \left(\frac1{1-D}+\frac{D}{(1-D)^2}\right),\qquad
 R_{\rm last}\le\frac{D}{L(1-D)^2}.
$$
括号为 $1/(1-D)^2$。故 (2) 后项至多 $v_0/L^2$。在 $x=1/50$ 时已有 $D<1,\ v_0<4/9$，各个较小 $x$ 同样成立。由 (2)、(3)，等权分解只需
$$
                E_S\le l\,u_0(L^2-v_0)
                    =\frac l\Omega-u_0(2-1/l).                 \tag{4}
$$

## 3. 选择标签并确定组长

按边际 $y_i$ 两两独立地选 $S$，令 $m=|S|$。用[带权上限](WEIGHTED_CAP_ZH.md)及 (1)，可保证
$$
 m-\Omega k E_S\ge(1+2u_0\Omega)k\ge3k .
$$
于是 $l=\lfloor m/k\rfloor\ge3,\ E_S<(l/\Omega)-2u_0$，满足 (4)。先按等权情形分解，后按 $S$ 的概率混合。每对标签被同时选中的概率为 $y_i y_j$，从而得到所求边权。若代价全无极差，直接使用相应非严格界即可。

在后续应用中，等权分解的原始矩恒等式沿用原证明。这里只改变保证各个分组可抽样的数值界。
