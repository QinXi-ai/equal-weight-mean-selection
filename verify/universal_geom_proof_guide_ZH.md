# 几何分支 27 份清单的证明依赖与复算

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**范围。** 本页只统计[统一重放器](universal_geom_replay.py)登记的 2,260 个互异 $(d,n)$，涉及 968 个维数。相邻整数层分支 497 格，正单纯形分支 1,763 格。与其他方法的清单合并时仍须按 $(d,n)$ 取并集。以下“几何”指[几何证明](UNIVERSAL_GEOMETRY_ZH.md)，“桥接”指[有限预算桥接证明](FINITE_BRIDGE_ZH.md)。式号未标来源时均指几何证明。

## 1. 每格为什么足以确定等号

记 $b_\ell$ 为清单选中分支的计数尺度下界，$B=nC(d,n)$ 为真实极值。根据[合法分支和下界构造](TWO_MASS_ALL_BUDGETS_ZH.md)第 1、2 节，有
$$
 b_\ell\le nE(d,n)\le B\le1.
$$
$h=0$ 表示 $b_\ell=(d+1-n)/d$，这些格均有 $2n\le d$。正 $h$ 对应分支 $p=h$，有 $4\le h<n,\ 2h\le d$。因此只需反设 $B>b_\ell$。无需先比较所有下界分支，也无需假设极值只有两种质量。

按[极值支持约化和联合驻点方程](ADJACENT_COUNTS_ZH.md)第 1 节，取至多 $d+1$ 个仿射无关标签，目标 $x_i>0,\ \sum x_i=n$，以及**同一份**最近计数律 $K$。置 $Q=\operatorname{diag}x-xx^\mathsf T/n$。必要条件为
$$
 \mathbb E[(K-x)(K-x)^\mathsf T]=BQ,\qquad e_i=\mathbb E K_i-Bx_i\ge0,\qquad
 \mathbb E|aK_i-cK_j|\ge B(ax_i+cx_j)\quad(a,c\ge0).
$$
这里只用该文第 1 节。推导只要求真实极值和 $B>n/(2n-1)$，不使用该文后续的相邻计数假设。模型允许重复。下文将零目标和恒零计数同时补回，便于统一上界。

各分支要么用上述必要条件排除一个目标区间，要么在该区间构造另一份合法计数律 $K'$，满足
$$
 \sum K'_i=n,\quad K'_i\in\mathbb Z_{\ge0},\qquad
 \mathbb E[(K'-x)(K'-x)^\mathsf T]=bQ,\quad b\le b_\ell .
$$
把两张误差矩阵与同一极值几何的 Gram 矩阵配对，前者是最近误差，后者是合法计数的平均误差。由于原几何方差严格正，得到 $B\le b\le b_\ell$，矛盾。故 $C(d,n)=E(d,n)=b_\ell/n$。构造中的二元尾标签只约束 $K'$。真实 $K$ 中的重复次数始终保留。

## 2. 实际分流

| 清单及格数 | 终结条件 | 证明出处 |
|---|---|---|
| [cells1](universal_geom_cells1.csv) 258，[cells2](universal_geom_cells2.csv) 145 | 交换和水位后，386 格用常规核心，17 格用换支核心 | 几何 §15、18，桥接 §18 至 20 |
| [center_cells1](universal_geom_center_cells1.csv) 91 | 中心修正和离散度，87 格常规，4 格换支 | 几何 §19、20 |
| [frontier1](universal_geom_frontier1.csv) 555 | 3 格常规，552 格直接通过水位四次式 | 几何 §21、22，独立 Sturm 复算 |
| [minimum1](universal_geom_minimum1.csv) 1,115 | 保留最小目标，验证三角域上的 (69) | 几何 §24，独立插值复算 |
| [four1](universal_geom_four1.csv) 34，[four2](universal_geom_four2.csv) 14，[four3](universal_geom_four3.csv) 15 | 水位或四个整数层及零层 | 几何 §25 |
| rotate 系列 19 份共 33 格 | 增加旋转、插值、整数交换及条件化 | 几何 §26 至 41，见第 5 节 |

[前提复核程序](universal_geom_premise_audit.py)直接读各清单。对正 $h$，将 $X=db_\ell=(C_0-\sqrt R)/H_0$ 与有理端点 $t$ 比较时，先判 $C_0-H_0t$ 的符号，再将其平方与 $R$ 比较。它用 $X$ 的有理端点直接检查 $J$、$m\le k_0\le n$，独立于逐格代码的反解函数。对所有格子另用 $2^{-80}$ 网格向下包平方根、精确平方检验桥接 (39)。复算记录也给出每一组换支区间的文件行号及复用次数。

## 3. 水位和核心的两条出路

**水位。** 令 $b_-$ 是 $b_\ell$ 的向下外包。求水位可取 $b=b_\ell$，离散度阶段也可取 $b=\max(b_-,(d+1-n)/d)$。写 $\eta=1-b,\ \beta=b/n,\ \theta=\eta/(1-\beta)$。这些输入都有 $(d+1)\theta\le n$ 和 $2b>1+\beta$。按[水位存在性](ANCHOR_PRECISION_ZH.md)第 1 节，在 $g(t)=(\eta-(1-\beta)t)/(1-2t)$ 与 $-\sigma$ 相交处设 $\tau$，低标签用 $g(x_i)$，高标签用 $-\sigma$，使 $\sum x_i g_i=0$。无高标签时由严格凹性得到均匀轮廓。其余情形用桥接 §19.1 将原标签拆为二元坐标，(39) 保证高标签能拆，合并后协方差与偏差外积之和为 $bQ$。

设 $bF=\sum x_i g_i^2$。原标签 $i$ 拆出的二元坐标 $l$ 有边际 $q_l$ 和参数 $D_l$，满足
$$
 \sum_{l\in i}q_l=x_i(1-g_i),\qquad \sum_{l\in i}D_l=bx_i,\qquad
 q_l(1-q_l)=D_l-(\beta+g_i^2)D_l^2/b^2 .
$$
删去常量后令 $d_D=(D_l)_l,\ v_l=D_l g_i/b$。临时坐标所需协方差为 $\operatorname{diag}(d_D)-d_Dd_D^\mathsf T/(bn)-vv^\mathsf T$。在上述拆分条件下，桥接 (40)、几何 (49)、(54) 各自保证 $F<1$ 和联合律存在。桥接 §19.2、19.3 以 Jensen 上包 $bF$，清分母后验证四次式。若一次项可能为负，须同时检查 $\sigma=0$ 和上端，靠凸性覆盖内部。552 格直接水位的[独立程序](universal_geom_water_audit.py)以五点插值和 Sturm 序列重新证明 (54) 的相应四次式严格正。1,115 格 minimum 用 (66)、(67) 把所有轮廓压到 $0\le y\le t\le\theta$，再用 (69) 的 Bernstein 系数。原检验的 2,952 个叶盒都通过 (69)。[独立程序](universal_geom_minimum_audit.py)改用 $13\times9$ 个整点插值和倒数变换，得到 6,526 个叶盒。

**相邻分支的 497 格。** 无目标超过 $1/(2b_-)$ 时已先验水位。其余情形由桥接 (33) 唯一确定大锚点。锚点每个分段或通过水位，或由 (29)、(38)、(39)、(44)、(55) 等把最大尾目标限制到 $1-b_\ell/(1+b_\ell/n)$ 以下或等于该值。此处须用真实 $B$ 推交换式，再按单调性向下取界。带权式 (39) 要对整式比较，单独将重复数的系数改小不成立。

* 全部普通尾标签现在满足[逐个冻结证明](FROZEN_ZH.md)式 (2) 的边际范围。仅引用该文 §4、5 的长程传递和分数位置修正，及[矩传递恒等式](MOMENT_FLOW_ZH.md) §2、3。其条件是末端核心成立、$m\ge2h-1,\ J\le m\le k_0$、两端 $A>G$。传递后可入选的位置不超过 $\lceil k_0\rceil\le n$，余数交给锚点。
* 常规 476 格只用 $m=2h-1$ 或 $2h$，实际 $11\le m\le55$。末端由桥接 §2 至 7 的两种候选大小和遗漏位置回归给出，含[两种大小的参数恒等式](TWO_SIZES_ZH.md)、[有符号传递](SIGNED_CORE_ZH.md)、[负相关激活](ACTIVATION_ZH.md) §1。[区间程序](finite_bridge_core.py)覆盖 $7\le m\le100$，共 19,464 个叶盒。
* 换支 21 格只用[原表](finite_bridge_switch_cores.csv) 13 个和[扩展表](finite_bridge_extension_cores.csv) 5 个区间。末端由桥接 §10 至 16 和 §17.2 至 17.4 的三层回归、对角方程及逐次二分给出，依赖几何 §1 至 3 的小系数判据及[换支用双方向定理](TWO_CONTRASTS_ZH.md)。[当前扩展程序](finite_bridge_extension.py)保留桥接 §17.3 的交叉项 $2VA_i/T$。更正后的全量记录和本页对 18 个实际区间的复算使用相同公式。

## 4. 固定总数定理的边界和公共参数

[固定总数证明](FIXED_SIZE_ZH.md)的 $\gamma=1$ 情形是共同起点。$k=1$ 的退化情形见几何 §5 的端点抽样段。几何 §2 的加权切片和 §6 的重叠概率向量以凸分解把端点送回该起点。§10.1 第二条据此给出桥接 (40) 所需的单方向定理。

几何 §20、21、23 复用 §9、11 的分离与二阶导数。具体地，在紧参数集极小化拟定二次式期望减 $\epsilon\|p\|^2$，确定坐标删除归纳。对角雅可比可逆使边际沿零和方向变化，消去对角导数后，若仍有负极小点，在负特征空间上求和将与二阶必要条件冲突。各节的全域有理界承担最后的严格符号检验。

| 使用场合 | 边界如何闭合 | 全域复算 |
|---|---|---|
| 21 个换支格 | [双方向证明](TWO_CONTRASTS_ZH.md) §2 从系数零延拓到 $J(S)$，取补允许 $K\ge\max(K_0,\min(k,m-k))$ | 六行 2,978 个矩形，与桥接程序逐行核对常数 |
| 几何 §9 的负逆方向 | 总量 $5/4$ 或方向恒定时用固定总数定理 | 1,319 个矩形 |
| §20 的 (45)，§21 的 (50) | 总量分别为 $12/5,5/2$ 的下边界由 (46) 接回 §10.1，方向恒定时用固定总数定理 | 5,379 和 92,860 叶盒 |
| §23 的 (57) | $T_D=4$ 时负逆项消失，用 (50)。正逆方向恒定时按 §9。其余用 (59) 至 (61) | A 至 E 共 161,323 叶盒 |

表中 $T_D$ 表示对角总量。§23 使用 §11 的求逆、雅可比和极小点论证，常数取 §23.1 和 §41.2。在使用 $T_D<K$ 之前，输入协方差的正定性保证 (18) 中负逆校正的分母为正，$\tau<1$ 的检验独立于 $K$。于是 $D_i<\min(p_i,1-p_i)$，进而可在紧集上使用 $T_D\le K$。§36 用迹缩小 $K$ 时，把已删除的确定坐标以 $D_i=0$ 补回再用 (103)，无须假设 $d$ 等于正支撑数。

## 5. 96 棵整数层树

入口复算逐格检查 1,049 个早期格，又在整数层树进入主划分前截取根盒。68 格直接依交换界得最大尾目标 $x\le\tau$，另 28 格须按 §25.1 或 §27.1 反设 $x>\tau$，删去锚点及该目标后对余下 $d-1$ 个目标检验水位。内部计数包括试探子盒，不能用来断言某个判据不可替代。

剩下只有一个高标签。记其目标为 $A$，$T=n-A,\ H=\sum_{\rm tail}x_i g_i=A\sigma,\ \delta=Tg(T/d)-H$。主树覆盖 $(T,\delta)$ 的初始矩形，必要时再分最小目标。每个叶盒须由必要条件排除，或由水位、固定整数层给出联合律。各层要共同恢复尾部矩
$$
 p_i=x_i(1-g_i),\qquad W_{ij}=x_i x_j(1-\beta-g_i-g_j)\quad(i\ne j).
$$
由 (70) 对角误差为 $bx_i(1-x_i/n)$，异项为 $-\beta x_ix_j$。层数加上已选择的标记数最多为 $n$，锚点取余数，所有含锚点的误差矩由零行和恢复。

**固定层。** §25.2 先把倾斜边 $W^\lambda$ 的行和写成 $\lambda$ 的仿射式。[线性边权分解](LINEAR_CLIQUE_ZH.md) §1 的 (2) 和两次受限求逆将候选协方差写成 (57) 的输入。由 §25.4、25.5 的 (77)、(78) 控制层边际、正定性和两个逆方向。去掉零概率坐标后再取逆。§26.3 将二次边核的两列中心化并化回同一分解。线性边权笔记的旧充分条件 (1) 在此处无需另验。

**配平。** 在无标记、线性倾斜情形令 $P=T-H,\ V=bT(1-T/n)-H^2,\ J=P(P-1)+V,\ D=H-b(1-T/n)$。按 §25.2 的 (72)，所有非零大小层的概率 $\pi$ 需满足
$$
 \sum k\pi=P,\quad \sum k(k-1)\pi=J,\quad
 \sum k\pi\lambda=-D,\quad \sum k(k-1)\pi\lambda=0,\quad \sum\pi\le1 .
$$
剩余概率放在零层。旋转边核增加共同二次项，按 (81) 至 (83) 同时消去它在一、二阶矩中的贡献，并以真实边权总和修正层概率。条件化时统一以删去标记后余尾的真实 $J$ 归一化，未入选状态的 $(P_0,V_0,D_0)$ 和平移各用 (85) 或 (107)。条件边际决定标记与余尾的交叉矩，混合按全方差公式恢复全部矩。

| 清单内方法 | 格数 | 在 four 上增加的工具 |
|---|---:|---|
| rotate、tight、single | 6、1、10 | §26 的三组旋转，§27 的水位上界，§28 逐整数检验 |
| pivot、corners、oblique、unified | 各 1 | §29 至 31 的同层双振幅、四角插值、最小或最大目标条件化。角点预留概率时还可用 §26.5 的 (86) |
| lattice、focus、trace | 2、1、3 | §32 至 36 的重复亏损、带整数系数的交换、锚点计数和迹界 |
| [mixed 17](universal_geom_rotate17.csv)、[mixed 18](universal_geom_rotate18.csv) | 2 | §37 的 (104) 只在非负倾斜、单个整数大小且验证 §37.1 单调性时使用 (105) |
| [double 19](universal_geom_rotate19.csv) | 1 | §38 标记两个不同极端标签，验证四状态概率。允许最小目标为零，计算不除以其入选概率 |
| [jensen 22](universal_geom_rotate22.csv)、[jensen 23](universal_geom_rotate23.csv) | 2 | §39 的两组相邻整数可不交，§40 的 (112) 只用于加权损失 |
| [extended 24](universal_geom_rotate24.csv) | 1 | §41 只从交换求和删去最低标签。D、E 只供线性层及 (104) 变换后的检验选择，二次边核仍用 A、B、C |

真实重复亏损为 $u_i=x_i^2/(1-2x_i)-e_i/(2B-1-B/n)$。$u_i\ge0$ 来自真实计数的二阶阶乘矩，$e_i\ge0$ 给出反向上界。它和 §25 的倾斜参数不共享定义。§40 的加权均值下界不能当作逐标签下界。§41 的删项不改变全尾亏损总量与含锚点的整数矩。

原记录中双标记路径共 85,817 个二级叶盒。按 §39，先验证最大目标取值较大的各段后，还可把其余各段并入统一上界重新验证。该次复验关闭再分段选项，避免循环。单个叶盒的标签无法区分内部每一次参数选择。

例如 $(133,31)$ 的 608 个四角叶盒有 448 个在至少一个角采用了 (86)。逐角复核剔除未获接受的试探记录后，共有 1,546 个角采用 (86)，其余 886 个角采用 (79)。只看原始日志中的 corner 计数不足以省略 §26.5。

## 6. 重放与审计

在本目录用保留断言的 Python 运行。以下命令只读清单。第一行列出所有命令依赖的本地文件，随后复算公用条件和逐角统计。最后一行运行完整逐格证书，并把生成的日志与原始各批记录核对。

~~~text
python -B universal_geom_premise_audit.py --files
python -B guard_two_contrasts.py
python -B universal_geom_positive_guard.py
python -B -u universal_geom_premise_audit.py
python -B -u universal_geom_premise_audit.py --parameters
python -B -u universal_geom_premise_audit.py --profiles
python -B -u universal_geom_premise_audit.py --corners

python -B ../reproduce.py full --only geometry --jobs 2
~~~

[逐格重放](universal_geom_replay.py)的 --files 只列该入口的 62 个文件。[前提复核程序](universal_geom_premise_audit.py)的 --files 列出上面所有命令的 91 个输入，包括前提复核程序、[常规核心](finite_bridge_core.py)、[扩展核心](finite_bridge_extension.py)、[换支参数](guard_two_contrasts.py)、[正秩一参数](universal_geom_positive_guard.py)、[记录比对程序](universal_geom_replay_audit.py)和 23 份原日志。并发数可改为 1。有理数可用 gmpy2 加速。可选的 [C++ 预筛](universal_geom_hint.cpp)只建议候选，所有接受均经有理判据。运行 --only 会生成局部记录。

[全量重放](universal_geom_replay2.log)用 80 个工作进程，耗时 978.12 秒。独立比对记录确认 27 份清单的文件摘要、2,260 个键、D 和 E 的参数记录、96 棵主树的各项计数与原记录一致。原始清单统计和本次重放都是 789,822 个主节点，最深 27，394,959 个主叶盒中有 344,337 个按最小目标继续划分。每棵树必须满足 §37.4 的 $N=2B+R-1$ 且结束时 $R=0$，其中 $B$ 在该式中表示已闭合的主叶盒数。二级栈也须全部闭合。矩阵微分样例、有限轮廓代入和日志一致性只承担复核，连续域结论依赖前述解析证明及完整区间检验。
