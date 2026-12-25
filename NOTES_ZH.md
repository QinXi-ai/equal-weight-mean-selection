# 中文数学附录索引

第一次阅读建议先看[中文图解导读](guide/reader-zh.pdf)。它用同一组九维数据串起公式、取等条件和证书的第一行。阅读长推导时，可打开[中文数学附录合订本](guide/mathematical-notes-zh.pdf)，在书签中选 A06，或直接翻到第 27 页。下列各篇保留可复制的 Markdown 源文。

从[四次选择的例子和全表公式](verify/FULL_TABLE_ZH.md)开始。想定位一个整数对时，打开[离线查表](lookup.html)，或直接运行 `python -B answer.py 9 4 --locate`。英文[证明导览](PROOF_GUIDE.md)解释各类证书的逻辑，根目录的[复现说明](README.md)列出随包可运行的命令。公式里 $F=1+C$，计数尺度的 $b=nC$。输入端的质量可以不等，输出端固定选 $n$ 次、允许重复、等权平均。

## 取舍与依赖

- 英文稿的全参数上界和取等分类引用 Qian Sun 的[球面相邻舍入定理](https://doi.org/10.5281/zenodo.25606761)。这两部分的推导不需要权重文件。第 6 节介绍另一条计算路线。公开的轻量包收录了数学附录、代码、全表核验记录和部分权重，可从头复算附录 B 和投影第 8 批。完整计算使用的其余权重未随稿发布。
- [共同约化](verify/REVIEW_KKT_ZH.md)与 [9 维例子](verify/C94_PROOF_ZH.md)最适合先读。数学附录保留原文局部符号和节号。关于起点、并列及取等集合，以英文稿和[分支比较](verify/finite_branch_review_ZH.md)为准。较早的局部充分条件不限制英文稿的分类结论。
- [预算桥接第 62 节](verify/FINITE_BRIDGE_ZH.md)、[几何依赖表](verify/universal_geom_proof_guide_ZH.md)与[高维证明](verify/universal_high_proof_ZH.md)给出三个较长部分的入口。[共同中心](verify/REVIEW_CENTERED_ZH.md)替代未证的贪心前缀收紧，[余组中心校勘](verify/universal_high_center_ZH.md)替代旧的偏移层分母论证，[第四至七档参数核对](verify/REVIEW_SHIFT_CENTER_ZH.md)说明接缝。这些替换是证明的一部分。
- 采用第 21 版合表。投影证书只计第 1 至 21 批，共 58 格，扣重后补 56 格。高维主线从 $d=729$ 起，另两档的连续覆盖只作交叉核对。所有十进制界视作精确有理数。中间试验的格数和充分界只描述各自的子问题。
- 下列材料是技术附录，含较早的专门证明和辅助检验。文中旧稿式号指[前一版](https://doi.org/10.5281/zenodo.23590264)。历史快照、参数搜索和性能记录只提供背景。只保留配套文件的链接。旧稿中未带链接的历史日志、搜索入口、试算数据不属于复算输入。早期弱界和停用的论证请按各页开头的说明阅读。
- 从证明包根目录使用 [reproduce.py](reproduce.py) 可复算发布所用证据。技术附录里的局部命令另在 verify 目录下执行，适合查看特定证明的中间量，个别循环采用 PowerShell 7。不要加 -O。长期复算可分部分执行，完整核验口径和依赖见[复现说明](README.md)。


## 主要证明与分区入口

- [任意维数与预算下，等权均值逼近的精确常数](verify/FULL_TABLE_ZH.md)
- [全表共同约化、逐维单调性与同一份驻点律](verify/REVIEW_KKT_ZH.md)
- [预算 2 和 3 的独立起始证明](verify/universal_base3_proof_ZH.md)
- [七维以内大预算的证明](verify/LOW_ROWS_ZH.md)
- [原始第 8 至 31 行、第 4 至 11 列的独立约化复核](verify/universal_baseline_proof_ZH.md)
- [九维预算四的任意质量定理](verify/C94_PROOF_ZH.md)
- [从连续目标到有限计数律](verify/THRESHOLD_LIFT_ZH.md)
- [把任意多个高标签化为一个锚点](verify/ROWS_ZH.md)
- [抽取少数候选标签，精确恢复全体计数矩](verify/PROJECTED_ZH.md)
- [投影证书独立审读](verify/finite_projected_review_ZH.md)
- [水位恒等式与正单纯形区间](verify/WATER_ONSET_ZH.md)
- [水位起点的一个纯代数加强](verify/universal_high_water_ZH.md)
- [固定总数的二元联合分布与两个秩一项](verify/FIXED_SIZE_ZH.md)
- [一个遗漏位置的回归与中等维数的预算区间](verify/FINITE_BRIDGE_ZH.md)
- [几何分支 27 份清单的证明依赖与复算](verify/universal_geom_proof_guide_ZH.md)
- [负秩一协方差的尖锐小系数判据](verify/UNIVERSAL_GEOMETRY_ZH.md)
- [同一中心下的小方差与第四至七档证据](verify/REVIEW_CENTERED_ZH.md)
- [第四至七档对余组边权中心化的核对](verify/REVIEW_SHIFT_CENTER_ZH.md)
- [固定整数对的水位与轴向验证](verify/REVIEW_BAND4_ZH.md)
- [第五档的补零费用与水位检验](verify/REVIEW_BAND5_ZH.md)
- [第 6 档的剩余整数格与两条交换界](verify/REVIEW_BAND6_ZH.md)
- [第 7 档的水位、唯一高标签与剩余整数格](verify/REVIEW_BAND7_ZH.md)
- [第七档的连续覆盖](verify/REVIEW_R7_ZH.md)
- [第八档的连续预算覆盖](verify/REVIEW_R8_ZH.md)
- [第九档不依赖有限预算表的连续覆盖](verify/REVIEW_R9_ZH.md)
- [高维证明的前提、分段和依赖](verify/universal_high_proof_ZH.md)
- [偏移层权重的中心化校勘](verify/universal_high_center_ZH.md)
- [高维各档的小方差分支可统一取 W ≤ D_V/2](verify/universal_high_small_ZH.md)
- [第七档的 52 个区域只需十次小方差比较](verify/universal_high_small7_ZH.md)
- [第八档全部 72 片的小方差界](verify/universal_high_small8_ZH.md)

## 精确值、分支比较与极值的结构

- [不逐支枚举的精确查表法](verify/ENVELOPE_EXACT_ZH.md)
- [精确包络的两支候选与内部并列的完整分类](verify/finite_branch_review_ZH.md)
- [正单纯形起点并列的算术限制](verify/finite_branch_review_onset_ZH.md)
- [一般质量的极值必须在哪一步超出相邻计数](verify/ADJACENT_COUNTS_ZH.md)
- [从两种质量到一般有限表](verify/TWO_MASS_ALL_BUDGETS_ZH.md)
- [取胜分支附近的精确值、稳定性与等号刚性](verify/REVIEW_RIGIDITY_ZH.md)
- [按投影剩余方差控制选样误差](verify/REVIEW_SUPPORT_ZH.md)

## 整数表和低维、低预算的补充推导

- [前五行对所有预算的解析证明](verify/finite_branch_review_low_ZH.md)
- [第六行在预算至少六时的解析证明](verify/finite_branch_review_six_ZH.md)
- [第七行在预算至少八时的解析证明](verify/finite_branch_review_seven_ZH.md)
- [预算 4 至 11 的无穷尾段只需八个端点](verify/finite_branch_review_small_ZH.md)
- [水位充分起点再降一段](verify/finite_branch_review_water_ZH.md)
- [从单方向判据推出更早的正单纯形充分起点](verify/universal_high_water_sharp_ZH.md)
- [用一元水位判据覆盖 124 个预算的整段维数](verify/universal_simplify_ZH.md)
- [分层切线多边形覆盖同一个连续矩问题](verify/NESTED_ZH.md)
- [在不同参数值固定标签，恢复完整的低标签区间](verify/FROZEN_ZH.md)
- [换支处按剩余坐标所在区间分别加密](verify/HINGE_ZH.md)
- [多高标签的三个系数](verify/HIGH_SLOTS_ZH.md)
- [第十八行在两条相邻分支之间的覆盖](verify/SWITCH_ROWS_ZH.md)
- [等比的负秩一矩只须检查总数，及其在第 40 维的应用](verify/RANK_SLICE_ZH.md)
- [两种候选集大小的混合与相邻层等号点以下的整个立方体](verify/TWO_SIZES_ZH.md)

## 高维区间、激活、分层与校勘

- [用潜变量抽样和按总计数改变的层修正覆盖千维以上](verify/AFFINE_SHIFT_ZH.md)
- [用极值交换压缩低标签并限制余组的方差](verify/ANCHOR_SHIFT_ZH.md)
- [从第 512 维起覆盖全部预算](verify/AXIS_SHIFT_ZH.md)
- [跨计数层同时实现全部一阶与二阶矩](verify/CLIQUE_LAYERS_ZH.md)
- [三层联合取样与相邻两段的连接](verify/COUPLED_LAYERS_ZH.md)
- [用条件计数层统一处理高组和接近均匀的目标](verify/FOUR_LAYERS_ZH.md)
- [729 维起的统一证明与换支判据](verify/JOINT_SHIFT_ZH.md)
- [以同一余组中心剥离，并按坐标估计方差损失](verify/RANGE_COST_ZH.md)
- [剥离质量与余组能量的联合估计](verify/RESIDUAL_LAYERS_ZH.md)
- [例外组的五点分组与反周期符号](verify/REVIEW_ACTIVATION_ZH.md)
- [对仿射层修正和尾标签交换的独立复核](verify/REVIEW_AFFINE_ZH.md)
- [第 8 档轴旋转、联合回归和参数回代的独立复核](verify/REVIEW_AXIS_ZH.md)
- [任意边际下两两独立计数的精确整数区间](verify/REVIEW_COUNT_SHARP_ZH.md)
- [第 9 档单方向和双方向几何衔接的独立复核](verify/REVIEW_JOINT_ZH.md)
- [偏移舍入与剩余能量证明的独立核查](verify/REVIEW_LAYERS_ZH.md)
- [固定条件加权均值的负协方差混合](verify/REVIEW_NO_DUMMY_ZH.md)
- [给定任意边际后的计数和加权和](verify/REVIEW_PLAIN_ZH.md)
- [正修正核的两箱条件激活与有偏前缀界](verify/REVIEW_POSITIVE_ZH.md)
- [两两独立抽样的双侧带权界](verify/REVIEW_WEIGHTED_SHARP_ZH.md)
- [按预算比例分段的固定总数证明](verify/SECTOR_COST_ZH.md)
- [在例外状态之间分配校正量](verify/SHARED_LAYERS_ZH.md)
- [偏移两点舍入和任意质量的统一维数界](verify/SHIFTED_LAYERS_ZH.md)
- [用例外标签的符号限制中心移动](verify/SIGNED_SHIFT_ZH.md)

## 其他辅助引理、特例与先前的充分界

- [两个有限的联合取样引理](verify/ACTIVATION_ZH.md)
- [大质量标签的二元拆分与正单纯形起点](verify/ANCHOR_PRECISION_ZH.md)
- [两两独立抽样的双侧计数界与两个线性和](verify/BALANCED_CAP_ZH.md)
- [正单纯形附近的分组构造](verify/BLOCKS_ZH.md)
- [多种输出的负相关与二阶矩](verify/CATEGORICAL_ZH.md)
- [两个乘积之差的固定大小子集分解](verify/CLIQUE_ZH.md)
- [任意质量的正单纯形区间](verify/CLUSTER_ZH.md)
- [固定总数下的单个对比方向](verify/CONTRAST_ZH.md)
- [稀疏标签的直接分层证明](verify/DIRECT_SPARSE_ZH.md)
- [任意实质量、任意预算的显式维数上界](verify/EFFECTIVE_DIMENSION_ZH.md)
- [用加权平方和控制固定大小子集分解](verify/ENERGY_CLIQUE_ZH.md)
- [充分大预算下的一般质量准确起点](verify/EVENTUAL_ONSET_ZH.md)
- [先抽取少量例外标签，再把其余边权分层](verify/EXCEPTIONAL_ZH.md)
- [一般实质量的显式正单纯形区间](verify/EXPLICIT_ONSET_ZH.md)
- [全表的有限判定与大预算的等价计数上限](verify/FINITE_REDUCTION_ZH.md)
- [实数容量的超几何二阶矩](verify/HYPERGEOMETRIC_ZH.md)
- [任意预算下所有低标签的整数方向](verify/INTEGER_ALL_LOW_ZH.md)
- [全参数阈值矩的任意整数方向](verify/INTEGER_ALL_ZH.md)
- [任意整数方向的二次检验](verify/INTEGER_PROJECTIONS_ZH.md)
- [充分大维数的整表公式，预算一致](verify/LARGE_DIMENSION_ZH.md)
- [线性修正的边权与固定大小抽样](verify/LINEAR_CLIQUE_ZH.md)
- [任意质量下正单纯形起点的线性余项](verify/LINEAR_REMAINDER_ZH.md)
- [在保持计数支撑的条件下传递二阶矩](verify/MOMENT_FLOW_ZH.md)
- [按标签拆成临时二元计数](verify/PACKING_ZH.md)
- [任意边际、两两独立和确定的计数上限](verify/PAIR_CAP_ZH.md)
- [由逆协方差保证二元联合实现](verify/PRECISION_ZH.md)
- [全表的阈值矩同时通过半正定与任意子集检验](verify/PROJECTIONS_ZH.md)
- [用各组内的极差改进固定大小分解](verify/RANGE_GROUPS_ZH.md)
- [一项负相关的联合实现，显式谱余量](verify/RANK_ONE_ZH.md)
- [秩一负相关的余量降到 13/22](verify/RANK_RESERVE_ZH.md)
- [稀疏二元计数的精确二阶矩](verify/RARE_SLICE_ZH.md)
- [任意质量的正单纯形起点，前两项](verify/SECOND_TERM_ZH.md)
- [实容量超几何二阶矩的精确门槛](verify/SHARP_CAPACITY_ZH.md)
- [允许负辅助系数的传递与完整目标区间](verify/SIGNED_CORE_ZH.md)
- [固定总数公式中出现负系数时的极小值](verify/SIGNED_SLICE_ZH.md)
- [固定总数下的逆协方差判据](verify/SLICE_PRECISION_ZH.md)
- [小块独立分布的二阶矩修正](verify/SMOOTH_TILT_ZH.md)
- [相邻层解析律只需两个排序和条件](verify/SORTED_CENTRE_ZH.md)
- [固定总均值和总二阶矩的联合实现约化](verify/TOTAL_SLICE_ZH.md)
- [一般正单纯形起点的尖锐首项](verify/TWO_CHOICES_ZH.md)
- [固定总数下允许正负各一个对比方向](verify/TWO_CONTRASTS_ZH.md)
- [有谱余量时的稀疏二元计数](verify/TWO_SCORES_ZH.md)
- [任意二元边际的双侧带权偏差](verify/TWO_SIDED_WEIGHTS_ZH.md)
- [按抽到的标签数选择固定大小分解中的组长](verify/VARIABLE_GROUPS_ZH.md)
- [两两独立抽样的尖锐带权上限](verify/WEIGHTED_CAP_ZH.md)
