# 第 8 档轴旋转、联合回归和参数回代的独立复核

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

对照 [guard_axis_shift.py](guard_axis_shift.py) 与 [guard_joint_shift.py](guard_joint_shift.py) 的差异，本次复核支持以下新增判据。下文核对区间推导和局部算术。第 8 档是否整段通过仍需逐段重放。

## 1. 按两列各自的最大值和列和选择混合概率

例外标签边际为 $p_i=(1-g_i)t_i$。真实 $\beta=b/n$，沿用[仿射复核](REVIEW_AFFINE_ZH.md)第 3 节记号。设 $g_f\le g_i\le g$ 且 $g\ge|g_f|$，可取 $g=\max(\eta_+,-g_f)$。这只用于低标签，锚点仍单独用 $\sigma_+$。因 $1-g_i\ge b$，在 $\beta_-+gg_f\ge0$ 时可把核写成两列非负向量的 Gram 矩阵
$$
 A_i=\frac{\beta+gg_i}{(1-g_i)\sqrt{\beta+g^2}},\qquad
 B_i=\frac{\sqrt\beta(g-g_i)}{(1-g_i)\sqrt{\beta+g^2}} .
$$
第一列递增，第二列递减。取 $z_i=(g_i-g_f)/(g-g_f)$，$c_i=h+(1-h)z_i=s+\alpha g_i$，其中 $\alpha=(1-h)/(g-g_f)$，$s=h-\alpha g_f\ge0$，最后一个不等式用程序的 $hg\ge g_f$。写 $w\ge\sum c_i p_i$。

对任一未缩放列 $L$，令 $A=\max L_i,\ Z=\sum c_i p_i L_i$。程序需要两个上界 $a_0\ge A^2,\ z_0\ge AZ$。第一列可用
$$
 \begin{aligned}
 a_0&=(\beta_++g^2)/b_-^2,\\
 z_0&=\min\left(a_0 w,\frac{U_+}{b_-}
       [\beta_+sm+(\beta_+\alpha+g s)c+\alpha g e_2]\right)
 \end{aligned}
$$
其中 $m,c,e_2$ 依次上包 $\sum_I t_i/U,\ |\sum_I t_i g_i|/U,\ \sum_I t_i g_i^2/U$。这是先在列最大值中使用 $A\le\sqrt{\beta+g^2}/b_-$，再展开列和。第二列可用
$$
 \begin{aligned}
 a_0&=\frac{\beta_+(g-g_f)^2}{(1-g_f)^2(\beta_++g^2)},\\
 z_0&=\min\left(a_0w,\frac{U_+\beta_+(g-g_f)^2m}{(1-g_f)(\beta_++g^2)}
             \max_{0\le z\le1}(h+(1-h)z)(1-z)\right).
 \end{aligned}
$$
最大值在 $h\ge1/2$ 时是 $h$，其余时是 $1/[4(1-h)]$。两处 $\beta/(\beta+g^2)$ 都随 $\beta$ 增大。

以概率 $\pi$ 选一列，令 $v_i=p_i L_i/\sqrt\pi$。取 $D_*\ge\max c_i p_i$ 且 $2D_*\le\rho\le h(1-p_*)$，其中 $p_*\ge\max p_i$。足够的概率下界为
$$
 \pi\ge\max\left(a_0,\min\left\{
  \frac{a_0 w^2}{\rho^2},
  \frac{z_0+a_0\rho^2/(4z_0)}{\rho-D_*}\right\}\right).
 \tag{1}
$$
确实 $\pi\ge a_0$ 保证 $v_i\le p_i$。若 $\pi\ge a_0 w^2/\rho^2$，则 $Z/\sqrt\pi\le\rho$，用单点法。否则当 $Z/\sqrt\pi>\rho$ 时，只须
$$
               AZ/\pi+\rho^2 A/(4Z)+D_*\le\rho .
$$
这由虚号构造直接得到，先在该构造中把缩放后的列最大值取为 $A/\sqrt\pi$，缩放后的列和取为 $Z/\sqrt\pi$。在 $z\ge AZ$，函数 $z/\pi+A^2\rho^2/(4z)$ 的导数至少为 $3/(4\pi)$。先把 $AZ$ 换成 $z_0$，再把分子里的 $A^2$ 换成 $a_0$ 就得到 (1)。即使 $(z_0,a_0)$ 不能在同一列同时取等也成立。两列下界之和不超过 1 即可把余量任意分配。两列均有 $a_0,z_0>0$ 时程序直接用 (1)，真实零列无须处理。

程序中的 R2i 只用于提出 $\rho$。它小于原 R2 时必须再检查两次 prob 的和，首次不通过则可把 $\rho$ 换成允许的上端点重试。原 R2 直接通过时借助原旋转，特别是无需 $(\beta_-+g g_f)\ge0$ 的分支，用真实的全低组最大 $g_i$ 做旋转即可。

## 2. 同一份抽样律的联合回归界

记 $S_0=\sum\Delta_i,\ S_1=\sum g_i\Delta_i,\ \Delta_i=X_i-p_i$，$D\ge|\sum c_i\Delta_i|$，$L_+\ge\sum z_i p_i,\ L_-\ge\sum(1-z_i)p_i$。对任意 $(r,s)$，令 $x=r+g_f s,\ y=r+gs$。有
$$
 r+s g_i=y c_i+(x-yh)(1-z_i)=(x/h)c_i+(y-x/h)z_i .
$$
两个余项系数异号，故用 $\Delta_i\ge-p_i$ 后，两个表示分别约束正负方向。于是
$$
 |rS_0+sS_1|\le
 \max\{|y|D+|yh-x|L_-,\ |x|D/h+|y-x/h|L_+\}.
$$
还可与 $|r|s_0+|s|s_1$ 取小，因二者控制同一份律。若系数属于一个矩形，只要在四角用上式再取大。理由是对每个真实输出，$|rS_0+sS_1|$ 对系数为凸函数。程序中取小后的上包函数无需凸性。

下面用星号指真实量。写
$$
 a_*=1-\beta_*\sum_I t_i/b_*,\quad
 d_*=1-\sum_I t_i g_i^2/b_*,\quad c_*=\sum_I t_i g_i/b_* .
$$
由 $U\le b_*$ 有 $a_*\ge a=1-\beta_+m,\ d_*\ge d=1-e_2,\ -c_n\le c_*\le c$，其中 $c_n=\min(c,(-g_f)_+m)$。记 $\delta_*=a_*d_*-\beta_*c_*^2,\ \delta=ad-\beta_+ c^2>0$。原始两行回归为
$$
 Q=\frac{d_* S_0+c_* S_1}{b_*\delta_*},\qquad
 W=\frac{\beta_* c_* S_0+a_* S_1}{b_*\delta_*}.
$$
注意 $d_*,a_*$ 是下包方向，不能只把分子单独改小。这里先把全部系数化到共同分母 $b_-\delta$，由
$$
         \frac{d_*}{\delta_*}\le\frac d\delta,\qquad
         \frac{a_*}{\delta_*}\le\frac a\delta
$$
即可。第一式取倒数后是 $a_*-\beta_*c_*^2/d_*\ge a-\beta_+c^2/d$，第二式对称。

令 $-g_n\le G_0\le G$，其中 $g_n=(-G_L)_+$，且 $|G_0|\le G$。以下矩形均使用共同分母 $b_-\delta$，表中 $B=\beta_+,\ S=\sigma_+$。

| 线性型 | $S_0$ 分子系数范围 | $S_1$ 分子系数范围 |
|---|---|---|
| $Q$ | $[0,d]$ | $[-c_n,c]$ |
| $W$ | $[-Bc_n,Bc]$ | $[0,a]$ |
| $\beta_* Q+G_0 W$ | $[-B\max(g_n c,G c_n),B(d+G c)]$ | $[-Bc_n-g_n a,Bc+G a]$ |
| $\beta_* Q-\sigma W$ | $[-SBc,B(d+S c_n)]$ | $[-Bc_n-S a,Bc]$ |

第三行右端使用 $G\ge g_n$。若原本的 $G_L$ 给出的负端绝对值较大，也可先把 $g_n$ 截到 $G$。程序中的 $G=\min(g,G_++s_b/H_b)$ 向上取整，$G_L=\max(g_f,G_- -s_b/H_b)$，其中 $s_b\ge0,\ G_\pm\ge0$。因此 $g_n\le G$ 已自动成立。后两行分别是 [回归式 (12)](SHIFTED_LAYERS_ZH.md) 的 $-(P_X-P_0)/T_0$ 和 $R_X/(n-T)$，正好对应程序中 eps 与 epsA 的用途。

## 3. 回代保留同一物理轮廓

沿用[第 9 档复核](REVIEW_JOINT_ZH.md)中的 $[t_l,t_r],[c_l,c_u],[p_0,p_1],[u_l,u_u]$，分别外包 $t=T/N,\ C/N,\ \chi,\ U$。令 $\bar t=T/d=t/r$，$H_*=Tg(\bar t)$，$q=H(H_*-H)/T=\rho B/T$。有
$$
 rG=\sqrt{U\chi/t},\quad r\sigma=z\sqrt{Ut/\chi},\quad
 r\eta=(1-\beta)t+(1-2t/r)\sqrt{U\chi/t}(1+\rho B/H^2).
$$
由 $H\ge H_l=\sqrt{u_l\max(C_b,c_lR_b^2)}$ 及 $0\le\rho\le1/2$ 得
$$
 \begin{aligned}
 E_l&=(1-\beta_+)t_l+(1-2t_r/R_b)\sqrt{u_lp_0/t_r},\\
 E_h&=t_r+(1-2t_l/R_e)\sqrt{u_up_1/t_l}(1+B_1/(2H_l^2)).
 \end{aligned}
$$
与原 $r\eta$ 区间取交即得局部下上界。于是 $b\in[1-E_h/R_b,1-E_l/R_e]$，可反馈给 $U=b-V/C$ 和 $\kappa=2b-1-\beta$。局部的 $a$ 下上界先用这些保守区间，再与 $\rho$ 分段给出的区间取交。用 $a_*=\min(h,\max(1,l))$ 所得更强的 $v_{\rm geo}$ 下包已在[第 9 档复核](REVIEW_JOINT_ZH.md)第 2 节说明。

另由 $2(r\eta)_+<R_b(1-\beta_+)$，函数 $(E_h-(1-\beta_+)t)/(1-2t/R_b)$ 递减。故 $rg(\bar t)\le w=(E_h-(1-\beta_+)t_l)_+/(1-2t_l/R_b)$。取 $T_m=\max(T_b,t_lR_b^2)$，由
$$
 V_{\rm eq}=T(b\chi-t[rg(\bar t)]^2)
 =1/4-\Delta+B(1-2\rho)-(\rho B/H)^2
$$
得到
$$
 \max(1/4-\Delta,T_m(b_l p_0-t_r w^2))
 \le V_{\rm eq}\le1/4-\Delta+B_1(1-2\rho_-).
$$
若 $b_l p_0-t_r w^2<0$，左端直接取第一项即可。

对于每个 $\rho$ 子段，四角检验成功的每个 $\chi$ 子段都把其区间加入 feed。在这些子段上取 $a$ 的最大上界后再更新 $c$ 仍为外包。feed 可能保留随后被其他条件排除的子段，这只扩大后续范围。其第 $0,1,2,4,5,6,7,8,9,10,11,13$ 项分别给出
$$
 t_l,t_r,c_l,p_0,p_1,u_l,u_u,H_l,G_l,G_u,\sigma_u,a_l .
$$
每次回代对整份 feed 先取下界的最小值、上界的最大值，再与此前界取交。$T$ 的上界取 $t_rR_e^2$，程序下一轮除 $R_e^2$ 仍可上包 $t$。新一轮调用 geometry_slices 时清空 feed。进入下一独立盒时恢复 capBackup 和初始上下包，没有沿用上一个盒的较窄结论。

## 4. 小方差和整数层

第 8 档使用 $f_0=.19$。在小方差分支，初次跨整数舍入所需的界更新为
$$
       .19+(.25-.19)\cdot .64^2=.214576\le.215 .
$$
所以小步长的偏差阈值可设 $.64$。质量估计仍有 $f_0\ge.18$，实际衰减率按[第 9 档复核](REVIEW_JOINT_ZH.md)第 3 节的两端法检查。层数为整数，已知 $k/T_0\ge\lambda_l,\ T_0\ge P_b$ 时，可把 $k$ 的下界换为 $\lceil\lambda_lP_b\rceil$。在已有分段中插入中点，仍覆盖每个可行层。

## 5. 独立有理复核

[独立脚本](review_axis_checks.py)使用标准库 Fraction，从两列原始坐标和两行回归矩阵直接展开，不导入区间程序。校验了 4,800 个旋转异项、2,606 个短列与 2,002 个长列条件、6,144 个二元状态的四个联合回归界及 996 个参数回代轮廓。见记录。这些算例只复核公式，整段覆盖由主程序另行承担。

~~~text
python -B review_axis_checks.py
~~~

## 6. 按中心偏移和负例外质量联合分段

以下为随后增加的 centres 检验。令 $s=s_I/T_0$ 为偏移，$L=T/U$，$\bar m$ 为实际例外归一化质量，$w_i=t_i/U$，$yB=E_c/U$，$n_-$ 为负例外质量。由余组中心定义有
$$
 \sum_I w_i(Y_i+s)=Ls,\qquad
 \sum_I w_i(Y_i+s)^2=yB+Ls^2.
$$
若 $s=-x\le0$，且已分离正负两组，正例外满足 $Y_i+s\ge c_0$。因此
$$
 c_0\bar m+Lx=\sum_I w_i(c_0-Y_i-s)
    \le\sum_{I_-} w_i(c_0-Y_i-s).
$$
Cauchy 后用全部例外平方和上包右侧平方项，得到
$$
 n_-\ge
 \frac{(c_0\bar m+Lx)^2}
      {yB+Lx(x+2c_0)+c_0^2\bar m}.
$$
令 $c=c_0,\ Y=yB$。右边对 $\bar m,L,x$ 的导数去掉非负因子后依次为
$$
 2Y+2Lx^2+3cLx+c^2\bar m,\quad
 2Y+Lx^2+(2L-\bar m)cx,\quad
 Y+(L-\bar m)cx .
$$
三者都非负，因为 $L\ge\bar m$。可先把 $\bar m$ 降到 $m_0$，再把 $L$ 降到 $T_b/U_+$，最后把 $x$ 降到当前中心区间允许的下端。对分母的 $Y$ 取上界。

在第 12 档的正例外费用下界 $p_*(j_*^2-u_i^2)$ 中，先对所有例外形式上求和，再在负例外中补差。此时
$$
 \sum_I w_i u_i^2=\frac{yB-(T_0/U)s^2}{U^2}
 \le\frac{(y_1 B_1-P_b\min|s|^2/U_+)_+}{U_-^2}.
$$
负例外满足 $u_i^2\ge(h_n/U_+)^2$，故补差率至少为 $n_*-p_*(j_*^2-(h_n/U_+)^2)_+$。这给出当前代码中的 avail 和 extra。每个中心区间产生 $l\le n_-\le h$ 及线性条件 $d z_J+\mathrm{extra}\,n_-\le\mathrm{avail}$。与外层负例外小段相交后，把交集上的最小线性项从可用费用扣除，再对中心区间取大即可。若 $d=0$，保留平凡上界 $z_J\le1$，没有排除可行轮廓。
