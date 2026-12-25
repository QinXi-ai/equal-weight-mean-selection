# 第 9 档单方向和双方向几何衔接的独立复核

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

我对照[第 10 档](AFFINE_SHIFT_ZH.md)与[线性边权几何](UNIVERSAL_GEOMETRY_ZH.md)检查了 [guard_joint_shift.py](guard_joint_shift.py) 相对 [guard_affine_shift.py](guard_affine_shift.py) 的增量。下列推导支持当前新增判据。第 9 档这里指 $9\le r=d^{1/3}\le10$ 且 $.67\le z=r^2/n\le.772$。其余预算需由别的覆盖证明接入。

## 1. 将单方向检验写为 $\chi,a$ 的函数

设 $N=r^2,\ t=T/N,\ \chi=1-T/n,\ C=T\chi,\ H^2=UC,\ a=H(\eta-G)/U$，其余用第 10 档记号。令 $P=5/4,\ D=bn,\ c_0(D)=4/3+(19/2)D^{-5/4}$。由 $H=(n-T)\sigma$ 及 $G=H/T$，有
$$
 H(\eta+\sigma)=U(1+a),\quad H(\eta-\sigma)=U(2\chi+a-1),
 \quad bF=U+E/H^2,\quad bC(1-F)=V-E/U .
$$
此时 $V-E/U\ge1/4-\Delta>0$，故 $F<1$。记单方向几何式 (53) 中的参数为 $v_{\rm geo}$。由 $bF\ge U$，
$$
 \begin{aligned}
 v_{\rm geo}&=\frac{4bF/n+(\eta-\sigma)^2}{(\eta+\sigma)^2}\\
 &\ge\frac{4\chi(1-\chi)+(2\chi+a-1)^2}{(1+a)^2}
 =\chi+(1-\chi)\frac{(1-a)^2}{(1+a)^2}\ge\chi .
 \end{aligned}
$$
若 (53) 失败，把两边相减后乘 $C$，则
$$
 (1+P/D)(V-E/U)
 <
 P\chi(1-\chi)+\frac{U}{4b}
 \left[c_0(D)(1+a)^2+
 \left(P+\frac{15/4}{1+3v_{\rm geo}/2}\right)(2\chi+a-1)^2\right].
 \tag{1}
$$
这里 $P\chi(1-\chi)$ 由 $CP/n$ 得到，左边保留了同一步产生的 $P/D$。

## 2. 区间向外取整和四角检验

在 $R_b\le r\le R_e,\ x\le z\le z_+$ 的原盒内，有
$$
 D\ge b_-R_b^2/z_+\ge5/2,\qquad
 1+P/D\ge1+\frac{Px}{b_+R_e^2}.
$$
程序用 $\chi\in[p_0,p_1]$ 五个连续闭区间。将已知的 $t$ 界与 $[(1-p_1)/z_+,(1-p_0)/x]$ 相交，写所得区间为 $[t_l,t_r]$。则 $c=C/N=t\chi$ 满足
$$
 \begin{aligned}
 c_l&=\max(t_lp_0,\min_{t=t_l,t_r}t(1-tz_+),C_b/R_e^2)\le c,\\
 c_u&=\min(t_rp_1,\max_{t_l\le t\le t_r}t(1-tx))\ge c.
 \end{aligned}
$$
第二个最大值在把 $1/(2x)$ 截入区间处取得。由 $V=B+1/4-\Delta\in[V_0,V_1]$ 和 $U=b-V/C$，得到
$$
 v_r=1-\frac{V_0}{b_+ c_u R_e^2}\ge U/b,\quad
 u_l=\max(U_b,b_- - V_1/\max(C_b,c_lR_b^2)),\quad
 u_u=\min(U_+,b_+v_r).
$$
所有大写下标 $b$ 表示已有下界。$t_m=\max(T_b,t_l R_b^2)\le T$。在 $\rho=Tq/B$ 的子段内，
$$
 a=\frac{\kappa t\sqrt{c/U}}{1-2t/r}+\rho\frac B{TU}
   =r\eta\sqrt{c/U}-\chi .
$$
第一式各正项分别向外取整即为程序中的 $k_l,k_u,v_l,v_u$。这里的 $\kappa$ 上界用 $2b_+-1-b_-x/R_e^2$。第二式给出 $a\le(r\eta)_+\sqrt{c_u/u_l}-p_0$。要求 $2t_r<R_b$ 已由程序检查。若 $B=0$，能量为零，取 $\rho=0$ 即可。

原费用给出 $y\le(1+a)S/2$。设当前子段已求得 $z_J\le c'$，则
$$
 V-E/U\ge L_0:=1/4-\Delta+B_0(1-y_1-c')_+ .
$$
这里用了 $y+z_J\le e<1$。原单方向检验还给出
$$
 a\ge\sqrt{4J_0 L_0/(1-V_0/T_{\rm top})}-1 .
$$
这两项与前一段共同给出 $a\in[l,h]$。取 $c_c=P+(15/4)/(1+3p_0/2)$，将 (1) 右边的 $U/(4b)$ 提高到 $v_c=\max(v_r,P/c_c)/4$。关于 $a$ 的二次系数为 $v_c(c_0+c_c)>0$，关于 $\chi$ 的二次系数为 $4v_c c_c-P\ge0$。故最大值由四角给出。若四角均严格小于已下包的左边，则原单方向检验必定已通过。

可选加强是把 $p_0$ 在 $c_c$ 的分母中换成 $p_0+(1-p_0)(1-a_*)^2/(1+a_*)^2$，其中 $a_*$ 是把 1 截入 $[l,h]$ 的值。由第 1 节的恒等式该替换仍给出下界，只须随之重算 $v_c$。

## 3. 总量、小方差与余组

由 $r\eta\le1.90$ 和 $1-\beta\ge1-.797/64$ 得 $T\le d\eta/(1-\beta)<2N\le2R_e^2=T_{\rm top}$。在 $U/b=1-V/(bC)$ 与 $q\ge yB/[(1+a)T]$ 中都可据此替换原总量上界。

小方差证明采用[分档方差](REVIEW_LAYERS_ZH.md)第 6 节。令 $c_*$ 为该档最低切点，第 9 档为 $.13$，第 8 档为 $.15$。在 $0\le y\le e$，由两端检查可得
$$
 {\rm cut}^2(1-{\rm fall}\,y)\ge c_*^2(1-y/4).
$$
因此即使实际衰减率大于 $1/4$，仍满足该证明所需的质量界 (7)。实际剥离的 $\Delta=\delta/R_b^2$ 可大于 $\delta/r^2$，取较大 $B$ 只会压低 (7) 右边，这也见该文第 6.1 节。第 8 档若使用此项，维数段需位于 $[8,9]$。第 8 档另把 $e$ 上包改小是因为
$$
 \frac{(r\eta)^2}{zU}
 =\frac{(a+\chi)^2}{\chi(1-\chi)}
 =4a(1+a)+\frac{((1+2a)\chi-a)^2}{\chi(1-\chi)}
 \ge4a(1+a).
$$
再结合 $y+z_J\le(1+a)S/2$ 即可。

对余组以 $X$ 上包 $k\max_i x_i$，以 $R,E$ 表示程序内相应半径和能量上界。程序的 $t_b=k_b(1-X)$，$d_e=1-X-(1-2X)R,\ d_p=1-X+(1-2X)R$ 分别给出几何文第 23.1 节的 $T_b,d_-,d_+$。已检查 $R,X<1/2,\ E<d_e,\ X(1+R)/(1-\rho/k_b)\le1/2,\ t_b>4$，其中 $\rho=X(1+2R)/(1+R)$。于是式 (58) 的正方向三项依次为
$$
 (a+B/t_b^{5/4})\left[\frac{(R/d_e+R/d_p)^2d_e}{4(d_e-E)}
                  +\frac{d_y}{k_b}\right],\quad
 5\,\frac{(R/d_e-R/d_p)^2d_e}{4(d_e-E)},\quad
 \frac{P E}{t_b(d_e-E)}.
$$
负方向比值为 $d_y\max(1,K_0/k_b)/[c(1-4/t_b)]$。程序三行 $(a,B,P,c,K_0)$ 与几何文 A、B、C 三行一致。四次根向下取整，先在每一行对两方向取大，再对各行取小，故是一份联合判据。本文复核的是插入方式，式 (53)、(58) 本身的证明和有理区间核验仍见[几何原文](UNIVERSAL_GEOMETRY_ZH.md)。

第 9 档 [分段计划](replay_joint.py)在 $[9,9.4]$ 上有 6 段，在 $[9.4,10]$ 上有 4 段，闭区间连续。总面积为 $(1/9-1/10)(.772-.67)=17/15000$。[主计算记录](joint9_full1.log)末尾为 8,444 个余组盒、1,258 个排除。这里的面积与记录只涵盖本文开头所列区间。
