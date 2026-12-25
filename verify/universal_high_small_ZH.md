# 高维各档的小方差分支可统一取 W ≤ D_V/2

> [中文附录索引](../NOTES_ZH.md) · [统一复现入口](../README.md)

**适用范围。** 在高维证明实际采用的剥离规则下，给定例外组正确的一、二阶矩，若余组的回归残差方差 $V'<1/4$，则
$$
 \boxed{\quad W=V-V'\le D_V/2,\qquad
       \mathbb E\max(.215,\phi(P_X))\le V'.\quad}                 \tag{1}
$$
这里 $D_V=V-V_{\rm eq}$，$\phi(s)=\{s\}(1-\{s\})$，$P_X$ 是余组条件均值。本页覆盖第 8 档原有的 11 个区域、第 9 档全部 27 个区域和 $r=d^{1/3}\ge10$ 的各档。[第 8 档补证](universal_high_small8_ZH.md)使用同一式 (5) 及新的分段常数覆盖第 8 档全部 72 个区域。与本页合用，式 (1) 对 $r\ge8$ 实际进入小方差分支的情形成立。它允许条件方差在整数下界与 $1/4$ 之间插值。

以下只调用[水位核查](REVIEW_LAYERS_ZH.md)第 1、3、4 节、[较小等量目标](RANGE_COST_ZH.md)第 2 节及各档给出的水位常数与剥离质量界。保留原小方差证明中的带符号估计，重新给出其推导。新证法只对一个变量作 33 个区间比较，再作 18 次缩界，无需原小方差的四维区间程序。

## 1. 固定容差与逐点容差

沿用 $N=r^2,\ z=N/n,\ T=\sum t_i,\ C=T(1-T/n),\ H=\sum t_i g_i,\ G=H/T,\ U=H^2/C$。有
$$
 V=bC-H^2,\quad \bar t=T/d,\quad H_*=Tg(\bar t)\ge H,\quad
 D=D_V=H_*^2-H^2,\quad Y_i=H(G-g_i),\quad E=\sum t_iY_i^2 .
$$
记 $I$ 为例外组，$M=\sum_I t_i,\ m=M/U,\ T_0=T-M,\ s=\sum_I t_iY_i,\ E_c=\sum_I t_iY_i^2+s^2/T_0$。由 Cauchy 与 $\sum t_iY_i=0$，有 $E_c\le E$ 和 $s^2\le ME_cT_0/T$。

用**实际水位档** $\nu$ 取 $\delta_\nu,e_\nu$，例如 $9.4\le r\le10$ 时仍取第 9 档，$r\ge30$ 时取第 30 档的 $.42,.78$ 及 $z\le.666$。更大 $z$ 由[解析起点](universal_high_water_ZH.md)处理。令
$$
 \Delta_s=\delta_\nu/r^2,\quad B=V-1/4+\Delta_s,\qquad
 y=E_c/(UB).
$$
由水位核查第 4 节，$0\le D\le B,\ E\le e_\nu UB$，且 $B<10.5$。若 $D=0$ 则 $E=0$，此时取空例外组，$W=0$。以下先设 $D>0$。因 $e_\nu<1,\ \Delta_s<1/4$，有 $E<UV$，故正目标上的协方差正定，回归公式适用。

实际剥离使用 $\widehat B=V-1/4+\widehat\Delta$，其中 $\widehat\Delta$ 是 $\delta_\nu$ 除以当前区域左端的平方，或第 30 档的 $.61/900$。所以 $\widehat B\ge B$。设实际切点、衰减率、步长为 $\widehat c,\widehat\lambda,\widehat f$。已有的质量界可以写成
$$
 m\le
 \frac{E_c}{U\widehat c^2(1-\widehat\lambda E_c/(U\widehat B))
                         \max(\widehat B,\widehat f^2)} .
$$
将 $\widehat B$ 减至 $B$ 只会增大右边。若 $\widehat f\ge f$ 且 $\widehat c^2(1-\widehat\lambda y)\ge c^2(1-\lambda y)$，即可用
$$
 m\le\frac{y}{c^2(1-\lambda y)}\min(1,B/f^2).                       \tag{2}
$$
后一个比较对 $y$ 为仿射函数，检查 $0,e$ 即可，其中 $e\ge e_\nu$。这同时适用于逐次剥离及直接极大化势函数得到的划分。

## 2. 六组输入

下表 $t_-,C_-,U_-,b_-,\eta_-$ 分别下包 $T/N,C/N,U,b,\eta$，$C_+$ 上包 $C/N$，$\delta,e$ 上包 $\delta_\nu,e_\nu$。第 8、9 档采用分段水位回执的保守值。$C/N\le\min(T/N,1/(4z))$，第 8 档 $z\ge.71$，第 9 档小 $z$ 区域有 $T/N\le1$，其余各档有 $T/N<2$。最后一行适用于第 15、18、20、25、30 档，式 (2) 已将它们各自的参数归并。所有小数均为有理数。

| $[R,R']$ | $t_-$ | $C_-$ | $C_+$ | $U_-$ | $b_-$ | $\eta_-$ | $\delta$ | $e$ | $c$ | $\lambda$ | $f$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|8–9|.57|.218|.353|.53|.834|.143|.68|.91|.185|.29|.19|
|9–9.4|.484|.24|1|.60|.821|.137|.60|.87|.175|.29|.21|
|9.4–10|.496|.24|1|.60|.827|.130|.60|.87|.170|.29|.21|
|10–12|.49|.25|2|.60|.834|.090|.55|.846|.161|.29|.21|
|12–15|.51|.25|2|.70|.858|.075|.51|.82|.156|.29|.21|
|15–$\infty$|.53|.25|2|.78|.884|0|.49|.805|.120|.25|.18|

## 3. 只保留一个方差区间

令 $B\in[l,h]$，$T_b=t_-R^2,\ V_+=1/4+h,\ u_b=\max(U_-,b_--V_+/(C_-R^2))\le U$，$\bar t_b=t_-/R'$，无限档取零。记
$$
 a=H(\eta-G)/U,\qquad q=H(H_*-H)/T,\qquad
 A=\frac12-\bar t_b+\frac{V_+}{2u_bT_b}
              +\sqrt{\frac{(1-2\bar t_b)V_+}{u_bT_b}}.
$$
由[较小等量目标](RANGE_COST_ZH.md)式 (5) 舍去根号内的 $-2Tq$，得 $0\le a\le A$。这里也可直接取 $s>0,\ t'=\bar t/(1+s),\ \chi=1-T/n$。由 $g(\bar t)\ge G$ 和等量低组在 $t'$ 处的非负方差，
$$
 \chi+\frac{as}{1+s-2\bar t}\le\frac{H g(t')}U
 \le\sqrt{\left(\chi+\frac{V}{UT}\right)(\chi+s)}
 \le\chi+\frac12\left(\frac V{UT}+s\right).
$$
取 $s=\sqrt{(1-2\bar t)V/(UT)}$ 即得同一上界。其余用到的事实为
$$
 \sum_{t_i>0}\frac{t_i(Y_i+q)^2}{aU+Y_i}\le H(H_*-H)\le D/2 .       \tag{3}
$$
事实上 $aU+Y_i=H(\eta-g_i)=H\kappa t_i/(1-2t_i)>0$，$Y_i+q=H(g(\bar t)-g_i)$。代入 $g$ 后左边等于
$H\kappa\sum_{t_i>0}(t_i-\bar t)^2/[(1-2\bar t)^2(1-2t_i)]$，加回零目标即为 $H(H_*-H)$。

由 $Y_i\le H(G+\sigma)=U$ 及式 (3) 的单项估计，若 $Y_i\ge0$ 则
$Y_i^2\le D(H\kappa/2+aU+Y_i)$。取 $L\ge Dr$，由 $H\le r\sqrt{C_+U},\ \kappa\le1-2\eta_-$，有 $Y_i\le jU$，其中
$$
 j=\min\left(1,\frac{h}{2u_b}+
 \sqrt{\left(\frac{h}{2u_b}\right)^2+\frac{hA}{u_b}
        +\frac{L(1-2\eta_-)}2\sqrt{\frac{C_+}{u_b^3}}}\right).
$$
初次比较可取 $L=hR'$，无限档初次只取 $j=1$。

令 $\rho=(A+j)/2$。用 $AU+Y_i$ 放宽式 (3) 的分母并乘 $(A+j)U$，得
$$
 \rho U D\ge\sum t_i(Y_i+q)^2
               \left(1+\frac{jU-Y_i}{AU+Y_i}\right)\ge E .
$$
由[异质项界](SHARED_LAYERS_ZH.md)第 2 节，$E/U\le (3/4-\ell/2)V$，其中 $\tau=\ell(3-2\ell)/(1+2\ell)$，故 $\ell\ge\tau/3\ge\eta_-/3$。于是
$$
 y\le y_b=\min\{\rho,e,(3/4-\eta_-/6)(1+1/(4l))\}.
$$
$l=0$ 时略去最后一项。取 $c_2=c^2(1-\lambda y_b)$，再取
$$
 m_b=\frac{y_b}{c_2}\min(1,h/f^2),\qquad
 P_b=T_b-(1-\eta_-)m_b,\qquad
 d_b=m_b/(T_bP_b) .
$$
则 $m\le m_b,\ T_0\ge P_b$。各次比较皆验 $P_b>1,\ d_b<4$。

## 4. 回归损失

设 $r_0^2=m/(TT_0),\ x=E_c/U$。由[回归公式](REVIEW_LAYERS_ZH.md)第 1 节，$W=x+V'(d_0-1)$，其中
$$
 d_0-1=-\frac{E_c}{bH^2}+\frac{2s}{bT_0}
         +\frac{M(V-x)}{bTT_0}+\frac{s^2}{bUT_0^2}.
$$
末项与 $-Mx/(bTT_0)$ 之和非正。用 $V'<1/4,\ V=W+V',\ U\le b$ 得
$$
 W(1-r_0^2/4)\le x+\frac{s_+}{2UT_0}+\frac{r_0^2}{16}.           \tag{4}
$$
给定 $D'=D$ 或 $B$，相应取 $p=\rho$ 或 $y_b$，则 $x\le pD'$。由式 (2)，
$$
 r_0^2\le d_b,\quad
 \frac{r_0^2}{D'}\le d'=\frac{p}{c_2\max(l,f^2)T_bP_b}.
$$
式 (4) 中用 $s_+^2\le ME_cT_0/T$ 即得下式第一项。
$$
 \frac W{D'}\le\frac1{1-d_b/4}
  \min\left\{\left(\sqrt p+\frac{\sqrt{d'}}4\right)^2,\quad
  \rho+\frac{\max(p/j,1/2)}{2u_bP_b}
           +\frac{1+(\rho/j)^2}{16}d'\right\}.                   \tag{5}
$$

为证第二项，若 $M=0$ 则 $W=0$，否则在式 (3) 放宽分母后，把余组用 Jensen 合并到 $-s/T_0$。这是因为 $(Y+q)^2/(AU+Y)$ 为凸函数。将分式分成第 3 节末尾的两项，第一项至少为 $E_c$。当 $s\ge0$，第二项给出
$$
 \rho UD'-E_c\ge
 \frac{(jUs-E_c)_+^2}{\rho^2 U^2 M}
 +\frac{j^2 U^2(s-D/2)_+^2}{\rho^2 U^2 T_0}.
$$
第一项用 $\sum_I t_i(Y_i+q)(jU-Y_i)\ge jUs-E_c$，配合 $(jU-Y_i)(AU+Y_i)\le\rho^2U^2$ 作 Cauchy。第二项用合并值和 $qT_0\le D/2$。令 $K=\max(p/j,1/2)$，由两正部同时下包得
$$
 s_+/U\le KD'/U+(\rho/j)\sqrt{(\rho D'-x)mT_0/T}.
$$
$s<0$ 时也成立。代入式 (4)，对 $\sqrt{\rho D'-x}$ 配方即得式 (5)。

## 5. 33 个区间与 18 次缩界

初次用式 (5) 给 $W/B$ 取上包 $w$。若 $(1-w)l>\delta/R^2$，则 $V'=1/4+B-\Delta_s-W>1/4$，排除本区间。各行只有第一段保留，$W/B$ 取得的统一上界 $w_0$ 见表。

| $R$ | $B$ 的相邻分点 | $w_0$ | 三次缩界得到的 $W/D$ 上界 |
|---:|---|---:|---|
|8|0, .08, .17, .6, 1.48, 1.7, 10.5|.69|.545507, .507012, .498613|
|9|0, .05, .1, .13, .2, .55, .75, 1.45, 1.6, 2, 10.5|.69|.529484, .497104, .489287|
|9.4|0, .05, .1, .45, 1.65, 10.5|.69|.510045, .479953, .472541|
|10|0, .04, .07, .12, .5, 1, 2.1, 10.5|.69|.521919, .488694, .480232|
|12|0, .04, 1, 10.5|.69|.462355, .435847, .428885|
|15|0, .5, 10.5|.88|.550068, .428747, .422500|

已知 $W/B\le w_i<1$ 时有 $B r^2\le\delta/(1-w_i)$。于是取 $l=0,\ h=\delta/((1-w_i)R^2)$，并且 $Dr\le Br\le hR$，故这次取 $L=hR$，无限档同样适用。再用式 (5) 检查 $W/D\le w_{i+1}$。因 $D\le B$，可继续迭代。三步分别用 $w_1=.56,\ w_2=.51,\ w_3=.5$，得式 (1) 第一项。

## 6. 条件整数方差

沿用[水位核查](REVIEW_LAYERS_ZH.md)第 4.2 节的相邻层插值。令 $P=T-H,\ P_*=T-H_*$，$d_0,d_*$ 分别表示 $P,P_*$ 至最近半整数的距离。该插值的亏量至多为 $4\Delta_s a_0(1-a_0)$，其中 $a_0=\{P_*+1/2\}$，$a_0(1-a_0)\le d_*$。由 $|P-P_*|\le D/(2H)$ 得
$$
 V\ge\frac14-4\Delta_s d_0+(1-2\Delta_s/H)D,\qquad
 V\ge\phi(P)+(1-1/(2H))D .
$$
后式用 $\phi$ 的 1-Lipschitz 性。取 $k=.215,\ q_0=1/(4k)-1$，$s_0$ 为 $P$ 到最近整数的带符号差，令 $v=P_X+|X|-P$，其中 $|X|$ 是已知例外计数，所以 $\phi(P_X)=\phi(s_0+v)$。有 $\mathbb Ev=0,\ \mathbb Ev^2=W$。全局有
$$
 \max(k,\phi(s_0+v))\le
 \begin{cases}
 k+q_0(s_0+v)^2,& |s_0|\le2k,\\
 \phi(s_0)+(\operatorname{sign}s_0-2s_0)v+q_0v^2,& |s_0|\ge2k .
 \end{cases}
$$
第一项用 $|x|-(1+q_0)x^2\le k$ 和 $k+q_0/4\ge1/4$。第二项对称后设 $s_0\ge2k$。右端全局最小值至少为 $k$。减去 $(s_0+v-j)(1-s_0-v+j)$ 后对 $v$ 取最小值，得 $(1-4k)j^2+(1-2s_0)j\ge0$，对每个整数 $j$ 成立。

第一种情形有 $d_0=1/2-|s_0|\in[1/2-2k,1/2]$。由 $\Delta_s\le.68/64$ 在两个端点验得 $k+q_0(1/2-d_0)^2\le1/4-4\Delta_s d_0$，故区间内都成立。两种情形取期望，利用 $(1+q_0)W\le(1+q_0)D/2\le (1-1/(2H))D$ 和 $H\ge2$，即得式 (1) 第二项。第 8 档采用步长 $.19$、符号均值绝对值至多 $.64$，其余档小方差分支采用步长至多 $.21$、符号均值绝对值至多 $.35$。两者均有 $f_0+(1/4-f_0)|\sigma_x|^2\le.215$。

## 7. 核验

[标准库脚本](universal_high_small.py)使用有理数，平方根按 $10^{-10}$ 向上取整。读取[高维回执清单](high_fraction1.json)和[第 9 档清单](review_r9_check1.json)，核对所用文件摘要、水位常数、切点比较以及上述 51 次标量估计。见运行记录。各区域的无缝覆盖和水位区间内部的验算仍由对应程序承担。

~~~text
python -I -S -B universal_high_small.py
~~~
