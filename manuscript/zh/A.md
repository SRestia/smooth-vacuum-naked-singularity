# A　具有任意小径向率的位似参考解

**本章内容。** 球对称自相似 Einstein–无质量 Vlasov 剖面的一条曲线，从平坦解走到径向率 $a=1-E_0\to0$，途中 $2m_{\rm H}/r<1$、$|\rho|<1$（锥外）不破。

**所用结论。** 只用 G 章的度规写法 (G.1) 和 (G2) 对检测盒的要求。

本章取 $G_{\mu\nu}=8\pi T_{\mu\nu}$，$T$ 为无质量 Vlasov 应力。这是构造中用到的参考方程。目标真空解服从 $G_{\mu\nu}=0$。参考解含物质，两类度规以后只在弱于曲率的拓扑中比较。

**命题 A。** 存在从平坦解出发的球对称位似剖面族。它是一条可光滑参数化的曲线，初面 $\Sigma$ 时间对称，中心附近精确平坦，面积半径在各片上无临界球。剖面有一条位似零锥和参数 $a=1-E_0>0$，$E_0$ 为穿锥通量的归一化数值。可取一列共同正则值 $e_i\uparrow1$，使曲线上从 $E_0=e_i$ 至 $E_0=e_{i+1}$ 的一段始终有 $E_0\ge e_i$。每紧段上角谱有正宽度，且初面方向支集与径向分离。位似锥外的球向内运动，锥旁的向外径向流以率 $a$ 趋向该锥。锥内有 (G2) 需要的检测盒。

锥旁的平滑性随 $a$ 变化。积分角密度有每个整数 $j<2/a-4$ 所需的空间和方向正则度，度规更好。初始缓升段只取矩意义的匹配。下一章用实际的有限时间传输取代无限的位似尾，得到在每个有限截断上都光滑的参考解。

## A.1　通量方程

在内、外区分别取

$$
g=e^{-2s}\{A^2(-ds^2+dz^2)+R^2d\omega^2\},\quad
 \rho=R'/R,\qquad w=A^2/R^2 .
$$

$A^2$ 为带符号的系数，内正外负，$A'/A=\tfrac12(\log|A^2|)'$。两侧均以 $z\to\infty$ 逼近位似锥。令 $r=e^{-s}R,\ V=e^{z-s},\ x=r/V$。平坦核取 $A^2=1,\ R=\sinh z$，轴为 $z=0$。

无质量壳上 $J=-p_s,\ L=|p_\omega|$ 守恒，写 $k=J^2/L^2,\ \zeta_k=\sqrt{1-w/k}$，则 $p_z=\pm J\zeta_k$。正号称横穿支，负号称贴锥支。推进向 $V$ 增大，因 $\dot V/V=e^{2s}(p_z-J)/A^2$，内侧两支的 $J$ 都负，外侧依次负、正。沿推进方向，横穿支在有限 $\log V$ 内从外侧穿过锥进入内侧，贴锥支在 $\log V\to\infty$ 时才趋于锥。内侧折返后交换支，外侧空间余切反号也交换支。

取分布 $f=e^{-2s} f_\pm(z,|J|,k)$。由 $ds/dz=\pm\zeta_k^{-1}$ 得 $\partial_z f_\pm=\pm2 f_\pm/\zeta_k$。消去 $p_z$ 的余切壳测度为 $e^{2s}R^{-2}dJ\,L\,dL\,d\theta/(|J|\zeta_k)$，$\theta$ 为角平面的方向角。定义

$$
(dO,dI)=\frac{4\pi^2}{R^2 k^2}
    \int_0^\infty |J|^3(f_+,f_-)\,d|J|\,dk,\qquad
 dE=dO-dI,\qquad dC=dO+dI .
$$

无 $d$ 时表示总量。于是

$$
4\pi T_{ss}=\int\zeta_k^{-1}dC,\qquad
 4\pi T_{sz}=-E,\qquad 4\pi T_{zz}=\int\zeta_k\,dC .
$$

反向可用共同的能量型 $\phi$，$\int v^3\phi(v)dv=1$，复原相应分布。

记 $F=\rho-E$。由球对称翘曲积公式
$G_{ab}=-2r^{-1}\nabla_a\nabla_b r+g_{ab}(2r^{-1}\Box r-r^{-2}(1-|\nabla r|^2))$，其中导数取自二维基底，得到

$$
\begin{split}
 A'/A&=E,\qquad w'=-2wF,\\
 \rho'&=1-\rho^2+2E\rho-\int(\zeta_k+\zeta_k^{-1})dC,\\
 (dO)'&=2(\zeta_k^{-1}-\rho)dO,\qquad
 (dI)'=-2(\zeta_k^{-1}+\rho)dI,\\
 0&=\rho^2+2E\rho-1-w-2\int\zeta_k\,dC.
 \end{split}
\tag{A.1}
$$

最后一行的残差导数等于残差乘 $-2F$。在 $\rho+E>0$ 区间用该行大根确定 $\rho$ 也可。折返处 $dO=dI,\ \zeta_k=0$，微分积分限时无边界贡献。角方程由 Bianchi 恒等式和物质守恒给出。先用 $k=3$ 的单点测度作辅助，折返奇性为可积平方根，随后取光滑角密度。

换到 (G.1) 得

$$
h=1-2m_{\rm H}/r=(\rho^2-1)/w,\qquad
 x_z=x(\rho-1),\quad e^\psi=wx/(\rho-1),\quad e^\psi h=x(1+\rho).
\tag{A.2}
$$

内侧需 $\rho>1$，外侧需 $|\rho|<1$。在锥上要求 $I=0,\ O=E_0,\ \rho=1$，$0<E_0<1$。记径向率为 $a=1-E_0$。初面取在外侧 $E=\rho=0,\ dO=dI$。其法向沿 $\partial_z$，$A'=R'=0$ 且两支能谱相同，故时间对称。

## A.2　内侧的射击参数

令 $k=3$，从 $w=3,\ \rho=2,\ O=I=m/2$ 起步，此球内为平坦核。下证存在有限 $m_*>0$，使在 $0\le m<m_*$ 的分支上 $F>0,\rho>1$，且 $w\to0,\ I\to0,\ \rho\to1$。极限 $E_{\rm in}(m)$ 实解析，从零正导数出发，除起点外在 $(0,1)$ 中，至右端趋一。

置 $dz=\zeta\,dS$，折返 $S=0$，$\zeta=\sqrt{1-w/3}$，$y=1-\zeta^2=w/3$。由 (A.1)，$O/I=e^{4S}$，故可写 $O=\tfrac12ne^{2S},\ I=\tfrac12ne^{-2S}$，且

$$
E=n\sinh(2S),\quad C=n\cosh(2S),\quad
 n_S=-2\zeta\rho n,\quad n(0)=m,\qquad \zeta_S=yF .
$$

这些方程在折返处正则。写

$$
G=1+3y+2\zeta C-3E^2=F(\rho+3E),\quad
 P(X)=X^2+2EX-1-3y-2\zeta C .
$$

在 $G=0,\ 0<\zeta<1$ 处

$$
G_S=4E[\zeta(2+3y)-(3-\zeta^2)C]<0 .
$$

为见严格号，令 $p(X)=3X^2-2\zeta X-1-3y$，$X_*=\zeta(2+3y)/(2+y)$。由 $E\le C$ 得 $p(C)\ge0$，而 $(2+y)^2p(X_*)=-12y^2(1+2y)<0$。故首次失正必横截。

当 $G>0$，有 $\rho>1$。事实上 $P(1)=(1-\zeta)[2E-3(1+\zeta)]-2\zeta(C-E)$。若方括号为正，则 $2\zeta(C-E)>3E^2-2\zeta E-4+3\zeta^2$，该下界超过第一项的差为 $3E^2-2E-1>0$。其余情形直接。又 $n\le m,\ C=E+ne^{-2S},\ 3E^2\le4+2E+2m$。故 $G>0$ 持续时一切有界，$\zeta$ 递增且趋一。否则 $F$ 可积且一致连续，趋零。由 $G\to0$ 与 $C-E\to0$，$E,\rho,C$ 趋同一正极限 $E_\infty$。由 $E_S=2C-2\zeta\rho E$ 得 $\zeta_\infty E_\infty=1$，代入 $p(E_\infty)=0$ 迫使 $(1-\zeta_\infty^2)^2=0$。

若靠锥时 $E\le1-b$，$y+ne^{-2S}$ 足够小，则此后 $E\le1-b/2$。在此上界内 $F\ge1-E$，$y,ne^{-2S}$ 指数下降，$P(\rho)=0$ 给 $|\rho-1|+|E_S|\lesssim y+ne^{-2S}$，积分闭合。小复邻域中取对应实部下界得同一收敛，故极限实解析。因 $O(S)=(m/2)\exp\int_0^S 2(1-\zeta\rho)dS$，极限对 $m>0$ 正，在零点导数严格正。

含零的可行分支为相对开区间。大 $m$ 必使 $G$ 失正。取 $S=\tau/m,\ \zeta=\widehat\zeta/m$，在固定 $\tau$ 段且 $G\ge0$ 下，$\widehat\zeta_\tau\le\sqrt G\le C(1+\sqrt{\widehat\zeta})$。极限有 $n/m\to1,\ E\to2\tau$，$G\to4+2\widehat\zeta-12\tau^2$，且 $\widehat\zeta_\tau\le\sqrt{4+2\widehat\zeta}$，即 $\widehat\zeta\le2\tau+\tau^2/2$，矛盾。故右端 $m_*$ 有限。横截性排除端点轨道有限失正，又不能进入任何 $E\le1-b$ 的稳定尾部，遂由 $G\ge0$ 得 $E\to1$。

还需极限通量随 $m\uparrow m_*$ 趋一。令 $U=(1-E)_+$。当 $E$ 近一，$P(\rho)=0$ 给

$$
1-\zeta\rho=-\frac{1-E}{1+E}y+O(y^2+ne^{-2S}),\qquad
 U_S\le C(Uy+y^2+ne^{-2S})\quad(U>0).
$$

此时 $\rho-1\gtrsim y$，故 $-y_S\gtrsim y(U+y)$ 于 $U>0$。在端点轨道的某大 $S_0$，$U+y+ne^{-2S_0}$ 任意小，邻近轨道亦然。以后 $U$ 的正部增量至多 $C(y(S_0)+n(S_0)e^{-2S_0})$，上侧由 $G>0$ 限定，闭合 $E$ 近一的条件。令 $S_0$ 趋无穷即得所需极限。

## A.3　外侧的反向射击

仍取 $k=3$，从锥向初面置 $dz=-\zeta dS,\ y=\zeta^2-1$，则

$$
\begin{split}
 y_S&=2\zeta y F,\quad O_S=2O(\zeta\rho-1),\quad I_S=2I(\zeta\rho+1),\\
 \rho_S&=-\zeta(1-\rho^2+2E\rho)+(1+\zeta^2)C,\\
 2(\zeta-\rho)E+4\zeta I&=3y-(1-\rho^2).
 \end{split}
\tag{A.3}
$$

近平衡线 $(y,I,O)=(0,0,E_0)$ 取约束大根。固定 $E_0\in(0,1)$，模 $S$ 的平移，正轨道由参数

$$
B=c_i c_y^{-2/a},\qquad y\sim c_y e^{2aS},\quad I\sim c_i e^{4S}
                                \qquad(S\to-\infty)
$$

给定。确实写 $y=c_y e^{2aS+Y},\ I=c_i e^{4S+Z},\ O=E_0e^U$，从负无穷积分。$Y_S=O(y+I+|U|)$，$Z_S,U_S=O(y+I)$ 且后两者对 $U$ 的导数亦为 $O(y+I)$。在 $\sup e^{-bS}(|Y|+|Z|+K|U|)$、$0<b<2a$ 下，先取 $K$ 大，再把尾端取到充分负，得压缩。分别用 $c_y=1$ 和 $c_i=1$ 两个有界参数图，连续至另一系数为零，常数在 $E_0$ 的正紧区间上一致。

当 $0<B<\infty$，

$$
\rho-1=-\frac{3-E_0}{2(1+E_0)}y+o(y),\qquad (\log(I/O))_S=4 .
$$

故开始时 $-1<\rho<1$，只要能延拓就会在有限 $S_1$ 首达 $E=0$，此时 $E_S=-4I<0$。在 $\rho=1$，$\rho_S=E(\zeta-1)^2+2I(1+\zeta^2)>0$。在 $\rho=-1$ 亦严格正。故只需检测上边界，越出必横截。

在 $|\rho|\le1,\ E\ge0$ 中有一致界。由 (A.3)

$$
4\zeta I\le 3y,\qquad
             2(\zeta-1)C\le 3y\le1+2(\zeta+1)C .
$$

$\zeta$ 大时 $C\asymp\zeta$，$\rho_S\ge C(\zeta-1)^2-\zeta\gtrsim\zeta^3$，而 $|(\log\zeta)_S|\lesssim\zeta^2$。从大值一半最后一次升至该值需要的时间至少为其负二次幂的常数倍，$\rho$ 增量将超过二。因此 $\zeta,I$ 有界。在每段 $E\ge2$ 上 $F\le-E/2,\ y_S\le-2y,\ (\log O)_S\le y$，入口 $O=2+I$ 有界，故 $O$ 也有界。

当 $B=0$，$I=0$。约束多项式 $P(X)=X^2+2EX-1+3y-2\zeta E$ 有
$P(1/\zeta)=y(3-\zeta^{-2}-2E/\zeta)>0$ 于 $0<E<1,\ y>0$。开始时 $\rho<1/\zeta$，此后不能越过，$E$ 递减。若极限正，则任一极限轨道上 $\zeta\rho=1$，迫使 $y=0,\rho=1$，与附近 $y_S\gtrsim y$ 矛盾。故 $E\to0$，在 $-1+\epsilon\le\rho\le1-\epsilon$ 上晚期 $\rho_S\le-c_\epsilon$，且不能一直留在 $\rho$ 近一处，遂 $\rho\to-1,\ y\to0$。在此极限点附近置 $d=1+\rho$，有

$$
y_S\le-y,\quad O_S\le-3O,\quad d_S\le-d+C_1(O+y+d I),
                  \qquad |(\log I)_S|\le C_1(d+y)
$$

（最后一式取 $I>0$）。故小正 $B$ 的轨道由连续性进入该邻域，因 $I\le O$ 留在其中直到 $E=0$，这时 $\rho<0$。

当 $c_y=0,\ c_i=1$，有 $y=0,\ (\rho+E)^2=(1+E)^2+4I$，故有限负时间已在 $E>0$ 处有 $\rho>1$。大有限 $B$ 使 $\rho$ 在 $S_1$ 以前越过一。提前或同时越过一以及未越过而 $\rho(S_1)>0$ 的参数组成开集，未越过且 $\rho(S_1)<0$ 的组成另一开集。两者不交且非空，故有 $B$ 使 $E=\rho=0$ 同时成立且途中 $|\rho|<1$。

为与内侧连续匹配，需外侧本身的一条参数分支。在初面以 $W=-w|_\Sigma$ 为参数，状态唯一为

$$
\rho=0,\qquad O=I=\frac{W-1}{4\sqrt{1+W/3}},\qquad h_e=1/W.
\tag{A.4}
$$

沿增大的 $z$ 反向积分 (A.1)，在 $\rho+E=0$ 处直接用微分方程。近锥才改用代数大根。若 $E_0<1$，则 $y,I$ 指数衰减，$|\rho-1|+|(\log O)'|\lesssim y+I$。小复参数同样成立。由此可行的 $W$ 构成相对开集，极限 $E_{\rm out}(W)$ 实解析，尾部 $\rho<1$ 由首阶展开保持。$W=1$ 时有真空解 $\rho=\tanh(z-z_e),\ w=-{\rm sech}^2(z-z_e)$，$O=I=0$，其右邻域可行，$O/(W-1)$ 的锥上极限正。

在 $E_0$ 小时还有 $W-1\lesssim E_0$。在 $O\le\eta$ 区间有 $|\rho^2-1+3y|\lesssim\eta$。从锥出发 $\rho\ge1/\sqrt2$ 时 $y_S\gtrsim y$，$\int y\,dS$ 有界。进入 $|\rho|\le1/\sqrt2$ 后 $\rho_S\le-1/4$，至第一次 $\rho=0$ 的时间有界。由 $(\log O)_S\le y$ 得 $O\lesssim E_0$，闭合至第一次 $\rho=0$。其后在 $\rho\le0$ 时 $O$ 不增，每次 $\rho=0$ 处导数严格负，不可能再于 $E=0$ 时回到 $\rho=0$。故 (A.4) 给所求界。

由 $\zeta$ 一致有界，含真空端的分支有有限右端 $W_*>1$。若趋于右端时有子列的极限通量在 $(0,1)$ 内，则上述小、大 $B$ 的排除在该通量紧区间上一致，$B$ 留在正紧区间。由 $I/O$ 的公式，$S_1$ 有界。取极限得同样的射击条件，横截性排除中途接触 $\rho=\pm1$，于是分支仍可延伸。通量趋零又已由 $W-1\lesssim E_0$ 排除。故 $E_{\rm out}(W)\to1$。

*数值核对（不用于证明）。* 对 $k=3$ 直接积分 (A.1)，得 $m_*\approx0.967,\ W_*\approx1.549$。$m_*-m=10^{-2},10^{-4},10^{-6}$ 时 $E_{\rm in}\approx0.879,\,0.987,\,0.9987$，$W_*-W=10^{-2},10^{-4},10^{-6}$ 时 $E_{\rm out}\approx0.796,\,0.978,\,0.998$。沿途内侧 $\rho>1$，外侧 $0\le\rho<1$。解代回 (V,r) 坐标的径向方程 (B.1)、(B.2)，残差在差分误差以内。

## A.4　从单一角动量到光滑角谱

固定 $0\le m\le m_1<m_*$，$1\le W\le W_1<W_*$。取 $k=3+\epsilon u$，$d\nu_\epsilon(k)=\nu_0(u)^2du$，$\nu_0\in C_c^\infty(-1,1)$，在支集内部正，$\int\nu_0^2=1$。以下使两侧极限的横穿角形状都恰为 $\nu_\epsilon$，总幅度分别为实解析函数 $E_{\rm in}^\epsilon(m), E_{\rm out}^\epsilon(W)$，在上述紧区间 $C^1$ 趋于单点函数。

在 $[3-\epsilon,3+\epsilon]$ 上先任取概率测度 $\sigma$。内侧在各折返处规定 $dO=dI=(m/2)d\sigma$。当 $0<w\le k$ 时取

$$
S_k=\int_w^k\frac{\sqrt k\,dv}{2vF(v)\sqrt{k-v}},\quad
 Z_k=\int_w^k\frac{\rho(v)\,dv}{2vF(v)},\quad
 H_\pm=\tfrac12\exp(-2Z_k\pm2S_k).
$$

由 $dz=-dw/(2wF)$，$S_k,Z_k$ 就是从折返点起的 $\int dz/\zeta_k$ 和 $\int\rho\,dz$，故角方程给 $dO=mH_+d\sigma,\ dI=mH_-d\sigma$，$w>k$ 处为零。约束末行取大根，于是

$$
\begin{split}
 E&=m\int_{k\ge w} e^{-2Z_k}\sinh(2S_k)\,d\sigma,\\
 C_\zeta&=m\int_{k\ge w}\sqrt{1-w/k}\ e^{-2Z_k}\cosh(2S_k)\,d\sigma,\\
 \rho&=-E+\sqrt{E^2+1+w+2C_\zeta},\qquad F=\rho-E .
 \end{split}
\tag{A.5}
$$

在 $w>3+\epsilon$ 用平坦核。两核在折返点都消失。固定小 $w_b>0$，在 $w_b\le w\le3+\epsilon$ 以上述单点解 $F$ 正下界之半作自举。给定较大 $w$ 的历史，(A.5) 在长度 $d$ 的小区间内对 $(\rho,F)$ 的 Lipschitz 常数至多 $C\sqrt d$，分段压缩即可。对固定场，核 $(k-v)^{-1/2}{\bf1}_{v<k}$ 在 $k,k'$ 处的 $L^1_v$ 差至多 $4\sqrt{|k-k'|}$，故两被积函数在角窗上振幅 $O(\sqrt\epsilon)$。形状差为零质量，从核减常量，得到

$$
\|\rho-\widetilde\rho\|_\infty+\|F-\widetilde F\|_\infty
                      \le C\sqrt\epsilon\,\|\sigma-\widetilde\sigma\|_{\rm TV}.
\tag{A.6}
$$

与单点比较闭合 $F>0,\rho>1$。在 $w_b$，$H_\pm$ 同样满足 (A.6) 且角窗振幅 $O(\sqrt\epsilon)$。复参数及总质量一、总变差有界的局部复形状可用同样论证。

尾部以 $t=\log(w_b/|w|)$ 为参。方程成为

$$
\partial_t\log H_\pm=(\pm\zeta_k^{-1}-\rho)/F,\quad
 (\rho-1)(\rho+1+2E)=w+2(C_\zeta-E).
\tag{A.7}
$$

因 $H_+$ 在 $C_\zeta-E$ 中乘 $\zeta_k-1=O(w)$，有 $\rho-1=O(|w|+\sup|H_-|)$。在单点尾的邻域 $\operatorname{Re}[(1/\zeta_k+\rho)/F]\ge3/2$，所以 $\sup|H_-|\le B_0e^{-3t/2}=:B(t)$，$|\partial_t\log H_+|\lesssim |w|+B$。同一解关于 $k$ 的对数导数振幅为 $O(\epsilon |w|)$。两解间令 $u=\sup_k|\Delta\log H_+|,\ v=\sup_k|\Delta\log H_-|,\ d_*=\sqrt\epsilon\|\Delta\sigma\|_{\rm TV}$，对空质量方向也定义测试轨道。由 (A.7)

$$
\begin{split}
 u(t)&\lesssim d_*+\int_0^t [ (|w|+B)(u+d_*)+Bv]\,ds,\\
 v(t)&\lesssim d_*+\int_0^t [u+d_*+Bv]\,ds.
 \end{split}
$$

先得 $v(t)\lesssim(1+t)(d_*+\sup_{[0,t]}u)$，再用 $|w|+(1+t)B$ 可积得 $u\lesssim d_*$。这闭合 $F$ 下界，$(\rho-1)/w$ 由 (A.7) 保持正。$\mathcal H(k;\sigma)=H_+(\infty,k)$ 对实参数有正上下界，满足 (A.6) 并解析依赖振幅。零振幅时直接使用 $H_\pm$，无需作除法。

外侧在初面取

$$
dO=dI=\frac{W-1}{4\int\sqrt{1+W/k}\,d\sigma(k)}\,d\sigma(k).
$$

用 $(W-1)H_\pm$ 表示通量密度。先在固定 $z$ 段解 (A.1) 的微分方程，由于无折返、系数关于 $k$ 光滑，形状差代价为 $C\epsilon\|\Delta\sigma\|_{\rm TV}$。在末段 $F>0$ 处横截进入 $w=-w_b$，再如 (A.7) 处理，同样取得 $\mathcal H$ 的估计并保留 $|\rho|<1$。外侧无需 $w$ 全程单调。

内外分别解

$$
d\sigma=\frac{\mathcal H(k;\sigma)^{-1}\,d\nu_\epsilon(k)}
                     {\int\mathcal H(k';\sigma)^{-1}d\nu_\epsilon(k')} .
$$

右端在概率测度上按总变差的 Lipschitz 常数为 $O(\sqrt\epsilon)$，有唯一不动点。对复参数取总质量一且距 $\nu_\epsilon$ 固定小的闭球，利用 $\mathcal H$ 的角窗振幅保持此球并压缩。解析依赖和 Cauchy 估计给出所述 $C^1$ 收敛。

对每个正宽度取固定的稍大角区间，$\nu_\epsilon$ 在总变差中光滑依赖 $\epsilon$，故解随正宽度光滑。为核对折返区的光滑性，将 $w,k,v$ 同时平移 $b$，使 (A.5) 的积分域和平方根奇核不变。其余因子与目标形状 $\nu_\epsilon(k+b)$ 光滑依赖 $b$，尾部从平移后的截点起算。上述分段压缩及形状不动点给在连续函数与测度空间中的任意阶参数导数。由唯一性这是原解的平移，故 $\rho,F,\mathcal H$ 在正则区光滑，$\sigma$ 有光滑密度。应力中的可积奇核亦按同步平移处理。取有符号 $\zeta$ 为折返相空间变量，置 $v=k(1-t^2)$ 知 $S_k$ 延为光滑奇函数，$Z_k$ 为光滑偶函数，故两支拼成光滑分布。形状是光滑平方除以光滑正函数，能谱也可取光滑平方。

## A.5　锥上的匹配与检测区

取内外总通量也相等的剖面。$x$ 在锥上趋向正有限极限，乘外侧的公共长度常数使 $x_c$ 相同。由 (A.7)

$$
h_c=(1-\int k^{-1}dO|_{\mathcal F})/(1+E_0),\qquad
                     e^{\psi_c}h_c=2x_c .
$$

令 $P=p_r>0,\ q=L/(rP)$，则 $J=Vp_V+rp_r=rP[1-e^\psi(h+q^2)/(2x)]$。由 (A.2)

$$
\begin{split}
 q_o&=\frac{h(\sqrt k+\sqrt{k-w})}{1+\rho},\qquad
 q_i=\frac{h\,|w|}{(1+\rho)(\sqrt k+\sqrt{k-w})},\qquad
 |\partial_k q_\pm|=\frac{q_\pm}{2k\zeta_k},\\
 \Phi&=r^2\int P^3 f\,dP=\frac{O_k\ \text{或}\ I_k}{4\pi^2 q^4},\\
 M_j&=8\pi^2\int q^{j+1}\Phi\,dq
           =\int\frac{q_o^{j-2}dO+q_i^{j-2}dI}{k\zeta_k}.
 \end{split}
\tag{A.8}
$$

$O_k,I_k$ 为相对于 $dk$ 的密度，第二行用了 $|J|=rPq\sqrt k$。在锥上 $q_o=h_c\sqrt k$，在 $\Sigma$ 上 $q_o q_i=h_e$，$\Phi_i(h_e/q)=(q^2/h_e)^4\Phi_o(q)$。在初面

$$
M_2=\frac{W-1}{2}
        \frac{\int(k\sqrt{1+W/k})^{-1}d\sigma(k)}
             {\int\sqrt{1+W/k}\,d\sigma(k)} ,
$$

趋于单点值 $(W-1)/(2(W+3))$。角向的两支在初面均处于正的紧区间。

写 $p_*=2/a,\ d=|w|$。先由 (A.7) 得 $I=O(d^{3/2})$，$\rho-1=O(d),\ O-O_0=O(d),\ F-a=O(d)$。又

$$
w\partial_w\log I_k=(\rho+\zeta_k^{-1})/F=p_*+O(d),\qquad
 w\partial_w\log O_k=(\rho-\zeta_k^{-1})/F=O(d).
$$

在密度零点用未乘形状的 $H_\pm$。故 $I_k=d^{p_*}i(w,k)$，$i$ 及任意固定 $\partial_k,\ w\partial_w$ 导数有界，由方程和代数根逐阶得到。对剖面参数的导数可多出固定次的 $1+|\log d|$。

去掉 $I$，从共同的穿锥形状和 $x_c$ 解一条解析横穿解。此时 $\rho-1$ 可被 $w$ 整除，$\partial_w O_k$ 和 $x_w=-x(\rho-1)/(2wF)$ 的方程均正则。与实际作差，右端只多 $O(d^{p_*-1})$ 和光滑 Lipschitz 差。故 $O_k,\rho,x$ 及其上述加权导数与该解相差 $O(d^{p_*})$。$h,e^\psi$ 和横穿密度的差为 $O(d^{p_*-1})$。由于

$$
x_w(0)=-x_ch_c/(4a),\qquad
             \lim_{x\to x_c}\frac{x_c q_i}{|x-x_c|}=\frac a{\sqrt k},
$$

同样的比较可在 $y=x-x_c$ 中进行。$q_i/|y|$ 对 $k$ 的导数在固定紧段离零，故贴支 $\Phi_i$ 是 $|y|^{p_*-4}$ 乘 $y,q/|y|$ 的有界函数，关于角比和 $y\partial_y$ 的任意固定导数也有界。贴支 $M_j=O(|y|^{p_*+j-2})$。每次普通空间或方向微分至多损一幂。于是 $M_0,M_2$ 具有每个整数 $j<p_*-2$ 的匹配阶，角密度有每个 $j<p_*-4$ 的匹配阶。这里只在指数允许的范围内取普通导数。

取 $s_c=-\log V,\ Y_x=2e^\psi,\ Y(x_c)=0$，则

$$
V^{-2}g=-ds_c\,dY+G\,ds_c^2+x^2d\omega^2,\qquad
 G=e^\psi x(1-\rho)=-wx^2,\quad G_Y(0)=a.
\tag{A.9}
$$

从 (A.2) 看出，按 $\log V$ 推进的最大向外速度为 $x(\rho-1)/2$，锥旁线性化率为 $-a$，锥外严格负。锥内 $w$ 从无穷严格降至零，任一非径向零线至多一次折返，且折返简单。取 $x_0=x(w=2)$，它在折返外侧、锥内，沿 $x=x_0$ 的单位切向 $n$ 满足 $4\pi r^2T_{nn}=w^{-1}\int\zeta_k^{-1}dC>0$。无质量应力无迹，标曲率为零。由 $\rho>1$ 及轴极限 $x\rho\to1$，$\min_{[0,x_0]}(e^\psi h/2-x)>0$，故非平坦剖面均给出 (G2) 的输入。

## A.6　通往临界端的连通曲线

对单点函数 $f(m)=E_{\rm in}(m),\ g(W)=E_{\rm out}(W)$ 选共同正则值 $e_i\uparrow1$。两函数解析且不恒定，临界值至多可数。令 $m_i,W_i$ 为各自最后一次达到 $e_i$ 的参数。其后各自严格大于 $e_i$，在该处导数正。对相邻两个指标 $i,i+1$，取共同正则值 $b_i<1$，严格大于两函数在 $[0,m_{i+1}]$ 和 $[1,W_{i+1}]$ 上的最大值。令 $M_i^*,W_i^*$ 为各自首次达到 $b_i$ 的参数。

对 $l=i,i+1$，在矩形 $[m_l,M_i^*]\times[W_l,W_i^*]$ 上，$f-g$ 在下边和右边为正，在左边和上边为负，两个对角端点除外。其零集含联结这两个端点的道路。事实上同时临界的零点只有有限个，其余处是正则弧。在临界点分别作一元解析换元后为 $\pm X^r=\pm Y^s$，故孤立或有偶数条半弧，均可用整数幂解析参数化。除去这些点及角点的小邻域，剩余紧正则零集由有限弧和圆周组成。有限图中仅两个角点度数为奇，必在同一分支。依次正走和反走经共同高点的两条路，即得从 $e_i$ 到 $e_{i+1}$ 的道路，沿途通量均不低于 $e_i$。

每对矩形的端点均正则，由 A.4 的 $C^1$ 收敛，取角窗足够窄后端点和所有边界符号保持，适用同一论证。在相邻段共用的端点上保持 $E_0=e_{i+1}$，用隐函数定理随角窗收窄调节 $m,W$，各窗兼顾两个相邻端点即可。初始段从 $m=0,\ W=1$ 用同样的共同高点连接至第一个规定端点。可取 $m=\mu^2$，因 $f'(0),g'(1)>0$，$(W-1)/m$ 光滑正。各弧接头用无限阶平坦的单调重参数化，允许插入任意有限长度的恒定段。接头只向无限远累积。命题 A 得证。
