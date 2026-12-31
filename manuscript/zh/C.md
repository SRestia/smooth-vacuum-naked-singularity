# C　支集受限的守恒修正

**本章内容。** 后柱辅助内区中散度算子 $L_*$ 的保支、时间因果右逆（$L^2\to H^1$），及真实度规上的精确 Bianchi 恒等式与规范传播。

**所用结论。** B.1 的径向约束，B.6 的切片，B.7 的参考 $b_*$、$D_0$、$D_*$，D.4–D.5 的内部脉冲，G.2 的支集间隔。

后柱用 B.7 中的球对称物理参考 $m=e^{2t}b_*$。本章构造

$$
L_*D=e^{2t}\nabla_m^a(\mathfrak t_m D)_{a\nu}
$$

的右逆。$D$ 为协变对称二张量，$\mathfrak t_m$ 表迹反转。还将说明在真实度规上如何用这一固定右逆得到正确的 Bianchi 恒等式。时间因果在此表示只读截至当时的输入，允许在较早片上读取整个内环。距实际零锥的余量另由 G.2 控制。

## C.1　空间片上的三个障碍

在配准球坐标用 $r$ 表径向标号，$y$ 递增且在参考锥上为零。取

$$
\mathcal A_t=\{r\ge r_{\rm in}(t),\quad y\le-\rho(t)\},
                         \qquad \rho=N^{-1/4}.
$$

内墙在 B.7 的平坦真空核内，取充分小的正半径。换段时在共用的冻结带内缓慢移动内墙。固定一小壳 $[r_1,r_2]$ 始终位于两墙之间，必要时缩小内半径。可取内球代替内环，此时省略内墙。强段的 $\mathcal A_t$ 含首次出现物质的冻结球及其内外一小段，$N$ 门槛取得充分大。启动阶段另述。

令 $Y$ 为时空向量，$B$ 为 $m$ 斜自伴随的时空端同态。对空间片上切向 $U$ 考察 Killing 延拓联络

$$
\nabla_UY=BU,\qquad \nabla_U B=R_m(U,Y).
\tag{C.1}
$$

**引理 C.1。** 在冻结剖面的一张 $t$ 片上，任一含上述物质起始球及内外小邻域的连通开环带上，(C.1) 的平行截面恰为三个旋转场的喷射所张。在充分接近的球对称实际参考上也成立。

**证明。** 对两空间切向 $U,W$ 交换第二式，用微分 Bianchi 得

$$
(\nabla_Y R_m)(U,W)+[R_m(U,W),B]+R_m(BU,W)+R_m(U,BW)=0 .
$$

取正交单位角向 $U,W$，作用于 $W$ 再与 $U$ 缩并。球对称翘曲积曲率中含三个角指标和一个商指标的分量为零，角平面内斜自伴随转动也不改变截面曲率。故 $Y\kappa=0$，其中记 $R$ 为面积半径，

$$
\kappa=\frac{1-|\nabla R|_m^2}{R^2}=e^{-2\tau}q(x),\qquad
                 x=R/V,\quad \tau=\log V,\quad q=(1-h)/x^2 .
$$

这个缩并仅用片内两次微分。

设 $x_0$ 为平坦核外的首次物质半径。平坦核中 $x=e^{-z}\sinh z=(1-e^{-2z})/2$，故 $0<x_0<1/2$。由 (B.1) 的 $[x(1-h)]'=hM_0+M_2$ 及光滑正宽角窗，$q$ 在 $x_0$ 无限阶消失，紧邻其右严格为正。沿片上每根半径有 $q'(x)Yx=2q(x)Y\tau$。若 $Yx$ 在 $x_0$ 非零或仅简单零，则右侧 $|(\log q)'|\le C/(x-x_0)$，积分给 $q\ge c(x-x_0)^C$，矛盾。因此

$$
Yx=0,\qquad \partial_x|_{t,\omega}(Yx)=0
                                     \quad\text{于 }x_0 .
\tag{C.2}
$$

平坦侧取惯性坐标 $T=V-R,\ \mathbf X=R\omega$。由 (C.1)，$B$ 为常值，$Y-B(T,\mathbf X)$ 也沿片常值，故

$$
YT=a^0+\beta\cdot\mathbf X,\qquad
 Y\mathbf X=\mathbf a+T\beta+\Omega\mathbf X,\qquad \Omega^t=-\Omega.
$$

此时 $Yx=V^{-1}((1-x)\omega\cdot\mathbf a-xa^0)+(1-2x)\omega\cdot\beta$。冻结的 B.6 片上 $V=C_t/f(x)$，故 $V'/V=b_1(x)$。(C.2) 先给 $a^0=0,\ \mathbf a=-V_0(1-2x_0)\beta/(1-x_0)$，再给

$$
[(1-2x_0)b_1(x_0)-(1-x_0)^{-1}]\omega\cdot\beta=0 .
$$

因 $0<b_1(x)\le(1-x)^{-1}$ 于 $0<x<1/2$，括号严格负，$\mathbf a=\beta=0$。只余旋转，即十维初值空间中恰有七维被排除。沿片内路径的唯一性给出全环带的结论。

固定锚点。闭路平移的共同不动空间就是片内平行截面的初值空间，由路径无关延拓即知。故可取有限条片内闭路，使其平移减恒等的堆叠矩阵秩为七。锚点小移动和时空 $C^2$ 小扰动保持某七阶子式非零，球对称仍保三旋转，故秩仍为七。按紧族取有限覆盖，所有常数在去掉当前物理常数尺度后计算。证毕。

## C.2　右逆的构造

记 $dV_{b_*}=v(t,r)\,dt\,dr\,d\omega$，
$A^{\mu\nu}=\sqrt{|\det m|}(\mathfrak t_m D)^{\mu\nu}$。$L_*D=f$ 等价于

$$
\partial_\mu A^{\mu\nu}+\Gamma_m^\nu{}_{\mu\lambda}A^{\mu\lambda}
                   =F^\nu=\sqrt{|\det b_*|}\,b_*^{\nu\alpha}f_\alpha .
\tag{C.3}
$$

换回 $D$ 只涉及 $b_*$ 的代数运算。以 $mY$ 测试，弱式为

$$
\int e^{2t} f(Y)dV_{b_*}=-\int A:E,\qquad
                             E=\tfrac12\mathcal L_Ym .
\tag{C.4}
$$

### 近对角积分

在每个源点 $z$ 选一开簇未来类时初速 $V=(1,w)$，靠墙时严格指向环带内，径向分速相对墙有固定正余量。外墙速度为 $O_i(\rho|\partial_t\log N|)$，锥旁固定开带可选严格向内的速度。内墙位于平坦核，选严格向外的速度。中间用有限覆盖，分割只在固定宽度上进行。取速度权 $a(z,w)$ 线性依赖 $F(z)$，使 $\int V a\,dw=F(z)$。例如用光滑非负小簇权 $\chi$ 和 $\chi V^t(\int\chi V V^t)^{-1}F$，Gram 因方向开集而可逆。

令 $X(z,w,u)$ 为对应的仿射测地线，$\chi_0=1$ 于 $[0,u_0]$，$\chi_0=0$ 于 $[2u_0,\infty)$，取

$$
A_1^{\mu\nu}=\iiint\chi_0(u)a(z,w)\dot X^\mu\dot X^\nu
                                      \delta_{X(z,w,u)}\,du\,dw\,dz.
$$

对检验一形式沿 $u$ 分部，联络项因测地线方程抵消，$u=0$ 给 $F$。换回协变张量得

$$
L_*R_1f=f-Sf .
\tag{C.5}
$$

误差核用 $-\chi_0'\dot X$ 代替 $\chi_0\dot X\dot X$。因 $X=z+u(1,w)+O_i(u^2)$，取 $u_0$ 足够小使 $(u,w)\mapsto X$ 的 Jacobian 为 $u^3$ 乘非零光滑因子，时间严格增加，近墙段保持相对分速，远墙段不触墙。于是 $R_1$ 保支，$S$ 是严格正延迟的光滑核，其像离两墙均有固定正距。固定段内常数与 $N$ 无关，交接可用相邻两个短长度中较小者。核可在稍扩的源区光滑定义，估计时将输入按环外零延拓，不对核作硬截断。

### 光滑误差的逐片修正

先设 $g$ 光滑，支离两墙有余量，且每个时刻满足

$$
\int g(K_l)v\,dr\,d\omega=0,\qquad l=1,2,3,
$$

其中 $K_l$ 为三个标准旋转。对任意检验场 $Y$ 取 $B=(\nabla Y)_{\rm skew}$。沿每条片内路径，$jY=(Y,B)$ 满足 (C.1) 加上两个非齐次项

$$
E^\sharp U,\qquad
 m(\text{第二项}(W),Z)=(\nabla_W E)(U,Z)-(\nabla_Z E)(U,W).
$$

直接交换两次导数即得，$W,Z$ 可有时间分量。沿引理 C.1 的有限闭路积分，用秩七矩阵在旋转喷射补空间上的左逆，把锚点 $z$ 的 $jY(z)$ 表为旋转喷射的线性组合加上 $E,\nabla E$ 沿闭路的加权积分。再沿路径传到终点 $x'$，齐次部分变为同样系数的 $jK_l(x')$。对每个目标球均使用同一个锚点平均，故齐次系数不依赖 $x'$，与 $g$ 配对后消失。

具体地，在片内直角图将锚点以小球中的光滑归一密度平均，闭路随锚点平移。对每个目标小球固定从 $z_0$ 至 $x'_0$ 的路径，加上 $(1-\theta)(z-z_0)+\theta(x'-x'_0)$，$0\le\theta\le1$。路径前半段换锚点变量，后半段换终点变量，Jacobian 分别为 $(1-\theta)^3,\theta^3$，均有正下界。以有限分割覆盖 $g$ 的允许支集，路径及其小扰动留在有余量的环内。故 (C.4) 左边的片积分为 $E,\nabla E$ 对两个光滑紧支密度的配对，密度线性依赖 $g$。以 $e^{-2t}E,e^{-2t}\nabla E$ 表示延拓式时与 (C.4) 的尺度因子抵消。不同秩邻域可在这两个密度上作时间分割。作时空积分，对 $\nabla E$ 分部一次，将所获 $E$ 系数的负值作为 $A$，按 (C.3) 得

$$
L_*\mathcal Cg=g .
\tag{C.6}
$$

它只读当下的 $g,\partial_t g$ 和有限阶参考喷流，时间支集不扩张。此算子只用于光滑误差。作 $O(3)$ 平均可以保持等变性。

### 三个旋转矩

取 $\psi\in C_c^\infty((r_1,r_2))$，$\int\psi\,dr=1$，记 $\eta$ 为单位球度规。强段先令 $G=Sf$，取

$$
\begin{split}
    p_{l,A}&=\frac{3}{8\pi}\frac{\psi(r)}{v}\eta_{AB}K_l^B,
                         \qquad p_{l,t}=p_{l,r}=0,\\
    m_l(t)&=\int G(K_l)v\,dr\,d\omega,\qquad G_0=G-\sum_l m_l p_l,\\
    Z_l(t)&=\int_{-\infty}^t e^{-2(t-s)}m_l(s)\,ds .
 \end{split}
\tag{C.7}
$$

因 $\int\eta(K_l,K_j)d\omega=(8\pi/3)\delta_{lj}$，$G_0$ 符合 (C.6)。定义无迹对称张量 $T$，纯块为零，仅有

$$
T_{aA}=\frac{3}{8\pi}\frac{(b_*)_{at}}{v}\psi(r)
                     \sum_l Z_l(t)\eta_{AB}K_l^B,\qquad a=t,r .
$$

升首指标得 $T^r{}_A=0$，$\sqrt{|\det m|}T^t{}_A=(3/8\pi)e^{2t}\sqrt{\det\eta}\,\psi\sum_l Z_l\eta_{AB}K_l^B$。散度中 $(\partial_\nu m_{\alpha\beta})T^{\alpha\beta}=0$，商方向分量由球面旋转无散而为零。故由 $Z_l'+2Z_l=m_l$ 有 $L_*T=\sum_l m_l p_l$，包括参考有径时交叉项及径向漂移的情形。取

$$
\mathcal Rf=R_1 f+\mathcal C G_0+T .
\tag{C.8}
$$

由 (C.5)–(C.7) 得 $L_*\mathcal Rf=f$。

平坦及有限缓升阶段可能有更多 Killing 场。取光滑时间权 $\lambda$，在取得秩七余量以前为零，进入强段后转为一。将 (C.8) 中 $R_1f$ 换为 $R_1F_1$，并在 (C.7) 改用

$$
F_1=(I-(1-\lambda)S)^{-1}f,\qquad G=\lambda S F_1 .
$$

有限启动中 $S$ 有正延迟下界，故展开只有有限项。$F_1-S F_1=f-G$ 保证精确右逆。切换后，除固定长度的近期输入外，只需 (C.7) 的三个实数。

在一个强段中若 $f$ 紧时支且 $\int e^{2t} f(K_l)dV_{b_*}=0$，则因 $R_1 f$ 紧时支，用 (C.4) 得 $\int e^{2t}m_l(t)dt=0$。因此 $G$ 结束后 $Z_l$ 也为零。取短核长度小于预留空档即得 D.4 所需紧时修正。对已在内环的模板 $d$，$d-\mathcal R L_*d$ 给同类守恒模板，三矩条件自动成立。若用完整内球，轴旁用直角图，路径允许穿轴，秩仍由同一小环给出。对支离锥至少 $\delta$ 的输入，近墙方向可保持该距离（$\delta$ 足够小时），延迟项支在固定内球，常数不因 $\delta\downarrow0$ 发散。

## C.3　映射估计

在固定坐标图中，近核可写为

$$
R_1 f(t,x)=\int_0^\infty A_{t,h} f(t-h)\,dh,\qquad
 A_{t,h}u(x)=\int k(t,x,h,w)u(x-hw)\,dw .
$$

$k$ 关于 $w,h$ 有一致紧支，光滑至 $h=0$ 的右侧。这由仿射参数换到时间差，再从初速换到空间位移除以时间差得到。时间导数有唯一的当前项

$$
\partial_tR_1 f=A_{t,0}f(t)+
                     \int_0^\infty[(\partial_t+\partial_h)A_{t,h}]f(t-h)dh .
$$

$A_{t,0}$ 是光滑乘子。记 $I_j=[j,j+1]$，$P_B$ 为二进空间频带，$B\ge1$。对 $2\le p\le\infty,\ q=2,\infty$ 和任意预定 $M$，

$$
\begin{split}
 B\|P_B R_1 f\|_{L_t^qL_x^p(I_j)}
     +\|P_B\partial_{t,x}R_1 f\|_{L_t^qL_x^p(I_j)}
 \le C_{j,M}\sum_{j-C\le k\le j}\sum_{B'}
    \min(B/B',B'/B)^M\|P_{B'}f\|_{L_t^qL_x^p(I_k)}.
 \end{split}
\tag{C.9}
$$

事实上输入 $B'$ 上符号为 $\int k e^{-ihw\cdot\xi}dw$。带尺度频率导数和慢变量导数以 $C_M(1+hB')^{-M}$ 控制，一次空间或 $\partial_t+\partial_h$ 导数至多再乘 $C B'$。由频带核的 $L^1$ 界及时间积分得 $1/B'$ 增益。非相邻时慢变量必须含频率 $\gtrsim\max(B,B')$，多取几阶降幅即得频比。低块 $B'=1$ 只用 $h$ 紧支。取 $p=q=2$ 平方和即 $L^2\to H^1$。固定 $h,w$ 交换 $l$ 个时空导数再用零阶估计，得 $H^l\to H^{l+1}$，只多用固定阶的参考系数。对部分终窗在过去时移式中交换，初值以前输入为零，内部各子窗保留已完成的历史。

$S$ 的严格延迟核可将输出导数打在光滑核上。(C.6) 中的平均及分部一次也保持此性质。有限启动增加的 $R_1(F_1-f)$ 每项含一次 $S$，可同样处理。旋转项由 $Z_l'=m_l-2Z_l$ 控制近史，早于近窗的输入只贡献齐次尾。因而对某些只读相应段的常数有

$$
\begin{split}
 \|\mathcal R f\|_{H^{l+1}(I_j)}
   &\le C_{j,l}\sum_{k\le j}e^{-2(j-k)}C_{k,l}\|f\|_{H^l(I_k)},\\
 \|T_{\rm far}\|_{C^l(I_j)}
   &\le C_{j,l}\sum_{k\le j}e^{-2(j-k)}C_{k,0}\|f\|_{L^2(I_k)}.
 \end{split}
\tag{C.10}
$$

(C.9) 对整核也成立，将时间求和改为 (C.10) 的两端常数和指数核即可。此时对 $S$ 的输入核及 $T$ 的输出核分别分部。对旧史按输入窗分割，时间导数不打在硬截断上。上述常数不含沿途所有阶段的乘积，有限启动只计一次。

## C.4　真实散度与规范传播

写 $g=e^{2t}\tilde b=m+h$，本节 $h$ 为物理变分。令

$$
C^m_\nu(g)=g_{\nu\rho}g^{ab}(\Gamma(g)-\Gamma(m))^\rho{}_{ab},\qquad
 B_m(h)_\nu=m^{ab}\vartheta_a(h_{b\nu}-\tfrac12 m_{b\nu}\operatorname{tr}_m h).
$$

取 D.4–D.5 的内部脉冲 $d_j,W_j$，给定一个过去积分规范项 $J$，它在初面为零，随后由高频方程指定。置

$$
\begin{gathered}
 D=D_*+\sum_j u_jd_j,\qquad W=\sum_j u_j W_j,\\
 V=B_m(h)+J+W,\qquad F=C^m(g)-V,\\
 \operatorname{Ric}(g)-(\nabla^m+\vartheta)_{(a}F_{b)}=\mathscr D_{ab},\qquad \mathscr D=D+U .
 \end{gathered}
\tag{C.11}
$$

前侧取 $D=W=U=0$。对任意协变对称张量 $H$ 定义

$$
\begin{split}
 (LH)_\nu&=\tilde b^{ab}\left(\nabla^m_aH_{b\nu}
                          -\tfrac12\nabla^m_\nu H_{ab}-V_a H_{b\nu}\right),\\
 f+(L-L_*)\mathcal R f&=-LD,\qquad U=\mathcal R f .
 \end{split}
\tag{C.12}
$$

有精确恒等式

$$
e^{2t}\nabla_g^a(\mathfrak t_g H)_{a\nu}
                       =(LH)_\nu-\tilde b^{ab}F_a H_{b\nu}.
\tag{C.13}
$$

将 $\nabla^g$ 换成 $\nabla^m$，自由指标上的联络差和迹反转所生联络差相消，余下缩并等于 $C^m(g)$。故 (C.12) 的系数只读度规值及 $V$，其中没有裸的度规导数和 $J$ 的导数。

令 $J=J_c+J_r$。只需 $\|e^{-2t}h\|_\infty+\|J_c\|_\infty+|u|+\|J_r\|_{L^\infty_tL^3_x}$ 按段充分小。由三维 $H^1_x\subset L^6_x$，$L-L_*$ 从 $H^1_{t,x}$ 到 $L^2_{t,x}$ 的范数 $\delta_j$ 小。令 $C_j\ge1$ 控制 (C.10) 的低阶常数，$Y_j=C_j\|f\|_{L^2(I_j)}$。则

$$
Y_j\le C_j\|LD\|_{L^2(I_j)}
                        +C_j^2\delta_j\sum_{k\le j}e^{-2(j-k)}Y_k .
$$

对固定 $1<\sigma<2$ 取 $C_j^2\delta_j<(1-e^{-(2-\sigma)})/2$。以 $e^{\sigma(j-k)}$ 共轭后的非负核行和小于 $1/2$，Neumann 逆存在，回到原权得

$$
\|f\|_{L^2(I_j)}+\|U\|_{H^1(I_j)}
        \le C_j'\sum_{k\le j}e^{-\sigma(j-k)} C_k'\|LD\|_{L^2(I_k)} .
\tag{C.14}
$$

对每一部分末窗使用同一估计，故时间因果性保持。每次迭代保内环支集。若数据和度规光滑，交换任意阶导数时唯一含全部同阶未知的项为 $(L-L_*)R_1\partial^\alpha f$，用同一小系数吸收，其余含低阶输入和光滑核。晚期读取旧史按 (C.10) 第二行。因而无需随高阶改变右逆或低阶小性。

由 $L\mathscr D=0$，(C.11) 迹反转取真散度，(C.13) 给 $F$ 的局部齐次线性波，主部为 $\Box_gF/2$。余项是已知系数乘 $F,\nabla F$。初面上 $D=W=U=J=0$。给定几何数据与 lapse、shift，按 $C^m(g)=B_m(h)$ 解出四个法向速度，在法向正交标架的 $00,0i$ 主系数分别为 $-1/2,-1$。由于 $F$ 及其切向导数为零，真空四约束及 (D.8) 的同一法向计算给 $\nabla_n F=0$。有限截断的平坦起步亦同。可知在相应的光滑发展上

$$
F=0,\qquad \operatorname{Ric}(g)=\mathscr D,\qquad
                      \nabla_g^a(\mathfrak t_g\mathscr D)_{a\nu}=0.
\tag{C.15}
$$

这里 $J$ 可依赖历史，已整体并入 $F$。外侧真空性来自 $\mathscr D$ 的支集与 G.2 的严格间隔。非局部内源本身只具有上述时间因果性。
