# G　从穿孔内区到未来零无穷

**本章内容。** 两座球柱若满足 (G1)–(G4)，则存在主定理所求的光滑强渐近平坦真空初值，其未来零无穷不完备。

**所用结论。** 无。(G1)–(G4) 由 F16 验证。外引 Gibbons–Solodukhin 小菱形展开、Bernal–Sánchez 定理 1.1、ZHV 定理 2、HVZ 定理 2、CCT 定理 5.3。

本章给出一个内区的充分条件。这里的假设包括一段完整的演化，单有一列高频初值还不能使用本章。时空号差为 $(-+++)$，零和类时称为因果，所有时间方向均按物理度规约定。曲率取 $[\nabla_a,\nabla_b]V^c=R^c{}_{dab}V^d$。

## G.1　要证明的几何命题

按 Shlapentokh-Rothman [2025, pp. 383, 405](https://comptes-rendus.academie-sciences.fr/mecanique/item/10.5802/crmeca.sp.1.pdf#page=157)，强渐近平坦要求在每个端有

$$
h_{ij}=(1+2M/r)\delta_{ij}+o_4(r^{-3/2}),\qquad
 k_{ij}=o_3(r^{-5/2}).
$$

下标表示可以逐阶微分，每阶再得一个逆径向幂。取最大整体双曲发展中的一张出射零超曲面 $\mathcal C$，其几何渐近标准 Minkowski 锥，且出射仿射切向 $L$ 的母线未来完整。沿母线平行搬运一个未来横向零场 $\underline L$，记 $A(z)$ 为从 $z$ 以 $\underline L(z)$ 出发的零测地线的最大未来仿射长度。该文定义 1.2 要求每根母线 $p(s)$ 均有 $A(p(s))\to\infty$。以下要在同一根母线上使它有界。

用下列方式描述局部输入。两座柱的空间均为闭三球，时间 $-\infty<t<t_{\rm out}$，有光滑 Lorentz 度规和光滑中心。每片为类空，柱壁严格类空，所有朝 $t$ 增大的因果方向在壁上均指向柱的内部。两柱分别称前柱和后柱，在前柱 $t$ 增大指向物理过去，在后柱指向物理未来。每个有限闭时间段均有光滑非退化的稍大坐标邻域。下列要求只在深端到指定的一个浅端为止。

**(G1) 穿孔面。** 两壁按递增的半径 $r_e$ 和角标识别为 $\Sigma$，$r_e\to0$ 当 $t\to-\infty$。按各自推进方向计算的初值为 $(q,k)$ 和 $(q,-k)$。前柱处处真空，后柱在壁旁真空。允许后柱深处有辅助源。

**(G2) 前柱。** 有径向参考图 $(V,r,\omega)$，$r_e(V)=Vx_e(V)$ 严格递增，$\log V$ 在壁上取遍一个左半轴，每个紧参数段内可由正则的中心图补全。参考度规为

$$
m=-e^{2\psi}h\,dV^2+2e^\psi dV\,dr+r^2 d\omega^2,\qquad h>0.
\tag{G.1}
$$

轴 $r=0$ 是实际类时线。轴和壁的深端均对应 $V\downarrow0$。从每个足够深的壁点向物理过去取 $V_e\le V\le 2V_e$，固定角标，$r=r_e(V_e)(2-V/V_e)$，要求该路在真度规中类时。此路的参考斜率严格小于 $e^\psi h/2$，故只需在有限比例环上取相应的 $C^0$ 精度。

存在趋深的时间段，其上按常数重标后，实际度规在给定有限个盒中可取到下述精度。第 $j$ 段的参照为一个球对称位似解 (G.1)，$\psi,h$ 只依赖 $x=r/V$，有 $0<x_0<x_e$ 使

$$
\min_{0\le x\le x_0}(e^\psi h/2-x)>0 .
$$

在 $x=x_0$ 的一个光滑点标曲率为零，沿该位似线的单位切向 $e$ 满足 $\operatorname{Ric}_m(e,e)>0$。每段只需由本段参照决定的有限长度和严格正的 $C^0$ 误差容许值，见 G.2。时钟 $t$ 在这些盒上为同向的严格时间，可用放大的固定盒和其中一致的光速界。允许精度随 $j$ 变差或趋零。

**(G3) 后柱。** 在壁内用径向坐标 $y$，参考外零锥为 $y=0$，壁为 $y=y_e>0$。归一使 $y_e$ 有界，锥带与中心分离。实际非真空部分在 $y\le-c_j N(t)^{-1/4}$，其中 $N$ 随 $t$ 不增，向深端趋于无穷大。$c_j>0$ 和下文的常数均可依赖所在的扩大紧段。参考出向最大坐标速度 $u_*(t,y)$ 在 $y=0$ 消失，$u_{*,y}(t,0)<0$，其外严格负。选 $0<\lambda(t)\le1$，$\int_{-\infty}^t\lambda=\infty$，使 $u_*(t,-d)\ge2\lambda(t)d$ 对小 $d>0$ 成立。实际相对参考的锥带 $C^0$ 差记为 $H(t)$。因类空时间及径向根简单，带内真实最大向外速度和固定角径向向外速度均与 $u_*$ 相差至多 $C(t)H(t)$。缩小 $\lambda$ 并在带外取足够小的逐段误差，可要求沿一切真实因果弧

$$
(y_+)'\le-\lambda y_++C H,\qquad y_+=\max(y,0).
\tag{G.2}
$$

此处导数按后柱时间。要求单位窗 $I$ 上 $\int_I H\le C_j(\min_I N)^{-.49}$，$H=o_j(1)$。频率门槛取大使每个此类窗上 $\int_I 2CH\le(\inf_I\lambda)(\min_I N)^{-.44}$，并使 $4N^{-.44}$ 落在上述小带且小于 $c_jN^{-1/4}$。

**(G4) 一次观测。** 在一个固定时间段的锥带上，球参考度规 $m$ 的坐标球外膨胀有严格正下界。用本段固定单位，令 $N$ 此处表示段上最小频率，$g=m+a+b$。$\partial$ 含全部坐标方向，$\partial_x$ 只含空间，$\|\cdot\|_\infty$ 在空间取。要求

$$
\begin{split}
 \|a\|_{C^1}&\lesssim N^{-.49},\qquad
 \|b\|_{L^\infty_{t,x}}\lesssim N^{-.29},\qquad
 \|b\|_{L^1_tL^\infty_x}\lesssim N^{-.79},\\
 \|\partial g\|_{L^2_tL^\infty_x}&\lesssim N^{.21},\qquad
 \|\partial_x\partial g\|_{L^2_tL^\infty_x}\lesssim N^{1.22}.
\end{split}
\tag{G.3}
$$

要求 $N$ 大于依赖本段和所示常数的固定门槛。整个后柱在这里光滑，包括辅助源所在侧。该光滑范数无需随 $N$ 一致。

**定理 G。** 若 (G1)–(G4) 成立，则在 $\mathbb R^3$ 上有 $C^\infty$、完备、单端、强渐近平坦的真空数据。其光滑最大整体双曲发展有上面的 $\mathcal C$ 和它的一根固定母线 $p$，使对每个上述平行的 $\underline L$ 都有

$$
\sup_{s\ge s_0} A(p(s))<\infty .
$$

每条相应横向光线在结束以前都收到同一条无共同未来事件的类时链上任意晚的信号。链的端点障碍在保持这些菱形的 $C^2$ 整体双曲扩张中仍成立。

证明分为内区、外膨胀、共形带与外端、Cauchy 拼合四步，最后估计寿命。全部辅助源将在截取内区时去掉。

## G.2　类时链与后柱的因果边界

### 小菱形判据

对 $p\ll q$ 记 $D(p,q)=J^+(p)\cap J^-(q)$，$d=d(p,q)$ 为最大固有时，置

$$
b(p,q)=\frac{24\,\mathrm{vol}\,D(p,q)}{\pi d^4}-1.
$$

此量在常数重标和同时翻转时间及端点时不变。若

$$
p_1\ll q_1\ll p_2\ll q_2\ll\cdots
$$

有共同未来事件，在 $C^2$ 整体双曲时空中必有

$$
\sum_i\sqrt{|b(p_i,q_i)|}<\infty .
\tag{G.4}
$$

事实上各菱形在同一紧菱形 $K$ 中。取时间微分类时的时间函数 $T$，沿因果曲线的背景长度至多为 $C_K\Delta T$。令 $\ell=T(q)-T(p)$。当 $\ell$ 充分小时，各因果连接都在共同的凸正规邻域内，写 $q=\exp_p(de_0)$。取一致有界的局部正交标架 $E$ 和经一次 Lorentz 推动所得的 $e$，令 $\Gamma=-g(e_0,E_0)$。有 $d\Gamma\le C_K\ell$，由初速度的背景范数与短测地弧背景长度可比即知。

在 $|X|\le 10$ 取 $\exp_p(d X^\mu e_\mu)$ 为坐标，度规乘 $d^{-2}$。沿径向测地线平行搬运两个标架，$E$ 仍一致有界。推动在二向量上的算子范数为 $O(\Gamma)$，所以曲率在 $e$ 标架中的分量为 $O_K(\Gamma^2)$。积分 Jacobi 方程给重标度规 $\eta+O_K(d^2\Gamma^2)=\eta+O_K(\ell^2)$。这个估计对近零分离的端点仍然一致。从 $(1,0)$ 沿因果连接回溯，首次离图以前 $X^0\le1$，而点在原凸邻域内属于 $p$ 的因果未来，故 $|\vec X|\le X^0$，排除了离图。由光速 $1\pm C_K\ell^2$ 的平直菱形夹逼和体积元估计得 $|b|\le C_K\ell^2$。求和即得 (G.4)。

另一方面，光滑度规下取沿单位类时方向 $e$ 的相近两端点，有

$$
b=d^2\left(\frac{\operatorname{Ric}(e,e)}{30}
                       -\frac{\operatorname{Scal}}{180}\right)+O(d^3).
\tag{G.5}
$$

参见 Gibbons–Solodukhin [*The geometry of small causal diamonds*](https://arxiv.org/abs/hep-th/0703098)。也可在首端正规坐标下使末端为 $(d,0)$。末端过去锥的半径为 $(d-X^0)(1+d^2R(\omega,e,\omega,e)/6+O(d^3))$，由将正规坐标二次项沿连至末端的线段积分取得。边界给相对体积修正 $d^2\operatorname{Ric}(e,e)/12$，体积元的二次项 $-\operatorname{Ric}_{ab}X^aX^b/6$ 在平直菱形上用 $\langle(X^0)^2\rangle=4d^2/15,\ \langle(X^i)^2\rangle=d^2/30$。相加得 (G.5)。沿给定光滑类时曲线取端点时，测地初速方向的 $O(d)$ 偏差不改变二次项。

在 (G2) 的每个参照解中固定足够小的两端点，取到 $b>2b_j>0$。此后仅需 $C^0$ 逼近。在稍大的盒中用 $m\pm\epsilon\,dt^2$ 夹住光锥和因果向量上的固有时。两个比较菱形均在小凸邻域内，其体积及距离趋于参考值，边界为零测集。先把端点时间差取到乘光速界仍小于盒的余距，就没有绕行出盒的因果连接。因此实际 $b\ge b_j$。

按 $V$ 增加取朝 $x_0$ 的径向路 $dx/d\log V=\tfrac12\min_{[0,x_0]}(e^\psi h/2-x)$，在 $x=x_0$ 走过该菱形的两端点，再取负的 $dr/dV$ 回轴。这条路由 $dr/dV<e^\psi h/2$ 严格类时，实际度规中保留严格余量。反转次序即合物理定向。第 $j$ 段留出 $\lceil b_j^{-1/2}\rceil$ 个有间隙的位似复制，每个复制只费有限对数长度。这指定了 (G2) 所需盒、精度及长度。经轴连接得到

$$
p_1\ll q_1\ll p_2\ll q_2\ll\cdots,\qquad
                        \sum_i\sqrt{|b(p_i,q_i)|}=\infty .
\tag{G.6}
$$

从后柱不能返回前柱，故接合后前柱各菱形不变。由轴和 (G2) 中由壁至轴的路，对每个固定的 $i$，$q_i$ 严格早于一切充分深的壁点。

### 取出真空域

在整个后柱中令 $J$ 为所有从 $t=-\infty$ 来的因果弧的末点集，$E=J^c$。在任意闭时间段上，空间紧和光速有界给出极限曲线，取对角子列知 $J$ 闭。它向未来因果封闭，且不触及严格入流的壁。每个 $\partial J$ 点有一条过去延伸到 $t=-\infty$ 的边界母线。确实，给出该点的弧上先前各点必在边界，由局部非时序性即得零测地线。在 $E$ 内向过去走必达壁，对固定出发点甚至有共同的有限时间下限，否则极限曲线将给出它属于 $J$。

令

$$
d_0(t)=\int_{-\infty}^t e^{-\int_s^t\lambda(\tau)d\tau}
             (2 C H+\lambda N^{-.44})(s)\,ds .
$$

在以 $t$ 结束的各过去整单位窗上，指数权的比至多为 $e$。用 (G3) 及 $\int_{-\infty}^t e^{-\int_s^t\lambda}\lambda(s)\,ds=1$ 得
$d_0(t)\le(1+e)N(t)^{-.44}$。积分 (G.2) 可从任意深处开始，壁半径有界，故 $J_t\subset\{y\le d_0(t)\}$。在 $y=-d_0(t)$ 上，实际固定角向外速度满足

$$
u_{\rm rad}+d_0'\ \ge\ 2\lambda d_0-CH+d_0'>0 .
$$

选稍小的未来类时径向速度并向内延作类时场。该场的轨道从 $y\le-d_0(t)$ 向过去不能向外穿过图，在每个有限时间段可继续，遂得

$$
\{y\le-d_0(t)\}\subset J_t\subset\{y\le d_0(t)\}.
\tag{G.7}
$$

可对窗门槛预留常数，以略大的连续函数代替 $H$。由支集条件，$E$ 真空。

选壁上的一球 $r_e=R$，严格浅于观测段且两柱均稍有余地，前后相应时间记为 $T_f,T_b$。取前柱 $t\le T_f$ 的内部、壁 $r_e<R$ 和后柱 $t<T_b$ 的 $E$，用真空 Cauchy 唯一性沿壁接合。前柱的开球 $B=\{t=T_f,\ |x|<1\}$ 是早期截面。任一向过去的因果弧先由后柱到壁，在前柱朝 $t$ 增加的方向不可能逃到入流壁，亦不能逼近早球与壁的交角，故到达 $B$。可在早球的过去添薄领，例如 $0<t-T_f<\epsilon(1-|x|^2)$。$\epsilon$ 取得足够小可使上图类空，且向未来走到 $T_f$ 所能通过的空间距离小于至球边距离。所得开时空 $\mathcal U$ 以 $B$ 为 Cauchy 面，故整体双曲。

**接收性质。** 每个 $z\in\partial J$，对每个固定 $i$，在其充分小的邻域内一切 $E$ 点都满足 $q_i\ll z'$。沿 $z$ 的边界母线走到足够深的 $w$，将 $w$ 向过去类时略移至 $w'$，必有 $w'\in E$，否则 $z$ 在 $J$ 内部。从 $w'$ 向过去至壁，达到的点足够深，故 $q_i\ll w'\ll z$。由开性及 $J$ 的未来封闭性得断言。邻域可以依赖 $i$。

## G.3　一次观测给出外膨胀为正的接触球

以下均在 (G4) 的稍小锥带。记 $h=g-m$，$H=\|h\|_\infty$，$B_b=\|b\|_\infty$，$P_1=\|\partial g\|_\infty$，$P_{2x}=\|\partial_x\partial g\|_\infty$。由一侧极大不等式可在中间半段取一个 $t_*$，使对一切以它结束的过去短区间，

$$
\langle B_b\rangle\lesssim N^{-.79},\qquad
 \langle P_1^2\rangle\lesssim N^{.42},\qquad
 \langle P_{2x}^2\rangle\lesssim N^{2.44},
$$

端点亦满足相同界。尖括号为时间平均。利用 (G.3) 中 $b$ 的上确界得

$$
\langle H^2\rangle^{1/2}\lesssim N^{-.49},\quad
 \langle HP_{2x}\rangle\lesssim N^{.73},\quad
 \langle H(1+P_1)\rangle\lesssim N^{-.28}.
\tag{G.8}
$$

记 $\Omega$ 为单位球度规，$\Delta_\Omega$ 的谱非正。参考球半径为 $R$，参考片内径向长度元为 $\Lambda\,dy$，外零向 $L=\nu_m+n_m$ 为未来片单位法向与外径向单位法向之和。实际球取同样的实际归一，膨胀为 $\Theta$。在 $t=t_*$ 令

$$
\begin{split}
  D_\rho&=\Theta(y=\rho)-\Theta_m(y=\rho),\\
  f_\rho&=R^2\Lambda^{-1}\Delta_\Omega^{-1}(1-P_M)D_\rho,\qquad
  S_\rho=\{y=\rho+f_\rho(\omega)\},\qquad M=N^{.74}.
 \end{split}
$$

$P_M$ 为光滑球面低通，含常数模。$D_\rho$ 及其一次空间导数分别为 $O(N^{.21}),O(N^{1.22})$。球面二进壳的核估计给

$$
\|f_\rho\|_\infty\lesssim N^{-1.27},\quad
 \|\nabla f_\rho\|_\infty\lesssim N^{-.53},\quad
 \|\nabla^2 f_\rho\|_\infty\lesssim N^{.21}\log N .
\tag{G.9}
$$

最后一项在 $N^2$ 以上用一次导数界。球族随 $\rho$ 光滑。

取 $d_*=N^{-.4}$，在 $[-3d_*/2,3d_*/2]$ 中令 $\rho_*$ 为 $S_\rho$ 碰到 $J$ 的最大参数，由 (G.7) 和紧性存在，且在区间内部。$S_{\rho_*}$ 不遇 $J^\circ$。对 $\rho\ge\rho_*$，从 $S_\rho$ 上一点沿同角径向严格向外直至壁均在 $E$。事实上若点的 $y$ 不大于 $d_*$，用 $\rho$ 到最外参数的介值定理即可，其余用 (G.7)。这一步无需图族嵌套。特别对
$\Delta=N^{-1.245}$，整球 $y=\rho+\Delta$ 在 $E$。

要估计低频膨胀，令

$$
H_0=\Omega^{AB}h_{AB},\quad S_A=h(L,\partial_A),\quad W=h(L,L),
 \qquad Z=D_L H_0-2\operatorname{div}_\Omega S ,
 \quad D_L=L^t\partial_t+L^y\partial_y.
$$

球面上由 $\Theta=-g(L_g,\nabla_A\partial_B) g_{\rm sph}^{AB}$ 得

$$
\Theta-\Theta_m=Z/(2R^2)+O(H(1+P_1)).
\tag{G.10}
$$

在 $E$ 内展开 $\operatorname{Ric}_g(L,L)=0$。以 $m^{-1}$ 收缩 $R[g]_{\alpha L\beta L}$ 时仅存角迹，二阶主部恰为 $-(D_LZ+\Delta_\Omega W)/(2R^2)$。余下的收缩以 $g^{-1}-m^{-1}$ 为系数。Riemann 全下标的二阶主部线性含 $\partial^2g$，故把不含空间导数的部分单列，有

$$
D_LZ+\Delta_\Omega W
  =A^{\mu\nu}\partial_t^2 h_{\mu\nu}+O(1+P_1^2+HP_{2x}),\qquad
 |A|\lesssim H,\quad |\partial A|\lesssim1+P_1.
$$

使用固定的球联络，$A^{\mu\nu}\partial_t h_{\mu\nu}$ 为全局球标量。置

$$
Z^\flat=Z-(L^t)^{-1}A^{\mu\nu}\partial_t h_{\mu\nu},\qquad
 \widetilde L=L-C_0(H+N^{-1})\partial_y .
$$

$L^t$ 有正下界，$m(L,\partial_y)=\Lambda>0$。先取 $C_0$ 大，再取 $N$ 大，$\widetilde L$ 对 $g$ 严格未来类时。代入上式消去纯时间二阶导，得

$$
\begin{split}
 |D_{\widetilde L}Z^\flat+\Delta_\Omega W|
          &\lesssim 1+P_1^2+(H+N^{-1})P_{2x},\\
 |Z-Z^\flat|&\lesssim H(1+P_1).
 \end{split}
\tag{G.11}
$$

这里仅改径向分量，$\partial_y Z^\flat=O(1+P_1^2+P_{2x})$，且不微分 $H$。

从 $(t_*,\rho+\Delta)$ 的整球向过去沿 $\widetilde L$ 走 $\ell=N^{-.76}$ 的坐标时间，整段在 $E$。球随 $y=y(t)$ 移动，球面低通与输运可交换。在 $W$ 中对 $a$ 移一次角导到核，对 $b$ 移两次，由 (G.11) 有

$$
\left|\frac{d}{dt}P_M Z^\flat(t,y(t))\right|
 \lesssim 1+P_1^2+(H+N^{-1})P_{2x}+M N^{-.49}+M^2 B_b.
$$

按 (G.8) 右端平均至多 $C N^{.73}$，故全段变化为 $O(N^{-.03})$。在距末端 $\ell/2$ 至 $\ell$ 内取 $B_b(t')\lesssim N^{-.79}$ 的时刻。沿此路有

$$
\frac{d}{dt}P_M H_0=(L^t)^{-1}
 \{P_M Z^\flat+2P_M\operatorname{div}_\Omega S+
                  O((H+N^{-1})(1+P_1))\}.
$$

左端积分除以时长为 $O(N^{-.49}+N^{-.79}/\ell)$，对 $a$ 用一次导数界。散度平均为 $O(N^{-.49}+M N^{-.79})$，最后一项平均为 $O(N^{-.28})$。因 $1/L^t$ 上下有正界，得末端 $P_M Z^\flat=O(N^{-.03})$。用 (G.10)–(G.11) 换回真实膨胀，再将球移回 $\rho$，只费 $O(N^{-.28}+\Delta N^{1.22})$。于是

$$
\sup_{\rho\ge\rho_*}\|P_M D_\rho\|_\infty
                                      \lesssim N^{-.025}.
$$

图的膨胀变化中二阶主项为 $-\Lambda R^{-2}\Delta_\Omega f_\rho$，由图切向 $\partial_A+f_A\partial_y$ 直接得到。其系数误差至多为 $C(H+|\nabla f_\rho|+(1+P_1)|f_\rho|)$，其余变化为 $O((1+P_1)|\nabla f_\rho|+(1+P_1^2+P_{2x})|f_\rho|)$。按 (G.9) 余项都为 $o(1)$，主项正好消去 $(1-P_M)D_\rho$。由参考下界，$S_{\rho_*}$ 和所有外侧球的实际外膨胀有共同严格正下界。

## G.4　统一的窄共形带

### 接触球和它外侧的球

记 $S_*=S_{\rho_*}=\{t=t_*,\ y=\sigma(\omega)\}$，$\sigma=\rho_*+f_{\rho_*}$。由 G.3，$S_*\cap J$ 有一点 $z_*$，$\{t=t_*,\,y>\sigma\}$ 直至壁都在 $E$ 中，$S_*$ 的实际外膨胀为正。又 $|\sigma|\lesssim N^{-.4}$，辅助源支在 $y\le-c_jN^{-1/4}$，所以有 $\epsilon_0>0$ 使后柱的开集

$$
\mathcal O=\{|t-t_*|<\epsilon_0,\ |y-\sigma|<\epsilon_0\}
$$

真空。$\mathcal O$ 有一部分在 $J$ 中，那一部分只作辅助。

取 $\epsilon_j\downarrow0$，$S_j=\{t=t_*,\ y=\sigma+\epsilon_j\}\subset E$，$S_\infty=S_*$。从 $S_j$ 沿未来内法向 $k$ 发 $C_j$，物理仿射参数 $\lambda\in[0,\lambda_0]$；沿未来外法向 $l$ 发 $H_j$，物理仿射参数 $r\ge0$，$g(k,l)=-1$。在 $C_j$ 上和 $H_j$ 的 $0\le r\le r_0$ 上取 $\mathcal O$ 的真实资料。在 $r_0\le r\le2r_0$ 上，于平行屏标架中把无迹剪切 $\widehat\chi$ 光滑截为零，解

$$
\theta'=-\theta^2/2-|\widehat\chi|^2,\qquad
             Y'=(\theta I/2+\widehat\chi)Y ,
$$

以 $Y^{\mathsf T}Y$ 作屏度规。$r_0$ 取小，则直到剪切消失时 $\theta$ 对一切充分大的 $j\le\infty$ 有共同正下界。以后屏度规恰为 $(r+c_j(\omega))^2q_j$，外潮汐为零，$r+c_j>0$。

### 共形解

用 [Zhao–Hilditch–Valiente Kroon, 2104.14948](https://arxiv.org/abs/2104.14948)（ZHV）定理 2。它要求两张相交零面上有满足约束的光滑共形资料，共形因子在出射面的一个截球 $v=1$ 上为零；结论是在 $0\le u\le h,\ 0\le v\le1$ 上有唯一光滑解，$h$ 只依赖资料的界。条件核对如下。取 $\bar g=\Xi^2g$，共形标量曲率为零，

$$
H_j:\quad v=r/(1+r),\quad \Xi=1-v,\qquad
     C_j:\quad u=\lambda/(1-\lambda),\quad \Xi=1+u.
\tag{G.12}
$$

两面上新旧参数的微分比都是 $\Xi^2$，故 $u,v$ 共形仿射，$\Xi$ 对它们为线性，即 $\Phi_{00}|_{H_j}=\Phi_{22}|_{C_j}=0$，角点 $\partial_u\Xi=1$。这正是 ZHV 引理 2 的规范。由 ZHV 引理 3，全部资料由 $H_j$ 上的 $\phi_0,\Xi$、$C_j$ 上的 $\phi_4$ 和角点的几何量决定。这里 $\phi_0$ 对 $v$ 接近 1 恒为零，角点和 $C_j$ 上的量来自真空的 $\mathcal O$。沿 $H_j$ 的方程中只有膨胀和剪切一层非线性，它由共形屏度规给出，后者在尾段为 $(v+(1-v)c_j)^2q_j$，到 $v=1$ 仍非退化。其余各层是系数不含 $\Xi^{-1}$ 的线性常微分方程。所以资料光滑到 $v=1$，且对 $j\le\infty$ 有共同的各阶界。

于是有与 $j$ 无关的 $h>0$ 和 $\mathcal R_j=[0,h]\times[0,1]\times S^2$ 上的光滑解

$$
\bar g=-2Q^{-1}du\,dv+
       q_{AB}(d\omega^A-C^A dv)(d\omega^B-C^B dv),\qquad Q>0 .
\tag{G.13}
$$

在 $u=0,v=1$ 处 $\partial_v\Xi=-1$，角导为零，$2\Xi s=|d\Xi|^2$ 给 $\partial_u\Xi=0$。沿 $v=1$ 有 $\Delta^2\Xi=-\Xi\Phi_{22}$，故那里 $\Xi\equiv0$。缩小 $h$ 使 $\partial_v\Xi<-1/2$，则 $\Xi\asymp1-v$。$v<1$ 处 $\Xi^{-2}\bar g$ 为真空解，在 $v$ 小处与 $\mathcal O$ 一致。再缩小 $h$，由光速有界，对一切大 $j$，从 $C_j\cap\{u\le h\}$ 向过去直到 $t=t_*$ 的因果弧都留在 $\mathcal O$ 内，并落在 $|y-\sigma|<\epsilon_0/2$。

### 选定一个 $j$

从 $z_*$ 沿 $S_*$ 的未来外零法向走 $O(\epsilon_j)$ 即横截地遇到 $C_j$，交点 $(u_0,0,\omega_a)$ 满足 $u_0=O(\epsilon_j)$。取定 $j$ 使 $u_0<h/2$，再取 $u_0<u_1<h$。以下省去下标，写 $S,H,C,\mathcal R$，$\epsilon=\epsilon_j$。从 $(u_0,0,\omega_a)$ 沿 $\partial_v+C^A\partial_A$ 走到 $v=1$，终角记为 $\omega_0$，再沿 $v=1$ 的生成线走到 $u_1$。这条零折线有折角，故

$$
(u_1,1,\omega_0)\in \operatorname{int}_{\mathcal R}J^+_{\mathcal R}(u_0,0,\omega_a).
\tag{G.14}
$$

论证时把系数光滑地稍延过 $v=1$；沿未来因果弧 $u,v$ 都不减，所以类时推进得到的弧仍在 $\mathcal R$ 内。

这里只需要 $H$ 从 $E$ 中的球出发，而 $z_*$ 与它的距离可以任意小。统一的 $h$ 就用在这一点上。

## G.5　保留出射锥的强渐近平坦外端

固定 $S,H,\mathcal R$。本节在 $H$ 的过去侧接上一个类空端，$H$ 和它的未来侧不变。结论如下。

**引理 1。** 对每个充分大的 $M$，有光滑真空初值
$\Sigma_*=\{t=t_*,\ \sigma-\epsilon_0/2<y\le\sigma+\epsilon\}\cup\Sigma_{\rm ext}$，前一部分取自 $\mathcal O$，$\Sigma_{\rm ext}\simeq[0,\infty)\times S^2$ 从 $S$ 起，远处有

$$
h_{ij}=(1+M/(2\rho))^4\delta_{ij}+O_k(\rho^{-2}),\qquad
 k_{ij}=O_k(\rho^{-3})\qquad(k\text{ 任意固定}).
\tag{G.15}
$$

它有一个未来整体双曲真空发展 $\mathcal N$，含 $\mathcal R\cap\{u<h,\,v<1\}$ 和 $H$。$\mathcal N$ 可添上一段零无穷 $\mathscr I$ 成为光滑共形带边流形 $\bar{\mathcal N}$，$\mathscr I$ 包含 $\mathcal R$ 的 $v=1$ 边，并向过去越过 $H$ 直到一张出射锥 $\mathcal C$ 的截球。$\mathcal C$ 全在 $\mathcal N$ 中，母线未来完备，几何趋于标准 Minkowski 锥。

本节以 $\widetilde g$ 表示物理度规，$g=\Omega^2\widetilde g$。$N$ 在本节指 $\nabla\Omega$，不是频率。难点是 $H$ 上一般带有非零的新闻和依赖角度的质量。先在零无穷上向过去走有限一段，把新闻关掉并把质量调成常数，再与 Schwarzschild 比较。

### 零无穷上的质量式

记 $P$ 为 $g$ 的 Schouten 张量，$d=\Omega^{-1}C[g]$。共形场方程为

$$
\nabla^2\Omega=-\Omega P+sg,\quad
 \nabla_a s=-P_{ab}\nabla^b\Omega,\quad
 \nabla_iP_{jk}-\nabla_jP_{ik}=(\nabla^a\Omega)d_{akij},\quad
 \nabla^a d_{abcd}=0 .
$$

以 $u$ 为零无穷上的仿射标号，$u=0$ 是截球 $S_\infty=H\cap\mathscr I$。先在 $S_\infty$ 上用共形一致化使截面度规 $q$ 为单位圆球，再沿生成线解 $N\omega=-s\omega$ 改变共形因子。于是 $\mathscr I$ 上 $s=0$，$N=\nabla\Omega=\partial_u$，$\nabla N=0$，$q$ 沿 $N$ 不变。令 $K$ 为指向物理区的过去横向零法向，$g(N,K)=1$。对沿 $N$ 搬运的角标架记

$$
\chi_{AB}=g(\nabla_AK,e_B),\quad B=\chi^{\rm tf},\qquad
 F=d_{KNKN},\quad J_A=d_{KNAN},\quad E_{AB}=d_{ANBN}.
$$

点号为 $\partial_u$，$D$ 为 $q$ 的联络。$\nabla_N e_A=\nabla_N K=0$，$\nabla_A K=\chi_A{}^B e_B$，$\nabla_A e_B=D_Ae_B-\chi_{AB}N$。由 $C[g]|_{\mathscr I}=0$、Gauss 方程和 $\nabla s$ 的方程，$\operatorname{tr}_qP=1$，$P_{NN}=P_{NA}=0$。曲率交换给
$\dot\chi_{AB}=-P_{AB}-q_{AB}P_{KN}$，故 $P_{AB}=\tfrac12 q_{AB}-\dot B_{AB}$。Schouten 方程的 $(N,A,B)$ 和 $(A,B,C)$ 分量给 $E=-\ddot B,\ J_A=D^B\dot B_{AB}$。代入 $\nabla^a d_{aNKN}=\dot F+D^AJ_A-\chi^{AB}E_{AB}=0$，逐角有

$$
\partial_u(F+D^AD^BB_{AB}+B:\dot B)=|\dot B|^2.
\tag{G.16}
$$

这就是 Bondi 质量损失公式，$2B$ 为 Bondi 剪切，括号内等于 $-2m_{\rm Bondi}+D^AD^BB_{AB}$。质量 $M$ 的 Schwarzschild 解取 $\Omega=1/r$ 时 $B=0,\ F=-2M$。

### 关掉新闻，校准质量

令 $\tau=-u$ 向过去增加，$H=\{\tau=0\}$。$\xi$ 在 $H$ 上是从 $\mathscr I$ 沿 $K$ 起算的仿射标号，沿横过 $H$ 的零面保持不变。[Hilditch–Valiente Kroon–Zhao, 2006.13757](https://arxiv.org/abs/2006.13757)（HVZ）定理 2 处理零无穷和一张横截零锥上的特征问题。时间反向后，它在过去侧给出覆盖 $\mathscr I$ 任意固定有限段 $0\le\tau\le I$ 的光滑共形解，$0\le\xi\le\delta_0$，$\delta_0$ 可以很小。自由资料（HVZ 注 3）是 $\mathscr I$ 上的剪切，即 $B$；$H$ 上的 $\phi_4$；$S_\infty$ 上的 $\phi_3,\operatorname{Re}\phi_2$ 和标架。仿射规范使 $\epsilon+\bar\epsilon=0$。共形标量曲率可任意指定。

后三项取未来侧 $\mathcal R$ 给出的值。规范按 HVZ 引理 2，即 $S_\infty$ 上再令 $\operatorname{tr}_q\chi=0$，近 $\mathscr I$ 的 $H$ 上令 $P_{KK}=0$，两者只涉及共形因子在 $H$ 上的取值。把 $\mathscr I$、$H$ 上选定的正共形因子光滑延入 $\mathcal R$，算出标量曲率，再把这个函数光滑延到 $\tau>0$ 作规范源。$B$ 由 $\tau\le0$ 光滑延到 $\tau>0$，保持 $\tau=0$ 处的各阶导数，并截成 $\tau>a$ 时为零，记为 $B_0$。令

$$
A_0=2M+(F+D^AD^BB_{AB}+B:\dot B)|_{S_\infty}
                 -\int_{0}^{a}|\partial_\tau B_0|^2d\tau ,
$$

$M$ 充分大时 $A_0>0$ 于整个球面。设 $x^i$ 为单位球的坐标函数，$dx^i\odot dx^j$ 的无迹部分乘共同常数后记为 $T_{ij}$，由旋转不变性可使 $\sum|T_{ij}|^2=1$。取支集两两不交的 $f_{ij}\in C_c^\infty((a,b))$，$\int|f_{ij}'|^2=1$，置

$$
B=B_0+\sqrt{A_0}\sum_{i,j} f_{ij}(\tau)T_{ij} .
$$

由 (G.16)，$\tau\ge b$ 时 $B=0,\ F=-2M$，逐角成立。取 $I=b+3$，得到过去侧的共形解。

它与未来侧沿 $H$ 光滑相接。因为 $\partial_\tau$ 各阶横导在 $H$ 上或由方程直接给出，或沿 $H$ 满足线性常微分方程，初值在 $S_\infty$ 上，由资料的各阶 $\tau$ 导数决定（HVZ 引理 5），两侧相同。

再补上 $H$ 的有限段。以 $\{\xi=\xi_0\}$，$\xi_0<\delta_0$，和 $H$ 上由该截球退回 $S$ 的一段为两张初始零面，向过去解真空方程。[Cabet–Chruściel–Tagne Wafo, 1406.3009](https://arxiv.org/abs/1406.3009)（CCT）定理 5.3 给出覆盖整段 $H$ 的薄带。同一输运论证说明它与未来侧全阶相接，在 $S$ 处与 $\mathcal O$ 的全部喷流相同。并起来的过去侧记为 $\mathcal W$。在 $\mathcal W$ 上用双零标号 $(z,\tau)$：$z$ 沿 $H$ 向外严格增加，$S$ 为 $z=0$，近 $\mathscr I$ 处 $z=z_\infty-\xi$。沿未来因果弧 $z$ 不减，$\tau$ 不增。

### 与 Schwarzschild 比较

令 $\mathcal C$ 为 $\{\tau=b\}$ 在下文 $\Sigma_{\rm ext}$ 未来侧的部分，$\tau'=\tau-b$。在 $\mathcal C$ 旁重选规范：$\mathscr I$ 上共形因子不变，截球 $\tau'=0$ 上 $\operatorname{tr}_q\chi=0$，$\mathcal C$ 上 $P_{KK}=0$，新的仿射标号记为 $\xi'$。此时 $KK\Omega=0$，故 $\mathcal C$ 上 $\Omega=\xi'$。$q,N,K,F,B$ 在 $\mathscr I$ 上不变，$\xi'=\xi+O(\xi^2)$。

质量 $M$ 的 Schwarzschild 解写成 $x_M=1/r$，$\tau'$ 为负推迟时间，$\xi'=x_M|_{\tau'=0}$ 沿入射零线不变，则

$$
\partial_{\tau'} x_M=-\tfrac12 x_M^2(1-2Mx_M),\qquad
 g_M=x_M^2\widetilde g_M=-2(\partial_{\xi'} x_M)\,d\tau'd\xi'+q,\qquad
 R[g_M]=12Mx_M .
$$

取 $12Mx_M$ 为标量曲率源（HVZ 用相反号差，那里变号），在 $\tau'\ge0$ 重解两轴 $\mathscr I$ 和 $\mathcal C$ 上的特征问题。它与上面的条带在 $b\le\tau\le b+3$ 的重叠处由唯一性一致。对大尺度 $R$ 令 $\eta=1/R$，

$$
\zeta=R\xi',\qquad w=\tau'/R,\qquad \Omega_R=R\Omega,\qquad
            \Psi_R(\zeta,w,\omega)=(\zeta/R,Rw,\omega).
$$

物理度规变为 $R^{-2}\Psi_R^*\widetilde g$，共形度规为 $\Psi_R^*g$，对照质量变为 $M/R$。重标 Weyl 张量多一因子 $R^{-1}$，标架变为 $R\partial_{\tau'},R^{-1}\partial_{\xi'}$，故 $\phi_{i,R}=R^{1-i}\phi_i$。两组自由资料的差只有

$$
\phi_{3,R}=\eta^2\phi_3,\qquad \phi_{4,R}(\zeta,\omega)=\eta^3\phi_4(\eta\zeta,\omega),
$$

因为 $\mathscr I$ 上剪切都为零，$\operatorname{Re}\phi_2$ 和角标架相同。这一步用到 $F$ 是常数。

取 $T=9$。对照解连同 $\eta\to0$ 的极限在 $0\le w,\zeta\le T$ 的一个邻域内光滑，极限为 $x=\zeta/(1+\zeta w/2)$，$\partial_\zeta x>0$。下面证明 $\eta$ 小时真解也存在于整个矩形上，与对照相差 $O_k(\eta^2)$。HVZ 引理 4 的约化方程组连同 $\Omega$ 的方程记为

$$
\mathsf L(U)=A^\mu(U)\partial_\mu U-\mathsf F(U)=0,\qquad
        A^w,A^\zeta\ge0,\qquad A^w+A^\zeta>0 ,
$$

它对称双曲。对照解记为 $U_M$。

*近似解。* 由 HVZ 引理 5，两轴上的自由资料决定 $U$ 在轴上的各阶形式导数，角点相容。每一阶由固定长度上的正则常微分方程解出，光滑依赖参数，所以与 $U_M$ 相应导数之差是 $\eta^2$ 乘一个光滑族。把差除以 $\eta^2$ 作带参数的 Whitney 延拓，乘回再加 $U_M$，得到光滑的 $U_0$，$U_0-U_M=O_k(\eta^2)$，在两轴上具有所求的全部导数。于是 $\mathsf L(U_0)=O_k(\eta^2)$，并在两轴上无穷阶为零。

*修正。* 令 $\mathsf t=w+\zeta,\ \mathsf x=w-\zeta$，矩形所在的象限是 $\mathsf t\ge|\mathsf x|$。以零初值从 $\mathsf t=0$ 解

$$
A^\mu(U_0+V)\partial_\mu V=\mathsf B(U_0,\partial U_0,V)V
                 -\mathbf 1_{\{\mathsf t\ge|\mathsf x|\}}\mathsf L(U_0),
$$

$\mathsf B$ 由 $\mathsf L(U_0+V)-\mathsf L(U_0)$ 的中值公式给出。因为 $\mathsf L(U_0)$ 在两轴上无穷阶为零，末项光滑，大小为 $O_k(\eta^2)$。在矩形的邻域外把系数截到常值，末项截为零，保持上面的正性。紧时间段上对称双曲 Cauchy 问题的稳定性给出，$\eta$ 小时解存在到 $\mathsf t=2T$，$V=O_k(\eta^2)$。由 $A^{\mathsf t}=A^w+A^\zeta$，$A^{\mathsf x}=A^w-A^\zeta$，有 $|A^{\mathsf x}|\le A^{\mathsf t}$，故 $V$ 支在 $\mathsf t\ge|\mathsf x|$，在两轴上也无穷阶为零。在该象限内沿特征锥向过去 $w,\zeta$ 都不增，所以矩形内一点的过去依赖域落在象限中的部分仍在矩形内，外面的截断不影响矩形内的解。所以 $U_0+V$ 在矩形上解约化方程组，并取得所给的轴上资料。约束由 HVZ 命题 2 传播。

由 $C^1$ 接近，$\Omega_R/\zeta$ 有正下界。于是在 $\zeta$ 与零分离处

$$
\|R^{-2}\Psi_R^*(\widetilde g-\widetilde g_M)\|_{C^k}
                               \le C_k R^{-2}.
\tag{G.17}
$$

不同 $R$ 的矩形是同一问题在两轴之间向下封闭的区域，由唯一性相合。取 $R=1/\xi'$，它们覆盖 $\tau'\ge0,\ \xi'\tau'\le8$，$\xi'$ 充分小。把这一解也并入 $\mathcal W$，在 $\tau\ge b$ 处用标号 $(\xi',\tau)$。沿 $\mathcal C$，即 $w=0,\zeta=1$，(G.17) 说明几何连同横向导数趋于平直锥。物理仿射参数可取 $1/\xi'$，所以母线未来完备。

### 类空端

由 $g=-2Q^{-1}d\tau\,d\xi+\cdots$，凡是把 $\tau$ 写成 $z$ 的严格增函数的图都类空。$\Sigma_{\rm ext}$ 从 $S$ 向外依次如下。只有第 1、3 段依赖角度，那里直接看法余向量。

1. 在 $S$ 旁，用以 $H$ 为底的横向仿射零坐标，把 $\{t=t_*\}$ 在 $S$ 外侧的图照搬到 $\mathcal W$ 中。两个度规在 $S$ 处各阶导数相同，故初值在 $S$ 处光滑。选 $H$ 上的标号 $z$ 使图为 $\tau=z+O(z^2)$，在很小的环上把余项截去。法余向量为 $d\tau-(1+O(z))dz+O(z^2)d\omega$，仍类时。
2. 沿 $H$ 取 $\tau=\beta(z)$，$\beta'>0$，总增量小于薄带厚度。近 $\mathscr I$ 时接到 $\xi=\delta e^{-\tau}$，$\delta$ 先取小。
3. 在 $b+1\le\tau\le b+2$ 上把 $\xi$ 光滑换成 $\xi'$。混合标号 $\hat\xi$ 满足 $d\hat\xi=(1+O(\xi))d\xi+O(\xi^2)(d\tau,d\omega)$，图 $\hat\xi=\delta e^{-\tau}$ 的余法向 $d\hat\xi+\hat\xi d\tau$ 的长度平方为 $-2Q\hat\xi+O(\xi^2)<0$。
4. 以后取 $1/\xi'=\mathsf Y(\tau')$，$\mathsf Y'>0$，$\mathsf Y>\tau'/8$，最终等于 $r_*^{-1}(\tau'/2)$，$r_*(r)=r+2M\log(r/(2M)-1)$。先接一条斜率 $1/4$ 的高截距直线，再与目标取光滑最大值即可。

由 $r_*(1/x_M)=r_*(1/\xi')+\tau'/2$，第 4 段的末端在对照解中是静态零时面，$\tau'=r_*(r)$，$\xi'\tau'\to2$。令 $r=\rho(1+M/(2\rho))^2$。在 $R\le\rho\le2R$ 上，$\zeta,w$ 落在固定紧区间，嵌入的各阶导数一致有界。比较时两个度规用同一个嵌入，所以对数位移不进入误差。(G.17) 给出缩放后两个基本形式与对照相差 $O_k(R^{-2})$，对照的第二基本形式为零，得到 (G.15)。它满足 G.1 的强渐近平坦条件。

### 发展 $\mathcal N$

令 $\mathcal N$ 为 $\mathcal W$ 中 $\Sigma_{\rm ext}$ 的未来侧、$\mathcal R\cap\{u<h,v<1\}$、以及开环带 $\{t=t_*,\ \sigma-\epsilon_0/2<y<\sigma+\epsilon\}$ 在 $\mathcal O$ 中的未来依赖域的并。最后一块的外缘是 $C$，由 $h$ 的选法，$C\cap\{0<u<h\}$ 的内侧都在这一块中，所以并集在 $C\cap\{u<h\}$ 两侧都有邻域；$C\cap\{u\ge h\}$ 不在其中。验证 $\Sigma_*$ 是它的 Cauchy 面。

- 从 $\mathcal R$ 的物理点 $z$ 向过去，$u,v$ 不增，弧困在紧集 $u\le u_z<h,\ v\le v_z<1$ 中，故经 $C$ 进入 $\mathcal O$，或经 $H$ 进入 $\mathcal W$。
- 进入 $\mathcal O$ 后按依赖域的定义落到该环带。
- 在 $\mathcal W$ 中向过去，$z$ 不增，$\tau$ 不减。$\Sigma_{\rm ext}$ 是图 $\tau=\tau_\Sigma(z,\omega)$，$\tau_\Sigma=0$ 只在 $z=0$ 处，所以图下 $z\le z_1$ 的部分相对紧，弧必遇 $\Sigma_{\rm ext}$。过了 $\tau=b$ 就不再返回，在那里改用 $\xi'$，论证相同。

边界 $\mathscr I$ 由 $\mathcal R$ 的 $v=1$ 边和 $\mathcal W$ 的 $\xi=0$ 边在 $S_\infty$ 光滑接成。引理得证。

## G.6　同一个完整 Cauchy 发展

$\mathcal N$ 的初面 $\Sigma_*$ 碰到 $J$，不是物理初面。物理初面在 $S_*$ 与 $S$ 之间的环带上改接 $\mathcal U$ 的内球。

### 内球

$E$ 与 $\mathcal O$ 都在锥带及其外侧，那里径向平面在真度规中类时。在 $E\cup\mathcal O$ 上取定角的未来类时场 $Z=\partial_t+z(t,y,\omega)\partial_y$，再延到整个 $\mathcal U$ 上，沿它投影得 $\pi:\mathcal U\to B$。从 $E$ 的点沿 $-Z$ 必到壁。同一角标的轨道在 $(t,y)$ 平面内不相交，故对 $t=t_*$ 上向过去能到壁的轨道，过 $t=t_*$ 时 $y$ 越大，到壁处的 $r_e$ 越大。

取紧环带 $K=\{t=t_*,\ \sigma+\epsilon/2\le y\le\sigma+2\epsilon\}\subset E$，内边界记为 $S'$。$t$ 在后柱沿未来递增且后柱不返前柱，所以 $\{t=t_*\}\cap E$ 在 $\mathcal U$ 中无因果自关联。$\pi(S')$ 是 $B\simeq\mathbb R^3$ 中的嵌入球。$\{t=t_*,\,y>\sigma+\epsilon/2\}$ 和更靠外的壁投到 $B\setminus\pi(S')$ 的一个连通开集，它在 $B\setminus\pi(S')$ 中相对闭，并在 $r_e\uparrow R$ 时趋于 $\partial B$，因为前柱只余 $T_f-t\to0$ 的时间。所以它是外侧分支。记内侧分支为 $\beta$，它在 $B$ 中相对紧。$E$ 中的点，若其 $Z$ 轨道在 $y<\sigma+\epsilon/2$ 处过 $t=t_*$，就投到 $\beta$。

由 [Bernal–Sánchez 定理 1.1](https://arxiv.org/abs/gr-qc/0512095)，有光滑类空 Cauchy 面 $\Sigma_S\supset K$。令 $B_{\rm in}=\Sigma_S\cap\pi^{-1}(\bar\beta)$，它是以 $S'$ 为边界的闭三球。

**引理 2。** 设 $p\in\mathcal U$，$\pi(p)\in\beta$。若 $p\notin J^+(S')$，则 $J^-(p)\cap\Sigma_S\subset B_{\rm in}$。若 $p\notin J^-(S')$，则 $J^+(p)\cap\Sigma_S\subset B_{\rm in}$。

证明。只证前一句。从 $p$ 向过去的因果弧若在遇到 $\Sigma_S$ 以前或当时离开 $\pi^{-1}(\beta)$，则首次离开处 $e$ 在某点 $s'\in S'$ 的 $Z$ 轨道上。$e$ 不能在 $s'$ 或其后，否则 $s'\le e\le p$。所以 $e\ll s'$，$e$ 已在 $\Sigma_S$ 的过去，弧在到 $e$ 以前已在 $\pi^{-1}(\beta)$ 内穿过 $\Sigma_S$。因果弧至多遇 $\Sigma_S$ 一次。证毕。

### 初面和两块发展

下面多次把初面一个开子集的发展放进整个最大发展。

**引理 3。** 设 $\mathcal M$ 是 $\Sigma_0$ 上光滑真空初值的最大整体双曲发展，$G'\subset\Sigma_0$ 为开集，$\mathcal Q$ 是 $G'$ 上同一初值的整体双曲真空发展。则 $\mathcal Q$ 等距嵌入 $\mathcal M$，在 $G'$ 上为恒等。

证明。可设 $\mathcal Q$ 是 $G'$ 的最大发展，于是 $D_{\mathcal M}(G')\subset\mathcal Q$。沿 $D_{\mathcal M}(G')$ 粘合 $\mathcal M$ 与 $\mathcal Q$。若结果不是 Hausdorff，则有 $x_n\in D_{\mathcal M}(G')$，在 $\mathcal M$ 中趋于 $x\notin D_{\mathcal M}(G')$，在 $\mathcal Q$ 中也有极限。设 $x$ 不在初面的过去，另一侧相同。$J^-(x)\cap\Sigma_0$ 含一点 $a\notin G'$。取从 $x$ 到 $a$ 的过去因果测地线，把初切向连续地移到 $x_n$，得到的测地线遇 $\Sigma_0$ 于 $a_n\to a$，且 $a_n\in G'$（$x=a$ 时改取短类时测地线）。但 $x_n$ 在 $\mathcal Q$ 中收敛，$J^\pm(x_n)\cap G'$ 留在 $G'$ 的一个紧集内，矛盾（若 $x=a\in\Sigma_0$ 而 $x_n$ 从过去一侧趋近，取子列并改用 $J^+(x_n)\cap G'$）。粘合时空中的不可延拓因果曲线与 $\mathcal M$、$\mathcal Q$ 的交的每个连通段分别过 $\Sigma_0$、$G'$ 恰一次；相邻两段的重叠在 $D_{\mathcal M}(G')$ 中不可延拓，也过 $G'$，故各交点是同一点。所以 $\Sigma_0$ 是粘合时空的 Cauchy 面，由最大性粘合时空就是 $\mathcal M$。证毕。

令 $G=B_{\rm in}\cup(K\cap\{y<\sigma+\epsilon\})$，

$$
\Sigma_0=G\cup\Sigma_{\rm ext}\simeq\mathbb R^3 .
$$

它光滑、完备、单端，满足真空约束和 (G.15)。设 $\mathcal M$ 为其光滑最大整体双曲发展。$P=D_{\mathcal U}(G)$ 是以 $G$ 为 Cauchy 面的开整体双曲真空区，由引理 3，$P\subset\mathcal M$。$P$ 在 $\mathcal U$ 和 $\mathcal M$ 中都因果凸。因为双向不可延拓的因果曲线与 $P$ 的交的每个连通段在 $P$ 中不可延拓，都过 $G$；而 $G$ 是整张 Cauchy 面的开片，曲线至多过它一次，所以至多有一个连通段。于是 $P$ 中两点的因果菱形、体积和最大固有时在两个时空中相同。

令 $J'=J^+_{\bar{\mathcal N}}(J\cap\Sigma_*)$。从 $\mathscr I$ 出发的未来因果弧不回到 $\mathcal N$。$\mathcal N$ 中一点的过去与 $\Sigma_*$ 的交紧，且局部一致，故 $J'\cap\mathcal N$ 在 $\mathcal N$ 中闭。

**引理 4。** (i) $\mathcal N\setminus J'$ 自然地等距嵌入 $\mathcal M$。(ii) 设 $b\in\partial J'\cap\mathcal N$。对每个充分大的 $i$，$b$ 有邻域 $V_i$，使每个 $z\in V_i\setminus J'$ 在 $\mathcal M$ 中满足 $q_i\ll z$。

证明。(i) 设 $z\in\mathcal N\setminus J'$，$X=J^-(z)\cap\Sigma_*$ 紧且与 $J$ 不交。取 $E\cap\{t=t_*\}$ 中带光滑边界的紧区域 $K_X\supset K$，其内部含 $X\cap\{y\le\sigma+\epsilon\}$。同一定理给 $\mathcal U$ 的 Cauchy 面 $\Sigma_S^X\supset K_X$。以它代替 $\Sigma_S$ 得 $G^X$ 和 $\Sigma_0^X=G^X\cup\Sigma_{\rm ext}$。$G^X\cap\pi^{-1}(\beta)$ 的点与 $S'$ 同在一张无因果自关联的面上，由引理 2 它在 $D_{\mathcal U}(G)$ 中。两面互换，得 $D_{\mathcal U}(G^X)=P$。所以 $\Sigma_0^X$ 与 $\Sigma_0$ 只在 $P$ 内不同，而两者的内侧都是 $P$ 的 Cauchy 面。在 $\mathcal M$ 中不可延因果弧恰好遇 $\Sigma_0$ 一次；若交点在 $G$ 上，它在 $P$ 中的一段恰好遇 $G^X$ 一次。所以 $\Sigma_0^X$ 也是 $\mathcal M$ 的 Cauchy 面，$\mathcal M$ 也是它的最大发展。$\Sigma_0^X$ 与 $\Sigma_*$ 有公共开片 $(\operatorname{int}K_X\cap\{y<\sigma+\epsilon\})\cup\Sigma_{\rm ext}$，$z$ 在它的未来依赖域内。给这个依赖域补上薄的过去领圈，由引理 3 它嵌入 $\mathcal M$。任意有限多个 $X$ 可用同一个 $K_X$，由唯一性各嵌入在重叠处一致。取 $K_X$ 递增穷竭 $E\cap\{t=t_*\}$ 的相应部分，合成所求嵌入。

(ii) 取 $a\in J\cap\Sigma_*$，$a\le b$。先看 $a\in\partial J$。否则 $a$ 在 $J$ 内部，取略早的 $a'\ll a$，$b$ 附近的点都在 $I^+(a')$ 中，而从 $a'$ 出发的弧在 $a$ 的小邻域内穿过 $\Sigma_*$，交点在 $J$ 中，于是 $b$ 附近全在 $J'$ 内，矛盾。在 $a$ 的 $Z$ 轨道上取略早的点 $a^-$。$a^-\in E$，否则 $a\in I^+(a^-)$ 在 $J$ 的内部。由 G.2 的接收性质，$a^-$ 充分接近 $a$ 时 $q_i\ll a^-$ 于 $\mathcal U$。$a^-$ 的轨道在 $\mathcal O$ 中延续，在 $a$ 处过 $t=t_*$，那里 $y\le\sigma$；投影 $\pi$ 只用在 $a^-$ 上。若 $\pi(a^-)$ 在 $\pi(S')$ 或外侧分支，由轨道唯一性，它应在 $E$ 中 $y\ge\sigma+\epsilon/2$ 处过 $t=t_*$，而不是在 $a\in J$ 处。故 $\pi(a^-)\in\beta$。又 $t(a^-)<t_*$，且从 $a^-$ 到 $t=t_*$ 的因果弧都落在 $a$ 旁而不及 $S'$，故 $a^-\notin J^\pm(S')$。由引理 2，$a^-\in P$。

链 (G.6) 串成的类时弧在 $\mathcal U$ 中向未来不可延，否则端点是共同未来事件，与 (G.4) 矛盾。所以 $i$ 充分大时 $p_i,q_i\in J^+(\Sigma_S)$，且 $J^-(q_i)\cap\Sigma_S\subset J^-(a^-)\cap\Sigma_S\subset B_{\rm in}$，即 $p_i,q_i\in P$。于是 $q_i\ll a^-$ 在 $\mathcal M$ 中成立。

最后 $a^-\ll a\le b$，故 $b$ 附近的 $z$ 都有 $a^-\ll z$。设 $z\notin J'$。连接 $a^-$ 与 $z$ 的类时弧过 $\Sigma_*$ 于 $c$，$c$ 接近 $a$ 且 $c\notin J$。$c\in E$，$E$ 向过去封闭。由引理 2，$c\in P$，由因果凸性前一段弧在 $P\subset\mathcal M$ 中。后一段弧在 $\mathcal N\setminus J'\subset\mathcal M$ 中。故 $q_i\ll a^-\ll z$ 于 $\mathcal M$。证毕。

## G.7　横向零线的最大仿射寿命

$J\cap\Sigma_*$ 在 $y\le\sigma$ 上。从 $\mathcal W$ 的点向过去只到 $\Sigma_{\rm ext}$，故 $\mathcal W\cap J'=\varnothing$，特别 $\mathcal C\subset\mathcal N\setminus J'\subset\mathcal M$。另一方面 $z_*\in J\cap\Sigma_*$，由 (G.14)，零无穷上的点 $e_1=(u_1,1,\omega_0)$ 在 $\bar{\mathcal N}$ 中有一个邻域含于 $J'$。

取 $\mathcal C$ 的一根母线 $p$，它的无穷远端点和 $e_1$ 在 $\mathscr I$ 的同一根生成线上。取 $\bar{\mathcal N}$ 的光滑共形因子 $\Omega$，在 $\mathcal C$ 上 $\Omega=\xi$，$\xi$ 为 G.5 的 $\xi'$。令 $D_e=-\partial_\xi$ 为 $\mathcal C$ 上的共形仿射切向，$L=\xi^2D_e$ 为物理仿射切向，$p(s)$ 处 $\xi=1/s$。设 $\underline L$ 为沿 $\mathcal C$ 按物理联络平行的任一未来横向零场。$\widetilde g(L,\underline L)$ 沿母线为负常数，乘常数后取为 $-1$，这只改变下面的常数。令 $n_e$ 为共形零横向，$g(n_e,D_e)=-1$，$e_i$ 为屏标架，则

$$
\underline L=n_e+X^i e_i+\tfrac12|X|^2D_e,\qquad
                   \partial_\xi X=\xi^{-1}X+\mathsf A X+\mathsf b,\qquad
                   |X|\lesssim\xi(1+|\log\xi|).
\tag{G.18}
$$

方程由 $\widetilde\nabla_{\partial_\xi}\underline L=0$ 取屏分量得到，用了 $\mathcal C$ 上 $\Omega=\xi$、$e_i\Omega=0$，$\mathsf A,\mathsf b$ 光滑。

把 $g$ 光滑地稍延过 $\mathscr I$。以 $\gamma_\xi$ 记从 $p(1/\xi)$ 以 $\underline L$ 为初切向的共形仿射零测地线，参数 $\varsigma\ge0$。$\xi\to0$ 时 $X\to0$，$\gamma_\xi$ 在有界参数上一致趋于过 $p$ 端点的 $\mathscr I$ 生成线 $\gamma_0$，设 $\gamma_0(\varsigma_1)=e_1$。

**$\Omega$ 沿 $\gamma_\xi$ 与 $\xi$ 可比。** 把测地线看作 $\xi$ 和 $X$ 的光滑函数，在 $\xi=0,X=0$ 处求变分场 $W$。$\gamma_0'$ 与 $\nabla\Omega$ 在 $\mathscr I$ 上平行，故 $d\Omega(W)=c(\varsigma)\,g(\gamma_0',W)$，$c\ne0$。变分中各线都是零测地线，所以 $g(\gamma_0',W)$ 沿 $\gamma_0$ 为常数。对 $\xi$ 的变分，该常数非零，因为 $\varsigma=0$ 处 $d\Omega(\partial_\xi)=1$。对 $X^i$ 的变分，$W(0)=0$，该常数为零。于是

$$
\Omega(\gamma_\xi(\varsigma))=\xi\,G(\varsigma)+O(\xi^2+|X|^2)
        =\xi\,(G(\varsigma)+o(1)),\qquad G\ge c_0>0\quad(0\le\varsigma\le\varsigma_1).
\tag{G.19}
$$

这里 $|X|^2\lesssim\xi^2(1+|\log\xi|)^2=o(\xi)$。所以 $\xi$ 小时 $\gamma_\xi$ 在 $[0,\varsigma_1]$ 上留在 $\Omega>0$ 的物理区。

**寿命。** 物理仿射切向为 $(\Omega/\xi)^2\gamma_\xi'$，初值恰为 $\underline L$。由 (G.19)，到参数 $\varsigma_1$ 为止的物理仿射长至多

$$
\int_0^{\varsigma_1}\frac{\xi^2}{\Omega(\gamma_\xi)^2}\,d\varsigma
                    \le\frac{4\varsigma_1}{c_0^2}.
\tag{G.20}
$$

$\xi$ 小时 $\gamma_\xi(\varsigma_1)$ 接近 $e_1$，在 $J'$ 内。$\gamma_\xi$ 从 $J'$ 外出发，设首次到 $J'$ 的点为 $b=\gamma_\xi(\varsigma_b)$，$b\in\partial J'\cap\mathcal N$。在此以前 $\gamma_\xi$ 在 $\mathcal N\setminus J'\subset\mathcal M$ 中。由引理 4(ii)，对每个充分大的 $i$ 有 $\varsigma_i<\varsigma_b$ 使 $q_i\ll\gamma_\xi(\varsigma_i)$ 于 $\mathcal M$。

若这条测地线在 $\mathcal M$ 中的仿射寿命超过 $\varsigma_b$ 对应的值，令 $z\in\mathcal M$ 为该参数处的点。对每个充分大的 $i$ 有 $q_i\ll\gamma_\xi(\varsigma_i)\le z$，故 $z$ 是链 (G.6) 整条尾段的共同未来事件。$\mathcal M$ 整体双曲且光滑，尾段菱形的 $b(p_i,q_i)$ 在 $\mathcal M$ 中与在 $\mathcal U$ 中相同，(G.4) 与 (G.6) 矛盾。所以 $A(p(1/\xi))$ 不超过 (G.20) 右端，对一切小 $\xi$ 一致。定理 G 得证。

本论证给出全局意义的未来零无穷不完备。它没有要求接收光线自身发生曲率爆破，亦没有排除放弃整体双曲性的延拓。$C^\infty$ 数据当然也是 $C^2$ 数据。小菱形判据在保持同一 Cauchy 面的 $C^2$ 整体双曲扩张中仍有效，这与任意低正则发展之间的唯一性是两个问题。一例本身不判断弱宇宙监督的泛性命题。
