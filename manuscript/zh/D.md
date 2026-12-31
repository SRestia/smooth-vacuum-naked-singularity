# D　非球对称低频的谱与控制

**本章内容。** 全分量、全角动量的线性化 Einstein–无质量 Vlasov 流在冻结剖面上本质谱半径 $\le e^{-\beta}$（$\beta>.83$），慢空间有限维，且可由初面相容数据（前侧）或锥内守恒源（后侧）控制、只由度规读数反馈，得 (D.11)。

**所用结论。** A.5 的锥旁正则度与角支，B.6–B.7 的配准、入管性质和 (B.36)，C 的守恒右逆。

本章在每个强段内工作。先取 A 的一个位似解，按 B.6 重标为 $g_*=e^{2t}b_*$，时间系数定常。控制允许有任意规定的固定正延迟。前侧只用初面上的相容数据。后侧沿用同一几何数据的反射，另用内区守恒张量及规范源。实际反馈只读已经结束的时空度规积分。

## D.1　线性方程与自由流

以 $\delta g=e^{2t}h$ 表物理变分，$\bar u=u-\tfrac12 g_*\operatorname{tr}_{g_*}u$ 为迹反转。令

$$
\begin{split}
 \mathscr C_\nu h&=(\nabla_*^\alpha-\vartheta^\alpha)
                                    \overline{\delta g}_{\alpha\nu},\\
 P_g(h,f)&=D(\operatorname{Ric}-8\pi\mathfrak t T)(h,f)
                                 -(\nabla_*+\vartheta)_{(a}\mathscr C_{b)}h,\\
 P_F(h,f)&=(\partial_t+X+c)f-\mathcal A h,\qquad c=2-4\kappa .
 \end{split}
\tag{D.1}
$$

圆括号为平均对称化，$f$ 是 (B.35) 的角密度变分。$\mathcal A h=A^\alpha\partial_\alpha h+A^0 h$ 由 (B.36) 对度规线性化，系数含 $F_*,dF_*$，支在 $\mathscr S=\overline{\{F_*>0\}}$。波端对 $f$ 只取光滑角矩。在 (A.9) 坐标中，锥上令 $\vartheta=-2(1-a)ds_c$，向两边光滑延出。

记 $D$ 为到入流面为止的闭球。在无边空间稍延系数，保持外圈一切未来因果方向严格向内。取全片上支于 $D$ 的状态子空间

$$
\mathcal H^d=H^d_x\oplus H^{d-1}_x\oplus H^{d-1}_{x,\varpi},
                 \qquad U=(h,\partial_t h,f).
$$

方向遍取整球，速度可以换成参考共轭动量，这是光滑的一阶三角同构。负阶也取全片支集范数。先向内缩再平滑可知内部紧支光滑态在各空间稠密。齐次入流演化记为 $B(t)$，去掉相互耦合、保留局部势的自由块记为 $\mathcal U(t)$。光滑系数只需下文用到的固定有限阶，均由 B 预留。

### 径向率

在 (A.9) 临时写 $s=s_c,\ y=Y$，$G(0)=0,\ G'(0)=a$。把波算子的径向首两阶写成光滑非零倍数乘

$$
\partial_y(\partial_s+G\partial_y-\mathbf r).
$$

锥上按 $s,A,y$ 的顺序，$\Gamma^\mu_{s\nu}=\operatorname{diag}(a-2,-1,-a)$，记对角值为 $\Gamma_\mu$。标量波相关部分除去 $e^{2s}$ 为
$-4\partial_s\partial_y-4ay\partial_y^2+(4-4a)\partial_y$。对 $e^{-2s}u_{ij}$ 多 $8\partial_y u$，每个协变指标再给 $4\Gamma_\mu\partial_yu$。故无 $\vartheta$ 时波的率为 $3+\Gamma_i+\Gamma_j$，其中 $ss$ 分量为 $2a-1<0$，对应副约束 $\mathscr C_s$ 的增长（率 $a-1$），须用 $\vartheta$ 消去。对 $\vartheta=q\,ds$，改动在 $\xi=dy$ 的一阶符号为

$$
(\xi_{(i}\vartheta^\alpha-\vartheta_{(i}\xi^\alpha)
                                                         \delta g_{j)\alpha}.
$$

两个迹项相消，每指标的率增量为 $(-q/2,0,q/2)$。Bianchi 副方程为对 $(\nabla_*+\vartheta)_{(i}c_{j)}$ 迹反转后取散度，其普通波以外的一阶项为
$\vartheta^\mu\nabla_\mu c_\nu+\vartheta_\nu\nabla^\mu c_\mu-
\vartheta^\mu\nabla_\nu c_\mu$。率从 $1+\Gamma_\nu$ 增加 $(-q,-q/2,0)$。取 $q=-2(1-a)$ 得

$$
\mathbf r_g=I_{10},\qquad
              \mathbf r_{\mathscr C}=(1-a)I_4 .
\tag{D.2}
$$

从 $e^{2s}\delta g$ 换至 $h$，坐标变换沿径向集恒定，故率不变。

### 自由高频与紧余项

若 $-6\le d\le6$，则对任意

$$
\beta<\min\{1+a/2-da,\ 2-5a/2-(d-1)_+a\}
$$

有

$$
\|\mathcal U(T)U\|_d\le C_*e^{-\beta T}\|U\|_d+
                                             C(T)\|U\|_{d-1/2}.
\tag{D.3}
$$

$C_*$ 与 $T$ 无关。强段取 $a\le1/40$，在 $d=-6,1,6$ 可用共同的 $\beta>.83$（最紧的是 $d=6$ 的 $1-\tfrac{11}2a$）。纯物质输运在 $L^2$ 上不需要低阶项。对波的 $d=1/2$ 或 $.08$ 可取任何小于一的率。

证明如下。波的两根在方向丛中是未来光子流及余切反号。由 B.7，所有方向在一致有界时间内进入径向集的小邻域。在径向集，(D.2) 给配置振幅 $e^{-t}$，法向基流体积因子 $e^{-at}$，频率增长 $e^{at}$。等价地可代入相位 $\exp(i\lambda e^{at}y)$，对其振幅再计半密度和 $d$ 阶权。物质端为振幅 $e^{(-2+4a)t}$ 和基流体积 $e^{-3at}$，余切增长的上下对数率在 $0$ 与 $a$ 之间，允许任意小的余量。最后一点由 B.7 的三角块在固定等价内积中可任意压小得到，负阶也适用。取足够小的管，这些率只损给定的严格余量。入管前的常数只付一次。

说明由符号得到 (D.3) 的步骤。对 $(\langle D_x\rangle h,\partial_t h)$ 用零阶变换分开两根，以负一阶修正消去零阶异支，因根差一致为频率一阶。共轭 $\langle D_x\rangle^{d-1}$ 后每支为 $i\lambda(x,D)I+E(x,D)$ 加负一阶余项，$E$ 含张量联络、半密度和权的交换。沿 Hamilton 流及矩阵零阶输运反解终端平方范数的 Hermite 矩阵符号。其初值在所用支集上至多 $C_*^2 e^{-2\beta T}I$，其余固定阶半范数只须 $C(T)$ 有界。对二次型求导，主阶与零阶抵消，余项负一阶。初端用矩阵锐 Gårding 不等式，再用有限窗低半阶能量即得所述估计。可在初支集略外加截断，固定小外圈仍严格入流。角密度端用同一标量论证，$L^2$ 情形直接作特征换元。固定 $T$ 后参考在足够小的光滑邻域内变化，首常数至多加倍。此处只取过定常解的谱。

## D.2　角平均与共同的谱投影

在有限时间窗，设 $X_1=\partial_t+v(t,x,\varpi)\cdot\partial_x+b(t,x,\varpi)\cdot\partial_\varpi$ 是光子输运，系数 Lipschitz，速度为非退化的椭球方向像。若 $X_1g=S$，对光滑角权 $\psi$ 有

$$
\left\|\int\psi g\,d\varpi\right\|_{L^2_t H^{1/8}_x}
       \lesssim_T \|g\|_{L^2_{t,x,\varpi}}+\|S\|_{L^2_{t,x,\varpi}}.
\tag{D.4}
$$

时间端点可用齐次演化略延后截断，此时另加端面能量。

先在局部角坐标中把权及面积密度乘入 $g$，用二维环面计算角 Fourier 级数。取空间与方向的联合等方频带 $g_k$。$[X_1,P_k]$ 在 $L^2$ 有界，由核差分及一次分部即得。角积分只读角频率零模，故输出空间频率 $\asymp k$。局部角区稍加一层切口，频率 $k$ 的投影从内区到切口外为任意预定负阶，方向面积估计只在实际角区使用。在 $(t,x)$ 以边长 $k^{-1/2}$ 的光滑盒分解，冻结速度于盒心，保留全部方向变量，得

$$
(\partial_t+v_*(\varpi)\cdot\partial_x)u
                                       =S_1+\partial_\varpi S_2 .
$$

对各盒取平方和，$\|S_1\|_2\lesssim\|S\|_2+k^{1/2}\|g\|_2$，$\|S_2\|_2\lesssim\|g\|_2$，前者包含 $k|v-v_*|$ 和截断导数。时空 Fourier 变量为 $(\sigma,\xi)$，令 $z=\sigma+v_*(\varpi)\cdot\xi$。在 $|\xi|\asymp k$ 有 $|\{|z|\le uk\}|\lesssim u$，由球面上夹角余弦的面积密度恒定得到。$|z|\le2k^{2/3}$ 的部分由 Cauchy–Schwarz 得 $k^{-1/6}$。余下除以 $z$，对 $S_2$ 的方向导数分部，两个乘子分别为 $O(k^{-2/3}),O(k^{-1/3})$，包含截断求导。因盒切口与角无关，对实际角积分，偏离稍宽空间频带的尾快速降阶。合并各盒，$1/8<1/6$ 允许按 $k$ 求和。

光滑参考上可在方向端共轭 $M=\langle D_{x,\varpi}\rangle^{d-1}$，角矩端用 $\langle D_x\rangle^{d-1}$，因交换再乘逆势是零阶，取零角模时两者正好一致。在反向伴随问题上共轭逆势并对偶，得到

$$
\left\|\int_0^T\mathcal U_F(T,t)\psi(t,x,\varpi)q(t,x)\,dt\right\|_{H^{d-1}_{x,\varpi}}
                 \lesssim_T\|q\|_{L^2_t H^{d-1-1/8}_x}.
\tag{D.5}
$$

在无边整片做此运算，最后才限制支集。波端读方向矩，输运端读 $h,\partial h$。将 (D.4) 用于解本身的输运式，将 (D.5) 用于输运的 Duhamel 项，有限窗低阶能量有界，遂得 $\gamma=1/16$ 下

$$
\|(B(T)-\mathcal U(T))U\|_d\lesssim_T \|U\|_{d-\gamma},\qquad
 \|B(T)U\|_d\le C_*e^{-\beta T}\|U\|_d+C(T)\|U\|_{d-\gamma}.
\tag{D.6}
$$

由支集上的紧嵌入，整数时刻取本质范数并开方，得时间一算子的本质谱半径至多 $e^{-\beta}$。选 $.8<\vartheta'<.83$，使 $e^{-\vartheta'}$ 避开 $d=-6,1,6$ 的谱模值，记圆外有限秩投影为 $\Pi$。三空间的像相同。事实上预解式在无穷远相容，在 $|z|>e^{-\beta}$ 的 Fredholm 区域用亚纯延拓，稠密嵌入及留数有限秩给出结论。故慢态属于 $\mathcal H^6$，慢空间对偶泛函有整片 $H^6\oplus H^7\oplus H^7$ 代表，限制到内部唯一，边值为其连续迹。球面对称群的作用只含有限个旋转型。

慢态可双向延拓，且向过去增长至多 $C e^{\vartheta' t}$（$t>0$）。$y>0$ 区域的逆因果域在有限时间退出入流壁，故慢态支在 $y\le0$。密度分量支于 $\mathscr S$。在其补集上反推只有自由输运，正向 $L^2$ 衰减严格快于慢空间逆增长，令反推时间趋于无穷即可。

记

$$
\mathcal Q U=(\mathscr C h,\ D(\mathrm{Ein}-8\pi T)(n,\cdot)),\quad
     H_c=\ker\mathcal Q,\qquad E_c=\Pi H_c ,
$$

其中 $n$ 为类空片的单位法向，$\mathrm{Ein}$ 为 Einstein 张量。完整 Bianchi–Vlasov 恒等式在精确冻结参考上线性化给

$$
\mathcal D(P_g,P_F)=-P_{\mathscr C}\mathscr C h,\qquad
 \mathcal D(S,S_F)=e^{2t}\nabla_{g_*}^\mu(\mathfrak t_{g_*}S)_{\mu\nu}
                                              +8\pi\mathcal J_\nu S_F.
\tag{D.7}
$$

$\mathcal J$ 是 (B.36) 的一次动量矩，转置为 $\Xi^\nu p_\nu$ 乘光滑非零因子，由动量守恒的分部公式即得。$P_{\mathscr C}$ 为 (D.2) 中的副方程，已取同一时间归一。若空间外延不解参考方程，附加系数的所需喷流在 $D$ 上全为零，对支集分布仍有 (D.7)。

在局部齐次解上，$c=\mathscr C h$ 满足

$$
D(\mathrm{Ein}-8\pi T)(n,\cdot)
       =[\mathfrak t_{g_*}(\nabla_*+\vartheta)_{(a}c_{b)}](n,\cdot)
       =\tfrac12\nabla_n c+L_{\rm tan}c,
\tag{D.8}
$$

$L_{\rm tan}$ 只含切向至多一阶导数。故 $\mathcal Q$ 为零等价于副方程的零 Cauchy 数据，$B(t),\Pi$ 保持 $H_c$。对 (D.7) 在两片间分部，若 $P_{\mathscr C}^\dagger\Xi=0$，则 $\mathcal D^\dagger\Xi$ 解伴随方程，在齐次解上其 Green 通量等于副方程对 $(\Xi,c)$ 的通量，至多差一个定向号。因为对源分部的边项含 $(P_g,P_F)$，在这种解上为零。亦可将 (D.7) 作用于时间截断的解再比较截断导数。

## D.3　相容初面控制的满射性

在类空入流面 $\Sigma$，波的 Cauchy 对等价于几何数据的变分、lapse 和 shift 的变分及四个规范速度。以初面空间余切给角根的相对变分 $\alpha$，则在演化片的动量图中

$$
f=2F_*\alpha+\mathcal I[h].
\tag{D.9}
$$

$\mathcal I[h]$ 来自齐次一次的动量换图，含 $F_*$ 和其方向导数，支于 $\mathscr S$。取相同余切图时该项可为零。

**引理 D.1。** 在任意非空开时间段 $I\Subset(0,T)$，给定支于其中的光滑 Cauchy 数据，满足 (D.9) 及 $\mathcal Q_\Sigma=0$，从零初态生成的末态投到 $E_c$ 上满射。

**证明。** 设 $\Phi=\ell\Pi$ 零化所有这些终态，证明 $\Phi$ 在 $E_c$ 上为零。按有限维时间指数及旋转型分解反传的对偶解，时间因子为 $e^{\lambda t}$ 乘多项式，$\operatorname{Re}\lambda<\vartheta'$（反传解是 $B(T-t)^*\Phi$，慢指数 $\mu$ 满足 $\operatorname{Re}\mu>-\vartheta'$，而 $\lambda=-\mu$）。用双线性转置，记由 Green 配对读出的伴随波和密度为 $(H,J)$。速度和密度的对偶系数分别以非退化乘子给 $H,J$，配置系数再以至多一次空间导数和 $J$ 的光滑角矩给 $\partial_t H$。由 D.2 的共同投影，五维的 $H^7$ 也足够 $C^3$。可先在内部对测试态微分反传恒等式得到伴随方程，再积分至入流面内距 $\epsilon$ 的切口并取内侧迹。由于起态零且控制支离两端有正距，所得唯一边项就是入流 Green 通量。

$\mathcal Q_\Sigma$ 对未加约束的 (D.9) 数据有支集不扩大的右逆。令配置和空间块法向速度为零，余四个速度代数指定 $\mathscr C$，再以 $F_*$ 乘四个一次动量函数的组合指定四法向约束。后者的 Gram 可逆，因正密度的开方向区上的零协向量不共超平面。这只用局部切向微分，保持时间支集。故消灭所有相容数据的通量在 $I$ 内因子化为 $\eta\mathcal Q_\Sigma$，具体将任意测试数据减去对其约束应用该右逆后的数据即可。分部后系数均为定常权下的指数多项式，等式延至整张 $\Sigma$，并可逐时间块及逐旋转型使用。

由 (D.8)，将此通量化为对 $c,\nabla_n c$ 的两个零阶配对。副方程 Green 通量的非退化性给出 $\Xi,\nabla_n\Xi$ 的 Cauchy 对，使 $\mathcal D^\dagger\Xi$ 在这些未限波对、允许角输入的入流通量与 $\Phi$ 相同。先以任意 $\alpha$ 及零波对比较，得到密度分量在正密度集相同，进而由连续性在 $\mathscr S$ 相同。故 $\mathcal I[h]$ 项及输运对波的一阶交叉通量也相同。再比较任意波对，得到两组伴随波的 Cauchy 对相同。这里没有除以 $F_*$。

在 $0<\epsilon\le y\le y_e$ 以递减的 $y$ 作类空时钟解副方程伴随。记两组伴随解之差为 $H',J'$。令 $\widetilde J$ 用同一 $H'$ 强迫在整个方向球解伴随输运，全取零入值。由于活跃轨道回溯到正密度入流，$\widetilde J=J'$ 于 $\mathscr S$。从而 $\mathcal A^\alpha\widetilde J=\mathcal A^\alpha J'$ 逐点成立，分布导数也相同。用 $\widetilde J$ 写波方程，以波 $H^1\times L^2$、输运 $H^1$ 做能量，后者对波只读零阶，前者对输运至多一阶，法向输运导数由方程代换。零初值唯一性给此带上 $H'=0$ 且 $J'|_{\mathscr S}=0$。这样避免了微分活跃方向的示性函数。

**通过锥的有界解。** 横穿方向在锥上含一个开集。取支在其中的光滑非负权 $\rho$，记 $M=8\pi\mathcal J^\dagger$ 的四列，则外侧

$$
\Xi=\left(\int\rho M^*M\,d\varpi\right)^{-1}
                                      \int\rho M^*J\,d\varpi .
$$

故 $\Xi$ 有界且有 $C^3$ 外侧迹。按固定时间广义指数及球面旋转型，锥旁的副方程转置成为

$$
(a_1(y)y Z_y+L(y)Z)'=C(y)Z,\qquad
 a_1(0)=a,\qquad L(0)=(1-a-\lambda)I+\mathcal N .
\tag{D.10}
$$

$\mathcal N$ 幂零。这里采用 (A.9) 的标号，将非零主乘子吸入未知量。$\partial_y(\partial_s+G\partial_y-\mathbf r)$ 的转置主部为 $\partial_y(\partial_s+G\partial_y+\mathbf r^t)$，因 $\partial_y G\partial_y$ 按算子复合自转置，定常体积的光滑因子只在径向一阶添 $O(y)$。换 $s$ 与 $-t$ 的径向平移也只改变光滑系数。

取等价内积使 $a_1^{-1}L$ 的 Hermite 部大于某个 $c_i I>0$。令 $b=a_1(y)y Z_y+L(y)Z$，有界解给 $b=b_0+\int_0^y C Z$。同侧齐次一阶传播子 $\Phi(y,\sigma)$ 在 $0<|\sigma|\le |y|$ 时范数至多 $|\sigma/y|^{c_i}$。故

$$
Z(y)=\int_0^1\Phi(y,\theta y)a_1(\theta y)^{-1}
                    \left(b_0+\int_0^{\theta y} C Z\right)\frac{d\theta}{\theta}.
$$

未知部分在宽度 $\delta$ 内为 $O_i(\delta)$ 倍的压缩。以同一 $b_0=L(0)Z(0)$ 在两侧唯一确定有界解。逐次减去 Taylor 多项式，在 $|y|^j$ 的加权范数中同样压缩，矩阵 $L(0)+jaI$ 均可逆。由一阶方程再递推余项导数，得到跨锥匹配的 $C^3$ 解。继而以正则 ODE 延至任意非轴内球。

**内侧唯一性。** 在上述有限时间指数块中设 $u(r)=\sup_{-r\le y\le0}|H'(y)|$，已除去时间因子。横穿支向过去到锥只需 $O_i(r)$ 时间，故 $|J'|\lesssim_i r u(r)$。贴支向未来留在该带内，$|Z_{\rm ang}|\asymp_i|y|$，其中 $Z_{\rm ang}=p_A/p_y$。由 B.7 得 $\operatorname{div}X=-3a+O_i(r)$。伴随密度沿未来的增长矩阵为

$$
(2-4\kappa-\operatorname{div}X-\lambda)I+\widetilde{\mathcal N}
               =(2-a-\lambda)I+\widetilde{\mathcal N}+O_i(r).
$$

压小幂零部后 Hermite 部严格正。沿未来作终值积分，终项由逆传播衰减和 $J'$ 有界而消失，故贴支 $|J'|\lesssim_i u(r)$。

在贴支上 $F_*,dF_*=O_i(r)$，由 A.5 或非负 $C^2$ 密度在纯径向处为零得到。把波转置方程的径向散度整体积分一次，端项 $\int A^yJ'd\varpi$ 在两支分别由上述飞行时间和此系数小量给出 $O_i(r u(r))$。其余时间、球面导数在取完角矩后只作用于有限型，故积分前至多 $O_i(u(r))$。这一步只用同时旋转位置和方向的有限型，不要求单独方向微分也在有限型中。首通量常数为零，外带波差和一阶迹均为零，乘权密度差在锥亦为零。由 (D.10) 的同一有界支积分，此时 $L(0)=(1-\lambda)I+\mathcal N$，得

$$
|H'(-r)|\lesssim_i \int_0^r(\sigma/r)^{c_i}
                           \sigma u(\sigma)\frac{d\sigma}{\sigma}
                          \lesssim_i r u(r).
$$

故一小带内全零。

在更内的离锥紧带，按 A 的单调角势及简单折返，每个活跃光子沿至少一个时间方向在 $O_i(\sqrt\delta)$ 内走过宽度 $\delta$ 的新带到达已知截面。于是 $\sup|J'|\lesssim_i\sqrt\delta\sup|H'|$。以波分量及包含 $\int A^yJ'$ 的总通量作为一阶未知量，得到正则系统，短带积分给整带为零。有限步进入无物质核，再延拓到一切正半径。

平坦核内 $\mathcal D^\dagger\Xi$ 的波分量等于正则的 $H$。还原物理体积及迹反转，惯性坐标下为 $\partial_{(i}Z_{j)}=E_{ij}$，$Z$ 是 $\Xi$ 乘光滑非退化系数。恒等式
$\partial_i\partial_j Z_k=\partial_i E_{jk}+\partial_j E_{ik}-\partial_k E_{ij}$
给有界连续二阶导数。轴旁两点可用避轴且长度至多为其距离固定倍的路径连接，故一阶导数和 $Z$ 均有唯一延拓，无点源。对任一 $E_c$ 中的原态，密度只支于 $\mathscr S$，交叉通量的系数亦如此。因此 $\Phi$ 的配对等于 (D.7) 的副方程通量，必为零。由有限维对偶得到满射。证毕。

## D.4　后侧的守恒内源

此处使用 C 章的下列局部结论。在一个固定长度的冻结时间带，支于锥内的紧支一形式若满足 $\int e^{2t}f(K_l)\,dV_{b_*}=0$（$K_l$ 为三个旋转），可解 $L_*d=f$，支在稍大的固定时间带、仍在锥内，$L^2$ 到 $H^1$ 有界。支集可贴锥，常数不随其至锥的距离发散。若支离锥有正距，可保持一正距离。此步先允许完整内球。

取 $v\in E_c$，记 $(h,\partial_t h,f)=B(t)v$。在指定的首端空档后，以固定光滑 $\chi(t)$ 从零切换至一，结束时刻为 $t_1$。令

$$
H=-\chi h,\qquad (\partial_t+X+c)\widehat f=\mathcal A H,\quad
                \widehat f(0)=0,\qquad
 d=D(\operatorname{Ric}-8\pi\mathfrak t T)(H,\widehat f),\quad
 W=\mathscr C H .
$$

入流为零。完整线性化 Bianchi–Vlasov 恒等式给 $L_*d=0$。把 $W$ 作规范目标，即将 (D.1) 中 $\mathscr C H$ 换成 $\mathscr C H-W$，右端取 $d$，恰生成 $(H,\widehat f)$。$W$ 仅支在切换时段。$t\ge t_1$ 后 $H+h=0$，$f+\widehat f$ 纯输运，故

$$
\|f+\widehat f\|_2+\|d\|_2\lesssim_i
                      e^{-\beta_F(t-t_1)}\|v\|_1,\qquad \beta_F>\vartheta'.
$$

全部场支在 $y\le0$。在末端固定长度内把 $d$ 切零，散度误差只含切口导数乘 $d$，其 $L^2$ 为 $O_i(e^{-\beta_F T}\|v\|_1)$。因截尾后张量紧支，散度的三旋转矩自动为零。用上述右逆在稍大末段校正，$H^1$ 代价同阶。留足固定末端空档，有限时间能量给同阶终值误差。控制可预先整体构造。在固定 $T$ 之后，将 $d,W$ 在 $H^1$ 中以光滑锥内紧支函数逼近，再校正散度，能使额外终值误差任意小。

如需在轴旁留出空核，作如下局部处理。在平坦核的惯性坐标下令 $(\mathfrak t_*d)^{ab}=(u,v_i,S_{ij})$，散度为零。令 $I_c f(x)=\int_0^1 z^{c-1} f(zx)dz$，则 $(x\cdot\partial_x+c)I_c=1$。取 $P_{ij}=x_i x_j I_3 I_4 u$，其双散度为 $u$。扣去

$$
T_P=(\partial_i\partial_jP_{ij},-\partial_t\partial_jP_{ij},
                                                  \partial_t^2P_{ij})
$$

后，剩余 $v^1$ 无散。设 $Z=I_2v^1,\ A_{ij}=x_jZ_i-x_iZ_j,\ \Phi_{kij}=x_k I_3A_{ij}$，则 $\partial_k\partial_j\Phi_{kij}=v^1_i$。再扣去

$$
T_\Phi=(0,\partial_k\partial_j\Phi_{kij},
                            -\partial_t\partial_k(\Phi_{jik}+\Phi_{ijk})).
$$

余下的 $S^2$ 对称无散。令 $B=I_2 I_3 S^2$，
$\Psi_{ikjl}=x_kx_l B_{ij}-x_ix_lB_{kj}-x_kx_jB_{il}+x_ix_jB_{kl}$，
则 $\partial_k\partial_l\Psi_{ikjl}=S^2_{ij}$。三种张量的守恒均由势的指标对称性保证。势在轴上二阶消失，取微分前将它们乘以 $r\le\delta$ 时为零、$r\ge2\delta$ 时为一的平滑函数。场差值 $O(1)$，一阶 $O(\delta^{-1})$，空间体积 $O(\delta^3)$，故 $H^1$ 代价 $O(\sqrt\delta)$。规范目标直接截断。时间支集可预留小余量，锥带之外未动。这样后侧有有限个光滑紧支守恒张量及规范脉冲，实施在固定基上后可再对球面旋转群作等变平均。

## D.5　只读度规的有限反馈

**命题 D。** 对每个强段上的固定剖面，可以选有限个控制模板、固定大窗 $T_b$、仅用过去度规的有限矩阵反馈，使相应线性终值算子 $K$ 在该剖面及其充分小的慢变邻域中满足

$$
\|K U\|_1\le\tfrac12 e^{-.8T_b}\|U\|_1+
                       C_i\sum_{\alpha=1}^{d_i}|O^c_{\phi_\alpha}(U)| .
\tag{D.11}
$$

$O^c$ 是证明用的时空规范检验，反馈不读这些量。在整窗中各控制系数和态的强范数由 $C_i\|U\|_1$ 控制。若有额外强迫、入流或读数误差，右端再加它们在固定窗终值及中间读数中的误差的 $C_i$ 倍。前后分别成立，前侧几何数据的反射在后侧算给定入流。

先在冻结点证明。取 $.8<\vartheta_0<\vartheta_1<\vartheta'$，余谱有
$\|B(t)(1-\Pi)\|_1\le C_i e^{-\vartheta_1t}$，由整数时谱半径和余下有限时间有界性即得。以 $T$ 为子步长。前侧按引理 D.1 在首端空档后的短时段消去慢投影，再作自由传播。后侧用 D.4 的逼近，令其误差在固定 $T$ 后充分小。取 $T$ 大，两者都可选理论控制 $L$ 只作用于 $\Pi U$，使 $A=B(T)+\mathcal C L$ 在 $H_c\cap\mathcal H^1$ 上范数小于 $e^{-\vartheta_0T}$。$\mathcal C$ 为脉冲到终值的映射。两端控制留空，副约束和相容入流保证该空间不变。固定基可截断至有限球谐并取等变右逆。

取脉冲前的固定开时段 $I$，读数为

$$
O_\psi U=\int_I\!\!\int\psi(t,x):h[B(t)U](x)\,dxdt ,
                \qquad \psi\in C_c^\infty(I\times\{y<0,\ r>0\}).
$$

可换成配置的任意光滑可逆线性重标。若所有这样的读数在一个慢态上为零，则其度规在该时段恒为零，因慢态支在 $y\le0$ 且无锥或轴集中分量。时间解析性给在所有时间为零。剩余密度纯输运，反推任意长时间再用其较快正向衰减，只能为零。故选有限组 $O$ 在 $E_c$ 上单射，取左逆 $D_o$，记 $B=B(T),\ J=BD_o$。只实施

$$
\widehat U_0=0,\qquad
 u_j=L\widehat U_j,\qquad
 \widehat U_{j+1}=A\widehat U_j+J(o_j-O\widehat U_j),
\tag{D.12}
$$

其中 $o_j$ 为当步脉冲前的实测度规矩。预测态写法等价于固定有限系数
$u_j=\sum_{l<j}L(A-JO)^{j-1-l}J o_l$，大窗结束即清空。可按所需延迟留出读数和执行之间的空档。

冻结时 $o_j=O U_j$。预测误差按 $B-JO$ 演化，在 $E_c$ 为零，且 $J$ 的像在 $E_c$。由此在 $H_c$ 上

$$
(B-JO)^j=B^j(1-\Pi)-JO B^{j-1}(1-\Pi)\qquad(j\ge1).
$$

与 $U_{j+1}=A U_j-\mathcal C L(U_j-\widehat U_j)$ 作卷积，得
$C_i(j+1)e^{-\vartheta_0 jT}$。取子步数 $n$ 大，使 $T_b=nT$ 的终值范数在 $H_c$ 上小于 $e^{-.8T_b}/32$，并使 (D.6) 首系数也小于此值。

最后在大窗首步的无控开区间中，先等到从稍宽初支出发的全部齐次态均离开外圈，再取光滑紧支检验

$$
O^c_\phi(U)=\int\!\!\int
                         \phi^\nu\mathscr C_\nu h[B(t)U]\,dxdt .
$$

若对所有检验为零，则整片副约束在该时段为零。由 (D.7) 在无边整片上的双向唯一性，起态属于 $H_c$。$c\in L^2,\ \partial_t c\in H^{-1}$ 即足够。

若 (D.11) 对任何有限组和邻域均不成立，取趋向冻结的参考与单位反例 $U_j$，使一可数稠密组中前 $j$ 个检验的绝对值和趋零。抽取弱极限 $U$，则 $U_j-U\to0$ 于 $\mathcal H^{1-\gamma}$，$\limsup\|U_j-U\|_1\le1$。固定读数的伴随核在对偶中强连续，这是将导数移到光滑测试后有限时反传的结果。故 $U\in H_c$。附近前侧模板用局部约束右逆恢复相容，后侧用 C 章的守恒投影，均在固定时间内连续。$K_j-B_j(T_b)$ 是有限秩读数复合，按算子范数连续，且 $B_j(T_b)U\to B(T_b)U$ 强。对差用 (D.6) 在小邻域内加倍的首系数，便有 $\limsup\|K_jU_j\|_1\le3e^{-.8T_b}/32$，矛盾。取各自已缩小的邻域的有限覆盖。命题得证。

关于 $a\to0$：只有率 $.8,.83$ 对各段一致。管的大小、入管时间、$C_*$、有限秩、$T_b$ 和 $C_i$ 都依赖该段的紧参数族，不主张对 $i$ 一致。它们只由该段的冻结剖面决定，在频率门槛 $N_i$ 之前取定，因此不成循环。高角动量无须另行处理：(D.3) 对整个余切方向丛一致，余下的有限维空间才按旋转型分解。

本命题仅用于普通低态。关于真实高频真空解，尚须证明它和 (D.1) 的固定窗响应之差在同一强范数中小，并控制有限个 $O^c$。两侧先后实施时前侧控制的镜像是外来输入，后侧的内部脉冲不回改初面。
