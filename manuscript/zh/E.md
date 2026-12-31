# E　初面约束的单侧右逆与双端延拓

**本章内容。** 约束算子支向空间外端的单侧右逆（尾率 $.99$），有效初值上的脉冲实现，及固定有限段向两端的精确延拓。

**所用结论。** B.1 的初面数据与 (B.7)，B.5 的慢变，D.3 的相容方向与 (D.9)。

本章处理两个不同的支集要求。整根穿孔柱上，只固定深端，允许扰动向空间外端传播。为了在固定领圈上使用无边界的短时估计，还需将给定有限段的资料向两端延拓，这时允许在两条额外环带内改变高频谱。下面构造作用于**有效约束**的逆。关于真空约束，谱的每一次变化都须在同一族波包中实现，不能直接把有效右端留在方程中。

## E.1　初面的动量和约束

取 $z=\log r,\ X=\mathbb R\times S^2,\ dx=dz\,d\omega^\circ$。用 $q=r^2m,\ k=rl$ 表示空间度规和第二基本形式，约定 $k=-\frac12\mathcal L_n q$。初面上取推进侧的法向 $n$，调换推进侧时同时反转 $k$ 和空间谱。以 $\zeta$ 表示固定空间余切，$d\zeta$ 为与 $dx$ 对偶的体积。令 $d_m=d{\rm vol}_m/dx,\ \omega=|\zeta|_m$，

$$
\begin{split}
 \rho(m,f)&=d_m^{-1}\int\omega f\,d\zeta,\quad
 j_i(m,f)=d_m^{-1}\int\zeta_i f\,d\zeta,\\
 \mathcal C_{\rm v}(m,l)&=
 \big(r^2[R(q)-|k|_q^2+({\rm tr}_q k)^2],
               r[\operatorname{div}_q k-d{\rm tr}_q k]\big),\\
 \mathcal T(m,f)&=(16\pi\rho,8\pi j),\qquad
 \mathcal C(m,l;f)=\mathcal C_{\rm v}(m,l)-\mathcal T(m,f).
 \end{split}
\tag{E.1}
$$

物理分布为 $r^2 f$。下文正交标架上的动量行使用物理分量乘 $r^2$。所有无量纲空间范数相对于固定光滑柱度规。

在 B 的入流图中为避免重名，把粒子方向 $q$ 写成 $q_p$。初面上 $dV/dr=1/(Eh)$，$m_b=h^{-1}dz^2+\gamma^\circ$，$n(r)=0$，故 $l_b=\kappa_b h^{-1}dz^2$。由 $u=rP,\ P=p_r,\ q_p=|p_A|/u,\ p_V=-EP(h+q_p^2)/2$ 得

$$
\zeta_z=\frac{u(h-q_p^2)}{2h},\quad |\zeta_A|=u q_p,\quad
 \omega=u A_h,\quad A_h=\frac{h+q_p^2}{2\sqrt h},\qquad
 d\zeta=\frac{u^2 q_p(h+q_p^2)}{2h}\,du\,dq_p\,d\varphi .
$$

取紧支在正轴的光滑平方 $\phi$，$\int \omega^3\phi(\omega)d\omega=1$。取

$$
f_b=a_b^2=\Phi(z,q_p) A_h^4\phi(\omega).
$$

这里 $\Phi$ 是初面迹。沿无质量光流模长仅乘与方向有关的因子，故 $\int u^3 f_b\,du=\Phi$ 保持整个角密度输运和应力。根可取有符号的光滑根，初面处只读离零的动量环，在任一紧段上离径向有正距离。记单位径向为 $\nu$，$p_\nu$ 为径压。代入得

$$
\begin{split}
 16\pi\rho&=hM_0+2M_2+h^{-1}M_4,\quad
 16\pi p_\nu=hM_0-2M_2+h^{-1}M_4,\\
 16\pi j_\nu&=hM_0-h^{-1}M_4,\qquad
 h'=1-h-8\pi\rho,\qquad \kappa_b=4\pi h^{-1/2} j_\nu .
 \end{split}
\tag{E.2}
$$

撇为 $z$ 导数。反射换元 $q_p'=h/q_p,\ u'=u q_p^2/h$ 恰好给 $f_b(z,-\zeta)$，允许两支强度不同。

控制输入先用初面余切表示。如在另一方向图指定，先微分动量换图，含 $(c_1 F+c_2\cdot\nabla F)\delta g$ 这一项。由于 $F$ 来自光滑平方，此项有光滑根变分，不需在窗边除以 $F$。对 (D.9) 用 $\delta a=a_b\alpha$。D.3 给出的相容方向 $(m_j,l_j,a_j)$ 满足

$$
D_b(m_j,l_j)=\mathcal T(m_b,2a_ba_j),\qquad D_b=D_{m,l}\mathcal C(m_b,l_b;f_b).
\tag{E.3}
$$

固定冻结点附近，把相同的空间几何变分放在实际初面上，由根的四个方向逐点消掉 (E.3) 的误差。相应 Gram 矩阵的正定性见 E.5。修正仍在原脉冲内，并趋于零。lapse 和 shift 另行指定，不参与 (E.1)。

令 $U=h^{-1/2}$。在 B 的道路上 $1\le U\le C$，$U',\kappa_b,j_\nu$ 在预定有限阶可取到共同小。为说明这一点，冻结初面的两支动量相抵，正阶径向导数为零。固定余切求导有

$$
D_m\rho[B]=-\tfrac12(\rho\,{\rm tr}_m B+P^{ij}B_{ij}),\qquad
 D_mj[B]=-\tfrac12 j\,{\rm tr}_m B ,
$$

其中 $P_{ij}=d_m^{-1}\int\zeta_i\zeta_j f/\omega\,d\zeta$。各阶代数导数都只引入单位方向的光滑乘子，零阶用 $\rho$ 的共同界。在 B.1 的初面迹上用 $p=E_eq_p$ 积分后，正阶 $z$ 导数中至少有一个漂移、脉冲或实际边界量的正阶导数，$dz/d\tau=H_e/x_e$ 近 1。按 B.5 逐段缩小这些量可支付各紧段中所需的有限阶常数。这只给物质矩及其代数变分共同界，允许裸角谱的高导数随段增长。

## E.2　短程核

**引理 E.1。** 记 $D_c=D_{m,l}\mathcal C(m_c,l_c;f_c)$。若平滑数据及物质矩在上述有限阶内充分接近球背景，则有

$$
D_c\mathcal R_c=1,\qquad \mathcal R_c=(R_m,R_l)\in
                 \Psi^{-2}_{\rm loc}\oplus\Psi^{-1}_{\rm loc},
 \qquad {\rm supp}\,K_{\mathcal R_c}\subset\{z_x\ge z_y\}.
\tag{E.4}
$$

离开对角固定距离后，核及给定阶的导数以 $e^{-.99(z_x-z_y)}$ 衰减。高导数的常数只读两端扩大窗的相应高阶与全程共同低阶。相同构造可用于有限柱，先延长浅端系数即可。

先看任意光滑数据的两个对角块 $P=D_m\mathcal C^H,\ Q=D_l\mathcal C^M$。转到物理度规，取迹反转 $T^{ij}=\dot q^{ij}_{\rm raised}-({\rm tr}_q\dot q)q^{ij}$，逆为 $\dot q_{ij}=T_{ij}-\tfrac12{\rm tr}_q T\,q_{ij}$，对 $\dot k$ 亦然。忽略前后点值的尺度与指标变换，曲率变分公式给

$$
\mathcal P T=\nabla_i\nabla_j T^{ij}+V_{ij}T^{ij},
            \qquad \mathcal Q T=\nabla_i T^{ij}.
$$

$V$ 含 Ricci、第二基本形式及物质的代数变分。以源点 $y$ 的物理半径 $r_y$ 重标，在小测地球中令 $X=\partial_s$，体积 $J\,ds\,d\omega$。取光滑非负 $c(\omega)$，积分为 1，支在外向 $\omega\cdot\nu_y>1/2$。标量点源的核取

$$
T=J^{-1}F X\otimes X,\qquad
 F''+V(X,X)F=0,\quad F(0)=0,\quad F'(0)=c(\omega)
$$

（此式撇为 $s$ 导数）。向量点源 $v$ 取同式，改为
$F=c(\omega)\langle(\int c\,\omega\otimes\omega\,d\omega)^{-1}v,\omega\rangle$。
矩阵正定。与标量和一形式检验配对，所得分别为
$\int F(\phi''+V(X,X)\phi)\,ds\,d\omega$ 及
$-\int F\partial_s(\phi(X))\,ds\,d\omega$，故分别产生 $\phi(y)$ 及 $\phi_y(v)$。

乘固定光滑径向切口，近零为一，在 $s\ge\epsilon r_y$ 为零，得

$$
P S_H=1-B_H,\qquad Q S_M=1-B_M.
\tag{E.5}
$$

余核光滑，在 $z_x-z_y\ge c\epsilon$。全部核均有 $z_x-z_y\gtrsim d(x,y)$，$d$ 为柱距离。因 $J=s^2\widetilde J$，短核分别为 $d^{-1},d^{-2}$ 乘极坐标光滑系数。在差变量半径 $2^{-j}$ 的环上对其 Fourier 变换作 $k$ 次频率导数，界为
$C_{k,L}2^{-j(a+k)}(1+2^{-j}|\xi|)^{-L}$，其中 $a=2,1$，外变量导数同样。求和即得所述局部阶数。把出射锥反转，可得方向相反的短核。

## E.3　球背景的尾及小扰动

只对球背景的 (E.5) 余项作长程求解。变 $U\mapsto e^v U$，令 $\mathcal L v=2U^2v\,dz^2$。由

$$
r^2R(q)=2(1-U^{-2})+4U^{-2}\partial_z\log U-2U^{-1}\Delta^\circ U
$$

（允许 $U$ 依角而变）、$D_v\rho=-(\rho+p_\nu)$ 以及径向 $l_b$ 的两个二次项抵消，得

$$
P\mathcal L v=4U^{-2}\mathcal H v,\quad
 \mathcal H=\partial_z-\tfrac{U^2}2\Delta^\circ+\mu,\quad
 \mu=U^2[1-4\pi(\rho-p_\nu)]\ge(1+U^2)/2-U'/U .
$$

化简 $\mu$ 用了背景约束 $U'/U=4\pi U^2\rho-(U^2-1)/2$，末式再用 $p_\nu\ge0$。
故取 $R_H=S_H+\mathcal L\mathcal H^{-1}(U^2/4)B_H$，其中 $\mathcal H^{-1}$ 逐球谐由深端积分，次数 $l$ 的阻尼为 $\mu+U^2l(l+1)/2$。平滑性由 $B_H$ 供给角导数，径向导数由方程换回。

动量行用物理正交标架，取 $\dot k=r^{-1}(\kappa,\beta_A,K\gamma^\circ_{AB}/2)$。用 $\nabla_\nu e_A=0,\ \nabla_{e_A}\nu=e_A/(rU)$ 得

$$
U^{-1}(2\kappa-K')+\operatorname{div}^\circ\beta=F_\nu,\qquad
 U^{-1}(\beta'+2\beta)-d^\circ(\kappa+K/2)=F_A.
\tag{E.6}
$$

球均值用 $K=0,\ \kappa=UF_\nu/2$。旋度支的衰减率为 2。其余取 $\kappa=0,\ \beta=d^\circ b$。令 $L=\sqrt{l(l+1)}$，对 $(K,\sqrt2 Lb)$ 的齐次矩阵为

$$
A=\begin{pmatrix}0&-d\\d&-2\end{pmatrix},\qquad d=UL/\sqrt2 .
$$

$l\ge2$ 时 $d\ge\sqrt3$，$P_d=\left(\begin{smallmatrix}1&-1/d\\-1/d&1\end{smallmatrix}\right)$ 一致正定，$A^tP_d+P_d A=-2P_d,\ P_d'=O(|U'|)$。$l=1$ 时 $1\le d\le C$，取 $\lambda<1$ 充分近 1，改取
$\int_0^\infty e^{s(A+\lambda I)^t}e^{s(A+\lambda I)}ds$。因 $|e^{s(A+I)}|\lesssim 1+s$，此矩阵在重根处也光滑且一致正定。故取小 $U'$ 可得任给的小于 1 的率。记所得深端零解为 $\mathcal V F$，取 $R_M=S_M+\mathcal V B_M$。两尾的任意输入导数作用在 $B_H,B_M$，输出角导数用旋转交换，径向导数只在输出端读系数。

取 $.99<\sigma_0<\sigma_1<1$，令背景尾有 $\sigma_1$ 的率。设

$$
R^0={\rm diag}(R_H,R_M),\quad
 L_c=D_c R^0-I,\qquad \mathcal R_c=R^0(I+L_c)^{-1}.
\tag{E.7}
$$

用 $e^{\lambda z},\ 0\le\lambda\le\sigma_0$ 共轭。$R^0$ 在 $H^s\to H^{s+2}\times H^{s+1}$ 有界，对局部一致范数亦然。对角差为小系数的二阶和一阶，交叉项为 $O(l_c)$ 的乘法和系数含 $l_c,\partial l_c,j_c$ 的至多一阶算子。故在所需固定低阶，包括 $s=0,4$，可令 $\|L_c\|\le1/2$。由级数得逆及单侧支。当只变控制时
$\dot{\mathcal R}_c=-\mathcal R_c\dot D_c\mathcal R_c$。

补充高导数常数的局部性。$I+L_c$ 是主符号接近恒等的零阶算子，局部椭圆参数式给标准阶数。对分离的两窗，在输入窗 $J$ 外给共轭后的伴随逆以 $L^2$ 源，内段解齐次方程，局部正则给 $J$ 中任意 $H^s$ 界。这里邻域外部分只用分离核在输出侧的导数及全局 $L^2$ 界。对支在 $J$ 的 $H^{-s}$ 输入，由对偶即得原逆在稍大窗 $J'$ 外的 $L^2$ 界，在 $J'$ 上由伴随的非齐次局部估计得 $H^{-s}$ 界。再在分离的输出窗用局部正则，来自 $J'$ 的项由分离核两端导数控制。最后施 $R^0$，同样分区。撤销权、Sobolev 嵌入即得 (E.4) 的核界，参数式的平滑余项也可如此估计。故无需沿传播区间累乘高阶常数。引理得证。

## E.4　有效初值的实际脉冲

取局部有限叠加的 (E.3) 方向，记

$$
\widetilde m=m_b+\sum u_jm_j,\qquad\widetilde l=l_b+\sum u_jl_j,
 \qquad a_c=a_b+\sum u_ja_j,\qquad f_c=a_c^2.
$$

对四元源 $V$ 解

$$
(m_c,l_c)=(\widetilde m,\widetilde l)+\mathcal R_b V,\qquad
 V=V-\mathcal C((\widetilde m,\widetilde l)+\mathcal R_b V;f_c).
\tag{E.8}
$$

以单位窗 $I_i$（编号随 $z$ 增加）的局部 $H^4$ 上确界为范数，记 $b_i$ 为与略大窗相交的参数绝对值乘相应固定低阶方向常数之和。由 (E.3) 原点误差为 $O(b_i^2)$。右端导数范数为 $O(\sup b_i+\|V\|)$，共轭后仍然成立。小球压缩给解。将沿线段的平均导数移到左边，按单位窗分源，得到

$$
\|V\|_{H^4(I_i)}+
 \|(\mathcal R_b V)_m\|_{H^6(I_i)}+\|(\mathcal R_b V)_l\|_{H^5(I_i)}
   \lesssim \sum_{j\le i+O(1)}e^{-.99\,{\rm dist}(I_i,I_j)} b_j^2 .
\tag{E.9}
$$

读到控制之前响应严格为零。高阶用光滑流共轭的差商，最高未知的系数为 $D_c\mathcal R_b$，在原低阶空间有逆。切口交换子降一阶，向量场交换子不升阶，远窗直接微分输出核。依次稍扩大本窗即得各固定阶的光滑解和参数依赖。局部高阶常数可以随段取。该构造给出 (E.3) 指定的一阶变化，余项为 (E.9)。在频率随 $z$ 不增、$b_i\le C_i N_i^{-.5012}$ 的用法中，相邻窗常数合并，隔段常数以冻结区长度支付，则余项为 $O_i(N_i^{-1.0024})$。

## E.5　固定有限段的两端

以下延拓只在辅助的短时间图上用。留足已给的中央闭区间及其因果缓冲。向外的每一侧依次留出切换真空小修正、切换有效脉冲、切换球背景的三个带，彼此有正间隔。所有长度先于局部高频参数固定。

**球背景。** 在正交余切 $(\sqrt h\,\zeta_z,\zeta_A)$ 先给球对称根，其 $\rho,j_\nu$ 即与未知 $h$ 无关。由 (E.2)

$$
H=1-h,\quad H'+H=c=8\pi\rho,\quad
                         \kappa=4\pi h^{-1/2}j_\nu .
$$

设内接点有 $0<H_-<1$。在 $(z_--\epsilon,z_-]$ 平滑截原根，靠右不变，靠左为零，取 $\epsilon$ 使 $J_1=\int e^{s-z_-}c_1(s)\,ds<H_-$ 且 $H_-<e^{-\epsilon}$。取更内侧紧支的 $0\le\chi_0\le1$ 使 $J_0=\int e^{s-z_-}\chi_0^2\,ds>H_--J_1$，因上确界为 $e^{-\epsilon}$。用关于径向动量偶、离轴向的实根 $a_0$ 归一至 $8\pi\rho(a_0^2)=1$，在内侧给根
$\sqrt{(H_--J_1)/J_0}\,\chi_0 a_0$。自平坦中心积分，命中 $H_-$，并在接点邻域完全相同。内段 $c<1$，末段 $H(s)\le e^{z_--s}H_-<1$。外接点先短程截原根至零，再加 $c<1/2$ 的同类鼓包，保持 $H<1$。之后 $H=C e^{-z},\ k=0$，即时间对称 Schwarzschild。两端都留有一段全角正谱区。在平坦中心起步的短段，保留该次全部启动及其中心，只接外帽。其后的主段在每一紧参数族上有 $H_->0$ 的下界，来自冻结 $H=c>0$ 和 B 的逼近。

**固定支集的增广逆。** 在单帽的固定柱带 $I=[a,b]\times S^2$，取上述正谱带 $V\Subset I$，读任意在固定有限阶近此球资料的 $(m,l,a_*)$，记 $D=D_{m,l}\mathcal C(m,l;a_*^2)$，$\mathcal T'v=\mathcal T(m,2a_* v)$。对支在 $I$ 的源可构造

$$
\begin{gathered}
 D\mathcal R-\mathcal T'\mathcal S=I_{\rm op},\\
 \mathcal R=(R_m,R_l)\in\Psi^{-2}\oplus\Psi^{-1},\quad {\rm supp}\,\mathcal R U\subset I,\\
 {\rm supp}_x\mathcal S U\Subset V,\qquad \|\mathcal S U\|_{C^j_{x,\zeta}}\lesssim_{i,j,s}\|U\|_{H^{-s}}.
 \end{gathered}
\tag{E.10}
$$

$j,s$ 可任意固定。若输入支退离端点且仍含 $V$ 的小区间足以容纳输入，则输出也可限在该区间。

用 E.2 的正、反定向短核 $S_\pm$，此处用当前资料。两个对角误差均光滑，交叉误差至多 $d(x,y)^{-2}$，故

$$
DS_\pm=1+K_\pm,\qquad K_\pm\in\Psi^{-1},\qquad
             \pm(z_x-z_y)\ge c_i d(x,y)\quad\text{于支集上}.
$$

给 $K_\pm$ 两端乘在扩大带内为一的切口。在给定径差的球面上核的绝对行和、列和均有界，因角帽面积为 $O_i(|z_x-z_y|^2)$。有序径向积分及 Schur 估计给 $\|K_\pm^p\|_{2\to2}\le(C_i B)^p/p!$，$B$ 为扩大带长。因此 $R^\pm=S_\pm(1+K_\pm)^{-1}$ 在 $I$ 上为同向真逆，切口预留一层短核缓冲即可。局部阶数由 $1+\Psi^{-1}$ 的参数式和此有界逆得出。无需人工帽满足慢变条件。

取 $V_1<V_2<V_3$ 为 $V$ 内分离的小带。令 $\omega_++\omega_-=1$ 在 $V_2$ 由正向换为反向，$\chi_+$ 在 $V_3$ 从 1 变 0，$\chi_-$ 在 $V_1$ 从 0 变 1。取

$$
\mathcal R=\sum_\pm\chi_\pm R^\pm\omega_\pm,\qquad
 \mathcal E=D\mathcal R-I_{\rm op}=\sum_\pm[D,\chi_\pm]R^\pm\omega_\pm .
$$

定向保证支集，输入和交换子支分离保证 $\mathcal E$ 核平滑，输出在 $V_1\cup V_3$。令 $v=(\omega,\zeta_i)$，取根方向 $a_*\eta v_j$，$\eta\ge0$ 支在正谱带允许的动量环内，在开方向集上正。$\mathcal T'$ 在这些方向的矩阵为正对角常数乘
$\int 2a_*^2\eta vv^t\,d\zeta/d_m$，可逆，因为一个仿射函数在方向球开集上恒零只能各系数全零。取光滑纤维右逆 $G$，置 $\mathcal S=G\mathcal E$ 得 (E.10)。若 $D^*\xi=0$，分部给 $\langle\xi,\mathcal E U\rangle=-\langle\xi,U\rangle$，说明此补偿处理了可能的 Killing 初值配对。

**有效延拓。** 记球延拓为 $(m_e,l_e,a_e)$。取

$$
(m^\flat,l^\flat,a^\flat)=(m_e,l_e,a_e)
                    +\chi_c(m_c-m_b,l_c-l_b,a_c-a_b)
$$

在第二带切换，支外增量为零。对两帽取 (E.10) 直和，在球延拓处固定逆。用 (E.8) 的压缩，改令

$$
(\bar m,\bar l,\bar a)=(m^\flat,l^\flat,a^\flat)
                                      +(\mathcal R_e,\mathcal S_e)V,
 \qquad V=V-\mathcal C(\bar m,\bar l;\bar a^2).
$$

原误差 $O_i(N_i^{-.5012})$ 支在两帽，右端导数为 $O_i(N_i^{-.5012}+\|V\|_{H^4})$。由 (E.10) 可在两帽的支集子空间直接解。帽的内界取在第一、二带之间，故在将切换真空小修正的开邻域内仍等于 $(m_c,l_c,a_c)$。残差支离边有余量，可由退边性质和差商恢复各阶光滑性。所得有效变化是固定光滑范数中 $O_i(N_i^{-.5012})$ 的紧支输入。lapse、shift 同步延拓。短时参考用原球延拓，中央段未改变。本章到此只解了 $\mathcal C=0$，下一步对 $\mathcal C_{\rm v}=0$ 的求解还要使用 (E.10) 的平滑分量。
