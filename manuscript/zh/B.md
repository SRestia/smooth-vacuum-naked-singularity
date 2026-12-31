# B　同一初面的慢变参考解

**本章内容。** 沿 A 的曲线慢变的真 Einstein–Vlasov 解，前柱整球、后柱到外零锥，两侧在同一初面上数据 $(q,k)$ 与 $(q,-k)$；另给后柱整球的辅助参考。

**所用结论。** A 的命题与 (A.1)–(A.9)、A.5 的锥旁展开、A.6 的道路；G 章的 (G.1)。

把 A 的曲线走得很慢并不能直接给出 Einstein 方程的解。我们实际解一侧的入流问题，用有限多个角向脉冲控制偏离位似族的慢模。另一侧的边界值已由反射确定，靠外锥的单向性估计。

**命题 B。** 预给非减整数 $r_i\to\infty$，将 A 的第 $i$ 个紧段取到 $(r_i+5)\sup\bar a<2$，其中 $\bar a=1-E_0$。可预定任意有限的更小上限和每段任意小的逼近误差。存在一列从深部平坦核开始的有限截断，给出光滑的球对称无质量 Einstein–Vlasov 解。前柱解到整个三球，后柱解至实际外零锥，初面位置与时钟相同，初面数据在推进方向下的第二基本形式相反，粒子空间余切互为反射。经有限的起步和恢复时间，在每段的随动图中度规和方向三次矩密度与当时的剖面 $C^{r_i}$ 接近。每个所用正尺度紧集上，对任一给定阶有与截断深度无关的界。各交界可任意增加固定剖面的停留长度。

起步可以经过 A 中仅有低阶矩匹配的剖面，要求的是实际解光滑。起步段本身的高阶常数允许依赖截断编号。以下常数除另行说明均只在固定的扩大紧段上使用。

## B.1　三条原函数和同一份初值

仍用 (G.1)，写 $E=e^\psi,\ H=Eh,\ \tau=\log V,\ x=r/V$。本章 $E$ 为正的度规系数，$E_0$ 保留 A 中的通量意义。用 (A.8) 的 $P,q,\Phi,M_j$。零壳为 $p_V=-EP(h+q^2)/2$，测度为 $L\,dL\,d\theta\,dP/(r^2P)$。由 $4\pi r^2T_{rr}=M_0,\ 8\pi r^2T_{Vr}=-E(hM_0+M_2)$ 及 Hamilton 方程，得

$$
\begin{split}
 x\psi_x&=M_0,\qquad xh_x=1-h-hM_0-M_2,\qquad H_x=E(1-h-M_2)/x,\\
 \dot x&=-x+\tfrac12E(h-q^2),\\
 \dot{\log P}&=\tfrac E{2x}[h-1+M_2+(2-M_0)q^2],\\
 \dot{\log q}&=-\tfrac E{2x}[2h-1+M_2+(1-M_0)q^2],\\
 \dot\Phi&=\tfrac E x[3h-2+2M_2+(3-2M_0)q^2]\Phi.
 \end{split}
\tag{B.1}
$$

点号沿粒子，最后一式用 $2\dot{\log r}+4\dot{\log P}$，因为动量的比例因子与 $P$ 无关。沿固定 $x$ 的时间导数记为 $\partial_\tau$。对 $q$ 分部给

$$
\begin{split}
 \partial_\tau M_j&=(x-H/2)\partial_xM_j+(E/2)\partial_x M_{j+2}\\
 &\quad+\frac E{2x}\left([(2-2j)h+j-2+(2-j)M_2]M_j+
                                       (2-j+jM_0)M_{j+2}\right).
 \end{split}
$$

对 $j=0$ 除以 $x$ 并积分一次，再以 $j=0,2$ 对径向约束微分，得到

$$
\begin{split}
 \partial_\tau\psi&=(1-H/(2x))M_0+E M_2/(2x)+J,\qquad
           J_x=E(3M_2-M_0)/(2x^2),\\
 \partial_\tau h&=xh_x+E(h^2M_0-M_4)/(2x).
 \end{split}
\tag{B.2}
$$

后一式的左减右记为 $R$，则 $xR_x=-(1+M_0)R$，由中心或初面相容即为零。它也是剩下的 $VV$ 方程，因为 $G_{VV}+HG_{Vr}=-E\,\partial_V h|_r/r$。角方程由 Bianchi 恒等式给出。

改用方向变量和密度

$$
p=Eq,\quad F(\tau,x,p)=E^{-4}\Phi(\tau,x,q),\quad
 L_j=8\pi^2\int p^{j+1}F\,dp,\qquad M_j=E^{2-j}L_j .
$$

由 (B.1)–(B.2)

$$
\begin{split}
 \dot x&=W=-x+\tfrac12(H-E^{-1}p^2),\\
 \dot p&=p A=p\left[J-(2H-E+E^{-1}p^2)/(2x)\right],\\
 \dot F&=B F=\left[-4J-(2E-3H-3E^{-1}p^2)/x\right]F .
 \end{split}
\tag{B.3}
$$

关键是 $W,A,B$ 都只读径向积分所得的 $E,h,J$。反过来，解这三条径向积分和 (B.3) 即够。设 (B.2) 首式的左减右为 $\mathcal E$。换回 (B.1) 时输运多 $\mathcal E(q\partial_q+4)\Phi$，零阶矩多 $2\mathcal E M_0$，故 $\mathcal E_x=2M_0\mathcal E/x$，由边值为零。再用 $R$ 的方程。

前侧中心 $h=E=1,\ J=0$，邻域平坦。取移动锥和初面

$$
\dot x_c=-x_c+H_c/2,\qquad \dot x_e=-x_e+H_e .
\tag{B.4}
$$

此后点号在边界表示全导数。初面相对速度为 $-(H_e+E_e^{-1}p^2)/2<0$。对参数道路 $\theta(\tau)$，只在前侧给入流

$$
F(\tau,x_e,p)=\bar F_{\theta(\tau)}(\bar x_e,p)(1+\beta(\tau,p)),
                          \qquad |\beta|<1/2 .
\tag{B.5}
$$

横线为剖面值。$\beta$ 为光滑脉冲，取在入流支集内部。角根仍可取为光滑平方根。

置 $r_e=Vx_e,\ z=\log r_e$。由 (B.1)–(B.4)

$$
\begin{split}
 dz/d\tau&=H_e/x_e>0,\qquad
 \dot\psi_e=J_e+E_e(h_e M_0+M_2)_e/(2x_e),\\
 d h_\Sigma/dz&=1-h_\Sigma-\tfrac12(h_\Sigma M_0+2M_2+h_\Sigma^{-1}M_4)_e .
 \end{split}
\tag{B.6}
$$

因 $dr_e/dV=H_e$，单位法向 $n=(E\sqrt h)^{-1}\partial_V|_r$，片内外径向 $\nu=\sqrt h\,\partial_r+n$。光子能量和径向动量分别为 $P(h+q^2)/(2\sqrt h)$ 和 $P(h-q^2)/(2\sqrt h)$。把能量密度、动量密度乘 $r_e^2$ 后记为 $\rho_b,j_\nu$，则

$$
4\pi\rho_b=\tfrac14(hM_0+2M_2+h^{-1}M_4),\qquad
 4\pi j_\nu=\tfrac14(hM_0-h^{-1}M_4).
$$

$n(r)=0$ 使角向第二基本形式为零，径向分量由动量约束得 $\kappa_b=4\pi j_\nu/\sqrt h$。相应初值写成

$$
q_\Sigma=r_e^2(h_\Sigma^{-1}dz^2+d\omega^2),\qquad
                k_\Sigma=r_e\,\kappa_b h_\Sigma^{-1}dz^2 .
$$

后侧在同一个 $x_e,\psi_e,h_e$ 上给反射余切

$$
P'=P q^2/h,\quad q'=h/q,\quad
 \Phi^-(q')=(q^2/h)^4\Phi^+(q),\qquad M_j^-=h^{j-2}M_{4-j}^+ .
\tag{B.7}
$$

于是 (B.6) 末式不变，$j_\nu,\kappa_b$ 反号。取 $J^-_e=\dot\psi_e^+-E_e(h_e M_0^-+M_2^-)_e/(2x_e)$，从 $x_e$ 向内作三条径向积分，(B.2) 的两个误差在初面为零。以后只求 $x\ge x_c^-$，内界相对速度 $-p^2/(2E)\le0$。初面上径向能谱可另选光滑紧支的平方，只须保留三次矩，(B.1) 保证输运后亦然。

在 $x$ 与零分离、$E,h$ 非退化、$p$ 有界的物质区，短时解由交替作径向积分与沿特征输运取得。前者对密度 $C^0$ 局部 Lipschitz 到 $C^1_x$，入流横截，固定移动端点后保持 $C^1$ 暂定界并将积分时间取得小即可在 $C^0$ 压缩。高阶逐次微分，系数的空间导数只读低一阶密度。若上述紧区和 $E,h,J$ 的界保持，则 $\sup|F|$ 至多有限指数增长，随之各固定阶在有限时间内有界。入流角点在平坦起步时全部相容，后续使用先前的光滑历史。

## B.2　固定剖面的线性控制

### 两个衰减率

令 $y=x-x_c,\ b=\dot x_c,\ \Lambda=x-H/2+b,\ a=1-H_x(c)/2$。由 (B.2) 得 $\dot\psi_c=E_cM_2(c)/(2x_c)+J_c$，故

$$
\dot y=-\Lambda-p^2/(2E),\quad
 A(c,0)=-a+\dot\psi_c-\dot{\log x_c},\qquad
 B(c,0)=4a-2-4\dot\psi_c+2\dot{\log x_c}.
\tag{B.8}
$$

冻结时 $a=\bar a=1-E_0$。另一标量率是 $-c_e=-1+H_x(e)$，冻结时 $c_e>0$。先看 A 的单点角谱，记 $W_0=-w|_\Sigma$，由 (A.8)

$$
c_e=2-W_0+W_0(W_0-1)/(2(3+W_0))
              =(12-3W_0-W_0^2)/(2(3+W_0)).
$$

在 (A.1) 的对角坐标中向锥推进，记 $W_0(z)=-w(z)$。当 $\rho=0$，消去 $C$ 得 $\rho'=c_e(W_0(z))$，它对 $W_0$ 严格递减。若在初面为负，就有 $\rho<0$ 和 $W_0'=2W_0(E_{\rm flux}-\rho)>0$，其中 $E_{\rm flux}=O-I\ge0$，以后不能再回到 $\rho=0$，与趋锥矛盾。若为零，则在初面 $W_0'=0,\ W_0''=2W_0 E_{\rm flux}'>0$，由 $\rho'=c_e(W_0)+O(\rho^2+\rho E_{\rm flux})$ 得 $\rho''=0,\ \rho'''=c_e'(W_0)W_0''<0$，同样矛盾。真空端直接正。按紧段缩小角宽即可保持此性质，亦得 $h_\Sigma$ 的统一正下界。

### 两个输运空间

固定非零剖面，本节暂略冻结率的横线。相空间支集 $\mathcal S$ 是初面两段角区沿 $(W,pA)$ 扫出的管及结点 $(x_c,0)$。由 (A.1)–(A.2)

$$
\frac{dx}{d\tau}=x(\rho-1)\frac{\zeta_k}{\zeta_k\mp1}.
$$

横穿支以负速度通过锥，内侧一次简单折返后贴锥，外侧贴支留在外侧趋锥。令 $d=(y^2+p^2)^{1/2}$。在小半圆 $d\le d_0,\ p\ge0$，由 (B.8) 和 A.5

$$
v=(\dot y,\dot p)=-a(y,p)+O(d^{1+\gamma}),\quad
 \nabla v=-aI+O(d^\gamma),\qquad B=4a-2+O(d^\gamma)
\tag{B.9}
$$

对某 $\gamma>0$ 成立。稍扩大两入流角区，取由此扫出的管直到进入半圆，加上整个半圆，记为 $\mathcal D$。由横截入流、折返简单和 (B.9)，入半圆以前只需一致有界的有限飞行时间，且 $x\ge x_m>0,\ p\le p_M$。半圆外把 $d$ 光滑改成与一可比。

令 $\sigma=1/4$，取 $X_1=L^1(\mathcal D,p\,dp\,dx)$ 及 $X_-$，后者为内部紧支连续函数在 $\|g\|_-=\sup d^{2+\sigma}|g|$ 下的闭包。原入流、人工入流、侧边和结点上的加权值均为零，管和半圆的接合面算内部。容许原入流有非零迹的空间记为 $\widehat X_-$。直接积分有

$$
\|g\|_1\lesssim\|g\|_-,\quad
 \int p |g|\,dp\lesssim |y|^{-\sigma}\|g\|_-,\quad
 \int p^3|g|\,dp\lesssim\|g\|_- .
\tag{B.10}
$$

取齐次入流的自由输运 $U(t)$，乘子为 $\bar B$，本节 $t$ 表示 $\tau$ 的时间差。由 (B.9) 和 $p\,dp\,dx$ 的 Jacobian 对数率 $-3a+O(d^\gamma)$，

$$
\|U(t)\|_{X_1}\lesssim e^{-(2-a)t},\qquad
         \|U(t)\|_{X_-}\lesssim e^{-[2-(2-\sigma)a]t}.
\tag{B.11}
$$

半圆内的 $O(d^\gamma)$ 沿程可积。由稠密性得强连续性，第二个率在 $a=1$ 仍为正。

### 两种坐标的紧扰动

在固定 $x,p$ 坐标中线性化，$f=\delta F,\ \xi_e=\delta x_e$。三条径向积分的变分从前侧平坦核开始，则

$$
\begin{split}
 (\partial_t+\bar W\partial_x+p\bar A\partial_p-\bar B)f
      &=K_1 f=-\delta W[f]\bar F_x-p\,\delta A[f]\bar F_p+\delta B[f]\bar F,\\
 \dot\xi_e&=-c_e\xi_e+\delta H[f](\bar x_e),\\
 f|_e&=-\xi_e\bar F_x|_e+\beta\bar F_e .
 \end{split}
\tag{B.12}
$$

$K_1$ 在 $X_1$ 上紧，输出支在 $\mathcal S$，在 $x$ 处只读取 $x'\le x$。事实上令 $\alpha=2/a-2>0$，贴支有 $|\bar F|+d|\nabla\bar F|\lesssim d^{\alpha-2}$，所以 $\bar F,\bar F_x,p\bar F_p\in X_1$。横穿支用 (B.3) 和 $|\bar W|$ 在穿锥处的正下界得到一阶界。径向一阶 ODE 的基本解把每个输入点的核列写成有限个 $\mathbf1_{x'\le x}C(x,p;x',p')$ 乘上述可积函数，系数有界连续，故列在 $X_1$ 中连续，像相对紧。其闭绝对凸包紧。

带 $\beta=0$ 反馈的半群记为 $T_1(t)$。有限时入流从 $L^1(dt\,p\,dp)$ 到 $X_1$ 有界，由横截性及特征 Jacobian 即得。边界项经 $\xi_e$ 取值，单位初值球的标量历史一致 Lipschitz。体积分的被积函数在统一紧集中，因 $K_1$ 紧且自由流强连续。故由特征积分和有限时接续，

$$
T_1(t)-\big(U(t)\oplus e^{-c_e t}\big)
                           \quad\text{为紧算子}.
\tag{B.13}
$$

另取随动坐标 $x=X(s;x_c,x_e)$ 将 $s=-1,0,1$ 对应于 $0,x_c,x_e$，$X_s>0$，三点附近为纯平移，轴附近固定。用正的光滑导数匹配两个区间的长度即得。在冻结点用其 $x$ 值标记 $s$。记 $F_{\rm mov}=F\circ X,\ W_{\rm mov}=(W\circ X-X_t)/X_s$，径向积分也同时拉回，右边乘 $X_s$。随动态为 $Z=(g,\xi,\xi_e)=(\delta F_{\rm mov},\delta x_c,\delta x_e)$，$g|_e=\beta\bar F_e$。在半圆中以 $s=y$ 计权。若 $\delta=\|g\|_-+|\xi|+|\xi_e|$ 是距冻结值的小偏差，用 $\Delta$ 表示有限差，则

$$
\begin{split}
  \|\Delta(E,h,J,H)\|_\infty+\|\partial_s\Delta H\|_\infty&\lesssim\delta,\\
  |\Delta W_{\rm mov}|&\lesssim\delta (|y|+p^2)\quad(d\le d_0),\\
  |\Delta A|+|\Delta B|&\lesssim\delta .
 \end{split}
\tag{B.14}
$$

半圆外 $|\Delta W_{\rm mov}|\lesssim\delta$。扣除线性化后各右端可将 $\delta$ 换为 $\delta^2$。由 (B.10)，径向积分只读 $L^1_x$ 的 $L_0$ 和有界的 $L_2$，在其积分式上作两次变分即可。$H_x$ 不含 $M_0$，又 $W_{\rm mov}(0,0)=0$，沿 $y$ 积分即得第二行。

随动体反馈的加权值在结点为 $O(d^{\alpha+\sigma})$，离结点等度连续，因径向积分给 $C^{0,1-\sigma}$ 界，故紧至 $\widehat X_-\oplus\mathbb R^2$。体源在入流有非零迹时，沿特征积分至 $t$ 与回到入流所需时间的较小者，入流处积分长度趋零。离结点的等度连续性由特征和源的空间等度连续性给出。人工侧边有支集余量，结点在有限时内距离可比。由此得随动齐次强连续半群 $T_-(t)$，且

$$
T_-(t)-\big(U(t)\oplus e^{-at}\oplus e^{-c_e t}\big)
                          \quad\text{为紧算子}.
\tag{B.15}
$$

有限时体源与光滑入流的响应由其 $\widehat X_-$ 与边界上确界控制。

记 $\eta_c,\eta_e$ 为 $X$ 的两个参数导数。映射

$$
\mathcal I(g,\xi,\xi_e)
              =(g-(\eta_c\xi+\eta_e\xi_e)\bar F_x,\ \xi_e)
$$

从随动到固定空间有界且像稠密，并满足 $\mathcal I T_-(t)=T_1(t)\mathcal I$，非齐次脉冲亦然。由链式法则或在径向积分中对 $\bar F_x$ 作一次分部可验，结点无额外分布，因 $\bar F_x\in X_1$。其核中固定变分为零，只剩按 $-a$ 衰减的锥位移。

取 $0<2\vartheta<\min(\sigma,a,c_e)$。由 (B.11),(B.13),(B.15) 对各正整数时刻的紧差，两时间一算子的本质谱半径均小于 $e^{-2\vartheta}$。略减 $\vartheta$ 使 $|z|=e^{-\vartheta}$ 不碰谱，记圆外的有限秩 Riesz 投影为 $P_1,P_-$。补空间由预解式积分以 $Ce^{-\vartheta t}$ 衰减，有限维像上的半群延为矩阵指数群。由交织、稠密像及核的更快衰减，

$$
\mathcal I P_-=P_1\mathcal I,\qquad
   \mathcal I:\operatorname{Ran}P_-\longrightarrow\operatorname{Ran}P_1
                          \quad\text{为同构}.
\tag{B.16}
$$

### 控制全部慢模

设 $\mathcal L$ 为 $T_1(t)^*$ 不变的有限维空间，限制为群，特征指数实部至少 $-2\vartheta$，且其中每个泛函零化由零初值及任意光滑紧支 $\beta\bar F_e$ 得到的末态。证明 $\mathcal L=0$。

从 $(0,1)$ 出发的态为 $e^{-c_et}(0,1)$ 加上零初值且外加入流为 $-e^{-c_et}\bar F_x|_e$ 的解。后项的入流可在有限时 $L^1(dt\,p\,dp)$ 中由 $\beta\bar F_e$ 逼近，因 $\bar F_e$ 在支集内部正，$\bar F_x|_e$ 支在同一闭集，先截去边缘再取比值。由 $-c_e<-2\vartheta$，得 $\mathcal L$ 零化 $(0,1)$。

令 $K\phi=(K_1\phi,\delta H[\phi](\bar x_e))$，$G_s=(T_1(s)^*|_{\mathcal L})^{-1}G$。有 $\|G_s\|\lesssim_\eta e^{(2\vartheta+\eta)s}\|G\|$。对支在 $\mathcal S$ 且过去至入流时间不超过 $T$ 的检验态 $\phi$，沿自由流反推一段入流使其自由末态为 $\phi$。在入流标签和飞行时间坐标中先取内部紧支，再用 $L^1$ 逼近。令 $\phi_{-s}$ 为距末端 $s$ 的自由态，超过各轨的入流点后取零。真实解减自由解，差有齐次边界反馈和体源 $K\phi_{-s}$，故

$$
G(\phi,0)=-\int_0^T\langle T_1(s)^*G,K\phi_{-s}\rangle ds.
\tag{B.17}
$$

另一方面，对任意初态 $\phi$，以齐次自由输运作同一差并配对 $G_T$，得

$$
G(\phi,0)=\langle G_T,(U(T)\phi,0)\rangle+
                         \int_0^T\langle G_s,K U(s)\phi\rangle ds.
\tag{B.18}
$$

从 $x_e$ 逐层向内。若所有元已在 $\mathcal S\cap\{x\ge x_1\}$ 上为零，记单位球限制到邻接薄层 $x_1-\delta\le x<x_1$ 内 $\mathcal S$ 的范数上确界为 $\mathfrak g$。当 $x_1>\bar x_c$，向过去的轨道在层内只用 $O_{x_1}(\delta)$ 时间，进入已零区域后 $K_1$ 输出也在其中。用 (B.17) 得 $\mathfrak g\le C_{x_1}\delta\mathfrak g$。在离锥正距离的区间一致取步长，得到整个外侧。

在锥内紧邻的薄层，横穿支仍用 (B.17)。贴支向前留在层内趋锥，用 (B.18) 令 $T\to\infty$，首项由 (B.11) 消失。因 $K_1$ 紧，$\|\mathbf1_{\rm layer}K_1\|_{1\to1}=o(1)$。故积分至多

$$
o(1)\mathfrak g\,C_\eta\int_0^\infty e^{(2\vartheta+\eta-2+a)s}ds .
$$

取 $\eta$ 小可吸收。继续向内，在折返前用 (B.17)，折返后用 (B.18)。这两种方向都走向更大 $x$，停留至多 $C\sqrt\delta$，由简单折返及紧性得到。在后一式取 $T=C\sqrt\delta$ 使终项落到已零区域。故 $\mathfrak g\lesssim\sqrt\delta\,\mathfrak g$，有限步覆盖 $\mathcal S$。最后因 $K_1$ 总输出在 $\mathcal S$，对任意 $\phi$ 用 (B.18) 令 $T\to\infty$，得 $G=0$。

于是支在 $0<t<1$ 的光滑脉冲所给末态投影张成 $\operatorname{Ran}P_1$。否则取一非零对偶元零化之。持续时间小于一的脉冲可在单位段中平移，故读数在等待时间的一个区间上为零。有限维矩阵指数的解析性使之对一切等待时间为零。将任意长的脉冲分解成短脉冲，对偶元的群轨道所张空间即与上段矛盾。由 (B.16)，可固定有限多个脉冲 $\beta_j$ 及有界线性泛函 $l_j$，使从随动齐次态 $Z$ 出发，用 $\beta=\sum l_j(Z)\beta_j$ 后在时刻一消掉圆外投影。再等至某 $T>2$ 有

$$
\|\beta\|_{C^k}\le C_k\|Z\|,\qquad
 \|Z(T)\|\le\tfrac18\|Z\|,\qquad
 \sup_{0\le t\le T}\|Z(t)\|\le C_T\|Z\| .
\tag{B.19}
$$

中间时刻允许原入流非零迹。这个结论只在一个剖面上使用。

## B.3　前侧的实际跟踪

两解以各自 $x_c,x_e$ 作同一规则的随动坐标。令 $g=F_{\rm mov}-\bar F_\theta,\ \xi=x_c-\bar x_c,\ \xi_e=x_e-\bar x_e$，

$$
\delta=\|g\|_-+|\xi|+|\xi_e|,\quad D_1=\sup d^{3+\sigma}|\nabla_{s,p}g|,
                     \qquad \sup|\theta'|\le\epsilon .
$$

$\bar F_\theta$ 是在同一参数 $s,p$ 上的冻结值。以下 $v=(W_{\rm mov},pA)$，冻结时 $X_t=0$，实际 $X_t$ 由 (B.4) 决定。由 A.5，在任一紧段含真空端有

$$
\sup_{j\le2}d^{2+\sigma+j}|\nabla^j\bar F_\theta|
   +\sup_{j\le1}d^{2+\sigma+j}|\partial_\theta\nabla^j\bar F_\theta|\lesssim1 .
\tag{B.20}
$$

贴支的参数导数所生对数由 $d^\sigma$ 吸收。横穿支的 $p$ 离零，$\bar W$ 离零，先由 (A.8) 取纯 $p$ 导数，再用 $\bar W\bar F_x=\bar B\bar F-p\bar A\bar F_p$。$M_0$ 有界，结合三条原函数得到二阶空间导数及一阶参数与空间混合导数的界。真空端不取参数导数时还有物质振幅因子。

暂设 $\delta$ 小。在任一局部参数邻域，稍扩入流管的有限飞行时间为 $T_*$。实际速度和当前冻结速度相差 $O(\delta)$，这段时间内剖面变化为 $O(T_*\epsilon)$。用冻结速度的 Lipschitz 界和 Gronwall，实际支集在进入更小半圆前留在扩大管中。在半圆内由 (B.9),(B.14) 取半径和误差充分小，得

$$
\dot{\log d}\le-a_*/2,\qquad |\dot{\log d}|\lesssim1,\qquad
                B+(2+\sigma)\dot{\log d}\le-\sigma/2,
\tag{B.21}
$$

$a_*=\min\bar a>0$。故半圆外只读过去 $T_*$ 的历史。切换半径时在共同冻结剖面等候，较早入流的粒子即落到新半圆内。此时还不需要实际 $p$ 与 $|y|$ 可比。

由 (B.10),(B.14) 在 $y\ne0$ 处得

$$
\begin{split}
 |\partial_y\Delta(E,h,J,A,B)|&\lesssim\delta(1+|y|^{-\sigma}),\\
 |\partial_y\Delta W_{\rm mov}|&\lesssim\delta(1+p^2 |y|^{-\sigma}),
                       \qquad |\partial_y\Delta H|\lesssim\delta .
 \end{split}
$$

沿半圆内的实际特征有

$$
\int d(1+|y|^{-\sigma})\,d\tau
                                      \lesssim d_0^{1-2\sigma}.
\tag{B.22}
$$

确实每个二进层 $d\asymp r$ 停留 $O(1)$，当 $|y|\ge c r^2$ 直接得 $O(r^{1-2\sigma})$。在余下的细带内 $p\asymp r$，$\dot y=-p^2/(2E)+O(|y|)\le-c' r^2$，只能单向穿过，换 $y$ 为积分变量得同一界。半圆外的横穿段 $|\dot y|$ 离零，其余区段离锥。

记 $D_v=\partial_\tau+v\cdot\nabla$。有

$$
D_vg=B g+\mathcal R,\qquad
 \mathcal R=-(v-\bar v)\cdot\nabla\bar F+(B-\bar B)\bar F-
                                            \theta'\partial_\theta\bar F .
$$

故 $d^{2+\sigma}|\mathcal R|\lesssim\delta+\epsilon$，
$d^{3+\sigma}|\nabla\mathcal R|\lesssim(\delta+\epsilon)(1+d|y|^{-\sigma})$。又
$\nabla v=-\bar a I+O(d^\gamma+\delta)+O(\delta d |y|^{-\sigma})$ 于半圆内。对
$D_v\nabla g=(B I-(\nabla v)^T)\nabla g+g\nabla B+\nabla\mathcal R$
乘 $d^{3+\sigma}$ 后，速度梯度的主项抵消多出的一个 $\dot{\log d}$。由 (B.21)–(B.22) 沿程积分，半圆外只费有限时间，边界法向导数由非特征输运恢复，得某个 $c>0$ 下

$$
D_1(\tau)\lesssim e^{-c(\tau-\tau_0)}D_1(\tau_0)
       +\sup_{\tau_0\le u\le\tau}e^{-c(\tau-u)}
         [\delta(u)+|\theta'(u)|+\|\beta(u)\|_{C^1}] .
\tag{B.23}
$$

$C^1$ 含时间和方向导数。上述带权估计在实际有限时段先对 $d>0$ 作出再取上确界。

在真空端取 $\beta=0$。当物质振幅至多 $w_0$ 时，(B.20)–(B.21) 给
$\sup\|g\|_-\lesssim\|g(\tau_0)\|_-+\epsilon+w_0\sup\delta$。位置方程的固定坐标率 $-a,-c_e$ 负且离零，随动径向积分中纯粹由位置引起的附加误差含 $w_0$，故

$$
\sup(|\xi|+|\xi_e|)\lesssim |\xi(\tau_0)|+|\xi_e(\tau_0)|+\epsilon+
                   \sup\|g\|_-+w_0\sup\delta+(\sup\delta)^2 .
$$

取小 $w_0$ 可吸收，再用 (B.23)。这里无需贴支 $M_0$ 有一致非零衰减率。

在正物质段以某剖面 $\theta_0$ 的 (B.19) 取 $T$ 和脉冲。每块开始时取 $Z_j=Z(\tau_j)$，用 $\beta=\sum l_k(Z_j)\beta_k$，仅支在首单位时段内部。由同一坐标中的 (B.14),(B.20)，实际状态减去 $\theta_0$ 的线性演化，其体源及边界差至多

$$
C_{\theta_0}\big[\epsilon+\omega(\delta+D_1+\|Z_j\|)
                              +\delta^2+\delta D_1\big].
\tag{B.24}
$$

$\omega$ 随邻域缩小趋零。两冻结速度差在半圆内为 $O(\omega d)$，乘 $\nabla g$ 给 $\omega D_1$，实际速度变化同理给 $\delta D_1$。线性反馈的变化由径向积分和加权一阶连续性控制，位置漂移给 $\epsilon$，边界用 (B.5) 的光滑性。因而不需要在算子范数中比较不同流的平移。

令 $M=\delta(\tau_0)+D_1(\tau_0)$，$\Delta=\sup\delta$ 取自进入该邻域以来，$\mathcal E=\epsilon+\omega(M+\epsilon+\Delta)+(M+\epsilon+\Delta)^2$。由 (B.23) 和 (B.19) 的有限时源估计，

$$
\|Z_{j+1}\|\le\tfrac18\|Z_j\|+C_T\mathcal E,\qquad
 \sup_{\tau_j\le\tau\le\tau_{j+1}}\delta(\tau)\le C_T(\|Z_j\|+\mathcal E).
$$

第二式亦用于未结束的块。先固定 $\theta_0$、脉冲和 $T$，再缩参数邻域，求和并吸收给

$$
\sup(\delta+D_1)\le C_{\theta_0}(M+\epsilon).
\tag{B.25}
$$

取各自已经缩好的邻域的有限覆盖，顺次分段，每段可安排为该 $T$ 的整数倍。仅有限次更换估计常数。脉冲各阶由块首低阶误差控制，保持 (B.5) 的正性。若停在共同剖面，取其本身的脉冲，$\epsilon=\omega=0$。将上式的递推和 (B.23) 乘 $e^{c'(\tau-\tau_0)}$，$c'<c,\ e^{c'T}<2$，二次项的一因子用已得小界，得

$$
\delta(\tau)+D_1(\tau)\lesssim
                              e^{-c'(\tau-\tau_0)} M .
\tag{B.26}
$$

## B.4　反射侧的外锥

后侧只用 (B.6)–(B.7) 的边界值。三条径向积分在 $x$ 处只读 $x'\ge x$，而 $y=0$ 的相对速度为 $-p^2/(2E)\le0$，不需给锥内入值。令 $\epsilon'$ 含前侧 (B.25) 的界、参数漂移、后侧入段的加权一阶差和位置偏差。边界 $E_e,h_e,J_e^-,x_e,F_e^-$ 的差及 $F_e^-$ 的一阶差均为 $O(\epsilon')$，因 $\dot\psi_e^+$ 已由 (B.6) 给定。

暂设场、对齐的密度差和 $\xi=x_c-\bar x_c$ 小，取 $0<d_1\ll d_0$，$|\xi|\ll d_1$。在 $x\ge\bar x_c+d_1$ 的外段，初面附近只按已知的 $x_e$ 位移平移，靠内端用 $s=x-\bar x_c$。此坐标不读未知的锥位移。由 (A.9) 外段所有方向的径向速度都小于某负常数。以 $s$ 向外回溯到入流或初时刻。对各时刻在同一 $s$ 的场值差和密度差取上确界 $m_o(s), f_o(s)$，沿特征和径向 ODE 分别得

$$
f_o(s)\le C_{d_1}\big(\epsilon'+\int_s^1 m_o\big),\qquad
 m_o(s)\le C_{d_1}\big(\epsilon'+\int_s^1(m_o+f_o)\big)
$$

（外端标号归一）。故 $m_o+f_o\le C_{d_1}\epsilon'$，此大常数只乘已知小量。

在 $x_c\le x\le\bar x_c+d_1$ 以同一实际 $x$ 比较场，必要时参考取 A 的内侧延拓，记场差上确界为 $m$。由 (B.4) 的冻结率 $-\bar a$，

$$
\sup|\xi|\le C_*(m+\epsilon')
\tag{B.27}
$$

其中 $C_*$ 不读 $d_1$。在 $0\le y\le d_0$ 上改比较 $F(x_c+y,p)$ 与 $\bar F(\bar x_c+y,p)$，全差的加权范数记为 $D$，横穿支记为 $D_\perp$。平移冻结场，随动场差至多 $C_{d_1}\epsilon'+C(m+\sup|\xi|)$。

先在基本半圆内取小 $p_0$，再取 $d_0$ 小。横穿支在带内 $p\ge c>0$，贴支 $p\le p_0$。这是由于扩大后冻结入流在 $y=d_0$ 有严格角隙，横穿只需 $O(d_0)$ 时间，贴支一旦进入小半圆就不再出来。实际支集至入小半圆以前用 B.3 的有限飞行比较，旧入流在换段时预留共同停留。因而

$$
D_\perp\le C_{d_0,d_1}\epsilon'+C_{d_0}(m+\sup|\xi|).
$$

贴支 $\int_0^{p_0}p^3d^{-2-\sigma}dp\lesssim p_0^{2-\sigma}$，于是
$|\Delta L_2|\lesssim D_\perp+p_0^{2-\sigma}D$。由 $H_x=E(1-h-M_2)/x$ 和锥点处径向速度相消，

$$
|\Delta \dot y|\lesssim(y+p^2)
       (m+\sup|\xi|+C_{d_1}\epsilon'+D_\perp+p_0^{2-\sigma}D).
$$

角速度和乘子差用场差即可。用 (B.21) 积分密度差方程，$p_0^{2-\sigma}D$ 的系数只读基本半圆，与 $d_0,d_1$ 无关。取 $p_0$ 小吸收，再用横穿估计得

$$
D\le C_{d_0,d_1}\epsilon'+C_{d_0}(m+\sup|\xi|).
\tag{B.28}
$$

最后在同一 $x$ 区间上比较径向积分。对齐密度差按 (B.10) 在长度 $O(d_1)$ 上给 $C d_1^{1-\sigma}D$。平移冻结矩回原处只费

$$
|\xi|\int_{|y|\le3d_1}|\partial_y\bar L_j|dy
                   \le\omega(d_1)|\xi|,\qquad \omega(d_1)\to0,\quad j=0,2 .
$$

此式在弱端也一致。由 (A.7)–(A.8)，贴支 $\bar L_0=|y|^\alpha b_1(y)$，$\alpha=2/\bar a-2$，$|b_1|+|b_1'|\lesssim w_{\rm mass}$，$w_{\rm mass}$ 为物质振幅。事实上 $I_k/|w|^{2/\bar a}$ 的去形状因子有界且对数导数有界，$I_k'=O(|w|), I_k''=O(1)$，故 $(\rho-1)/w,h,E,q_i/|w|,w/y$ 的一阶导数有界。固定弱端角窗下这些常数一致。故导数积分为 $O(w_{\rm mass}(d_1^\alpha+d_1))$，先对小振幅取小，再在余集用 $\alpha$ 的正下界。$\bar L_2$ 更好，横穿支有界一阶导数。因此

$$
m\le C_{d_0,d_1}\epsilon'+C d_1^{1-\sigma}D+
                    \omega(d_1)\sup|\xi|+C d_1 m .
$$

先定 $p_0,d_0$，再令 $d_1$ 小，联立 (B.27)–(B.28) 吸收，最后取 $\epsilon'$ 小使 $|\xi|\ll d_1$。一阶差由 (B.23) 同一论证给出。在共同冻结段上乘 $e^{c'(\tau-\tau_0)}$，外段回溯时间有界，贴支衰减和锥点率可保留一半，径向积分在同一时刻进行。先按减半后的率作上述选择，再缩小 $c'$，得到后侧同样的指数恢复。

## B.5　高阶控制与恢复

### 锥旁的支集

由 (B.10),(B.23)，$|M_0|\lesssim |y|^{-\sigma}$，$|M_2|+|\partial_yM_2|\lesssim1$，$|\partial_y(E,h,J)|\lesssim1+|y|^{-\sigma}$。令 $u=x_c E_c^{-1}p,\ G=E_c^4 x_c^{-2}F$，(B.8) 中的随动全导数正好消失，得

$$
\begin{split}
   \dot y&=-ay+O(|y|^{2-\sigma})-K(y)u^2,\qquad K(y)=E_c^2/(2E x_c^2)>0,\\
   \dot u&=u[-a+O(|y|^{1-\sigma}+u^2)],\\
   \dot G&=[4a-2+O(|y|^{1-\sigma}+u^2)]G .
 \end{split}
\tag{B.29}
$$

由 A.5 及有限飞行比较，在小半圆入口 $u/|y|$ 接近出生时的 $\bar a/\sqrt k$。先取小半径，再缩小漂移与低阶差，按扩大后的标签区间保持严格余量。暂设 $u/|y|\le C_0$，则 $|(\log(u/|y|))^{\cdot}|\lesssim_{C_0}|y|^{1-\sigma}$ 且 $(\log|y|)^{\cdot}\le-a_*/2$。将半径取到使右端误差积分在第 $i$ 段至多 $2^{-i-6}$，即可闭合并跨段相乘。换段以前，早先已入半圆的粒子在共同停留时间内缩入新半圆，新粒子在两段共有的冻结区作有限飞行比较。因 $\bar a\le1$ 且 $k$ 一致离零，$C_0$ 可统一取。这样

$$
u/|y|\asymp\bar a_{\rm birth},\qquad
                 p\le C_i|y|
\tag{B.30}
$$

于实际贴支成立。不把出生率换成当前率，也无需统一的正角下界。锥旁除贴支外只有 $p\ge c_i>0$ 的横穿支。

### 场的纯时间导数

以下 $D=\partial_\tau|_{y,p}$。由 (B.2) 和 (B.3)

$$
\begin{split}
 D\psi &=\Lambda M_0/x+E M_2/(2x)+J,\\
 Dh &=(1+b/x)(1-h-M_2)-h\Lambda M_0/x-E M_4/(2x),\\
 DH &=E(1+b/x)(1-h)-E\Lambda M_2/x+HJ-E^2 M_4/(2x),\\
 DL_j&=\Lambda\partial_yL_j+(2E)^{-1}\partial_y L_{j+2}+R_j,\\
 R_j&=\left[(j-2)J+\frac{E}{2x}\{j-2+(2-2j)h\}\right]L_j
                                   +\frac{2-j}{2Ex} L_{j+2}.
 \end{split}
\tag{B.31}
$$

写 $J_y=c_0L_0+c_2L_2$，$c_0=-E^3/(2x^2),\ c_2=3E/(2x^2)$，$Q_j=\Lambda L_j+(2E)^{-1}L_{j+2}$。径向起点 $y_b$ 在前侧取于平坦核，后侧取初面。分部一次，

$$
\begin{split}
 DJ(y)={}&\frac d{d\tau}J(\tau,y_b)-\dot y_b J_y(y_b)
                      +\left[\sum_{j=0,2}c_j Q_j\right]_{y_b}^y\\
 &+\int_{y_b}^y\sum_{j=0,2}\left[(Dc_j)L_j-(\partial_z c_j)Q_j+
        c_j\{R_j-\Lambda_z L_j-((2E)^{-1})_zL_{j+2}\}\right]dz.
\end{split}
\tag{B.32}
$$

故端点只出现 $\Lambda L_0$，被积式中至多有一个未乘 $\Lambda$ 的 $L_0$ 型因子。

### 逐阶估计

令 $r_*=(y^2+u^2)^{1/2}$。对任意固定 $n$，$\ell+i+m\le n$，有

$$
\begin{array}{ll}
 |\partial_y^\ell D^i\partial_p^m F^{\rm lay}|
                  \lesssim_n r_*^{-2-\sigma-\ell-m},&
 |\partial_y^\ell D^i\partial_p^m F^{\rm tr}|
                  \lesssim_n 1+|y|^{1-\sigma-\ell},\\
 |\partial_y^\ell D^i(E,h,J)|\lesssim_n 1+|y|^{1-\sigma-\ell},&
 |\partial_y^\ell D^iH|\lesssim_n 1+|y|^{2-\sigma-\ell}.
 \end{array}
\tag{B.33}
$$

横穿支在 $\ell=1$ 还可取有界。常数读入段相应阶数的界，不随冻结停留长度增加。归纳证明如下。

低于 $n$ 阶的贴支矩导数由 (B.30) 直接给 $|\partial_y^\ell D^i L_j^{\rm lay}|\lesssim_n |y|^{j-\sigma-\ell}$，横穿支矩与其密度同阶。先求场。含一个径向导数时先用径向积分方程，$H_x$ 不含 $M_0$，故 $H$ 多一阶。纯时间导数用 (B.31)–(B.32) 再作 $n-1$ 次 $D$。由于 $\partial_y D^i H$ 在 $i\le n-1$ 已有界，$\Lambda(0)=0$ 恒成立，故 $D^i\Lambda=O_n(|y|)$，$D^i Q_j$ 有界，积分项仍至多为 $O_n(1+|y|^{-\sigma})$。位置的第 $n$ 阶由场的低一阶取得。先做完前侧，再做后侧。(B.32) 的 $J_e^-$ 在第 $n$ 阶需 $\psi_e^+$ 至 $n+1$ 阶，按 (B.6) 只读前侧 $J_e^+$ 和入流至 $n$ 阶。因而没有边值循环。

离锥段飞行时间有限，沿特征微分，折返处仍用 $\tau$ 作参。横穿带的 $v_y=-\Lambda-p^2/(2E)$ 离零，换用 $y$ 为演化变量，

$$
\partial_y F+v_y^{-1}DF+(pA/v_y)\partial_p F=(B/v_y)F.
$$

场的纯时间导数已知，故先得 $(\tau,p)$ 的 $n$ 阶有界，再依次恢复径向导数。$\ell=1$ 有界，$\ell\ge2$ 时最坏的场导数为 $O_n(1+|y|^{2-\sigma-\ell})$。有限飞行跨越入口时使用相邻段给出的同阶界。

对贴支先在 $(y,u)$ 上微分 $G$ 的输运。令 $v_*=(\dot y,\dot u)$，$B_*G=\dot G$。由场界、(B.29)–(B.30)，在支集上

$$
\nabla v_*=-a I+O(r_*^{1-\sigma}),\qquad
 |\nabla^k v_*|\lesssim_n r_*^{1-k},\qquad
 |\nabla^k B_*|\lesssim_n r_*^{-k}\quad(1\le k\le n).
$$

对 $r_*^{2+\sigma+n}\nabla^n G$，最高导数的齐次增长率至多

$$
4a-2+na-(2+\sigma+n)a+C_n r_*^{1-\sigma}
                     =-2+(2-\sigma)a+C_n r_*^{1-\sigma}.
$$

前两项之和至多 $-\sigma/2$，最后误差沿程可积，允许 $C_n$ 大。其余换位项只读低阶密度且乘权后有界。得到纯空间估计后，在同一总阶上按时间次数递增，用

$$
DF=BF+(\Lambda+p^2/(2E))\partial_yF-pA\partial_pF .
$$

右端速度取 $i'<n$ 次时间导数均为 $O_n(r_*)$，再取 $k$ 次空间导数至多为 $O_n(r_*^{1-k})$，故每换入一次时间微分不多损一幂。归纳完成。

### 普通高阶的恢复

若 $(4+n)\sup a<2$ 有严格余量，不乘权时第 $j\le n$ 阶的齐次率至多

$$
-2+(4+j)a+C_j r_*^{1-\sigma}.
$$

第零阶先沿 (B.29) 衰减，帽外只费固定时间。已知低阶普通密度界后由径向方程和 (B.31)–(B.32) 得场的第 $j$ 阶普通界，于是对 $j$ 阶导数沿程积分，时间导数按上式恢复。若 $B_j$ 为含低阶的普通 $j$ 阶界，则对某些段常数和多项式

$$
B_j(\tau)\le C_j e^{-c_j(\tau-\tau_0)}B_j(\tau_0)
     +C_j\left[1+\sup_{\tau_0\le s\le\tau}e^{-c_j(\tau-s)}
                                P_j(B_{<j}(s))\right].
$$

在第零阶略去多项式。逐阶代入并适当减小率，得到

$$
B_n(\tau)\le C_n'+C_n'e^{-c_n'(\tau-\tau_0)}
                                P_n'(1+B_n(\tau_0)).
\tag{B.34}
$$

最高阶系数只用了低阶加权界及 (B.29)，所以恢复常数不依赖未恢复的大常数。若新段开始时尚未取得新半圆的支集条件，先计入前一段有限飞行所需的过渡。

在第 $i$ 段取 $n=r_i+1$。恢复后普通一阶有界，令 $\delta_1=\sup\delta$。对 $d\ge\lambda$ 有 $|g|\lesssim\lambda^{-2-\sigma}\delta_1$，对 $d\le\lambda$ 比到边界再加 $C\lambda$。取 $\lambda=\delta_1^{1/(3+\sigma)}$ 得普通 $C^0$ 小量，以 $C^{r_i+1}$ 插值得到 $C^{r_i}$ 的规定精度。冻结解也有该高阶界，参数导数的对数由严格余量吸收。脉冲及参数的任意预定有限阶正阶导数可先取到不超过一，因此 (B.34) 的恢复常数不随最后缩小的漂移速度发散。即使在弱启动段，初面与锥始终分离，(B.33) 在初面给普通高阶界。沿 $\Sigma$ 插值并用 (B.6)，可把 $\partial_z h_\Sigma^{-1/2},\kappa_b,j_\nu$ 及其预定有限阶空间导数同时取得任意小。

## B.6　共用时钟、方向球和截断

在内侧平坦核有 $H=1$。缩窄各角窗可使 $5/2\le k\le7/2$，故有共同的 $x_*>0$ 使 $0\le x\le2x_*$ 在核内。全段可保持 $H\le C(1+x)$。对单点内解，核外 $\rho$ 的上界来自 A.2 的 $m\le m_*$、$3E_{\rm flux}^2\le4+2E_{\rm flux}+2m_*$ 及约束大根。按 A.4 在各紧段缩窗保留该界加一，外侧用 $|\rho|<1$，再用 (A.2)。对实际解由有限飞行比较和低阶逼近保留较小的真空核和较大的 $C$。

取正光滑 $b_1(x)$，在 $x\le x_*$ 为 $(1-x)^{-1}$，在 $x\ge2x_*$ 为 $c(1+x)^{-2}$，中间作光滑凸插值，$c>0$ 充分小。置

$$
f(x)=\exp(-\int_0^x b_1(v)dv),\qquad u=\tau+\log f(x),\qquad R=x/f(x).
$$

有 $0<f_\infty\le f\le1,\ R_x>0$，且

$$
g^{-1}(du,du)=-e^{-2\tau}E^{-1}b_1[2-(H-2x)b_1]<0 .
$$

轴旁 $u=\log(V-r)$，$R\omega=r\omega/(V-r)$。令 $u_j(\tau)=\tau+\log f(x_j(\tau))$，$j=e,c^+,c^-$。由位置方程和慢变精度可令 $|b_1(x_j)\dot x_j|$ 任意小，故各 $u_j$ 严格递增。用

$$
t=u_e^{-1}(u),\qquad
 R_j(t)=x_j(\tau_j)/f(x_j(\tau_j)),\quad \tau_j=u_j^{-1}(u_e(t)).
$$

前后 $u_e$ 相同，$t|_\Sigma=\tau$，$|t-\tau|\le|\log f_\infty|$。对整个 $u$ 作一元重参数化保证轴处光滑。在 $R$ 半轴上以正的光滑导数将轴、$R_c(t),R_e(t)$ 配到 $y=-1,0,1$，轴旁保留 $R\omega$，各段正逆图有相应的有限阶界。冻结时 $-t=s_c+\log f(x_e)-\log f(x)$，锥上 $dt=d\tau$，(A.9) 的法向率不变。漂移时 $\dot x_c=H_c/2-x_c$ 保证实际参考锥仍为零锥。最大向外速度及其一阶变化与冻结值在扩大紧段上任意接近。锥旁参考外膨胀严格正，因为 $dr/dV=H/2>0$。

核对方向变量。非轴处取球面局部单位标架，令 $\mathbf q=p_A/(rP)\in\mathbb R^2,\ \mathbf p=E\mathbf q$。这是方向球去掉 $P=0$ 的一个坐标图，$p=|\mathbf p|$。物质支集与该遗漏方向有正距。取 $P_S$ 为新坐标中空间余切长度、$\varpi$ 为方向，则 $P_S=e^t B_1(t,y,\mathbf p)P$，$B_1$ 光滑正，方向变换为微分同胚至其像，因类空片上零提升的法根是单根。所用密度为

$$
F_S=e^{-2t}\int P_S^3 f_{\rm part}\,dP_S
                  =(e^t/r)^2 B_1^4 E^4 F(\tau,x,|\mathbf p|).
\tag{B.35}
$$

这是固定方向的径向积分。有限截断由平坦起步，(B.3) 中 $p$ 解乘法方程，故每个有限时间区间在 $p=0$ 旁有一个可能随截断缩小的零邻域。冻结解在所用阶数有零迹。对标量差 $Q$ 及 $m=|\alpha|\ge1$，把低阶导数从零积分得

$$
|\partial_{\mathbf p}^\alpha D^\ell Q(|\mathbf p|)|
 \le C_m\sum_{j=1}^m p^{j-m}|\partial_p^jD^\ell Q|
 \le C_m'\sup_{0\le v\le p}|\partial_p^mD^\ell Q(v)|.
$$

$D^\ell$ 为任意 $\tau,x$ 混合导数。故整方向球的普通估计不损阶。位置方程比场值多给一阶，逆图和 (B.35) 至多读取图的一阶导数，所用的 $C^{r_i}$ 精度保持。

最后说明各段的先后关系。由浅到深编号，每个实际解从深向浅推进。预定各紧段及相邻扩大段的阶数、精度和 $\bar a$ 上限，按 A.6 选端点和角窗。选各自的有限控制、随动图、半圆及局部常数，再定足够慢的过渡与共同冻结区。每个可能的截断单独从平坦段沿有限曲线走到相应深端点。由 B.3–B.4 先使低阶误差小，再用 (B.26),(B.34) 在该点消去有限启动的大常数。由更深处进入同一端点时用相同的恢复估计，交接只读两邻段已定常数。其后可任意延长停留时间，取控制块长的整数倍。保留足够多的位似盒即可满足 G.2 的复制次数。B.3 与 (B.30) 中关于支集的过渡一并计入。起步及恢复的有限时间在选各段高频门槛之前规定。

固定一个浅端紧集和任意阶 $m$，从更深的一个 $r_i\ge m+1$ 的共同冻结段起，各更深截断已有一致普通 $m$ 阶界。到指定紧集只剩预先规定的有限时间，按 B.1 逐阶延拓，不再需要该阶有负率。因此在每个正尺度紧集有各阶界。这个论证适用于前侧整球与后侧闭外锥。命题 B 得证。

## B.7　后柱的整球参考

以下将 $y$ 固定为 B.6 配准后的径向标号，中心用直角图。记 $g_*=e^{2t}b_*$，$\mathfrak t_g S=S-\tfrac12g\operatorname{tr}_g S$。在后侧实际外锥上，B 给出了光滑的 $b_*,F_*$。内侧只延拓参考度规，密度在整球输运。用

$$
b_*=-\alpha^2dt^2+\lambda_r^2(dy+Vdt)^2+\mathcal R^2d\omega^2 .
$$

在锥旁对 $(\log\alpha,\log\lambda_r,V,\log\mathcal R)$ 选一套光滑比较函数 $c$，在指定的有限阶范数内充分接近全球冻结族，可在固定紧段的锥带以光滑近似及分割取得。远离锥用原光滑值，保留平坦核。若 $\mathcal E$ 为带内侧固定切口的 Seeley 延拓，在内侧取

$$
c+\mathcal E(c_{\rm out}-c|_{\rm out}) .
$$

每个固定阶的延拓范数有限，$t$ 作参数。这样实际外侧的喷流全部匹配，且类空性由对数变量保持。启动段选光滑比较，平坦起步时取平直值。共同紧段的比较函数固定使用。此处须先逼近，不能将仅有限阶的冻结解直接拼进光滑截断。

沿 $b_*$ 光子流，以 $\varpi$ 表空间余切方向、$P_S$ 为空间余切长度，$X$ 为基底和方向速度，$\kappa=d\log P_S/dt$。由 (B.35)，用原有入流和空的平坦初态解

$$
(\partial_t+X)F_*=(4\kappa-2)F_* .
\tag{B.36}
$$

$y=0$ 处最大向外速度为零，故没有由内侧进入外侧的光子，所得外侧即原解。

说明全方向流的性质，后文也用于波动估计。冻结时外带的所有零速度向内，离锥正距处有严格余量。锥内由 $p_z^2=J^2-L^2w$ 和 $w'<0$ 得至多一次简单折返，径向线穿过平坦中心。用 (A.9) 的坐标临时记锥距为 $Y$，令 $Z=p_A/p_Y$，则

$$
\begin{gathered}
 p_{s_c}=-G p_Y+\frac{|p_A|^2}{4x^2p_Y},\qquad
 (Y,Z)'=-a(Y,Z)+O((|Y|+|Z|)^2),\\
 \omega'=O(Z),\qquad (\log|p_Y|)'=a+O(|Y|+|Z|).
 \end{gathered}
$$

撇在这里沿 $-s_c$ 计。改用 $t$ 和 $P_S$ 不改变径向集 $\Lambda_{\rm rad}=\{Y=0,Z=0,\dot Y=0\}$ 的法向率或其上 $\kappa=a$ 的值。靠近该集有正不变小管。每一方向最终进入任一这样的管。对在外侧始终不横穿的光子，径向位置必趋锥，最大向外速度只由生成方向取得，取极限轨道即知方向也趋生成方向。对进入内侧的光子，静态第一积分给出出射支趋锥，未横穿的锥上光子就是生成线。由紧性，入管时间在每个紧族上一致有界。对缓慢移动的充分小 $C^2$ 扰动，在每条轨道最后一个固定长度的区间作比较即可保留这一结论。由入流与径向有正角距和角动量守恒，有限飞行时间内物质与中心有正距，老粒子已进入锥带。启动只需其有限时段的正距。可预留时间清除早期穿越内核附近的轨道，再按新段选核。

在径向集，$\nabla X$ 的三个收缩方向为 $-aI$，两个中性方向为零，仅有从收缩到中性方向的三角项，用固定等价内积可将其任意压小。对 (B.36) 取 $j$ 次空间及方向导数，最高导数对数增长率在小管中至多

$$
-2+(4+j)\sup\bar a+\epsilon .
$$

取 $l\le r_i-2$ 且此式对 $j\le l$ 严格负。管外只付固定时间常数，逐阶卷积，入流处由输运式换出法向导数。相减于当时的冻结方程，便得对某 $\lambda_i>0$

$$
\|F_*(t)-\bar F_{\theta(t)}\|_{C^l_{x,\varpi}}
 \le C_i e^{-\lambda_i(t-t_0)}
   \|F_*(t_0)-\bar F_{\theta(t_0)}\|_{C^l_{x,\varpi}}+C_i\epsilon .
$$

$\epsilon$ 含度规在 $C^{l+2}$ 中的偏差、入流差和参数的有限阶速度，可任意小。时间导数再用 (B.36)。用共同恒段恢复及 B.6 的深段起算，后柱整个辅助参考在正尺度上有截断一致的各阶界。

最后定义协变源及散度

$$
D_0=\operatorname{Ric}(g_*)-8\pi\mathfrak t_{g_*}T(g_*,F_*),\qquad
 L_*D=e^{2t}\nabla_{g_*}^\mu(\mathfrak t_{g_*}D)_{\mu\nu}.
$$

由 Bianchi 和 (B.36) 有 $L_*D_0=0$。外侧和固定内核中 $D_0=0$。强段若 $r_i\ge J_i+66$，可使 $\|D_0\|_{C^{J_i+62}}\le\epsilon_i$ 任意小。启动只要求有限常数。给定 $N(t)$ 使其对数各固定阶导数有界，置 $\rho=N^{-1/4}$，$\chi=0$ 于 $(-\infty,1]$，$\chi=1$ 于 $[2,\infty)$，取

$$
D_*=\chi(-y/\rho)D_0,\qquad
 \|D_*-D_0\|_{C^{J_i+1}}+\|L_*D_*\|_{C^{J_i}}
                      \lesssim_i \rho^{61}\lesssim_i N^{-15}.
\tag{B.37}
$$

这由 $y=0$ 的零喷流和 Taylor 公式得到。未截区域的 $D_0$ 只需固定小量。实际辅助度规的散度及源的支集仍须在该度规下另行控制。

## B.8　供 G 章使用的参考性质

以下都对参考度规说，$V$ 增大为推进方向，在前柱指物理过去，在后柱指物理未来。实际真空解对参考的误差由以后各章给出。

**(G1)。** (B.6) 给 $dr_e/d\tau=(H_e/x_e)r_e$，冻结时 $H_e=x_e$，故 $r_e$ 严格递增，且向深端 $r_e\to0$。两侧 $x_e,\psi_e,h_e$ 相同，(B.7) 使 $\kappa_b$ 反号，所以按各自推进方向的数据是 $(q_\Sigma,k_\Sigma)$ 与 $(q_\Sigma,-k_\Sigma)$。

**(G2) 的折线。** 沿固定角标的径向路有

$$
m(\dot\gamma,\dot\gamma)=-2E\Big(\frac H2-\frac{dr}{dV}\Big)\Big(\frac{dV}{d\lambda}\Big)^2 ,
$$

故 $dr/dV<H/2$ 即类时。从壁点出发的折线斜率为 $-x_e(V_e)<0$，而 $H>0$ 在紧段上有正下界（内侧 $H=x(1+\rho)$ 或平坦核 $H=1$，外侧 $\rho>-1$），所以类时余量一致为正。它只用 $V_e\le V\le2V_e$，并因 $r_e(V)$ 递增而留在柱内。

**(G2) 的检测盒。** 取冻结段。A.5 给 $x_0=x(w=2)\in(0,x_c)$，$\min_{[0,x_0]}(H/2-x)=\min_{[0,x_0]}x(\rho-1)/2$，在轴处按极限取值，为正。沿 $x=x_0$ 的单位切向 $e$ 类时，无迹应力给标曲率为零，且

$$
r^2\operatorname{Ric}_m(e,e)=8\pi r^2T_{ee}=\frac2w\int\zeta_k^{-1}dC\Big|_{w=2}>0 .
$$

冻结停留可任意长，故可放入 G.2 所要的任意有限个位似复制。

**(G3) 的锥旁速度。** 后柱参考锥 $y=0$ 是实际零锥，所以 $u_*(t,0)=0$。法向率不随坐标标号改变，冻结时为 $u_{*,y}(t,0)=-a$，锥外 $u_*=x(\rho-1)/2\cdot y_x(1+o(1))<0$ 近锥成立，离锥处由 A 的 $|\rho|<1$ 严格负。慢变误差在每段取小于 $a/8$ 及离锥余量的一半。记第 $i$ 段上 $a$ 的下确界为 $a_i>0$，取 $\lambda=\lambda_i\le a_i/4$，并小到不超过离锥处 $-u_*/y$ 下确界的一半（交界处光滑降为相邻较小者），则对小 $d$ 有 $u_*(t,-d)\ge2\lambda d$，锥外有 $u_*\le-2\lambda y$。虽然 $\lambda_i\to0$，每段的冻结停留长度可取到不小于 $1/\lambda_i$，于是 $\int_{-\infty}^t\lambda=\infty$。这个选择先于各段频率门槛。

**(G4) 的外膨胀。** 后柱中向未来的外向径向零方向为 $\partial_V+\tfrac12H\partial_r$，坐标球沿它的膨胀为 $H/r$，在锥带的紧段上有严格正下界。换成 G.3 的归一只乘有正上下界的因子。

**锥旁的光滑性。** 冻结剖面在 $y=0$ 只有 $j<2/a-4$ 阶角密度，但每个有限截断从平坦解起步，任何粒子在有限时间内不到达 $(y,p)=(0,0)$，故穿过 $y=0$ 为 $C^\infty$。截断取消后仍光滑，靠的是 B.5：深端 $a_i\to0$，(B.34) 的率 $-2+(4+n)a_i$ 对任一固定 $n$ 最终为负。
