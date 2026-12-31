# B. Slowly varying reference solutions on a common initial surface

In this section we construct solutions of the Einstein–Vlasov system that vary slowly along the curve of profiles found in Section A. The front solution covers full balls and the rear solution extends to the outer null cone. On a common initial surface the two induce the data $`(q,k)`$ and $`(q,-k)`$. We also construct an auxiliary reference on the full balls of the rear cylinder. We use Proposition A and (A.1)–(A.9), the expansion near the cone in Section A.5, the paths of Section A.6, and the form (G.1) of the metric. The properties required by (G2)–(G4) are collected in Section B.8.

Moving very slowly along the curve of Section A does not by itself produce a solution of the Einstein equations. We solve the actual inflow problem on one side, and use finitely many angular pulses to control the slow modes that lead away from the homothetic family. On the other side the boundary values are then determined by reflection, and the estimate rests on the one-way character of the outer cone.

**Proposition B.** Let a nondecreasing sequence of integers $`r_i\to\infty`$ be given, and choose the $`i`$-th compact stage of the curve of Section A so that $`(r_i+5)\sup\bar a\lt 2`$, where $`\bar a=1-E_0`$. Finitely many smaller upper bounds, and an arbitrarily small approximation error on each stage, may be prescribed in addition. Then there is a sequence of finite truncations, each starting from a flat core at depth, which give smooth spherically symmetric solutions of the massless Einstein–Vlasov system. The front solution exists on full three-dimensional balls, and the rear solution exists up to the actual outer null cone. The two have the same initial surface and the same clock. With respect to the two directions of evolution the second fundamental forms of the initial data are opposite, and the spatial covectors of the particles are reflections of each other. After a finite time of start-up and recovery, the metric and the angular density given by the third radial moment are $`C^{r_i}`$ close to the current profile in the comoving chart of each stage. On every compact set of positive scales in use, and for every given order, there are bounds independent of the depth of the truncation. At each junction the dwell length at the fixed profile may be increased arbitrarily.

The start-up may pass through profiles of Section A for which only moments of low order match. What is required is that the actual solution be smooth. The higher-order constants of the start-up stage itself may depend on the index of the truncation. Unless stated otherwise, the constants below are used only on a fixed enlarged compact stage.

## B.1. Three radial integrals and the common initial data

We keep the form (G.1) and write $`E=e^\psi,\ H=Eh,\ \tau=\log V,\ x=r/V`$. In this section $`E`$ is the positive metric coefficient, and $`E_0`$ keeps its meaning as a flux from Section A. We use $`P,q,\Phi,M_j`$ from (A.8). The null shell is $`p_V=-EP(h+q^2)/2`$, with measure $`L\,dL\,d\theta\,dP/(r^2P)`$. From $`4\pi r^2T_{rr}=M_0,\ 8\pi r^2T_{Vr}=-E(hM_0+M_2)`$ and Hamilton's equations we obtain

```math
\begin{split}
 x\psi_x&=M_0,\qquad xh_x=1-h-hM_0-M_2,\qquad H_x=E(1-h-M_2)/x,\\ 
 \dot x&=-x+\tfrac12E(h-q^2),\\ 
 \dot{\log P}&=\tfrac E{2x}[h-1+M_2+(2-M_0)q^2],\\ 
 \dot{\log q}&=-\tfrac E{2x}[2h-1+M_2+(1-M_0)q^2],\\ 
 \dot\Phi&=\tfrac E x[3h-2+2M_2+(3-2M_0)q^2]\Phi.
 \end{split}
\qquad\text{(B.1)}
```

A dot denotes the derivative along a particle. In the last line we used $`2\dot{\log r}+4\dot{\log P}`$, because the scaling factor of the momentum does not depend on $`P`$. Let $`\partial_\tau`$ be the time derivative at fixed $`x`$. Integration by parts in $`q`$ gives

```math
\begin{split}
 \partial_\tau M_j&=(x-H/2)\partial_xM_j+(E/2)\partial_x M_{j+2}\\ 
 &\quad+\frac E{2x}\left([(2-2j)h+j-2+(2-j)M_2]M_j+
                                       (2-j+jM_0)M_{j+2}\right).
 \end{split}
```

We take $`j=0`$, divide by $`x`$ and integrate once. We then differentiate the radial constraint and use the cases $`j=0,2`$. This gives

```math
\begin{split}
 \partial_\tau\psi&=(1-H/(2x))M_0+E M_2/(2x)+J,\qquad
           J_x=E(3M_2-M_0)/(2x^2),\\ 
 \partial_\tau h&=xh_x+E(h^2M_0-M_4)/(2x).
 \end{split}
\qquad\text{(B.2)}
```

Let $`R`$ be the left side minus the right side of the second equation. Then $`xR_x=-(1+M_0)R`$, and $`R`$ vanishes by compatibility at the centre or on the initial surface. This is also the remaining $`VV`$ equation, since $`G_{VV}+HG_{Vr}=-E\,\partial_V h|_r/r`$. The angular equation follows from the Bianchi identity.

We pass to the directional variable and the density

```math
p=Eq,\quad F(\tau,x,p)=E^{-4}\Phi(\tau,x,q),\quad
 L_j=8\pi^2\int p^{j+1}F\,dp,\qquad M_j=E^{2-j}L_j .
```

By (B.1)–(B.2),

```math
\begin{split}
 \dot x&=W=-x+\tfrac12(H-E^{-1}p^2),\\ 
 \dot p&=p A=p\left[J-(2H-E+E^{-1}p^2)/(2x)\right],\\ 
 \dot F&=B F=\left[-4J-(2E-3H-3E^{-1}p^2)/x\right]F .
 \end{split}
\qquad\text{(B.3)}
```

The key point is that $`W,A,B`$ depend only on $`E,h,J`$, which are obtained by radial integration. Conversely, it is enough to solve these three radial integrals together with (B.3). Indeed, let $`\mathcal E`$ be the left side minus the right side of the first equation in (B.2). When we return to (B.1), the transport equation has the additional term $`\mathcal E(q\partial_q+4)\Phi`$ and the equation for the zeroth moment has the additional term $`2\mathcal E M_0`$. Hence $`\mathcal E_x=2M_0\mathcal E/x`$, and $`\mathcal E`$ vanishes by its boundary value. We then use the equation for $`R`$.

On the front side the centre has $`h=E=1,\ J=0`$ and a flat neighbourhood. The moving cone and the moving initial surface are given by

```math
\dot x_c=-x_c+H_c/2,\qquad \dot x_e=-x_e+H_e .
\qquad\text{(B.4)}
```

From now on a dot on a boundary quantity denotes the total derivative. The velocity relative to the initial surface is $`-(H_e+E_e^{-1}p^2)/2\lt 0`$. For a path $`\theta(\tau)`$ of parameters we prescribe inflow on the front side only:

```math
F(\tau,x_e,p)=\bar F_{\theta(\tau)}(\bar x_e,p)(1+\beta(\tau,p)),
                          \qquad |\beta|\lt 1/2 .
\qquad\text{(B.5)}
```

A bar denotes the value of the profile. The function $`\beta`$ is a smooth pulse supported in the interior of the support of the inflow. The angular amplitude can still be chosen as a smooth square root.

Put $`r_e=Vx_e,\ z=\log r_e`$. By (B.1)–(B.4),

```math
\begin{split}
 dz/d\tau&=H_e/x_e\gt 0,\qquad
 \dot\psi_e=J_e+E_e(h_e M_0+M_2)_e/(2x_e),\\ 
 d h_\Sigma/dz&=1-h_\Sigma-\tfrac12(h_\Sigma M_0+2M_2+h_\Sigma^{-1}M_4)_e .
 \end{split}
\qquad\text{(B.6)}
```

Since $`dr_e/dV=H_e`$, the unit normal is $`n=(E\sqrt h)^{-1}\partial_V|_r`$, and the outward radial unit vector in the slice is $`\nu=\sqrt h\,\partial_r+n`$. The energy and the radial momentum of a photon are $`P(h+q^2)/(2\sqrt h)`$ and $`P(h-q^2)/(2\sqrt h)`$. Let $`\rho_b`$ and $`j_\nu`$ be the energy density and the momentum density multiplied by $`r_e^2`$. Then

```math
4\pi\rho_b=\tfrac14(hM_0+2M_2+h^{-1}M_4),\qquad
 4\pi j_\nu=\tfrac14(hM_0-h^{-1}M_4).
```

Because $`n(r)=0`$, the angular part of the second fundamental form vanishes. The momentum constraint gives the radial component $`\kappa_b=4\pi j_\nu/\sqrt h`$. The corresponding initial data are

```math
q_\Sigma=r_e^2(h_\Sigma^{-1}dz^2+d\omega^2),\qquad
                k_\Sigma=r_e\,\kappa_b h_\Sigma^{-1}dz^2 .
```

On the rear side we take the same $`x_e,\psi_e,h_e`$ and prescribe the reflected covectors

```math
P'=P q^2/h,\quad q'=h/q,\quad
 \Phi^-(q')=(q^2/h)^4\Phi^+(q),\qquad M_j^-=h^{j-2}M_{4-j}^+ .
\qquad\text{(B.7)}
```

The last equation of (B.6) is therefore unchanged, and $`j_\nu,\kappa_b`$ change sign. We take $`J^-_e=\dot\psi_e^+-E_e(h_e M_0^-+M_2^-)_e/(2x_e)`$ and integrate the three radial equations inwards from $`x_e`$. The two error quantities of (B.2) then vanish on the initial surface. From here on we only need $`x\ge x_c^-`$, and the velocity relative to this inner boundary is $`-p^2/(2E)\le0`$. The radial energy spectrum on the initial surface may be replaced by any other smooth compactly supported square with the same third moment. By (B.1) this remains true under transport.

In the matter region $`x`$ is bounded away from zero, $`E,h`$ are nondegenerate and $`p`$ is bounded. Short-time solutions are obtained there by alternating radial integration and transport along characteristics. The former is locally Lipschitz from densities in $`C^0`$ to $`C^1_x`$, and the inflow is transversal. After fixing the moving endpoints we keep a provisional $`C^1`$ bound and take the time of integration small, which gives a contraction in $`C^0`$. Higher orders follow by successive differentiation, since the spatial derivatives of the coefficients involve the density with one derivative less. As long as the compact region and the bounds on $`E,h,J`$ persist, $`\sup|F|`$ grows at most at a finite exponential rate, and consequently every fixed order remains bounded in finite time. At the flat start all compatibility conditions hold at the corner of the inflow boundary, and later stages use the smooth history already constructed.

## B.2. Linear control at a fixed profile

### Two decay rates

Let $`y=x-x_c,\ b=\dot x_c,\ \Lambda=x-H/2+b,\ a=1-H_x(c)/2`$. By (B.2), $`\dot\psi_c=E_cM_2(c)/(2x_c)+J_c`$, and therefore

```math
\dot y=-\Lambda-p^2/(2E),\quad
 A(c,0)=-a+\dot\psi_c-\dot{\log x_c},\qquad
 B(c,0)=4a-2-4\dot\psi_c+2\dot{\log x_c}.
\qquad\text{(B.8)}
```

In the frozen case $`a=\bar a=1-E_0`$. The other scalar rate is $`-c_e=-1+H_x(e)`$, and we claim that $`c_e\gt 0`$ in the frozen case. Consider first the one-point angular spectrum of Section A, and write $`W_0=-w|_\Sigma`$. By (A.8),

```math
c_e=2-W_0+W_0(W_0-1)/(2(3+W_0))
              =(12-3W_0-W_0^2)/(2(3+W_0)).
```

In the diagonal coordinates of (A.1) we move towards the cone and write $`W_0(z)=-w(z)`$. When $`\rho=0`$, elimination of $`C`$ gives $`\rho'=c_e(W_0(z))`$, which is strictly decreasing in $`W_0`$. Suppose this were negative on the initial surface. Then $`\rho\lt 0`$ and $`W_0'=2W_0(E_{\rm flux}-\rho)\gt 0`$, where $`E_{\rm flux}=O-I\ge0`$, and $`\rho`$ could never return to $`0`$. This contradicts the convergence to the cone. Suppose it were zero. Then on the initial surface $`W_0'=0,\ W_0''=2W_0 E_{\rm flux}'\gt 0`$, and $`\rho'=c_e(W_0)+O(\rho^2+\rho E_{\rm flux})`$ gives $`\rho''=0,\ \rho'''=c_e'(W_0)W_0''\lt 0`$, the same contradiction. At the vacuum end positivity is immediate. The property is preserved if the angular width is taken small on each compact stage. We also obtain a uniform positive lower bound for $`h_\Sigma`$.

### Two spaces for the transport equation

Fix a nontrivial profile. In this subsection we omit the bars that indicate frozen quantities. The support $`\mathcal S`$ in phase space consists of the tubes swept out along $`(W,pA)`$ by the two angular intervals on the initial surface, together with the node $`(x_c,0)`$. By (A.1)–(A.2),

```math
\frac{dx}{d\tau}=x(\rho-1)\frac{\zeta_k}{\zeta_k\mp1}.
```

The crossing branch passes through the cone with negative velocity, turns once inside at a simple turning point, and then approaches the cone. The outer adhering branch stays outside and tends to the cone. Let $`d=(y^2+p^2)^{1/2}`$. In a small half-disc $`d\le d_0,\ p\ge0`$, (B.8) and Section A.5 give

```math
v=(\dot y,\dot p)=-a(y,p)+O(d^{1+\gamma}),\quad
 \nabla v=-aI+O(d^\gamma),\qquad B=4a-2+O(d^\gamma)
\qquad\text{(B.9)}
```

for some $`\gamma\gt 0`$. We enlarge the two angular intervals of the inflow slightly, take the tubes they sweep out until they enter the half-disc, and add the whole half-disc. The resulting set is denoted by $`\mathcal D`$. Since the inflow is transversal and the turning point is simple, (B.9) shows that the flight time before entering the half-disc is uniformly bounded, and that $`x\ge x_m\gt 0,\ p\le p_M`$. Outside the half-disc we modify $`d`$ smoothly so that it is comparable to one.

Let $`\sigma=1/4`$. We use $`X_1=L^1(\mathcal D,p\,dp\,dx)`$ and the space $`X_-`$ defined as the closure of the continuous functions with compact support in the interior under the norm $`\|g\|_-=\sup d^{2+\sigma}|g|`$. Thus the weighted values vanish on the original inflow boundary, on the artificial inflow boundary, on the lateral boundary and at the node. The interfaces between the tubes and the half-disc count as interior. The space in which a nonzero trace on the original inflow boundary is allowed is denoted by $`\widehat X_-`$. Direct integration gives

```math
\|g\|_1\lesssim\|g\|_-,\quad
 \int p |g|\,dp\lesssim |y|^{-\sigma}\|g\|_-,\quad
 \int p^3|g|\,dp\lesssim\|g\|_- .
\qquad\text{(B.10)}
```

Let $`U(t)`$ be the free transport with homogeneous inflow and multiplier $`\bar B`$. In this subsection $`t`$ denotes a difference of $`\tau`$. The Jacobian of $`p\,dp\,dx`$ has logarithmic rate $`-3a+O(d^\gamma)`$. Together with (B.9) this gives

```math
\|U(t)\|_{X_1}\lesssim e^{-(2-a)t},\qquad
         \|U(t)\|_{X_-}\lesssim e^{-[2-(2-\sigma)a]t}.
\qquad\text{(B.11)}
```

The terms $`O(d^\gamma)`$ in the half-disc are integrable along the flow. Strong continuity follows by density. The second rate is still positive for $`a=1`$.

### Compact perturbations in two coordinate systems

We linearise at fixed $`x,p`$ and write $`f=\delta F,\ \xi_e=\delta x_e`$. The variations of the three radial integrals start from the flat core on the front side. Then

```math
\begin{split}
 (\partial_t+\bar W\partial_x+p\bar A\partial_p-\bar B)f
      &=K_1 f=-\delta W[f]\bar F_x-p\,\delta A[f]\bar F_p+\delta B[f]\bar F,\\ 
 \dot\xi_e&=-c_e\xi_e+\delta H[f](\bar x_e),\\ 
 f|_e&=-\xi_e\bar F_x|_e+\beta\bar F_e .
 \end{split}
\qquad\text{(B.12)}
```

The operator $`K_1`$ is compact on $`X_1`$. Its output is supported in $`\mathcal S`$ and at $`x`$ involves only $`x'\le x`$. To see this, let $`\alpha=2/a-2\gt 0`$. On the adhering branch $`|\bar F|+d|\nabla\bar F|\lesssim d^{\alpha-2}`$, so that $`\bar F,\bar F_x,p\bar F_p\in X_1`$. On the crossing branch, (B.3) and the positive lower bound for $`|\bar W|`$ at the crossing of the cone give first-order bounds. By the fundamental solution of the first-order radial ODE, the column of the kernel at each input point is a finite sum of terms $`\mathbf1_{x'\le x}C(x,p;x',p')`$ multiplied by the integrable functions above, with bounded continuous coefficients. Hence the columns depend continuously on the input point in $`X_1`$, and their set is relatively compact. Its closed absolutely convex hull is compact.

Let $`T_1(t)`$ be the semigroup with this feedback and with $`\beta=0`$. By transversality and the Jacobian of the characteristics, the map from inflow in $`L^1(dt\,p\,dp)`$ to $`X_1`$ is bounded in finite time. The boundary term takes its values through $`\xi_e`$, and the scalar histories of the unit ball of initial data are uniformly Lipschitz. The integrands of the volume terms lie in a common compact set, because $`K_1`$ is compact and the free flow is strongly continuous. Integrating along characteristics and continuing over finite times, we conclude that

```math
T_1(t)-\big(U(t)\oplus e^{-c_e t}\big)
                           \quad\text{is compact}.
\qquad\text{(B.13)}
```

We also use a comoving coordinate $`x=X(s;x_c,x_e)`$ in which $`s=-1,0,1`$ correspond to $`0,x_c,x_e`$. Here $`X_s\gt 0`$, the map is a pure translation near the three points, and it is fixed near the axis. Such a map is obtained by matching the lengths of the two intervals with a smooth positive derivative. At the frozen point we label $`s`$ by the value of $`x`$. Write $`F_{\rm mov}=F\circ X,\ W_{\rm mov}=(W\circ X-X_t)/X_s`$. The radial integrals are pulled back in the same way, and their right sides are multiplied by $`X_s`$. The comoving state is $`Z=(g,\xi,\xi_e)=(\delta F_{\rm mov},\delta x_c,\delta x_e)`$, with $`g|_e=\beta\bar F_e`$. In the half-disc the weight is computed with $`s=y`$. Let $`\delta=\|g\|_-+|\xi|+|\xi_e|`$ be a small deviation from the frozen values, and let $`\Delta`$ denote finite differences. Then

```math
\begin{split}
  \|\Delta(E,h,J,H)\|_\infty+\|\partial_s\Delta H\|_\infty&\lesssim\delta,\\ 
  |\Delta W_{\rm mov}|&\lesssim\delta (|y|+p^2)\quad(d\le d_0),\\ 
  |\Delta A|+|\Delta B|&\lesssim\delta .
 \end{split}
\qquad\text{(B.14)}
```

Outside the half-disc $`|\Delta W_{\rm mov}|\lesssim\delta`$. After subtraction of the linearisation, $`\delta`$ may be replaced by $`\delta^2`$ on each right side. Indeed, by (B.10) the radial integrals involve only $`L_0`$ in $`L^1_x`$ and the bounded quantity $`L_2`$, and it suffices to vary the integral formulas twice. Since $`H_x`$ does not contain $`M_0`$ and $`W_{\rm mov}(0,0)=0`$, integration in $`y`$ gives the second line.

The weighted value of the comoving volume feedback is $`O(d^{\alpha+\sigma})`$ at the node. Away from the node it is equicontinuous, because the radial integrals give a $`C^{0,1-\sigma}`$ bound. Hence the feedback is compact into $`\widehat X_-\oplus\mathbb R^2`$. If the volume source has a nonzero trace on the inflow boundary, we integrate along characteristics up to the smaller of $`t`$ and the time needed to return to the inflow boundary. The length of integration tends to zero at the inflow boundary. Equicontinuity away from the node follows from the characteristics and from the spatial equicontinuity of the source. The support keeps a positive distance from the artificial lateral boundary, and distances to the node are comparable over finite times. This yields a strongly continuous homogeneous comoving semigroup $`T_-(t)`$, and

```math
T_-(t)-\big(U(t)\oplus e^{-at}\oplus e^{-c_e t}\big)
                          \quad\text{is compact}.
\qquad\text{(B.15)}
```

In finite time the response to volume sources and to smooth inflow is controlled by their norm in $`\widehat X_-`$ and by the supremum on the boundary.

Let $`\eta_c,\eta_e`$ be the derivatives of $`X`$ with respect to its two parameters. The map

```math
\mathcal I(g,\xi,\xi_e)
              =(g-(\eta_c\xi+\eta_e\xi_e)\bar F_x,\ \xi_e)
```

from the comoving space to the fixed space is bounded with dense range, and $`\mathcal I T_-(t)=T_1(t)\mathcal I`$. The same holds for inhomogeneous pulses. This is checked by the chain rule, or by one integration by parts of $`\bar F_x`$ in the radial integrals. No additional distribution appears at the node, because $`\bar F_x\in X_1`$. On the kernel of $`\mathcal I`$ the variation at fixed coordinates vanishes, and only the displacement of the cone remains, which decays at the rate $`-a`$.

Take $`0\lt 2\vartheta\lt \min(\sigma,a,c_e)`$. The differences in (B.13) and (B.15) are compact at every positive integer time. With (B.11) this shows that the essential spectral radius of each of the two time-one operators is smaller than $`e^{-2\vartheta}`$. Decreasing $`\vartheta`$ slightly, we may assume that $`|z|=e^{-\vartheta}`$ does not meet the spectrum. Let $`P_1,P_-`$ be the finite-rank Riesz projections onto the part outside this circle. By integrating the resolvent we see that the complementary spaces decay like $`Ce^{-\vartheta t}`$, and on the finite-dimensional ranges the semigroups extend to groups of matrix exponentials. By the intertwining relation, the density of the range and the faster decay on the kernel,

```math
\mathcal I P_-=P_1\mathcal I,\qquad
   \mathcal I:\mathop{\mathrm{Ran}}\nolimits P_-\longrightarrow\mathop{\mathrm{Ran}}\nolimits P_1
                          \quad\text{is an isomorphism}.
\qquad\text{(B.16)}
```

### Control of all slow modes

Let $`\mathcal L`$ be a finite-dimensional space invariant under $`T_1(t)^*`$, on which $`T_1(t)^*`$ restricts to a group whose characteristic exponents have real part at least $`-2\vartheta`$. Suppose that every functional in $`\mathcal L`$ annihilates all final states obtained from zero initial data and arbitrary smooth compactly supported $`\beta\bar F_e`$. We prove that $`\mathcal L=0`$.

The state that starts from $`(0,1)`$ is $`e^{-c_et}(0,1)`$ plus the solution with zero initial data and the additional inflow $`-e^{-c_et}\bar F_x|_e`$. This inflow can be approximated in $`L^1(dt\,p\,dp)`$ over finite times by $`\beta\bar F_e`$. Indeed, $`\bar F_e`$ is positive in the interior of its support and $`\bar F_x|_e`$ is supported in the same closed set, so we first cut off near the edge and then take the quotient. Since $`-c_e\lt -2\vartheta`$, it follows that $`\mathcal L`$ annihilates $`(0,1)`$.

Let $`K\phi=(K_1\phi,\delta H[\phi](\bar x_e))`$ and $`G_s=(T_1(s)^*|_{\mathcal L})^{-1}G`$. Then $`\|G_s\|\lesssim_\eta e^{(2\vartheta+\eta)s}\|G\|`$. Let $`\phi`$ be a test state supported in $`\mathcal S`$ whose past flight time to the inflow boundary is at most $`T`$. Following the free flow backwards we find an inflow whose free final state is $`\phi`$. In the coordinates given by the inflow label and the flight time we first take compact support in the interior and then approximate in $`L^1`$. Let $`\phi_{-s}`$ be the free state at time $`s`$ before the end, set to zero beyond the inflow point of each trajectory. The difference between the actual and the free solution has homogeneous boundary feedback and volume source $`K\phi_{-s}`$, and therefore

```math
G(\phi,0)=-\int_0^T\langle T_1(s)^*G,K\phi_{-s}\rangle ds.
\qquad\text{(B.17)}
```

On the other hand, for an arbitrary initial state $`\phi`$ we form the same difference with the free transport with homogeneous inflow and pair it with $`G_T`$. This gives

```math
G(\phi,0)=\langle G_T,(U(T)\phi,0)\rangle+
                         \int_0^T\langle G_s,K U(s)\phi\rangle ds.
\qquad\text{(B.18)}
```

We now proceed inwards from $`x_e`$ in thin layers. Suppose that all elements of $`\mathcal L`$ vanish on $`\mathcal S\cap\{x\ge x_1\}`$. Let $`\mathfrak g`$ be the supremum of the norms of the restrictions of the unit ball to the part of $`\mathcal S`$ in the adjacent thin layer $`x_1-\delta\le x\lt x_1`$. If $`x_1\gt \bar x_c`$, the backward trajectories spend only a time $`O_{x_1}(\delta)`$ in the layer. Once they have entered the region where the functionals vanish, the output of $`K_1`$ lies there as well. Hence (B.17) gives $`\mathfrak g\le C_{x_1}\delta\mathfrak g`$. On intervals at positive distance from the cone the step can be chosen uniformly, and this covers the whole exterior.

In a thin layer just inside the cone we still use (B.17) for the crossing branch. The adhering branch stays in the layer in the forward direction and tends to the cone. Here we use (B.18) and let $`T\to\infty`$. The first term disappears by (B.11). Since $`K_1`$ is compact, $`\|\mathbf1_{\rm layer}K_1\|_{1\to1}=o(1)`$. Hence the integral is at most

```math
o(1)\mathfrak g\,C_\eta\int_0^\infty e^{(2\vartheta+\eta-2+a)s}ds .
```

For small $`\eta`$ this can be absorbed. Continuing inwards, we use (B.17) before the turning point and (B.18) after it. Both directions lead towards larger $`x`$, and the time spent in the layer is at most $`C\sqrt\delta`$, because the turning point is simple and by compactness. In (B.18) we take $`T=C\sqrt\delta`$, so that the final term falls into the region already treated. Hence $`\mathfrak g\lesssim\sqrt\delta\,\mathfrak g`$, and finitely many steps cover $`\mathcal S`$. Finally, the full output of $`K_1`$ lies in $`\mathcal S`$. Applying (B.18) to arbitrary $`\phi`$ and letting $`T\to\infty`$ we obtain $`G=0`$.

It follows that the projections of the final states produced by smooth pulses supported in $`0\lt t\lt 1`$ span $`\mathop{\mathrm{Ran}}\nolimits P_1`$. Otherwise a nonzero dual element annihilates all of them. A pulse of duration less than one can be translated within the unit interval, so the pairing vanishes for an interval of waiting times. Since matrix exponentials in finite dimensions are analytic, it vanishes for all waiting times. Decomposing a pulse of arbitrary length into short pulses, we see that the space spanned by the orbit of the dual element under the group contradicts the preceding paragraphs. By (B.16) we can fix finitely many pulses $`\beta_j`$ and bounded linear functionals $`l_j`$ such that, starting from a homogeneous comoving state $`Z`$, the choice $`\beta=\sum l_j(Z)\beta_j`$ removes the projection outside the circle at time one. Waiting until some $`T\gt 2`$ we have

```math
\|\beta\|_{C^k}\le C_k\|Z\|,\qquad
 \|Z(T)\|\le\tfrac18\|Z\|,\qquad
 \sup_{0\le t\le T}\|Z(t)\|\le C_T\|Z\| .
\qquad\text{(B.19)}
```

At intermediate times a nonzero trace on the original inflow boundary is allowed. This result is used at one profile only.

## B.3. Tracking the profile on the front side

For both solutions we use the comoving coordinate constructed by the same rule from their respective $`x_c,x_e`$. Let $`g=F_{\rm mov}-\bar F_\theta,\ \xi=x_c-\bar x_c,\ \xi_e=x_e-\bar x_e`$ and

```math
\delta=\|g\|_-+|\xi|+|\xi_e|,\quad D_1=\sup d^{3+\sigma}|\nabla_{s,p}g|,
                     \qquad \sup|\theta'|\le\epsilon .
```

Here $`\bar F_\theta`$ is the frozen value at the same parameters $`s,p`$. Below $`v=(W_{\rm mov},pA)`$. In the frozen case $`X_t=0`$, while the actual $`X_t`$ is determined by (B.4). By Section A.5, on every compact stage, including the vacuum end,

```math
\sup_{j\le2}d^{2+\sigma+j}|\nabla^j\bar F_\theta|
   +\sup_{j\le1}d^{2+\sigma+j}|\partial_\theta\nabla^j\bar F_\theta|\lesssim1 .
\qquad\text{(B.20)}
```

The logarithm produced by a parameter derivative on the adhering branch is absorbed by $`d^\sigma`$. On the crossing branch $`p`$ and $`\bar W`$ are bounded away from zero. There we first take pure $`p`$ derivatives in (A.8) and then use $`\bar W\bar F_x=\bar B\bar F-p\bar A\bar F_p`$. Since $`M_0`$ is bounded, the three radial integrals give the bounds for second spatial derivatives and for mixed derivatives of first order in the parameter and in space. At the vacuum end there is an additional factor of the matter amplitude as long as no parameter derivative is taken.

Assume for the moment that $`\delta`$ is small. In a neighbourhood of any given parameter let $`T_*`$ be the finite flight time through the slightly enlarged inflow tubes. The actual velocity differs from the current frozen velocity by $`O(\delta)`$, and during this time the profile changes by $`O(T_*\epsilon)`$. By the Lipschitz bound for the frozen velocity and Gronwall's inequality, the actual support stays in the enlarged tubes until it enters a smaller half-disc. In the half-disc we take the radius and the errors sufficiently small. Then (B.9) and (B.14) give

```math
\dot{\log d}\le-a_*/2,\qquad |\dot{\log d}|\lesssim1,\qquad
                B+(2+\sigma)\dot{\log d}\le-\sigma/2,
\qquad\text{(B.21)}
```

where $`a_*=\min\bar a\gt 0`$. Outside the half-disc only the history over the past time $`T_*`$ enters. When the radius is changed we wait at a common frozen profile until the particles that entered earlier have fallen into the new half-disc. At this point we do not yet need that the actual $`p`$ and $`|y|`$ are comparable.

By (B.10) and (B.14), for $`y\ne0`$,

```math
\begin{split}
 |\partial_y\Delta(E,h,J,A,B)|&\lesssim\delta(1+|y|^{-\sigma}),\\ 
 |\partial_y\Delta W_{\rm mov}|&\lesssim\delta(1+p^2 |y|^{-\sigma}),
                       \qquad |\partial_y\Delta H|\lesssim\delta .
 \end{split}
```

Along the actual characteristics in the half-disc,

```math
\int d(1+|y|^{-\sigma})\,d\tau
                                      \lesssim d_0^{1-2\sigma}.
\qquad\text{(B.22)}
```

Indeed, each dyadic shell $`d\asymp r`$ is occupied for a time $`O(1)`$. Where $`|y|\ge c r^2`$ the bound $`O(r^{1-2\sigma})`$ is immediate. In the remaining thin strip $`p\asymp r`$ and $`\dot y=-p^2/(2E)+O(|y|)\le-c' r^2`$, so the strip is crossed in one direction only, and taking $`y`$ as the variable of integration gives the same bound. Outside the half-disc $`|\dot y|`$ is bounded away from zero on the crossing segment, and the other segments stay away from the cone.

Let $`D_v=\partial_\tau+v\cdot\nabla`$. Then

```math
D_vg=B g+\mathcal R,\qquad
 \mathcal R=-(v-\bar v)\cdot\nabla\bar F+(B-\bar B)\bar F-
                                            \theta'\partial_\theta\bar F .
```

Hence $`d^{2+\sigma}|\mathcal R|\lesssim\delta+\epsilon`$ and
$`d^{3+\sigma}|\nabla\mathcal R|\lesssim(\delta+\epsilon)(1+d|y|^{-\sigma})`$. Moreover,
$`\nabla v=-\bar a I+O(d^\gamma+\delta)+O(\delta d |y|^{-\sigma})`$ in the half-disc. We multiply
$`D_v\nabla g=(B I-(\nabla v)^T)\nabla g+g\nabla B+\nabla\mathcal R`$
by $`d^{3+\sigma}`$. The leading part of the velocity gradient cancels the one additional term $`\dot{\log d}`$. We integrate along trajectories using (B.21)–(B.22). Outside the half-disc only a finite time is involved, and the normal derivative at the boundary is recovered from the transport equation because the boundary is noncharacteristic. For some $`c\gt 0`$ this gives

```math
D_1(\tau)\lesssim e^{-c(\tau-\tau_0)}D_1(\tau_0)
       +\sup_{\tau_0\le u\le\tau}e^{-c(\tau-u)}
         [\delta(u)+|\theta'(u)|+\|\beta(u)\|_{C^1}] .
\qquad\text{(B.23)}
```

The $`C^1`$ norm includes derivatives in time and in direction. These weighted estimates are first carried out for $`d\gt 0`$ on the actual finite time interval, and then the supremum is taken.

At the vacuum end we take $`\beta=0`$. If the matter amplitude is at most $`w_0`$, then (B.20)–(B.21) give
$`\sup\|g\|_-\lesssim\|g(\tau_0)\|_-+\epsilon+w_0\sup\delta`$. In the position equations the rates $`-a,-c_e`$ at fixed coordinates are negative and bounded away from zero. In the comoving radial integrals, the additional errors caused by the positions alone contain a factor $`w_0`$. Hence

```math
\sup(|\xi|+|\xi_e|)\lesssim |\xi(\tau_0)|+|\xi_e(\tau_0)|+\epsilon+
                   \sup\|g\|_-+w_0\sup\delta+(\sup\delta)^2 .
```

For small $`w_0`$ the right side can be absorbed, and we then use (B.23). No uniform decay rate for a nonzero $`M_0`$ on the adhering branch is needed here.

On the stages with a positive amount of matter we take $`T`$ and the pulses from (B.19) for some profile $`\theta_0`$. At the start of each block let $`Z_j=Z(\tau_j)`$ and set $`\beta=\sum l_k(Z_j)\beta_k`$, which is supported in the interior of the first unit of time. We compare the actual state with the linear evolution at $`\theta_0`$. By (B.14) and (B.20) in the same coordinates, the volume sources and the boundary differences are at most

```math
C_{\theta_0}\big[\epsilon+\omega(\delta+D_1+\|Z_j\|)
                              +\delta^2+\delta D_1\big].
\qquad\text{(B.24)}
```

Here $`\omega\to0`$ as the neighbourhood shrinks. In the half-disc the two frozen velocities differ by $`O(\omega d)`$, and multiplication by $`\nabla g`$ gives $`\omega D_1`$. The change of the actual velocity gives $`\delta D_1`$ in the same way. The change of the linear feedback is controlled by the radial integrals and by continuity in the weighted first-order norm. The drift of the positions gives $`\epsilon`$. At the boundary we use the smoothness in (B.5). In this way we never have to compare translations along different flows in operator norm.

Let $`M=\delta(\tau_0)+D_1(\tau_0)`$, let $`\Delta=\sup\delta`$ be taken from the time of entry into this neighbourhood, and let $`\mathcal E=\epsilon+\omega(M+\epsilon+\Delta)+(M+\epsilon+\Delta)^2`$. By (B.23) and the finite-time source estimate that goes with (B.19),

```math
\|Z_{j+1}\|\le\tfrac18\|Z_j\|+C_T\mathcal E,\qquad
 \sup_{\tau_j\le\tau\le\tau_{j+1}}\delta(\tau)\le C_T(\|Z_j\|+\mathcal E).
```

The second bound also applies to an unfinished block. We first fix $`\theta_0`$, the pulses and $`T`$, and then shrink the parameter neighbourhood. Summation and absorption give

```math
\sup(\delta+D_1)\le C_{\theta_0}(M+\epsilon).
\qquad\text{(B.25)}
```

We take a finite cover by neighbourhoods which have already been shrunk in this way, and pass through them one after the other. The time spent in each can be arranged to be an integer multiple of its $`T`$. The constants in the estimate are changed only finitely many times. Every order of the pulses is controlled by the low-order error at the beginning of the block, so the positivity in (B.5) is preserved. If we stay at a common profile, we use the pulses of that profile, and $`\epsilon=\omega=0`$. We multiply the recursion above and (B.23) by $`e^{c'(\tau-\tau_0)}`$ with $`c'\lt c,\ e^{c'T}\lt 2`$, and in the quadratic terms we estimate one factor by the smallness already obtained. This gives

```math
\delta(\tau)+D_1(\tau)\lesssim
                              e^{-c'(\tau-\tau_0)} M .
\qquad\text{(B.26)}
```

## B.4. The outer cone region on the reflected side

On the rear side we use only the boundary values in (B.6)–(B.7). At $`x`$ the three radial integrals involve only $`x'\ge x`$. The relative velocity at $`y=0`$ is $`-p^2/(2E)\le0`$, so no data have to be prescribed inside the cone. Let $`\epsilon'`$ contain the front bound (B.25), the drift of the parameters, and, at the entry of the stage on the rear side, the weighted first-order difference and the deviation of the positions. The differences of the boundary values $`E_e,h_e,J_e^-,x_e,F_e^-`$ and the first-order difference of $`F_e^-`$ are all $`O(\epsilon')`$, because $`\dot\psi_e^+`$ is already given by (B.6).

Assume for the moment that the field differences, the aligned density difference and $`\xi=x_c-\bar x_c`$ are small. Take $`0\lt d_1\ll d_0`$ and $`|\xi|\ll d_1`$. In the outer part $`x\ge\bar x_c+d_1`$ we translate near the initial surface only by the known displacement of $`x_e`$, and near the inner end we use $`s=x-\bar x_c`$. This coordinate does not involve the unknown displacement of the cone. By (A.9) the radial velocities of all directions in the outer part are smaller than some negative constant. We therefore trace trajectories outwards in $`s`$ to the inflow boundary or to the initial time. Let $`m_o(s), f_o(s)`$ be the suprema over time of the field differences and of the density differences at the same $`s`$. Along characteristics and from the radial ODEs we obtain

```math
f_o(s)\le C_{d_1}\big(\epsilon'+\int_s^1 m_o\big),\qquad
 m_o(s)\le C_{d_1}\big(\epsilon'+\int_s^1(m_o+f_o)\big)
```

where the label of the outer end is normalised. Hence $`m_o+f_o\le C_{d_1}\epsilon'`$. This large constant multiplies only a quantity that is already known to be small.

On $`x_c\le x\le\bar x_c+d_1`$ we compare the fields at the same actual $`x`$, where the reference is replaced if necessary by the inward extension of the profile of Section A. Let $`m`$ be the supremum of the field differences. By the frozen rate $`-\bar a`$ in (B.4),

```math
\sup|\xi|\le C_*(m+\epsilon')
\qquad\text{(B.27)}
```

where $`C_*`$ does not depend on $`d_1`$. On $`0\le y\le d_0`$ we compare instead $`F(x_c+y,p)`$ and $`\bar F(\bar x_c+y,p)`$. Let $`D`$ be the weighted norm of the full difference and $`D_\perp`$ that of the crossing branch. After translation of the frozen fields, the comoving field difference is at most $`C_{d_1}\epsilon'+C(m+\sup|\xi|)`$.

In the basic half-disc we first choose $`p_0`$ small, and then $`d_0`$ small. In the strip the crossing branch has $`p\ge c\gt 0`$ and the adhering branch has $`p\le p_0`$. The reason is that the enlarged frozen inflow has a strict angular gap at $`y=d_0`$, the crossing takes only a time $`O(d_0)`$, and the adhering branch never leaves the small half-disc once it has entered it. Until the actual support enters the small half-disc we use the comparison over finite flight times from Section B.3. When the stage changes, a common dwell time is set aside for the old inflow. Hence

```math
D_\perp\le C_{d_0,d_1}\epsilon'+C_{d_0}(m+\sup|\xi|).
```

On the adhering branch $`\int_0^{p_0}p^3d^{-2-\sigma}dp\lesssim p_0^{2-\sigma}`$, and therefore
$`|\Delta L_2|\lesssim D_\perp+p_0^{2-\sigma}D`$. Since $`H_x=E(1-h-M_2)/x`$ and the radial velocities cancel at the cone point,

```math
|\Delta \dot y|\lesssim(y+p^2)
       (m+\sup|\xi|+C_{d_1}\epsilon'+D_\perp+p_0^{2-\sigma}D).
```

For the angular velocity and the multiplier the field differences suffice. We integrate the equation for the density difference using (B.21). The coefficient of $`p_0^{2-\sigma}D`$ depends only on the basic half-disc and not on $`d_0,d_1`$. For small $`p_0`$ this term can be absorbed, and the estimate for the crossing branch then gives

```math
D\le C_{d_0,d_1}\epsilon'+C_{d_0}(m+\sup|\xi|).
\qquad\text{(B.28)}
```

Finally we compare the radial integrals over the same interval of $`x`$. By (B.10) the aligned density difference contributes $`C d_1^{1-\sigma}D`$ over a length $`O(d_1)`$. Translating the frozen moments back to their original place costs only

```math
|\xi|\int_{|y|\le3d_1}|\partial_y\bar L_j|dy
                   \le\omega(d_1)|\xi|,\qquad \omega(d_1)\to0,\quad j=0,2 .
```

This holds uniformly at the weak-field end as well. Indeed, by (A.7)–(A.8) we have on the adhering branch $`\bar L_0=|y|^\alpha b_1(y)`$ with $`\alpha=2/\bar a-2`$ and $`|b_1|+|b_1'|\lesssim w_{\rm mass}`$, where $`w_{\rm mass}`$ is the matter amplitude. In fact, after the angular shape has been divided out, the factor in $`I_k/|w|^{2/\bar a}`$ is bounded and has bounded logarithmic derivative, and $`I_k'=O(|w|), I_k''=O(1)`$. Hence $`(\rho-1)/w,h,E,q_i/|w|,w/y`$ have bounded first derivatives. For a fixed angular window at the weak-field end these constants are uniform. The integral of the derivative is therefore $`O(w_{\rm mass}(d_1^\alpha+d_1))`$. This is small for small amplitudes, and on the remaining set we use the positive lower bound of $`\alpha`$. The moment $`\bar L_2`$ is better, and the crossing branch has a bounded first derivative. Consequently

```math
m\le C_{d_0,d_1}\epsilon'+C d_1^{1-\sigma}D+
                    \omega(d_1)\sup|\xi|+C d_1 m .
```

We first fix $`p_0,d_0`$ and then take $`d_1`$ small, so that the right side can be absorbed with the help of (B.27)–(B.28). Finally $`\epsilon'`$ is taken so small that $`|\xi|\ll d_1`$. The first-order difference is estimated by the argument that led to (B.23). On a common frozen stage we multiply by $`e^{c'(\tau-\tau_0)}`$. In the outer part the backward flight time is bounded, the decay on the adhering branch and the rate at the cone point lose at most a factor of two, and the radial integrations take place at a fixed time. We make the choices above with the halved rates and then decrease $`c'`$. This gives the same exponential recovery on the rear side.

## B.5. Higher-order control and recovery

### The support near the cone

By (B.10) and (B.23), $`|M_0|\lesssim |y|^{-\sigma}`$, $`|M_2|+|\partial_yM_2|\lesssim1`$ and $`|\partial_y(E,h,J)|\lesssim1+|y|^{-\sigma}`$. Let $`u=x_c E_c^{-1}p,\ G=E_c^4 x_c^{-2}F`$. The total derivatives along the cone in (B.8) then cancel exactly, and

```math
\begin{split}
   \dot y&=-ay+O(|y|^{2-\sigma})-K(y)u^2,\qquad K(y)=E_c^2/(2E x_c^2)\gt 0,\\ 
   \dot u&=u[-a+O(|y|^{1-\sigma}+u^2)],\\ 
   \dot G&=[4a-2+O(|y|^{1-\sigma}+u^2)]G .
 \end{split}
\qquad\text{(B.29)}
```

By Section A.5 and the comparison over finite flight times, at the entrance of the small half-disc $`u/|y|`$ is close to the value of $`\bar a/\sqrt k`$ at birth. We first take the radius small, then decrease the drift and the low-order differences, and keep a strict margin with respect to the enlarged label interval. Assume for the moment that $`u/|y|\le C_0`$. Then $`|(\log(u/|y|))^{\cdot}|\lesssim_{C_0}|y|^{1-\sigma}`$ and $`(\log|y|)^{\cdot}\le-a_*/2`$. We choose the radius so that the integral of the error on the right side is at most $`2^{-i-6}`$ on the $`i`$-th stage. This closes the assumption, and the factors from different stages can be multiplied. Before the stage changes, the particles that entered the half-disc earlier contract into the new half-disc during the common dwell time. For new particles the comparison over finite flight times is made in the frozen region common to the two stages. Since $`\bar a\le1`$ and $`k`$ is uniformly bounded away from zero, $`C_0`$ can be chosen uniformly. Hence

```math
u/|y|\asymp\bar a_{\rm birth},\qquad
                 p\le C_i|y|
\qquad\text{(B.30)}
```

holds on the actual adhering branch. We do not replace the rate at birth by the current rate, and no uniform positive lower bound for the angle is needed. Near the cone the support contains, besides the adhering branch, only the crossing branch, on which $`p\ge c_i\gt 0`$.

### Pure time derivatives of the fields

Below $`D=\partial_\tau|_{y,p}`$. By (B.2) and (B.3),

```math
\begin{split}
 D\psi &=\Lambda M_0/x+E M_2/(2x)+J,\\ 
 Dh &=(1+b/x)(1-h-M_2)-h\Lambda M_0/x-E M_4/(2x),\\ 
 DH &=E(1+b/x)(1-h)-E\Lambda M_2/x+HJ-E^2 M_4/(2x),\\ 
 DL_j&=\Lambda\partial_yL_j+(2E)^{-1}\partial_y L_{j+2}+R_j,\\ 
 R_j&=\left[(j-2)J+\frac{E}{2x}\{j-2+(2-2j)h\}\right]L_j
                                   +\frac{2-j}{2Ex} L_{j+2}.
 \end{split}
\qquad\text{(B.31)}
```

Write $`J_y=c_0L_0+c_2L_2`$ with $`c_0=-E^3/(2x^2),\ c_2=3E/(2x^2)`$, and $`Q_j=\Lambda L_j+(2E)^{-1}L_{j+2}`$. The starting point $`y_b`$ of the radial integration lies in the flat core on the front side and on the initial surface on the rear side. One integration by parts gives

```math
\begin{split}
 DJ(y)={}&\frac d{d\tau}J(\tau,y_b)-\dot y_b J_y(y_b)
                      +\left[\sum_{j=0,2}c_j Q_j\right]_{y_b}^y\\ 
 &+\int_{y_b}^y\sum_{j=0,2}\left[(Dc_j)L_j-(\partial_z c_j)Q_j+
        c_j\{R_j-\Lambda_z L_j-((2E)^{-1})_zL_{j+2}\}\right]dz.
\end{split}
\qquad\text{(B.32)}
```

Thus the endpoint terms contain $`L_0`$ only in the form $`\Lambda L_0`$, and the integrand contains at most one factor of the type $`L_0`$ that is not multiplied by $`\Lambda`$.

### Induction on the order

Let $`r_*=(y^2+u^2)^{1/2}`$. For every fixed $`n`$ and $`\ell+i+m\le n`$,

```math
\begin{array}{ll}
 |\partial_y^\ell D^i\partial_p^m F^{\rm lay}|
                  \lesssim_n r_*^{-2-\sigma-\ell-m},&
 |\partial_y^\ell D^i\partial_p^m F^{\rm tr}|
                  \lesssim_n 1+|y|^{1-\sigma-\ell},\\ 
 |\partial_y^\ell D^i(E,h,J)|\lesssim_n 1+|y|^{1-\sigma-\ell},&
 |\partial_y^\ell D^iH|\lesssim_n 1+|y|^{2-\sigma-\ell}.
 \end{array}
\qquad\text{(B.33)}
```

For $`\ell=1`$ the crossing branch is in fact bounded. The constants depend on the bounds of the corresponding order at the entry of the stage, and they do not grow with the length of the frozen dwell. The proof is by induction.

For orders below $`n`$, (B.30) directly gives $`|\partial_y^\ell D^i L_j^{\rm lay}|\lesssim_n |y|^{j-\sigma-\ell}`$ for the derivatives of the moments of the adhering branch. The moments of the crossing branch are of the same order as its density. We first treat the fields. If there is a radial derivative we begin with the radial equations. Since $`H_x`$ does not contain $`M_0`$, $`H`$ gains one order. For pure time derivatives we apply $`D`$ another $`n-1`$ times to (B.31)–(B.32). Since $`\partial_y D^i H`$ is already bounded for $`i\le n-1`$ and $`\Lambda(0)=0`$ holds identically, we have $`D^i\Lambda=O_n(|y|)`$, and $`D^i Q_j`$ is bounded. The terms under the integral are still at most $`O_n(1+|y|^{-\sigma})`$. The $`n`$-th order of the positions is obtained from the fields at one order less. We complete the front side first and then turn to the rear side. At order $`n`$ the quantity $`J_e^-`$ in (B.32) requires $`\psi_e^+`$ up to order $`n+1`$. By (B.6) this involves only $`J_e^+`$ and the inflow on the front side up to order $`n`$. There is therefore no circularity in the boundary values.

Away from the cone the flight time is finite, and we differentiate along characteristics, using $`\tau`$ as parameter also at the turning point. In the strip of the crossing branch $`v_y=-\Lambda-p^2/(2E)`$ is bounded away from zero. We take $`y`$ as evolution variable:

```math
\partial_y F+v_y^{-1}DF+(pA/v_y)\partial_p F=(B/v_y)F.
```

The pure time derivatives of the fields are known. We therefore first obtain bounds for $`n`$ derivatives in $`(\tau,p)`$, and then recover the radial derivatives one after the other. For $`\ell=1`$ the result is bounded. For $`\ell\ge2`$ the worst derivative of the fields is $`O_n(1+|y|^{2-\sigma-\ell})`$. If a finite flight extends across the entry of the stage, we use the bounds of the same order provided by the adjacent stage.

For the adhering branch we first differentiate the transport equation of $`G`$ in $`(y,u)`$. Let $`v_*=(\dot y,\dot u)`$ and $`B_*G=\dot G`$. By the bounds for the fields and (B.29)–(B.30), on the support

```math
\nabla v_*=-a I+O(r_*^{1-\sigma}),\qquad
 |\nabla^k v_*|\lesssim_n r_*^{1-k},\qquad
 |\nabla^k B_*|\lesssim_n r_*^{-k}\quad(1\le k\le n).
```

For $`r_*^{2+\sigma+n}\nabla^n G`$ the homogeneous growth rate of the highest derivatives is at most

```math
4a-2+na-(2+\sigma+n)a+C_n r_*^{1-\sigma}
                     =-2+(2-\sigma)a+C_n r_*^{1-\sigma}.
```

The first two terms add up to at most $`-\sigma/2`$. The last error is integrable along the flow, even if $`C_n`$ is large. The remaining commutator terms involve only the density at lower order and are bounded after multiplication by the weight. Once the purely spatial estimates are known, we increase the number of time derivatives at fixed total order by means of

```math
DF=BF+(\Lambda+p^2/(2E))\partial_yF-pA\partial_pF .
```

For the velocities on the right side, any number $`i'\lt n`$ of time derivatives is $`O_n(r_*)`$, and $`k`$ further spatial derivatives give at most $`O_n(r_*^{1-k})`$. So no additional power is lost when a time derivative is introduced. This completes the induction.

### Recovery of unweighted higher-order bounds

Suppose that $`(4+n)\sup a\lt 2`$ holds with a strict margin. Without weights, the homogeneous rate at order $`j\le n`$ is at most

```math
-2+(4+j)a+C_j r_*^{1-\sigma}.
```

The zeroth order first decays along (B.29), and outside the half-disc only a fixed time is spent. Once unweighted bounds for the density at lower orders are known, the radial equations and (B.31)–(B.32) give unweighted bounds of order $`j`$ for the fields. We then integrate the $`j`$-th derivatives along the flow and recover time derivatives as above. Let $`B_j`$ be the unweighted bound of order $`j`$, including lower orders. With constants and polynomials depending on the stage,

```math
B_j(\tau)\le C_j e^{-c_j(\tau-\tau_0)}B_j(\tau_0)
     +C_j\left[1+\sup_{\tau_0\le s\le\tau}e^{-c_j(\tau-s)}
                                P_j(B_{\lt j}(s))\right].
```

Here the polynomial is omitted at order zero. Inserting these bounds successively and decreasing the rates suitably we obtain

```math
B_n(\tau)\le C_n'+C_n'e^{-c_n'(\tau-\tau_0)}
                                P_n'(1+B_n(\tau_0)).
\qquad\text{(B.34)}
```

The coefficients at highest order use only the weighted bounds of low order and (B.29). The recovery constants therefore do not depend on the large constants present before recovery. If at the beginning of a new stage the support condition for the new half-disc has not yet been reached, we first include the transition that the finite flight from the previous stage requires.

On the $`i`$-th stage we take $`n=r_i+1`$. After recovery the unweighted first derivatives are bounded. Let $`\delta_1=\sup\delta`$. For $`d\ge\lambda`$ we have $`|g|\lesssim\lambda^{-2-\sigma}\delta_1`$. For $`d\le\lambda`$ we compare with the boundary value and add $`C\lambda`$. With $`\lambda=\delta_1^{1/(3+\sigma)}`$ this gives smallness in the unweighted $`C^0`$ norm, and interpolation with $`C^{r_i+1}`$ gives the prescribed accuracy in $`C^{r_i}`$. The frozen solutions satisfy the same higher-order bounds, and the logarithms from parameter derivatives are absorbed by the strict margin. Any prescribed finite number of derivatives of positive order of the pulses and of the parameters can be made at most one beforehand. The recovery constants in (B.34) therefore do not blow up when the drift speed is finally decreased. Even in the weak start-up stage the initial surface stays away from the cone, and there (B.33) gives unweighted higher-order bounds on the initial surface. Interpolating along $`\Sigma`$ and using (B.6), we can make $`\partial_z h_\Sigma^{-1/2},\kappa_b,j_\nu`$ and any prescribed finite number of their spatial derivatives arbitrarily small at the same time.

## B.6. A common clock, the sphere of directions, and the truncations

In the flat core inside, $`H=1`$. By narrowing the angular windows we can arrange $`5/2\le k\le7/2`$. Hence there is a common $`x_*\gt 0`$ such that $`0\le x\le2x_*`$ lies in the core, and $`H\le C(1+x)`$ can be maintained on all stages. For the one-point interior solutions, the upper bound for $`\rho`$ outside the core comes from the bounds $`m\le m_*`$ and $`3E_{\rm flux}^2\le4+2E_{\rm flux}+2m_*`$ of Section A.2 and from the choice of the larger root of the constraint. By Section A.4, narrowing the windows on each compact stage preserves this bound with the constant increased by one. On the outside we use $`|\rho|\lt 1`$, and then (A.2). For the actual solutions, the comparison over finite flight times and the low-order approximation preserve a smaller vacuum core and a larger $`C`$.

Take a positive smooth function $`b_1(x)`$ equal to $`(1-x)^{-1}`$ for $`x\le x_*`$ and to $`c(1+x)^{-2}`$ for $`x\ge2x_*`$, with a smooth convex interpolation in between and $`c\gt 0`$ sufficiently small. Put

```math
f(x)=\exp(-\int_0^x b_1(v)dv),\qquad u=\tau+\log f(x),\qquad R=x/f(x).
```

Then $`0\lt f_\infty\le f\le1,\ R_x\gt 0`$ and

```math
g^{-1}(du,du)=-e^{-2\tau}E^{-1}b_1[2-(H-2x)b_1]\lt 0 .
```

Near the axis $`u=\log(V-r)`$ and $`R\omega=r\omega/(V-r)`$. Let $`u_j(\tau)=\tau+\log f(x_j(\tau))`$ for $`j=e,c^+,c^-`$. By the position equations and the accuracy of the slow variation, $`|b_1(x_j)\dot x_j|`$ can be made arbitrarily small, so every $`u_j`$ is strictly increasing. We use

```math
t=u_e^{-1}(u),\qquad
 R_j(t)=x_j(\tau_j)/f(x_j(\tau_j)),\quad \tau_j=u_j^{-1}(u_e(t)).
```

The function $`u_e`$ is the same on the front and on the rear side, $`t|_\Sigma=\tau`$, and $`|t-\tau|\le|\log f_\infty|`$. Since the whole function $`u`$ is reparametrised by a function of one variable, smoothness at the axis is preserved. On the half-line of $`R`$ we match the axis, $`R_c(t)`$ and $`R_e(t)`$ to $`y=-1,0,1`$ by a smooth map with positive derivative, and keep $`R\omega`$ near the axis. On each stage the map and its inverse satisfy the corresponding bounds of finite order. In the frozen case $`-t=s_c+\log f(x_e)-\log f(x)`$, on the cone $`dt=d\tau`$, and the normal rate in (A.9) is unchanged. In the presence of drift, $`\dot x_c=H_c/2-x_c`$ ensures that the actual reference cone is still a null cone. On enlarged compact stages the maximal outward speed and its first-order variation are arbitrarily close to the frozen values. Near the cone the outgoing expansion of the reference is strictly positive, because $`dr/dV=H/2\gt 0`$.

We now check the directional variables. Away from the axis we take a local orthonormal frame on the sphere and let $`\mathbf q=p_A/(rP)\in\mathbb R^2,\ \mathbf p=E\mathbf q`$. This is a chart of the sphere of directions with the point $`P=0`$ removed, and $`p=|\mathbf p|`$. The support of the matter has positive distance from the omitted direction. Let $`P_S`$ be the length of the spatial covector in the new coordinates and $`\varpi`$ its direction. Then $`P_S=e^t B_1(t,y,\mathbf p)P`$ with $`B_1`$ smooth and positive, and the change of directions is a diffeomorphism onto its image, because on a spacelike slice the normal component of the null lift is a simple root. The density we use is

```math
F_S=e^{-2t}\int P_S^3 f_{\rm part}\,dP_S
                  =(e^t/r)^2 B_1^4 E^4 F(\tau,x,|\mathbf p|).
\qquad\text{(B.35)}
```

This is a radial integral in a fixed direction. The finite truncations start from a flat state, and in (B.3) $`p`$ solves a multiplicative equation. On every finite time interval the density therefore vanishes in a neighbourhood of $`p=0`$, which may shrink with the truncation. The frozen solutions have zero trace there to the orders in use. For a scalar difference $`Q`$ and $`m=|\alpha|\ge1`$, integration of the lower derivatives from zero gives

```math
|\partial_{\mathbf p}^\alpha D^\ell Q(|\mathbf p|)|
 \le C_m\sum_{j=1}^m p^{j-m}|\partial_p^jD^\ell Q|
 \le C_m'\sup_{0\le v\le p}|\partial_p^mD^\ell Q(v)|.
```

Here $`D^\ell`$ is any mixed derivative in $`\tau,x`$. Hence unweighted estimates on the full sphere of directions lose no derivatives. The position equations give one order more than the values of the fields. The inverse map and (B.35) involve at most first derivatives of the chart, so the accuracy $`C^{r_i}`$ is preserved.

Finally we describe the order in which the stages are chosen. We number them from the shallow end to the deep end, while every actual solution evolves from the deep end to the shallow end. We first prescribe the orders, the accuracy and the upper bounds for $`\bar a`$ on each compact stage and on the adjacent enlarged stages, and choose the endpoints and the angular windows by Section A.6. We then choose the finitely many controls, the comoving charts, the half-discs and the local constants of each stage, and after that sufficiently slow transitions and common frozen regions. Each possible truncation is started separately, and moves from a flat stage along a finite curve to the corresponding deep endpoint. By Sections B.3–B.4 the low-order error is first made small, and at this endpoint (B.26) and (B.34) remove the large constants of the finite start-up. When the same endpoint is entered from greater depth, the same recovery estimates apply, and the transition involves only constants already fixed for the two neighbouring stages. After that the dwell length may be increased arbitrarily, by integer multiples of the length of the control blocks. If enough homothetic boxes are kept, the number of copies needed in Section G.2 is available. The transitions of the support in Section B.3 and in (B.30) are included in this scheme. The finite times of start-up and recovery are prescribed before the high-frequency thresholds of the stages are chosen.

Fix a compact set at the shallow end and an arbitrary order $`m`$. From the common frozen stage of some deeper index with $`r_i\ge m+1`$ on, all deeper truncations satisfy uniform unweighted bounds of order $`m`$. Only a finite time prescribed in advance remains until the given compact set is reached. There we extend the bounds order by order as in Section B.1, and a negative rate at this order is no longer needed. Hence we have bounds of all orders on every compact set of positive scales. This argument applies to the full balls on the front side and to the closed exterior of the cone on the rear side. Proposition B is proved. $`\square`$

## B.7. A reference on the full balls of the rear cylinder

From now on $`y`$ is the fixed radial label after the matching in Section B.6, and Cartesian coordinates are used at the centre. Write $`g_*=e^{2t}b_*`$ and $`\mathfrak t_g S=S-\tfrac12g\mathop{\mathrm{tr}}\nolimits_g S`$. On the rear side, outside the actual cone, Proposition B provides smooth $`b_*,F_*`$. Inside we extend only the reference metric, and transport the density on the full balls. We use the form

```math
b_*=-\alpha^2dt^2+\lambda_r^2(dy+Vdt)^2+\mathcal R^2d\omega^2 .
```

Near the cone we choose a family $`c`$ of smooth comparison functions for $`(\log\alpha,\log\lambda_r,V,\log\mathcal R)`$ which is sufficiently close, in the norms of the prescribed finite order, to the globally defined frozen family. In the cone strip over a fixed compact stage it is obtained by smooth approximation and a partition of unity. Away from the cone we keep the original smooth values, including the flat core. Let $`\mathcal E`$ be a Seeley extension with a fixed cutoff inside the strip. Inside the cone we take

```math
c+\mathcal E(c_{\rm out}-c|_{\rm out}) .
```

The extension is bounded at each fixed order, with $`t`$ as a parameter. In this way the full jet of the actual exterior solution is matched, and the use of logarithmic variables keeps the slices spacelike. In the start-up stage we choose a smooth comparison, and at the flat start we take the flat values. On a common compact stage the comparison functions are kept fixed. The approximation has to be made first: a frozen solution of only finite regularity cannot be glued directly into a smooth truncation.

Along the photon flow of $`b_*`$ let $`\varpi`$ be the direction and $`P_S`$ the length of the spatial covector, let $`X`$ be the velocity in the base and in the directions, and let $`\kappa=d\log P_S/dt`$. By (B.35), with the original inflow and with zero density in the initial flat state, we solve

```math
(\partial_t+X)F_*=(4\kappa-2)F_* .
\qquad\text{(B.36)}
```

At $`y=0`$ the maximal outward speed vanishes, so no photon passes from the inside to the outside, and on the outside we recover the original solution.

We now describe the flow in all directions. These properties are also used later in the wave estimates. In the frozen case all null velocities in the outer strip point inwards, with a strict margin at positive distance from the cone. Inside the cone, $`p_z^2=J^2-L^2w`$ and $`w'\lt 0`$ show that there is at most one turning point, which is simple. Radial lines pass through the flat centre. In the coordinates of (A.9) let $`Y`$ temporarily denote the distance to the cone, and put $`Z=p_A/p_Y`$. Then

```math
\begin{gathered}
 p_{s_c}=-G p_Y+\frac{|p_A|^2}{4x^2p_Y},\qquad
 (Y,Z)'=-a(Y,Z)+O((|Y|+|Z|)^2),\\ 
 \omega'=O(Z),\qquad (\log|p_Y|)'=a+O(|Y|+|Z|).
 \end{gathered}
```

Here the prime denotes the derivative with respect to $`-s_c`$. Passing to $`t`$ and $`P_S`$ changes neither the normal rates at the radial set $`\Lambda_{\rm rad}=\{Y=0,Z=0,\dot Y=0\}`$ nor the value $`\kappa=a`$ on it. Near this set there are arbitrarily small positively invariant tubes, and every direction eventually enters any given one of them. For a photon that stays outside and never crosses the cone, the radial position must tend to the cone. Since the maximal outward speed is attained only in the direction of the generators, passing to a limiting trajectory shows that the direction also tends to that of the generators. For a photon that enters the interior, the static first integral shows that the outgoing branch tends to the cone. Photons on the cone that do not cross it are exactly the generators. By compactness the entry time into the tube is uniformly bounded on each compact family. For a sufficiently small $`C^2`$ perturbation that moves slowly, the same conclusion follows from a comparison on the last interval of fixed length of each trajectory. Since the inflow has a positive angular distance from the radial direction and angular momentum is conserved, the matter keeps a positive distance from the centre during a finite flight time, and older particles are already in the cone strip. For the start-up only a positive distance over its finite duration is needed. We can set aside a time during which the early trajectories passing near the inner core are cleared, and then choose the core of the new stage.

At the radial set $`\nabla X`$ equals $`-aI`$ in the three contracting directions and zero in the two neutral directions. The only additional terms are triangular and map contracting to neutral directions. They can be made arbitrarily small by a fixed equivalent inner product. If we apply $`j`$ derivatives in space and direction to (B.36), the logarithmic growth rate of the highest derivatives in the small tube is at most

```math
-2+(4+j)\sup\bar a+\epsilon .
```

Take $`l\le r_i-2`$ such that this is strictly negative for $`j\le l`$. Outside the tube we pay only a constant for a fixed time. We convolve order by order, and at the inflow boundary normal derivatives are expressed by the transport equation. Subtracting the frozen equation at the current parameter we obtain, for some $`\lambda_i\gt 0`$,

```math
\|F_*(t)-\bar F_{\theta(t)}\|_{C^l_{x,\varpi}}
 \le C_i e^{-\lambda_i(t-t_0)}
   \|F_*(t_0)-\bar F_{\theta(t_0)}\|_{C^l_{x,\varpi}}+C_i\epsilon .
```

Here $`\epsilon`$ contains the deviation of the metric in $`C^{l+2}`$, the difference of the inflow and finitely many derivatives of the parameters, and it can be made arbitrarily small. Time derivatives follow from (B.36). Using the recovery on common constant stages, and starting from a deep stage as in Section B.6, we obtain bounds of all orders for the whole auxiliary reference of the rear cylinder at positive scales, uniformly in the truncation.

Finally we define the covariant source and its divergence by

```math
D_0=\mathop{\mathrm{Ric}}\nolimits(g_*)-8\pi\mathfrak t_{g_*}T(g_*,F_*),\qquad
 L_*D=e^{2t}\nabla_{g_*}^\mu(\mathfrak t_{g_*}D)_{\mu\nu}.
```

By the Bianchi identity and (B.36), $`L_*D_0=0`$. On the outside and in the fixed inner core $`D_0=0`$. In the strong-field stages, if $`r_i\ge J_i+66`$, we can make $`\|D_0\|_{C^{J_i+62}}\le\epsilon_i`$ arbitrarily small. In the start-up only finite constants are required. Let $`N(t)`$ be given such that the derivatives of $`\log N`$ of every fixed order are bounded. Put $`\rho=N^{-1/4}`$, let $`\chi=0`$ on $`(-\infty,1]`$ and $`\chi=1`$ on $`[2,\infty)`$, and take

```math
D_*=\chi(-y/\rho)D_0,\qquad
 \|D_*-D_0\|_{C^{J_i+1}}+\|L_*D_*\|_{C^{J_i}}
                      \lesssim_i \rho^{61}\lesssim_i N^{-15}.
\qquad\text{(B.37)}
```

This follows from Taylor's formula and the vanishing of the full jet at $`y=0`$. In the region where $`D_0`$ is not cut off, only a fixed smallness of $`D_0`$ is needed. For the actual auxiliary metric, the divergence and the support of the source still have to be controlled separately with respect to that metric.

## B.8. Properties of the reference used in Section G

All statements below concern the reference metric. The direction of evolution is that of increasing $`V`$. It is the physical past in the front cylinder and the physical future in the rear cylinder. The errors of the actual vacuum solution with respect to the reference are estimated in later sections.

**(G1).** By (B.6), $`dr_e/d\tau=(H_e/x_e)r_e`$, and in the frozen case $`H_e=x_e`$. Hence $`r_e`$ is strictly increasing, and $`r_e\to0`$ towards the deep end. The values $`x_e,\psi_e,h_e`$ are the same on both sides, and (B.7) reverses the sign of $`\kappa_b`$. With respect to the two directions of evolution the data are therefore $`(q_\Sigma,k_\Sigma)`$ and $`(q_\Sigma,-k_\Sigma)`$.

**The broken line in (G2).** Along a radial path with fixed angular label,

```math
m(\dot\gamma,\dot\gamma)=-2E\Big(\frac H2-\frac{dr}{dV}\Big)\Big(\frac{dV}{d\lambda}\Big)^2 ,
```

so the path is timelike if $`dr/dV\lt H/2`$. The segment starting at a wall point has slope $`-x_e(V_e)\lt 0`$, while $`H\gt 0`$ has a positive lower bound on compact stages. Indeed, inside the cone $`H=x(1+\rho)`$, or $`H=1`$ in the flat core, and outside the cone $`\rho\gt -1`$. The timelike margin is therefore uniformly positive. The segment uses only $`V_e\le V\le2V_e`$, and it stays in the cylinder because $`r_e(V)`$ is increasing.

**The detection boxes in (G2).** Take a frozen stage. By Section A.5, $`x_0=x(w=2)\in(0,x_c)`$, and $`\min_{[0,x_0]}(H/2-x)=\min_{[0,x_0]}x(\rho-1)/2`$ is positive, where the value on the axis is understood as a limit. The unit tangent $`e`$ along $`x=x_0`$ is timelike. The stress–energy tensor is trace-free, so the scalar curvature vanishes, and

```math
r^2\mathop{\mathrm{Ric}}\nolimits_m(e,e)=8\pi r^2T_{ee}=\frac2w\int\zeta_k^{-1}dC\Big|_{w=2}\gt 0 .
```

Since the frozen dwell can be arbitrarily long, it accommodates any finite number of homothetic copies required in Section G.2.

**The speed near the cone in (G3).** In the rear cylinder the reference cone $`y=0`$ is an actual null cone, so $`u_*(t,0)=0`$. The normal rate does not depend on the choice of coordinate labels, and in the frozen case $`u_{*,y}(t,0)=-a`$. Outside and near the cone $`u_*=x(\rho-1)/2\cdot y_x(1+o(1))\lt 0`$. Away from the cone $`u_*`$ is strictly negative because $`|\rho|\lt 1`$ by Section A. On each stage we take the errors of the slow variation smaller than $`a/8`$ and smaller than half of the margin away from the cone. Let $`a_i\gt 0`$ be the infimum of $`a`$ on the $`i`$-th stage. On this stage take $`\lambda=\lambda_i\le a_i/4`$, small enough that it also does not exceed half of the infimum of $`-u_*/y`$ away from the cone, and decrease it smoothly to the smaller of the two adjacent values at each junction. Then $`u_*(t,-d)\ge2\lambda d`$ for small $`d`$, and $`u_*\le-2\lambda y`$ outside the cone. Although $`\lambda_i\to0`$, the frozen dwell length of each stage can be chosen at least $`1/\lambda_i`$, and therefore $`\int_{-\infty}^t\lambda=\infty`$. This choice is made before the frequency thresholds of the stages.

**The outgoing expansion in (G4).** In the rear cylinder the future outgoing radial null direction is $`\partial_V+\tfrac12H\partial_r`$. The expansion of the coordinate spheres along it is $`H/r`$, which has a strict positive lower bound in the cone strip on compact stages. The normalisation in Section G.3 multiplies it only by a factor bounded above and below by positive constants.

**Smoothness near the cone.** At $`y=0`$ the angular density of a frozen profile has only $`j\lt 2/a-4`$ derivatives. Every finite truncation, however, starts from a flat solution, and no particle reaches $`(y,p)=(0,0)`$ in finite time, so the truncated solution is $`C^\infty`$ across $`y=0`$. That smoothness persists when the truncation is removed is due to Section B.5: at the deep end $`a_i\to0`$, and for every fixed $`n`$ the rate $`-2+(4+n)a_i`$ in (B.34) is eventually negative.
