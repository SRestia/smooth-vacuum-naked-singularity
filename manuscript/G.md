# G. From the punctured interior region to future null infinity

In this section we prove that if two cylinders satisfy (G1)–(G4), then there exist smooth strongly asymptotically flat vacuum initial data as required in the Main Theorem, with incomplete future null infinity. The argument uses no other section of the paper; conditions (G1)–(G4) are verified in Section F16. The external results used are the expansion of Gibbons–Solodukhin for small causal diamonds, Theorem 1.1 of Bernal–Sánchez, Theorem 2 of ZHV, Theorem 2 of HVZ, and Theorem 5.3 of CCT; the references are given where they are used.

The section gives a sufficient condition in terms of an interior region. The hypotheses include a complete piece of evolution; a sequence of high-frequency initial data alone is not enough. The signature of spacetime is $`(-+++)`$, null and timelike directions are called causal, and all time directions refer to the physical metric. The curvature convention is $`[\nabla_a,\nabla_b]V^c=R^c{}_{dab}V^d`$.

## G.1. The geometric statement to be proved

Following Shlapentokh-Rothman [SR25, pp. 383, 405](https://comptes-rendus.academie-sciences.fr/mecanique/item/10.5802/crmeca.sp.1.pdf#page=157), strong asymptotic flatness requires that in each end

```math
h_{ij}=(1+2M/r)\delta_{ij}+o_4(r^{-3/2}),\qquad
 k_{ij}=o_3(r^{-5/2}).
```

The subscripts mean that the relations may be differentiated up to that order, with a gain of one inverse power of the radius for each derivative. In the maximal globally hyperbolic development take an outgoing null hypersurface $`\mathcal C`$ whose geometry is asymptotic to a standard Minkowski cone and whose generators, with outgoing affine tangent $`L`$, are future complete. Transport a future-directed transversal null field $`\underline L`$ parallelly along the generators, and let $`A(z)`$ be the maximal future affine length of the null geodesic issuing from $`z`$ with initial velocity $`\underline L(z)`$. Definition 1.2 of that paper requires $`A(p(s))\to\infty`$ along every generator $`p(s)`$. Below we make $`A`$ bounded along one and the same generator.

We describe the local input as follows. The spatial slices of both cylinders are closed three-balls, the time range is $`-\infty\lt t\lt t_{\rm out}`$, and there are a smooth Lorentzian metric and a smooth centre. Every slice is spacelike, the walls of the cylinders are strictly spacelike, and all causal directions of increasing $`t`$ point into the interior of the cylinder at the wall. The two cylinders are called the front cylinder and the rear cylinder. Increasing $`t`$ points to the physical past in the front cylinder and to the physical future in the rear cylinder. Every bounded closed time interval has a slightly larger coordinate neighbourhood on which the metric is smooth and non-degenerate. The following requirements are imposed only from the deep end up to a specified shallow end.

**(G1) Punctured surface.** The two walls are identified, by the increasing radius $`r_e`$ and the angular labels, to form $`\Sigma`$, with $`r_e\to0`$ as $`t\to-\infty`$. The initial data computed with respect to the respective directions of evolution are $`(q,k)`$ and $`(q,-k)`$. The front cylinder is vacuum everywhere, and the rear cylinder is vacuum near the wall. An auxiliary source is allowed deep inside the rear cylinder.

**(G2) Front cylinder.** There is a radial reference chart $`(V,r,\omega)`$ in which $`r_e(V)=Vx_e(V)`$ is strictly increasing and $`\log V`$ takes on the wall all values in a left half-line; within each compact parameter interval it can be completed by a regular chart at the centre. The reference metric is

```math
m=-e^{2\psi}h\,dV^2+2e^\psi dV\,dr+r^2 d\omega^2,\qquad h\gt 0.
\qquad\text{(G.1)}
```

The axis $`r=0`$ is an actual timelike curve. The deep ends of the axis and of the wall both correspond to $`V\downarrow0`$. From every sufficiently deep point of the wall, towards the physical past, consider the path $`V_e\le V\le 2V_e`$ with fixed angle and $`r=r_e(V_e)(2-V/V_e)`$; this path is required to be timelike in the true metric. Its reference slope is strictly smaller than $`e^\psi h/2`$, so it is enough to have the corresponding $`C^0`$ accuracy on an annulus of bounded ratio.

There exist time intervals of ever greater depth on which, after rescaling by constants, the actual metric attains the following accuracy in finitely many given boxes. The model for the $`j`$-th interval is a spherically symmetric homothetic solution (G.1) in which $`\psi,h`$ depend only on $`x=r/V`$, and there is $`0\lt x_0\lt x_e`$ such that

```math
\min_{0\le x\le x_0}(e^\psi h/2-x)\gt 0 .
```

At a smooth point with $`x=x_0`$ the scalar curvature vanishes, and the unit tangent $`e`$ of the homothetic line through it satisfies $`\mathop{\mathrm{Ric}}\nolimits_m(e,e)\gt 0`$. Each interval needs only a finite length and a strictly positive $`C^0`$ tolerance, both determined by the model of that interval; see Section G.2. On these boxes the clock $`t`$ is a strict time function with the same orientation, and one may use enlarged fixed boxes with uniform bounds on the speed of light in them. The tolerance may become smaller with $`j`$ and may tend to zero.

**(G3) Rear cylinder.** Inside the wall we use a radial coordinate $`y`$. The outgoing reference null cone is $`y=0`$ and the wall is $`y=y_e\gt 0`$. The normalisation is such that $`y_e`$ is bounded and the band around the cone is separated from the centre. The actual non-vacuum part lies in $`y\le-c_j N(t)^{-1/4}`$, where $`N`$ is non-increasing in $`t`$ and tends to infinity towards the deep end. The number $`c_j\gt 0`$ and the constants below may depend on the enlarged compact interval under consideration. The maximal outward coordinate speed $`u_*(t,y)`$ of the reference vanishes at $`y=0`$, satisfies $`u_{*,y}(t,0)\lt 0`$, and is strictly negative outside the cone. Choose $`0\lt \lambda(t)\le1`$ with $`\int_{-\infty}^t\lambda=\infty`$ such that $`u_*(t,-d)\ge2\lambda(t)d`$ for small $`d\gt 0`$. Denote by $`H(t)`$ the $`C^0`$ difference between the actual metric and the reference in the band around the cone. Since the time function has spacelike slices and the radial root is simple, both the true maximal outward speed and the outward speed of the radial direction at fixed angle differ from $`u_*`$ by at most $`C(t)H(t)`$ in the band. After decreasing $`\lambda`$ and taking the errors outside the band sufficiently small stage by stage, we may require that along all true causal curves

```math
(y_+)'\le-\lambda y_++C H,\qquad y_+=\max(y,0).
\qquad\text{(G.2)}
```

Here the derivative is taken with respect to the time of the rear cylinder. We require $`\int_I H\le C_j(\min_I N)^{-.49}`$ on unit windows $`I`$, and $`H=o_j(1)`$. The frequency threshold is taken so large that on every such window $`\int_I 2CH\le(\inf_I\lambda)(\min_I N)^{-.44}`$, and that $`4N^{-.44}`$ lies in the small band just described and is smaller than $`c_jN^{-1/4}`$.

**(G4) One observation.** On the band around the cone over one fixed time interval, the coordinate spheres of the spherically symmetric reference metric $`m`$ have outgoing expansion with a strictly positive lower bound. We use fixed units adapted to this interval, let $`N`$ denote here the minimal frequency on the interval, and write $`g=m+a+b`$. The symbol $`\partial`$ includes all coordinate directions, $`\partial_x`$ includes only the spatial ones, and $`\|\cdot\|_\infty`$ is taken in space. We require

```math
\begin{split}
 \|a\|_{C^1}&\lesssim N^{-.49},\qquad
 \|b\|_{L^\infty_{t,x}}\lesssim N^{-.29},\qquad
 \|b\|_{L^1_tL^\infty_x}\lesssim N^{-.79},\\ 
 \|\partial g\|_{L^2_tL^\infty_x}&\lesssim N^{.21},\qquad
 \|\partial_x\partial g\|_{L^2_tL^\infty_x}\lesssim N^{1.22}.
\end{split}
\qquad\text{(G.3)}
```

We require $`N`$ to exceed a fixed threshold depending on this interval and on the constants shown. The whole rear cylinder is smooth here, including the side containing the auxiliary source. These smooth norms need not be uniform in $`N`$.

**Theorem G.** If (G1)–(G4) hold, then there exist on $`\mathbb R^3`$ $`C^\infty`$, complete, one-ended, strongly asymptotically flat vacuum data whose smooth maximal globally hyperbolic development contains a hypersurface $`\mathcal C`$ as above and a fixed generator $`p`$ of it such that, for every parallel $`\underline L`$ as above,

```math
\sup_{s\ge s_0} A(p(s))\lt \infty .
```

Before it ends, each of the corresponding transversal light rays receives arbitrarily late signals from one and the same timelike chain that has no common future event. The obstruction at the end of the chain persists in every $`C^2`$ globally hyperbolic extension that preserves these diamonds.

The proof has four parts: the interior region, the outgoing expansion, the conformal strip and the exterior end, and the assembly of the Cauchy problem. The lifetime is estimated at the end. All auxiliary sources are removed when the interior region is cut out.

## G.2. The timelike chain and the causal boundary of the rear cylinder

### A criterion based on small causal diamonds

For $`p\ll q`$ write $`D(p,q)=J^+(p)\cap J^-(q)`$, let $`d=d(p,q)`$ be the maximal proper time, and set

```math
b(p,q)=\frac{24\,\mathrm{vol}\,D(p,q)}{\pi d^4}-1.
```

This quantity is invariant under rescaling by constants and under simultaneous reversal of time and of the endpoints. If

```math
p_1\ll q_1\ll p_2\ll q_2\ll\cdots
```

has a common future event in a $`C^2`$ globally hyperbolic spacetime, then necessarily

```math
\sum_i\sqrt{|b(p_i,q_i)|}\lt \infty .
\qquad\text{(G.4)}
```

Indeed, all the diamonds lie in one compact diamond $`K`$. Take a time function $`T`$ with timelike differential; the background length along a causal curve is at most $`C_K\Delta T`$. Let $`\ell=T(q)-T(p)`$. When $`\ell`$ is sufficiently small, all causal connections lie in a common convex normal neighbourhood, and we write $`q=\exp_p(de_0)`$. Take a uniformly bounded local orthonormal frame $`E`$ and a frame $`e`$ obtained from it by one Lorentz boost, and let $`\Gamma=-g(e_0,E_0)`$. Then $`d\Gamma\le C_K\ell`$, because the background norm of the initial velocity is comparable with the background length of the short geodesic arc.

On $`|X|\le 10`$ take $`\exp_p(d X^\mu e_\mu)`$ as coordinates and multiply the metric by $`d^{-2}`$. Transport both frames parallelly along radial geodesics; $`E`$ remains uniformly bounded. The operator norm of the boost on bivectors is $`O(\Gamma)`$, so the components of the curvature in the frame $`e`$ are $`O_K(\Gamma^2)`$. Integrating the Jacobi equation, we find the rescaled metric to be $`\eta+O_K(d^2\Gamma^2)=\eta+O_K(\ell^2)`$. This estimate remains uniform for endpoints with nearly null separation. Trace a causal connection back from $`(1,0)`$. Before it first leaves the chart $`X^0\le1`$, and since its points lie in the causal future of $`p`$ within the original convex neighbourhood, $`|\vec X|\le X^0`$; hence it does not leave the chart. Comparison with flat diamonds of light speed $`1\pm C_K\ell^2`$ and the estimate for the volume element give $`|b|\le C_K\ell^2`$. Summation gives (G.4).

On the other hand, for a smooth metric and two nearby endpoints along a unit timelike direction $`e`$,

```math
b=d^2\left(\frac{\mathop{\mathrm{Ric}}\nolimits(e,e)}{30}
                       -\frac{\mathop{\mathrm{Scal}}\nolimits}{180}\right)+O(d^3).
\qquad\text{(G.5)}
```

See Gibbons–Solodukhin, [*The geometry of small causal diamonds*](https://arxiv.org/abs/hep-th/0703098). One can also argue directly in normal coordinates at the initial endpoint, in which the final endpoint is $`(d,0)`$. The past cone of the final endpoint has radius $`(d-X^0)(1+d^2R(\omega,e,\omega,e)/6+O(d^3))`$, as one finds by integrating the quadratic term of the metric in normal coordinates along the segment to the final endpoint. The boundary contributes the relative volume correction $`d^2\mathop{\mathrm{Ric}}\nolimits(e,e)/12`$. For the quadratic term $`-\mathop{\mathrm{Ric}}\nolimits_{ab}X^aX^b/6`$ of the volume element we use, on the flat diamond, $`\langle(X^0)^2\rangle=4d^2/15,\ \langle(X^i)^2\rangle=d^2/30`$. Adding the two gives (G.5). If the endpoints are taken along a given smooth timelike curve, the $`O(d)`$ deviation of the initial direction of the geodesic does not change the quadratic term.

In each model solution of (G2) fix two endpoints so close together that $`b\gt 2b_j\gt 0`$. From here on only $`C^0`$ approximation is needed. In a slightly larger box use $`m\pm\epsilon\,dt^2`$ to bound the light cones, and the proper time on causal vectors, from both sides. Both comparison diamonds lie in a small convex neighbourhood, their volumes and distances tend to the reference values, and their boundaries are null sets. If the time difference of the endpoints is first taken so small that its product with the bound on the speed of light is still less than the distance to the boundary of the box, then no causal connection makes a detour outside the box. Hence $`b\ge b_j`$ in the actual metric.

In the direction of increasing $`V`$ take the radial path towards $`x_0`$ with $`dx/d\log V=\tfrac12\min_{[0,x_0]}(e^\psi h/2-x)`$, pass through the two endpoints of the diamond at $`x=x_0`$, and then return to the axis with negative $`dr/dV`$. This path is strictly timelike because $`dr/dV\lt e^\psi h/2`$, and a strict margin remains in the actual metric. Reversing the order gives the physical time orientation. In the $`j`$-th interval reserve room for $`\lceil b_j^{-1/2}\rceil`$ homothetic copies separated by gaps; each copy takes only a finite logarithmic length. This specifies the boxes, accuracy and length required in (G2). Connecting the copies through the axis, we obtain

```math
p_1\ll q_1\ll p_2\ll q_2\ll\cdots,\qquad
                        \sum_i\sqrt{|b(p_i,q_i)|}=\infty .
\qquad\text{(G.6)}
```

One cannot return from the rear cylinder to the front cylinder, so the diamonds in the front cylinder do not change after the two cylinders have been joined. By means of the axis and the paths from the wall to the axis in (G2), for every fixed $`i`$ the point $`q_i`$ lies strictly earlier than all sufficiently deep points of the wall.

### Cutting out the vacuum region

In the whole rear cylinder let $`J`$ be the set of endpoints of all causal curves coming from $`t=-\infty`$, and let $`E=J^c`$. On any closed time interval, compactness in space and the bound on the speed of light yield limit curves; passing to diagonal subsequences shows that $`J`$ is closed. It is closed under passing to the causal future, and it does not meet the wall, which is strictly inflowing. Through every point of $`\partial J`$ there is a boundary generator that extends to the past to $`t=-\infty`$. Indeed, on a curve that realises such a point, all earlier points must lie on the boundary, and local achronality shows that the curve is a null geodesic. Going to the past inside $`E`$ one always reaches the wall, and for a fixed starting point there is even a common finite lower bound for the time; otherwise a limit curve would show that the point belongs to $`J`$.

Set

```math
d_0(t)=\int_{-\infty}^t e^{-\int_s^t\lambda(\tau)d\tau}
             (2 C H+\lambda N^{-.44})(s)\,ds .
```

On each of the full unit windows in the past, counted back from $`t`$, the ratio of the exponential weights is at most $`e`$. By (G3) and $`\int_{-\infty}^t e^{-\int_s^t\lambda}\lambda(s)\,ds=1`$ we obtain $`d_0(t)\le(1+e)N(t)^{-.44}`$. The integration of (G.2) can be started at arbitrary depth, and the radius of the wall is bounded, so $`J_t\subset\{y\le d_0(t)\}`$. On $`y=-d_0(t)`$ the actual outward speed at fixed angle satisfies

```math
u_{\rm rad}+d_0'\ \ge\ 2\lambda d_0-CH+d_0'\gt 0 .
```

Choose a slightly smaller future timelike radial velocity and extend it inwards to a timelike field. Followed to the past from $`y\le-d_0(t)`$, the orbits of this field cannot cross the graph outwards, and they can be continued over every finite time interval. Therefore

```math
\{y\le-d_0(t)\}\subset J_t\subset\{y\le d_0(t)\}.
\qquad\text{(G.7)}
```

One can reserve a constant in the window threshold and replace $`H`$ by a slightly larger continuous function. By the support condition $`E`$ is vacuum.

Choose on the wall a sphere $`r_e=R`$ that is strictly shallower than the observation interval and leaves a little room in both cylinders. Denote the corresponding times in the front and rear cylinders by $`T_f,T_b`$. Take the interior of the front cylinder with $`t\le T_f`$, the wall $`r_e\lt R`$, and the part of $`E`$ in the rear cylinder with $`t\lt T_b`$, and join them along the wall by uniqueness for the vacuum Cauchy problem. The open ball $`B=\{t=T_f,\ |x|\lt 1\}`$ of the front cylinder is an early slice. Any causal curve to the past first goes from the rear cylinder to the wall. In the front cylinder it moves in the direction of increasing $`t`$, so it cannot escape through the inflowing wall, nor can it approach the corner where the early ball meets the wall; hence it reaches $`B`$. A thin collar can be added to the past of the early ball, for example $`0\lt t-T_f\lt \epsilon(1-|x|^2)`$. If $`\epsilon`$ is taken sufficiently small, the graph above is spacelike, and the spatial distance that can be covered on the way to $`T_f`$ in the future direction is less than the distance to the boundary sphere. The resulting open spacetime $`\mathcal U`$ has $`B`$ as a Cauchy surface and is therefore globally hyperbolic.

**Reception property.** For every $`z\in\partial J`$ and every fixed $`i`$, all points $`z'`$ of $`E`$ in a sufficiently small neighbourhood of $`z`$ satisfy $`q_i\ll z'`$. Indeed, follow the boundary generator of $`z`$ to a sufficiently deep point $`w`$ and move $`w`$ slightly to the past, in a timelike direction, to $`w'`$. Then $`w'\in E`$, since otherwise $`z`$ would lie in the interior of $`J`$. Going to the past from $`w'`$ to the wall, one arrives at a sufficiently deep point, so $`q_i\ll w'\ll z`$. The claim follows from openness and from the fact that $`J`$ is closed under passing to the future. The neighbourhood may depend on $`i`$.

## G.3. One observation yields a contact sphere with positive outgoing expansion

Throughout this section we work in the slightly smaller band around the cone in (G4). Write $`h=g-m`$, $`H=\|h\|_\infty`$, $`B_b=\|b\|_\infty`$, $`P_1=\|\partial g\|_\infty`$ and $`P_{2x}=\|\partial_x\partial g\|_\infty`$. By the one-sided maximal inequality there is a time $`t_*`$ in the middle half of the interval such that, for all short intervals of the past ending at $`t_*`$,

```math
\langle B_b\rangle\lesssim N^{-.79},\qquad
 \langle P_1^2\rangle\lesssim N^{.42},\qquad
 \langle P_{2x}^2\rangle\lesssim N^{2.44},
```

and the same bounds hold at the endpoint. Angle brackets denote time averages. With the supremum bound for $`b`$ in (G.3) we get

```math
\langle H^2\rangle^{1/2}\lesssim N^{-.49},\quad
 \langle HP_{2x}\rangle\lesssim N^{.73},\quad
 \langle H(1+P_1)\rangle\lesssim N^{-.28}.
\qquad\text{(G.8)}
```

Let $`\Omega`$ be the metric of the unit sphere; the spectrum of $`\Delta_\Omega`$ is non-positive. Let $`R`$ be the radius of the reference sphere and $`\Lambda\,dy`$ the radial length element in the reference slice. The outgoing null direction $`L=\nu_m+n_m`$ is the sum of the future unit normal of the slice and the outward radial unit normal. For the actual spheres we use the same normalisation in the actual metric, and denote the expansion by $`\Theta`$. At $`t=t_*`$ set

```math
\begin{split}
  D_\rho&=\Theta(y=\rho)-\Theta_m(y=\rho),\\ 
  f_\rho&=R^2\Lambda^{-1}\Delta_\Omega^{-1}(1-P_M)D_\rho,\qquad
  S_\rho=\{y=\rho+f_\rho(\omega)\},\qquad M=N^{.74}.
 \end{split}
```

Here $`P_M`$ is a smooth low-pass projection on the sphere which includes the constant mode. The function $`D_\rho`$ and its first spatial derivatives are $`O(N^{.21})`$ and $`O(N^{1.22})`$, respectively. The kernel estimates for dyadic shells on the sphere give

```math
\|f_\rho\|_\infty\lesssim N^{-1.27},\quad
 \|\nabla f_\rho\|_\infty\lesssim N^{-.53},\quad
 \|\nabla^2 f_\rho\|_\infty\lesssim N^{.21}\log N .
\qquad\text{(G.9)}
```

For the last estimate the bound on first derivatives is used above frequency $`N^2`$. The family of spheres is smooth in $`\rho`$.

Let $`d_*=N^{-.4}`$ and let $`\rho_*`$ be the largest parameter in $`[-3d_*/2,3d_*/2]`$ for which $`S_\rho`$ meets $`J`$; it exists by (G.7) and compactness, and lies in the interior of the interval. The sphere $`S_{\rho_*}`$ does not meet $`J^\circ`$. For $`\rho\ge\rho_*`$, if one starts at a point of $`S_\rho`$ and moves strictly outwards in the radial direction at the same angle, all points up to the wall lie in $`E`$. Indeed, for points with $`y`$ not larger than $`d_*`$ this follows from the intermediate value theorem applied between $`\rho`$ and the outermost parameter, and for the others from (G.7). This step does not require the graphs of the family to be nested. In particular, for $`\Delta=N^{-1.245}`$ the whole sphere $`y=\rho+\Delta`$ lies in $`E`$.

To estimate the low-frequency part of the expansion, set

```math
H_0=\Omega^{AB}h_{AB},\quad S_A=h(L,\partial_A),\quad W=h(L,L),
 \qquad Z=D_L H_0-2\mathop{\mathrm{div}}\nolimits_\Omega S ,
 \quad D_L=L^t\partial_t+L^y\partial_y.
```

On the sphere, $`\Theta=-g(L_g,\nabla_A\partial_B) g_{\rm sph}^{AB}`$ gives

```math
\Theta-\Theta_m=Z/(2R^2)+O(H(1+P_1)).
\qquad\text{(G.10)}
```

Inside $`E`$ expand $`\mathop{\mathrm{Ric}}\nolimits_g(L,L)=0`$. When $`R[g]_{\alpha L\beta L}`$ is contracted with $`m^{-1}`$ only the angular trace remains, and its second-order principal part is exactly $`-(D_LZ+\Delta_\Omega W)/(2R^2)`$. The remaining contraction has $`g^{-1}-m^{-1}`$ as coefficient. The second-order principal part of the Riemann tensor with all indices lowered is linear in $`\partial^2g`$. We write the part containing no spatial derivative separately and obtain

```math
D_LZ+\Delta_\Omega W
  =A^{\mu\nu}\partial_t^2 h_{\mu\nu}+O(1+P_1^2+HP_{2x}),\qquad
 |A|\lesssim H,\quad |\partial A|\lesssim1+P_1.
```

With a fixed connection on the sphere, $`A^{\mu\nu}\partial_t h_{\mu\nu}`$ is a globally defined scalar on the sphere. Set

```math
Z^\flat=Z-(L^t)^{-1}A^{\mu\nu}\partial_t h_{\mu\nu},\qquad
 \widetilde L=L-C_0(H+N^{-1})\partial_y .
```

Here $`L^t`$ has a positive lower bound and $`m(L,\partial_y)=\Lambda\gt 0`$. Take first $`C_0`$ large and then $`N`$ large; then $`\widetilde L`$ is strictly future timelike for $`g`$. Inserting this in the previous formula and eliminating the pure second time derivatives, we get

```math
\begin{split}
 |D_{\widetilde L}Z^\flat+\Delta_\Omega W|
          &\lesssim 1+P_1^2+(H+N^{-1})P_{2x},\\ 
 |Z-Z^\flat|&\lesssim H(1+P_1).
 \end{split}
\qquad\text{(G.11)}
```

Only the radial component has been changed here, $`\partial_y Z^\flat=O(1+P_1^2+P_{2x})`$, and $`H`$ is not differentiated.

Starting from the whole sphere at $`(t_*,\rho+\Delta)`$, move to the past along $`\widetilde L`$ for a coordinate time $`\ell=N^{-.76}`$; the whole path lies in $`E`$. The sphere moves with $`y=y(t)`$, and the low-pass projection on the sphere commutes with the transport. In $`W`$ we move one angular derivative onto the kernel for $`a`$ and two for $`b`$. By (G.11),

```math
\left|\frac{d}{dt}P_M Z^\flat(t,y(t))\right|
 \lesssim 1+P_1^2+(H+N^{-1})P_{2x}+M N^{-.49}+M^2 B_b.
```

By (G.8) the average of the right-hand side is at most $`C N^{.73}`$, so the variation over the whole path is $`O(N^{-.03})`$. At a distance between $`\ell/2`$ and $`\ell`$ from the final time choose a time $`t'`$ with $`B_b(t')\lesssim N^{-.79}`$. Along the path

```math
\frac{d}{dt}P_M H_0=(L^t)^{-1}
 \{P_M Z^\flat+2P_M\mathop{\mathrm{div}}\nolimits_\Omega S+
                  O((H+N^{-1})(1+P_1))\}.
```

The integral of the left-hand side divided by the length of time is $`O(N^{-.49}+N^{-.79}/\ell)`$, where for $`a`$ we use the bound on first derivatives. The average of the divergence is $`O(N^{-.49}+M N^{-.79})`$, and the average of the last term is $`O(N^{-.28})`$. Since $`1/L^t`$ is bounded above and below by positive constants, $`P_M Z^\flat=O(N^{-.03})`$ at the final time. We return to the true expansion by (G.10)–(G.11) and move the sphere back to $`\rho`$; this costs only $`O(N^{-.28}+\Delta N^{1.22})`$. Hence

```math
\sup_{\rho\ge\rho_*}\|P_M D_\rho\|_\infty
                                      \lesssim N^{-.025}.
```

In the change of the expansion caused by passing to the graph, the second-order principal term is $`-\Lambda R^{-2}\Delta_\Omega f_\rho`$, as follows directly from the tangent vectors $`\partial_A+f_A\partial_y`$ of the graph. The error in its coefficients is at most $`C(H+|\nabla f_\rho|+(1+P_1)|f_\rho|)`$, and the remaining change is $`O((1+P_1)|\nabla f_\rho|+(1+P_1^2+P_{2x})|f_\rho|)`$. By (G.9) all remainder terms are $`o(1)`$, and the principal term cancels $`(1-P_M)D_\rho`$ exactly. By the lower bound for the reference, the actual outgoing expansions of $`S_{\rho_*}`$ and of all the spheres outside it have a common strictly positive lower bound.

## G.4. A narrow conformal strip of uniform width

### The contact sphere and the spheres outside it

Write $`S_*=S_{\rho_*}=\{t=t_*,\ y=\sigma(\omega)\}`$ with $`\sigma=\rho_*+f_{\rho_*}`$. By Section G.3, $`S_*\cap J`$ contains a point $`z_*`$, the set $`\{t=t_*,\,y\gt \sigma\}`$ up to the wall lies in $`E`$, and the actual outgoing expansion of $`S_*`$ is positive. Moreover $`|\sigma|\lesssim N^{-.4}`$ and the auxiliary source is supported in $`y\le-c_jN^{-1/4}`$, so there is $`\epsilon_0\gt 0`$ such that the open subset

```math
\mathcal O=\{|t-t_*|\lt \epsilon_0,\ |y-\sigma|\lt \epsilon_0\}
```

of the rear cylinder is vacuum. Part of $`\mathcal O`$ lies in $`J`$; that part serves only as an auxiliary region.

Take $`\epsilon_j\downarrow0`$, $`S_j=\{t=t_*,\ y=\sigma+\epsilon_j\}\subset E`$ and $`S_\infty=S_*`$. From $`S_j`$ issue $`C_j`$ along the future ingoing normal $`k`$, with physical affine parameter $`\lambda\in[0,\lambda_0]`$, and $`H_j`$ along the future outgoing normal $`l`$, with physical affine parameter $`r\ge0`$, where $`g(k,l)=-1`$. On $`C_j`$, and on the part $`0\le r\le r_0`$ of $`H_j`$, take the true data of $`\mathcal O`$. On $`r_0\le r\le2r_0`$ cut off the trace-free shear $`\widehat\chi`$ smoothly to zero in a parallel screen frame, solve

```math
\theta'=-\theta^2/2-|\widehat\chi|^2,\qquad
             Y'=(\theta I/2+\widehat\chi)Y ,
```

and take $`Y^{\mathsf T}Y`$ as the screen metric. If $`r_0`$ is small, then up to the place where the shear vanishes $`\theta`$ has a common positive lower bound for all sufficiently large $`j\le\infty`$. Beyond that place the screen metric is exactly $`(r+c_j(\omega))^2q_j`$, the outgoing tidal component vanishes, and $`r+c_j\gt 0`$.

### The conformal solution

We use Theorem 2 of [Zhao–Hilditch–Valiente Kroon, 2104.14948](https://arxiv.org/abs/2104.14948) (ZHV). It requires smooth conformal data satisfying the constraints on two intersecting null hypersurfaces, with the conformal factor vanishing on a cross-sectional sphere $`v=1`$ of the outgoing hypersurface. The conclusion is that there is a unique smooth solution on $`0\le u\le h,\ 0\le v\le1`$, where $`h`$ depends only on bounds for the data. The hypotheses are checked as follows. Take $`\bar g=\Xi^2g`$ with vanishing conformal scalar curvature, and

```math
H_j:\quad v=r/(1+r),\quad \Xi=1-v,\qquad
     C_j:\quad u=\lambda/(1-\lambda),\quad \Xi=1+u.
\qquad\text{(G.12)}
```

On both hypersurfaces the ratio of the differentials of the new and old parameters is $`\Xi^2`$. Hence $`u,v`$ are conformally affine and $`\Xi`$ is linear in them, that is, $`\Phi_{00}|_{H_j}=\Phi_{22}|_{C_j}=0`$, and $`\partial_u\Xi=1`$ at the corner. This is exactly the gauge of Lemma 2 of ZHV. By Lemma 3 of ZHV, all the data are determined by $`\phi_0,\Xi`$ on $`H_j`$, by $`\phi_4`$ on $`C_j`$ and by the geometric quantities at the corner. Here $`\phi_0`$ vanishes identically for $`v`$ close to 1, and the quantities at the corner and on $`C_j`$ come from the vacuum region $`\mathcal O`$. Among the equations along $`H_j`$ only the level of the expansion and the shear is nonlinear. It is given by the conformal screen metric, which in the tail is $`(v+(1-v)c_j)^2q_j`$ and is still non-degenerate at $`v=1`$. All the other levels are linear ordinary differential equations whose coefficients do not contain $`\Xi^{-1}`$. Hence the data are smooth up to $`v=1`$ and have common bounds at every order for $`j\le\infty`$.

Therefore there exist $`h\gt 0`$ independent of $`j`$ and smooth solutions on $`\mathcal R_j=[0,h]\times[0,1]\times S^2`$,

```math
\bar g=-2Q^{-1}du\,dv+
       q_{AB}(d\omega^A-C^A dv)(d\omega^B-C^B dv),\qquad Q\gt 0 .
\qquad\text{(G.13)}
```

At $`u=0,v=1`$ we have $`\partial_v\Xi=-1`$, the angular derivatives of $`\Xi`$ vanish, and $`2\Xi s=|d\Xi|^2`$ gives $`\partial_u\Xi=0`$. Along $`v=1`$ we have $`\Delta^2\Xi=-\Xi\Phi_{22}`$, so $`\Xi\equiv0`$ there. Decrease $`h`$ so that $`\partial_v\Xi\lt -1/2`$; then $`\Xi\asymp1-v`$. For $`v\lt 1`$, $`\Xi^{-2}\bar g`$ is a vacuum solution, and for small $`v`$ it agrees with $`\mathcal O`$. Decrease $`h`$ once more. Since the speed of light is bounded, for all large $`j`$ the causal curves that go to the past from $`C_j\cap\{u\le h\}`$ remain in $`\mathcal O`$ until $`t=t_*`$ and arrive in $`|y-\sigma|\lt \epsilon_0/2`$.

### Choice of one $`j`$

Move from $`z_*`$ along the future outgoing null normal of $`S_*`$ through a distance $`O(\epsilon_j)`$. One meets $`C_j`$ transversally at a point $`(u_0,0,\omega_a)`$ with $`u_0=O(\epsilon_j)`$. Fix $`j`$ such that $`u_0\lt h/2`$, and then take $`u_0\lt u_1\lt h`$. From now on we omit the index and write $`S,H,C,\mathcal R`$ and $`\epsilon=\epsilon_j`$. From $`(u_0,0,\omega_a)`$ move along $`\partial_v+C^A\partial_A`$ to $`v=1`$, denote the final angle by $`\omega_0`$, and then move along the generator of $`v=1`$ to $`u_1`$. This broken null curve has a corner, so

```math
(u_1,1,\omega_0)\in \mathop{\mathrm{int}}\nolimits_{\mathcal R}J^+_{\mathcal R}(u_0,0,\omega_a).
\qquad\text{(G.14)}
```

In the argument one extends the coefficients smoothly a little beyond $`v=1`$. Along future causal curves neither $`u`$ nor $`v`$ decreases, so the curves obtained by the timelike deformation still lie in $`\mathcal R`$.

All that is needed here is that $`H`$ issues from a sphere in $`E`$ while the distance from this sphere to $`z_*`$ can be made arbitrarily small. This is the only point where the uniform $`h`$ is used.

## G.5. A strongly asymptotically flat exterior end that keeps the outgoing cone

Fix $`S,H,\mathcal R`$. In this section we attach a spacelike end on the past side of $`H`$, while $`H`$ and its future side remain unchanged. The result is the following.

**Lemma G.1.** For every sufficiently large $`M`$ there exist smooth vacuum initial data $`\Sigma_*=\{t=t_*,\ \sigma-\epsilon_0/2\lt y\le\sigma+\epsilon\}\cup\Sigma_{\rm ext}`$, where the first part is taken from $`\mathcal O`$ and $`\Sigma_{\rm ext}\simeq[0,\infty)\times S^2`$ starts at $`S`$, and where in the far region

```math
h_{ij}=(1+M/(2\rho))^4\delta_{ij}+O_k(\rho^{-2}),\qquad
 k_{ij}=O_k(\rho^{-3})\qquad(k\text{ arbitrary but fixed}).
\qquad\text{(G.15)}
```

The data have a future globally hyperbolic vacuum development $`\mathcal N`$ which contains $`\mathcal R\cap\{u\lt h,\,v\lt 1\}`$ and $`H`$. A piece $`\mathscr I`$ of null infinity can be added to $`\mathcal N`$ to form a smooth conformal manifold with boundary $`\bar{\mathcal N}`$. The boundary $`\mathscr I`$ contains the side $`v=1`$ of $`\mathcal R`$, and to the past it extends beyond $`H`$ as far as the cross-sectional sphere of an outgoing cone $`\mathcal C`$. The cone $`\mathcal C`$ lies entirely in $`\mathcal N`$, its generators are future complete, and its geometry is asymptotic to a standard Minkowski cone.

In this section $`\widetilde g`$ denotes the physical metric and $`g=\Omega^2\widetilde g`$. The letter $`N`$ denotes $`\nabla\Omega`$ in this section, not the frequency. The difficulty is that $`H`$ in general carries non-zero news and an angle-dependent mass. We first move a finite distance to the past along null infinity, switch off the news and adjust the mass to a constant, and then compare with Schwarzschild.

### The mass identity on null infinity

Let $`P`$ be the Schouten tensor of $`g`$ and $`d=\Omega^{-1}C[g]`$. The conformal field equations are

```math
\nabla^2\Omega=-\Omega P+sg,\quad
 \nabla_a s=-P_{ab}\nabla^b\Omega,\quad
 \nabla_iP_{jk}-\nabla_jP_{ik}=(\nabla^a\Omega)d_{akij},\quad
 \nabla^a d_{abcd}=0 .
```

Let $`u`$ be an affine label on null infinity, with $`u=0`$ the cross-sectional sphere $`S_\infty=H\cap\mathscr I`$. First use conformal uniformisation on $`S_\infty`$ to make the metric $`q`$ of the cross-section the unit round sphere, and then change the conformal factor along the generators by solving $`N\omega=-s\omega`$. Then on $`\mathscr I`$ we have $`s=0`$, $`N=\nabla\Omega=\partial_u`$ and $`\nabla N=0`$, and $`q`$ is constant along $`N`$. Let $`K`$ be the past-directed transversal null normal pointing into the physical region, with $`g(N,K)=1`$. For an angular frame transported along $`N`$ write

```math
\chi_{AB}=g(\nabla_AK,e_B),\quad B=\chi^{\rm tf},\qquad
 F=d_{KNKN},\quad J_A=d_{KNAN},\quad E_{AB}=d_{ANBN}.
```

A dot denotes $`\partial_u`$ and $`D`$ is the connection of $`q`$. We have $`\nabla_N e_A=\nabla_N K=0`$, $`\nabla_A K=\chi_A{}^B e_B`$ and $`\nabla_A e_B=D_Ae_B-\chi_{AB}N`$. From $`C[g]|_{\mathscr I}=0`$, the Gauss equation and the equation for $`\nabla s`$ we get $`\mathop{\mathrm{tr}}\nolimits_qP=1`$ and $`P_{NN}=P_{NA}=0`$. Commuting derivatives gives $`\dot\chi_{AB}=-P_{AB}-q_{AB}P_{KN}`$, so $`P_{AB}=\tfrac12 q_{AB}-\dot B_{AB}`$. The $`(N,A,B)`$ and $`(A,B,C)`$ components of the equation for the Schouten tensor give $`E=-\ddot B,\ J_A=D^B\dot B_{AB}`$. Inserting this in $`\nabla^a d_{aNKN}=\dot F+D^AJ_A-\chi^{AB}E_{AB}=0`$ we obtain, at each angle,

```math
\partial_u(F+D^AD^BB_{AB}+B:\dot B)=|\dot B|^2.
\qquad\text{(G.16)}
```

This is the Bondi mass loss formula: $`2B`$ is the Bondi shear, and the expression in parentheses equals $`-2m_{\rm Bondi}+D^AD^BB_{AB}`$. For the Schwarzschild solution of mass $`M`$ with $`\Omega=1/r`$ we have $`B=0,\ F=-2M`$.

### Switching off the news and calibrating the mass

Let $`\tau=-u`$, which increases to the past, so that $`H=\{\tau=0\}`$. On $`H`$ let $`\xi`$ be the affine label measured from $`\mathscr I`$ in the direction $`K`$, and keep it constant along the null hypersurfaces crossing $`H`$. Theorem 2 of [Hilditch–Valiente Kroon–Zhao, 2006.13757](https://arxiv.org/abs/2006.13757) (HVZ) treats the characteristic problem on null infinity and a transversal null cone. After reversal of time, it gives on the past side a smooth conformal solution covering any fixed finite piece $`0\le\tau\le I`$ of $`\mathscr I`$, with $`0\le\xi\le\delta_0`$, where $`\delta_0`$ may be very small. The free data (Remark 3 of HVZ) are the shear on $`\mathscr I`$, that is, $`B`$; $`\phi_4`$ on $`H`$; and $`\phi_3,\mathop{\mathrm{Re}}\nolimits\phi_2`$ and the frame on $`S_\infty`$. In the affine gauge $`\epsilon+\bar\epsilon=0`$. The conformal scalar curvature can be prescribed arbitrarily.

For the data on $`H`$ and on $`S_\infty`$ take the values given by $`\mathcal R`$ on the future side. The gauge is that of Lemma 2 of HVZ: in addition $`\mathop{\mathrm{tr}}\nolimits_q\chi=0`$ on $`S_\infty`$ and $`P_{KK}=0`$ on $`H`$ near $`\mathscr I`$; both involve only the values of the conformal factor on $`H`$. Extend the positive conformal factor chosen on $`\mathscr I`$ and $`H`$ smoothly into $`\mathcal R`$, compute the scalar curvature, and extend this function smoothly to $`\tau\gt 0`$ as the gauge source. Extend $`B`$ smoothly from $`\tau\le0`$ to $`\tau\gt 0`$, keeping the derivatives of every order at $`\tau=0`$, cut it off so that it vanishes for $`\tau\gt a`$, and denote the result by $`B_0`$. Set

```math
A_0=2M+(F+D^AD^BB_{AB}+B:\dot B)|_{S_\infty}
                 -\int_{0}^{a}|\partial_\tau B_0|^2d\tau ,
```

so that $`A_0\gt 0`$ on the whole sphere when $`M`$ is sufficiently large. Let $`x^i`$ be the coordinate functions on the unit sphere, and let $`T_{ij}`$ be the trace-free part of $`dx^i\odot dx^j`$ multiplied by a common constant; by rotational invariance the constant can be chosen so that $`\sum|T_{ij}|^2=1`$. Take $`f_{ij}\in C_c^\infty((a,b))`$ with pairwise disjoint supports and $`\int|f_{ij}'|^2=1`$, and set

```math
B=B_0+\sqrt{A_0}\sum_{i,j} f_{ij}(\tau)T_{ij} .
```

By (G.16), $`B=0`$ and $`F=-2M`$ for $`\tau\ge b`$, at every angle. Take $`I=b+3`$; this gives the conformal solution on the past side.

It joins the future side smoothly along $`H`$. Indeed, the transversal derivatives $`\partial_\tau`$ of every order are on $`H`$ either given directly by the equations or satisfy linear ordinary differential equations along $`H`$. Their initial values lie on $`S_\infty`$ and are determined by the $`\tau`$-derivatives of the data (Lemma 5 of HVZ), which are the same on both sides.

It remains to cover the finite part of $`H`$. Take as two initial null hypersurfaces $`\{\xi=\xi_0\}`$, with $`\xi_0\lt \delta_0`$, and the part of $`H`$ from this cross-sectional sphere back to $`S`$, and solve the vacuum equations to the past. Theorem 5.3 of [Cabet–Chruściel–Tagne Wafo, 1406.3009](https://arxiv.org/abs/1406.3009) (CCT) gives a thin strip covering the whole of this part of $`H`$. The same transport argument shows that it joins the future side to all orders and that at $`S`$ its full jet coincides with that of $`\mathcal O`$. Denote the resulting past side by $`\mathcal W`$. On $`\mathcal W`$ we use double null labels $`(z,\tau)`$: $`z`$ is strictly increasing outwards along $`H`$, $`S`$ is $`z=0`$, and $`z=z_\infty-\xi`$ near $`\mathscr I`$. Along future causal curves $`z`$ does not decrease and $`\tau`$ does not increase.

### Comparison with Schwarzschild

Let $`\mathcal C`$ be the part of $`\{\tau=b\}`$ on the future side of the $`\Sigma_{\rm ext}`$ constructed below, and let $`\tau'=\tau-b`$. Near $`\mathcal C`$ choose the gauge anew: the conformal factor on $`\mathscr I`$ is unchanged, $`\mathop{\mathrm{tr}}\nolimits_q\chi=0`$ on the cross-sectional sphere $`\tau'=0`$, and $`P_{KK}=0`$ on $`\mathcal C`$. Denote the new affine label by $`\xi'`$. Then $`KK\Omega=0`$, so $`\Omega=\xi'`$ on $`\mathcal C`$. The quantities $`q,N,K,F,B`$ on $`\mathscr I`$ do not change, and $`\xi'=\xi+O(\xi^2)`$.

Write the Schwarzschild solution of mass $`M`$ with $`x_M=1/r`$, with $`\tau'`$ the negative of retarded time, and with $`\xi'=x_M|_{\tau'=0}`$ constant along the ingoing null lines. Then

```math
\partial_{\tau'} x_M=-\tfrac12 x_M^2(1-2Mx_M),\qquad
 g_M=x_M^2\widetilde g_M=-2(\partial_{\xi'} x_M)\,d\tau'd\xi'+q,\qquad
 R[g_M]=12Mx_M .
```

Take $`12Mx_M`$ as the source for the scalar curvature (HVZ use the opposite signature, where the sign changes), and solve the characteristic problem on the two axes $`\mathscr I`$ and $`\mathcal C`$ again in $`\tau'\ge0`$. By uniqueness, the solution agrees with the strip above on the overlap $`b\le\tau\le b+3`$. For a large scale $`R`$ let $`\eta=1/R`$ and

```math
\zeta=R\xi',\qquad w=\tau'/R,\qquad \Omega_R=R\Omega,\qquad
            \Psi_R(\zeta,w,\omega)=(\zeta/R,Rw,\omega).
```

The physical metric becomes $`R^{-2}\Psi_R^*\widetilde g`$, the conformal metric becomes $`\Psi_R^*g`$, and the mass of the comparison solution becomes $`M/R`$. The rescaled Weyl tensor acquires a factor $`R^{-1}`$, and the frame becomes $`R\partial_{\tau'},R^{-1}\partial_{\xi'}`$, so $`\phi_{i,R}=R^{1-i}\phi_i`$. The two sets of free data differ only by

```math
\phi_{3,R}=\eta^2\phi_3,\qquad \phi_{4,R}(\zeta,\omega)=\eta^3\phi_4(\eta\zeta,\omega),
```

because the shear on $`\mathscr I`$ vanishes for both, and $`\mathop{\mathrm{Re}}\nolimits\phi_2`$ and the angular frame are the same. This step uses the fact that $`F`$ is constant.

Take $`T=9`$. The comparison solution, together with its limit as $`\eta\to0`$, is smooth in a neighbourhood of $`0\le w,\zeta\le T`$; the limit is $`x=\zeta/(1+\zeta w/2)`$, with $`\partial_\zeta x\gt 0`$. We now show that, for small $`\eta`$, the true solution also exists on the whole rectangle and differs from the comparison solution by $`O_k(\eta^2)`$. Write the reduced system of Lemma 4 of HVZ, together with the equation for $`\Omega`$, as

```math
\mathsf L(U)=A^\mu(U)\partial_\mu U-\mathsf F(U)=0,\qquad
        A^w,A^\zeta\ge0,\qquad A^w+A^\zeta\gt 0 .
```

It is symmetric hyperbolic. Let $`U_M`$ be the comparison solution.

*Approximate solution.* By Lemma 5 of HVZ, the free data on the two axes determine the formal derivatives of $`U`$ of every order on the axes, and these are compatible at the corner. At each order they are obtained from regular ordinary differential equations over a fixed length, which depend smoothly on the parameter. Their differences from the corresponding derivatives of $`U_M`$ are therefore $`\eta^2`$ times a smooth family. Divide the difference by $`\eta^2`$, apply the Whitney extension theorem with parameter, multiply back and add $`U_M`$. This gives a smooth $`U_0`$ with $`U_0-U_M=O_k(\eta^2)`$ which has all the required derivatives on the two axes. Hence $`\mathsf L(U_0)=O_k(\eta^2)`$, and $`\mathsf L(U_0)`$ vanishes to infinite order on the two axes.

*Correction.* Let $`\mathsf t=w+\zeta,\ \mathsf x=w-\zeta`$; the quadrant containing the rectangle is $`\mathsf t\ge|\mathsf x|`$. Starting from zero initial values at $`\mathsf t=0`$, solve

```math
A^\mu(U_0+V)\partial_\mu V=\mathsf B(U_0,\partial U_0,V)V
                 -\mathbf 1_{\{\mathsf t\ge|\mathsf x|\}}\mathsf L(U_0),
```

where $`\mathsf B`$ is given by the mean value formula for $`\mathsf L(U_0+V)-\mathsf L(U_0)`$. Since $`\mathsf L(U_0)`$ vanishes to infinite order on the two axes, the last term is smooth and of size $`O_k(\eta^2)`$. Outside a neighbourhood of the rectangle cut the coefficients off to constants and the last term off to zero, keeping the positivity above. By the stability of the symmetric hyperbolic Cauchy problem on compact time intervals, for small $`\eta`$ the solution exists up to $`\mathsf t=2T`$ and $`V=O_k(\eta^2)`$. Since $`A^{\mathsf t}=A^w+A^\zeta`$ and $`A^{\mathsf x}=A^w-A^\zeta`$, we have $`|A^{\mathsf x}|\le A^{\mathsf t}`$. Hence $`V`$ is supported in $`\mathsf t\ge|\mathsf x|`$ and also vanishes to infinite order on the two axes. In the quadrant $`w,\zeta`$ do not increase towards the past along the characteristic cones, so the part in the quadrant of the past domain of dependence of a point of the rectangle lies in the rectangle, and the cutoffs outside it do not affect the solution there. So $`U_0+V`$ solves the reduced system in the rectangle and takes the given data on the axes. The constraints are propagated by Proposition 2 of HVZ.

By closeness in $`C^1`$, $`\Omega_R/\zeta`$ has a positive lower bound. Therefore, for $`\zeta`$ bounded away from zero,

```math
\|R^{-2}\Psi_R^*(\widetilde g-\widetilde g_M)\|_{C^k}
                               \le C_k R^{-2}.
\qquad\text{(G.17)}
```

The rectangles for different $`R`$ are lower sets between the two axes for one and the same problem, so by uniqueness the solutions agree. Taking $`R=1/\xi'`$, we see that they cover $`\tau'\ge0,\ \xi'\tau'\le8`$ for $`\xi'`$ sufficiently small. Include this solution in $`\mathcal W`$ as well, and use the labels $`(\xi',\tau)`$ for $`\tau\ge b`$. Along $`\mathcal C`$, that is, at $`w=0,\zeta=1`$, (G.17) shows that the geometry, together with its transversal derivatives, tends to that of the flat cone. The physical affine parameter can be taken to be $`1/\xi'`$, so the generators are future complete.

### The spacelike end

Since $`g=-2Q^{-1}d\tau\,d\xi+\cdots`$, every graph on which $`\tau`$ is a strictly increasing function of $`z`$ is spacelike. Going outwards from $`S`$, $`\Sigma_{\rm ext}`$ is composed as follows. Only parts 1 and 3 depend on the angle, and there we look at the conormal directly.

1. Near $`S`$, in transversal affine null coordinates based on $`H`$, transfer the graph of $`\{t=t_*\}`$ on the outer side of $`S`$ to $`\mathcal W`$. The derivatives of the two metrics agree to every order at $`S`$, so the initial data are smooth at $`S`$. Choose the label $`z`$ on $`H`$ such that the graph is $`\tau=z+O(z^2)`$, and cut off the remainder on a very small annulus. The conormal is $`d\tau-(1+O(z))dz+O(z^2)d\omega`$, which is still timelike.
2. Along $`H`$ take $`\tau=\beta(z)`$ with $`\beta'\gt 0`$ and with total increase less than the thickness of the thin strip. Near $`\mathscr I`$ join it to $`\xi=\delta e^{-\tau}`$, where $`\delta`$ is first taken small.
3. On $`b+1\le\tau\le b+2`$ change $`\xi`$ smoothly into $`\xi'`$. The interpolated label $`\hat\xi`$ satisfies $`d\hat\xi=(1+O(\xi))d\xi+O(\xi^2)(d\tau,d\omega)`$, and the conormal $`d\hat\xi+\hat\xi d\tau`$ of the graph $`\hat\xi=\delta e^{-\tau}`$ has squared length $`-2Q\hat\xi+O(\xi^2)\lt 0`$.
4. From there on take $`1/\xi'=\mathsf Y(\tau')`$ with $`\mathsf Y'\gt 0`$ and $`\mathsf Y\gt \tau'/8`$, eventually equal to $`r_*^{-1}(\tau'/2)`$, where $`r_*(r)=r+2M\log(r/(2M)-1)`$. For this it is enough to join first to a straight line of slope $`1/4`$ with a large intercept and then to take a smooth maximum with the target function.

By $`r_*(1/x_M)=r_*(1/\xi')+\tau'/2`$, the end of the fourth part is, in the comparison solution, the static surface of zero time, with $`\tau'=r_*(r)`$ and $`\xi'\tau'\to2`$. Let $`r=\rho(1+M/(2\rho))^2`$. On $`R\le\rho\le2R`$ the values of $`\zeta,w`$ lie in a fixed compact interval, and the derivatives of every order of the embedding are uniformly bounded. Both metrics are compared through the same embedding, so the logarithmic shift does not enter the error. By (G.17) the two fundamental forms, after rescaling, differ from those of the comparison solution by $`O_k(R^{-2})`$. The second fundamental form of the comparison solution vanishes, and (G.15) follows. It satisfies the condition of strong asymptotic flatness in Section G.1.

### The development $`\mathcal N`$

Let $`\mathcal N`$ be the union of the future side of $`\Sigma_{\rm ext}`$ in $`\mathcal W`$, the set $`\mathcal R\cap\{u\lt h,v\lt 1\}`$, and the future domain of dependence in $`\mathcal O`$ of the open annular region $`\{t=t_*,\ \sigma-\epsilon_0/2\lt y\lt \sigma+\epsilon\}`$. The outer edge of the last piece is $`C`$. By the choice of $`h`$, this piece contains the inner side of $`C\cap\{0\lt u\lt h\}`$, so the union contains a neighbourhood of $`C\cap\{u\lt h\}`$ on both sides; $`C\cap\{u\ge h\}`$ does not belong to it. We check that $`\Sigma_*`$ is a Cauchy surface of $`\mathcal N`$.

- Going to the past from a physical point $`z`$ of $`\mathcal R`$, neither $`u`$ nor $`v`$ increases. The curve is confined to the compact set $`u\le u_z\lt h,\ v\le v_z\lt 1`$, and therefore enters $`\mathcal O`$ through $`C`$ or enters $`\mathcal W`$ through $`H`$.
- After entering $`\mathcal O`$ it reaches the annular region, by the definition of the domain of dependence.
- Going to the past in $`\mathcal W`$, $`z`$ does not increase and $`\tau`$ does not decrease. The surface $`\Sigma_{\rm ext}`$ is a graph $`\tau=\tau_\Sigma(z,\omega)`$ with $`\tau_\Sigma=0`$ only at $`z=0`$, so the part $`z\le z_1`$ below the graph is relatively compact, and the curve must meet $`\Sigma_{\rm ext}`$. Once it has passed $`\tau=b`$ it does not return; there one uses $`\xi'`$ instead, with the same argument.

The boundary $`\mathscr I`$ is formed by the side $`v=1`$ of $`\mathcal R`$ and the side $`\xi=0`$ of $`\mathcal W`$, which join smoothly at $`S_\infty`$. This proves the lemma. $`\square`$

## G.6. One complete Cauchy development

The initial surface $`\Sigma_*`$ of $`\mathcal N`$ meets $`J`$ and is not the physical initial surface. For the physical initial surface, we attach the inner ball of $`\mathcal U`$ instead, on the annular region between $`S_*`$ and $`S`$.

### The inner ball

Both $`E`$ and $`\mathcal O`$ lie in the band around the cone and outside it, where the radial planes are timelike in the true metric. On $`E\cup\mathcal O`$ take a future timelike field $`Z=\partial_t+z(t,y,\omega)\partial_y`$ with fixed angle, extend it to a timelike field on all of $`\mathcal U`$, and project along it to obtain $`\pi:\mathcal U\to B`$. From points of $`E`$ the orbits of $`-Z`$ always reach the wall. Orbits with the same angular label do not intersect in the $`(t,y)`$ plane. Hence, among the orbits through $`t=t_*`$ that reach the wall to the past, a larger value of $`y`$ at $`t=t_*`$ corresponds to a larger value of $`r_e`$ at the wall.

Take the compact annular region $`K=\{t=t_*,\ \sigma+\epsilon/2\le y\le\sigma+2\epsilon\}\subset E`$ and denote its inner boundary by $`S'`$. In the rear cylinder $`t`$ increases to the future, and the rear cylinder does not return to the front cylinder; hence no two distinct points of $`\{t=t_*\}\cap E`$ are causally related in $`\mathcal U`$. The image $`\pi(S')`$ is an embedded sphere in $`B\simeq\mathbb R^3`$. The set $`\{t=t_*,\,y\gt \sigma+\epsilon/2\}`$ and the wall further out project onto a connected open subset of $`B\setminus\pi(S')`$. This subset is relatively closed in $`B\setminus\pi(S')`$, and it approaches $`\partial B`$ as $`r_e\uparrow R`$, because only the time $`T_f-t\to0`$ remains in the front cylinder. It is therefore the outer component. Denote the inner component by $`\beta`$; it is relatively compact in $`B`$. A point of $`E`$ whose $`Z`$ orbit passes through $`t=t_*`$ at some $`y\lt \sigma+\epsilon/2`$ projects into $`\beta`$.

By [Bernal–Sánchez, Theorem 1.1](https://arxiv.org/abs/gr-qc/0512095), there is a smooth spacelike Cauchy surface $`\Sigma_S\supset K`$. Let $`B_{\rm in}=\Sigma_S\cap\pi^{-1}(\bar\beta)`$; it is a closed three-ball with boundary $`S'`$.

**Lemma G.2.** Let $`p\in\mathcal U`$ with $`\pi(p)\in\beta`$. If $`p\notin J^+(S')`$, then $`J^-(p)\cap\Sigma_S\subset B_{\rm in}`$. If $`p\notin J^-(S')`$, then $`J^+(p)\cap\Sigma_S\subset B_{\rm in}`$.

**Proof.** We prove only the first statement. Suppose that a causal curve going to the past from $`p`$ leaves $`\pi^{-1}(\beta)`$ before or at the moment when it meets $`\Sigma_S`$. Then the point $`e`$ where it first leaves lies on the $`Z`$ orbit of some $`s'\in S'`$. The point $`e`$ cannot be $`s'`$ or later than $`s'`$, since otherwise $`s'\le e\le p`$. Hence $`e\ll s'`$, so $`e`$ already lies in the past of $`\Sigma_S`$, and the curve crossed $`\Sigma_S`$ inside $`\pi^{-1}(\beta)`$ before reaching $`e`$. A causal curve meets $`\Sigma_S`$ at most once. $`\square`$

### The initial surface and the two developments

Several times below we place the development of an open subset of the initial surface inside the whole maximal development.

**Lemma G.3.** Let $`\mathcal M`$ be the maximal globally hyperbolic development of the smooth vacuum initial data on $`\Sigma_0`$, let $`G'\subset\Sigma_0`$ be open, and let $`\mathcal Q`$ be a globally hyperbolic vacuum development of the same data on $`G'`$. Then $`\mathcal Q`$ embeds isometrically into $`\mathcal M`$, with the identity on $`G'`$.

**Proof.** We may assume that $`\mathcal Q`$ is the maximal development of $`G'`$, so that $`D_{\mathcal M}(G')\subset\mathcal Q`$. Glue $`\mathcal M`$ and $`\mathcal Q`$ along $`D_{\mathcal M}(G')`$. If the result is not Hausdorff, there are $`x_n\in D_{\mathcal M}(G')`$ which converge in $`\mathcal M`$ to some $`x\notin D_{\mathcal M}(G')`$ and also have a limit in $`\mathcal Q`$. Suppose that $`x`$ does not lie to the past of the initial surface; the other case is the same. Then $`J^-(x)\cap\Sigma_0`$ contains a point $`a\notin G'`$. Take a past causal geodesic from $`x`$ to $`a`$ and move its initial tangent continuously to $`x_n`$. The resulting geodesics meet $`\Sigma_0`$ at points $`a_n\to a`$, and $`a_n\in G'`$ (if $`x=a`$, use short timelike geodesics instead). But $`x_n`$ converges in $`\mathcal Q`$, so $`J^\pm(x_n)\cap G'`$ stays in a compact subset of $`G'`$, a contradiction. (If $`x=a\in\Sigma_0`$ and the $`x_n`$ approach from the past, pass to a subsequence and use $`J^+(x_n)\cap G'`$.) Now consider an inextendible causal curve in the glued spacetime. Each connected component of its intersection with $`\mathcal M`$ or $`\mathcal Q`$ crosses $`\Sigma_0`$ or $`G'`$, respectively, exactly once. The overlap of two adjacent components is inextendible in $`D_{\mathcal M}(G')`$ and also crosses $`G'`$, so all these intersection points coincide. Thus $`\Sigma_0`$ is a Cauchy surface of the glued spacetime, which by maximality is $`\mathcal M`$. $`\square`$

Let $`G=B_{\rm in}\cup(K\cap\{y\lt \sigma+\epsilon\})`$ and

```math
\Sigma_0=G\cup\Sigma_{\rm ext}\simeq\mathbb R^3 .
```

It is smooth, complete and one-ended, and satisfies the vacuum constraints and (G.15). Let $`\mathcal M`$ be its smooth maximal globally hyperbolic development. The set $`P=D_{\mathcal U}(G)`$ is an open globally hyperbolic vacuum region with Cauchy surface $`G`$, and $`P\subset\mathcal M`$ by Lemma G.3. The set $`P`$ is causally convex in both $`\mathcal U`$ and $`\mathcal M`$. Indeed, let a causal curve be inextendible in both directions. Each connected component of its intersection with $`P`$ is inextendible in $`P`$ and therefore crosses $`G`$. Since $`G`$ is an open piece of a Cauchy surface of the whole spacetime, the curve crosses it at most once, so there is at most one component. Hence, for two points of $`P`$, the causal diamond, its volume and the maximal proper time are the same in the two spacetimes.

Let $`J'=J^+_{\bar{\mathcal N}}(J\cap\Sigma_*)`$. Future causal curves starting on $`\mathscr I`$ do not return to $`\mathcal N`$. The past of a point of $`\mathcal N`$ meets $`\Sigma_*`$ in a compact set, locally uniformly, so $`J'\cap\mathcal N`$ is closed in $`\mathcal N`$.

**Lemma G.4.** (i) $`\mathcal N\setminus J'`$ embeds naturally and isometrically into $`\mathcal M`$. (ii) Let $`b\in\partial J'\cap\mathcal N`$. For every sufficiently large $`i`$, $`b`$ has a neighbourhood $`V_i`$ such that every $`z\in V_i\setminus J'`$ satisfies $`q_i\ll z`$ in $`\mathcal M`$.

**Proof.** (i) Let $`z\in\mathcal N\setminus J'`$. Then $`X=J^-(z)\cap\Sigma_*`$ is compact and disjoint from $`J`$. Take a compact region $`K_X\supset K`$ with smooth boundary in $`E\cap\{t=t_*\}`$ whose interior contains $`X\cap\{y\le\sigma+\epsilon\}`$. The same theorem gives a Cauchy surface $`\Sigma_S^X\supset K_X`$ of $`\mathcal U`$. Using it in place of $`\Sigma_S`$ we obtain $`G^X`$ and $`\Sigma_0^X=G^X\cup\Sigma_{\rm ext}`$. The points of $`G^X\cap\pi^{-1}(\beta)`$ lie, together with $`S'`$, on one surface no two distinct points of which are causally related, so by Lemma G.2 they lie in $`D_{\mathcal U}(G)`$. Interchanging the two surfaces gives $`D_{\mathcal U}(G^X)=P`$. Hence $`\Sigma_0^X`$ and $`\Sigma_0`$ differ only inside $`P`$, and the inner parts of both are Cauchy surfaces of $`P`$. An inextendible causal curve in $`\mathcal M`$ meets $`\Sigma_0`$ exactly once; if the intersection point lies on $`G`$, the part of the curve in $`P`$ meets $`G^X`$ exactly once. So $`\Sigma_0^X`$ is also a Cauchy surface of $`\mathcal M`$, and $`\mathcal M`$ is also its maximal development. The surfaces $`\Sigma_0^X`$ and $`\Sigma_*`$ have the common open piece $`(\mathop{\mathrm{int}}\nolimits K_X\cap\{y\lt \sigma+\epsilon\})\cup\Sigma_{\rm ext}`$, and $`z`$ lies in its future domain of dependence. Add a thin past collar to this domain of dependence; by Lemma G.3 it embeds into $`\mathcal M`$. Finitely many sets $`X`$ can be treated with one common $`K_X`$, so by uniqueness the embeddings agree on overlaps. Letting $`K_X`$ increase and exhaust the corresponding part of $`E\cap\{t=t_*\}`$, we obtain the required embedding.

(ii) Take $`a\in J\cap\Sigma_*`$ with $`a\le b`$. We first show that $`a\in\partial J`$. Otherwise $`a`$ lies in the interior of $`J`$. Take $`a'\ll a`$ slightly earlier. All points near $`b`$ lie in $`I^+(a')`$, and the curves from $`a'`$ to them cross $`\Sigma_*`$ in a small neighbourhood of $`a`$, at a point of $`J`$. Then a whole neighbourhood of $`b`$ lies in $`J'`$, a contradiction. On the $`Z`$ orbit of $`a`$ take a slightly earlier point $`a^-`$. Then $`a^-\in E`$, since otherwise $`a\in I^+(a^-)`$ would lie in the interior of $`J`$. By the reception property in Section G.2, $`q_i\ll a^-`$ in $`\mathcal U`$ when $`a^-`$ is sufficiently close to $`a`$. Continued in $`\mathcal O`$, the orbit of $`a^-`$ passes through $`t=t_*`$ at $`a`$, where $`y\le\sigma`$; the projection $`\pi`$ is used only at $`a^-`$. If $`\pi(a^-)`$ were in $`\pi(S')`$ or in the outer component, then by uniqueness of orbits the orbit of $`a^-`$ would reach $`t=t_*`$ at a point of $`E`$ with $`y\ge\sigma+\epsilon/2`$ and not at $`a\in J`$. Hence $`\pi(a^-)\in\beta`$. Moreover $`t(a^-)\lt t_*`$, and all causal curves from $`a^-`$ to $`t=t_*`$ arrive near $`a`$ and do not reach $`S'`$, so $`a^-\notin J^\pm(S')`$. By Lemma G.2, $`a^-\in P`$.

The timelike curve formed by joining the points of the chain (G.6) is future inextendible in $`\mathcal U`$; otherwise its endpoint would be a common future event, contradicting (G.4). Hence for sufficiently large $`i`$ we have $`p_i,q_i\in J^+(\Sigma_S)`$ and $`J^-(q_i)\cap\Sigma_S\subset J^-(a^-)\cap\Sigma_S\subset B_{\rm in}`$, that is, $`p_i,q_i\in P`$. Therefore $`q_i\ll a^-`$ holds in $`\mathcal M`$.

Finally, $`a^-\ll a\le b`$, so $`a^-\ll z`$ for all $`z`$ near $`b`$. Let $`z\notin J'`$. The timelike curve joining $`a^-`$ to $`z`$ crosses $`\Sigma_*`$ at a point $`c`$, where $`c`$ is close to $`a`$ and $`c\notin J`$. Thus $`c\in E`$. The set $`E`$ is closed under passing to the past. By Lemma G.2, $`c\in P`$, and by causal convexity the first part of the curve lies in $`P\subset\mathcal M`$. The second part lies in $`\mathcal N\setminus J'\subset\mathcal M`$. Hence $`q_i\ll a^-\ll z`$ in $`\mathcal M`$. $`\square`$

## G.7. The maximal affine lifetime of the transversal null geodesics

The set $`J\cap\Sigma_*`$ lies in $`y\le\sigma`$. Going to the past from points of $`\mathcal W`$ one reaches only $`\Sigma_{\rm ext}`$, so $`\mathcal W\cap J'=\varnothing`$; in particular $`\mathcal C\subset\mathcal N\setminus J'\subset\mathcal M`$. On the other hand $`z_*\in J\cap\Sigma_*`$, and by (G.14) the point $`e_1=(u_1,1,\omega_0)`$ of null infinity has a neighbourhood in $`\bar{\mathcal N}`$ which is contained in $`J'`$.

Take the generator $`p`$ of $`\mathcal C`$ whose endpoint at infinity lies on the same generator of $`\mathscr I`$ as $`e_1`$. Take a smooth conformal factor $`\Omega`$ of $`\bar{\mathcal N}`$ with $`\Omega=\xi`$ on $`\mathcal C`$, where $`\xi`$ is the $`\xi'`$ of Section G.5. Let $`D_e=-\partial_\xi`$ be the conformal affine tangent on $`\mathcal C`$ and $`L=\xi^2D_e`$ the physical affine tangent; at $`p(s)`$ we have $`\xi=1/s`$. Let $`\underline L`$ be any future-directed transversal null field that is parallel along $`\mathcal C`$ with respect to the physical connection. Then $`\widetilde g(L,\underline L)`$ is a negative constant along the generator. We multiply by a constant to make it $`-1`$; this changes only the constants below. Let $`n_e`$ be the conformal transversal null direction with $`g(n_e,D_e)=-1`$, and let $`e_i`$ be a screen frame. Then

```math
\underline L=n_e+X^i e_i+\tfrac12|X|^2D_e,\qquad
                   \partial_\xi X=\xi^{-1}X+\mathsf A X+\mathsf b,\qquad
                   |X|\lesssim\xi(1+|\log\xi|).
\qquad\text{(G.18)}
```

The equation is the screen component of $`\widetilde\nabla_{\partial_\xi}\underline L=0`$; we used that $`\Omega=\xi`$ and $`e_i\Omega=0`$ on $`\mathcal C`$, and $`\mathsf A,\mathsf b`$ are smooth.

Extend $`g`$ smoothly a little beyond $`\mathscr I`$. Let $`\gamma_\xi`$ be the conformally affine null geodesic from $`p(1/\xi)`$ with initial tangent $`\underline L`$ and parameter $`\varsigma\ge0`$. As $`\xi\to0`$ we have $`X\to0`$, and $`\gamma_\xi`$ tends, uniformly for bounded parameters, to the generator $`\gamma_0`$ of $`\mathscr I`$ through the endpoint of $`p`$. Let $`\gamma_0(\varsigma_1)=e_1`$.

**Along $`\gamma_\xi`$, $`\Omega`$ is comparable to $`\xi`$.** Regard the geodesic as a smooth function of $`\xi`$ and $`X`$, and consider the variation fields $`W`$ at $`\xi=0,X=0`$. On $`\mathscr I`$ the vectors $`\gamma_0'`$ and $`\nabla\Omega`$ are parallel, so $`d\Omega(W)=c(\varsigma)\,g(\gamma_0',W)`$ with $`c\ne0`$. All curves of the variation are null geodesics, so $`g(\gamma_0',W)`$ is constant along $`\gamma_0`$. For the variation in $`\xi`$ this constant is non-zero, because $`d\Omega(\partial_\xi)=1`$ at $`\varsigma=0`$. For the variation in $`X^i`$ we have $`W(0)=0`$, and the constant is zero. Hence

```math
\Omega(\gamma_\xi(\varsigma))=\xi\,G(\varsigma)+O(\xi^2+|X|^2)
        =\xi\,(G(\varsigma)+o(1)),\qquad G\ge c_0\gt 0\quad(0\le\varsigma\le\varsigma_1).
\qquad\text{(G.19)}
```

Here $`|X|^2\lesssim\xi^2(1+|\log\xi|)^2=o(\xi)`$. So for small $`\xi`$ the curve $`\gamma_\xi`$ remains in the physical region $`\Omega\gt 0`$ on $`[0,\varsigma_1]`$.

**Lifetime.** The physical affine tangent is $`(\Omega/\xi)^2\gamma_\xi'`$, whose initial value is exactly $`\underline L`$. By (G.19) the physical affine length up to the parameter $`\varsigma_1`$ is at most

```math
\int_0^{\varsigma_1}\frac{\xi^2}{\Omega(\gamma_\xi)^2}\,d\varsigma
                    \le\frac{4\varsigma_1}{c_0^2}.
\qquad\text{(G.20)}
```

For small $`\xi`$ the point $`\gamma_\xi(\varsigma_1)`$ is close to $`e_1`$ and lies in $`J'`$. The curve $`\gamma_\xi`$ starts outside $`J'`$; let $`b=\gamma_\xi(\varsigma_b)`$ be the first point at which it reaches $`J'`$, so that $`b\in\partial J'\cap\mathcal N`$. Before that, $`\gamma_\xi`$ lies in $`\mathcal N\setminus J'\subset\mathcal M`$. By Lemma G.4(ii), for every sufficiently large $`i`$ there is $`\varsigma_i\lt \varsigma_b`$ such that $`q_i\ll\gamma_\xi(\varsigma_i)`$ in $`\mathcal M`$.

Suppose that the affine lifetime of this geodesic in $`\mathcal M`$ exceeds the value corresponding to $`\varsigma_b`$, and let $`z\in\mathcal M`$ be the point at that parameter. For every sufficiently large $`i`$ we have $`q_i\ll\gamma_\xi(\varsigma_i)\le z`$, so $`z`$ is a common future event of an entire tail of the chain (G.6). The spacetime $`\mathcal M`$ is globally hyperbolic and smooth, and for the diamonds of the tail $`b(p_i,q_i)`$ has the same value in $`\mathcal M`$ as in $`\mathcal U`$. Then (G.4) contradicts (G.6). Hence $`A(p(1/\xi))`$ does not exceed the right-hand side of (G.20), uniformly for all small $`\xi`$. This proves Theorem G. $`\square`$

The argument gives incompleteness of future null infinity in the global sense. It does not assert that the curvature blows up along the receiving light rays themselves, nor does it exclude extensions that give up global hyperbolicity. $`C^\infty`$ data are of course also $`C^2`$ data. The criterion based on small causal diamonds remains valid in $`C^2`$ globally hyperbolic extensions that preserve the same Cauchy surface; this is a different question from uniqueness among developments of arbitrarily low regularity. A single example does not by itself decide the generic statement of weak cosmic censorship.
