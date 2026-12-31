# C. Conservative corrections with prescribed support

In this section we construct, in the auxiliary inner region of the rear cylinder, a right inverse of the divergence operator $`L_*`$ which preserves supports, is causal in time, and maps $`L^2`$ to $`H^1`$. For the true metric we then derive an exact Bianchi identity and the propagation of the gauge condition. We use the radial constraint of Section B.1, the slices of Section B.6, the references $`b_*`$, $`D_0`$, $`D_*`$ of Section B.7, the interior pulses of Sections D.4–D.5, and the separation of supports in Section G.2.

On the rear cylinder we use the spherically symmetric physical reference $`m=e^{2t}b_*`$ of Section B.7. We construct a right inverse of

```math
L_*D=e^{2t}\nabla_m^a(\mathfrak t_m D)_{a\nu} .
```

Here $`D`$ is a covariant symmetric two-tensor and $`\mathfrak t_m`$ denotes the trace reversal. We also explain how this fixed right inverse yields the correct Bianchi identity on the true metric. Causal in time means here that only the input up to the present time is read. On earlier slices the whole inner annulus may be read. The distance to the actual null cone is controlled separately in Section G.2.

## C.1. The three obstructions on a spatial slice

In the spherical coordinates normalised in Section B.6 let $`r`$ denote the radial label. The function $`y`$ is increasing and vanishes on the reference cone. Take

```math
\mathcal A_t=\{r\ge r_{\rm in}(t),\quad y\le-\rho(t)\},
                         \qquad \rho=N^{-1/4}.
```

The inner wall lies in the flat vacuum core of Section B.7, at a sufficiently small positive radius. When the stage changes, the inner wall is moved slowly within the common frozen band. A small shell $`[r_1,r_2]`$ is fixed which always lies between the two walls, and the inner radius is reduced if necessary. The annulus may be replaced by a ball, in which case there is no inner wall. In a strong-field stage $`\mathcal A_t`$ contains the frozen sphere at which matter first appears, together with a short interval on either side of it, and the threshold for $`N`$ is taken sufficiently large. The starting stage is treated separately.

Let $`Y`$ be a spacetime vector and $`B`$ an endomorphism of the spacetime tangent space that is skew-adjoint with respect to $`m`$. For $`U`$ tangent to the spatial slice we consider the Killing prolongation connection

```math
\nabla_UY=BU,\qquad \nabla_U B=R_m(U,Y).
\qquad\text{(C.1)}
```

**Lemma C.1.** Consider a $`t`$-slice of a frozen profile, and on it a connected open annular band which contains the sphere where matter first appears, together with small neighbourhoods on both sides of it. Then the parallel sections of (C.1) on this band are spanned exactly by the jets of the three rotation fields. The same is true for every actual spherically symmetric reference that is sufficiently close.

**Proof.** Commuting the second equation for two spatial tangent vectors $`U,W`$ and using the differential Bianchi identity we get

```math
(\nabla_Y R_m)(U,W)+[R_m(U,W),B]+R_m(BU,W)+R_m(U,BW)=0 .
```

Take $`U,W`$ to be orthogonal unit angular vectors, apply this to $`W`$ and contract with $`U`$. For a spherically symmetric warped product the curvature components with three angular indices and one index of the quotient vanish, and a skew-adjoint rotation within the angular plane does not change the sectional curvature. Hence $`Y\kappa=0`$, where, with $`R`$ the area radius,

```math
\kappa=\frac{1-|\nabla R|_m^2}{R^2}=e^{-2\tau}q(x),\qquad
                 x=R/V,\quad \tau=\log V,\quad q=(1-h)/x^2 .
```

This contraction uses only two differentiations within the slice.

Let $`x_0`$ be the radius outside the flat core at which matter first appears. In the flat core $`x=e^{-z}\sinh z=(1-e^{-2z})/2`$, so $`0\lt x_0\lt 1/2`$. By the relation $`[x(1-h)]'=hM_0+M_2`$ from (B.1), and since the angular window is smooth and of positive width, $`q`$ vanishes to infinite order at $`x_0`$ and is strictly positive immediately to its right. Along every radius in the slice $`q'(x)Yx=2q(x)Y\tau`$. If $`Yx`$ were nonzero at $`x_0`$ or had only a simple zero there, then $`|(\log q)'|\le C/(x-x_0)`$ on the right. Integration would give $`q\ge c(x-x_0)^C`$, a contradiction. Therefore

```math
Yx=0,\qquad \partial_x|_{t,\omega}(Yx)=0
                                     \quad\text{at }x_0 .
\qquad\text{(C.2)}
```

On the flat side take the inertial coordinates $`T=V-R,\ \mathbf X=R\omega`$. By (C.1), $`B`$ is constant, and $`Y-B(T,\mathbf X)`$ is also constant along the slice. Hence

```math
YT=a^0+\beta\cdot\mathbf X,\qquad
 Y\mathbf X=\mathbf a+T\beta+\Omega\mathbf X,\qquad \Omega^t=-\Omega.
```

Then $`Yx=V^{-1}((1-x)\omega\cdot\mathbf a-xa^0)+(1-2x)\omega\cdot\beta`$. On the frozen slices of Section B.6 we have $`V=C_t/f(x)`$, so $`V'/V=b_1(x)`$. From (C.2) we first get $`a^0=0,\ \mathbf a=-V_0(1-2x_0)\beta/(1-x_0)`$, and then

```math
[(1-2x_0)b_1(x_0)-(1-x_0)^{-1}]\omega\cdot\beta=0 .
```

Since $`0\lt b_1(x)\le(1-x)^{-1}`$ for $`0\lt x\lt 1/2`$, the bracket is strictly negative, and $`\mathbf a=\beta=0`$. Only the rotations remain. In other words, exactly seven dimensions of the ten-dimensional space of initial values are excluded. Uniqueness along paths in the slice gives the conclusion on the whole band.

Fix an anchor point. The common fixed space of the parallel transports along closed loops is the space of initial values of the parallel sections on the slice, because such values have a path-independent extension. We can therefore choose finitely many closed loops in the slice for which the stacked matrix of the transports minus the identity has rank seven. Under a small displacement of the anchor point and a small $`C^2`$ perturbation of the spacetime some $`7\times7`$ minor remains nonzero, while spherical symmetry preserves the three rotations. So the rank is still seven. For compact families we take a finite cover. All constants are computed after the current constant physical scale has been removed. $`\square`$

## C.2. Construction of the right inverse

Write $`dV_{b_*}=v(t,r)\,dt\,dr\,d\omega`$ and
$`A^{\mu\nu}=\sqrt{|\det m|}(\mathfrak t_m D)^{\mu\nu}`$. Then $`L_*D=f`$ is equivalent to

```math
\partial_\mu A^{\mu\nu}+\Gamma_m^\nu{}_{\mu\lambda}A^{\mu\lambda}
                   =F^\nu=\sqrt{|\det b_*|}\,b_*^{\nu\alpha}f_\alpha .
\qquad\text{(C.3)}
```

Returning to $`D`$ involves only algebraic operations with $`b_*`$. Testing with $`mY`$ gives the weak form

```math
\int e^{2t} f(Y)dV_{b_*}=-\int A:E,\qquad
                             E=\tfrac12\mathcal L_Ym .
\qquad\text{(C.4)}
```

### Integration near the diagonal

At every source point $`z`$ we choose an open cone of future timelike initial velocities $`V=(1,w)`$. Near a wall they point strictly into the annulus, with a fixed positive margin of the radial velocity relative to the wall. The outer wall moves with speed $`O_i(\rho|\partial_t\log N|)`$, and in a fixed band near the cone strictly inward velocities are available. The inner wall lies in the flat core, and there we choose strictly outward velocities. In between we use a finite cover, and the partition is made only on a fixed width. Take a weight $`a(z,w)`$ on the velocities which depends linearly on $`F(z)`$ and satisfies $`\int V a\,dw=F(z)`$. For example, one can use a smooth nonnegative weight $`\chi`$ on a small cone of velocities and take $`\chi V^t(\int\chi V V^t)^{-1}F`$. The Gram matrix is invertible because the set of directions is open.

Let $`X(z,w,u)`$ be the corresponding affinely parametrised geodesic, let $`\chi_0=1`$ on $`[0,u_0]`$ and $`\chi_0=0`$ on $`[2u_0,\infty)`$, and take

```math
A_1^{\mu\nu}=\iiint\chi_0(u)a(z,w)\dot X^\mu\dot X^\nu
                                      \delta_{X(z,w,u)}\,du\,dw\,dz.
```

Pair this with a test one-form and integrate by parts in $`u`$. The connection terms cancel by the geodesic equation, and $`u=0`$ gives $`F`$. Returning to a covariant tensor we get

```math
L_*R_1f=f-Sf .
\qquad\text{(C.5)}
```

In the error kernel $`-\chi_0'\dot X`$ takes the place of $`\chi_0\dot X\dot X`$. Since $`X=z+u(1,w)+O_i(u^2)`$, for $`u_0`$ small enough the Jacobian of $`(u,w)\mapsto X`$ is $`u^3`$ times a nonzero smooth factor, time increases strictly, the segments near a wall keep their relative velocity, and the segments far from the walls do not touch them. Hence $`R_1`$ preserves the support condition. The operator $`S`$ has a smooth kernel with a strictly positive delay, and its image stays at a fixed positive distance from both walls. Within a fixed stage the constants do not depend on $`N`$. At the junction of two stages one can use the smaller of the two adjacent short lengths. The kernels can be defined smoothly on a slightly larger source region. In the estimates the input is extended by zero outside the annulus, and the kernels are not cut off sharply.

### Correction of the smooth error slice by slice

First let $`g`$ be smooth, with support at a positive distance from the two walls, and suppose that at every time

```math
\int g(K_l)v\,dr\,d\omega=0,\qquad l=1,2,3,
```

where $`K_l`$ are the three standard rotations. For an arbitrary test field $`Y`$ take $`B=(\nabla Y)_{\rm skew}`$. Along every path in the slice, $`jY=(Y,B)`$ satisfies (C.1) with the two additional inhomogeneous terms

```math
E^\sharp U,\qquad
 m(\text{second term}(W),Z)=(\nabla_W E)(U,Z)-(\nabla_Z E)(U,W).
```

This follows by directly commuting two derivatives, and $`W,Z`$ may have time components. Integrate along the finitely many closed loops of Lemma C.1 and use the left inverse of the rank-seven matrix on a complement of the jets of rotations. This expresses $`jY(z)`$ at the anchor point $`z`$ as a linear combination of jets of rotations plus weighted integrals of $`E,\nabla E`$ along the loops. Then transport along a path to the endpoint $`x'`$. The homogeneous part becomes $`jK_l(x')`$ with the same coefficients. We use the same average over anchor points for every target ball. The homogeneous coefficients therefore do not depend on $`x'`$, and they disappear after pairing with $`g`$.

More precisely, in Cartesian coordinates on the slice we average the anchor point over a small ball with a smooth normalised density, and the loops are translated with the anchor point. For every small target ball we fix a path from $`z_0`$ to $`x'_0`$ and add $`(1-\theta)(z-z_0)+\theta(x'-x'_0)`$, $`0\le\theta\le1`$. On the first half of the path we change variables in the anchor point, and on the second half in the endpoint. The Jacobians are $`(1-\theta)^3`$ and $`\theta^3`$ respectively, and they are bounded below there. A finite partition covers the admissible support of $`g`$, and the paths and their small perturbations stay inside the annulus with a margin. Hence the slice integral on the left of (C.4) is the pairing of $`E,\nabla E`$ with two smooth compactly supported densities that depend linearly on $`g`$. If the prolongation formula is expressed through $`e^{-2t}E,e^{-2t}\nabla E`$, the scale factor cancels against that in (C.4). Different neighbourhoods on which the rank condition holds can be combined by a partition in time applied to these two densities. Now integrate over spacetime, integrate by parts once in the term with $`\nabla E`$, and take the negative of the resulting coefficient of $`E`$ as $`A`$. By (C.3) we obtain

```math
L_*\mathcal Cg=g .
\qquad\text{(C.6)}
```

The operator $`\mathcal C`$ reads only $`g,\partial_t g`$ at the present time and finitely many jets of the reference, and it does not enlarge the support in time. It is applied only to the smooth error. Averaging over $`O(3)`$ makes it equivariant.

### The three rotational moments

Take $`\psi\in C_c^\infty((r_1,r_2))`$ with $`\int\psi\,dr=1`$, and let $`\eta`$ be the metric of the unit sphere. In a strong-field stage let first $`G=Sf`$ and take

```math
\begin{split}
    p_{l,A}&=\frac{3}{8\pi}\frac{\psi(r)}{v}\eta_{AB}K_l^B,
                         \qquad p_{l,t}=p_{l,r}=0,\\ 
    m_l(t)&=\int G(K_l)v\,dr\,d\omega,\qquad G_0=G-\sum_l m_l p_l,\\ 
    Z_l(t)&=\int_{-\infty}^t e^{-2(t-s)}m_l(s)\,ds .
 \end{split}
\qquad\text{(C.7)}
```

Since $`\int\eta(K_l,K_j)d\omega=(8\pi/3)\delta_{lj}`$, (C.6) applies to $`G_0`$. Define a trace-free symmetric tensor $`T`$ whose pure blocks vanish and whose only components are

```math
T_{aA}=\frac{3}{8\pi}\frac{(b_*)_{at}}{v}\psi(r)
                     \sum_l Z_l(t)\eta_{AB}K_l^B,\qquad a=t,r .
```

Raising the first index gives $`T^r{}_A=0`$ and $`\sqrt{|\det m|}T^t{}_A=(3/8\pi)e^{2t}\sqrt{\det\eta}\,\psi\sum_l Z_l\eta_{AB}K_l^B`$. In the divergence $`(\partial_\nu m_{\alpha\beta})T^{\alpha\beta}=0`$, and the components in the quotient directions vanish because rotations of the sphere are divergence-free. Hence $`Z_l'+2Z_l=m_l`$ gives $`L_*T=\sum_l m_l p_l`$. This includes the case in which the reference has a cross term in $`dt\,dr`$ and a radial drift. Take

```math
\mathcal Rf=R_1 f+\mathcal C G_0+T .
\qquad\text{(C.8)}
```

By (C.5)–(C.7), $`L_*\mathcal Rf=f`$.

During the flat stage and the finite stage in which matter is gradually switched on there may be more Killing fields. Take a smooth weight $`\lambda`$ in time which is zero until rank seven holds with a margin and becomes one after the strong-field stage has been entered. In (C.8) replace $`R_1f`$ by $`R_1F_1`$, and in (C.7) use instead

```math
F_1=(I-(1-\lambda)S)^{-1}f,\qquad G=\lambda S F_1 .
```

In the finite starting stage $`S`$ has a positive lower bound for its delay, so the expansion has only finitely many terms. The identity $`F_1-S F_1=f-G`$ ensures that the right inverse is exact. After the switch only the three real numbers in (C.7) are needed, apart from the recent input over a fixed length.

Suppose that within one strong-field stage $`f`$ has compact support in time and $`\int e^{2t} f(K_l)dV_{b_*}=0`$. Since $`R_1 f`$ has compact support in time, (C.4) gives $`\int e^{2t}m_l(t)dt=0`$. Hence $`Z_l`$ also vanishes once $`G`$ has ended. If the length of the short kernels is smaller than the reserved gap, this gives the correction with compact support in time that is needed in Section D.4. For a template $`d`$ already supported in the inner annulus, $`d-\mathcal R L_*d`$ is a conserved template of the same kind, and the three moment conditions hold automatically. If the full inner ball is used, we take Cartesian coordinates near the axis and allow the paths to cross it. The rank is still provided by the same small annulus. For an input supported at distance at least $`\delta`$ from the cone, the directions near the wall can be chosen to keep this distance (when $`\delta`$ is small enough), and the delayed term is supported in a fixed inner ball. The constants do not diverge as $`\delta\downarrow0`$.

## C.3. Mapping estimates

In a fixed coordinate chart the short-range kernel can be written as

```math
R_1 f(t,x)=\int_0^\infty A_{t,h} f(t-h)\,dh,\qquad
 A_{t,h}u(x)=\int k(t,x,h,w)u(x-hw)\,dw .
```

The function $`k`$ has uniformly compact support in $`w,h`$ and is smooth up to $`h=0`$ from the right. This is seen by passing from the affine parameter to the time difference, and then from the initial velocity to the spatial displacement divided by the time difference. The time derivative contains a single term at the present time,

```math
\partial_tR_1 f=A_{t,0}f(t)+
                     \int_0^\infty[(\partial_t+\partial_h)A_{t,h}]f(t-h)dh .
```

Here $`A_{t,0}`$ is multiplication by a smooth function. Write $`I_j=[j,j+1]`$, and let $`P_B`$, $`B\ge1`$, denote the dyadic spatial frequency bands. For $`2\le p\le\infty,\ q=2,\infty`$ and any prescribed $`M`$,

```math
\begin{split}
 B\|P_B R_1 f\|_{L_t^qL_x^p(I_j)}
     +\|P_B\partial_{t,x}R_1 f\|_{L_t^qL_x^p(I_j)}
 \le C_{j,M}\sum_{j-C\le k\le j}\sum_{B'}
    \min(B/B',B'/B)^M\|P_{B'}f\|_{L_t^qL_x^p(I_k)}.
 \end{split}
\qquad\text{(C.9)}
```

Indeed, on input frequencies $`B'`$ the symbol is $`\int k e^{-ihw\cdot\xi}dw`$. Its frequency derivatives at the scale of the band and its derivatives in the slow variables are bounded by $`C_M(1+hB')^{-M}`$, and one spatial derivative or one derivative $`\partial_t+\partial_h`$ costs at most another factor $`C B'`$. The $`L^1`$ bound for the kernel of the band and integration in time give the gain $`1/B'`$. If the bands are not adjacent, the slow variable must carry a frequency $`\gtrsim\max(B,B')`$, and a few more orders of decay give the factor in the ratio of frequencies. For the low block $`B'=1`$ only the compact support in $`h`$ is used. Taking $`p=q=2`$ and summing squares we get $`L^2\to H^1`$. Commuting $`l`$ spacetime derivatives with $`h,w`$ fixed and then using the zeroth-order estimate we get $`H^l\to H^{l+1}`$, at the cost of a fixed number of further derivatives of the reference coefficients. On an incomplete final window we commute in the form with past time shifts. The input before the initial time is zero, and the inner subwindows keep the history already completed.

For the kernel of $`S`$, which has a strict delay, output derivatives can be put on the smooth kernel. The averaging in (C.6) and the single integration by parts preserve this property. In the additional term $`R_1(F_1-f)`$ of the finite starting stage every summand contains a factor $`S`$ and is treated in the same way. For the rotational term the recent history is controlled by $`Z_l'=m_l-2Z_l`$, and input from before the recent window contributes only the homogeneous tail $`T_{\rm far}`$. Hence, with constants that depend only on the respective stages,

```math
\begin{split}
 \|\mathcal R f\|_{H^{l+1}(I_j)}
   &\le C_{j,l}\sum_{k\le j}e^{-2(j-k)}C_{k,l}\|f\|_{H^l(I_k)},\\ 
 \|T_{\rm far}\|_{C^l(I_j)}
   &\le C_{j,l}\sum_{k\le j}e^{-2(j-k)}C_{k,0}\|f\|_{L^2(I_k)}.
 \end{split}
\qquad\text{(C.10)}
```

(C.9) also holds for the full kernel if the sum over time is replaced by the constants at both ends and the exponential kernel of (C.10). In this case one integrates by parts in the input kernel of $`S`$ and in the output kernel of $`T`$ separately. For the old history we decompose according to the input windows, and time derivatives never fall on a sharp cutoff. The constants above do not contain products over all intermediate stages, and the finite starting stage is counted only once.

## C.4. The true divergence and propagation of the gauge

Write $`g=e^{2t}\tilde b=m+h`$. In this subsection $`h`$ is the physical variation. Let

```math
C^m_\nu(g)=g_{\nu\rho}g^{ab}(\Gamma(g)-\Gamma(m))^\rho{}_{ab},\qquad
 B_m(h)_\nu=m^{ab}\vartheta_a(h_{b\nu}-\tfrac12 m_{b\nu}\mathop{\mathrm{tr}}\nolimits_m h).
```

Take the interior pulses $`d_j,W_j`$ of Sections D.4–D.5 and a gauge term $`J`$ given by an integral over the past. It vanishes on the initial surface and will be specified later by the high-frequency equations. Put

```math
\begin{gathered}
 D=D_*+\sum_j u_jd_j,\qquad W=\sum_j u_j W_j,\\ 
 V=B_m(h)+J+W,\qquad F=C^m(g)-V,\\ 
 \mathop{\mathrm{Ric}}\nolimits(g)-(\nabla^m+\vartheta)_{(a}F_{b)}=\mathscr D_{ab},\qquad \mathscr D=D+U .
 \end{gathered}
\qquad\text{(C.11)}
```

On the front side we take $`D=W=U=0`$. For an arbitrary covariant symmetric tensor $`H`$ define

```math
\begin{split}
 (LH)_\nu&=\tilde b^{ab}\left(\nabla^m_aH_{b\nu}
                          -\tfrac12\nabla^m_\nu H_{ab}-V_a H_{b\nu}\right),\\ 
 f+(L-L_*)\mathcal R f&=-LD,\qquad U=\mathcal R f .
 \end{split}
\qquad\text{(C.12)}
```

There is the exact identity

```math
e^{2t}\nabla_g^a(\mathfrak t_g H)_{a\nu}
                       =(LH)_\nu-\tilde b^{ab}F_a H_{b\nu}.
\qquad\text{(C.13)}
```

To see this, replace $`\nabla^g`$ by $`\nabla^m`$. The connection difference acting on the free index cancels the one produced by the trace reversal, and the remaining contraction equals $`C^m(g)`$. Hence the coefficients in (C.12) read only the values of the metric and $`V`$. They contain neither bare derivatives of the metric nor derivatives of $`J`$.

Let $`J=J_c+J_r`$. We only need $`\|e^{-2t}h\|_\infty+\|J_c\|_\infty+|u|+\|J_r\|_{L^\infty_tL^3_x}`$ to be sufficiently small in each stage. By the three-dimensional embedding $`H^1_x\subset L^6_x`$, the norm $`\delta_j`$ of $`L-L_*`$ from $`H^1_{t,x}`$ to $`L^2_{t,x}`$ is small. Let $`C_j\ge1`$ control the low-order constants in (C.10), and let $`Y_j=C_j\|f\|_{L^2(I_j)}`$. Then

```math
Y_j\le C_j\|LD\|_{L^2(I_j)}
                        +C_j^2\delta_j\sum_{k\le j}e^{-2(j-k)}Y_k .
```

For a fixed $`1\lt \sigma\lt 2`$ take $`C_j^2\delta_j\lt (1-e^{-(2-\sigma)})/2`$. After conjugation with $`e^{\sigma(j-k)}`$ the row sums of the nonnegative kernel are less than $`1/2`$. So the Neumann inverse exists, and in the original weight

```math
\|f\|_{L^2(I_j)}+\|U\|_{H^1(I_j)}
        \le C_j'\sum_{k\le j}e^{-\sigma(j-k)} C_k'\|LD\|_{L^2(I_k)} .
\qquad\text{(C.14)}
```

The same estimate is used on every incomplete final window, so causality in time is preserved. Every iteration preserves the support in the inner annulus. Suppose the data and the metric are smooth. When derivatives of any order are commuted, the only term that contains the unknown to the full order is $`(L-L_*)R_1\partial^\alpha f`$. It is absorbed by the same small coefficient, and the others contain input of lower order and smooth kernels. Late times read the old history through the second line of (C.10). Hence neither the right inverse nor the low-order smallness has to be changed as the order increases.

Since $`L\mathscr D=0`$, we take the trace reversal of (C.11) and then its true divergence. By (C.13) this gives a local homogeneous linear wave equation for $`F`$ with principal part $`\Box_gF/2`$. The remaining terms are known coefficients times $`F,\nabla F`$. On the initial surface $`D=W=U=J=0`$. Given the geometric data, the lapse and the shift, we solve $`C^m(g)=B_m(h)`$ for the four normal velocities. In an orthonormal frame adapted to the normal, the principal coefficients of the $`00`$ and $`0i`$ components are $`-1/2`$ and $`-1`$. Since $`F`$ and its tangential derivatives vanish, the four vacuum constraints and the same computation in the normal direction as in (D.8) give $`\nabla_n F=0`$. The same holds for the flat start of a finite truncation. Hence on the corresponding smooth development

```math
F=0,\qquad \mathop{\mathrm{Ric}}\nolimits(g)=\mathscr D,\qquad
                      \nabla_g^a(\mathfrak t_g\mathscr D)_{a\nu}=0.
\qquad\text{(C.15)}
```

Here $`J`$ may depend on the history, since it has been absorbed into $`F`$ as a whole. That the solution is vacuum outside follows from the support of $`\mathscr D`$ and the strict separation in Section G.2. The nonlocal interior source itself is causal only in the sense of time explained above.
