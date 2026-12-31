# E. One-sided right inverse of the constraints on the initial surface and two-cap extension

In this section we prove three things: the constraint operator has a one-sided right inverse supported towards the outer end of space, with tail rate $`.99`$; the pulses can be realised on effective initial data; and a fixed finite stretch of data has an exact extension to both ends. We use the data on the initial surface from Section B.1 and (B.7), the slow variation from Section B.5, and the compatible directions and (D.9) from Section D.3. The vacuum constraints $`\mathcal C_{\rm v}=0`$ are solved in Section F2.

Two different requirements on supports occur here. On the full punctured cylinder only the deep end is kept fixed, and perturbations may propagate towards the outer end of space. In order to use short-time estimates without boundary on a fixed collar, we also have to extend the data on a given finite stretch to both ends, and then the high-frequency spectrum may be changed in two additional annuli. The inverses constructed below act on the **effective constraints**. For the vacuum constraints every change of the spectrum has to be realised within the same family of wave packets, and the effective right-hand side cannot simply be left in the equations.

## E.1. Momenta and constraints on the initial surface

Take $`z=\log r,\ X=\mathbb R\times S^2,\ dx=dz\,d\omega^\circ`$. We write the spatial metric and the second fundamental form as $`q=r^2m,\ k=rl`$, with the convention $`k=-\frac12\mathcal L_n q`$. On the initial surface $`n`$ is the normal pointing to the side of evolution. When the side of evolution is switched, $`k`$ and the spatial spectrum are both reversed. Let $`\zeta`$ denote a fixed spatial covector, and let $`d\zeta`$ be the volume dual to $`dx`$. With $`d_m=d{\rm vol}_m/dx,\ \omega=|\zeta|_m`$,

```math
\begin{split}
 \rho(m,f)&=d_m^{-1}\int\omega f\,d\zeta,\quad
 j_i(m,f)=d_m^{-1}\int\zeta_i f\,d\zeta,\\ 
 \mathcal C_{\rm v}(m,l)&=
 \big(r^2[R(q)-|k|_q^2+({\rm tr}_q k)^2],
               r[\mathop{\mathrm{div}}\nolimits_q k-d{\rm tr}_q k]\big),\\ 
 \mathcal T(m,f)&=(16\pi\rho,8\pi j),\qquad
 \mathcal C(m,l;f)=\mathcal C_{\rm v}(m,l)-\mathcal T(m,f).
 \end{split}
\qquad\text{(E.1)}
```

The physical distribution is $`r^2 f`$. In the orthonormal frames below the momentum row is given by the physical components times $`r^2`$. All dimensionless spatial norms are taken with respect to the fixed smooth metric of the cylinder.

To avoid a clash of notation in the inflow chart of Section B, we write $`q_p`$ for the particle direction $`q`$. On the initial surface $`dV/dr=1/(Eh)`$, $`m_b=h^{-1}dz^2+\gamma^\circ`$ and $`n(r)=0`$, so $`l_b=\kappa_b h^{-1}dz^2`$. From $`u=rP,\ P=p_r,\ q_p=|p_A|/u,\ p_V=-EP(h+q_p^2)/2`$ we get

```math
\zeta_z=\frac{u(h-q_p^2)}{2h},\quad |\zeta_A|=u q_p,\quad
 \omega=u A_h,\quad A_h=\frac{h+q_p^2}{2\sqrt h},\qquad
 d\zeta=\frac{u^2 q_p(h+q_p^2)}{2h}\,du\,dq_p\,d\varphi .
```

Let $`\phi`$ be a smooth square with compact support in the positive axis and $`\int \omega^3\phi(\omega)d\omega=1`$. Take

```math
f_b=a_b^2=\Phi(z,q_p) A_h^4\phi(\omega).
```

Here $`\Phi`$ is the trace on the initial surface. Along the massless flow the length of the covector is only multiplied by a factor that depends on the direction. Since $`\int u^3 f_b\,du=\Phi`$, the transport of the whole angular density and the stress–energy are therefore preserved. The square root can be taken to be a smooth signed root. On the initial surface only an annulus of momenta away from zero is read, and in every compact stage it lies at a positive distance from the radial direction. Let $`\nu`$ be the unit radial vector and $`p_\nu`$ the radial pressure. Substitution gives

```math
\begin{split}
 16\pi\rho&=hM_0+2M_2+h^{-1}M_4,\quad
 16\pi p_\nu=hM_0-2M_2+h^{-1}M_4,\\ 
 16\pi j_\nu&=hM_0-h^{-1}M_4,\qquad
 h'=1-h-8\pi\rho,\qquad \kappa_b=4\pi h^{-1/2} j_\nu .
 \end{split}
\qquad\text{(E.2)}
```

The prime is the derivative in $`z`$. The reflection $`q_p'=h/q_p,\ u'=u q_p^2/h`$ gives exactly $`f_b(z,-\zeta)`$. The two branches are allowed to have different intensities.

The control input is first expressed in terms of covectors on the initial surface. If it is prescribed in another chart of directions, we first differentiate the change of momentum chart. This produces a term $`(c_1 F+c_2\cdot\nabla F)\delta g`$. Since $`F`$ is a smooth square, this term is the variation of a smooth root, and no division by $`F`$ at the edge of the window is needed. In (D.9) we use $`\delta a=a_b\alpha`$. The compatible directions $`(m_j,l_j,a_j)`$ of Section D.3 satisfy

```math
D_b(m_j,l_j)=\mathcal T(m_b,2a_ba_j),\qquad D_b=D_{m,l}\mathcal C(m_b,l_b;f_b).
\qquad\text{(E.3)}
```

Near a fixed frozen point we place the same variation of the spatial geometry on the actual initial surface and remove the error in (E.3) pointwise by means of four directions of the root. The corresponding Gram matrix is positive definite, see Section E.5. The correction stays inside the original pulse and tends to zero. Lapse and shift are prescribed separately and do not enter (E.1).

Let $`U=h^{-1/2}`$. Along the path of Section B we have $`1\le U\le C`$, and a prescribed finite number of derivatives of $`U',\kappa_b,j_\nu`$ can be made small simultaneously. To see this, note that on the frozen initial surface the momenta of the two branches cancel and radial derivatives of positive order vanish. Differentiating with the covector fixed we have

```math
D_m\rho[B]=-\tfrac12(\rho\,{\rm tr}_m B+P^{ij}B_{ij}),\qquad
 D_mj[B]=-\tfrac12 j\,{\rm tr}_m B ,
```

where $`P_{ij}=d_m^{-1}\int\zeta_i\zeta_j f/\omega\,d\zeta`$. Algebraic derivatives of every order only introduce smooth multipliers in the unit direction, and at order zero we use the common bound for $`\rho`$. On the trace of Section B.1 at the initial surface we integrate in $`p=E_eq_p`$. Then every $`z`$ derivative of positive order contains at least one derivative of positive order of the drift, of a pulse, or of an actual boundary quantity, and $`dz/d\tau=H_e/x_e`$ is close to 1. As in Section B.5 we make these quantities small stage by stage, and this pays for the finitely many constants needed in each compact stage. The argument gives common bounds only for the moments of the matter and their algebraic variations. High derivatives of the bare angular spectrum may grow from stage to stage.

## E.2. The short-range kernels

**Lemma E.1.** Write $`D_c=D_{m,l}\mathcal C(m_c,l_c;f_c)`$. If the smooth data and the moments of the matter are sufficiently close to the spherical background to the above finite order, then

```math
D_c\mathcal R_c=1,\qquad \mathcal R_c=(R_m,R_l)\in
                 \Psi^{-2}_{\rm loc}\oplus\Psi^{-1}_{\rm loc},
 \qquad {\rm supp}\,K_{\mathcal R_c}\subset\{z_x\ge z_y\}.
\qquad\text{(E.4)}
```

At a fixed distance from the diagonal the kernel and its derivatives up to a given order decay like $`e^{-.99(z_x-z_y)}`$. The constants for high derivatives read only the corresponding high norms on enlarged windows at the two ends, and the common low norms along the way. The same construction applies to a finite cylinder, once the coefficients have been extended beyond the shallow end.

We first consider, for arbitrary smooth data, the two diagonal blocks $`P=D_m\mathcal C^H,\ Q=D_l\mathcal C^M`$. We pass to the physical metric and take the trace reversal $`T^{ij}=\dot q^{ij}_{\rm raised}-({\rm tr}_q\dot q)q^{ij}`$, whose inverse is $`\dot q_{ij}=T_{ij}-\tfrac12{\rm tr}_q T\,q_{ij}`$, and similarly for $`\dot k`$. Up to pointwise rescalings and changes of index position before and after, the variation formula for the curvature gives

```math
\mathcal P T=\nabla_i\nabla_j T^{ij}+V_{ij}T^{ij},
            \qquad \mathcal Q T=\nabla_i T^{ij}.
```

Here $`V`$ contains the Ricci tensor, the second fundamental form and the algebraic variation of the matter. Rescale by the physical radius $`r_y`$ of the source point $`y`$. In a small geodesic ball let $`X=\partial_s`$ and let the volume be $`J\,ds\,d\omega`$. Take a smooth nonnegative $`c(\omega)`$ with integral 1, supported in the outward directions $`\omega\cdot\nu_y\gt 1/2`$. For a scalar point source we take the kernel

```math
T=J^{-1}F X\otimes X,\qquad
 F''+V(X,X)F=0,\quad F(0)=0,\quad F'(0)=c(\omega)
```

(in this formula the prime is the derivative in $`s`$). For a vector point source $`v`$ we take the same expression with
$`F=c(\omega)\langle(\int c\,\omega\otimes\omega\,d\omega)^{-1}v,\omega\rangle`$.
The matrix is positive definite. Pairing with a scalar and with a one-form as test objects we get, respectively,
$`\int F(\phi''+V(X,X)\phi)\,ds\,d\omega`$ and
$`-\int F\partial_s(\phi(X))\,ds\,d\omega`$, which produce $`\phi(y)`$ and $`\phi_y(v)`$.

Multiplying by a fixed smooth radial cutoff, equal to one near zero and vanishing for $`s\ge\epsilon r_y`$, we get

```math
P S_H=1-B_H,\qquad Q S_M=1-B_M.
\qquad\text{(E.5)}
```

The remainder kernels are smooth and supported in $`z_x-z_y\ge c\epsilon`$. On the support of all these kernels $`z_x-z_y\gtrsim d(x,y)`$, where $`d`$ is the distance on the cylinder. Since $`J=s^2\widetilde J`$, the short-range kernels are $`d^{-1}`$ and $`d^{-2}`$, respectively, times coefficients that are smooth in polar coordinates. On the shell of radius $`2^{-j}`$ in the difference variable, the $`k`$-th frequency derivatives of the Fourier transform are bounded by
$`C_{k,L}2^{-j(a+k)}(1+2^{-j}|\xi|)^{-L}`$ with $`a=2,1`$, and derivatives in the outer variable satisfy the same bound. Summation gives the local orders stated in the lemma. Reversing the outgoing cone we obtain short-range kernels with the opposite direction.

## E.3. The tail on the spherical background and small perturbations

The long-range problem is solved only on the spherical background, for the remainders in (E.5). Vary $`U\mapsto e^v U`$ and let $`\mathcal L v=2U^2v\,dz^2`$. We use

```math
r^2R(q)=2(1-U^{-2})+4U^{-2}\partial_z\log U-2U^{-1}\Delta^\circ U
```

(where $`U`$ is allowed to depend on the angle), the identity $`D_v\rho=-(\rho+p_\nu)`$, and the cancellation of the two quadratic terms in the radial $`l_b`$. This gives

```math
P\mathcal L v=4U^{-2}\mathcal H v,\quad
 \mathcal H=\partial_z-\tfrac{U^2}2\Delta^\circ+\mu,\quad
 \mu=U^2[1-4\pi(\rho-p_\nu)]\ge(1+U^2)/2-U'/U .
```

Here $`\mu`$ has been simplified by means of the background constraint $`U'/U=4\pi U^2\rho-(U^2-1)/2`$, and the last inequality uses in addition $`p_\nu\ge0`$.
We therefore take $`R_H=S_H+\mathcal L\mathcal H^{-1}(U^2/4)B_H`$, where $`\mathcal H^{-1}`$ is obtained by integrating from the deep end in each spherical harmonic. In degree $`l`$ the damping is $`\mu+U^2l(l+1)/2`$. Smoothness in the angles is supplied by $`B_H`$, and radial derivatives are recovered from the equation.

For the momentum row we use a physical orthonormal frame and write $`\dot k=r^{-1}(\kappa,\beta_A,K\gamma^\circ_{AB}/2)`$. From $`\nabla_\nu e_A=0,\ \nabla_{e_A}\nu=e_A/(rU)`$ we get

```math
U^{-1}(2\kappa-K')+\mathop{\mathrm{div}}\nolimits^\circ\beta=F_\nu,\qquad
 U^{-1}(\beta'+2\beta)-d^\circ(\kappa+K/2)=F_A.
\qquad\text{(E.6)}
```

For the spherical mean we use $`K=0,\ \kappa=UF_\nu/2`$. The curl part decays at rate 2. For the rest we take $`\kappa=0,\ \beta=d^\circ b`$. With $`L=\sqrt{l(l+1)}`$ the homogeneous matrix for $`(K,\sqrt2 Lb)`$ is

```math
A=\begin{pmatrix}0&-d\\d&-2\end{pmatrix},\qquad d=UL/\sqrt2 .
```

For $`l\ge2`$ we have $`d\ge\sqrt3`$. The matrix $`P_d=\left(\substack{1\\-1/d}\ \substack{-1/d\\1}\right)`$ is then uniformly positive definite, and $`A^tP_d+P_d A=-2P_d,\ P_d'=O(|U'|)`$. For $`l=1`$ we have $`1\le d\le C`$. We take $`\lambda\lt 1`$ sufficiently close to 1 and use instead
$`\int_0^\infty e^{s(A+\lambda I)^t}e^{s(A+\lambda I)}ds`$. Since $`|e^{s(A+I)}|\lesssim 1+s`$, this matrix is smooth and uniformly positive definite also at the double root. Hence for small $`U'`$ any rate less than 1 can be achieved. Let $`\mathcal V F`$ denote the resulting solution that vanishes at the deep end, and take $`R_M=S_M+\mathcal V B_M`$. In both tails, input derivatives of any order act on $`B_H,B_M`$, angular output derivatives are obtained by commuting with rotations, and radial derivatives read the coefficients only at the output end.

Take $`.99\lt \sigma_0\lt \sigma_1\lt 1`$ and let the background tail have rate $`\sigma_1`$. Put

```math
R^0={\rm diag}(R_H,R_M),\quad
 L_c=D_c R^0-I,\qquad \mathcal R_c=R^0(I+L_c)^{-1}.
\qquad\text{(E.7)}
```

We conjugate by $`e^{\lambda z},\ 0\le\lambda\le\sigma_0`$. The operator $`R^0`$ is bounded from $`H^s`$ to $`H^{s+2}\times H^{s+1}`$, and also in uniformly local norms. The diagonal differences are operators of second and first order with small coefficients. The cross terms are multiplication by $`O(l_c)`$ and operators of order at most one with coefficients containing $`l_c,\partial l_c,j_c`$. Hence at the required fixed low orders, including $`s=0,4`$, we can arrange $`\|L_c\|\le1/2`$. The Neumann series gives the inverse and the one-sided support. If only the controls are varied, then
$`\dot{\mathcal R}_c=-\mathcal R_c\dot D_c\mathcal R_c`$.

It remains to show that the constants for high derivatives are local. The operator $`I+L_c`$ is of order zero with principal symbol close to the identity, and a local elliptic parametrix gives the standard orders. Now consider two separated windows. For the conjugated adjoint inverse take an $`L^2`$ source outside the input window $`J`$. Inside, the solution satisfies the homogeneous equation, and local regularity gives any $`H^s`$ bound in $`J`$. For the part outside the neighbourhood only the output derivatives of the separated kernel and the global $`L^2`$ bound are used. By duality, for an $`H^{-s}`$ input supported in $`J`$ we get an $`L^2`$ bound for the original inverse outside a slightly larger window $`J'`$. On $`J'`$ the inhomogeneous local estimate for the adjoint gives an $`H^{-s}`$ bound. Next we use local regularity in the separated output window, where the terms coming from $`J'`$ are controlled by derivatives of the separated kernel at both ends. Finally we apply $`R^0`$ with the same partition. Removing the weight and using Sobolev embedding we get the kernel bounds in (E.4). The smoothing remainders of the parametrix are estimated in the same way. No product of high-order constants over the interval of propagation is needed. This proves the lemma. $`\square`$

## E.4. The actual pulses on effective initial data

Take a locally finite superposition of the directions in (E.3) and write

```math
\widetilde m=m_b+\sum u_jm_j,\qquad\widetilde l=l_b+\sum u_jl_j,
 \qquad a_c=a_b+\sum u_ja_j,\qquad f_c=a_c^2.
```

For a source $`V`$ with four components we solve

```math
(m_c,l_c)=(\widetilde m,\widetilde l)+\mathcal R_b V,\qquad
 V=V-\mathcal C((\widetilde m,\widetilde l)+\mathcal R_b V;f_c).
\qquad\text{(E.8)}
```

As norm we use the supremum of the local $`H^4`$ norms over the unit windows $`I_i`$, numbered in the direction of increasing $`z`$. Let $`b_i`$ be the sum of the absolute values of the parameters whose pulses meet a slightly larger window, each multiplied by the corresponding fixed low-order constant of the direction. By (E.3) the error at the origin is $`O(b_i^2)`$. The derivative of the right-hand side has norm $`O(\sup b_i+\|V\|)`$, also after conjugation. A contraction in a small ball gives the solution. We move the averaged derivative along the segment to the left-hand side, decompose the source according to unit windows, and obtain

```math
\|V\|_{H^4(I_i)}+
 \|(\mathcal R_b V)_m\|_{H^6(I_i)}+\|(\mathcal R_b V)_l\|_{H^5(I_i)}
   \lesssim \sum_{j\le i+O(1)}e^{-.99\,{\rm dist}(I_i,I_j)} b_j^2 .
\qquad\text{(E.9)}
```

Before the first control is reached the response vanishes identically. At high orders we use difference quotients conjugated by smooth flows. The coefficient of the highest unknown is $`D_c\mathcal R_b`$, which has an inverse in the original low-order space. Commutators with cutoffs lower the order by one, commutators with vector fields do not raise it, and for distant windows the output kernel is differentiated directly. Enlarging the present window slightly at each step we get smooth solutions and smooth dependence on the parameters to every fixed order. The local high-order constants may depend on the stage. The construction realises the first-order change prescribed by (E.3), with the remainder (E.9). In our applications the frequency does not increase with $`z`$, and $`b_i\le C_i N_i^{-.5012}`$. The constants of neighbouring windows are then combined, those of other stages are paid for by the length of the frozen regions, and the remainder is $`O_i(N_i^{-1.0024})`$.

## E.5. The two ends of a fixed finite stretch

The following extension is used only in auxiliary short-time charts. We leave enough room around the given closed central interval and its causal buffer. Going outwards on each side we reserve three successive bands, separated by positive gaps. In the first the small vacuum correction is switched off, in the second the effective pulses, and in the third the spherical background is changed. All lengths are fixed before the local high-frequency parameters.

**The spherical background.** We first prescribe a spherically symmetric root in the orthonormal covector $`(\sqrt h\,\zeta_z,\zeta_A)`$, so that $`\rho,j_\nu`$ do not depend on the unknown $`h`$. By (E.2)

```math
H=1-h,\quad H'+H=c=8\pi\rho,\quad
                         \kappa=4\pi h^{-1/2}j_\nu .
```

Suppose that $`0\lt H_-\lt 1`$ at the inner junction. On $`(z_--\epsilon,z_-]`$ we cut off the original root smoothly, leaving it unchanged on the right and making it zero on the left. We take $`\epsilon`$ such that $`J_1=\int e^{s-z_-}c_1(s)\,ds\lt H_-`$ and $`H_-\lt e^{-\epsilon}`$. Further inside we take a compactly supported $`0\le\chi_0\le1`$ with $`J_0=\int e^{s-z_-}\chi_0^2\,ds\gt H_--J_1`$. This is possible because the supremum is $`e^{-\epsilon}`$. Let $`a_0`$ be a real root that is even in the radial momentum and supported away from the axis, normalised by $`8\pi\rho(a_0^2)=1`$. On the inner side we use the root
$`\sqrt{(H_--J_1)/J_0}\,\chi_0 a_0`$. Integrating from the flat centre we reach exactly $`H_-`$, and the data agree completely in a neighbourhood of the junction. In the inner part $`c\lt 1`$, and in the last part $`H(s)\le e^{z_--s}H_-\lt 1`$. At the outer junction we first cut off the original root to zero over a short length and then add a bump of the same kind with $`c\lt 1/2`$, so that $`H\lt 1`$ is preserved. Beyond this, $`H=C e^{-z},\ k=0`$, that is, time-symmetric Schwarzschild data. At both ends there remains a region where the spectrum is positive in all directions. For the short stretch that starts at the flat centre we keep the whole starting stage together with its centre and attach only the outer cap. For the subsequent main stages $`H_-\gt 0`$ has a lower bound on every compact family of parameters, which comes from $`H=c\gt 0`$ in the frozen case and the approximation of Section B.

**Augmented inverse with fixed support.** On a single cap consider a fixed band $`I=[a,b]\times S^2`$ of the cylinder, and let $`V\Subset I`$ be the above band with positive spectrum. For any $`(m,l,a_*)`$ close to these spherical data to a fixed finite order write $`D=D_{m,l}\mathcal C(m,l;a_*^2)`$ and $`\mathcal T'v=\mathcal T(m,2a_* v)`$. For sources supported in $`I`$ one can construct

```math
\begin{gathered}
 D\mathcal R-\mathcal T'\mathcal S=I_{\rm op},\\ 
 \mathcal R=(R_m,R_l)\in\Psi^{-2}\oplus\Psi^{-1},\quad {\rm supp}\,\mathcal R U\subset I,\\ 
 {\rm supp}_x\mathcal S U\Subset V,\qquad \|\mathcal S U\|_{C^j_{x,\zeta}}\lesssim_{i,j,s}\|U\|_{H^{-s}}.
 \end{gathered}
\qquad\text{(E.10)}
```

Here $`j,s`$ are arbitrary but fixed. If the support of the input stays away from the endpoints and lies in a smaller interval that still contains $`V`$, then the output can also be confined to that interval.

We use the short-range kernels $`S_\pm`$ of Section E.2 in the two directions, now for the present data. The two diagonal errors are smooth, and the cross errors are at most $`d(x,y)^{-2}`$. Hence

```math
DS_\pm=1+K_\pm,\qquad K_\pm\in\Psi^{-1},\qquad
             \pm(z_x-z_y)\ge c_i d(x,y)\quad\text{on the support}.
```

We multiply $`K_\pm`$ at both ends by cutoffs that are one inside an enlarged band. On spheres with a given radial difference the absolute row sums and column sums of the kernel are bounded, because the area of the angular cap is $`O_i(|z_x-z_y|^2)`$. Ordered radial integration and the Schur estimate give $`\|K_\pm^p\|_{2\to2}\le(C_i B)^p/p!`$, where $`B`$ is the length of the enlarged band. Hence $`R^\pm=S_\pm(1+K_\pm)^{-1}`$ is an exact inverse on $`I`$ with the same direction, provided the cutoffs leave a buffer of the size of the short-range kernels. The local orders follow from the parametrix of $`1+\Psi^{-1}`$ and this bounded inverse. The artificial caps need not satisfy the slow-variation condition.

Take disjoint small bands $`V_1\lt V_2\lt V_3`$ inside $`V`$. Let $`\omega_++\omega_-=1`$ change from the forward to the backward direction within $`V_2`$, let $`\chi_+`$ go from 1 to 0 within $`V_3`$, and let $`\chi_-`$ go from 0 to 1 within $`V_1`$. Take

```math
\mathcal R=\sum_\pm\chi_\pm R^\pm\omega_\pm,\qquad
 \mathcal E=D\mathcal R-I_{\rm op}=\sum_\pm[D,\chi_\pm]R^\pm\omega_\pm .
```

The directions ensure the support property. The supports of the input and of the commutators are separated, so the kernel of $`\mathcal E`$ is smooth, and its output lies in $`V_1\cup V_3`$. Let $`v=(\omega,\zeta_i)`$ and take the root directions $`a_*\eta v_j`$, where $`\eta\ge0`$ is supported in the annulus of momenta admitted by the band of positive spectrum and is positive on an open set of directions. In these directions the matrix of $`\mathcal T'`$ is a positive diagonal constant matrix times
$`\int 2a_*^2\eta vv^t\,d\zeta/d_m`$. It is invertible, because an affine function that vanishes on an open subset of the sphere of directions has all coefficients equal to zero. Taking a smooth fibrewise right inverse $`G`$ and putting $`\mathcal S=G\mathcal E`$ we get (E.10). If $`D^*\xi=0`$, integration by parts gives $`\langle\xi,\mathcal E U\rangle=-\langle\xi,U\rangle`$. This shows that the compensating term takes care of a possible pairing with Killing initial data.

**Extension of the effective data.** Denote the spherical extension by $`(m_e,l_e,a_e)`$. Take

```math
(m^\flat,l^\flat,a^\flat)=(m_e,l_e,a_e)
                    +\chi_c(m_c-m_b,l_c-l_b,a_c-a_b) ,
```

where the cutoff $`\chi_c`$ changes in the second band, so that the increment vanishes beyond it. On the two caps take the direct sum of the inverses (E.10), fixed at the spherical extension. We use the contraction of (E.8), now with

```math
(\bar m,\bar l,\bar a)=(m^\flat,l^\flat,a^\flat)
                                      +(\mathcal R_e,\mathcal S_e)V,
 \qquad V=V-\mathcal C(\bar m,\bar l;\bar a^2).
```

The initial error is $`O_i(N_i^{-.5012})`$ and is supported in the two caps, and the derivative of the right-hand side is $`O_i(N_i^{-.5012}+\|V\|_{H^4})`$. By (E.10) the equation can be solved directly in the subspace of functions supported in the two caps. The inner boundary of each cap is placed between the first and the second band. In an open neighbourhood of the region where the small vacuum correction will be switched off, the data are therefore still equal to $`(m_c,l_c,a_c)`$. The support of the residual keeps a margin from the boundary, and smoothness of every order is recovered from this margin and by difference quotients. The resulting change of the effective data is a compactly supported input of size $`O_i(N_i^{-.5012})`$ in fixed smooth norms. Lapse and shift are extended at the same time. The short-time reference uses the original spherical extension, and the central stretch is unchanged. So far we have solved only $`\mathcal C=0`$. The solution of $`\mathcal C_{\rm v}=0`$ in the next step also uses the smooth component of (E.10).
