# D. The spectrum and control of nonspherical low frequencies

In this section we study the linearised Einstein–massless Vlasov flow on a frozen profile, for all components and all angular momenta. We prove that its essential spectral radius is at most $`e^{-\beta}`$ with $`\beta\gt .83`$ and that its slow space is finite-dimensional. We also prove that the slow space can be controlled by compatible data on the initial surface (front side) or by conserved sources inside the cone (rear side), with a feedback that observes only the metric. The resulting estimate is (D.11). We use the regularity near the cone and the angular support from Section A.5, the matching of coordinates, the tube-entry property and (B.36) from Sections B.6–B.7, and the conservative right inverse of Section C.

We work inside a single strong-field stage. Take a homothetic solution from Section A and rescale it as in Section B.6 to $`g_*=e^{2t}b_*`$, so that the coefficients are independent of time. The controls may act with any prescribed fixed positive delay. On the front side we use only compatible data on the initial surface. On the rear side we use the reflection of the same geometric data, together with conserved tensors and gauge sources in the interior region. The feedback that is actually implemented reads only spacetime integrals of the metric over times that have already elapsed.

## D.1. The linear equations and the free flow

Let $`\delta g=e^{2t}h`$ denote the physical variation, and let $`\bar u=u-\tfrac12 g_*\mathop{\mathrm{tr}}\nolimits_{g_*}u`$ be the trace reversal. Set

```math
\begin{split}
 \mathscr C_\nu h&=(\nabla_*^\alpha-\vartheta^\alpha)
                                    \overline{\delta g}_{\alpha\nu},\\ 
 P_g(h,f)&=D(\mathop{\mathrm{Ric}}\nolimits-8\pi\mathfrak t T)(h,f)
                                 -(\nabla_*+\vartheta)_{(a}\mathscr C_{b)}h,\\ 
 P_F(h,f)&=(\partial_t+X+c)f-\mathcal A h,\qquad c=2-4\kappa .
 \end{split}
\qquad\text{(D.1)}
```

Round brackets denote averaged symmetrisation, and $`f`$ is the variation of the angular density in (B.35). The operator $`\mathcal A h=A^\alpha\partial_\alpha h+A^0 h`$ is the linearisation of (B.36) in the metric; its coefficients involve $`F_*,dF_*`$ and are supported in $`\mathscr S=\overline{\{F_*\gt 0\}}`$. The wave equation sees $`f`$ only through smooth angular moments. In the coordinates (A.9) we take $`\vartheta=-2(1-a)ds_c`$ on the cone and extend it smoothly to both sides.

Let $`D`$ be the closed ball bounded by the inflow surface. We extend the coefficients slightly to a space without boundary, keeping every future causal direction in the outer shell strictly inward. We take the subspace of states on the whole slice that are supported in $`D`$,

```math
\mathcal H^d=H^d_x\oplus H^{d-1}_x\oplus H^{d-1}_{x,\varpi},
                 \qquad U=(h,\partial_t h,f).
```

The directions range over the full sphere. Velocities may be replaced by the reference conjugate momenta, which is a smooth triangular isomorphism of first order. For negative orders we also use the norm of the whole slice with the support condition. Shrinking inward and then mollifying shows that smooth states with compact support in the interior are dense in each of these spaces. We write $`B(t)`$ for the evolution with homogeneous inflow, and $`\mathcal U(t)`$ for its free block, in which the mutual coupling is removed and the local potentials are kept. Only the fixed finite number of derivatives of the coefficients used below is needed, and Section B provides them.

### Radial rates

In (A.9) write temporarily $`s=s_c,\ y=Y`$, with $`G(0)=0,\ G'(0)=a`$. The first two orders of the wave operator in the radial direction can be written as a smooth nonzero multiple of

```math
\partial_y(\partial_s+G\partial_y-\mathbf r).
```

On the cone, in the order $`s,A,y`$, we have $`\Gamma^\mu_{s\nu}=\mathop{\mathrm{diag}}\nolimits(a-2,-1,-a)`$; denote the diagonal entries by $`\Gamma_\mu`$. The relevant part of the scalar wave operator, after division by $`e^{2s}`$, is
$`-4\partial_s\partial_y-4ay\partial_y^2+(4-4a)\partial_y`$. For $`e^{-2s}u_{ij}`$ there is an additional $`8\partial_y u`$, and each covariant index contributes a further $`4\Gamma_\mu\partial_yu`$. Without $`\vartheta`$ the rate of the wave is therefore $`3+\Gamma_i+\Gamma_j`$. Its $`ss`$ component is $`2a-1\lt 0`$, which corresponds to the growth of the constraint quantity $`\mathscr C_s`$ (rate $`a-1`$) and has to be removed by means of $`\vartheta`$. For $`\vartheta=q\,ds`$, the first-order symbol of the change at $`\xi=dy`$ is

```math
(\xi_{(i}\vartheta^\alpha-\vartheta_{(i}\xi^\alpha)
                                                         \delta g_{j)\alpha}.
```

The two trace terms cancel, and the rate increments per index are $`(-q/2,0,q/2)`$. The Bianchi constraint-propagation equation is obtained by taking the divergence of the trace reversal of $`(\nabla_*+\vartheta)_{(i}c_{j)}`$. Its first-order terms beyond the ordinary wave operator are
$`\vartheta^\mu\nabla_\mu c_\nu+\vartheta_\nu\nabla^\mu c_\mu-
\vartheta^\mu\nabla_\nu c_\mu`$. They increase the rates $`1+\Gamma_\nu`$ by $`(-q,-q/2,0)`$. With $`q=-2(1-a)`$ we obtain

```math
\mathbf r_g=I_{10},\qquad
              \mathbf r_{\mathscr C}=(1-a)I_4 .
\qquad\text{(D.2)}
```

In passing from $`e^{2s}\delta g`$ to $`h`$ the change of coordinates is constant along the radial set, so the rates are unchanged.

### Free high frequencies and the compact remainder

If $`-6\le d\le6`$, then for every

```math
\beta\lt \min\{1+a/2-da,\ 2-5a/2-(d-1)_+a\}
```

we have

```math
\|\mathcal U(T)U\|_d\le C_*e^{-\beta T}\|U\|_d+
                                             C(T)\|U\|_{d-1/2}.
\qquad\text{(D.3)}
```

The constant $`C_*`$ does not depend on $`T`$. In the strong-field stages we take $`a\le1/40`$, and a common $`\beta\gt .83`$ is then admissible for $`d=-6,1,6`$; the tightest case is $`d=6`$, where the bound is $`1-\tfrac{11}2a`$. For pure matter transport in $`L^2`$ no lower-order term is needed. For the wave with $`d=1/2`$ or $`.08`$, any rate less than one is admissible.

The proof is as follows. On the bundle of directions the two roots of the wave operator give the future photon flow and the same flow with the covector reversed. By Section B.7, all directions enter a small neighbourhood of the radial set within a uniformly bounded time. At the radial set, (D.2) gives the amplitude $`e^{-t}`$ for the configuration variable, the volume factor of the base flow in the normal direction is $`e^{-at}`$, and the frequency grows like $`e^{at}`$. Equivalently, one may insert the phase $`\exp(i\lambda e^{at}y)`$ and add the half-density and the weight of order $`d`$ to its amplitude. For the matter component the amplitude is $`e^{(-2+4a)t}`$ and the volume of the base flow is $`e^{-3at}`$; the upper and lower logarithmic growth rates of covectors lie between $`0`$ and $`a`$, up to an arbitrarily small loss. This last statement holds because the triangular block of Section B.7 can be made arbitrarily small in a fixed equivalent inner product, and it applies to negative orders as well. In a sufficiently small tube, these rates lose only the given strict margin. The constant from the time before entry into the tube is paid once.

We now explain how (D.3) follows from the symbols. Apply to $`(\langle D_x\rangle h,\partial_t h)`$ a zeroth-order transformation that separates the two roots, and remove the zeroth-order coupling between different branches by a correction of order minus one; this is possible because the difference of the roots is uniformly of first order in frequency. After conjugation by $`\langle D_x\rangle^{d-1}`$ each branch has the form $`i\lambda(x,D)I+E(x,D)`$ plus a remainder of order minus one, where $`E`$ contains the tensor connection, the half-density and the commutator with the weight. We solve backward, along the Hamiltonian flow and the zeroth-order matrix transport, for the Hermitian matrix symbol of the squared norm at the final time. On the relevant support its value at the initial time is at most $`C_*^2 e^{-2\beta T}I`$, and its other seminorms of fixed order need only be bounded by $`C(T)`$. When the quadratic form is differentiated in time, the principal and zeroth orders cancel and the remainder has order minus one. The matrix sharp Gårding inequality at the initial time, together with the energy estimate half an order lower on the finite window, gives the stated bound. A cutoff may be inserted slightly outside the initial support, and the fixed small outer shell remains strictly inflowing. The angular density is treated by the same scalar argument; in the $`L^2`$ case one simply changes variables along the characteristics. Once $`T`$ is fixed, letting the reference vary in a sufficiently small smooth neighbourhood at most doubles the leading constant. We take spectra only of stationary solutions.

## D.2. Angular averaging and the common spectral projection

On a finite time window let $`X_1=\partial_t+v(t,x,\varpi)\cdot\partial_x+b(t,x,\varpi)\cdot\partial_\varpi`$ be the photon transport operator, with Lipschitz coefficients, whose velocity is a nondegenerate ellipsoidal image of the direction. If $`X_1g=S`$, then for every smooth angular weight $`\psi`$

```math
\left\|\int\psi g\,d\varpi\right\|_{L^2_t H^{1/8}_x}
       \lesssim_T \|g\|_{L^2_{t,x,\varpi}}+\|S\|_{L^2_{t,x,\varpi}}.
\qquad\text{(D.4)}
```

At the ends of the time interval one may extend slightly by the homogeneous evolution and then cut off; this adds the energy on the end faces.

First multiply $`g`$ by the weight and the area density in local angular coordinates, and compute angular Fourier series on a two-dimensional torus. Take a joint isotropic frequency band $`g_k`$ in space and direction. The commutator $`[X_1,P_k]`$ is bounded on $`L^2`$, by differencing the kernel and integrating by parts once. The angular integral reads only the zero mode in the angular frequency, so the output has spatial frequency $`\asymp k`$. We add a slightly larger cutoff to the local angular region. The projection to frequency $`k`$ from the inner region to the outside of the cutoff is of any prescribed negative order, and the area estimate for directions is used only in the actual angular region. Decompose $`(t,x)`$ into smooth boxes of side $`k^{-1/2}`$ and freeze the velocity at the centre of each box, retaining the full direction variable. This gives

```math
(\partial_t+v_*(\varpi)\cdot\partial_x)u
                                       =S_1+\partial_\varpi S_2 .
```

After square summation over the boxes, $`\|S_1\|_2\lesssim\|S\|_2+k^{1/2}\|g\|_2`$ and $`\|S_2\|_2\lesssim\|g\|_2`$; the first bound includes $`k|v-v_*|`$ and the derivatives of the cutoffs. Let $`(\sigma,\xi)`$ be the spacetime Fourier variables and set $`z=\sigma+v_*(\varpi)\cdot\xi`$. For $`|\xi|\asymp k`$ we have $`|\{|z|\le uk\}|\lesssim u`$, because the cosine of the angle has constant area density on the sphere. By the Cauchy–Schwarz inequality, the part with $`|z|\le2k^{2/3}`$ contributes $`k^{-1/6}`$. On the remaining part we divide by $`z`$ and integrate by parts in the direction derivative on $`S_2`$. The two multipliers are $`O(k^{-2/3})`$ and $`O(k^{-1/3})`$, including the derivatives of the cutoff. The box cutoffs do not depend on the angle, so for the actual angular integral the tail outside a slightly wider spatial frequency band is of rapidly decreasing order. We combine the boxes, and since $`1/8\lt 1/6`$ the sum over $`k`$ converges.

On a smooth reference one may conjugate the transport side by $`M=\langle D_{x,\varpi}\rangle^{d-1}`$ and the angular moment by $`\langle D_x\rangle^{d-1}`$. This is legitimate because the commutator composed with the inverse weight has order zero, and the two weights agree exactly on the zero angular mode. Conjugating the backward adjoint problem by the inverse weight and dualizing, we obtain

```math
\left\|\int_0^T\mathcal U_F(T,t)\psi(t,x,\varpi)q(t,x)\,dt\right\|_{H^{d-1}_{x,\varpi}}
                 \lesssim_T\|q\|_{L^2_t H^{d-1-1/8}_x}.
\qquad\text{(D.5)}
```

These operations are carried out on the whole slice without boundary, and the support condition is imposed only at the end. The wave equation reads moments in the direction, and the transport equation reads $`h,\partial h`$. We apply (D.4) to the transport equation satisfied by the solution itself and (D.5) to the Duhamel term of the transport equation. Since the lower-order energy is bounded on a finite window, this gives, with $`\gamma=1/16`$,

```math
\|(B(T)-\mathcal U(T))U\|_d\lesssim_T \|U\|_{d-\gamma},\qquad
 \|B(T)U\|_d\le C_*e^{-\beta T}\|U\|_d+C(T)\|U\|_{d-\gamma}.
\qquad\text{(D.6)}
```

By the compact embedding for states with the support condition, taking essential norms at integer times and then roots shows that the time-one operator has essential spectral radius at most $`e^{-\beta}`$. Choose $`.8\lt \vartheta'\lt .83`$ such that $`e^{-\vartheta'}`$ avoids the moduli of the spectral values for $`d=-6,1,6`$, and let $`\Pi`$ be the finite-rank projection onto the spectrum outside this circle. Its range is the same in all three spaces. Indeed, the resolvents are compatible near infinity and continue meromorphically through the Fredholm region $`|z|\gt e^{-\beta}`$; the claim follows from the dense embeddings and the finite rank of the residues. Hence slow states belong to $`\mathcal H^6`$. The dual functionals of the slow space have representatives in $`H^6\oplus H^7\oplus H^7`$ on the whole slice. Their restrictions to the interior are unique, and their boundary values are the continuous traces. On the slow space the spherical symmetry group acts through only finitely many rotation types.

Slow states extend in both time directions, and toward the past they grow at most like $`C e^{\vartheta' t}`$ ($`t\gt 0`$). The backward causal domain of the region $`y\gt 0`$ leaves through the inflow wall in finite time, so slow states are supported in $`y\le0`$. Their density component is supported in $`\mathscr S`$: on the complement of $`\mathscr S`$ the backward evolution is free transport, whose forward $`L^2`$ decay is strictly faster than the backward growth on the slow space, and it suffices to let the backward time tend to infinity.

Set

```math
\mathcal Q U=(\mathscr C h,\ D(\mathrm{Ein}-8\pi T)(n,\cdot)),\quad
     H_c=\ker\mathcal Q,\qquad E_c=\Pi H_c ,
```

where $`n`$ is the unit normal of the spacelike slice and $`\mathrm{Ein}`$ is the Einstein tensor. Linearising the full Bianchi–Vlasov identity at the exact frozen reference gives

```math
\mathcal D(P_g,P_F)=-P_{\mathscr C}\mathscr C h,\qquad
 \mathcal D(S,S_F)=e^{2t}\nabla_{g_*}^\mu(\mathfrak t_{g_*}S)_{\mu\nu}
                                              +8\pi\mathcal J_\nu S_F.
\qquad\text{(D.7)}
```

Here $`\mathcal J`$ is the first momentum moment of (B.36). Its transpose is $`\Xi^\nu p_\nu`$ times a smooth nonzero factor, by the integration by parts that expresses momentum conservation. The operator $`P_{\mathscr C}`$ is the constraint-propagation operator of (D.2), in the same time normalisation. If the extension outside $`D`$ does not solve the reference equations, the required jets of the additional coefficients vanish identically on $`D`$, and (D.7) still holds for distributions with the support condition.

On local homogeneous solutions, $`c=\mathscr C h`$ satisfies

```math
D(\mathrm{Ein}-8\pi T)(n,\cdot)
       =[\mathfrak t_{g_*}(\nabla_*+\vartheta)_{(a}c_{b)}](n,\cdot)
       =\tfrac12\nabla_n c+L_{\rm tan}c,
\qquad\text{(D.8)}
```

where $`L_{\rm tan}`$ contains only tangential derivatives, of order at most one. Hence $`\mathcal Q=0`$ is equivalent to zero Cauchy data for the constraint-propagation equation, and $`B(t),\Pi`$ preserve $`H_c`$. Integrate (D.7) by parts between two slices. If $`P_{\mathscr C}^\dagger\Xi=0`$, then $`\mathcal D^\dagger\Xi`$ solves the adjoint equations, and on homogeneous solutions its Green flux equals the flux of the constraint-propagation equation for $`(\Xi,c)`$, up to an orientation sign. Indeed, the boundary terms produced by integrating by parts on the sources contain $`(P_g,P_F)`$, which vanishes on such solutions. Alternatively, one may apply (D.7) to a solution cut off in time and compare the derivatives of the cutoff.

## D.3. Surjectivity of control by compatible initial data

On the spacelike inflow surface $`\Sigma`$, a Cauchy pair for the wave equation is equivalent to the variations of the geometric data, the variations of the lapse and shift, and the four gauge velocities. Let $`\alpha`$ be the relative variation of the angular root, parametrised by the spatial covector on the initial surface. In the momentum chart of the evolution slices,

```math
f=2F_*\alpha+\mathcal I[h].
\qquad\text{(D.9)}
```

The term $`\mathcal I[h]`$ comes from the change of momentum chart, homogeneous of degree one. It involves $`F_*`$ and its derivatives in the direction variable and is supported in $`\mathscr S`$. It can be made zero by using the same covector chart.

**Lemma D.1.** Let $`I\Subset(0,T)`$ be any nonempty open time interval. Consider the smooth Cauchy data supported in $`I`$ that satisfy (D.9) and $`\mathcal Q_\Sigma=0`$. The final states that they generate from the zero initial state, projected to $`E_c`$, fill all of $`E_c`$.

**Proof.** Suppose that $`\Phi=\ell\Pi`$ annihilates all these final states. We show that $`\Phi`$ vanishes on $`E_c`$. Decompose the backward dual solution into the finitely many time exponents and rotation types. Its time factors are $`e^{\lambda t}`$ times polynomials with $`\mathop{\mathrm{Re}}\nolimits\lambda\lt \vartheta'`$; indeed, the backward solution is $`B(T-t)^*\Phi`$, the slow exponents $`\mu`$ satisfy $`\mathop{\mathrm{Re}}\nolimits\mu\gt -\vartheta'`$, and $`\lambda=-\mu`$. We use the bilinear transpose, and denote by $`(H,J)`$ the adjoint wave and density read off from the Green pairing. The dual coefficients of the velocity and of the density determine $`H`$ and $`J`$ through nondegenerate multipliers, and the dual coefficient of the configuration then determines $`\partial_t H`$, up to at most one spatial derivative and smooth angular moments of $`J`$. By the common projection of Section D.2, membership in $`H^7`$ suffices for $`C^3`$ regularity even in five dimensions. We first differentiate the backward identity against test states in the interior, which gives the adjoint equations, then integrate up to a cut at distance $`\epsilon`$ inside the inflow surface and take the interior trace. Since the initial state is zero and the support of the control has positive distance from both ends, the only remaining boundary term is the inflow Green flux.

On data satisfying (D.9) without the constraints, $`\mathcal Q_\Sigma`$ has a right inverse that does not enlarge supports. To see this, set the configuration and the normal velocity of the spatial block equal to zero. The remaining four velocities prescribe $`\mathscr C`$ algebraically, and the four normal constraints are then prescribed by a combination of four functions of degree one in the momentum, multiplied by $`F_*`$. The Gram matrix of the latter is invertible, because the null covectors over an open set of directions with positive density do not lie in a common hyperplane. Only local tangential differentiation is used, so the support in time is preserved. Consequently, on $`I`$, a flux that annihilates all compatible data factors as $`\eta\mathcal Q_\Sigma`$: it suffices to subtract from an arbitrary test datum the result of applying this right inverse to its constraints. After integration by parts, all coefficients are exponential polynomials with stationary weights, so the identity extends to all of $`\Sigma`$, and it can be used in each time block and for each rotation type separately.

By (D.8) this flux can be written as two zeroth-order pairings with $`c,\nabla_n c`$. The nondegeneracy of the Green flux of the constraint-propagation equation yields a Cauchy pair $`\Xi,\nabla_n\Xi`$ such that $`\mathcal D^\dagger\Xi`$ and $`\Phi`$ have the same inflow flux on wave pairs that are not required to satisfy the constraints and with angular input allowed. First compare them for arbitrary $`\alpha`$ and zero wave pair. The density components then agree on the set of positive density, and hence on $`\mathscr S`$ by continuity. Therefore the $`\mathcal I[h]`$ terms and the first-order cross fluxes from the transport equation to the wave equation also agree. Comparing next on arbitrary wave pairs shows that the two adjoint waves have the same Cauchy pair. Nowhere do we divide by $`F_*`$.

In $`0\lt \epsilon\le y\le y_e`$ we solve the adjoint of the constraint-propagation equation with decreasing $`y`$ as a spacelike clock. Let $`H',J'`$ be the difference of the two adjoint solutions. Let $`\widetilde J`$ solve the adjoint transport equation on the full sphere of directions, forced by the same $`H'`$ and with zero inflow data everywhere. Active trajectories trace back to the inflow region of positive density, so $`\widetilde J=J'`$ on $`\mathscr S`$. Hence $`\mathcal A^\alpha\widetilde J=\mathcal A^\alpha J'`$ pointwise, and their distributional derivatives agree as well. Write the wave equation with $`\widetilde J`$ and use the energy $`H^1\times L^2`$ for the wave and $`H^1`$ for the transport. The transport equation reads the wave only at order zero, the wave equation reads the transport variable at order at most one, and the normal derivative of the transport variable is replaced by means of the equation. Uniqueness with zero initial data gives $`H'=0`$ and $`J'|_{\mathscr S}=0`$ in this band. In this way we avoid differentiating the indicator function of the active directions.

**Bounded solutions through the cone.** On the cone, the crossing directions contain an open set. Take a smooth nonnegative weight $`\rho`$ supported in it, and let $`M=8\pi\mathcal J^\dagger`$ be the matrix with four columns. On the outer side,

```math
\Xi=\left(\int\rho M^*M\,d\varpi\right)^{-1}
                                      \int\rho M^*J\,d\varpi .
```

Hence $`\Xi`$ is bounded and has a $`C^3`$ trace from the outer side. For a fixed generalised time exponent and a fixed rotation type on the sphere, the transpose of the constraint-propagation equation near the cone becomes

```math
(a_1(y)y Z_y+L(y)Z)'=C(y)Z,\qquad
 a_1(0)=a,\qquad L(0)=(1-a-\lambda)I+\mathcal N .
\qquad\text{(D.10)}
```

Here $`\mathcal N`$ is nilpotent. We use the labels of (A.9) and absorb the nonzero principal multiplier into the unknown. The principal part of the transpose of $`\partial_y(\partial_s+G\partial_y-\mathbf r)`$ is $`\partial_y(\partial_s+G\partial_y+\mathbf r^t)`$, because $`\partial_y G\partial_y`$, as a composition of operators, equals its own transpose; the smooth factor of the stationary volume adds only $`O(y)`$ at first radial order. The radial translation between $`s`$ and $`-t`$ likewise changes only smooth coefficients.

Choose an equivalent inner product in which the Hermitian part of $`a_1^{-1}L`$ is larger than some $`c_i I\gt 0`$. Let $`b=a_1(y)y Z_y+L(y)Z`$. A bounded solution satisfies $`b=b_0+\int_0^y C Z`$. The homogeneous first-order propagator $`\Phi(y,\sigma)`$ on one side has norm at most $`|\sigma/y|^{c_i}`$ for $`0\lt |\sigma|\le |y|`$. Therefore

```math
Z(y)=\int_0^1\Phi(y,\theta y)a_1(\theta y)^{-1}
                    \left(b_0+\int_0^{\theta y} C Z\right)\frac{d\theta}{\theta}.
```

On width $`\delta`$ the part containing the unknown is a contraction with factor $`O_i(\delta)`$. The same $`b_0=L(0)Z(0)`$ determines a unique bounded solution on both sides. Subtracting Taylor polynomials successively gives the same contraction in norms with weight $`|y|^j`$, since all the matrices $`L(0)+jaI`$ are invertible. Recovering the derivatives of the remainder recursively from the first-order equation, we obtain a $`C^3`$ solution that matches across the cone. A regular ODE then extends it to any interior ball away from the axis.

**Uniqueness on the inner side.** In one of the above finite blocks of time exponents, set $`u(r)=\sup_{-r\le y\le0}|H'(y)|`$, with the time factor removed. On the crossing branch a trajectory followed toward the past reaches the cone in time $`O_i(r)`$, so $`|J'|\lesssim_i r u(r)`$. On the adhering branch the trajectory stays in this band toward the future, and $`|Z_{\rm ang}|\asymp_i|y|`$, where $`Z_{\rm ang}=p_A/p_y`$. By Section B.7, $`\mathop{\mathrm{div}}\nolimits X=-3a+O_i(r)`$. The growth matrix of the adjoint density toward the future is

```math
(2-4\kappa-\mathop{\mathrm{div}}\nolimits X-\lambda)I+\widetilde{\mathcal N}
               =(2-a-\lambda)I+\widetilde{\mathcal N}+O_i(r).
```

Once the nilpotent part has been made small, its Hermitian part is strictly positive. We integrate toward the future from a final value. The final term vanishes because the inverse propagator decays and $`J'`$ is bounded, and hence $`|J'|\lesssim_i u(r)`$ on the adhering branch.

On the adhering branch $`F_*,dF_*=O_i(r)`$. This follows from Section A.5, or from the fact that a nonnegative $`C^2`$ density vanishes at the purely radial direction. We integrate the radial divergence in the transposed wave equation once, as a whole. The boundary term $`\int A^yJ'd\varpi`$ is $`O_i(r u(r))`$ on both branches, by the flight time above and by the smallness of this coefficient, respectively. After the angular moments have been taken, the remaining time and spherical derivatives act only on finitely many types, so before the integration they contribute at most $`O_i(u(r))`$. This step uses only finitely many types under simultaneous rotation of position and direction; it does not require that derivatives in the direction alone stay within finitely many types. The initial flux constant is zero, because the wave difference and its first-order trace vanish in the outer band and the weighted density difference also vanishes on the cone. We apply the integral over the same bounded branch as in (D.10), where now $`L(0)=(1-\lambda)I+\mathcal N`$, and obtain

```math
|H'(-r)|\lesssim_i \int_0^r(\sigma/r)^{c_i}
                           \sigma u(\sigma)\frac{d\sigma}{\sigma}
                          \lesssim_i r u(r).
```

Hence everything vanishes in a small band.

In a compact band further inside, away from the cone, we use the monotone angular potential of Section A and the fact that turning points are simple. In at least one time direction, every active photon crosses a new band of width $`\delta`$ within time $`O_i(\sqrt\delta)`$ and reaches a section on which the solution is already known. Therefore $`\sup|J'|\lesssim_i\sqrt\delta\sup|H'|`$. Taking the wave components and the total flux, which includes $`\int A^yJ'`$, as first-order unknowns, we obtain a regular system, and integration over the short band shows that the solution vanishes in the whole band. After finitely many steps we enter the matter-free core, and we then continue to all positive radii.

In the flat core the wave component of $`\mathcal D^\dagger\Xi`$ equals the regular function $`H`$. Restoring the physical volume and the trace reversal, in inertial coordinates we have $`\partial_{(i}Z_{j)}=E_{ij}`$, where $`Z`$ is $`\Xi`$ times a smooth nondegenerate coefficient. The identity
$`\partial_i\partial_j Z_k=\partial_i E_{jk}+\partial_j E_{ik}-\partial_k E_{ij}`$
gives bounded continuous second derivatives. Any two points near the axis can be joined by a path that avoids the axis and whose length is at most a fixed multiple of their distance. Hence the first derivatives and $`Z`$ itself extend uniquely, and there is no point source. For any original state in $`E_c`$ the density is supported only in $`\mathscr S`$, and so are the coefficients of the cross fluxes. The pairing with $`\Phi`$ therefore equals the flux of the constraint-propagation equation in (D.7), which must vanish. Surjectivity follows by finite-dimensional duality. $`\square`$

## D.4. Conserved interior sources on the rear side

We use the following local statement from Section C. In a frozen time band of fixed length, let $`f`$ be a compactly supported one-form inside the cone that satisfies $`\int e^{2t}f(K_l)\,dV_{b_*}=0`$, where the $`K_l`$ are the three rotations. Then $`L_*d=f`$ can be solved with $`d`$ supported in a slightly larger fixed time band and still inside the cone, with a bound from $`L^2`$ to $`H^1`$. The support may touch the cone, and the constant does not blow up as the distance to the cone tends to zero. If the support has positive distance from the cone, a positive distance can be preserved. For the moment, the sources may be supported anywhere in the full inner ball.

Take $`v\in E_c`$ and write $`(h,\partial_t h,f)=B(t)v`$. After a prescribed idle interval at the beginning, let a fixed smooth $`\chi(t)`$ switch from zero to one, and let $`t_1`$ be the time at which the switching is complete. Set

```math
H=-\chi h,\qquad (\partial_t+X+c)\widehat f=\mathcal A H,\quad
                \widehat f(0)=0,\qquad
 d=D(\mathop{\mathrm{Ric}}\nolimits-8\pi\mathfrak t T)(H,\widehat f),\quad
 W=\mathscr C H .
```

The inflow is zero. The full linearised Bianchi–Vlasov identity gives $`L_*d=0`$. Take $`W`$ as the gauge target, that is, replace $`\mathscr C H`$ in (D.1) by $`\mathscr C H-W`$, and take $`d`$ as the right-hand side. This generates exactly $`(H,\widehat f)`$. The target $`W`$ is supported only in the switching interval. For $`t\ge t_1`$ we have $`H+h=0`$, and $`f+\widehat f`$ is purely transported, so

```math
\|f+\widehat f\|_2+\|d\|_2\lesssim_i
                      e^{-\beta_F(t-t_1)}\|v\|_1,\qquad \beta_F\gt \vartheta'.
```

All fields are supported in $`y\le0`$. Within a fixed length at the end we cut $`d`$ off to zero. The error in the divergence contains only the derivative of the cutoff times $`d`$, and its $`L^2`$ norm is $`O_i(e^{-\beta_F T}\|v\|_1)`$. Since the truncated tensor has compact support, the three rotational moments of its divergence vanish automatically. We correct it in a slightly larger final interval by the right inverse above, at an $`H^1`$ cost of the same order. If a fixed idle interval is left at the end, the finite-time energy estimate gives a final-value error of the same order. The whole control can be constructed in advance. After $`T`$ has been fixed, we approximate $`d,W`$ in $`H^1`$ by smooth functions with compact support inside the cone and then correct the divergence; the additional final-value error can be made arbitrarily small.

If an empty core around the axis is needed, we argue locally as follows. In inertial coordinates of the flat core write $`(\mathfrak t_*d)^{ab}=(u,v_i,S_{ij})`$, which has zero divergence. Let $`I_c f(x)=\int_0^1 z^{c-1} f(zx)dz`$, so that $`(x\cdot\partial_x+c)I_c=1`$. Take $`P_{ij}=x_i x_j I_3 I_4 u`$, whose double divergence is $`u`$. After subtracting

```math
T_P=(\partial_i\partial_jP_{ij},-\partial_t\partial_jP_{ij},
                                                  \partial_t^2P_{ij})
```

the remaining $`v^1`$ is divergence-free. Set $`Z=I_2v^1,\ A_{ij}=x_jZ_i-x_iZ_j,\ \Phi_{kij}=x_k I_3A_{ij}`$; then $`\partial_k\partial_j\Phi_{kij}=v^1_i`$. Subtract further

```math
T_\Phi=(0,\partial_k\partial_j\Phi_{kij},
                            -\partial_t\partial_k(\Phi_{jik}+\Phi_{ijk})).
```

The remaining $`S^2`$ is symmetric and divergence-free. Let $`B=I_2 I_3 S^2`$ and
$`\Psi_{ikjl}=x_kx_l B_{ij}-x_ix_lB_{kj}-x_kx_jB_{il}+x_ix_jB_{kl}`$;
then $`\partial_k\partial_l\Psi_{ikjl}=S^2_{ij}`$. In all three cases conservation follows from the index symmetries of the potentials. The potentials vanish to second order on the axis. Before differentiating, we multiply them by a smooth function that is zero for $`r\le\delta`$ and one for $`r\ge2\delta`$. The fields change by $`O(1)`$, their first derivatives by $`O(\delta^{-1})`$, and the spatial volume is $`O(\delta^3)`$, so the $`H^1`$ cost is $`O(\sqrt\delta)`$. The gauge target is simply cut off. The support in time may be given a small margin in advance, and nothing changes outside the cone band. On the rear side we thus obtain finitely many smooth, compactly supported conserved tensors and gauge pulses. Once they are realised in a fixed basis, they can be made equivariant by averaging over the rotation group of the sphere.

## D.5. Finite feedback that reads only the metric

**Proposition D.** For the fixed profile on each strong-field stage one can choose finitely many control templates, a fixed long window $`T_b`$, and a finite matrix feedback that uses only the past metric, such that the corresponding linear final-value operator $`K`$ satisfies, at this profile and in a sufficiently small slowly varying neighbourhood of it,

```math
\|K U\|_1\le\tfrac12 e^{-.8T_b}\|U\|_1+
                       C_i\sum_{\alpha=1}^{d_i}|O^c_{\phi_\alpha}(U)| .
\qquad\text{(D.11)}
```

The $`O^c`$ are spacetime gauge tests used only in the proof; the feedback does not read them. Throughout the window, the control coefficients and the strong norm of the state are bounded by $`C_i\|U\|_1`$. If there are additional forcing terms, inflow or observation errors, the right-hand side is increased by $`C_i`$ times the errors that they cause in the final value of the fixed window and in the intermediate observations. The statement holds separately on the front side and on the rear side; on the rear side, the reflection of the geometric data from the front side counts as given inflow.

**Proof.** We begin at the frozen point. Take $`.8\lt \vartheta_0\lt \vartheta_1\lt \vartheta'`$. On the remaining spectrum,
$`\|B(t)(1-\Pi)\|_1\le C_i e^{-\vartheta_1t}`$, by the spectral radius at integer times and boundedness over the remaining finite time. Let $`T`$ be the length of a substep. On the front side, by Lemma D.1, we cancel the slow projection in a short interval after the initial idle interval and then let the solution propagate freely. On the rear side we use the approximation of Section D.4 and make its error sufficiently small after $`T`$ has been fixed. For $`T`$ large, on both sides we can choose a theoretical control $`L`$ that acts only on $`\Pi U`$ and for which $`A=B(T)+\mathcal C L`$ has norm less than $`e^{-\vartheta_0T}`$ on $`H_c\cap\mathcal H^1`$. Here $`\mathcal C`$ is the map from pulses to final values. The controls are idle at both ends, and the propagation of the constraints together with the compatible inflow guarantees that this space is invariant. The fixed basis can be truncated to finitely many spherical harmonics, and the right inverse can be taken equivariant.

Take a fixed open time interval $`I`$ before the pulse. The observations are

```math
O_\psi U=\int_I\!\!\int\psi(t,x):h[B(t)U](x)\,dxdt ,
                \qquad \psi\in C_c^\infty(I\times\{y\lt 0,\ r\gt 0\}).
```

The configuration may be replaced by any smooth invertible linear rescaling of it. Suppose that all such observations vanish on a slow state. Then its metric component vanishes identically on this interval, because slow states are supported in $`y\le0`$ and have no part concentrated on the cone or on the axis. By analyticity in time it vanishes for all times. The remaining density is purely transported. Following it backward for an arbitrarily long time and using its faster forward decay, we see that it must be zero. Hence we can choose a finite family $`O`$ that is injective on $`E_c`$. Take a left inverse $`D_o`$ and write $`B=B(T),\ J=BD_o`$. We implement only

```math
\widehat U_0=0,\qquad
 u_j=L\widehat U_j,\qquad
 \widehat U_{j+1}=A\widehat U_j+J(o_j-O\widehat U_j),
\qquad\text{(D.12)}
```

where $`o_j`$ are the metric moments measured in the current step before the pulse. This formulation with a predicted state is equivalent to the fixed finite set of coefficients
$`u_j=\sum_{l\lt j}L(A-JO)^{j-1-l}J o_l`$, and the memory is cleared at the end of the long window. An idle interval between observation and action can be left according to the required delay.

At the frozen reference $`o_j=O U_j`$. The prediction error evolves by $`B-JO`$, which vanishes on $`E_c`$, and the range of $`J`$ is contained in $`E_c`$. Hence on $`H_c`$

```math
(B-JO)^j=B^j(1-\Pi)-JO B^{j-1}(1-\Pi)\qquad(j\ge1).
```

Convolving this with $`U_{j+1}=A U_j-\mathcal C L(U_j-\widehat U_j)`$ gives the bound
$`C_i(j+1)e^{-\vartheta_0 jT}`$. We take the number $`n`$ of substeps large enough that, for $`T_b=nT`$, the norm of the final value on $`H_c`$ is less than $`e^{-.8T_b}/32`$ and the leading coefficient in (D.6) is also less than this quantity.

Finally, consider the open control-free interval in the first substep of the long window. We wait until every homogeneous state starting from the slightly larger initial support has left the outer shell, and then take smooth compactly supported tests

```math
O^c_\phi(U)=\int\!\!\int
                         \phi^\nu\mathscr C_\nu h[B(t)U]\,dxdt .
```

If all these tests vanish, then the constraint quantity vanishes on the whole slice during this interval. By (D.7) and uniqueness in both time directions on the whole slice without boundary, the initial state belongs to $`H_c`$. For this it is enough that $`c\in L^2,\ \partial_t c\in H^{-1}`$.

Suppose that (D.11) fails for every finite family and every neighbourhood. Take references converging to the frozen one and normalised counterexamples $`U_j`$ for which the sum of the absolute values of the first $`j`$ tests in a countable dense family tends to zero. Extract a weak limit $`U`$. Then $`U_j-U\to0`$ in $`\mathcal H^{1-\gamma}`$ and $`\limsup\|U_j-U\|_1\le1`$. The adjoint kernels of the fixed observations are strongly continuous in the dual space, as one sees by moving the derivatives onto the smooth test functions and then propagating backward for a finite time. Hence $`U\in H_c`$. For nearby references, the front-side templates are made compatible again by the local right inverse of the constraints, and the rear-side templates by the conservative projection of Section C; both are continuous over a fixed time. The operator $`K_j-B_j(T_b)`$ is a finite-rank composition with observations and is continuous in operator norm, and $`B_j(T_b)U\to B(T_b)U`$ strongly. Applying (D.6) to the difference, with the leading coefficient doubled in the small neighbourhood, we obtain $`\limsup\|K_jU_j\|_1\le3e^{-.8T_b}/32`$, a contradiction. We then take a finite cover by the neighbourhoods, each already shrunk accordingly. This proves the proposition. $`\square`$

A remark on $`a\to0`$. Only the rates $`.8,.83`$ are uniform over the stages. The size of the tube, the entry time, $`C_*`$, the finite rank, $`T_b`$ and $`C_i`$ all depend on the compact parameter family of the stage, and we claim no uniformity in $`i`$. They are determined by the frozen profiles of that stage alone and are fixed before the frequency threshold $`N_i`$, so there is no circularity. High angular momenta need no separate treatment: (D.3) is uniform over the whole bundle of covector directions, and only the remaining finite-dimensional space is decomposed into rotation types.

The proposition is used only for the ordinary low-frequency state. For the true high-frequency vacuum solution one must still show that the difference between its response and that of (D.1) on the fixed window is small in the same strong norm, and one must control the finitely many $`O^c`$; this is done in Sections F12 and F14. When the two sides are treated one after the other, the mirror image of the front-side control is an external input, and the interior pulses on the rear side do not change the initial surface.
