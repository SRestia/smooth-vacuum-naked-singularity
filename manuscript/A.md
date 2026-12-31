# A. Homothetic reference solutions with arbitrarily small radial rate

In this section we construct a curve of spherically symmetric self-similar Einstein–massless Vlasov profiles. It starts at the flat solution and reaches radial rates $`a=1-E_0\to0`$, and along it the conditions $`2m_{\rm H}/r\lt 1`$ and, outside the cone, $`|\rho|\lt 1`$ are never violated. From Section G we use only the form (G.1) of the metric and the requirements of (G2) on the detection boxes.

Throughout this section $`G_{\mu\nu}=8\pi T_{\mu\nu}`$, where $`T`$ is the stress–energy tensor of massless Vlasov matter. This is the reference equation of the construction. The vacuum solution we are after satisfies $`G_{\mu\nu}=0`$. The reference solutions contain matter, and the two kinds of metrics will later be compared only in topologies weaker than that of the curvature.

**Proposition A.** There is a family of spherically symmetric homothetic profiles issuing from the flat solution. It is a curve that admits a smooth parametrisation. The initial surface $`\Sigma`$ is time-symmetric, the profiles are exactly flat near the centre, and the area radius has no critical sphere on any slice. Each profile has a homothetic null cone and a parameter $`a=1-E_0\gt 0`$, where $`E_0`$ is the normalised value of the flux through the cone. There is a sequence of common regular values $`e_i\uparrow1`$ such that $`E_0\ge e_i`$ on the whole portion of the curve from $`E_0=e_i`$ to $`E_0=e_{i+1}`$. On each compact portion the angular spectrum has positive width, and the support in direction at the initial surface stays away from the radial direction. The spheres outside the homothetic cone move inwards, and the outward radial flow near the cone tends to the cone at the rate $`a`$. The interior of the cone contains the detection boxes required in (G2).

The regularity near the cone varies with $`a`$. The integrated angular density has the regularity in space and direction required for every integer $`j\lt 2/a-4`$, and the metric is better. On the initial portion, where the solution is gradually switched on, the matching holds only in the sense of moments. In the next section the infinite homothetic tail is replaced by an actual transport over finite time, and we obtain reference solutions that are smooth at every finite truncation.

## A.1. The flux equations

In the interior and in the exterior region we take

```math
g=e^{-2s}\{A^2(-ds^2+dz^2)+R^2d\omega^2\},\quad
 \rho=R'/R,\qquad w=A^2/R^2 .
```

Here $`A^2`$ is a signed coefficient, positive inside and negative outside, and $`A'/A=\tfrac12(\log|A^2|)'`$. On both sides the homothetic cone is approached as $`z\to\infty`$. Let $`r=e^{-s}R,\ V=e^{z-s},\ x=r/V`$. In the flat core we take $`A^2=1,\ R=\sinh z`$, and the axis is $`z=0`$.

On the zero mass shell $`J=-p_s`$ and $`L=|p_\omega|`$ are conserved. Write $`k=J^2/L^2,\ \zeta_k=\sqrt{1-w/k}`$, so that $`p_z=\pm J\zeta_k`$. The plus sign is called the crossing branch and the minus sign the adhering branch. The direction of evolution is that of increasing $`V`$. Since $`\dot V/V=e^{2s}(p_z-J)/A^2`$, on the inside $`J`$ is negative on both branches, while on the outside it is negative on the crossing branch and positive on the adhering branch. In the direction of evolution, the crossing branch passes through the cone from the outside to the inside within finite $`\log V`$, whereas the adhering branch tends to the cone only as $`\log V\to\infty`$. On the inside the two branches are exchanged at a turning point. On the outside they are also exchanged when the spatial covector is reversed.

Take the distribution $`f=e^{-2s} f_\pm(z,|J|,k)`$. From $`ds/dz=\pm\zeta_k^{-1}`$ we get $`\partial_z f_\pm=\pm2 f_\pm/\zeta_k`$. After elimination of $`p_z`$ the measure on the shell in the cotangent space is $`e^{2s}R^{-2}dJ\,L\,dL\,d\theta/(|J|\zeta_k)`$, where $`\theta`$ is the polar angle in the angular plane. Define

```math
(dO,dI)=\frac{4\pi^2}{R^2 k^2}
    \int_0^\infty |J|^3(f_+,f_-)\,d|J|\,dk,\qquad
 dE=dO-dI,\qquad dC=dO+dI .
```

Without the $`d`$ these letters denote the total masses. Then

```math
4\pi T_{ss}=\int\zeta_k^{-1}dC,\qquad
 4\pi T_{sz}=-E,\qquad 4\pi T_{zz}=\int\zeta_k\,dC .
```

Conversely, a corresponding distribution can be recovered by means of a common energy shape $`\phi`$ with $`\int v^3\phi(v)dv=1`$.

Write $`F=\rho-E`$. We use the formula for spherically symmetric warped products
$`G_{ab}=-2r^{-1}\nabla_a\nabla_b r+g_{ab}(2r^{-1}\Box r-r^{-2}(1-|\nabla r|^2))`$, in which the derivatives are those of the two-dimensional base, and obtain

```math
\begin{split}
 A'/A&=E,\qquad w'=-2wF,\\ 
 \rho'&=1-\rho^2+2E\rho-\int(\zeta_k+\zeta_k^{-1})dC,\\ 
 (dO)'&=2(\zeta_k^{-1}-\rho)dO,\qquad
 (dI)'=-2(\zeta_k^{-1}+\rho)dI,\\ 
 0&=\rho^2+2E\rho-1-w-2\int\zeta_k\,dC.
 \end{split}
\qquad\text{(A.1)}
```

The derivative of the residual of the last line equals the residual times $`-2F`$. On an interval where $`\rho+E\gt 0`$ one may also determine $`\rho`$ as the larger root of this line. At a turning point $`dO=dI`$ and $`\zeta_k=0`$, so differentiating the limits of integration produces no boundary contribution. The angular equation follows from the Bianchi identity and the conservation of matter. As an auxiliary step we first use the one-point measure at $`k=3`$, for which the singularity at the turning point is an integrable square root. Afterwards we pass to smooth angular densities.

In the form (G.1) this becomes

```math
h=1-2m_{\rm H}/r=(\rho^2-1)/w,\qquad
 x_z=x(\rho-1),\quad e^\psi=wx/(\rho-1),\quad e^\psi h=x(1+\rho).
\qquad\text{(A.2)}
```

We need $`\rho\gt 1`$ on the inside and $`|\rho|\lt 1`$ on the outside. At the cone we require $`I=0,\ O=E_0,\ \rho=1`$ with $`0\lt E_0\lt 1`$. The radial rate is $`a=1-E_0`$. The initial surface is taken in the exterior, where $`E=\rho=0,\ dO=dI`$. Its normal points along $`\partial_z`$, we have $`A'=R'=0`$, and the energy spectra of the two branches agree. It is therefore time-symmetric.

## A.2. The shooting parameter in the interior

Let $`k=3`$ and start from $`w=3,\ \rho=2,\ O=I=m/2`$. Inside this sphere is the flat core. We show below that there is a finite $`m_*\gt 0`$ such that on the branch $`0\le m\lt m_*`$ we have $`F\gt 0,\rho\gt 1`$ and $`w\to0,\ I\to0,\ \rho\to1`$. The limit $`E_{\rm in}(m)`$ is real analytic, has a positive derivative at zero, lies in $`(0,1)`$ except at the starting point, and tends to one at the right end.

Put $`dz=\zeta\,dS`$, with the turning point at $`S=0`$, $`\zeta=\sqrt{1-w/3}`$, $`y=1-\zeta^2=w/3`$. By (A.1), $`O/I=e^{4S}`$. We may therefore write $`O=\tfrac12ne^{2S},\ I=\tfrac12ne^{-2S}`$, and

```math
E=n\sinh(2S),\quad C=n\cosh(2S),\quad
 n_S=-2\zeta\rho n,\quad n(0)=m,\qquad \zeta_S=yF .
```

These equations are regular at the turning point. Write

```math
G=1+3y+2\zeta C-3E^2=F(\rho+3E),\quad
 P(X)=X^2+2EX-1-3y-2\zeta C .
```

Where $`G=0,\ 0\lt \zeta\lt 1`$ we have

```math
G_S=4E[\zeta(2+3y)-(3-\zeta^2)C]\lt 0 .
```

To see the strict sign, let $`p(X)=3X^2-2\zeta X-1-3y`$ and $`X_*=\zeta(2+3y)/(2+y)`$. From $`E\le C`$ we get $`p(C)\ge0`$, while $`(2+y)^2p(X_*)=-12y^2(1+2y)\lt 0`$. Hence positivity can be lost for the first time only transversally.

If $`G\gt 0`$, then $`\rho\gt 1`$. Indeed $`P(1)=(1-\zeta)[2E-3(1+\zeta)]-2\zeta(C-E)`$. If the square bracket is positive, then $`2\zeta(C-E)\gt 3E^2-2\zeta E-4+3\zeta^2`$, and this lower bound exceeds the first term by $`3E^2-2E-1\gt 0`$. The remaining case is immediate. Moreover $`n\le m,\ C=E+ne^{-2S},\ 3E^2\le4+2E+2m`$. Hence, as long as $`G\gt 0`$, all quantities are bounded, $`\zeta`$ is increasing, and it tends to one. Otherwise $`F`$ would be integrable and uniformly continuous, hence would tend to zero. From $`G\to0`$ and $`C-E\to0`$ it would follow that $`E,\rho,C`$ tend to one and the same positive limit $`E_\infty`$. The equation $`E_S=2C-2\zeta\rho E`$ gives $`\zeta_\infty E_\infty=1`$, and inserting this into $`p(E_\infty)=0`$ forces $`(1-\zeta_\infty^2)^2=0`$.

If near the cone $`E\le1-b`$ and $`y+ne^{-2S}`$ is small enough, then $`E\le1-b/2`$ from there on. Under this upper bound $`F\ge1-E`$, the quantities $`y,ne^{-2S}`$ decrease exponentially, $`P(\rho)=0`$ gives $`|\rho-1|+|E_S|\lesssim y+ne^{-2S}`$, and integration closes the argument. In a small complex neighbourhood the corresponding lower bounds for the real parts give the same convergence, so the limit is real analytic. Since $`O(S)=(m/2)\exp\int_0^S 2(1-\zeta\rho)dS`$, the limit is positive for $`m\gt 0`$ and its derivative at zero is strictly positive.

The admissible branch containing zero is a relatively open interval. For large $`m`$ the positivity of $`G`$ must fail. To see this take $`S=\tau/m,\ \zeta=\widehat\zeta/m`$. On a fixed $`\tau`$-interval and under $`G\ge0`$ we have $`\widehat\zeta_\tau\le\sqrt G\le C(1+\sqrt{\widehat\zeta})`$. In the limit $`n/m\to1,\ E\to2\tau`$, $`G\to4+2\widehat\zeta-12\tau^2`$ and $`\widehat\zeta_\tau\le\sqrt{4+2\widehat\zeta}`$, that is $`\widehat\zeta\le2\tau+\tau^2/2`$, a contradiction. Hence the right end $`m_*`$ is finite. By transversality the orbit at the endpoint does not lose positivity at finite $`S`$. It cannot enter any of the stable tails $`E\le1-b`$ either. Together with $`G\ge0`$ this gives $`E\to1`$.

It remains to show that the limiting flux tends to one as $`m\uparrow m_*`$. Let $`U=(1-E)_+`$. When $`E`$ is close to one, $`P(\rho)=0`$ gives

```math
1-\zeta\rho=-\frac{1-E}{1+E}y+O(y^2+ne^{-2S}),\qquad
 U_S\le C(Uy+y^2+ne^{-2S})\quad(U\gt 0).
```

Here $`\rho-1\gtrsim y`$, so that $`-y_S\gtrsim y(U+y)`$ for $`U\gt 0`$. At some large $`S_0`$ on the endpoint orbit $`U+y+ne^{-2S_0}`$ is arbitrarily small, and the same holds on nearby orbits. From then on the positive part of the increment of $`U`$ is at most $`C(y(S_0)+n(S_0)e^{-2S_0})`$. The bound from the other side comes from $`G\gt 0`$, and this closes the condition that $`E`$ is close to one. Letting $`S_0`$ tend to infinity we obtain the required limit.

## A.3. Backward shooting in the exterior

We still take $`k=3`$. Going from the cone towards the initial surface, put $`dz=-\zeta dS,\ y=\zeta^2-1`$. Then

```math
\begin{split}
 y_S&=2\zeta y F,\quad O_S=2O(\zeta\rho-1),\quad I_S=2I(\zeta\rho+1),\\ 
 \rho_S&=-\zeta(1-\rho^2+2E\rho)+(1+\zeta^2)C,\\ 
 2(\zeta-\rho)E+4\zeta I&=3y-(1-\rho^2).
 \end{split}
\qquad\text{(A.3)}
```

Near the line of equilibria $`(y,I,O)=(0,0,E_0)`$ we take the larger root of the constraint. For fixed $`E_0\in(0,1)`$ and modulo translations of $`S`$, the positive orbits are given by the parameter

```math
B=c_i c_y^{-2/a},\qquad y\sim c_y e^{2aS},\quad I\sim c_i e^{4S}
                                \qquad(S\to-\infty).
```

To see this, write $`y=c_y e^{2aS+Y},\ I=c_i e^{4S+Z},\ O=E_0e^U`$ and integrate from minus infinity. We have $`Y_S=O(y+I+|U|)`$ and $`Z_S,U_S=O(y+I)`$, and the derivatives of the last two with respect to $`U`$ are also $`O(y+I)`$. In the norm $`\sup e^{-bS}(|Y|+|Z|+K|U|)`$ with $`0\lt b\lt 2a`$ we first take $`K`$ large and then the tail sufficiently far towards $`-\infty`$, and obtain a contraction. We use the two bounded parameter charts $`c_y=1`$ and $`c_i=1`$. In each of them the solution is continuous up to the point where the other coefficient vanishes, and the constants are uniform for $`E_0`$ in compact subintervals of $`(0,1)`$.

For $`0\lt B\lt \infty`$ we have

```math
\rho-1=-\frac{3-E_0}{2(1+E_0)}y+o(y),\qquad (\log(I/O))_S=4 .
```

Hence $`-1\lt \rho\lt 1`$ at the beginning. As long as the solution can be continued, $`E`$ reaches $`0`$ for the first time at a finite $`S_1`$, where $`E_S=-4I\lt 0`$. At $`\rho=1`$ we have $`\rho_S=E(\zeta-1)^2+2I(1+\zeta^2)\gt 0`$. At $`\rho=-1`$ the derivative is strictly positive as well. So only the upper boundary has to be watched, and any exit through it is transversal.

In the region $`|\rho|\le1,\ E\ge0`$ there are uniform bounds. By (A.3)

```math
4\zeta I\le 3y,\qquad
             2(\zeta-1)C\le 3y\le1+2(\zeta+1)C .
```

For large $`\zeta`$ we have $`C\asymp\zeta`$ and $`\rho_S\ge C(\zeta-1)^2-\zeta\gtrsim\zeta^3`$, while $`|(\log\zeta)_S|\lesssim\zeta^2`$. The last climb from half of a large value to that value takes a time of at least a constant times the inverse square of the value, and during this time $`\rho`$ would increase by more than two. Hence $`\zeta,I`$ are bounded. On each interval where $`E\ge2`$ we have $`F\le-E/2,\ y_S\le-2y,\ (\log O)_S\le y`$, and the entrance value $`O=2+I`$ is bounded. Hence $`O`$ is bounded too.

For $`B=0`$ we have $`I=0`$. The constraint polynomial $`P(X)=X^2+2EX-1+3y-2\zeta E`$ satisfies
$`P(1/\zeta)=y(3-\zeta^{-2}-2E/\zeta)\gt 0`$ for $`0\lt E\lt 1,\ y\gt 0`$. At the beginning $`\rho\lt 1/\zeta`$. This value cannot be crossed later, and $`E`$ is decreasing. If its limit were positive, then $`\zeta\rho=1`$ on every limiting orbit. This forces $`y=0,\rho=1`$, which contradicts $`y_S\gtrsim y`$ nearby. Hence $`E\to0`$. At late times $`\rho_S\le-c_\epsilon`$ on $`-1+\epsilon\le\rho\le1-\epsilon`$, and the orbit cannot stay near $`\rho=1`$ forever, so $`\rho\to-1,\ y\to0`$. Near this limit point put $`d=1+\rho`$. Then

```math
y_S\le-y,\quad O_S\le-3O,\quad d_S\le-d+C_1(O+y+d I),
                  \qquad |(\log I)_S|\le C_1(d+y)
```

(the last inequality for $`I\gt 0`$). By continuity the orbits with small positive $`B`$ enter this neighbourhood. Since $`I\le O`$ they stay in it until $`E=0`$, and there $`\rho\lt 0`$.

For $`c_y=0,\ c_i=1`$ we have $`y=0,\ (\rho+E)^2=(1+E)^2+4I`$, so that $`\rho\gt 1`$ already at a finite negative time, at a point where $`E\gt 0`$. Hence for large finite $`B`$ the function $`\rho`$ crosses one before $`S_1`$. The parameters for which $`\rho`$ crosses one before or at $`S_1`$, together with those for which it does not cross and $`\rho(S_1)\gt 0`$, form an open set. Those for which it does not cross and $`\rho(S_1)\lt 0`$ form another open set. The two sets are disjoint and nonempty. Hence there is a $`B`$ for which $`E=\rho=0`$ hold simultaneously, with $`|\rho|\lt 1`$ on the way.

For a continuous matching with the interior we need a branch of exterior solutions with a parameter of its own. At the initial surface we take $`W=-w|_\Sigma`$ as the parameter. The state is then uniquely determined:

```math
\rho=0,\qquad O=I=\frac{W-1}{4\sqrt{1+W/3}},\qquad h_e=1/W.
\qquad\text{(A.4)}
```

We integrate (A.1) backwards in the direction of increasing $`z`$. At points where $`\rho+E=0`$ we use the differential equations directly, and we switch to the larger algebraic root only near the cone. If $`E_0\lt 1`$, then $`y,I`$ decay exponentially and $`|\rho-1|+|(\log O)'|\lesssim y+I`$. The same holds for small complex perturbations of the parameter. Hence the admissible values of $`W`$ form a relatively open set, the limit $`E_{\rm out}(W)`$ is real analytic, and $`\rho\lt 1`$ in the tail is preserved by the first-order expansion. For $`W=1`$ there is the vacuum solution $`\rho=\tanh(z-z_e),\ w=-{\rm sech}^2(z-z_e)`$, $`O=I=0`$. A right neighbourhood of it is admissible, and the limit of $`O/(W-1)`$ at the cone is positive.

When $`E_0`$ is small we also have $`W-1\lesssim E_0`$. On an interval where $`O\le\eta`$ we have $`|\rho^2-1+3y|\lesssim\eta`$. Starting from the cone, $`y_S\gtrsim y`$ as long as $`\rho\ge1/\sqrt2`$, so $`\int y\,dS`$ is bounded. After the orbit has entered $`|\rho|\le1/\sqrt2`$ we have $`\rho_S\le-1/4`$, and the time up to the first zero of $`\rho`$ is bounded. From $`(\log O)_S\le y`$ we get $`O\lesssim E_0`$, which closes the argument up to the first zero of $`\rho`$. After that, $`O`$ does not increase while $`\rho\le0`$, and the derivative is strictly negative at every zero of $`\rho`$. The orbit therefore cannot return to $`\rho=0`$ at a point where $`E=0`$. Hence (A.4) gives the desired bound.

Since $`\zeta`$ is uniformly bounded, the branch containing the vacuum end has a finite right end $`W_*\gt 1`$. Suppose that, as the right end is approached, the limiting flux of some subsequence lies in $`(0,1)`$. The above exclusion of small and large $`B`$ is uniform on this compact range of fluxes, so $`B`$ stays in a compact subset of $`(0,\infty)`$. By the formula for $`I/O`$, $`S_1`$ is bounded. Passing to the limit we obtain the same shooting conditions, and transversality rules out that $`\rho=\pm1`$ is touched on the way. So the branch could be continued further. That the flux tends to zero is already excluded by $`W-1\lesssim E_0`$. Hence $`E_{\rm out}(W)\to1`$.

*Numerical check (not used in the proof).* Direct integration of (A.1) for $`k=3`$ gives $`m_*\approx0.967,\ W_*\approx1.549`$. For $`m_*-m=10^{-2},10^{-4},10^{-6}`$ one finds $`E_{\rm in}\approx0.879,\,0.987,\,0.9987`$, and for $`W_*-W=10^{-2},10^{-4},10^{-6}`$ one finds $`E_{\rm out}\approx0.796,\,0.978,\,0.998`$. Along the way $`\rho\gt 1`$ on the inside and $`0\le\rho\lt 1`$ on the outside. When the solution is inserted into the radial equations (B.1), (B.2) in the coordinates $`(V,r)`$, the residual is within the error of the finite differences.

## A.4. From a single angular momentum to a smooth angular spectrum

Fix $`0\le m\le m_1\lt m_*`$ and $`1\le W\le W_1\lt W_*`$. Take $`k=3+\epsilon u`$, $`d\nu_\epsilon(k)=\nu_0(u)^2du`$, $`\nu_0\in C_c^\infty(-1,1)`$, positive in the interior of its support, $`\int\nu_0^2=1`$. We shall arrange that the limiting angular shape of the crossing branch is exactly $`\nu_\epsilon`$ on both sides. The total amplitudes are then real analytic functions $`E_{\rm in}^\epsilon(m), E_{\rm out}^\epsilon(W)`$, which converge in $`C^1`$ on the above compact intervals to the one-point functions.

Let $`\sigma`$ first be an arbitrary probability measure on $`[3-\epsilon,3+\epsilon]`$. On the inside we prescribe $`dO=dI=(m/2)d\sigma`$ at the respective turning points. For $`0\lt w\le k`$ take

```math
S_k=\int_w^k\frac{\sqrt k\,dv}{2vF(v)\sqrt{k-v}},\quad
 Z_k=\int_w^k\frac{\rho(v)\,dv}{2vF(v)},\quad
 H_\pm=\tfrac12\exp(-2Z_k\pm2S_k).
```

Since $`dz=-dw/(2wF)`$, the quantities $`S_k,Z_k`$ are the integrals $`\int dz/\zeta_k`$ and $`\int\rho\,dz`$ from the turning point. The angular equations therefore give $`dO=mH_+d\sigma,\ dI=mH_-d\sigma`$, and both vanish for $`w\gt k`$. We take the larger root of the last line of the constraint and obtain

```math
\begin{split}
 E&=m\int_{k\ge w} e^{-2Z_k}\sinh(2S_k)\,d\sigma,\\ 
 C_\zeta&=m\int_{k\ge w}\sqrt{1-w/k}\ e^{-2Z_k}\cosh(2S_k)\,d\sigma,\\ 
 \rho&=-E+\sqrt{E^2+1+w+2C_\zeta},\qquad F=\rho-E .
 \end{split}
\qquad\text{(A.5)}
```

For $`w\gt 3+\epsilon`$ we use the flat core. Both kernels vanish at the turning point. Fix a small $`w_b\gt 0`$. On $`w_b\le w\le3+\epsilon`$ the bootstrap assumption is that $`F`$ is at least half of its positive lower bound for the one-point solution. Given the history at larger $`w`$, the map (A.5) on a short interval of length $`d`$ has Lipschitz constant at most $`C\sqrt d`$ in $`(\rho,F)`$, and a contraction on successive intervals applies. For fixed fields, the $`L^1_v`$ difference of the kernels $`(k-v)^{-1/2}{\bf1}_{v\lt k}`$ at $`k`$ and $`k'`$ is at most $`4\sqrt{|k-k'|}`$, so the oscillation of the two integrands over the angular window is $`O(\sqrt\epsilon)`$. The difference of two shapes has zero mass, and a constant may be subtracted from the kernel. This gives

```math
\|\rho-\widetilde\rho\|_\infty+\|F-\widetilde F\|_\infty
                      \le C\sqrt\epsilon\,\|\sigma-\widetilde\sigma\|_{\rm TV}.
\qquad\text{(A.6)}
```

Comparison with the one-point solution closes $`F\gt 0,\rho\gt 1`$. At $`w_b`$ the functions $`H_\pm`$ also satisfy (A.6), and their oscillation over the angular window is $`O(\sqrt\epsilon)`$. The same argument applies to complex parameters and to local complex shapes with total mass one and bounded total variation.

In the tail we use the parameter $`t=\log(w_b/|w|)`$. The equations become

```math
\partial_t\log H_\pm=(\pm\zeta_k^{-1}-\rho)/F,\quad
 (\rho-1)(\rho+1+2E)=w+2(C_\zeta-E).
\qquad\text{(A.7)}
```

In $`C_\zeta-E`$ the function $`H_+`$ is multiplied by $`\zeta_k-1=O(w)`$, hence $`\rho-1=O(|w|+\sup|H_-|)`$. In a neighbourhood of the one-point tail $`\mathop{\mathrm{Re}}\nolimits[(1/\zeta_k+\rho)/F]\ge3/2`$, and therefore $`\sup|H_-|\le B_0e^{-3t/2}=:B(t)`$, $`|\partial_t\log H_+|\lesssim |w|+B`$. For one and the same solution the oscillation in $`k`$ of the logarithmic derivative is $`O(\epsilon |w|)`$. For two solutions let $`u=\sup_k|\Delta\log H_+|,\ v=\sup_k|\Delta\log H_-|,\ d_*=\sqrt\epsilon\|\Delta\sigma\|_{\rm TV}`$, where test trajectories are defined also for directions that carry no mass. By (A.7)

```math
\begin{split}
 u(t)&\lesssim d_*+\int_0^t [ (|w|+B)(u+d_*)+Bv]\,ds,\\ 
 v(t)&\lesssim d_*+\int_0^t [u+d_*+Bv]\,ds.
 \end{split}
```

First we get $`v(t)\lesssim(1+t)(d_*+\sup_{[0,t]}u)`$. Since $`|w|+(1+t)B`$ is integrable, this yields $`u\lesssim d_*`$. The lower bound for $`F`$ is thereby closed, and $`(\rho-1)/w`$ remains positive by (A.7). The function $`\mathcal H(k;\sigma)=H_+(\infty,k)`$ has positive upper and lower bounds for real parameters, satisfies (A.6), and depends analytically on the amplitude. At zero amplitude we use $`H_\pm`$ directly, and no division is needed.

On the outside we take at the initial surface

```math
dO=dI=\frac{W-1}{4\int\sqrt{1+W/k}\,d\sigma(k)}\,d\sigma(k)
```

and denote the flux densities by $`(W-1)H_\pm`$. We first solve the differential equations (A.1) on a fixed $`z`$-interval. There is no turning point and the coefficients are smooth in $`k`$, so a difference of shapes costs $`C\epsilon\|\Delta\sigma\|_{\rm TV}`$. At the end of the interval, where $`F\gt 0`$, the solution enters $`w=-w_b`$ transversally. From there on we argue as for (A.7), obtain the same estimates for $`\mathcal H`$, and preserve $`|\rho|\lt 1`$. On the outside $`w`$ need not be monotone along the whole way.

On each side we solve

```math
d\sigma=\frac{\mathcal H(k;\sigma)^{-1}\,d\nu_\epsilon(k)}
                     {\int\mathcal H(k';\sigma)^{-1}d\nu_\epsilon(k')} .
```

On probability measures the Lipschitz constant of the right-hand side in total variation is $`O(\sqrt\epsilon)`$, so there is a unique fixed point. For complex parameters we take a closed ball of measures with total mass one at a fixed small distance from $`\nu_\epsilon`$. The bound for the oscillation of $`\mathcal H`$ over the angular window shows that this ball is preserved and that the map is a contraction. Analytic dependence and Cauchy estimates give the stated $`C^1`$ convergence.

For each positive width we fix a slightly larger angular interval. In total variation $`\nu_\epsilon`$ depends smoothly on $`\epsilon`$, so the solution is smooth in the width as long as it is positive. To check smoothness in the turning region, we translate $`w,k,v`$ simultaneously by $`b`$, so that the domain of integration and the square-root singular kernel in (A.5) do not change. The other factors and the target shape $`\nu_\epsilon(k+b)`$ depend smoothly on $`b`$, and the tail is computed from the translated cut point. The above contraction on successive intervals and the fixed point for the shape give parameter derivatives of every order in the spaces of continuous functions and of measures. By uniqueness this is the translate of the original solution. Hence $`\rho,F,\mathcal H`$ are smooth in the regular region, and $`\sigma`$ has a smooth density. The integrable singular kernels in the stress–energy are treated by the same simultaneous translation. Take the signed $`\zeta`$ as the phase-space variable at the turning point. Substituting $`v=k(1-t^2)`$ one sees that $`S_k`$ extends to a smooth odd function and $`Z_k`$ to a smooth even function, so the two branches join to a smooth distribution. The shape is a smooth square divided by a smooth positive function, and the energy spectrum can also be taken to be a smooth square.

## A.5. Matching at the cone and the detection region

Take profiles whose total fluxes on the two sides also agree. At the cone $`x`$ tends to a positive finite limit, and by multiplying the exterior with a common length constant we make $`x_c`$ the same on both sides. By (A.7)

```math
h_c=(1-\int k^{-1}dO|_{\mathcal F})/(1+E_0),\qquad
                     e^{\psi_c}h_c=2x_c .
```

Let $`P=p_r\gt 0,\ q=L/(rP)`$. Then $`J=Vp_V+rp_r=rP[1-e^\psi(h+q^2)/(2x)]`$. By (A.2)

```math
\begin{split}
 q_o&=\frac{h(\sqrt k+\sqrt{k-w})}{1+\rho},\qquad
 q_i=\frac{h\,|w|}{(1+\rho)(\sqrt k+\sqrt{k-w})},\qquad
 |\partial_k q_\pm|=\frac{q_\pm}{2k\zeta_k},\\ 
 \Phi&=r^2\int P^3 f\,dP=\frac{O_k\ \text{or}\ I_k}{4\pi^2 q^4},\\ 
 M_j&=8\pi^2\int q^{j+1}\Phi\,dq
           =\int\frac{q_o^{j-2}dO+q_i^{j-2}dI}{k\zeta_k}.
 \end{split}
\qquad\text{(A.8)}
```

Here $`O_k,I_k`$ are the densities with respect to $`dk`$, and in the second line we used $`|J|=rPq\sqrt k`$. At the cone $`q_o=h_c\sqrt k`$. On $`\Sigma`$ we have $`q_o q_i=h_e`$ and $`\Phi_i(h_e/q)=(q^2/h_e)^4\Phi_o(q)`$. At the initial surface

```math
M_2=\frac{W-1}{2}
        \frac{\int(k\sqrt{1+W/k})^{-1}d\sigma(k)}
             {\int\sqrt{1+W/k}\,d\sigma(k)} ,
```

which tends to the one-point value $`(W-1)/(2(W+3))`$. At the initial surface the values of $`q`$ on both branches lie in a compact subinterval of $`(0,\infty)`$.

Write $`p_*=2/a,\ d=|w|`$. From (A.7) we first get $`I=O(d^{3/2})`$, $`\rho-1=O(d),\ O-O_0=O(d),\ F-a=O(d)`$. Moreover

```math
w\partial_w\log I_k=(\rho+\zeta_k^{-1})/F=p_*+O(d),\qquad
 w\partial_w\log O_k=(\rho-\zeta_k^{-1})/F=O(d).
```

At zeros of the density we use $`H_\pm`$ without the factor of the shape. Hence $`I_k=d^{p_*}i(w,k)`$, where $`i`$ and any fixed number of its derivatives $`\partial_k,\ w\partial_w`$ are bounded. This follows order by order from the equations and the algebraic root. Derivatives with respect to the profile parameters may cost in addition a fixed power of $`1+|\log d|`$.

Now drop $`I`$ and solve for an analytic crossing solution with the same shape at the cone and the same $`x_c`$. Then $`\rho-1`$ is divisible by $`w`$, and the equations for $`\partial_w O_k`$ and $`x_w=-x(\rho-1)/(2wF)`$ are regular. Subtract this from the actual solution. The right-hand side contains in addition only $`O(d^{p_*-1})`$ and a smooth Lipschitz difference. Hence $`O_k,\rho,x`$ and their weighted derivatives as above differ from that solution by $`O(d^{p_*})`$. The differences of $`h,e^\psi`$ and of the crossing density are $`O(d^{p_*-1})`$. Since

```math
x_w(0)=-x_ch_c/(4a),\qquad
             \lim_{x\to x_c}\frac{x_c q_i}{|x-x_c|}=\frac a{\sqrt k},
```

the same comparison can be made in the variable $`y=x-x_c`$. On fixed compact portions the derivative of $`q_i/|y|`$ with respect to $`k`$ is bounded away from zero. Hence on the adhering branch $`\Phi_i`$ is $`|y|^{p_*-4}`$ times a bounded function of $`y,q/|y|`$, and any fixed number of derivatives in the angular ratio and in $`y\partial_y`$ is bounded too. The adhering branch contributes $`M_j=O(|y|^{p_*+j-2})`$. Each ordinary derivative in space or direction costs at most one power. So $`M_0,M_2`$ match to every integer order $`j\lt p_*-2`$, and the angular density matches to every order $`j\lt p_*-4`$. Ordinary derivatives are taken here only in the range allowed by the exponents.

Let $`s_c=-\log V,\ Y_x=2e^\psi,\ Y(x_c)=0`$. Then

```math
V^{-2}g=-ds_c\,dY+G\,ds_c^2+x^2d\omega^2,\qquad
 G=e^\psi x(1-\rho)=-wx^2,\quad G_Y(0)=a.
\qquad\text{(A.9)}
```

From (A.2) one sees that, with $`\log V`$ as evolution parameter, the maximal outward speed is $`x(\rho-1)/2`$. Its linearisation at the cone has rate $`-a`$, and it is strictly negative outside the cone. Inside the cone $`w`$ decreases strictly from infinity to zero, and every nonradial null line has at most one turning point, which is simple. Take $`x_0=x(w=2)`$. This lies beyond the turning points and inside the cone, and the unit tangent $`n`$ along $`x=x_0`$ satisfies $`4\pi r^2T_{nn}=w^{-1}\int\zeta_k^{-1}dC\gt 0`$. The massless stress–energy tensor is trace-free, and the scalar curvature vanishes. By $`\rho\gt 1`$ and the limit $`x\rho\to1`$ at the axis, $`\min_{[0,x_0]}(e^\psi h/2-x)\gt 0`$. Hence every non-flat profile provides the input for (G2).

## A.6. A connected curve to the critical end

For the one-point functions $`f(m)=E_{\rm in}(m),\ g(W)=E_{\rm out}(W)`$ choose common regular values $`e_i\uparrow1`$. Both functions are analytic and nonconstant, so there are at most countably many critical values. Let $`m_i,W_i`$ be the parameters at which the respective function attains $`e_i`$ for the last time. Afterwards each function is strictly larger than $`e_i`$, and its derivative at that point is positive. For two consecutive indices $`i,i+1`$ take a common regular value $`b_i\lt 1`$ strictly larger than the maxima of the two functions on $`[0,m_{i+1}]`$ and $`[1,W_{i+1}]`$. Let $`M_i^*,W_i^*`$ be the parameters at which they attain $`b_i`$ for the first time.

For $`l=i,i+1`$ consider the rectangle $`[m_l,M_i^*]\times[W_l,W_i^*]`$. The function $`f-g`$ is positive on the lower and the right side and negative on the left and the upper side, except at the two endpoints of the diagonal. Its zero set contains a path joining these two endpoints. Indeed, there are only finitely many zeros that are critical for both functions, and elsewhere the zero set consists of regular arcs. After an analytic change of each of the two variables the zero set near a critical point is $`\pm X^r=\pm Y^s`$. So the point is either isolated or the end of an even number of half-arcs, each of which has an analytic parametrisation by integer powers. Remove small neighbourhoods of these points and of the corners. The remaining compact regular zero set consists of finitely many arcs and circles. In the resulting finite graph only the two corners have odd degree, so they lie in the same component. The path for $`l=i`$ and the path for $`l=i+1`$ both end at the common high point. Following the first forwards and then the second backwards gives a path from $`e_i`$ to $`e_{i+1}`$ along which the flux is never below $`e_i`$.

The endpoints of every such pair of rectangles are regular. By the $`C^1`$ convergence in Section A.4, the endpoints and all signs on the boundary are preserved for a sufficiently narrow angular window, and the same argument applies. At the endpoint shared by two consecutive portions we keep $`E_0=e_{i+1}`$ and use the implicit function theorem to adjust $`m,W`$ while the angular window is narrowed. Each window only has to serve its two adjacent endpoints. The initial portion is joined from $`m=0,\ W=1`$ to the first prescribed endpoint by means of a common high point in the same way. One can take $`m=\mu^2`$, because $`f'(0),g'(1)\gt 0`$ and $`(W-1)/m`$ is smooth and positive. At the junctions of the arcs we use monotone reparametrisations that are flat to infinite order, which allows us to insert constant pieces of any finite length. The junctions accumulate only at infinity. This proves Proposition A. $`\square`$
