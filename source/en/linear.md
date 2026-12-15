# L. First-order cancellation at the Fermi surface

Let $K_Q(x,y)=Q(x,y)/|x-y|$ and $v_q=(3/\pi)^{1/3}q^{1/3}$. Translated Hardy gives $\|K_Q\|_{\rm HS}^2\le4\operatorname{Tr}(-\Delta)Q$. For fixed $Z$, $q$ is bounded and $R$ is trace class, so the traces below exist. For a smooth real weight $w$ compactly supported in the unit annulus we prove
$$
 |\operatorname{Tr}w(\cdot/b)(K_Q-v_q)R|
 \le C H_b^0 \Lambda_b(\sqrt{z_b}+z_b).\tag{L1}
$$
Constants are uniform for families of weights with uniform derivative bounds through a fixed finite order. The key is to factor out $H$ in the first-order operator. A single commutator then controls this factor in opposite-sign pairings.

## 1. Replacing the kernel under the Coulomb weight

Put $x=bz$, scale $H$ unitarily and divide by $k^2$ to obtain
$$
P=-\lambda^2\Delta_z/2+V(z),\qquad V(z)=-\Phi(bz)/k^2,\qquad
\kappa(z)=\sqrt{-2V(z)}.
$$
Use the geodesic coordinates $y=\exp_z(s\omega)$ of B1 with metric $\kappa^2 dz^2$ and $dy=s^2 J\,ds\,d\omega/\kappa(y)^3$. Set $m=\sqrt J$ and $f_0(v)=(\sin v-v\cos v)/v^3$. Let $\zeta$ be a smooth cutoff supported close to zero and equal to one near zero. For each spin define
$$
\begin{aligned}
Au(z)&=w(z)\left[\frac{2\kappa(z)}{\pi\lambda^2}
\int_0^\infty \zeta(s)s f_0(s/\lambda) M_z(s)\,ds
 -\frac{v_q(bz)}k u(z)\right],\\
M_z(s)&=\frac1{4\pi}\int_{S^2}m\sqrt{\frac{\kappa(z)}{\kappa(y)}}u(y)\,d\omega .
\end{aligned}\tag{L2}
$$
Both endpoints lie in $D'_b/b$. Continue to denote the scaled $\chi R\chi$ by $U$, so $\operatorname{Tr}A U=\operatorname{Tr}A R$.

Let $S_0$ be the short-time smoothed projector in B1 and $Q_s$ the operator writing the integral term of (L2) with kernel $w(z)\lambda Q_s(z,y)/|z-y|$. Within the short-time plateau, B1, Eq. (8), gives
$$
 |Q_s-\zeta S_0|\le C\lambda^{-3}(s+\lambda)(1+s/\lambda)^{-2}.
$$
Indeed, at $s=0$ both amplitudes are $\kappa(z)^3 f_0(s/\lambda)/(2\pi^2)$ with $s/\lambda$ fixed. The volume and distance factors are smooth. Radial integration bounds the Coulomb-weighted squared kernel difference by $C\lambda^{-2}\Lambda_b$. The bounded version of B1, Eq. (7), and the short-time kernel bound beyond a fixed distance give the same estimate for $\mathbf1_{P<0}-\zeta S_0$. Both steps require only uniform short-time estimates. Returning to physical coordinates multiplies by $1/b$, giving $CH_b^0 \Lambda_b$. Coulomb-weighted Cauchy–Schwarz with (W5) yields
$$
 |\operatorname{Tr} w(\cdot/b)(K_Q-v_q)R-k\operatorname{Tr}A U|
 \le C H_b^0 \Lambda_b\sqrt{z_b}.\tag{L3}
$$
This already includes all distant pairs.

## 2. Factoring out the energy

Take $\xi=1$ on both endpoint supports of (L2), supported in $D'_b/b$. For both $T=A,A^*$ we have $\|T\|\lesssim \Lambda_b$ and a decomposition
$$
\begin{aligned}
 T&=\mathcal B P+\mathcal C,\qquad
 \|\mathcal B\|+\lambda^{-1}\|\mathcal C\|\lesssim \Lambda_b,\\
 \|[P,\mathcal B]u\|&\lesssim \lambda \Lambda_b(\|\xi u\|+\|\xi\lambda\nabla u\|).
\end{aligned}\tag{L4}
$$
Both endpoints of the kernels of $\mathcal B,\mathcal C$ lie where $\xi=1$. Schur gives the first rough bound. Prove the rest first on smooth functions.

**Oscillatory integrals.** On $s\asymp r\ge\lambda$ a kernel $r^{-3}e^{\pm i s/\lambda}a$ with $|(r\partial_{z,y})^j a|\le C_j$ has operator norm $O(\lambda/r)$. Divide both variables into cubes of side a small constant times $r$. Each cube meets only boundedly many partners. After dilation to unit scale, $s/r$ is close to a constant times Euclidean distance, so the transverse two-dimensional mixed Hessian minor is uniformly invertible. Fix the longitudinal coordinates and compose the transverse operator with its adjoint. For small cubes the input gradient of the phase difference is bounded below by a constant times the transverse output separation $d$. Integration by parts gives kernel bound $C_N(1+rd/\lambda)^{-N}$. Take the square root of the Schur bound and integrate the longitudinal coordinates. Thus $A^*-A$ has norm at most $C\lambda \Lambda_b$. Indeed the smooth amplitudes agree on the diagonal, gaining a factor $r$ on each dyadic annulus. For $s<\lambda$ apply Schur directly to $C\lambda^{-2}s^{-1}\cdot s$. Hence we need only decompose $A$.

**Spherical means.** The conformal change of B1 §6 and angular integration by parts give
$$
\begin{aligned}
M_z(s)&=u(z)\operatorname{sinc}(s/\lambda)
+\frac{\lambda}{s}\int_0^s\sin((s-t)/\lambda)tD_z(t)\,dt,\\
D_z(t)&=\int_{S^2}[c_0(z,t,\omega)u(y)+\lambda^{-2}c_1(z,t,\omega)(Pu)(y)]\,d\omega .
\end{aligned}
$$
Here $y=\exp_z(t\omega)$, and the coefficients $c_i$ are smooth and bounded. The factor $t^{-2}$ in the angular term cancels against $m-1=O(t^2)$. For the homogeneous term use
$$
\int_0^T v f_0(v)\operatorname{sinc}v\,dv=(1-\operatorname{sinc}^2 T)/2
$$
and integrate by parts on the cutoff to get multiplier $w\kappa/\pi+O(\lambda^2)$. By the local Weyl diagonal formula $q(bz)=k^3[\kappa(z)^3/(3\pi^2)+O(\lambda)]$, subtraction of the original multiplier leaves $O(\lambda)$.

Interchange $s,t$ in the integral term and set
$$
G(t)=\int_t^\infty\zeta(s)f_0(s/\lambda)\sin((s-t)/\lambda)\,ds .
$$
The kernel acting on $Pu$ is $\mathcal B$, of the form $\lambda^{-3}G(t)c(z,t,\omega)/t$ with $c$ smooth. The kernel acting on $u$ has an extra factor $\lambda^2$. For $t\ge\lambda$ set $s=t+v$, expand the exponentials in $f_0$ and integrate absolutely in $v$ to obtain
$$
G(t)=\sum_\pm e^{\pm it/\lambda}g_\pm(t),\qquad
 |\partial_t^j g_\pm(t)|\le C_j\lambda^2 t^{-1-j}.
$$
Thus for $t\asymp r$ the kernel of $\mathcal B$ is the preceding oscillatory kernel times $r/\lambda$, with norm $O(1)$ per annulus.

**One commutator.** Let $X=(z+y)/2,Y=z-y$. On distance annuli larger than $\lambda$ the amplitude $a$ after phase removal remains $O(r^{-2}/\lambda)$ under differentiation by $\partial_X,r\partial_Y$, since $t=s$ is $|Y|$ times a smooth function of $X,|Y|,Y/|Y|$. Applying $P_z-P_y$ to the kernel cancels the zeroth-order phase terms by the endpoint eikonal equations. The remaining terms are constant multiples of
$$
\lambda(\nabla_z s\cdot\nabla_z-\nabla_y s\cdot\nabla_y)a,
\quad \lambda(\Delta_z s-\Delta_y s)a,
\quad \lambda^2(\Delta_z-\Delta_y)a.
$$
Since $\nabla_z s+\nabla_y s=O(r)$ and $\Delta_z-\Delta_y=2\partial_X\cdot\partial_Y$, each gains a factor $O(\lambda)$, also after differentiation. Thus the commutator norm per annulus is $O(\lambda)$.

For $t\lesssim\lambda$ we have $|G^{(j)}(t)|\lesssim_j\lambda^{1-j}$. Write the kernel action as a translation integral $\int a(z,Y)u(z-Y)\,dY$. At fixed $Y$ the derivatives in $z$ through order two are bounded by $C\lambda^{-2}|Y|^{-1}\mathbf1_{|Y|\lesssim\lambda}$. Commuting kinetic energy gives only $\lambda^2\Delta_z a$ and $\lambda\nabla_z a$ times $\lambda\nabla$ on the input. The potential difference is $O(\lambda)$. Integration yields (L4). Use smooth distance partitions and extend by local $H^2$ approximation.

## 3. Same-sign compressions and opposite-sign pairings

We use spectral separation only in Hilbert–Schmidt norm. Write $E_d=\mathbf1_{|P|\le d}$ and $e=\epsilon_b/k^2$, so $\lambda e=\eta_b$. For any spectral slice $F$ write $e_F=\operatorname{Tr}F|P|S_b$. If $|P|\ge d$ there, (W0) gives
$$
\|UF\|_{\rm HS}^2\le 2e_F/d.
$$
If $F$ also has one sign, then $\|FUF\|_1\le e_F/d$, since (W0) controls the traces of the positive and negative parts on their respective support projections. Apply this to the union of adjacent same-sign slices.

By (W2) and (L4), setting $a'=\lambda/M$ gives
$$
\begin{aligned}
\|T E_d\|&\lesssim \Lambda_b(\lambda+d),\qquad
\|T E_d\|_{\rm HS}\lesssim \Lambda_b(\lambda+d)\|\xi E_d\|_{\rm HS},\\
\|\xi E_{a'}\|_{\rm HS}&\le \lambda^{-1}\sqrt{m_b},\qquad
\|\xi E_d\|_{\rm HS}^2\lesssim\lambda^{-3}d\quad(\lambda\le d\le1).
\end{aligned}
$$
The first line uses $\|\xi P E_d\|_{\rm HS}\le d\|\xi E_d\|_{\rm HS}$. For both endpoints in $E_{a'}$, insert $\xi$ at the output and use $\|U\|\le1$ to bound the pairing by $C \Lambda_b m_b/\lambda$. For the remaining pairs in $E_\lambda$ at least one endpoint is farther than $a'$ from zero. Using $\|T E_\lambda\|_{\rm HS}\lesssim \Lambda_b$ bounds the pairing by $C\Lambda_b\sqrt{e/a'}$.

Slice the remaining pairs by the larger $|P|$. Split $(\lambda,1]$ dyadically by sign, then group $|P|>1$ into one slice per sign. Count zero as nonnegative. Denote the larger end by $F$. For finite slices take upper endpoint $d$ and lower endpoint at least $d/2$. For the last set $d=1$. For equal signs with $|P|\ge d/4$ also at the other end, use the trace-norm bound on the union and $\|T E_d\|\lesssim \Lambda_b d$, replacing this by $\|T\|\lesssim \Lambda_b$ on the last slice. Each slice occurs boundedly often, giving a total of $O(\Lambda_b e)$.

Otherwise denote the other end by $G$. For endpoint spectral values $p,q'$ we have $|q'|\lesssim |p-q'|$. By the joint spectral theorem for the left and right spectral measures on Hilbert–Schmidt space,
$$
\|F\mathcal B P G\|_{\rm HS}\lesssim\|F[P,\mathcal B]G\|_{\rm HS}.
$$
Indeed $F\mathcal B G$ is Hilbert–Schmidt by the input support and local spectral trace bound. Left and right spectral projections give an orthogonal two-variable decomposition. Compare $|q'|^2$ and $|p-q'|^2$ within the same square integral, first on bounded spectral intervals and then by passage to the limit. For $G\le E_d$ use (W2) and the local kinetic identity on a slightly larger annulus to obtain
$$
 \|\xi G\|_{\rm HS}+\|\xi\lambda\nabla G\|_{\rm HS}\lesssim\lambda^{-3/2}\sqrt d.
$$
When both magnitudes exceed one with opposite signs, let $G$ denote the negative end. The bound still holds with $d=1$. Apply the same kinetic identity to each negative eigenstate, drop its negative energy and use the local bound on $q$. By (L4),
$$
\|F T G\|_{\rm HS}\lesssim \Lambda_b\sqrt{d/\lambda}.
$$
Pairing with $UF$ costs at most $C\Lambda_b\sqrt{e_F/\lambda}$ per slice. Each larger end has boundedly many partner sets. Use adjoints to reverse orientation and count a same-slice pairing once. Cauchy–Schwarz over $O(\Lambda_b)$ slices gives in total
$$
 |\operatorname{Tr}A U|\lesssim
 \frac{\Lambda_b}\lambda\left[m_b+\sqrt{(M+\Lambda_b)\eta_b}+\eta_b\right].\tag{L5}
$$
Together with (L3) this proves (L1).

## 4. Summing the estimates

Use a smooth partition with $B=2^j$, allowing fixed enlargements throughout. Fix $T\ge1$ and take $M=T\max(1,B^{-3/8})$. By (W1),
$$
 \sum_b H_b^0(M+\Lambda_b)\eta_b
 \lesssim (T+\ln Z) Z^{1-\sigma/5}.
$$
Use $\sum_{B\le1} B^{1/8}<\infty$ inside and geometric sums on either side of $B=Z^{2\sigma/5}$ outside. Since $\sum H_b^0=O(Z\ln Z)$, Cauchy–Schwarz also makes the square-root terms $o(Z)$.

For small $B$ narrowing the window decreases its trace, so (V) with $r_*=bB^{-1/4}$ yields $m_b\lesssim B^{1/16}$. Inside $H_b^0=Z$ and outside $H_b^0=ZB^{-3}$. Thus $Z^{-1}H_b^0(m_b+\sqrt{m_b})$ has a summable majorant independent of $T,Z$. For fixed $B$ take the upper limit as $Z\to\infty$, then use the fixed-annulus narrow-window estimate and let $T\to\infty$. The total contributions of (W5), (W6) and (L1) are respectively $o(Z\ln Z)$, $o(Z)$ and $o(Z\ln Z)$.

**Nuclear ball.** Let $D=\{|x|<K/Z\}$ with $K$ fixed. By E §4, $P=\gamma,Q$ has mass $O_K(1)$ in $2D$ and cutoff kinetic energy $O_K(Z^2)$ on a slightly larger ball. Lieb–Thirring and interpolation give $\int_{2D}\rho_P^{4/3}\le C_K Z$. For $x\in D$ and $y\in2D$ the exchange bound on the cutoff matrix gives $O_K(Z)$. For $y\notin2D$ use $|x-y|^{-1}\le Z/K$ and $P^2\le P$ to bound the contribution by $(Z/K)\int_D\rho_P$. Thus quadratic exchange, the convex density remainder and the linear terms on the nuclear ball are all $O_K(Z)$, using Cauchy–Schwarz and Hölder for the last.

**Far tail.** In $|x|\gtrsim Z^{-1/5}$ the bounds (Y1)–(Y2) for $\gamma,Q$ give quadratic exchange and the integral of the $4/3$ power of the density of order $O(Z)$, likewise the linear terms. Thus $X[R]=o(Z\ln Z)$, $\mathcal L(\mathbb R^3)=O(Z)$ and $\operatorname{Tr}(K_Q-v_q)R=o(Z\ln Z)$. Expanding gives
$$
\begin{aligned}
 &(X[\gamma]-L[n])-(X[Q]-L[q])\\
 &\quad=\operatorname{Tr}(K_Q-v_q)R+X[R]-C_x\mathcal L(\mathbb R^3)
 =o(Z\ln Z).
\end{aligned}\tag{T}
$$
