# B1. The logarithmic exchange term on fixed compact sets

We use [standard local semiclassical functional calculus, finite-time propagation and stationary phase with parameters](https://math.berkeley.edu/~zworski/semiclassical.pdf). [Ivrii's local exchange estimates](https://arxiv.org/abs/0708.3934) give related Weyl bounds. We work on a fixed smooth compact region, taking $h\downarrow0$ only after fixing it. No uniformity is assumed as the region approaches the nucleus or infinity. The central issue is the cross term between the sharp and short-time smoothed projectors. Direct Cauchy–Schwarz loses a necessary power of $h$. Cancellation in spherical means avoids this loss.

## 1. Local statement

Let $H_h=-h^2\Delta/2+V$, $P=\boldsymbol1_{(-\infty,0)}(H_h)$ and $k(x)=\sqrt{-2V(x)}$. Let $K$ be compact in an open set where $V$ is smooth and strictly negative. Constants may depend on a small neighborhood. With $P$ the single-spin projector define
$$
X_P(x)=\int \frac{|P(y,x)|^2}{|y-x|}\,dy,
\quad L_P(x)=\frac34(3/\pi)^{1/3}(2P(x,x))^{4/3}.
$$

We impose the following local hypotheses.

1. On a slightly larger compact neighborhood of $K$, almost every zero-energy trajectory starting above the neighborhood stays in the smooth region for each finite time interval, with respect to Liouville measure. Write $p=|\xi|^2/2+V$, let $Y$ denote position along the trajectory, let $K_+$ denote the neighborhood and put $d\Sigma=dx\,d\xi\,\delta(p)$. We require the union of initial conditions returning to their starting position during the interval to have measure zero, regardless of the final momentum. Equivalently,
$$
\forall\,0<a<b<\infty,\quad
\Sigma\bigl(\{(x,\xi)\in p^{-1}(0):x\in K_+,\;
\exists\,t,\ a\le |t|\le b,\ Y(t;x,\xi)=x\}\bigr)=0.
$$

2. We use standard local semiclassical calculus, specifically local pseudodifferential expansions for smooth compactly supported energy cutoffs, finite-time propagation in compact phase space and arbitrary-order decay on $K$ of the negative spectrum far below the local potential. These are standard local properties for smooth semibounded Schrödinger realizations without boundary. For Coulomb singularities we propagate only along compact trajectory segments avoiding them. Section 7 explains the localization.

Our goal for arbitrary $w\in C_c^\infty(K^\circ)$ is
$$
\int w(x)(X_P(x)-L_P(x))\,dx
=\frac{h^{-2}\log(1/h)}{36\pi^3}\int w\,\Delta V\,dx
+o_K(h^{-2}\log(1/h)).
\tag{1}
$$
Without the no-return assumption the method still gives an $O_K$ bound at this scale but leaves the coefficient undetermined.

## 2. Short-time projector and local spectral windows

Choose real even $\rho\in\mathcal S$ with $\widehat\rho$ equal to one near zero and supported in sufficiently short times. Use $f=\boldsymbol1_{(-\infty,0)}*\rho$ to define $S=f(H_h/h)$ and $Q=P-S$. The function $f$ need not be positive. It tends to one at negative infinity and zero at positive infinity. Its difference from the step decays rapidly at both ends. More precisely, choose $\chi\in C_c^\infty$ equal to one near $0$, replace $S$ by $\chi(H_h)f(H_h/h)+[(1-\chi)\boldsymbol1_{(-\infty,0)}](H_h)$ and define $Q$ accordingly. We use this latter definition below. All windows lie within a small fixed energy band.

We use two short-time estimates. The first holds for any fixed nonnegative rapidly decreasing function $b$ of sufficiently short Fourier support and fixed microlocal cutoff $A$. Let $A$ have principal symbol $a$ and compact initial support near $K$. Write $p=|\xi|^2/2+V(x)$ and $d\Sigma=dx\,d\xi\,\delta(p)$. Then
$$
h^2\operatorname{Tr} A^* \chi(H_h)^2 b(H_h/h)A
=(2\pi)^{-3}\int b\, \int|a|^2d\Sigma+o_A(1).
\tag{2}
$$
The energy cutoff $\chi$ equals one near zero energy. For the spatial diagonal kernel the same leading term holds with $dx$ removed. Use the propagator kernel and Fourier inversion. Near $t=0$ apply stationary phase in the two normal variables $(t,p)$, with Hessian determinant $-1$. There are no other short returns. A nonnegative majorant gives a uniform diagonal bound $O(h^{-2})$ for windows of width $h$. Any rapidly decreasing measurable window also admits a majorant. Choose a nonnegative Schwartz function $b_0$ of very short Fourier support exceeding one on $[-1,1]$. Sum integer translates of $b_0$ weighted by suprema over the corresponding unit intervals. This yields a nonnegative rapidly decreasing majorant of very short Fourier support. In particular,
$$
|Q(y,x)|+|h^{-1}(H_yQ)(y,x)|\le C h^{-2}
\tag{3}
$$
on the compact region, by spectral Cauchy–Schwarz and the diagonal estimate.

The second estimate is the narrow-window bound needed in §3. For fixed nonnegative Schwartz $b$ with arbitrary fixed compact Fourier support and a smooth spatial cutoff $\phi$, hypothesis 1 gives
$$
\lim_{h\to0}h^2\operatorname{Tr}\,\phi\, b(H_h/h)\chi(H_h)^2\phi
=(2\pi)^{-3}\int b\,\int \phi^2d\Sigma.
\tag{4}
$$
To prove the extension split $\widehat b$ into a short-time part and a finite-time part away from zero. Denote the latter's inverse transform by $b_1$. Remove from the initial energy surface the null set of nonsmooth paths and spatial returns, covering these directions by an arbitrarily small open set with smooth cutoff. On the remaining good compact set the endpoint stays uniformly separated from the starting point over the relevant times. Finite-time propagation makes this part $O(h^\infty)$ near the diagonal. Away from $p=0$ use nonstationary phase in time or rapid decay of $b_1(E/h)$. Bound the trace on the bad set by spectral Cauchy–Schwarz and a nonnegative short-time majorant of $|b_1|$. Specifically for initial cutoff $A$ on the bad set,
$$
|\operatorname{Tr}\,\phi b_1(H_h/h)\chi(H_h)^2 A|
\le
\big(\operatorname{Tr}\,\phi |b_1|(H_h/h)\chi(H_h)^2\phi\big)^{1/2}
\big(\operatorname{Tr}\,A^* |b_1|(H_h/h)\chi(H_h)^2 A\big)^{1/2}.
$$
After multiplication by $h^2$, (2) bounds the upper limit by a constant times the square root of the bad-set measure. Dependence on cutoff derivatives enters only the $o(1)$ term for fixed cutoff. Take $h\downarrow0$ before shrinking the bad set. This gives (4). One may first choose a compact subset of good directions, localize near it and treat the rest as bad, without assuming the return set closed.

## 3. Row mass of the sharp spectral error near the diagonal

Write $Q_j=(H_h/h)^jQ$. The key assertion is
$$
\lim_{d\downarrow0}\limsup_{h\downarrow0}
\sup_{h\le r\le d}
\frac{h^2}{r}\int_K dx\int_{|y-x|<r}|Q_j(y,x)|^2dy=0,
\qquad j=0,1.
\tag{5}
$$
Without the no-return assumption the right side can be replaced by a finite constant.

First, for any $u\in\operatorname{Dom} H_h$ and $x\in K$ we have the local quasimode estimate
$$
\int_{|y-x|<r}|u(y)|^2dy
\le C r\big(\|u\|_2^2+\|H_hu/h\|_2^2\big),
\quad h\le r\le d_0 .
\tag{6}
$$
On $p=0$, $|\xi|$ stays uniformly away from zero. Partition into finitely many directions. Rotate coordinates on each piece so that $p=e(y,\xi)(\xi_1-a(y,\xi'))$ with $e$ elliptic and $a$ real. Let $B$ localize to this piece. Using transverse self-adjoint quantization $a^w(y_1,y',hD')$ we have
$$
(hD_1-a^w)Bu=R H_hu+O_{L^2\to L^2}(h)u
$$
with $R$ uniformly bounded. This follows by symbol multiplication with properly supported cutoffs keeping all differentiation in the smooth region. Integrate the energy inequality along $y_1$, taking one $L^2_{y'}$ slice in a fixed bounded chart as initial data. This gives $\sup_{y_1}\|Bu(y_1,\cdot)\|_2\le C(\|u\|+\|H_hu/h\|)$. The integration length is at most $2r$. The elliptic complement is handled by an $O(\|H_hu\|+h\|u\|)$ bound in $L^2$. This proves (6).

Take $0<\epsilon<1$ and split
$$
Q=R_\epsilon+F_\epsilon(H_h/h)\chi(H_h),
\quad R_\epsilon=\big(\boldsymbol1_{H_h<0}-f(H_h/(\epsilon h))\big)\chi(H_h),
\quad F_\epsilon(v)=f(v/\epsilon)-f(v).
$$
Let $\phi=1$ on $K$ with slightly larger support still satisfying the assumptions. For $0\le j\le2$ a nonnegative majorant and (4) give
$$
\limsup_{h\to0} h^2\|(H_h/h)^j R_\epsilon\phi\|_{\rm HS}^2\le C\epsilon.
$$
since $|v|^{2j}|\boldsymbol1_{v<0}-f(v/\epsilon)|^2$ is bounded by a short-time nonnegative majorant independent of $\epsilon$ after rescaling, of the form $b(v/\epsilon)$ with integral $O(\epsilon)$. Apply (6) to each column $u(y)$ and integrate in the starting point $x$ to control the narrow remainder window in (5).

On the other hand $\widehat F_\epsilon$ is smooth and supported in a fixed time interval away from zero, being proportional to $(\widehat\rho(\epsilon t)-\widehat\rho(t))/t$. The same holds for the transform of $v^j F_\epsilon(v)$. As in (4), split $\phi$ into good and bad parts only on the input side $x$. The good part is $O(h^\infty)$ in a uniform small diagonal tube. For the bad cutoff $A$ choose a short-time positive majorant of $|v|^{2j}|F_\epsilon(v)|^2$ and apply (2) to get
$$
\limsup_{h\to0}h^2\|(H_h/h)^j F_\epsilon(H_h/h)\chi(H_h)A\|_{\rm HS}^2
\le C_\epsilon\int |a|^2d\Sigma,\quad 0\le j\le2 .
$$
Since localization acts only on the input, applying $H_y$ in (6) produces no commutator with the bad cutoff. Fix $\epsilon$, then make the bad-set measure sufficiently small and choose the corresponding tube radius. Finally let $\epsilon\downarrow0$. This proves (5). Applying (2) and (6) directly without splitting times gives the $O$ version with no return restriction.

By (3), (5) and $\|Q\phi\|_{\rm HS}^2=O(h^{-2})$,
$$
\int_K dx\int\frac{|Q(y,x)|^2}{|y-x|}\,dy=o(h^{-2}\log(1/h)).
\tag{7}
$$
For $r<h$ use (3), for $h\le r\le d$ use (5) on dyadic intervals, and for $r>d$ use the Hilbert–Schmidt bound. The linear term remains to be controlled.

## 4. A uniform short-time formula on two distance scales

Near $K$ define the Jacobi metric $g=k^2dy^2$. Let $s=d_g(x,y)$ and $y=\exp_x^g(s\omega)$, with $\omega\in S^2$ expressed in an orthonormal frame. Write
$$
d=|y-x|,\qquad d\operatorname{vol}_g=J(s,\omega)s^2ds\,d\omega,
\quad dy/d= s B(s,\omega) ds\,d\omega,
\quad B=\frac{sJ}{d k(y)^3}.
$$
Then $J=1+O(s^2)$ and $B(0,\omega)=k(x)^{-2}$. Below, derivatives in $s$ hold $u=s/h$ fixed and act on a short-time parametrix truncated at sufficiently high order. First integrate away the absolute $O(h^N)$ error between the original kernel and this approximation on the compact set, choosing $N$ to absorb all required negative powers. The Coulomb weight is locally integrable. We never differentiate the sharp spectral remainder in parameters. Put
$$
U(s,\omega,u)=h^3 S(y,x),\qquad
U_0(u)=\frac{k(x)^3}{2\pi^2}\frac{\sin u-u\cos u}{u^3}.
$$
Choose $d_0$ small enough that both short trajectories, positive and negative in time, lie in the plateau $\widehat\rho=1$. For $0\le s\le d_0$ and $u\ge1$ the local construction gives
$$
U(0,\omega,u)=U_0(u),\qquad
U(s,\omega,u)=-a(s,\omega)\frac{\cos u}{u^2}+O_{C_s^3}(u^{-3}),
\tag{8}
$$
where $a$ is a smooth real amplitude. The derivative $\partial_sU(0,\omega,u)$ is odd in $\omega$. We may discard smooth kernel errors of arbitrary order. For $0\le u\le1$ instead expand $h^3S(\exp_x^g(hu\omega),x)$ in $h$. The leading term is still $U_0$, the first correction is angularly odd and the remainder is $O(h^2)$. Also $S(x,x)=k^3/(6\pi^2h^3)+O(h^{-1})$.

We detail the required uniformity. The short-time propagator kernel with local spectral cutoff $\chi(H_h)$ takes the form
$$
(2\pi h)^{-3}\int e^{i(\Phi(t,y,\xi)-x\cdot\xi)/h}
b(t,y,\xi;h)\,d\xi,
\quad \Phi(0,y,\xi)=y\cdot\xi,\quad
\partial_t\Phi(0,y,\xi)=-p(y,\xi),
$$
with momentum in a compact nonzero-speed band and $b$ admitting a smooth expansion to any finite order. A sufficiently high approximation makes the error in $h^3 S$ uniformly $O(h^N)$ for arbitrarily large $N$. With $\widehat\rho(t)=\int e^{itv}\rho(v)\,dv$ we have
$$
 f(v)=\frac12+\frac1{2\pi}\operatorname{pv}\int e^{-itv}
 \frac{\widehat\rho(t)}{it}\,dt .
$$
Put $t=s\tau$ and $h=s/u$. The phase is $u\Psi$, where
$$
\Psi=\frac{\Phi(s\tau,\exp_x^g(s\omega),\xi)-x\cdot\xi}{s}.
$$

### 4.1. Uniform choice of the phase and the cutoffs

We spell out the parameter dependence. Work on two nested relatively compact sets around $K$. Assume on the larger set that $0<k_-\le k\le k_+$ and impose common bounds on the derivatives of $V$ of the orders used below. All constants in this argument use only these data, the separation of the sets and the fixed cutoffs. We allow differentiation in an auxiliary variable only if the corresponding derivatives of the potential are bounded as well. In particular, uniformity as a scaling radius tends to an endpoint does not require differentiability in that radius.

Take the support of $\chi$ in a sufficiently small fixed neighborhood of zero. There the momentum lies in a common shell $c\le|\xi|\le C$. For the remaining smooth part of the step, insert a fixed lower energy cutoff by §7. Choose the maximal propagation time $t_*$ so short that the initial-position to final-position map at fixed initial momentum has derivative within $1/2$ of the identity. This follows by integrating the linearized Hamilton equations, uniformly on the enlarged shell. For the path $(q(v),\pi(v))$ with $\pi(0)=\xi$ and $q(t)=y$, take the phase
$$
 \Phi(t,y,\xi)=q(0)\cdot\xi+
 \int_0^t\{\pi(v)\cdot\dot q(v)-p(q(v),\pi(v))\}\,dv .
$$
The endpoint equations give $\Phi_\xi=q(0)$, $\Phi_y=\pi(t)$ and $\Phi_t=-p(y,\pi(t))$. The same construction works at negative times. Choose $\widehat\rho$ supported in this interval, and then decrease $d_0$ so the travel times for the indicated endpoints lie strictly in its plateau. In these choices one may use finitely many orthonormal frame charts.

The transport amplitudes have common derivative bounds. Indeed the leading equation is transport by $\Phi_y$ with scalar term $\Delta_y\Phi/2$, and each successive equation has a source $i\Delta_y b_{j-1}/2$ with initial data from the smooth spectral cutoff. Integrating on bounded characteristics and differentiating finitely often proves the assertion inductively. Auxiliary cutoffs may be placed outside the transported support. The phase and amplitude construction concerns the local approximation alone. For the error in the principal value integral subtract its value at time zero. One time derivative suffices and costs at most a fixed number of powers of $h^{-1}$ by the equation and the localized cutoff estimates of §7. Increase the construction order by this loss before taking the integral.

### 4.2. Momentum integration and the principal value

Write $Y(s)=\exp_x^g(s\omega)$ and use the smooth extension
$$
 \Psi=\frac{Y(s)-x}{s}\cdot\xi+
 \tau\int_0^1\Phi_t(vs\tau,Y(s),\xi)\,dv .
$$
On $|s\tau|\le t_*$, every fixed derivative in $x,\omega,\xi,s$ is bounded by a polynomial in $1+|\tau|$. In particular there is no separate loss in $s^{-1}$. At large $|\tau|$,
$$
 \Psi_\xi=(Y(s)-x)/s-\tau\xi+O(t_*|\tau|).
$$
Shrink $t_*$ once, then fix $A$ large and $\alpha>0$ small. We have $|\Psi_\xi|\ge c|\tau|$ on $|\tau|\ge A$ and $|\Psi_\xi|\ge c$ on $|\tau|\le 2\alpha$. These choices also separate the two stationary times from both pieces. Use an even cutoff equal to one on $[-\alpha,\alpha]$ and supported in $[-2\alpha,2\alpha]$, and another equal to one on $|\tau|\ge 2A$ and zero on $|\tau|\le A$.

For the tail the integration operator is
$$
 \mathcal D=\frac{\Psi_\xi\cdot\partial_\xi}{iu|\Psi_\xi|^2},
 \qquad \mathcal D e^{iu\Psi}=e^{iu\Psi}.
$$
All momentum derivatives of its coefficients are $O((u|\tau|)^{-1})$ since positive momentum derivatives of $\Psi$ are $O(1+|\tau|)$. Differentiate the integral first, leaving the exponential as the last oscillatory factor. For any prescribed finite derivative list, after $m$ integrations by parts the absolute integrand including the time denominator is bounded by
$$
 C_m u^{D-m}(1+|\tau|)^{D-m-1}.
$$
Here $D$ is fixed before choosing $m$. In particular differentiating $\widehat\rho(s\tau)$ costs powers of $\tau$, absorbed by increasing $m$. Taking $m>D+N+2$ gives an integrable majorant and arbitrary decay. This argument permits passage to $s=0$ through the expanding time interval.

On the small piece let $G(\tau)$ denote the momentum integral including the cutoff, without $1/\tau$. Its principal value is the ordinary integral of $(G(\tau)-G(0))/\tau$ over the symmetric interval. One extra time derivative under the integral costs at most one extra $u$ on bounded intervals. The same momentum argument gives $\sup|\partial_\tau G|=O_N(u^{-N})$ after the prescribed parameter derivatives. There is no estimate of the absolute integral of $1/|\tau|$ involved. At time zero the momentum gradient is $(Y(s)-x)/s$, uniformly separated from zero. This also treats the half-identity with its spectral cutoff and the smooth lower energy part, in left quantization with a compact momentum cutoff.

### 4.3. The two critical points and differentiated remainders

On the remaining compact set the equations $\Psi_\xi=0$ and $\Psi_\tau=0$ specify the prescribed initial position and energy zero. At $s=0$ they give $(\tau,\xi)=(\pm k^{-2},\pm k\omega)$. The two tangential eigenvalues are $-\tau$, and the time and radial momentum block has determinant $-k^2$. Thus the absolute determinant is $k^{-2}$ and the signatures are $-2$ and $2$, respectively. The implicit function theorem gives two disjoint neighborhoods with uniformly invertible Hessians. On the complement the gradient has a uniform positive lower bound by the formula at zero and uniform continuity. Integration by parts there in all four variables gives the rapid remainder, also after differentiation. At the critical points the endpoint term cancels $x\cdot\xi$ and the energy term vanishes. The action is the signed Jacobi length, exactly $\pm s$. This proves that the critical values of $\Psi$ remain $\pm1$ even when $x$ and the potential vary.

For clarity, translate one critical point to zero in the four variables. Write the remaining phase as $\pm1+z^{\mathsf T}G(z)z/2$ using the integral Hessian. A smooth congruence to a fixed diagonal signature matrix $J_*$ exists locally. One can first diagonalize the central Hessian, then use symmetric elimination with nonzero pivots near that matrix and rescale the pivots. Applying this change to $z$ gives a local diffeomorphism by the inverse function theorem. Smaller charts and a partition of unity give common bounds for the changes and their inverses. In particular only a compact set of invertible matrices of fixed signature and bounded phase derivatives are used.

After removing $e^{\pm iu}$ a typical term, with the Jacobian and the factor $1/(i\tau)$ included in $c$, is
$$
 \int e^{iu z^{\mathsf T}J_*z/2}c(z;s,x,\omega,u)\,dz
 =\frac{(2\pi)^2 e^{i\pi\,\mathrm{sgn}(J_*)/4}}{u^2}
 \int e^{-i\zeta^{\mathsf T}J_*\zeta/(2u)}
       \widehat c(\zeta)\,\frac{d\zeta}{(2\pi)^4}.
$$
Here $\mathrm{sgn}$ means signature. The equality follows by Gaussian regularization and Fourier inversion. The amplitude is compactly supported and its $j$th $u$ derivative is $O(u^{-j})$ in any of the fixed seminorms, since $h=s/u$. Every differentiated Fourier integral is absolutely bounded by finitely many weighted $L^1$ norms of $\widehat c$ and its parameter derivatives. Each $u$ derivative of the right side gains at least $u^{-1}$. Replacing the last exponential by one gives an extra $O(u^{-1})$ error with the same symbol estimates by the integral remainder formula. The higher transport amplitudes carry that same gain. The principal amplitudes are real. Time reversal interchanges the momenta with their negatives and reverses time, leaving the absolute Hessian determinant and the leading transport factor unchanged. The opposite signatures cancel the sign change in $1/(i\tau)$. At $s=0$ each branch contributes $-k^3/(4\pi^2u^2)$ at leading order.

Combining the pieces yields
$$
\begin{aligned}
U&=e^{iu}a_+(x,\omega,s,u)+e^{-iu}a_-(x,\omega,s,u)+a_\infty,\\
|\partial_{x,\omega,s}^{\alpha}\partial_u^j a_\pm|
 &\le C_{\alpha j}u^{-2-j},\qquad
|\partial_{x,\omega,s}^{\alpha}\partial_u^j a_\infty|
 \le C_{\alpha j N}u^{-N},\qquad u\ge1 .
\end{aligned}
\tag{8a}
$$
These bounds apply to the chosen smooth representative of the parametrix. Arbitrary orders refer to increasing its truncation order in advance. For the original kernel, any fixed number of endpoint derivatives at fixed $h$ is allowed in the absolute $O(h^N)$ error. No derivatives of a spectral projection in the scaling parameter are taken.

### 4.4. Matching at the origin

At $s=0$ the phase is the frozen phase and the leading amplitude at time zero is $\chi(p)$. The just-proved tail bounds permit a smooth time cutoff tending to one in the inversion integral. In the energy variable the momentum shell has a smooth density, so the limit of the half term and the principal value is the step times $\chi(p)$. Adding the smooth part gives $(2\pi)^{-3}$ times the Fourier integral over $|\xi|<k$, exactly $U_0$. For $0\le u\le1$ put $t=h\tau$ and $y=\exp_x^g(hu\omega)$. The first phase quotient now has bounded derivatives in $h,u$ on bounded $\tau$ intervals. The tail estimate uses $|\partial_\xi((\Phi-x\cdot\xi)/h)|\ge c|\tau|$ for $|\tau|\ge A$ with $A$ independent of this $u$. On the bounded interval the principal value subtraction costs only a bounded time derivative. This proves uniform Taylor remainders through any fixed finite order there, including the third-order remainder used in §5. The angular oddness of both first corrections follows from (9a) below. At fixed $u$,
$$
\frac{\exp_x^g(hu\omega)-x}{h}
=\frac{u\omega}{k(x)}+h u^2 C_x(\omega,\omega)+O_u(h^2)
$$
where $C_x$ is bilinear. The frozen kernel is even, so its gradient paired with $C_x(\omega,\omega)$ is odd. The Euclidean first-order kernel is itself odd. The same expansion and $J=1+O(s^2)$ show that the first-order term of $B$ is odd.

Outside a fixed small endpoint neighborhood choose the short-time support so the kernel there is $O(h^\infty)$ in Hilbert–Schmidt norm from local inputs to all space. This allows finitely many input derivatives since the initial error and equation residual of the propagator approximation can be made arbitrarily small in powers of the parameter. Sobolev embedding in the input variable with values in $L^2_y$ gives a uniform row estimate for each $x$. For any smaller fixed threshold $d_1$, stationary phase gives $O_{d_1}(h^{-1})$ beyond it wherever short trajectories still reach. The time cutoff need not equal one there. Total exchange beyond the threshold is thus $O_{d_1}(h^{-2})$.

## 5. One integral for the logarithmic term and near-diagonal constant

Let $g=\nabla V(x)$ and $H=\nabla^2 V(x)$. Here $g$ is a vector and $s$ remains the preceding metric distance. Choose a smooth nonincreasing $\zeta$ equal to one on $[0,1]$ and zero on $[2,\infty)$. Use distance weight $\zeta(d/\delta)$ with $d=|y-x|$. Let $u=kd/h$ and $f_0(u)=(\sin u-u\cos u)/u^3$. Compare $S$ with the frozen Fermi ball kernel $k^3 f_0(u)/(2\pi^2 h^3)$ at the starting point. Choose $\delta$ small enough that every short trajectory in the support lies in the time plateau.

### 5.1. Differentiation at fixed Euclidean variables

First fix $x$ and an additional parameter $L\ge1$. Define
$$
I_L(h)=h^4\int\frac{|S(y,x)|^2}{d}\,\zeta\left(\frac{kd}{Lh}\right)dy .
$$
Consider only sufficiently small $hL$. In the Jacobi coordinates of §4 put $v=s/h$. Then
$$
\begin{aligned}
I_L(h)&=\int_{S^2}\int_0^\infty v\,G_L(hv,\omega,v)\,dv\,d\omega,\\
G_L(s,\omega,v)&=B|U|^2
 \zeta\!\left(\frac{v}{L}\frac{k d(s,\omega)}{s}\right).
\end{aligned}
$$
For $v\ge1$, $G_L$ and its first three derivatives in $s$ are $O((1+v)^{-4})$ with support in $v\le C L$. In the small chart $kd/s$ has a positive lower bound and $v/L=O(1)$ wherever cutoff derivatives occur. The stationary values in (8a) are always $\pm1$. Thus at fixed $v$ differentiation in $s$ costs no powers of $v$. For $v\le1$ expand directly in $h$. All estimates are uniform for $L\ge1$. Restrict first to $v\le CL$ before expanding, so the whole Taylor segment stays in the chart. Denote by $I_{j,L}$ the coefficient of $h^j$. The third-order remainder gives
$$
\left|I_L(h)-\sum_{j=0}^2 h^j I_{j,L}\right|
\le C h^3\left(1+\int_1^{CL}\frac{v^4}{(1+v)^4}\,dv\right)
\le C h^3(1+L).
$$
We expand a finite-order smooth parametrix. Choosing the kernel error of sufficiently high order absorbs it into this estimate even after multiplication by the integration volume $O(L^2)$.

For each fixed $L$ there is another exact representation,
$$
I_L(h)=\int_{\mathbb R^3}\frac{|h^3 S(x+hz,x)|^2}{|z|}
                 \zeta(k|z|/L)\,dz .
$$
Here we compute asymptotic coefficients only on bounded $z$ intervals. By uniqueness they equal the same $I_{j,L}$. Order zero gives the identically truncated frozen integral, and the first-order spherical average vanishes. Only now substitute $L=k\delta/h$. After multiplying exchange by $h^2$ the remainder is at most $Ch(1+L)=O(h+\delta)$. The Euclidean expansion identifies coefficients for each $L$ without using its remainder on growing $z$ intervals.

### 5.2. Three local coefficients

Put $z=u\omega/k$ with $\omega$ now a Euclidean unit direction. For fixed $z$ write $h^3 S(x+h z,x)=P_0+h P_1+h^2P_2+O_z(h^3)$. We need only
$$
\begin{aligned}
P_0&=\frac{k^3}{2\pi^2}f_0(u),&
P_1&=-\frac{g\cdot\omega}{4\pi^2}\sin u,\\
\overline{P_2}
&=P_{2,g}+P_{2,\Delta},\\
P_{2,g}&=\frac{|g|^2}{48\pi^2 k^3}
  \big[(u^2-1)\cos u-u\sin u\big],\\
P_{2,\Delta}&=-\frac{\Delta V}{2\pi^2 k}
\left(\frac{u\sin u}{18}+\frac{\cos u}{12}\right).
\end{aligned}
\tag{9a}
$$

We compute by right quantization. Let $F$ be a smooth compactly supported spectral multiplier and $p=|\xi|^2/2+V(x)$. Represent $F(H_h)(y,x)$ by an integral of phase $(y-x)\cdot\xi/h$ with amplitude at the input $x$. Its right symbol through second order is
$$
\begin{aligned}
\mathcal R(F)
={}&F(p)+\frac{ih}{2}(\xi\cdot g)F''(p)\\
&-h^2\left[\frac{\Delta V}{4}F''(p)
+\frac{\xi^T H\xi+|g|^2}{6}F^{(3)}(p)
+\frac{(\xi\cdot g)^2}{8}F^{(4)}(p)\right].
\end{aligned}
$$
Indeed right multiplication by $H_h$ acts on this symbol by $p+ih\xi\cdot\partial_x-h^2\Delta_x/2$. The expression above satisfies order by order
$$
\mathcal R(pF)=\left(p+ih\xi\cdot\partial_x-h^2\Delta_x/2\right)\mathcal R(F)
\pmod {h^3},\qquad \mathcal R(1)=1.
$$
Thus for $F(p)=(p-\mu)^{-1}$ with $\operatorname{Im}\mu\ne0$ it gives the unique resolvent symbol through second order. Integration against an almost analytic extension gives the smooth multiplier formula.

On the smoothed step band, fix $\tau$ and substitute $F(p)=\chi(p)e^{-i\tau p}$. These coefficients equal those of the short-time parametrix of §4 at $t=h\tau,\ y=x+hz$ by uniqueness of both expansions at fixed $\tau,z$. Then integrate in $\tau$ in principal value. On any fixed bounded set of $z$, for large $|\tau|$ the momentum gradient of the propagation phase divided by $h$ has magnitude at least $c|\tau|$. Up to three derivatives in $h$ cost at most a fixed power of $1+|\tau|$. After momentum integration the finite-order parametrix and these derivatives decay rapidly in the tail. Principal-value subtraction handles zero. Compute termwise, retaining only the constant one from $\widehat\rho(h\tau)$. Thus the band including the half-identity gives $\chi(p)\mathbf1_{p<0}$ and its distributional derivatives. At $p=0$ we have $\partial_\xi p\ne0$. Restoring the smooth low-energy term cancels all derivatives of $\chi$ by the product rule. This uses the short-time parametrix at fixed $z$ and avoids applying smooth calculus remainder bounds to the step.

Let $P_{0,E}=(2\pi)^{-3}\int_{p<E} e^{iz\cdot\xi}\,d\xi$ and $D_j=\partial_E^jP_{0,E}|_{E=0}$. Integrate by parts in $\xi$ using
$$
\partial_{\xi_i}\partial_{\xi_j} F^{(m)}(p)
=\delta_{ij} F^{(m+1)}(p)+\xi_i\xi_j F^{(m+2)}(p),
$$
to obtain
$$
\begin{aligned}
P_1&=-\tfrac12(g\cdot z)D_1,\\
P_2&=-\tfrac16(z^THz)D_1+
\left(\tfrac18(g\cdot z)^2-\tfrac1{12}\Delta V\right)D_2
+\tfrac1{24}|g|^2D_3 .
\end{aligned}
$$

Write $k_E=\sqrt{2(E-V(x))}$. The first two derivatives of the frozen kernel $P_{0,E}$ are
$$
\partial_E P_{0,E}=\frac{k_E\operatorname{sinc}(k_E|z|)}{2\pi^2},
\qquad
\partial_E^2 P_{0,E}=\frac{\cos(k_E|z|)}{2\pi^2 k_E}.
$$
Differentiate once more and substitute $\overline{z^THz}=|z|^2\Delta V/3$ and $\overline{(g\cdot\omega)^2}=|g|^2/3$ to obtain (9a).

### 5.3. Integration and subtraction at the same density

First consider the $|g|^2$ term. Multiplying $\overline{P_1^2}+2P_0 P_{2,g}$ by $4\pi u\,du/k^2$ gives the second-order near-exchange coefficient
$$
\frac{|g|^2}{12\pi^3 k^2}\int_0^\infty \zeta(u/L)
 \left[-u\cos(2u)+\sin(2u)+\frac{d}{du}\frac{\sin(2u)}{2u}\right]du .
$$
The integral equals $-1/4+O_\zeta(1/L)$. To track the endpoint, take $\zeta$ nonincreasing and put $w=-\zeta'$ on $[1,2]$. Thus $\int_1^2 w=1$ and $w,w'$ vanish at both ends. A sharp upper cutoff at $U$ gives the primitive
$$
 A(U)=-\tfrac12 U\sin(2U)-\tfrac34\cos(2U)-\tfrac14+\operatorname{sinc}(2U).
$$
Here $\operatorname{sinc}(0)=1$ accounts for the lower endpoint of the differentiated term. Average $A(aL)$ against $w(a)\,da$. Two integrations by parts give the exact identity
$$
\int_1^2 w(a)A(aL)\,da+\frac14
 =\frac1L\int_1^2\left(\frac{5w'(a)+aw''(a)}8+\frac{w(a)}{2a}\right)\sin(2aL)\,da .
$$
The $L^1$ norm of the expression in parentheses bounds the error constant. By the diagonal value in (9a), the corresponding second-order LDA coefficient is $2kP_{2,g}(0)/\pi=-|g|^2/(24\pi^3 k^2)$. Subtraction leaves
$$
\boxed{\displaystyle \frac{|g|^2}{48\pi^3 k^2}.}
\tag{9b}
$$

Next consider $\Delta V$. After multiplication by $\pi^3/\Delta V$ the exchange coefficient is
$$
-2\int_0^\infty\zeta(u/L)\,u f_0(u)
\left(\frac{u\sin u}{18}+\frac{\cos u}{12}\right)du .
$$
For $u\ge1$ the integrand without $\zeta$ is exactly
$$
\frac{d}{du}\left(\frac{\ln u}{36}-\frac{\cos(2u)}{36}
             +\frac{5\sin(2u)}{72u}\right)-\frac{\sin(2u)}{72u^2}.
$$
Let $J(U)$ be its integral from $1$ to $U\ge1$. The two oscillatory endpoint terms are bounded together by $7/72$ at each end. The final integral is bounded by $1/72$, so
$$
 |J(U)-(\ln U)/36|\le 5/24,\qquad
 \left|\int_1^2w(a)J(aL)\,da-\frac{\ln L}{36}\right|
 \le\frac5{24}+\frac{\ln 2}{36}\qquad(L\ge1).
$$
The smooth average of $\cos(2aL)$ tends to zero by one integration by parts. The other upper endpoint term is $O(1/L)$, and the remaining integral converges absolutely. The interval $0<u<1$ contributes a fixed constant for $L\ge1$. Subtracting the diagonal LDA coefficient $-1/12$ changes only the constant.

Truncate short-time exchange by $\zeta(d/\delta)$ and subtract the complete smoothed LDA, writing the result as $D_S^{\rm near}$. Define $D_{\rm fr}^{\rm near}$ analogously. The calculation gives the uniform expression
$$
\begin{aligned}
h^2(D_S^{\rm near}-D_{\rm fr}^{\rm near})
&=\frac{|g|^2}{48\pi^3 k^2}
+\frac{\Delta V}{\pi^3}\left(\frac{\ln(k\delta/h)}{36}+c_\zeta\right)\\
&\quad +O_K(\delta)+o_{K,\delta}(1).
\end{aligned}
\tag{9c}
$$
Here $c_\zeta$ is finite and independent of the potential. The last term is taken at fixed $\delta$ as $h\downarrow0$, uniformly for locally smoothly bounded potential families with $k$ uniformly away from zero. The constant in $O_K(\delta)$ is independent of small $\delta$. Full exchange of the frozen ball equals its LDA. Thus at fixed $\delta$ the frozen far term controls $D_{\rm fr}^{\rm near}$, giving $O_{K,\delta}(h^{-2})$. The far term of the smoothed kernel has the same order. Hence
$$
X_S-L_S=\frac{\Delta V}{36\pi^3h^2}\ln(1/h)+O_K(h^{-2})
$$
on the fixed compact set.

## 6. Exact cancellation between the cross term and same-density LDA

We aim to prove
$$
\int w(x)\left(2\operatorname{Re}\int\frac{\overline{S(y,x)}Q(y,x)}{|y-x|}dy-
\frac{2k(x)}{\pi h}Q(x,x)\right)dx=o(h^{-2}\log(1/h)).
\tag{10}
$$
Beyond any small fixed distance $d_1$, the estimate at the end of §4 and $\|Q\phi\|_{\rm HS}^2=O(h^{-2})$ give a bound $O_{d_1}(h^{-2})$. Given $\delta>0$, choose a sufficiently small fixed $d_1$ by (5) so that for sufficiently small $h$
$$
\int_K dx\int_{s<r}\left(|Q|^2+|Q_1|^2\right)dy
\le C\delta^2 r h^{-2},\qquad h\le r\le d_1.
\tag{11}
$$
Here we use uniform equivalence of Jacobi and Euclidean distances on the compact set, enlarging constants if necessary.

Fix $x$ and put
$$
v_x(y)=\sqrt{k(x)/k(y)}\,Q(y,x),\qquad
A_x(s)=\frac1{4\pi}\int_{S^2} J(s,\omega)^{1/2}v_x(y)\,d\omega .
$$
By (8) and $B(0,\omega)=k(x)^{-2}$, on each dyadic annulus $r/2<s<r$ for $h\le r\le d_1$, replace $U$ by $U_0$ and $B$ by $k(x)^{-2} J^{1/2}\sqrt{k(x)/k(y)}$. The total error in the weighted cross term on each annulus is at most $C\delta h^{-2}$. Indeed the normalized amplitude difference is $O(r(1+r/h)^{-2})$. By (11) and Cauchy–Schwarz, $\int_Kdx\int_{s<r}|Q|dy\le C\delta r^2/h$. Multiply by $h^{-3}r^{-1}$ and the amplitude difference to obtain the bound. For $s<h$, (3) and a uniform $O(h)$ amplitude difference give $O(h^{-2})$. It thus suffices to replace the spherical mean $A_x(s)$ by $Q(x,x)\operatorname{sinc}(s/h)$ in the cross term.

A conformal transformation accomplishes this. Direct differentiation gives
$$
H_h(k^{1/2}v)=\frac{k^{5/2}}2\left(-h^2\Delta_g-1+h^2 W\right)v,
\qquad W=-k^{-5/2}\Delta k^{1/2},
$$
Thus $(\Delta_g+h^{-2})v_x=Wv_x-2\sqrt{k(x)}k(y)^{-5/2}h^{-1}Q_1$. Write $m=J^{1/2}$. In geodesic polar coordinates,
$$
\Delta_g=\partial_s^2+(2/s+\partial_s\log J)\partial_s+s^{-2}\Delta_{\gamma_s},
$$
where $\gamma_s$ is the angular metric scaled to the unit sphere, with volume element $Jd\omega$. Apply radial derivatives to $m v_x$ and use $\int m\Delta_{\gamma_s}v_x d\omega=\int Jv_x\Delta_{\gamma_s}(m^{-1})d\omega$ for the angular part. Since $m=1+O_{C^2_\omega}(s^2)$ and $m'=O(s)$, we have
$$
(s A_x)''+h^{-2}(s A_x)=s\,D_x(s),\qquad
|D_x(s)|\le C\int_{S^2}(|Q|+h^{-1}|Q_1|)\,d\omega .
$$
The initial values are $sA_x|_{s=0}=0$ and $(sA_x)'(0)=Q(x,x)$. By Duhamel's formula,
$$
A_x(s)-Q(x,x)\operatorname{sinc}(s/h)
=\frac{h}{s}\int_0^s \sin((s-t)/h)\,tD_x(t)dt.
$$
For $h\le s\le d_1$ use (11) to get
$$
\int_K |A_x(s)-Q(x,x)\operatorname{sinc}(s/h)|dx
\le \frac{C}{s}s^{1/2}\left(\int_K dx\int_{d_g(x,y)<s}(|Q|^2+|Q_1|^2)dy\right)^{1/2}
\le C\delta/h.
$$
For $s<h$, (3) gives the right side $C/h$. Since the normalized free amplitude satisfies $|U_0(s/h)|\le C(1+s/h)^{-2}$, the integrated error of the spherical-mean replacement is $O(h^{-2})+O(\delta h^{-2}\log(1/h))$.

We can integrate the remaining leading term exactly. Write $f_0(u)=(\sin u-u\cos u)/u^3$. Then
$$
\int_0^T u f_0(u)\operatorname{sinc}u\,du=\frac12(1-\operatorname{sinc}^2T).
$$
Thus the coefficient of $Q(x,x)$ in the cross term is
$$
\frac{4k(x)}{\pi h}\int_0^{d_1/h}u f_0(u)\operatorname{sinc}u\,du
=\frac{2k(x)}{\pi h}+O_{d_1}(h).
$$
After multiplication by $Q(x,x)=O(h^{-2})$ the last remainder is lower order. Let $h\downarrow0$, then $\delta\downarrow0$, to obtain (10).

Finally $S(x,x)\asymp h^{-3}$ and (3) give
$$
L_P(x)-L_S(x)=\frac{2k(x)}{\pi h}Q(x,x)+O(h^{-2})
$$
uniformly. The second-order remainder is $O(h^2 |Q(x,x)|^2)$ and the density correction in $S$ changes the first derivative by only $O(h)$. Together with (7), (10) and §5 this proves (1).

## 7. Application to the fixed neutral Thomas–Fermi potential and its limits

First verify hypothesis 1 of §1. [Fefferman and Seco](https://doi.org/10.4171/RMI/142) established a stronger action curvature estimate. We verify the required null-set property directly from the TF equation.

Use the dimensionless variables $r=ax$ and $t=\ln x$ and functions $\chi,p,v$ of E. Here $V(r)=-\chi(x)/r$, $p$ increases strictly from zero to three and $v$ increases strictly to twelve.

Take $\delta=3-p$ and $y=(12-v)/\delta$. Then
$$
 \dot y=y^2-7y-6+\tfrac32\delta y,\qquad
 -\dot\delta/\delta=y-7+\delta .
$$
If $y$ reached $(7+\sqrt{73})/2$, it would increase strictly thereafter and diverge in finite time. Thus fix $(\sqrt{73}-7)/2<\beta<1$. For large $t$ we have $-\dot\delta/\delta\le\beta$, hence $\delta\ge c e^{-\beta t}$.

Write $U(t)=-2r^2V(r)=2ax\chi(x)$ with $r=ax$. Since $\dot U/U=1-p$, $U$ has a unique nondegenerate maximum $U_*$. For $0<u<U_*$ let $W(u)$ be the sum over both inverse branches of $U(t)=u$ of the quantities $|dt/d\ln u|$. The left branch exceeds one, the right exceeds $1/2$ and $W(0+)=3/2$. On the right branch $u\asymp e^{-2t}$, so for small $u$
$$
 W(u)\ge 1+(2-\delta)^{-1}\ge 3/2+c u^{\beta/2}.
$$
For angular momentum $0<l<\sqrt{U_*}$ the angle swept between the turning points is
$$
 \Theta(l)=\int_{l^2}^{U_*}\frac{l W(u)}{u\sqrt{u-l^2}}\,du .
$$
This function is real analytic on the open interval. Indeed the analytic ODE gives real analyticity of $U$. Write $U=U_*-s^2$ near the maximum. Combining the branches makes $\sqrt{U_*-u}\,W(u)$ analytic at the upper endpoint. Then substitute $u=l^2+(U_*-l^2)\sin^2\alpha$. Replacing $W$ by $3/2$ gives the integral $3\arccos(l/\sqrt{U_*})$. Thus $\Theta(0+)=3\pi/2$, since any fixed interval away from zero contributes $O(l)$, while near zero use $W(0+)$. On the other hand, retaining on $[l^2,2l^2]$ alone the excess $W-3/2$ yields $\Theta(l)\ge3\pi/2+c l^\beta-O(l)$. Thus $\Theta$ is nonconstant, and those values for which $\Theta(l)/\pi$ is rational form a null set in $l$.

These trajectories avoid the nucleus and remain in a compact region over finite times. Radial and circular orbits and initial turning points are null exceptions. A return with the same radial velocity sign requires a full-period angle rationally related to $2\pi$, already excluded.

A spatial return can also cross the same point in the opposite radial direction. Fix $l$ and an allowed radial interval. The angle between outward and inward passages through $r$, after subtracting a fixed number of complete radial periods, equals
$$
2\int_{r}^{r_+(l)}\frac{l\,dq}{q^2\sqrt{-2V(q)-l^2/q^2}}
$$
or the corresponding inner turning-point integral. This is strictly monotone in $r$. For fixed winding and period counts a return requires a fixed angle and so occurs for a null set of starting radii. Take a countable union over the integers and apply Fubini in $l$. Only an almost-everywhere statement is needed, with no return rate.

### 7.1. Resolvent comparison with a remote singularity

We give the localization argument in a form that also applies to the varying annuli in B2. Let $P_j=-\eta^2\Delta/2+U_j$, $j=1,2$, be self-adjoint Schrödinger operators, $0<\eta\le1$, agreeing on a fixed open collar of a compact set. Here $P_j$ denotes an operator, not a projector. Assume common bounds for all required derivatives of the shared potential on this collar. The first realization may have a Coulomb singularity elsewhere. The second can be obtained by cutting off the smooth potential inside the collar and extending it smoothly. We use interior cutoffs with supports in the agreement region. Write $R_j=(P_j-z)^{-1}$, $|\operatorname{Re}z|\le C$ and $0<q=|\operatorname{Im}z|\le1$.

For a smooth cutoff $\theta$ supported in the agreement region there is an exact identity
$$
 R_1\theta-\theta R_2
 = R_1(\theta P_2-P_1\theta)R_2
 = R_1[\theta,P_2]R_2,\qquad
 [\theta,P_2]=\eta^2\nabla\theta\cdot\nabla+\tfrac12\eta^2\Delta\theta .
$$
Indeed $\theta R_2$ maps into the first operator domain by interior regularity and compact support. Multiplication on the two sides by the resolvent denominators proves the identity. In particular no term involving the potential difference outside the collar occurs.

Use $H_\eta^k$ with derivatives $\eta\partial$. For $u=R_j g$, testing the equation with $\theta^2\bar u$ and taking real parts gives
$$
 \|\theta\eta\nabla u\|^2\le
 C\big(\|g\|\|u\|+\|u\|^2\big),\qquad
 \|[\theta,P_j]R_j\|\le C\eta/q .
$$
The only global bound is $\|R_j\|\le q^{-1}$. For two separated cutoffs $\alpha,\beta$ in the collar choose $\theta=1$ near $\alpha$ and zero near $\beta$. With the same operator on both sides the identity expresses $\alpha R_j\beta$ as $-\alpha R_j[\theta,P_j]R_j\beta$. Insert a new cutoff equal to one on the commutator support. Repeat between that support and $\alpha$, using successively thinner disjoint transition bands. For each fixed $m$ this yields
$$
 \|\alpha R_j\beta\|\le C_m\eta^m q^{-m-1}.
$$
The same iteration works with $\beta$ any bounded multiplier supported outside the outer band. For two interior cutoffs now take $\theta=1$ near both. In $\alpha(R_1-R_2)\beta=\alpha R_1[\theta,P_2]R_2\beta$ both interior supports are separated from the commutator. Thus the displayed off-diagonal bound holds for this localized difference as well.

### 7.2. From operator bounds to kernels

There is no singular source in the difference equation on the agreement set. For a homogeneous solution $(P_j-z)u=0$ and $\alpha'\equiv1$ on a slightly larger neighborhood of $\operatorname{supp}\alpha$,
$$
 \|\alpha u\|_{H_\eta^{k+2}}\le C_k\|\alpha' u\|_{L^2}.
$$
For $k=0$ use the preceding local gradient estimate with the source absent, the equation for $\Delta(\alpha u)$ and the Fourier bound for two derivatives. Commute scaled derivatives with the potential and shrink the neighborhood finitely many times to obtain the higher orders. This proves $L^2\to H_\eta^k$ estimates of the same arbitrary order for the resolvent difference. Taking adjoints at $\bar z$ first gives $H_\eta^{-k}\to L^2$ on a slightly larger output set. Applying the homogeneous estimate there once more gives, for any fixed $k,m$,
$$
 \|\alpha(R_1-R_2)\beta\|_{H_\eta^{-k}\to H_\eta^k}
       \le C_{km}\eta^m q^{-m-1}.
$$
One can first do this on smooth inputs and use density. For separated supports the same proof applies to a single resolvent on the smooth endpoints. With just the input endpoint smooth one retains the $H_\eta^{-k}\to L^2$ bound by duality, even when the other endpoint ranges over the entire exterior.

Integrate against an almost analytic extension of a fixed $C_c^\infty$ energy function with $\bar\partial$ bounded by $C q^{m+2}$. This gives the comparison with $O(\eta^m)$ in the indicated norms. It is essential here that the energy function is fixed on the rescaled energy axis. For $k>j+3/2$, Fourier transformation gives $\|\partial^\alpha\delta_x\|_{H_\eta^{-k}}\le C\eta^{-3/2-j}$ for $|\alpha|\le j$. Testing at both endpoints therefore costs at most $\eta^{-3-2j}$, absorbed by increasing $m$. Testing only at a compact input and integrating its squared output norm gives the corresponding Hilbert–Schmidt estimate with unrestricted output. These comparisons transfer the smooth functional calculus, including its local kernel expansions. The negative tail removed before this step is controlled by the dyadic estimate of E, which also allows finitely many extra powers of the energy.

### 7.3. Propagation inside the smooth region

Use the Coulomb Friedrichs realization. For a compact family of good rays and a fixed time interval choose a phase-space tube whose closure stays in the smooth region. Subdivide time into finitely many short pieces covered by generating functions as in §4. The initial data after the fixed energy cutoff agree with the local construction by §§7.1–7.2. Spatial cutoffs can change only outside the transported support, where integration by parts in the phase variables gives arbitrary powers. If $K(t)$ is the resulting kernel with compact input and $E(t)=(i\eta\partial_t-P_1)K(t)$, its support avoids the singularity and
$$
 \|K(t)-e^{-itP_1/\eta}K(0)\|_{\rm HS}
 \le \eta^{-1}\left|\int_0^t\|E(s)\|_{\rm HS}\,ds\right|.
$$
This holds also after fixed input derivatives and application of any fixed power of $P_1$ to both sides, by constructing the residual to higher order. For a fixed spectral cutoff the initial comparison with powers on the output follows by applying the same smooth calculus to the cutoff times the corresponding energy polynomial. Local elliptic estimates and Sobolev embedding then give the claimed endpoint bounds. A time derivative uses the equation once. All losses are finite before the construction order is chosen. The only global evolution estimate is unitarity. Bad directions in §2 were bounded by positive spectral majorants and require no propagation through the nucleus.

The constants just obtained depend on local smooth bounds, collar widths and the chosen time interval. No global lower spectral bound enters these constants. Moving the compact region toward the origin also requires radius-dependent return estimates, supplied in B2.
