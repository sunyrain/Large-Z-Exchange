# O. A variational bound on weighted spectral excess in the screened region

We adapt conditional measurements and mixing of two copies of fermionic space from [work on the outer electron radius](https://github.com/openai/math/tree/main/preprints/Uniform-excess-charge-for-Coulomb-molecules-and-the-outer-radius-of-neutral-atoms-September-24-2026). The same variational inequality will give the required counting estimate. The trial output allows particle-number fluctuations. We choose a radial weight and density response to control its particle number without detailed energy differences between sectors.

Keep $G,\tau,\Phi,H,Q,q$ from E. Take a ground-state ensemble of density $n\in\mathcal N_Z$ with one-body matrix $G$. We first prove estimates for $G$ on each normalized pure state $\Psi$ in the ensemble, then sum with spectral weights. Write $P_u=u*|x|^{-1}$ and $D(u,v)=\int uP_v$, omitting the factor $1/2$ in the bilinear form. For a bounded real cutoff $f$ and positive contraction $P$ write
$$
\mathcal D_f(P)=\operatorname{Tr}H f P f-\operatorname{Tr}(HQf^2)\ge0 .
$$
Nonnegativity follows from $H\ge HQ$ and $fPf\le f^2$. Take
$$
\kappa=5/2,\qquad h=Z^{-1/3},\qquad B=h^{\kappa-5}=Z^{5/6},
\qquad d=Z^{-5/27},\qquad d^{\kappa-7}=B.
$$

**Proposition.** There exists a smooth nondecreasing radial weight $a\asymp\min(d,\max(r,h))^\kappa$ such that
$$
\mathcal D_{\sqrt a}(G)+\mathcal D_{\sqrt a}(\gamma)\le C B, \tag{O1}
$$
where $\gamma$ is any one-body kinetic-energy minimizer of density $n$. For $h\le b\le d$ let $\chi_b(x)=\chi(x/b)$, where $\chi$ is smooth and compactly supported in a fixed annulus away from the nucleus, or smooth, equal to one outside a fixed ball and zero near the nucleus. Then
$$
\mathcal D_{\chi_b}(\gamma)\le C_\chi b^{-\kappa}B,\qquad
 b^2\mathcal D_{\chi_b}(\gamma)\le C_\chi Z(b/h)^{2-\kappa}. \tag{O2}
$$
The same bound applies to $G$. In this range we will also obtain $\mathbb E N_{>b}^2\le C b^{-6}$, where $N_{>b}$ counts electrons of radius greater than $b$ in a configuration.

## 1. Radial weight and spectral tools

It suffices to consider large $Z$. In Hartree units $\tau=(2\Phi)^{3/2}/(3\pi^2)$. TF scaling and the Sommerfeld tail give $4\pi r^2\tau/\Phi\longrightarrow12$ as $r/h\to\infty$, with a global bound. Fix $L$ large enough that for $r\ge H_0=Lh$ we have $4\pi r^2\tau/\Phi\ge11.9$. Here $\Phi\asymp r^{-4}$ with derivatives $O_j(r^{-4-j})$.

Let $s=\ln r$, $g=\partial_s\ln a$ and $u=r^2\Delta a/a=\partial_s g+g+g^2$. Take $a(H_0)=H_0^\kappa$. Set $g=0$ for $r\le H_0$, then increase it smoothly and monotonically to $\kappa$ over a fixed logarithmic length with $0\le\partial_s g\le1/10$. Keep $g=\kappa$ up to $r=d/2$, then solve
$$
\partial_s g=-\eta(r/d)(g+g^2),
$$
where the smooth function $0\le\eta\le1$ vanishes on $[0,1/2]$ and equals one on $[1,\infty)$. Thus $0\le g\le\kappa$, $0\le u\le8.85$, and for $r\ge d$ the weight $a$ is bounded, radial and harmonic with $a(\infty)=a(d)(1+g(d))$. The required comparability follows. Write
$$
t=\frac{\Phi\Delta a}{4\pi a\tau},\qquad
0\le t\le\tfrac34,\qquad \operatorname{supp}t\subset[H_0,d].
$$
The first derivative of $t$ in $s$ is uniformly bounded. This function determines both the compensation in the electrostatic form and the trial particle number.

Let $Q_\nu=\mathbf1_{-\Delta/2-\nu\Phi<0}$ and $q_\nu=\rho_{Q_\nu}$. For $\nu\ge 1/4$ and $H_0/2<r\asymp R<2d$,
$$
|q_\nu-\nu^{3/2}\tau|\le C\nu R^{-5}. \tag{O4}
$$
These projectors are measurable in the parameter. The potential has relative bound zero, so the resolvent is norm-continuous on compact intervals of $\nu$. Approximate the negative half-line indicator pointwise by bounded continuous functions. Equation (O4) is a short-time local Weyl estimate on the diagonal. Scaling length by $R$ and energy by $\nu R^{-4}$ gives semiclassical parameter $R/\sqrt\nu$. The normalized potential on the unit annulus is uniformly smooth and negative, bounded away from zero. The pointwise remainder is $O(R^{-3}(R/\sqrt\nu)^{-2})$, using the local lemma in E for deep negative energies. The projector $Q_\nu$ has finite rank for each $\nu$ by $\int\Phi^{3/2}<\infty$ and the Cwikel–Lieb–Rozenblum bound. For $r\ge1$ and $\nu=1$ the same local lemma with $k=K_0/r$ and $K_0$ fixed sufficiently large gives $q\le C r^{-3}$.

**Uniformity for unbounded coupling.** The dilation $x=Rz$ and division by $\nu R^{-4}$ give the operator $-\eta^2\Delta_z/2-R^4\Phi(Rz)$, $\eta=R/\sqrt\nu$. The normalized potential is independent of $\nu$. On the enlarged annulus one has $R/h$ bounded below by a fixed positive constant, so TF scaling, the tail equation and compactness on the intervening scales give uniform smooth bounds and a uniform lower speed at energy zero. Also $\eta\le 2R$, which is small throughout the stated range for large $Z$. Use one fixed smooth energy band and the local comparison of B1 §7 before smoothing the threshold. The smoothed diagonal per spin is
$$
 (2\pi\eta)^{-3}\frac{4\pi}{3}
       (2R^4\Phi(Rz))^{3/2}+O(\eta^{-1})
$$
by B1 §4. Replacing it by the sharp diagonal costs $O(\eta^{-2})$ by the positive window majorant in B1 §2. Multiplication by $2R^{-3}$ restores both spins and the original volume element, giving $\nu^{3/2}\tau$ and an error $O(\nu R^{-5})$. No step sums a bound proportional to the total number of occupied states. The finite-rank observation above is pointwise in $\nu$ only.

By the inner-annulus and nuclear-scale estimates in E and $q\le C r^{-3}$ for $r\ge1$,
$$
\int a r^2|q-\tau|^2\le C B,\qquad
\int_{r\le H_0}a|q-\tau|\le C h^{\kappa-2}. \tag{O5}
$$
Indeed, for $r<h$ we have $|q-\tau|\le C Z/r^2$. For $h<r<1$ use $C r^{-5}$, and for $r>1$ use $C r^{-3}$. Similarly $\int a\tau\le C h^{\kappa-3}$.

## 2. Counting and the electrostatic form for neutral samples

For a physical electron configuration $X=(x_1,\ldots,x_Z)$ write $r_i=|x_i|$. Let $S_i$ be a smooth nonnegative radial cloud of unit mass centered at $x_i$ with radius $u_i$, using a common unit-ball profile. Fix a small $\zeta>0$. Take $u_i=\zeta\sqrt{\max(r_i,Z^{-1})/Z}$ for $r_i\le h$, and for $h<r_i<1$ use $\zeta r_i^2$, while for $r_i\ge1$ use $\zeta$. The width is Lipschitz. Write
$$
S=\sum_iS_i,\quad \sigma=S-\tau,\quad
\phi=P_\sigma,\quad \phi_0(r)=\frac1{4\pi}\int_{\mathbb S^2}\phi(r\omega)d\omega,\quad
\mathcal I=\int a(|\nabla\phi|^2+\phi^2/r^2).
$$
Each sample has mass $Z$. By Newton's theorem,
$$
\Phi(r)-\phi_0(r)=\int_{|y|>r}(1/r-1/|y|) S(y)\,dy\ge0.
$$
Write $z=\phi_0/\Phi\le1$. If $h\le R\le1$, clouds centered at $|x_i|>R$ lie entirely in $|y|>3R/4$. Hence for $R/4<r<R/2$ the preceding right side is at least $c N_{>R}/R$. Squaring and integrating over this annulus gives
$$
N_{>R}^2\le C R^{-6}+C R\mathcal I/a(R). \tag{O3a}
$$
The lower radius can be relaxed to $c_0 h$ with constants depending on fixed $c_0>0$. In particular, for $h\le R\le d$,
$$
a(R)R^{-2}N_{>R}\le C a(R)R^{-5}
 +C\sqrt{a(R)R^{-3}}\,\sqrt{\mathcal I}.
$$
Summing over dyadic annuli gives $\sum a(R)R^{-5}\le C B$ and $\sum\sqrt{a(R)R^{-3}}\le C h^{(\kappa-3)/2}$. For $r>d$ use $a\le C d^\kappa$ and $N_{>d}$ directly. Thus for every $\epsilon>0$,
$$
\int (|\nabla\sqrt a|^2+|\nabla\sqrt{1-a}|^2)n_G
\le\epsilon\mathbb E\mathcal I+C_\epsilon B . \tag{O3}
$$
For $q$ the corresponding left side is $O(B)$ by the projector diagonal bound. Here and below $\mathcal I$ is uniformly finite for fixed $Z$ by the positive minimum cloud width and unweighted Hardy inequality. No absorption step assumes the asymptotic estimate being proved.

Take $F=\sqrt{ra}\,\phi$. By $-\Delta\phi=4\pi\sigma$ and integration by parts,
$$
\begin{aligned}
4\pi D(\sigma,a\sigma)
&=\int a|\nabla\phi|^2-\tfrac12\int (\Delta a)\phi^2\\
&=\int_{\mathbb R\times\mathbb S^2}
\left(|\partial_s F|^2+|\nabla_\omega F|^2+\tfrac{1-g^2}{4}F^2\right)ds\,d\omega .
\end{aligned} \tag{O6}
$$
The quantity $\mathcal I$ is equivalent to the squared $H^1$ norm on the cylinder. The nonspherical part has spherical spectral gap $2$, with $2+(1-\kappa^2)/4>0$. Using the first line for the radial part gives
$$
D(\sigma,a\sigma)+\int a(\tau/\Phi)t(1-t)^{2/3}\phi_0^2\ge c\mathcal I . \tag{O7}
$$
To see this, multiply the left side by $4\pi$. Besides the radial gradient energy, the coefficient is $u[(1-t)^{2/3}-1/2]$ multiplying $a\phi_0^2/r^2$. By $t\le3/4$ and $0\le g\le5/2$,
$$
 (1-t)^{2/3}\ge4^{-2/3}>3/8,\qquad
 0\le u\le1/10+(7/2)g\le(7/4)(1+2g).
$$
so the coefficient is at least $-7(1+2g)/32$. Expanding $\int a|\nabla v+xv/(2r^2)|^2$ gives
$$
\int a|\nabla v|^2\ge\int a\frac{1+2g}{4r^2}v^2.
$$
Thus $7/8$ of the radial gradient energy absorbs the negative part, and the remainder still controls both radial norms. The identities follow first with cutoffs and then by passage to the limit.

Let $a_i=a(r_i)$, $e_a=\sum_i(a_i-a)S_i$ and $\alpha=\sup a\le C d^\kappa$. For every $\epsilon>0$, choosing $\zeta$ sufficiently small gives
$$
\left|\int e_a\phi\right|\le\epsilon\mathcal I+C_\epsilon B,\quad
D(e_a,e_a)\le C\alpha(\mathcal I+B),\quad
D(a\sigma,a\sigma)\le C\alpha\mathcal I . \tag{O8}
$$
Indeed, $|e_a|\le C\zeta\min(r,1)aS$ with support in $r\ge H_0/2$. Take a slightly larger smooth cutoff $\xi$ with $|\nabla\xi|\le C/r$. In $\int\xi\min(r,1)aS|\phi|$ substitute $S=\sigma+\tau$. Integrate the first term by parts using $-\Delta\phi=4\pi\sigma$ to bound it by $C\mathcal I$. For the second use Cauchy–Schwarz and $\int_{r>H_0/4} a r^4\tau^2\le C B$. For the second inequality substitute a test function $v$ for $\phi$. Using $|\nabla |v||\le|\nabla v|$ and Hardy gives $|\int e_a v|\le C\sqrt\alpha(\mathcal I+B)^{1/2}\|\nabla v\|_2$, then apply Coulomb-form duality. The third follows by integrating $\int a\sigma v$ by parts.

The following two mass relations hold sample by sample. Let $U_X=\sum_i a_i$. Then
$$
U_X\le\int a S\le(1+C d^2)U_X,\qquad
\int a S=\int a\tau-\int a\tau t z. \tag{O8a}
$$
The first lower bound follows from $\Delta a\ge0$. For centers beyond $2d$, the function $a$ is harmonic on the whole ball and its average equals its central value. The same holds inside $H_0/2$. On the remaining balls Taylor expansion to second order and the vanishing first moment bound the error by $C a_i u_i^2/r_i^2\le C d^2 a_i$. For the second relation use $\int\sigma=0$ and integrate by parts against $a-a(\infty)$ and $\phi$ to obtain $\int a\sigma=-(4\pi)^{-1}\int(\Delta a)\phi_0$.

## 3. Measuring the radial field and choosing a trial density

Fix a small logarithmic width $\ell>0$. Choose a smooth real radial quadratic partition of unity
$$
\chi_{\rm in}^2+\sum_j\chi_j^2+\chi_{\rm out}^2=1.
$$
The inner and outer pieces are supported in $r\le H_0$ and $r\ge d$, respectively. The intermediate pieces are supported in $H_0/2<r<2d$ with $|\ln(r/R_j)|\le\ell$, uniformly bounded overlap and $O(1/\ell)$ pieces per dyadic interval. The inner and outer pieces equal one on $r<H_0/2$ and $r>2d$, respectively. Derivatives with respect to log radius are $O_\ell(1)$. Translating a fixed profile and normalizing the sum of squares allows $T_j=\int a\chi_j^2\tau\asymp\ell a(R_j)R_j^{-3}$. Write
$$
m_j(X)=T_j^{-1}\int a\chi_j^2\tau t z,\qquad
Y_j=m_j(X)+R_j\xi_j .
$$
The variables $\xi_j$ are independent with density $w^2$, where $w\ge0$ is smooth and compactly supported in $(-1,1)$ with $\int w^2=1$. Let $K>2$ be a large fixed constant and $0<\rho<1/2$ a small constant to be fixed later. Set
$$
C_j=1-Y_j-K R_j,\qquad c_j=C_j-\rho(C_j-2)_+ .
$$
Since $tz\le3/4$, for large $Z$ we have $c_j\ge1/5$. These choices give the trial particle number a definite one-sided margin.

Below $\mathbb E$ averages jointly over configurations and measurements. By the one-dimensional Poincaré inequality and $|\partial_s(tz)|\le C(r|\phi_0'|+|\phi_0|)/\Phi$,
$$
\sum_j\int a\chi_j^2\Phi\tau |c_j-1+tz|^2
\le C(\ell^2+\rho^2)\mathcal I+C_\ell B. \tag{O9}
$$
Indeed, $m_j$ is a weighted average on a piece with normalized density relative to $ds$ bounded by $C/\ell$. The ratios of maximum to minimum of $a,\Phi,\tau$ on each piece are uniformly bounded. The squared derivative in log radius integrated with weight $a\Phi\tau\,dx$ is bounded, by $r^2\tau/\Phi\le C$, by $C\mathcal I$. Bias and noise cost at most $C a(R_j)R_j^{-5}$ per piece, and $(C_j-2)_+\le |m_j|$. Jensen's inequality likewise gives
$$
\sum_j a(R_j)R_j^{-7}\big(m_j^2+|c_j-1|^2\big)
\le C_\ell(\mathcal I+B). \tag{O10}
$$

Multiply $\Psi(X)$ by the square root of the conditional density $p(Y|X)=\prod_j R_j^{-1}w((Y_j-m_j(X))/R_j)^2$ and normalize to obtain $\Psi_Y$. The outcome distribution is the squared norm before normalization times $dY$. Each $m_j$ is symmetric in electron labels, preserving antisymmetry and particle number. Averaging leaves all position terms unchanged. The kinetic energy increases by
$$
\frac{\|w'\|_2^2}{2}\sum_j R_j^{-2}\mathbb E\sum_i|\nabla_{x_i}m_j|^2
\le\epsilon\mathbb E\mathcal I+C_{\ell,\epsilon} B. \tag{O11}
$$
Cross terms vanish by $\int ww'=0$. The spherical mean potential of a cloud is the average of $1/\max(r,|x_i+u_i y|)$ over the template variable $y$. Its derivative in $x_i$ vanishes for $r_i<R_j/3$ and is otherwise at most $C r_i^{-2}$ by the Lipschitz width bound. Thus
$|\nabla_i m_j|\le C R_j^4 r_i^{-2}\mathbf1_{r_i\ge R_j/3}$.
The cost is at most $C\sum_j R_j^2\mathbb E N_{>R_j/3}$, bounded by (O3a) by
$C_\ell(h^{-1}+\sum_{R} R^{(5-\kappa)/2}\mathbb E\sqrt{\mathcal I})$, where $R$ runs over dyadic scales. Multiplying each wave function first by any fixed one-body spatial weight and expanding the same derivative identity shows that the averaged local kinetic energy also gains only a nonnegative term.

## 4. Local spectral estimates with a particle-number margin

Given $Y$, take
$$
P_Y=\chi_{\rm in}Q\chi_{\rm in}+\sum_j\chi_j P_j\chi_j,\qquad
p_Y=\rho_{P_Y},\qquad \delta=p_Y-\tau .
$$
Leave the outer piece empty. On intermediate pieces take $P_j=Q_{\nu_j}$ with $\nu_j=c_j^{2/3}>1/4$. By (O4), independently of $K,\rho$ there is a constant $C_*$ such that
$$
T_j^{-1}\int a\chi_j^2\rho_{P_j}\le c_j+C_* R_j c_j^{2/3}
\le 1-m_j-\tfrac\rho2(C_j-2)_+ .
$$
Indeed, for $C_j\le4$ choose $K>1+4^{2/3} C_*$ first and use $C_j\le1-m_j-(K-1)R_j$. For $C_j>4$ take $Z$ large and use $R_j\le2d$ and $c_j\le C_j$ to obtain $C_*R_j c_j^{2/3}\le(\rho/2)(C_j-2)$. The rank of the spectral projector need not vary continuously.

The operator $P_Y$ is a finite-rank positive contraction. Independent Bernoulli occupations of its natural orbitals give a mixture with one-body matrix $P_Y$, no coherence between particle-number sectors, and expected repulsion equal to the direct term less exchange.

**Trial cost.** Write $\delta=-\tau tz+e$. For any $\epsilon>0$ first choose $\ell,\rho$ sufficiently small. Then
$$
\int a r^2 e^2\le\epsilon\mathcal I+C_\epsilon B,\qquad
D(a\delta,a\delta)\le C\alpha(\mathcal I+B). \tag{O12}
$$
Use (O5) inside and $\int_{r>d}a r^2\tau^2\le C d^{\kappa-7}=C B$ outside. On intermediate pieces use (O9) and
$|\rho_{P_j}-c_j\tau|\le C R_j^{-5}c_j^{2/3}$. The integrated square of the latter error costs at most $C a(R_j)R_j^{-5}(1+|c_j-1|^{4/3})$ per piece. Sum using $R_j^2 v^{4/3}\le\epsilon'v^2+C_{\epsilon'}R_j^2$ and (O10). The second estimate uses the dual Hardy bound $D(f,f)\le C\int r^2 f^2$.

Put $A=\sqrt a$. We have
$$
\mathcal D_A(P_Y)+\int a\delta\phi
\le-\int a(\tau/\Phi)t(1-t)^{2/3}\phi_0^2
+\epsilon\mathcal I+C_\epsilon B. \tag{O13}
$$
Expand using the quadratic partition. The inner cost is $\frac12\int |\nabla(A\chi_{\rm in})|^2 q=O_\ell(B)$. On the outer piece set $f=A\chi_{\rm out}$. Then
$$
\mathcal D_f(0)=-\operatorname{Tr}(HQf^2)
\le\int(\Phi f^2+|\nabla f|^2/2)q\le C_\ell d^{\kappa-7}.
$$
Here we used $q\le C r^{-6}$ for $d\le r\le1$ and $q\le C r^{-3}$ for $r>1$.

On intermediate pieces let $f=A\chi_j$. Substitute $H_\nu=-\Delta/2-\nu\Phi,Q_\nu$ for $H,Q$ in the definition of $\mathcal D_f^\nu$. Since $f$ commutes with $\Phi$, the local kinetic identity gives
$$
\begin{aligned}
\mathcal D_f(Q_\nu)&\le\mathcal D_f(Q_\nu)+\mathcal D_f^\nu(Q)\\
&=\tfrac12\int |\nabla f|^2(q_\nu+q)
 +(\nu-1)\int f^2\Phi(q_\nu-q).
\end{aligned}
$$
By (O4) the leading term is $\int f^2\Phi\tau F(\nu^{3/2})$, where $F(v)=(v^{2/3}-1)(v-1)$. Set $v_j=|c_j-1|$. For $\nu=\nu_j$ the gradient term and Weyl remainder together are at most
$$
C_\ell a(R_j)R_j^{-7}
\left[R_j^2(1+v_j)+R_j(v_j+v_j^{4/3})\right].
$$
Here $|\nu_j-1|\nu_j\le C(v_j+v_j^{4/3})$. Bound the parentheses by $\epsilon' v_j^2+C_{\epsilon'}R_j^2$ and sum by (O10). Next replace $F(c_j)$ by $F(1-tz)$ using $|F'(v)|\le C|v-1|$, (O9) and Cauchy–Schwarz. Since $\int a\Phi\tau|tz|^2\le C\mathcal I$, (O9) gives $\sum_j\int a\chi_j^2\Phi\tau|c_j-1|^2\le C\mathcal I+C_\ell B$ with the first coefficient independent of partition width. Radial symmetry of the trial density gives $\int a\delta\phi=\int a\delta\phi_0$, and (O12) controls the error from $e$. To combine the main terms use $1-tz\ge1-t$ and set $v=1-tz$. By concavity the secant slope between $1$ and $v$ is at most $[1-(1-t)^{2/3}]/t$, also for $z<0$. Hence
$$
F(1-tz)-tz^2\le -t(1-t)^{2/3}z^2 .
$$
For $t=0$ this holds directly. Choose $\ell,\rho$ sufficiently small, then the parameters in Young's inequalities. This proves (O13).

**Particle-number margin.** Let $T_Y=\int a p_Y$ and $V_Y=\sum_j T_j(C_j-2)_+$. By (O8a), the exact weights in $m_j$ and the particle-number bound at the start of this section,
$$
\begin{aligned}
T_Y&\le \int a S+\int a\chi_{\rm in}^2(q-\tau)
 -\int a\chi_{\rm out}^2\tau-\tfrac\rho2 V_Y\\
&\le (1+C d^2)U_X-c d^{\kappa-3}-\tfrac\rho2 V_Y,\\
U_X&\le C h^{\kappa-3}+V_Y .
\end{aligned} \tag{O13a}
$$
The second line uses (O5) and the TF mass in $2d<r<4d$. The last uses $U_X\le\int a S$ and $-m_j\le C_j-1+(K+1)R_j\le2+(C_j-2)_+$. These inequalities hold on the entire conditional support before integrating out $X$. The outer piece costs only $O(B)$ and leaves a weighted particle-number margin of $d^{\kappa-3}=Z^{5/54}$.

## 5. Particle number and energy after mixing

Let $G_Y$ be the one-body matrix of the normalized conditional state and set $\bar A=\sqrt{1-a}$. Place the conditional state and the independent trial state $P_Y$ in two orthogonal copies of the one-body space. Apply the one-body unitary
$$
\begin{pmatrix}\bar A&A\\ -A&\bar A\end{pmatrix}
$$
through its exterior powers in each antisymmetric sector, then retain only the first copy. The resulting one-body matrix is $\bar A G_Y\bar A+A P_Y A$.

**Probability of exceeding neutrality.** Denote the output count in the first copy by $N'$ and take $s>0$, $v=e^s-1$. We have
$$
\langle e^{s(N'-Z)}\rangle_Y
\le e^{v T_Y}\int |\Psi_Y(X)|^2\prod_i[1-(1-e^{-s})a_i]dX . \tag{O13b}
$$
The integral includes the spin sum. To prove this, write the eigenpairs of $P_Y$ as $(p_j,e_j)$. Add an auxiliary space excluded from mixing and choose an orthonormal family $e'_j$ in it. The trial mixture in the second copy is the partial trace over the auxiliary space of a single Slater state occupying $\sqrt{p_j}e_j\oplus\sqrt{1-p_j}e'_j$. Let $J$ have columns $\sqrt{p_j}e_j$, so $JJ^*=P_Y$. Pulling the output observable $e^{sN'}$ back to the input gives the exterior powers of $I+v\Pi$, where $\Pi$ is the pulled-back output projection. Its compression to the original space plus the span of the occupied auxiliary orbitals is
$$
\begin{pmatrix}
I+v\bar A^2&v\bar A A J\\
vJ^*A\bar A&D_v
\end{pmatrix},
\qquad D_v=I+vJ^*aJ .
$$
Between two $Z$-fold wedge products in the first copy, evaluate matrix elements by the block determinant formula. Eliminating all occupied second-copy orbitals gives $\det D_v$ times the exterior power of order $Z$ of the Schur complement. Linearity and density allow arbitrary $\Psi_Y$. We have $\det D_v\le e^{vT_Y}$, and the Schur complement is positive and bounded by $I+v\bar A^2$. Tensor powers of positive operators of the same order preserve order, as does compression to the antisymmetric subspace. Divide by $e^{sZ}$ to obtain (O13b).

Take $s=Z^{-1/12}$. By (O13a), for each $X$ in the conditional support,
$$
\begin{aligned}
vT_Y-(1-e^{-s})U_X
&\le C(s^2+sd^2)U_X-cs d^{\kappa-3}-\tfrac\rho2 sV_Y\\
&\le C-c Z^{1/108}.
\end{aligned}
$$
since $(s^2+sd^2)h^{\kappa-3}=O(1)$ and $s+d^2=o(\rho)$. This controls both the probability and the first tail moment,
$$
\langle\mathbf1_{N'>Z} N'\rangle_Y
\le (Z+s^{-1})\exp(C-cZ^{1/108}).
$$
Each sector with $N'\le Z$ has energy at least $E_Z$, since missing electrons can be placed at infinity. For $N'>Z$ dropping repulsion gives the lower bound $-Z^2 N'/2$. Thus the output energy is at least $E_Z-o(1)$ uniformly in $Y$. We used only the neutral variational principle and the one-electron hydrogenic lower bound.

**Energy comparison.** The ordered pair density from the original state acquires a factor $(1-a(x))(1-a(y))$. The trial pair energy is at most $D(ap_Y,ap_Y)/2$. The cross term is bounded by the direct energy between the two output densities. Indeed, expand each of the two creation and two annihilation operators in the first output into two terms. Only terms with equal creation and annihilation counts in each copy survive. Cross exchange is nonnegative because spectral decomposition of both one-body matrices expresses it as a sum of positive Coulomb forms on orbital products. First use smooth orbitals, then pass to the limit using finite kinetic energy and Hardy.

The IMS identity gives the mixed one-body energy directly,
$$
\begin{aligned}
 &\operatorname{Tr}H(\bar A G_Y\bar A+A P_Y A-G_Y)\\
 &\qquad=\mathcal D_A(P_Y)-\mathcal D_A(G_Y)
 +\tfrac12\int (|\nabla A|^2+|\nabla\bar A|^2)\rho_{G_Y}.
\end{aligned}
$$
Write $\mu=\sum_i\delta_{x_i}$ and $w_{ik}=a_i+a_k-a_i a_k$. Equation (O11) controls the kinetic change under measurement, (O3) controls the IMS mixing error, and $\mathbb E\mathcal D_A(G_Y)\ge\mathcal D_A(G)$. Writing nuclear attraction as $-\Phi-P_\tau$, subtracting trial energy from original energy gives
$$
\mathcal D_A(G)\le\epsilon\mathbb E\mathcal I+C_\epsilon B
+\mathbb E\left[\mathcal D_A(P_Y)-\mathcal J\right], \tag{O14}
$$
where
$$
\begin{aligned}
\mathcal J={}&\tfrac12\sum_{i\ne k}\frac{w_{ik}}{|x_i-x_k|}
-D((1-a)\mu,ap_Y)-\tfrac12D(ap_Y,ap_Y)\\
&-D(\tau,a\mu-ap_Y).
\end{aligned}
$$
We always average $X,Y$ in the same joint law. Write $W=\sum_i a_iS_i$ and $M=W-ap_Y=a\sigma+e_a-a\delta$. By Newton's theorem and $w_{ik}\ge0$ we may replace particles by their clouds in a lower bound on the pair term. Including self-energies costs at most $C\sum_i a_i/u_i$. In the other terms replace $(1-a)\mu$ by $S-W$ and $a\mu$ by $W$, using for $p\ge0$ the bound
$$
0\le P_p(x_i)-\int S_iP_p\le
\int_{|y-x_i|<u_i}\frac{p(y)}{|y-x_i|}\,dy .
$$
The total error is controlled by
$$
C\sum_i a_i/u_i+
\sum_i\int_{|y-x_i|<u_i}
\frac{a_i\tau(y)+(1-a_i)a(y)p_Y(y)}{|y-x_i|}\,dy .
$$
whose expectation is at most $\epsilon\mathbb E\mathcal I+C_\epsilon B$. Here are the details.

- For $r_i\le h$ the trial density on the ball is $q$. The nuclear-scale and inner-annulus diagonal bounds give a cost per electron at most $C h^\kappa(Z/r_i)^{1/2}$. For $r_i\le Z^{-1}$ use $q\le C Z^3$ and $\tau\le C(Z/r)^{3/2}$ directly. Scaling by the ball radius $O(Z^{-1})$ gives $C h^\kappa Z$. By the rough kinetic estimate $\|n_G\|_{5/3}\le C Z^{7/5}$ in E, Hölder bounds the total cost here by $C h^\kappa Z^{1/2+7/5}h^{7/10}=C B$.
- For $h\le R\asymp r_i\le4d$ we have $u_i\asymp R^2$, $a(y)\asymp a_i$ and $p_Y(y)\le C R^{-6}(1+\sum_{j\sim R}|c_j-1|)$, counting only pieces meeting a slightly larger annulus. Let $N_R$ count original particles in the annulus. Each annulus costs at most $C a(R)R^{-2}N_R(1+\sum_{j\sim R}|c_j-1|)$. Control the constant term by the sum following (O3a). Young's inequality bounds each product by $\epsilon' a(R)R^{-7}|c_j-1|^2+C_{\epsilon'}a(R)R^3 N_R^2$. Apply (O10) to the first term. By (O3a) the second sums to at most $C_{\epsilon',\ell}(h^{\kappa-3}+d^4\mathcal I)$. Fix $\epsilon'$ small, then take $Z$ large.
- For $r_i>4d$ the trial density satisfies $p_Y=0$ throughout the ball. By $\tau\le C r^{-6}$ and the choice of radii, the total cost is at most $C d^{\kappa-2}N_{>4d}$, again controlled by (O3a).

After replacing particles by clouds the first term including self-energies equals $[D(S,S)-D(S-W,S-W)]/2$. Collecting the remaining terms gives
$$
\begin{aligned}
&\tfrac12[D(S,S)-D(S-W+ap_Y,S-W+ap_Y)]-D(\tau,M)\\
&\qquad=D(\sigma,M)-D(M,M)/2 \\
&\qquad=D(\sigma,a\sigma)-\int a\delta\phi+\int e_a\phi-D(M,M)/2 .
\end{aligned}
$$
By (O8) and (O12), $D(M,M)\le C\alpha(\mathcal I+B)$ with $\alpha=O(d^\kappa)$. Substituting (O13) into (O14) and absorbing by (O7) gives
$$
\mathcal D_A(G)+c'\mathbb E\mathcal I\le C B. \tag{O15}
$$
First choose $K$, fix $\epsilon$ according to the positive margin in (O7), then choose $\ell,\rho,\zeta$ and the Young parameters in order. Finally take $Z$ large. By (O3a), for $h\le b\le d$ we have $\mathbb E N_{>b}^2\le C b^{-6}$ since $B b^{7-\kappa}\le1$. All conclusions survive averaging over a ground-state ensemble.

## 6. Transfer to a kinetic-energy minimizer of the same density

Return to a ground-state ensemble of density $n$ with one-body matrix $G$. Since $\bar A\gamma\bar A+AGA$ remains a positive contraction of density $n$, kinetic minimality, IMS, (O3) and (O15) yield
$$
\mathcal D_A(\gamma)\le\mathcal D_A(G)+C B .
$$
The following applies to both $G$ and $\gamma$. Given $b$ choose $\theta=c_\chi b^{\kappa/2}\chi_b/A$ with $c_\chi>0$ sufficiently small that $|\theta|\le1/2$. By $a|\nabla\theta|^2\le C b^\kappa r^{-2}\mathbf1_{r\ge c b}$ the derivative of $\sqrt{1-\theta^2}$ obeys the same estimate. Apply IMS to $A\gamma A$ and drop the nonnegative $\mathcal D_{A\sqrt{1-\theta^2}}$. The localization error is at most $C b^{\kappa-2}\mathbb E N_{>c b}\le C b^{\kappa-5}\le C B$. Dividing by $c_\chi^2 b^\kappa$ gives (O2).
