# B2. From compact regions to inner Coulomb annuli of the screened potential

We retain the notation of B1. Inner comparison requires spectral windows varying with radius. We use a radial multiplier for narrow windows and a quantity monotone along trajectories for the others. Away from the diagonal we need only fixed-time transport.

## 1. Scaling and the target sum

Normalize the nuclear charge to one. The neutral TF potential and one-body operator are
$$
 V(x)=-\frac{\chi(|x|/a)}{|x|},\qquad
 a=\tfrac12(3\pi/4)^{2/3},\qquad H=-h^2\Delta/2+V .
$$
where $\chi(0)=1$ and $\chi(\infty)=0$. For a smooth annular weight $w$ away from zero write
$$
\begin{aligned}
V_R(z)&=R V(Rz),\qquad \lambda=h/\sqrt R,\\
H_R&=-\lambda^2\Delta/2+V_R,\qquad P_R=\mathbf1_{(-\infty,0)}(H_R),\\
D_R(w;\lambda)&=\int w(z)(X_{P_R}(z)-L_{P_R}(z))\,dz .
\end{aligned}
$$
In original units the endpoint-localized exchange difference is $R^{-1}D_R$, so $h^2$ times the original integral equals $\lambda^2D_R$. Use $V_0(z)=-1/|z|$ to define $D_0$. We aim for the following estimate for small positive $R,\lambda$ and sufficiently small $\gamma>0$,
$$
\lambda^2D_R(w;\lambda)=
\frac{\log(1/\lambda)}{36\pi^3}\int w\Delta V_R+
\lambda^2D_0(w;\lambda)
+O_w(R^\gamma(1+\log(1/\lambda)))+o_w(1).
\tag{1}
$$
Here $o_w(1)$ refers to the joint limit of $R,\lambda$. On a nuclear annulus $\Delta V_R=O(R^{3/2})$, but $R\to0$ alone need not make its product with $\log(1/\lambda)$ vanish. For comparison on individual annuli, (1) gives the sufficient condition $R^\gamma\log(1/\lambda)\to0$. Summing over all inner annuli requires no such additional restriction.

## 2. Radial multiplier and narrow spectral windows

The next two sections also allow $R=0$. Choose a smooth compactly supported cutoff $\phi$ equal to one on the initial annulus with slightly larger support. Write
$$
r=|x|,\quad V_R=-1/r+cR+O(R^{3/2}r^{1/2}),\qquad
|\partial_r^j(V_R+1/r-cR)|\le C_j R^{3/2}r^{1/2-j}
\quad(Rr\ll1).
\tag{2}
$$
These bounds follow by integrating $\chi''=\chi^{3/2}/\sqrt{x}$ twice with finite $\chi'(0)$, then differentiating the equation inductively.

Suppose $M$ is large, $R\le M^{-10}$ and $\lambda$ sufficiently small. Write $H=H_R$. We first prove
$$
\lambda^2\operatorname{Tr}\phi\mathbf1_{|H|\le\lambda/\sqrt M}\phi
\le C M^{-1/12}.
\tag{3}
$$
Use the radial multiplier of W, Eq. (V), with $\alpha=1/4$. Divide $H$ by $\lambda^2$ and put $Z'=\lambda^{-2}$, $b=1$ and $r_*=M^{1/3}$ there. The window width is exactly $\sqrt{Z'}\,r_*^{-3/2}$. The multiplier needs only the following local conditions. For $\Phi=-V_R/\lambda^2$, (2) gives on $r<2r_*$ the estimates $\Phi\asymp Z'/r$ and $2(1-\alpha)\Phi+r\Phi'\ge c Z'/r$ since $Rr_*\ll1$. On a rescaled annulus at $s\asymp r_*$ the local parameter is $\lambda/\sqrt{s}$ and the corresponding window width is a fixed multiple thereof. Thus the short-time window estimate of B1 gives mass $O(Z's)$. Integration by parts as in (V) gives $O(Z' r_*^{-1/4})$, proving (3). No particular relation between $R$ and $Z'$ is required.

## 3. A commutator excluding spatial returns

Choose $S$ as in B1 §2 and set $Q=P_R-S$ and $Q_j=(H/\lambda)^jQ$. We prove that for some fixed $\beta>0$, whenever $M\le\lambda^{-\beta}$,
$$
\frac{\lambda^2}{d}\int_{\operatorname{supp} w} dz
\int_{|y-z|<d} |Q_j(y,z)|^2dy
\le C M^{-1/12},\qquad j=0,1,\quad \lambda\le d\le M^{-10}.
\tag{4}
$$
Constants can depend on the fixed compact annulus. Below $M^C$ denotes a fixed power that can vary between occurrences. We need only finitely many such estimates and choose $\beta$ at the end.

### 3.1. Spectral windows and initial directions

Write $v=H/\lambda$. Before the fixed energy cutoff $\chi_0(H)$ of B1, split the multiplier of $Q_j$ as
$$
v^j(\mathbf1_{v<0}-f(Mv))+F_j(v),
\qquad F_j(v)=v^j(f(Mv)-f(v)).
$$
For $0\le j\le2$ the first term times $\chi_0(H)\phi$ has squared Hilbert–Schmidt norm, multiplied by $\lambda^2$, at most $CM^{-1/12}$. Use (3) on $|v|\le M^{-1/2}$. Outside, the multiplier is $O_N(M^{-N})(1+|v|)^{-N}$, so use the short-time positive majorant of B1. On the real axis $F_j$ has a rapidly decreasing envelope independent of $M$, and $\widehat F_j$ is supported in $t_0\le |t|\le C_0 M$ for fixed $t_0>0$. The Fourier representation in B1 gives $\|\widehat F_j\|_1\le C M^C$.

Write $p=|\xi|^2/2+V_R(x)$, $L=x\times\xi$ and $l=|L|$. In a fixed compact momentum band above the initial annulus choose $0\le a_g\le1$ equal to one above $\operatorname{supp}\phi$ near $p=0$ with $l\ge 4/M$, and zero for $l\le 3/M$. Every fixed-order symbol seminorm is at most $CM^C$. Write $a^w$ for Weyl quantization with parameter $\lambda$. Cut the kernel off properly within $|x-y|<M^{-6}$ by a real symmetric cutoff unchanged near the diagonal. Let $A_b=(1-a_g^w)\phi$. By the short-time positive majorant in B1, Eq. (2),
$$
\lambda^2\|F_j(v)\chi_0(H)A_b\|_{\rm HS}^2\le C M^{-2}+C\lambda M^C.
\tag{5}
$$
The leading term counts only the area of two small polar caps. The remainder needs one short-time stationary phase estimate with parameters, losing a fixed power of $M$ in finitely many symbol derivatives.

On good directions take $a=\theta(M^4p)a_g$ with $\theta$ equal to one on $[-1,1]$ and zero outside $[-2,2]$. For $j\le2$ we have
$$
\|F_j(v)\chi_0(H)a_g^w\phi-F_j(v)a^w\phi\|_{\rm HS}
\le C\lambda^{-1/2}M^C .
$$
Indeed $a_g-a=pq$ with $q$ smooth and compactly supported with the same polynomial derivative bounds. The kernel formula gives $\|q^w\|_{\rm HS}\le C\lambda^{-3/2}M^C$ and
$\|Hq^w-(pq)^w\|_{\rm HS}\le C\lambda^{-1/2}M^C$. Obtain the latter by differentiating the kernel, Taylor expanding the potential once at the midpoint and integrating by parts in momentum. Use $\|H F_j(v)\|\le C\lambda$ and rapid decay of $(1-\chi_0(H))F_j(v)$. This factorization avoids separate functional calculus on shrinking windows.

### 3.2. Spatial separation

Split $\phi$ into smooth pieces of diameter at most $M^{-4}$ denoted by $\nu_z$. Here $z$ temporarily denotes their centers. Their number and fixed-order cutoff derivatives have polynomial bounds. Write $A_z=a^w\nu_z$ and $U(t)=\exp(-itH/\lambda)$. For $t_0\le t\le C_0 M$ and $\varepsilon=\pm1$ we prove
$$
\|\mathbf1_{|y-z|\le 10 M^{-4}} U(\varepsilon t)A_z\|_{\rm HS}
\le C\lambda^{-1/2} M^C .
\tag{5a}
$$

Write $e_r=x/r$ and take
$$
a_* = \xi-\frac{L\times e_r}{l^2},\qquad
F_z=(x-z)\cdot a_*=x\cdot\xi-z\cdot a_* .
$$
Let $H_p=\xi\cdot\partial_x-\nabla V_R\cdot\partial_\xi$ denote the Hamiltonian vector field. By $H_pL=0$ and $H_p e_r=L\times e_r/r^2$,
$$
H_p a_*=(r^{-2}-V_R')e_r,\qquad
H_p F_z=2(p-V_R)-r V_R'-(r^{-2}-V_R')z\cdot e_r .
$$
On the region
$$
|p|\le4 M^{-4},\quad l\ge M^{-1},\quad r\le (2+C_0)M
$$
the bound $l^2/r^2\le 2(p-V_R)$ ensures $r\ge c M^{-2}$, hence $|a_*|\le CM$. By (2),
$$
H_p F_z\ge (2r)^{-1},\qquad M H_p F_z\ge 2c_1
$$
with fixed $c_1>0$. In particular this function increases along the flow even for inward initial radial velocity.

Take the real symbol
$$
b(t)=\Theta(M^4 p)\,\ell(M^2 l^2)\,
\sigma(\varepsilon M F_z-c_1 t)\,
\tau((r-t)/M),\qquad 0\le t\le C_0M .
$$
Each factor lies in $[0,1]$. The function $\Theta$ equals one on $[-3,3]$ and is supported in $[-4,4]$. The function $\ell$ vanishes on $[0,1]$ and equals one on $[4,\infty)$. The increasing function $\sigma$ vanishes on $(-\infty,-c_1t_0/2]$ and equals one on $[-c_1t_0/4,\infty)$. The decreasing function $\tau$ equals one on $(-\infty,1]$ and vanishes on $[2,\infty)$. Extend the symbol by zero outside the angular momentum or energy restrictions. Since $|a_*|\le CM$, on $|x-z|\le 12M^{-4}$ we have $M|F_z|\le CM^{-2}$. Thus $b(0)=1$ on the support of $a(x,\xi)\nu_z(x)$, whereas for $t\ge t_0$ the symbol $b(t)$ vanishes throughout $|x-z|\le12M^{-4}$.

Put $D=\partial_t+\varepsilon H_p$. The first two factors have zero $D$ derivative. The derivatives of the third and fourth factors are respectively
$$
\sigma'(\varepsilon M F_z-c_1t)\,(M H_pF_z-c_1),
\qquad
-\tau'((r-t)/M)\,(1-\varepsilon \xi\cdot e_r)/M.
$$
In the fourth transition region $r\ge M$ we have $|\xi|\le CM^{-1/2}$. Thus $Db\ge0$. More precisely,
$$
2(1-b)Db=\sum_{j=1}^{J} c_j^2
$$
is a sum of squares of a fixed finite number of smooth real symbols with polynomial bounds on every fixed-order derivative. Make each transition by affine rescaling of $S(u)=e^{-1/u}/(e^{-1/u}+e^{-1/(1-u)})$ on $0<u<1$, extended by zero and one. The functions $S,1-S,S'$ have smooth square roots. Expand using $1-\prod b_i=\sum_i(1-b_i)\prod_{k<i}b_k$. All remaining speed factors under square roots have strictly positive lower bounds on the relevant supports.

### 3.3. Finite-order quantum estimates

Let $B(t)=b(t)^w$ and $C_j=c_j^w$. In operator norm,
$$
\begin{aligned}
\partial_t B+\frac{i\varepsilon}{\lambda}[H,B]&=(Db)^w+O(\lambda^2 M^C),\\
(1-B)(Db)^w+(Db)^w(1-B)&=\sum_j C_j^*C_j+O(\lambda^2 M^C).
\end{aligned}
$$
The kinetic part of the first formula is exact on the untruncated kernel. The potential difference expanded about the midpoint through second order leaves a cubic remainder, giving the stated precision after division by $\lambda$. The second formula follows by pairwise cancellation of the antisymmetric first-order Weyl products. All symbols are supported where $r\gtrsim M^{-2}$ and $r+|\xi|\lesssim M$ with each derivative bounded by a power of $M$. Thus the potential is smooth in the cutoff tube and outside it we integrate by parts in momentum any fixed number of times. Specifically, kernel derivatives in $\lambda\partial$ through any fixed order are bounded by $C_N\lambda^{-3}M^{C_N}(1+|x-y|/\lambda)^{-N}$ with cutoff derivatives costing fixed powers of $M$. The cubic remainder gains $|x-y|^3$ and Schur integration gives $O(\lambda^3 M^C)$. The usual second-order Weyl product remainder estimate needs only finitely many similar seminorms. Both endpoints of the truncated kernel avoid the singularity. Apply the commutator identity first on the operator domain and extend by continuity.

For $u(t)=U(\varepsilon t)u_0$ this yields
$$
\frac{d}{dt}\|(1-B(t))u(t)\|^2
\le -\sum_j\|C_j(t)u(t)\|^2+C\lambda^2M^C\|u_0\|^2 .
$$
Sum over $u_0$ obtained by applying $A_z$ to an orthonormal basis. Since $b(0)=1$ on the input principal support,
$$
\|(1-B(0))A_z\|_{\rm HS}\le C\lambda^{-1/2} M^C,\qquad
\|A_z\|_{\rm HS}\le C\lambda^{-3/2}M^C.
$$
The first estimate needs only principal symbol multiplication, gaining $\lambda$ in the remainder, and Plancherel for Weyl kernels. Integrating up to $t\le C_0M$ gives $\|(1-B(t))U(\varepsilon t)A_z\|_{\rm HS}^2\le C\lambda^{-1}M^C$. For $t\ge t_0$ the kernel of $B(t)$ vanishes in the output ball of (5a), since its midpoint is within $12M^{-4}$ of the center. This proves (5a).

### 3.4. Recovering the small-ball radius

Fourier inversion of $F_j$ and (5a) give in the same output ball
$$
\|F_j(v) A_z\|_{{\rm HS},\mathrm{loc}}\le C\lambda^{-1/2}M^C,
\qquad 0\le j\le 2.
$$
Take a smooth cutoff $\psi_z=1$ on $|y-z|\le 3M^{-4}$ supported in $|y-z|<5M^{-4}$. For $j\le1$ let $u$ be a column of $F_j(v)A_z$. Then $Hu/\lambda$ is the corresponding column of $F_{j+1}(v)A_z$. The local kinetic identity and the explicit commutator $[H,\psi_z]$ give
$$
\|\psi_z u\|+\|H(\psi_z u)/\lambda\|
\le CM^C(\|u\|_{\rm loc}+\|Hu/\lambda\|_{\rm loc}).
$$
Local norms use the larger ball in (5a). Indeed test the equation with the square of an intermediate cutoff $\psi'$ times $\bar u$ to control $\|\lambda\psi'\nabla u\|$ by the right side. Applying B1, Eq. (6), to $\psi_z u$ gains in the mass within radius $d$ of the actual starting point of that column a factor $d$ since $d\le M^{-10}$. Sum the pieces by the triangle inequality, absorbing their number into $M^C$. For the narrow remainder, bad directions and energy replacement errors of §3.1 use B1, Eq. (6), columnwise, again raising $j$ by just one. Thus the left side of (4) is bounded by
$$
C(M^{-1/12}+M^{-2}+\lambda M^C).
$$
Only finite orders enter. Choose $\beta>0$ so that for $M\le\lambda^{-\beta}$ the last term is at most $M^{-1}$, giving (4).

For each relative distance annulus choose
$$
M=\min\big(R^{-1/10},\lambda^{-\beta},d^{-1/10}\big).
$$
Taking $0<\gamma\le\min(1/240,\beta/24)$, the square root of the right side of (4) is bounded by
$$
C\,e(d),\qquad e(d)=R^\gamma+\lambda^\gamma+d^\gamma.
\tag{6}
$$
For the pure Coulomb potential omit the first term. Using Jacobi distance in place of Euclidean distance changes only fixed constants. For $d\asymp\lambda$, interior $H^2$ estimates and Sobolev embedding after rescaling to a unit ball also give
$$
\int_{\operatorname{supp} w}|Q(z,z)|^2dz\le C \lambda^{-4}e(\lambda)^2.
\tag{7}
$$
Specifically, columnwise $|Q(z,z)|^2\le C\lambda^{-3}\int_{|y-z|<C\lambda}(|Q|^2+|H_yQ|^2)dy$. The same rescaling gives the version taking on the left the supremum over $|y-z|\le\lambda$ of $|Q(y,z)|$. This estimate improves the compact remainder from logarithmic to constant order.

## 4. Uniform comparison of short-distance exchange differences

Fix a small $\delta>0$ and smooth cutoff $\zeta(d/\delta)$ equal to one for $d\le\delta$ and zero for $d\ge2\delta$. Write $X^{\rm near}$ for exchange with this weight and $D^{\rm near}$ for the result after subtracting the full same-density LDA. Each $S$ below uses a short-time plateau independent of $\delta$, equal to one for both short trajectories when $d\le2\delta$.

Equations (4)–(7) and the Jacobi spherical mean in B1 give
$$
\begin{aligned}
&\lambda^2\left|\int w\big[(X_{P_R}^{\rm near}-L_{P_R})-(X_S^{\rm near}-L_S)\big]\right|\\
&\qquad \le C_w\big[\delta^\gamma+(R^\gamma+\lambda^\gamma)(1+\log(1/\lambda))\big]+o_\delta(1).
\end{aligned}
\tag{8}
$$
Here $o_\delta(1)$ denotes the joint limit at fixed $\delta$ as $R,\lambda$ tend to zero. The constant outside parentheses is independent of $\delta$. We give details term by term.

- On each dyadic annulus in $\lambda\le d\le2\delta$, the weighted bound on $\lambda^2 X_Q$ is $C e(d)^2$ and the linear replacement error for the short-time kernel and Jacobian is $C e(d)$. Let $s$ denote Jacobi distance. Replacing $\zeta(d/\delta)$ by $\zeta(s/(k(z)\delta))$ changes the cutoff only at $s\asymp\delta$ by $O(s)$, giving the same bound.
- For each $s\ge\lambda$ the Duhamel spherical-mean error of B1 §6 is at most $C e(s)/\lambda$ after integration over initial points. For $0<s<\lambda$ use (4) with $d=C\lambda$ to get $C e(\lambda)\sqrt{\lambda/s}/\lambda$, integrable against $s\,ds$. Below scale $\lambda$ the supremum version of (7) bounds $\lambda^2 X_Q$ and the linear kernel replacement by $O(e(\lambda)^2)$ and $O(e(\lambda))$, respectively. The second-order Taylor term of same-density LDA is $O(e(\lambda)^2)$ by (7). The crude diagonal bound alone would leave an undetermined constant.
- With the smooth cutoff we have $\int_0^\infty u f_0(u)\operatorname{sinc}u\,\zeta(\lambda u/(k\delta))du=1/2+O((\lambda/\delta)^2)$ by $\partial_u\operatorname{sinc}^2u=-2u f_0(u)\operatorname{sinc}u$. After multiplication by the scaling factor and $Q(z,z)$ the uncancelled part is at most $C\lambda/\delta^2=o_\delta(1)$.

Summing $d^\gamma$ over dyadic annuli gives at most $C\delta^\gamma$, proving (8).

Next compare the two smoothed projectors. By B1, Eq. (9c), for small fixed $\delta$ we have
$$
\begin{aligned}
&\lambda^2\int w\big[(X_{S_R}^{\rm near}-L_{S_R})-(X_{S_0}^{\rm near}-L_{S_0})\big]\\
&\quad-\frac{\ln(1/\lambda)}{36\pi^3}\int w\Delta V_R
=O_w(\delta)+o_{w,\delta}(1).
\end{aligned}
\tag{9}
$$
For each frozen ball the near difference equals minus the frozen far exchange. After multiplication by $\lambda^2$ the latter has a limit at fixed $\delta$ continuous in $k$. Indeed beyond a fixed distance only the average of $\cos^2(kd/\lambda)$ survives in the explicit free kernel, all other terms being lower order. Thus the frozen-ball difference vanishes. In B1, Eq. (9c), the $|\nabla V|^2/k^2$ terms cancel by continuity, $\Delta V_0=0$ and $\Delta V_R\to0$. Only the displayed logarithmic term must be retained. The bound $O_w(\delta)$ is uniform in $R,\lambda$, so let $\delta\downarrow0$ at the end.

## 5. A two-time trace formula beyond a fixed distance

Let $W_\delta(z,y)=w(z)(1-\zeta(|y-z|/\delta))/|y-z|$. We prove
$$
\lambda^2\int W_\delta(z,y)(|P_R(y,z)|^2-|P_0(y,z)|^2)\,dy\,dz=o_\delta(1).
\tag{10}
$$
Choose the time plateau independently here. Take $f_*=\mathbf1_{(-\infty,0)}*\rho_*$ with $\widehat\rho_*$ smooth, compactly supported and equal to one near zero. Use the convention $\widehat b(t)=\int e^{itv}b(v)\,dv$. Fix $\delta>0$ and choose $\tau>0$ sufficiently small that for $t\in\tau\operatorname{supp}\widehat\rho_*$ the classical displacement from the initial annulus and local energy band is less than $\delta/2$. Fix $T$ sufficiently large and write
$$
f_\tau(v)=f_*(\tau v),\qquad f_T(v)=f_*(Tv),\qquad
B_R=b(H_R/\lambda)\chi_0(H_R),\quad b=f_T-f_\tau .
$$
Then $b$ is Schwartz and $\widehat b$ is supported in a fixed bounded time set away from zero. By short-time localization in B1 §4 and the deep negative lemma in E, the full smoothed projector for $f_\tau$ on $|y-z|\ge\delta$ has local Hilbert–Schmidt norm $O_{\delta,N}(\lambda^N)$. By the narrow remainder estimate of §3.1 with $M=T$ we get
$$
\limsup_{R,\lambda\to0}\lambda^2
\|(\mathbf1_{H_R<0}-f_T(H_R/\lambda))\chi_0(H_R)\phi\|_{\rm HS}^2
\le C T^{-1/12}.
$$
Short-time positive domination gives $\lambda^2\|B_R\phi\|_{\rm HS}^2\le C_\tau$ since $|b|$ has a rapidly decreasing envelope independent of $T$. Thus by Cauchy–Schwarz replacing $P_R$ by $B_R$ in the far quadratic form gives an upper-limit error $O_\delta(T^{-1/24})$. This also holds in the pure Coulomb case.

### 5.1. Limit of the local trace

Keep $T$ fixed. Since $W_\delta$ tends uniformly to zero as $|y|\to\infty$, approximate it uniformly by finite real linear combinations of $\psi(z)^2 c(y)$ with $\psi,c$ real, smooth and compactly supported and $\psi$ supported in a slightly larger initial annulus. Every real smooth compactly supported initial weight is a difference of squares. The local Hilbert–Schmidt bound controls the approximation error. For each product weight we have
$$
\begin{aligned}
\lim_{R,\lambda\to0}\lambda^2
\operatorname{Tr}(\psi B_R^* c B_R\psi)
&=(2\pi)^{-4}\int dz\,d\xi\,\delta\big(|\xi|^2/2-1/|z|\big)\,\psi(z)^2\\
&\quad\times\int_{\mathbb R}|\widehat b(t)|^2 c(Y_0(t;z,\xi))dt .
\end{aligned}
\tag{11}
$$
Here $Y_R$ is the position component of the classical flow $\Phi_R^t$. Only local Hilbert–Schmidt norms enter the trace, allowing infinite total rank for the pure Coulomb projector.

Fix $\epsilon>0$ and remove the polar caps $l\le 2\epsilon$. In the remaining directions the zero-energy Coulomb flow avoids the singularity and remains compact on every fixed time interval. Indeed $l^2\le 2r$ gives a positive radial lower bound and energy conservation bounds the speed. Take $F_z$ from §3.2. When $R=p=0$ we have $H_pF_z=1/r$. Since $F_z$ vanishes at $x=z$, no return is possible at nonzero time. Let $\operatorname{supp}\widehat b\subset[-T_1,T_1]$. By compactness and continuous dependence, for sufficiently small fixed $v_0>0$ initial conditions with $l\ge\epsilon$ and $p$ sufficiently close to zero stay in a smooth compact set for $|t|\le 3T_1$, and endpoint separation is uniformly positive for $v_0\le |v|\le 2T_1$. These bounds are uniform for small $R$.

Take $a(z,\xi)=\psi(z)g(z,\xi)$ with $0\le g\le1$ smooth, supported in these good directions and a narrow energy band and equal to one near $l\ge2\epsilon$ and $p=0$ above the initial annulus. Put $A=a^w$. The short-time majorant of §3.1 gives
$$
\lambda\|B_R\psi-b(H_R/\lambda) A\|_{\rm HS}
\le C_\tau\epsilon+o_{\epsilon,T,\tau}(1).
$$
Indeed $\psi-A$ leaves only the polar caps on the energy surface, and $(1-\chi_0(H_R))b(H_R/\lambda)A$ is negligible to arbitrary order. After fixing $\epsilon,T$, use symbol cutoffs at scales independent of $\lambda$. Choose $g$ converging locally with the smooth potentials as $R$ tends to zero.

### 5.2. Fixed-time transport using only the principal symbol

If $D=d^w$ quantizes a real symbol supported in the good set, then on the required fixed time interval
$$
U(s)D=(d\circ\Phi_R^{-s})^w U(s)+O_{\rm HS}(\lambda^{1/2}).
\tag{11a}
$$
Indeed the transported symbol satisfies $\partial_s d_s+H_p d_s=0$. As in §3.3 expand the potential difference to second order at the kernel midpoint. The remainder multiplies the kernel by $O(|x-y|^3/\lambda)$. The kernel is bounded by $C_N\lambda^{-3}(1+|x-y|/\lambda)^{-N}$ with midpoint in a fixed compact set, so the remainder has Hilbert–Schmidt norm $O(\lambda^{2-3/2})$. Cutting off outside a fixed thin tube costs arbitrarily high order, and both variables avoid the singularity inside. Unitarity and Duhamel give (11a).

Use (11a) once on either side and one principal-symbol multiplication by $c$ in between to get
$$
cU(t)A=U(t)D_t+O_{\rm HS}(\lambda^{-1/2}),
\qquad D_t=(c(Y_R(t;z,\xi))a(z,\xi))^w .
$$
The middle product remainder gains one $\lambda$, limiting the precision. Fourier invert $b(H_R/\lambda)A$ on the right first and use this formula for $cU(t)A$. Since $\lambda\|b(H_R/\lambda)A\|_{\rm HS}$ on the left is bounded, the normalized error is $O_{\epsilon,T,\tau}(\lambda^{1/2})$. Now expand the left and put $v=t-s$ for the time difference, leaving
$$
\frac{\lambda^2}{(2\pi)^2}
\iint \widehat b(t)\overline{\widehat b(t-v)}
\operatorname{Tr}(A^* U(v)D_t)\,dt\,dv .
$$

For $v_0\le |v|\le 2T_1$ partition the symbols of $A,D_t$ spatially into finitely many fixed pieces of diameter less than one tenth the separation. Choose the kernel tube even thinner. Disjoint input supports give zero Hilbert–Schmidt inner product since $U(v)$ acts only on the output. For overlapping inputs propagate the relevant piece of $D_t$ by (11a). Its principal output support is disjoint from that of the corresponding $A$ piece. Pairing the remainder and multiplying by $\lambda^2$ costs at most $C\lambda^2\lambda^{-3/2}\lambda^{1/2}=C\lambda$. This removes time differences away from zero.

Use a smooth cutoff near $v=0$. As in B1, Eq. (2), apply stationary phase in $v$ and energy, evaluating the amplitude at $v=0$. The fixed smooth compact support of $A,D_t$ makes this uniform in $t$ and valid for complex time weights. Stationary phase gives $2\pi\lambda$, which multiplied by $\lambda^2(2\pi)^{-2}(2\pi\lambda)^{-3}$ yields $(2\pi)^{-4}$. The energy surface product is $a^2 c(Y_R(t))$ and the time weight is $|\widehat b(t)|^2$. Take $R,\lambda\to0$ first, then $\epsilon\downarrow0$, to obtain (11).

Equation (11) has the same limit for $R=0$. Subtract and let $T\to\infty$ to obtain (10). Combining (8)–(10), fix $\delta$, then take $R,\lambda\to0$ and finally $\delta\to0$. If $E$ denotes the difference in (1) after removing the two explicit terms, we have
$$
\limsup_{R,\lambda\to0}
\big(|E|-C R^\gamma(1+\log(1/\lambda))\big)_+=0 .
$$
This is (1), with explicit constant independent of $\delta$.

## 6. Localization across scales and extreme radii

On a fixed rescaled annulus where $U$ and all derivatives are uniformly bounded, the local lemma in E applies to $-\eta^2\Delta/2+U$ with $0<\eta\le1$. Arbitrary-order decay of the deep negative spectrum uses only a slightly larger neighborhood, independently of total negative rank. Localize the other smooth compact energy cutoffs by the nested resolvent commutators of B1 §7. We now treat both ends of the sum.

**Exterior.** For original radius $R\gg1$ use potential $U_R(z)=R^4 V(Rz)$ and parameter $\eta=hR$. The neutral TF tail $V(r)\sim-c_\infty r^{-4}$ and the equation show that $U_R$ is strictly negative with uniform bounds of all orders on fixed rescaled annuli. For small $\eta$ use only the compact-region $O$ version without a no-return assumption. On each annulus,
$$
h^2\left|\int w(x/R)(X_P-L_P)\,dx\right|
\le C h^2 R^{-1}\eta^{-2}(1+\log(1/\eta))
=C R^{-3}(1+\log(1/(hR))).
$$
For $\eta$ bounded below, divide the operator by $\eta^2$. The local kinetic coefficient is fixed and the potential bounded, giving a uniform negative projector diagonal bound on the rescaled annulus. Returning to original units gives $P(x,x)\lesssim R^{-3}$. For $|y-x|<cR$ apply Cauchy–Schwarz to the two diagonals, elsewhere bound exchange by $P(x,x)/(cR)$. Thus on the annulus $\int (X_P+L_P)\le C/R$. Combining both classes, the upper limit of the scaled error over $R>A$ divided by $\log(1/h)$ is $O(A^{-3})$.

**Innermost region.** For $|x|\lesssim B h^2$ with $B$ fixed put $x=h^2z$. The scaled potential lies between $-1/|z|$ and zero, with semiclassical parameter one. Use the relative Coulomb bound on the entire negative subspace. The pure Coulomb ground state gives a uniform operator lower bound $-1/2$, so any normalized negative spectral vector $u$ satisfies $\|A u\|_2\le1/2$. Three-dimensional Hardy $\|u/|z|\|\le2\|\nabla u\|$ and interpolation imply $\|u\|_{H^2}\le C$, hence $|u(z)|\le C$ uniformly. Splitting the endpoint integration at unit distance bounds the integral of $X+L$ on the rescaled ball. The innermost contribution is therefore $O_B(h^{-2})$, also in the pure Coulomb case.

## 7. Summing the annuli

Take smooth nonincreasing $\varphi(r)$ equal to one on $[0,1]$ and zero on $[2,\infty)$. Fix $0<a_1<1/2$ and write $\varphi_{a_1}(x)=\varphi(|x|/a_1)$ and $L_h=\log(1/h)$. Denote by $P_V,P_C$ the negative projectors at the original parameter $h$ for the fixed screened and pure Coulomb potentials, respectively. We prove
$$
\begin{aligned}
&\lim_{h\downarrow0}\frac{h^2}{L_h}
\int\varphi_{a_1}\{(X_{P_V}-L_{P_V})-(X_{P_C}-L_{P_C})\}\,dx\\
&\qquad=\frac{1}{36\pi^3}\int_{|x|>0}\varphi_{a_1}(x)\Delta V(x)\,dx .
\end{aligned}
\tag{12}
$$
Use the ordinary Laplacian in punctured space on the right.

Put $R_j=a_1 2^{-j}$, $\lambda_j=h/\sqrt{R_j}$ and $w(z)=\varphi(|z|)-\varphi(2|z|)$. Then $\varphi_{a_1}$ on $|x|>0$ is the sum of $w(x/R_j)$. The contribution of annulus $j$ to the left side before division by $L_h$ is $\lambda_j^2(D_{R_j}-D_0)(w;\lambda_j)$. By scaling and (2),
$$
\int w\,\Delta V_{R_j}=\int w(x/R_j)\Delta V(x)\,dx=O(R_j^{3/2}).
$$
For sufficiently small $\eta>0$ separate three groups.

- Apply B1 to the finitely many fixed annuli with $R_j>\eta$. The pure Coulomb potential satisfies the no-return condition of §5.1. After division by $L_h$ each annulus thus tends to its corresponding right-hand integral.
- For $R_j\le\eta,\ \lambda_j\le\eta$ apply (1). The explicit logarithmic terms summed and divided by $L_h$ are bounded by $C\eta^{3/2}$. The errors carrying $R_j^\gamma$ likewise sum after normalization to at most $C\eta^\gamma$, both by geometric series. The joint $o(1)$ term on each annulus is at most $\omega(\eta)$ with $\omega(\eta)\to0$. There are $O(1+L_h)$ annuli, giving a normalized upper limit at most $C\omega(\eta)$.
- For $\lambda_j>\eta$ the remaining weights telescope inside $|x|\le 2h^2/\eta^2$. By §6 their contribution is $O_\eta(1/L_h)$.

The right-hand tail for $R_j\le\eta$ converges absolutely and is $O(\eta^{3/2})$. Let $h\downarrow0$, then $\eta\downarrow0$ to get (12).

**Pure Coulomb annuli.** By B3, Eq. (K1), $\lambda^2D_0(w;\lambda)$ tends to $7\ln 2/(24\pi^2)$ since $\int w(z)|z|^{-3}dz=4\pi\ln 2$. The number of annuli with $\lambda_j\le\eta$ equals $2L_h/\ln 2+O_{a_1,\eta}(1)$. Choose $\eta$ sufficiently small to make each annular error arbitrarily small. The innermost ball estimate controls the rest. Thus
$$
\lim_{h\downarrow0}\frac{h^2}{L_h}
\int\varphi_{a_1}(X_{P_C}-L_{P_C})dx
=\frac{7}{12\pi^2}.
$$

**Combination.** For fixed $A>2a_1$ apply B1 with weight $\varphi_A-\varphi_{a_1}$. The outer part $1-\varphi_A$ vanishes as $A\to\infty$ by §6. Adding (12) combines all screening integrals into $\int\Delta V=-4\pi$ on punctured space. Indeed the divergence theorem gives vanishing outer flux and inner flux tending to $-4\pi$. Therefore
$$
\boxed{\displaystyle
\lim_{h\downarrow0}\frac{h^2}{\log(1/h)}
\int_{\mathbb R^3}(X_{P_V}-L_{P_V})\,dx
=\frac{7}{12\pi^2}-\frac{1}{9\pi^2}
=\frac{17}{36\pi^2}.}
$$
With $h=Z^{-1/3}$ the exchange energy scaling factor between physical and TF coordinates is $Z^{1/3}$. Thus for this model the excess of positive exchange magnitude over LDA has coefficient $17/(108\pi^2)$ at order $Z\log Z$. We considered only the projector doubly occupying all negative energies below zero. Its particle number may differ from $Z$. E treats the count discrepancy separately in the total energy upper bound, while (T) compares differences with each side's own same-density subtraction.
