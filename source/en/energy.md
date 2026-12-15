# E. Global spectral excess of a neutral atom

In Hartree units let $E_Z$ be the physical ground-state energy for $N=Z$, let $G$ be the one-body matrix of any ground state or ground-state ensemble and let $n=\rho_G$ include both spins. Denote the neutral Thomas–Fermi density by $\tau$ and put
$$
\Phi=Z/|x|-\tau*|\cdot|^{-1},\quad H=-\Delta/2-\Phi,\quad
Q=\mathbf1_{H<0},\quad q=\rho_Q.
$$
Here $Q$ also includes both spins. We use $\tau=(2\Phi)^{3/2}/(3\pi^2)$ and $\int\tau=Z$. The conventions for $U,X$ are as above. For a positive contraction $P$ set
$$
S_P=Q(1-P)Q+(1-Q)P(1-Q)=(P-Q)^2+P(1-P),
\qquad
\epsilon(P)=\operatorname{Tr}H(P-Q)=\operatorname{Tr}|H|S_P.
$$
The last identity follows by simultaneous spectral decomposition of $Q$ and $H$. If $\gamma$ is any one-body kinetic-energy minimizer of density $n$, then
$$
0\le\epsilon(\gamma)\le\epsilon(G),\qquad
\boxed{\epsilon(G)+U[n-\tau]\le 2U[q-\tau]+C Z^{29/18}
\le C Z^{5/3-\sigma},\quad \sigma>0.}\tag{E}
$$
The constants below are independent of the ground-state ensemble.

## Scales and tail of the neutral TF potential

Use the [positive radial solution of the neutral TF equation](https://doi.org/10.1016/0001-8708(77)90108-6). For physical radius $r_{\rm ph}$ and $r=Z^{1/3}r_{\rm ph}$ we have $-\Phi(r_{\rm ph})=Z^{4/3}V(r)$. Write $V(r)=-\chi(r/a)/r$, where $a=\tfrac12(3\pi/4)^{2/3}$, $\chi(0)=1$, $\chi(\infty)=0$ and $\chi''(x)=\chi(x)^{3/2}/\sqrt{x}$. Put $x=e^t$ and
$$
 p=-x\chi'(x)/\chi(x),\qquad v=x^{3/2}\sqrt{\chi(x)} .
$$
Then $\dot p=p+p^2-v$ and $\dot v=(3-p)v/2$. Since $\chi$ is positive, decreasing and strictly convex, $p>0$ and $p(-\infty)=0$. If $p$ first reached 3, we would have $\dot p>0$, since equality would put the solution at the equilibrium $(3,12)$. Thereafter $v$ would be nonincreasing and $\dot p$ increasing. Eventually $p$ would satisfy $\dot p\ge p^2/2$ and blow up in finite time, a contradiction. Thus $p<3$. If at some time $\dot p\le0$, then as long as $\dot p\le0$ we would have $\ddot p=(1+2p)\dot p-\dot v<0$, contradicting $p>0$. Hence $\dot p>0$ and $v<p+p^2<12$. Both variables increase and are bounded, so their limit must be $(3,12)$. In particular, $\chi(x)\sim144x^{-3}$.

Thus $\Phi\asymp\min(Z/r_{\rm ph},r_{\rm ph}^{-4})$ and $4\pi r_{\rm ph}^2\tau/\Phi=v\to12$ as $r\to\infty$. The autonomous equations give bounded derivatives of $p,v$ of every order in $t$, so each radial derivative costs only a factor $C/r_{\rm ph}$ in the potential bound. At the origin $\chi''=O(x^{-1/2})$ gives $\chi(x)=1+O(x)$. We return to physical radii unless otherwise indicated.

## A local lemma independent of the total negative rank

Suppose the negative spectrum of $A=-\Delta/2+V$ consists of eigenstates. If on $B(x,2/k)$ we have $V\ge-Ck^2$, then the density of the negative spectral projector at $x$ is at most $C'k^3$. First take any finite orthonormal family of negative-energy eigenstates with projector $P$ and density $p$. Center balls at $x$ and denote the mass within radius $(2-2^{-j})/k$ by $N_j$. Choose $f=1$ on this ball, supported in the next ball, with $|\nabla f|\le C2^jk$. By the kinetic Lieb–Thirring inequality, Hölder and the eigenvalue equation,
$$
 c k^2 N_j^{5/3}\le\operatorname{Tr}(-\Delta/2)fPf
 \le\int (Ck^2 f^2+|\nabla f|^2/2)p\le C4^j k^2N_{j+1}.
$$
Iterate $N_j\le(C4^jN_{j+1})^{3/5}$. Since $N_j\le\operatorname{rank}P$ and $\sum j(3/5)^j<\infty$, we get $N_0\le C$ independently of the number of orbitals. Also $\Delta p\ge-Ck^2p$. In the extra coordinate $y$ the function $e^{\sqrt Cky}p$ is subharmonic. The four-dimensional mean-value inequality gives $p(x)\le Ck^3 N_0$. Finally take the monotone limit.

**Deep negative spectrum.** For $A_h=-h^2\Delta/2+V$ assume that $V$ and its derivatives of all orders are uniformly bounded on a slightly larger fixed annulus. Fix $K>2\sup|V|+1$. On the inner annulus the projector onto $A_h<-K$ and its local kernel derivatives of any fixed order are $O_N(h^N)$. Indeed, applying the preceding result to $A_h/h^2$ gives local negative spectral mass $O(h^{-3})$. For an eigenvalue $-E$ with $E\ge K$ we have
$$
 \tfrac{h^2}{2}\|\nabla(fu)\|^2+\int (V+E)|fu|^2
 =\tfrac{h^2}{2}\int|\nabla f|^2|u|^2 .
$$
Using $m$ nested cutoffs bounds the total mass on the inner annulus of orbitals with $E\in[D,2D]$ by $C_m h^{-3}(h^2/D)^m$. Interior estimates on balls of radius $h/\sqrt D$ cost at most an additional factor $C_j(\sqrt D/h)^{3+2j}$ for the squared pointwise value of each derivative of order $j$. Choose $m$ first, then sum dyadically in $D$ and apply Cauchy–Schwarz to obtain the kernel estimate. This proof also controls the Hilbert–Schmidt norm with one endpoint localized and applies to the infinite-rank pure Coulomb projector.

**Nuclear scale.** For the band $H\le Z^2$ scale length by $Z^{-1}$ and energy by $Z^2$. Since $H\ge-Z^2/2$, the scaled operator has norm at most one on this band. The potential is bounded in absolute value by $1/|x|$. Hardy's inequality and interpolation give a uniform $H^2$ bound on normalized band vectors. Sobolev embedding bounds the physical spectral density by $CZ^3$. For $u\ge Z^2$, scaling by $u^{-1/2}$ similarly gives $Cu^{3/2}$. The short-time local Weyl bounds in B1 §§2 and 4 use only this localization and are independent of the energy comparison below.

## 1. An upper bound by comparison

We use two known results collected in [Bach (1993), p. 297, Eq. (11) and the negative-rank estimate after Eq. (12)](https://scispace.com/pdf/accuracy-of-mean-field-approximations-for-atoms-and-1fmarh39dr.pdf#page=3),
$$
U[q-\tau]\le C Z^{5/3-\delta_0},\quad \delta_0>0,\qquad
\operatorname{Tr}Q\le Z+C Z^{2/3}.
$$
Rescaling coordinates to our kinetic-energy convention changes only constants. The Hartree–Fock energy of a trial matrix $P$ is
$$
\operatorname{Tr}HP-U[\tau]+U[\rho_P-\tau]-X[P].
$$
If $\operatorname{Tr}Q\le Z$, use $Q$ and place the missing electrons at infinity. For excess rank take $a=c Z^{-2/9}$ with $c>0$ fixed and sufficiently small. The Sommerfeld tail and local Weyl bound give, in $a<r<2a$, a mass of $Q$ equal to a positive constant times $a^{-3}(1+o(1))$, exceeding the rank discrepancy. Choose a smooth radial angle supported in $a/2<r<3a$, equal to $\pi/2$ on the middle annulus. Increase its amplitude continuously from zero, writing $\chi,\eta$ for its cosine and sine. By continuity we can give $Q'=\chi Q\chi$ trace exactly $Z$ with $|\nabla\chi|+|\nabla\eta|\le C/a$. A finite-rank positive contraction of integer trace allows pairwise rounding of fractional occupations. At fixed pair sum the energy is concave in the amount transferred, since the direct integral minus exchange is nonnegative. An endpoint always exists at which the energy does not increase.

By IMS localization and the bound $H\ge-Ca^{-4}$ on functions supported in this annulus,
$$
\operatorname{Tr}H(Q'-Q)
=-\operatorname{Tr}(H\eta Q\eta)+\tfrac12\int q(|\nabla\chi|^2+|\nabla\eta|^2)
\le Ca^{-7}.
$$
The removed radial density $b=\eta^2q$ has mass at most $Ca^{-3}$. Newton's theorem gives $U[b]\le Ca^{-7}$, hence $U[\rho_{Q'}-\tau]\le2U[q-\tau]+Ca^{-7}$. Using $1-\chi(x)^2\chi(y)^2\le\eta(x)^2+\eta(y)^2$, Cauchy–Schwarz and the translated Hardy inequality at the second endpoint gives
$$
0\le X[Q]-X[Q']\le C\big(\textstyle\int b\big)^{1/2}
 (\operatorname{Tr}(-\Delta)Q)^{1/2}\le CZ^{3/2}.
$$
Here we used $Q^2=Q$. From $\operatorname{Tr}HQ\le0$, Lieb–Thirring and $\int\Phi^{5/2}\le CZ^{7/3}$ we get $\operatorname{Tr}(-\Delta)Q\le CZ^{7/3}$. Since $a^{-7}=O(Z^{14/9})$, both cases give
$$
 E_Z\le\operatorname{Tr}HQ-U[\tau]-X[Q]+2U[q-\tau]+CZ^{14/9}.\tag{E1}
$$

## 2. From spectral excess to a trace bound on the deviation

The Coulomb virial theorem and the rough atomic lower bound $E_Z\ge-CZ^{7/3}$ give
$\operatorname{Tr}(-\Delta)G\le CZ^{7/3}$. The rough bound also follows by dropping electron repulsion and filling hydrogenic orbitals. Lieb–Thirring and interpolation yield
$\int n^{5/3}\le CZ^{7/3}$ and $\int n^{4/3}\le CZ^{5/3}$. The Lieb–Oxford lower bound then gives
$$
E_Z\ge\operatorname{Tr}HQ-U[\tau]+\epsilon(G)+U[n-\tau]-CZ^{5/3}.
$$
Comparing with (E1) yields $\epsilon(G)\le CZ^{5/3}$.

Take $S=S_G$ and $t=Z$. Spectral decomposition gives
$$
\operatorname{Tr}S=Z-\operatorname{Tr}Q+2\operatorname{Tr}Q(1-G)
\le Z-\operatorname{Tr}Q+2\epsilon(G)/t+2\operatorname{Tr}\mathbf1_{[-t,0)}(H).
$$
To estimate the right side, in both rank cases take $a=c Z^{-2/9}$, set $h=Z^{-1/3}$ and $r=|x|$, and for $Z^{-1}\le r\le a$ put
$$
k=(Z/r)^{1/2}\quad (r\le h),\qquad k=r^{-2}\quad(r>h).
$$
The standard short-time local Weyl bound on the diagonal gives
$$
|q-\tau|\le C k^2/r,\qquad
\rho_{\mathbf1_{[-t,0)}(H)}\le C(kt+k^2/r).
$$
For $t\gtrsim k^2$ the second estimate follows from $q\le C k^3$. For narrower windows use the phase volume and the Weyl remainders at both endpoints. In $r<Z^{-1}$ the nuclear-scale diagonal bound $q\le CZ^3$ and $\tau\le C(Z/r)^{3/2}$ give bounded mass. Since
$$
\int_{Z^{-1}<r<a} k^2/r\,dx\le C(Zh+h^{-2})\le CZ^{2/3},\qquad
\int_{r>a}\tau\le Ca^{-3}\le CZ^{2/3},
$$
we have $\int_{r<a}q=Z+O(Z^{2/3})$. Together with the rank bound above, this gives $|Z-\operatorname{Tr}Q|+\int_{r>a}q\le CZ^{2/3}$. The remaining window term is
$$
t\int_{Z^{-1}<r<a} k\,dx\le CZ\left(Z^{1/2}h^{5/2}+a\right)\le CZ^{7/9}.
$$
Consequently,
$$
\operatorname{Tr}S\le CZ^{7/9}.\tag{E2}
$$

## 3. Exchange and correlation errors

Let $R=G-Q$. By $R^2\le S$, the kinetic-energy bounds for both matrices and $0\le G\le1$,
$$
\operatorname{Tr}R^2\le CZ^{7/9},\qquad
\|\nabla R\|_{\rm HS}^2\le C\operatorname{Tr}(-\Delta)(G+Q)\le CZ^{7/3}.
$$
Translated Hardy and Cauchy–Schwarz give
$$
X[R]\le C\|R\|_{\rm HS}\|\nabla R\|_{\rm HS}\le CZ^{14/9}.
$$
Similarly $X[Q]\le CZ^{5/3}$, hence
$$
|X[G]-X[Q]|\le 2\sqrt{X[Q]X[R]}+X[R]\le CZ^{29/18}.\tag{E3}
$$

For the physical state we need only the representable case of [Bach, Knörr and Menge, Theorem 4.1](https://arxiv.org/pdf/1203.3086). We give a direct proof. Write $d=\rho_{G(1-G)}$ and $D=\|d\|_1\le\operatorname{Tr}S$, and let $\mathcal M$ denote the centered Hardy–Littlewood maximal operator.

**Number fluctuations in a ball.** For a ball $B$ set $F=\mathbf1_B$, $m=\int_B n$ and $b=\int_B d$. Write $N_B=\mathrm d\Gamma(F)$, where $\mathrm d\Gamma(T)=\sum_{i=1}^Z T_i$. Let $V=\operatorname{Var}N_B$ and $V_0=\operatorname{Tr}GF(1-G)F$. Since $F^2=F$, the deficit in the ordered pair count relative to the direct term less exchange is
$$
 m^2-\operatorname{Tr}GFGF-\langle N_B(N_B-1)\rangle=V_0-V.
$$
Put $\Pi=\mathbf1_{G>1/2}$, $J=1-\Pi$ and $A=\mathrm d\Gamma(JF\Pi)$. The commutation relations for one-body observables give, in an eigenbasis of $G$,
$$
 \omega=\langle[N_B,A]\rangle=\langle[A^*,A]\rangle
 =\sum_{i\in\Pi,\,j\in J}(g_i-g_j)|F_{ij}|^2\ge0,
$$
where $g_i$ are the occupations. Expand $V_0=\sum g_i(1-g_j)|F_{ij}|^2$. The two terms with both indices in $\Pi$ or both in $J$ sum to at most $\operatorname{Tr}F[\Pi(1-G)+JG]\le2b$. For the two cross terms, subtracting $\omega$ leaves coefficient $2g_j(1-g_i)\le2g_j$ and a sum at most $4b$. Thus $0\le V_0-\omega\le6b$ and $\omega\le V_0\le m$.

Represent the physical state by $\Psi$, purifying mixed states in an auxiliary space. For an orthonormal basis of $\operatorname{Ran}F$ denoted by $(e_k)$ we have
$$
 A^*=\sum_k a^*(\Pi e_k)a(J e_k).
$$
The fermionic creation operator norm bound and Cauchy–Schwarz give
$$
 \delta^2:=\|A^*\Psi\|^2
 \le\sum_k\|\Pi e_k\|^2\sum_l\|a(J e_l)\Psi\|^2
 =(\operatorname{Tr}F\Pi)(\operatorname{Tr}FJG)\le4mb .
$$
Here $\Pi\le2G$ and $JG\le2G(1-G)$. The same estimate ensures convergence of the series on $\Psi$. Since $\|A\Psi\|^2=\omega+\delta^2$, replacing $N_B$ by $N_B-m$ in the first commutator gives
$$
 \omega\le\sqrt V(\sqrt{\omega+\delta^2}+\delta),
 \qquad V\ge(\sqrt{\omega+\delta^2}-\delta)^2
 \ge\omega-2\delta\sqrt\omega .
$$
Thus $V_0-V\le6b+4m\sqrt b$. Also $V\ge0$ and $N_B(N_B-1)\ge0$ bound the deficit by $m$ and $m^2$, respectively. Using $\min(b,m^2)\le m\sqrt b$ yields
$$
 V_0-V\le C\left(\int_B n\right)\min\left(1,\sqrt{\int_B d}\right).
$$
Represent the Coulomb kernel by integrating the indicator that both points lie in a common ball of radius $s$ over its center and scale, with scale weight proportional to $s^{-5}ds$. For $x\in B$ we have $\int_Bd\le Cs^3\mathcal Md(x)$ and the volume of admissible centers is $O(s^3)$. Using
$\int_0^\infty s^{-2}\min(1,s^{3/2}u^{1/2})\,ds=Cu^{1/3}$ gives the lower bound on electron repulsion
$$
\langle W\rangle\ge U[n]-X[G]-C\int n(\mathcal Md)^{1/3}.
$$
By the weak $(1,1)$ maximal inequality, Hölder and the preceding $L^{5/3}$ bound,
$$
 \int_{\mathcal Md>s}n\le\min\{Z,CZ^{7/5}(D/s)^{2/5}\}.
$$
Layer-cake integration, split at $s=ZD$, gives
$$
 \int n(\mathcal Md)^{1/3}\le CZ^{4/3}D^{1/3}\le CZ^{43/27}.
$$
For $D=0$ this term vanishes directly. Since $43/27<29/18$, combining with (E3) yields
$$
 E_Z\ge\operatorname{Tr}HQ-U[\tau]-X[Q]+\epsilon(G)+U[n-\tau]-CZ^{29/18}.
$$
Comparison with (E1) proves (E) with $\sigma=\min(\delta_0,1/18)$. The potential trace is unchanged for a kinetic-energy minimizer of the same density, so the spectral excess cannot increase. Throughout the argument for $E_Z$ we keep $N=Z$ fixed and never compare energies across particle-number sectors.

## 4. Electron count and kinetic energy in balls

Take $Z^{-1}\le b\le c Z^{-1/3}$ and write $M_b=(Zb)^{3/2}$ and $E_b=(Z/b)M_b$. The following argument also applies to the original ground-state one-body matrix, using only $\epsilon\le CZ^{5/3}$.

**Local energy.** Partition the kinetic energy with smooth real cutoffs $\chi^2+\chi_o^2=1$. The outer block satisfies
$$
\operatorname{Tr} H\chi_o\gamma\chi_o\ge
\operatorname{Tr}(HQ\chi_o^2),
$$
because $H\ge HQ$, $HQ\le0$ and $\chi_o\gamma\chi_o\le\chi_o^2$. The same holds for the inner block. Thus
$$
0\le \mathcal D_\chi(\gamma):=\operatorname{Tr}H\chi\gamma\chi-\operatorname{Tr}(HQ\chi^2)
\le\epsilon+\tfrac12\int n(|\nabla\chi|^2+|\nabla\chi_o|^2).
\tag{E4}
$$
This also holds for $Q$ on setting $\epsilon$ to zero and replacing $n$ by $q$.

First take a ball cutoff equal to one on $|x|\le b$ and zero on $|x|\ge 2b$, with both gradients $O(b^{-1})$. Write $N_b=\int_{|x|<b}n$. Apply the Lieb–Thirring bound on the sum of negative eigenvalues to $-\Delta/4-(\Phi+Z/b)\mathbf1_{|x|\le2b}$. Since $\Phi\le Z/r$, the cost is at most $C E_b$. Retaining half the kinetic energy and using (E4) and $HQ\le0$ gives
$$
\tfrac14\operatorname{Tr}\big[(-\Delta)\chi\gamma\chi\big]+(Z/b)N_b
\le C E_b+\epsilon+C b^{-2}N_{2b}.
$$
This step holds for all $b\ge Z^{-1}$. After division by $E_b$ the coefficient of $N_{2b}/M_{2b}$ is $C/(Zb)$. After $j$ iterations the tail coefficient is at most $C^j(Zb)^{-j}2^{-j(j-1)/2}$. Using $N_{2^jb}\le Z$ and $\epsilon/E_b\le C Z^{-1/3}$ yields $N_b\le C M_b$ and a kinetic energy in the ball of at most $C E_b$. The argument for $Q$ is identical and requires only finite negative rank.
