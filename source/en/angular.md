# J. A common radial potential and zero-mode exchange

## 1. A local Bessel bound

On a slightly enlarged fixed annulus let $h=1/L$ and $L=bk\gg1$. Rescale each occupied zero mode unitarily at radius $b$ to $u_j$, taking one real normalized solution per angular momentum. In the range of P the common potential $\mathcal V$ satisfies (P9). For sufficiently large $Z$ and inner endpoint constant, kinetic energy absorbs the semiclassical first-order norm term on the right. No positive lower bound on occupations is needed.

For any fixed real cutoff $\psi$ test the zero-mode equation with $\psi^2u_j$ and drop the nonnegative centrifugal term to get $\|\psi u_j'\|_2\le C L$ independently of $j$. Thus for any $J\ge1$ and finite coefficient sequence,
$$
 \left\|\sum_{j\ge J}a_j\psi u_j\right\|_2^2
 \le C(1+L/J)\sum_{j\ge J}|a_j|^2 .
 \tag{J1}
$$
Indeed put $w=r\psi$. For $j\ne l$ cross-test and subtract the two equations. The common potential cancels exactly, giving
$$
 (j-l)(j+l+1)\int \psi^2u_ju_l\,dr
 =2\int ww'(u_j u_l'-u_j'u_l)\,dr .
$$
The matrix $1/(j-l)$ with zero diagonal has norm at most $\pi$ on vector-valued $\ell^2$ since its Fourier multiplier is a sawtooth bounded in absolute value by $\pi$. Write $1/(j+l+1)=\int_0^1 t^{j+l}dt$. For the first term on the right apply this norm bound to the vectors $t^ja_jw'u_j$ and $t^la_lwu_l'$, then integrate in $t$ to obtain
$$
 C L\sum_j |a_j|^2\int_0^1t^{2J}dt\le C(L/J)\sum_j|a_j|^2 .
$$
The second term is identical and the original Gram diagonal is bounded. This proves (J1).

## 2. Multipole estimates for zero-mode exchange

On the same annulus let $A$ sum the full-shell projectors of any selection of occupied zero modes with $j\ge0$. Let $0\le\chi\le1$ be a fixed radial cutoff and set $p_b=L^{-2}\operatorname{Tr}\chi^2 A$. Then
$$
 p_b\le C,\qquad
 X[\chi A\chi]\le C\frac{L^2}{b}(1+\ln L)
 \left[\min(1,\sqrt{p_b})+L^{-2}\right].
 \tag{J2}
$$

First take $1\le J$. For selected shells with $J\le j<2J$ denote their projector sum by $A_J$ and set $N_J=\operatorname{Tr}\chi^2 A_J$. Let $P_j$ be the Legendre polynomial normalized by $P_j(1)=1$. Write $P_jP_l=\sum_{p=0}^{j+l} c_{jlp}P_p$, where $c_{jlp}\ge0$. Indeed each $P_j$ gives a positive definite spherical kernel by the addition theorem. Their product remains positive definite, hence has nonnegative eigenvalues on each spherical harmonic degree. For a dyadic block $P\le p+1<2P$,
$$
 \sum_{p\ {\rm in\ block}}c_{jlp}\le C P/J .
 \tag{J3}
$$
To prove this take $q=e^{-1/P}$. Throughout the block $q^p\ge e^{-2}$. The Legendre generating function and orthogonality give
$$
 \sum_p q^p c_{jlp}
 =\tfrac12\int_0^\pi
 P_j(\cos\beta)P_l(\cos\beta)
 \frac{(1-q^2)\sin\beta}{(1-2q\cos\beta+q^2)^{3/2}}\,d\beta .
$$
By Bernstein's bound $|P_j(\cos\beta)|\le C[(j+1)\sin\beta]^{-1/2}$ the numerator satisfies $|P_jP_l|\sin\beta\le C/J$. The remaining factors integrate to at most
$C P^{-1}\int_0^\pi(P^{-2}+\beta^2)^{-3/2}d\beta\le CP$. This proves (J3).

Let $v_j(r)=r^{-1/4}\chi(r)u_j(r)$. For $a>0$ define
$$
 I_a(j,l)=\int_{\mathbb R}
 |\langle v_l,r^{i\xi}v_j\rangle|^2
 \frac{a\,d\xi}{\pi(a^2+\xi^2)} .
$$
This integral is nonnegative. Use the Fourier representation of $e^{-a|t|}$ and the identity
$$
 \frac{r_<^p}{r_>^{p+1}}
 =(rr')^{-1/2}\exp[-(p+1/2)|\ln r-\ln r'|],
$$
to obtain by spherical harmonic addition and Coulomb expansion
$$
 X[\chi A_J\chi]
 =\frac1{4b}\sum_{j,l}d_jd_l
 \sum_{p=0}^{j+l}\frac{c_{jlp}}{2p+1} I_{p+1/2}(j,l).
 \tag{J4}
$$
Both ends are restricted to this group. For $P\le p+1<2P$ the Fourier weights for $a=p+1/2$ and $a=P$ are pointwise comparable, so $I_{p+1/2}\le C I_P$. Apply the dual of (J1) for each $\xi$ with test $r^{i\xi}v_j$ and integrate against the unit-mass weight to get
$$
 \sum_l I_P(j,l)\le C(1+L/J)\|v_j\|^2.
$$
Substituting (J3) into (J4) bounds the coefficient $d_jd_l\sum c_{jlp}/(2p+1)$ by $CJ$ per dyadic block, with $O(1+\ln J)$ blocks. Hence
$$
 X[\chi A_J\chi]\le C b^{-1}(1+\ln J)(1+L/J)N_J .
 \tag{J5}
$$

For $J\le C_1L$ use $N_J\le C\min(J^2,L^2p_b)$. Apply the triangle inequality to the square root of exchange. Set $s=\min(p_b,1)$ and split the dyadic sum at $J=L\sqrt s$ to get
$$
 \sum_{J\le C_1L}\sqrt{(1+L/J)N_J}
 \le C\sum_{J\le C_1L}\min\big(\sqrt{LJ},L\sqrt{Ls/J}\big)
 \le CL s^{1/4}.
$$
For $s=0$ the result is immediate.

Take $C_1$ sufficiently large. For $j>C_1L$ the centrifugal potential dominates the common potential on a slightly larger annulus. Testing with $\psi^2u_j$ and absorbing the error in (P9) gives $j^2\|\psi u_j\|^2\le C\|\psi'u_j\|^2$. Two nested cutoffs give $\|\chi u_j\|\le Cj^{-2}$, hence $N_J\le CJ^{-2}$. By (J5) the sum of the square roots of exchange over these groups is at most $C b^{-1/2}\sqrt{1+\ln L}/L$. Finally $j=0$ has at most one radial solution. Angular integration gives $X[\chi A_0\chi]\le C/b$ directly and local mass is at most two. Together these prove (J2).

**A rough bound for outer annuli.** For any $J\le j<2J$ retain (J3) and (J4), using only $I_P(j,l)\le\|v_j\|^2\|v_l\|^2$ in place of (J1). This gives
$$
 X[\chi A_J\chi]\le C\frac{1+\ln J}{b J}N_J^2.\tag{J6}
$$
This uses only spherical harmonic structure and normalization, so it holds on more distant annuli as well.
