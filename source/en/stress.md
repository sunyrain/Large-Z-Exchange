# P. Recovering the common potential from radial orbitals

We use the local spectral estimates in W, the short-time kernel expansion in B1 and the orbital equations and filling inequality in R. Let $B=Z^{1/3}b$ and $h=(bk)^{-1}$, with $k$ as in W. Take
$$
 1/12<\eta<2/21,\qquad B\le Z^\eta,\qquad h\ll1.
$$
The lower bound $1/12$ makes the potential unit on the outermost annulus $o(Z)$. The upper bound $2/21$ ensures a positive local density lower bound. In length units $b$ put $r=|x|/b$ and define
$$
 H_b=-h^2\Delta/2+V,\qquad V=-\Phi(br)/k^2,\qquad
 \mathcal V=v_Z(br)/k^2 .
$$
All one-body matrices are unitarily rescaled. Take $I=[1/2,2]$. Estimates also hold on any fixed slightly larger annulus. For a radial matrix $G_l=\sum_i\theta_{li}|u_{li}\rangle\langle u_{li}|$ write
$$
\begin{aligned}
 \nu(G)&=h^3\sum_{li} d_l\theta_{li}|u_{li}|^2,\\
 t(G)&=h^3\sum_{li} d_l\theta_{li}|hu_{li}'|^2,\qquad
 s(G)=h^3\sum_{li} d_l\theta_{li}h^2 L_l |u_{li}|^2/r^2.
\end{aligned}
$$
Here $d_l=2(2l+1)$ and $L_l=l(l+1)$. Extend all three diagonal quantities linearly. Put $m=\nu(\gamma)$ and $q=\nu(Q)$.

**Result.** Choose $e_b^2\ge z_b$ to control the error parameter of W, evaluating $m_b$ on a slightly larger annulus covering all required cutoffs. Then
$$
 \|m-q\|_2+h\|(m-q)'\|_2\le Ch e_b,\qquad
 \|m-q\|_\infty\le C\sqrt h\, e_b .
 \tag{P1}
$$
Set $\omega=\sqrt{m/q}$. There exist a real constant $c_b$ and functions $B_0,B_1$ such that
$$
\begin{aligned}
 \mathcal V-V&=\frac{h^2}{2}\frac{\omega''}{\omega}+c_b+B_0+B_1,\\
 \omega&\asymp1,\qquad \|(\ln\omega)'\|_2\le C e_b,\\
 \|B_0\|_\infty&\le Ch(e_b+e_b^2),\qquad \|B_1\|_2\le Ch e_b.
\end{aligned}
\tag{P2}
$$
In M a common multiplicative transformation of the orbitals cancels the second derivative exactly. Section 3 controls $c_b$.

For $B\ll1$ choose $M=B^{-3/8}$. By (V), $m_b\lesssim B^{1/16}$, and $\eta_b=\epsilon_b/(b k^3)\lesssim Z^{-\sigma}\sqrt B$, so $e_b\lesssim B^{1/32}$. On fixed compact TF annuli first fix $M$, finally let $M\to\infty$, and take $e_b=o(1)$. For $B\ge1$, (W1) with $M=1$ gives
$$
 e_b^2\lesssim 1+\min(Z^{-\sigma}B^5,B^{5/2})(1+\ln Z)
 \lesssim B^{5/2}(1+\ln B).
$$
The last step splits at $B=Z^{\sigma/10}$. To accommodate all bounds take $e_b^2=Z^{-1}+2\inf_{M\ge1}z_b$ on each annulus, choosing $M$ so that $z_b\le e_b^2$. Uniformity on compact TF annuli also follows by a finite covering, since the projection mass on a larger annulus controls smaller nearby annuli and fixed window enlargements are harmless. Throughout, $h(1+e_b)^2$ is sufficiently small, using $Z^{-1/3} B^{7/2}(1+\ln B)=o(1)$ outside.

## 1. Spectral blocks and local kinetic energy

All spatial cutoffs here are radial. Both the spectral blocks and the cutoffs preserve angular momentum.

Write $P_u=\mathbf1_{|H_b|\le u}$ and $P=\mathbf1_{H_b\le1}$. By (W2) and local elliptic estimates,
$$
 \nu(G)+t(G)+s(G)\le
 \begin{cases} C(u+h),&G=P_u,\quad 0<u\le1,\\ C,&G=P.\end{cases}
\tag{P3}
$$
On bounded bands apply interior estimates to each projector column on balls of radius $h$ and sum. Since $H_b^j G H_b^j\le C_jG$, the squared densities of semiclassical derivatives of bounded order have the same bounds. The local lemma in E controls derivatives in the deep negative spectrum. Also,
$$
 q=4\pi r^2(-2V)^{3/2}/(3\pi^2)+O(h),\qquad
 c\le q\le C,\quad \|q'\|_\infty+h\|q''\|_\infty\le C .
\tag{P4}
$$
Here we apply the local Weyl expansion to the short-time smooth step kernel. The difference between sharp and smooth steps decays rapidly across successive windows of width $h$. Apply the derivative estimates of (P3), losing at most $h^{-1}$ per ordinary derivative.

Use $U=\chi(\gamma-Q)\chi$ and $S_b$ from (W0) with $\chi=1$ on the required annulus. The local kernel is unchanged, $U^2\le 2S_b$ and $h^3\operatorname{Tr}|H_b|S_b=h^2\eta_b$. We have
$$
 \|\nu(PUP)\|_2+h\|\nu(PUP)'\|_2+
 \|t(PUP)\|_2+\|s(PUP)\|_2\le Ch e_b .
\tag{P5}
$$
Decompose $PUP$ into triangles as in (W6). Each diagonal quantity needs at most one semiclassical derivative per endpoint. For $EUF$, rowwise Cauchy–Schwarz bounds the squared diagonal quantity by the product of the corresponding square densities for $F$ and $2ES_b E$, using $EUFUE\le2ES_b E$. This applies directly to the radial multiplier $h\sqrt{L_l}/r$ as well.

For any spectral band $E\subset\{|H_b|\ge u\}$ put $z_E=h^3\operatorname{Tr}|H_b|ES_bE$. Then
$$
 \int_I[\nu(ES_bE)+t(ES_bE)+s(ES_bE)]\le C(1+u^{-1})z_E .
\tag{P6}
$$
Indeed, for smooth local cutoff $\xi$ interior elliptic estimates give $\|\xi f\|_{H^2_h}\le C\|(1+|H_b|)f\|_2$, with differentiation in units of $h\nabla$. Interpolating with the $L^2$ bound gives $\|\xi f\|_{H^1_h}\le C\|(1+|H_b|)^{1/2}f\|_2$. Alternatively apply the three-lines theorem to $(1-h^2\Delta)^z\xi(1+|H_b|)^{-z}$. Sum over columns of $E\sqrt{S_b}$ to get (P6). On a fixed annulus the radial derivative differs from the radial component of the three-dimensional gradient by a bounded zeroth-order term.

For the lowest block $P_a U P_a$ with $a=h/M$ use $\|U\|\le1$ and the bound $Ch$ of (P3) on one side. The local integral on the other side is at most $Ch m_b$, also for derivatives, by summing the local kinetic identity on columns of $P_a$ and using $H_bP_a H_b\le a^2P_a$. For the other blocks apply (P3) and (P6). On $a<|H_b|\le h$ the square bound is $CMz_E$. On each dyadic band from $h$ to $1$ and on the single band $H_b<-1$ it is $Cz_E$. Summing using $\sum z_E\le h^2\eta_b$ gives (P5).

For $G=\gamma,Q$ put $D_G=(1-P)\chi G\chi(1-P)$. Their sum is $(1-P)S_b(1-P)$. By (P6) its local mass and kinetic energy are at most $Ch^2 e_b^2$. Using $h^2|(\sqrt{\nu(D_G)})'|^2\le t(D_G)$ and one-dimensional Sobolev interpolation gives
$$
 \|\nu(D_G)\|_\infty\le Ch e_b^2,\qquad
 \|\nu(D_G)\|_2+h\|\nu(D_G)'\|_2\le Ch^{3/2}e_b^2 .
$$
Use kernel rows of $P\chi\sqrt G$ and $(1-P)\chi\sqrt G$ for the cross blocks. The low-end squared density is uniformly bounded by (P3), while the high-end squared integral is at most $Ch^2e_b^2$. Each cross term therefore has $L^2$ norm at most $Ch e_b$. Combining with (P5) and one-dimensional interpolation gives (P1) and
$$
\begin{aligned}
 t(\gamma)-t(Q)&=T_1+T_2,\qquad s(\gamma)-s(Q)=S_1+S_2,\\
 \|T_1\|_2+\|S_1\|_2&\le Ch e_b,\qquad
 \|T_2\|_1+\|S_2\|_1\le Ch^2e_b^2 .
\end{aligned}
\tag{P7}
$$

## 2. Recovering the potential from normalized radial orbitals

By (P1), (P4) and smallness of $h(1+e_b)^2$,
$$
c\le m,q\le C,\quad \|m'\|_2\le C(1+e_b),\qquad
h^2\int |m'|^2\le Ch .
$$
Let $F$ have components $h^{3/2}\sqrt{d_l\theta_{li}}\,u_{li}$. Write
$$
 w=F/\sqrt m,\quad
 D=\operatorname{diag}\left(h^2 L_l/r^2+2C_{li}^{(b)}\right),\quad
 p=\langle w,Dw\rangle,\quad \beta=h^2|w'|^2,
$$
where $C_{li}^{(b)}$ denotes the nonnegative multiplier of R, Eq. (6), divided by $k^2$. Then $|w|=1$ and $D\ge0$. Decompose the orbital equations along $w$ and its orthogonal complement to obtain
$$
2\mathcal V=h^2 R_m-p-\beta,\quad R_m=\frac{(\sqrt m)''}{\sqrt m},\qquad
h^2(mw')'+m\beta w=m(D-p)w .
\tag{P8a}
$$

**Local boundedness.** First bound averages over intervals of length $h$. Fix any interval of length $h$ in the annulus and denote it by $J$. Since $m\beta=t(\gamma)-h^2(m')^2/(4m)\le t(\gamma)$, (P3) and (P7) give
$$
\int_J\beta\le C(h+h^{3/2}e_b+h^2e_b^2)\le Ch .
$$
Take a smooth cutoff $\psi=1$ on $J$ of support length at most $3h$ with $|\psi'|\le C/h$. In each channel $l\le K/h$ apply R, Eq. (7), to $\psi\sqrt m$ and average with weights $d_l$. Use
$$
\int\bigl(|(\psi\sqrt m)'|^2+\psi^2m R_m\bigr)=\int m|\psi'|^2,
\qquad |\langle u_{li},\psi\sqrt m\rangle|^2\le 3h\int\psi^2 m |u_{li}|^2 .
$$
Since $\sum_{l\le K/h}d_l\gtrsim K^2/h^2$ and nonzero multipliers occur only on full columns, we obtain
$$
\int \psi^2m(p+\beta)
\le C(1+K^2)h+\frac C{K^2}\int \psi^2 m^2 p .
$$
Choose a large fixed $K$ to absorb the last term, giving $\int_J p\le Ch$.

Zoom in near any interior point by $x=(r-r_0)/h$. Dots now denote derivatives in $x$ and integration uses $dx$. We have $\int_{-2}^2 (p+\beta)\le C$, $\beta=|\dot w|^2$ and the diagonal matrix inequality $|\dot D|\le C h D$. Fix $\xi\in C_c^\infty(-2,2)$ equal to one on $[-1,1]$. Set $v=(D-p)w$ and $U^2=\int \xi^2 m|v|^2$. Test the vector equation (P8a) with $\xi^2v$ to obtain
$$
 U^2+\int \xi^2m\langle\dot w,D\dot w\rangle
 =\int\xi^2 m p\beta-2\int\xi\dot\xi m\langle\dot w,v\rangle
 -\int\xi^2m\langle\dot w,\dot D w\rangle .
$$
The absolute value of the last term is at most half the second term on the left plus $Ch^2\int\xi^2mp$. Thus $U^2\le C(1+U+\sup \xi^2 p)$. On the other hand,
$$
 \dot p=2\langle \dot w,v\rangle+\langle w,\dot D w\rangle,
 \qquad (m^2\beta)^{\cdot}=2m^2\langle\dot w,v\rangle .
$$
Taking the $L^1$ norm of the derivatives of $\xi^2 p$ and $\xi^2m^2\beta$ bounds both suprema by $C(1+U)$. Thus $U\le C$ and $p+\beta\le C$ at the center. All constants are independent of the interior point and the number of occupied columns.

**A primitive for the potential difference.** Return to $r$ and write
$$
 t_*(\gamma)=m\beta=t(\gamma)-\frac{h^2(m')^2}{4m},\qquad
 U_m=\mathcal V-\tfrac12 h^2 R_m .
$$
By $U_m=-(p+\beta)/2$ and the two derivative identities above,
$$
 mU_m'=-t_*(\gamma)'+s(\gamma)/r .
\tag{P8b}
$$
For the comparison projector $Q$ similarly set $U_q=V-h^2R_q/2$. Write $d=m-q$, $T_*=t_*(\gamma)-t_*(Q)$ and $S_*=s(\gamma)-s(Q)$. The boundedness just proved and (P3) yield $\|T_*\|_\infty\le C$. In the identity
$$
 \frac{(m')^2}m-\frac{(q')^2}q
 =\frac{(d')^2}m+\frac{2d'q'}m-\frac{(q')^2d}{mq}
$$
the first term times $h^2$ has $L^1$ norm at most $Ch^2e_b^2$. The remaining terms times $h^2$ have $L^2$ norm at most $Ch^2e_b$. By (P7), $T_*$ splits into a term of $L^2$ norm at most $Che_b$ and one of $L^1$ norm at most $Ch^2e_b^2$. Multiply by $T_*$ and integrate to obtain $\|T_*\|_2\le Che_b$.

Since $\sqrt m=\omega\sqrt q$,
$$
 R_m-R_q=\frac{\omega''}{\omega}+\frac{q'}q\frac{\omega'}{\omega},
 \qquad g=2\frac{\omega'}{\omega}=\frac{d'}m-\frac{dq'}{mq},\qquad (d/m)'=(q/m)g .
$$
Subtracting the two identities (P8b) gives $m(U_m-U_q)'=-T_*'+S_*/r-dU_q'$. Divide by $m$ and integrate $T_*'$ and $dR_q'$ by parts once each. Substitution gives the decomposition (P2) with
$$
\begin{aligned}
 B_0&=\int_{r_0}^r\left[-\frac{T_* m'}{m^2}
 +\frac{S_*/r-dV'}m-\frac{h^2}2(d/m)'R_q\right]ds,\\
 B_1&=-T_*/m+\frac{h^2 d R_q}{2m}+\frac{h^2 q'g}{4q}.
\end{aligned}
$$
By (P1) and (P4), $\|g\|_2\le C e_b$. Using $h\|R_q\|_\infty\le C$, $\|m'\|_2\le C(1+e_b)$ and (P7) gives all estimates in (P2).

## 3. Fixing the constant from the outermost annulus

By (P8a) and $p+\beta\le C$, testing $\mathcal V$ on each annulus against a fixed smooth function of unit integral gives a bounded result. Indeed $R_m=(m'/m)'/2+(m'/m)^2/4$ needs one integration by parts. The same suffices for (P2) since $\omega''/\omega=g'/2+g^2/4$. Boundedness of $V$ yields $|c_b|\le C$. In particular for $f$ compactly supported in the annulus, estimate the nonconstant terms of (P2) by $\|f\|_\infty\le Ch^{-1/2}\|f\|_{H^1_h}$ to obtain
$$
 |\langle \mathcal V,|f|^2\rangle|
 \le C\|f\|^2+C[\sqrt h\,e_b+h(1+e_b)^2]\|f\|_{H^1_h}^2 .
\tag{P9}
$$
The last coefficient can be made arbitrarily small on all annuli used here. This suffices for the outer local energy estimate.

On inner and fixed compact TF annuli we also need an $o(h)$ bound on the constant error in the common potential. Write
$$
 F_b=k_b^2 c_b,\qquad \zeta_b=e_b+e_b^2,\qquad
 T_b=h_b k_b^2=\begin{cases}ZB^{-3/2},& B\le1,\\ ZB^{-3},& B\ge1.\end{cases}
$$
On the overlap of adjacent annuli $b,2b$ compare (P2) with the same unit-integral test scaled in physical radius to obtain
$|F_b-F_{2b}|\le C T_b(\zeta_b+\zeta_{2b})$. If $b_*=2^J b$ is the outermost annulus still satisfying $B_*\le Z^\eta$, then
$$
 \frac{|c_b|}{h_b}\le C\left(\frac{k_{b_*}^2}{T_b}
 +\sum_{j=0}^J\frac{T_{2^jb}}{T_b}\zeta_{2^j b}\right).
$$
For fixed compact TF annuli the first term vanishes since $k_{b_*}^2/Z\asymp Z^{1/3-4\eta}=o(1)$. The outer sum has geometric weights $2^{-3j}$ with $\zeta_{2^j b}\lesssim (2^j B)^{5/2}(1+\ln(2^j B))$. Fix an initial segment and bound the uniformly summable tail to get $|c_b|/h_b=o(1)$. On inner annuli use $T_{2^j b}/T_b=2^{-3j/2}$ up to fixed scale and $\zeta_b\lesssim B^{1/32}$ to obtain $|c_b|/h_b\lesssim B^{1/32}$. Thus in these two cases absorb $c_b$ in (P2) into $B_0$, with respective error parameters $o(1)$ and $C B^{1/32}$.
