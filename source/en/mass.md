# M. Local mass of zero-energy shells

Let $A$ sum any selection of full occupied zero-energy shell projectors and $\chi$ be a radial cutoff supported on an annulus of fixed radius ratio. Keep $B=Z^{1/3}b$, $L=bk$ and $h=L^{-1}$. For some $\delta>0$,
$$
 p_b=L^{-2}\operatorname{Tr}\chi^2 A
 \le C(B^\delta+L^{-\delta})\qquad (B\ll1,\ L\gg1).
 \tag{M1}
$$
On any fixed compact interval $0<B_-\le B\le B_+<\infty$ we also have $p_b=o(1)$ uniformly. The key is to remove the second derivative in the potential by the density ratio, then treat all zero modes simultaneously as approximate TF zero modes.

## 1. Removing the second derivative by the density ratio

On the unit annulus of P set $\omega=\sqrt{m/q}$. By (P1), (P4) and $g=m'/m-q'/q$,
$$
 \omega\asymp1,\qquad
 2\omega'/\omega=g,\qquad \|g\|_2\le C e_b .
$$
The function $\omega$ is the physical density ratio $\sqrt{n/\rho_Q}$ evaluated at this scale, hence consistent on overlaps. Under the transformation $v\mapsto\omega v$,
$$
 \left(-\tfrac{h^2}{2}\partial_r^2+\tfrac{h^2}{2}\frac{\omega''}{\omega}\right)(\omega v)
 =-\tfrac{h^2}{2}\omega(v''+gv').
$$
Let $H_{b,j}$ be the TF operator divided by $k^2$ at scale $b$ in radial block $j$. For a zero mode $u_j$ at this scale put $v_j=u_j/\omega$. Substitution gives
$$
 H_{b,j}v_j=a_b h v_j'+c_b^*v_j,\qquad
 a_b=hg/2,\qquad c_b^*=-(c_b+B_0+B_1).
 \tag{M2}
$$
By P §3, $\|a_b\|_2+\|c_b^*\|_2\le C h \varepsilon_b$, where one may take $\varepsilon_b=B^{1/32}$ inside and $\varepsilon_b=o(1)$ on fixed compact TF annuli. We use (M2) only on these annuli. The transformation is local to the cutoffs and needs no density-ratio control at infinity.

## 2. Collective residual

Consider inner annuli first. Put $D=\min(B^{-\rho},L^\rho)$ with $\rho>0$ sufficiently small, chosen below. By (J2) we can assume $D\gg1$. Retain only
$$
 \mathcal J=\{j:\ L/D\le j\le C_1L,\ \text{in the selected shells}\}.
$$
The total low-angular-momentum rank is $O(L^2/D^2)$. By J the shells with $j>C_1 L$ contribute $O(L^{-4})$ to $p_b$.

For $cD^{-2}\le s\le C D$ take scale $bs$. Write $u_{js}(r)=(bs)^{1/2}u_j^{\rm phys}(bsr)$ for the normalized orbital, $v_{js}=u_{js}/\omega_{bs}$, $h_s=h/\sqrt s$ and $L_s=L\sqrt s$, so $k_s^2=k^2/s$. Below $D^C$ denotes a fixed power independent of $\rho$ that may increase from line to line. On every required slightly larger unit annulus,
$$
 \sup_r\sum_{j\in\mathcal J} d_j\big(|v_{js}(r)|^2+|h_s v_{js}'(r)|^2\big)
 \le C D^C L^2 .
 \tag{M3}
$$
To see this take $\sum|b_j|^2=1$. Set $U=\sum b_j v_{js}$ and $F=\sum b_j h_s^2 j(j+1)v_{js}$. Apply (J1) with $J=L/D$. Boundedness of $\omega_{bs}^{-1}$, together with $1+L_s/J\le C D^{3/2}$ and $h_s^2j(j+1)\le C D^2$, gives $\|U\|_2+\|F\|_2\le C D^C$. The combined equation reads
$$
 -h_s^2U''/2+V_s U+F/(2r^2)
 =a_{bs}h_s U'+c_{bs}^*U,\qquad V_s=-\Phi(bsr)/k_s^2 .
$$
On a slightly smaller annulus $\|h_s U'\|_2\le C D^C$. Indeed test with $\psi^2\bar U$ for an intermediate cutoff $\psi$. The absolute right side is bounded by
$$
 (\|a_{bs}\|_2+\|c_{bs}^*\|_2)
 \|\psi U\|_\infty(\|\psi h_s U'\|_2+\|\psi U\|_2)
 \le C\sqrt{h_s}\varepsilon_{bs}\big(\|U\|_2^2+\|\psi h_s U'\|_2^2\big)
$$
and can be absorbed. Write $Y=h_s U'$. By the equation, $h_sY'$ is a sum of a term of $L^2$ norm at most $C D^C$ and one of $L^1$ norm at most $C D^C h_s$. Bound point values of $Y$ by the average and total variation on intervals of length $h_s$, then apply one-dimensional Sobolev to $U$ to get $\|U\|_\infty+\|Y\|_\infty\le C D^C h_s^{-1/2}$. Take the supremum over coefficients pointwise and use $\max_{\mathcal J}d_j\le C L$ to obtain (M3).

Squaring (M2) and summing over orbitals gives directly by (M3)
$$
 \left(\sum_{j\in\mathcal J}d_j
 \|H_{bs,j}v_{js}\|_{L^2(I)}^2\right)^{1/2}
 \le C D^C L h_s\varepsilon_{bs}.
 \tag{M4}
$$
Here $I$ is any required fixed unit annulus.

## 3. Projection onto a narrow spectral window

Take $0\le\chi_*\le1$ equal to one on the support of $\chi$ and transitioning on fixed-ratio annuli at $s_-=cD^{-2}$ and $s_+=D$. Choose $c$ small. At the inner end $h_{s_-}^2j(j+1)\ge 1/c$, so centrifugal dominance gives $\|v_{js_-}\|_{H^1_{h_{s_-}}}\le C(hD)^3$. Indeed use the preceding local energy test on a single $v$ and keep the centrifugal term on the left. Absorbing the right side of (M2) gives $\|\psi v\|_{H^1_{h_s}}\le C h_s\|\psi' v\|_2$, where $\|\cdot\|_{H^1_{h_s}}^2=\|\cdot\|_2^2+\|h_s\partial_r\cdot\|_2^2$. Iterate three times and use $\|v\|_{2,\rm loc}\le C$. At the outer end drop the centrifugal term in the same test to get a local first-order bound $O(1)$. Returning to scale $b$ multiplies dimensionless energies by $s^{-1}$. Thus
$$
 \|[H_{b,j},\chi_*]v_{j1}\|_2
 \le C h\big[D^{-3/2}+D^3(hD)^3\big].
 \tag{M5}
$$

Let $a=hD^{-1/2}$ and $E_j=\mathbf1_{\{|H_{b,j}|>a\}}$. Apply (M4) to $\chi_* H_{b,j}v_{j1}$ on dyadic annuli, multiplying by $s^{-1}$ on each. Since $s^{-1}h_s\varepsilon_{bs}\le C D^C h B^{1/32}$, absorb the number of annuli into a fixed power as well. By the spectral theorem and (M5),
$$
\begin{aligned}
 L^{-1}\Big(\sum_{\mathcal J} d_j\|E_j\chi_*v_{j1}\|^2\Big)^{1/2}
 &\le (La)^{-1}\Big(\sum_{\mathcal J} d_j\|H_{b,j}(\chi_*v_{j1})\|^2\Big)^{1/2}\\
 &\le C\big[D^{-1}+D^{7/2}(hD)^3+D^C B^{1/32}\big]\le C D^{-1}.
\end{aligned}
\tag{M6}
$$
All powers lost in $D$ are now fixed. Choose $\rho<\min\{2/5,1/[32(C+1)]\}$ so $D^{15/2}\le L^3$ and $D^{C+1}\le B^{-1/32}$. Also $BD\ll1$ and $L/D\gg1$, keeping all annuli within the inner range of P.

Write $P_a=\mathbf1_{|H_b|\le a}$ and denote the retained full-shell projector sum by $A_{\mathcal J}$. Since $\omega$ and its reciprocal are bounded,
$$
 (\chi_*/\omega)A_{\mathcal J}(\chi_*/\omega)\le C,\qquad
 \|\chi P_a(\chi_*/\omega)A_{\mathcal J}\|_{\rm HS}^2
 \le C\operatorname{Tr}\chi^2P_a .
$$
Using $\chi u_{j1}=\chi\omega \chi_* v_{j1}$, insert $P_a+(1-P_a)$ between $\chi\omega$ and $\chi_*v_{j1}$. Apply (M6) and (V) with $r_*/b=D^{1/3}$. Since $a k^2=(k/b)D^{-1/2}$ we obtain
$$
 p_b\le C\big[D^{-2}+L^{-4}+L^{-2}\operatorname{Tr}\chi^2P_a\big]
 \le C\big[D^{-2}+L^{-4}+D^{-1/12}\big].
$$
The definition of $D$ gives (M1).

## 4. Fixed TF scale

For $B_-\le B\le B_+$ first fix $d>0$ and retain $dL\le j\le C_1L$. Choose a small fixed inner radius and a large fixed outer radius. By $\Phi\le Z/r_{\rm phys}$ and $\Phi\le C r_{\rm phys}^{-4}$, centrifugal dominance holds at both ends with a positive margin depending only on $d,B_\pm$. All radii belong to a fixed compact TF region. Thus at the original scale $b$ use $\varepsilon_b=o(1)$ in (M2), allowing dependence on $d,B_\pm$. In (M3) and (M4) fixed constants depending on $d,B_\pm$ replace $D^C$. Local energy estimates at both ends make the commutator $O_d(h^2)$. For fixed $T>1$ take $a=h/T$. The left side of (M6) is at most $C_{d,T}(h+o(1))$. The fixed-time narrow-window estimate gives
$$
 \limsup_{Z\to\infty}\sup_{B\in[B_-,B_+]}p_b\le C d^2+C/T.
$$
The low-energy multiplication bound is independent of $d$ since $\omega$ tends uniformly to one on every fixed compact TF annulus, fixing $d$ before taking $Z\to\infty$. Finally let $T\to\infty$ and $d\downarrow0$.
