# G. Summing the ensemble remainder

## 1. Truncating at both ends

Use the partially occupied projector $A$, occupation matrix $\eta$ and minimizing ensemble from R. Let $b_+=Z^{-1/5}$ and $b_-=K/Z$ with $K$ large and fixed. Set $D=\{b_-\le|x|\le b_+\}$. It suffices to control the unweighted projector on this region,
$$
 0\le\mathcal C_A\le C_K Z+
 C\iint_{D\times D}\frac{\|A(x,y)\|_{\rm HS}^2}{|x-y|}\,dx\,dy .
\tag{G1}
$$
Bound only the positive part in the ball overlap representation. For a ball of radius $t$ denoted by $B$ put $H_B=A\mathbf1_B A$ and $N_B=\int_B\rho_\eta$. By R §6 the direct term on the ball less the expected ordered count and one-body exchange is at most
$$
 \min\{\operatorname{Tr}(H_B^2\eta),N_B^2\}
 \le\min(N_B,N_B^2).
$$
The square bound uses only positivity of the ordered pair operator. For balls entirely within a region, $N_B$ is at most the mass of $n$ in the ball. The maximal-function estimate of Y bounds their cost by $C$ times the integral of $n^{4/3}$ over this region.

For $t\ge b_+/4$ integrating $N_B$ costs only $C\operatorname{Tr}\eta/b_+=O(Z)$ since R, Eq. (10), gives $\operatorname{Tr}\eta\le C Z^{2/3}$. Smaller balls meeting the exterior lie entirely in $r>b_+/2$, costing only $O(Z)$ by (Y1). If $t<b_-$ and the ball meets the inner ball it lies within $r<3b_-$. By E §4 this region has mass $O_K(1)$ and local kinetic energy $O_K(Z^2)$. Lieb–Thirring and interpolation give $\int_{r<3b_-} n^{4/3}=O_K(Z)$.

For the remaining balls use
$$
 \operatorname{Tr}(H_B^2\eta)
 =\|A\mathbf1_B\sqrt\eta\|_{\rm HS}^2
 \le 2\int_{B\cap\{r<b_-\}}\rho_\eta+
 2\operatorname{Tr}[(A\mathbf1_{B\cap D}A)^2].
$$
The first term occurs only for $t\ge b_-$ and integrates to $O_K(b_-^{-1})$. The second is nonnegative. Extending to all balls and using the overlap formula gives (G1). This also covers zero angular momentum.

## 2. Annuli admitting the common potential estimate

Partition dyadically by the larger radius $\max(|x|,|y|)\asymp b$. Let $B=Z^{1/3}b$ and $L=bk$. For radius ratios in $[1/2,2]$ use a cutoff $\chi$ equal to one on a slightly larger annulus at cost at most $C X[\chi A\chi]$. Otherwise the distance is at least $cb$. Use $A^2=A$ at the other endpoint at cost at most $C b^{-1}\operatorname{Tr}\chi^2 A$.

Choose $1/12<\eta_*<2/21$ and also use $\eta_*$ as the endpoint exponent in P. For $B\le Z^{\eta_*}$, (J2) bounds both terms together by
$$
 C\frac{L^2}{b}(1+\ln L)\big(\sqrt{p_b}+L^{-2}\big),
 \qquad p_b=L^{-2}\operatorname{Tr}\chi^2 A\le C .
$$
For $B\le1$ we have $L^2/b=Z$. Divide by $Z\ln Z$ and apply (M1) for $B\le\beta\ll1$. The sum of $B^{\delta/2}$ is at most $C\beta^{\delta/2}$. Since $L$ increases by factors of $\sqrt2$, terms with negative powers of $L$ sum to $O(1/\ln Z)$. For $\beta\le B\le1$ only finitely many fixed annuli occur, each tending to zero by M §4. Let $Z\to\infty$ and then $\beta\downarrow0$. For $1\le B\le Z^{\eta_*}$ we have $L^2/b=ZB^{-3}$. Use $B^{-3}$ as a summable majorant, with each fixed annulus still tending to zero.

## 3. The remaining outer annuli

Now $Z^{\eta_*}<B\lesssim Z^{2/15}$ and $L=b^{-1}$. Choose a slightly larger annular cutoff $\xi$ equal to one near the support of $\chi$. By (O2) we may set
$$
 D_*=b^2\mathcal D_\xi(\gamma)\le C Z^{5/6} b^{-1/2},\qquad
 J_*=C_0\max(L,D_*^{1/4}).
$$
Use physical radial units below. For any occupied zero mode with $j\ge J_*$ we prove
$$
 \|\chi u_j\|^2\le Cj^{-2}. \tag{G2}
$$
For $j/4\le l\le j/2$, on the support of $\xi$ we have $l(l+1)/(2r^2)-\Phi\ge c j^2/r^2$ since $\Phi\lesssim b^{-4}$. Thus the local form of $H_l$ controls kinetic and centrifugal energies. Let $P_l^-$ denote the occupied strictly negative projector of R. By $P_l^-\le\gamma_l$, $H_l Q_l\le0$ and nonnegative spectral excess in all other channels,
$$
 b^2\sum_{j/4\le l\le j/2} d_l\operatorname{Tr} H_l\xi P_l^-\xi\le D_* .
$$
Choose one such $l$ so that every $f=P_l^-g$ satisfies
$$
 b\|f'\|_{\operatorname{supp}\chi}+bj\|f/r\|_{\operatorname{supp}\chi}
 \le a j\|g\|,\qquad a=C\sqrt{D_*}/j^2 .
$$
Here we used $\sum d_l\asymp j^2$ and the trace bound on the norm of a positive operator. Take $g=\chi u_j$ and $\Delta=[j(j+1)-l(l+1)]/2\asymp j^2$. Since $H_l^s u_j=-\Delta u_j/r^2$, integration by parts in the right-hand inequality of R, Eq. (9), gives
$$
\Delta\|g/r\|^2\le\tfrac12\|\chi'u_j\|^2+
 \Delta|\langle f/r,g/r\rangle|+
 \left|\int(\chi'\bar f'+\tfrac12\chi''\bar f)u_j\right|.
$$
Let $x=b\|g/r\|$. Then $x^2\le Cj^{-2}+Ca\|g\|(x+j^{-1})$. Since $\|g\|\le Cx$, taking $C_0$ sufficiently large permits absorption and gives (G2).

For a dyadic group $J\le j<2J$, the local mass $N_J$ for $J<J_*$ is at most $C J^2$, and for $J\ge J_*$ is bounded by a constant by (G2). Sum the square roots of exchange by (J6), counting $j=0$ separately, to obtain
$$
 X[\chi A\chi]+b^{-1}\operatorname{Tr}\chi^2 A
 \le C b^{-1}(1+\ln Z) J_*^3 .
$$
The mass term uses $j\le\sqrt{Z/2}$. By the preceding estimate and $b=Z^{-1/3}B$,
$$
 b^{-1}J_*^3\le C\big(Z^{4/3}B^{-4}+Z^{13/12}B^{-11/8}\big).
$$
Summing over $B\ge Z^{\eta_*}$ gives, since $\eta_*>1/12$, a bound still $o(Z)$ even after multiplication by $\ln Z$. Combining with (G1) gives
$$
\boxed{\mathcal C_A=o(Z\ln Z).}\tag{G}
$$
