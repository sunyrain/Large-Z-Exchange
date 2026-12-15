# W. Local spectral excess and two quadratic remainders

Write $R=\gamma-Q$, $n=\rho_\gamma$ and $q=\rho_Q$. For the physical one-body matrix we use only (E), (O2) and (Y1)–(Y2). Thus $\gamma$ can denote the original ground-state matrix or a kinetic-energy minimizer at the same density. Write
$$
\begin{aligned}
\mathcal X_F(D)&=\int_D dx\int_{\mathbb R^3}\frac{\|F(x,y)\|_{\rm HS}^2}{|x-y|}\,dy,\\
\mathcal L(D)&=\int_D[n^{4/3}-q^{4/3}-\tfrac43 q^{1/3}(n-q)].
\end{aligned}
$$
Here $\mathcal X$ omits the factor $1/2$. This chapter and L use the same annuli to bound the squared difference, the convex density remainder and the first-order difference between Fock and LDA terms.

## 1. From one endpoint to two

Take $D_b=\{b<|x|<2b\}$ and denote by $D'_b$ a slightly larger annulus with fixed enlargement factors. Let $B=Z^{1/3}b$ and set
$$
k=\begin{cases}(Z/b)^{1/2},&B\le1,\\ b^{-2},&B>1,\end{cases}
\quad \lambda=(bk)^{-1},\quad t=k/b,\quad
H_b^0=b k^2=k/\lambda,\quad \Lambda_b=1+\ln(bk).
$$
Consider only $C_0/Z\le b\lesssim Z^{-1/5}$ with $C_0$ large. On $D'_b$ we have $\Phi\asymp k^2$ and $|\partial^j\Phi|\lesssim_j k^2 b^{-j}$.

Take $\chi$ identically one, or choose $0\le\chi\le1$ equal to one on $D'_b$ and compactly supported in a still larger annulus of the same scale. For a positive contraction $G$ write
$$
S_\chi(G)=(1-Q)\chi G\chi(1-Q)+Q\chi(1-G)\chi Q,
\quad \operatorname{Tr}|H|S_\chi(G)=\mathcal D_\chi(G).
$$
Let $S_b=S_\chi(\gamma)+S_\chi(Q)$, $F=\chi R$ and $U=\chi R\chi$. Then
$$
 U^2\le FF^*\le 2S_b,\qquad
 -E S_b E\le E U E\le E S_b E
 \quad(E=Q,1-Q).\tag{W0}
$$
Indeed, $(\chi G-Q\chi)(\chi G-Q\chi)^*=S_\chi(G)-\chi G(1-G)\chi$. Subtracting the left factors for $G=\gamma,Q$ gives the square bound. Positivity of both terms gives the same-sign compressions directly. On the annulus $F$ retains the full row of $R$, whereas $U$ retains pairs with both endpoints in $D'_b$.

On each annulus choose a cutoff making $\epsilon_b=\operatorname{Tr}|H|S_b$ small. The global choice gives (E). On outer annuli we can also use (O2) and $\mathcal D_\chi(Q)=\tfrac12\int q|\nabla\chi|^2\lesssim b^{-5}$. Thus
$$
\frac{\epsilon_b}{k}\le C Z
\begin{cases}
 Z^{-\sigma}\sqrt B,& B\le1,\\
 \min(Z^{-\sigma}B^2,B^{-1/2}),& B\ge1 .
\end{cases}\tag{W1}
$$
Put $P_e=\mathbf1_{|H|\le e}$ and take $M\ge1$, $a=t/M$. Define
$$
m_b=\lambda^2\operatorname{Tr}\mathbf1_{D'_b}P_a\mathbf1_{D'_b},
\qquad \eta_b=\frac{\epsilon_b}{k H_b^0},\qquad
z_b=m_b+(M+\Lambda_b)\eta_b .
$$
The short-time local Weyl estimate gives
$$
q\asymp k^3,\qquad \rho_{P_e}\le C k(e+t)\quad(0<e\le k^2),\qquad
\rho_{\mathbf1_{H\le u}}\le C(k^3+u^{3/2})\quad(u\ge0).
\tag{W2}
$$
For the positive spectrum the last estimate also follows on balls of radius $(k^2+u)^{-1/2}$ from interior $H^2$ estimates and Sobolev embedding. For the negative spectrum use the bound on $q$. Thus $m_b\le C$, and for fixed $B,M$ the positive window majorant of B1, Eq. (4), gives $\limsup_{Z\to\infty}m_b\le C_B/M$.

## 2. A radial multiplier for narrow windows on inner annuli

Suppose $b\ll r_*\ll Z^{-1/3}$ with $Zb$ sufficiently large. Take
$$
M=(r_*/b)^{3/2},\qquad a=t/M=\sqrt Z\,r_*^{-3/2},
\qquad P=\mathbf1_{|H|\le a}.
$$
Choose $\alpha=1/4$. Then
$$
\operatorname{Tr}\mathbf1_{D'_b}P\mathbf1_{D'_b}
\le C Zb(b/r_*)^\alpha,\qquad m_b\le C(b/r_*)^\alpha.
\tag{V}
$$
Taking $r_*=bB^{-1/4}$ suffices for summing the inner annuli in L and P. The proof needs only potential bounds for $r\le 3r_*$ and the short-time window bound on the outer cutoff annulus.

Let $g=(b^2+r^2)^{-\alpha/2}$. Choose nonnegative $G=g$ for $r\le r_*$ and cut it off smoothly to zero for $r\ge 2r_*$. Write
$$
w=xG,\qquad A=w\cdot\nabla+\tfrac12\operatorname{div}w.
$$
Let $\sum_u$ denote summation over an orthonormal basis of $\operatorname{Ran}P$. Even when the window contains continuous spectrum,
$$
\sum_u 2\operatorname{Re}\langle Hu,Au\rangle
=\operatorname{Tr}[HP,PAP]=0,\qquad
\left|\sum_u\langle Hu,Gu\rangle\right|
\le a\int G\rho_P.
$$
Indeed, $HP$ is bounded, $A$ is skew-symmetric, and $PAP$ and $PGP$ are products of two local Hilbert–Schmidt factors. For finiteness, at fixed parameters Hardy and elliptic estimates show that $P$ and $HP$ map $L^2$ to $H^2$, so point evaluations are square summable with bounded sum. For any compactly supported cutoff $\psi$ the identity below with $G=\psi^2$ also gives local square summability of gradients. This uses only local integrability of $\Phi$, with no uniformity in $Z$ required here.

Integration by parts gives
$$
\begin{aligned}
2\operatorname{Re}\langle Hu,Au\rangle
&=\int\nabla\bar u\cdot Dw\,\nabla u
-\tfrac14\int\Delta\operatorname{div}w\,|u|^2
+\int w\cdot\nabla\Phi\,|u|^2,\\
\int G|\nabla u|^2
&=2\int G\Phi |u|^2+2\operatorname{Re}\langle Hu,Gu\rangle
+\tfrac12\int\Delta G\,|u|^2.
\end{aligned}\tag{W3}
$$
Weak derivatives suffice at the nucleus, since $w=O(r)$ leaves only a $1/r$ singularity in the potential term. On $r<r_*$ we have $Dw\ge(1-\alpha)g I$ and
$$
2(1-\alpha)(\Phi-a)+r\Phi'
\ge(1-2\alpha)Z/r-CZ^{4/3}-2a\ge c_\alpha Z/r.
$$
Here we use $\Phi\ge Z/r-CZ^{4/3}$, $r\Phi'\ge -Z/r$ and $ar_*/Z=(Zr_*)^{-1/2}$. The derivative terms $|\Delta G|+|\Delta\operatorname{div}w|\le Cg/(r+b)^2$ can be absorbed for sufficiently large $Zb$. Sum the first identity, extract $(1-\alpha)G$ from the gradient term and use the second identity to obtain
$$
\int_{r<r_*}(Z/r)g\,\rho_P
\le C r_*^{-\alpha}\sum_u\int_{r_*\le r\le 2r_*}
\big(|\nabla u|^2+(Z/r_*)|u|^2\big).
$$
On a slightly enlarged outer cutoff annulus, $a$ is precisely the short-time window width, so (W2) gives $\int\rho_P\le C Zr_*$. Applying the second integration identity with a squared outer cutoff bounds the required gradient integral by $CZ^2$. The right side is therefore at most $CZ^2 r_*^{-\alpha}$. On $D'_b$ the weight is at least $cZb^{-1-\alpha}$, proving (V).

## 3. Coulomb weight and spectral slices

In the kernels below $H$ acts in the first variable. First work with locally $H^2$ columns and then use interior elliptic estimates and approximation. If a kernel $K$ satisfies $\|\mathbf1_{D'_b} K\|_{\rm HS}\le N$ and $\|\mathbf1_{D'_b} H K\|_{\rm HS}\le e N$, then
$$
\mathcal X_K(D_b)\le C N^2
\begin{cases}
 \Lambda_b(1/b+e/k),& e\le k^2,\\
 \sqrt e,&e>k^2 .
\end{cases}\tag{W4}
$$
Take a cutoff $\xi=1$ on $D_b$, supported compactly in $D'_b$ with derivatives scaled by $b$. Apply (W3) to $u=\xi K(\cdot,y)$ with $w=\nabla\varphi$ and $\varphi=(|x-y|^2+d^2)^{1/2}$. Since $D^2\varphi\ge d^2/\varphi^3$ and $-\Delta^2\varphi=15d^4/\varphi^7$, and translated Hardy gives $\|Au\|\lesssim\|\nabla u\|$,
$$
d^{-1}\int_{B(y,d)}|\nabla u|^2+d^{-3}\int_{B(y,d)}|u|^2
\lesssim J=\|Hu\|\|\nabla u\|+(k^2/b)\|u\|^2 .
$$
Also test $Hu$ against $\bar u$ times a cutoff on the doubled ball. Using $\Phi\gtrsim k^2$ on its support gives
$$
 k^2\int_{B(y,d)} |u|^2\lesssim \int_{B(y,2d)}(|\nabla u|^2+d^{-2}|u|^2)+\|Hu\|\|u\|\lesssim dJ+\|Hu\|\|u\|.
$$
For $d<1/k$ use the $d^3J$ bound. For $1/k\le d\le b$ use the latter estimate, summing over dyadic distances. For the far part use $1/b$. The local kinetic identity and commutator give
$$
\|\nabla(\xi K)\|_{\rm HS}\lesssim(k+\sqrt e)N,\qquad
\|H(\xi K)\|_{\rm HS}\lesssim(e+k/b)N .
$$
Integration in $y$ gives the first bound. The second follows directly from translated Hardy.

Slice $F=\chi R$ at the left endpoint according to $|H|$. For the lowest slice $P_aF$ take $N^2=\lambda^{-2}m_b$ since $FF^*\le1$. For $(a,t]$ take $N^2=2\epsilon_b/a$. Split the rest dyadically with breakpoints $t,k^2$. The slice $I_j$ has upper endpoint $e_j$ and lower endpoint at least $e_j/2$. By (W0) we may take
$$
N_j^2=4\epsilon_j/e_j,\qquad \epsilon_j=\operatorname{Tr}\mathbf1_{I_j}(|H|)|H|S_b .
$$
Apply the triangle inequality to $\mathcal X^{1/2}$. There are $O(\Lambda_b)$ intermediate slices and in the high region $\sum e_j^{-1/2}\lesssim1/k$. Thus Cauchy–Schwarz gives
$$
\mathcal X_R(D_b)=\mathcal X_F(D_b)\le C H_b^0 \Lambda_b z_b .\tag{W5}
$$
The right side also controls weighted convergence of the high-energy tail. Unweighted Hilbert–Schmidt convergence identifies the limit.

## 4. The convex density remainder

Let $P=\mathbf1_{H\le k^2}$. For both $G=\gamma,Q$ take
$$
p_G=\rho_{P\chi G\chi P},\qquad d_G=\rho_{(1-P)\chi G\chi(1-P)},\qquad d=d_\gamma+d_Q.
$$
We have $p_G\le Ck^3$ and $\int d\le\epsilon_b/k^2$. The low-energy difference $p_\gamma-p_Q$ is the diagonal spin trace of $PUP$. Group terms by the larger endpoint value of $|H|$. The absolute diagonal trace of the lowest block $P_aUP_a$ is at most $\rho_{P_a}$, so its squared integral divided by $k^2$ is at most $CH_b^0m_b$. Pair each remaining slice $E_j$ with the cumulative projector $E$ up to that slice. Take the adjoint for the opposite triangle and omit the repeated diagonal block. By (W0),
$$
|\operatorname{tr}_{\rm spin}(E_j U E)(x,x)|^2
 \le \rho_E(x)\rho_{E_j U^2 E_j}(x)\le 2\rho_E(x)\rho_{E_j S_b E_j}(x).
$$
For $(a,t]$ use $\rho_E\lesssim kt$. For the rest up to $k^2$ use $\rho_E\lesssim ke_j$. Finally group all deep negative energies $H<-k^2$ into one slice and use $\rho_P\lesssim k^3$. As above take norms before summing,
$$
 k^{-2}\int_{D_b}|p_\gamma-p_Q|^2\lesssim H_b^0 m_b+(M+\Lambda_b)\epsilon_b/k .
$$
On the annulus $|n-q|\le |p_\gamma-p_Q|+C k^{3/2}\sqrt d+d$. If $d\le C_1 k^3$, then by $q\asymp k^3$ the convex remainder is bounded by $C|n-q|^2/k^2$. Elsewhere it is controlled by $Cd^{4/3}$. To estimate this contribution, set $D=(1-P)\chi(\gamma+Q)\chi(1-P)\le2$. Split $\sqrt D$ at the left endpoint into $H\le u$ and $H>u$. By (W2), choosing $C_1$ large and $c$ small ensures that for $d>C_1k^3$ and $0<u<c d^{2/3}$ the low-energy kernel row has norm at most $\sqrt d/2$. Integrating the squared high-energy norm in $x,u$ first gives at most $\operatorname{Tr}H_+D\le\epsilon_b$. Thus on this region $\int d^{5/3}\lesssim\epsilon_b$. Combining these bounds gives
$$
\mathcal L(D_b)\le C H_b^0 z_b.\tag{W6}
$$
