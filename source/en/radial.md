# R. From fixed-density variations to radial equations

## 1. Positivity and regularity

Take $n\in\mathcal N_Z$ and write $m=4\pi r^2 n$ and $a=\sqrt m$. We need $n(r)>0$, smoothness on the open half-line and $\sqrt n\in H^1$. The first two properties follow from [Fournais et al., positivity theorem 1.2](https://arxiv.org/pdf/math-ph/0608022#page=3) and their [density analyticity theorem](https://arxiv.org/abs/math-ph/0211075). Decompose the ensemble spectrally in the finite-dimensional ground space and expand each pure state in spin components. At fixed spin counts each nonzero component is antisymmetric among electrons of like spin and minimizes energy in this symmetry class. Otherwise antisymmetric extension would lower the ground energy. Sum the component densities, average over directions and combine with spectral weights. The last property follows from Hoffmann–Ostenhof and Cauchy–Schwarz. We use only qualitative results at fixed $Z$.

## 2. Pauli constraints on fully occupied orbitals

Use the averaged minimizer of S §2. After spherical harmonic decomposition each magnetic quantum number and spin at angular momentum $\ell$ has the same real radial block. Write
$$
d_\ell=2(2\ell+1),\quad L_\ell=\ell(\ell+1),\quad
f_{\ell i}=\sqrt{\theta_{\ell i}}\,u_{\ell i},\qquad 0<\theta_{\ell i}\le1.
$$
Here $u_{\ell i}$ are orthonormal reduced radial functions in $L^2(0,\infty;dr)$. The radial factor of a three-dimensional orbital is $u_{\ell i}(r)/r$. We allow nonorthogonal columns during variation. Let $f_\ell$ be the vector of columns and put $F=(\sqrt{d_\ell} f_{\ell i})_{\ell i}$. By the spherical harmonic addition formula and radial kinetic identity,
$$
\begin{aligned}
 |F(r)|^2&=m(r),&
 G_\ell&=\int_0^\infty f_\ell f_\ell^{\mathsf T}\,dr\le I,\\
 T(F)&=\frac12\int_0^\infty
 \sum_{\ell i} d_\ell\left(|f_{\ell i}'|^2+\frac{L_\ell}{r^2}|f_{\ell i}|^2\right)dr .
\end{aligned}
\tag{3}
$$
The column operator times its adjoint gives the radial one-body matrix. Reversing the product gives the Gram matrix $G_\ell$ with the same nonzero spectrum. Thus (3) contains precisely the density and Pauli constraints. The function $F\in H^1_0(0,\infty;\ell^2)$ has a continuous representative.

Call columns with $\theta=1$ full. Denote their index space in each block by $P_\ell$, also writing $P_\ell$ for its orthogonal projector. Finite trace implies finitely many full columns and a uniform gap below one for all remaining columns. Thus only the finite-dimensional full blocks need to be tracked, even without assuming finitely many orbitals.

## 3. A common potential from fixed-density variations

For smooth real increments $Y$ in finitely many columns, compactly supported in the open half-line, normalize pointwise by
$$
\mathcal N(F+tY)=a\,\frac{F+tY}{|F+tY|},\qquad
D\mathcal N_F(Y)=Y-F\,\frac{F\cdot Y}{m}.
\tag{4}
$$
On the support of the increment, $a$ is bounded below by a positive constant. The algebra property of one-dimensional $H^1$ makes every such finite-parameter variation smooth in the kinetic norm, including the common rescaling of all remaining columns. The angular momentum term has the same control. Smoothness of the column operator in Hilbert–Schmidt norm gives trace-norm differentiability of the Gram matrices to every fixed order.

To justify this for infinitely many columns fix $I\Subset(0,\infty)$ containing the supports of all increments $Y_j$ in its interior. For $Y(t)=\sum_j t_jY_j$ the common multiplier on $I$ is
$$
 b(t)=\left(1+\frac{2F\cdot Y(t)+|Y(t)|^2}{m}\right)^{-1/2}.
$$
The perturbation of one is small in the scalar Banach algebra $H^1(I)$ and vanishes near the endpoints. The power series converges there for small parameters, and extension of $b(t)-1$ by zero preserves $H^1$. Multiplication by a scalar $b$ is bounded on $H^1(I;\ell^2)$ with norm at most $C_I\|b\|_{H^1}$ by the product rule and one-dimensional embedding. It also commutes with the diagonal angular weight $\sqrt{L_\ell}/r$, so the weighted $L^2$ term requires only $\|b\|_\infty$. These estimates apply to every parameter derivative and do not involve the number of columns. Outside $I$ the variation leaves $F$ unchanged.

In particular the column maps $T_\ell$ with columns $f_{\ell i}$ vary smoothly in the direct sum with squared norm $\sum_\ell d_\ell\|T_\ell\|_{\rm HS}^2$. The bound
$$
 \sum_\ell d_\ell\|T_\ell^* S_\ell\|_1
 \le\left(\sum_\ell d_\ell\|T_\ell\|_{\rm HS}^2\right)^{1/2}
     \left(\sum_\ell d_\ell\|S_\ell\|_{\rm HS}^2\right)^{1/2}
$$
gives the claimed differentiability of all Gram blocks together, including operator-norm control uniform in $\ell$. The lower bound on $m$ is needed only on $I$.

Let $\mathcal L Y$ denote the first variation of the blocks $P_\ell G_\ell P_\ell$ under (4). Pair symmetric matrices by $\langle C,H\rangle_d=\sum_\ell d_\ell\operatorname{Tr}(C_\ell H_\ell)$. The following fact determines the availability of multipliers.

**Range of the full-block variation.** If a fractional column exists, $\mathcal L$ is onto. If all columns are full, its range is the hyperplane $\operatorname{Tr}_d H=\sum_\ell d_\ell\operatorname{Tr}H_\ell=0$.

It suffices to determine the orthogonal complement of the range. Extend a matrix $C$ in this complement by zero on the other columns. Testing (4) on any finite set of columns gives
$$
 CF(r)=c(r)F(r),\qquad c(r)=\frac{F(r)\cdot CF(r)}{m(r)}.
$$
The continuous function $c$ takes values in a finite spectrum and so is constant on the connected half-line. A fractional column forces that constant to vanish. Orthogonality on full columns then gives $C=0$. In the all-full case only $C=cI$ remains, expressing particle conservation. This proves the assertion.

**Kinetic stationarity.** There is a positive semidefinite matrix $C$ supported on the full blocks such that
$$
\mathcal J=T+\sum_\ell d_\ell\operatorname{Tr}(C_\ell G_\ell)
\tag{5}
$$
has zero first variation under every variation (4).

In the fractional case any direction with $\mathcal L Y$ strictly negative definite on each nonempty full block is feasible for small positive $t$. The other columns have a spectral gap, and off-diagonal blocks contribute only at second order in the Schur complement. The kinetic derivative is therefore nonnegative in these directions. To each sign of a direction in $\ker\mathcal L$ add an arbitrarily small strictly negative direction and pass to the limit. Thus the derivative annihilates this kernel. Surjectivity gives the representation $-\langle C,\mathcal L Y\rangle_d$, with $C\ge0$ by the sign on negative directions. With no full columns take $C=0$ directly.

In the all-full case variations (4) within the existing columns preserve the weighted total Gram trace. Choose finitely many right-inverse directions for the range. The finite-dimensional implicit function theorem lifts any kernel direction by an $O(t^2)$ adjustment to a curve keeping every Gram block equal to $I$. Again a multiplier exists, now up to a common additive constant. Set its smallest eigenvalue to zero. Orthogonally diagonalize each full block and denote the multipliers by $C_{\ell i}$, zero on fractional columns.

**Common potential.** Let $B(r)$ be diagonal with entries $L_\ell/r^2+2C_{\ell i}$. Apply (4) to (5) and integrate $F\cdot F'=m'/2$ by parts once to obtain
$$
\begin{aligned}
 v(r)&=\frac{m''}{4m}-\frac{|F'|^2+F\cdot BF}{2m},\\
 -\frac12 u_{\ell i}''+\left(\frac{L_\ell}{2r^2}+v\right)u_{\ell i}
 &=-C_{\ell i}\,u_{\ell i}.
\end{aligned}
\tag{6}
$$
Indeed for scalar $\beta$ we have $D\mathcal J_F(\beta F)=\int\beta(|F'|^2+F\cdot BF-m''/2)$. Take $\beta=F\cdot Y/m$ in (4). At this stage we know only $v\in L^1_{\rm loc}(0,\infty)$ and the equations hold weakly. Stationarity alone leaves open the possibility of a lower empty orbital.

## 4. Testing the filling order with an empty orbital

Write
$$
q_\ell[\psi]=\frac12\int\left(|\psi'|^2+\frac{L_\ell}{r^2}|\psi|^2\right)dr
+\int v|\psi|^2\,dr .
$$
For any angular momentum $l$ and $\psi\in C_c^\infty(0,\infty)$ we prove
$$
\boxed{\displaystyle
q_l[\psi]\ \ge\ -\sum_{i\ {\rm full}} C_{li}|\langle u_{li},\psi\rangle|^2 .}
\tag{7}
$$
This step admits competition from an entirely empty angular momentum channel.

In block $l$ add a previously zero column $t\psi$, change the old weighted vector to $F+t^2Y$ and normalize together by (4). The new weighted column is $\sqrt{d_l}t\psi$. Suppose the original full block becomes $I+t^2H+o(t^2)$ with $H=H_0+\mathcal L Y$. Between the new column and its full block the entries are $t b+O(t^3)$, where $b_i=\langle u_{li},\psi\rangle$, extended by zero to other blocks. The change between old fractional columns and the full block is $O(t^2)$. Eliminate the nonfull block from $I-G$ to obtain
$$
-t^2 S+o(t^2),\qquad S=H+bb^{\mathsf T}.
$$
Here $bb^{\mathsf T}$ occurs only in block $l$. Even with first-order coupling between the old fractional columns and the new one, the new diagonal entry of the inverse tends to one. Strict negative definiteness of $S$ on each nonempty full block therefore suffices for exact feasibility.

After normalization the second-order coefficient of the old weighted vector is $D\mathcal N_F(Y)-d_l\psi^2 F/(2m)$. By (5) and (6) the second-order change in augmented energy has coefficient $d_lq_l[\psi]$. Kinetic minimality gives
$$
0\le d_lq_l[\psi]-\langle C,H\rangle_d
=d_l\left(q_l[\psi]+\sum_i C_{li}|b_i|^2\right)-\langle C,S\rangle_d .
\tag{8}
$$
In the fractional case surjectivity lets $S$ approach zero through negative definite matrices. In the all-full case let $\Pi_l$ project onto the span of full radial functions. Particle conservation gives
$$
\operatorname{Tr}_d S=-d_l\|(1-\Pi_l)\psi\|^2.
$$
If the right side is strictly negative we may choose any strictly negative definite matrix of this weighted trace. Concentrate the entire negative trace in the limit on a zero eigenvector of $C$, so $\langle C,S\rangle_d\to0$. If the right side vanishes, first add to $\psi$ a small smooth perturbation with nonzero orthogonal component, then use continuity. Thus (8) gives (7). Treat real and imaginary parts separately for complex tests.

### Finiteness and smoothness

For a fixed $\ell$ the Wronskian of two occupied zero-energy solutions is constant. Both solutions and derivatives lie in $L^2$, so this constant is integrable and vanishes. Thus each angular momentum admits at most one independent occupied zero-energy radial solution.

If block $\ell$ has an occupied zero-energy solution $u$, for each $j<\ell$ test with $\chi u$, where $\chi$ cuts off smoothly at zero and infinity and tends to one. The equation gives
$$
q_j[\chi u]=\frac12\int|\chi'|^2u^2\,dr
-\frac{L_\ell-L_j}{2}\int\frac{\chi^2u^2}{r^2}\,dr .
$$
Local $H^1$ approximation justifies the test since $v$ is locally integrable. The first term tends to zero by $u\in H^1_0$ and Hardy, while the second has a strictly negative limit. By (7) every $j<\ell$ has a full radial orbital of strictly negative energy. Counting degeneracies gives $N\ge\sum_{j<\ell}d_j=2\ell^2$. Thus there are only finitely many fractional columns as well. Equation (6) first gives local $W^{2,1}$ regularity of each component. Substituting the finite sum back into the potential formula and differentiating repeatedly gives smoothness on the open half-line.

## 5. Local filling inequalities and angular momentum counts

Denote the local potential by $v_Z$, the differential expression in (6) by $H^s_l$ and the orthogonal projector onto all occupied radial columns with $C_{li}>0$ by $P_l^-$. Zero-energy columns have $C_{li}=0$ and strictly positive occupation. For every projector containing $P_l^-$ and otherwise formed only from zero-energy columns, denoted by $P_l$, and every test $g$ compactly supported away from the nucleus,
$$
 \Re\langle P_l g,H^s_l g\rangle
 =-\sum_i C_{li}|\langle u_{li},g\rangle|^2
 \le 0,\qquad
 \Re\langle(1-P_l)g,H^s_l g\rangle\ge0.\tag{9}
$$
The first identity follows by interior integration by parts in (6), the second by (7). G needs this sign only on fixed annuli.

Let $\mathcal Z$ be the angular momenta with occupied zero-energy columns. For distinct $l,j\in\mathcal Z$ subtracting the zero-energy equations gives
$$
 \int_0^\infty u_l u_j r^{-2}\,dr=0 .
$$
Indeed, cross-test with $\xi^2u_j,\xi^2u_l$, using endpoint cutoffs $\xi$ satisfying $|\xi'|\le C/r$. The mixed derivative terms vanish in the limit since both orbitals and their derivatives are square integrable and $u_j/r,u_l/r\in L^2$. For fixed $k$ take all such columns with $l>k$. Restrict $q_k$ to their span after multiplication by a common $\xi$. The same tests and (6) give a limiting diagonal form with entries $-(L_l-L_k)\|u_l/r\|^2/2<0$. By (7) its dimension cannot exceed the number of occupied strictly negative radial columns in channel $k$. Multiply by $d_k$ and sum to obtain
$$
 2\sum_{l\in\mathcal Z} l^2\le N_-\le Z-1,\qquad
 \sum_{l\in\mathcal Z}d_l\le C Z^{2/3}.\tag{10}
$$
Here $N_-$ counts these strictly negative columns with spin and magnetic degeneracies. The multiplier convention guarantees a zero-energy column, so $N_-\le Z-1$. The second estimate follows from $|\mathcal Z|=O(Z^{1/3})$ and Cauchy–Schwarz.

## 6. Ensemble remainder in exact exchange

Let $\mathcal A\subseteq\mathcal Z$ index the strictly partially occupied shells and let $A_l$ project onto the entire corresponding shell including both spins and all magnetic quantum numbers. Write $A=\sum_{l\in\mathcal A} A_l$ and $\eta=A\gamma A=\sum_{l\in\mathcal A}\theta_l A_l$, with $k=\operatorname{Tr}\eta$ an integer. By S §2 the minimum repulsion is still attained with one-body matrix fixed at $\gamma$. Write
$$
 -E_x[n]=X[\gamma]+\mathcal C_A.\tag{11}
$$

Each full orbital of the averaged kinetic minimizer contains one electron with certainty, and each empty one contains none, since an orbital number operator has spectrum zero and one. The remaining many-body problem concerns ensembles on $\bigwedge^k\operatorname{Ran}A$. Denote such an ensemble by $\Gamma_a$. Interactions among full orbitals equal the direct term less exchange. Their interactions with the remaining orbitals have the same form and depend only on $\eta$, by expanding the fixed full determinant. Conversely, antisymmetrizing the product of any outer ensemble of one-body matrix $\eta$ with this determinant gives the required density and minimum kinetic energy.

Let $\rho_\eta$ denote the density of $\eta$ and $W_a$ the repulsion operator on this finite space. Then
$$
\boxed{\displaystyle
\mathcal C_A=U[\rho_\eta]-X[\eta]-
\min_{\substack{\Gamma_a\ge0,\ \operatorname{Tr}\Gamma_a=1\\
                 \gamma_{\Gamma_a}=\eta}}\operatorname{Tr}(W_a\Gamma_a) .}
\tag{12}
$$
Set $\mathcal C_A=0$ if the partially occupied space is empty. This is a finite-dimensional semidefinite program.

By (S3), $\mathcal C_A\ge0$. For the upper bound use the ball overlap representation
$$
|x-y|^{-1}=c\int_0^\infty t^{-5}dt\int_{\mathbb R^3}
 \chi_{z,t}(x)\chi_{z,t}(y)\,dz ,
$$
where $\chi_{z,t}$ is the indicator of a ball of radius $t$. This follows by rotation, scaling and convergence of the overlap integral. Fix a ball and let $B=A\chi_{z,t}A$. In the $k$-electron space put $\widehat B=\sum_{j=1}^k B_j$. The compressed ordered pair count in the ball is $\widehat B^2-\sum_j (B^2)_j$. Thus for every admissible ensemble the direct term less the expected ordered count equals
$$
(\operatorname{Tr}B\eta)^2-\langle\widehat B^2\rangle
 +\operatorname{Tr}(B^2\eta)
=\operatorname{Tr}(B^2\eta)-\operatorname{Var}(\widehat B).\tag{13}
$$
Subtract $\operatorname{Tr}(B\eta B\eta)$, integrate against the ball overlap weight and divide by two to obtain the value for this ensemble in (12). G bounds only its positive part.
