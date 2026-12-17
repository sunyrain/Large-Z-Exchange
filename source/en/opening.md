```{=latex}
\pdfbookmark[1]{Spherically symmetric ground-state densities and the exchange correction in large neutral atoms}{title}
\thispagestyle{plain}
\begin{center}
{\LARGE\bfseries Spherically symmetric ground-state densities \\[3pt]and the exchange correction in large neutral atoms\par}
\vspace{7pt}
{\large Jiangjie Qiu\par}
{\small Department of Chemical Engineering, Tsinghua University\par}
{\small 17 December 2026\quad\ensuremath{\cdot}\quad \href{https://creativecommons.org/licenses/by/4.0/}{CC BY 4.0}\par}
\end{center}
\begingroup\small
```

`\noindent\textbf{Abstract.}\enspace{}`{=latex}For a neutral nonrelativistic atom, how large is the error in local density exchange at a fixed ground-state density? We propose a leading correction $-17Z\ln Z/(108\pi^2)$, uniform over spherical ground-state ensemble densities. We define exchange by a right derivative at zero coupling. Our argument starts with the negative spectral projector of the neutral Thomas–Fermi potential. In units of $Z\ln Z/(108\pi^2)$, the inner Coulomb region contributes $21$ to the positive exchange magnitude and screening contributes $-4$. We then compare the projector with a kinetic-energy minimizer and control the ensemble correction. For bounded gradient approximations on the smooth density we derive a slope constraint, exhibit the role of the order-$Z$ term and test hydrogen-calibrated exchange models.

```{=latex}
\par\endgroup
```

## The atom and its ground-state densities

We use Hartree atomic units. Consider $Z$ electrons of spin $1/2$ moving around a fixed point nucleus of charge $Z$. On the antisymmetric $Z$-electron space let
$$
\mathscr H_Z=T-\sum_i Z/|x_i|+W_{ee},\qquad
T=-\tfrac12\sum_i\Delta_i,\qquad W_{ee}=\sum_{i<j}|x_i-x_j|^{-1}.
$$
Let $\Pi_Z$ denote the orthogonal projection onto the ground-state space. An ensemble $\Gamma$ is a positive operator of trace one on this fixed-particle-number space, with spin-summed density $\rho_\Gamma$. Using normalized Haar measure, define
$$
 \bar\rho(x)=\int_{SO(3)}\rho(R^{-1}x)\,dR,\qquad
 \mathcal N_Z=\{\rho_\Gamma:\Gamma=\Pi_Z\Gamma\Pi_Z,\ \rho_\Gamma=\bar\rho_\Gamma\}.
$$
By [Zhislin's binding theorem and the HVZ theorem](https://www.nielsbenedikter.de/advmaphys2/maxionisation.pdf#page=3), $0<\operatorname{Tr}\Pi_Z<\infty$. Since $\Pi_Z$ commutes with spatial rotations, $\Pi_Z/\operatorname{Tr}\Pi_Z$ gives an example for every $Z$. More generally, $\mathcal N_Z$ consists precisely of the spherical averages of ground-state ensemble densities. Rotational averaging preserves the ground-state space and fixes every spherical density. Thus we need not restrict the limit to a subsequence of closed-shell atoms.

## Exchange at a common density

For $n\in\mathcal N_Z$ define
$$
\begin{aligned}
 F_\lambda[n]&=\inf_{\Gamma\mapsto n}\operatorname{Tr}[(T+\lambda W_{ee})\Gamma],
 &U[n]&=\frac12\iint\frac{n(x)n(y)}{|x-y|}\,dx\,dy,\\
 E_x[n]&=F'_{0+}[n]-U[n],
 &E_x^{\rm LDA}[n]&=-L[n]=-\frac34(3/\pi)^{1/3}\int n^{4/3}.
\end{aligned}
$$
We first fix a spherical density and evaluate both exchange energies at that density. The search includes all $Z$-electron ensembles with this density. We take the right derivative at fixed $Z,n$ before letting $Z$ tend to infinity through the integers.

**Main theorem (proposed).** With the same $n$ in both terms,
$$
 \boxed{\displaystyle
 \lim_{Z\to\infty}\ \sup_{n\in\mathcal N_Z}
 \left|\frac{E_x[n]-E_x^{\rm LDA}[n]}{Z\ln Z}+\frac{17}{108\pi^2}\right|=0 .}
 \tag{I}
$$
In these units the second-order gradient expansion on a smooth Thomas–Fermi (TF) profile gives $10$. The [Bohr-atom extrapolation of Argaman et al., Eq. (19)](https://dft.uci.edu/pubs/ARCB22.pdf#page=5) gives $27$. We discuss the different density and limit conventions below.

# Three steps in the proof

Choose any $n=n_Z\in\mathcal N_Z$. Let $Q$ be the negative spectral projector for the neutral TF potential, including both spins, and let $q$ be its density. Let $\gamma$ be the one-body matrix of an ensemble minimizing kinetic energy at density $n$ and then repulsion among these minimizers, averaged over spatial rotations, spin rotations and complex conjugation. Section S proves existence. With the positive sign for the Fock exchange magnitude, write
$$
 X[P]=\frac12\iint\frac{\|P(x,y)\|_{\rm HS}^2}{|x-y|}\,dx\,dy,\qquad
 \mathcal D(P)=X[P]-L[\rho_P].
$$
The kernel norm sums only over spin indices. Set $\mathcal C_A=-E_x[n]-X[\gamma]$. The identity
$$
\boxed{\displaystyle
 -E_x[n]-L[n]
 =\underbrace{\mathcal D(Q)}_{\text{screened model}}
 +\underbrace{\mathcal D(\gamma)-\mathcal D(Q)}_{\text{one-body replacement}}
 +\underbrace{\mathcal C_A}_{\text{ensemble correction}}}
\tag{II}
$$
specifies the quantities compared at each step. In particular, the rank of $Q$ may differ from $Z$. Both terms in $\mathcal D(Q)$ use the density of $Q$ itself.

**Screened model (B1–B3).** Allocate the exchange integral by the position of the first electron. In TF length units, put $h=Z^{-1/3}$. Each inner Coulomb annulus of the same radius ratio gives the same finite contribution. In a fixed screened region the logarithmic term is proportional to the Laplacian of the potential. In physical units these contributions yield
$$
\lim_{Z\to\infty}\frac{\mathcal D(Q)}{Z\ln Z}
=\frac13\left(\frac7{12\pi^2}-\frac1{9\pi^2}\right)
=\frac{17}{108\pi^2}.\tag{B}
$$
The individual contributions depend on the spatial allocation. Only their sum enters the main theorem.

**One-body replacement (E, O, Y, W, L).** E establishes a global energy comparison. O extends it to outer annuli by a weighted variation, and Y controls the far tail. W estimates quadratic exchange and density remainders. L proves first-order cancellation at the Fermi surface. Together they give
$\mathcal D(\gamma)-\mathcal D(Q)=o(Z\ln Z)$, as stated in (T).

**Ensemble correction (S, R, P, J, M, G).** S identifies the right derivative. R derives a common radial potential by variation at fixed density and confines the difference between exact and one-body exchange to partially occupied shells. P recovers potential differences from radial kinetic energy. J exploits the common potential across angular momenta. M bounds the total local mass of these orbitals, and G gives $\mathcal C_A=o(Z\ln Z)$. Finally substitute (B), (T) and (G) into (II).

**Reading guide.** For the coefficient, read B1, B2 §§1–5, B3 and B2 §§6–7. The estimates share the local lemma in E and the narrow-window lemma (V) in W. Numeric labels are local to each chapter. Lean checks selected steps and the implication from (B), (T), (G) to (I).
