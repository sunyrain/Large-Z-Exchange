```{=latex}
\pdfbookmark[1]{Spherically symmetric ground-state densities and the exchange correction in large neutral atoms}{title}
\thispagestyle{plain}
\begin{center}
{\LARGE\bfseries Spherically symmetric ground-state densities \\[3pt]and the exchange correction in large neutral atoms\par}
\vspace{7pt}
{\large Jiangjie Qiu\par}
{\small Department of Chemical Engineering, Tsinghua University\par}
{\small 15 December 2026\quad\ensuremath{\cdot}\quad \href{https://creativecommons.org/licenses/by/4.0/}{CC BY 4.0}\par}
\end{center}
\begingroup\small
```

`\noindent\textbf{Abstract.}\enspace{}`{=latex}We compare exact ensemble exchange with the local density approximation at the same density in nonrelativistic neutral atoms. We derive a $Z\ln Z$ asymptotic formula uniform over all spherically symmetric ground-state ensemble densities. In units of $Z\ln Z/(108\pi^2)$, the correction to the positive exchange magnitude combines $21$ from the inner Coulomb region with $-4$ from the screened region. The proof controls two replacements. The first passes from the spectral projector of the Thomas–Fermi potential to a kinetic-energy minimizer at the prescribed density. The second passes from one-body exchange to the right derivative of the ensemble constrained search.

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

**Main theorem.** Under these conventions,
$$
 \boxed{\displaystyle
 \lim_{Z\to\infty}\ \sup_{n\in\mathcal N_Z}
 \left|\frac{E_x[n]-E_x^{\rm LDA}[n]}{Z\ln Z}+\frac{17}{108\pi^2}\right|=0 .}
 \tag{I}
$$
The conjecture in [Argaman et al., Eq. (19)](https://dft.uci.edu/pubs/ARCB22.pdf#page=5), extrapolated from Bohr atoms, corresponds to a positive magnitude of $27/(108\pi^2)$. Relative to the second-order gradient expansion on the neutral Thomas–Fermi (TF) profile, $10/(108\pi^2)$, the ratio is $17/10$ in (I) and $27/10$ in the conjecture.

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

**Reading guide.** S through G show that both replacements preserve the leading term. For the coefficient, read B1, B2 §§1–5 and B3, then B2 §§6–7. Both arguments use the local spectral lemma in E, the narrow-window lemma (V) in W and the short-time estimate in B1. Purely numerical equation labels are local to each chapter.
