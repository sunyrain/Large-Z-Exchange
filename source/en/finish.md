# Conclusion

Under the scaling of B2 §7, $Z^{1/3}h^{-2}=Z$ and $\ln(1/h)=(\ln Z)/3$. Thus (K1) and the flux in punctured space give (B). By (T), (G) and (II),
$$
\begin{aligned}
 \frac{-E_x[n_Z]-L[n_Z]}{Z\ln Z}
 &=\frac{\mathcal D(Q)}{Z\ln Z}
 +\frac{\mathcal D(\gamma)-\mathcal D(Q)}{Z\ln Z}
 +\frac{\mathcal C_A}{Z\ln Z}\\
 &\longrightarrow \frac{21-4}{108\pi^2}+0+0 .
\end{aligned}
$$
The choice of $n_Z\in\mathcal N_Z$ was arbitrary. The comparisons in E and O hold for every ground-state ensemble. The qualitative regularity at fixed $Z$ in R serves only to derive exact variational identities. The asymptotic estimates in P through G obtain the necessary bounds afresh from the spectral excess. If (I) failed, one could choose densities along a subsequence with error bounded uniformly away from zero, using the density of the normalized ground-state projector for all other $Z$. Applying the displayed limit to this sequence and using $E_x^{\rm LDA}=-L$ gives a contradiction.

**What determines the coefficient.** In the allocation by the first electron's position, only $1/7$ of the Coulomb-annulus contribution comes from short distances. The rest uses complete zero-energy trajectories. The ordinary Laplacian on punctured space gives a further flux term. These three contributions to the positive magnitude are $3$, $18$ and $-4$ in units of $Z\ln Z/(108\pi^2)$. Shifting an exchange energy density by a divergence can redistribute the terms. Equation (I) concerns their sum.

**Comparison with earlier estimates.** The Bohr-atom extrapolation in [1] gives $27$ in the same units. In [2] the authors calculate optimized-effective-potential exchange for finite atoms and analyze shell effects. Such calculations and fits address a different density prescription from the right derivative at a fixed interacting density used here. Even for the projector of (B), whose potential is known, a term proportional to $Z$ can affect the estimated coefficient at all accessible charges. The next calculation quantifies this issue for a separate family of approximate exchange energies.

**Analytic and formal scope.** The spectral estimates, the one-body replacement and the treatment of partially occupied shells are analytic arguments in this preprint. They await independent scrutiny. Lean checks constrained-search and rounding results, the near primitive, the trajectory equations, the change of variables in the positive-time integral, its finite part and the radial flux under endpoint hypotheses. The proof of the scalar limits allows arbitrary simultaneous cutoffs. This does not change the order of limits in the spectral argument, where $\lambda$ goes to zero before $\delta$.

A useful way to isolate the remaining projector estimates is to set $m=\lfloor 2\ln Z/(3\ln 2)\rfloor$. Divide each annular contribution by $Z\ln Z$. Subtract $7\ln 2/(24\pi^2\ln Z)$ and the corresponding fraction of the screening term. For fixed $j$ the resulting error $r_{Z,j}$ tends to zero. For any $\epsilon>0$, the middle range $k\le j<m-k$ satisfies
$$
 |r_{Z,j}|\le\epsilon/m+d_j,\qquad \sum_j d_j<\infty ,
$$
for a sufficiently large $k$ and then large $Z$, by B2 §7. The last $k$ terms have vanishing sum by the ball estimate. Thus the middle range costs at most $\epsilon+\sum_{j\ge k}d_j$. Lean checks this summation. It also treats the two orders of limits in L §4 and the summable majorants in G §§2–3, giving a second route to the uniform limit from local bounds. In both routes identifying the inputs with the physical operators remains an analytic obligation.

```{=latex}
\clearpage
```

## A smooth-density reference for exchange functionals

Here we evaluate a family of generalized gradient approximations (GGAs) on the smooth neutral TF profile. This calculation is independent of (B), (T) and (G). In particular the density $\tau$ in this section differs from the orbital density $q$ in (II).

Write $x=Z^{1/3}r$, $H(x)=\chi(x/a)$ in the notation of E and $\epsilon=Z^{-2/3}$. Set $k_F=Z^{2/3}\sqrt{2H(x)/x}$, $\tau=k_F^3/(3\pi^2)$, $p=|\nabla\tau|^2/(4k_F^2\tau^2)$ and $C_x=\tfrac34(3/\pi)^{1/3}$. Consider
$$
\begin{aligned}
 E_x^F[\tau]&=-C_x\int\tau^{4/3}F(p),&
 F(p)&=1+\kappa\left(1-\frac{1}{1+t+bt^2}\right),\\
 t&=\mu p/\kappa,&
 f_b(t)&=\frac{1+bt}{1+t+bt^2},
\end{aligned}
$$
where $\mu,\kappa>0$ and $b\ge0$. At the PBE slope, $b=0$ gives PBE exchange [8] and $b=1/4$ gives the PBE-$\alpha$ form [11] at $\alpha=2$. The extra curvature leaves $F'(0)=\mu$ and $1\le F(p)<1+\kappa$.

**Proposition.** Put $A=9/32$, $B=A\mu/\kappa$, $D=1-xH'/H$, $W=HD^2$ and $S=D^2/H$. Define two convergent constants
$$
 C_H=\int_0^\infty\!\big(W(x)-\mathbf1_{x<1}\big)\frac{dx}{x},\qquad
 C_b=\int_0^\infty\!\big(f_b(t)-\mathbf1_{t<1}\big)\frac{dt}{t}.
$$
On the full TF density, without a short-distance cutoff,
$$
\begin{aligned}
 Y_F(Z)&=\frac{108\pi^2}{Z}\left(E_x^{\rm LDA}[\tau]-E_x^F[\tau]\right)\\
 &=81\mu\ln Z+\frac{243\mu}{2}\big(C_H+C_b-\ln B\big)
       +O_{\mu,\kappa,b}(\epsilon|\ln\epsilon|).
\end{aligned}
\tag{F}
$$

**Proof.** Differentiating the density in scaled radius gives $x\tau'/\tau=-3D/2$, hence $p=A\epsilon S/x$. In the radial integral the power $x^2$ from the volume cancels the two inverse powers in $k_F^4$. Therefore
$$
 \begin{aligned}
 Y_F&=\frac{432}{\epsilon}\int_0^\infty H(x)^2\big(F(p)-1\big)\,dx,\\
 \frac{2Y_F}{243\mu}&=\int_0^\infty W(x) f_b(B\epsilon S(x)/x)\,\frac{dx}{x}.
 \end{aligned}
$$
At zero, $W=1+O(x)$ and $S=1+O(x)$. At infinity, $W=O(x^{-3})$ and $WS=D^4\le256$ by E. In the last integral the tail estimate uses $WS/x^2$, which is integrable there. Since $|f_b(t)-1|\le C\min(t,1)$, replacing $f_b$ by $1$ in the part multiplied by $W-\mathbf1_{x<1}$ costs $O(\epsilon|\ln\epsilon|)$. Indeed on $(0,1)$ integrate $C\min(\epsilon/x,1)\,dx$, and on $(1,\infty)$ integrate $C\epsilon WS\,dx/x^2$.

In the remaining integral on $(0,1)$ replace $S$ by $1$. The mean value theorem, $S$ bounded above and away from zero there, and $|tf_b'(t)|\le C\min(t,1)$ give the same error. Substituting $t=B\epsilon/x$ now yields
$$
 \int_{B\epsilon}^\infty f_b(t)\,\frac{dt}{t}
  =-\ln(B\epsilon)+C_b+O(\epsilon).
$$
This proves (F). For evaluation, $C_0=0$ and for $b>0$ partial fractions give
$$
 C_b=-\tfrac12\ln b+(b-\tfrac12)\int_0^\infty\frac{dt}{1+t+bt^2}.
$$

```{=latex}
\clearpage
```

## Which constraint fixes the slope?

**Beyond the rational family.** Suppose $F(p)=1+p\,g(p)$, where $g$ is continuous on $[0,\infty)$ and $0\le g(p),p\,g(p)\le M$. Then
$$
 \lim_{Z\to\infty}Y_F(Z)/\ln Z=81g(0).
$$
Indeed, let $\ell=(2/3)\ln Z$ and substitute $x=\exp(-v\ell)$ in the radial integral. The exact quotient is
$$
 81\int_{\mathbb R} W(x)\,g\big(A\exp((v-1)\ell)S(x)\big)\,dv .
$$
The integrand without the prefactor tends to $g(0)$ for $0<v<1$. For $v<0$ it is bounded by $CM\exp(v\ell)$ since $xW$ is bounded. For $v>1$, use $W\le S$ and the bound on $pg$ to get $(M/A)\exp((1-v)\ell)$. Both bounds vanish pointwise on their respective intervals and give an integrable majorant for $\ell\ge1$. Dominated convergence proves the claim. Lean checks the substitution, integrability and limit under these explicit profile bounds.

Consequently no change of higher powers of $p$ in this class can keep the conventional gradient coefficient $10/81$ [9] and produce $17$ on the smooth TF reference. Matching $17$ there requires $\mu=17/81$. This argument concerns a specific density family. It establishes neither universality of this slope nor a conclusion for densities with shells.

**A calibration independent of molecular data.** Set $\kappa=0.804$. For the hydrogen density $n_1=e^{-2r}/\pi$, spin scaling gives $E_x^F[n_1,0]=E_x^F[2n_1]/2$. The exact value is $-5/16$. Put $u=e^{-4r/3}$, $c=\mu/[\kappa(6\pi)^{2/3}]$ and $L_1=(81/512)(48/\pi^2)^{1/3}$. Then
$$
 \frac{-E_x^F[n_1,0]}{L_1}
 =1+\kappa\left(1-\int_0^1\!4u\ln^2u\,\frac{u^2}{u^2+cu+bc^2}\,du\right).
$$
The weight has mass one. For each $p>0$, $\partial_b F=\kappa t^2/(1+t+bt^2)^2>0$. Thus the magnitude increases strictly and continuously to $L_1(1+\kappa)$ by dominated convergence. For $\mu=17/81$ it is about $0.304741$ at $b=0$. The accompanying rational bounds place the unique match in
$$
 \boxed{1.0683924620<b<1.0683924621.}
$$
To check the signs, split at $2^{-j}$ for $1\le j\le6$. On each interval let $d$ be the midpoint of the range of $D_b=u^2+cu+bc^2$. Both trial parameters satisfy $|1-D_b/d|\le3/5$. Expand the reciprocal geometrically through degree $80$ and integrate each logarithmic moment. Since $u^2/D_b\le1$, the integrated remainder is at most $(3/5)^{81}$. The code bounds $\pi$, $\ln 2$ and the cube roots outwards. Lean checks uniqueness for a positive-gradient probability law. The numerical bracket is checked separately.

The hydrogen condition has precedents [10]. In particular it constrains one integral, leaving the potential and other one-electron densities free. For the normalized Gaussian $e^{-r^2}/\pi^{3/2}$ the calibrated exchange error is $+0.00947$ Hartree.

```{=latex}
\clearpage
```

## Finite-charge diagnostics

**Two different densities.** The following numerical values use $Z=32768$ and $\kappa=0.804$. The third column gives the coefficient of $\ln Z$ in (F). The fourth gives its constant term. Writing $Y_F[\rho]$ for the same difference evaluated at $\rho$, in the last two columns the numerator and LDA subtraction use the density indicated in the heading.
$$
\begin{array}{lrrrrr}
 \text{Exchange factor}& b &81\mu &\text{Constant}&Y_F[\tau]/\ln Z &Y_F[q]/\ln Z\\
 \hline
 \text{PBEsol}&0&10.00&78.65&17.56&14.54\\
 \text{PBE}&0&17.78&124.50&29.74&25.66\\
 \text{LZ17}&0&17.00&120.18&28.54&24.55\\
 \text{LZ17-H}&1.06839&17.00&136.41&30.12&24.99
\end{array}
$$
Here LZ17 denotes the slope $17/81$ and the suffix H denotes hydrogen calibration. We use the unrounded PBE slope $\mu\simeq0.219515$ in the calculations. The numerical value $C_H\simeq2.101350$ uses $x=Z^{1/3}r$. The large difference between the third and fifth columns is consistent with (F). Even for a known asymptotic slope, division by $\ln Z$ suppresses the constant only slowly.

For the spectral projector $Q$ the Fock quantity $108\pi^2\mathcal D(Q)/(Z\ln Z)$ is about $29.84$ at this charge. Only the last column uses the corresponding density $q$. Comparing the Fock number to the smooth column mixes two densities. The calculations use a numerical solution of the neutral TF equation, negative radial levels in each angular momentum sector and direct multipole sums.

**Radial allocation.** To test (B) directly, write $Y_Q=108\pi^2\mathcal D(Q)/Z$. Use a smooth weight on the first position, equal to one for $x\le0.05$ and zero for $x\ge0.10$. Its numerical mass against $-\Delta V/(4\pi)$ is $m_c\simeq0.014917$. B2 predicts slopes $21-4m_c$ in the core and $-4(1-m_c)$ in the complement. The following fits of $Y_Q$ against $\ln Z$ include a free intercept. The last column is the root mean square residual for the total.
$$
\begin{array}{rrrrrrr}
 Z_{\min} & Z_{\max}&N&\text{Core}&\text{Complement}&\text{Total}&\text{RMS}\\
 \hline
 512&32768&13&20.672&0.433&21.105&1.659\\
 32768&262144&7&20.895&-3.148&17.747&0.967\\
 49152&262144&6&20.905&-2.615&18.290&0.915\\
 65536&262144&5&20.917&-2.351&18.566&0.979\\
 98304&262144&4&20.932&-2.708&18.224&1.080\\
 \hline
 \multicolumn{3}{r}{\text{Asymptotic target}}&20.940&-3.940&17.000&
\end{array}
$$
The core is more stable than the complement. At $Z=262144$ the rank of $Q$ is $262280$, and $Y_Q/\ln Z$ is still $27.74$. We followed the same occupied radial levels across three logarithmic meshes and extrapolated in the squared spacing for the seven high charges. Near threshold an unconstrained coarser mesh can add entire shells. To assess sensitivity to mesh and box, we repeated all seven calculations with a fourth grid. For $s=\ln x$ the original steps are $0.0025$, $0.00125$, $0.000625$ on $[-22,13]$. The additional step is $0.0003125$ on $[-23,14]$. For three consecutive values $a,b,c$ in order of decreasing step the extrapolate is $(a-20b+64c)/45$. Switching to the finest three values changes $Y_Q$ by at most $0.00056$. This is a consistency check, without a proved error bound. The fitted slopes move more with the fitting window. They cannot resolve $17$ from the PBE slope, establish convergence or test (T) and (G).

```{=latex}
\clearpage
```

## Local exchange and the choice of energy density

A GGA can give the desired total coefficient and a different distribution over radii. Consider a smooth radial weight $0\le\varphi\le1$ equal to one up to $a>0$ and zero beyond $b>a$. Denote the weighted integral in (F) by $Y_F[\varphi]$, with $\varphi$ inserted into the integrand. Write $V=-H/x$, $J=x^2 V'=H-xH'$ and $m_\varphi=\int_0^\infty \varphi(x)xH''(x)\,dx$. The TF equation gives $J'=-xH''$, $J(0)=1$ and $J(\infty)=0$.

**Proposition (radial allocation).** For the class above with $g(0)=17/81$, define
$$
 \begin{aligned}
 A_Z[\varphi]&=\frac{3}{2\pi}\int_{\mathbb R^3}\varphi\,
   \nabla\!\cdot\!\big(\ln(1+1/p)\nabla V\big)\,d^3x\\
 &=-6\int_a^b\varphi'(x)J(x)\ln(1+1/p(x))\,dx .
 \end{aligned}
$$
Here gradients and the volume element use TF coordinates, and $x$ in the radial functions denotes their radius. Then $A_Z[1]=0$ at every charge and
$$
 \lim_{Z\to\infty}\frac{Y_F[\varphi]}{\ln Z}=17,\qquad
 \lim_{Z\to\infty}\frac{Y_F[\varphi]+A_Z[\varphi]}{\ln Z}=21-4m_\varphi .
 \tag{A}
$$

**Proof.** Multiplying $W$ by $\varphi$ preserves its value at zero and the bounds in the dominated convergence argument. This proves the first limit. The radial boundary term $J\ln(1+1/p)$ vanishes at both ends since $p$ diverges there. This proves the weak formula and the zero total. On $[a,b]$, $U=x/(AS)$ is continuous and bounded away from zero, so
$$
 \ln(1+1/p)=\ell+\ln(U+\exp(-\ell))=\ell+O_{a,b}(1).
$$
Dividing by $\ln Z$ leaves $-4\int_a^b\varphi'J=4(1-m_\varphi)$ by integration by parts. This proves (A). The normalization of the divergence matches the Laplacian coefficient in B1. Its use here illustrates the freedom in an exchange energy density [12].

**A numerical check on orbital densities.** In the same seven-charge fit use the density $q$ of the occupied projector and replace $V$ in the weak expression by $-(3\pi^2q)^{2/3}/(2Z^{4/3})$. Use $p$ from this same density, with the continuous zero extension of $\nabla V\ln(1+1/p)$ at stationary points of a positive density. The columns are fitted slopes.
$$
 \begin{array}{lrrr}
 &\text{Core}&\text{Complement}&\text{Total}\\ \hline
 \text{LZ17-H on }q&17.001&-0.223&16.778\\
 \text{LZ17-H on }q\text{ with divergence}&20.937&-4.159&16.778\\
 \text{Fock on }Q&20.895&-3.148&17.747
 \end{array}
$$
The closer core slopes after redistribution leave the total error unchanged. This comparison does not extend (A) to densities with shells. It also explains why a fit to the core alone cannot select an exchange functional.

```{=latex}
\clearpage
```

## From an atomic constraint to molecular tests

For a spin density, use the spin-scaling rule $E_x[n_\uparrow,n_\downarrow]=\tfrac12\sum_\sigma E_x[2n_\sigma]$. We test LZ17-H against a control, PBE-H, with the PBE slope and the same hydrogen condition. For PBE-H the parameter is $b\simeq0.82042557$. All parameters were chosen without fitting molecular data.

**Kinetic interpolation.** To reduce the hydrogen correction where several orbitals contribute, write $F_0$ and $F_b$ for the factors with the same $\mu$. For real orbitals in each doubled spin channel set
$$
 F_{\rm mix}=F_0+z(F_b-F_0),\qquad
 z=\frac{|\nabla n|^2}{8n\,t_s},\qquad
 t_s=\frac12\sum_i f_i|\nabla\psi_i|^2,\quad n=\sum_i f_i|\psi_i|^2 .
$$
Here $f_i\ge0$ are occupations. By Cauchy–Schwarz, $0\le z\le1$ wherever defined. Set $z=0$ when the denominator vanishes. A single orbital gives $z=1$ where the gradient is nonzero. Because $F_0\le F_{\rm mix}\le F_b$, on the smooth reference any measurable weight in this range gives the same logarithmic slope by squeezing, even if it depends on $Z$. This leaves the constant in (F) undetermined for the interpolation. We denote the kinetic candidate by LZ17-$\tau$.

**Exchange alone.** For eight neutral closed-shell atoms the mean absolute errors of PBE, LZ17-H and LZ17-$\tau$ against Fock exchange on the same Hartree–Fock determinants were $136.6$, $62.8$ and $88.3$ millihartree. For the first twelve molecules they were $47.4$, $95.5$ and $74.6$. For the exchange contribution to atomization they were $46.6$, $35.8$ and $34.6$. These comparisons used def2-QZVP. They illustrate cancellation in energy differences.

**Self-consistent tests.** The table gives mean absolute errors in kcal/mol on four GMTKN55 sets [13]. The two atomization columns use def2-TZVP and def2-QZVP. Reaction energies, barriers and dissociation energies use def2-TZVPD. All exchange variants use PBE correlation, except that the final row uses the full r$^2$SCAN functional. A dash denotes an unperformed calculation.
$$
\begin{array}{lrrrrr}
 &\multicolumn{2}{c}{\text{W4-11 }(140)}&\text{G2RC }(25)&\text{BH76 }(76)&\text{SIE4x4 }(16)\\
 &\text{TZ}&\text{QZ}& & &\\ \hline
 \text{PBE}&14.53&14.95&6.53&8.92&23.19\\
 \text{LZ17}&15.45&15.90&6.82&9.06&23.23\\
 \text{LZ17-H}&8.62&8.34&6.18&6.23&22.63\\
 \text{PBE-H}&8.08&7.81&5.87&6.49&22.66\\
 \text{LZ17-}\tau&9.77&9.48&7.13&5.61&22.24\\
 \text{RPBE}&7.76&\text{--}&5.53&6.68&22.61\\
 \text{r}^2\text{SCAN}&4.00&\text{--}&5.75&7.00&17.77
\end{array}
$$
Changing the PBE slope alone increases all five errors. The hydrogen condition improves atomization for both slopes. The kinetic interpolation helps on barriers but worsens reaction energies. C$_2$ uses a common symmetry occupation in W4-11. Excluding that entry (139 remaining) changes the QZ errors of PBE and LZ17-H to $15.04$ and $8.30$. These exploratory results test complete computational models. They do not measure the exact fixed-density derivative in (I).

```{=latex}
\clearpage
```

## Principal references

1. N. Argaman, J. Redd, A. C. Cancio, K. Burke. [Leading correction to the local density approximation for exchange in large-Z atoms](https://doi.org/10.1103/PhysRevLett.129.153001). Phys. Rev. Lett. **129**, 153001 (2022).

2. J. J. Redd, A. C. Cancio, N. Argaman, K. Burke. [Investigations of the exchange energy of neutral atoms in the large-Z limit](https://doi.org/10.1063/5.0179278). J. Chem. Phys. **160**, 044101 (2024).

3. V. Bach. [Accuracy of mean field approximations for atoms and molecules](https://scispace.com/pdf/accuracy-of-mean-field-approximations-for-atoms-and-1fmarh39dr.pdf#page=3). Commun. Math. Phys. **155**, 295–310 (1993).

4. V. Bach, H. K. Knörr, E. Menge. [Fermion correlation inequalities derived from G- and P-conditions](https://arxiv.org/abs/1203.3086). arXiv:1203.3086, Theorem 4.1.

5. C. Fefferman, L. Seco. [Aperiodicity of the Hamiltonian flow in the Thomas–Fermi potential](https://doi.org/10.4171/RMI/142). Rev. Mat. Iberoam. **9**, 409–551 (1993).

6. S. Fournais, M. Hoffmann-Ostenhof, T. Hoffmann-Ostenhof, T. Ø. Sørensen. [Analyticity of the density of electronic wavefunctions](https://arxiv.org/abs/math-ph/0211075). arXiv:math-ph/0211075. [Positivity and lower bounds to the decay of the atomic one-electron density](https://arxiv.org/abs/math-ph/0608022). arXiv:math-ph/0608022.

7. OpenAI. [Uniform excess charge for Coulomb molecules and the outer radius of neutral atoms](https://github.com/openai/math/tree/main/preprints/Uniform-excess-charge-for-Coulomb-molecules-and-the-outer-radius-of-neutral-atoms-September-24-2026). Preprint (2026), §3.

8. J. P. Perdew, K. Burke, M. Ernzerhof. [Generalized gradient approximation made simple](https://doi.org/10.1103/PhysRevLett.77.3865). Phys. Rev. Lett. **77**, 3865–3868 (1996).

9. J. P. Perdew, A. Ruzsinszky, G. I. Csonka, O. A. Vydrov, G. E. Scuseria, L. A. Constantin, X. Zhou, K. Burke. [Restoring the density-gradient expansion for exchange in solids and surfaces](https://doi.org/10.1103/PhysRevLett.100.136406). Phys. Rev. Lett. **100**, 136406 (2008).

10. A. Vela, J. C. Pacheco-Kato, J. L. Gázquez, J. M. del Campo, S. B. Trickey. [Improved constraint satisfaction in a simple generalized gradient approximation exchange functional](https://doi.org/10.1063/1.3701132). J. Chem. Phys. **136**, 144115 (2012).

11. G. K. H. Madsen. [Functional form of the generalized gradient approximation for exchange](https://doi.org/10.1103/PhysRevB.75.195108). Phys. Rev. B **75**, 195108 (2007).

12. J. Tao, V. N. Staroverov, G. E. Scuseria, J. P. Perdew. [Exact-exchange energy density in the gauge of a semilocal density-functional approximation](https://doi.org/10.1103/PhysRevA.77.012509). Phys. Rev. A **77**, 012509 (2008).

13. L. Goerigk, A. Hansen, C. Bauer, S. Ehrlich, A. Najibi, S. Grimme. [The GMTKN55 database for general main group thermochemistry, kinetics and noncovalent interactions](https://doi.org/10.1039/C7CP04913G). Phys. Chem. Chem. Phys. **19**, 32184–32215 (2017).

## Data, code and disclosure

The [project repository](https://github.com/sunyrain/Large-Z-Exchange) contains the chapter sources, a formalization guide and reproducible calculations. The public [Zenodo record](https://doi.org/10.5281/zenodo.25234849) identifies the first deposit. The manuscript and original project materials are available under CC BY 4.0. Third-party data retain their own attribution.

**Use of large language models (LLMs).** OpenAI Codex assisted with the analytic arguments in O, R, B1, B2 and B3, the smooth-density analysis, exchange-functional design, numerical tests, Lean proofs, writing, typesetting, figures, documentation and deposit metadata. Independent review is pending.
