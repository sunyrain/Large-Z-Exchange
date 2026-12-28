# A moving Coulomb threshold in the atomic core

**Jiangjie Qiu · 28 December 2026 · Fifth working addendum · Independent mathematical review pending**

[English preprint](Shifted-Coulomb-Shells.pdf) · [TeX source](Shifted-Coulomb-Shells.tex) · [中文导读和审读清单](移动阈值-中文导读.md)

The constant part of a screening potential removes complete hydrogenic shells. Its size can exceed the local semiclassical parameter. Locating the edge at the half integer in the principal quantum number, then estimating the spatial variation separately, extends the comparison with the unscreened Coulomb coefficient. OpenAI Codex assisted with derivations, verification code and typesetting.

## Results and scope

In nuclear coordinates the length unit is $Z^{-1}$ Bohr and the energy unit is $Z^2$ Hartree. The positive Fock defect in (1) subtracts the local density approximation at each matrix’s own density. Multiply its integral by $Z$ for the physical energy. Write $L=1+\log Z$ and $R_\circ=Z^{1/2}L^{-9}$.

| Result | Object and test | Conclusion |
| --- | --- | --- |
| Theorem 3 | First $N$ complete Coulomb shells with endpoint $\theta=1/[2h^2(N+1/2)^2]\le Ch^{2/3}$ | The scaled pointwise defect on a compact annulus is $7/(96\pi^3r^3)+O(h^\nu)$ for some $\nu>0$. |
| Theorem 1 | Sharp negative spectral projection for a scalar field obeying (3) and (4) | The absolute integrated difference from the pure Coulomb defect on the ball of radius $2R_\circ$ is $O(L^{-3})$. With only (3), the comparison is for Lipschitz tests and averaged radii. |
| Theorem 2 | One-body matrices of all kinetic minimizers at an interacting neutral ground-state density, including the energy allowance in the theorem | The comparison at $R_\circ$ holds for Lipschitz profiles and for the mean absolute error of sharp radial integrals over $sR_\circ$, $1\le s\le 2$. |

For a radial Lipschitz profile equal to one through unit radius and zero from radius two, (7) gives the terms $7\log Z/(48\pi^2)-21\log L/(8\pi^2)$ and the profile-dependent constant. The earlier comparison reached a radial exponent of $4/9$. The present exponent is $1/2$ with a logarithmic loss. Its ratio to the Thomas–Fermi radial exponent $2/3$ is $3/4$. This fraction describes a length on the logarithmic radius axis. The argument is asymptotic, and gives no finite-$Z$ threshold for the improvement.

For constrained minimizers the result at these radii leaves individual sharp balls and absolute spatial error open. The ordered-pair application concerns an explicitly constructed realizing mixture. The further minimization of repulsion and the total coefficient $17/(108\pi^2)$ remain open here.

## What the proof uses

The proof of Theorem 3 uses the spectral normalization, the unshifted expansion and the separated mass identity in the 28 December working addendum *Pointwise exchange of the filled Coulomb spectrum*. In particular the mass identity used in Section 5 is at the end of Section 10 there. The midpoint estimate uses an interpolating integral on negative energies. The actual negative spectrum is discrete. No expansion of the phase in $\theta/h$ is used.

The passage to a variable field uses the earlier [Fermi-surface cancellation on growing nuclear shells](../Fermi-Surface-Transfer.pdf) on the smaller ball and for local spectral estimates. The constrained application uses [Fixed-density exchange on growing nuclear balls](../bridge/README.md), especially Theorems 4 and 5. Section 9 gives a second route through shifted bands that bypasses the extended smoothing argument of that paper. It still uses the concentric estimate in [Near-nuclear spectral windows and the Kepler finite part](https://github.com/sunyrain/Large-Z-Exchange/tree/487f78f64e0a5b5b74e93b79e03a07824d7abffe/research/2026-12-25). The [17 December manuscript](https://doi.org/10.5281/zenodo.25314882) supplies the wider context.

## Reproduce the calculations

Python 3.12.10, mpmath 1.3.0, NumPy 1.26.4 and SciPy 1.13.1 were used for the supplied results. Keep Python assertions enabled. The checks run offline with the corresponding CSV beside each script. The numerical checks and PDF build need no other papers.

~~~sh
python -B check_midpoint.py
python -B check_shells.py
~~~

The default invocations compare with the tables without modifying them. Append `--write` to a command to regenerate that table. The finite checks use different representations and distinct spectral ranges.

| Program and data | Quantities tested |
| --- | --- |
| [check_midpoint.py](check_midpoint.py) · [midpoint.csv](midpoint.csv) · [midpoint.log](midpoint.log) | Omitted negative-energy tail at seven shell counts and three separations. The 80-digit calculation compares 20 and 34 interpolation terms, integrates the discrete moments by Hurwitz zeta, and checks the sign and size of the first midpoint correction. |
| [check_shells.py](check_shells.py) · [shells.csv](shells.csv) · [shells.log](shells.log) | Occupied finite projector from Laguerre functions, without continuum interpolation. Includes exact one-shell data, a positive diagonal sum, the row projection identity, and quadrature and cutoff refinement for ten shell counts. |

At $N=256$ the normalized diagonal midpoint error is $-1.35618\times10^{-8}$, against $-1.43144\times10^{-5}$ with the last occupied integer. Subtracting the signed first correction leaves $1.17\times10^{-13}$. The direct occupied-shell calculation changes by at most $7.1\times10^{-12}$ in the scaled defect under refinement. Its ratio to the leading asymptotic value at $r=1$ varies nonmonotonically from one shell count to the next. The two calculations test normalizations and finite-scale mechanisms. They supply neither interval bounds nor a uniform proof.

## Build the paper

Run this command three times from the directory containing the TeX file, or until cross-references stabilize. XeLaTeX, Latin Modern and the packages listed in the preamble are needed. The bibliography is embedded.

~~~sh
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error Shifted-Coulomb-Shells.tex
~~~
