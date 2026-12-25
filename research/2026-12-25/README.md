# Near-nuclear spectral windows and the Kepler finite part

**Jiangjie Qiu · Department of Chemical Engineering, Tsinghua University · 25 December 2026**

[Addendum (PDF, 13 pages)](Coulomb-Windows-and-Kepler.pdf) · [LaTeX source](Coulomb-Windows-and-Kepler.tex) · [Verification program](check_addendum.py)

This is an English preprint awaiting independent mathematical review. It supplements [version 2 of the large-$Z$ exchange preprint](https://doi.org/10.5281/zenodo.25314882). That DOI identifies the parent manuscript. The addendum and its numerical checks are self-contained.

## What the addendum establishes under its stated assumptions

| Sections | Result | Scope |
| --- | --- | --- |
| 1–3 | The local mass of a narrow spectral window is at most a constant times $Zb(b/R)^{3/2}$. | A one-spin radial Hamiltonian with global Coulomb size control and the near-nuclear potential and derivative bounds in (1). The window has half-width at most $C_1\sqrt Z R^{-3/2}$. The bound covers balls, annuli and continuous spectrum. |
| 4–6 | Negative hydrogenic shells attain this order. Formula (8) separates the shift in the first integer shell from the correction for the finite window width. | Pure Coulomb potential, $Y=ZR\ge X=Zb\to\infty$, annulus $b\le r\le2b$. Terms below the relative $O(X^{-1})$ error are not resolved. |
| 7–9 | After leading subtraction, the parameter and distance cutoffs have expansions $7/96-\epsilon^2/144+O(\epsilon^4)$ and $1/16-71\epsilon^2/3840+O(\epsilon^4)$. | Classical, positive-time, zero-energy Kepler trajectories. Section 7 also gives the corresponding smooth distance cutoff. |
| 10–11 | A bounded self-adjoint perturbation of norm at most $\delta$ changes the locally compressed negative spectral projector by $O(\delta L^{5/2}(1+\log(1/(\delta L))))$ in trace norm. | In nuclear units the reference satisfies (1), $1\le L\le\beta R$, and $R^{-3/2}\le\delta\le1/L$. The perturbation can be nonradial. |

The addendum does not verify the proposed atomic coefficient $17/(108\pi^2)$, a many-electron transfer, or finite-charge Thomas–Fermi fits. The numerical tests concern shell and trajectory formulas. They cannot verify uniform operator estimates.

## Relation to the earlier work

The parent preprint uses the power $1/4$ in Chapter W, (V). Its Chapter B3 already evaluates the distance constant $1/16$ and gives the combined Coulomb coefficient $7/96$. The [20 December working papers](https://github.com/sunyrain/Large-Z-Exchange/tree/155a799aad88b35e7007dfba943cfa966a8d82a8/research) supply additional context.

- [Nuclear-State](https://github.com/sunyrain/Large-Z-Exchange/blob/155a799aad88b35e7007dfba943cfa966a8d82a8/research/Nuclear-State.tex) gives a stronger pointwise window estimate for pure hydrogen. [Nuclear-Windows](https://github.com/sunyrain/Large-Z-Exchange/blob/155a799aad88b35e7007dfba943cfa966a8d82a8/research/Nuclear-Windows.tex) uses pure hydrogenic windows and a dyadic comparison. This addendum gives a radial multiplier proof for a broader near-Coulomb reference and adapts the comparison to that class.
- [Shell-Exchange](https://github.com/sunyrain/Large-Z-Exchange/blob/155a799aad88b35e7007dfba943cfa966a8d82a8/research/Shell-Exchange.tex) and [Linear-Exchange](https://github.com/sunyrain/Large-Z-Exchange/blob/155a799aad88b35e7007dfba943cfa966a8d82a8/research/Linear-Exchange.tex) already use full-shell Laguerre kernels. The two hard-annulus corrections in (8) and the bound $O(h^{507/256}(1+|\log h|))$ for the particular growing-ball comparison of Section 13 are the refinements here.
- [Finite-Exchange](https://github.com/sunyrain/Large-Z-Exchange/blob/155a799aad88b35e7007dfba943cfa966a8d82a8/research/Finite-Exchange.tex) treats a two-sided time finite part and changes of cutoff. The addendum uses one time direction and computes the first nonconstant corrections for two sharp cutoffs.

## Reproduce the checks

Keep [hydrogen.csv](hydrogen.csv), [kepler.csv](kepler.csv) and [check_addendum.py](check_addendum.py) together. Run the following in their directory with Python 3.10 or newer. The default run reads the reference tables without modifying them. It needs only the standard library and no network access.

```sh
python -I -S -B check_addendum.py
```

Use `python3` if that is the name of your interpreter. To replace both reference tables with a fresh calculation, run `python -I -S -B check_addendum.py --write`. The program checks identities, quadrature refinement and residuals in both modes.

| Check | Reference run |
| --- | ---: |
| Largest relative discrepancy among three shell formulas at 520 pairs | $1.89\times10^{-14}$ |
| Finite groups of hydrogenic shells | 16 rows |
| Largest magnitude of the scaled residual in Section 12 | 0.16225127 |
| Kepler cutoff pairs | 7 rows |
| Largest change from quadrature order 24 to 40 | $1.818\times10^{-18}$ |

The hydrogen calculation integrates positive sums of squared Laguerre functions for $N\le n<2N$ with 64 and 96 Gauss–Legendre nodes. The lower endpoint is occupied and the upper endpoint is excluded. Both enter the asymptotic subtraction. The columns ending in `_mass` are in the same units as `mass`. The last two columns are $X(M-A-B-C)/A$ and $2t^3(M-A-B)+(t/U)^3$ in the notation of Section 12.

The Kepler calculation works in the original trajectory variables after a single angular substitution. It uses 44-digit decimal arithmetic for the integrals. The `parameter` and `distance` columns have the principal divergence removed. The `_second` columns subtract the constant and divide by $\epsilon^2$. The `_after_second` columns subtract the constant and the predicted quadratic term from the corresponding finite integral. Finite refinement gaps are numerical diagnostics, without interval certification.

## Rebuild the PDF

A standard XeLaTeX installation with Latin Modern fonts and the packages listed in the source is sufficient. Run twice to populate the PDF bookmarks.

```sh
xelatex -no-shell-escape -halt-on-error Coulomb-Windows-and-Kepler.tex
xelatex -no-shell-escape -halt-on-error Coulomb-Windows-and-Kepler.tex
```

© 2026 Jiangjie Qiu. The text, original code and tables are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). OpenAI Codex assisted with the derivations, verification code, numerical checks and typesetting.
