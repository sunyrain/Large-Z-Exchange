# A spatial limit for atomic exchange and an exterior obstruction

Jiangjie Qiu · 28 December 2026 · Seventh working addendum

[English manuscript](Spatial-Exchange-Limit.pdf) · [TeX source](Spatial-Exchange-Limit.tex) · [中文导读](交换空间极限-中文导读.md)

Research preprint awaiting independent mathematical review. OpenAI Codex assisted with the derivations, code, numerical checks and typesetting.

## Main questions

The observable is the positive one-body Fock exchange magnitude minus LDA at the matrix's own spin-summed density. The spatial test acts on one electron. Its partner ranges over all space. The paper uses two spins, Hartree units, natural logarithms, and Thomas–Fermi coordinates $s=Z^{1/3}x$.

Write $H$ for the neutral Thomas–Fermi reference, $Q$ for its negative projection, $E=\operatorname{Tr}H(G-Q)$ for the spectral excess, and $L=1+\log Z$.

| Question | Sufficient input | Where to look |
|---|---|---|
| What does a compact Lipschitz test see? | $E=o(Z^{5/3}/L)$ | Theorem 1 and equation (26) |
| Can one window capture both terms? | In addition, $A\to\infty$, $Z^{-1/3}A\to0$, $LEA^2/Z^{5/3}\to0$ | Theorem 1 |
| Can we integrate over all space? | A capped signed moment and the bounds of Theorem 5, or the stronger global condition (33) with the particle-number allowance | Sections 6–8 |
| Can a kinetic minimizer be tested using exterior density information? | The global excess, (42) and (43) for the radial density | Theorem 6 |
| Can we use a sharp ball or a Hölder test? | $E=o(Z^{4/3}L^2)$ for a fixed ball, $E=o(Z^{1+2\beta/3}L^2)$ for compact $C^{0,\beta}$, $0<\beta<1$ | Theorem 8 and Proposition 9 |

After multiplication by $108\pi^2/(Z\log Z)$, the limit against compact Lipschitz tests is $21\delta_0-4\tau(s)\,ds$, with $\int\tau=1$. The coefficient $17$ follows for the expanding cutoff. Theorem 5 gives a separate route for the all-space integral. Its single additional moment uses $m=\min(|x|,Z^{-1/6}L^{-3/2})$ and the upper bound

$$
\mathcal D_m(G)-\frac12\int n_G|\nabla m|^2\le o(Z/L).
$$

Subtracting the written localization term is essential to this formulation. The terminal particle estimate is proved in Section 7.

## Assumptions and limits of the results

* Section 8 invokes Chapter E and the physical-matrix part of (O15) or (O1) of the [17 December manuscript](https://doi.org/10.5281/zenodo.25314882). It does not reprove those physical estimates. The spatial statement uses the global input alone. The moment supplies the exterior control needed for the total.
* Section 9 gives an alternative exterior condition on the density for kinetic minimizers, with no verification of that condition for physical atoms.
* The proof uses the fixed-potential result in B1 and earlier work on the [narrow window](https://github.com/sunyrain/Large-Z-Exchange/tree/487f78f64e0a5b5b74e93b79e03a07824d7abffe/research/2026-12-25), the filled Coulomb kernel, Fermi-surface cancellation and the inner interval. The exact source sections are listed in the manuscript. This is a new working addendum to earlier preprints.
* Proposition 3 uses two distinct spherical model densities of mass $Z$. Proposition 7 keeps the same density at the expense of spherical symmetry and allows an integer trace $Z+O(Z^{2/3})$. Proposition 9 concerns radial Pauli contractions and test regularity. None is a physical atomic counterexample.
* The paper concerns the one-body functional only. The second, repulsion-minimizing step at zero coupling requires an ordered-pair estimate.

## Offline checks

The three checks run independently of the repository and of any network service. Keep each script next to its corresponding CSV file. Leave assertions enabled. The recorded run used Python 3.12.10, NumPy 1.26.4 and SciPy 1.13.1.

```text
python -B check_spatial.py
python -B check_transport.py
python -B check_obstruction.py
```

| Script | Files | Scope |
|---|---|---|
| `check_spatial.py` | [Table](spatial.csv), [log](spatial.log) | Neutral screening equation, two ways of integrating the smooth mass, and 80 noncommuting matrix checks |
| `check_transport.py` | [Table](transport.csv), [log](transport.log) | Dirichlet localization, a radial map with a flat interval, the kinetic product formula, the first-variation cancellation, a two-ball spin check and an inward layer |
| `check_obstruction.py` | [Table](obstruction.csv), [log](obstruction.log) | Angular trial shells, multipole expansion, exact power arithmetic and two quadrature orders |

Each default run checks the supplied rows numerically. The optional `--write` flag regenerates the corresponding table in place. The scripts set the numerical libraries to one thread. Roundoff and refinement differences can vary across installations. These finite calculations test identities and examples. They provide no proof of asymptotic convergence or experimental determination of an atomic coefficient.

## Build the manuscript

Use XeLaTeX with the packages in the source. Create a directory named `build` and run the following command three times, or until the references are stable.

```text
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory=build Spatial-Exchange-Limit.tex
```

The bibliography is embedded. The resulting PDF is in `build`.
