# Fixed-density exchange on growing nuclear balls

**Jiangjie Qiu · 28 December 2026 · Fourth working addendum · Independent mathematical review pending**

[English preprint](Constrained-Nuclear-Bridge.pdf) · [TeX](Constrained-Nuclear-Bridge.tex) · [中文导读和审读清单](固定密度交换-中文导读.md)

This supplement concerns a fixed nucleus, a nonrelativistic neutral atom and two spins. Nuclear coordinates use length $Z^{-1}$ Bohr and energy $Z^2$ Hartree. The integrated Fock defect in the paper must be multiplied by $Z$ for its physical magnitude. The positive magnitude convention in (2) is used throughout. OpenAI Codex assisted with derivations, verification code and typesetting.

[Earlier notes and dependencies](../README.md) · [Coulomb calculation](../Pointwise-Coulomb-Exchange.pdf) · [Fermi-surface cancellation](../Fermi-Surface-Transfer.pdf)

## Results to check

* **Theorem 1** compares any one-body kinetic minimizer at an interacting ground-state density with the physical one-body matrix. It includes every matrix meeting (1). With $R=Z^p$ in nuclear coordinates, sufficient powers for convergence are $p<2/9$ for absolute $L^1$, $p<1/3$ for every sharp ball, and $p<2/3$ for Lipschitz profiles or the mean absolute error over sharp radii $sR$, $1\le s\le2$. The bound includes the second exchange endpoint everywhere.
* **Theorem 4** compares with the Pauli–Hartree negative projection even at different densities. Each expression uses its own LDA. The global one-body input is the energy excess (12). It follows here for approximate neutral ground states with an energy allowance of order $Z^{5/3}$ Hartree.
* **Theorem 5** constructs a kinetic-minimizing determinant mixture with the prescribed one-body matrix, for which the actual pair defect inherits the comparison. Equations (54) and (56) supply sufficient conditions for other ensembles. The minimum of repulsion over the kinetic face requires separate control.
* **Proposition 6** gives examples with disconnected model densities that minimize both constrained objectives. Absolute row sums of the occupation covariances can exceed the marginal variances by the factor $2N-1$. The same occupations admit a negative-correlation rounding that has strictly higher repulsion.

The direct Coulomb calculation uses radii through $Z^{4/9}$. The extended argument covers $Z^{2/3}(1+\log Z)^{-32}$ for the comparison with the physical matrix or Hartree projection. The larger range alone does not calculate the Coulomb coefficient of either matrix on the full range. The pure Coulomb consequences in Section 2 use the earlier working estimates (6) and (7). This work does not establish the total atomic coefficient $17/(108\pi^2)$.

## Analytical dependencies

The direct argument uses the diagonal, separated-row, ball-restriction and differential estimates in the 28 December working addenda *Pointwise exchange of the filled Coulomb spectrum* and *Fermi-surface cancellation on growing nuclear shells*. Section 7 includes a weaker version that bypasses the finer concentric window. The main window estimate uses [Near-nuclear spectral windows and the Kepler finite part](https://github.com/sunyrain/Large-Z-Exchange/tree/487f78f64e0a5b5b74e93b79e03a07824d7abffe/research/2026-12-25). Section 4 specifies the treatment of a constant chemical-potential shift. The larger-radius argument uses only the smooth, short-time ingredients from Chapter B1 of the [17 December manuscript](https://doi.org/10.5281/zenodo.25314882), as listed in Section 8. The numerical checks are independent of these files.

## Reproduce the checks

Use Python 3.10 or newer with NumPy ≥1.24, SciPy ≥1.10 and SymPy ≥1.12. The reference run used NumPy 1.26.4, SciPy 1.13.1 and SymPy 1.14.0. Both programs use one CPU thread and operate offline. Keep the CSV files with the scripts. From this folder run

~~~sh
python -B check_bridge.py
python -B check_hartree.py
~~~

To generate fresh CSV files in the same directory, append `--write` to the corresponding command. The default checks leave the supplied tables unchanged. Keep Python assertions enabled.

| Program | What is checked | Supplied output |
| --- | --- | --- |
| [check_bridge.py](check_bridge.py) | Scale algebra, radial factorization, finite complex spectral examples, exact rational occupation rounding and all 66,194 distinct-site configurations for $N=2,\ldots,9$ | [polygon.csv](polygon.csv) · [bridge.log](bridge.log) |
| [check_hartree.py](check_hartree.py) | Finite radial Pauli–Hartree optimization and three local field approximations for seven charges, four grids per charge | [hartree.csv](hartree.csv) · [hartree.log](hartree.log) |

The radial calculation uses a trace cap of $Z$, so the reference trace may be smaller. It compares a constant, a harmonic field and the local initial-value equation (40). The largest observed absolute discrete linearization gap was below $2.55\times10^{-10}$. This is an optimization diagnostic on a discretization. The finite charges do not satisfy the proof's asymptotic logarithmic cutoff. Mesh and box checks are reported separately. None of the numerical checks certifies a uniform spectral estimate or the constrained minimum in an atomic density.

## Build the PDF

Use an up-to-date TeX installation with XeLaTeX, Latin Modern and the packages named in the preamble. Run the following command three times, or until all cross-references are stable. A separate build directory is optional.

~~~sh
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error Constrained-Nuclear-Bridge.tex
~~~

The bibliography is embedded. No source tree, shell escape or bibliography service is required.
