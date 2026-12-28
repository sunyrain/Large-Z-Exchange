# The inner logarithmic interval for neutral atomic exchange

**Jiangjie Qiu · 28 December 2026 · Sixth working addendum · Independent mathematical review pending**

[English preprint](Inner-Coulomb-Interval.pdf) · [TeX source](Inner-Coulomb-Interval.tex) · [中文导读和审读清单](内层对数区间-中文导读.md)

OpenAI Codex assisted with derivations, verification code and typesetting. This supplement studies the one-body Fock functional at a neutral interacting ground-state density, including **every kinetic minimizer at that density**. The nuclear length and energy units are $Z^{-1}$ Bohr and $Z^2$ Hartree. Positive exchange magnitudes are used and the local density approximation (LDA) is evaluated at each matrix's own density. A defect integral in (1) acquires a factor $Z$ in physical units.

## Result and interpretation

Let $L=1+\log Z$. Theorem 1 gives a comparison with the filled Coulomb spectrum through $R=Z^{2/3}L^{-B}$ for every sufficiently large fixed $B$. The proof establishes the existence of a finite sufficient exponent. An explicit radius that avoids specifying this exponent is

$$
R=Z^{2/3}\exp[-(\log L)^2].
$$

The tests are bounded Lipschitz profiles on the observation scale. The result also controls the mean absolute error of sharp radial integrals at $sR$ over $1\le s\le 2$. It includes approximate ground-state ensembles within an energy allowance of order $Z^{5/3}$ Hartree. The ordered-pair application uses a particular fixed-number determinant mixture at the common density.

For a fixed radial profile $f$ equal to one through radius one and zero beyond radius two, and the explicit radius above, the result is

$$
\int f(|x|/R)d_G(x)\,dx
=\frac7{36\pi^2}\log Z-\frac7{24\pi^2}(\log L)^2
 + C_{\rm H}+\frac7{24\pi^2}\int_1^2 f(s)\frac{ds}{s}
 +O_f(L^{-3}).
$$

The second term comes from the chosen cutoff. The leading coefficient $7/(36\pi^2)=21/(108\pi^2)$ is an **inner** contribution. A region of shorter logarithmic radial length can still carry a leading correction through the Laplacian of the screening field. The total coefficient $17/(108\pi^2)$, a uniform estimate at arbitrary individual sharp radii and minimization of repulsion within the kinetic face remain unresolved here.

## Main arguments to review

| Sections | Step | What is new in this working paper |
| --- | --- | --- |
| 3–4 | From the radial Pauli–Hartree field to one smooth inner field | The local density estimate is integrated from radius zero. Matching just the nuclear value gives global field error $O(Z^{-1} L^2)$ after gluing. Ordered spectral bands control the change in a sharp projection. |
| 5–6 | Transport on a growing time interval | A weighted variational equation and the bound $\int r^{-3/2}dt\lesssim 1+\log N$ give polynomial losses in the time scale $N$. Energy and angular cutoffs are included together in a short-time trace. |
| 7–8 | Both exchange coordinates | A shrinking separation is permitted in the near calculation and in the two-time trace. Differentiation is used on local smooth amplitudes and transported classical observables after cancellation. No expansion in the field size divided by $h$ is used. |
| 9 | Choice of exponents and radial summation | The logarithmic loss is chosen after a finite list of polynomial estimates. The shell errors are summable with a vanishing remainder. |

The analytical inputs are the short-time calculations of B1 and the two-time construction of B2 in the [17 December manuscript](https://doi.org/10.5281/zenodo.25314882), the concentric window in the [25 December addendum](https://github.com/sunyrain/Large-Z-Exchange/tree/487f78f64e0a5b5b74e93b79e03a07824d7abffe/research/2026-12-25), and the 28 December working addenda [Pointwise exchange of the filled Coulomb spectrum](../Pointwise-Coulomb-Exchange.pdf), [Fermi-surface cancellation on growing nuclear shells](../Fermi-Surface-Transfer.pdf) and [Fixed-density exchange on growing nuclear balls](../bridge/README.md). Section 2 lists the exact atomic inputs. The [moving-threshold result of the fifth addendum](../shifted-edges/README.md) is a comparison point. This proof does not assume the value of the total coefficient or use the evaluation in Chapter B3.

## Reproduce the finite checks

The calculations use Python, NumPy and SciPy. The reference versions were 3.12.10, 1.26.4 and 1.13.1, respectively. Both programs are self-contained, set linear algebra thread counts to one, and operate offline with the supplied CSVs. Leave assertions enabled.

~~~sh
python -B check_origin.py
python -B check_transport.py
~~~

The default runs check the tables in place without modifying them. Append `--write` to the corresponding command to regenerate the CSVs.

| Program | Data and console output | Test |
| --- | --- | --- |
| [check_origin.py](check_origin.py) | [origin.csv](origin.csv) · [origin.log](origin.log) | 28 radial Hartree discretizations with a trace cap, an origin-based field approximation through $D=Z^{7/12}$, and an independent quadrature of the Volterra equation |
| [check_transport.py](check_transport.py) | [flights.csv](flights.csv) · [free_trace.csv](free_trace.csv) · [transport.log](transport.log) | Seven near-collision orbits, parameter derivatives, and 18 Fourier calculations testing the one-spin trace normalization |

The radial optimizer is reused from the fourth addendum. The field initialization and the checks of its integral equation are new. At $Z=2000$ the maximum scaled error on the reference observation grid is about $4.33$ for the constant and $0.449$ for the variable approximation. The free trace is checked against an exact Gaussian integral and a separate time integral. These finite diagnostics do not certify the operator estimates, the sufficient power $B$ or the analytical input papers. The asymptotic logarithmic cutoff is outside the range of these finite charges.

## Build the preprint

Use XeLaTeX, Latin Modern and the packages listed in the preamble. The bibliography is embedded. From this directory run the command three times or until cross-references stabilize.

~~~sh
xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error Inner-Coulomb-Interval.tex
~~~

Neither the checks nor the PDF build requires any files from the other papers.
