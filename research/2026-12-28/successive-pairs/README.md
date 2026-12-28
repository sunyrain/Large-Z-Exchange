# Local exchange at the successive constrained minimum

**Jiangjie Qiu · 28 December 2026 · Conditional research supplement · Independent mathematical review pending**

[21-page manuscript](Successive-Pair-Transfer.pdf) · [LaTeX](Successive-Pair-Transfer.tex) · [中文导读](有序对与两次极小值.md) · [Finite audit](check_successive.py) · [Run log](check_successive.log)

For a fixed-nucleus neutral atom, take the spin-summed density of any interacting ground-state ensemble. Minimize kinetic energy at that density and then minimize the pair repulsion among all kinetic minimizers. The paper studies the spin-summed ordered pair density of **any ensemble attaining these two minima**. There is no assumption that the determinant mixture used for comparison attains the second minimum. The interacting pair law at physical coupling is a different object.

Lengths are in nuclear units of $Z^{-1}$ Bohr. The defect is the **positive** magnitude of exchange less the local density approximation at the same density. Its integral has to be multiplied by $Z$ to give Hartree. The second exchange coordinate ranges over all space.

## Statements and conditions

Write $e=Z^{-1/3-\sigma}$ for the particle and hole energy allowance in units of $Z^2$ Hartree, with $0\le\sigma\le1/18$, and $R_*=e^{-2/3}$. The power gains below depend on the estimates in the paper.

| Comparison | Nuclear radius | Hypotheses |
|---|---|---|
| Ordered pairs versus the averaged matrix of the selected ensemble, integrated absolute error | Through $R_*$ | Active-space estimate (11), energy (16), hydrogenic diagonals (17), averaging and rounding |
| Ordered pairs versus the filled two-spin hydrogen projector, signed integral on every sharp ball | Through $R_*$ | The same inputs and the earlier [sharp ball](../bridge/Constrained-Nuclear-Bridge.pdf) and [ground-state](../Fermi-Surface-Transfer.pdf) estimates |
| Ordered pairs versus the hydrogen projector, integrated absolute error | All $Z^p$ with fixed $0\le p<2/9+2\sigma/3$ | First row plus the local hydrogenic kernel bound in [Section 4 of the Coulomb paper](../Pointwise-Coulomb-Exchange.pdf) |

At $R=Z^{2/9}$ the signed integral is $7\log Z/(108\pi^2)+C_{\rm H}+O(Z^{-\delta})$ for some $\delta>0$. This uses the earlier [Coulomb expansion](../Pointwise-Coulomb-Exchange.pdf). The integrated absolute comparison with hydrogen on this same ball uses **positive** $\sigma$ in (16).

For $\sigma=0$, (16) is the coarse Hartree budget. A positive $\sigma$ uses the Thomas–Fermi estimate in [N, Section 12](../../Nonradial-Exchange.tex#L977-L984). Both versions still require the separate active-space estimate (11) from [N, Section 13](../../Nonradial-Exchange.tex#L1081-L1123), with the variations, exceptional sets and spectral savings used there. No independent verification of those earlier analytic inputs is claimed. The main new comparison keeps the given minimizing pair law and improves the core range of [D, Section 3](../../Local-Exchange.tex). It does not give a pointwise formula or the exchange coefficient of the whole atom.

## Main steps to check

1. Sections 2–4 establish variance and mixed estimates in a fixed particle sector. Section 5 treats remote balls by averaging over a single family of balls containing the test region.
2. Section 6 converts (11) into a bound on the retained and discarded balls. The second minimum enters through the sign of the integrated deficit, using fixed-count determinant rounding.
3. Sections 7–8 split each hole amplitude into energy groups before taking norms. Anticommutation lets the smaller energy label pay a trace and the larger label pay its share of the energy. At a tie in the last group, the trace is confined to the high-occupation sector. The resulting cost is $O((1+\log Z)eR^{3/2})$.
4. Section 9 is a separate proof for a one-body matrix with the energy allowance. It includes the high positive spectral tail and the unrestricted exchange coordinate. Section 10 explains the endpoint difference between the two types of comparison.

## Reproduction

The recorded run used Python 3.12.10 and NumPy 1.26.4. Run these commands here, without optimization flags. Run pdfLaTeX three times for stable citations and PDF outlines.

~~~sh
python -I -B check_successive.py
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode Successive-Pair-Transfer.tex
~~~

The script checks the scale exponents using fractions. For exterior-algebra tests it computes ordered counts via unitary minors and uses creation and annihilation maps for the independent calculation. It covers 56 ensembles, 896 choices of weights and compression, 7,168 ordered pairs of energy groups and 5,096 scalar or array identities. Floating-point tests use absolute tolerance $4\cdot10^{-10}$. They check finite identities and inequalities, with no numerical inference about the atomic limit.

OpenAI Codex assisted with derivations, verification and typesetting. [Back to the research collection](../README.md).
