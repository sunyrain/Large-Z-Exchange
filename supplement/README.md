# Guide to the exchange correction

[Preprint](../Large-Z-Exchange.pdf) · [Proofs in Lean](../lean/README.md) · [Reproduction guide](../docs/README.md)

[The main theorem](../source/en/opening.md) concerns exact exchange minus local density exchange at the same spherical ensemble density. The paper works with a positive exchange magnitude during the calculation. This accounts for the minus sign in the final coefficient.

| Step | What must be shown | Where to read |
| --- | --- | --- |
| (B) | Compute the logarithmic correction for the neutral Thomas–Fermi spectral projector. In units of Z ln Z / (108π²), the Coulomb region contributes 21 and screening contributes −4. | [Logarithmic term](../source/en/local.md), [inner annuli](../source/en/core.md), [Kepler integral](../source/en/kepler.md) |
| (T) | Bound the change when the projector is replaced by the one-body matrix of a kinetic-energy minimizer at the prescribed density. | [Spectral excess](../source/en/energy.md) through [first-order cancellation](../source/en/linear.md) |
| (G) | Bound the remaining correction for the ensemble. | [Radial equations](../source/en/radial.md) through [ensemble correction](../source/en/merge.md) |

The [conclusion](../source/en/finish.md) combines these estimates. The Lean project checks the deduction of (I) under all three hypotheses. The proofs of the analytic estimates in the manuscript still require independent review. The [axiom audit](../lean/checks.txt) lists the formal results.
