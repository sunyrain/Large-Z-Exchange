# Guide to the exchange correction

[Preprint](../Large-Z-Exchange.pdf) · [Proofs in Lean](../lean/README.md) · [Reproduction guide](../docs/README.md)

[The main theorem](../source/en/opening.md) concerns exact exchange minus local density exchange at the same spherical ensemble density. The paper works with a positive exchange magnitude during the calculation. This accounts for the minus sign in the final coefficient.

| Step | What must be shown | Where to read |
| --- | --- | --- |
| (B) | Compute the logarithmic correction for the neutral Thomas–Fermi spectral projector. In units of Z ln Z / (108π²), the Coulomb region contributes 21 and screening contributes −4. | [Logarithmic term](../source/en/local.md), [inner annuli](../source/en/core.md), [Kepler integral](../source/en/kepler.md) |
| (T) | Bound the change when the projector is replaced by the one-body matrix of a kinetic-energy minimizer at the prescribed density. | [Spectral excess](../source/en/energy.md) through [first-order cancellation](../source/en/linear.md) |
| (G) | Bound the remaining correction for the ensemble. | [Radial equations](../source/en/radial.md) through [ensemble correction](../source/en/merge.md) |

The [conclusion](../source/en/finish.md) combines these estimates. The Lean project checks the deduction of (I) under all three hypotheses. The proofs of the analytic estimates in the manuscript still require independent review. The [axiom audit](../lean/checks.txt) lists the formal results.

## Checking the analytic estimates

* [B1, Section 4](../source/en/local.md#4-a-uniform-short-time-formula-on-two-distance-scales) treats the time principal value before stationary phase. The critical actions are constant in the Jacobi distance variables. Only the smooth parametrix is differentiated.
* [B1, Section 7](../source/en/local.md#71-resolvent-comparison-with-a-remote-singularity) gives the nested resolvent argument and the upgrade from local operator bounds to kernel estimates. The exterior scaling in B2 uses no global bound on the strength of the Coulomb pole.
* [B2, Section 3.3](../source/en/core.md#33-finite-order-quantum-estimates) bounds the truncated commutator and the symmetric product error. The choice of the small exponent comes after counting the finitely many derivative losses.
* [B2, Section 5](../source/en/core.md#5-a-two-time-trace-formula-beyond-a-fixed-distance) first fixes the distance and time cutoffs. It then takes the joint limit at fixed angular exclusion, removes the exclusion and finally removes the long-time cutoff. The pure Coulomb calculation uses localized Hilbert–Schmidt products.
* [O, Section 1](../source/en/outer.md#1-radial-weight-and-spectral-tools) and [R, Section 3](../source/en/radial.md#3-a-common-potential-from-fixed-density-variations) discuss uniformity in the coupling and variations of countably many columns, respectively.
