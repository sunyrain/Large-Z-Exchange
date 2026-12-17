# Testing a large-Z exchange ansatz

This design and test panel were chosen before running the atom and molecule comparisons. This is a local study plan, without an external registration or a claim of priority. All energies are nonrelativistic and in Hartree unless indicated. No atom or molecule in the panel other than hydrogen determines a parameter.

## Design

Use the spin-unpolarized Dirac energy density times an enhancement factor. Write \(p=s^2\), \(t=\mu p/\kappa\), and take \(\kappa=0.804\) as in PBE.

\[
 F(p)=1+\kappa\left(1-\frac{1}{1+t+b t^2}\right).
\]

The candidate **LZ17-H** uses \(\mu=17/81\). An exact integral on the one-electron hydrogen density determines \(b\). The spin-scaling prescription evaluates the unpolarized functional on each doubled spin density and averages the two energies. This one energy condition does not enforce the exact hydrogen potential or one-electron self-interaction cancellation for other densities. The shape and saturation are modeling choices. The 17 comes from matching the proposed logarithmic coefficient on a smooth Thomas–Fermi reference. It is neither a derivation of a universal functional nor a proof about true shell-resolved densities.

Use the following controls to distinguish the choice of slope from the hydrogen constraint.

| Slope | No curvature correction | Hydrogen constraint |
| --- | --- | --- |
| \(10/81\) | PBEsol exchange | GE2-H |
| \(17/81\) | LZ17 | LZ17-H |
| \(0.2195149727645171\) | PBE exchange | PBE-H |

LDA supplies the common local reference. The labels denote exchange alone. Only the first row has the conventional second-order gradient coefficient. A bounded GGA cannot reproduce every exact exchange condition. The PBE saturation bound does not impose the tighter two-electron bound.

## Independent comparisons

1. Confirm analytic density and spin scaling, uniform density, the bound, both first partial derivatives, hydrogen normalization, and agreement of the controls with Libxc. Report an independent Gaussian one-electron density as a stress test.
2. On the smooth neutral TF profile, evaluate the logarithmic slope and constant by direct quadrature. On the occupied orbitals of the screened TF potential, compare with the same-density Fock integral. Treat these as distinct tests.
3. Use closed-shell neutral He, Be, Ne, Mg, Ar, Ca, Zn and Kr. Also compute H2, LiH, CH4, NH3, H2O, HF, N2, CO, F2, CO2, SiH4 and HCl, plus their constituent neutral atoms. Use fixed approximate geometries, a single all-electron def2-TZVP orbital basis and an atom-centered numerical integration grid. Use an unrestricted determinant for open shells. Compute nonlocal exchange by contracting the Hartree–Fock exchange matrix with that same determinant. Evaluate all local approximations on its spin densities.
4. Report absolute errors for the eight closed-shell atoms and twelve molecules separately. For the latter give the signed errors and mean absolute error in the exchange contribution to atomization (sum over atoms minus molecule). Atomic references and molecules use the same basis family. These are differences of exchange energies. No measured atomization energy enters the score.
5. Check sensitivity to grid and basis. Exercise the potential in self-consistent calculations. Use the same correlation model when comparing exchange variants and keep these results separate from the frozen-orbital study. Retain unfavorable outcomes and label any additional comparisons exploratory.

The decisive diagnostic for a possible chemistry application is the **difference** score against PBE and the hydrogen-matched controls. Absolute atomic errors can conceal cancellation. A model whose large-Z slope is imposed cannot use that slope as independent validation.

## Background

- [Perdew, Burke and Ernzerhof, 1996](https://doi.org/10.1103/PhysRevLett.77.3865), PBE exchange and spin scaling.
- [Perdew et al., 2008](https://doi.org/10.1103/PhysRevLett.100.136406), the restored gradient expansion in PBEsol.
- [Argaman et al., 2022](https://doi.org/10.1103/PhysRevLett.129.153001) and [Redd et al., 2024](https://doi.org/10.1063/5.0179278), the logarithmic correction, finite-charge fits and atomic shell structure.
- [Perdew et al., 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4311813/), limits on two-electron enhancement factors.

OpenAI Codex assisted with the design, analysis, implementation and testing. Independent assessment is pending.

## Exploratory follow-up after the first comparison

Hydrogen calibration reduced the PBE atomization-exchange error on the original panel but overcorrected absolute molecular exchange. The uncalibrated slope change alone did not help. We therefore test a kinetic-energy-dependent interpolation, with no additional fitted parameter. For each slope, mix the two factors in its row with the weight \(z=\tau_W/\tau\) on the calibrated factor and \(1-z\) on the plain factor. Use \(\tau_W=|\nabla n|^2/(8n)\) and the positive orbital kinetic energy density for real orbitals. This familiar [iso-orbital indicator](https://doi.org/10.1103/PhysRevLett.91.146401) equals one for a single spatial orbital away from stationary points. It attenuates the calibration correction in many-orbital regions. Test all three slopes again and retain the original panel. No parameter is adjusted to its results.

Additional molecules chosen before testing the interpolation are acetylene, ethylene, ethane, hydrogen cyanide, hydrogen peroxide, nitrous oxide, fluoromethane, dichlorine, boron trifluoride, phosphine, hydrogen sulfide and sulfur dioxide. These form a separate transfer test on approximate geometries. Atomic fragments can overlap the first panel. Total-energy tests use separate reference data or explicitly labeled numerical stress tests.

## Transfer tests selected after the W4-11 triple-zeta comparison

We keep all slopes and hydrogen constraints fixed. The original W4-11 basis check repeats the five leading comparisons with def2-QZVP and grid level 4. Three additional standard controls use the original triple-zeta setup. RPBE and the PBE-alpha factor with alpha two both use PBE correlation. The latter coincides with the rational form at the PBE slope and \(b=1/4\). The separate r²SCAN comparison changes both exchange and correlation.

To test transfer beyond atomization, use every listed G2RC reaction, BH76 barrier and SIE4x4 dissociation in GMTKN55, preserving forward, reverse and symmetric entries. The basis is def2-TZVPD to accommodate anions, with grid level 3 and the same Coulomb fit. Compare PBE, LZ17, LZ17-H, PBE-H, LZ17-tau and the three controls above. Report signed bias, absolute and root mean square errors within each set. The cases share fragments, so case counts are descriptive. No parameter of the candidates is adjusted on any of these sets.

## Force and bond-length checks

The first BH76 results motivated a tighter grid and a PBE-slope kinetic interpolation. Repeat all 76 barriers on grid level 5 at the same basis for PBE, the two hydrogen-calibrated GGAs, their two kinetic variants, RPBE and r²SCAN. Use the same correlation conventions as above.

For an application that actually uses forces, select H2, HF, N2, CO, OH, F2, LiH and HCl. At an off-equilibrium separation compare the analytic bond derivative including the numerical grid response with a central finite difference of fully relaxed energies. Find a nearby stationary point of the self-consistent energy with a scalar root search on that derivative. Check its curvature and compare the separations with tabulated spectroscopic equilibrium lengths. Use def2-TZVP, level 4 grids and direct Coulomb integrals. Test PBE, LZ17-H, PBE-H, LZ17-tau, PBE-tau and r²SCAN. This is exploratory. Several species overlap the energy tests. Reference lengths are used for scoring only.

## Further sampling of charge

The seven points between 32768 and 262144 gave a total slope of 17.747 with a less stable exterior contribution. To test sensitivity to charge selection, keep these endpoints as the domain and divide the range \(32\le Z^{1/3}\le64\) into 16 intervals of equal width. In interval \(i=0,\ldots,15\), use the fractional part of \((i+1)(\sqrt5-1)/2\) as the relative location and round the resulting charge to the nearest integer. This prescription makes no use of occupations or exchange energies. Keep every point, resolve the occupied vector on finer grids, and use the same radial partition and three-grid extrapolation as for the seven original charges. Fit the 16 new charges separately with an intercept. The two samplings probe a common finite range. Neither extrapolates the fitted slope to infinite charge.
