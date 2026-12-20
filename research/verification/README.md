# Exchange in large neutral atoms verification record

18 December 2026 · [Manuscript baseline](https://github.com/sunyrain/Large-Z-Exchange/tree/aba81e5d856e60ee17e1955f6eb0857705eee640) · [中文审读](../Review.zh-CN.md) · [Research notes](../README.md)

Three questions are separated here. The proof needs uniform asymptotic estimates. The screening calculation tests finite charges. The molecular comparison uses stored energies.

| Evidence | What was checked |
|---|---|
| [Algebra and archived data](logs/full.txt) | The chapter checks, 33 molecular mean absolute errors, finite occupation examples, 756 block cases, 632 signed double flips, 252 cell pairs and seven spin mixtures. |
| [Lean reports](logs/lean.txt) | The 51 original modules cover 403 public theorems and six private lemmas. The last eight results are the supplemental occupation-tail lemmas. |
| [Projector rerun](logs/projector.txt) and [column comparison](logs/projector-diff.txt) | The [recomputed scan](projector/summary.csv) covers 22 charges through $Z=32768$. All discrete labels and ranks agree across 3,990 radial levels. |
| [High-charge calculations](logs/high-z.txt) | The saved integrals gave 23 extrapolations, 56 regional fits and seven fourth-grid comparisons. An independent boundary-value solve and determinant signs recovered 69 raw ranks and 23 fine-grid shell vectors. Fourteen coarse ranks needed the fine-grid correction already used in the original data. |

The two high-charge samples give total slopes 17.747 and 19.130. Their differences are concentrated outside the core. No new molecular self-consistent calculation or full set of two-electron integrals above $Z=32768$ was run. The general occupation examples do not settle the atomic tail condition.

## Check the draft and the recomputed tables

~~~sh
python -B research/check_tails.py
python -B research/verification/compare_projector.py
python -B research/verification/check_high_z.py
python -B research/verification/check_high_z.py --ranks
~~~

The first command uses SymPy. The next two use the standard library. The optional rank calculation uses NumPy, SciPy and Numba from the [experiment requirements](../../experiments/requirements.txt). The comparison checks integer keys exactly and reports maximum absolute errors for continuous quantities. The [comparison script](compare_projector.py) documents the tolerances for solver residuals and extrapolation ratios.

To regenerate the seven CSV files, copy the [experiment directory](../../experiments/README.md) to a separate working directory and run `projector.py`, `projector.py --extend`, `summarize.py` and `refine.py` in that order there. Pass that directory to `compare_projector.py` as its argument. Running the generators in the archive itself would overwrite the reference data.

## Research drafts of 20 December 2026

The older logs above stop at Occupation Tails. Use the commands below to run the current [standalone audit](../audit_lean.py) and finite checks. The supplemental files have 1012 public declarations with individual axiom reports.

| Research supplement | Public declarations | Checks |
|---|---:|---|
| [Occupation tails](../Occupation-Tails.pdf) | 8 | [Blocks and flip signs](../check_tails.py) |
| [Nonradial extension](../Nonradial-Review.zh-CN.md) | 21 | [Bands and variational tests](../check_nonradial.py) |
| [Linear term](../Linear-Review.zh-CN.md) | 20 | [Shell pairs and orbit formulas](../check_linear.py) |
| [Local comparison](../Local-Review.zh-CN.md) | 11 | [Ordered pairs and cutoffs](../check_local.py) |
| [Physical Fock functional](../Sharp-Review.zh-CN.md) | 8 | [Physical field and spectral commutators](../check_sharp.py) |
| [Correlation](../Correlation-Review.zh-CN.md) | 12 | [Block variance and filled copies](../check_correlation.py) |
| [Correlation lower bound](../Lower-Review.zh-CN.md) | 11 | [Double excitations and trial energy](../check_lower.py) |
| [Pair trace and spin covariance](../Trace-Review.zh-CN.md) | 15 | [Site perturbations and proper principal minors](../check_pairtrace.py) |
| [Connected pairs](../Connected-Review.zh-CN.md) | 10 | [Pair brackets and first variations](../check_connected.py) |
| [Fixed hydrogen orbitals](../Deep-Review.zh-CN.md) | 13 | [Addition equation and joint vacancy law](../check_deep.py) |
| [Physical hole](../Hole-Review.zh-CN.md) | 14 | [Ordered fields, commutator and dipole shells](../check_hole.py) |
| [Conditional Coulomb fields](../Conditional-Review.zh-CN.md) | 20 | [192 signed commutations, 144 cofactor checks and dyadic sums](../check_conditional.py) |
| [First local correction](../Correction-Review.zh-CN.md) | 33 | [Two finite Fock laws](../check_correction.py) and [530 integral subdivisions](../check_displacements.py) |
| [The local state beyond its one-body matrix](../Fock-Review.zh-CN.md) | 26 | [finite state, channel and sector checks](../check_fock.py) |
| [Coulomb cusps and the optimal local approximation](../Cusp-Review.zh-CN.md) | 25 | [radial, spin and Schur complement checks](../check_cusp.py) |
| [Finite orbital approximations on a nuclear ball](../Mode-Review.zh-CN.md) | 22 | [column, partial trace and positivity checks](../check_mode.py) |
| [Hydrogen occupation spectra on a nuclear ball](../Spectral-Review.zh-CN.md) | 21 | [radial normalization, moment inversion and spin checks](../check_spectral.py) |
| [The occupation tail of natural orbitals near a nucleus](../Natural-Review.zh-CN.md) | 26 | [stationarity, field and angular estimates](../check_orbitals.py) |
| [Finite measurements of the interacting atom](../Measured-Review.zh-CN.md) | 25 | [spectator columns, conditional covariances and trace deficits](../check_measured.py) |
| [Mixtures of free fermion states](../Slater-Review.zh-CN.md) | 22 | [Plücker relations, polarization and positive mixtures](../check_slater.py) |
| [The coefficient of the occupation tail](../Contact-Review.zh-CN.md) | 22 | [ordered-coordinate and lattice tests](../check_contact.py) |
| [The occupation profile beyond the filled shells](../Transition-Review.zh-CN.md) | 25 | [determinant, polynomial and endpoint tests](../check_transition.py) |
| [A cyclic trace formula for the nuclear distance](../Cyclic-Review.zh-CN.md) | 30 | [cyclic residue, Hessian and quadrature tests](../check_cyclic.py) |
| [The next term in the nuclear occupation spectrum](../Edge-Review.zh-CN.md) | 27 | [channel, equilibrium and constant checks](../check_edge.py) |
| [Matching the occupied shells to the contact spectrum](../Matching-Review.zh-CN.md) | 25 | [column selection, joint spectrum and angular checks](../check_matching.py) |
| [Changing the one-body matrix in a free mixture](../Free-Review.zh-CN.md) | 25 | [86 components, 44 sectors and 322 vacuum cancellation entries](../check_free.py) |
| [An implicit count through the last occupied shells](../Implicit-Review.zh-CN.md) | 27 | [quantile checks, 342 interpolation examples and 75 boundary calculations](../check_implicit.py) |
| [The nuclear cusp in the occupation count](../CuspCount-Review.zh-CN.md) | 24 | [resolvent, lattice and angular checks](../check_cusp_count.py) |
| [A displaced maximum at the contact edge](../Displaced-Review.zh-CN.md) | 26 | [angular and profile integrals](../check_displaced.py) |
| [Absolute density errors and the nuclear attraction](../Density-Review.zh-CN.md) | 25 | [253 radial pairs and 2,400 scale tests](../check_density_discrepancy.py) |
| [Radial spectral estimates at an interface](../Interface-Review.zh-CN.md) | 22 | [196 Wronskians and 112 oscillator windows](../check_radial_interface.py) |
| [A fixed-density obstruction at a sharp ball](../Obstruction-Review.zh-CN.md) | 19 | [packet projections and a rational sign enclosure](../check_interface_obstruction.py) |
| [Local stability at a radial interface](../Stability-Review.zh-CN.md) | 17 | [projection, angular and evolution identities](../check_interface_stability.py) |
| [Response beyond the Fermi diameter](../Transfer-Review.zh-CN.md) | 18 | [discrete commutators and 12 independent response integrals](../check_interface_transfer.py) |
| [Momentum density on the two atomic scales](../Momentum-Review.zh-CN.md) | 34 | [210 radial states and 220 spherical diagonals](../check_momentum.py) |
| [The apsidal angle of the neutral Thomas–Fermi atom](../Angle-Review.zh-CN.md) | 34 | [two crossing polynomials, Abel weights and circular ratio](../check_tf_angle.py) |
| [Pressure on separated spectral windows](../Pressure-Review.zh-CN.md) | 17 | [complex matrix and turning-point tests](../check_inside_pressure.py) |
| [Intersecting Fermi spheres](../Inside-Review.zh-CN.md) | 18 | [principal values, angular sums and dyadic phase tests](../check_inside_response.py) |
| [Transfer at the Fermi diameter](../Critical-Review.zh-CN.md) | 16 | [moving endpoint and boundary phase tests](../check_critical_transfer.py) |
| [Spherical layers and local spectral windows](../Geometry-Review.zh-CN.md) | 15 | [Gaussian slice and phase comparisons](../check_geometry_response.py) |
| [Pressure for spherical jumps](../Jump-Review.zh-CN.md) | 17 | [intervals, endpoint majorants and divided differences](../check_jump_pressure.py) |
| [An energy multiplier at a sharp sphere](../Scalar-Review.zh-CN.md) | 18 | [low and high transfer coefficients and the Fourier jump](../check_scalar_interface.py) |
| [The finite exchange coefficient](../Finite-Review.zh-CN.md) | 32 | [cutoff interval, shell identities and quadrature sums](../check_finite.py) |
| [Critical nuclear radius](../Crossover-Review.zh-CN.md) | 28 | [Ladder, radial overlaps, power traces and integral checks](../check_crossover.py) |
| [Ground-state threshold](../Threshold-Review.zh-CN.md) | 32 | [Weighted Fock matrices, polar rotations and count laws](../check_threshold.py) |
| [Critical radius](../Endpoint-Review.zh-CN.md) | 12 | [Weighted Wick expansion and radial interpolation](../check_endpoint.py) |
| [Nuclear signs](../Shell-Review.zh-CN.md) | 10 | [Rational subdivision and mass bounds](../check_shell.py) |
| [Growing nuclear windows](../Windows-Review.zh-CN.md) | 22 | [Local fields, radial flux, angular cutoffs and removal](../check_windows.py) |
| [Local quantum state](../Nuclear-Review.zh-CN.md) | 12 | [Hole expansion, radial operators and detection](../check_nuclear.py) |

These checks cover selected implications. The continuum estimates and applications to atoms depend on the written arguments.

## Reproduction scope

Run the commands from the repository root. See the [reproduction guide](../../docs/README.md) and [Lean setup](../../lean/README.md) for prerequisites. `python -B verify.py` checks the current SHA-256 manifest. `python -B verify.py --full` runs the finite checks. `python -B verify.py --lean` runs the original audit and supplemental lemmas. The [experiment guide](../../experiments/README.md) documents the separate numerical programs.

The recorded runs used Python 3.12.16 on macOS arm64 and Lean 4.24.0 with the pinned Mathlib revision. Logs reflect the files present during each run, before this record was added. Local paths and whitespace have been normalized. These checks cover the stated calculations and formal implications. The research drafts await independent mathematical review.
