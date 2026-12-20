# Reproducing the paper

[Paper](../Large-Z-Exchange.pdf) · [Overview](../README.md) · [Citation](../CITATION.cff)

The scripts compare the mathematical notation in the chapters and the typeset manuscript and check selected identities. Lean covers parts of constrained search, rounding, the Kepler integral and the conditional derivation of (I). Estimates (B), (T) and (G) are inputs to that last deduction.

[Chapters](../source/en/) · [Notation and link checks](../checks/compare.py)

## Run the checks

Run these commands at the repository root using Python 3.12 with assertions enabled. The first command uses only the standard library. The calculations use the pinned packages in a separate Python environment.

```sh
python verify.py
python -m pip install -r requirements.txt
python verify.py --full
```

For formal verification, install the toolchain and Mathlib cache described in the [Lean guide](../lean/README.md). Then run `python verify.py --lean`. The [recorded audit](../lean/checks.txt) covers 403 public theorems, including intermediate results. The [supplement audit](../research/audit_lean.py) checks a separate set of 1012 declarations in forty-nine research files, including auxiliary lemmas. It checks the file list against the manifest, runs Lean with `--trust=0` and warnings treated as errors, and compares each explicit axiom report with the allowed dependencies. Run `python -B research/audit_lean.py --fetch` to populate any missing Mathlib imports and repeat just this audit.

### Additional check

```sh
python checks/reproduce.py --rebuild
```

Rebuild the preprint from its chapters and compare each rendered page. The [build notes](../README.md#rebuild-the-preprint) list the Pandoc, XeLaTeX and font requirements.

## Build and inspect

Run `python source/build.py` with XeLaTeX available. It builds [the manuscript](../source/main.tex) in a temporary directory and saves `build/Large-Z-Exchange.pdf`. The archived paper stays at the repository root.

| Location | Contents |
| --- | --- |
| [source](../source/) | Main LaTeX source and typesetting tools |
| [calculations](../calculations/) | Calculation scripts and inputs |
| [checks](../checks/) | Reproduction records and packaging tools |
| [lean](../lean/) | Proofs, dependency pins and axiom audit |
| [docs](./) | Reading material and [illustrations](figures/) |
| [supplement](../supplement/) | Guide to the proof and its formal scope |

[SHA256SUMS.txt](../SHA256SUMS.txt) covers the public files except the manifest itself. Maintainers can refresh it with `python checks/package.py --manifest-only` after reviewing and staging the intended files. Run `python checks/package.py` to create a local repository ZIP from that inventory.

## Additional checks in the 17 December snapshot

The [table check](../experiments/check_paper.py) uses the standard library to reconstruct the five columns on page 71, two sensitivity values and nine frozen-orbital errors. The full command also checks the hydrogen bracket and [135 exact finite-rank examples](../research/check_blocks.py). It does not solve the self-consistent equations or establish asymptotic bounds.

The [review draft](../research/Occupation-Blocks.pdf) and [standalone source](../research/Occupation-Blocks.tex) are separate from the main PDF. To typeset the note in a working copy, run `pdflatex -no-shell-escape -halt-on-error Occupation-Blocks.tex` twice from `research/`.

The [experiment directory](../experiments/README.md) has a separate [environment](../experiments/requirements.txt). The standard verification command checks the stored files by hash. Full scientific reruns are optional and can write new tables, so use a disposable copy of the repository.

## Other papers in this project

[AB-Annihilation](https://github.com/sunyrain/AB-Annihilation) · [Forward-Dissipation](https://github.com/sunyrain/Forward-Dissipation) · [Planar-LJ-Crystallization](https://github.com/sunyrain/Planar-LJ-Crystallization)

## Supplementary research drafts

The [research drafts](../research/README.md) use the same pdfLaTeX setup as the earlier notes. To reproduce the pages from the repository root, run

~~~sh
mkdir -p tmp/pdfs
for name in Nonradial-Exchange Linear-Exchange Local-Exchange Sharp-Exchange \
            Correlation-Exchange Shell-Exchange Nuclear-State Nuclear-Windows \
            Physical-Hole Correlation-Lower Nuclear-Endpoint Nuclear-Threshold Deep-Holes Nuclear-Correction \
            Connected-Pairs Pair-Trace Conditional-Response Nuclear-Crossover Fock-Response \
            Cusp-Response \
            Mode-Response \
            Spectral-Response \
            Natural-Orbitals \
            Measured-Modes \
            Slater-Mixtures \
            Contact-Weyl \
            Transition-Weyl \
            Cyclic-Distance \
            Edge-Profile \
            Matched-Transition \
            Free-Mixtures \
            Implicit-Count \
            Cusp-Count \
            Displaced-Edge \
            Density-Discrepancy \
            Radial-Interface \
            Interface-Obstruction \
            Interface-Stability \
            Interface-Transfer \
            Momentum-Scott \
            TF-Angle \
            Inside-Pressure \
            Inside-Response \
            Critical-Transfer \
            Geometry-Response \
            Jump-Pressure \
            Scalar-Interface \
            Finite-Exchange
do
  for pass in 1 2
  do
    pdflatex -no-shell-escape -halt-on-error -output-directory=tmp/pdfs "research/$name.tex" || exit 1
  done
done
~~~

The full check includes [rational examples, symbolic identities and scale bounds](../research/check_nonradial.py). The Lean command also checks [the finite-band estimate and related algebra](../research/NonradialExchange.lean) separately from the 51 archived modules. See the [scope of the proposed extension](../research/README.md).

The [linear-term draft](../research/output/pdf/Linear-Exchange.pdf) has [separate arithmetic and symbolic checks](../research/check_linear.py), including a rational enclosure at the nucleus. Its period sums are compared with a residue-class formula at high precision using mpmath, installed with SymPy. The [Lean file](../research/LinearExchange.lean) checks selected analytic limits and scalar identities. The full and Lean checks include these files. They do not certify the semiclassical proof or a numerical value of the spatially integrated linear coefficient.

The [local comparison](../research/output/pdf/Local-Exchange.pdf) adds [exact checks](../research/check_local.py) of mixed ordered pairs, finite Fourier coefficients, ball symbols and the sharp-boundary example. The [Lean file](../research/LocalExchange.lean) covers the four-array decomposition, variance bounds, multiscale recursion and related scalar arguments. See the [Chinese review guide](../research/Local-Review.zh-CN.md) for analytic steps outside these checks.

The [physical Fock draft](../research/output/pdf/Sharp-Exchange.pdf) has [exact tests](../research/check_sharp.py) for two-body commutators, Slater contractions, spectral division and the maximizing radius. The [Lean supplement](../research/SharpExchange.lean) checks selected algebraic and extremum arguments. The [Chinese review guide](../research/Sharp-Review.zh-CN.md) distinguishes the physical ground state from the constrained choices above.

The [correlation estimate](../research/output/pdf/Correlation-Exchange.pdf) has [tests of the noncommuting variance and two-copy construction](../research/check_correlation.py) and a [Lean supplement](../research/CorrelationExchange.lean). See the [Chinese guide](../research/Correlation-Review.zh-CN.md) for the different orders for energy, relative Lipschitz weights and general bounded weights.

The [nuclear sign calculation](../research/output/pdf/Shell-Exchange.pdf) has a [rational certificate](../research/check_shell.py) and a [Lean supplement](../research/ShellExchange.lean). Its [Chinese guide](../research/Shell-Review.zh-CN.md) separates the finite dyadic calculation from the analytic derivation and transfer to atoms.

The [correlation lower bound](../research/output/pdf/Correlation-Lower.pdf) includes [complex double-excitation tests](../research/check_lower.py), [11 Lean declarations](../research/CorrelationLower.lean) and a [guide to the variational argument](../research/Lower-Review.zh-CN.md).

The [pair trace and spin response](../research/output/pdf/Pair-Trace.pdf) has a [finite perturbation check](../research/check_pairtrace.py), [algebra checks](../research/PairTrace.lean) and a [guide to its sign and normalization](../research/Trace-Review.zh-CN.md).

The [connected two-body limit](../research/output/pdf/Connected-Pairs.pdf) has [bracket and finite response checks](../research/check_connected.py), [10 Lean declarations](../research/ConnectedPairs.lean) and a [guide to the covariance subtraction](../research/Connected-Review.zh-CN.md).

The [fixed-orbital law](../research/output/pdf/Deep-Holes.pdf) has [addition and transverse singularity checks](../research/check_deep.py), [13 Lean declarations](../research/DeepHoles.lean) and a [guide to the joint probabilities](../research/Deep-Review.zh-CN.md).

The [physical hole draft](../research/output/pdf/Physical-Hole.pdf) has [centered ordered-field tests](../research/check_hole.py), [14 Lean declarations](../research/PhysicalHole.lean) and a [guide to conditioning and the commutator](../research/Hole-Review.zh-CN.md).

The [conditional field expansion](../research/output/pdf/Conditional-Response.pdf) has [finite field and determinant tests](../research/check_conditional.py), [20 Lean declarations](../research/ConditionalResponse.lean) and a [guide to the physical displacements](../research/Conditional-Review.zh-CN.md).

The [first local correction](../research/output/pdf/Nuclear-Correction.pdf) has [finite Fock algebra tests](../research/check_correction.py), [rational displacement and integral tests](../research/check_displacements.py), [33 Lean declarations](../research/NuclearCorrection.lean) and a [guide to the expansion](../research/Correction-Review.zh-CN.md).

The [local state beyond its one-body matrix](../research/output/pdf/Fock-Response.pdf) has [finite state, channel and sector checks](../research/check_fock.py), [26 Lean declarations](../research/FockResponse.lean) and a [review guide](../research/Fock-Review.zh-CN.md).

The [coulomb cusps and the optimal local approximation](../research/output/pdf/Cusp-Response.pdf) has [radial, spin and Schur complement checks](../research/check_cusp.py), [25 Lean declarations](../research/CuspResponse.lean) and a [review guide](../research/Cusp-Review.zh-CN.md).

The [finite orbital approximations on a nuclear ball](../research/output/pdf/Mode-Response.pdf) has [column, partial trace and positivity checks](../research/check_mode.py), [22 Lean declarations](../research/ModeResponse.lean) and a [review guide](../research/Mode-Review.zh-CN.md).

The [hydrogen occupation spectra on a nuclear ball](../research/output/pdf/Spectral-Response.pdf) has [radial normalization, moment inversion and spin checks](../research/check_spectral.py), [21 Lean declarations](../research/SpectralResponse.lean) and a [review guide](../research/Spectral-Review.zh-CN.md).

The [occupation tail of natural orbitals near a nucleus](../research/output/pdf/Natural-Orbitals.pdf) has [stationarity, field and angular estimates](../research/check_orbitals.py), [26 Lean declarations](../research/NaturalOrbitals.lean) and a [review guide](../research/Natural-Review.zh-CN.md).

The [finite measurements of the interacting atom](../research/output/pdf/Measured-Modes.pdf) has [spectator columns, conditional covariances and trace deficits](../research/check_measured.py), [25 Lean declarations](../research/MeasuredModes.lean) and a [review guide](../research/Measured-Review.zh-CN.md).

The [mixtures of free fermion states](../research/output/pdf/Slater-Mixtures.pdf) has [Plücker relations, polarization and positive mixtures](../research/check_slater.py), [22 Lean declarations](../research/SlaterMixtures.lean) and a [review guide](../research/Slater-Review.zh-CN.md).

The [coefficient of the occupation tail](../research/output/pdf/Contact-Weyl.pdf) has [ordered-coordinate and lattice tests](../research/check_contact.py), [22 Lean declarations](../research/ContactWeyl.lean) and a [review guide](../research/Contact-Review.zh-CN.md).

The [occupation profile beyond the filled shells](../research/output/pdf/Transition-Weyl.pdf) has [determinant, polynomial and endpoint tests](../research/check_transition.py), [25 Lean declarations](../research/TransitionWeyl.lean) and a [review guide](../research/Transition-Review.zh-CN.md).

The [a cyclic trace formula for the nuclear distance](../research/output/pdf/Cyclic-Distance.pdf) has [cyclic residue, Hessian and quadrature tests](../research/check_cyclic.py), [30 Lean declarations](../research/CyclicDistance.lean) and a [review guide](../research/Cyclic-Review.zh-CN.md).

The [next term in the nuclear occupation spectrum](../research/output/pdf/Edge-Profile.pdf) has [channel, equilibrium and constant checks](../research/check_edge.py), [27 Lean declarations](../research/EdgeProfile.lean) and a [review guide](../research/Edge-Review.zh-CN.md).

The [matching the occupied shells to the contact spectrum](../research/output/pdf/Matched-Transition.pdf) has [column selection, joint spectrum and angular checks](../research/check_matching.py), [25 Lean declarations](../research/MatchedTransition.lean) and a [review guide](../research/Matching-Review.zh-CN.md).

The [changing the one-body matrix in a free mixture](../research/output/pdf/Free-Mixtures.pdf) has [86 components, 44 sectors and 322 vacuum cancellation entries](../research/check_free.py), [25 Lean declarations](../research/FreeMixtures.lean) and a [review guide](../research/Free-Review.zh-CN.md).

The [an implicit count through the last occupied shells](../research/output/pdf/Implicit-Count.pdf) has [quantile checks, 342 interpolation examples and 75 boundary calculations](../research/check_implicit.py), [27 Lean declarations](../research/ImplicitCount.lean) and a [review guide](../research/Implicit-Review.zh-CN.md).

The [nuclear cusp in the occupation count](../research/output/pdf/Cusp-Count.pdf) has [resolvent, lattice and angular checks](../research/check_cusp_count.py), [24 Lean declarations](../research/CuspCount.lean) and a [review guide](../research/CuspCount-Review.zh-CN.md).

The [a displaced maximum at the contact edge](../research/output/pdf/Displaced-Edge.pdf) has [angular and profile integrals](../research/check_displaced.py), [26 Lean declarations](../research/DisplacedEdge.lean) and a [review guide](../research/Displaced-Review.zh-CN.md).

The [absolute density errors and the nuclear attraction](../research/output/pdf/Density-Discrepancy.pdf) has [253 radial pairs and 2,400 scale tests](../research/check_density_discrepancy.py), [25 Lean declarations](../research/DensityDiscrepancy.lean) and a [review guide](../research/Density-Review.zh-CN.md).

The [radial spectral estimates at an interface](../research/output/pdf/Radial-Interface.pdf) has [196 Wronskians and 112 oscillator windows](../research/check_radial_interface.py), [22 Lean declarations](../research/RadialInterface.lean) and a [review guide](../research/Interface-Review.zh-CN.md).

The [a fixed-density obstruction at a sharp ball](../research/output/pdf/Interface-Obstruction.pdf) has [packet projections and a rational sign enclosure](../research/check_interface_obstruction.py), [19 Lean declarations](../research/InterfaceObstruction.lean) and a [review guide](../research/Obstruction-Review.zh-CN.md).

The [local stability at a radial interface](../research/output/pdf/Interface-Stability.pdf) has [projection, angular and evolution identities](../research/check_interface_stability.py), [17 Lean declarations](../research/InterfaceStability.lean) and a [review guide](../research/Stability-Review.zh-CN.md).

The [response beyond the fermi diameter](../research/output/pdf/Interface-Transfer.pdf) has [discrete commutators and 12 independent response integrals](../research/check_interface_transfer.py), [18 Lean declarations](../research/InterfaceTransfer.lean) and a [review guide](../research/Transfer-Review.zh-CN.md).

The [momentum density on the two atomic scales](../research/output/pdf/Momentum-Scott.pdf) has [210 radial states and 220 spherical diagonals](../research/check_momentum.py), [34 Lean declarations](../research/MomentumScott.lean) and a [review guide](../research/Momentum-Review.zh-CN.md).

The [apsidal angle of the neutral thomas–fermi atom](../research/output/pdf/TF-Angle.pdf) has [two crossing polynomials, Abel weights and circular ratio](../research/check_tf_angle.py), [34 Lean declarations](../research/TFAngle.lean) and a [review guide](../research/Angle-Review.zh-CN.md).

The [pressure on separated spectral windows](../research/output/pdf/Inside-Pressure.pdf) has [complex matrix and turning-point tests](../research/check_inside_pressure.py), [17 Lean declarations](../research/InsidePressure.lean) and a [review guide](../research/Pressure-Review.zh-CN.md).

The [intersecting fermi spheres](../research/output/pdf/Inside-Response.pdf) has [principal values, angular sums and dyadic phase tests](../research/check_inside_response.py), [18 Lean declarations](../research/InsideResponse.lean) and a [review guide](../research/Inside-Review.zh-CN.md).

The [transfer at the fermi diameter](../research/output/pdf/Critical-Transfer.pdf) has [moving endpoint and boundary phase tests](../research/check_critical_transfer.py), [16 Lean declarations](../research/CriticalTransfer.lean) and a [review guide](../research/Critical-Review.zh-CN.md).

The [spherical layers and local spectral windows](../research/output/pdf/Geometry-Response.pdf) has [Gaussian slice and phase comparisons](../research/check_geometry_response.py), [15 Lean declarations](../research/GeometryResponse.lean) and a [review guide](../research/Geometry-Review.zh-CN.md).

The [pressure for spherical jumps](../research/output/pdf/Jump-Pressure.pdf) has [intervals, endpoint majorants and divided differences](../research/check_jump_pressure.py), [17 Lean declarations](../research/JumpPressure.lean) and a [review guide](../research/Jump-Review.zh-CN.md).

The [an energy multiplier at a sharp sphere](../research/output/pdf/Scalar-Interface.pdf) has [low and high transfer coefficients and the Fourier jump](../research/check_scalar_interface.py), [18 Lean declarations](../research/ScalarInterface.lean) and a [review guide](../research/Scalar-Review.zh-CN.md).

The [finite exchange coefficient](../research/output/pdf/Finite-Exchange.pdf) has [cutoff interval, shell identities and quadrature sums](../research/check_finite.py), [32 Lean declarations](../research/FiniteExchange.lean) and a [review guide](../research/Finite-Review.zh-CN.md).

The [crossover draft](../research/output/pdf/Nuclear-Crossover.pdf) has [radial, Fock and exponent checks](../research/check_crossover.py), [28 Lean declarations](../research/NuclearCrossover.lean) and a [guide to the Gaussian limit](../research/Crossover-Review.zh-CN.md).

The [ground-state threshold](../research/output/pdf/Nuclear-Threshold.pdf) has [Fock determinant, rotation and count tests](../research/check_threshold.py), [32 Lean declarations](../research/NuclearThreshold.lean) and a [guide to the comparisons](../research/Threshold-Review.zh-CN.md).

The [critical-radius argument](../research/output/pdf/Nuclear-Endpoint.pdf) has [Wick basis and radial tests](../research/check_endpoint.py), [12 Lean declarations](../research/NuclearEndpoint.lean) and a [guide to the energy classes](../research/Endpoint-Review.zh-CN.md).

The [growing windows draft](../research/output/pdf/Nuclear-Windows.pdf) includes [finite field, scaling and radial checks](../research/check_windows.py) and [22 Lean declarations](../research/NuclearWindows.lean). See its [Chinese guide](../research/Windows-Review.zh-CN.md) for the energy obstruction.

The [local state argument](../research/output/pdf/Nuclear-State.pdf) has [finite tests](../research/check_nuclear.py) for hole normal ordering, conditional determinants and radial identities, plus a [Lean supplement](../research/NuclearState.lean). See the [Chinese guide](../research/Nuclear-Review.zh-CN.md) for the role of the count-moment hypothesis and the continuum estimates.
