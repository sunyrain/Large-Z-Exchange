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

## Reproduction scope

Run the commands from the repository root. See the [reproduction guide](../../docs/README.md) and [Lean setup](../../lean/README.md) for prerequisites. `python -B verify.py` checks the current SHA-256 manifest. `python -B verify.py --full` runs the finite checks. `python -B verify.py --lean` runs the original audit and supplemental lemmas. The [experiment guide](../../experiments/README.md) documents the separate numerical programs.

The recorded runs used Python 3.12.16 on macOS arm64 and Lean 4.24.0 with the pinned Mathlib revision. Logs reflect the files present during each run, before this record was added. Local paths and whitespace have been normalized. These checks cover the stated calculations and formal implications. The research drafts await independent mathematical review.
