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

For formal verification, install the toolchain and Mathlib cache described in the [Lean guide](../lean/README.md). Then run `python verify.py --lean`. The [recorded audit](../lean/checks.txt) covers 403 public theorems, including intermediate results.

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
