# Reproducing the paper

[Paper](../Large-Z-Exchange.pdf) · [Overview](../README.md) · [简体中文](../README.zh-CN.md) · [Citation](../CITATION.cff)

The scripts compare the mathematical notation in the English and Chinese manuscripts and check selected identities. Lean covers parts of constrained search, rounding, the Kepler integral and the conditional derivation of (I). Estimates (B), (T) and (G) are inputs to that last deduction.

[English chapters](../source/en/) · [Chinese chapters](../source/zh/) · [Cross-language comparison](../checks/compare.py)

## Run the checks

Run these commands at the repository root using Python 3.12 with assertions enabled. The first command uses only the standard library. The calculations use the pinned packages in a separate Python environment.

```sh
python verify.py
python -m pip install -r requirements.txt
python verify.py --full
```

For formal verification, install the toolchain and Mathlib cache described in the [Lean guide](../lean/README.md). Then run `python verify.py --lean`. The [recorded audit](../lean/checks.txt) covers 77 public theorems, including intermediate results.

### Additional check

```sh
python checks/reproduce.py --rebuild-all
```

Rebuild both language editions from their chapters and compare each rendered page. Use Pandoc, XeLaTeX and the CJK fonts listed in the [build notes](../README.md#rebuild-the-english-preprint).

## Build and inspect

Run `python source/build.py` with XeLaTeX available. It builds [the manuscript](../source/main.tex) in a temporary directory and saves `build/Large-Z-Exchange.pdf`. The archived paper stays at the repository root.

| Location | Contents |
| --- | --- |
| [source](../source/) | Main LaTeX source and typesetting tools |
| [calculations](../calculations/) | Calculation scripts and inputs |
| [checks](../checks/) | Reproduction records and packaging tools |
| [lean](../lean/) | Proofs, dependency pins and axiom audit |
| [docs](./) | Reading material and [illustrations](figures/) |
| [supplement](../supplement/) | Chinese manuscript and TeX source |

[SHA256SUMS.txt](../SHA256SUMS.txt) covers the public files except the manifest itself. Maintainers can refresh it with `python checks/package.py --manifest-only` after reviewing and staging the intended files. Run `python checks/package.py` to create a local repository ZIP from that inventory.

## Other papers in this project

[AB-Annihilation](https://github.com/sunyrain/AB-Annihilation) · [Forward-Dissipation](https://github.com/sunyrain/Forward-Dissipation) · [Planar-LJ-Crystallization](https://github.com/sunyrain/Planar-LJ-Crystallization)
