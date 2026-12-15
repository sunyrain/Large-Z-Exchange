# Spherically symmetric ground-state densities and the exchange correction in large neutral atoms

**Jiangjie Qiu**<br>
Department of Chemical Engineering, Tsinghua University · 15 December 2026

[Paper · 59 pages](Large-Z-Exchange.pdf) · [简体中文](README.zh-CN.md) · [LaTeX](source/main.tex) · [Reproduce](docs/README.md) · [Lean proofs](lean/README.md) · [Cite](CITATION.cff) · [Chinese original](supplement/Large-Z-Exchange-CN.pdf)

How large is the first correction to the local density approximation (LDA) for exchange in a neutral atom? This preprint proposes a coefficient of **$-17/(108\pi^2)$** for the $Z\ln Z$ term. Both exchange energies are evaluated at the **same** ground-state density.

$$
\lim_{Z\to\infty}\sup_{n\in\mathcal N_Z}
\left|\frac{E_x[n]-E_x^{\mathrm{LDA}}[n]}{Z\ln Z}+\frac{17}{108\pi^2}\right|=0.
$$

The model has $Z$ nonrelativistic spin-½ electrons and a fixed point nucleus of charge $Z$, in Hartree units. The limit runs through all positive integers. The set $\mathcal N_Z$ consists of all spherically symmetric, spin-summed ground-state ensemble densities. Equivalently, these are all spherical averages of ground-state ensemble densities. Equation (S1) shows how averaging the ensemble preserves the infimum in the constrained search.

At fixed $Z$ and $n$, the constrained search minimizes the expectation of $T+\lambda W_{ee}$ over all $Z$-electron ensembles with density $n$. The paper takes the right derivative of this minimum at zero coupling **before** passing to large $Z$. Its convention is $E_x[n]=F'_{0+}[n]-U[n]$, where $U$ is the Hartree energy.

## Where the 17 comes from

![In units of Z ln Z divided by 108π², the Coulomb terms contribute 3 and 18. The screening flux subtracts 4. This gives 17, compared with 10 for the gradient term and 27 for the extrapolated conjecture.](docs/figures/coefficient.svg)

The figure uses the **positive exchange magnitude**, $-E_x[n]-L[n]$, with $E_x^{\mathrm{LDA}}[n]=-L[n]$. Reversing the sign gives the correction in the displayed limit.

- **Coulomb region, 21.** With the spatial allocation in B2–B3, the short-distance term supplies one seventh. The rest comes from integrating full zero-energy Kepler trajectories. In B3 the moving cutoff contributes $-1/48$ to the finite part $1/12-1/48=1/16$.
- **Screening, −4.** The flux through punctured space enters with the opposite sign. The split depends on how the exchange integral is allocated in space. Only the sum enters (I).
- **Reference values.** Page 59 derives 10 from the second-order gradient expansion on the neutral Thomas–Fermi (TF) profile. Page 1 gives 27 for the conjecture extrapolated from Bohr atoms by Argaman et al. [1]. The numbers in the figure are analytic coefficients, with no fit to atomic data.

## Reading the argument

Page 2 has a clickable index and the decomposition (II). Write $\mathcal D(P)=X[P]-L[\rho_P]$ for the positive Fock exchange amplitude minus its LDA counterpart. Each matrix uses its **own** density in this difference.

$$
-E_x[n]-L[n]=\mathcal D(Q)+\bigl[\mathcal D(\gamma)-\mathcal D(Q)\bigr]+\mathcal C_A.
$$

| Term | What must be shown | Pages and source |
| --- | --- | --- |
| (B) Screened model | Compute the logarithmic coefficient for the negative spectral projector $Q$ of the neutral TF potential. Its rank may differ from $Z$. | 39–58 · [B1](source/en/local.md) · [B2](source/en/core.md) · [B3](source/en/kepler.md) |
| (T) One-body replacement | Show that replacing $Q$ by the constrained minimizer’s one-body matrix $\gamma$ changes $\mathcal D$ by $o(Z\ln Z)$. | 4–24 · [E](source/en/energy.md) · [O](source/en/outer.md) · [Y](source/en/tail.md) · [W](source/en/quadratic.md) · [L](source/en/linear.md) |
| (G) Ensemble correction | Bound $\mathcal C_A=-E_x[n]-X[\gamma]$ by controlling partially occupied shells and their local mass. | 3 and 25–38 · [S](source/en/search.md) · [R](source/en/radial.md) · [P](source/en/stress.md) · [J](source/en/angular.md) · [M](source/en/mass.md) · [G](source/en/merge.md) |
| (I) Uniform limit | Apply all three estimates to an arbitrary sequence of admissible densities. | 1–2 and 59 · [Statement](source/en/opening.md) · [Conclusion and references](source/en/finish.md) |

For the coefficient alone, read B1, B2 §§1–5 and B3, then return to B2 §§6–7. For the replacements, start with the constrained search in S. The two routes share the local spectral estimates in E, the narrow-window estimate (V) in W and the short-time analysis in B1.

## Lean proofs

The [Lean project](lean/README.md) checks 77 public theorems and 5 private lemmas in 12 modules. These cover parts of constrained search and rounding, the Kepler calculation with a moving boundary, and the deduction of (I) given (B), (T) and (G). Those analytic inputs remain hypotheses. See the [axiom audit](lean/checks.txt) and run `python lean/check.py --fetch` with the pinned toolchain.

## Reproduce the checks

Use Python 3.12 in the project root. The first command needs only the standard library. The remaining commands install the [pinned Python dependencies](requirements.txt) and compare the actual reports with [the saved outputs](checks/).

```sh
python -S verify.py
python -m pip install -r requirements.txt
python verify.py --full
```

[The algebra script](calculations/check.py) runs 15 groups of exact checks, including the Kepler integral, exponent margins, finite matrices and fixed-particle-number rounding. [The English PDF checks](source/en/verify.py) render all 59 pages and check margins, metadata, equation tags and the 15 chapter links. [Cross-edition checks](checks/compare.py) match 332 displayed equations, 2,496 inline expressions, 113 equation tags and 16 distinct external link targets against the [55-page Chinese original](supplement/Large-Z-Exchange-CN.pdf). The comparison allows the translations of five text labels inside formulas. It checks notation and links only. The [manual workflow](.github/workflows/verify.yml) also regenerates the [two figures](docs/figures.py).

**Scope.** The manuscript awaits independent review. These checks cover selected algebra and document consistency. The infinite-dimensional variational arguments and semiclassical remainder estimates still require mathematical review.

### Rebuild the English preprint

Use Pandoc 3.1.11.1 and XeLaTeX with Latin Modern (tested with MiKTeX 25.12). The default rebuild generates the English document from the [16 translated chapters](source/en/) and needs no Chinese fonts.

```sh
python checks/reproduce.py --rebuild
```

The script works in a temporary directory. It compares TeX bytes, reports, bookmarks, link targets and each page rendered with PyMuPDF. Font and TeX versions can change the pixels. To rebuild both editions, use `python checks/reproduce.py --rebuild-all`. For the Chinese original install Noto Serif CJK SC 2.003 and Noto Sans CJK SC 2.004 or set `LZ_FONT_DIR` to a directory with the four static OTF files in [the Chinese preamble](source/zh/preamble.txt). If Tectonic is installed, set `USE_XELATEX=1` for the tested Chinese build.

For editing, run `python source/en/build.py` to write the new TeX and PDF in `source/en/`. Add `--tex-only` to stop after Pandoc. Alternatively, compile the self-contained `source/main.tex` twice with XeLaTeX. Edits to `source/main.tex` do not propagate back into the chapters. See the [Chinese maintenance notes](README.zh-CN.md#更新发行包) for updating the archive and [manifest](SHA256SUMS.txt).

## Use of large language models (LLMs)

OpenAI Codex translated the 16 chapters from Chinese into English and assisted with typesetting, documentation, figures, verification scripts, the Lean proofs and deposit metadata. The translation has not been independently reviewed. Please refer to the Chinese source when checking wording.

## Citation and license

Jiangjie Qiu (2026). *Spherically symmetric ground-state densities and the exchange correction in large neutral atoms*. English preprint. See [CITATION.cff](CITATION.cff) and the [Chinese original](supplement/Large-Z-Exchange-CN.pdf).

© 2026 Jiangjie Qiu. The manuscript and original repository materials, including the scripts and figures, are licensed under [CC BY 4.0](LICENSE). Third-party works, fonts and software retain their own terms.

## Other papers in this project

[AB-Annihilation](https://github.com/sunyrain/AB-Annihilation) · [Forward-Dissipation](https://github.com/sunyrain/Forward-Dissipation) · [Planar-LJ-Crystallization](https://github.com/sunyrain/Planar-LJ-Crystallization)
