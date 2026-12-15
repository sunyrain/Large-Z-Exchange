# Spherically symmetric ground-state densities and the exchange correction in large neutral atoms

**Jiangjie Qiu · 邱江杰**<br>
Department of Chemical Engineering, Tsinghua University<br>
Chinese preprint · v7 · 15 December 2026

[Read the paper (PDF, 52 pages)](Large_Z_Exchange_v7.pdf) · [中文导读](README.zh-CN.md) · [Standalone TeX](Large_Z_Exchange_v7.tex) · [Citation](CITATION.cff) · [Download v7](https://github.com/sunyrain/Large-Z-Exchange/archive/refs/tags/v7.zip)

How large is the first correction to the local density approximation (LDA) for exchange in a neutral atom? This preprint proposes a coefficient of **$-17/(108\pi^2)$** for the $Z\ln Z$ term. Both exchange energies are evaluated at the **same** ground-state density.

$$
\lim_{Z\to\infty}\sup_{n\in\mathcal N_Z}
\left|\frac{E_x[n]-E_x^{\mathrm{LDA}}[n]}{Z\ln Z}+\frac{17}{108\pi^2}\right|=0.
$$

The model has $Z$ nonrelativistic spin-½ electrons and a fixed point nucleus of charge $Z$, in Hartree units. The limit runs through all positive integers. The set $\mathcal N_Z$ consists of all spherically symmetric, spin-summed ground-state ensemble densities. Equivalently, these are all spherical averages of ground-state ensemble densities. Equation (S1) shows how averaging the ensemble preserves the infimum in the constrained search.

At fixed $Z$ and $n$, the constrained search minimizes the expectation of $T+\lambda W_{ee}$ over all $Z$-electron ensembles with density $n$. The paper takes the right derivative of this minimum at zero coupling **before** passing to large $Z$. Its convention is $E_x[n]=F'_{0+}[n]-U[n]$, where $U$ is the Hartree energy.

## Where the 17 comes from

![In units of Z ln Z divided by 108π², the Coulomb terms contribute 3 and 18. The screening flux subtracts 4. This gives 17, compared with 10 for the gradient term and 27 for the extrapolated conjecture.](docs/coefficient.svg)

The figure uses the **positive exchange magnitude**, $-E_x[n]-L[n]$, with $E_x^{\mathrm{LDA}}[n]=-L[n]$. Reversing the sign gives the correction in the displayed limit.

- **Coulomb region, 21.** With the spatial allocation in B2–B3, the short-distance term supplies one seventh. The rest comes from integrating full zero-energy Kepler trajectories. In B3 the moving cutoff contributes $-1/48$ to the finite part $1/12-1/48=1/16$.
- **Screening, −4.** The flux through punctured space enters with the opposite sign. The split depends on how the exchange integral is allocated in space. Only the sum enters (I).
- **Reference values.** Page 52 derives 10 from the second-order gradient expansion on the neutral Thomas–Fermi (TF) profile. Page 1 gives 27 for the conjecture extrapolated from Bohr atoms by Argaman et al. [1]. The numbers in the figure are analytic coefficients, with no fit to atomic data.

## Reading the argument

Page 2 has a clickable index and the decomposition (II). Write $\mathcal D(P)=X[P]-L[\rho_P]$ for the positive Fock exchange amplitude minus its LDA counterpart. Each matrix uses its **own** density in this difference.

$$
-E_x[n]-L[n]=\mathcal D(Q)+\bigl[\mathcal D(\gamma)-\mathcal D(Q)\bigr]+\mathcal C_A.
$$

| Term | What must be shown | Pages and source |
| --- | --- | --- |
| (B) Screened model | Compute the logarithmic coefficient for the negative spectral projector $Q$ of the neutral TF potential. Its rank may differ from $Z$. | 35–51 · [B1](source/local.md) · [B2](source/core.md) · [B3](source/kepler.md) |
| (T) One-body replacement | Show that replacing $Q$ by the constrained minimizer’s one-body matrix $\gamma$ changes $\mathcal D$ by $o(Z\ln Z)$. | 4–20 · [E](source/energy.md) · [O](source/outer.md) · [Y](source/tail.md) · [W](source/quadratic.md) · [L](source/linear.md) |
| (G) Ensemble correction | Bound $\mathcal C_A=-E_x[n]-X[\gamma]$ by controlling partially occupied shells and their local mass. | 3 and 21–34 · [S](source/search.md) · [R](source/radial.md) · [P](source/stress.md) · [J](source/angular.md) · [M](source/mass.md) · [G](source/merge.md) |
| (I) Uniform limit | Apply all three estimates to an arbitrary sequence of admissible densities. | 1–2 and 52 · [Statement](source/opening.md) · [Conclusion and references](source/finish.md) |

For the coefficient alone, read B1, B2 §§1–5 and B3, then return to B2 §§6–7. For the replacements, start with the constrained search in S. The two routes share the local spectral estimates in E, the narrow-window estimate (V) in W and the short-time analysis in B1.

## Reproduce the checks

Use Python 3.12 in the project root. The first command needs only the standard library. The remaining commands install the [pinned Python dependencies](requirements.txt) and compare the actual reports with [the saved outputs](checks/).

```sh
python -S reproduce.py
python -m pip install -r requirements.txt
python reproduce.py --check
```

[The algebra script](source/check.py) runs 15 groups of exact checks, including the Kepler integral, exponent margins, finite matrices and fixed-particle-number rounding. [The PDF script](source/verify.py) renders 52 pages and checks margins, metadata, principal equation tags and the 15 chapter links. The [manual workflow](.github/workflows/verify.yml) also regenerates the [two figures](docs/figures.py).

**Scope.** The manuscript awaits independent review. These checks cover selected algebra and document consistency. The infinite-dimensional variational arguments and semiclassical remainder estimates still require mathematical review.

### Rebuild from the 16 chapters

For the strict comparison, use Pandoc 3.1.11.1, XeLaTeX (tested with MiKTeX 25.12) and the Regular and Bold faces of Noto Serif CJK SC 2.003 and Noto Sans CJK SC 2.004. Install the families or set `LZ_FONT_DIR` to a directory with the four static OTF files named in [the preamble](source/preamble.txt). Set `USE_XELATEX=1` if Tectonic is also installed.

```sh
python reproduce.py --rebuild
```

The script works in a temporary directory. It compares TeX bytes, reports, bookmarks, link targets and each page rendered with PyMuPDF. Font and TeX versions can change the pixels. Tectonic is also supported by [the build script](source/build.py) and may fetch resources on its first run. Set `TECTONIC_OFFLINE=1` for a complete local cache.

For editing, run `python source/build.py` to write the new TeX and PDF in `source/`. Add `--tex-only` to stop after Pandoc. Alternatively, compile the self-contained root TeX twice with XeLaTeX. Edits to the root TeX do not propagate back into the chapters. See the [Chinese maintenance notes](README.zh-CN.md#更新发行包) for updating the archive and [manifest](SHA256SUMS.txt).

## Citation and reuse

Jiangjie Qiu (2026). *中性大原子的球对称基态密度与交换修正*. Chinese preprint, [version 7](https://github.com/sunyrain/Large-Z-Exchange/tree/v7). [CITATION.cff](CITATION.cff) includes the English title.

© 2026 Jiangjie Qiu. The manuscript and original repository materials, including the scripts and figures, are licensed under [CC BY 4.0](LICENSE). Third-party works, fonts and software retain their own terms.

OpenAI Codex assisted with the title-page layout, English title, repository documentation and figures, reproducibility scripts, verification runs and deposit metadata.
