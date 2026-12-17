# Large-Z exchange in Lean

Selected proofs for [Spherically symmetric ground-state densities and the exchange correction in large neutral atoms](../Large-Z-Exchange.pdf). The main theorem (I) remains conditional on the screened-projector estimate (B), the one-body replacement (T) and the ensemble correction (G).

The audit checks 403 public theorems and six private lemmas in 51 modules. [All imports](LargeZExchange.lean) and the [dependency report](checks.txt) include the analytic examples, reference functionals, screening and shell calculations. The table highlights a subset.

## Proof map

| Manuscript | Lean source | Result |
| --- | --- | --- |
| B3 §3.1 | [Coordinates](LargeZExchange/Coordinates.lean#L90) | Pointwise derivatives, angular domain, cutoff equivalence and Jacobian density on the nonsingular chart |
| B3 §3.1 | [Kernel](LargeZExchange/Kernel.lean#L70) · [Boundary](LargeZExchange/Boundary.lean#L72) · [FinitePart](LargeZExchange/FinitePart.lean#L102) | Exact primitive, uniform endpoint estimates, moving-boundary correction $-1/48$ and sharp finite part $1/16$ |
| B3 §§3.1–3.2 and B2 §7 | [Smoothing](LargeZExchange/Smoothing.lean#L26) · [Coefficient](LargeZExchange/Coefficient.lean#L70) | The normalized smooth average preserves the finite part. With the manuscript's near term, annulus factors and screening flux, the scalar expression gives $-17/(108\pi^2)$ for the physical exchange correction. |
| S §2 | [Search](LargeZExchange/Search.lean#L61) | Right derivative of a constrained infimum given a compact kinetic sublevel, lower semicontinuity, nonnegative repulsion and a state minimizing first kinetic energy and then repulsion |
| S §3 | [Transfers](LargeZExchange/Transfers.lean) · [Rounding](LargeZExchange/Rounding.lean#L104) | Fixed-size random subsets with prescribed marginals and pairwise negative correlation for any finite family of orbitals |
| S §3 | [Truncation](LargeZExchange/Truncation.lean#L76) · [Countable](LargeZExchange/Countable.lean#L94) | Countable extension and expected cost bound for nonnegative pair coefficients with zero diagonal |
| (II) and conclusion | [Uniform](LargeZExchange/Uniform.lean#L56) | Estimates (B), (T) and (G) along arbitrary selections imply the supremum limit (I). No maximizing density is required. |
| R §6 and [research note](../research/README.md) | [BlockVariance](LargeZExchange/BlockVariance.lean) | Occupation-pair cancellation, the variance estimate, tail charges and normalization. The operator construction and smallness of the integrated error are hypotheses. |

### Why the moving boundary matters

Let $W=4/e$ and let $a\le b$ be the two roots of $w+1/w=W-2z$. The identity $b^2=(W-2z)^2-2-a^2$ avoids an asymptotic expansion of the roots. Integration over $-1\le z\le1$ cancels the term linear in $z$. The moving-boundary correction tends to $-1/48$ and the rectangular contribution after free subtraction tends to $1/12$.

For the double integral $I_e$ in **flattened coordinates**, the proof gives a quantitative bound.

$$
\left| I_e-\frac{1}{2e^2}-\frac1{16}\right|\le\frac{13e}{4},
\qquad 0<e\le\frac23 .
$$

A continuous weight, nonnegative on $[1,2]$ with integral one, gives the same finite part when averaging the subtracted expression at $e=ad$. The bound becomes $13d/2$ for $0<d\le1/3$.

### Countable rounding

For $0\le x_i\le1$ with $\sum_i x_i=Z\in\mathbb N$, the result constructs probability weights on finite subsets $S$ of $\mathbb N$. Every configuration of positive weight has $|S|=Z$. Each orbital has inclusion probability $x_i$ and $\Pr(i,j\in S)\le x_ix_j$ for $i\ne j$. The probability that $S$ extends beyond the first $m$ indices is bounded by $Z-\sum_{i<m}x_i$. This prevents loss of probability in the subsequence limit.

### Remaining analytic work

The proofs start from the scalar Kepler formulas. Identifying the spectral-projector expression with the trajectory integral, justifying the full integration change of variables and deriving the near-field and screening inputs remain open here. The abstract search and rounding results still need the trace-class and Coulomb arguments connecting them to the atomic system.

## Reproduction

Use Lean 4.24.0, Lake, Git and Python 3.10 or newer. The [manifest](lake-manifest.json) pins Mathlib and its dependencies. From this directory, fetch the imported Mathlib modules on first use. Subsequent runs can omit `--fetch`.

```sh
python check.py --fetch
python check.py
```

If Lake is outside the search path, add `--lean-bin` followed by the toolchain's bin directory. The [checker](check.py) builds with warnings treated as errors and runs [Audit.lean](Audit.lean). The audit traverses all project declarations, including generated declarations, and permits only `propext`, `Classical.choice` and `Quot.sound`. The [recorded run](checks.txt) lists the counts and dependencies of selected theorems. The proof files use the namespace `LargeZExchange`.

The Lean supplement was prepared with OpenAI Codex. The repository archive includes this directory and the [manuscript sources](../source/en/).
