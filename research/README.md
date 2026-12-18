# Research notes

[中文审读与待解问题](Review.zh-CN.md) · [Verification record](verification/README.md)

## A sharp small-tail scale under kinetic control

[18 December 2026 draft](Occupation-Tails.pdf) · [TeX](Occupation-Tails.tex) · [Exact checks](check_tails.py) · [Lean](OccupationTails.lean)

For a fixed occupation cutoff, let $G$ be the middle spectral projection, $d_*$ the number of high holes plus low particles, and $K=\operatorname{Tr}(-\Delta)\gamma$. With $I(G)$ defined without the exchange factor of one half, the new bound is

$$
\mathcal C(\gamma)\le I(G)/8+C_\tau Z^{1/6}K^{1/2}\min(d_*^{1/3},d_*^{1/2}).
$$

The argument allows infinite rank. A coherent two-cluster construction attains order $Z^{4/3}\sqrt{d_*}$ for $K=O(Z^{7/3})$, $G=0$ and small $d_*$. These examples minimize kinetic energy at their density. They need not minimize repulsion within that class. In fact choosing just any kinetic minimizer, even a projection, can leave a selection error at least $3Z^{5/3}/32$ along a sequence. A separate family with one particle per ball and spin averaging attains $I(G)/8$ at both stages of the constrained search.

Both examples have open regions of zero density. They do not satisfy the atomic ground-state hypotheses. Under the specified W and L inputs the middle term is $o(Z\log Z)$ for fixed cutoff. The additional tail condition on the last page has not been established for the atomic problem.

The exact checks use 756 block examples, 632 double flips with exterior signs, 252 pairs of cells and 7 spin mixtures. Eight Lean lemmas cover the noncommutative trace identity, the conditional quarter bound, a radial identity, the coherent gain estimates and the scalar implications of the two density examples.

From the repository root run `python -B research/check_tails.py`. From `lean/` with the pinned Mathlib cache run `lake env lean -DwarningAsError=true ../research/OccupationTails.lean`. These lemmas have their own axiom reports and are counted separately from the archived Lean modules. OpenAI Codex assisted with this draft and its checks. Independent review is pending.

## Occupation tails and weak screening

[Three-page review draft](Occupation-Blocks.pdf) · [TeX](Occupation-Blocks.tex) · [Finite examples](check_blocks.py) · [Lean](../lean/LargeZExchange/BlockVariance.lean)

Review note of 17 December 2026. The physical ensemble problem and the one-body spectral problem have different hypotheses. This note keeps their conclusions separate.

## A local variance estimate for the ensemble argument

This supplements (13) in [the radial chapter](../source/en/radial.md), before the estimates in [G](../source/en/merge.md). For decreasing occupations $1\ge p\ge q\ge0$, the contribution of an unordered pair to the free variance, less the commutator weight, is
$$
p(1-q)+q(1-p)-(p-q)=2q(1-p)\le 2\min(q,1-p).
$$
The residual can be charged to a hole in a highly occupied block or to a particle in a sparsely occupied block. This matters for a pair with $p=1/2$ and $q\to0$. The unsubtracted coefficient tends to $1/2$, while $\sqrt{p(1-p)q(1-q)}$ tends to zero.

For clarity, take finite-dimensional data, a projection $F$ and a one-body density diagonal in occupation order. Split the active space into high, middle and low projections $H,G,L$. Put $m=\operatorname{Tr}F(H+G)$ and $b=\operatorname{Tr}F[H(1-\gamma)+L\gamma]$. The descending off-block part is $T=GFH+LF(H+G)$. Let $C=d\Gamma(T)$, $N=d\Gamma((H+G+L)F(H+G+L))$, and take a unit purification $\Psi$. Assume
$$
\omega=\langle[C^*,C]\rangle=\langle[N,C]\rangle\ge0,\qquad x=\|C^*\Psi\|.
$$
Subtract the mean of $N$ in both terms of the last commutator. Cauchy–Schwarz and $\|C\Psi\|^2=\omega+x^2$ give
$$
\omega\le \sqrt{\operatorname{Var}N}\,(\sqrt{\omega+x^2}+x).
$$
Factor $\omega=(\sqrt{\omega+x^2}-x)(\sqrt{\omega+x^2}+x)$. If the second factor vanishes the bound below is immediate. Otherwise division gives $\sqrt\omega\le\sqrt{\operatorname{Var}N}+x$, hence
$$
\operatorname{Var}N\ge\omega-2x\sqrt\omega .
$$
With the additional estimates $x^2\le2mb$ and $\omega\le m$, the loss is at most $2\sqrt2\,m\sqrt b$. The scalar argument retains mixed pairs and avoids assuming additivity of variances.

The proposed global bound is conditional on controlling the middle block and the integrated occupation tails. In the notation of the draft, one needs $I(G)=o(Z\log Z)$ and a remainder such as $M_f^{1/6}K_f^{1/2}d_*^{1/3}=o(Z\log Z)$. The occupation defect alone has not established this for all densities. Check the commutator and reverse-block estimates, infinite low-block truncation and spatial integration before extending the [spherical statement](../README.md).

### A local bound that integrates

For the active projection $A=H+G+L$, put $B=AFA$. In finite rank the [draft](Occupation-Blocks.pdf) derives the two commutator identities and the reverse-block bound from the creation and annihilation operator relations. For the ordered deficit after subtracting exchange in (13) it gives

$$
 D_F\le\operatorname{Tr}(GFGF)+2b+2\sqrt2\,m\sqrt b,\qquad
 (D_F)_+\le\operatorname{Tr}(GFGF)+3\sqrt2(m+b)\min(1,\sqrt b).
$$

The second estimate follows by combining the first with $D_F\le\min(n_F,n_F^2)$. The last page integrates it using ball overlaps. It leaves a small-tail hypothesis and makes no claim for general densities. The [finite test](check_blocks.py) constructs the two-particle exterior representation directly on six orbitals. It tests 135 combinations of compressed projections, pure and mixed states and block choices, including vanishing blocks.

## Normalization in the spectral calculation

A separate weak-screening problem concerns a one-body projector. Its proposed joint law remains subject to the following hypotheses. Keep the half-integer prescription $h=(N+1/2)^{-1}$, $\delta=b^2$ for screening parameter $b$, and
$\eta_h=\log(1/\max(h,\delta))/\log(1/h)$.
The scalar identity
$$
(u-1/2)^2-2\left((u-1/2)^2/2-1/24\right)=1/12
$$
holds before angular averaging. On the ball of radius two the return term contributes $(3/2\pi)(32\pi/3)\eta_h=16\eta_h$. The redistribution of the Laplacian changes the local pole and surface contributions by $+4w(0)-4\bar w(2)$. Together with $17w(0)+3\bar w(2)$ this gives $21w(0)-\bar w(2)$. For the constant test the sum is $20+16\eta_h$.

For a sequence with oscillating $\delta/h$, compactify it by $r\mapsto r/(1+r)$. If the additive error does not vanish, a subsequence has absolute error bounded below by some positive number. A further subsequence has a compactified limit. A limit below one requires the bounded-ratio estimate. A limit at one requires the resolved-return estimate. These two inputs suffice without convergence of $\eta_h$. Verify the compact kernels, the order of the smoothing limits and the uniform pole and edge bounds separately. The molecular extension has the additional issue of continuing the collision map through a nuclear encounter.

## Checks and manuscript boundaries

[BlockVariance.lean](../lean/LargeZExchange/BlockVariance.lean) proves ten real-algebra statements, including the variance implication with its zero case. Run with the pinned Lean 4.24.0 after fetching Mathlib.

~~~sh
cd lean
lake env lean -DwarningAsError=true LargeZExchange/BlockVariance.lean
~~~

The module is included in the Lean audit. Its hypotheses omit operator construction, propagation and the nonreturn argument. The [existing Returns module](../lean/LargeZExchange/Returns.lean) already treats the screening fraction and a shifted identity. Keep any new spectral conclusion in the spectral supplement until the distinct physical ensemble estimate is available.
