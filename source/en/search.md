# S. Constrained search for spherical densities

## 1. Equivalent spherical constraints

Let $U_R$ rotate the spatial coordinates of all electrons simultaneously and set $\mathcal A\Gamma=\int U_R\Gamma U_R^*\,dR$. For a spherical density $n$ and any $\lambda\ge0$, put $J_\lambda(\Gamma)=\operatorname{Tr}[(T+\lambda W_{ee})\Gamma]$. Then
$$
 \inf_{\bar\rho_\Gamma=n}J_\lambda(\Gamma)
 =F_\lambda[n]
 =\inf_{\rho_\Gamma=n,\ \mathcal A\Gamma=\Gamma}J_\lambda(\Gamma).
 \tag{S1}
$$
The constraint sets decrease from left to right. Conversely, if $\bar\rho_\Gamma=n$, then $\mathcal A\Gamma$ belongs to the rightmost set and $J_\lambda$ is unchanged. This proves equality. Averaging the ensemble uses only linearity of expectation and rotational invariance.

## 2. Minima and the right derivative

Write $T_s[n]=F_0[n]$. A physical ground-state ensemble provides a trial state of finite kinetic energy. Choose a nonnegative locally bounded function $b(x)\to\infty$ with $\int bn<\infty$. For ensembles of the same density and uniformly bounded kinetic energy, the expectation of $T+\sum_i b(x_i)$ is uniformly bounded. This operator has compact resolvent. The trace mass outside its finite-rank low-energy truncations tends uniformly to zero. Positivity and Cauchy–Schwarz imply that the off-diagonal blocks also tend to zero in trace norm, giving a trace-norm convergent subsequence. Testing against bounded multiplication operators preserves the density constraint. The kinetic and repulsion energies are lower semicontinuous, and finite kinetic energy implies finite repulsion. Thus all minima below are attained,
$$
 F'_{0+}[n]=
 \min_{\rho_\Gamma=n,\ \operatorname{Tr}T\Gamma=T_s[n]}
 \operatorname{Tr}W_{ee}\Gamma .
 \tag{S2}
$$
Testing with a minimizer on the right gives the upper bound on the difference quotient. As $\lambda\downarrow0$, minimizers $\Gamma_\lambda$ have kinetic energy tending to $T_s[n]$, and the quotient is at least $\operatorname{Tr}W_{ee}\Gamma_\lambda$. Compactness and lower semicontinuity along a subsequence attaining the lower limit give the reverse bound. Average a minimizer of (S2) over spatial rotations, spin rotations and complex conjugation. It still attains both minima. Denote its one-body matrix by $\gamma$.

## 3. Fixed particle number and the one-body matrix

Every ensemble has a one-body matrix that is a positive contraction of trace $Z$. Conversely, every positive contraction of trace $Z$, denoted by $\gamma$, is the mean one-body matrix of a mixture of determinants. We can arrange that the joint occupation probability of any two distinct natural orbitals is at most the product of their marginals. For finitely many columns, pick two fractional occupations and randomly move to either endpoint of the feasible segment at fixed sum, preserving both conditional means. At least one occupation becomes integral. The conditional expectation of any pairwise product cannot increase, since simultaneous changes have opposite increments.

For infinitely many columns retain the first $m$ entries and combine the tail, of sum less than one, into one entry. After rounding, discard that entry and take a weakly convergent subsequence on $\{0,1\}^{\mathbb N}$. The limit preserves all means and pair inequalities. The particle count is at most $Z$ almost surely and has expectation $Z$, hence equals $Z$ almost surely. As kinetic energy and density are one-body quantities, this also proves that $\gamma$ minimizes kinetic energy among positive contractions of density $n$.

For every orbital pair the direct integral minus the exchange integral is nonnegative. Summing over the rounded ensemble bounds the mean repulsion by $U[n]-X[\gamma]$, with nonnegative terms justifying the infinite sum. Thus for every kinetic-energy minimizer at the same density we have
$$
 -E_x[n]\ge X[\gamma].\tag{S3}
$$
