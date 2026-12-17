# Enclosing the hydrogen parameter

[hydrogen_bound.py](hydrogen_bound.py) independently brackets each curvature by rational arithmetic. From this directory run `python hydrogen_bound.py` to compare the result to [hydrogen_bounds.csv](hydrogen_bounds.csv). No numerical integration library is involved. [Calibration.lean](../lean/LargeZExchange/Calibration.lean) proves the monotonicity, continuity, saturation limit and uniqueness theorem for the expectation against a probability measure supported on positive gradients. The reduction to the following density and the rational bounds are separate from that Lean proof.

## Reduction to a probability law

For the hydrogen alpha density \(n=e^{-2r}/\pi\), apply unpolarized exchange to \(2n\) and divide the result by two. Set \(u=e^{-4r/3}\). Then the squared reduced gradient is \(p=(6\pi)^{-2/3}/u\). The positive magnitude of the exchange integral becomes

\[
 M_b=L[1+\kappa(1-I_b)],\qquad
 L=\frac{81}{512}\left(\frac{48}{\pi^2}\right)^{1/3},\qquad
 c=\frac{\mu}{\kappa(6\pi)^{2/3}},
\]
\[
 I_b=\int_0^1 4u\log^2 u\,\frac{u^2}{u^2+cu+bc^2}\,du.
\]

The measure \(4u\log^2 u\,du\) has mass one. Its pushforward by \(u\mapsto p\) supplies the probability law in Lean. For each fixed positive \(p\), the factor increases strictly with \(b\) and tends to \(1+\kappa\). Two endpoint signs for \(M_b-5/16\) suffice to select a unique nonnegative root. We use \(\kappa=201/250\) and the exact rational slopes in the CSV. The decimal PBE slope is interpreted as written.

## Outward bounds

On \(u=2^{-j}v\) with \(j=0,\ldots,5\) take \(1/2\le v\le 1\). For \(j=6\) take \(0\le v\le 1\). The denominator in the fraction becomes \(D(v)=v^2+dv+bd^2\), where \(d=2^jc\). For the two tested endpoints of every model let \(m\) be the midpoint of the minimum and maximum of \(D\) on the interval. The code checks \(|1-D/m|\le3/5\). For \(r=1-D/m\) the finite identity is

\[
 \frac{v^2}{D}=\frac{v^2}{m}\sum_{i=0}^{80}r^i+\frac{v^2}{D}r^{81}.
\]

Because \(0\le v^2/D\le1\), the error in the whole expectation is at most \((3/5)^{81}\). The polynomial is built by integer Horner operations over a common denominator. Its moments use the primitive

\[
 \int v^{n-1}\log^2(2^{-j}v)\,dv
 =v^n\left[\frac{\log^2(2^{-j}v)}n-\frac{2\log(2^{-j}v)}{n^2}+\frac2{n^3}\right].
\]

At zero the primitive vanishes. At the two other endpoints its dependence on \(\log 2\) has nonnegative coefficients. We enclose \(\log 2\) by the positive series for \(2\operatorname{atanh}(1/3)\) with a geometric tail, and round each endpoint outwards in units of \(10^{-140}\). Negative polynomial coefficients swap lower and upper moment bounds. Machin's formula for \(\pi\) uses alternating arctangent series. Positive cube roots are enclosed by exact integer comparisons on a grid of spacing \(10^{-24}\). We use the monotonic decrease of \(I_b\) with \(c\) and independently bound the prefactor \(L\).

| Factor | Lower \(b\) | Upper \(b\) | Sign of \(M_b-5/16\) |
|---|---:|---:|---|
| LZ17-H | 1.0683924620 | 1.0683924621 | negative, positive |
| PBE-H | 0.8204255700 | 0.8204255701 | negative, positive |
| GE2-H | 7.9424740035 | 7.9424740036 | negative, positive |

The signed integer columns in the CSV are in units of \(10^{-18}\) Hartree. The implementation uses ordinary floating-point representatives inside these brackets. The calibration constrains one total exchange integral. It gives no pointwise bound on the functional derivative and does not cancel the Hartree energy for every one-electron density. See [one_electron.csv](one_electron.csv) for the Gaussian test.
