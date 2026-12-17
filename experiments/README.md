# Exchange in a neutral Thomas–Fermi potential

The inputs and results below are exploratory. Use a fresh working copy for reproduction. Some programs regenerate the archived tables in place. The [experiment requirements](requirements.txt) are separate from the [main checks](../docs/README.md). For the molecular comparison see [W4 and the transfer sets](W4.md), [hydrogen calibration](CALIBRATION.md) and the [protocol](PROTOCOL.md).

## Reproduce

Run from this directory with Python, NumPy, SciPy, Numba and threadpoolctl. The extended scan is more expensive than the low-charge scan. A single process launches up to twelve workers for the exchange sums.

```sh
python -B projector.py
python -B projector.py --extend
python -B summarize.py
python -B refine.py
```

## Physical quantity

This experiment addresses only the screened projector in equation (B) of the preprint. It fills every negative orbital with both spin orientations. The rank can differ from the nuclear charge. Fock exchange and the local density term are evaluated at the same projector density. The reported dimensionless number is positive for the scanned charges.

    C(Z) = 108 π² (X[Q] − L[ρ_Q]) / (Z log Z)

The proposed limit is 17 under this sign convention. No interacting atomic densities, one-body replacement or ensemble correction are computed.

## Numerical method

Set x = Z^(1/3) r, h = Z^(−1/3), s = log x and Φ = Z^(4/3) χ(x)/x. Solve χ″ = 8√2 χ^(3/2) / (3π √x) in log variables with the Coulomb cusp at small x and the neutral asymptotic slope at large x. An integral check verifies unit scaled Thomas–Fermi charge. Substitution of u = √x f(s) in each radial equation yields the generalized eigenproblem

    −h² f″ / 2 + [h²(l+1/2)²/2 − xχ] f = E x² f.

Second differences and zero boundary values define the grid problem. LDL inertia counts and brackets every negative radial level. Inverse iteration uses an unweighted random starting right-hand side followed by the generalized weight x². We check same-l orthogonality and the maximum component of the residual divided by the maximum component of f. The stopping threshold is 10⁻⁷ for the maximum of both diagnostics.

The spin-summed angular factor for an ordered shell pair is (2l+1)(2m+1) times the squared zero-magnetic-number Wigner 3j symbol. A radial recurrence evaluates each multipole on a log grid. The same radial functions produce the density on that grid. Both exchange integrals are converted back to Hartree units. Self-tests use a doubly occupied analytic 1s orbital, direct two-radius summation and Legendre quadrature.

## Interpretation

* `meshes.csv`, `large_meshes.csv` and the two levels tables record every mesh result and the widest-domain spectrum for each charge. The low-charge scans also include a narrow box that changes the rank at Z = 512.
* `summary.csv` extrapolates at fixed endpoints −18 and 10 using (4 C(h/2) − C(h))/3 with h here denoting grid spacing. The primary spacing pair is 0.0025 and 0.00125. The wider interval runs from −20 to 12. Rank agreement is required for the three extrapolation grids and the wider grid. The column `X_wide` gives the directly computed Fock magnitude on the wider grid. Its difference from `L_wide` gives `C_wide` after scaling.
* `refinement.csv` adds spacing 0.000625 at the largest charge. Successive extrapolations there differ by about 0.00014. Grid and domain changes are convergence diagnostics with no rigorous error guarantee.
* `windows.csv` fits C(Z) log Z to a straight line in log Z over several charge ranges. This exploratory fit assumes a constant subleading term. Shell fluctuations and unmodelled corrections prevent a reliable inference about the limit.

## Use of large language models

OpenAI Codex prepared and ran these calculations, drafted the analysis and produced the figures. Independent review is pending.
