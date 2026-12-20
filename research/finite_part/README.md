# Direct evaluation of the finite exchange coefficient

[Derivation](../Finite-Exchange.tex) · [Research PDF](../output/pdf/Finite-Exchange.pdf) · [中文审读](../Finite-Review.zh-CN.md) · [Core checks](../check_finite.py)

The estimate is about **0.12918 Hartree** for the positive coefficient of the term with a minus sign in the exchange energy. All decimals in the CSVs are floating-point diagnostics. Only the Coulomb cutoff correction has a separate rational enclosure here.

## Replay

The main repository environment can run `python -B research/check_finite.py` without the optional numerical dependencies. To recompute the quadratures use a separate Python 3.12 environment. Starting at the repository root, use the following commands.

```sh
python3.12 -m venv /tmp/exchange-replay
/tmp/exchange-replay/bin/python -m pip install -r research/finite_part/requirements.txt
export OPENBLAS_NUM_THREADS=3 NUMBA_NUM_THREADS=5
/tmp/exchange-replay/bin/python -B research/finite_part/reproduce.py --quick
/tmp/exchange-replay/bin/python -B research/finite_part/reproduce.py --full
```

The default is the short comparison, including the first nuclear grid and the early returns. The full replay took about 46 minutes on the development machine. It uses several GiB of RAM, principally the two rectangular shell arrays and the kernel table. For separate runs add `--part nuclear` or `--part classical`. The driver prints differences from the recorded tables and exits with an error if a tolerance is exceeded. The tolerances allow small platform-dependent differences. They assess reproducibility of the discrete calculation.

## What is recorded

| File | Data |
|---|---|
| [nuclear.csv](nuclear.csv) | 485 ball calculations. The cutoffs are $V_0=X^2$ and $S=2B$. The columns after the grids give $B$, positive exchange, positive local subtraction, renormalized difference, mass deficit and twice that deficit divided by $V_0-S$. |
| [orbit.csv](orbit.csv) | 157 contributions on panels of $\log(U_*/\eta)$. The central term includes the logarithmic subtraction. The first return includes both time directions. |
| [windings.csv](windings.csv) | 340 contributions for windings numbered 2 and higher. The last index varies with the grid. The leading tail is added separately. |

[Boundary](boundary.py) works with Coulomb orbits. [Nuclear](nuclear.py) computes the Laguerre shell matrices and triangle integrals. [Orbit](orbit.py) solves the screening equation and evaluates the finite parts and returns. [Time change](reparam.py) checks the parameter dependence of the central subtraction. [Replay](reproduce.py) gives all grid settings.

The total uses the midpoint of a numerically estimated outer-variable interval on the largest nuclear grid at block 160. The return sum uses the extended grid through 160 and then the leading asymptotic term. The two uses of 160 are unrelated. The remaining radial limit, return error and accumulated roundoff have no rigorous error bars here.
