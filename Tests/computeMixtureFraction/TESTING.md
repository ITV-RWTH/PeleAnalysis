# computeMixtureFraction Test Suite

Tests for `Src/ModelSpecificAnalysis/computeMixtureFraction.cpp`: the Bilger
mixture fraction `Z`, the local equivalence ratio `phi` (`equivRatio=1`) and
the local fuel blend decomposition (`fuelBlend=1`).

---

## Running the test suite

```bash
cd Tests/computeMixtureFraction
./run_tests.sh               # compile + run all tests
./run_tests.sh --no-compile  # skip build, use existing executables
```

The runner builds `generateTestPlt` (in `Src/`), the PelePhysics SUNDIALS
third-party library and `computeMixtureFraction` against the PelePhysics
`grimech30` mechanism, which carries NH3, H2, CH4 and C3H8. The PelePhysics
submodule and its `amrex` and `sundials` submodules must be checked out.
Python 3 is required. All artefacts land in `testrun/`.

---

## How the test plotfiles are made

`make_inputs.py` computes constant-composition mixtures from the element balance
and writes one `generateTestPlt` input per case, plus the analytical expected
values in `testrun/expected.sh`. generateTestPlt cannot name a field
`Y(<species>)`, so every species is written as a placeholder `s<i>`, and
`rename_vars.py` renames them in the plotfile Header in mechanism order. The
oxidizer is the tool's default air (`Y_O2 = 0.233`, `Y_N2 = 0.767`).

| Plotfile            | Composition                                                       |
|---------------------|-------------------------------------------------------------------|
| `plt_nh3h2_fresh`   | NH3/H2 = 0.6/0.4 (mole) with air, phi = 0.8                       |
| `plt_nh3h2_burnt`   | complete-combustion products of the above (H2O, N2, O2)           |
| `plt_blend3_fresh`  | NH3/H2/CH4 = 0.5/0.3/0.2 with air, phi = 0.9                      |
| `plt_blend3_burnt`  | complete-combustion products of the above (H2O, CO2, N2, O2)      |
| `plt_air`           | pure air                                                          |
| `plt_fuel`          | pure NH3/H2 = 0.6/0.4 fuel                                        |

---

## Tests

| Phase | Feature | Pass criterion |
|-------|---------|----------------|
| 3 | NH3/H2, fresh and burnt | `Z`, `phi`, `Z_NH3`, `Z_H2`, `Z_ox`, `X_NH3_fuel = 0.6`, `X_H2_fuel = 0.4` match the analytical values to 1e-10; `blendResidual` < 1e-12; all output names present |
| 3 | Fuel stream independence | Running with `fuelMoleFracs = 0.2 0.8` leaves `phi` and `X_H2_fuel` unchanged |
| 4 | NH3/H2/CH4, fresh and burnt | `Z`, `phi`, `Z_<fuel>` and `X_<fuel>_fuel` for all three components exact; residual < 1e-12 |
| 5 | Pure air | `Z = 0`, `phi = 0`, `Z_ox = 1`, `X_*_fuel = blendFill` (default -1 and a custom -7) |
| 5 | Pure fuel | `Z = 1`, `phi = phiMax`, `Z_ox = 0`, `X_H2_fuel = 0.4` |
| 6 | Rank-deficient blend | `fuelNames = CH4 C3H8 H2` aborts with "cannot be told apart"; no output written |
| 6 | Defaults | Without the new flags the output holds `Z` only |

81 assertions in total, including the build and plotfile generation checks.
