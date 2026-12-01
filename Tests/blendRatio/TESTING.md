# blendRatio Test Suite

Tests for `Src/ModelSpecificAnalysis/blendRatio.cpp`, which writes
`R_<fuel> = X_<fuel> / sum_j X_j` over the species in `fuelNames`, plus the
summed fuel mole fraction `X_fuel`.

## Running

```bash
cd Tests/blendRatio
./run_tests.sh               # compile + run
./run_tests.sh --no-compile  # use existing executables
```

The runner builds `generateTestPlt`, the PelePhysics SUNDIALS library and
`blendRatio` against `grimech30`. The test plotfiles, the Header renaming and
the value checker are shared with `Tests/computeMixtureFraction/`
(`make_inputs.py`, `rename_vars.py`, `check_plt_value.py`). Artefacts land in
`testrun/`.

## Tests

| Phase | Feature | Pass criterion |
|-------|---------|----------------|
| 3 | NH3/H2 = 0.6/0.4 fresh | `R_H2 = 0.4`, `R_NH3 = 0.6`, `X_fuel` analytic, nComp = 3, `Aux_Variables` copied |
| 4 | NH3/H2/CH4 = 0.5/0.3/0.2 fresh | `R_NH3 = 0.5`, `R_H2 = 0.3`, `R_CH4 = 0.2`, `X_fuel` analytic |
| 5 | Burnt gas / air | `X_fuel = 0`, `R_<fuel> = fillValue` (default -1, custom -7); `minFuelMoleFrac = 0.9` masks the fresh gas |
| 6 | Errors | one fuel, unknown species, duplicate species abort with a message; no output |

30 assertions in total, including the build checks.
