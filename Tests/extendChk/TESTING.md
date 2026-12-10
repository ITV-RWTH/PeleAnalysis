# extendChk Test Suite

Tests for `extendChk.cpp` on a synthetic 2D PeleLMeX-style checkpoint written
by `make_test_chk.py`: three levels (ratio 2), 32x64 level-0 cells on
[0,1]x[0,2], fine boxes touching the low and high y boundary and the high x
boundary, and four MultiFabs per level (`state` cell-centred with 3
components and 2 ghost cells, `gradp` with 1 ghost cell, `p` nodal with 1
ghost cell, `aux` without ghost cells). Every cell holds a unique analytic
value. `check_chk.py` reads the VisMF headers and data files directly
(versions 1–4) and checks every valid cell; it does not depend on any AMReX
tool.

---

## Running the test suite

```bash
cd Tests/extendChk
./run_tests.sh               # compile + run all tests
./run_tests.sh --no-compile  # skip build, use existing executables in Src/
```

The tool only compiles in 2D without EB, OpenMP or GPU support (`#error`
otherwise). The script compiles `extendChk` (2D serial and MPI,
`USERSuffix=.extendChk`),
writes the input checkpoint and runs all tests. All artefacts land in
`testrun/`. Without `mpirun`/`mpiexec` the MPI tests are skipped. Python 3
with numpy is required.

---

## Tests

`check_chk.py` passes when the Header lines other than `prob_lo`, `prob_hi`
and the BoxArrays are unchanged, `prob_lo`/`prob_hi` moved by the expected
number of level-0 cells, every valid cell holds the original value (inside
the original domain) or the boundary value of its column (extrude) or the
periodic copy (duplicate), every fine box lies in the level below, all data
including ghost cells are finite and all other files are byte-identical.

| # | Test | Options | Cells added (level 0) |
|---|------|---------|-----------------------|
| 1 | Extrude at y high, by length | `new_length=3.0` | 32 |
| 2 | Extrude at y high, by fraction, rounded to the blocking factor | `add_fraction=0.3` | 24 (19.2 → 24) |
| 3 | Duplicate at y high, one full copy | `mode=duplicate add_fraction=1.0` | 64 |
| 4 | Duplicate at y high, half a copy | `mode=duplicate add_fraction=0.5` | 32 |
| 5 | Extrude at y low | `side=lo new_length=2.5` | 16 |
| 6 | Duplicate at y low, 1.5 copies | `side=lo mode=duplicate add_fraction=1.5` | 96 |
| 7 | Duplicate in x (periodic) | `dir=0 mode=duplicate add_fraction=1.0 is_per="1 0"` | 32 |
| 8 | Extrude at x low | `dir=0 side=lo add_fraction=0.25` | 8 |
| 9 | Input unchanged after tests 1–8 | | |
| 10–11 | Tests 1 and 6 on 4 MPI ranks equal the serial output | | |
| 12–19 | Abort without output: both or no size option, shrinking `new_length`, `side=mid`, `mode=copy`, missing `infile`, checkpoint of an EB build (extra Header line, `make_test_chk.py --eb`), `outfile` = `infile` (input unchanged) | | |
