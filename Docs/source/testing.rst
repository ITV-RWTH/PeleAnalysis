.. highlight:: bash

Testing
*******

Functional test suites live in the ``Tests/`` directory at the repository
root. Each subdirectory covers one tool and is self-contained: it provides
synthetic input generators, tool input files, an automated runner, and a
``TESTING.md`` with per-test expected outputs.

Running a suite
###############

::

   cd Tests/<toolname>
   ./run_tests.sh               # compile executables then run all tests
   ./run_tests.sh --no-compile  # skip build, use existing executables in Src/

The runner prints a colour-coded PASS/FAIL line for each assertion and exits
with a non-zero status if any test fails. All artefacts land in
``Tests/<toolname>/testrun/`` and are excluded from version control.

Available suites
################

.. list-table::
   :header-rows: 1
   :widths: 10 35 55

   * - Suite
     - Tool
     - Coverage summary
   * - :doc:`jpdf <testing/jpdf>`
     - Joint PDFs and 2D conditional means
     - 8 scenarios; 2D + 3D serial + 3D MPI (2 and 4 ranks)
   * - :doc:`arithmetics <testing/arithmetics>`
     - Binary field arithmetic (add, subtract, multiply, divide)
     - 15 assertions; round-trip value verification; 3D serial + MPI
   * - :doc:`stream <testing/stream>`
     - Stream construction and stream tube statistics
     - Whole chain against analytic values; periodicity, vanishing field,
       boundary interpolation, four abort paths; 2D + 3D serial + 3D MPI
       (2 and 4 ranks)
   * - :doc:`isosurface <testing/isosurface>`
     - Iso lines and surfaces on periodic domains
     - Measure against a non-periodic reference to round-off; node positions
       and edge lengths; ``binMEF`` binning; distance function; 2D + 3D serial
       + MPI (1 to 4 ranks), uniform and two-level grids
   * - :doc:`repackPlt <testing/repackPlt>`
     - Rewriting plotfiles with a chosen number of data files
     - 49 assertions; exact data comparison; batches of plotfiles; header
       versions, 32/64 bit, verbatim copy of extra content; 3D serial + MPI
       (2 and 4 ranks)
   * - :doc:`computeMixtureFraction <testing/computeMixtureFraction>`
     - Bilger mixture fraction, local equivalence ratio and fuel blend
     - 81 assertions; fresh and burnt NH3/H2 and NH3/H2/CH4 mixtures against
       analytic values; air and fuel limits; abort on inseparable blends
   * - :doc:`blendRatio <testing/blendRatio>`
     - Local blend ratio of fuel species, R_k = X_k / sum_j X_j
     - 30 assertions; NH3/H2 and NH3/H2/CH4 ratios and X_fuel against analytic
       values; masking in burnt gas and air; three abort paths

.. toctree::
   :hidden:

   testing/jpdf
   testing/arithmetics
   testing/stream
   testing/isosurface
   testing/repackPlt
   testing/computeMixtureFraction
   testing/blendRatio

Adding a new suite
##################

1. Create ``Tests/<toolname>/`` with input files and a ``run_tests.sh``
   modelled on ``Tests/jpdf/run_tests.sh``.
2. Set ``SRC_DIR="$SCRIPT_DIR/../../Src"`` so the runner finds the built
   executables.
3. Write a ``TESTING.md`` documenting expected outputs for each test.
4. Add a row to the table above and a subpage under ``Docs/source/testing/``.
