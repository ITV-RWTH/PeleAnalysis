.. highlight:: bash

Tests
*****

Functional test suites for PeleAnalysis tools. Each subdirectory contains
synthetic plotfile generators, tool input files, an automated test runner,
and detailed documentation.

Running
#######

Each suite provides a ``run_tests.sh`` script that compiles the required
executables, generates synthetic plotfiles, and validates all test cases::

   cd Tests/jpdf
   ./run_tests.sh               # compile + run (requires AMReX build env)
   ./run_tests.sh --no-compile  # skip build, use existing executables in Src/

All test artefacts are written to a ``testrun/`` subdirectory inside the suite
and can be deleted freely.

Available suites
################

.. list-table::
   :header-rows: 1
   :widths: 20 35 45

   * - Directory
     - Tool
     - Coverage
   * - ``jpdf/``
     - Joint PDFs and 2D conditional means
     - 8 scenarios: all output formats, condMean, conditioning modes 0/1/2,
       norm_cVal, temporal averaging; 2D + 3D serial + 3D MPI (2 and 4 ranks)
   * - ``arithmetics/``
     - Binary field arithmetic (add, subtract, multiply, divide)
     - 15 assertions: all four operators, divide-by-zero detection/bypass,
       output naming, round-trip value verification, error handling, 3D MPI
       (2 and 4 ranks)
   * - ``stream/``
     - Stream construction (``partStream``) and stream tube statistics
       (``streamBinTubeStats``)
     - 60 assertions: the whole chain against analytically known values,
       periodic crossing, vanishing vector field, interpolation next to a
       non-periodic wall, four abort paths; 2D + 3D serial + 3D MPI (2 and
       4 ranks)
   * - ``isosurface/``
     - Iso lines and surfaces (``isosurface``) on periodic domains
     - 86 assertions: measure against a non-periodic reference to round-off,
       node positions and edge lengths, ``binMEF`` binning, distance function;
       2D + 3D serial + MPI (1 to 4 ranks), uniform and two-level grids
   * - ``repackPlt/``
     - Rewriting plotfiles with a chosen number of data files (``n_files``)
     - 49 assertions: exact box-by-box data comparison, file counts, batches
       of plotfiles, verbatim copy of Header and extra content, VisMF header
       version 4, 32/64-bit precision, error handling, 3D MPI (2 and 4 ranks,
       rank cap)
   * - ``computeMixtureFraction/``
     - Bilger mixture fraction, local equivalence ratio and fuel blend
       (built with the PelePhysics ``grimech30`` mechanism)
     - 81 assertions: fresh and burnt NH3/H2/air and NH3/H2/CH4/air mixtures
       against analytic values, fuel-stream independence of phi and the blend,
       air and fuel limits, abort on an inseparable blend
   * - ``blendRatio/``
     - Local blend ratio of fuel species (grimech30)
     - 30 assertions: R_H2 = X_H2/(X_H2+X_NH3) and a three-fuel blend against
       analytic values, X_fuel, masking in burnt gas and air, abort paths;
       reuses the computeMixtureFraction plotfile generator

Adding a new suite
##################

1. Create ``Tests/<toolname>/`` with input files and a ``run_tests.sh``
   modelled on ``Tests/jpdf/run_tests.sh``.
2. Set ``SRC_DIR="$SCRIPT_DIR/../../Src"`` to point at the source tree.
3. Add a ``TESTING.md`` documenting expected outputs.
4. Register the suite in ``Docs/source/testing.rst``.
