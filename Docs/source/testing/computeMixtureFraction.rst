.. highlight:: bash

computeMixtureFraction
**********************

Covers the :doc:`computeMixtureFraction </modelSpecific/computeMixtureFraction>`
tool: Bilger mixture fraction, local equivalence ratio and local fuel blend.

**Location:** ``Tests/computeMixtureFraction/``

The tool is built against the PelePhysics ``grimech30`` mechanism. The test
plotfiles are constant-composition mixtures computed from the element balance
by ``make_inputs.py``: NH\ :sub:`3`/H\ :sub:`2`/air at :math:`\phi = 0.8` and
NH\ :sub:`3`/H\ :sub:`2`/CH\ :sub:`4`/air at :math:`\phi = 0.9`, each fresh and
fully burnt, plus pure air and pure fuel.

.. list-table::
   :header-rows: 1
   :widths: 5 35 60

   * - #
     - Feature
     - Pass criterion
   * - 1
     - NH\ :sub:`3`/H\ :sub:`2`, fresh and burnt
     - ``Z``, ``phi``, ``Z_<fuel>``, ``Z_ox`` and ``X_<fuel>_fuel`` match the
       analytical values to 1e-10; ``blendResidual`` below 1e-12
   * - 2
     - Fuel stream independence
     - A different ``fuelMoleFracs`` leaves ``phi`` and ``X_H2_fuel`` unchanged
   * - 3
     - NH\ :sub:`3`/H\ :sub:`2`/CH\ :sub:`4`, fresh and burnt
     - All three components recovered exactly
   * - 4
     - Pure air / pure fuel
     - ``phi = 0`` / ``phiMax``; ``X_<fuel>_fuel`` masked with ``blendFill`` in air
   * - 5
     - Rank-deficient blend (CH\ :sub:`4`/C\ :sub:`3`\ H\ :sub:`8`/H\ :sub:`2`)
     - Aborts with a message; no output written
   * - 6
     - Defaults
     - Without the new flags the output holds ``Z`` only

Run with::

   cd Tests/computeMixtureFraction
   ./run_tests.sh
