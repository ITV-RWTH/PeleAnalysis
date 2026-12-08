.. highlight:: bash

blendRatio
**********

Covers the :doc:`blendRatio </modelSpecific/blendRatio>` tool (local blend
ratio of fuel species).

**Location:** ``Tests/blendRatio/``

The tool is built against the PelePhysics ``grimech30`` mechanism. The
constant-composition plotfiles and their analytical values come from
``Tests/computeMixtureFraction/make_inputs.py``.

.. list-table::
   :header-rows: 1
   :widths: 5 35 60

   * - #
     - Feature
     - Pass criterion
   * - 1
     - NH\ :sub:`3`/H\ :sub:`2` = 0.6/0.4, fresh
     - ``R_H2 = 0.4``, ``R_NH3 = 0.6``, ``X_fuel`` analytic, nComp = 3,
       ``Aux_Variables`` copied
   * - 2
     - NH\ :sub:`3`/H\ :sub:`2`/CH\ :sub:`4` = 0.5/0.3/0.2, fresh
     - All three ratios and ``X_fuel`` exact
   * - 3
     - Burnt gas, air, ``minFuelMoleFrac``
     - ``X_fuel = 0`` and ``R_<fuel> = fillValue`` where no fuel is left
   * - 4
     - Error handling
     - One fuel, unknown species and duplicate species abort with a message

Run with::

   cd Tests/blendRatio
   ./run_tests.sh
