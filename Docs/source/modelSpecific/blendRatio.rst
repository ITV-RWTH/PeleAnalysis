blendRatio
==========

Description
-----------

``blendRatio`` computes, in one pass over an AMReX plotfile, the local blend
ratio of two or more fuel species,

.. math::

   R_k = \frac{X_k}{\sum_j X_j}
       = \frac{Y_k / W_k}{\sum_j Y_j / W_j},

where the sums run over the species listed in ``fuelNames``. The mean
molecular weight of the mixture cancels, so only the mass fractions and the
molecular weights of the compiled mechanism are needed. For an
NH\ :sub:`3`/H\ :sub:`2` flame, ``R_H2`` is
:math:`X_\mathrm{H_2}/(X_\mathrm{H_2}+X_\mathrm{NH_3})`. The tool also writes the
summed mole fraction of the fuel species,

.. math::

   X_\mathrm{fuel} = \overline{W} \sum_j \frac{Y_j}{W_j},
   \qquad
   \overline{W} = \Big(\sum_i \frac{Y_i}{W_i}\Big)^{-1},

which is used to mask cells with no fuel left: where
:math:`X_\mathrm{fuel} <` ``minFuelMoleFrac``, ``R_<fuel>`` is set to
``fillValue``.

.. note::

   :math:`R_k` describes the fuel *species* present in the cell. It is the
   local composition of the unburnt fuel in the fresh gas and the preheat zone,
   where it shows, for instance, the H\ :sub:`2` enrichment caused by
   differential diffusion. Inside the reaction zone NH\ :sub:`3` decomposes and
   H\ :sub:`2` is formed as an intermediate, so :math:`R_k` no longer describes
   the original fuel, and in the burnt gas both species vanish and the cell is
   masked. For a blend measure that is conserved through the flame, use the
   element-based decomposition ``fuelBlend=1`` of
   :doc:`computeMixtureFraction`. The two agree in the fresh gas.


Usage
-----

.. code-block:: bash

   blendRatio infile=<s> fuelNames="<s> <s> ..." [options]


Input File
----------

.. code-block:: none

   infile          = plt000000
   fuelNames       = H2 NH3
   minFuelMoleFrac = 1e-6
   Aux_Variables   = temp


Parameters
~~~~~~~~~~

``infile``
   Input AMReX plotfile. It must contain the species mass fractions
   ``Y(<species>)`` for all species in the compiled mechanism.

``fuelNames``
   Two or more distinct species of the mechanism. Required.

``minFuelMoleFrac``
   Cells with :math:`X_\mathrm{fuel}` below this get ``fillValue`` for every
   ``R_<fuel>``. Default: ``1e-6``.

``fillValue``
   Value of ``R_<fuel>`` in masked cells. Default: ``-1``.

``outsuffix``
   Suffix appended to the input filename to form the output filename.
   Default: ``_blendRatio``.

``finestLevel``
   Finest AMR level processed. Default: plotfile finest level.

``is_per``
   Periodicity flags in each spatial direction. Default: ``1 1 1``.

``Aux_Variables``
   Variables copied unchanged from the input to the output plotfile.
   Default: none.

``n_files``
   Maximum number of binary files used to write the output plotfile data
   (AMReX ``VisMF::SetNOutFiles``). Default: the AMReX default.


Output
------

A new AMReX plotfile ``<infile>outsuffix`` containing

- ``R_<fuel>`` for each entry of ``fuelNames``, in the given order; they sum
  to one in every unmasked cell
- ``X_fuel`` — summed mole fraction of the fuel species
- any ``Aux_Variables``, copied unchanged


Notes
-----

This tool requires a PelePhysics-enabled build with a chemical mechanism that
contains all ``fuelNames`` species, e.g. ``Chemistry_Model = grimech30`` or
your own NH\ :sub:`3`/H\ :sub:`2` mechanism. Build it from
``Src/ModelSpecificAnalysis`` with ``EBASE=blendRatio``.
