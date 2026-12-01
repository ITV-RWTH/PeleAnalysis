computeMixtureFraction
======================

Description
-----------

``computeMixtureFraction`` computes the Bilger mixture fraction ``Z`` from an
AMReX plotfile. On request it also writes the mass fraction of every element in
the compiled mechanism (one ``Z_<element>`` column each), the local equivalence
ratio ``phi``, and the local composition of a blended fuel, e.g. the H\ :sub:`2`
share of an NH\ :sub:`3`/H\ :sub:`2` fuel. The fuel stream may be a single
species or a blend of several.
The mixture fraction is evaluated from the elemental (C, H, O) composition of
the mixture using the Bilger formulation and the PelePhysics equation of state,
so it is consistent with the compiled chemical mechanism.

For each cell the tool computes

.. math::

   Z = \frac{\beta - \beta_\mathrm{ox}}{\beta_\mathrm{fu} - \beta_\mathrm{ox}},
   \qquad
   \beta = \sum_n \beta_n Y_n

where :math:`\beta_n` are the species Bilger coupling factors built from the
elemental composition and atomic weights, and :math:`\beta_\mathrm{fu}`,
:math:`\beta_\mathrm{ox}` are the values in the pure fuel and oxidizer
streams. The oxidizer stream defaults to air (:math:`Y_{O_2}=0.233`,
:math:`Y_{N_2}=0.767`) and can be overridden.

The fuel stream is a single species by default, but may also be a blend given
as a list of species with their mole or mass fractions — for example an
H\ :sub:`2`/CH\ :sub:`4` mixture. Mole fractions are converted internally with

.. math::

   Y_k = \frac{X_k W_k}{\sum_j X_j W_j}

using the molecular weights of the compiled mechanism.

With ``elementMassFracs=1`` the tool additionally writes the mass fraction of
each element,

.. math::

   Z_e = \sum_n \frac{n_{e,n} A_e}{W_n} Y_n

where :math:`n_{e,n}` is the number of atoms of element :math:`e` in species
:math:`n`, :math:`A_e` the atomic weight and :math:`W_n` the molecular weight.

The element set, its size, its names and its order all come from the compiled
mechanism, so the tool writes one column per element and nothing is dropped. The
order is the mechanism's own and is *not* CHON in general — drm19, for instance,
lists its elements as ``O H C N Ar``, so the columns come out as ``Z_O``,
``Z_H``, ``Z_C``, ``Z_N``, ``Z_Ar``. Select them by name rather than by
position. Because the decomposition is complete, the columns sum to one in every
cell, to the precision of the mechanism's own atomic and molecular weights.
Unlike :math:`Z` they are unnormalised and independent of the chosen fuel and
oxidizer streams, which makes them useful as additional conditioning variables
in their own right.

.. note::

   The Bilger coupling function is built on C, H and O alone, so :math:`Z`
   itself accounts for no other element. That is deliberate for N — the
   formulation excludes it even where the mechanism carries NOx chemistry — and
   harmless for diluents such as Ar and He. Where a mechanism bonds some other
   element to C, H or O, that element is part of the combustion chemistry and
   :math:`Z` cannot see it; the tool prints a warning naming the element and an
   example species. The ``alzeta`` mechanism, which contains fluorine, triggers
   it. The elemental mass fractions are unaffected either way.

Local equivalence ratio
~~~~~~~~~~~~~~~~~~~~~~~

With ``equivRatio=1`` the tool writes the element-based equivalence ratio

.. math::

   \phi = \frac{2\,n_\mathrm{C} + n_\mathrm{H}/2}{n_\mathrm{O}},
   \qquad
   n_e = \sum_k \frac{n_{e,k}}{W_k} Y_k ,

i.e. the oxygen atoms needed to turn all carbon into CO\ :sub:`2` and all
hydrogen into H\ :sub:`2`\ O, divided by the oxygen atoms present. Nitrogen is
taken to end up as N\ :sub:`2` and needs no oxygen, so this is the right
definition for NH\ :sub:`3` (NH\ :sub:`3` + 0.75 O\ :sub:`2`). Because only
conserved element totals enter, :math:`\phi` is the same in the fresh and the
burnt state of a parcel and does not depend on the chosen fuel and oxidizer
streams. Fuel-bound oxygen is counted on the oxygen side, which is the usual
oxygen-based definition for oxygenated fuels. In pure air :math:`\phi = 0`;
where there is no oxygen at all the value is capped at ``phiMax``. The formula
assumes that all C and H come from the fuel, so it does not apply to an
oxidizer that contains H\ :sub:`2`\ O or CO\ :sub:`2`.

Local fuel blend
~~~~~~~~~~~~~~~~

With ``fuelBlend=1`` the element content of each cell is decomposed into
:math:`K+1` source materials: the :math:`K` pure fuel components given by
``fuelNames`` and the oxidizer stream,

.. math::

   n_e = \sum_{k=1}^{K} Z_k\, a_{e,k} + Z_\mathrm{ox}\, a_{e,\mathrm{ox}},

where :math:`a_{e,m}` are the element moles per unit mass of source
:math:`m`. The unknown :math:`Z_k` is the local mass fraction of material that
came from fuel component :math:`k`, and :math:`Z_\mathrm{ox}` the one that came
from the oxidizer. The system is solved in the least-squares sense,
:math:`c = (A^\mathrm{T}A)^{-1}A^\mathrm{T} n`, with the pseudo-inverse built
once before the cell loop. The local fuel mole fractions are then

.. math::

   X_{k,\mathrm{fuel}} = \frac{Z_k / W_k}{\sum_j Z_j / W_j},

so for an NH\ :sub:`3`/H\ :sub:`2` fuel ``X_H2_fuel`` is
:math:`X_\mathrm{H_2}/(X_\mathrm{H_2}+X_\mathrm{NH_3})` locally. For this
two-component case the decomposition reduces to the closed form: the fuel-bound
nitrogen is the total nitrogen minus the air nitrogen tied to the oxygen,
:math:`a = n_\mathrm{N,fuel}/n_\mathrm{H}`, and
:math:`X_\mathrm{H_2,fuel} = (1-3a)/(1-a)`.

Like :math:`\phi`, the blend uses conserved element totals only. It is
therefore unchanged by combustion and independent of the fuel stream
fractions given in ``fuelMoleFracs`` / ``fuelMassFracs``, which only enter
:math:`Z`. :math:`\sum_k Z_k` is a mixture fraction of the whole fuel that
follows each component separately and so shows differential diffusion between
them, unlike the single Bilger :math:`Z`.

The sources can only be told apart if their element signatures are linearly
independent. The tool checks this before touching any data and aborts naming the
offending component. NH\ :sub:`3`/H\ :sub:`2`, H\ :sub:`2`/CH\ :sub:`4`,
NH\ :sub:`3`/H\ :sub:`2`/CH\ :sub:`4` and CH\ :sub:`4`/C\ :sub:`2`\ H\ :sub:`6`
work. CH\ :sub:`4`/C\ :sub:`3`\ H\ :sub:`8`/H\ :sub:`2` does not: three
components but only C and H to separate them.

.. note::

   The decomposition assumes that each source keeps its element ratios. In a
   flame, differential diffusion separates them (most importantly N\ :sub:`2`
   from O\ :sub:`2` in the air), which shows up as a non-zero
   ``blendResidual``. The relative element-space residual of the fit is written
   for every cell. Close to pure oxidizer the fuel signal, e.g. the
   fuel-bound N in an NH\ :sub:`3` flame, is a small difference of large
   numbers. ``X_<fuel>_fuel`` is therefore set to ``blendFill`` wherever
   :math:`\sum_k Z_k <` ``blendZmin``. The ``Z_<fuel>`` columns are always
   written unmasked and unclipped; negative values there indicate exactly this
   noise.

For a reaction progress variable, use the :doc:`../analysis/progVar` tool.


Usage
-----

.. code-block:: bash

   computeMixtureFraction infile=<s> [options]


Input File
----------

The program is controlled via command-line arguments or an input file with
the following structure:

.. code-block:: none

   infile           = plt000000
   fuelNames        = H2 CH4
   fuelMoleFracs    = 0.95 0.05
   elementMassFracs = 1
   finestLevel      = 2
   Aux_Variables    = density temp

For an NH\ :sub:`3`/H\ :sub:`2`/air flame, the mixture fraction, the
equivalence ratio and the local H\ :sub:`2` share of the fuel come out of one
run:

.. code-block:: none

   infile        = plt000000
   fuelNames     = NH3 H2
   fuelMoleFracs = 0.6 0.4
   equivRatio    = 1
   fuelBlend     = 1


Parameters
~~~~~~~~~~

``infile``
   Input AMReX plotfile. It must contain the species mass fractions
   ``Y(<species>)`` for all species in the compiled mechanism.

``fuelName``
   Name of the fuel species defining the pure-fuel stream
   :math:`\beta_\mathrm{fu}`, when the fuel is a single species.
   Default: ``H2``.

``fuelNames``
   Species making up a blended fuel stream, e.g. ``H2 CH4``. Supply the
   composition with either ``fuelMoleFracs`` or ``fuelMassFracs``. Overrides
   ``fuelName`` when given.

``fuelMoleFracs``
   Mole fractions of the ``fuelNames`` species. Normalised internally, so
   they need not sum exactly to one.

``fuelMassFracs``
   Mass fractions of the ``fuelNames`` species, as an alternative to
   ``fuelMoleFracs``. Giving both is an error.

``elementMassFracs``
   Set to ``1`` to also write one ``Z_<element>`` column for every element in
   the compiled mechanism. The number of columns and their names therefore
   depend on the mechanism. Default: ``0``.

``equivRatio``
   Set to ``1`` to also write the local equivalence ratio ``phi``.
   Default: ``0``.

``phiMax``
   Value written for ``phi`` where the cell holds no oxygen (pure fuel).
   Default: ``1e10``.

``fuelBlend``
   Set to ``1`` to decompose every cell into the ``fuelNames`` components plus
   the oxidizer and write ``Z_<fuel>``, ``Z_ox``, ``X_<fuel>_fuel`` and
   ``blendResidual``. At most 8 fuel components. Default: ``0``.

``blendZmin``
   Cells whose total fuel-derived mass fraction :math:`\sum_k Z_k` is below
   this get ``blendFill`` for ``X_<fuel>_fuel``. Default: ``1e-3``.

``blendFill``
   Fill value for masked ``X_<fuel>_fuel`` cells. Default: ``-1``.

``YO2ox``
   O\ :sub:`2` mass fraction of the oxidizer stream used for
   :math:`\beta_\mathrm{ox}`. Default: ``0.233`` (air).

``YN2ox``
   N\ :sub:`2` mass fraction of the oxidizer stream used for
   :math:`\beta_\mathrm{ox}`. Default: ``0.767`` (air).

``outsuffix``
   Suffix appended to the input filename to form the output filename.
   Default: ``_ZC``.

``finestLevel``
   Finest AMR level up to which the field is computed.
   Default: plotfile finest level.

``is_per``
   Periodicity flags in each spatial direction (0: non-periodic, 1: periodic).
   Default: ``1 1 1``.

``Aux_Variables``
   Names of variables copied unchanged from the input plotfile to the output
   plotfile, for carrying through fields the tool does not otherwise write.
   Default: none.

``n_files``
   Maximum number of binary files used to write the output plotfile data
   (AMReX ``VisMF::SetNOutFiles``). Lower this to reduce the number of files
   created for large parallel post-processing runs. AMReX clamps the value to
   the number of MPI ranks, so a serial run always writes a single data file.
   Default: the AMReX default.


Output
------

A new AMReX plotfile named ``<infile>outsuffix`` (by default
``<infile>_ZC``) containing:

- ``Z`` — Bilger mixture fraction
- ``Z_<element>``, one per element in the compiled mechanism and in the
  mechanism's own order — elemental mass fractions, only when
  ``elementMassFracs=1``
- ``phi`` — local equivalence ratio, only when ``equivRatio=1``
- only when ``fuelBlend=1``, in this order: ``Z_<fuel>`` per fuel component,
  ``Z_ox``, ``X_<fuel>_fuel`` per fuel component, ``blendResidual``
- any ``Aux_Variables`` requested, copied unchanged from the input

The output inherits the domain geometry, coordinate system, and box
structure from the input plotfile.


Typical Applications
--------------------

- Mixture-fraction conditioning of reacting-flow data
- Local equivalence ratio and fuel blend in NH\ :sub:`3`/H\ :sub:`2` and
  other blended-fuel flames, e.g. to quantify the differential diffusion of
  H\ :sub:`2`
- Flamelet and manifold post-processing
- Diagnostics of partially premixed and non-premixed combustion


Notes
-----

This tool requires a PelePhysics-enabled build. The chemical mechanism is
compiled in at build time and determines the species list and the elemental
composition used to build the Bilger factors; the tool cannot be used with a
generic AMReX build.
