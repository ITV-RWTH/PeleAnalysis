enstrophy
=========

Description
-----------

``enstrophy`` computes the local enstrophy

.. math::

   \Omega = \frac{1}{2} |\boldsymbol{\omega}|^2, \qquad
   \boldsymbol{\omega} = \nabla \times \boldsymbol{u}

from AMReX plotfiles written by PeleLMeX. It writes a new plotfile with the
enstrophy field and reports its volume integral and volume average, optionally
also density-weighted.

Usage
-----

.. code-block:: bash

   enstrophy3d.gnu.MPI.OMP.ex infile=FILE [FILE ...] [OPTIONS]

or with an input file:

.. code-block:: bash

   enstrophy3d.gnu.MPI.OMP.ex enstrophy.inp


Input File
----------

.. code-block:: none

   infile = plt00000 plt00010
   finestLevel = 2

   half = 1
   useMagVort = 1
   writeVort = 0
   favre = 0

   is_per = 1 1 0
   sym_dir = 0 0 0


Parameters
~~~~~~~~~~

``infile``
   Path to one or more AMReX plotfiles. Each one is processed independently.

``outfile``
   Output plotfile name; the integrals are written to ``<outfile>.dat``.
   Can only be used with a single ``infile``.
   Default: ``<infile>_enstrophy``, next to the input plotfile.

``finestLevel``
   Finest AMR level to use.
   Default: plotfile finest level.

``half``
   ``1``: :math:`\Omega = 0.5 |\omega|^2`, ``0``: :math:`\Omega = |\omega|^2`.
   Default: ``1``.

``useMagVort``
   ``1``: compute the enstrophy from ``mag_vort`` if the plotfile contains it,
   otherwise from the velocity gradients. ``0``: always use the velocity
   gradients.
   Default: ``1``.

``writeVort``
   ``1``: also write the vorticity components. They cannot be recovered from
   ``mag_vort``, so this always uses the velocity gradients.
   Default: ``0``.

``favre``
   ``1``: also compute the density-weighted integrals. Requires ``density``.
   Default: ``0``.

``is_per``
   Periodicity flags in each spatial direction (0: non-periodic, 1: periodic).
   Only used for the velocity gradients.
   Default: ``0 0 0``.

``sym_dir``
   Symmetry flags in each spatial direction (0: non-symmetric, 1: symmetric).
   Applies to both ends of a non-periodic direction. Only used for the velocity
   gradients.
   Default: ``0 0 0``.

``n_files``
   Maximum number of binary files used to write the output plotfile data
   (AMReX ``VisMF::SetNOutFiles``). AMReX clamps the value to the number of MPI
   ranks, so a serial run always writes a single data file.
   Default: the AMReX default.

``verbose``
   Enable verbose plotfile reading if present.


Output
------

A new AMReX plotfile ``<infile>_enstrophy`` containing, on all levels:

- ``enstrophy``
- ``x_vorticity``, ``y_vorticity``, ``z_vorticity`` (only with ``writeVort=1``)

A text file ``<infile>_enstrophy.dat`` with a header line and one line of data
(also printed to the screen):

- ``time``: time of the plotfile
- ``volume``: integration volume :math:`V = \sum dV`
- ``enstrophy_integral``: :math:`E = \sum \Omega \, dV`
- ``enstrophy_average``: :math:`E / V`
- ``rho_integral``: :math:`\sum \rho \, dV` (only with ``favre=1``)
- ``rho_enstrophy_integral``: :math:`\sum \rho \Omega \, dV` (only with
  ``favre=1``)
- ``enstrophy_favre``: ratio of the previous two (only with ``favre=1``)

Cells covered by a finer level are masked, so every location is counted once,
on the finest level available up to ``finestLevel``.


Numerical Method
----------------

The velocity gradients are second-order central differences on each level.
Ghost cells at coarse-fine interfaces are filled by the AMReX ``MLMG`` linear
operator, as in :doc:`grad` and :doc:`qCriterion`.

At non-periodic boundaries that are not symmetry planes, a 3-point one-sided
difference is used. This differs from ``grad`` and ``qCriterion``, which
impose a zero normal gradient there and so underestimate the shear at walls.

If the plotfile contains ``volFrac`` (embedded boundaries), :math:`dV` is
multiplied by ``volFrac`` and covered cells (``volFrac`` = 0) are skipped; the
output fields are zero there. Next to covered cells the gradients are
one-sided, so values inside the solid are never used.


Typical Applications
--------------------

- Decay or growth of enstrophy in turbulent flows
- Vortical-structure visualization
- Comparing the resolution of small scales between simulations

Notes
-----

The tool must be compiled with ``DIM=3``. Without ``mag_vort``, the plotfile
must contain ``x_velocity``, ``y_velocity`` and ``z_velocity``.

The result depends on the resolution: central differences underestimate the
gradients of poorly resolved structures. This also applies to ``mag_vort``,
which PeleLMeX computes with the same differences.
