.. highlight:: bash

isosurface
**********

Covers the :doc:`isosurface </analysis/isosurface>` tool on periodic domains:
iso lines (2D) and iso surfaces (3D) that cross periodic boundaries, on uniform
and two-level grids.

**Location:** ``Tests/isosurface/``

Expected values
###############

All cases use the iso line :math:`c = 0.5` of
:math:`c = \cos(2\pi x)\cos(2\pi y)`. It has two congruent closed lines per unit
square. The reference length :math:`L_{ref}` is measured on the non-periodic
window :math:`[0.25, 0.75]^2`, which holds one of them alone. The periodic cases
shift the field by 10 cells, so their cell centres coincide with those of the
reference window, and one line reaches less than a cell across both periodic
boundaries. The measure must therefore be :math:`2 L_{ref}` in 2D and
:math:`0.5 L_{ref}` in 3D (the 2D lines extruded over :math:`z \in [0, 0.25]`),
to round-off. ``check_mef.py`` measures the MEF in the minimum image of the
periodic directions and also checks that every node lies inside the domain,
that no element edge is longer than 1.5 finest cell diagonals, and that no two
distinct nodes coincide.

The seam-snap cases use a periodic domain of side 0.1 with 48 cells, where
:math:`(x + L) - L \ne x` for the cell centres next to the periodic seam. The
field peaks at exactly the iso value in those cells, so every node snaps to a
cell centre that is reached both from inside the domain and across the seam;
each such point must become one node.

Test matrix
###########

.. list-table::
   :header-rows: 1
   :widths: 10 35 55

   * - #
     - Feature
     - Pass criterion
   * - Ref
     - Reference line, non-periodic
     - Within 0.2% of the exact length; nodes inside; no long edge
   * - per_2d
     - Iso lines across periodic boundaries (2D)
     - Measure :math:`2 L_{ref}` (MEF and ``computeArea``); nodes inside the
       domain; no long edge
   * - per_amr_2d
     - As per_2d on two levels
     - As per_2d
   * - per_3d
     - Iso surfaces across periodic boundaries (3D)
     - Measure :math:`0.5 L_{ref}` (MEF and ``computeArea``); nodes inside the
       domain; no long edge
   * - per_amr_3d
     - As per_3d on two levels
     - As per_3d
   * - surface check
     - Run-time ``check_surface`` of isosurface, all cases above
     - No element edge longer than 1.5 level-0 cell diagonals reported
   * - binMEF
     - ``binMEF`` with ``is_per`` on per_2d, per_amr_2d, per_3d, per_amr_3d,
       7 x 5 bins in :math:`x, y`
     - Total and sum of bins equal the measure, to :math:`10^{-9}`
   * - MPI
     - per_2d, per_amr_2d, per_3d, per_amr_3d on 1 to 4 ranks (skipped without
       ``mpicxx`` or ``mpirun``)
     - Measure and ``computeArea`` as above; element and node counts equal to
       the serial run
   * - distance
     - ``build_distance_function`` on per_3d
     - Next to the surface, also across the periodic faces,
       :math:`|d|` is at most a cell diagonal (``check_sdf.py``, needs numpy)
   * - seam snap
     - Iso value equal to the cell values next to the periodic seam, 2D and 3D
     - No coincident nodes; nodes inside the domain; no long edge
