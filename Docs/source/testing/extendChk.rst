.. highlight:: bash

extendChk
*********

Covers the :doc:`extendChk </analysis/extendChk>` tool (extending the domain
of a PeleLMeX checkpoint).

**Location:** ``Tests/extendChk/``

The input is a synthetic 2D checkpoint written by ``make_test_chk.py``: three
levels (ratio 2), 32x64 level-0 cells on [0,1]x[0,2], fine boxes touching the
low and high y and the high x boundary, and the MultiFabs ``state``
(cell-centred, 3 components, 2 ghost cells), ``gradp`` (1 ghost cell), ``p``
(nodal, 1 ghost cell) and ``aux`` (no ghost cells), each cell with a unique
analytic value. ``check_chk.py`` reads the VisMF headers and data files
directly and checks every valid cell: original values inside the original
domain, the boundary value of the column (extrude) or the periodic copy
(duplicate) in the added part, fine boxes inside the level below, finite
ghost cells, ``Header`` lines and other files unchanged.

.. list-table::
   :header-rows: 1
   :widths: 5 45 50

   * - #
     - Feature
     - Level-0 cells added
   * - 1
     - Extrude at y high, ``new_length=3.0``
     - 32
   * - 2
     - Extrude at y high, ``add_fraction=0.3`` (rounded to the blocking factor)
     - 24
   * - 3
     - Duplicate at y high, ``add_fraction=1.0``
     - 64
   * - 4
     - Duplicate at y high, ``add_fraction=0.5`` (cropped copy)
     - 32
   * - 5
     - Extrude at y low, ``new_length=2.5``
     - 16
   * - 6
     - Duplicate at y low, ``add_fraction=1.5``
     - 96
   * - 7
     - Duplicate in x, periodic
     - 32
   * - 8
     - Extrude at x low, ``add_fraction=0.25``
     - 8
   * - 9
     - Input checkpoint unchanged after tests 1--8
     -
   * - MPI
     - Tests 1 and 6 on 4 ranks
     - Data identical to the serial output
   * - 12--19
     - Both or no size option, shrinking ``new_length``, ``side=mid``,
       ``mode=copy``, missing ``infile``, checkpoint of an EB build,
       ``outfile`` = ``infile``
     - Tool aborts without output; input untouched
