.. highlight:: bash


isosurface
**********

Create isosurfaces (contours) from a component in a plotfile, given
the name of the variable and a value.  The result is written as an MEF
(Marc's element file). In 2D, the contour segments are connected up
into a minimal set of polylines before writing. Optionally, map other
variables to surface, and optionally compute signed distance from this
surface onto the cell-centered mesh of the plotfile.

Usage: ::
   
   ./isosurface2d.gnu.MPI.ex infile=<s> isoCompName=<s> isoVal=<v> [options]

Example: ::

   ./isosurface2d.gnu.MPI.ex InputSamples/isosurface.inp


Tool Options
############

::

   #------------------- IO CONTROL -----------------------------------------------------------
   infile = plt00000                          # Plot file for surface construction
   outfile_base = plt00000_surf               # DEF: infile+isoCompName+time+isoval; Base name for output files
   distance.outfile = plt00000_distance       # DEF: distance; Name of output distance file, see build_distance_function.
   n_files = 64                               # DEF: AMReX default; cap on the number of data files for the distance plotfile (VisMF), clamped to the MPI rank count
   writeSurf = 1                              # [0, 1], DEF: 1; Flag to write surface file.
   surfFormat = MEF                           # [MEF, XDMF], DEF: MEF; MEF (Marcs Element Format) is used by other PeleAnalysis tools.
   surface_is_large = 0                       # [0, 1], DEF: 0; Option for memory-intense surfaces. If the surface is large, write data to disk/clear mem/read up into a single fab.
   chunk_size = 32768                         # Int, DEF: 32768; Only relevant if surface_is_large = 1.
   tmpFile = isoTEMPFILE                      # DEF: isoTEMPFILE; Only relevant if surface_is_large = 1.
   
   #------------------- GRID CONTROL ---------------------------------------------------------
   finestLevel = 1                            # DEF: finest level of plot file; Sets the finest level to read.
   is_per = 1 1 0                             # DEF: 0 0 0; Periodicity of the case (not stored in the plotfile), see Periodic boundaries in the docs.
   nGrow = 1                                  # DEF: 1; Grow cells.
   
   #------------------- VARIABLES ------------------------------------------------------------
   isoCompName = "Y_(H2)"                     # Set the variable name for isosurface computation.
   isoVal = 0.001                             # Set the iso value for isosurface computation.
   #comps = HeatRelease                       # Optional: Additional values to map on the surface.
   
   #------------------- Options ------------------------------------------------------------
   computeArea = 1                            # [0, 1], DEF: 0; Compute surface area (length in 2D) of isosurface.
   check_surface = 1                          # [0, 1], DEF: 1; Warn (stderr) if an element edge is longer than edge_length_tol level-0 cell diagonals.
   edge_length_tol = 1.5                      # DEF: 1.5; Tolerance of check_surface, in level-0 cell diagonals.
   rm_external_elements = true                # [true, false], DEF: true; Remove nodes outside of g1box before merging set with master list.
   build_distance_function = false            # [true, false], DEF: false; create cc signed distance function.
   dmax = 1e-3                                # DEF: dx of coarse level; Maximum distance from surface for build_distance_function.
   verbose = 1                                # [0, 1], DEF: 0; Verbosity
   #collate = 1                                # [0, 1], DEF: 1; Communicate node and element info from all procs to IOProc.


Details
#######

Computing the isosurface requires building a "flattened" representation of the AMR data structure that ignores
covered data, and properly connects cells across coarse-fine interfaces. Once we have a watertight representation of the surface, we make use of the marching squares (in 2D) or marching cubes (3D) strategy to build a watertight contour based on intersections of the surface with the dual grid (see Figure :numref:`fig:isosurface:dual`).

.. raw:: latex

   \begin{center}

.. _fig:isosurface:dual:

.. figure:: ../figs/Isosurface/dualGrid.png
   :width: 3in

   In 2D, the isocontour (in black) is computed from the dual grid
   created by connecting cell centers.  Even with multiple AMR levels the
   dual grid is composed on quads (hexes in 3D), but at the coarse-fine
   interfaces, some of the nodes are degenerate.  Intersections between
   the isocontour and the quad element boundaries are computed by linear
   interpolation between the scalar values of the nodes at either end of
   the segment.  The contour segments (or triangles) are obtained by
   connecting these intersections across the elements.

.. raw:: latex

   \end{center}

The isosurface code contains the following steps:

1. Use AMReX-provided class ``PlotFileData`` to load `isoCompName` field data, and ``FillPatchTwoLevels`` to fill grow cells, including those across periodic boundaries.
2. The location of each valid cell center is computed using :math:`\Delta x` at that level.  The grow cells are set to have all their locations at the center of the coarse cell outside, and the grow data is filled with piecewise constant interpolation. The effect is that the coarse and fine levels are joined in a water-tight way using degenerate quads/hexes, that actually look in 2D either like a triangle (a degenerate quad) or a trapezoid (depending on whether the two grow cells are in the same coarse cell or adjacent ones (see Figure :numref:`fig:isosurface:dual`).
3. Intersections of the isosurface with these element constructs is computed by searching each pair of adjacent nodes around the outside of the polygon for a sign change of (value - isoVal).  When such a condition is found, the location of the intersection is computed by linear interpolation, and the desired additional variables are mapped to the same point.  The intersection is always interpolated from the lower to the higher IntVect of the segment, so that all boxes sharing a segment compute the same node. The result is stored as a pair<Edge,Point>, where Edge is a pair of IntVects defining the endpoints of the segement that is intersected and their associated Amr level ID, and the Point contains the coordinates first, then any other mapped/interpolated variables at that node.  The intersection structs are stored in a map of these pairs, allowing exact comparisons for unique nodes with no floating point comparison issues.
4. Elements on the surface are described as an ordered vector of these iterators into a master map for this rank.
5. Portions of the surface intersecting each valid grid are computed in parallel, and collated onto a single MPI rank. Multiply defined nodes (those with the same pair of IntVect/AmrID) are eliminated and a global numbering of the unique set is created; the element list is merged and the numbering is reconciled.
6. The map representation of the surface is converted to a simple surface representation and written to disk by a single processor.

Periodic boundaries
###################

The plotfile does not store the periodicity of the case; set it with ``is_per``. The default is non-periodic.

- **Non-periodic** (``is_per = 0``): the surface ends at the outermost cell centres. Where the surface reaches a boundary, e.g. a flat flame spanning the domain, a strip of one cell width at that boundary is missing from the surface and its area.
- **Periodic** (``is_per = 1``): the grow cells across a periodic boundary hold the coordinates of their periodic images. A node on a segment that crosses the boundary is interpolated towards the periodic image of the far end that is closest to the near end, and every node is wrapped into the domain. The surface covers exactly one period, without gaps or overlaps, and all nodes of the MEF lie inside the domain, as tools reading it (e.g. ``partStream``) expect. A periodic direction needs at least 3 cells on level 0, otherwise the closest image is ambiguous and isosurface aborts.

Elements that cross a periodic boundary have nodes on both sides of the domain. ``computeArea``, ``check_surface`` and ``binMEF`` (with its own ``is_per``, see :doc:`/basics/data`) measure each element in the minimum image of the periodic directions; other tools that measure elements of the MEF need to do the same.

``check_surface`` guards against such defects at run time: marching squares and cubes cut one cell, so no element edge of a correct surface is longer than a level-0 cell diagonal (elements on coarse levels and at coarse-fine interfaces span coarse cells). A longer edge is reported on stderr with its endpoints, as the surface and its measure are then unreliable.

Signed distance function
########################

Optionally, the code can also return a field containing the signed distance to the isosurface from each valid point in the plotfile structure.  The shape of this data will correspond to that of the original plotfile.  The signed distance is computed, up to a maximum, on all points in the domain. Across periodic boundaries the surface is moved to the periodic image next to each box, so the distance is also correct in cells at a periodic face.

Embedded boundaries
###################

When built with ``USE_EB=TRUE``, cells that are fully covered by the geometry
(``volFrac == 0``) are excluded from the isosurface extraction. The plotfile
must contain the ``volFrac`` field; no geometry inputs are needed. See
:ref:`embedded_boundaries`.

Near the embedded boundary this has two consequences:

- Every dual-grid element that touches a covered cell is dropped. The surface
  therefore ends up to about one cell before the wall instead of reaching it,
  so it is smaller than the true isosurface there.
- Cut cells (``0 < volFrac < 1``) are treated like regular cells: their values
  are interpolated as if they were located at the cell centre, although they
  represent the fluid part of the cell only. This introduces interpolation
  errors of up to about half a cell in the surface position in the cut-cell
  layer.

.. warning::

   ``isosurface`` cannot be built for GPUs: the surface extraction and output
   are host code. A GPU build stops with a compile error. Use a CPU build. See
   :ref:`eb_gpu_support`.
