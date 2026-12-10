.. highlight:: bash

extendChk
*********

Extend the domain of a PeleLMeX checkpoint in one direction, at its lower or upper side, so that a simulation can be continued on a larger domain. A typical use is a flame that has grown too close to the outflow boundary: the checkpoint is extended at the outlet and the run is restarted on the longer domain, with all fields, the auxiliary variables (e.g. passive tracers), the pressure and the reaction terms of the checkpoint.

Every MultiFab of every level (``state``, ``gradp``, ``p``, ``aux``, ``divU``, ``I_R``, ... — all ``Level_<l>/<mf>_H`` found in the checkpoint) keeps its data in the original domain. The added cells are filled in one of two ways:

* ``mode = extrude``: each added cell takes the value of the boundary cell of the original domain in the same column (for nodal data such as ``p``, the boundary node). On finer levels, every box that touches the extended side is extended to the new boundary, so the AMR hierarchy stays properly nested. The first regrid after the restart removes the refinement that is not needed.
* ``mode = duplicate``: the added cells hold a periodic copy of the original domain (several copies, the last one cropped, if more than one domain length is added). The boxes of every level are duplicated together with the data. This suits directions that are periodic in the simulation. On nodal data, nodes shared by two copies keep the value of the copy nearer the original domain.

The size of the extension is given either as the new domain length or as the fraction of the current length to add. The number of level-0 cells added is rounded up to a multiple of ``blocking_factor``; the cell size is unchanged. The checkpoint ``Header`` gets the new domain coordinates and BoxArrays, all other lines of the ``Header`` (step, time, time steps, ambient pressure, typical values, ...) and all other files (``PeleLMeX_job_info``, ...) are copied unchanged. Ghost cells are filled from neighbouring boxes and periodic images, and outside non-periodic boundaries with the nearest cell inside the domain.

After the extension, PeleLMeX is restarted from the new checkpoint with ``amr.n_cell``, ``geometry.prob_lo`` and ``geometry.prob_hi`` set to the values the tool prints at the end. Everything else in the inputs stays as it was.

.. note::

   Any structure that crosses the extruded boundary becomes a band across the whole extension. For example, unburnt gas that reaches an outflow boundary is extruded into long fronts normal to the boundary. The flow corrects this within a short time, but while these fronts burn out, integral quantities such as the total fuel consumption are temporarily increased. Account for this transient when evaluating statistics after the restart, or extend from a checkpoint in which the boundary row is in a uniform state (e.g. fully burnt gas).

.. note::

   For ``side = lo`` the original data are shifted in index space by the number of added cells, and ``geometry.prob_lo`` moves; quantities defined by coordinates in the inputs (e.g. inflow positions, flame standoff) may need adjusting.

Usage: ::

   ./extendChk2d.gnu.ex infile=<s> outfile=<s> (new_length=<r> | add_fraction=<r>) [options]
   mpirun -np <N> ./extendChk2d.gnu.MPI.ex ./InputsSamples/extendChk.inp

Examples: ::

   # double the domain at the outlet (y high), extruding the outflow state
   ./extendChk2d.gnu.ex infile=chk33000 outfile=chk33000_ext add_fraction=1.0 is_per="1 0" blocking_factor=16
   # append a periodic copy in x
   ./extendChk2d.gnu.ex infile=chk33000 outfile=chk33000_2x dir=0 mode=duplicate add_fraction=1.0 is_per="1 0"

Tool Options
#############

::

   #------------------- IO CONTROL -----------------------------------------------------------
   infile      = chk33000                     # PeleLMeX checkpoint to extend
   outfile     = chk33000_ext                 # Extended checkpoint (must differ from infile)

`infile` is the checkpoint directory. `outfile` is the new checkpoint; if it exists already, it is renamed to ``<outfile>.old.<id>`` (standard AMReX behaviour). The tool aborts without writing anything if `outfile` is `infile`, if `infile` is not a checkpoint, or if any option is invalid.

::

   #------------------- EXTENSION ------------------------------------------------------------
   dir         = 1                            # DEF: AMREX_SPACEDIM-1; Direction to extend
   side        = hi                           # [lo, hi], DEF: hi; Side of the domain to extend
   mode        = extrude                      # [extrude, duplicate], DEF: extrude; Fill of the new cells
   add_fraction = 1.0                         # Fraction of the current length to add, or
   # new_length = 0.4622                      # new domain length in dir (give exactly one)

`dir` and `side` select the boundary that is moved. `mode` selects how the added cells are filled (see above). Exactly one of `new_length` (new length of the domain in `dir`, in the units of the checkpoint) and `add_fraction` (fraction of the current length to add, e.g. ``1.0`` doubles the domain) must be given; the result must be longer than the current domain.

::

   #------------------- GRID -----------------------------------------------------------------
   ref_ratio       = 2                        # DEF: 2; One value or one per level, as amr.ref_ratio
   blocking_factor = 16                       # DEF: 8; Level-0 cells added are a multiple of this
   max_grid_size   = 64                       # DEF: 32; Max size of the added boxes
   is_per          = 1 0                      # DEF: 0 0; Periodicity, used to fill ghost cells

The checkpoint does not store the refinement ratios, so `ref_ratio` must match ``amr.ref_ratio`` of the run (one value for all levels or one per level). The number of added level-0 cells is a multiple of `blocking_factor`; use ``amr.blocking_factor`` of the run. With ``mode = extrude``, the added boxes are chopped to `max_grid_size` (with ``mode = duplicate`` the copied boxes keep their size); PeleLMeX redistributes the grids at the first regrid. `is_per` is the periodicity of the run, ``geometry.is_periodic``; it only affects how ghost cells are filled.

::

   #------------------- Additional Flags -----------------------------------------------------
   verbose = 1                                # DEF: 0; Print progress information

With `verbose` set to 1, the tool reports the boxes and domain of each level and each extended MultiFab.

.. note::

   The tool is restricted at compile time to 2D builds (``DIM=2``) without embedded boundaries (``USE_EB=FALSE``), OpenMP (``USE_OMP=FALSE``) or GPU support (``USE_CUDA``, ``USE_HIP``, ``USE_SYCL`` set to ``FALSE``); other builds stop with an ``#error``. Serial and MPI builds are supported. Checkpoints written by PeleLMeX builds with embedded boundaries are rejected at run time.

Testing
#######

``Tests/extendChk/run_tests.sh`` builds the tool (2D serial and MPI), writes a synthetic three-level checkpoint with cell-centred and nodal MultiFabs and ghost cells (``make_test_chk.py``), and checks every valid cell of eight extensions (both sides, both modes, both directions, size by length and by fraction) against the original with ``check_chk.py``: original data unchanged, added cells equal to the boundary values or the periodic copy, levels nested, ghost cells finite, ``Header`` and other files unchanged. It also checks that MPI runs give the same result as serial runs and that invalid input aborts without output. See ``Tests/extendChk/TESTING.md``.
