.. highlight:: bash

kolmogorovInst
**************

Overview
########

``kolmogorovInst`` computes the local, instantaneous Kolmogorov scales from single AMReX plotfiles (e.g. written by PeleLMeX). There is no time averaging: every plotfile is processed on its own and gives one output plotfile. The quantities are computed in every cell of every AMR level:

.. math::

   S_{ij} = \frac{1}{2}\left(\frac{\partial u_i}{\partial x_j} + \frac{\partial u_j}{\partial x_i}\right), \qquad
   \nu = \frac{\mu}{\rho}, \qquad
   \varepsilon = 2 \nu S_{ij} S_{ij}

.. math::

   \eta = \left(\frac{\nu^3}{\varepsilon}\right)^{1/4}, \qquad
   \tau_\eta = \left(\frac{\nu}{\varepsilon}\right)^{1/2}, \qquad
   u_\eta = (\nu \varepsilon)^{1/4}, \qquad
   \frac{\Delta x}{\eta} = \frac{\Delta x_\mathrm{cell}}{\eta}

:math:`\Delta x_\mathrm{cell}` is the size of the cell on its own AMR level, i.e. the level-0 cell size divided by the cumulative refinement ratio. Values of ``dx_over_eta`` above about 2 mean that the Kolmogorov scale is not resolved at that location.

Optionally a mean velocity (e.g. from :doc:`favreAvgPlotfiles <favreAvgPlotfiles>`) is subtracted first, so that the gradients and the dissipation are those of the fluctuation :math:`u_i' = u_i - \overline{u}_i`.

Usage
#####

::

   ./kolmogorovInst3d.gnu.ex infiles=<file1 file2 ...> [options]
   ./kolmogorovInst3d.gnu.ex ./InputsSamples/kolmogorovInst.inp

Examples
########

::

   ./kolmogorovInst3d.gnu.ex infiles=plt10000 is_per="1 1 0"

   mpirun -np 8 ./kolmogorovInst3d.gnu.MPI.ex infiles= $(ls -d plt0*) writeAll=1

   ./kolmogorovInst3d.gnu.ex infiles=plt10000 meanFile=plt_favre_averaged outfile=plt10000_eta_fluct

Build it with ``make -j 16 EBASE=kolmogorovInst DIM=3`` (add ``USE_MPI=TRUE`` and/or ``USE_OMP=TRUE`` as needed). The tool also compiles with ``DIM=2``, where it uses the two in-plane velocity components.

Tool Options
############

::

   #------------------- IO CONTROL -----------------------------------------------------------
   infiles = plt10000 plt20000          # One or more plotfiles, one output each [REQUIRED]
   outfile = plt10000_eta               # DEF: <infile root>_kolmogorovInst; only with a single infile
   finestLevel = 1000                   # DEF: finest level in file; finest level used
   n_files = 64                         # DEF: AMReX default; cap on the number of plotfile data files

``infiles`` lists the plotfiles to process (``infile`` is also accepted, as in :doc:`grad <grad>` and :doc:`qCriterion <qCriterion>`). Each plotfile gives an output plotfile named after the last part of its path, ``<infile root>_kolmogorovInst``, written to the current directory. ``outfile`` overrides this name and is only allowed with a single input. The tool aborts before reading any data if two inputs would be written to the same output.

``n_files`` caps the number of binary files used to write the output plotfile data (AMReX ``VisMF::SetNOutFiles``). AMReX clamps it to the number of MPI ranks.

::

   #------------------- BOUNDARIES -----------------------------------------------------------
   is_per = 0 0 0                       # DEF: 0 0 0; Periodicity flags

``is_per`` sets the periodicity in each direction. Across a periodic boundary central differences use the periodic image. At non-periodic boundaries one-sided differences are used, see `Velocity gradients`_.

::

   #------------------- VISCOSITY ------------------------------------------------------------
   viscName = viscosity                 # DEF: viscosity; dynamic viscosity [Pa s]
   tempName = temp                      # DEF: temp; temperature for Sutherland's law
   mu_ref = 1.716e-5                    # DEF: 1.716e-5; Sutherland reference viscosity [Pa s]
   T_ref = 273.15                       # DEF: 273.15; Sutherland reference temperature [K]
   S = 110.4                            # DEF: 110.4; Sutherland constant [K]
   nu_const = 1.5e-5                    # DEF: unset; constant kinematic viscosity [m^2/s]

The kinematic viscosity is :math:`\nu = \mu/\rho`, with :math:`\rho` taken from ``density``. The dynamic viscosity :math:`\mu` is chosen in this order:

1. ``nu_const`` given: :math:`\nu` is this constant everywhere; neither density nor viscosity is read.
2. The variable ``viscName`` is in the plotfile: :math:`\mu` is that variable.
3. Otherwise :math:`\mu` follows Sutherland's law from the temperature ``tempName``:
   :math:`\mu = \mu_\mathrm{ref} (T/T_\mathrm{ref})^{3/2} (T_\mathrm{ref}+S)/(T+S)`.
   The defaults are the values for air.

The tool prints which model it used. It aborts if neither ``viscName`` nor ``tempName`` is in the plotfile and ``nu_const`` is not given. All values are assumed to be in SI units, as written by PeleLMeX.

::

   #------------------- MEAN SUBTRACTION -----------------------------------------------------
   meanFile = plt_favre_averaged        # DEF: unset; plotfile with the mean velocity
   meanVelNames = x_velocity_favre_mean y_velocity_favre_mean z_velocity_favre_mean
   meanInterpType = 1                   # DEF: 1; 0=piecewise constant, 1=linear

With ``meanFile`` the mean velocity components ``meanVelNames`` are subtracted from the velocity before the gradients are taken. The defaults are the names written by :doc:`favreAvgPlotfiles <favreAvgPlotfiles>`; for :doc:`avgPlotfiles <avgPlotfiles>` output use ``meanVelNames = x_velocity y_velocity z_velocity``. The mean file must cover the same level-0 domain with the same number of cells, otherwise the tool aborts. Its AMR grids may differ from those of the input: the mean is filled onto the input grids with ``PltFileManager::fillPatchFromPlt`` (as in :doc:`favreAvgPlotfiles <favreAvgPlotfiles>`), using the finest mean data available at each location and interpolating (``meanInterpType``) where the mean file is coarser. Where the grids match, the mean is copied exactly.

::

   #------------------- OUTPUT AND STATISTICS ------------------------------------------------
   writeAll = 0                         # DEF: 0; also write eps, tau_eta, u_eta, nu
   eps_floor = 1e-30                    # DEF: 1e-30; scales set to 0 where eps <= eps_floor
   dxDef = max                          # DEF: max; max, min or cbrt
   res_threshold = 2.0                  # DEF: 2.0; threshold on dx_over_eta for the statistics

``writeAll = 1`` adds the dissipation rate, Kolmogorov time and velocity scales and the kinematic viscosity to the output (see `Output`_).

``eps_floor`` guards the division by :math:`\varepsilon`. Where :math:`\varepsilon \le` ``eps_floor`` (e.g. in a region of uniform flow) the Kolmogorov scales are undefined and ``kolmogorov_scale``, ``dx_over_eta``, ``kolmogorov_time`` and ``kolmogorov_velocity`` are set to 0; ``dissipation_rate`` and ``kinematic_viscosity`` keep their values.

``dxDef`` selects :math:`\Delta x_\mathrm{cell}` for non-cubic cells: ``max`` is :math:`\max(\Delta x, \Delta y, \Delta z)`, ``min`` is the smallest of the three and ``cbrt`` is :math:`(\Delta x \Delta y \Delta z)^{1/3}`. For cubic cells all three are the same.

``res_threshold`` sets the threshold for the reported volume fraction of under-resolved cells.

::

   #------------------- Additional Flags -----------------------------------------------------
   verbose = 1                          # DEF: 0; Print progress and per-level information

With ``verbose = 1`` the tool also prints the progress per level and, for each level, :math:`\Delta x_\mathrm{cell}` and the largest ``dx_over_eta``.

Output
######

A plotfile with all levels of the input (up to ``finestLevel``) and the same grids, containing:

.. list-table::
   :header-rows: 1
   :widths: 30 15 55

   * - Variable
     - Unit
     - Description
   * - ``kolmogorov_scale``
     - m
     - Local Kolmogorov length :math:`\eta`
   * - ``dx_over_eta``
     - --
     - Local resolution :math:`\Delta x_\mathrm{cell}/\eta`
   * - ``dissipation_rate``
     - m²/s³
     - :math:`\varepsilon` (``writeAll = 1``)
   * - ``kolmogorov_time``
     - s
     - :math:`\tau_\eta` (``writeAll = 1``)
   * - ``kolmogorov_velocity``
     - m/s
     - :math:`u_\eta` (``writeAll = 1``)
   * - ``kinematic_viscosity``
     - m²/s
     - :math:`\nu` (``writeAll = 1``)

The names follow the lowercase, underscore-separated style of PeleLMeX derived variables (``mag_vort``, ``kinetic_energy``). Cells covered by an embedded boundary (``volFrac`` = 0) are set to 0 in all variables. Cells of a coarse level that are covered by a finer level are computed as well, from the coarse data.

The tool also prints statistics for each plotfile. They use only the finest data available at each location (cells covered by a finer level are skipped, as in :doc:`integral <integral>`), and each cell is weighted by its volume times ``volFrac``:

::

   Statistics (finest available data, volFrac-weighted):
     min kolmogorov_scale       = 0.0003872983346 m
     max kolmogorov_scale       = 0.0003872983346 m
     volume-avg dissipation_rate = 0.15 m^2/s^3
     max dx_over_eta            = 80.68715305
       at (0.015625, 0.015625, 0.015625) m, level 0, cell (0,0,0)
     volume fraction with dx_over_eta > 2 = 1

The minimum and maximum of ``kolmogorov_scale`` skip the cells where :math:`\varepsilon \le` ``eps_floor``; if there are any, their volume fraction is printed as well. If several cells have the same largest ``dx_over_eta``, the reported location is the one on the coarsest level with the lowest cell index (x fastest).

Velocity gradients
##################

All :math:`d^2` components of :math:`\partial u_i/\partial x_j` are computed with second-order central differences of the cell-centred velocity. A neighbour cell is used only if it holds valid data of the same level: a cell of the same level (also from another box or across a periodic boundary) that is not covered by an embedded boundary. Where a neighbour is missing the tool uses second-order one-sided differences, :math:`(\mp 3u_0 \pm 4u_{\pm1} \mp u_{\pm2})/(2\Delta x)`, and first order if only one neighbour exists. This happens

* at non-periodic domain boundaries,
* next to EB-covered cells (``volFrac`` = 0),
* at coarse/fine boundaries of a refined level: the fine level does not use interpolated coarse data.

This differs from :doc:`grad <grad>` and :doc:`qCriterion <qCriterion>`, which use the MLMG face gradients with Neumann conditions at non-periodic boundaries. There the wall-normal gradient in the first cell is wrong, which would give a wrong :math:`\varepsilon` exactly at the walls where it is often largest.

Embedded boundaries are handled by reading ``volFrac`` as an ordinary plotfile variable when it is present; the tool is not built with EB support. Cut cells are treated like regular cells.

Verification
############

The tool was checked on analytic fields made with :doc:`generateTestPlt <generateTestPlt>`:

* Simple shear :math:`u = a y` (:math:`a = 100\,\mathrm{s^{-1}}`, :math:`\nu = 1.5\cdot10^{-5}\,\mathrm{m^2/s}`, non-periodic, 32³ cells): :math:`\varepsilon = \nu a^2` and :math:`\eta = (\nu^2/a^2)^{1/4}` in every cell, including the wall cells, to round-off. The same holds with Sutherland's law, with ``nu_const`` and with ``volFrac`` = 0 below a plane (with arbitrary velocity in the covered cells).
* Same field with a refined patch in the middle (2 levels): ``dx_over_eta`` inside the patch is exactly half the value outside.
* ``meanFile`` with the exact mean of the shear flow, on equal and on different grids: :math:`\varepsilon = 0` everywhere.
* Taylor--Green vortex :math:`u = \sin x \cos y \cos z`, :math:`v = -\cos x \sin y \cos z`, :math:`w = 0` on :math:`[0, 2\pi]^3` (periodic): the volume average of :math:`\varepsilon` converges to :math:`2\nu\langle S_{ij}S_{ij}\rangle = 3\nu/4` with second order (error 1.3·10⁻² relative at 32³, 3.2·10⁻³ at 64³, observed order 1.99; pointwise L∞ order 1.96).

.. note::

   With ``meanFile``, ``PltFileManager`` loads every variable of the mean file into memory. Keep the mean file small (e.g. average only the velocity and density with ``variables`` in :doc:`favreAvgPlotfiles <favreAvgPlotfiles>`).
