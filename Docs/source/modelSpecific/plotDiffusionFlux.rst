.. highlight:: bash

plotDiffusionFlux
*****************

Compute the mixture-averaged species diffusion flux vectors :math:`\mathbf{j}_n`
in every cell of an AMReX plot file produced by a reacting flow solver such as
PeleLMeX. The tool reads species mass fractions, temperature and density, calls
the PelePhysics transport library for the diffusion and Soret coefficients, and
writes the flux components as a new AMReX plot file.

The flux follows the mixture-averaged (Hirschfelder-Curtiss) model with the
mass-conserving correction that PeleLMeX applies:

.. math::

   \mathbf{j}_n^* = -\rho D_n \nabla X_n
                    \left[ - \rho D_n \chi_n \frac{\nabla T}{T} \right],
   \qquad
   \mathbf{j}_n = \mathbf{j}_n^* - Y_n \sum_k \mathbf{j}_k^*

Here :math:`\rho D_n` is the density-weighted diffusivity from PelePhysics
(``rhoD`` of :doc:`plotTransportCoeff`), :math:`X_n` the mole fraction and
:math:`\chi_n` the Soret coefficient. The term in brackets is only included
when ``transport.use_soret = 1``. The extra Soret factors PeleLMeX applies to
H2 and H are not applied.

The gradients are computed with the shared ``analysis_util::gradient`` (MLMG,
consistent across coarse-fine boundaries). Non-periodic domain boundaries get a
zero normal gradient, which is also the correct condition at symmetry planes
because :math:`X_n` and :math:`T` are scalars.

Usage: ::

   ./plotDiffusionFlux2d.gnu.MPI.ex infile=<s> is_per=<i i (i)> [options]

Example: ::

   ./plotDiffusionFlux2d.gnu.MPI.ex ./InputsSamples/plotDiffusionFlux.inp

.. note::

   The input plot file must contain ``Y(<species>)`` for all species in the
   mechanism, ``temp`` and ``density``. The tool aborts if any of them is
   missing. The output is written to ``<infile>_J`` in the current directory.

Tool Options
############
::

   #------------------- IO CONTROL -----------------------------------------------------------
   infile = plt00500                          # Input AMReX plot file (must contain Y(...), temp, density)
   n_files = 64                               # DEF: AMReX default; max number of plotfile data files

`infile` is the AMReX plot file to read. `n_files` caps the number of binary
files used to write the output (AMReX ``VisMF::SetNOutFiles``).
::

   #------------------- AMR Control ----------------------------------------------------------
   finestLevel = 2                            # DEF: finest level in file; Finest AMR level to process

`finestLevel` sets the finest AMR level to process. Defaults to the finest
level of the input file.
::

   #------------------- Gradient boundaries --------------------------------------------------
   is_per = 1 1 0                             # Required, periodic directions (must match the simulation)

`is_per` is required and must match the periodicity of the simulation.
::

   #------------------- Transport ------------------------------------------------------------
   transport.use_soret = 1                    # DEF: 0; add the Soret (thermal diffusion) term

`transport.use_soret` is the PelePhysics transport option. When set, the Soret
term is added and the temperature gradient is computed as well.
::

   #------------------- Auxiliary variables --------------------------------------------------
   Aux_Variables = density                    # DEF: none; variables copied unchanged to output

`Aux_Variables` lists variables copied unchanged from the input to the output,
after the flux components. They must exist in the input plot file.

Output
######
The output plot file ``<infile>_J`` has the time and refinement ratios of the
input and contains, for every species in mechanism order, one component per
direction, followed by the auxiliary variables:

.. code-block:: none

   j_x(H2)
   j_y(H2)
   j_z(H2)                [3D only]
   j_x(O2)
   ...
   ...                    [any Aux_Variables, copied unchanged from the input]

Units
=====
The input is assumed to be in MKS units, as written by PeleLMeX. The density is
converted to CGS internally before calling PelePhysics, and the flux is written
in kg/(m^2 s). Plot files written in CGS (e.g. by PeleC) are not supported.

Dependencies
############
This tool requires a PelePhysics-enabled build. The chemical mechanism and the
transport model are compiled in and must match the simulation. GPU builds are
refused at compile time.
