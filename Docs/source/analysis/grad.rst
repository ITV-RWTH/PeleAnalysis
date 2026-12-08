.. highlight:: bash


grad
****

Given a plotfile that contains a scalar quantity, compute the components of the gradient, and its
magnitude, of that scalar at all cells in the solution. It creates a new plotfile
containing only these computed quantities, plus the specified Aux_Variables.

Usage: ::

  ./grad2d.gnu.MPI.ex infile=<s> gradVar=<s> is_per=<i i (i)> [options]

Example: ::

  ./grad2d.gnu.MPI.ex ./InputSamples/grad.inp

Example Input File ``grad.inp``::

        #------------------- IO CONTROL -----------------------------------------------------------
        infile = plt00000                         # input pltfile to calcuate grad on
        outfile = plt_grad			  # DEF: <infile>_gt, Name of output file
        n_files = 64                              # DEF: AMReX default, cap on the number of plotfile data files (VisMF), clamped to the MPI rank count

        #------------------- Operation control ----------------------------------------------------
        gradVar = temp		      	          # Required, variable to calculate gradient on
        finestLevel = 4				  # DEF: 1000, max level to consider for gradient 
        Aux_Variables = density x_velocity	  # DEF: None, variables that are just carried through the script and written to the output file   
        sym_dir = 0 0 0				  # DEF: 0 0 0, sets case symmetry 
        is_per = 1 1 0                            # Required, sets case periodicity (must match the simulation)

``sym_dir = 1`` marks both domain boundaries of a non-periodic direction as
symmetry planes. There a scalar and the velocity components parallel to the
plane are treated as even: they have a zero gradient, which is also the
condition without symmetry. Only the velocity or momentum component normal to
the plane is treated as odd: it is mirrored with a sign change, i.e. it is zero
at the plane. For a symmetry plane normal to x, the odd variables are
``x_velocity``, ``xvel``, ``x_vel``, ``xmom`` and ``x_momentum``, and likewise
for y and z. Every other variable is treated as even. When ``sym_dir`` is set,
``grad`` prints for each symmetry direction whether ``gradVar`` is treated as
odd or even.

.. warning::

   Whether ``gradVar`` is odd or even at a symmetry plane is decided from its
   name only. A variable that changes sign at the plane but has any other name,
   e.g. a velocity called ``u``, a gradient component such as ``temp_gx`` or a
   vorticity component parallel to the plane, is treated as even, which gives a
   wrong gradient in the cells next to the plane. Check the printed message.
   There is no input to override the choice; for such variables, disregard the
   cells next to the plane. ``sym_dir`` also always applies to both boundaries
   of a direction, so a case with a symmetry plane on one side only cannot be
   described.

Embedded boundaries
###################

When built with ``USE_EB=TRUE``, ``grad`` rebuilds the EB geometry and
computes the gradient with an EB-aware operator, so covered cells do not enter
the stencil. This requires the ``eb2.*`` geometry inputs of the simulation; see
:ref:`embedded_boundaries`. ``grad`` runs on GPU builds.
