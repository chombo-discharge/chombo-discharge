.. _Chap:Electrostatics:

Electrostatic solver
====================

The electrostatic solvers compute the potential :math:`\Phi` from

.. math::
   :label: Poisson

   \nabla\cdot\left(\epsilon_r\nabla\Phi\right) = -\frac{\rho}{\epsilon_0},

where :math:`\rho` is the space charge density, :math:`\epsilon_0` the vacuum permittivity, and :math:`\epsilon_r(\mathbf{x})` the relative permittivity, which jumps across surfaces between the gas and dielectrics.
The equation is solved in the gas and inside dielectrics (the solid phase); electrodes are boundaries with a given potential.
On a gas-dielectric surface the solvers enforce Gauss' law,

.. math::
   :label: GaussBC

   \epsilon_1\partial_{n_1}\Phi + \epsilon_2\partial_{n_2}\Phi = \frac{\sigma}{\epsilon_0},

where :math:`\mathbf{n}_1 = -\mathbf{n}_2` are the normals pointing away from the surface into each phase and :math:`\sigma` is the surface charge density.
The electric field is :math:`\mathbf{E} = -\nabla\Phi`.

The potential is stored at cell centers over both phases (``MFAMRCellData``, see :ref:`Chap:MeshData`).
The discretization is the cell-centered finite-volume Helmholtz discretization in :ref:`Chap:LinearSolvers`, with :math:`\alpha=0` and :math:`\beta=1`: face fluxes interpolated to face centroids in cut cells, least-squares stencils for the normal derivative on electrodes (:ref:`Chap:LinearSolverDirichletBC`), and a least-squares jump stencil on dielectric surfaces (:ref:`Chap:JumpCondition`).

.. _Chap:FieldSolver:

FieldSolver
-----------

:doxy:`FieldSolver <classFieldSolver>` is the abstract interface.
It holds the potential, the space and surface charge, the electric field and the permittivities, and it sets up the boundary conditions from the case.
The solve itself, ``solve(phi, rho, sigma, zerophi)``, is implemented by three subclasses that share the discretization and differ in how they solve the linear system:

* :ref:`Chap:FieldSolverGMG` solves it with geometric multigrid.
* :ref:`Chap:FieldSolverAMG` assembles it as one PETSc matrix and solves it with algebraic multigrid.
* :ref:`Chap:FieldSolverMG` solves with geometric multigrid and falls back to algebraic multigrid when that fails.

The class is chosen with ``stepper.field.type``.
:ref:`Chap:ElectrostaticsModel` is a complete user of the solver.

Voltage and electrode potentials
________________________________

The applied voltage :math:`V(t)` is the top-level ``voltage`` function of the case (a function of time, see :ref:`Chap:CaseFunctions`):

.. code-block:: json

   "voltage": { "kind": "constant", "value": 15000.0 }

Each electrode in the geometry is live or grounded, with a voltage fraction (see :ref:`Chap:ComputationalGeometry`); its potential is the fraction times :math:`V(t)` if it is live, and zero otherwise.
In code, ``setVoltage`` replaces the voltage, and ``setElectrodeDirichletFunction`` sets an arbitrary potential :math:`V_i(\mathbf{x},t)` on electrode :math:`i`.

.. _Chap:PoissonDomainBC:

Domain boundary conditions
__________________________

Each side of the domain takes ``bc.<dir>.<side>`` in the field solver block, a list whose first entry is the type:

``["dirichlet", f]`` (default ``["dirichlet", 0.0]``)
   The potential :math:`f\,V(t)`.

``["neumann", g]``
   The normal derivative :math:`\partial_n\Phi = g` (V/m).

``["dirichlet_custom"]``, ``["neumann_custom"]``
   The potential or normal derivative given by a function :math:`h(\mathbf{x},t)` set in code with ``setDomainSideBcFunction``, used as is.

``["file", type, path, arg, f]``
   Values read from a file, where ``type`` is ``"dirichlet"`` or ``"neumann"``.
   In 2D, ``path`` is a two-column ASCII file of the value along the side, and ``arg`` the number of points of the lookup table it is resampled to.
   In 3D, ``path`` is a PLY or VTK surface mesh with a per-vertex scalar named ``arg``; the value at a boundary point is interpolated, with barycentric weights, on the closest mesh triangle.
   The mesh needs to cover the side but need not coincide with it.

``["file_radial", type, path, points, f]``
   A two-column ASCII file of the value against the distance :math:`r` from the axis through the side's normal (e.g. :math:`r=\sqrt{x^2+y^2}` on a z-side), resampled to ``points`` points.

Dirichlet values are multiplied by :math:`V(t)` and by ``f``; Neumann values by ``f`` only.
For ``dirichlet`` and ``neumann``, a function set with ``setDomainSideBcFunction`` (one by default) also multiplies the value, which lets code shape a side's potential without changing the case.
The domain conditions are not used on the axis in RZ.

.. code-block:: json

   "field": {
     "type": "FieldSolverGMG",
     "bc.y.lo": ["dirichlet", 0.0],
     "bc.y.hi": ["dirichlet", 1.0],
     "bc.x.lo": ["neumann", 0.0],
     "bc.x.hi": ["neumann", 0.0]
   }

.. _Chap:PoissonEBBC:

.. _Chap:PoissonDielectricBC:

Embedded boundary conditions
____________________________

Electrodes are Dirichlet boundaries with the potentials above.
On dielectric surfaces the jump condition :eq:`GaussBC` couples the two phases; ``jump_bc`` selects its form:

* ``natural`` (default): :math:`\sigma` is given (by the surface charge solver of the time stepper) and sets the jump in the displacement field.
* ``saturation_charge``: the normal derivative on the gas side is zero, and :math:`\sigma` is whatever makes it so.

.. note::

   Only gas-dielectric surfaces are resolved.
   There is one solid phase, so two dielectrics in contact have no surface between them: each cell takes the permittivity of the dielectric that contains it, and the code warns when two dielectrics with different permittivities may touch.

Other options
_____________

* ``kappa_source`` (default ``true``) multiplies :math:`\rho` by the volume fraction before the solve, which the volume-weighted operator expects. Set it to false only if the caller passes volume-weighted charge.
* ``plt_vars`` selects among ``phi``, ``rho``, ``E``, ``Esol`` (the field in the dielectrics), ``perm`` and ``sigma``; the default is ``["phi", "rho", "E"]``.
* ``fill_electrode_potential`` writes the electrode potential into cells inside electrodes, for plots only.

The options of each class, with defaults and which can be changed while running (see :ref:`Chap:RuntimeConfig`), are in :ref:`Chap:ReferenceFieldSolverGMG` and :ref:`Chap:ReferenceFieldSolverMG`.

.. _Chap:FieldSolverGMG:

FieldSolverGMG
--------------

:doxy:`FieldSolverGMG <classFieldSolverGMG>` solves :eq:`Poisson` with the AMR geometric multigrid solver (:doxy:`MFHelmholtzOp <classMFHelmholtzOp>` in :ref:`Chap:LinearSolvers`), optionally as a preconditioner of a Krylov solver (``solver``, ``krylov_*``).
By default it runs BiCGStab preconditioned by multigrid, falls back to GMRES (``"solver": ["bicgstab", "gmres"]``), smooths with red-black Gauss-Seidel, and stops at a relative residual of :math:`10^{-10}`.
``gmg_bc_order``/``gmg_bc_weight`` and ``gmg_jump_order``/``gmg_jump_weight`` are the order and least-squares weight of the stencils on electrodes and dielectric surfaces.
The ``gmg_*`` options (smoother, cycle, bottom solver, exit criteria, coarse-level stencil order) are described in :ref:`Chap:MultigridTuning`.

.. code-block:: json

   "stepper": {
     "field": {
       "type": "FieldSolverGMG",
       "jump_bc": "natural",
       "solver": ["gmg", "gmres"],
       "gmg_exit_tol": 1e-8
     }
   }

.. _Chap:FieldSolverAMG:

FieldSolverAMG
--------------

:doxy:`FieldSolverAMG <classFieldSolverAMG>` assembles the same discretization as one PETSc matrix over all levels and both phases, and solves it with a PETSc Krylov solver preconditioned by algebraic multigrid (GAMG by default).
It exists only in builds with ``USE_PETSC = TRUE`` (see :ref:`Chap:Installation`); the PETSc example in :ref:`Chap:ExamplesElectrostatics` uses it.

Algebraic multigrid builds its coarse levels from the matrix, so it does not depend on how the geometry coarsens.
It is the choice for geometries with features smaller than the coarse multigrid cells, where geometric multigrid converges slowly or not at all.
Its setup (the matrix and the AMG hierarchy, once per regrid) is more expensive, and on simple geometries ``FieldSolverGMG`` is faster.
With the same stencil order and weight (``eb_order``, ``eb_weight``, used on both electrodes and dielectric surfaces), the two solvers agree to the solver tolerance.

The rows of the matrix are volume-weighted so that finer levels are not scaled up relative to coarser ones; the tolerances apply to this weighted system.
With ``"jump_bc": "saturation_charge"``, no gas row depends on a dielectric row, and an AMG hierarchy over the whole matrix does not converge; the solver then uses a PETSc field split with one field per phase (gas, then dielectric), each preconditioned by ``pc_type``.

The PETSc options (``ksp_type``, ``ksp_rtol``, ``pc_type``, ``amg_smoother_*``, ``gamg_threshold``, ``gamg_aggressive_coarsening``, ``petsc_verbosity``, ...) are those of ``FieldSolverMG``, listed in :ref:`Chap:ReferenceFieldSolverMG`.
A ``gamg_threshold`` of 0.01--0.02 keeps GAMG from aggregating across the weak couplings of small cut cells and refinement boundaries.
Any other PETSc option can be given with the prefix ``fieldsolveramg_`` in the ``PETSC_OPTIONS`` environment variable, where it takes precedence over the case, e.g.

.. code-block:: bash

   PETSC_OPTIONS="-fieldsolveramg_pc_gamg_agg_nsmooths 1" mpirun -x PETSC_OPTIONS -np 4 $(discharge binary case.json) run case.json

The split fields take the prefixes ``-fieldsolveramg_fieldsplit_gas_`` and ``-fieldsolveramg_fieldsplit_solid_``.

.. warning::

   * Periodic domains are not supported.
   * A multi-valued cell (where a feature thinner than the cell, such as a thin plate, gives a cell more than one fluid piece) cannot be a matrix row, and ``FieldSolverAMG`` aborts if one is not covered by a finer grid. Refining the geometry, e.g. with ``driver.refine_electrodes``, removes them.
   * With the saturation charge condition, the solve can converge slowly on complex geometries.

.. _Chap:FieldSolverMG:

FieldSolverMG
-------------

:doxy:`FieldSolverMG <classFieldSolverMG>` holds a ``FieldSolverGMG`` and, in PETSc builds, a ``FieldSolverAMG``, which share its data and read their options from the one field solver block.
Each solve runs the geometric multigrid solver chain first (``gmg_solver``, by default BiCGStab preconditioned by multigrid, with GMRES as its fallback).
If it does not converge, the potential is reset to the initial guess and the solve is repeated with algebraic multigrid, which is set up the first time it is needed after a regrid.
After a fallback, the following solves go straight to algebraic multigrid, and geometric multigrid is tried again every ``amg_retry_interval`` solves.
The switches are written to the ``pout`` files.
Without PETSc, or with ``"amg_fallback": false``, it solves with geometric multigrid only.

``bc_order`` and ``bc_weight`` set the stencils on electrodes and dielectric surfaces for both solvers.
The geometric multigrid options are those of ``FieldSolverGMG`` with ``solver`` and ``krylov_*`` renamed ``gmg_solver`` and ``gmg_krylov_*``; the remaining options are the PETSc options above.
The defaults favor robustness: second-order stencils, the ``["red_black"]`` smoother, a relative tolerance of :math:`10^{-10}` (``gmg_exit_tol``), and first-order stencils on coarsened multigrid levels (``gmg_reduce_order``).
The fallback is skipped when algebraic multigrid does not support the problem: in periodic domains, and when ``bc_order`` exceeds ``mesh.mg_interp_radius``.

Caveats
-------

* A cut cell where no least-squares fit is accepted (see :ref:`Chap:LinearSolverDirichletBC`) has no flux through its EB face, and its potential is set by its other faces. With ``"jump_bc": "saturation_charge"``, a surface cell without a gas-side stencil gets a zero normal derivative on both sides, and hence no surface charge.

.. warning::

   A dielectric surface that lies exactly in a grid face is not recognized as a dielectric surface.
   The cut cells that such a surface gives the gas and the dielectric are the two cells on either side of the face, rather than one cell that is cut in both phases, and the solvers find dielectric surfaces from cells that are cut in both phases.
   The gas-side cell is then treated as an electrode boundary.
   This holds for all geometry generators: the polyhedral generator counts a grid node exactly on the surface as solid in both phases, so both cells see the surface in the face they share.
   Moving the dielectric by a small amount, well above round-off, avoids it.

Example applications
--------------------

* :ref:`Chap:ElectrostaticsModel`.
* :ref:`Chap:CdrPlasmaModel`.
