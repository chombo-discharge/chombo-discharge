.. _Chap:LinearSolvers:

Linear solvers
==============

The elliptic and parabolic solves (the field solve in :ref:`Chap:Electrostatics`, implicit diffusion in :ref:`Chap:CDR`, and the Eddington solve in :ref:`Chap:RadiativeTransfer`) share one cut-cell discretization of the Helmholtz equation and one AMR multigrid solver.
The code is in :file:`Source/Elliptic`.

.. _Chap:Helmholtz:

Helmholtz equation
------------------

The equation is

.. math::

   \alpha a\left(\mathbf{x}\right)\Phi + \beta\nabla\cdot\left[b\left(\mathbf{x}\right)\nabla\Phi\right] = \rho,

with constants :math:`\alpha, \beta` and piecewise smooth coefficients :math:`a` (on cell centers) and :math:`b` (on faces and on the embedded boundary, EB).
:math:`\Phi` is stored at cell centers, which can lie inside the EB, so it is an extended state that need not satisfy a discrete maximum principle.
To avoid the small-cell problem, the solvers solve the volume-weighted system :math:`\kappa L\Phi = \kappa\rho`, where :math:`\kappa` is the volume fraction; this is why the field and Eddington solvers multiply their right-hand sides by :math:`\kappa` (``kappa_source``, ``kappa_scale``).

The operator is a finite-volume divergence of fluxes on face centroids (:numref:`Fig:HelmholtzFluxes`).
The fluxes are second-order centered differences on face centers, e.g. :math:`F_3 = \beta b_{i,j+1/2}\left(\Phi_{i,j+1} - \Phi_{i,j}\right)/\Delta x`, interpolated to the face centroids in cut cells.
The flux through the EB comes from the boundary condition.
:doxy:`EBHelmholtzOp <classEBHelmholtzOp>` implements the single-phase operator and :doxy:`MFHelmholtzOp <classMFHelmholtzOp>` the multiphase one.

.. _Fig:HelmholtzFluxes:
.. figure:: /_static/figures/CutCell.png
   :width: 40%
   :align: center

   Location of the fluxes in a cut cell.

Boundary conditions
-------------------

All boundary conditions can vary in space.

Neumann
_______

The flux through the EB or domain face, :math:`F_{\textrm{EB}}` or :math:`F_{\textrm{D}}` in :numref:`Fig:HelmholtzFluxes`, is given directly.

.. _Chap:LinearSolverDirichletBC:

Dirichlet
_________

On domain faces the flux is a second-order one-sided difference.
On the EB the normal derivative is reconstructed from a weighted least-squares fit of a polynomial through the boundary value and nearby cells (see :ref:`Chap:LeastSquares`), which gives the stencil

.. _Eq:DirichletElliptic:
.. math::

   \frac{\partial\Phi}{\partial n} = w_{\textrm{B}}\Phi_{\textrm{B}} + \sum_{\mathbf{i}} w_{\mathbf{i}}\Phi_{\mathbf{i}}.

The cells are first taken from the quadrant, then the half-space, on the fluid side of the boundary normal (:numref:`Fig:GradientReconstruction`), with lower orders as fallbacks.
A stencil is only accepted if :math:`w_{\textrm{B}} > 0`: where the geometry is poorly resolved, e.g. on coarse multigrid levels, the cells can lie nearly in the plane of the boundary and give :math:`w_{\textrm{B}} \leq 0`.
If no stencil is accepted, the cell has no flux through its EB face.
The solvers expose the order and the distance weighting of the fit as options (e.g. ``bc_order`` and ``bc_weight``).

.. _Fig:GradientReconstruction:
.. figure:: /_static/figures/GradientReconstruction.png
   :width: 40%
   :align: center

   Neighborhoods (quadrant and half-space) for the gradient reconstruction on the EB.

The EB stencils reach farther than the regular stencil.
Near a refinement boundary they need more than one layer of ghost cells, including corner ghost cells (:numref:`Fig:StencilRegion`); an order :math:`p` reconstruction on electrodes needs ``mesh.num_ghost`` and ``mesh.eb_ghost`` of at least :math:`p`.

.. _Fig:StencilRegion:
.. figure:: /_static/figures/StencilRegion.png
   :width: 40%
   :align: center

   Region of a second-order stencil with second-order gradient reconstruction on the EB, next to a refinement boundary.

Robin
_____

:math:`A\Phi + B\partial_n\Phi = C`, with :math:`\mathbf{n}` pointing into the domain, is imposed through the flux :math:`\partial_n\Phi = (C - A\Phi)/B`.
On domain faces :math:`\Phi` is extrapolated to the face to first order; on the EB it is a least-squares fit of the cells around the EB face, the cut cell included.
The Larsen condition of the Eddington solver is a Robin condition.

.. _Chap:JumpCondition:

Multiphase problems and jump conditions
_______________________________________

The multiphase operator holds data on both sides of a gas-dielectric surface, with :math:`b` discontinuous across it.
On the surface it enforces

.. math::
   :label: jump_condition

   b_1\partial_{n_1}\Phi + b_2\partial_{n_2}\Phi = \sigma,

where :math:`\mathbf{n}_1 = -\mathbf{n}_2` point away from the surface into each phase and :math:`\sigma` is, for the field solve, the surface charge divided by :math:`\epsilon_0`.
With the gradient stencils of each side (which only use cells of their own phase, since :math:`\Phi` is not differentiable across the surface), this reads

.. math::

   b_1\left[w_{\textrm{B},1}\Phi_{\textrm{B}} + \sum_{\mathbf{i}} w_{\mathbf{i},1}\Phi_{\mathbf{i},1}\right] + b_2\left[w_{\textrm{B},2}\Phi_{\textrm{B}} + \sum_{\mathbf{i}} w_{\mathbf{i},2}\Phi_{\mathbf{i},2}\right] = \sigma,

which is solved for the surface value :math:`\Phi_{\textrm{B}}` (the stencil acceptance keeps :math:`b_1w_{\textrm{B},1} + b_2w_{\textrm{B},2}` positive).
:math:`\Phi_{\textrm{B}}` then acts as a Dirichlet value for the fluxes into the cut cells on both sides, and is updated during relaxation.

.. _Fig:JumpCondition:
.. figure:: /_static/figures/JumpCondition.png
   :width: 40%
   :align: center

   Cells and stencils in the jump condition. Open and filled circles are cells in different phases.

.. _Chap:MultigridInterpolation:

Ghost cells on refinement boundaries
------------------------------------

Away from the EB, the single layer of ghost cells that the regular stencil needs is filled with the usual finite-difference interpolation: the coarse cells are interpolated to the line through the fine ghost cells, and that value is combined with the fine cells (:numref:`Fig:MultigridInterpolation`).

.. _Fig:MultigridInterpolation:
.. figure:: /_static/figures/MultigridInterpolation.png
   :width: 40%
   :align: center

   Finite-difference ghost cell interpolation. Coarse cells are interpolated to the centerline (diamond), which is combined with the fine cells (filled circles) to give the ghost cell (open circle).

Near the EB, cells are missing in arbitrary patterns and the EB stencils need more ghost layers.
There, each ghost cell is reconstructed by a least-squares polynomial fit of the available fine and coarse cells around it, not using coarse cells covered by the fine level (:numref:`Fig:EBMultigridInterpolation`).
The order, number of ghost layers and distance weighting are ``mesh.mg_interp_order``, ``mesh.mg_interp_radius`` and ``mesh.mg_interp_weight``.

.. _Fig:EBMultigridInterpolation:
.. figure:: /_static/figures/EBMultigridInterpolation.png
   :width: 40%
   :align: center

   Ghost cell interpolation away from and close to an embedded boundary.

Multigrid
---------

The operators are solved with Chombo's ``AMRMultiGrid``, the Martin-Cartwright AMR multigrid algorithm, which coarsens the solution, and the geometry with it, over a hierarchy of levels and relaxes on each.
The coarsest grid level is coarsened by factors of two until its shortest side has fewer than ``2*gmg_min_cells`` cells, and the problem on the coarsest multigrid level is solved by the bottom solver ``gmg_bottom_solver``: ``["simple", N]`` (:math:`N` relaxations), ``["bicgstab"]`` or ``["gmres"]``.
On coarsened levels the geometry is poorly resolved; first-order EB stencils there (``gmg_reduce_order`` in the field solvers) make multigrid more robust without changing the solution on the finest cells.

``gmg_smoother`` selects the relaxation:

* ``["jacobi"]``: point Jacobi.
* ``["red_black"]``: red-black Gauss-Seidel.
* ``["multi_color"]``: Gauss-Seidel over the quadrants (octants in 3D) of each :math:`2^D` block of cells. It costs two (four in 3D) red-black sweeps and rarely converges much faster.
* ``["chebyshev", k, r]``: Chebyshev polynomial relaxation, below.
* ``["ras", n]``: restricted additive Schwarz, below.

``gmg_relax_factor`` damps the smoother updates.

.. _Chap:ChebyshevSmoother:

Chebyshev smoother
__________________

One application does :math:`k` Richardson steps :math:`\phi \leftarrow \phi + \omega_i D^{-1}\left(\rho - L\phi\right)`, where :math:`D` is the operator diagonal and :math:`\omega_i` are the reciprocals of the Chebyshev nodes on :math:`[\lambda_{\textrm{max}}/r, \lambda_{\textrm{max}}]`.
:math:`\lambda_{\textrm{max}}` is the Gershgorin bound of :math:`D^{-1}L` (2 for a pure Laplacian).
Each application costs :math:`k` operator applications; the smoother pays off mostly with low-order EB stencils.

.. _Chap:SchwarzSmoother:

Restricted additive Schwarz smoother
____________________________________

The blocks are the grid patches.
One application fills the ghost cells once and then does :math:`n` red-black sweeps on every patch with the ghost cells frozen.
It exchanges ghost cells (and, in the multiphase operator, updates the jump condition) once per :math:`n` sweeps, which helps on communication-bound problems; a large :math:`n` over-solves each block against stale neighbor data.

.. _Chap:KrylovMultigrid:

Krylov solvers
--------------

The option ``solver`` is a list of solvers tried in order until one converges:

* ``gmg``: stand-alone multigrid cycles, the cheapest when they converge well.
* ``gmres``: restarted GMRES (restart length ``krylov_restart``), right-preconditioned by ``krylov_vcycles`` multigrid cycles. Robust; its memory grows with the restart length.
* ``bicgstab``: BiCGStab preconditioned by multigrid cycles. Small, fixed memory, but it can break down on poorly conditioned problems.

The Krylov solvers are ``chombo-discharge``'s own (:doxy:`KrylovGMRES <classKrylovGMRES>`, :doxy:`KrylovBiCGStab <classKrylovBiCGStab>`), not Chombo's bottom solvers.
They act on the whole AMR hierarchy with the composite operator, in residual-correction form, so boundary and jump terms are handled correctly and warm starts are kept.
They help where stand-alone multigrid stalls, e.g. with strong coefficient contrast, awkward cut cells or deep hierarchies.
Each attempt in a chain starts from the previous attempt's result if that reduced the residual, and from the initial guess otherwise.
When a chain that starts with ``gmg`` falls back, multigrid is skipped on the following solves and tried again every ``krylov_retry_interval`` solves, or on the next solve if the Krylov solver converged within ``krylov_reprobe_iters`` iterations.

.. note::

   The inner products of the Krylov solvers are threaded reductions, so the residual histories, and the solution at a finite tolerance, vary slightly from run to run. Run single-threaded for bit-reproducibility.

.. _Chap:MultigridTuning:

Options
-------

The options belong to the block of the solver that uses them: ``stepper.field`` for the field solvers, and the ``"*"`` blocks of ``stepper.cdr`` and ``stepper.rte``.
Which options each solver has, and their defaults, differ; see :ref:`Chap:ReferenceSolvers`.
By default all of them relax 8 times on each level before and after the coarse correction and stop at a relative residual of :math:`10^{-10}`.
The field solvers run at least 1 and at most 50 multigrid cycles and do not relax before the bottom solve.
The implicit diffusion and Eddington solves run at least 5 and at most 32 cycles, relax 8 times before the bottom solve, and try multigrid again on every solve after a fallback.
For example:

.. code-block:: json

   "stepper": {
     "field": {
       "type": "FieldSolverGMG",
       "solver": ["gmg", "gmres"],
       "gmg_smoother": ["red_black"],
       "gmg_pre_smooth": 4,
       "gmg_post_smooth": 4,
       "gmg_exit_tol": 1e-8,
       "gmg_bottom_solver": ["simple", 32]
     }
   }

* ``gmg_exit_tol``: multigrid stops when the residual :math:`|L\Phi - \rho|` is below this fraction of the residual of :math:`\Phi = 0`. ``krylov_tol`` is the same for the Krylov solvers.
* ``gmg_max_iter``, ``gmg_min_iter``: the largest and smallest number of multigrid cycles; at the largest, the solve counts as failed and the next solver of the chain is tried.
* ``gmg_exit_hang``: the solve counts as stalled if a cycle reduces the residual by less than this fraction, :math:`r^{k+1} \geq (1-h)r^k`.
* ``gmg_pre_smooth``, ``gmg_post_smooth``, ``gmg_bottom_smooth``: relaxations per level before and after the coarse correction, and before the bottom solve.
* ``gmg_cycle``: ``vcycle``, or ``wcycle``, which does more coarse-level work per cycle.
* ``gmg_coarse_fine_fluxes``: ``reflux`` (correct the coarse fluxes on refinement boundaries afterwards) or ``coarsen`` (average the fine fluxes onto them). The two give the same result.
* ``gmg_verbosity``: above 0, the multigrid residuals, a summary line per Krylov solve (relative residual, absolute residual, iterations, exit status) and every fallback; 4 and above, the Krylov residual histories.

The stencil radius of the EB conditions and how far multigrid coarsens usually matter most for convergence.
Options can be overridden on the command line, e.g. ``stepper.field.gmg_exit_tol=1e-8``.
