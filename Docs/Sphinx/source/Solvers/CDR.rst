.. _Chap:CDR:

Convection-Diffusion-Reaction
=============================

The convection-diffusion-reaction (CDR) solvers advance a density :math:`\phi` that obeys

.. math::
   :label: cdr_equation

   \frac{\partial \phi}{\partial t} + \nabla\cdot\left(\mathbf{v} \phi - D\nabla \phi\right) = S,

where :math:`\mathbf{v}` is a drift velocity, :math:`D` an isotropic diffusion coefficient and :math:`S` a source term.
:math:`\phi` is stored as cell averages on the cut-cell AMR hierarchy, and the fluxes are finite-volume fluxes on cell faces and on the embedded boundary (EB).
The solvers know no physics: a time stepper fills :math:`\mathbf{v}`, :math:`D`, :math:`S` and the boundary fluxes, and calls the solver to compute divergences or to advance the diffusion part implicitly.

.. note::

   The cell average of a cut cell is the average over its fluid part, but it is stored at the cell center, which can lie inside the solid.
   Models that evaluate reaction rates in cut cells from :math:`\phi` should keep this in mind.

.. _Chap:CdrSolver:

CdrSolver
---------

:doxy:`CdrSolver <classCdrSolver>` is the abstract interface.
It owns the state, the velocity, diffusion coefficient, source and boundary fluxes, and it implements regridding, I/O and the cut-cell stabilization.
The discretizations are added in layers:

* :doxy:`CdrMultigrid <classCdrMultigrid>` adds the second-order diffusion operator, explicit and implicit (see :ref:`Chap:CdrMultigrid`).
* :doxy:`CdrCTU <classCdrCTU>` adds corner transport upwind advection (see :ref:`Chap:CdrCTU`). This is the solver that the examples use.
* :doxy:`CdrGodunov <classCdrGodunov>` adds Godunov advection from Chombo's ``EBAdvectLevelIntegrator`` (see :ref:`Chap:CdrGodunov`).

A time stepper uses the solver through a small set of calls:

* ``computeDivF``, ``computeDivD`` and ``computeDivJ`` compute the stabilized divergences of the advective flux :math:`\mathbf{v}\phi`, the diffusive flux :math:`D\nabla\phi`, and the combined flux :math:`\mathbf{J} = \mathbf{v}\phi - D\nabla\phi`.
  They take the time step that face states are extrapolated over (0 in a method-of-lines setting), the time step of the update that the result enters, and flags that include or exclude the EB and domain fluxes.
* ``advanceEuler`` and ``advanceCrankNicholson`` advance the diffusion part implicitly, with an optional source term.
* ``computeAdvectionDt``, ``computeDiffusionDt`` and ``computeAdvectionDiffusionDt`` give the explicit time step limits.

``computeDivJ`` stabilizes advection and diffusion together, which is cheaper than two separate calls and is what unsplit integrators use.
The coefficients are set with ``setVelocity``, ``setDiffusionCoefficient``, ``setSource`` and ``setEbFlux`` (from mesh data, a constant or a function of position), or by writing directly into the data returned by ``getCellCenteredVelocity()``, ``getFaceCenteredDiffusionCoefficient()``, ``getSource()``, ``getEbFlux()`` and ``getDomainFlux()``.
The velocity is given at cell centers; the solver interpolates it to faces.
See :doxy:`CdrSolver <classCdrSolver>` for the complete interface, and the :ref:`Chap:AdvectionDiffusionModel` for a complete user of it.

.. _Chap:CdrDetails:

Discretization
--------------

.. _Chap:ExplicitDivergence:

Cut-cell divergences and redistribution
_______________________________________

For a flux :math:`\mathbf{G}`, the conservative finite-volume divergence in cell :math:`\mathbf{i}` with volume fraction :math:`\kappa_{\mathbf{i}}` is

.. math::

   \kappa_{\mathbf{i}} D_{\mathbf{i}}^c = \frac{1}{\Delta x}\left(\sum_{f}\alpha_f G_f + \alpha_{\textrm{EB}}G_{\textrm{EB}}\right),

where the sum runs over the faces of the cell, :math:`\alpha_f` are face apertures, :math:`G_f` is the normal flux at the face centroid (interpolated from face centers in cut cells), and :math:`G_{\textrm{EB}}` is the flux through the EB with area fraction :math:`\alpha_{\textrm{EB}}`.

.. figure:: /_static/figures/CutCell.png
   :width: 40%
   :align: center

   Location of centroid fluxes for cut cells.

The update :math:`\phi^{k+1} = \phi^k - \Delta t D^c` is unstable unless :math:`\Delta t` is proportional to the smallest :math:`\kappa`.
The solvers therefore stabilize the update in cut cells so that the regular time step applies.
The solver option ``which_redistribution`` selects how:

``volume`` (default)
   Flux redistribution.
   The update uses the hybrid divergence

   .. math::

      D_{\mathbf{i}}^H = \kappa_{\mathbf{i}} D_{\mathbf{i}}^c + (1-\kappa_{\mathbf{i}})D_{\mathbf{i}}^{nc},
      \qquad
      D_{\mathbf{i}}^{nc} = \frac{\sum_{\mathbf{j}\in N(\mathbf{i})}\kappa_{\mathbf{j}}D_{\mathbf{j}}^c}{\sum_{\mathbf{j}\in N(\mathbf{i})}\kappa_{\mathbf{j}}},

   where :math:`N(\mathbf{i})` are the neighbors of :math:`\mathbf{i}`.
   The mass that this misses, :math:`\delta M_{\mathbf{i}} = \kappa_{\mathbf{i}}\left(1-\kappa_{\mathbf{i}}\right)\left(D_{\mathbf{i}}^c - D_{\mathbf{i}}^{nc}\right)`, is redistributed to the neighbors in proportion to their volumes, which keeps the update conservative.
   The scheme is first order in cut cells and not monotone.

``state``
   Weighted state redistribution :cite:`BergerGiuliani2021,Giuliani2022`, see :ref:`Chap:StateRedistribution`.
   Conservative and monotone.

``none``
   The hybrid divergence without redistribution. Not conservative.

Where an EB crosses a refinement boundary, redistribution also moves mass between levels so that the composite update stays conservative.
Both stabilizations make the result depend on the time step of the update, so a divergence must only be used with the time step it was computed for, and divergences that enter the same update are summed before they are stabilized (``redistributeDivergence`` stabilizes such a sum).
In the code, the stabilizations are :doxy:`EBFluxRedistribution <classEBFluxRedistribution>` and :doxy:`EBStateRedistribution <classEBStateRedistribution>`, which both move mass with :doxy:`EBMassRedistribution <classEBMassRedistribution>`.

.. _Chap:StateRedistribution:

State redistribution
____________________

State redistribution starts from the conservative provisional state :math:`U_{\mathbf{i}} = \phi_{\mathbf{i}}^k - \Delta t D_{\mathbf{i}}^c`.
Each cut cell whose volume fraction is below the target :math:`\kappa_t` (``mesh.srd_target_volfrac``) is merged with up to :math:`2^{\textrm{DIM}}-1` neighbors into a neighborhood whose volume reaches the target.
A cell that belongs to :math:`N_{\mathbf{r}}` neighborhoods (its own included) gives the weight :math:`\alpha_1/N_{\mathbf{r}}` to each of the others and :math:`\alpha_0` to its own, where :math:`\alpha_1` makes the neighborhood volume equal to the target.
Each neighborhood has a weighted average and centroid, and a limited linear reconstruction :math:`q` of the neighborhood averages (constant if ``mesh.srd_order`` is 0).
The new state is the weighted average of the reconstructions of the neighborhoods that contain the cell, evaluated at its centroid:

.. math::

   \phi_{\mathbf{r}}^{k+1} = \frac{1}{N_{\mathbf{r}}}\left(\alpha_0 N_{\mathbf{r}} q_{\mathbf{r}}(\mathbf{x}_{\mathbf{r}}) + \sum_{\mathbf{i}} \alpha_1 q_{\mathbf{i}}(\mathbf{x}_{\mathbf{r}})\right).

Mass is conserved in every neighborhood, and cells outside the neighborhoods keep the conservative update.

On AMR hierarchies the neighborhoods are centered on cells that are not covered by a finer level, following :cite:`BarrioSanchez2023`, but can contain cells that stand in for another level.
Mass moved into a ghost cell that overlays the coarser level goes to the coarse cell under it, which keeps the part :math:`\kappa` of it and redistributes the rest with mass redistribution.
Mass moved into a cell covered by the finer level goes to the fine cells under it, as the same change of the state in each.
This last rule differs from :cite:`BarrioSanchez2023`, which returns the mass to the coarse cell and so undoes the stabilization of a small coarse cell whose neighbors are all covered.

.. note::

   * State redistribution needs two ghost cells in the state and the divergence.
   * It is not available in axisymmetric (RZ) builds, and the ``CdrPlasma`` ``ImExSdc`` time stepper does not support it.
   * ``which_redistribution`` can be changed while running between ``volume`` and ``none``, but not to or from ``state``.

Diffusion
_________

The diffusive flux :math:`D\nabla\phi` uses centered differences on faces and the cut-cell gradients of the Helmholtz operator in :ref:`Chap:Helmholtz`, with :math:`D` stored on faces and on the EB.
Explicit diffusion enters ``computeDivD`` or ``computeDivJ`` and is limited by the time step from ``computeDiffusionDt``.
Implicit diffusion solves

.. math::

   \left(1 - \Delta t\,\nabla\cdot D\nabla\right)\phi^{k+1} = \phi^k + \Delta t S \quad\textrm{(Euler)},

or the corresponding Crank-Nicholson system, with the AMR multigrid solvers of :ref:`Chap:LinearSolvers`.
For a fully implicit Euler step the source should be centered at :math:`t+\Delta t`; otherwise the method is implicit-explicit.
The ``solver`` option (by default BiCGStab with a GMRES fallback, both preconditioned by multigrid) and the ``gmg_*`` options configure these solves.

.. _Chap:CdrMultigrid:

CdrMultigrid
------------

:doxy:`CdrMultigrid <classCdrMultigrid>` implements the diffusion part of ``CdrSolver`` (explicit and implicit, as above) and leaves advection to its subclasses, which compute the face states :math:`\phi_f` from the cell states and the face velocities.
The advective flux is then :math:`v_f\phi_f`.

.. _Chap:CdrCTU:

CdrCTU
------

:doxy:`CdrCTU <classCdrCTU>` computes the face states with the corner transport upwind (CTU) method: an upstream-centered Taylor expansion to the face and the half step, which includes the transverse flow through cell corners.
In 2D, for :math:`\mathbf{v} = (u,v)`,

.. math::

   \phi_{i\pm1/2,j}^{n+1/2} = \phi_{i,j}^n \pm \frac{1}{2}\min\left[1, 1 \mp \frac{\Delta t}{\Delta x}u_{i,j}^n\right]\left(\Delta^x\phi\right)_{i,j}^n - \frac{\Delta t}{2\Delta x}v_{i,j}^n\left(\Delta^y\phi\right)_{i,j}^n,

where :math:`\Delta^x\phi` is the limited normal slope and :math:`\Delta^y\phi` the upwind transverse difference (:math:`\phi_{i,j+1}-\phi_{i,j}` for :math:`v<0`, :math:`\phi_{i,j}-\phi_{i,j-1}` for :math:`v>0`).
The flux on each face is the upwind face state times the face velocity.
In 3D, each face state also includes the corner term :math:`\frac{1}{3}\left(\frac{\Delta t}{\Delta x}\right)^2|v_t||v_s|\left(\Delta^t\Delta^s\phi\right)` of the two transverse directions :math:`t,s`, without which the update is unstable for Courant numbers above 1/2 in all three directions; it is left out next to covered cells.
With ``"use_ctu": false``, the transverse terms are dropped and the method is the donor-cell method.

.. _Chap:CTUSlopes:

Slopes
______

``slope_limiter`` selects the normal slope from :math:`\Delta_l = \phi_{i,j} - \phi_{i-1,j}` and :math:`\Delta_r = \phi_{i+1,j} - \phi_{i,j}`:

* ``none``: no slope (first-order upwind).
* ``minmod`` (default): the smaller of :math:`\Delta_l` and :math:`\Delta_r` in magnitude if they have the same sign, otherwise zero.
* ``monotonized_central``: :math:`\textrm{sgn}\left(\Delta_l + \Delta_r\right)\min\left(\left|\frac{\Delta_l + \Delta_r}{2}\right|, 2\left|\Delta_l\right|, 2\left|\Delta_r\right|\right)` if :math:`\Delta_l` and :math:`\Delta_r` have the same sign, otherwise zero.
* ``superbee``: the larger in magnitude of :math:`\textrm{minmod}\left(\Delta_l, 2\Delta_r\right)` and :math:`\textrm{minmod}\left(\Delta_r, 2\Delta_l\right)`.

.. note::

   The compressive limiters (``monotonized_central`` and ``superbee``) sharpen profiles along the grid diagonals when they are combined with the transverse terms, the shape distortion of one-dimensional limiters in multidimensional schemes described in :cite:`Thuburn1996`.
   In streamer simulations this bends the space-charge layer at the streamer head, and in axisymmetric simulations it can make a positive streamer branch off the axis into a ring.
   ``minmod`` does not do this with the transverse terms, nor does ``monotonized_central`` without them, which is why the streamer examples use ``minmod``.

Embedded boundaries
___________________

With ``"eb_inflow_state": true`` (default), an EB where the flow leaves the boundary is an inflow boundary with the state :math:`\phi_{\textrm{EB}} = \max\left(0, -F_{\textrm{EB}}/(\mathbf{v}\cdot\mathbf{n})\right)`, where :math:`F_{\textrm{EB}}` is the EB flux (positive out of the fluid) and :math:`\mathbf{n}` the EB normal into the fluid.
The slope of a cut cell on a side that the EB closes uses :math:`\phi_{\textrm{EB}}` as the neighbor, and the state on an outgoing face of a cut cell is the time average of cell fluid and fluid that entered through the EB.
This limits the outflow of a small cut cell to its content, rather than leaving it to the cut-cell stabilization.

Flux correction
_______________

With ``"flux_correction": true`` (default), the second-order face fluxes are limited so that one advective update stays non-negative (flux-corrected transport limited to positivity).
The first-order fluxes give a non-negative update; for each cell, the second-order corrections that take mass out of it are limited to the mass that the first-order update leaves, and each face correction is scaled by the factor of the cell that it takes mass from, which keeps the update conservative.
The guarantee holds for one update :math:`\phi - \Delta t\nabla\cdot(\mathbf{v}\phi)` with the time step passed to ``computeDivF``, within the CTU or donor-cell time step, so Heun's method stays non-negative while spectral deferred corrections do not.
It does not cover cut cells (the limiter acts before the cut-cell stabilization), ghost cells on refinement boundaries, multi-valued cells, or the refluxed coarse fluxes on refinement boundaries.

.. _Chap:CTUStep:

Time step
_________

The explicit advective time step limits are

.. math::

   \textrm{Donor-cell}: \Delta t \leq \frac{\Delta x}{|v_x| + |v_y| + |v_z|},
   \qquad
   \textrm{CTU}: \Delta t \leq \frac{\Delta x}{\max\left(|v_x|,|v_y|,|v_z|\right)}.

For flow along the grid diagonal in 3D, CTU allows a three times larger time step.
The transverse terms are only present when the face states are extrapolated in time, so integrators that do not extrapolate (such as Heun's method in ``AdvectionDiffusion`` or the Euler and RK2 advection in ``CdrPlasma``) use the donor-cell limit.

.. _Chap:CdrGodunov:

CdrGodunov
----------

:doxy:`CdrGodunov <classCdrGodunov>` computes the face states with the Godunov method of Chombo's ``EBAdvectLevelIntegrator``, with time extrapolation and limited slopes (``limit_slopes``), and optionally the source term in the extrapolation (``extrap_source``).
It fills its own ghost cells and works with the default ``mesh.eb_ghost``.
It has no flux correction or EB inflow state; ``CdrCTU`` is the solver to use unless the Chombo discretization is wanted specifically.

Configuring the solvers from a case
-----------------------------------

The time stepper creates one solver per species, of the class given by ``stepper.cdr.type``.
The options go under the ``"*"`` key and apply to every species:

.. code-block:: json

   "stepper": {
     "cdr": {
       "type": "CdrCTU",
       "*": {
         "slope_limiter": "minmod",
         "use_ctu": true,
         "which_redistribution": "volume",
         "bc.x.lo": "outflow",
         "bc.x.hi": "outflow",
         "plot_vars": ["phi", "vel", "src"]
       }
     }
   }

The domain boundary condition on each side, ``bc.<dir>.<side>``, is one of

* ``wall`` (default): no flux.
* ``outflow``: species leave with the computed upwind advective flux; nothing flows in, and there is no diffusive flux.
* ``data``: the outward flux supplied by the physics module (through ``getDomainFlux()``).
* ``function``: an inward flux from a function set in code with ``setDomainBcFunction``.
* ``solver``: the solver's own computed flux.

The domain conditions are not used on the axis in RZ.
The EB flux is always set by the physics module, through ``setEbFlux`` or ``getEbFlux()``.
``plot_vars`` selects among ``phi``, ``vel``, ``src``, ``dco`` and ``ebflux``, and ``plot_mode`` writes either densities or particle numbers per cell.
All options, with defaults, are in :ref:`Chap:ReferenceCdrCTU` and :ref:`Chap:ReferenceCdrGodunov`.

.. _Chap:CdrSpecies:

CdrSpecies
----------

:doxy:`CdrSpecies <classCdrSpecies>` describes a species to the solver: its name (used in plot files), its charge number, whether it is mobile and whether it is diffusive, and its initial data.
It contains no discretization.
The initial density is the function ``initialData(position, time)`` plus the particles in ``getInitialParticles()``, which are deposited with the nearest-grid-point scheme (see :ref:`Chap:Particles`).
Physics modules subclass ``CdrSpecies``; the plasma models build their species from the case.

Example applications
--------------------

* :ref:`Chap:AdvectionDiffusionModel`.
* :ref:`Chap:CdrPlasmaModel`.
