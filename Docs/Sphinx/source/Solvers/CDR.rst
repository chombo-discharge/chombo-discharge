.. _Chap:CDR:

Convection-Diffusion-Reaction
=============================

Here, we discuss the discretization of the equation 

.. math::
   :label: cdr_equation
   
   \frac{\partial \phi}{\partial t} + \nabla\cdot\left(\mathbf{v} \phi - D\nabla \phi\right) = S.

We assume that :math:`\phi` is discretized by cell-centered averages (note that cell centers may lie inside solid boundaries), and use finite volume methods to construct fluxes in cut cells and regular cells.
Here, :math:`\mathbf{v}` indicates a drift velocity and :math:`D` is the (isotropic) diffusion coefficient.

.. note::
   
   Using cell-centered versions :math:`\phi` might be problematic for some models since the state is extended outside the valid region.
   Models might have to recenter the state in order to compute e.g. physically meaningful reaction terms in cut-cells.

.. tip::
   
   Source code for the convection-diffusion-reaction solvers reside in :file:`$DISCHARGE_HOME/Source/ConvectionDiffusionReaction`.

.. _Chap:CdrSolver:   

CdrSolver
---------

The :doxy:`CdrSolver <classCdrSolver>` class contains the interface for solving advection-diffusion-reaction problems.
``CdrSolver`` is an abstract class and does not contain any specific advective or diffusive discretization (these are added by implementation classes).
However, ``CdrSolver`` supplies a useful interface that includes implementations of regrid functions and I/O capabilities, such that only the advective and diffusive discretizations need to be provided.

The implementation layers of the CDR capabilities consist of the following:

#. :ref:`Chap:CdrMultigrid`, which inherits from ``CdrSolver`` and adds a second order accurate discretization for the diffusion operator.
   This includes both explicit and implicit discretizations, where the implicit discretization uses geometric multigrid to resolve the diffusion problem.
#. :ref:`Chap:CdrCTU` and :ref:`Chap:CdrGodunov` which inherit from ``CdrMultigrid`` and add a second order accurate spatial discretization for the advection operator. 

Most applications use the :ref:`Chap:CdrCTU` class which contains a second order accurate discretization with slope limiters.
:ref:`Chap:CdrGodunov` is a similar operator, but the advection code for this is distributed by the ``Chombo`` team.
The C++ API for these classes is documented in :doxy:`CdrSolver <classCdrSolver>`, :doxy:`CdrMultigrid <classCdrMultigrid>`, :doxy:`CdrCTU <classCdrCTU>` and :doxy:`CdrGodunov <classCdrGodunov>`.

Explicit advance methods for :eq:`cdr_equation` only require an approximation to the right-hand side of the equation.
These approximations are encapsulated by the following functions:

.. _cdr_div_functions:
.. code-block:: c++
   :caption: Functions responsible for calculating approximations to divergence operators.

   // div(J) with J = v*phi - D*grad(phi)
   void computeDivJ(EBAMRCellData& a_divJ, EBAMRCellData& a_phi, const Real a_extrapDt, const Real a_dt,
                    const bool a_conservativeOnly, const bool a_ebFlux, const bool a_domainFlux);

   // div(v*phi)
   void computeDivF(EBAMRCellData& a_divF, EBAMRCellData& a_phi, const Real a_extrapDt, const Real a_dt,
                    const bool a_conservativeOnly, const bool a_ebFlux, const bool a_domainFlux);

   // div(D*grad(phi))
   void computeDivD(EBAMRCellData& a_divD, EBAMRCellData& a_phi, const Real a_dt,
                    const bool a_conservativeOnly, const bool a_ebFlux, const bool a_domainFlux);

The first argument holds the result, and ``a_phi`` is the cell-centered state (its ghost cells are filled by the call).
``a_extrapDt`` is the time step that the advective face states are extrapolated over, and ``a_dt`` is the time step of the update that the result is used in.
If ``a_conservativeOnly`` is true, the result is the conservative divergence without cut-cell redistribution.
``a_ebFlux`` and ``a_domainFlux`` include the fluxes through the embedded boundary and the domain boundaries.

These functions are not implemented in ``CdrSolver``, but in subclasses.
In the current structure, :ref:`Chap:CdrMultigrid` supplies the diffusive discretization and :ref:`Chap:CdrCTU` supplies the advective discretization.

The implicit advance methods for ``CdrSolver`` are encapsulated by the following functions:

.. _cdr_implicit_diffusion:
.. code-block:: c++
   :caption: Implicit diffusion advance functions.

   void advanceEuler(EBAMRCellData& a_newPhi, const EBAMRCellData& a_oldPhi, const Real a_dt);
   void advanceEuler(EBAMRCellData& a_newPhi, const EBAMRCellData& a_oldPhi, const EBAMRCellData& a_source, const Real a_dt);

   void advanceCrankNicholson(EBAMRCellData& a_newPhi, const EBAMRCellData& a_oldPhi, const Real a_dt);
   void advanceCrankNicholson(EBAMRCellData& a_newPhi, const EBAMRCellData& a_oldPhi, const EBAMRCellData& a_source, const Real a_dt);

These advance ``a_oldPhi`` (the solution at time :math:`t`) to ``a_newPhi`` (the solution at time :math:`t + \Delta t`) with implicit diffusion, using the implicit Euler or the Crank-Nicholson method.
The versions without ``a_source`` use a zero source term.
For a purely implicit Euler method the source term should be centered at :math:`t + \Delta t`; otherwise the method is implicit-explicit.

.. _Chap:CdrDetails:   

Discretization details
----------------------

.. _Chap:ExplicitDivergence:   

Explicit divergences and redistribution
_______________________________________

Computing explicit divergences for equations like

.. math::
   \frac{\partial \phi}{\partial t} + \nabla\cdot\mathbf{G} = 0

is problematic because of the arbitrarily small volume fractions of cut cells.
In general, we seek a method-of-lines update :math:`\phi^{k+1} = \phi^k - \Delta t \left[\nabla\cdot \mathbf{G}^k\right]` where :math:`\left[\nabla\cdot\mathbf{G}\right]` is a stable numerical approximation based on some finite volume approximation.

Pure finite volume methods use

.. math::
   \phi^{k+1} = \phi^k - \frac{\Delta t}{\kappa \Delta x^{\textrm{DIM}}}\int_V\nabla\cdot\mathbf{G}dV,
   :label: conservativeUpdate
   
where :math:`\kappa` is the volume fraction of a grid cell, :math:`\textrm{DIM}` is the spatial dimension and the volume integral is written as discretized surface integral
   
.. math::
   \int_V\nabla\cdot\mathbf{G}dV =\sum_{f\in f(V)}\left(\mathbf{G}_f\cdot \mathbf{n}_f\right)\alpha_f\Delta x^{\textrm{DIM} -1}.
   
The sum runs over all cell edges (faces in 3D) of the cell where :math:`G_f` is the flux on the edge centroid and :math:`\alpha_f` is the edge (face) aperture.

.. figure:: /_static/figures/CutCell.png
   :width: 40%
   :align: center

   Location of centroid fluxes for cut cells. 

However, taking :math:`[\nabla\cdot\mathbf{G}^k]` to be this sum leads to a time step constraint proportional to :math:`\kappa`, which can be arbitrarily small.
This leads to an unacceptable time step constraint for :eq:`conservativeUpdate`.
The solvers therefore stabilize the update in the cut cells, which allows a normal time step constraint.
The stabilization is selected with the solver option ``which_redistribution``:

* ``volume``: flux redistribution (the Chombo approach): the hybrid divergence, with the mass it misses redistributed to the neighboring cells, described below.
* ``state``: weighted state redistribution, see :ref:`Chap:StateRedistribution`.
* ``none``: the hybrid divergence without redistributing the mass that it misses. This is not conservative.

``which_redistribution`` can be changed at runtime between ``volume`` and ``none``, but not to or from ``state``: state redistribution needs an operator that is registered when the solver is set up.

Both stabilizations turn the conservative divergence into the right-hand side :math:`R` of a stabilized update :math:`\phi^{k+1} = \phi^k - \Delta t R`.
With state redistribution, :math:`R` depends on :math:`\phi^k` and on :math:`\Delta t`.
The divergence functions therefore take the time step of the update, and the result must only be used with that time step.
Divergences that enter the same update are added together before they are stabilized; ``computeDivJ`` does this for advection and diffusion, and ``redistributeDivergence`` stabilizes a sum of conservative divergences.

In the code, the stabilizations implement ``EBRedistribution``: ``EBFluxRedistribution`` for ``volume`` and ``none``, and ``EBStateRedistribution`` for ``state``.
Both move mass between cells with ``EBMassRedistribution``, which spreads a mass given in each cut cell over its neighboring cells, also across refinement boundaries.
Flux redistribution uses it for the mass that the hybrid divergence misses, state redistribution for its corrections on refinement boundaries, and the particle solvers for the mass that a hybrid deposition does not keep in a cut cell.

The hybrid scheme expands the range of influence of the cut cells.
First, we compute the conservative divergence

.. math::
  \kappa_{\mathbf{i}} D_\mathbf{i}^c =  \sum_f G_f\alpha_f\Delta x^{\textrm{DIM} -1},

where :math:`G_f = \mathbf{G}_f\cdot \mathbf{n}_f`. Next, we compute a non-conservative divergence :math:`D_{\mathbf{i}}^{nc}`

.. math::
   D_\mathbf{i}^{nc} =  \frac{\sum_{\mathbf{j}\in{N}\left(\mathbf{i}\right)}\kappa_{\mathbf{j}}D_\mathbf{i}^c}{\sum_{\mathbf{j}\in{N}\left(\mathbf{i}\right)}\kappa_{\mathbf{j}}}

where :math:`N(\mathbf{i})` indicates some neighborhood of cells around cell :math:`\mathbf{i}`. Next, we compute a hybridization of the divergences, 

.. math::
  D_{\mathbf{i}}^H = \kappa_{\mathbf{i}} D_{\mathbf{i}}^c + (1-\kappa_{\mathbf{i}})D_{\mathbf{i}}^{nc},

and perform an intermediate update
  
.. math::
   \phi_{\mathbf{i}}^{k+1} = \phi_{\mathbf{i}}^k - \Delta tD_{\mathbf{i}}^H.
   
The hybrid divergence update fails to conserve mass by an amount :math:`\delta M_{\mathbf{i}} = \kappa_{\mathbf{i}}\left(1-\kappa_{\mathbf{i}}\right)\left(D_{\mathbf{i}}^c - D_{\mathbf{i}}^{nc}\right)`.
In order to maintain overall conservation, the excess mass is redistributed into neighboring grid cells.
Let :math:`\delta M_{\mathbf{i}, \mathbf{j}}` be the redistributed mass from :math:`\mathbf{j}` to :math:`\mathbf{i}` where
   
.. math::
   \delta M_{\mathbf{i}} = \sum_{\mathbf{j} \in N(\mathbf{i})}\delta M_{\mathbf{i}, \mathbf{i}}.

This mass is used as a local correction in the vicinity of the cut cells, i.e.
   
.. math::
   \phi_{\mathbf{i}}^{k+1} \rightarrow \phi_{\mathbf{i}}^{k+1} + \delta M_{\mathbf{j}\in N(\mathbf{i}), \mathbf{i}},

where :math:`\delta M_{\mathbf{j}\in N(\mathbf{i}), \mathbf{i}}` is the total mass redistributed to cell :math:`\mathbf{i}` from the other cells.
After these steps, we define
   
.. math::
   \left[\nabla\cdot\mathbf{G}^k\right]_{\mathbf{i}} \equiv \frac{1}{\Delta t}\left(\phi_{\mathbf{i}}^{k+1} - \phi_{\mathbf{i}}^k\right)

Numerically, the above steps for computing a conservative divergence of a one-component flux :math:`\mathbf{G}` are implemented in the convection-diffusion-reaction solvers, which also respects boundary conditions (e.g. charge injection).
The user will need to call the function

.. code-block:: c++

   void computeDivG(EBAMRCellData&       a_divG,
                    EBAMRFluxData&       a_G,
                    const EBAMRIVData&   a_ebFlux,
                    const EBAMRCellData& a_phi,
                    const Real           a_dt,
                    const bool           a_conservativeOnly);

where ``a_G`` is the numerical representation of :math:`\mathbf{G}` over the cut-cell AMR hierarchy and must be stored on cell-centered faces, and ``a_ebFlux`` is the flux through the embedded boundary.
``a_phi`` is the state that the update starts from and ``a_dt`` is the (signed) time step of the update :math:`\phi^{k+1} = \phi^k - \Delta t\nabla\cdot\mathbf{G}`; the cut-cell stabilization can depend on both, so the result must only be used with this time step.
The above steps are performed by interpolating ``a_G`` to face centroids in the cut cells for computing the conservative divergence, and the remaining steps are then performed successively.
The result is put in ``a_divG``.

Note that when refinement boundaries intersect with embedded boundaries, the redistribution process is far more complicated since it needs to account for mass that moves over refinement boundaries.
These additional complications are taken care of inside ``a_divG``, but are not discussed in detail here. 

.. caution::
   
   Mass redistribution has the effect of not being monotone and thus not TVD, and the discretization order is formally :math:`\mathcal{O}(\Delta x)`. 

.. _Chap:StateRedistribution:

State redistribution
____________________

With ``"which_redistribution": "state"``, the solvers use weighted state redistribution :cite:`BergerGiuliani2021,Giuliani2022`, following the implementation in AMReX.
The update starts from the provisional state :math:`U_{\mathbf{i}} = \phi_{\mathbf{i}}^k - \Delta t D_{\mathbf{i}}^c`, which is conservative but unstable in small cells.
Each cut cell whose volume fraction is below a target :math:`\kappa_t` (``mesh.srd_target_volfrac``, 0.5 by default) is merged with up to :math:`2^{\textrm{DIM}}-1` neighbors into a neighborhood whose volume reaches the target.
A cell that is part of :math:`N_{\mathbf{r}}` neighborhoods (its own included) contributes the weight :math:`\alpha_1/N_{\mathbf{r}}` to each of the others, where :math:`\alpha_1` makes the neighborhood volume equal to the target, and :math:`\alpha_0` to its own.
Each neighborhood has a weighted average :math:`\hat{U}` and centroid, and a limited linear reconstruction :math:`q` of the neighborhood averages (``mesh.srd_order`` = 2; 0 uses the averages only).
The new state of a cell is the weighted average of the reconstructions of the neighborhoods that contain it, evaluated at its centroid,

.. math::

   \phi_{\mathbf{r}}^{k+1} = \frac{1}{N_{\mathbf{r}}}\left(\alpha_0 N_{\mathbf{r}} q_{\mathbf{r}}(\mathbf{x}_{\mathbf{r}}) + \sum_{\mathbf{i}} \alpha_1 q_{\mathbf{i}}(\mathbf{x}_{\mathbf{r}})\right),

and the right-hand side is :math:`R = (\phi^k - \phi^{k+1})/\Delta t`.
The redistribution conserves mass in every neighborhood.
Cells outside the merged neighborhoods keep the conservative update.

On AMR hierarchies the redistribution follows :cite:`BarrioSanchez2023`.
The neighborhoods are centered on the cells of a level that are not covered by a finer level, but they can contain cells that stand in for another level: cells covered by the finer level, and ghost cells that overlay the coarser level.
The mass that the redistribution moves between a cell of the level and a stand-in is moved to the cells that the stand-in represents.
Mass moved into a ghost cell goes to the coarse cell under it, which keeps the part :math:`\kappa` of it and redistributes the rest with mass redistribution, as in :cite:`BarrioSanchez2023`.
Mass moved into a covered cell goes to the fine cells under it, as the same change of the state in each of them.
This differs from :cite:`BarrioSanchez2023`, which gives it back to the coarse cell; that undoes the stabilization of a small coarse cell whose neighbors are all covered.

.. note::

   * State redistribution needs two ghost cells in the state and the divergence.
   * The ``CdrPlasma`` ImExSdc time stepper does not support state redistribution.
   * ``which_redistribution`` cannot be switched to or from ``state`` at runtime.

.. _Chap:ExplicitAdvection:

Explicit advection
__________________

Scalar advection updates follow the computation of the explicit divergence discussed in :ref:`Chap:ExplicitDivergence`.
The face-centered fluxes :math:`\mathbf{G} = \phi\mathbf{v}` are computed by instantiation classes for the convection-diffusion-reaction solvers.
The function signature for explicit advection (``computeDivF``) was given in :numref:`cdr_div_functions`.

The face-centered fluxes are computed by using the velocities and boundary conditions that reside in the solver, and the result is put in ``a_divF`` using the procedure outlined above.
In the simplest case, these fluxes are simply calculated using an upwind rule, potentially extrapolated with slope-limiters from the cell-center.
In more complex cases, we use both the normal and transverse slopes in a cell.
The argument ``a_extrapDt`` is the time step that the face states are extrapolated over.
It is not needed in a method-of-lines context (pass 0), but it is used in e.g. :ref:`Chap:CdrCTU` for computing transverse derivatives in order to expand the stability region of the discretization (i.e., permit larger CFL numbers).
The argument ``a_dt`` is the time step of the update that the result is used in, which the cut-cell stabilization needs. 

For example, in order to perform an advective advance with the explicit Euler rule over a time step :math:`\Delta t`, one would perform the following:

.. code-block:: c++

   CdrSolver* solver;

   EBAMRCellData& phi = solver->getPhi(); // Cell-centered state

   EBAMRCellData divF;
   amr->allocate(divF, solver->getRealm(), phase::gas, 1);

   solver->computeDivF(divF, phi, 0.0, dt, false, true, true); // Computes divF including BCs
   DataOps::incr(phi, divF, -dt);                              // Makes phi -> phi - dt*divF

.. _Chap:ExplicitDiffusion:
   
Explicit diffusion
__________________

Explicit diffusion is performed in much the same way as explicit advection, with the exception that the general flux :math:`\mathbf{G} = D\nabla\phi` is computed by using centered differences on face centers.
The function signature for explicit diffusion (``computeDivD``) was given in :numref:`cdr_div_functions`. 

For example, to use an explicit Euler update of a diffusion-only problem, we increment in the same way as for explicit advection:

.. code-block:: c++

   CdrSolver* solver;

   EBAMRCellData& phi = solver->getPhi(); // Cell-centered state

   EBAMRCellData divD;
   amr->allocate(divD, solver->getRealm(), phase::gas, 1);

   solver->computeDivD(divD, phi, dt, false, true, true); // Computes divD including BCs
   DataOps::incr(phi, divD, dt);                          // Makes phi -> phi + dt*divD

.. _Chap:ExplicitAdvectionDiffusion:
   
Explicit advection-diffusion
____________________________

There is also functionality for aggregating explicit advection and diffusion advances.
The reason for this is that the cut-cell overhead is only applied once on the combined flux :math:`\phi\mathbf{v} - D\nabla\phi` rather than on the individual fluxes.
For non-split methods this leads to some performance improvement since the interpolation of fluxes on cut-cell faces only needs to be performed once. 
The signature for this is precisely the same as for explicit advection and diffusion, but aggregated as a function ``computeDivJ``.
The function signature is given in :numref:`cdr_div_functions`. 

For example, in order to perform an advection-diffusion advance over a time step :math:`\Delta t`, one would perform the following:

.. code-block:: c++

   CdrSolver* solver;

   EBAMRCellData& phi = solver->getPhi(); // Cell-centered state

   EBAMRCellData divJ;
   amr->allocate(divJ, solver->getRealm(), phase::gas, 1);

   solver->computeDivJ(divJ, phi, 0.0, dt, false, true, true); // Computes divJ including BCs
   DataOps::incr(phi, divJ, -dt);                              // Makes phi -> phi - dt*divJ

Often, time integrators have the option of using implicit or explicit diffusion.
If the time-evolution is not split (i.e. not using a Strang or Godunov splitting), the integrators will often call ``computeDivJ`` rather than separately calling ``computeDivF`` and ``computeDivD``.
If you had a split-step Godunov method, the above procedure for a forward Euler method for both parts would be:

.. code-block:: c++

   CdrSolver* solver;

   const Real dt = 1.0;

   solver->computeDivF(...);      // Computes divF = div(v*phi)
   DataOps::incr(phi, divF, -dt); // Makes phi -> phi - dt*divF

   solver->computeDivD(...);      // Computes divD = div(D*nabla(phi))
   DataOps::incr(phi, divD, dt);  // Makes phi -> phi + dt*divD

However, the cut-cell redistribution dance (flux interpolation, hybrid divergence, and redistribution) would then be performed twice. 

.. _Chap:ImplicitDiffusion:

Implicit diffusion
__________________

Usage of implicit diffusion can occasionally be necessary, especially if the diffusive time step leads to numerical stiffness and severe time step limitations.
The convection-diffusion-reaction solvers support two basic implicit diffusion solves which were given in :ref:`cdr_implicit_diffusion`.

As an example, performing a split-step Godunov method with the Euler rules for explicit advection and implicit diffusion is done as follows:

.. code-block:: c++

   // Compute phi = phi - dt*div(F)
   solver->computeDivF(divF, phi, ...);
   DataOps::incr(phi, divF, -dt);

   // Implicit diffusion advance over a time step dt.
   DataOps::copy(phiOld, phi);            
   solver->advanceEuler(phi, phiOld, dt); 

.. _Chap:CdrMultigrid:

CdrMultigrid
------------

``CdrMultigrid`` adds second-order accurate implicit diffusion code to ``CdrSolver``, but leaves the advection code unimplemented.
The class can use either implicit or explicit diffusion using second-order cell-centered stencils.
In addition, ``CdrMultigrid`` adds two implicit time-integrators, an implicit Euler method and a Crank-Nicholson method.

The ``CdrMultigrid`` layer uses the Helmholtz discretization discussed in :ref:`Chap:Helmholtz`.
It implements the pure functions required by :ref:`Chap:CdrSolver` but introduces the pure function

.. code-block:: c++

   virtual void advectToFaces(EBAMRFluxData&       a_facePhi,
                              const EBAMRCellData& a_phi,
                              const EBAMRFluxData& a_faceVelocity,
                              const Real           a_extrapDt,
                              const Real           a_dt) = 0;

which computes the face-centered states ``a_facePhi`` from the cell-centered states ``a_phi`` and the normal component of the face-centered velocity.
``a_extrapDt`` is the time step that the states are extrapolated over, and ``a_dt`` is the time step of the update that the face states enter (or zero if they enter no update).
The face states defined by this function are used when forming a finite-volume approximation to the divergence operators.
In the simplest case, the face-centered values of :math:`\phi` are formed by an upwind approximation of the cell-centered states.

.. _Chap:CdrCTU:

CdrCTU
------

``CdrCTU`` is an implementation class that uses the corner transport upwind (CTU) discretization.
The CTU discretization uses information that propagates over corners of grid cells when calculating the face states.
It can combine this with the use of various limiters:

* No limiter.
* Minmod.
* Superbee.
* Monotonized central differences.

In addition, ``CdrCTU`` can turn off the transverse terms in which case the discretization reduces to the donor cell method where only normal slopes are used.
A standard CFL condition will apply in this case.

Our motivation for using the CTU discretization lies in the time step selection for the CTU and donor-cell methods, see :ref:`Chap:CTUStep`.
Typically, we want to achieve a dimensionally independent time step that is the same in 1D, 2D, and 3D, but without directional splitting. 

Face extrapolation
__________________

The finite volume discretization uses an upstream-centered Taylor expansion that extrapolates the cell-centered term to half-edges and half-steps:

.. math::

   \phi_{i+1/2,j,}^{n+1/2} = \phi_{i,j,k}^n + \frac{\Delta x}{2}\frac{\partial \phi}{\partial x} + \frac{\Delta t}{2}\frac{\partial \phi}{\partial t} + \mathcal{O}\left(\Delta t^2\right) + \mathcal{O}\left(\Delta t\Delta x\right)

Note that the truncation order is :math:`\Delta t^2 + \Delta x\Delta t` where the latter term is due to the cross-derivative :math:`\frac{\partial^2\phi}{\partial t\partial x}`. 
The resulting expression in 2D for a velocity field :math:`\mathbf{v} = (u,v)` is

.. math::

   \phi_{i\pm1/2,j}^{n+1/2,+} = \phi_{i,j}^n \pm \frac{1}{2}\min\left[1, 1 \mp \frac{\Delta t}{\Delta x}u_{i,j}^n\right]\left(\Delta^x\phi\right)_{i,j}^n - \frac{\Delta t}{2\Delta x}v_{i,j}^n\left(\Delta^y\phi\right)_{i,j}^n,

Here, :math:`\Delta^x` are the regular (normal) slopes whereas :math:`\Delta^y` are the transverse slopes.
The transverse slopes are given by

.. math::

   (\Delta^y\phi)_{i,j}^n = \begin{cases}
   \phi_{i,j+1}^n - \phi_{i,j}^n, & v_{i,j}^n < 0 \\
   \phi_{i,j}^n - \phi_{i,j-1}^n, & v_{i,j}^n > 0 \\   
   \end{cases}

In 3D, each face state also includes the corner term :math:`\frac{1}{3}\left(\frac{\Delta t}{\Delta x}\right)^2|v_t||v_s|\left(\Delta^t\Delta^s\phi\right)`, where :math:`t` and :math:`s` are the two transverse directions and :math:`\Delta^t\Delta^s\phi` is the upwind mixed difference.
For constant velocity, it completes the update to the product of the one-dimensional upwind updates, which is stable up to the CTU time step below.
Without it, the 3D update is unstable for Courant numbers above 1/2 in all three directions.
The term is left out next to covered cells.

.. _Chap:CTUSlopes:

Slopes
______

For the normal slopes, the user can choose between the minmod, superbee, and monotonized central difference (MC) slopes.
Let :math:`\Delta_l = \phi_{i,j}^n - \phi_{i-1,j}^n` and :math:`\Delta_r = \phi_{i+1,j}^n - \phi_{i,j}^n`.
The slopes are given by:

.. math::

   \text{minmod: }\left(\Delta^x\phi\right)_{i,j}^n &= \begin{cases}
   \Delta_l & |\Delta_l| < |\Delta_r| \text { and } \Delta_l\Delta_r > 0 \\
   \Delta_r & |\Delta_l| > |\Delta_r| \text { and } \Delta_l\Delta_r > 0 \\
   0 & \text{otherwise}.
   \end{cases} \\[1ex]
   \text{MC: } \left(\Delta^x\phi\right)_{i,j}^n &= \text{sgn}\left(\Delta_l + \Delta_r\right)\min\left(\left|\frac{\Delta_l + \Delta_r}{2}\right|, 2\left|\Delta_l\right|, 2\left|\Delta_r\right|\right),\\[1ex]
   \text{superbee: }\left(\Delta^x\phi\right)_{i,j}^n &= \begin{cases}
   \Delta_1 & |\Delta_1| > |\Delta_2| \text { and } \Delta_1\Delta_2 > 0 \\
   \Delta_2 & |\Delta_1| < |\Delta_2| \text { and } \Delta_1\Delta_2 > 0 \\
   0 & \text{otherwise},
   \end{cases} \\[1ex]   

where for the superbee slope we have :math:`\Delta_1 = \text{minmod}\left(\Delta_l, 2\Delta_r\right)` and :math:`\Delta_2 = \text{minmod}\left(\Delta_r, 2\Delta_l\right)`.

.. note::

   With slopes, the CTU update is not guaranteed to be monotone or positive.
   For example, a cell with empty upwind neighbors on a diagonal flow becomes negative when the Courant number exceeds 1/2 in two directions, i.e. for CFL numbers above :math:`1/\sqrt{2}` in 2D with the CTU time step.
   Flux correction (below) keeps the update non-negative.

.. note::

   The compressive limiters (MC and superbee) sharpen profiles along the grid diagonals when they are combined with the transverse terms.
   A smooth blob advected diagonally becomes polygonal, increasingly so at larger Courant numbers.
   This is the shape distortion of one-dimensional limiters in multidimensional schemes described in :cite:`Thuburn1996`; it is not a loss of boundedness, so the flux correction does not remove it.
   Building the transverse differences from the upwinded one-dimensional face states :cite:`Colella1990`, instead of from the cell states, reduces it for the blob but does not remove it.

   In streamer simulations, the sharpening along the diagonals bends the space-charge layer at the streamer head.
   In axisymmetric simulations this can make a positive streamer branch off the axis into a ring.
   The minmod limiter does not do this with the transverse terms, and neither does the MC limiter without them (``"use_ctu": false``, with the donor-cell time step).
   For this reason the streamer examples use the minmod limiter.

Embedded boundaries
___________________

Where the flow leaves the EB, the EB is an inflow boundary with the state :math:`\phi_{\textrm{EB}} = \max\left(0, -F_{\textrm{EB}}/(\mathbf{v}\cdot\mathbf{n})\right)`, where :math:`F_{\textrm{EB}}` is the EB flux (positive out of the fluid) and :math:`\mathbf{n}` the EB normal pointing into the fluid.
An EB flux out of the fluid where the flow leaves the EB gives :math:`\phi_{\textrm{EB}} = 0`; the EB flux itself still enters the divergence.
With ``"eb_inflow_state": true``, this enters the discretization in two places:

* The slope of a cut cell on a side that the EB closes uses :math:`\phi_{\textrm{EB}}` as the neighbor, instead of the difference on the other side.
* The fluid that crosses an outgoing face of a cut cell during a time step comes from the cell only until the flow has carried the EB (a plane through the EB centroid) to the face; after that it is fluid that entered through the EB.
  The face state is the time average over the step, which limits the outflow of a cut cell to its content when nothing flows in through the EB.

Without this, a small cut cell where the flow leaves the EB can lose much more mass in one step than it contains, which the cut-cell stabilization then has to absorb.

Flux correction
_______________

With ``"flux_correction": true``, the face states are corrected so that the advective update stays non-negative (flux-corrected transport, limited to positivity).
The first-order CTU states (no slopes) give a non-negative update.
The difference between the second-order and the first-order states is a correction which can make the update negative.
For each cell, the corrections that take mass out of it are added up and limited to the mass that the first-order update leaves in the cell.
The correction on each face is scaled by the limiting factor of the cell that it takes mass from, so the update stays conservative.
Ghost cells on refinement boundaries and multi-valued cells are not limited.

The guarantee is limited to what the correction sees:

* It holds for one update :math:`\phi - \Delta t\nabla\cdot\mathbf{F}` with the time step ``a_dt`` passed to ``computeDivF``, provided the first-order update is non-negative. That requires ``a_extrapDt`` to be either ``a_dt`` (CTU) or 0 (donor cell), within the corresponding time step bound.
  Heun's method is a convex combination of two such updates and stays non-negative. Spectral deferred corrections combine divergences in a quadrature and do not.
* The limiter uses the face fluxes before they are interpolated to face centroids and before the cut-cell redistribution, so cut cells are not covered.
* On a refinement boundary, the coarse flux is replaced by the sum of the fine fluxes when refluxing. These are limited by the fine cells, not by the coarse cell they take mass from.
* The EB flux and the computed fluxes on domain faces are counted whether or not they enter the divergence, which can only make the limiting stronger.

.. _Chap:CTUStep:

Time step limitation
____________________

The stability region for the donor-cell and corner transport upwind methods are:

.. math::

   \text{Donor-cell}: \Delta t \leq \frac{\Delta x}{|v_x| + |v_y| + |v_z|}

   \text{CTU}: \Delta t \leq \frac{\Delta x}{\max\left(|v_x|,|v_y|,|v_z|\right)}

Note that when the flow is diagonal to the grid, i.e., :math:`|v_x| = |v_y| = |v_z|`, the CTU can use a time step that is three times larger than for the donor-cell method.

The CTU time step requires the transverse terms, which are only present when the face states are extrapolated in time (``a_extrapDt`` > 0).
Integrators that do not extrapolate in time, such as the Heun method in ``AdvectionDiffusion`` or the Euler and RK2 advection algorithms in ``CdrPlasma``, use the donor-cell time step.

Class options
_____________

When running the ``CdrCTU`` solver the user can adjust the advective algorithm by turning on/off slope limiters and the transverse term through the class options.
The options of the CDR solvers are set under the ``"*"`` key of ``stepper.cdr``, and apply to every species:

.. code-block:: json

   "stepper": {
     "cdr": {
       "type": "CdrCTU",
       "*": { "slope_limiter": "mc", "use_ctu": true, "plt_vars": ["phi", "vel"] }
     }
   }

The options are listed with their defaults and descriptions in :ref:`Chap:ReferenceCdrCTU`.
We do not discuss all options here, but note the following:

* ``slope_limiter``, which must be ``"none"``, ``"minmod"``, ``"mc"``, or ``"superbee"``.
* ``use_ctu``, which must be ``true`` or ``false``.
  If setting this to false, transverse terms are turned off the ``CdrCTU`` will use the donor-cell scheme and time step restriction.
* All options that begin with ``gmg_`` indicate control over how the geometric multigrid algorithm operates, e.g., number of smoothings on each level or the bottom solver type.
  In particular, ``gmg_coarse_fine_fluxes`` (default ``"reflux"``) selects how the AMR operator obtains the coarse-side fluxes on refinement boundaries: ``reflux`` applies a separate reflux correction step, while ``coarsen`` fills them by conservatively averaging the fine-level fluxes computed from the composite solution.
  The two formulations are mathematically equivalent.
* ``plt_vars`` indicate which variables are added to plot files.
* ``which_redistribution`` selects the cut-cell stabilization, see :ref:`Chap:ExplicitDivergence`.
* ``eb_inflow_state`` and ``flux_correction`` turn on the EB inflow state and the flux correction described above.
* ``bc.x.lo``, ``bc.x.hi``, ``bc.y.lo``, ... set the domain boundary conditions, one of ``"data"``, ``"function"``, ``"wall"``, ``"outflow"`` and ``"solver"``.
  With ``outflow``, the flux through a boundary face is the computed (upwind) advective flux where it leaves the domain; nothing flows in, and there is no diffusive flux.

.. _Chap:CdrGodunov:

CdrGodunov
----------

``CdrGodunov`` inherits from ``CdrMultigrid`` and adds advection code for Godunov methods.
This class borrows from ``Chombo`` internals (specifically, ``EBAdvectLevelIntegrator``) and can do second-order advection with time-extrapolation.

``CdrGodunov`` supplies (almost) the same discretization as ``CdrCTU`` with the exception that the underlying discretization can also be used for the incompressible Navier-Stokes equation.
However, it only supports the monotonized central difference limiter. 

``CdrGodunov`` uses the patch integrators of Chombo's ``EBAdvectLevelIntegrator`` and fills the ghost cells itself, so it works with the default ``mesh.eb_ghost``.

.. caution::
   
   ``CdrGodunov`` will be removed from future versions of ``chombo-discharge``.

Using CdrSolver
----------------

.. tip::
   
   For a complete example, see the :ref:`Chap:AdvectionDiffusionModel`.

Filling the solver
__________________

In order to obtain mesh data from the ``CdrSolver``, the user should use the following public member functions, which return references to the data held by the solver:

* ``getPhi()`` returns the cell-centered state :math:`\phi` (``EBAMRCellData``).
* ``getSource()`` returns the source term :math:`S` (``EBAMRCellData``).
* ``getCellCenteredVelocity()`` returns the cell-centered drift velocity :math:`\mathbf{v}` (``EBAMRCellData``).
* ``getFaceCenteredDiffusionCoefficient()`` returns the diffusion coefficient on faces (``EBAMRFluxData``).
* ``getEbCenteredDiffusionCoefficient()`` returns the diffusion coefficient on the embedded boundary (``EBAMRIVData``).
* ``getEbFlux()`` returns the flux through the embedded boundary (``EBAMRIVData``).
* ``getDomainFlux()`` returns the flux through the domain boundaries (``EBAMRIFData``).

To set the drift velocities, the user will fill the *cell-centered* velocities.
Interpolation to face-centered transport fluxes are done by ``CdrSolver`` during the discretization step, so there is normally no need to fill these directly.

The general way of setting the velocity is to get a direct handle to the velocity data:

.. code-block:: c++

   CdrSolver* solver;
   
   EBAMRCellData& veloCell = solver->getCellCenteredVelocity();

Then, ``veloCell`` can be filled with the cell-centered velocity.
One can use :doxy:`DataOps <classDataOps>` functions to fill the data directly using a C++ lambda:

.. code-block:: c++

   static void setValue(EBAMRCellData&                                        a_lhs,
                        const std::function<RealVect(const RealVect)>&        a_function,
                        const RealVect&                                       a_probLo,
                        const Vector<RealVect>&                               a_dx,
                        const Vector<RefCountedPtr<LayoutData<VoFIterator>>>& a_vofIter);

This sets all ``SpaceDim`` components of ``a_lhs`` from the function, evaluated at the cell centers.

This would typically look something like this:

.. code-block:: c++

   EBAMRCellData& veloCell = m_solver->getCellCenteredVelocity();

   auto veloFunc = [=](const RealVect x) -> RealVect
   {
     return RealVect::Unit;
   };

   DataOps::setValue(veloCell, veloFunc, ...);

The same procedure goes for the source terms, diffusion coefficients, boundary conditions and so on.

Adjusting output
________________

It is possible to adjust solver output when plotting data.
This is done with the option ``plt_vars`` in ``stepper.cdr["*"]``.
For example, for the ``CdrCTU`` implementation the following variables are available:

.. code-block:: json

   "cdr": { "type": "CdrCTU", "*": { "plt_vars": ["phi", "vel", "src", "dco", "ebflux"] } }

The options are ``phi``, ``vel``, ``dco``, ``src`` and ``ebflux``.

.. _Chap:CdrSpecies:

CdrSpecies
----------

The ``CdrSpecies`` class is a supporting class that passes information and initial conditions into ``CdrSolver`` instances.
``CdrSpecies`` specifies whether or not the advection-diffusion solver will use only advection, diffusion, both advection and diffusion, or neither.
It also specifies initial data, and provides a string identifier to the class (e.g., for identifying output in plot files).
However, it does not contain any discretization.

.. note::

   See :doxy:`CdrSpecies <classCdrSpecies>` for the ``CdrSpecies`` C++ API.

The below code block shows an example of how to instantiate a species.
Here, diffusion code is turned off and the initial data is one everywhere. 

.. code-block:: c++

   class MySpecies : public CdrSpecies {
   public:

      MySpecies(){
         m_mobile    = true;
	 m_diffusive = false;
	 m_name      = "mySpecies";
      }

      ~MySpecies() = default;

      Real initialData(const RealVect a_pos, const Real a_time) const override {
         return 1.0;
      }
   }

.. tip::
   
   It is also possible to use computational particles as an initial condition in ``CdrSpecies``. 
   In this case you need to fill ``m_initialParticles``, and these are then deposited with a nearest-grid-point scheme when instantiating the solver.
   See :ref:`Chap:Particles` for further details.   

   
Example application(s)
----------------------

Example applications that use the ``CdrSolver`` are:

* :ref:`Chap:AdvectionDiffusionModel`.
* :ref:`Chap:CdrPlasmaModel`.    
