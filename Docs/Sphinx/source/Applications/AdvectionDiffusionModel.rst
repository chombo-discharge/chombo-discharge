.. _Chap:AdvectionDiffusionModel:

Advection-diffusion model
=========================

The advection-diffusion model advects and diffuses a single scalar quantity with EB and AMR.
The equation of motion is

.. math::

   \frac{\partial\phi}{\partial t} + \nabla\cdot\left(\mathbf{v}\phi - D\nabla\phi\right) = 0.

The full implementation for this model consists of the following classes:

* :doxy:`AdvectionDiffusionStepper <classPhysics_1_1AdvectionDiffusion_1_1AdvectionDiffusionStepper>`, which implements :ref:`Chap:TimeStepper`.
* :doxy:`AdvectionDiffusionSpecies <classPhysics_1_1AdvectionDiffusion_1_1AdvectionDiffusionSpecies>`, which implements :ref:`Chap:CdrSpecies`, and thus parses the initial condition into the problem.
* :doxy:`AdvectionDiffusionTagger <classPhysics_1_1AdvectionDiffusion_1_1AdvectionDiffusionTagger>`, which implements :ref:`Chap:CellTagger` and flags cells for refinement and coarsening.

This module only uses :ref:`Chap:CdrSolver`.

.. tip::
   
   The source code for this problem is found in :file:`$DISCHARGE_HOME/Physics/AdvectionDiffusion`.
   See :doxy:`AdvectionDiffusionStepper <classPhysics_1_1AdvectionDiffusion_1_1AdvectionDiffusionStepper>` for the C++ API for this time stepper.

Time stepping
-------------

Two time stepping algorithms are supported:

#. A second-order Runge-Kutta method (Heun's method).
#. An implicit-explicit method (IMEX) which uses explicit upwind advection with time-centered face states (see :ref:`Chap:CdrCTU` and :ref:`Chap:CdrGodunov`) and a Crank-Nicolson diffusion solve.
   With diffusion switched off, the IMEX advance is a single explicit advective update.

   .. important::

      The Crank-Nicolson method is known to be marginally stable.

See :ref:`Chap:AdvectionDiffusionOptions` to see how to select between these two algorithms.

Heun's method
_____________

For Heun's method we perform the following steps:
Let :math:`\left[\nabla\cdot\mathbf{J}\left(\phi\right)\right]` be the finite-volume approximation to :math:`\nabla\cdot\left(\mathbf{v}\phi - D\nabla\phi\right)`, where :math:`\mathbf{J}\left(\phi\right) = \mathbf{v}\phi - D\nabla\phi`.
The Runge-Kutta advance is then

.. math::

   \phi^\prime &= \phi^k - \Delta t\left[\nabla\cdot\mathbf{J}\left(\phi^k\right)\right]\\
   \phi^{k+1} &= \phi^k - \frac{\Delta t}{2}\left(\left[\nabla\cdot\mathbf{J}\left(\phi^k\right)\right] + \left[\nabla\cdot\mathbf{J}\left(\phi^\prime\right)\right]\right)

.. warning::
   
   Note that when diffusion and advection are coupled in this way, we do not include the transverse terms in the :ref:`Chap:CdrCTU` discretization and limit the time step by

   .. math::

      \Delta t \leq \frac{1}{\frac{\sum_{i=1}^d |v_i|}{\Delta x} + \frac{2dD}{\Delta x^2}},

   where :math:`d` is the dimensionality and :math:`D` is the diffusion coefficient. 

IMEX
____

For the implicit-explicit advance, we use the :ref:`Chap:CdrCTU` discretization to center the divergence at the half time step.
We seek the update

.. math::
   
   \frac{\phi^{k+1} - \phi^k}{\Delta t} - \frac{1}{2}\left[\nabla\left(D\nabla\phi^k\right) + \nabla\left(D\nabla\phi^{k+1}\right)\right] = -\nabla\cdot\mathbf{v}\phi^{k+1/2},

which is a Crank-Nicolson discretization of the diffusion equation with a source term centered on :math:`k+1/2`.
We use the :ref:`Chap:CdrCTU` for obtaining the edge states :math:`\phi^{k+1/2}` and then complete the update by solving the corresponding Helmholtz equation

.. math::

   \phi^{k+1} - \frac{\Delta t}{2}\nabla\left(D\nabla\phi^{k+1}\right) = \phi^k - \Delta t\nabla\cdot\mathbf{v}\phi^{k+1/2} + \frac{\Delta t}{2}\nabla\left(D\nabla\phi^k\right).

In this case the time step limitation is the advective one,

.. math::

   \Delta t \leq \min_i\frac{\Delta x}{\left|v_i\right|}.

.. warning::

   It is possible to use this module with any implementation of ``CdrSolver``, but the IMEX discretization only makes sense if the hyperbolic term can be centered on :math:`k+1/2`.

If the truncation order of :math:`\phi^{k+1/2}` is :math:`\mathcal{O}\left(\Delta t^2\right)`, the resulting IMEX discretization is globally second order accurate.
For the :ref:`Chap:CdrCTU` discretization the edge states are accurate to :math:`\mathcal{O}\left(\Delta t\Delta x\right)`, so the scheme is globally first order convergent (but with a small error constant).
		

Initial data
------------

Default behavior
________________

By default, the initial data for this problem is given by a super-Gaussian blob

.. math::

   \phi\left(\mathbf{x},t=0\right) = \phi_0\exp\left(-\frac{\left|\mathbf{x}-\mathbf{x}_0\right|^4}{2R^4}\right),

where :math:`\phi_0` is an amplitude, :math:`\mathbf{x}_0` is the blob center and :math:`R` is the blob radius.
These are set by the options ``stepper.blob_amplitude``, ``stepper.blob_radius`` and ``stepper.blob_center`` (by default 1, 0.05 m and :math:`(0, 0.25, 0)` m).

Custom value
____________

For a more general way of specifying initial data, ``AdvectionDiffusionStepper`` has a public member function

.. code-block:: c++

   void setInitialData(const std::function<Real(const RealVect& a_position)>& a_initData) noexcept;

In a case file, ``stepper.initial_data`` sets the initial data as a function setting of the position ``pos``, e.g.

.. code-block:: json

   {
     "initial_data": {"kind": "expression", "expr": "exp(-dot(pos, pos) / 0.01)"}
   }

Velocity field
--------------

Default behavior
________________

The default velocity field for this class is

.. math::

   v_x &= -r\omega\sin\theta, \\
   v_y &=  r\omega\cos\theta, \\
   v_z &= 0,

where :math:`r = \sqrt{x^2 + y^2}`, :math:`\tan\theta = \frac{y}{x}`.
I.e. the flow field is a circulation around the Cartesian grid origin.

To adjust the velocity field through :math:`\omega` (1/s by default), set ``stepper.omega``.

Custom value
____________

For a more general way of setting a user-specified velocity, ``AdvectionDiffusionStepper`` has a public member function

.. code-block:: c++

   void setVelocity(const std::function<RealVect(const RealVect& a_position)>& a_velocity) noexcept;

In a case file, ``stepper.velocity`` sets the velocity, a vector, as a function setting of the position ``pos``, e.g.

.. code-block:: json

   {
     "velocity": {"kind": "expression", "expr": "if(norm(pos) > 0, pos / norm(pos), 0 * pos)"}
   }


Diffusion coefficient
---------------------

Default behavior
________________

The default diffusion coefficient for this problem is a constant, :math:`10^{-3}\,\textrm{m}^2/\textrm{s}`.
To adjust it, set ``stepper.diffco``.

Custom value
____________

For a more general way of setting the diffusion coefficient, ``AdvectionDiffusionStepper`` has a public member function

.. code-block:: c++

   void setDiffusionCoefficient(const std::function<Real(const RealVect& a_position)>& a_diffusion) noexcept;

In a case file, ``stepper.diffusion_coefficient`` sets the diffusion coefficient as a function setting of the position ``pos``, e.g.

.. code-block:: json

   {
     "diffusion_coefficient": {"kind": "constant", "value": 1E-3}
   }

Boundary conditions
-------------------

At the EB, this module uses a wall boundary condition (i.e. no flux into or out of the EB).
On domain edges (faces in 3D), the user can select between wall boundary conditions or outflow boundary conditions with the ``bc`` options of the solver in ``stepper.cdr["*"]``, e.g. ``"bc.x.lo": "wall", "bc.x.hi": "outflow"``.
See :ref:`Chap:CdrCTU`.

Cell refinement
----------------

The cell refinement is based on two criteria:

#. The amplitude of :math:`\phi`.
#. The local curvature :math:`\left|\nabla\phi\right|\Delta x/\phi`.

We refine if the curvature is above some threshold :math:`\epsilon_1` *and* the amplitude is above some threshold :math:`\epsilon_2`.
These are set through ``refine_curvature`` (0.25 by default) and ``refine_magnitude`` (no default, so a case must give it) in ``stepper.tagger``.
Both regular and cut cells are tagged.
The options every tagger has (``buffer``, ``tag_boxes`` and ``ref_boxes``, see :ref:`Chap:CellTagger`) also apply.

Cells that are not tagged are coarsened at the next regrid.

Setting up a new problem
------------------------

Start a case directory from the template of the module:

.. code-block:: bash

   discharge new AdvectionDiffusion mycase

The template, :file:`$DISCHARGE_HOME/Physics/AdvectionDiffusion/Templates/case.json`, sets the options of ``AdvectionDiffusion`` that have no default, and the ones whose value differs from the default, together with the files it refers to.
Check it and run it as in :ref:`Chap:FirstCase`. Every option is listed in :ref:`Chap:ReferenceAdvectionDiffusion`.

.. _Chap:AdvectionDiffusionOptions:

Solver configuration
--------------------

The ``AdvectionDiffusionStepper`` and ``AdvectionDiffusionTagger`` classes are configured in the ``stepper`` block (with ``"type": "AdvectionDiffusion"``) and the ``stepper.tagger`` block (with ``"type": "AdvectionDiffusionTagger"``) of the case file.
The main choices in the ``stepper`` block are:

* ``integrator``: the time integrator, either ``"heun"`` or ``"imex"`` (the default).
* ``cfl``: the time step as a fraction of the stability limit, which for ``heun`` is the combined advection-diffusion limit and for ``imex`` the advective limit only.
* ``advection`` and ``diffusion``: switch the advective and diffusive terms on or off (they cannot both be off, and ``imex`` needs advection).
* ``min_dt`` and ``max_dt``: bounds on the time step.
* ``diffco``, ``omega`` and ``blob_amplitude``, ``blob_radius``, ``blob_center``: the defaults described above, used when ``diffusion_coefficient``, ``velocity`` or ``initial_data`` are not given.
* ``cdr`` and ``tagger``: the options of the CDR solver and the cell tagger.

Every option, with its default and limits, is listed in :ref:`Chap:ReferenceAdvectionDiffusion` and :ref:`Chap:ReferenceAdvectionDiffusionTagger`.

Examples
--------

Some examples for this module are given in

* :file:`$DISCHARGE_HOME/Exec/Examples/AdvectionDiffusion/DiagonalFlowNoEB`
* :file:`$DISCHARGE_HOME/Exec/Examples/AdvectionDiffusion/PipeFlow`

Verification
------------

Spatial and temporal convergence tests for this module (and thus also the underlying solver implementation) are given in

* :file:`$DISCHARGE_HOME/Exec/Convergence/AdvectionDiffusion/C1`
* :file:`$DISCHARGE_HOME/Exec/Convergence/AdvectionDiffusion/C2`  

C1: Spatial convergence
_______________________

A spatial convergence test is given in :file:`$DISCHARGE_HOME/Exec/Convergence/AdvectionDiffusion/C1`.
The problem solves for an advected and diffused scalar in a rotational velocity in the presence of an EB:

.. _Fig:AdvectionDiffusionC1_1:
.. figure:: /_static/figures/AdvectionDiffusionC1_1.png
   :width: 40%
   :align: center

   Final state on a :math:`512^2` uniform grid. 

To compute the convergence rate we compute two solutions with grid spacings :math:`\Delta x` and :math:`\Delta x/2`, and estimate the solution error using the approach in :ref:`Chap:SpatialConvergence`. 
Figure :numref:`Fig:AdvectionDiffusionC1_2` shows the computed convergence rates with various choice of slope limiters.
We find 2nd order convergence in all three norms for sufficiently fine grid when using slope limiters, and first order convergence when limiters are turned off.
The reduced convergence rates at coarser grids occur due to 1) insufficient resolution of the initial density profile and 2) under-resolution of the geometry. 

.. _Fig:AdvectionDiffusionC1_2:
.. figure:: /_static/figures/AdvectionDiffusionC1_2.png
   :width: 70%
   :align: center

   Spatial convergence rates with various limiters. 

C2: Temporal convergence
________________________

A temporal convergence test is given in :file:`$DISCHARGE_HOME/Exec/Convergence/AdvectionDiffusion/C2`.
To compute the temporal convergence rate we compute two solutions using time steps :math:`\Delta t` and :math:`\Delta t/2`, and estimate the solution error using the approach in :ref:`Chap:TemporalConvergence`. 
Figure :numref:`Fig:AdvectionDiffusionC2` shows the computed convergence rates for the second order Runge-Kutta and the IMEX discretization. 
As expected, we find 2nd order convergence for Heun's method and first order convergence for the IMEX discretization. 

.. _Fig:AdvectionDiffusionC2:
.. figure:: /_static/figures/AdvectionDiffusionC2.png
   :width: 70%
   :align: center

   Temporal convergence rates. 
