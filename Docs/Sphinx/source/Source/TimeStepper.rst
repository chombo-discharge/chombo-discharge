.. _Chap:TimeStepper:

TimeStepper
***********

``TimeStepper`` is the abstract class through which a physics module solves its problem.
A time stepper owns the solvers, sets them up, advances them one step at a time, transfers them to new grids when the mesh changes, and declares what goes into plot and checkpoint files.
The :ref:`Chap:Driver` calls it at fixed points of the setup, the time loop and the regrids, and never touches the solvers directly.

.. tip::

   The full interface is documented on the :doxy:`TimeStepper <classTimeStepper>` page of the C++ API, declared in :doxy:`CD_TimeStepper.H <CD__TimeStepper_8H>`.

The :ref:`Chap:AdvectionDiffusionModel` is a small, complete time stepper and serves as the example on this page, see :doxy:`AdvectionDiffusionStepper <classPhysics_1_1AdvectionDiffusion_1_1AdvectionDiffusionStepper>`.

Registering a time stepper
==========================

A case chooses its time stepper with ``stepper.type``.
Each physics module adds its time steppers to the ``TimeStepper`` registry under that name, with the table of options that describes the ``stepper`` block and a factory that builds the time stepper from a :doxy:`BuildContext <classBuildContext>`.
The factory reads what it needs from the case through the context, e.g. the solver type or the functions of the initial data:

.. code-block:: c++

   TimeStepper::registry().add(
     "AdvectionDiffusion",
     &AdvectionDiffusionStepper::options(),
     [](BuildContext& a_context) -> TimeStepper* {
       RefCountedPtr<CdrSolver> solver = CdrSolver::registry().make(a_context.type("stepper.cdr"));

       return new AdvectionDiffusionStepper(solver);
     });

The options table is also what the generated reference (:ref:`Chap:ReferenceTimeSteppers`) and the case schema are made from.

The interface
=============

The pure virtual functions, which every time stepper implements, are

.. code-block:: c++

   void setupSolvers() override;
   void registerRealms() override;
   void initialData() override;
   void postInitialize() override;
   void postCheckpointSetup() override;
   Real computeDt() override;
   Real advance(Real a_dt) override;
   void printStepReport() override;

The other virtual functions have defaults.
Most of them act on the list that ``solvers()`` returns, so a time stepper whose versions would only forward to its solvers lists the solvers and implements none of them:

.. code-block:: c++

   std::vector<std::pair<std::string, Solver*>>
   AdvectionDiffusionStepper::solvers() const
   {
     return {{"cdr", &(*m_solver)}};
   }

Each entry is a solver with the instance name that its variables are published under.
The list is complete only after ``setupSolvers()``.

Setup
=====

The routines below are called by the :ref:`Chap:Driver` in this order (see its setup section).

.. _Chap:RegisterRealms:

``registerRealms``
   Registers the realms that the time stepper uses with :ref:`Chap:AmrMesh`, e.g. ``m_amr->registerRealm(Realm::Primal)``.
   All realms cover the same boxes but can be load balanced separately, which particle solvers use (see :ref:`Chap:Realm`).
   The realm ``"Primal"`` is always registered.

``setupSolvers``
   Creates the solvers and gives them their options, phase, realm, :ref:`Chap:AmrMesh` and :ref:`Chap:ComputationalGeometry`.
   It is called before any grid exists, so no mesh data can be allocated here.

.. _Chap:RegisterOperators:

``registerOperators``
   Registers the AMR operators that are needed (ghost-cell interpolation, coarsening, redistribution, particle-mesh operators, ...).
   A realm only builds the operators that are registered, at setup and at every regrid, and using one that is not registered stops the run.
   The default asks each solver to register its own, e.g. ``m_amr->registerOperator(s_eb_pwl_interp, m_realm, m_phase)``.

``allocate``
   Allocates mesh and particle data once the grids exist, and again after each regrid.
   The default allocates the data of each solver.

``initialData``
   Fills the solvers with initial data, e.g. densities, and solves for the electric field when the model needs it.
   It is called again after each initial regrid.

``postInitialize``
   Runs once, after the initial regrids, for work that need not repeat on every initial regrid.

``postCheckpointSetup``
   Runs after a restart has read the checkpoint data, and computes what was not checkpointed, e.g. the electric field from the potential.

Advancing
=========

``computeDt``
   Returns a trial time step.
   The :ref:`Chap:Driver` may shorten it to land on an output time or on the stop time.
   The advection-diffusion stepper, for example, limits it by the advection-diffusion limit for its explicit method and by the advection limit alone when diffusion is implicit, and clamps it between a minimum and a maximum.

``advance``
   Advances all equations by the given time step and returns the step it actually took, which adaptive methods may choose differently.
   This is usually the bulk of a time stepper.
   The core of Heun's method in the advection-diffusion stepper, with :math:`\mathbf{k} = \nabla\cdot\mathbf{J}`, reads

   .. code-block:: c++

      m_solver->computeDivJ(k1, state, 0.0, a_dt, conservativeOnly, addEbFlux, addDomainFlux);
      DataOps::copy(yp, state);
      DataOps::incr(yp, k1, -a_dt);

      m_solver->computeDivJ(k2, yp, 0.0, a_dt, conservativeOnly, addEbFlux, addDomainFlux);
      DataOps::incr(state, k1, -0.5 * a_dt);
      DataOps::incr(state, k2, -0.5 * a_dt);

   The temporaries ``k1``, ``k2`` and ``yp`` come from the scratch pool of :ref:`Chap:AmrMesh`.

``synchronizeSolverTimes``
   Gives the time stepper and its solvers the current step, time and time step, which e.g. a time-dependent voltage needs.
   The default does this for each solver.

``printStepReport``
   Writes extra information to the ``pout.*`` files after each step, e.g. how the time step was limited.
   It must not change the simulation state.

``needToRegrid``
   Returns true to make the :ref:`Chap:Driver` regrid before the next step, outside the regular ``driver.regrid_interval``.

``keepGoing``
   A time stepper ends the run cleanly by setting ``m_keepGoing = false``, e.g. when a threshold is exceeded.
   The :ref:`Chap:Driver` then finishes the step, writes the final plot and checkpoint files, and stops.

``parseRuntimeOptions``
   Is called after every step, once the case file has been re-read, for options that may change while running.

Output
======

``variables``
   Returns the variables that the time stepper publishes, its solvers' variables included, in plot order, as a :doxy:`VariableTable <classVariableTable>`.
   Each variable has a name, a unit, a centering, the names of its plot components, whether it is plotted, and a function that writes it to one level of a plot file.
   The :ref:`Chap:Driver` uses the table to allocate, name and fill the plot data.
   These are also the ``stepper.*`` names that expressions in the case can use (see :ref:`Chap:CaseVariables`).
   The default publishes the variables of each solver, prefixed by its instance name.

``prePlot`` and ``postPlot``
   Are called immediately before and after the plot data is written, and also around the evaluation of expressions on the published variables.

``writeCheckpointData`` and ``readCheckpointData``
   Declare, level by level, the data that a checkpoint holds, in a :doxy:`CheckpointData <classCheckpointData>` object (``writeVariable``/``readVariable`` for mesh data, ``writeParticles``/``readParticles`` for particles).
   The :ref:`Chap:Driver` then writes or reads all the declared data (see :ref:`Chap:RestartingSimulations`).
   Only what a restart needs should be checkpointed; the field solver, for example, checkpoints the potential but not the field.
   The defaults declare the data of each solver.

``writeCheckpointHeader`` and ``readCheckpointHeader``
   Store scalars that are not mesh data in the checkpoint header.

Regridding
==========

When the grids change (see :ref:`Chap:DriverRegridding`), the old grids are destroyed before the new data exists, so the state is cached first:

``preRegrid``
   Caches the state that must be interpolated to the new grids.
   The default calls ``preRegrid`` on each solver.

``regrid``
   Transfers the cached state to the new grids.
   The default calls ``regrid`` on each solver.
   A time stepper overrides it when it holds mesh data of its own, or when derived data must be recomputed in a particular order, e.g. :ref:`Chap:ItoKMC` redeposits particles and solves for the field.

``postRegrid``
   Runs after every solver has been regridded, and does nothing by default.
   The advection-diffusion stepper sets the source term, the boundary flux, the diffusion coefficient and the velocity of its solver here, on the new grids.

Load balancing
==============

By default, :ref:`Chap:AmrMesh` assigns boxes to ranks by their number of cells, in the order set by ``mesh.box_sorting``, and every realm gets the same assignment.
A time stepper can load balance a realm differently, e.g. by the number of particles in each box:

``loadBalanceThisRealm``
   Returns true for the realms that the time stepper load balances.
   The default returns false.

``loadBalanceBoxes``
   Computes the rank of every box on every level of such a realm.
   The default takes the load of a box to be its number of cells, and assigns the boxes with :doxy:`LoadBalancing <classLoadBalancing>`, carrying the per-rank loads (a :doxy:`Loads <classLoads>` object) from coarser to finer levels.
   An implementation with other loads typically computes a load per box and calls ``LoadBalancing::makeBalance`` in the same way.

``getCheckpointLoads``
   Returns the loads of the boxes, which are checkpointed so that a restart starts from a balanced assignment, and written to the load files.
   A time stepper that overrides ``loadBalanceBoxes`` should return the same loads here.
