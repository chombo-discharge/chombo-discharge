.. _Chap:TimeStepper:

TimeStepper
***********

``TimeStepper`` is essentially the problem solving class ``chombo-discharge``.
The class is abstract and is subclassed by the programmer in order to solve new problems (or change time discretizations).
Typically, ``TimeStepper`` owns all numerical solvers, has responsibility for setting up solvers, regridding its internal state, and advancing the equations of motion.
Because ``TimeStepper`` and not :ref:`Chap:Driver` owns the solvers as class members, it will also partially coordinate I/O by providing data that :ref:`Chap:Driver` will add to HDF5 files. 

.. tip::

   The full interface is documented on the :doxy:`TimeStepper <classTimeStepper>` page of the C++ API, declared in :doxy:`CD_TimeStepper.H <CD__TimeStepper_8H>`.

Basic functions
===============

There are numerous functions that must be implemented and coordinated in order to provide a full-fledged ``TimeStepper`` for various problems.
The pure virtual functions, which every ``TimeStepper`` implements, are

.. code-block:: c++

   void setupSolvers() override;
   void registerRealms() override;
   void initialData() override;
   void postInitialize() override;
   void postCheckpointSetup() override;
   Real computeDt() override;
   Real advance(Real a_dt) override;
   void printStepReport() override;
   void regrid(int a_lmin, int a_oldFinestLevel, int a_newFinestLevel) override;
   void postRegrid() override;

The remaining virtual functions (``solvers``, ``allocate``, ``registerOperators``, the checkpoint and plot routines, ``synchronizeSolverTimes``, ``preRegrid``, and the load-balancing routines) have defaults, which are described below.
The :ref:`Chap:AdvectionDiffusionModel` is a complete, small implementation, see :doxy:`AdvectionDiffusionStepper <classPhysics_1_1AdvectionDiffusion_1_1AdvectionDiffusionStepper>`, and is used as the running example on this page.

Setup routines
==============

Here, we consider the various setup routines in ``TimeStepper``.
The routines are used by :ref:`Chap:Driver` in the simulation setup step, both for fresh simulation setups as well as restarts.

.. _Chap:RegisterRealms:
   
registerRealms
--------------

``chombo-discharge`` permits things to happen on different sets of grids where the grids themselves cover the same physical region, but where MPI ownership of grids might change between grid sets (see :ref:`Chap:Realm` for details).
To register a :ref:`Chap:Realm`, users will have ``TimeStepper`` register realms in the ``registerRealms()`` routine, as follows:

.. code-block:: c++

   void myTimeStepper::registerRealms(){
      m_amr->registerRealm(Realm::Primal);
      m_amr->registerRealm("particleRealm");
      m_amr->registerRealm("otherParticleRealm");
   }

The above code will ensure that ``chombo-discharge`` generates three :ref:`Chap:Realm`, which can be individually load balanced. 
Since at least one realm is required, :ref:`Chap:Driver` will *always* register the realm ``"Primal"``.
Fundamentally, there is no limitation to the number of realms that can be allocated.

setupSolvers
------------

``setupSolvers`` is used for instantiating the solvers.
This routine is called *prior* to creating grids, so it is not possible to allocate mesh data for the solvers inside this routine.
The rationale for this design is that :ref:`Chap:AmrMesh` must know relatively early which part of the AMR infrastructure that will be instantiated, so the solvers are created before allocating the grids.
It is still quite possible to parse lots of data into the solvers, e.g., setting input variables.

In the :ref:`Chap:AdvectionDiffusionModel`, for example, ``setupSolvers`` creates the species (initial data, and whether it advects and diffuses), hands it to the advection-diffusion solver, and gives the solver its options, phase, realm, :ref:`Chap:AmrMesh` and :ref:`Chap:ComputationalGeometry`.
A typical solver setup looks like

.. _List:AdvectionDiffusionStepperSetupSolvers:
.. code-block:: c++

   m_solver->setSpecies(m_species);
   m_solver->parseOptions();
   m_solver->setPhase(m_phase);
   m_solver->setAmr(m_amr);
   m_solver->setComputationalGeometry(m_computationalGeometry);
   m_solver->setRealm(m_realm);

solvers
-------

``solvers`` lists the solvers of the ``TimeStepper``, each with the instance name that its variables are published under.
The defaults of ``allocate``, ``registerOperators``, ``writeCheckpointData``, ``readCheckpointData``, ``variables``, ``synchronizeSolverTimes`` and ``preRegrid`` act on these solvers, in the order of the list, so a ``TimeStepper`` whose versions of these routines only forward to its solvers does not implement them.
The list is only complete after ``setupSolvers``.
The :ref:`Chap:AdvectionDiffusionModel` has a single solver, published as ``cdr``:

.. _List:AdvectionDiffusionStepperSolvers:
.. code-block:: c++

   std::vector<std::pair<std::string, Solver*>>
   AdvectionDiffusionStepper::solvers() const
   {
     return {{"cdr", &(*m_solver)}};
   }

.. _Chap:RegisterOperators:

registerOperators
-----------------

Internally, an instantiation of :ref:`Chap:Realm` will provide access to the grids and cut-cell information on that :ref:`Chap:Realm`, as well as any operators that the user has seen fit to *register*.
Various operators are available for, e.g., computing gradients, conservative coarsening, ghost cell interpolation, filling a patch with interpolation data, redistribution, particle-mesh operations, and so on.
Since operators always incur overhead and not all applications require *all* operators, they must be *registered*. 
If a solver needs an operator for, say, piecewise linear ghost cell interpolation, the solver needs to *register* that operator through the ``AmrMesh`` public interface:

.. code-block:: c++

   m_amr->registerOperator(s_eb_pwl_interp, m_realm, m_phase);

Once an operator has been registered, ``Realm`` will automatically instantiate those operators during initialization or regrid operations.
Run-time error messages are issued if an AMR operator is used, but has not been registered.

More commonly, ``chombo-discharge`` solvers will contain a routine that registers the operators that the solver needs.
A valid ``TimeStepper`` implementation *must* register all required operators in the function ``registerOperators()``, but this is usually done by letting the solvers register what they need.
Failure to do so will issue a run-time error.
Solvers will typically allocate a subset of these operators, but for multiphysics code that use both fluid and particles, most of these will be in use.
.. _List:AdvectionDiffusionStepperRegister:

The default, which the :ref:`Chap:AdvectionDiffusionModel` uses, calls ``registerOperators`` on each solver in the ``solvers`` list, so that each solver registers what it needs.

allocate
--------

``allocate`` is used for allocating particle and mesh data that is required during simulations. 
This step is done *after* the grids have been initialized by :ref:`Chap:AmrMesh` *and* during regrids.
.. _List:AdvectionDiffusionStepperAllocate:

The default, which the :ref:`Chap:AdvectionDiffusionModel` uses, only calls ``allocate`` on each solver in the ``solvers`` list (solvers generally know how to allocate their own internal data).
For more complex problems this routine will probably allocate additional data that only lives within ``TimeStepper`` (and not the solvers). 

initialData
-----------

``initialData`` is called by :ref:`Chap:Driver` setup routines after the ``allocate`` step, and has responsibility of setting up the problem with initial data.
This can occasionally be simple, or for coupled problems it might be highly complex.
For discharge problems, this can involve filling the solvers with initial densities, and solving the Poisson equation for obtaining the electric field.
.. _List:AdvectionDiffusionStepperInitialData:

A simpler example is again given by :ref:`Chap:AdvectionDiffusionModel`, which defers the initialization of the density to the advection-diffusion solver, which fills it from the species' initial data.
Here, one could equally well have fetched the density directly from the solver and set it to something else by simply iterating through the grid cells (or setting it through other means).
In addition, the source term and the boundary flux on the embedded boundary are set to zero, and the solver is given its diffusion coefficient and velocity.

postInitialize
--------------

``postInitialize`` is a special routine that is called *after* :ref:`Chap:Driver` has filled the solvers with initial data *and* :ref:`Chap:Driver` is done with all the initial regrids.
While most data initialization steps can, however, be done in ``initialData``, the function is put there as an open door to the programmer for performing certain post-initialization functions that do not need to be performed in ``initialData`` (which is called once per initial regrid).
For example, the :ref:`Chap:DischargeInceptionModel` uses this function to compute several relevant quantities after the electric has been obtained in ``initialData``.

postCheckpointSetup
-------------------

During simulation restarts, :ref:`Chap:Driver` will open an HDF5 file and have ``TimeStepper`` fill solvers and its own internal data with data from that file.
``postCheckpointSetup`` is a routine which is called immediately after the solvers have performed this step.
Several gas discharge models use this function to compute the electric field from the potential that was saved in the HDF5 file.


I/O routines
============

``TimeStepper`` contains I/O routines that primarily serve two purposes:

#. To provide data for HDF5 plot files, used for post-processing analysis.
#. To read and write data from HDF5 checkpoint files, which are used to restart simulations from a specified time step.

In general, plot and checkpoint data do not contain the same data, and ``TimeStepper`` therefore requires that plot and checkpoint files are filled separately.
We discuss these below:

variables
---------

``variables`` returns the variables that ``TimeStepper`` publishes, its solvers' variables included, in the order they are plotted.
The function signature is

.. code-block:: c++

   virtual VariableTable
   variables() const;

Each variable has a name, a unit, the kind of data it is stored as, where in the cell it is stored, the names of its components in plot files, whether it is plotted, and a function that writes it to one level of a plot file.
The :ref:`Chap:Driver` uses the table to allocate the plot data, to name its components, and to fill it level by level, so a variable's plot function must write as many components as it has plot names.
Solvers publish their own tables, which a ``TimeStepper`` adds to its table with ``VariableTable::append``, prefixing the names of the solver's variables.
The default, which the :ref:`Chap:AdvectionDiffusionModel` uses, publishes the variables of each solver under its instance name:

.. _List:AdvectionDiffusionStepperVariables:
.. code-block:: c++

   VariableTable table;

   for (const auto& solver : this->solvers()) {
     table.append(solver.second->variables(), solver.first);
   }

   return table;

See :doxy:`VariableTable <classVariableTable>` for the entries of the table.

.. tip::

   When writing some vector data :math:`F` to the HDF5-file, one can name the components ``x-F``, ``y-F``, and ``z-F``, and VisIt visualization will automatically recognize :math:`F` as a vector field.

writeCheckpointData
-------------------

``writeCheckpointData`` must declare the data that is necessary for checkpointing the simulation state.
This data is used when restarting simulations from a checkpoint file. 
Note that checkpoint data is written on a level-by-level basis.
The data is declared in a ``CheckpointData`` object, under a name per variable, with ``writeVariable`` for mesh data and ``writeParticles`` for particles.
``Driver`` then writes all declared data (see :ref:`Chap:RestartingSimulations`).
The function signature is

.. code-block:: c++

   virtual void
   writeCheckpointData(CheckpointData& a_checkpoint, int a_lvl) const;

See :doxy:`CheckpointData <classCheckpointData>` for how data is declared.
Usually, the solvers know themselves what data to put in the checkpoint files and these routines are then pretty simple.

.. _List:AdvectionDiffusionStepperWriteChkData:

The default, which the :ref:`Chap:AdvectionDiffusionModel` uses, calls ``writeCheckpointLevel`` on each solver in the ``solvers`` list.

When implementing the function, it is important to add any data that is required when restarting the simulation.
It is also beneficial to *not* add data that is not required since this will just lead to larger files.
An example of this is the :ref:`Chap:FieldSolver` class, which only checkpoints the potential and not the electric field, as the latter is simply obtained by taking the gradient.

.. tip::
   
   Computational particles can also be added to the checkpoint files.


readCheckpointData
------------------

``readCheckpointData`` is the function that declares the data that is read from an HDF5 checkpoint file into ``TimeStepper``.
The data is declared with ``readVariable`` and ``readParticles``, under the names that ``writeCheckpointData`` used, and ``Driver`` then reads it.
The data is read on a level-by-level basis, with a function signature

.. code-block:: c++

   virtual void
   readCheckpointData(CheckpointData& a_checkpoint, int a_lvl);

Solvers will normally already know what data to read into their data members.

.. _List:AdvectionDiffusionStepperReadChkData:

The default, which the :ref:`Chap:AdvectionDiffusionModel` uses, calls ``readCheckpointLevel`` on each solver in the ``solvers`` list.

Advance routines
================

computeDt
---------

``computeDt`` is a routine that will compute a trial time step when calling the ``advance`` method.
We have chosen to call this a trial time step because

#. :ref:`Chap:Driver` might choose to use a smaller time step in order to write plot files at specific times.
#. When calling the actual advance method (see below), it is possible to return a different time step than the one computed through ``computeDt``.

The calculation of a time step can be quite involved, depending on the application being implemented.
Moreover, many ``TimeStepper`` implementations will provide hooks for swapping algorithms, and in this case the time step might be limited differently.
.. _List:AdvectionDiffusionStepperComputeDt:

The :ref:`Chap:AdvectionDiffusionModel` is an example.
It supports both fully explicit advection-diffusion advances (Heun's method) and advances with explicit advection and implicit diffusion (IMEX).
Depending on how the user chooses to run the code, the time step is therefore computed differently: from the advection-diffusion limit for the explicit method and from the advective limit alone when diffusion is implicit.
The step is finally clamped between user-specified minimum and maximum time steps.

advance
-------

The ``advance`` method has responsibility for advancing physics module one time step, and is called by ``Driver``.
The function signature is

.. code-block:: c++

   virtual Real
   advance(Real a_dt) = 0;

As mentioned in the documentation for this method, the function takes a trial time step ``a_dt`` which is the physical time step.
This time step is the one computed by ``computeDt``.
It is, however, quite possible to advance the equations of motion over a time that does not equal ``a_dt``, which is generally the case for adaptive time stepping methods.

The implementation of the ``advance`` method is usually the most time-consuming part of implementing a new ``TimeStepper``, and the implementation of this routine can become substantially complicated.
For simpler problems this routine is relatively straightforward to implement, however, also in a way that involves AMR and cut-cells.

.. _List:AdvectionDiffusionStepperAdvance:

The :ref:`Chap:AdvectionDiffusionModel` advances the scalar with Heun's method or with the IMEX method, using temporaries fetched from the :ref:`Chap:AmrMesh` scratch pool for the intermediate states.
The core of Heun's method reads

.. code-block:: c++

   m_solver->computeDivJ(k1, state, 0.0, a_dt, conservativeOnly, addEbFlux, addDomainFlux);
   DataOps::copy(yp, state);
   DataOps::incr(yp, k1, -a_dt);

   m_solver->computeDivJ(k2, yp, 0.0, a_dt, conservativeOnly, addEbFlux, addDomainFlux);
   DataOps::incr(state, k1, -0.5 * a_dt);
   DataOps::incr(state, k2, -0.5 * a_dt);

Here, the solver computes the divergence of the flux, including the boundary conditions, on all levels and across the cut cells.
At the end of ``advance`` the solution is coarsened and its ghost cells are updated, and the trial time step (``a_dt``) is returned.
See :doxy:`AdvectionDiffusionStepper <classPhysics_1_1AdvectionDiffusion_1_1AdvectionDiffusionStepper>` for the full description.

synchronizeSolverTimes
----------------------

``synchronizeSolverTimes`` is called after the ``advance`` method and is used to update the simulation time for all solvers.
Again, this routine exists because there is often a physical time to be tracked by the solvers (e.g., enforcement of time-dependent voltage applications).
This routine simply ensures that ``TimeStepper`` and all solvers that ``TimeStepper`` owns see the same physical time, number of steps, and time step sizes.
.. _List:AdvectionDiffusionStepperSync:

The default, which the :ref:`Chap:AdvectionDiffusionModel` uses, stores the step, time and time step in ``TimeStepper`` and calls ``setTime`` on each solver in the ``solvers`` list.
A ``TimeStepper`` that overrides it should do the same for its own solvers.

printStepReport
---------------

``printStepReport`` is called after the ``advance`` method, and provides extra information printed to the ``pout.*`` files (see :ref:`Chap:Control`).
This function is called by :ref:`Chap:Driver` after performing a time step, and can be used to print extra information not covered by :ref:`Chap:Driver`, such as how the time step was limited, or other information that is useful for monitoring the behavior of ``TimeStepper``.
For example, the current gas discharge models in ``chombo-discharge`` print the maximum electric field and density at each time step.
Note that ``printStepReport`` has (or should have!) no side-effects that affect the simulation state.

keepGoing
---------

``keepGoing`` lets a ``TimeStepper`` request a graceful simulation stop without triggering an error.
When a derived class sets ``m_keepGoing = false`` (e.g. because a threshold has been exceeded),
:ref:`Chap:Driver` will finish the current time step — including writing any plot and checkpoint
files — and then exit the time loop normally.
Returning ``dt = 0.0`` from ``computeDt`` instead makes :ref:`Chap:Driver` treat the stop as a fatal error
and write a crash file instead of clean output.
The function signature is

.. code-block:: c++

   bool
   keepGoing() const;

Regrid routines
===============

The regrid routines in ``TimeStepper`` must, in combination, be able to transfer the simulation between old and new grids.
For an explanation to how regridding occurs in ``chombo-discharge``, see :ref:`Chap:DriverRegridding`.
In particular, when regrids occur the old grids are eventually destroyed so it is necessary to cache the old-grid simulation states so that we have something to interpolate from when transferring the state to the new grids. 

preRegrid
---------

``preRegrid`` should perform any necessary pre-regrid operations that are necessary in order to call the ``regrid``.
This will virtually always include caching the old-grid simulation state, both for the solvers and also for internal data in ``TimeStepper`` 
.. _List:AdvectionDiffusionStepperPreRegrid:

Solvers usually know how to do this, and in some cases this function can be deceptively simple, as illustrated by the default, which the :ref:`Chap:AdvectionDiffusionModel` uses: it calls ``preRegrid`` on each solver in the ``solvers`` list.

Other implementations of ``TimeStepper`` may have substantially more complicated ``preRegrid`` routines.

regrid
------

``regrid`` is the function that performs an actual regrid operation.
At the time when ``regrid`` is called, the old grids are already destroyed and are only available through the cached data.
.. _List:AdvectionDiffusionStepperRegrid:

Solvers are usually implemented with their own regrid routine, and if the only things that need to be regridded are the solvers, the implementation of this routine can be comparatively simple.
The :ref:`Chap:AdvectionDiffusionModel`, for example, regrids its solver and then sets the source term, boundary flux, diffusion coefficient and velocity on the new grids:

.. code-block:: c++

   m_solver->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
   m_solver->setSource(0.0);
   m_solver->setEbFlux(0.0);

For other ``TimeStepper`` implementations this routine can become much more complex.
The :ref:`Chap:ItoKMC`, for example, will regrid not only solver data but also internal mesh and particle data, recompute conductivities, deposit particles, handle superparticles, and prepare the simulation state for the next time step.

postRegrid
----------

The ``postRegrid`` is called after ``regrid`` has completed and can be used to perform any post-regrid specific procedures.
This function is not a pure function, and an implementation of this function is therefore not a requirement.


Load balancing routines
=======================

The default load-balancing method in ``chombo-discharge`` is to distribute grid patches equally among ranks, respecting a space-filling Morton curve on each grid level.
However, during the regrid step, :ref:`Chap:Driver` will check if meshes should be load balanced using different heuristics.
This load balancing can be done separately for each :ref:`Chap:Realm`, and in this case the MPI ranks will have different patch ownership in different grid sets.

If a realm should be load balanced with a different method than the default load balancing scheme, then ``TimeStepper`` can take a ``DisjointBoxLayout`` which originally load balanced using the patch volume, and regenerate the patch-to-rank ownership for the grids.
This functionality is implemented through two routines:

#. ``loadBalanceThisRealm`` which checks if a specific :ref:`Chap:Realm` should be load balanced.
#. ``loadBalanceBoxes`` which load balances the boxes on the specified :ref:`Chap:Realm`.

Note that these functions are not pure functions, and it is perfectly fine to use their default implementation, in which case each MPI rank gets approximately the same number of grid patches. 

loadBalanceThisRealm
--------------------

The function signature for this function is

.. code-block:: c++

   virtual bool
   loadBalanceThisRealm(const std::string& a_realm) const;

This function must return true if the input :ref:`Chap:Realm` (``a_realm``) should be load balanced.

loadBalanceBoxes
----------------

If ``loadBalanceThisRealm`` returns true, the following function is responsible for actually regenerating the grids:

.. code-block:: c++

   virtual void
   loadBalanceBoxes(Vector<Vector<int>>&             a_procs,
                    Vector<Vector<Box>>&             a_boxes,
                    const std::string&               a_realm,
                    const Vector<DisjointBoxLayout>& a_grids,
                    int                              a_lmin,
                    int                              a_finestLevel);

This is called if ``loadBalanceThisRealm`` evaluates to true, and in this case the ``TimeStepper`` should compute a new set of rank ownership for the input grid boxes.
Observe that ``loadBalanceBoxes`` occurs for the entire AMR hierarchy, where the outer vector of ``a_procs`` and ``a_boxes`` is the grid level, and the inner vectors describe the ownership of each box.
The default implementation of this function ensures that when we load balance a level, we account for the accumulated load on coarser levels (see :ref:`the default <TimeStepperloadBalanceBoxes>`).

.. _TimeStepperloadBalanceBoxes:

The default takes the load of a patch to be its number of grid cells, and assigns the patches to ranks with :doxy:`LoadBalancing <classLoadBalancing>`, carrying the per-rank loads (a :doxy:`Loads <classLoads>` object) from coarser to finer levels.
An implementation that load balances with other loads typically computes a load per patch on each level and calls ``LoadBalancing::makeBalance`` in the same way.
If it does, ``getCheckpointLoads`` should return the same loads, since :ref:`Chap:Driver` uses those for load-balanced restarts.
