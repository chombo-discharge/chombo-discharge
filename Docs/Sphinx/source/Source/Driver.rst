.. _Chap:Driver:

Driver
======

``Driver`` runs a simulation.
It owns the time loop and decides when to regrid and when to write plot, checkpoint and diagnostics output, while the physics is left to the :ref:`Chap:TimeStepper`.
Its responsibilities are

#. setting up a fresh run or restarting one from a checkpoint file,
#. advancing the :ref:`Chap:TimeStepper` until the stop time or the maximum number of steps is reached,
#. coordinating regrids between the :ref:`Chap:CellTagger`, :ref:`Chap:AmrMesh` and the :ref:`Chap:TimeStepper`, and
#. writing the plot, checkpoint and diagnostics files.

.. tip::

   Here is the :doxy:`Driver C++ API <classDriver>`, declared in :doxy:`CD_Driver.H <CD__Driver_8H>`.

How a Driver is built
---------------------

Users do not construct a ``Driver``; the executable builds one from the case file.
The entry point, ``runCase`` in :doxy:`CD_RunCase.cpp <CD__RunCase_8cpp>`, does the following:

#. It creates a :ref:`Chap:ComputationalGeometry` and an :ref:`Chap:AmrMesh`, which read the ``geometry`` and ``mesh`` blocks of the case.
#. It wraps the case, the mesh and the geometry in a :doxy:`BuildContext <classBuildContext>`.
#. It builds the time stepper named by ``stepper.type`` from the ``TimeStepper`` registry, passing it the context.
#. If the case has a ``stepper.tagger`` block, it builds the cell tagger named by ``stepper.tagger.type`` from the ``CellTagger`` registry.
   The tagger's factory reaches the time stepper through the context.
#. It constructs the ``Driver`` from the geometry, the time stepper, the mesh and the tagger (null without a ``stepper.tagger`` block), and calls ``setupAndRun()``.

Without a tagger the grids follow only the geometric refinement.
The constructor reads the ``driver`` block and registers the realm ``"Primal"``, which therefore always exists (see :ref:`Chap:Realm`).
See :ref:`Chap:DesignOverview` for how these components fit together.

Setup
-----

``setupAndRun()`` first creates the output directories and starts a run segment (see :ref:`Chap:RunSegments`).
What happens next depends on the case.

**Fresh run**

#. The cut-cell geometry is generated with the method chosen by ``driver.geometry_generation`` (see :ref:`Chap:GeometryGeneration`).
   With the polyhedral generator, a run that writes checkpoints also writes the geometry graph to a file, so that a restart continues on exactly the same geometry.
#. The time stepper registers its realms, and the geometric tags are collected (see :ref:`Chap:RefinementPhilosophy`).
#. :ref:`Chap:AmrMesh` makes the initial grids from the geometric tags alone.
   Without any tags the grid is the coarsest level.
#. The time stepper sets up its solvers, registers its operators, allocates its data and fills it with initial data.
#. With ``driver.do_init_load_balance``, the realms that the time stepper load balances are load balanced, and the initial data is set again.
#. ``driver.initial_regrids`` regrids follow, which use the cell tagger.
   The initial data is regenerated on the new grids after each of them, never interpolated from the old grids.
#. The time stepper's ``postInitialize()`` runs, and the first plot file is written.

**Restart** (``driver.restart`` greater than zero)

#. The geometry is generated as for a fresh run.
   With the polyhedral generator it is read from the graph file that the checkpoint names, if it names one (see :ref:`Chap:RestartingSimulations`).
#. The grids and the solver data are read from the checkpoint file; a missing file stops the run.
#. The time stepper's ``postCheckpointSetup()`` computes what was not checkpointed, e.g. the electric field from the potential.
#. ``driver.initial_regrids`` regrids follow, which interpolate the restored data to the new grids.

**Geometry only** (``driver.geometry_only``) builds the geometry and the grids, writes them to a plot file and stops.
No time stepper is set up.

**Check mode** (the executable run with ``check``, see :ref:`Chap:Control`) performs the full setup, verifies that every block of the case was read and that every expression is valid, and stops before the first step.

The time loop
-------------

In outline, ``Driver::run`` does the following:

.. code-block:: none

   dt = stepper.computeDt()
   while (time < stop_time and step < max_steps and stepper.keepGoing()):
      if (step % regrid_interval == 0 or stepper.needToRegrid()):
         regrid()                                 // not before the first step
      dt = stepper.computeDt()                    // except on the first step
      shorten dt to land on the next multiple of output_dt, and on stop_time
      dt    = stepper.advance(dt)                 // may return a different step
      time += dt
      step += 1
      stepper.synchronizeSolverTimes(step, time, dt)

      write the plot file        (every plot_interval steps or every output_dt, and at the end)
      write the checkpoint file  (every checkpoint_interval steps, and at the end)
      write a diagnostics row    (every diagnostics_interval steps or diagnostics_dt)
      re-read the case file and apply the options that can change while running

``advance`` may take a step other than the one it was given, which adaptive time steppers do.
If the time step falls below :math:`10^{-5}` times the first time step of the segment, the run writes a crash file and stops with an error.

A time stepper can end the run cleanly by setting ``m_keepGoing = false`` (see :ref:`Chap:TimeStepper`).
The step in which it is set is then the last step, so the final plot and checkpoint files are written as usual.

The case file is re-read after every step.
Options marked in :ref:`Chap:ReferenceCase` as changeable while running take effect at once, and the geometric refinement options take effect at the next regrid.
Changes are recorded in the run log.

.. _Chap:DriverRegridding:

Regridding
----------

A regrid rebuilds every level from the coarsest one, and adds at most one new level at a time:

#. If the geometric refinement options changed, the geometric tags are collected again.
#. The :ref:`Chap:CellTagger` tags cells for refinement and coarsening.
   If it finds no new tags and the geometric tags did not change, the regrid is skipped.
#. The time stepper, the cell tagger and :ref:`Chap:AmrMesh` cache what they need from the old grids (``preRegrid``).
#. :ref:`Chap:AmrMesh` generates the new grids from the union of the geometric tags and the cell tags.
#. The time stepper assigns the boxes of each realm it load balances to ranks (``loadBalanceThisRealm`` and ``loadBalanceBoxes``); the other realms keep the assignment that :ref:`Chap:AmrMesh` made.
#. :ref:`Chap:AmrMesh` rebuilds the operators of every realm.
#. The time stepper transfers its state to the new grids (``regrid``), the cell tagger reallocates its storage, and the time stepper runs ``postRegrid``.

Options
-------

The options are set in the ``driver`` block of the case file, e.g.

.. code-block:: json

   "driver": {
     "max_steps": 1000,
     "stop_time": 1e-8,
     "plot_interval": 10,
     "checkpoint_interval": 100,
     "regrid_interval": 5
   }

Every option is listed with its default and description in :ref:`Chap:ReferenceCase`.
They fall into a few groups:

* **Stopping**: ``stop_time`` and ``max_steps`` (the run stops at whichever comes first), and ``start_time`` for a fresh run.
* **Plot and diagnostics output**: ``plot_interval`` or ``output_dt``, ``diagnostics_interval`` or ``diagnostics_dt``, ``max_plot_depth``, ``num_plot_ghost``, ``plt_vars`` (the ``Driver``'s own plot variables: tags, MPI rank, level set and loads), ``output_directory`` and ``output_names``.
* **Checkpoints and restarts**: ``checkpoint_interval``, ``restart`` (the step to restart from) and ``superseded`` (what happens to output of earlier runs that lies after the restart step).
* **Regrids**: ``regrid_interval``, ``initial_regrids``, ``do_init_load_balance`` and ``allow_coarsening``.
* **Geometric refinement**: ``refine_electrodes``, ``refine_dielectrics``, ``refine_angles`` and ``grow_geo_tags`` (see :ref:`Chap:RefinementPhilosophy`).
* **Geometry generation**: ``geometry_generation`` (``polyhedral``, the default, ``chombo-discharge`` or ``chombo``), ``geometry_scan_level`` and ``geometry_only``.
* **Diagnostics of the run itself**: ``verbosity``, ``profile``, ``write_memory``, ``write_loads``, ``write_regrid_files`` and ``write_restart_files``.

The ``output_directory`` holds the plot and checkpoint files, the run log and the ``pout.*`` files of every run segment (see :ref:`Chap:RunSegments`).
Particle plot files are written to :file:`particles/` in the directory in which the executable was run.
