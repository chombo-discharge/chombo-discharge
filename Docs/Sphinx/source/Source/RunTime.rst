.. _Chap:RunTime:

How a run works
===============

This page follows one run from the command line to the last time step.
The objects it names, and how they connect, are described in :ref:`Chap:DesignOverview`; the case file itself in :ref:`Chap:CaseFile`.

.. graphviz::
   :caption: A run from launch to finish. The time-step loop is shown in more detail further down.
   :align: center

   digraph run {
     graph [rankdir=TB, nodesep=0.3, ranksep=0.3, fontname="Helvetica", fontsize=11];
     node  [shape=box, style="rounded,filled", fillcolor="#f2f2f2", color="#888888", fontname="Helvetica", fontsize=10];
     edge  [color="#666666", arrowsize=0.7, fontname="Helvetica", fontsize=9];

     cmd      [label="discharge run case.json key=value ... [-np N]", shape=parallelogram, fillcolor="#fbeedd"];
     bin      [label="<binary> run case.json key=value ...\n(binary chosen by the case's dim)"];
     reg      [label="main(): registerClasses() of every module"];
     init     [label="initialize(): MPI, read case + overrides,\nrun segment, pout directory"];
     build    [label="runCase(): geometry, AmrMesh, BuildContext,\ntime stepper, cell tagger, Driver"];
     setup    [label="Driver::setup(): output directories, run log,\ngeometry, grids, solvers, initial data, initial regrids\n(or read the checkpoint file)"];
     checks   [label="unread blocks, derived variables\nand diagnostics checked"];
     isCheck  [label="check?", shape=diamond];
     valid    [label="\"the case is valid\"", shape=parallelogram];
     params   [label="parameters.<segment>.json"];
     loop     [label="time-step loop", fillcolor="#dbe8f6"];
     fin      [label="finalize(): timer report, MPI finalize"];

     cmd -> bin -> reg -> init -> build -> setup -> checks -> isCheck;
     isCheck -> valid [label="yes"];
     isCheck -> params [label="no"];
     params -> loop -> fin;
     valid -> fin;
   }

Launch
------

``discharge`` (:file:`Bin/discharge`) is a thin front end: it reads ``dim`` from the case, picks the binary of that dimension (``discharge2d.ex``, ``discharge3d.ex`` or ``dischargerz.ex`` from an installation, else the newest matching executable in :file:`$DISCHARGE_HOME/Exec/Discharge`), and runs ``<binary> run case.json`` with the overrides, under ``mpirun -np N`` if ``-np`` is given.
``discharge binary case.json`` prints the binary, so that a job script can launch it without Python; see :ref:`Chap:Control`.

The binary's ``main`` registers the classes of every physics module, then calls ``initialize``, ``runCase`` and ``finalize`` (:doxy:`CD_Initialize.H <CD__Initialize_8H>`, :doxy:`CD_RunCase.H <CD__RunCase_8H>`).
The first argument chooses what the launch does:

* ``schema`` writes the JSON Schema of every case this binary can run to standard output and exits: the top-level blocks, and the options of every class in the registries (see :ref:`Chap:CaseSchema`).
* ``run`` (or no command word) runs the case.
* ``check`` sets the run up and stops before the first time step (below).

The next argument must be a file ending in ``.json``; every argument after it is an override ``path=value``.

Reading the case
----------------

``initialize`` reads the case file on rank 0 and broadcasts it, applies the overrides in order, and checks ``version`` and ``dim`` against the binary.
The result is the active :doxy:`Case <classCase>`, from which every class reads its block.
A binary with options of its own checks its ``app`` block here.

The ``driver`` block is read once at this point to find the output directory and the number of this *run segment*: every launch in an output directory is the next segment.
With MPI, the ``pout`` files of the segment go to :file:`<output_directory>/pout/segment_<s>/` (see :ref:`Chap:pout`).

Building the objects
--------------------

``runCase`` seeds the random number generator and builds, in this order, the ``ComputationalGeometry`` (``geometry`` block and its ``.ebg`` file), the ``AmrMesh`` (``mesh``), the time stepper from ``TimeStepper::registry()`` by ``stepper.type``, the cell tagger from ``CellTagger::registry()`` by ``stepper.tagger.type`` if the case has that block, and the ``Driver`` (``driver``, ``derived``, ``diagnostics``).
The time stepper's factory builds its plasma model and solvers from their registries in turn; see :ref:`Chap:LibraryRegistries`.

Each class reads its block with ``Case::block``, which checks it against the class's :doxy:`Options <classOptions>` table and stops the run with every problem it finds: unknown keys, values of the wrong type, out of bounds or not among the choices, missing required options, and a ``type`` that is not the class reading it.
An unknown ``type`` stops the run with the list of known classes.
The checks are listed in :ref:`Chap:CaseFile`.

Setting up
----------

``Driver::setup`` creates the output directories and starts the run segment in the run log :file:`run.log`.
A restart first checks that its checkpoint file exists.
Outputs of earlier segments from steps later than the one this segment starts from are moved, kept or deleted as ``driver.superseded`` says; a fresh start supersedes all of them.
It then does one of three things:

**A fresh run.**
The geometry is generated with ``driver.geometry_generation`` and the cut cells built on every level the mesh may use; the time stepper registers its realms; the ``AmrMesh`` makes the initial grids from the geometric refinement tags; the time stepper sets up its solvers, which register their operators with the ``AmrMesh``; data is allocated and ``initialData`` fills it.
With ``driver.do_init_load_balance`` the grids are load balanced with the time stepper's loads and the initial data is set again.
``driver.initial_regrids`` regrids follow, each with the cell tagger and new initial data, so that the initial grids can resolve the initial data; then ``postInitialize``, and the plot file of step 0 if plot files are written.

**A restart** (``driver.restart = N``).
The geometry is generated again, or with polyhedral geometry read from the graph file the checkpointed run wrote; the grids, the solver data and the time and step come from :file:`<output_directory>/chk/<output_names>.check<N>.<dim>d.hdf5`; then ``postCheckpointSetup`` and ``driver.initial_regrids`` regrids without new initial data.
See :ref:`Chap:RestartingSimulations`.

**Geometry only** (``driver.geometry_only``).
The geometry and the grids it refines are built and written to :file:`geo/`, and the run ends without a time stepper being set up.

When setup is done, every class has read its block, so ``Case::checkUnread`` stops the run if the case has a block that no class read, such as the block of a solver that the model does not use.
The expressions of the ``derived`` and ``diagnostics`` blocks are checked against the published variables (:ref:`Chap:CaseVariables`).
Finally the parameter table of the segment, every option with its value or default, is written to :file:`parameters.<segment>.json` (:ref:`Chap:ParameterTable`).

The time-step loop
------------------

.. graphviz::
   :caption: One time step of Driver::run.
   :align: center

   digraph step {
     graph [rankdir=TB, nodesep=0.3, ranksep=0.28, fontname="Helvetica", fontsize=11];
     node  [shape=box, style="rounded,filled", fillcolor="#f2f2f2", color="#888888", fontname="Helvetica", fontsize=10];
     edge  [color="#666666", arrowsize=0.7, fontname="Helvetica", fontsize=9];

     regridQ [label="regrid due?\n(regrid_interval, or the\nstepper asks)", shape=diamond];
     regrid  [label="regrid: cell tags + geometric tags,\nnew grids, load balance each realm,\noperators, solvers, tagger"];
     dt      [label="dt = computeDt()\nshortened to land on output_dt\nand stop_time"];
     advance [label="advance(dt)\n(the stepper may take another dt)"];
     out     [label="plot file, checkpoint file,\ndiagnostics row when due"];
     reread  [label="case file changed? read it again;\nparseRuntimeOptions() on Driver,\nAmrMesh, stepper, tagger"];
     doneQ   [label="stop_time, max_steps,\nor stepper stops?", shape=diamond];
     end     [label="segment_end in run.log", shape=parallelogram];

     regridQ -> regrid [label="yes"];
     regridQ -> dt [label="no"];
     regrid -> dt -> advance -> out -> reread -> doneQ;
     doneQ -> regridQ [label="no"];
     doneQ -> end [label="yes"];
   }

``Driver::run`` repeats one step until the simulation time reaches ``driver.stop_time``, the step number reaches ``driver.max_steps``, or the time stepper's ``keepGoing()`` turns false:

#. **Regrid** every ``driver.regrid_interval`` steps, or when the time stepper asks for it (never in the first step, and never with ``mesh.max_sim_depth`` 0).
   The cell tagger's tags, grown by its buffer, are joined with the geometric tags; the ``AmrMesh`` makes new grids, adding at most one level per regrid; each realm is load balanced with the time stepper's loads; the operators, the solvers and the cell tagger are regridded.
   See :ref:`Chap:DriverRegridding`.
#. **Time step.** ``computeDt()`` gives the time step, which is shortened to land on the next multiple of ``driver.output_dt`` and on ``driver.stop_time``.
   A time step smaller than :math:`10^{-5}` of the first one writes a crash file and stops the run.
#. **Advance.** ``advance(dt)`` advances the solvers and returns the time step it actually took.
#. **Output.** A plot file every ``driver.plot_interval`` steps or at multiples of ``driver.output_dt``, a checkpoint file every ``driver.checkpoint_interval`` steps, each also at the last step when switched on; a row of the diagnostics file when due (:ref:`Chap:Diagnostics`).
   Plot files hold the published and derived variables (:ref:`Chap:OutputFiles`).
#. **Settings that change while running.** The case file is read again if it changed, with the command-line overrides applied again.
   A file that cannot be parsed, or with a block that is no longer valid for the class that read it, is reported and the previous settings are kept.
   The ``Driver``, the ``AmrMesh``, the time stepper (and through it its solvers) and the cell tagger then read their options marked as changeable while running; a change to any other option is reported and has no effect, and a block's ``type`` cannot change.
   The changes that took effect are recorded in the run log.
   See :ref:`Chap:RuntimeConfig`.

When the loop ends, the run log records why: ``stop_time``, ``max_steps`` or ``time_stepper``.

Checking a case
---------------

``discharge check case.json`` runs the same binary with ``check``, which adds overrides so that nothing expensive or lasting happens: the output goes to a temporary directory that is removed afterwards, the mesh is the coarsest level only, there are no initial regrids, no restart, no plot or checkpoint files, and ``driver.max_steps`` is 0.
The case is then read, every object built and set up, and every check above runs, including the unread blocks and the expressions; the binary prints ``<case>: the case is valid`` and stops before the first time step.
Problems that appear only at finer levels or while stepping are not found by a check.
