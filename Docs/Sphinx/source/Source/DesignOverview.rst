.. _Chap:DesignOverview:

Design overview
===============

``chombo-discharge`` is a library with one shared binary in front of it.
The library keeps the mesh, the geometry, the solvers and the coupling of the solvers apart, so that a solver does not know which model uses it, and a model does not know how the mesh is distributed.
This page is the map: how the source is layered, which object owns which, and how the pieces find each other when a case is run.
How a run proceeds in time is described in :ref:`Chap:RunTime`.

Layers
------

.. graphviz::
   :caption: The layers of the code. An arrow points to what a layer uses.
   :align: center

   digraph layers {
     graph [rankdir=TB, nodesep=0.25, ranksep=0.35, fontname="Helvetica", fontsize=11];
     node  [shape=box, style="rounded,filled", fillcolor="#f2f2f2", color="#888888", fontname="Helvetica", fontsize=10];
     edge  [color="#666666", arrowsize=0.7];

     bin      [label="Binaries\nExec/Discharge/main.cpp, custom main.cpp", fillcolor="#dbe8f6"];
     physics  [label="Physics modules (Physics/)\ntime steppers, plasma models, cell taggers, registerClasses()", fillcolor="#dbe8f6"];
     run      [label="Run control (Source/Driver, Source/CellTagger)\nDriver, TimeStepper, CellTagger, BuildContext,\nVariableTable, DerivedVariables, RunLog, CheckpointData"];
     solvers  [label="Solvers\nFieldSolver, CdrSolver, ItoSolver, RtSolver,\nSurfaceODESolver, MeshODESolver, TracerParticleSolver, KMCSolver"];
     numerics [label="Discretizations\nSource/Elliptic, Source/Multifluid, Source/Particle"];
     amr      [label="AMR core and geometry\nAmrMesh, Realm, EBAMRData (Source/AmrMesh)\nComputationalGeometry (Source/Geometry)"];
     casel    [label="Case and expressions (Source/Case, Source/Expressions)\nCase, Options, Registry, FunctionSetting, Expression", fillcolor="#fbeedd"];
     deps     [label="Chombo 3 (EB + AMR)     EBGeometry (.ebg)     nlohmann::json", fillcolor="#e6e6e6"];

     bin -> physics;
     physics -> run;
     physics -> solvers;
     run -> solvers;
     solvers -> numerics;
     run -> amr;
     solvers -> amr;
     numerics -> amr;
     amr -> deps;
     casel -> deps;
     run -> casel [style=dashed];
     solvers -> casel [style=dashed];
     amr -> casel [style=dashed];
   }

The dashed arrows mark that every layer reads its settings from the case through the same classes.

* **Chombo and EBGeometry.** `Chombo 3 <https://github.com/applied-numerical-algorithms-group-lbnl/Chombo_3.2>`_ supplies the embedded-boundary AMR data, the box layouts, the copiers and the multigrid framework (see :ref:`Chap:Basics`).
  `EBGeometry <https://ebgeometry.github.io/EBGeometry>`_ supplies the implicit functions that the ``.ebg`` geometry files describe.
* **Case and expressions.** :doxy:`Case <classCase>` holds the JSON case of the run with the command-line overrides applied.
  Every class that reads settings declares them in an :doxy:`Options <classOptions>` table, and every class that a case can choose by name sits in a :doxy:`Registry <classRegistry>`.
  :doxy:`Expression <classExpression>` and :doxy:`FunctionSetting <classFunctionSetting>` compile the formulas of a case.
  See :ref:`Chap:LibraryOptions`, :ref:`Chap:LibraryRegistries` and :ref:`Chap:LibraryExpressions`.
* **AMR core and geometry.** :doxy:`AmrMesh <classAmrMesh>` builds and holds the grids, and gives solvers the data holders and operators on them; :doxy:`ComputationalGeometry <classComputationalGeometry>` turns the geometry into implicit functions and cut cells.
  See :ref:`Chap:AmrMesh`, :ref:`Chap:Realm`, :ref:`Chap:ComputationalGeometry` and :ref:`Chap:MeshData`.
* **Discretizations.** The Helmholtz operators and multigrid solvers (:ref:`Chap:LinearSolvers`), the two-phase data of electrodes and dielectrics, and the particle containers and particle-mesh operations (:ref:`Chap:Particles`).
* **Solvers.** A solver solves one kind of equation on the mesh and knows nothing of the others; see the solver pages, such as :ref:`Chap:Electrostatics` and :ref:`Chap:CDR`.
* **Run control.** :doxy:`Driver <classDriver>` runs a simulation through the abstract :doxy:`TimeStepper <classTimeStepper>` and :doxy:`CellTagger <classCellTagger>`, and writes the output.
* **Physics modules.** A module couples solvers into a model: it implements a ``TimeStepper``, often a plasma model and a ``CellTagger``, and adds them to the registries in ``Physics::<Module>::registerClasses()`` (see :ref:`Chap:Models`).
* **Binaries.** The shared binary (:file:`Exec/Discharge/main.cpp`) calls ``registerClasses()`` of every module, then ``initialize``, ``runCase`` and ``finalize``.
  A custom binary does the same with classes of its own (see :ref:`Chap:CustomBinary`).

Building the objects of a run
-----------------------------

A run is built from the case alone.
``runCase()`` (:doxy:`CD_RunCase.H <CD__RunCase_8H>`) constructs the geometry and the mesh, asks the registries for the time stepper and the cell tagger by the ``type`` of their blocks, and hands everything to the ``Driver``:

.. graphviz::
   :caption: What builds what. Every class reads its own block of the case, checked against its options table.
   :align: center

   digraph build {
     graph [rankdir=TB, nodesep=0.3, ranksep=0.4, fontname="Helvetica", fontsize=11];
     node  [shape=box, style="rounded,filled", fillcolor="#f2f2f2", color="#888888", fontname="Helvetica", fontsize=10];
     edge  [color="#666666", arrowsize=0.7, fontname="Helvetica", fontsize=9];

     casejson [label="case.json\n+ path=value overrides", shape=note, fillcolor="#fbeedd"];
     casec    [label="Case\n(Case::active())", fillcolor="#fbeedd"];
     runcase  [label="runCase()"];
     geo      [label="ComputationalGeometry\nblock: geometry"];
     amr      [label="AmrMesh\nblock: mesh"];
     ctx      [label="BuildContext"];
     treg     [label="TimeStepper::registry()", shape=cylinder];
     creg     [label="CellTagger::registry()", shape=cylinder];
     preg     [label="plasma model registries", shape=cylinder];
     sreg     [label="solver registries\nfield, cdr, ito, rte", shape=cylinder];
     stepper  [label="TimeStepper\nblock: stepper", fillcolor="#dbe8f6"];
     physics  [label="plasma model\nblock: stepper.physics", fillcolor="#dbe8f6"];
     solvers  [label="solvers\nblocks: stepper.field, ...", fillcolor="#dbe8f6"];
     tagger   [label="CellTagger\nblock: stepper.tagger", fillcolor="#dbe8f6"];
     driver   [label="Driver\nblocks: driver, derived,\ndiagnostics"];

     casejson -> casec [label="initialize()"];
     casec -> runcase;
     runcase -> geo;
     runcase -> amr;
     runcase -> ctx [label="case, amr, geometry"];
     ctx -> treg [label="stepper.type"];
     treg -> stepper [label="factory"];
     stepper -> preg [style=dashed, label="stepper.physics.type"];
     stepper -> sreg [style=dashed, label="stepper.field.type, ..."];
     preg -> physics;
     sreg -> solvers;
     ctx -> creg [label="stepper.tagger.type"];
     creg -> tagger [label="factory\n(gets the stepper)"];
     runcase -> driver [label="geometry, stepper,\namr, tagger"];
   }

* :doxy:`Case <classCase>` is read once by ``initialize()`` and made the active case, from which every class reads its block with ``Case::block(path, options, type)``.
  The block is checked against the class's options table and its ``type`` against the class; the case records which blocks were read, so that a block no class reads stops the run.
* :doxy:`BuildContext <classBuildContext>` is what the factories of the time steppers, plasma models and cell taggers receive: the case, the ``AmrMesh``, the geometry, the functions and parameters of expressions, and, for cell taggers, the time stepper (:ref:`Chap:BuildContext`).
* The factory of a time stepper builds the rest of its model (the dashed arrows): the plasma model from ``CdrPlasmaPhysics::registry()`` or ``ItoKMCPhysics::registry()``, and the solvers from ``FieldSolver::registry()``, ``CdrSolver::registry()``, ``ItoSolver::registry()`` and ``RtSolver::registry()`` by the ``type`` of their blocks.
  Solvers with a single implementation (``SurfaceODESolver``, ``MeshODESolver``, ``TracerParticleSolver``) are constructed by the time stepper directly.
* The cell tagger is built after the time stepper, because taggers such as the :doxy:`ExpressionTagger <classExpressionTagger>` read the stepper's variables.
  A case without a ``stepper.tagger`` block has no cell tagger.

Who owns what
-------------

.. graphviz::
   :caption: Ownership (solid) and registration with the mesh (dashed) once the run is built.
   :align: center

   digraph owns {
     graph [rankdir=TB, nodesep=0.35, ranksep=0.45, fontname="Helvetica", fontsize=11];
     node  [shape=box, style="rounded,filled", fillcolor="#f2f2f2", color="#888888", fontname="Helvetica", fontsize=10];
     edge  [color="#666666", arrowsize=0.7, fontname="Helvetica", fontsize=9];

     driver  [label="Driver"];
     geo     [label="ComputationalGeometry\nelectrodes, dielectrics, cut cells"];
     amr     [label="AmrMesh\ngrids, domains, refinement ratios"];
     realm   [label="Realm (one per name)\nPhaseRealm per phase: EB layouts, operators"];
     stepper [label="TimeStepper", fillcolor="#dbe8f6"];
     physics [label="plasma model", fillcolor="#dbe8f6"];
     solvers [label="solvers", fillcolor="#dbe8f6"];
     tagger  [label="CellTagger", fillcolor="#dbe8f6"];
     derived [label="DerivedVariables\nderived + diagnostics"];
     runlog  [label="RunLog\nrun.log"];

     driver -> geo;
     driver -> amr;
     driver -> stepper;
     driver -> tagger;
     driver -> derived;
     driver -> runlog;
     amr -> realm;
     stepper -> physics;
     stepper -> solvers;
     tagger -> stepper [style=dotted, label="reads"];
     geo -> amr [style=dashed, label="implicit functions,\ncut-cell geometry"];
     stepper -> amr [style=dashed, label="registerRealms()"];
     solvers -> amr [style=dashed, label="registerOperator()"];
     driver -> amr [style=dashed, label="primal realm,\nregrids"];
   }

:doxy:`Driver <classDriver>` (:ref:`Chap:Driver`)
   Owns the geometry, the ``AmrMesh``, the time stepper and the cell tagger, and runs the simulation: it generates the geometry, sets up the grids and the solvers, steps in time, regrids, and writes plot, checkpoint and diagnostics files and the run log.
   It reads the ``driver``, ``derived`` and ``diagnostics`` blocks.
   It never touches solver data itself; everything model-specific goes through the ``TimeStepper`` interface.

:doxy:`ComputationalGeometry <classComputationalGeometry>` (:ref:`Chap:ComputationalGeometry`)
   Reads the ``geometry`` block and its ``.ebg`` file, and holds the electrodes and dielectrics as implicit functions.
   On the ``Driver``'s request it generates the cut-cell description of the gas and solid phases, which the ``AmrMesh`` uses for every grid.

:doxy:`AmrMesh <classAmrMesh>` (:ref:`Chap:AmrMesh`)
   Reads the ``mesh`` block, generates the grids from refinement tags, and is the one place where solvers get data holders (``allocate``), ghost-cell fills, coarsening, interpolation, redistribution and temporaries.
   Grids live in :doxy:`Realm <classRealm>` objects (:ref:`Chap:Realm`): a realm is one set of grids with its own load balance, with a :doxy:`PhaseRealm <classPhaseRealm>` per phase holding the cut-cell layouts and the operators.
   All realms have the same boxes and differ in which rank owns each box, so that fluid and particle work can be balanced separately.

:doxy:`TimeStepper <classTimeStepper>` (:ref:`Chap:TimeStepper`)
   The model: it owns its solvers (and plasma model), couples them, and implements what the ``Driver`` calls: ``registerRealms``, ``setupSolvers``, ``registerOperators``, ``initialData``, ``computeDt``, ``advance``, the regrid and load-balancing hooks, and the checkpoint data.
   ``solvers()`` lists the solvers with the names their variables are published under; the defaults of ``allocate``, ``registerOperators``, ``variables`` and the checkpoint functions loop over it.

Solvers (:doxy:`Solver <classSolver>`)
   :doxy:`FieldSolver <classFieldSolver>`, :doxy:`CdrSolver <classCdrSolver>`, :doxy:`ItoSolver <classItoSolver>`, :doxy:`RtSolver <classRtSolver>`, :doxy:`SurfaceODESolver <classSurfaceODESolver>`, :doxy:`MeshODESolver <classMeshODESolver>` and :doxy:`TracerParticleSolver <classTracerParticleSolver>` derive from ``Solver``.
   Each reads its own block (``stepper.field``, ``stepper.cdr``, ...), lives on one realm and phase, registers the mesh operators it needs with ``AmrMesh::registerOperator``, and publishes its variables.
   Solvers never call each other; the time stepper moves data between them.
   :doxy:`KMCSolver <classKMCSolver>` is not a mesh solver: the ``ItoKMC`` plasma model uses it in each cell for the reactions.

:doxy:`CellTagger <classCellTagger>` (:ref:`Chap:CellTagger`)
   Marks the cells to refine and coarsen when the ``Driver`` regrids.
   The ``Driver`` adds the geometric refinement of electrodes, dielectrics and curved surfaces itself.

Registration with the mesh is what keeps solvers independent of the AMR machinery: the ``AmrMesh`` builds only what was asked for (an elliptic solver asks for multigrid levels and coarse-fine interpolation, a particle solver for particle-mesh operators and deposition), and rebuilds it on every realm and level at each regrid.

Variables and their consumers
-----------------------------

.. graphviz::
   :caption: Published variables, from their owners to the plot files, derived variables, diagnostics and the expression tagger.
   :align: center

   digraph variables {
     graph [rankdir=LR, nodesep=0.3, ranksep=0.5, fontname="Helvetica", fontsize=11];
     node  [shape=box, style="rounded,filled", fillcolor="#f2f2f2", color="#888888", fontname="Helvetica", fontsize=10];
     edge  [color="#666666", arrowsize=0.7, fontname="Helvetica", fontsize=9];

     solvers [label="Solver::variables()\nphi, E, ...", fillcolor="#dbe8f6"];
     stepper [label="TimeStepper::variables()\nfield.*, cdr.<species>.*, ...", fillcolor="#dbe8f6"];
     tagger  [label="CellTagger::variables()"];
     driver  [label="Driver::variables()\ntags, levelset, ..."];
     table   [label="published variables\nstepper.*, tagger.*, driver.*", shape=box3d, fillcolor="#fbeedd"];
     derived [label="DerivedVariables\nderived block"];
     diag    [label="diagnostics\nvalues, integrals"];
     plot    [label="plot files", shape=note];
     diagf   [label="diagnostics file", shape=note];
     etag    [label="ExpressionTagger\nconditions"];

     solvers -> stepper [label="append under\ninstance name"];
     stepper -> table [label="stepper"];
     tagger -> table [label="tagger"];
     driver -> table [label="driver"];
     table -> plot;
     table -> derived;
     derived -> plot;
     table -> diag;
     diag -> diagf;
     stepper -> etag [label="stepper.*"];
   }

Every object that writes plot data declares its variables in a :doxy:`VariableTable <classVariableTable>` (:ref:`Chap:LibraryVariables`).
A time stepper appends the tables of its solvers, and the ``Driver`` appends the stepper's, the tagger's and its own, giving the dotted names that cases use, such as ``stepper.field.E``.
The same table drives the plot files, the expressions of the ``derived`` block and of the diagnostics (:doxy:`DerivedVariables <classDerivedVariables>`), and the conditions of the ``ExpressionTagger``, which see the stepper's variables.
The names in expressions are checked against the table once the run is set up, before the first time step (see :ref:`Chap:CaseVariables`).
