.. _Chap:LibraryRegistries:

Registries and adding classes
=============================

A case names its classes by the ``type`` of each role.
The classes that can take a role are kept in a *registry*, a list of classes with their names, options tables and constructors (:file:`Source/Case/CD_Registry.H`).
Every role has one:

.. list-table::
   :widths: 40 60
   :header-rows: 1

   * - Registry
     - Role
   * - ``TimeStepper::registry()``
     - ``stepper``
   * - ``CellTagger::registry()``
     - ``stepper.tagger``
   * - ``FieldSolver::registry()``
     - the field solver, ``stepper.field``
   * - ``CdrSolver::registry()``
     - the CDR solvers, ``stepper.cdr``
   * - ``ItoSolver::registry()``
     - the Ito solvers, ``stepper.ito``
   * - ``RtSolver::registry()``
     - the radiative transfer solvers, ``stepper.rte``
   * - ``CdrPlasmaPhysics::registry()``, ``ItoKMCPhysics::registry()``
     - the plasma model of the ``CdrPlasma`` and ``ItoKMC`` time steppers, ``stepper.physics``

Registration is explicit: classes are added by a call in the program before the case is read, never by static initializers.
Each physics module has a function ``Physics::<Module>::registerClasses()`` that adds its time steppers, taggers and physics models, and the shared binary calls all of them.
The library adds its own solvers and the ``RefinementBoxTagger`` and ``ExpressionTagger`` when their registries are first used.
The solver registries are fixed by the library (they are ``const``); the registries of time steppers, cell taggers and plasma models take classes of your own.
The factories of time steppers, cell taggers and plasma models receive a ``BuildContext`` (below); solvers are built without arguments.

Adding a class
--------------

A class is added with ``add<T>()``, which names it by ``T::options().name()`` and builds it with ``new T(args...)``, where the arguments are those of the registry:

.. code-block:: c++

   CellTagger::registry().add<MyTagger>();   // MyTagger(BuildContext&)

A class whose constructor needs something other than the registry's arguments is added with a factory:

.. code-block:: c++

   TimeStepper::registry().add(
     "MyStepper",
     &MyStepper::options(),
     [](BuildContext& a_context) -> TimeStepper* {
       RefCountedPtr<CdrSolver> solver = CdrSolver::registry().make(a_context.type("stepper.cdr"));

       return new MyStepper(solver);
     });

``make(name)`` builds the class with a name, and an unknown name stops the run with the list of names the registry holds.

.. _Chap:BuildContext:

The build context
-----------------

Factories of time steppers, cell taggers and plasma models receive a ``BuildContext`` (:file:`Source/Driver/CD_BuildContext.H`), which gives them what the case and the run provide:

* ``block(path)``, ``hasBlock(path)``, ``has(path)``, ``value(path)`` and ``type(path)`` read the case;
* ``voltage()`` is the applied voltage as a function of time, from the case's ``voltage``; the field solver reads it itself with ``caseVoltage``;
* ``scalarFunctionOfPosition(path)`` and ``vectorFunctionOfPosition(path)`` compile a function setting of the case into a function of the position;
* ``operators()`` holds the functions, constants and parameters that expressions of the case can use;
* ``amr()`` and ``geometry()`` are the ``AmrMesh`` and the geometry;
* ``stepper()`` is the time stepper, once it is built, for cell taggers.

A custom binary
---------------

A class of your own is built into a custom binary (see :ref:`Chap:CustomBinary`): its :file:`main.cpp` registers the module's classes and yours, then reads and runs the case.

.. code-block:: c++

   int
   main(int argc, char* argv[])
   {
     Physics::CdrPlasma::registerClasses();
     CellTagger::registry().add<MyTagger>();

     ChomboDischarge::initialize(argc, argv);

     runCase();

     ChomboDischarge::finalize();
   }

``runCase()`` (:file:`Source/Driver/CD_RunCase.H`) builds the geometry, the ``AmrMesh``, the time stepper and the cell tagger from the registries, and runs the ``Driver`` (see :ref:`Chap:RunTime`).
The schema of the custom binary includes the options of the classes it registers.

Options of the binary itself
----------------------------

A binary may read options of its own from the ``app`` block of the case.
It declares them in a table and sets ``dischargeApplicationOptions`` to it before ``initialize``; ``applicationBlock()`` then gives the checked block.
