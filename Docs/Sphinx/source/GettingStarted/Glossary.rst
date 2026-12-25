.. _Chap:Glossary:

Glossary
========

.. glossary::

   case
      The description of a simulation: one JSON file, the *case file*, holding every setting.
      See :ref:`Chap:CaseFile`.

   case directory
      The directory of a case: the case file, its ``.ebg`` geometry and its data files.
      A simulation runs in it and writes its output there, unless ``driver.output_directory`` says otherwise.

   block
      A JSON object of the case, named by its dotted path, such as ``stepper.field``.

   role
      A block that chooses a class with its ``type`` key, such as ``stepper``, ``stepper.field`` or ``stepper.tagger``.
      The other keys of the block are the options of that class.

   option
      A key of a block that a class reads, with a type, a default and a description.
      Every option is listed in :ref:`Chap:ReferenceCase`.

   runtime option
      An option that may be changed in the case file while the simulation runs, see :ref:`Chap:RuntimeConfig`.

   override
      A setting given on the command line as ``path=value``, which replaces the value in the case file.

   schema
      The JSON Schema of the cases a binary runs, written by ``discharge schema``.
      Editors and ebgstudio use it to check cases and to show the options as forms.

   function setting
      A setting whose value is a function, such as the voltage as a function of time: a constant, an expression or a table.
      See :ref:`Chap:CaseFunctions`.

   expression
      A formula in a string, such as ``"U0 * (1 - exp(-t / tau))"``, of variables, parameters, constants and functions.
      See :ref:`Chap:CaseExpressions`.

   parameter
      A named value in the ``parameters`` block, which expressions in the case can use.

   published variable
      A variable that the time stepper, its solvers, the cell tagger or the driver writes to the plot files, named by its owner, such as ``stepper.cdr.e.phi``.
      See :ref:`Chap:CaseVariables`.

   derived variable
      A variable defined in the ``derived`` block by an expression of the published variables.
      See :ref:`Chap:DerivedVariables`.

   time stepper
      The class that advances the simulation, chosen by ``stepper.type``. It owns the solvers and the cell tagger.

   solver
      A class that solves one kind of equation, such as the field solver or the CDR solvers.

   plasma model
      The class that holds the species, reactions and transport data of a plasma, chosen by ``stepper.physics.type``.
      See :ref:`Chap:ReferencePlasmaModels`.

   registry
      The list of classes that can take a role, by name; the ``type`` of the block picks one.
      See :ref:`Chap:LibraryRegistries`.

   cell tagger
      The class that marks the cells to refine and coarsen, chosen by ``stepper.tagger.type``.

   species
      A transported quantity with its own solver, such as electrons or an ion in a plasma model.
      The options of the solvers of all species are under ``"*"`` in their block.

   level
      One of the grids of the adaptive mesh. Level 0 is the coarsest; each finer level refines parts of the next coarser level.

   realm
      A set of grids with its own load balance. Most cases use one realm, ``primal``.
      See :ref:`Chap:Realm`.

   run segment
      One launch of a simulation in an output directory, numbered from 0.
      See :ref:`Chap:RunSegments`.

   run log
      The file :file:`run.log` in the output directory, to which every run segment appends what it did.
      See :ref:`Chap:RunSegments`.

   ``.ebg`` file
      A geometry file, written in the geometry language of `EBGeometry <https://ebgeometry.github.io/EBGeometry>`_.
