.. _Chap:LibraryOptions:

Options and cases
=================

Every class that reads settings declares them once, in an *options table*.
The table checks a block of the case, reads it, and writes the JSON schema of the block, from which the reference documentation and the forms of ebgstudio are generated.
The classes are in :file:`Source/Case`.

Declaring options
-----------------

A class declares its table in a static function, conventionally ``options()``:

.. code-block:: c++

   const Options&
   MyStepper::options()
   {
     static const Options table = Options("MyStepper", "Advances my equation")
                                    .add<int>("verbosity", "Verbosity")
                                    .defaultValue(-1)
                                    .runtime()
                                    .add<Real>("cfl", "CFL number of the time step")
                                    .minimum(0.0)
                                    .defaultValue(0.5)
                                    .runtime()
                                    .add<std::string>("integrator", "Time integrator")
                                    .choices({"euler", "heun"})
                                    .defaultValue("heun")
                                    .add<Real>("max_dt", "Largest time step")
                                    .unit("s")
                                    .defaultValue(1.E99);

     return table;
   }

The first argument of ``Options`` is the name of the class, which cases use as the ``type`` of the block, and the second its description.
The modifiers after ``add`` apply to the option added last:

* ``defaultValue(v)``: the default. An option without a default is required.
* ``minimum(v)``, ``maximum(v)``: bounds, of the value or of each component.
* ``choices({...})``: the allowed values of a string.
* ``optional()``: the option may be left out without a default; the class checks whether it is there.
* ``runtime()``: the option may be changed while running (see :ref:`Chap:RuntimeConfig`).
* ``atRegrid()``: as ``runtime()``, for an option whose change takes effect at the next regrid.
* ``advanced()``: forms show the option apart from the others.
* ``unit("s")``: the unit, for forms and documentation.

The types of options are ``bool``, ``int``, ``Real``, ``std::string``, ``std::vector`` of these, ``RealVect`` and ``IntVect``.
A ``RealVect`` or ``IntVect`` has three components in every dimension, and the third is ignored in 2D.
``add`` can also bind an option to a member (``add(&MyClass::m_cfl, "cfl", ...)``), so that the table reads the block into the members of an object.
``setDefault(key, value)`` changes the default of an option added earlier, for tables that start from a group of options shared with other tables.

Other kinds of entries describe nested content:

* ``block(key, table)``: a nested block that another table describes and another class reads;
* ``object(key, description)``: a nested block that the object it configures checks and reads, such as a solver;
* ``list(key, table, description)``: a list of blocks, each described by another table (as the conditions of the ``ExpressionTagger``);
* ``tokens(key, description)``: a list of scalars whose number and meaning the class decides (as boundary conditions such as ``["dirichlet", 1.0]``);
* ``functions(key, description)``: a function setting, or a list of them, which the object it configures checks and reads (see :ref:`Chap:CaseFunctions`).

Reading a block
---------------

``Case::active()`` is the case of the run.
A class reads its block with the path of the block, its table and its class name:

.. code-block:: c++

   const Options&   options = MyStepper::options();
   const Case::Json block   = Case::active().block("stepper", options, "MyStepper");

   m_cfl = options.value<Real>(block, "cfl");

``block`` checks the block against the table and stops the run with every problem it finds; it also checks that the ``type`` of the block is the class that reads it.
A block of a role that holds species is read from its ``"*"`` key.
``value`` gives the value of an option, or its default if the block leaves it out.
The case records which blocks were read: a block that no class reads stops the run before the first time step.

Solvers and cell taggers read their blocks through their base classes, with ``readCaseBlock`` and then ``option<T>(key)``.
Each solver base class reads the block of its role (``stepper.field``, ``stepper.cdr``, ...); ``Solver::setCasePath`` changes the path.

Options that change while running
---------------------------------

After every time step, the case file is read again if it changed (see :ref:`Chap:RunTime`), and the ``Driver`` calls ``parseRuntimeOptions()`` on itself, the ``AmrMesh``, the time stepper and the cell tagger; time steppers pass it on to their solvers.
A class reads the options it marked ``runtime()`` or ``atRegrid()`` again in that function, with ``Options::readRuntime`` for a table bound to members.
The ``Driver``, the ``AmrMesh`` and the solvers report in :file:`pout.0` a changed option that is not so marked, and keep its previous value.

The schema
----------

``Options::schema()`` writes the JSON Schema of a block: every option with its type, default, bounds, choices, description and the marks ``x-ebg-level`` (advanced) and ``x-ebg-unit``.
A binary's ``schema`` command collects the schemas of the top-level blocks and of every registered class (see :ref:`Chap:LibraryRegistries`).
:file:`Docs/Sphinx/GenerateReference.py` turns the schemas into the pages of :ref:`Chap:Reference`.
