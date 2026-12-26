.. _Chap:CaseFile:

The case file
=============

A case file is a JSON document that holds every setting of a simulation.
It refers to the geometry file and to data files by name, relative to the directory the simulation runs in.
There are no include files: one case file describes one simulation.

Structure
---------

The top level holds the format version, the dimension, and one block per part of the simulation:

.. list-table:: Top-level blocks.
   :widths: 18 82
   :header-rows: 1

   * - Block
     - Content
   * - ``version``
     - The format version of the case, ``1``. Required.
   * - ``dim``
     - The dimension the case is written for: ``"2"``, ``"3"``, or ``"RZ"`` for axisymmetric coordinates. Required.
       A binary of another dimension refuses the case.
   * - ``driver``
     - Time stepping, output, restarts and regrids, see :ref:`Chap:Driver`.
   * - ``mesh``
     - The domain and the adaptive grids, see :ref:`Chap:AmrMesh`. Its ``realm`` and ``phase_realm`` blocks set the grids and operators of the realms.
   * - ``geometry``
     - The ``.ebg`` geometry file, the values of its params, and the options of the geometry generators, see :ref:`Chap:ComputationalGeometry`.
   * - ``random``
     - The seed of the random numbers.
   * - ``voltage``
     - The applied voltage as a function of the time ``t``; a :ref:`function setting <Chap:CaseFunctions>`. The field solver reads it, and applies 1 V without it.
   * - ``parameters``
     - Named values that expressions in the case can use, see :ref:`Chap:CaseExpressions`.
   * - ``stepper``
     - The time stepper, with the blocks of its solvers, physics and cell tagger.
   * - ``derived``
     - Variables defined by expressions, written to the plot files, see :ref:`Chap:DerivedVariables`.
   * - ``diagnostics``
     - Integrals and other numbers written to :file:`diagnostics.csv`, see :ref:`Chap:Diagnostics`.
   * - ``app``
     - Options of a custom binary, which the binary declares itself (see :ref:`Chap:CustomBinary`).

Every option of every block is listed in :ref:`Chap:ReferenceCase`.

Roles and types
---------------

A block with a ``type`` key is a *role*: ``type`` names the class that fills it, and the other keys are the options of that class.
The roles are the time stepper and the blocks inside it:

.. code-block:: json

   "stepper": {
     "type": "CdrPlasmaGodunovStepper",
     "cfl": 0.5,
     "field":   { "type": "FieldSolverGMG", "gmg_exit_tol": 1e-8 },
     "cdr":     { "type": "CdrCTU", "*": { "plot_vars": ["phi", "vel"] } },
     "rte":     { "type": "EddingtonSP1", "*": { } },
     "physics": { "...": "the plasma model, see the CdrPlasma documentation" },
     "tagger":  { "type": "ExpressionTagger", "refine": [], "coarsen": [] }
   }

Which roles a time stepper has, and which classes may fill them, is listed with the time stepper in :ref:`Chap:ReferenceTimeSteppers`.
The solver classes are listed in :ref:`Chap:ReferenceSolvers` and the cell taggers in :ref:`Chap:ReferenceCellTaggers`.

The solvers of a role that holds one solver per species, such as ``cdr``, ``rte`` and ``ito``, have their options under ``"*"``, and those options apply to every species.
The species themselves are defined by the physics model, for example in the chemistry of a plasma model.

The ``physics`` blocks of ``CdrPlasma``, ``ItoKMC`` and ``DischargeInception`` hold the plasma model or the transport data. Their content is described with each model: :ref:`Chap:CdrPlasmaModel`, :ref:`Chap:ItoKMC` and :ref:`Chap:DischargeInceptionModel`.

Values
------

* Keys and values are JSON. Comments are not allowed.
* Vectors, such as ``mesh.lo_corner``, always have three components. The third component is ignored in 2D and RZ.
* Lists of mixed values, such as boundary conditions (``["dirichlet", 1.0]``), are JSON lists.
* An option that is left out takes its default value. The defaults are listed in :ref:`Chap:ReferenceCase`.
* Objects keep the order of their keys as written in the file. Where order matters, as for derived variables, it is the order in the file.

Checks
------

Every block is checked against the options of the class that reads it before the simulation starts.
These stop the run, with the path of the key:

* a key that the class does not have;
* a value of the wrong type, out of range, or not one of the allowed choices;
* an option without a default that the case leaves out;
* an unknown ``type``;
* an expression that does not compile, or names an unknown variable, parameter or function;
* a block that no class reads, for example the block of a solver that the time stepper does not use.

All problems found are reported together. ``discharge check case.json`` runs these checks, generates the geometry and the coarsest grids, and stops before the first time step (see :ref:`Chap:Control`).

A chemistry, inline in ``stepper.physics.chemistry`` or in a ``chemistry_file``, is checked by the plasma model that reads it, with the same rules.
A key that the model does not read stops the run, with the path of the object, the allowed keys, and the key it most likely misspells.
So does a value of the wrong type, such as a string where a number is expected, or ``2.5`` or ``true`` where an integer is expected.
In ``ItoKMCJSON``, ``stepper.physics.unknown_keys = "warn"`` turns unknown chemistry keys into warnings.

Nothing else in a case is accepted with a mere warning, with these exceptions:

* a nonzero third component of a vector in a 2D or axisymmetric case is ignored, with a note in ``pout.0``;
* while running, a changed case file is handled as described in :ref:`Chap:RuntimeConfig`.

Command-line overrides
----------------------

Settings can be changed on the command line, after the case file, with their dotted paths:

.. code-block:: bash

   discharge run case.json driver.max_steps=10 stepper.cfl=0.4 'mesh.coarsest_domain=[128,128,0]'

A value is read as JSON, and as a string if it is not valid JSON, so ``stepper.cdr.*.plot_vars=["phi"]`` sets a list and ``driver.output_name=test`` a string.
An override replaces the value in the file, and the path may create a block that the file does not have.
Overrides cannot index into lists.
Overrides also hold after the case file is read again during the run (below), so an override cannot be changed while running.

.. _Chap:RuntimeConfig:

Changing settings while running
-------------------------------

After every time step, the case file is read again if it changed.
The options marked *can be changed while running* in :ref:`Chap:ReferenceCase` then take their new values, for example plot and checkpoint intervals, refinement thresholds, ``driver.max_steps`` and solver tolerances.
Those also marked *takes effect at the next regrid*, such as refinement thresholds, are used from the next regrid on.
Changes to other options are not applied while running; those in the ``driver`` and ``mesh`` blocks and in solver blocks are listed in ``pout.0``, and changes elsewhere are ignored without a message.

A changed file is checked like the original. If it cannot be read or parsed, or if a block that a class has read is no longer valid, the change is reported and the previous settings are kept.
The changes that were applied are recorded in the run log, see :ref:`Chap:ParameterTable`.

This is useful when a simulation waited in a queue for days and one setting needs a change: edit the case file that the run was started with instead of starting over.

.. _Chap:CaseSchema:

The schema and ebgstudio
------------------------

Every binary describes the cases it runs as a `JSON Schema <https://json-schema.org>`_:

.. code-block:: bash

   discharge schema --dim 2 > case.schema.json

The schema holds every block, option, type, default, range, choice and description, and marks options as *advanced* and with units where they have them.
An installation holds the schemas as :file:`share/chombo-discharge/case.schema.<dim>.json`.

A case may name its schema in a ``$schema`` key, relative to the case file:

.. code-block:: json

   {
     "$schema": "case.schema.json",
     "version": 1,
     "dim": "2"
   }

Editors with JSON Schema support then complete and check the case while it is written.
ebgstudio, the editor of `EBGeometry <https://ebgeometry.github.io/EBGeometry>`_, shows the case as forms generated from the schema, beside the geometry.

Versions
--------

The ``version`` key states the format of the case.
When the format changes, ``discharge migrate case.json`` brings a case to the current version.
