.. _Chap:CaseTaggers:

Refining the grid
=================

The cell tagger marks the cells to refine and to coarsen at every regrid.
It is the block ``stepper.tagger``, and its ``type`` chooses the class:

* ``ExpressionTagger`` refines and coarsens by conditions written in the case (below);
* ``RefinementBoxTagger`` only refines given boxes to given levels;
* some physics modules have taggers of their own, such as ``AdvectionDiffusionTagger`` and ``DischargeInceptionTagger``.

Every tagger and its options are listed in :ref:`Chap:ReferenceCellTaggers`.
The time steppers that take a ``tagger`` block are ``FieldStepper``, ``AdvectionDiffusion``, ``BrownianWalker``, ``CdrPlasma``, ``DischargeInception`` and ``ItoKMC``; the others refine only by the geometry.
A case without ``stepper.tagger`` has no cell tagger, and refines only where the geometry asks for it (``driver.refine_electrodes``, ``driver.refine_dielectrics`` and ``driver.refine_angles``).
How often the grids are rebuilt is ``driver.regrid_interval``.

Options of every tagger
-----------------------

Every tagger has these options, except that ``RefinementBoxTagger`` has no ``tag_boxes``:

* ``buffer``: grow the tagged cells by this many cells (0 by default).
* ``tag_boxes``: boxes, each with corners ``lo`` and ``hi``, outside which the tagger's own criteria tag no cells. Without boxes it tags everywhere.
* ``ref_boxes``: boxes, each with corners ``lo`` and ``hi`` and a ``level``, refined to at least that level whatever the criteria say. ``RefinementBoxTagger`` needs at least one.

.. code-block:: json

   "tagger": {
     "type": "RefinementBoxTagger",
     "ref_boxes": [
       { "lo": [-0.1, -0.1, 0], "hi": [0.1, 0.1, 0], "level": 3 }
     ]
   }

Expression tagger
-----------------

The ``ExpressionTagger`` holds two lists of conditions, ``refine`` and ``coarsen``.
A condition is a scalar expression ``value`` with a threshold, ``above`` or ``below``, and the levels it is checked on:

.. code-block:: json

   "tagger": {
     "type": "ExpressionTagger",
     "buffer": 1,
     "refine": [
       { "name": "field",  "value": "norm(stepper.field.E) * dx_max / 1e3", "above": 1.0 },
       { "name": "charge", "value": "abs(stepper.field.rho)", "above": 1e-6, "max_level": 4 }
     ],
     "coarsen": [
       { "name": "weak", "value": "norm(stepper.field.E) * dx_max / 1e3", "below": 0.1 }
     ]
   }

* A cell is refined if any ``refine`` condition holds.
* A cell is coarsened if every ``coarsen`` condition holds and no ``refine`` condition does.
* A condition is checked on the levels from ``min_level`` to ``max_level``, inclusive; a ``max_level`` of -1 means every level.
* Tags persist from one regrid to the next unless a ``coarsen`` condition removes them. Covered cells, and cells outside the ``tag_boxes``, are never coarsened.
* ``name`` names the condition in messages.

An expression may use the variables that the time stepper publishes (names that start with ``stepper``), the mesh variables, the operators ``grad``, ``div``, ``max_all``, ``min_all``, ``argmax`` and ``argmin``, and the functions, constants and parameters of the case (see :ref:`Chap:CaseVariables`).
Expressions may also use the derived variables of the case, which the tagger evaluates at every regrid; ``grad`` applies only to named fields, so the gradient of an expression such as ``norm(stepper.field.E)`` needs a derived variable.
A condition such as ``norm(n) == 0`` restricts it to cells away from the embedded boundary.

The conditions are evaluated on the primal realm, with the values the variables plot.

Streamer discharges
~~~~~~~~~~~~~~~~~~~

The CdrPlasma and ItoKMC time steppers publish the Townsend ionization and attachment coefficients as ``stepper.alpha`` and ``stepper.eta`` (in 1/m), evaluated from the electric field in each cell.
Streamer cases refine where the effective ionization length is under-resolved, and where the field varies strongly over a cell:

.. code-block:: json

   "stepper": {
     "tagger": {
       "type": "ExpressionTagger",
       "refine": [
         { "name": "refine_curvature",  "value": "norm(grad(Emag)) * dx_max / max(Emag, 1e-30)", "above": 0.1 },
         { "name": "refine_ionization", "value": "(stepper.alpha - stepper.eta) * dx_max", "above": 1.0 }
       ],
       "coarsen": [
         { "name": "coarsen_curvature",  "value": "norm(grad(Emag)) * dx_max / max(Emag, 1e-30)", "below": 0.1 },
         { "name": "coarsen_ionization", "value": "(stepper.alpha - stepper.eta) * dx_max", "below": 0.2 }
       ]
     }
   },
   "derived": { "Emag": "norm(stepper.field.E)" }

The field magnitude is a derived variable because ``grad`` applies only to named fields.
``verbosity`` and ``buffer`` can be changed while running (:ref:`Chap:RuntimeConfig`); the conditions cannot.
