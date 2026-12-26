.. _Chap:CellTagger:

CellTagger
==========

``CellTagger`` is the abstract class that flags cells for refinement and coarsening, and so decides, together with the geometric refinement of the :ref:`Chap:Driver`, what the grids look like.
A case chooses its tagger with ``stepper.tagger.type``; without a ``stepper.tagger`` block there is no tagger, and the grids only follow the geometry.
How to configure the taggers from a case is described in :ref:`Chap:CaseTaggers`, and every tagger and its options are listed in :ref:`Chap:ReferenceCellTaggers`.
This page describes the class itself, for writing a new tagger.

.. tip::

   Here is the :doxy:`CellTagger C++ API <classCellTagger>`, declared in :doxy:`CD_CellTagger.H <CD__CellTagger_8H>`.

The library provides two taggers, which tag on the primal realm:

* :doxy:`ExpressionTagger <classExpressionTagger>` refines and coarsens by conditions written as expressions in the case (see :ref:`Chap:ExpressionTagger`).
* :doxy:`RefinementBoxTagger <classRefinementBoxTagger>` only refines given boxes to given levels.

Physics modules add their own, e.g. ``AdvectionDiffusionTagger`` and ``DischargeInceptionTagger``.

Tags
----

Refinement flags are held in ``EBAMRTags``:

.. code-block:: c++

   using EBAMRTags = Vector<RefCountedPtr<LayoutData<DenseIntVectSet>>>;

The vector runs over the levels, the ``LayoutData`` over the boxes of a level that the rank owns, and the ``DenseIntVectSet`` holds the flagged cells of one box (see :ref:`Chap:Basics`).
A ``DenseIntVectSet`` is a boolean mask over its box, so a tagger can only flag cells in the boxes its rank owns, and the tags have no ghost cells.
The tags are owned by the :ref:`Chap:Driver`, which keeps them from one regrid to the next, so a tagger adds the cells to refine and removes the cells to coarsen.
Before the grids are made, the :ref:`Chap:Driver` copies the tags into an ``IntVectSet`` per level, which may extend beyond the boxes, and grows them by the tagger's ``buffer``.

Writing a tagger
----------------

A tagger implements three pure virtual functions:

.. code-block:: c++

   void parseOptions() override;
   bool tagCells(EBAMRTags& a_tags) override;
   void regrid() override;

``parseOptions``
   Reads the tagger's ``stepper.tagger`` block.
   It is called by the :ref:`Chap:Driver` when the tagger is set.
   A tagger defines its options table by starting from ``CellTagger::baseOptions``, which declares the options that every tagger has: ``verbosity``, ``buffer``, ``tag_boxes`` and ``ref_boxes``.

``tagCells``
   Adds the cells to refine to ``a_tags`` and removes the cells to coarsen, on every level.
   It returns false if the tags did not change, which lets the :ref:`Chap:Driver` skip the regrid; returning true when nothing changed forces a full regrid.
   Taggers use ``insideTagBox`` to respect the ``tag_boxes`` and ``getManualRefinementLevel`` to apply the ``ref_boxes``.

``regrid``
   Reallocates any mesh or particle data that the tagger keeps for evaluating its criteria.
   It is called after the time stepper has been regridded.

The virtual functions ``preRegrid``, ``parseRuntimeOptions`` (called after every step, for criteria that may change while running), ``prePlot`` and ``variables`` have defaults.
``variables`` returns the tagger's plot variables in a :doxy:`VariableTable <classVariableTable>`, as for the :ref:`Chap:TimeStepper`; the default publishes none.

A tagger is made available to cases by adding it to the ``CellTagger`` registry, with its options table and a factory that builds it from a :doxy:`BuildContext <classBuildContext>`.
The time stepper is already built when the tagger is, so the factory can take its solvers from ``a_context.stepper()``:

.. code-block:: c++

   CellTagger::registry().add(
     "AdvectionDiffusionTagger",
     &AdvectionDiffusionTagger::options(),
     [](BuildContext& a_context) -> CellTagger* {
       const auto* stepper = dynamic_cast<const AdvectionDiffusionStepper*>(&(*a_context.stepper()));

       return new AdvectionDiffusionTagger(stepper->getSolver(), a_context.amr());
     });

.. _CellTaggerOptions:

Options of every tagger
-----------------------

* ``buffer`` grows the tags by this many cells before the grids are made.
* ``tag_boxes`` is a list of boxes (corners ``lo`` and ``hi``) outside which the tagger's own criteria tag nothing; without boxes they tag everywhere.
* ``ref_boxes`` is a list of boxes (corners ``lo`` and ``hi``, and a ``level``) that are refined to the given level whatever the criteria; the ``tag_boxes`` do not restrict them.

.. code-block:: json

   "tagger": {
     "type": "RefinementBoxTagger",
     "ref_boxes": [
       { "lo": [-0.1, 0.0, 0.0], "hi": [0.1, 0.5, 0.0], "level": 2 }
     ]
   }

.. _Chap:ExpressionTagger:

Expression tagger
-----------------

``ExpressionTagger`` refines and coarsens by two lists of conditions, ``refine`` and ``coarsen``, each a scalar expression with a threshold:

.. code-block:: json

   "tagger": {
     "type": "ExpressionTagger",
     "buffer": 2,
     "refine":  [ { "value": "norm(stepper.field.E) * dx_max / max_all(stepper.field.phi)", "above": 0.05 } ],
     "coarsen": [ { "value": "norm(stepper.field.E) * dx_max / max_all(stepper.field.phi)", "below": 0.01, "min_level": 1 } ]
   }

A cell is refined if any refine condition holds, and coarsened if every coarsen condition checked on its level holds and no refine condition does.
The expressions are evaluated on the primal realm, from the variables the time stepper publishes, between its ``prePlot()`` and ``postPlot()``.
The conditions, the variables they may use and examples are described in :ref:`Chap:CaseTaggers`.
