.. _Chap:CellTagger:

CellTagger
===========

The ``CellTagger`` class is responsible for flagging grid cells for refinement or coarsening, and is thus the main class that determines what the grids look like.
By default, ``CellTagger`` does not actually flag anything for refinement, so if the user wants to implement a new refinement or coarsening routine, one must do so by writing a new derived class from ``CellTagger``.
The ``CellTagger`` parent class is a stand-alone class - it does not have a view of :ref:`Chap:AmrMesh`, :ref:`Chap:Driver`, or :ref:`Chap:TimeStepper` and the user is responsible for providing ``CellTagger`` with these dependencies.

.. tip::

   Here is the `CellTagger C++ API <https://chombo-discharge.github.io/chombo-discharge/doxygen/html/classCellTagger.html>`_

Refinement flags live in a data holder called ``EBAMRTags``, which is a typedef:

.. code-block:: c++

   typedef Vector<RefCountedPtr<LayoutData<DenseIntVectSet> > > EBAMRTags;

See :ref:`Chap:Basics` for an explanation of how the individual template arguments work.
Briefly, the outer vector in ``EBAMRTags`` indicates the grid level, whereas ``LayoutData`` is a data holder on each grid level and indexes the grid patches.
That is, ``LayoutData<DenseIntVectSet>`` is a distribution of ``DenseIntVectSet`` on a level, whereas ``DenseIntVectSet`` is a data holder that stores the refinement flags on a grid patch.
For performance reasons, ``DenseIntVectSet`` only stores refinement cells on a per-patch basis.
It is not possible to add a grid cell to a ``DenseIntVectSet`` if it falls outside the grid patch.
Note that ``EBAMRTags`` is *not* set up for communication, and so it is not possible to fill ghost cell regions from other patches.
The refinement flags themselves are owned by :ref:`Chap:Driver`, and are used to generate new grids that cover all the cell tags.

A part of the current C++ header file for ``CellTagger`` is included below, where we highlight the functions that must be implemented in order to create a new refinement method.

.. _CellTaggerPureFunctions:
.. literalinclude:: ../../../../Source/CellTagger/CD_CellTagger.H
   :language: c++
   :dedent: 2
   :caption: Header file for ``CellTagger``.
   :lines: 64-77,86-97
   :emphasize-lines: 6-7,13-14,25-26

Implementing a new ``CellTagger``
---------------------------------

To implement a new ``CellTagger``, the pure functions listed in :numref:`CellTaggerPureFunctions` must be implemented.
Below, we discuss these in turn:

regrid
______

``regrid`` is called by :ref:`Chap:Driver` during regrids.
The existence of this routine is due to the common usage pattern where ``CellTagger`` holds some auxiliary mesh (or particle) data that is used when evaluating refinement and coarsening criteria.
This routine should reallocate this  storage during regrids.

tagCells
________

When the regrid routine enters, the ``CellTagger`` will be asked to generate the refinement flags through the ``tagCells`` function in :numref:`CellTaggerPureFunctions`. 
This routine should add cells that will be refined, and remove cells that will be coarsened.
The return value of this function is a boolean that should return ``false`` if no new tags were found.
While it is possible to skip this test, we note that returning ``true`` also when no new refinement regions were found will trigger a full regrid.

parseOptions
____________

``parseOptions`` is called by :ref:`Chap:Driver` when setting the ``CellTagger``.
This routine should parse options into the ``CellTagger`` subclass.
Note that it is also useful to overwrite the function ``parseRuntimeOptions`` if one needs run-time configuration of the refinement criteria.

Plot data
_________

It is also possible to have ``CellTagger`` write data to plot files, and the interface for this is the same as the plot file interface in :ref:`Chap:TimeStepper`.
The function below must then be overridden:

.. literalinclude:: ../../../../Source/CellTagger/CD_CellTagger.H
   :language: c++
   :lines: 105-111
   :dedent: 2

It returns the variables that the tagger publishes, and we refer to the :ref:`Chap:TimeStepper` documentation for a detailed explanation.
The default implementation publishes no variables.

Manual refinement and restriction
---------------------------------

The user can add manual refinement by specifying Cartesian spatial regions to be refined down to some grid level, by specifying the physical corners and the refinement level.
The input parameters in this case are

* ``num_ref_boxes`` for specifying how many such boxes will be parsed.
* ``ref_box<num>_lo`` and ``ref_box<num>_hi`` that determine the Cartesian region to be refined.
  Here, ``<num>`` is a placeholder for an integer.
  If the user specifies ``num_ref_boxes = 2``, then ``ref_box1_lo``, ``ref_box1_hi``, ``ref_box2_lo``, and ``ref_box2_hi`` must all be defined.
* ``ref_box<num>_lvl``, which specifies the refinement depth corresponding to box ``<num>``.

An example of the manual refinement syntax is given in :numref:`CellTaggerOptions`.

.. _CellTaggerOptions:
.. literalinclude:: ../../../../Source/CellTagger/CD_CellTagger.cpp
   :language: c++
   :start-at: CellTagger::baseOptions(
   :end-at: .list("ref_boxes"
   :caption: Default class options for ``CellTagger``, including the manual refinement syntax and buffer region definition.

It is possible to prevent ``CellTagger`` from adding refinement flags in specified regions by specifying ``num_tag_boxes``.
The default behavior is to add a number of boxes where refinement and coarsening is allowed, and prevent tags from being generated outside of these regions.
If no boxes are defined, tagging is allowed everywhere.
The syntax is the same as for ``num_ref_boxes``, e.g., one must define ``tag_box<num>_lo`` and ``tag_box<num>_hi``.
By adding restrictive boxes, tagging will only be allowed inside the specified box corners ``tag_box1_lo`` and ``tag_box1_hi``.
More boxes can be specified by following the same convention, e.g., ``tag_box2_lo`` and ``tag_box2_hi``.

Adding a buffer
---------------

By default, each MPI rank can only tag grid cells where it owns data, which has been enforced due to performance and communication reasons.
Under the hood, the ``DenseIntVectSet`` is an array of boolean values on a patch which is very fast and simple to communicate with MPI. 
Adding a grid cell for refinement which lies outside the patch will lead to memory corruptions.
Frequently, however, it is necessary to add *buffer regions* to ensure that an area-of-interest around the tagged region is also refined.
This is done by growing the final generated tags by specifying the ``buffer``.
The syntax for this is given in :numref:`CellTaggerOptions`.
Just before passing the flags into ``AmrMesh`` grid generation routines, the tagged cells are put into a different data holder (``IntVectSet``), and this data holder *can* contain cells that are outside the patch boundaries.		     









.. _Chap:ExpressionTagger:

Expression tagger
-----------------

``ExpressionTagger`` refines and coarsens cells by conditions on expressions, so that a case can set its refinement criteria without C++.
Its block holds two lists of conditions:

.. code-block:: json

   "tagger": {
     "type": "ExpressionTagger",
     "buffer": 2,
     "refine":  [ { "value": "norm(stepper.field.E) * dx_max / max_all(stepper.field.phi)", "above": 0.05 } ],
     "coarsen": [ { "value": "norm(stepper.field.E) * dx_max / max_all(stepper.field.phi)", "below": 0.01, "min_level": 1 } ]
   }

Each condition has an expression, ``value``, which must be a scalar, and one of ``above`` and ``below``.
It may also have a ``name``, and ``min_level`` and ``max_level``, the coarsest and finest levels it is checked on (``max_level = -1``, the default, means every level).
A cell is refined if any refine condition holds, and coarsened if every coarsen condition that is checked on its level holds and no refine condition does.
Expressions use the variables the time stepper publishes, under ``stepper``, with the values they plot, and the mesh variables, operators, functions, constants and parameters of :ref:`Chap:DerivedVariables`.
The derived variables of the case are not available to the tagger.
The values under a finer level are those of the coarser level itself, not averages of the finer cells.

The mesh variable ``n`` is zero in cells that are not cut, so ``norm(n) == 0`` restricts a condition to regular cells.
For example, this tagger gives the same tags as ``AdvectionDiffusionTagger`` with ``refine_curv = 0.25`` and ``refine_magn = 0.01``:

.. code-block:: json

   "tagger": {
     "type": "ExpressionTagger",
     "refine":  [ { "value": "norm(grad(stepper.cdr.phi)) * dx_max / (1e-6 + abs(stepper.cdr.phi)) > 0.25 && stepper.cdr.phi > 0.01 && norm(n) == 0", "above": 0.5 } ],
     "coarsen": [ { "value": "norm(grad(stepper.cdr.phi)) * dx_max / (1e-6 + abs(stepper.cdr.phi)) > 0.25 && stepper.cdr.phi > 0.01 && norm(n) == 0", "below": 0.5 } ]
   }

The tag boxes restrict the conditions, the refinement boxes refine as for every tagger, and the buffer grows the tags.
The conditions are evaluated on the primal realm each time the cells are tagged, between the time stepper's ``prePlot()`` and ``postPlot()``.
