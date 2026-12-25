.. _Chap:GeometryModel:

Geometry
========

The geometry module solves nothing.
Its time stepper, :doxy:`GeometryStepper <classPhysics_1_1Geometry_1_1GeometryStepper>`, implements :ref:`Chap:TimeStepper` with empty functions: it has no solvers, no data, no cell tagger and no plot variables of its own, and its ``advance`` returns an infinite time step.
What remains is the work of the :ref:`Chap:Driver`: reading the geometry (an ``.ebg`` file, see :ref:`Chap:ComputationalGeometry`), building the embedded boundaries, refining the grid around the electrodes and dielectrics, and writing the result.
This makes it the quickest way to develop and inspect a new geometry.

In a case file, ``GeometryStepper`` is selected by its type and takes no other settings:

.. code-block:: json

   "stepper": {"type": "GeometryStepper"}

With ``"max_steps": 0`` in the ``driver`` block, the run builds the geometry and the grids, writes one plot file and stops.
The driver variables that the plot file holds are chosen by ``driver.plt_vars``; ``"levelset"`` shows the level-set functions of the gas and solid phases and ``"mpi_rank"`` the rank that owns each box.
The refinement comes from ``driver.refine_electrodes``, ``driver.refine_dielectrics`` and ``driver.refine_angles``.

.. tip::

   Any case can also build only its geometry, without setting up its time stepper, with ``driver.geometry_only`` set to true.
   ``GeometryStepper`` is the module for cases that have nothing else.

Setting up a new problem
------------------------

Start a case directory from the template of the module:

.. code-block:: bash

   discharge new Geometry mycase

The template, :file:`$DISCHARGE_HOME/Physics/Geometry/Templates/case.json`, reads a rod electrode and a dielectric from :file:`roddielectric2d.ebg` and plots the level set and the MPI ranks.
:file:`$DISCHARGE_HOME/Source/Geometry/template.ebg` is a starting geometry to edit.
Copy it into the case directory, set ``geometry.file`` to it, and run the case to see the grids.
Writing a geometry is described in :ref:`Chap:EBGFile`.

The regression tests in :file:`$DISCHARGE_HOME/Exec/Tests/Geometry` are a collection of geometries, most of them run with this module.
