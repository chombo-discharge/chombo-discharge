.. _Chap:GeometryModel:

Geometry
========

Functionality
-------------

The ``GeometryStepper`` class is a solver-less class used for supporting the development of new geometries, which are ``.ebg`` files read by :ref:`Chap:ComputationalGeometry`.
``GeometryStepper`` implements :ref:`Chap:TimeStepper` without any true functionality.
E.g., calling the ``advance`` method simply returns an infinitely large time step, and ``GeometryStepper`` provides no I/O functionality or cell refinement functionality.

.. important::

   Using ``GeometryStepper`` is the simplest way of creating new geometries since all other functionality other than geometry generation is essentially turned off.

In a case file, ``GeometryStepper`` is selected by its type and takes no other settings:

.. code-block:: json

   {
     "stepper": {"type": "GeometryStepper"}
   }

Setting up a new problem
------------------------

Start a case directory from the template of the module:

.. code-block:: bash

   discharge new Geometry mycase

The template, :file:`$DISCHARGE_HOME/Physics/Geometry/Templates/case.json`, sets the options of ``GeometryStepper`` that have no default, and the ones whose value differs from the default, together with the files it refers to.
Check it and run it as in :ref:`Chap:FirstCase`. Every option is listed in :ref:`Chap:ReferenceGeometryStepper`.

:file:`$DISCHARGE_HOME/Source/Geometry/template.ebg` is a starting geometry to edit.
Copy it into the case directory, set ``geometry.file`` to it, and run the case to see the grids.
Writing a geometry is described in :ref:`Chap:EBGFile`.
