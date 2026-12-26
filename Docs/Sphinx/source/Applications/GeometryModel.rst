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

To set up a new problem, using the Python setup tools in :file:`$DISCHARGE_HOME/Physics/Geometry` is the simplest way.
A full description is available in the ``README.md`` contained in the folder:

.. literalinclude:: ../../../../Physics/Geometry/README.md
   :language: markdown
	      
To see available setup options, use

.. code-block:: bash

   python setup.py --help

The new application holds :file:`template.ebg`, a starting geometry to edit.
Set ``ComputationalGeometry.file = template.ebg`` in its input file and run it to see the grids.
Writing a geometry is described in :ref:`Chap:EBGFile`.
