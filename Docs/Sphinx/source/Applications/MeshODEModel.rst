.. _Chap:MeshODEModel:

Mesh ODE
========

The ``MeshODEStepper`` module is designed to illustrate the usage of a :ref:`Chap:MeshODESolver`.
This model has no functionality for cell-refinement based on the solutions, so refinement is limited to the geometric refinement methods supplied by :ref:`Chap:Driver`.

The main class implements :ref:`Chap:TimeStepper`:

.. literalinclude:: ../../../../Physics/MeshODE/CD_MeshODEStepper.H
   :language: c++
   :lines: 36-46

The option ``components`` sets the number of variables :math:`N` that are stored on the mesh.

Example problem
---------------

The example problem set up by ``MeshODEStepper`` is

.. math::

   \partial_t\phi(t) = \cos\left(2\pi f t\right),

where :math:`f` is a user-supplied frequency.
The user can also set the initial value for :math:`\phi` through the configuration options for ``MeshODEStepper``, see :ref:`Chap:MeshODEStepperConfiguration`.

In a case file, the stepper block can replace the initial data with ``initial_data``, a list of function settings of
the position ``pos``, and the right-hand side with ``rhs``, a list of function settings of the time ``t`` and the
components ``y0``, ``y1``, ..., with one entry per component:

.. code-block:: json

   {
     "components": 2,
     "initial_data": [{"kind": "constant", "value": 1.0}, {"kind": "constant", "value": 0.0}],
     "rhs": [{"kind": "expression", "expr": "y1"}, {"kind": "expression", "expr": "-y0"}]
   }

Time advancement
----------------

Integration over a time step is done using either the forward Euler method or a second-order Runge-Kutta method (Heun's method).
The user can choose between the methods through the configuration options, see :ref:`Chap:MeshODEStepperConfiguration`.

Setting up a new problem
------------------------

Start a case directory from the template of the module:

.. code-block:: bash

   discharge new MeshODE mycase

The template, :file:`$DISCHARGE_HOME/Physics/MeshODE/Templates/case.json`, sets the options of ``MeshODEStepper`` that have no default, and the ones whose value differs from the default, together with the files it refers to.
Check it and run it as in :ref:`Chap:FirstCase`. Every option is listed in :ref:`Chap:ReferenceMeshODEStepper`.

.. _Chap:MeshODEStepperConfiguration:

Solver configuration
--------------------

The ``MeshODEStepper`` class is configured in the ``stepper`` block of the case file, with ``"type": "MeshODEStepper"``. Its options are listed below

.. literalinclude:: ../../../../Physics/MeshODE/CD_MeshODEStepper.cpp
   :language: c++
   :start-at: MeshODEStepper::options()
   :end-at: return table;


	      
