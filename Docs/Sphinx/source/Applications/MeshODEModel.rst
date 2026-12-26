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

Integration over a time step is done using either a second-order (Heun's method) or fourth-order Runge-Kutta method (classical RK4).
The user can choose between the methods through the configuration options, see :ref:`Chap:MeshODEStepperConfiguration`.

Setting up a new problem
------------------------

To set up a new problem, using the Python setup tools in :file:`$DISCHARGE_HOME/Physics/MeshODE` is the simplest way.
A full description is available in the ``README.md`` contained in the folder:

.. literalinclude:: ../../../../Physics/MeshODE/README.md
   :language: markdown
	      
To see available setup options, use

.. code-block:: bash

   python setup.py --help

.. note::

   The Python setup tools will set up a single scalar (i.e., ``N=1``).

.. _Chap:MeshODEStepperConfiguration:

Solver configuration
--------------------

The ``MeshODEStepper`` class comes with configurable input options that can be adjusted at runtime, which are listed below

.. literalinclude:: ../../../../Physics/MeshODE/CD_MeshODEStepper.cpp
   :language: c++
   :start-at: MeshODEStepper::options()
   :end-at: return table;


	      
