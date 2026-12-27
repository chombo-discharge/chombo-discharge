.. _Chap:MeshODEModel:

Mesh ODE
========

The ``MeshODEStepper`` module is designed to illustrate the usage of a :ref:`Chap:MeshODESolver`.
This model has no module-specific cell tagger, so refinement comes from the geometric refinement methods supplied by :ref:`Chap:Driver` or from the generic taggers set in ``stepper.tagger`` (see :ref:`Chap:CaseTaggers`).

The main class is :doxy:`MeshODEStepper <classPhysics_1_1MeshODE_1_1MeshODEStepper>`, which implements :ref:`Chap:TimeStepper` and advances a system of :math:`N` coupled ODEs :math:`\partial_t\mathbf{y} = \mathbf{f}(\mathbf{y}, t)` in every cell.
The option ``components`` sets the number of variables :math:`N` that are stored on the mesh.
In code, the initial data and the right-hand side can be replaced with ``setInitialData`` and ``setRightHandSide`` before the solvers are set up.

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

The ``MeshODEStepper`` class is configured in the ``stepper`` block of the case file, with ``"type": "MeshODEStepper"``.
Its options are:

* ``dt``: the fixed time step (required).
* ``integration``: the time integrator, ``"euler"`` (first order) or ``"rk2"`` (Heun's method, second order, the default).
* ``components``: the number of coupled ODEs per cell.
* ``init_phi`` and ``frequency``: the default initial value and the frequency :math:`f` of the default right-hand side, used when ``initial_data`` and ``rhs`` are not given.
* ``initial_data`` and ``rhs``: one function setting per component, as above.
* ``ode``: the options of the ODE solver.
* ``verbosity``: the amount of diagnostic output from the stepper.

Every option, with its default and limits, is listed in :ref:`Chap:ReferenceMeshODEStepper`.
