.. _Chap:MeshODEModel:

Mesh ODE
========

The mesh ODE model integrates a system of :math:`N` coupled ordinary differential equations independently in every cell,

.. math::

   \frac{\partial\mathbf{y}}{\partial t} = \mathbf{f}\left(\mathbf{y}, t\right),

using a :ref:`Chap:MeshODESolver`.
There is no transport between cells; the model exists to demonstrate the solver and to test regridding of cell data.

.. tip::

   The source code is located in :file:`$DISCHARGE_HOME/Physics/MeshODE`.
   The time stepper is :doxy:`MeshODEStepper <classPhysics_1_1MeshODE_1_1MeshODEStepper>`, which implements :ref:`Chap:TimeStepper`.
   In code, the initial data and the right-hand side can be replaced with ``setInitialData`` and ``setRightHandSide`` before the solvers are set up.

The problem
-----------

``components`` sets :math:`N` (1 by default).
Without further settings every component starts at ``init_phi`` (0 by default) and has the right-hand side

.. math::

   f_i = \cos\left(2\pi f t\right),

where :math:`f` is ``frequency`` (1/s by default).
A case replaces these with ``initial_data``, a list of function settings of the position ``pos``, and ``rhs``, a list of function settings of the time ``t`` and the components ``y0``, ``y1``, ..., with one entry per component (see :ref:`Chap:CaseFunctions`).
A harmonic oscillator reads

.. code-block:: json

   "stepper": {
     "type": "MeshODEStepper",
     "dt": 1E-3,
     "components": 2,
     "initial_data": [{"kind": "constant", "value": 1.0}, {"kind": "constant", "value": 0.0}],
     "rhs": [{"kind": "expression", "expr": "y1"}, {"kind": "expression", "expr": "-y0"}]
   }

Time stepping
-------------

The stepper takes fixed time steps ``dt``, which has no default and must be positive.
``integration`` selects the forward Euler method (``"euler"``) or Heun's method (``"rk2"``, the default):

.. math::

   \mathbf{y}^{k+1} = \mathbf{y}^k + \frac{\Delta t}{2}\left[\mathbf{f}\left(\mathbf{y}^k, t^k\right) + \mathbf{f}\left(\mathbf{y}^k + \Delta t\,\mathbf{f}\left(\mathbf{y}^k, t^k\right), t^{k+1}\right)\right].

The right-hand side is evaluated again at the end of every step and after every regrid, so that the plotted ``rhs`` matches the solution.

There is no cell tagger for this module, and the stepper takes no ``tagger`` block; the grid is refined only by the geometric criteria of the :ref:`Chap:Driver`.

.. _Chap:MeshODEStepperConfiguration:

Solver configuration
--------------------

The stepper is configured in the ``stepper`` block of the case file, with ``"type": "MeshODEStepper"``:

* ``dt``: the fixed time step (required).
* ``integration``: ``"euler"`` or ``"rk2"``.
* ``components``: the number of coupled ODEs per cell.
* ``init_phi`` and ``frequency``: the default initial value and the frequency :math:`f` of the default right-hand side, ignored when ``initial_data`` and ``rhs`` are given.
* ``initial_data`` and ``rhs``: one function setting per component, as above.
* ``ode``: the options of the ODE solver, such as its plot variables and how it interpolates on regrids.
* ``verbosity``: the amount of diagnostic output from the stepper.

Every option, with its default and limits, is listed in :ref:`Chap:ReferenceMeshODEStepper`.

Setting up a new problem
------------------------

Start a case directory from the template of the module:

.. code-block:: bash

   discharge new MeshODE mycase

The template, :file:`$DISCHARGE_HOME/Physics/MeshODE/Templates/case.json`, sets the options of ``MeshODEStepper`` that have no default, and the ones whose value differs from the default, together with the files it refers to.
Check it and run it as in :ref:`Chap:FirstCase`.
The regression test :file:`$DISCHARGE_HOME/Exec/Tests/MeshODE/CoaxialCable` runs the default problem in a coaxial cable geometry, and ``regression_expression2d.json`` there gives the same right-hand side as an expression.
