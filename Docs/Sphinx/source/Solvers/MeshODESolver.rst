.. _Chap:MeshODESolver:

Mesh ODE solver
===============

:doxy:`MeshODESolver <classMeshODESolver>` holds :math:`N` variables :math:`\vec{\phi}` in every cell of the mesh, and their right-hand side :math:`\vec{S}`, for equations

.. math::

   \frac{\partial \vec{\phi}}{\partial t} = \vec{S}\left(\vec{\phi}, \mathbf{x}, t\right)

without coupling between cells, e.g. local chemistry or a source that accumulates in time.
The solver is a container with I/O and regridding; the time stepper integrates the equations (see :ref:`Chap:MeshODEModel`, which also sets :math:`\vec{\phi}` and :math:`\vec{S}` from functions in the case).

The number of variables is given at construction, ``MeshODESolver(amr, numComponents)``.
:math:`\vec{\phi}` and :math:`\vec{S}` are cell-centered ``EBAMRCellData`` with :math:`N` components, returned by ``getPhi()`` and ``getRHS()`` (see :ref:`Chap:MeshData`).
They can also be set from functions of position: ``setPhi(f, comp)`` for one component, ``setPhi(F)`` for all, where ``F(x, y)`` writes the :math:`N` values into ``y``, and ``setRHS(f, comp)``.
``computeRHS(f)`` sets :math:`\vec{S} = \vec{f}(\vec{\phi}, t)` in every cell from a function ``f(phi, t, S)``.

On a regrid, ``preRegrid`` stores :math:`\vec{\phi}` before the new grids are made, and ``regrid`` interpolates it to them, piecewise constant or with limited slopes (``use_regrid_slopes``).
:math:`\vec{S}` is allocated on the new grids but not interpolated, so it must be set again after a regrid.
Checkpoints contain :math:`\vec{\phi}` only.

The options go in the solver block, ``stepper.ode`` in the ``MeshODE`` time stepper, and can all be changed while running:

.. code-block:: json

   "ode": { "plot_vars": ["phi", "rhs"], "use_regrid_slopes": false }

``plot_vars`` takes ``phi`` and ``rhs``, or an empty list.
See :ref:`Chap:ReferenceMeshODESolver` for all options.
