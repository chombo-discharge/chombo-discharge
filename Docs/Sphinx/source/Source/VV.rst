.. _Chap:VV:

Verification and validation
===========================

The solvers are verified by convergence tests (in :file:`Exec/Convergence`), and in some cases validated against experiments.
This page defines the error measures that the convergence tests use.

.. _Chap:SpatialConvergence:

Spatial convergence
-------------------

Let :math:`\phi_{\mathbf{i}}^k\left(\Delta x, \Delta t\right)` be the solution in cell :math:`\mathbf{i}` at time :math:`t = k\Delta t`, computed on a uniform grid with resolution :math:`\Delta x`.
Without an exact solution, the error on a coarse grid :math:`\Delta x_c` is estimated against the solution on a finer grid :math:`\Delta x_f`, averaged onto the coarse grid:

.. math::

   E_{\mathbf{i}}^k\left(\Delta x_c\right) = \phi_{\mathbf{i}}^k\left(\Delta x_c,\Delta t\right) - \left\{\mathcal{A}_{\Delta x_f\rightarrow \Delta x_c}\left[\phi^k\left(\Delta x_f,\Delta t\right)\right]\right\}_{\mathbf{i}},

where :math:`\mathcal{A}_{\Delta x_f\rightarrow \Delta x_c}` averages the fine-grid solution onto the coarse grid.
With an exact solution :math:`\phi_e`, the second term is :math:`\phi_e\left(\mathbf{x}_{\mathbf{i}}, k\Delta t\right)` instead.
The error norms over the :math:`N` cells are

.. math::

   L_\infty = \max_{\mathbf{i}}\left|E_{\mathbf{i}}^k\right|, \qquad
   L_1 = \frac{1}{N}\sum_{\mathbf{i}}\left|E_{\mathbf{i}}^k\right|, \qquad
   L_2 = \sqrt{\frac{1}{N}\sum_{\mathbf{i}}\left|E_{\mathbf{i}}^k\right|^2},

and the order of convergence follows from how they decrease as :math:`\Delta x_c` is refined.

.. _Chap:TemporalConvergence:

Temporal convergence
--------------------

Temporal convergence is measured in the same way with the grid fixed and the time step varied.
For a coarse time step :math:`\Delta t_c` and a finer one :math:`\Delta t_f`, with :math:`k\Delta t_c = k^\prime\Delta t_f = T`,

.. math::

   E_{\mathbf{i}}\left(\Delta t_c\right) = \phi_{\mathbf{i}}^k\left(\Delta x,\Delta t_c\right) - \phi_{\mathbf{i}}^{k^\prime}\left(\Delta x,\Delta t_f\right),

or the exact solution at :math:`T` in place of the second term, and the norms are as above.
