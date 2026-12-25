.. _Chap:LeastSquares:

Least squares
=============

Least squares routines are useful for reconstructing a local polynomial in the vicinity of the embedded boundary.
``chombo-discharge`` supports the expansion of such solutions in a fairly general way.
These routines are often needed because the embedded boundary introduces grid pathologies which are difficult to meet with pure finite differencing, see, e.g., :ref:`Chap:MultigridInterpolation`.

Polynomial expansion
--------------------

Given some position :math:`\mathbf{x}`, we expand the solution around a grid point :math:`\mathbf{x}_{\mathbf{i}}` to some order :math:`Q`:

.. math::

   f\left(\mathbf{x}_{\mathbf{i}}\right) = f\left(\mathbf{x}\right) + \nabla f\left(\mathbf{x}\right) \cdot \left(\mathbf{x}_{\mathbf{i}} - \mathbf{x}\right) + \ldots + \mathcal{O}\left(\Delta x^{Q+1}\right).

Using multi-index notation this is written as

.. math::

   f\left(\mathbf{x}_{\mathbf{i}}\right) = \sum_{|\alpha| \leq Q}\frac{\left(\mathbf{x}_{\mathbf{i}}-\mathbf{x}\right)^\alpha}{\alpha!} \left(\partial^\alpha f\right)\left(\mathbf{x}\right) + \mathcal{O}\left(\Delta x^{Q+1}\right),

where :math:`\alpha` is a multi-index.
For a specified order :math:`Q` there is also a specified number of unknowns.
E.g. in two dimensions with :math:`Q = 1` the unknowns are :math:`f\left(\mathbf{x}\right)`, :math:`\partial_x f\left(\mathbf{x}\right)`, and :math:`\partial_y f\left(\mathbf{x}\right)`.

By expanding the solution around more grid points, we can formulate an over-determined system of equations :math:`\mathbf{i} = 1, 2, 3, \ldots, N` that allows us to compute the coefficients (i.e., unknowns) in the Taylor expansion. 
By using lexicographical ordering of the multi-indices, it is straightforward to write the system out explicitly.
E.g., for :math:`Q = 1` in two dimensions:

.. math::

   \begin{pmatrix}
   1 & (x_1 - x) & (y_1 - y) \\
   1 & (x_2 - x) & (y_2 - y) \\
   \vdots & \ddots & \vdots \\
   1 & (x_N - x) & (y_N - y) \\   
   \end{pmatrix}
   \begin{pmatrix}
   f            \\
   \partial_x f \\
   \partial_y f \\
   \end{pmatrix}(\mathbf{x})
   =
   \begin{pmatrix}
   f(\mathbf{x}_1) \\
   f(\mathbf{x}_2) \\
   \vdots \\
   f(\mathbf{x}_N) 
   \end{pmatrix}

In general, we represent this system as

.. math::

   \mathbf{A}\mathbf{u} = \mathbf{b},

where unknowns in :math:`\mathbf{u}` are the coefficients in the Taylor series, ordered lexicographically (encoded with a Chombo ``IntVect``).
:math:`\mathbf{b}` is a column vector of grid point values representing the local expansion around each grid point, and :math:`\mathbf{A}` is the expansion matrix. 

.. note::

   ``chombo-discharge`` is not restricted to second order -- it implements the above expansion to any order.

Neighborhood algorithm
----------------------

The cells that enter a stencil are collected by the neighborhood algorithms in ``VofUtils``, with one of three connectivity rules: every cell in the neighborhood, every cell connected to the starting cell, or only the cells that can be reached by a *monotone* path.
The monotone path avoids reaching over or around embedded boundaries: it walks through neighboring grid cells without changing direction, see e.g. :numref:`MonotonePath`.

.. _MonotonePath:
.. figure:: /_static/figures/MonotonePath.png
   :width: 40%
   :align: center

   Neighborhood algorithm, only reaching into grid cells that can be reached by a monotone path. The grid cell at the end of the dashed line is excluded (even though it is a neighbor to the starting grid cell) since the path circulates the embedded boundary.

Weighted equations
------------------

Weights can also be added to each equation, e.g. to ensure that close grid points are more important than remote ones:

.. math::
   
   \begin{pmatrix}
   w_1 & w_1(x_1 - x) & w_1(y_1 - y) \\
   w_2 & w_2(x_2 - x) & w_2(y_2 - y) \\
   \vdots & \ddots & \vdots \\
   w_N & w_N(x_N - x) & w_N(y_N - y) \\   
   \end{pmatrix}
   \begin{pmatrix}
   f            \\
   \partial_x f \\
   \partial_y f \\
   \end{pmatrix}(\mathbf{x})
   =
   \begin{pmatrix}
   w_1f(\mathbf{x}_1) \\
   w_2f(\mathbf{x}_2) \\
   \vdots \\
   w_Nf(\mathbf{x}_N) 
   \end{pmatrix}

For weighted least squares the system is represented as

.. math::

   \mathbf{W}\mathbf{A}\mathbf{u} = \mathbf{W}\mathbf{b},

where :math:`\mathbf{W}` are the weights.
The weights are a power :math:`p` of the distance, normalized by the largest distance :math:`L` in the stencil,

.. math::

   w_{\mathbf{i}} = \left(1 + \frac{\left|\mathbf{x}_{\mathbf{i}} - \mathbf{x}\right|}{L}\right)^{-p},

and :math:`p = 0` gives an unweighted system.

Pseudo-inverse
--------------

An over-determined system does not have a unique solution, and so to obtain the solution to :math:`\mathbf{u}` for the system :math:`\mathbf{W}\mathbf{A}\mathbf{u} = \mathbf{W}\mathbf{b}` we use ordinary least squares.
The solution is then

.. math::

   \mathbf{u} = \left[\left(\mathbf{W}\mathbf{A}\right)^+ \mathbf{W}\right]\mathbf{b},

where :math:`\left(\mathbf{W}\mathbf{A}\right)^+` is the Moore-Penrose inverse of :math:`\mathbf{W}\mathbf{A}`.
The pseudo-inverse is computed using the singular value decomposition (SVD) routines in LAPACK. 

Note that the column vector :math:`\mathbf{b}` consist of known values (grid points), and the result :math:`\left[\left(\mathbf{W}\mathbf{A}\right)^+ \mathbf{W}\right]` can therefore be represented as a stencil.
For example, in two dimensions with :math:`Q = 1` we find

.. math::
   \begin{pmatrix}
   f            \\
   \partial_x f \\
   \partial_y f 
   \end{pmatrix}(\mathbf{x})
   =
   \begin{pmatrix}
   C_{11} & C_{12} & \ldots & C_{1N} \\
   C_{21} & C_{22} & \ddots & C_{2N} \\
   C_{31} & C_{32} & \ldots & C_{3N} \\
   \end{pmatrix}
   \begin{pmatrix}
   f(\mathbf{x}_1) \\
   f(\mathbf{x}_2) \\
   \vdots \\
   f(\mathbf{x}_N) 
   \end{pmatrix}   

Pruning equations
-----------------

If some terms in the Taylor series are specified, one can prune equations from the systems.
E.g. if :math:`f\left(\mathbf{x}\right)` happens to be known, the system of equations can be rewritten as

.. math::
   
   \begin{pmatrix}
   w_1(x_1 - x) & w_1(y_1 - y) \\
   w_2(x_2 - x) & w_2(y_2 - y) \\
   \vdots & \vdots \\
   w_N(x_N - x) & w_N(y_N - y) \\   
   \end{pmatrix}
   \begin{pmatrix}
   \partial_x f \\
   \partial_y f \\
   \end{pmatrix}(\mathbf{x})
   =
   \begin{pmatrix}
   w_1f(\mathbf{x}_1) - w_1f(\mathbf{x})  \\
   w_2f(\mathbf{x}_2) - w_2f(\mathbf{x})  \\   
   \vdots \\
   w_Nf(\mathbf{x}_N) - w_Nf(\mathbf{x})  \\      
   \end{pmatrix}

Again, following the benefits of lexicographical ordering it is straightforward to write an arbitrary order system of equations in the form :math:`\mathbf{W}\mathbf{A}\mathbf{u} = \mathbf{W}\mathbf{b}`, even with an arbitrary number of terms pruned from the Taylor series.
However, note that the result of the least squares solve is now in the format

.. math::
   \begin{pmatrix}
   \partial_x f \\
   \partial_y f 
   \end{pmatrix}(\mathbf{x})
   =
   \begin{pmatrix}
   C_{11} & C_{12} & \ldots & C_{1N} \\
   C_{21} & C_{22} & \ldots & C_{2N} \\
   \end{pmatrix}
   \begin{pmatrix}
   f(\mathbf{x}_1) - f(\mathbf{x}) \\
   f(\mathbf{x}_2) - f(\mathbf{x}) \\
   \vdots \\
   f(\mathbf{x}_N) - f(\mathbf{x}) \\
   \end{pmatrix}.

Thus, when evaluating the terms in the polynomial expansion the user must account for the modified right-hand side due to equation pruning.
The modification to the right-hand side also depends on which terms are pruned from the expansion. 


.. tip::

   The source code for the least squares routines is found in :file:`$DISCHARGE_HOME/Source/Utilities/CD_LeastSquares.*`, and the neighborhood algorithms are found in :file:`$DISCHARGE_HOME/Source/Utilities/CD_VofUtils.*`.
