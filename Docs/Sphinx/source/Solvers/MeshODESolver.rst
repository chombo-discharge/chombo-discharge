.. _Chap:MeshODESolver:

Mesh ODE solver
===============

The ``MeshODESolver`` implements a solver for

.. math::

   \frac{\partial \vec{\phi}}{\partial t} = \vec{S},

where :math:`\vec{\phi}` represents :math:`N` unknowns on the mesh, and :math:`\vec{S}` is the corresponding source term.
The class is :doxy:`MeshODESolver <classMeshODESolver>`, declared in :doxy:`CD_MeshODESolver.H <CD__MeshODESolver_8H>`.
``MeshODESolver`` is designed to store :math:`N` variables in each grid cell, without any cell-to-cell coupling.
The number of variables is set when the solver is constructed.
To instantiate the solver, use the full constructor, which takes a reference to :ref:`Chap:AmrMesh` and the number of variables:

.. code-block:: c++

   MeshODESolver solver(amrMesh, numComponents);

.. tip::
   
   Source code for the ``MeshODESolver`` resides in :file:`Source/MeshODESolver`.
   See :doxy:`MeshODESolver <classMeshODESolver>` for the full C++ API.

Setting :math:`\vec{\phi}`
--------------------------

Mesh-based
__________

To set :math:`\vec{\phi}`, one can fetch the :math:`N` mesh components with ``getPhi()``, which returns an ``EBAMRCellData&``.
This is the data holder that holds the cell centered data :math:`\vec{\phi}` which the user can iterate through.
See :ref:`Chap:MeshData` for examples.

Analytic function
_________________

One can set :math:`\vec{\phi}(\mathbf{x}) = \vec{f}\left(\mathbf{x}\right)` through the two versions of ``setPhi``:

.. code-block:: c++

   void setPhi(const std::function<Real(const RealVect& a_pos)>& a_phiFunc, size_t a_comp);
   void setPhi(const MeshODESolver::PhiFunction& a_phiFunc);

These differ only in that the first function sets a specific component, whereas the second version sets all :math:`N` components.
``PhiFunction`` is a ``std::function<void(const RealVect& a_position, Real* a_y)>`` which writes one value per variable.

Setting :math:`\vec{S}`
-----------------------

Mesh-based
__________

For a general method of setting the source term one can fetch :math:`\vec{S}` through ``getRHS()``.
This returns a reference to :math:`\vec{S}` which the user can iterate through and set the value in each cell.
See :ref:`Chap:MeshData` for explicit examples.

Spatially dependent
___________________

The source term can also be set on a component-by-component basis using

.. code-block:: c++

   void setRHS(const std::function<Real(const RealVect& a_pos)>& a_srcFunc, size_t a_comp);

As a function of :math:`\vec{\phi}`
___________________________________

In order to compute the source term :math:`\vec{S}` as a function of :math:`\vec{\phi}`, ``MeshODESolver`` has a function

.. code-block:: c++

   using RHSFunction = std::function<void(const Real* a_y, const Real a_time, Real* a_f)>;

   void computeRHS(const RHSFunction& a_rhsFunction);

which computes the source term :math:`\vec{S}` as a function

.. math::

   \vec{S} = \vec{f}\left(\vec{\phi},t\right).

An example which sets :math:`\vec{S} = \vec{\phi}` is given below

.. code-block:: c++

   auto f = [N](const Real* phi, const Real t, Real* S) -> void {
      for (int i = 0; i < N; i++) {
         S[i] = phi[i];
      }
   };

   solver.computeRHS(f);

Regridding
----------

When regridding the ``MeshODESolver``, one must first ensure that the mesh data on the old mesh is stored before calling the regrid function.
This is done by ``preRegrid(lbase, oldFinestLevel)``, which must be called *before* :ref:`Chap:AmrMesh` creates the new grids.
This will store :math:`\vec{\phi}` on the old mesh.
After :ref:`Chap:AmrMesh` has generated the new grids, :math:`\vec{\phi}` can be interpolated onto the new grids by calling ``regrid(lmin, oldFinestLevel, newFinestLevel)``.

Users can also choose to turn on/off slope limiters when putting the solution on the new mesh, with the option ``use_regrid_slopes``.

.. important::
   
   The source term :math:`\vec{S}` is also allocated on the new mesh, but is not interpolated onto the new grids.
   It must therefore be set by the user after calling the regrid function.

Options
-------

The options of ``MeshODESolver`` are set in its block of the case file, which is ``stepper.ode`` in the ``MeshODE`` time stepper.
They are listed with their defaults and descriptions in :ref:`Chap:ReferenceMeshODESolver`.
All options can be changed while running.

I/O
---

The user can add :math:`\vec{\phi}` and :math:`\vec{S}` to output files with the option ``plt_vars``.
These variables are named

.. code-block:: json

   "ode": { "type": "MeshODESolver", "plt_vars": ["phi", "rhs"] }

Only ``phi`` and ``rhs`` are recognized as valid arguments.
If choosing to omit output variables for the solver, one can give an empty list, ``"plt_vars": []``.

.. note::

   ``MeshODESolver`` checkpoint files only contain :math:`\vec{\phi}`. 
   
