.. _Chap:SurfaceODESolver:

Surface ODE solver
==================

``chombo-discharge`` provides a simple solver for ODE equations

.. math::

   \frac{\partial \vec{\phi}}{\partial t} = \vec{F},

where :math:`\vec{\phi}` represents :math:`N` unknowns on the EB.
Note that the underlying data type for :math:`\vec{\phi}` and :math:`\vec{F}` is ``EBAMRIVData``, see :ref:`Chap:MeshData`.
Such a solver is useful, for example, as a surface charge solver where :math:`\phi` is the surface charge density and :math:`F` is the charge flux onto the EB.

The solver is the class template :doxy:`SurfaceODESolver\<N\> <classSurfaceODESolver>`, declared in :doxy:`CD_SurfaceODESolver.H <CD__SurfaceODESolver_8H>`,
where the template parameter :math:`N \geq 1` (default 1) indicates the number of variables stored in each cut cell.
This solver is analogous to :ref:`Chap:MeshODESolver`, with the exception that variables are only stored on cut-cells. 

Instantiation
-------------

To instantiate the solver, use either the default constructor ``SurfaceODESolver<N>()`` or the full constructor ``SurfaceODESolver<N>(amrMesh)``, which takes a reference to :ref:`Chap:AmrMesh`.
Both put the solver on the primal realm and the gas phase.
The solver also requires a reference to :ref:`Chap:AmrMesh`, and the computational geometry such that a full instantiation example is

.. code-block:: c++

   SurfaceODESolver<1>* solver = new SurfaceODESolver<1>();

   solver->setAmr(...);
   solver->setComputationalGeometry(...);

Setting :math:`\vec{\phi}`
--------------------------

Mesh-based
__________

To set :math:`\vec{\phi}` on the mesh, one can fetch the underlying data by calling ``getPhi()``, which returns an ``EBAMRIVData&``.
This returns a reference to the underlying data which is defined on all cut-cells.
The user can then iterate through this data and set the values accordingly, see :ref:`Chap:MeshIteration`.

Constant value
______________

To set the data directly, ``SurfaceODESolver<N>`` defines functions

.. code-block:: c++

   void setPhi(const Real a_phi);                // Same value for all components
   void setPhi(const std::array<Real, N>& a_phi); // One value per component
   void setPhi(const EBAMRIVData& a_phi);         // Copy from mesh data with N components

Setting :math:`\vec{F}`
--------------------------

In order to set the right-hand side of the equation, functions exist that are entirely analogous to the function signatures for setting :math:`\vec{\phi}`: ``getRHS()`` returns the underlying data, and ``setRHS`` takes either a single value for all components, a ``std::array<Real, N>``, or an ``EBAMRIVData`` with :math:`N` components.

Resetting cells
---------------

``SurfaceODESolver<N>`` has functions for setting values in the subset of the cut-cells representing dielectrics or electrodes.
The information about whether or not a cut-cell is on the dielectric or electrode is passed in through :ref:`Chap:ComputationalGeometry`.

The function signatures are

.. code-block:: c++

   void resetElectrodes(const Real a_value);
   void resetElectrodes(EBAMRIVData& a_phi, const Real a_value) const;

   void resetDielectrics(const Real a_value);
   void resetDielectrics(EBAMRIVData& a_phi, const Real a_value) const;

The first version of each sets :math:`\vec{\phi}` in the electrode (or dielectric) cut-cells, while the second version sets the values in the input data holder.
Ghost cells are not included.

Note that one can always call ``SurfaceODESolver<N>::getPhi()`` to iterate over other types of cell subsets and set the values from there.

Regridding
----------

When regridding the ``SurfaceODESolver<N>``, one must first call ``preRegrid(lbase, oldFinestLevel)``.
This must be done *before* :ref:`Chap:AmrMesh` creates the new grids, and will store :math:`\vec{\phi}` on the old mesh.
After :ref:`Chap:AmrMesh` has generated the new grids, :math:`\vec{\phi}` can be interpolated onto the new grids by calling ``regrid(lmin, oldFinestLevel, newFinestLevel)``.

Note that when interpolating to the new grids one can choose to initialize data in the new cells using the value in the underlying coarse cells, i.e.

.. math::

   \vec{\phi}_{\mathbf{i}_{\textrm{fine}}} = \vec{\phi}_{\mathbf{i}_{\textrm{coarse}}}
   
Alternatively one can initialize the fine-grid data such that the area-weighted value of :math:`\vec{\phi}` is conserved, i.e.

.. math::

   \sum_{\mathbf{i}_{\textrm{fine}}}\alpha_{\mathbf{i}_{\textrm{fine}}}\Delta x_{\textrm{fine}}^{D-1}\vec{\phi}_{\mathbf{i}_{\textrm{fine}}} = \alpha_{\mathbf{i}_{\textrm{coar}}}\Delta x_{\textrm{coar}}^{D-1}\vec{\phi}_{\mathbf{i}_{\textrm{coar}}}

which gives

.. math::
   
   \vec{\phi}_{\mathbf{i}_{\textrm{fine}}} = r^{D-1}\frac{\alpha_{\mathbf{i}_{\textrm{coar}}}}{\sum_{\mathbf{i}_{\textrm{fine}}}\alpha_{\mathbf{i}_{\textrm{fine}}}}\vec{\phi}_{\mathbf{i}_{\textrm{coar}}},

where :math:`\mathbf{i}_{\textrm{fine}}` is the set of cut-cells that occur when refining the coarse-grid cut-cell :math:`\mathbf{i}_{\textrm{coar}}` and :math:`r` is the refinement factor between the two grid levels. 
In this case :math:`\vec{\phi}` is strictly conserved.
Users can switch between these two methods with the option ``regrid``, which is ``"conservative"`` (the default) or ``"arithmetic"``.

Options
-------

The options of ``SurfaceODESolver`` are set in its block of the case file, which is ``stepper.surface`` in the time steppers that have one, such as those of ``CdrPlasma`` and ``ItoKMC``.
They are listed with their defaults and descriptions in :ref:`Chap:ReferenceSurfaceODESolver`.
All options can be changed while running.

.. note::

   ``SurfaceODESolver`` checkpoint files only contain :math:`\vec{\phi}`. 
