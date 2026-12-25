.. _Chap:AmrMesh:

AmrMesh
=======

``AmrMesh`` handles virtually the entire AMR and cut-cell infrastructure in ``chombo-discharge``, and has the following responsibility:

#. Generate grids from a set of cell tags (potentially more than one set of grids).
#. Load balance the grids if necessary.
#. Instantiate the cut-cell information on grids.
#. Provide a mask which tells the user if a cell is covered by a finer grid.
#. Generate operators that are required for handling AMR data, e.g.,
   
   * Ghost cell interpolators.
   * Coarsening operators.
   * Stencils for interpolation and extrapolation near the embedded boundaries.
   * Fine-to-coarse grid interpolators.
   * Infrastructure for particle-mesh operators.
   * ... and many others.

In addition to these, ``AmrMesh`` contains functions for actually allocating data with user-defined centering (e.g., cell, face, EB) on a specified :ref:`Chap:Realm`.
It also has responsibility for allocating particle containers.

One thing that ``AmrMesh`` is *not*, is a numerical discretization holder for PDEs, which is a responsibility that is generally deferred to solvers.
In some cases ``AmrMesh`` certainly holds operators that have an underlying discretization, e.g., gradient operators which have a specific discretization based on least squares reconstruction around the embedded boundaries.
But in virtually all cases one should simply think of these operators as AMR operators that handle specific types of common data operations on mesh and particle data. 

``AmrMesh`` is an integral part of ``chombo-discharge``, and users will never have the need to modify it unless they are implementing something entirely new.
The behavior of :ref:`Chap:AmrMesh` is set by the ``mesh`` block of the case file.

.. tip::

   Here is the :doxy:`AmrMesh C++ API <classAmrMesh>`, declared in :doxy:`CD_AmrMesh.H <CD__AmrMesh_8H>`.

Class options
-------------

The options of ``AmrMesh`` are set in the ``mesh`` block of the case file, for example

.. code-block:: json

   "mesh": {
     "lo_corner": [-1.0, -1.0, 0.0],
     "hi_corner": [1.0, 1.0, 0.0],
     "coarsest_domain": [128, 128, 0],
     "max_eb_depth": 2,
     "ref_rat": [2, 2],
     "min_block_size": 16,
     "max_block_size": 16
   }

Every option is listed with its default and description in :ref:`Chap:ReferenceCase`, and the sections below explain them by topic:

* The domain and the coarsest grid: ``lo_corner``, ``hi_corner`` and ``coarsest_domain`` (see `Coarse-grid decomposition`_).
* The levels and how grids are generated: ``max_eb_depth``, ``max_sim_depth``, ``ref_rat``, ``grid_algorithm``, ``box_sorting``, ``fill_ratio``, ``buffer_size``, ``min_block_size``, ``max_block_size``, ``max_ebis_box``, ``eb_min_block_size`` and ``eb_max_block_size`` (see `Domain decomposition`_ and :ref:`Chap:MeshGeneration`).
* Ghost cells: ``num_ghost``, ``eb_ghost`` and ``lsf_ghost`` (see `Ghost cells`_).
* Multigrid interpolation: ``mg_interp_order``, ``mg_interp_radius`` and ``mg_interp_weight`` (see `Multigrid interpolation`_).
* Cut-cell redistribution: ``srd_order`` and ``srd_target_volfrac`` (see `Cut-cell redistribution`_).
* Interpolation to centroids: ``centroid_interp`` and ``eb_interp`` (see `Interpolation near the EB`_).
* Mirror deposition of particles near the cut cells: ``mirror_band_radius``, ``mirror_cond_tol``, ``mirror_crease_tol``, ``mirror_max_jacobian`` and ``mirror_min_denom``, which normally do not need adjusting.
* Diagnostics: ``verbosity``, and the sub-blocks ``realm`` and ``phase_realm``, which set the verbosity and profiling of the realms (see :ref:`Chap:Realm`).

For users, modifying the behavior of ``AmrMesh`` is comparatively easy.
The most commonly adjusted grid parameters are the specification of the physical domain, the maximum number of AMR levels that are permitted, and how grids are generated.

Coarse-grid decomposition
-------------------------

``mesh.lo_corner`` and ``mesh.hi_corner`` are the physical corners of the simulation domain.
``mesh.coarsest_domain`` is the number of grid cells on the coarsest grid level (i.e., without AMR).
The grid spacing in each direction is the domain length in that direction divided by the number of cells in it.
With polyhedral geometry generation (``driver.geometry_generation`` set to ``"polyhedral"``) the spacing may differ between directions; with the other generators it must be the same, :math:`\Delta x = \Delta y = \Delta z`.
This means that ``mesh.lo_corner``, ``mesh.hi_corner``, and ``mesh.coarsest_domain`` must all be consistently defined. Moreover, it is normally desirable to make ``mesh.coarsest_domain`` a factor of 2 (e.g., 64, 128, 256, etc.), since this permits arbitrarily deep multigrid coarsening.
This is not a requirement, however, although we do note that ``mesh.coarsest_domain`` *must* be divisible by ``mesh.min_block_size``.

Domain decomposition
--------------------

With Cartesian AMR, each grid level is decomposed into grid blocks of constant size, or sizes that potentially vary between some min/max size along each dimension.
In ``chombo-discharge`` this is encapsulated by ``mesh.min_block_size``, which is the smallest grid box that can be generated when meshing the domain.
Likewise, ``mesh.max_block_size`` is the maximum box size that can be produced.
When ``mesh.max_block_size`` is larger than ``mesh.min_block_size`` the grids may contain variable-sized (and anisotropic) boxes, each box being a union of aligned ``mesh.min_block_size`` tiles; see :ref:`Chap:MeshGeneration`.
This is supported by all solvers, including the particle infrastructure.

.. tip::

   Setting ``mesh.min_block_size`` equal to ``mesh.max_block_size`` yields fixed-size boxes. The defaults, 8 and 16, give boxes of 8 to 16 cells per side.

The block sizes must satisfy a few requirements, which are checked at run time:

* ``mesh.min_block_size`` must be a multiple of every refinement ratio in ``mesh.ref_rat`` (so refined boxes coarsen cleanly), which in particular requires ``min_block_size`` :math:`\geq` the refinement ratio.
* ``mesh.max_block_size`` must be greater than or equal to ``mesh.min_block_size`` and an integer multiple of it.
* ``mesh.coarsest_domain`` must be a multiple of ``mesh.min_block_size`` in every direction.

There is no lower bound of 8 on the box sizes; e.g. ``"min_block_size": 4`` with ``"max_block_size": 4`` is permitted (with factor-2 refinement).

The flag ``mesh.max_ebis_box`` indicates essentially the blocking factor when generating the cut-cell information at the start of a simulation.
It may happen for very large simulations that one has to increase the box size (e.g., to 32) in order to trim grid metadata.

``mesh.ref_rat`` determines the refinement ratio between grid levels, and factors of 2 and 4 are supported.
We want to point out that mixed refinement factors are supported.

Two depths bound the grid levels:

* ``mesh.max_eb_depth`` is the finest level the geometry is resolved on.
  The cut-cell geometry is generated down to this level, and geometric refinement (``driver.refine_electrodes`` and ``driver.refine_dielectrics``) reaches at most one level finer.
* ``mesh.max_sim_depth`` is the finest level the simulation may refine to, and equals ``mesh.max_eb_depth`` when set to -1.
  With the polyhedral geometry generator (``driver.geometry_generation`` set to ``"polyhedral"``) it may be finer than ``mesh.max_eb_depth``.
  The geometry of the finer levels is then cut from the resolved levels where a level needs it, and kept for the rest of the run.
  The other generators require ``mesh.max_sim_depth`` to be at most ``mesh.max_eb_depth``.

.. tip::

   If the finer of ``mesh.max_eb_depth`` and ``mesh.max_sim_depth`` is greater than the number of refinement ratios specified in ``mesh.ref_rat``, ``chombo-discharge`` will automatically fill in the remaining refinement ratios (padding with the last entry). I.e., one obtains factor 2 refinement everywhere if ``mesh.ref_rat`` is ``[2]``.

Two gridding algorithms are supported, called Tiled mesh refinement and the classical Berger-Rigoutsos refinement algorithm.
These are discussed in :ref:`Chap:MeshGeneration`, and the user can specify which one to use by setting ``mesh.grid_algorithm`` accordingly.
In general, the tiled algorithm is exceedingly more performant at larger scales.

Ghost cells
-----------

It is normally not necessary to adjust the number of ghost cells in ``chombo-discharge`` simulations since most discretizations require at most 2 ghost cells.
Substantial efforts have been made to avoid increasing the required number of ghost cells.
Regardless, the number of ghost cells can be adjusted by setting ``mesh.num_ghost`` to a specified value.
A companion parameter is ``mesh.eb_ghost``, which specifies the maximum number of ghost cells that are used when computing the cut-cell discretization.

.. warning::
   
   One must always have ``mesh.eb_ghost`` :math:`\geq` ``mesh.num_ghost``, because mesh data with ``num_ghost`` ghost cells is defined on geometry data with ``eb_ghost`` ghost cells; the run stops at setup otherwise.

Finally, it is possible to evaluate implicit functions on the mesh (e.g., for figuring out how far a cell is from a boundary).
It can be useful to include a larger ghost region in these data holders, which is adjusted by ``mesh.lsf_ghost``.

Multigrid interpolation
-----------------------

Multigrid interpolation is done using least squares reconstruction, as discussed in :ref:`Chap:MultigridInterpolation`.
The user can set the order, radius, and least squares weighting for this interpolation by setting ``mesh.mg_interp_order``, ``mesh.mg_interp_radius``, and ``mesh.mg_interp_weight``.
``mesh.mg_interp_radius`` is the number of ghost cells the interpolation fills, so it must be at most ``mesh.num_ghost``; the run stops at setup otherwise.

Cut-cell redistribution
-----------------------

The cut-cell stabilization of explicit updates (see :ref:`Chap:ExplicitDivergence`) is configured through ``AmrMesh``.
The mass redistribution and the non-conservative divergence always use a radius of one cell; the operators accept larger radii, but these are not verified or validated.
The state redistribution is configured by:

* ``mesh.srd_order`` is the reconstruction order of state redistribution, 0 (constant) or 2 (linear, limited).
* ``mesh.srd_target_volfrac`` is the target volume fraction of state redistribution: cut cells with smaller volume fractions are merged with neighbors.

Interpolation near the EB
-------------------------

Most data in ``chombo-discharge`` is cell-centered, although data can be interpolated or extrapolated to cell centroids and EB centroids.
The interpolation type is done by setting ``mesh.centroid_interp`` and ``mesh.eb_interp`` accordingly.
The following options are supported:

#. ``constant`` i.e., use the cell centered value.
#. ``linear``, using bi/tri-linear interpolation.
#. ``taylor``, using the Taylor series evaluated at the cell center.
#. ``lsq``, using a first order unweighted least squares polynomial.
#. ``pwl``, using piecewise linear reconstruction.
#. ``minmod``, using a minmod slope limiter.
#. ``superbee``, using a superbee slope limiter.
#. ``monotonized_central``, using a van Leer slope limiter.

Typically, one can just leave this option at ``minmod``.

Temporaries
-----------

Solvers and time steppers get their temporary mesh data from a pool of temporaries that ``AmrMesh`` keeps for each realm, rather than allocating it on every call or keeping it as class members.
``AmrMesh::fetchScratch`` returns a ``Scratch<T>`` handle, which owns a temporary until the handle is destroyed and then returns it to the pool:

.. code-block:: c++

   Scratch<EBAMRCellData> scratch = m_amr->fetchScratch<EBAMRCellData>(m_realm, m_phase, 1, m_amr->getNumberOfGhostCells());

   DataOps::setValue(scratch, 0.0);

The handle converts to a reference to the data, so it can be passed to functions that take the data by reference.
``fetchScratch`` exists for ``EBAMRCellData``, ``EBAMRFluxData``, ``EBAMRIVData`` and ``EBAMRIFData`` (with a phase), and for ``EBAMRFAB``, ``MFAMRCellData``, ``MFAMRFluxData`` and ``MFAMRIVData`` (without one).
``AmrMesh::fetchLevelScratch`` returns a single level.

The following rules apply:

* The data is uninitialized when it is fetched. A caller that reads a value before writing it, including ghost cells, sets it first.
* The data has exactly the number of components and ghost cells that were asked for.
* A handle is never stored in a class member. Data that must live longer than the function that fetches it is fetched by a caller that spans all of its uses, and passed down by reference.
* References and aliases taken from a handle must not outlive it. A shallow copy of the data that outlives its handle makes the pool abort when the handle is destroyed. Aliases made with ``AmrMesh::alias``, ``EBAMRData::slice`` or ``aliasLevelData`` are not detected.
* The pool is emptied whenever the grids change, so a handle cannot be held across a regrid.

In debug builds every fetched temporary is filled with NaN, which shows reads of values that were never written.
