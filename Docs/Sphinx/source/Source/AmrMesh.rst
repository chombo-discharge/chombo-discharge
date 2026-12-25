.. _Chap:AmrMesh:

AmrMesh
=======

``AmrMesh`` holds the AMR and cut-cell infrastructure of a simulation.
It

#. generates the grids from the cell tags, and assigns their boxes to MPI ranks,
#. holds the cut-cell geometry on the grids,
#. keeps one :ref:`Chap:Realm` per registered realm name, each with the same boxes but its own rank assignment,
#. builds the registered operators of each realm: ghost-cell interpolation, coarsening, coarse-to-fine interpolation, interpolation to centroids, cut-cell redistribution, gradients, particle-mesh operators and more,
#. allocates mesh data (cell, face and EB centered) and particle containers on a realm, and lends out temporaries (see `Temporaries`_).

``AmrMesh`` does not discretize equations; that is left to the solvers.
Some of its operators do have a discretization, e.g. the gradient with its least squares stencils near the embedded boundary, but they are generic operations on mesh and particle data.

``AmrMesh`` is built by the executable from the ``mesh`` block of the case file (see :ref:`Chap:Driver`), and is handed to the time stepper, the solvers and the cell tagger, which reach the grids and operators only through it.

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

The options most often adjusted are the physical domain, the number of levels, and how grids are generated.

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
* ``mesh.min_block_size`` must be larger than ``mesh.num_ghost``.

There is no lower bound of 8 on the box sizes; e.g. ``"min_block_size": 4`` with ``"max_block_size": 4`` is permitted (with factor-2 refinement).

The cut-cell geometry is generated on grids of its own.
With the polyhedral generator their boxes are set by ``mesh.eb_min_block_size`` and ``mesh.eb_max_block_size``; with the ``chombo`` and ``chombo-discharge`` generators ``mesh.max_ebis_box`` is the largest such box.
Very large simulations may need larger geometry boxes to trim the geometry metadata.

``mesh.ref_rat`` lists the refinement ratio between each level and the next finer one; ratios of 2 and 4 are supported, and may be mixed.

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
These are discussed in :ref:`Chap:MeshGeneration`, and ``mesh.grid_algorithm`` (``tiled``, the default, or ``br``) chooses between them.
The tiled algorithm is much faster at large scales.
After the boxes are made, they are ordered by ``mesh.box_sorting`` (a Morton curve by default) and assigned to ranks by their number of cells; a time stepper can reassign them per realm (see :ref:`Chap:TimeStepper`).

Ghost cells
-----------

The discretizations need at most 2 ghost cells, the default of ``mesh.num_ghost``, so it rarely needs adjusting.
``mesh.eb_ghost`` is the number of ghost cells of the cut-cell geometry data, which the cut-cell stencils reach into.

.. warning::
   
   One must always have ``mesh.eb_ghost`` :math:`\geq` ``mesh.num_ghost``, because mesh data with ``num_ghost`` ghost cells is defined on geometry data with ``eb_ghost`` ghost cells; the run stops at setup otherwise.

``mesh.lsf_ghost`` is the number of ghost cells of the level-set (distance) data that ``AmrMesh`` evaluates on the mesh.

Multigrid interpolation
-----------------------

Ghost cells across refinement boundaries in the multigrid solvers are filled by least squares reconstruction, see :ref:`Chap:MultigridInterpolation`.
``mesh.mg_interp_order``, ``mesh.mg_interp_radius`` and ``mesh.mg_interp_weight`` set its order, radius and weighting.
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

Most data is cell-centered, and is interpolated to the cut-cell centroids for plot files (``mesh.centroid_interp``) and to the EB centroids for boundary fluxes (``mesh.eb_interp``).
Both take one of

#. ``constant`` i.e., use the cell centered value.
#. ``linear``, using bi/tri-linear interpolation.
#. ``taylor``, using the Taylor series evaluated at the cell center.
#. ``lsq``, using a first order unweighted least squares polynomial.
#. ``pwl``, using piecewise linear reconstruction.
#. ``minmod``, using a minmod slope limiter.
#. ``superbee``, using a superbee slope limiter.
#. ``monotonized_central``, using a van Leer slope limiter.

The default, ``minmod``, rarely needs changing.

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
