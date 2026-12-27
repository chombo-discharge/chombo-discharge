.. _Chap:MeshData:

Mesh data
=========

Mesh data on an AMR hierarchy is held in ``EBAMRData<T>``, which holds a ``T`` on every box of every level, together with the name of the :ref:`Chap:Realm` it is defined on.
Internally it is a ``Vector<RefCountedPtr<LevelData<T>>>``, indexed by level from the coarsest one (see :ref:`Chap:Basics` for ``LevelData``), and indexing an ``EBAMRData`` with a level gives that level's ``LevelData``.
:numref:`Fig:EBAMRData` sketches the layout on two levels.

.. tip::

   Here is the :doxy:`EBAMRData C++ API <classEBAMRData>`.

.. _Fig:EBAMRData:
.. figure:: /_static/figures/PatchBasedAMR.png
   :width: 60%
   :align: center

   Cartesian patch-based refinement showing two grid levels.
   The finer level consists of two patches (red and blue zones), and these zones each have a ghost cell layer 2 cells wide.
   The data lies on top of a coarse-grid data, i.e., data simultaneously exists on both the fine and the coarse levels. 
   This data type is encapsulated by ``EBAMRData<T>``.

Data on a coarser level also exists under the finer levels, where it is normally the coarsened finer data.
The commonly used specializations are

.. code-block:: c++

   typedef EBAMRData<EBCellFAB>       EBAMRCellData; // Cell-centered data on one phase
   typedef EBAMRData<EBFluxFAB>       EBAMRFluxData; // Face-centered data, all directions
   typedef EBAMRData<EBFaceFAB>       EBAMRFaceData; // Face-centered data, one direction
   typedef EBAMRData<BaseIVFAB<Real>> EBAMRIVData;   // Data on the EB centroids of the cut cells
   typedef EBAMRData<DomainFluxIFFAB> EBAMRIFData;   // Fluxes on the domain faces of the cut cells
   typedef EBAMRData<BaseFab<bool>>   EBAMRBool;     // A bool in every cell
   typedef EBAMRData<FArrayBox>       EBAMRFAB;      // Regular-grid data

   typedef EBAMRData<MFCellFAB>       MFAMRCellData; // Cell-centered data on both phases
   typedef EBAMRData<MFFluxFAB>       MFAMRFluxData; // Face-centered data on both phases
   typedef EBAMRData<MFBaseIVFAB>     MFAMRIVData;   // EB-centroid data on both phases

Allocating mesh data
--------------------

Mesh data is allocated through :ref:`Chap:AmrMesh`, on a realm and, for single-phase data, a phase:

.. code-block:: c++

   const int numComps  = 1;
   const int numGhosts = 3;

   EBAMRCellData data;

   m_amr->allocate(data, m_realm, phase::gas, numComps);            // mesh.num_ghost ghost cells
   m_amr->allocate(data, m_realm, phase::gas, numComps, numGhosts); // three ghost cells

Short-lived data should be fetched from the scratch pool instead, see the temporaries section of :ref:`Chap:AmrMesh`.

.. _Chap:MeshIteration:

Iterating over the AMR hierarchy
--------------------------------

Data is visited level by level, and on each level box by box.
Loops over the boxes are OpenMP loops over the boxes that the rank owns:

.. code-block:: c++

   for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
     const DisjointBoxLayout& dbl  = m_amr->getGrids(m_realm)[lvl];
     const EBISLayout&        ebisl = m_amr->getEBISLayout(m_realm, m_phase)[lvl];
     const DataIterator&      dit  = dbl.dataIterator();
     const int                nbox = dit.size();

   #pragma omp parallel for schedule(runtime)
     for (int mybox = 0; mybox < nbox; mybox++) {
       const DataIndex& din = dit[mybox];
       const Box        box = dbl[din];

       EBCellFAB&     patchData   = (*data[lvl])[din];
       BaseFab<Real>& regularData = patchData.getSingleValuedFAB();

       // Visit the cells of the box, see below.
     }
   }

Iterating over cells
--------------------

Within a box, :doxy:`BoxLoops <CD__BoxLoops_8H>` runs a kernel over the cells of a ``Box``, or over the cut cells of a ``VoFIterator``:

.. code-block:: c++

   constexpr int comp = 0;

   auto regularKernel = [&](const IntVect& iv) -> void {
     regularData(iv, comp) = 1.0;
   };

   auto irregularKernel = [&](const VolIndex& vof) -> void {
     patchData(vof, comp) = 1.0;
   };

   VoFIterator vofit(ebisl[din].getIrregIVS(box), ebisl[din].getEBGraph());

   BoxLoops::loop<D_DECL(1, 1, 1)>(box, regularKernel);
   BoxLoops::loop(vofit, irregularKernel);

The template arguments of the box loop are the strides in each direction, as compile-time constants that let the compiler vectorize the loop; ``D_DECL`` keeps the call dimension independent.
Stride 2, e.g. for red-black Gauss-Seidel, is ``BoxLoops::loop<D_DECL(2, 2, 2)>``.
The regular data covers every cell of the box, cut cells included, and the cut cells are then visited separately, since a cut cell can hold more than one volume.

.. _Chap:Coarsening:

Coarsening data
---------------

Coarsening of data implies replacing the coarse-grid data that lies underneath a fine grid by some average of the fine-grid data.
The following coarsening algorithms are available:

* Arithmetic coarsening, in which the coarse-grid value is simply the average of the fine-grid values.
* Conservative coarsening, in which the coarse-grid value is the conservative average of the fine-grid values.
  This implies that the total mass on the coarse-grid cell is identical to the total mass in the fine-grid cells from which one coarsened. 
* Harmonic, in which the coarse-grid value is the harmonic average of the fine-grid cell values.

These functions are available for cell-centered data, cut-cell data, and face-centered data, on a single phase (``EBAMRCellData``, ``EBAMRFluxData``, ``EBAMRIVData``) or on both phases (``MFAMRCellData``, ``MFAMRFluxData``).
:ref:`Chap:AmrMesh` has one function per method, ``arithmeticAverage``, ``conservativeAverage`` and ``harmonicAverage``, and a function ``average`` that takes the method as an argument (``Average::Arithmetic``, ``Average::Conservative`` or ``Average::Harmonic``).
For example, coarsening gas-phase data conservatively over the whole hierarchy is done by

.. code-block:: c++

   m_amr->conservativeAverage(data, m_realm, phase::gas);
   m_amr->average(data, m_realm, phase::gas, Average::Conservative); // Same thing

The cell-centered versions can also coarsen only some of the components.
See the :doxy:`AmrMesh API <classAmrMesh>` for all signatures.

.. _Chap:GhostCells:

Filling ghost cells
-------------------

``AmrMesh::interpGhost`` fills the ghost cells of every level:

#. Ghost cells covered by another box of the same level are copied from it.
#. Ghost cells around the edge of a level are interpolated from the next coarser level alone, with minmod-limited slopes.

.. code-block:: c++

   m_amr->interpGhost(data, m_realm, phase::gas); // EBAMRCellData
   m_amr->interpGhost(mfdata, m_realm);           // MFAMRCellData

A version that fills a single level from the next coarser one also exists.
The multigrid interpolator (see :ref:`Chap:MultigridInterpolation`) is an alternative that fills fewer ghost cells, ``mesh.mg_interp_radius`` layers, by least squares reconstruction.

.. _Chap:CoarseGridInterpolation:

Interpolating from the coarse grid
----------------------------------

When the grids change, the data on the new grids is filled from the old grids where they overlap, and interpolated from the next coarser level elsewhere.
Unlike ghost-cell interpolation, this fills whole boxes.
``AmrMesh::interpToNewGrids`` does this for ``EBAMRCellData``, ``MFAMRCellData`` and ``EBAMRIVData``:

.. code-block:: c++

   m_amr->interpToNewGrids(newData, oldData, phase::gas, lmin, oldFinestLevel, newFinestLevel,
                           EBCoarseToFineInterp::Type::ConservativeMinMod);

The following interpolation methods are available (see :doxy:`EBCoarseToFineInterp <classEBCoarseToFineInterp>`):

* ``Type::PWC``, which is piecewise-constant interpolation where the fine-cell data is filled with the coarse-cell values.
* ``Type::ConservativePWC``, which is a piecewise-constant interpolation that is also conservative (i.e., volume-weighted).
* ``Type::ConservativeMinMod``, which is a conservative interpolation method that uses the minmod limiter.
* ``Type::ConservativeMonotonizedCentral``, which is a conservative interpolation method that uses the van Leer limiter. 
* ``Type::ConservativeSuperbee``, which is a conservative interpolation method that uses the superbee limiter.
  
The solvers typically use ``ConservativeMinMod``.
For ``EBAMRIVData`` only ``PWC`` and ``ConservativePWC`` are supported.

.. _Chap:Gradients:

Computing gradients
-------------------

``AmrMesh::computeGradient`` computes cell-centered gradients with second-order finite differences, see :doxy:`EBGradient <classEBGradient>`.
In regular cells the stencil is the centered difference, as the red and green stencils in :numref:`Fig:EBGradient`, which may reach into coarsened data under a finer level or into ghost cells across a refinement boundary.
In cut cells and next to the domain boundary a one-sided difference is used where a centered one is not available.

Near the EB, a coarse-level stencil can reach into cut cells that are covered by the finer level.
There is no consistent way to coarsen cut-cell data there, so such cells use a least squares reconstruction (see :ref:`Chap:LeastSquares`) over *valid* cells only, on the cell's own level and on the finer level, as the blue stencil in :numref:`Fig:EBGradient`.

.. _Fig:EBGradient:
.. figure:: /_static/figures/EBGradient.png
   :width: 50%
   :align: center

   Example of stencils for computing gradients near embedded boundaries.
   The red stencil shows a regular 5-point stencil for computing the gradient on the coarse side of the refinement boundary; it reaches into the coarsened data beneath the fine level.
   The green stencil shows a similar 5-point stencil on the fine side of the refinement boundary; the stencil reaches over the refinement boundary and into one ghost cell.
   The blue stencil shows a much more complex stencil which is computed using a least squares reconstruction procedure. 

The ghost cells must be filled before the gradient is computed:

.. code-block:: c++

   m_amr->interpGhost(phi, m_realm, phase::gas);
   m_amr->computeGradient(gradPhi, phi, m_realm, phase::gas);

Versions exist for face-centered gradients (``EBAMRFluxData``) and for data on both phases (``MFAMRCellData``).

.. _Chap:CopyingData:

Copying data
------------

``DataOps::copy`` copies data locally, ghost cells included, between holders on the same realm, without communication.
``AmrMesh::copyData`` copies between holders that may be on different realms, with communication:

.. code-block:: c++

   m_amr->copyData(dst, src, Interval(0, 0), Interval(0, 0), CopyStrategy::Valid, CopyStrategy::Valid);

The intervals select the destination and source components.
The two last arguments choose whether the copy goes into, and from, the valid cells only (``CopyStrategy::Valid``) or the ghost cells as well (``CopyStrategy::ValidGhost``).

.. _Chap:DataOps:

DataOps
-------

``DataOps`` is a static class with the common operations on ``EBAMRData<T>``: setting, copying, scaling and incrementing data, products and norms, averaging cell-centered data to faces, and more.
All its arguments must be defined on the same realm.

.. tip::

   For the full ``DataOps`` API, see the :doxy:`DataOps documentation <classDataOps>`.
