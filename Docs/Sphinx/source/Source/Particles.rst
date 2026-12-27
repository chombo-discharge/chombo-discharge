.. _Chap:Particles:

Particles
=========

``chombo-discharge`` stores computational particles over the AMR hierarchy in a Struct-of-Arrays layout, and provides MPI remapping, ghost particles, particle-mesh operations with cut-cell and refinement-boundary treatment, boundary intersection, superparticle merging, and H5Part output.
The code is in :file:`Source/Particle`.
The particle solvers (:ref:`Chap:ItoSolver`, :ref:`Chap:TracerParticles`, :ref:`Chap:MonteCarloRTE`) are built on it.

.. _Chap:ParticleSoA:

ParticleSoA
-----------

:doxy:`ParticleSoA\<P\> <classParticleSoA>` holds the particles of one grid patch as one contiguous column per variable.
Every particle has the container-owned columns position, ``weight``, the identifiers ``particleID``/``rankID``, and a ghost flag.
The particle type adds *payload* columns through a plain struct ``P`` and a :doxy:`ParticleTraits <structParticleTraits>` specialization that lists them:

.. code-block:: c++

   struct MyPayload
   {
     ParticleReal energy = 0.0;
     ParticleReal vx     = 0.0;
     ParticleReal vy     = 0.0;
   #if CH_SPACEDIM == 3
     ParticleReal vz = 0.0;
   #endif
   };

   template <>
   struct ParticleTraits<MyPayload>
   {
     static constexpr auto columns = std::make_tuple(&MyPayload::energy,
                                                     D_DECL(&MyPayload::vx, &MyPayload::vy, &MyPayload::vz));
   };

Vectors are stored as one scalar column per component.
The traits can also list ``h5Columns``, the payload columns written to checkpoints (position and weight always are), and ``h5PartColumns``, those written to H5Part files.
Particles are addressed by index: ``position(i)``, ``setPosition(i, x)``, ``weight(i)``, ``get<&P::member>(i)``, and ``column<&P::member>()`` for a whole column; ``append`` adds a particle and ``remove(i)`` deletes one by swapping in the last.
:doxy:`ItoParticle <structItoParticle>`, :doxy:`TracerParticle <structTracerParticle>` and :doxy:`NoPayload <structNoPayload>` (position and weight only) are payloads of this kind.

A leaf can be sorted by cell (``organizeParticlesByCell``), after which the particles of each cell occupy a contiguous index range (``cellRange``), and back by patch (``organizeParticlesByPatch``).
Adding or removing particles invalidates the sort, and remapping requires patch order.

.. _Chap:ParticleContainer:

ParticleContainer
-----------------

:doxy:`ParticleContainer\<P\> <classParticleContainer>` holds one ``ParticleSoA`` per patch on every level of a realm, ``Vector<RefCountedPtr<LayoutData<ParticleSoA<P>>>>``, allocated with ``AmrMesh::allocate``.
User code loops over levels, patches and particle indices:

.. code-block:: c++

   for (int lvl = 0; lvl <= amr->getFinestLevel(); lvl++) {
     const DisjointBoxLayout& dbl = amr->getGrids(particles.getRealm())[lvl];
     const DataIterator&      dit = dbl.dataIterator();

   #pragma omp parallel for schedule(runtime)
     for (int mybox = 0; mybox < dit.size(); mybox++) {
       ParticleSoA<P>& leaf = particles[lvl][dit[mybox]];

       for (std::size_t i = 0; i < leaf.size(); i++) {
         leaf.setPosition(i, leaf.position(i) + dt * velocity(i));
       }
     }
   }

   particles.remap();

.. _Chap:ParticleMapping:

Remapping and regridding
________________________

``remap()`` sends every particle to the patch, level and rank that owns its cell, keeping its identifiers, and drops ghost particles and any cell sort.
The owner is found with a constant-time lookup, also on grids of variable-sized boxes (the same lookup is ``Realm::getLevelAndBox``, see :ref:`Chap:RealmHashGrid`).
Cells are half-open, so a particle on a high domain face, or within :math:`10^{-6}` of a finest cell of any domain face, is moved :math:`10^{-6}` of a finest cell into the domain first; particles still outside the domain are dropped and counted.
The container knows nothing about the embedded boundary: particles inside it are remapped like any other.

On a regrid, ``preRegrid()`` caches the particles before the grids change, and ``regrid(...)`` distributes them over the new grids; the solvers and :ref:`Chap:AmrMesh` do this.

.. _Chap:MaskedParticles:

Masked particles
________________

``copyMaskParticles(mask)`` copies the particles in the cells where a boolean mask over the hierarchy is true into a separate holder (``getMaskParticles()``, released with ``clearMaskParticles()``); ``transferMaskParticles`` moves them instead.

.. _Chap:GhostParticles:

Ghost particles
---------------

``fillGhostParticles`` appends to each patch transient copies of the particles that lie within a given width of it, from three directions, recorded in each copy's ghost flag (``isGhost(i)``, ``ghost(i)``):

* ``GhostType::SameLevel``: neighboring patches on the same level.
* ``GhostType::Coarse``: the next coarser level.
* ``GhostType::Fine``: the next finer level.

.. _Fig:ParticleGhost:
.. figure:: /_static/figures/ParticleGhost.png
   :width: 75%
   :align: center

   Ghost-particle directions. A patch collects same-level, coarse-to-fine, and fine-to-coarse ghost copies within a ghost width.

Ghosts keep their source's identifiers, are not counted as owned particles, and are dropped by ``clearGhostParticles``, ``remap`` and ``regrid``.
The copies are routed by prebuilt masks (:doxy:`ParticleGhostMask <classParticleGhostMask>`) that list, for each source cell, the patches whose ghost region it reaches.
The masks are built by the realm at every regrid, for each width that was registered before the grids were built (``AmrMesh::registerParticleGhostMask``), and fetched with ``getParticleGhostMask``, ``getParticleGhostMaskCoarToFine`` and ``getParticleGhostMaskFineToCoar``; ``getTrivialParticleGhostMask`` skips a direction.
Widths are minimums in destination cells, and the coarse-to-fine copies are only the coarse particles within that width of the fine patch.

.. warning::

   Particle ghost masks do not wrap around periodic boundaries.

.. _Chap:ParticleEB:

Boundaries
----------

The embedded boundary is seen through the implicit function, which is negative in the fluid and, for a signed distance function, gives the distance to the boundary.

.. _Chap:ParticleIntersection:

Particle intersection
_____________________

If the payload stores the previous position, ``AmrMesh::intersectParticlesBisectIF`` and ``AmrMesh::intersectParticlesRaycastIF`` find the particles whose path crossed the EB or a domain side, and move or copy them to separate EB and domain containers:

* Bisection checks the sign of the implicit function at a fixed step along the path. The step must be smaller than the thinnest body.
* Ray casting steps along the path by the distance to the boundary. It needs an implicit function that never overstates the distance, and is slow for particles that move tangentially close to the boundary.

An EB-intersected particle is placed at the intersection point.
A domain-intersected particle is placed where its path crosses the side, :math:`10^{-6}` of a cell inside the domain, so that it stays in the boundary cell it left through.

.. _Chap:ParticleMesh:

Particle-mesh operations
------------------------

Deposition transfers particle quantities to the mesh, and interpolation transfers mesh fields to the particles.
``AmrMesh::depositWeight`` deposits the weights, ``AmrMesh::depositParticles<Members...>`` payload columns, and ``AmrMesh::depositGathered`` any per-particle quantity given by a callable; ``AmrMesh::interpolateParticles<Members...>`` interpolates a mesh field to one payload column, or ``SpaceDim`` columns for a vector field, and ``interpolateWeight`` to the weights.
There is also deposition onto the EB, for surface densities.
Each deposition takes a kernel, a refinement-boundary treatment, and a cut-cell treatment, which the particle solvers expose as the options ``deposition``, ``deposition_cf`` and ``deposition_irreg``.

Kernels
_______

``DepositionType`` is ``NGP`` (nearest grid point), ``CIC`` (cloud-in-cell, width one cell) or ``TSC`` (triangle-shaped cloud, width two cells).
Interpolation uses the same kernel, optionally forced to NGP in cut cells so that no covered cell enters.
At a non-periodic domain face, the part of a cloud outside the domain is deposited in the cell mirrored across the face, so that no mass is lost.

Refinement boundaries
_____________________

Fine particles whose clouds reach over a refinement boundary add that part to the coarse level.
Coarse particles near a refinement boundary (:numref:`Fig:HaloMask`) are treated as selected by ``CoarseFineDeposition``:

* ``Interp``: they deposit on the coarse level, also under the fine grid, and the part under the fine grid is interpolated to it.
* ``Halo``: they deposit with their coarse width on the coarse level and again on the fine level.
* ``HaloNGP``: as ``Halo``, but with NGP on the fine level.
* ``Transition``: they deposit on the fine level with the fine-level width, which removes the spurious density gradients that the other methods leave across the boundary. This is the default of the particle solvers.

.. _Fig:ParticleDeposition:
.. figure:: /_static/figures/ParticleDeposition.png
   :width: 75%
   :align: center

   Deposition near refinement boundaries and cut cells.

.. _Fig:HaloMask:
.. figure:: /_static/figures/HaloMask.png
   :width: 40%
   :align: center

   Regions of coarse-grid particles that deposit with refinement-boundary rules.

``Halo`` and ``Transition`` copy these coarse particles into the fine patches as ghost particles, through coarse-to-fine masks of width :math:`r/2` (``Halo``, CIC), :math:`r` (``Halo``, TSC), :math:`r/2+1` (``Transition``, CIC) or :math:`r+1` (``Transition``, TSC) fine cells, for refinement ratio :math:`r`.
Every width must be smaller than ``mesh.min_block_size``, and neither works on periodic domains; the run stops otherwise.

.. _Chap:IrregularDeposition:

Cut cells
_________

Deposition divides by the cell volume :math:`\Delta V` and never by the volume fraction :math:`\kappa`, so a cut cell holds :math:`\kappa n` where the fluid solvers hold :math:`n`.
``IrregularDeposition`` selects what is done about it:

* ``Native``: nothing. The cut cell holds :math:`\kappa n`, and mass can land in covered cells.
* ``NGP``: a particle in a cut cell puts its whole cloud in its own cell, so no mass lands in covered cells.
* ``Mirror``: each particle deposits its cloud and the cloud of its image reflected across a local quadratic fit of the boundary, which extends the density evenly about the boundary. A cut cell then holds :math:`n`, not :math:`\kappa n`. Not with the NGP kernel.
* ``Redistribute``: the cut-cell excess is redistributed to the neighbors as in the hybrid divergence of :ref:`Chap:ExplicitDivergence`.
* ``RedistributeBlended``: as ``Redistribute``, with the conservative deposit first blended with a non-conservative one.

These are alternatives: mirroring and redistribution would correct the same :math:`\kappa` twice.

.. _Chap:ParticleVisualization:

Particle output
---------------

``DischargeIO::writeH5Part`` (see :doxy:`DischargeIO <namespaceDischargeIO>`) writes a container, in parallel, to an H5Part file that VisIt reads.
It writes the identifier, position and weight of every particle, and the payload columns listed in the ``h5PartColumns`` of the particle traits (see :doxy:`H5Part <namespaceH5Part>`):

.. code-block:: c++

   static constexpr auto h5PartColumns = std::make_tuple(
     H5Part::Scalar{"energy", &MyPayload::energy},
     H5Part::Vector{"v", D_DECL(&MyPayload::vx, &MyPayload::vy, &MyPayload::vz)});

A vector is written as ``v-x``, ``v-y`` and ``v-z``.

.. _Chap:SuperParticles:

Merging and splitting particles
-------------------------------

Merging replaces the computational particles of a region by fewer, heavier ones, and splitting does the reverse, towards a target number per cell.
The total weight is always conserved.
In :ref:`Chap:ItoSolver` the algorithm is ``merge_method``; the per-cell mergers are in :doxy:`CD_ParticleManagement.H <CD__ParticleManagement_8H>`, and the distributed ones in :doxy:`CD_KDParticleMerge.H <CD__KDParticleMerge_8H>` and :doxy:`CD_NearestNeighborParticleMerge.H <CD__NearestNeighborParticleMerge_8H>`.

* Per-cell mergers (``kd_cell``, ``reinitialize``, ``external``) work on the particles of one cell at a time, after a cell sort.
* Distributed mergers (``kd_patch``, ``kd_amr``, ``nn_amr``) work over whole patches and can merge particles across cell faces; ``kd_amr`` and ``nn_amr`` also across patch and rank boundaries, through ghost particles.

kd-tree merging
_______________

A kd tree splits a set of particles in two along one axis, recursively, and each leaf of the tree becomes one particle (:numref:`Fig:PartitionKD`).

.. _Fig:PartitionKD:
.. figure:: /_static/figures/PartitionKD.png
   :width: 90%
   :align: center

   kd-tree partitioning of the particles in a cell.

``kd_cell`` builds one tree per cell with as many leaves as the target, which keeps the weight of every cell exactly.
``kd_patch`` and ``kd_amr`` build one tree per patch, bisecting each node along its longest axis, and stop splitting a node when that would put more leaves in a cell than the target; leaves are not snapped to the grid and may straddle a cell face, and groups wider than one cell are not merged.
``kd_patch`` merges each patch independently, with no communication (and must not see ghost particles).
``kd_amr`` resolves leaves that reach particles of other patches either by ``carve`` (each contested particle goes to the tightest competing leaf, in a fixed number of exchanges) or ``nn`` (the contested remainder is merged with the nearest-neighbor pair merge below).

``kd_partition`` is the split rule:

* ``weight``: halves of equal weight. The per-cell tree divides a particle across the split when needed, so all merged weights differ by at most one physical particle (:numref:`Fig:SuperKD`); the patch trees never divide particles.
* ``count`` (default): halves of equal particle count. No particle is divided, but the merged weights become uneven under repeated merging.
* ``hybrid``: count while a node is wider than ``kd_hybrid_leaf_dx`` cells, weight below, which suits the patch trees.
* ``weight_capped``: ``weight``, with particles heavier than a leaf's target weight divided first. Not with ``kd_amr``.

.. _Fig:SuperKD:
.. figure:: /_static/figures/SuperKD.png
   :width: 75%
   :align: center

   Merging with the weight partition. Left: particles with weights between 1 and 100. Right: merged particles, whose weights differ by at most one.

``kd_placement`` is where a leaf's particle goes:

* ``centroid``: the weighted center of mass, which it conserves exactly. Repeated merging contracts the particles onto a regular sub-cell lattice, the same in every cell.
* ``sample`` (default): one of the leaf's particles, drawn by weight. This preserves the distribution, conserves the center of mass in expectation, and never places a particle inside the EB.
* ``random``: uniform in the leaf's bounding box (centroid in cut cells).

``split_placement`` is where the pieces of a divided particle go: at the parent (``center``), spread by the local interparticle spacing (``jitter``, default), or uniform in the parent's cell (``cell``).
All keep the pieces in the parent's cell, and fall back to ``center`` in cut cells.
With ``center``, the positions of a cell collapse onto fewer distinct points over repeated merges, which ``jitter`` avoids.

.. _nn-pair-merging:

Nearest-neighbor merging
________________________

``nn_amr`` merges each particle of an over-full cell with its nearest neighbor, also across patches and ranks (the owners agree on every cross-patch merge), into a particle at the pair's weighted centroid.
One round only roughly halves the surplus, so rounds repeat until no pair merges or ``nn_max_rounds`` rounds have run; a cell far above the target can take several time steps to drain.
Under-full cells are then filled by splitting their heaviest particle in two (integer weights stay integer).
``nn_search`` selects the neighbor search: a tree (``tree``) or hash grid (``hash``) per patch, bounded by ``nn_max_cell_dist`` cells, or only the particle's own and adjacent cells (``onecell``).
``nn_iterate`` repeats the local merges within a round, and ``nn_fallback`` is the number of further candidates tried when the nearest is taken.
These methods need a particle ghost mask, which ``ItoSolver`` registers before the grids are built.

Reinitialization
________________

``reinitialize`` replaces the particles of a cell by at most the target number of particles with integer weights differing by at most one, at random positions in the cell (cut-cell aware), sharing the cell's aggregated properties (e.g. the mean energy).
It discards all sub-cell information and requires integer weights.
