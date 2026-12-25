.. _Chap:Particles:

Particles
=========

``chombo-discharge`` stores computational particles in a Struct-of-Arrays (SoA) layout.
The source code for the particle functionality resides in :file:`$DISCHARGE_HOME/Source/Particle`.
Particle support contains the following basic features:

* Particle-mesh operations, i.e., deposition and interpolation of particle variables to/from the mesh.
* Particle distribution and remapping with MPI.
* Rudimentary particle output to H5Part files.

Particle support is templated on a small user-defined *payload* struct, so that users can define new particle types that contain a desired set of variables.
The particle position, weight, and bookkeeping IDs are always owned by the container; the payload only adds the *extra* per-particle variables.

.. _Chap:ParticleSoA:

ParticleSoA
-----------

``ParticleSoA<P, Traits>`` is the per-patch Struct-of-Arrays leaf that holds the particles of one grid patch.
Rather than storing an array of particle objects, it stores one contiguous *column* per variable.
The columns fall into two groups:

* **Container-owned columns**, present for every particle type: the position (``SpaceDim`` scalar columns), the ``weight``, and the bookkeeping ``particleID``/``rankID``. These are *not* declared by the user.
* **Payload columns**, supplied by the user as a plain struct ``P`` whose data members become extra columns.

The payload is described by a :doxy:`ParticleTraits <structParticleTraits>` specialization that lists the payload columns as a tuple of member pointers (and, optionally, an ``h5Columns`` subset that restricts which columns are written to HDF5 checkpoints).
A payload holding an energy and a velocity looks like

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

Per-component vectors are declared as individual scalar columns (there is no ``RealVect`` column type); the ``D_DECL`` macro expands to the ``SpaceDim`` components.
The payloads of the library's own particle types, e.g. :doxy:`TracerParticle <structTracerParticle>` and :doxy:`ItoParticle <structItoParticle>`, follow the same pattern.
The empty payload :doxy:`NoPayload <structNoPayload>` is provided for particles that only need position and weight.

The most common ``ParticleSoA<P, Traits>`` member functions are:

* ``size()`` -- the number of particles in the leaf.
* ``position(i)`` / ``setPosition(i, x)`` -- get/set the position of particle ``i``.
* ``weight(i)`` -- reference to the weight of particle ``i``.
* ``get<&P::member>(i)`` -- reference to a payload column entry of particle ``i``.
* ``column<&P::member>()`` -- raw base pointer to a whole payload column.
* ``append(pos, weight)`` or ``append(pos, weight, payload)`` -- add a particle.
* ``remove(i)`` -- delete particle ``i`` (O(1) swap-and-pop; does not preserve order).
* ``gather(i)`` -- assemble particle ``i``'s payload back into a ``P`` value.
* ``swap`` / ``catenate`` -- swap arenas with, or move all particles from, another leaf.

A typical loop over the particles in a leaf uses an integer index and column access:

.. code-block:: c++

   ParticleSoA<MyPayload> leaf;

   for (std::size_t i = 0; i < leaf.size(); i++) {
      const RealVect x = leaf.position(i);
      const Real     w = leaf.weight(i);

      // Access a payload column entry:
      Real& vx = leaf.get<&MyPayload::vx>(i);
   }

.. tip::

   The full API is documented in :doxy:`ParticleSoA <classParticleSoA>`.

Checkpoint and HDF5 export
__________________________

The container-owned position and weight columns are always written to HDF5 checkpoint files.
For particles that do not need to checkpoint all payload columns, the ``ParticleTraits<P>`` specialization may declare an ``h5Columns`` tuple that lists the payload-column subset to export, which reduces the checkpoint file size.

.. _Chap:ParticleContainer:

ParticleContainer
-----------------

The ``ParticleContainer<P, Traits>`` is a template class that

#. Stores computational particles of type ``P`` over an AMR hierarchy (one ``ParticleSoA<P, Traits>`` leaf per grid patch).
#. Provides infrastructure for remapping particles.
#. Provides functionality for getting the particles within a specified grid patch.
#. Provides functionality that is required during regrids.
#. Other types of functionality, like grouping particles into grid cells, and mask/halo particle extraction.

Data structures
---------------

ParticleSoA<P> leaves
_____________________

At the lowest level the particles in one grid patch are stored in a ``ParticleSoA<P, Traits>`` (see :ref:`Chap:ParticleSoA`), which holds the particles column-by-column with no ordering unless the leaf has been cell-sorted.

AMRParticlesSoA<P>
__________________

On each grid level, ``ParticleContainer<P, Traits>`` stores the leaves in a ``LayoutData<ParticleSoA<P, Traits>>`` (one leaf per patch).
The AMR view ``AMRParticlesSoA<P, Traits>`` is a vector of these per-level holders:

.. code-block:: c++

   template <typename P, typename Traits>
   using AMRParticlesSoA = Vector<RefCountedPtr<LayoutData<ParticleSoA<P, Traits>>>>;

Again, the ``Vector`` indicates the AMR level and the ``LayoutData`` is a distributed data holder that holds the leaves on each AMR level.
``AMRParticlesSoA<P, Traits>`` always lives within ``ParticleContainer<P, Traits>`` and is the class member that actually holds the particles.

Basic usage
-----------

Here, we give some examples of basic usage of ``ParticleContainer``.
For the full API, see :doxy:`ParticleContainer <classParticleContainer>`.

Getting the particles
_____________________

To get the per-level holders from a ``ParticleContainer<P, Traits>`` one can call ``getParticles()``, which returns a reference to the ``AMRParticlesSoA<P, Traits>`` holding the particles:

.. code-block:: c++

   ParticleContainer<P> myParticleContainer;

   AMRParticlesSoA<P>& particles = myParticleContainer.getParticles();

Alternatively, one can fetch the distributed leaves of a specified grid level with ``operator[]``:

.. code-block:: c++

   int lvl;
   ParticleContainer<P> myParticleContainer;

   LayoutData<ParticleSoA<P>>& levelParticles = myParticleContainer[lvl];

Iterating over particles
________________________

To do something with the particles in a ``ParticleContainer<P, Traits>``, one iterates over the grid levels and patches, gets the ``ParticleSoA`` leaf for each patch, and loops over the particle indices.

The code bit below shows a typical example of how the particles can be moved, and then remapped onto the correct grid patches and ranks if they fall off their original one.

.. code-block:: c++

   ParticleContainer<P> myParticleContainer;

   // Iterate over grid levels
   for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++){

      // Get the grid on this level.
      const DisjointBoxLayout& dbl = m_amr->getGrids(myParticleContainer.getRealm())[lvl];

      // Iterate over grid patches on this level
      for (DataIterator dit(dbl); dit.ok(); ++dit){

         // Get the SoA leaf in the current patch.
         ParticleSoA<P>& leaf = myParticleContainer[lvl][dit()];

         // Iterate over the particles in the current patch.
         for (std::size_t i = 0; i < leaf.size(); i++){

            // Move the particle
            leaf.setPosition(i, ...);
         }
      }
   }

   // Remap particles onto new patches and ranks (they may have moved off their original ones)
   myParticleContainer.remap();

Sorting particles
-----------------

Sorting by cell
_______________

The particles in a leaf can be sorted by cell by calling ``ParticleContainer<P>::organizeParticlesByCell()``:

.. code-block:: c++

   ParticleContainer<P> myParticleContainer;

   myParticleContainer.organizeParticlesByCell();

This reorders each leaf's columns in place into Fortran (x-fastest) cell order; the particles are not moved into a separate structure.
After the sort, the particles of cell ``c`` occupy the contiguous index range ``[cellStart(c), cellStart(c+1))``.

The relevant ``ParticleSoA<P, Traits>`` query functions are ``isSorted()``, ``numCells()``, ``cellStart(c)``, ``particlesInCell(c)``, and ``cellRange(c)`` (which returns the ``{begin, end}`` index pair).
Iteration over cell-sorted particles visits the cells in Fortran order (matching the CSR cell index) and then the contiguous index range of each cell:

.. code-block:: c++

   ParticleContainer<P> myParticleContainer;
   myParticleContainer.organizeParticlesByCell();

   // Iterate over all AMR levels
   for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++){

      const DisjointBoxLayout& dbl = m_amr->getGrids(myParticleContainer.getRealm())[lvl];

      // Iterate over grid patches on this level
      for (DataIterator dit(dbl); dit.ok(); ++dit){

         const Box       cellBox = dbl[dit()];
         ParticleSoA<P>& leaf    = myParticleContainer[lvl][dit()];

         // Visit cells in Fortran order, matching the CSR cell index.
         std::size_t cellIndex = 0;
         for (BoxIterator bit(cellBox); bit.ok(); ++bit, ++cellIndex){
            const std::pair<std::size_t, std::size_t> range = leaf.cellRange(cellIndex);

            for (std::size_t i = range.first; i < range.second; i++){
               // Do something with particle i in cell bit().
            }
         }
      }
   }

Sorting by patch
________________

To return to patch-ordered particles:

.. code-block:: c++

   ParticleContainer<P> myParticleContainer;

   myParticleContainer.organizeParticlesByPatch();

.. important::

   The CSR cell ranges are only valid while the leaf is sorted.
   ``append`` and ``remove`` invalidate the sort, and ``remap()`` requires patch-ordered particles.

Allocating particles
--------------------

:ref:`Chap:AmrMesh` has a simple function for allocating a ``ParticleContainer<P, Traits>``:

.. code-block:: c++

   template <typename P, typename Traits>
   void
   allocate(ParticleContainer<P, Traits>& a_container, const std::string& a_realm) const;

which will allocate the container on the realm ``a_realm``.

.. _Chap:ParticleMapping:

Particle mapping
----------------

Particles that move off their original grid patch must be remapped in order to ensure that they are assigned to the correct grid.
The remapping function for ``ParticleContainer<P, Traits>`` is ``remap()``, which sends every particle to the patch, level and MPI rank that owns its cell.
It is simply used as follows:

.. code-block:: c++

   ParticleContainer<P> myParticles;

   myParticles.remap();

Remapping preserves the particle IDs, invalidates any cell sort, and drops any ghost particles.

Cells are half-open, so a position exactly on a high domain face maps to a cell outside the domain.
Before a particle is dropped, a position on a domain face, or within :math:`10^{-6}` of a finest-level cell of one, is therefore moved :math:`10^{-6}` of a finest-level cell inside the domain and mapped again.
Particles whose cell is still owned by no patch on any level (off-domain) are dropped and counted.

Finding the patch that owns a position is a constant-time lookup, also when the grids contain variable-sized (anisotropic) boxes (see :ref:`Chap:MeshGeneration`).
The same mapping is available to non-particle code through ``Realm::getLevelAndBox`` (see :ref:`Chap:RealmHashGrid`).

Regridding
----------

As with mesh data, ``ParticleContainer<P, Traits>`` requires storing the old-grid particles before assigning them on the new grids.
This is done as follows:

1. *Before* creating the new grids, each MPI rank caches its current particles by calling ``preRegrid()``.
   This snapshots the particles off their current grids.

2. When ``ParticleContainer<P, Traits>`` regrids, the cached particles are redistributed onto the new layout by calling ``regrid``, which takes the new grids, problem domains, resolutions, refinement ratios, blocking factor, the realm's tile maps, and the new finest level.
   Particle positions and IDs are unchanged; each particle is sent to the patch that owns its cell on the new grids.

In practice the regrid is done by :ref:`Chap:AmrMesh` and the solvers, so user code rarely calls these functions directly.

.. warning::

   One *must* call ``preRegrid`` before the ``regrid``.
   Failure to do so will lead to loss of all particles.

.. _Chap:MaskedParticles:

Masked particles
----------------

``ParticleContainer<P, Traits>`` also supports the concept of *masked particles*, where one can fetch a subset of particles that live only in specified grid cells.
Typically, this "specified region" is the refinement boundary, but the functionality is generic and might prove useful also in other cases.
This functionality is unlikely to be used directly by users of chombo-discharge, but it is nonetheless fruitful to understand the concept in order to more easily fathom how deposition across refinement boundaries proceeds.

When *masked particles* are used, the user provides a boolean mask over the AMR hierarchy and obtains the subset of particles that live in regions where the mask evaluates to true.
This functionality is for example used for some of the particle deposition methods in ``chombo-discharge`` where we deposit particles that live near the refinement boundary with special deposition functions.

To fill the masked particles, ``ParticleContainer<P, Traits>`` has member functions for copying the particles into internal data containers which the user can later fetch:

.. code-block:: c++

   void
   copyMaskParticles(const Vector<RefCountedPtr<LevelData<BaseFab<bool>>>>& a_mask);

The argument ``a_mask`` holds a bool at each cell in the AMR hierarchy.
Particles that live in cells where ``a_mask`` is true will be copied to an internal holder which is retrieved through ``getMaskParticles()``, which returns an ``AMRParticlesSoA<P, Traits>``.
The mask particles are *copied*, and the original particles are left untouched.
After the user is done with the particles, they should be released through ``clearMaskParticles()``.
The variant ``transferMaskParticles`` *moves* the particles instead, and ``returnMaskParticles()`` puts them back where they came from.

An example pseudocode for working with masked particles is given below:

.. code-block:: c++

   AmrMask myMask;
   ParticleContainer<P> myParticles;

   // Copy mask particles
   myParticles.copyMaskParticles(myMask);

   // Do something with the mask particles
   AMRParticlesSoA<P>& maskParticles = myParticles.getMaskParticles();

   // Release the mask particles
   myParticles.clearMaskParticles();

.. _Chap:GhostParticles:

Ghost particles
---------------

``ParticleContainer<P, Traits>`` can populate each patch with a halo of *ghost particles*: transient, non-owned copies of particles that live in an adjacent region and overlap the patch's ghosted/grown box.
Ghosts let per-patch code (e.g. short-range interactions or custom deposition) see the relevant neighbor particles in place.
A copy can come from three directions relative to the receiving patch, and the direction is recorded on each particle:

* **Same level** -- a neighboring patch on the same AMR level (``GhostType::SameLevel``).
* **Coarse-to-fine** -- the next-coarser level (``GhostType::Coarse``).
* **Fine-to-coarse** -- the next-finer level (``GhostType::Fine``).

The copies are appended into the **same** ``ParticleSoA`` leaf as the valid particles and marked in place through the mandatory 1-byte ``GhostType`` column, queried with ``ParticleSoA::isGhost(i)`` (and ``ghost(i)``).
Ghosts are *transient*: they exist only between a ``fillGhostParticles`` and the next ``clearGhostParticles`` / ``remap`` / ``regrid``, and are never routed or counted as owned particles (``getNumberOfValidParticlesLocal()`` excludes them).

:numref:`Fig:ParticleGhost` illustrates the three scatter directions for a single fine patch and its coarse/same-level neighbors.

.. _Fig:ParticleGhost:
.. figure:: /_static/figures/ParticleGhost.png
   :width: 75%
   :align: center

   Ghost-particle scatter directions. A patch collects same-level, coarse-to-fine, and fine-to-coarse ghost copies within a user-selected ghost width.

Ghost masks
___________

The copies are routed by **prebuilt masks** rather than a geometric search at every fill.
For each source cell a mask (:doxy:`ParticleGhostMask <classParticleGhostMask>`) lists the destination patches whose ghost region the cell reaches.
There is one mask per direction, held over the AMR hierarchy as an ``AMRParticleGhostMask`` (see :doxy:`CD_ParticleGhostMask.H <CD__ParticleGhostMask_8H>`).

The masks live on the :ref:`Chap:Realm` and are rebuilt at every regrid.
Downstream code must first *register* the ghost width(s) it needs; only registered widths are built.
The ghost width is a **minimum**, measured in *destination* cells, and is registered with

.. code-block:: c++

   amr->registerParticleGhostMask(realm, width);

The per-direction masks for a registered width are then fetched with

.. code-block:: c++

   const AMRParticleGhostMask& same = amr->getParticleGhostMask(realm, width);
   const AMRParticleGhostMask& c2f  = amr->getParticleGhostMaskCoarToFine(realm, width);
   const AMRParticleGhostMask& f2c  = amr->getParticleGhostMaskFineToCoar(realm, width);

For a direction that should not scatter, pass ``AmrMesh::getTrivialParticleGhostMask()`` (an empty mask).

.. note::

   The coarse-to-fine ghost width is measured in *fine* cells, and only the coarse particles that lie within that width of the fine patch are copied, not every particle in the coarse cells that the width touches.

Filling ghosts
______________

With the three masks in hand, the ghost particles are filled with ``fillGhostParticles``, which takes the same-level, coarse-to-fine and fine-to-coarse masks in that order.
It first clears any existing halo, then copies every valid particle into each destination patch listed by the masks, tagging the copy with its ``GhostType`` as seen from the receiving patch and keeping the source's ``particleID``.
Particle ghost masks do not support periodic domains.
A typical call, having registered ``width`` during ``registerRealms``/setup, is

.. code-block:: c++

   ParticleContainer<P>& particles = ...;

   const AMRParticleGhostMask& same = amr->getParticleGhostMask(realm, width);
   const AMRParticleGhostMask& c2f  = amr->getParticleGhostMaskCoarToFine(realm, width);
   const AMRParticleGhostMask& f2c  = amr->getParticleGhostMaskFineToCoar(realm, width);

   particles.fillGhostParticles(same, c2f, f2c);   // pass getTrivialParticleGhostMask() to skip a direction

The halo can be dropped at any time with ``clearGhostParticles()``, and the ghosts of a single direction with ``clearGhostParticles(GhostType)``.

.. tip::

   The full ghost/mask API is documented in :doxy:`ParticleContainer <classParticleContainer>` and :doxy:`AmrMesh <classAmrMesh>`.

.. _Chap:ParticleEB:

Boundary interaction
--------------------

``ParticleContainer<P, Traits>`` is EB-agnostic and has no information about the embedded boundary and only partial information about the domain boundary.
This means the following:

#. Particles remap just as if the embedded boundary was not there.
#. Particles that completely fall off the domain are deleted when calling the remapping function.

Interaction with the EB is done via the implicit function or discrete information, as well as modifications in the interpolation and deposition steps.

Signed distance function
________________________

When signed distance functions are used, one can always query how far a particle is from a boundary:

.. code-block:: c++

   ParticleSoA<P>& leaf;
   BaseIF          distanceFunction;

   for (std::size_t i = 0; i < leaf.size(); i++){
      const RealVect pos = leaf.position(i);

      const Real distanceToBoundary = distanceFunction.value(pos);
   }

If the particle is inside the EB then the signed distance function will be positive, and the particle can then be removed from the simulation.
The distance function can also be used to detect collisions between particles and the EB.
E.g, the intersection point can be computed and the particle can be deposited on the boundary, or bounced off it.
See :ref:`Chap:AmrMesh` for details on how to obtain the distance function.

Domain edges
____________

By default, the ``ParticleContainer`` remapping function will discard particles that fall outside of the domain.
Particles on a domain face, or within roundoff of one, are kept and moved just inside the domain (see :ref:`Chap:ParticleContainer`).
The user can also check if this happens by checking if the particle position is outside the computational domain:

.. code-block:: c++

   const RealVect pos    = leaf.position(i);
   const RealVect probLo = m_amr->getProbLo();
   const RealVect probHi = m_amr->getProbHi();

   bool outside = false;
   for (int dir = 0; dir < SpaceDim; dir++) {
      if(pos[dir] < probLo[dir] || pos[dir] > probHi[dir]) {
         outside = true;
      }
   }

.. _Chap:ParticleIntersection:

Particle intersection
_____________________

It is occasionally useful to catch particles that hit an EB or crossed a domain side.
Provided that the payload stores the *previous* position of the particle (one scalar column per component), one can compute the intersection point between the particle trajectory and the EB or domain sides.
:ref:`Chap:AmrMesh` supports two methods for computing this

* Using a bisection algorithm with a user-specified step.
* Using a ray-casting algorithm.

These algorithms differ in the sense that the bisection approach will check for a particle crossing between two positions :math:`\mathbf{x}_0` and :math:`\mathbf{x}_1` using a pre-defined tolerance.
The ray-casting algorithm will check if the particle can move from :math:`\mathbf{x}_0` towards :math:`\mathbf{x}_1` by using a variable step along the particle trajectory.
This step is selected from the signed distance from the particle position to the EB such that it uses a large step if the particle is far away from the EB.
Conversely, if the particle is close to the EB a small step will be used.

The algorithms that intersect the particles are part of :ref:`Chap:AmrMesh`, as ``AmrMesh::intersectParticlesRaycastIF`` and ``AmrMesh::intersectParticlesBisectIF``.
The ray-casting variant has the signature

.. code-block:: c++

   template <auto... OldPosition, typename P, typename Traits>
   void
   intersectParticlesRaycastIF(ParticleContainer<P, Traits>&                                    a_activeParticles,
                               ParticleContainer<P, Traits>&                                    a_ebParticles,
                               ParticleContainer<P, Traits>&                                    a_domainParticles,
                               const phase::which_phase                                         a_phase,
                               const Real                                                       a_tolerance,
                               const bool                                                       a_deleteParticles,
                               const std::function<void(ParticleSoA<P, Traits>&, std::size_t)>& a_nonDeletionModifier) const noexcept;

The container-owned position holds the trajectory end point, while the start point is read from the payload columns selected by the ``OldPosition`` member-pointer pack (``SpaceDim`` members, one per component).
The intersected particles are put into the EB-intersected particles (``a_ebParticles``) and domain-intersected particles (``a_domainParticles``).
A domain-intersected particle is placed at the point where its trajectory crosses the domain side, moved :math:`10^{-6}` of a cell inside the domain so that it stays in the boundary cell it left through.
The user can choose whether or not to remove intersected particles from ``a_activeParticles`` by adjusting ``a_deleteParticles``.
The final argument lets the user supply a callback ``(ParticleSoA&, std::size_t)`` that modifies particles that were intersected but not deleted (for example to flag the original particle via a payload column).

Both the bisection and ray-casting algorithm have weaknesses.
The bisection algorithm requires a user-supplied step in order to operate efficiently, while the ray-casting algorithm is very slow when the particle is close to the EB and moves tangentially along it.

.. tip::

   ``AmrMesh`` also stores the implicit function on the mesh, which could also be used to resolve particle collisions with the EB/domain.

.. _Chap:ParticleMesh:

Particle-mesh
-------------

Particle-mesh operations are required when particles interact with the mesh and vice-versa.
There are two main operations involved:

#. *Deposition*, where particle properties are transferred to the mesh.
#. *Interpolation*, where mesh properties are transferred to the particles.

Particle deposition
___________________

To deposit the particle weight on the mesh, the user can call ``AmrMesh::depositWeight``:

.. code-block:: c++

   template <typename P, typename Traits>
   void
   depositWeight(EBAMRCellData&                      a_meshData,
                 const std::string&                  a_realm,
                 const phase::which_phase&           a_phase,
                 const ParticleContainer<P, Traits>& a_particles,
                 const DepositionType                a_depositionType,
                 const CoarseFineDeposition          a_coarseFineDeposition,
                 const IrregularDeposition           a_irregularDeposition);

The input arguments are the output mesh data holder (must have exactly one component), the realm and phase where the particles live, the SoA particle container (``a_particles``), the deposition method, the coarse-fine handling, and the cut-cell strategy.
The input argument ``a_depositionType`` indicates the deposition method, while ``a_coarseFineDeposition`` selects deposition modifications near refinement boundaries.
These are discussed below, and the last argument is discussed in :ref:`Chap:IrregularDeposition`.

To deposit a *derived* per-particle quantity (e.g. weight times a payload column), use ``AmrMesh::depositGathered`` with a gatherer callback, or ``AmrMesh::depositParticles<Members...>`` to deposit one or more payload columns directly.
Surface (EB) deposition of the weight column onto an ``EBAMRIVData`` is available through an overload of ``AmrMesh::depositParticles`` that takes the surface data, the realm, the phase and the particle container.

Base deposition
^^^^^^^^^^^^^^^

The base deposition scheme is specified by an enum ``DepositionType`` with valid values:

* ``DepositionType::NGP`` (Nearest grid-point).
* ``DepositionType::CIC`` (Cloud-In-Cell).
* ``DepositionType::TSC`` (Triangle-Shaped Cloud).

``chombo-discharge`` supports all of the above methods, which can be combined with various types of modifications near refinement boundaries.

Coarse-fine deposition
^^^^^^^^^^^^^^^^^^^^^^

The input argument ``a_coarseFineDeposition`` determines how deposition near the coarse-fine boundary is handled.
Refinement boundaries introduce additional complications in the deposition scheme due to

#. Fine-grid particles whose deposition clouds hang over the refinement boundary and onto the coarse level.
#. Coarse-grid particles whose deposition clouds stick underneath the fine-level.

In addition, there can be complications near physical boundaries, such as domain or embedded boundaries.
At a non-periodic domain face, the part of a CIC or TSC cloud that lies outside the domain is deposited into the cell mirrored across the face, so that the deposit conserves the particle's strength.

.. _Fig:ParticleDeposition:
.. figure:: /_static/figures/ParticleDeposition.png
   :width: 75%
   :align: center

   Sketch of deposition schemes near refinement boundaries and cut-cells.

``chombo-discharge`` supports various ways of handling deposition across the refinement boundary.
In all of these methods, the mass on the fine grid particles whose deposition clouds hang over the refinement boundaries is simply added to the coarse grid.
The main modifications to the deposition scheme are performed for the coarse-grid particles that live around the refinement boundary (see :numref:`Fig:HaloMask`).
For the coarse-grid particles the following processes then occur:

.. _Fig:HaloMask:
.. figure:: /_static/figures/HaloMask.png
   :width: 40%
   :align: center

   Example regions containing coarse-grid particles that deposit with custom deposition rules.


The following coarse-fine deposition methods are supported:


* ``CoarseFineDeposition::Interp``
  This method permits the coarse-grid particles to deposit into the region underneath the fine grid.
  The deposited mass that falls underneath the fine grid is then interpolated from the coarse grid to the fine grid.
  For example, see the indicated coarse-grid particle cloud in the left panel :numref:`Fig:ParticleDeposition`.
  While this particle has a width given by the coarse-grid cell size, it will deposit into the coarse grid cells underneath the fine grid.
  The mass that ends up in these cells is interpolated to the fine grid, which in this case will inject mass into two layers of fine-grid cells.

* ``CoarseFineDeposition::Halo``
  This method extracts the coarse-grid particles that live on the refinement boundary and deposit them with their original width on both the coarse and fine levels.
  This is done by first depositing the particles on the coarse level, and then transferring them to the fine level and redepositing them there with the original particle width.
  Taking the left panel in :numref:`Fig:ParticleDeposition` as an example, the green particle will then deposit into the coarse-grid cell as well as the first layer of fine-grid cells.

* ``CoarseFineDeposition::HaloNGP``
  Similar to ``CoarseFineDeposition::Halo`` discussed above, this method also extracts the coarse-grid particles on the coarse side of the refinement boundary.
  However, rather than using the original deposition scheme, these particles are deposited with an NGP scheme.

* ``CoarseFineDeposition::Transition``
  This method minimizes spurious gradients in the density across the refinement boundary.
  This method operates by extracting the coarse-grid particles that live around the refinement zone (within some radius), and *depositing them with the fine-grid particle width*.


.. important::

   Most coarse-fine particle deposition schemes exhibit some artifacts around the refinement boundary, especially when the particle width exceeds the grid cell size (e.g., for TSC).
   The ``CoarseFineDeposition::Transition`` method is the one that we recommend, especially when used with CIC, as it eliminates spurious gradients across the refinement boundary.

``Halo`` and ``Transition`` copy the coarse-grid particles whose clouds reach the fine grid into the fine patches as ghost particles (see :ref:`Chap:GhostParticles`), which deposit there.
The copies go through the realm's coarse-to-fine particle ghost masks, whose widths in fine cells depend on the deposition kernel and the refinement ratio :math:`r`:

* ``Halo``: :math:`r/2` for CIC and :math:`r` for TSC.
* ``Transition``: :math:`r/2 + 1` for CIC and :math:`r + 1` for TSC.

Every width must be smaller than ``mesh.min_block_size``, which is checked when a solver registers its deposition.

.. _Chap:IrregularDeposition:

Cut-cell deposition
^^^^^^^^^^^^^^^^^^^

Deposition divides by :math:`\Delta x^{\mathrm{D}}` and never by the volume fraction :math:`\kappa`, so a cut cell holds :math:`\kappa n` where the fluid solvers hold :math:`n`.
The input argument ``a_irregularDeposition`` selects what, if anything, is done about that, through the enum ``IrregularDeposition``:

* ``IrregularDeposition::Native`` -- deposit as-is, with no cut-cell treatment. :math:`\phi` is then an extended state that runs into the embedded boundary.
* ``IrregularDeposition::NGP`` -- put the particle's entire cloud in its own cell when that cell is cut, so that mass is never deposited into covered grid cells.
  This is motivated by applications that require hard mass conservation.
* ``IrregularDeposition::Mirror`` -- even extension of the density about the embedded boundary, obtained by depositing each particle's cloud *and* the cloud of its image reflected across the boundary.
  Under this option **a cut cell holds** :math:`n`, **not** :math:`\kappa n`, which consumers of :math:`\phi` must take into account.
  Incompatible with ``DepositionType::NGP``.
* ``IrregularDeposition::Redistribute`` -- hybrid divergence, with the cut-cell mass excess :math:`(1-\kappa)` redistributed to the neighboring cells.
* ``IrregularDeposition::RedistributeBlended`` -- as above, but the conservative divergence is first blended with the non-conservative one.

These are mutually exclusive answers to a single question, which is why they are one selector rather than a set of independent flags.
Combining ``Mirror`` with redistribution, for instance, would apply a :math:`1/\kappa` correction to a field that no longer needs one.

Note that cut-cell *interpolation* is a separate and independent question, and remains a boolean.

Particle interpolation
______________________

To interpolate mesh data onto a payload column, the user can call ``AmrMesh::interpolateParticles``:

.. code-block:: c++

   template <auto... Members, typename P, typename Traits>
   void
   interpolateParticles(ParticleContainer<P, Traits>& a_particles,
                        const std::string&            a_realm,
                        const phase::which_phase&     a_phase,
                        const EBAMRCellData&          a_meshField,
                        const DepositionType          a_interpType,
                        const bool                    a_forceIrregNGP) const;

Here, ``a_interpType`` is the interpolation kernel, and ``a_forceIrregNGP`` forces NGP interpolation in cut cells.

The template parameter ``Members`` is a pack of payload member pointers selecting the target column(s): a single scalar column, or ``SpaceDim`` columns for a vector quantity.
For example, to interpolate a vector velocity stored as ``vx``/``vy``/``vz`` payload columns,

.. code-block:: c++

   RefCountedPtr<AmrMesh> amr;

   amr->interpolateParticles<D_DECL(&MyPayload::vx, &MyPayload::vy, &MyPayload::vz)>(...);

The companion ``AmrMesh::interpolateWeight`` interpolates a scalar mesh field onto the container-owned weight column.

.. note::

   If interpolating onto a scalar column, the mesh variable must have exactly one component.
   Likewise, if interpolating a vector quantity (``SpaceDim`` columns), the mesh variable must have ``SpaceDim`` components.

.. _Chap:ParticleVisualization:

Particle visualization
----------------------

.. note::

   Particle visualization is currently a work in progress with limited functionality.

Simple particle visualization can be performed by writing ``H5Part`` compatible files which can be read by VisIt.
This is done through the function ``writeH5Part`` in the :doxy:`DischargeIO <namespaceDischargeIO>` namespace, with the following signature:

.. code-block:: c++

   template <typename P, typename Traits>
   void
   writeH5Part(std::string                         a_filename,
               const ParticleContainer<P, Traits>& a_particles,
               RealVect                            a_shift,
               Real                                a_time) noexcept;

This routine permits particles to be written (in parallel, when using MPI) into a file readable by VisIt.
The container-owned ``id``, position, and ``weight`` are always written automatically.
Which *payload* columns are exported is declared once, per particle type, through an optional ``h5PartColumns`` member of the ``ParticleTraits`` specialization.
This descriptor pairs each dataset name with the payload member pointer(s) it selects, and columns that are not listed (e.g. internal scratch columns) are not written.
For example, the payload of the previous section could declare

.. code-block:: c++

   static constexpr auto h5PartColumns = std::make_tuple(
     H5Part::Scalar{"energy", &MyPayload::energy},
     H5Part::Vector{"v", D_DECL(&MyPayload::vx, &MyPayload::vy, &MyPayload::vz)});

inside its ``ParticleTraits`` specialization (see :doxy:`H5Part <namespaceH5Part>`).

Each ``H5Part::Scalar`` descriptor becomes one dataset; each ``H5Part::Vector`` descriptor is written as ``name-x``/``name-y``/``name-z``.
If a particle type declares no ``h5PartColumns`` (or an empty one), only ``id``, position, and ``weight`` are written.
The argument ``a_shift`` is subtracted from the particle positions in the output file.

.. _Chap:SuperParticles:

Merging and splitting particles
-------------------------------

Often, merging or splitting of particles is required.
``chombo-discharge`` supports several strategies, which fall into two families:

* **Per-cell mergers** operate on one cell at a time and are implemented as factory functions in ``ParticleManagement`` that return a ``ParticleMerger<P, Traits>`` functor.
  Each factory accepts user-supplied lambdas for the particle-type-specific gather, reduce, and scatter steps, so the same algorithm can be reused with any ``ParticleSoA`` payload type.
  These are ``kd_cell`` and ``reinitialize``.
* **Whole-hierarchy mergers** operate collectively across the entire AMR hierarchy rather than one cell at a time.
  All of them are distributed and MPI-safe.
  These are ``kd_patch``, ``kd_amr`` and ``nn_amr``.

In :ref:`Chap:ItoSolver` the merger is selected with the option ``merge_method``, and the options that tune each merger are described in :ref:`Chap:ItoDiffusion`.
The per-cell merger factories are found in :doxy:`CD_ParticleManagement.H <CD__ParticleManagement_8H>`, and the whole-hierarchy mergers in :doxy:`CD_KDParticleMerge.H <CD__KDParticleMerge_8H>` and :doxy:`CD_NearestNeighborParticleMerge.H <CD__NearestNeighborParticleMerge_8H>`.

The recommended pattern for the per-cell family is to cell-sort the leaf, extract a cell's particles into a small scratch ``ParticleSoA`` with ``ParticleSoA::extractCell``, merge/split them, append the result to an output ``ParticleSoA``, and finally replace the leaf with ``swap``:

.. code-block:: c++

   ParticleSoA<P> scratch;
   ParticleSoA<P> merged;

   for (std::size_t c = 0; c < leaf.numCells(); c++) {
     leaf.extractCell(c, scratch);

     // ... merge/split the particles in scratch ...

     merged.append(scratch);
   }

   leaf.swap(merged);

A complete worked example is ``ItoSolver::makeSuperparticles`` in :doxy:`CD_ItoSolver.cpp <CD__ItoSolver_8cpp>`.

kd-trees
________

Several of the mergers below partition particles using kd-trees.
kd-trees operate by partitioning a set of input primitives into spatially coherent subsets.
At each level in the tree recursion one chooses an axis for partitioning one subset into two new subsets, and the recursion continues until the partitioning is complete.
:numref:`Fig:PartitionKD` shows an example where a set of initial particles are partitioned using such a tree.

.. _Fig:PartitionKD:
.. figure:: /_static/figures/PartitionKD.png
   :width: 90%
   :align: center

   Example of a kd-tree partitioning of particles in a single cell.

The particles in each leaf of the tree can then be merged into new particles, one per leaf.
What distinguishes the kd-based mergers from one another is the rule used to choose each split plane, the rule used to stop the recursion, and whether the tree is built per cell or per patch:

* ``kd_cell`` builds one tree **per cell**. ``stepper.ito.*.kd_partition`` chooses the split rule: ``weight`` splits so the two halves carry as nearly equal *weight* as possible, ``count`` so they hold as nearly equal a particle *count* as possible, and ``hybrid`` takes one then the other by node size.
* ``kd_patch`` and ``kd_amr`` build one tree **per patch**, splitting at the count or weight median and stopping on a live per-cell quota.

.. _kd-tree-merging:

Per-cell kd merging (``kd_cell``)
_________________________________

``ParticleManagement::makeKDCellMerger`` builds a ``ParticleMerger`` functor that partitions the particles of one cell with a kd-tree and reduces each leaf to one particle.
The caller provides three lambdas:

* A *gather* function that packs one SoA slot into a ``ParticleManagement::MergeParticle``, which carries the position and weight plus an opaque payload holding any quantities to be preserved across a merge.
* A *reconcile* function (``BinaryParticleReconcile``) that propagates payload fields to both daughter particles when the median particle is split across a kd boundary.
* A *scatter-leaf* function that receives the ``[first, last)`` range of one leaf and appends exactly one merged particle to the SoA.

Under the ``weight`` partition the tree usually splits particles so that the weights in the two subsets are the same, which creates new particles; the ``count`` partition never does.
When a particle is split, its other payload members are copied into both pieces.
Since the weights in the leaves of the tree then differ by at most one physical particle, the resulting computational particles also have weights that differ by at most one, as shown in :numref:`Fig:SuperKD`.

.. _Fig:SuperKD:
.. figure:: /_static/figures/SuperKD.png
   :width: 75%
   :align: center

   kd-tree partitioning of particles into new particles whose weight differ by at most one.
   Left: Original particles with weights between 1 and 100.
   Right: Merged particles.

``stepper.ito.*.kd_placement`` chooses where the merged particle of a leaf is placed:

* ``centroid`` places it at the weight-averaged position of the leaf, and the energy is weight-averaged likewise.
  The centroid keeps the leaf's mean position and discards its spread, so repeated merges drive the sub-cell distribution onto a regular lattice that is the same in every grid cell.
* ``sample`` places it at one of the leaf's own particles, drawn with probability proportional to weight.
  This preserves the particle distribution, so no lattice forms, and the merged particle can never be placed inside an embedded boundary.
  The center of mass of the leaf is conserved in expectation rather than exactly; the total weight, the per-cell density and the weight equalization are unaffected.
* ``random`` places it at a uniformly random point in the leaf's bounding box, falling back to the centroid in cut cells.
  This also avoids the lattice, but the bounding box of a leaf is not the leaf, so the distribution it draws from is not quite the one the particles came from.

Particle weights need not be integers.

Reinitialization (``reinitialize``)
___________________________________

``ParticleManagement::makeReinitializeMerger`` discards *all* spatial information within a cell and redraws the particle positions, rather than collapsing groups of particles onto their centroids:

.. code-block:: c++

   template <class Context, class P, class Traits = ParticleTraits<P>>
   ParticleMerger<P, Traits>
   makeReinitializeMerger(std::function<std::pair<long long, Context>(const ParticleSoA<P, Traits>&)>      a_aggregate,
                          std::function<void(ParticleSoA<P, Traits>&, const RealVect&, long long, const Context&)> a_emit,
                          std::function<RealVect()>                                                        a_probLo);

The *aggregate* function returns the total number of physical particles in the cell together with a caller-defined context (e.g. the weight-averaged energy).
The physical particles are divided into at most the target number of integer weights that differ by at most one, and *emit* is called once per weight to append a particle at a random position in the cell (cut-cell aware).
The function ``a_probLo`` supplies the lower corner of the domain, and is called at every merge so that it can be created before the mesh is set up.

All output particles share the same aggregated context, so per-particle information (e.g. individual energies) is lost.
This method requires that particle weights are (close to) integers.

.. _nn-pair-merging:

Nearest-neighbor merging (``nn_amr``)
_____________________________________

``nn_amr`` merges each particle in an over-full cell with a spatially close partner rather than with everything in its cell.
It operates collectively across the whole AMR hierarchy, and a particle's nearest neighbor may be owned by another patch or MPI rank: ghost particles (see :ref:`Chap:GhostParticles`) make these visible, and the owners agree on every cross-patch merge so that no particle is merged twice.

Because each pass merges *pairs*, one pass only roughly halves a cell's surplus above the target, so a call repeats the pass until nothing more merges, or until ``nn_max_rounds`` passes have run.
A cell far above the target is therefore not necessarily drained by a single call; in a running simulation the merge relies on being called once per time step, and on particle motion between calls, for further convergence.
Merged particles need globally unique IDs, so the caller supplies an ID allocator (a rank-namespaced counter suffices).

``stepper.ito.*.nn_search`` selects how merge candidates are found:

* ``tree`` (``ParticleManagement::mergeNearestNeighborsTree``) searches one bounding volume hierarchy per patch.
* ``hash`` (``ParticleManagement::mergeNearestNeighborsHash``) searches one uniform spatial hash grid per patch, with the same behavior and options as ``tree``.
* ``onecell`` (``ParticleManagement::mergeNearestNeighborsOneCell``) builds one bounding volume hierarchy per occupied cell, and searches only a particle's own cell and its adjacent cells, so its merge distance is fixed at one cell.

.. important::

   All three backends require a particle ghost mask (width 1 for ``onecell``; width equal to the configured merge distance, or 1, for ``tree``/``hash``), which is only built during a regrid.
   The mask must therefore be registered *before* the grids are (re)built -- registering it late leaves it empty and the neighbor search will not see cross-patch particles.
   ``ItoSolver`` registers the mask unconditionally, so ``"merge_method": "nn_amr"`` works whether it is the per-step method or only the regrid-time one.

In ``ItoSolver`` the behavior is tuned through ``nn_iterate`` (repeat the merges that need no communication within a pass until no more pairs remain), ``nn_fallback`` (how many additional candidate neighbors to consider when the nearest is unavailable), ``nn_max_rounds`` (cap the number of passes a single call may run, so the cost stays bounded), and, for ``tree``/``hash`` only, ``nn_max_cell_dist`` (cap the neighbor search radius in cells).

Whole-patch kd-merges (``kd_patch`` and ``kd_amr``)
___________________________________________________

``kd_patch`` and ``kd_amr`` are distributed, MPI-safe merges that build one kd-tree per patch, with the same tree build and the same per-cell quota; they differ only in how patch boundaries are treated.

The tree splits a patch's particles purely by position and is not snapped to the grid, so particles near a cell face can merge across it.
Each node is bisected along its longest axis at the *count median* while it is larger than the ``kd_partition`` crossover, and at the *weight median* once it is smaller.
Each leaf becomes one merged particle, and a split that would push a cell past the target number of particles is refused.
Groups wider than one cell are not merged, and particles in cells at or below the target are left as they are, so a cell can finish slightly above the target but is never drained by a neighbor's merge.
There are no iteration or fallback options, since the per-cell quota alone governs how far splitting goes.
The options are

* ``stepper.ito.*.kd_partition`` -- the split rule, given as the group size at or below which the split plane switches from the count median to the weight median. ``weight`` and ``count`` are the two limits of that rule; ``hybrid`` puts the crossover at ``stepper.ito.*.kd_hybrid_leaf_dx`` cell widths.
* ``stepper.ito.*.split_placement`` -- where the pieces of a split particle go: at the parent (``center``), jittered by the local interparticle spacing (``jitter``), or uniformly in the owning cell (``cell``). ``center`` leaves the pieces co-located, which costs distinct positions without costing weight uniformity.
* ``stepper.ito.*.kd_placement`` -- where each group's merged particle is placed: at the group's weighted ``centroid``, at a weight-proportional ``sample`` of its own members, or at a ``random`` point in its bounding box. Because these groups are not snapped to the grid, any of the three (the centroid included) may put the particle in a different cell from the one the per-cell quota counted the group in.

Patch-local merging (``kd_patch``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``kd_patch`` (``ParticleManagement::mergeKDPatch``) merges every group within one patch immediately, with no communication.
Each patch therefore reduces only the particles it owns.
This is cheaper than ``kd_amr``, at the cost of no coordination across a patch boundary: a cell straddled by two patches is reduced by each of them independently.

.. warning::

   The caller must *not* fill a ghost halo before calling ``kd_patch``.
   A ghost particle reaching the merge would be merged locally while its true owner merges it too, double-counting its weight.

.. _kd-tree-carve-merging:

Carved patch boundaries (``"kd_amr_boundary": "carve"``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

With ``"kd_amr_boundary": "carve"`` (``ParticleManagement::mergeKDCarve``), each patch builds its tree over its own particles *plus* its ghost particles.
Groups that are not exposed to any neighboring patch or level merge immediately, with no communication.
Groups at a patch boundary compete for their particles with the groups of the neighboring patches, and each contested particle goes to the tightest group.
This is resolved in a fixed number of exchanges with the direct neighbors, not in an iterative loop.

Nearest-neighbor skin (``"kd_amr_boundary": "nn"``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

With ``"kd_amr_boundary": "nn"``, every group that holds no ghost particle is merged immediately (``ParticleManagement::mergeKDInterior``), with no communication.
The remainder -- the *skin* of groups that hold a ghost, plus groups too wide to merge -- is then drained by the nearest-neighbor pair merge with the ``onecell`` search (see :ref:`above <nn-pair-merging>`), and under-full cells are brought up to the target in the usual way.
The two stages share one per-cell budget.
Because a skin particle never merges with an interior result, a cell can finish one particle above the target.
This option is tuned by ``nn_iterate``, ``nn_fallback`` and ``nn_max_rounds``, shared with ``nn_amr``; ``nn_max_cell_dist`` does not apply.

.. important::

   ``kd_amr`` requires a width-1 particle ghost mask with either boundary treatment, registered unconditionally by ``ItoSolver`` (the same requirement and registration timing as ``nn_amr`` -- see above).
