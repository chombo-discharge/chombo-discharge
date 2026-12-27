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

The payload is described by a ``ParticleTraits<P>`` specialization that lists the payload columns as a tuple of member pointers (and, optionally, an ``h5Columns`` subset that restricts which columns are written to HDF5 checkpoints).
A representative payload (the tracer-particle velocity + Runge-Kutta scratch) looks like

.. literalinclude:: ../../../../Source/TracerParticles/CD_TracerParticle.H
   :lines: 20-81
   :language: c++

Per-component vectors are declared as individual scalar columns (there is no ``RealVect`` column type); the ``D_DECL`` macro expands to the ``SpaceDim`` components.
The empty payload ``NoPayload`` is provided for particles that only need position and weight.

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

   The ``ParticleSoA`` C++ API is found at `<https://chombo-discharge.github.io/chombo-discharge/doxygen/html/classParticleSoA.html>`_.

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
For the full API, see the ``ParticleContainer`` C++ API `<https://chombo-discharge.github.io/chombo-discharge/doxygen/html/classParticleContainer.html>`_.

Getting the particles
_____________________

To get the per-level holders from a ``ParticleContainer<P, Traits>`` one can call ``getParticles()``:

.. literalinclude:: ../../../../Source/Particle/CD_ParticleContainer.H
   :lines: 320-328
   :language: c++
   :dedent: 2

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

Internally this performs a counting sort of each leaf's columns into Fortran (x-fastest) cell order and builds a compressed-sparse-row (CSR) offset array.
After the sort, the particles of cell ``c`` occupy the contiguous index range ``[cellStart(c), cellStart(c+1))``.
Unlike the AoS-era per-cell containers, the cell-sort does not move the particles into a separate structure -- it merely reorders the SoA columns in place.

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

.. literalinclude:: ../../../../Source/AmrMesh/CD_AmrMesh.H
   :lines: 216-226
   :dedent: 2
   :language: c++

which will allocate the container on the realm ``a_realm``.

.. _Chap:ParticleMapping:

Particle mapping
----------------

Particles that move off their original grid patch must be remapped in order to ensure that they are assigned to the correct grid.
The remapping function for ``ParticleContainer<P, Traits>`` is

.. literalinclude:: ../../../../Source/Particle/CD_ParticleContainer.H
   :lines: 587-597
   :language: c++
   :dedent: 2

This is simply used as follows:

.. code-block::

   ParticleContainer<P> myParticles;

   myParticles.remap();

During remapping, the following steps are performed for each MPI rank:

#. Collect all valid particles from this rank.
#. Map each particle to its destination in the AMR hierarchy (level, grid index, and owning MPI rank).
#. Append the particles that stay on this rank to their destination leaf.
#. Scatter the particles that move to another rank with MPI.
#. Assign the scattered particles on each receiving rank.

Cells are half-open, so a position exactly on a high domain face maps to a cell outside the domain.
Before a particle is dropped, a position on a domain face, or within :math:`10^{-6}` of a finest-level cell of one, is therefore moved :math:`10^{-6}` of a finest-level cell inside the domain and mapped again.
Particles whose cell is still owned by no patch on any level (off-domain) are dropped and counted.

The point-to-patch mapping in step 2 maps the position to a ``min_block_size`` tile by integer division and looks it up in a per-level hash map.
This is :math:`\mathcal{O}(1)` and works also when the grids contain variable-sized (anisotropic) boxes (see :ref:`Chap:MeshGeneration`), because every box is registered under each ``min_block_size`` tile it covers.
The same mapping is exposed on the ``Realm`` class through ``Realm::getLevelAndBox`` (see :ref:`Chap:RealmHashGrid`) for non-particle users; the container aliases the realm's hash grid rather than building its own.

Regridding
----------

As with mesh data, ``ParticleContainer<P, Traits>`` requires storing the old-grid particles before assigning them on the new grids.
This is done as follows:

1. *Before* creating the new grids, each MPI rank caches its current particles by calling

   .. literalinclude:: ../../../../Source/Particle/CD_ParticleContainer.H
      :lines: 599-606
      :language: c++
      :dedent: 2

   This snapshots the particles off their current grids.

2. When ``ParticleContainer<P, Traits>`` regrids, the cached particles are redistributed onto the new layout by calling the regrid function:

   .. literalinclude:: ../../../../Source/Particle/CD_ParticleContainer.H
      :lines: 608-631
      :language: c++
      :dedent: 2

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

To fill the masked particles, ``ParticleContainer<P, Traits>`` has member functions for copying the particles into internal data containers which the user can later fetch.
The function signature for this is

.. literalinclude:: ../../../../Source/Particle/CD_ParticleContainer.H
   :lines: 737-738
   :language: c++
   :dedent: 2

The argument ``a_mask`` holds a bool at each cell in the AMR hierarchy.
Particles that live in cells where ``a_mask`` is true will be copied to an internal holder which can be retrieved through

.. literalinclude:: ../../../../Source/Particle/CD_ParticleContainer.H
   :lines: 340-348
   :language: c++
   :dedent: 2

In the above functions the mask particles are *copied*, and the original particles are left untouched.
After the user is done with the particles, they should be released through

.. literalinclude:: ../../../../Source/Particle/CD_ParticleContainer.H
   :lines: 790-794
   :language: c++
   :dedent: 2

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
Ghosts let per-patch code (e.g. short-range interactions or custom deposition) see the relevant neighbour particles in place.
A copy can come from three directions relative to the receiving patch, and the direction is recorded on each particle:

* **Same level** -- a neighbouring patch on the same AMR level (``GhostType::SameLevel``).
* **Coarse-to-fine** -- the next-coarser level (``GhostType::Coarse``).
* **Fine-to-coarse** -- the next-finer level (``GhostType::Fine``).

The copies are appended into the **same** ``ParticleSoA`` leaf as the valid particles and marked in place through the mandatory 1-byte ``GhostType`` column, queried with ``ParticleSoA::isGhost(i)`` (and ``ghost(i)``).
Ghosts are *transient*: they exist only between a ``fillGhostParticles`` and the next ``clearGhostParticles`` / ``remap`` / ``regrid``, and are never routed or counted as owned particles (``getNumberOfValidParticlesLocal()`` excludes them).

:numref:`Fig:ParticleGhost` illustrates the three scatter directions for a single fine patch and its coarse/same-level neighbours.

.. _Fig:ParticleGhost:
.. figure:: /_static/figures/ParticleGhost.png
   :width: 75%
   :align: center

   Ghost-particle scatter directions. A patch collects same-level, coarse-to-fine, and fine-to-coarse ghost copies within a user-selected ghost width.

Ghost masks
___________

The scatter is driven by **prebuilt masks** rather than a per-fill geometric search.
For each source cell a mask lists the destination boxes (grid index and receiving rank) whose ghost region the cell reaches, stored as a compact per-box CSR table (``ParticleGhostMask``).
There is one mask per direction, and the collection type is

.. literalinclude:: ../../../../Source/AmrMesh/CD_ParticleGhostMask.H
   :lines: 210
   :language: c++

The masks live on the :ref:`Chap:Realm` and are rebuilt at every regrid.
Downstream code must first *register* the ghost width(s) it needs; only registered widths are built.
The ghost width is a **minimum**, measured in *destination* cells:

.. literalinclude:: ../../../../Source/AmrMesh/CD_AmrMesh.H
   :lines: 1957-1958
   :language: c++
   :dedent: 2

and the per-direction masks for a registered width are then fetched with

.. code-block:: c++

   const AMRParticleGhostMask& same = amr->getParticleGhostMask(realm, width);
   const AMRParticleGhostMask& c2f  = amr->getParticleGhostMaskCoarToFine(realm, width);
   const AMRParticleGhostMask& f2c  = amr->getParticleGhostMaskFineToCoar(realm, width);

For a direction that should not scatter, pass ``AmrMesh::getTrivialParticleGhostMask()`` (an empty mask).

.. note::

   Because coarse particles are stored per *coarse* cell but the coarse-to-fine ghost width is measured in *fine* cells, a whole boundary coarse cell would over-communicate by up to the refinement ratio.
   The coarse-to-fine mask therefore stores, per target, an *acceptance box* (the fine box's ghost region), and the scatter keeps a coarse particle only if its fine cell lands in that box -- pruning the transfer to the exact fine shell.
   Same-level and fine-to-coarse transfers are already exact and carry no acceptance box.

Filling ghosts
______________

With the three masks in hand, the ghost particles are filled with

.. literalinclude:: ../../../../Source/Particle/CD_ParticleContainer.H
   :lines: 659-662
   :language: c++
   :dedent: 2

``fillGhostParticles`` first clears any existing halo, then for every valid particle scatters a copy (same-rank directly, cross-rank via MPI) into each destination leaf listed by the masks, tagging it with the receiver-view ``GhostType`` and keeping the source's ``particleID``.
A typical call, having registered ``width`` during ``registerRealms``/setup, is

.. code-block:: c++

   ParticleContainer<P>& particles = ...;

   const AMRParticleGhostMask& same = amr->getParticleGhostMask(realm, width);
   const AMRParticleGhostMask& c2f  = amr->getParticleGhostMaskCoarToFine(realm, width);
   const AMRParticleGhostMask& f2c  = amr->getParticleGhostMaskFineToCoar(realm, width);

   particles.fillGhostParticles(same, c2f, f2c);   // pass getTrivialParticleGhostMask() to skip a direction

The halo can be dropped at any time with

.. literalinclude:: ../../../../Source/Particle/CD_ParticleContainer.H
   :lines: 685-686
   :language: c++
   :dedent: 2

.. tip::

   The full ghost/mask C++ API is documented at `<https://chombo-discharge.github.io/chombo-discharge/doxygen/html/classParticleContainer.html>`_ and `<https://chombo-discharge.github.io/chombo-discharge/doxygen/html/classParticleGhostMask.html>`_.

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
Currently, :ref:`Chap:AmrMesh` supports two methods for computing this

* Using a bisection algorithm with a user-specified step.
* Using a ray-casting algorithm.

These algorithms differ in the sense that the bisection approach will check for a particle crossing between two positions :math:`\mathbf{x}_0` and :math:`\mathbf{x}_1` using a pre-defined tolerance.
The ray-casting algorithm will check if the particle can move from :math:`\mathbf{x}_0` towards :math:`\mathbf{x}_1` by using a variable step along the particle trajectory.
This step is selected from the signed distance from the particle position to the EB such that it uses a large step if the particle is far away from the EB.
Conversely, if the particle is close to the EB a small step will be used.

The algorithms that intersect the particles are part of :ref:`Chap:AmrMesh`, and the ray-casting variant is called as follows:

.. literalinclude:: ../../../../Source/AmrMesh/CD_AmrMesh.H
   :lines: 1302-1311
   :language: c++
   :dedent: 2

The container-owned position holds the trajectory end point, while the start point is read from the payload columns selected by the ``OldPosition`` member-pointer pack (``SpaceDim`` members, one per component).
The intersected particles are put into the EB-intersected particles (``a_ebParticles``) and domain-intersected particles (``a_domainParticles``).
A domain-intersected particle is placed at the point where its trajectory crosses the domain side, moved :math:`10^{-6}` of a cell inside the domain so that it stays in the boundary cell it left through.
The user can choose whether or not to remove intersected particles from ``a_activeParticles`` by adjusting ``a_deleteParticles``.
The final argument lets the user supply a callback ``(ParticleSoA&, std::size_t)`` that modifies particles that were intersected but not deleted (for example to flag the original particle via a payload column).

Both the bisection and ray-casting algorithm have weaknesses.
The bisection algorithm requires a user-supplied step in order to operate efficiently, while the ray-casting algorithm is very slow when the particle is close to the EB and moves tangentially along it.
Future versions of ``chombo-discharge`` will likely include more sophisticated algorithms.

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

.. literalinclude:: ../../../../Source/AmrMesh/CD_AmrMesh.H
   :lines: 1068-1076
   :language: c++
   :dedent: 2

The input arguments are the output mesh data holder (must have exactly one component), the realm and phase where the particles live, the SoA particle container (``a_particles``), the deposition method, the coarse-fine handling, and the cut-cell strategy.
The last argument is discussed in :ref:`Chap:IrregularDeposition`.

To deposit a *derived* per-particle quantity (e.g. weight times a payload column), use ``AmrMesh::depositGathered`` with a gatherer callback, or ``AmrMesh::depositParticles<Members...>`` to deposit one or more payload columns directly.
Surface (EB) deposition of the weight column onto an ``EBAMRIVData`` is available through an overload of ``AmrMesh::depositParticles``:

.. literalinclude:: ../../../../Source/AmrMesh/CD_AmrMesh.H
   :lines: 1049-1054
   :language: c++
   :dedent: 2

The input argument ``a_depositionType`` indicates the deposition method, while ``a_coarseFineDeposition`` selects deposition modifications near refinement boundaries.
These are discussed below.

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


The following coarse-fine deposition methods are currently supported:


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
  This is a method that was developed in order to minimize spurious gradients in the density across the EB.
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
  Under this option **a cut cell holds** :math:`n`, **not** :math:`\kappa n`, which is a change of meaning that consumers of :math:`\phi` must opt into knowingly.
  Incompatible with ``DepositionType::NGP``.
* ``IrregularDeposition::Redistribute`` -- hybrid divergence, with the cut-cell mass excess :math:`(1-\kappa)` redistributed to the neighbouring cells.
* ``IrregularDeposition::RedistributeBlended`` -- as above, but the conservative divergence is first blended with the non-conservative one.

These are mutually exclusive answers to a single question, which is why they are one selector rather than a set of independent flags.
Combining ``Mirror`` with redistribution, for instance, would apply a :math:`1/\kappa` correction to a field that no longer needs one.

Note that cut-cell *interpolation* is a separate and independent question, and remains a boolean.

Particle interpolation
______________________

To interpolate mesh data onto a payload column, the user can call ``AmrMesh::interpolateParticles``:

.. literalinclude:: ../../../../Source/AmrMesh/CD_AmrMesh.H
   :lines: 1164-1171
   :language: c++
   :dedent: 2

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
This is done through the function ``writeH5Part`` in the ``DischargeIO`` namespace, with the following signature:

.. literalinclude:: ../../../../Source/Utilities/CD_DischargeIO.H
   :lines: 228-233
   :language: c++

This routine permits particles to be written (in parallel, when using MPI) into a file readable by VisIt.
The container-owned ``id``, position, and ``weight`` are always written automatically.
Which *payload* columns are exported is declared once, per particle type, through an optional ``h5PartColumns`` member of the ``ParticleTraits`` specialization.
This descriptor co-locates each dataset name with the payload member pointer(s) it selects, so there is no positional coupling between names and accessors, and internal scratch columns are simply left out (opt-in).
For example, ``ParticleTraits<ItoParticle>`` declares

.. literalinclude:: ../../../../Source/ItoDiffusion/CD_ItoParticle.H
   :lines: 81-90
   :language: c++
   :dedent: 2

Each ``H5Part::Scalar`` descriptor becomes one dataset; each ``H5Part::Vector`` descriptor is written as ``name-x``/``name-y``/``name-z``.
If a particle type declares no ``h5PartColumns`` (or an empty one), only ``id``, position, and ``weight`` are written.
The argument ``a_shift`` will simply shift the particle positions in the output HDF5 file.

.. _Chap:SuperParticles:

Merging and splitting particles
-------------------------------

Often, merging or splitting of particles is required.
``chombo-discharge`` supports several strategies, which fall into two families:

* **Per-cell mergers** operate on one cell at a time and are implemented as factory functions in ``ParticleManagement`` that return a ``ParticleMerger<P, Traits>`` functor.
  Each factory accepts user-supplied lambdas for the particle-type-specific gather, reduce, and scatter steps, so the same algorithm can be reused with any ``ParticleSoA`` payload type.
  These are ``kd_cell`` and ``reinitialize``.
* **Whole-hierarchy mergers** operate collectively across the entire AMR hierarchy rather than one cell at a time.
  None is a per-cell factory, and all are distributed and MPI-safe.
  These are ``kd_patch``, ``kd_amr`` and ``nn_amr``.

The recommended pattern for the per-cell family is to cell-sort the leaf, extract a cell's particles into a small scratch ``ParticleSoA``, merge/split them, and rebuild the leaf.
``ParticleSoA<P>::extractCell`` performs the per-cell extraction

.. literalinclude:: ../../../../Source/Particle/CD_ParticleSoA.H
   :lines: 1555-1577
   :dedent: 2
   :language: c++

and the merged result is accumulated into an output ``ParticleSoA`` (via ``append``) which finally replaces the leaf with ``swap``.
A complete worked example is ``ItoSolver::makeSuperparticles`` in :file:`$DISCHARGE_HOME/Source/ItoDiffusion/CD_ItoSolver.cpp`.

.. tip::

   The source code for all per-cell merger factories is in :file:`$DISCHARGE_HOME/Source/Particle/CD_ParticleManagement.H`.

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

Per-cell kd-merges
__________________

The per-cell partitioner ``buildKDCellLeaves`` operates on a lightweight AoS particle type (``ParticleManagement::MergeParticle``) carrying the position and weight as data members, plus an opaque payload holding any quantities to be preserved across a merge.
It recursively bisects the input particles into spatially coherent leaves whose weights are as equal as possible -- at each bisection the two halves differ by at most one physical particle.
It returns the leaf particle ranges directly; the tree is built in a flat, reusable scratch buffer rather than as linked node objects.

.. note::

   ``ParticleManagement::detail::buildKDCellLeaves`` (in :file:`$DISCHARGE_HOME/Source/Particle/CD_ParticleManagement.H`) lives in the internal ``detail`` namespace -- it implements the partitioning but is not part of the public interface and is not meant to be called directly.
   The public entry point is the ``makeKDCellMerger`` factory (see :ref:`below <kd-tree-merging>`), which wraps it.

.. warning::

   Under the ``weight`` partition ``buildKDCellLeaves`` will usually split particles to ensure that the weight in the two subsets are the same (thus creating new particles); the ``count`` partition never does.
   In this case any other members in the particle type are copied over into the new particles.

.. _kd-tree-merging:

Per-cell kd merging (``kd_cell``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``ParticleManagement::makeKDCellMerger`` wraps ``buildKDCellLeaves`` into a ``ParticleMerger`` functor.
The caller provides three lambdas:

* A *gather* function that packs one SoA slot into a ``MergeParticle``.
* A *reconcile* function (``BinaryParticleReconcile``) that propagates payload fields to both daughter particles when the median particle is split across a kd boundary.
* A *scatter-leaf* function that receives the raw ``[first, last)`` pointer range of one leaf and appends exactly one merged particle to the SoA.

Since the weight in the leaves of the tree differ by at most one, the resulting computational particles also have weights that differ by at most one, as shown in :numref:`Fig:SuperKD`.

.. _Fig:SuperKD:
.. figure:: /_static/figures/SuperKD.png
   :width: 75%
   :align: center

   kd-tree partitioning of particles into new particles whose weight differ by at most one.
   Left: Original particles with weights between 1 and 100.
   Right: Merged particles.

``stepper.ito.*.kd_placement`` chooses what the scatter-leaf does with a finished leaf.
With ``centroid`` it computes the weight-averaged position and energy over all particles in the leaf.
Particle weights need not be integers, but the ``weight`` partition may create new particles at the kd boundaries (see warning above), so the total computational-particle count may exceed the target by a small amount during the build before being reduced. The ``count`` partition divides no particle and so never overshoots.

With ``sample`` the merged particle is placed at one of the leaf's own particles, drawn with probability proportional to weight.
The centroid keeps the leaf's mean position and discards its spread, so it is a contraction on the particle positions -- repeated merges drive the sub-cell distribution onto the fixed points of that map, which form a regular sub-cell lattice, identical in every grid cell and therefore coherent across the whole domain.
A weight-proportional draw from a partition of a sample is itself a sample of the same distribution, so no lattice forms and no sub-cell spread is lost.
The per-leaf centre of mass is then conserved in expectation rather than exactly; the total weight, the per-cell density and the weight equalization are all unaffected.
No spatial information is discarded: the merged particle inherits a position that one of the original particles actually occupied, which also means it can never be placed inside an embedded boundary.

With ``random`` the merged particle is placed at a uniformly random point in the leaf's bounding box, falling back to the centroid in cut cells so that it stays inside the embedded boundary.
This also avoids the lattice, but the bounding box of a leaf is not the leaf, so the distribution it draws from is not quite the one the particles came from.

Reinitialization algorithms
___________________________

Reinitialization algorithms discard some or all of the spatial information within a cell and redraw particle positions rather than collapsing each group onto its centroid.
This avoids accumulating merged particles at a cluster of centroid positions, at the cost of discarding fine-scale spatial information.

Reinitialization (``reinitialize``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``ParticleManagement::makeReinitializeMerger`` discards *all* spatial information and rebuilds the cell from scratch.

.. literalinclude:: ../../../../Source/Particle/CD_ParticleManagement.H
   :language: c++
   :lines: 355-359

The returned functor proceeds as follows:

1. Calls *aggregate* once on the input SoA to obtain the total physical-particle count and a caller-defined context (e.g. the weight-averaged energy).
2. Passes the physical count to ``partitionParticleWeights``, which divides it into at most ``ppc`` integer weights differing by at most one.
3. For each weight, draws a random position in the cell via ``Random::randomPosition`` (cut-cell aware) and calls *emit* to append the new particle.

All output particles share the same aggregated context, so per-particle information (e.g. individual energies) is lost.
This method requires that particle weights are (close to) integers.

.. tip::

   ``makeReinitializeMerger`` captures ``probLo`` at parse time.
   The cell-centre position is computed internally as ``probLo + dx * (gridIndex + 0.5)``, so no grid pointer needs to be retained in the returned functor.

Nearest-neighbour algorithms
____________________________

Nearest-neighbour algorithms merge each particle with a spatially close partner rather than with everything in its cell.

.. _nn-pair-merging:

``nn_amr`` is a distributed, MPI-safe merge that operates collectively across the whole AMR hierarchy.
Its three ``stepper.ito.*.nn_search`` backends share the same propose/judge/verdict protocol and differ only in how merge candidates are found.
Each *round* proceeds as follows:

#. Ghost particles are refilled (fresh, exactly once per round) so that a particle's nearest neighbour may be one owned by another patch or rank.
#. Every particle's nearest neighbour is located, and pairs lying entirely within one patch are merged immediately (the *trivial tier*).
#. Pairs that straddle a patch or rank boundary are resolved through a single cross-patch propose/judge/verdict exchange, so both owners agree on exactly one merge and no particle is merged twice.

Because a round merges *pairs*, one round only roughly halves an over-full cell's surplus above the target, so a call repeats the round until no round merges anything -- or until ``nn_max_rounds`` rounds have run, whichever comes first. A cell far above the target is therefore not necessarily drained by a single call, and in a running simulation the merge relies on being invoked once per time step -- and on particle motion between invocations -- for further convergence.
Merged particles need globally unique ids that cannot collide across ranks or rounds, so the caller supplies an id allocator (a rank-namespaced counter suffices).

.. important::

   All three backends require a particle ghost mask (width-1 for ``onecell``; width equal to the configured merge distance, or 1, for ``tree``/``hash``), which is only built during a regrid.
   The mask must therefore be registered *before* the grids are (re)built -- registering it late leaves it empty and the neighbour search will not see cross-patch particles.
   ``ItoSolver`` registers the mask unconditionally, so ``"merge_method": "nn_amr"`` works whether it is the per-step method or only the regrid-time one.

In ``ItoSolver`` the behaviour is tuned through ``nn_iterate`` (repeat the local trivial-tier merges within a round until no further local pairs remain), ``nn_fallback`` (how many additional candidate neighbours to consider when the nearest is unavailable), ``nn_max_rounds`` (cap the number of rounds a single call may run, so the cost stays bounded rather than running to full convergence), and, for ``"nn_search": "tree"``/``hash`` only, ``nn_max_cell_dist`` (cap the neighbour search radius in cells; ``onecell``'s search radius is fixed at 1 and does not read this).

Whole-patch BVH search (``"nn_search": "tree"``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``"nn_search": "tree"`` is implemented as ``ParticleManagement::mergeNearestNeighborsTree`` in :file:`$DISCHARGE_HOME/Source/Particle/CD_NearestNeighborParticleMerge.H`, and searches for candidates via one whole-patch ``PointCloudBVH`` per patch.

Per-cell BVH search (``"nn_search": "onecell"``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``"nn_search": "onecell"`` is implemented as ``ParticleManagement::mergeNearestNeighborsOneCell`` in the same file, and instead builds one ``PointCloudBVH`` per occupied grid cell.
A query only ever searches its own cell and its Moore-adjacent neighbours, so its merge distance is structurally fixed at Chebyshev cell distance 1.

Whole-patch hash-grid search (``"nn_search": "hash"``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``"nn_search": "hash"`` is implemented as ``ParticleManagement::mergeNearestNeighborsHash`` in the same file -- identical algorithm and tunables to ``tree``, but searches via one whole-patch ``PointCloudHashGrid`` (a uniform spatial hash grid) per patch instead of a ``PointCloudBVH``.
Both point-cloud types expose an identical query interface, and the two entry points share one generic implementation selected via a template parameter over the point-cloud type.

Whole-patch kd-merges
_____________________

``kd_patch`` and ``kd_amr`` are not built around pairwise nearest-neighbour matching at all.
Both are distributed, MPI-safe whole-container merges declared in :file:`$DISCHARGE_HOME/Source/Particle/CD_KDParticleMerge.H`, and both use the same tree build and the same per-cell quota; they differ only in how patch boundaries are treated.

Each patch's particles are split purely by position into a kd-tree, never snapped to the grid, since particles near a cell face must be able to merge across it.
The longest axis is bisected at the *count median* -- the plane putting half the node's particles on either side -- while the node is still larger than the ``stepper.ito.*.kd_partition`` crossover, and at the *weight median* -- half the node's particle weight on either side -- once it is smaller.
Above that scale a split's job is to apportion leaves between cells, which is a question about counts; below it there is little left to apportion and the weight median drives the resulting super-particles toward equal weight.

Splitting is governed by a **live per-cell quota**.
Every group becomes exactly one super-particle, placed at its weighted centroid, so the number of groups centred in a cell is that cell's post-merge population; that count is tracked while splitting, and a split that would push a cell past the target is refused.
Groups are split heaviest-first, because the quota is claimed first-come-first-served: ordering by particle count instead lets light groups take a cell's slots before a heavy group is considered, stranding the heavy one whole as a single very heavy super-particle.

The quota constrains only those groups that can actually merge.
A group whose largest per-axis extent exceeds one cell width is left untouched, so its members survive individually; it therefore costs its cell its full member count rather than one particle, and the quota does not block splitting it further.
A cell can consequently finish slightly above target when a group is both too wide to merge and in a cell already at quota, since either choice overshoots.
This extent bound is applied only as a filter on the finished partition; it never drives the splitting itself.

Particles in cells at or below target are excluded from the partition and emitted as singletons.
A singleton never merges (the merge threshold is two members), so an under-populated cell cannot be drained by a neighbour's merge.

Unlike ``nn_amr`` there is no iteration, fallback or max-cell-distance equivalent, since there is no drain loop and the per-cell quota alone governs how far splitting goes.
The maximum extent of a mergeable group is fixed at one cell width rather than exposed as an option: it is a physical bound rather than a dial, and it matches the hardcoded width-1 ghost halo.
One option applies to both algorithms:

* ``stepper.ito.*.kd_partition`` -- the split rule, given as the group size at or below which the split plane switches from the count median to the weight median. ``weight`` and ``count`` are the two limits of that rule; ``hybrid`` puts the crossover at ``stepper.ito.*.kd_hybrid_leaf_dx`` cell widths.
* ``stepper.ito.*.split_placement`` -- where the pieces of a split particle go: at the parent (``center``), jittered by the local interparticle spacing (``jitter``), or uniformly in the owning cell (``cell``). ``center`` leaves the pieces co-located, which costs distinct positions without costing weight uniformity.
* ``stepper.ito.*.kd_placement`` -- where each group's merged particle is placed: at the group's weighted ``centroid``, at a weight-proportional ``sample`` of its own members, or at a ``random`` point in its bounding box. Because these groups are not snapped to the grid, any of the three (the centroid included) may put the particle in a different cell from the one the per-cell quota counted the group in.

.. _kd-tree-carve-merging:

Carved patch boundaries (``"kd_amr_boundary": "carve"``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``"kd_amr_boundary": "carve"`` is implemented as ``ParticleManagement::mergeKDCarve``.
It builds the tree over each patch's local *plus ghost* particles, and then classifies every group in one of three ways:

* *Interior* -- none of its members' cells are exposed to any neighbouring patch or level, and it holds no ghost member. Such a group merges immediately, with zero communication.
* *Unmergeable* -- the group's largest per-axis extent exceeds one cell width, so merging it would combine particles more than a cell apart. Left untouched.
* *Boundary* -- otherwise. Such a group becomes a candidate "box" for the carve step.

The boundary/carve step ("z-buffer carve") resolves every contested particle in a single, fixed, non-iterative protocol.
Each box is keyed by ``(AABB volume, anchor particle id)``, compared so that the tightest box wins a contested particle (the anchor id is a deterministic tiebreak, since volume alone is not a strict total order).
Because a box's membership can be whittled down by losing individual particles to other, unrelated competing boxes, a box that nominally wins one particle is not guaranteed to end up with enough survivors to actually commit a merge -- so the protocol runs in three rounds rather than two:

#. Claims are routed to each particle's owner.
#. Each owner replies with the nominal winner.
#. Once a box's final, post-contest membership and validity are known, it tells each surviving foreign member's owner to actually delete it.

Only this last step authorizes a deletion; a box's participants are never removed on the strength of the nominal result in step 2 alone, since that could otherwise delete a particle whose "winning" box turns out not to commit.

A patch only ever sees its own particles plus a width-1 ghost halo, so a group can only ever list members drawn from that halo, and claims therefore only ever travel to a patch's direct neighbours -- the exchange is bounded and fixed-shape, not a drain loop, regardless of the third round.
This also matches the leaf-extent bound exactly: a mergeable group is at most one cell across, and the halo supplies precisely that reach.

.. important::

   ``kd_amr`` requires a width-1 particle ghost mask, registered unconditionally by ``ItoSolver`` (the same requirement and registration timing as ``nn_amr`` -- see above).

Patch-local merging (``kd_patch``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``kd_patch`` is implemented as ``ParticleManagement::mergeKDPatch``.
It selects the same tree build and per-cell quota without the boundary tier: no ghost halo is filled, and every group within the extent bound merges immediately regardless of boundary exposure.
No particle is ever contested, so there is no claim/verdict/commit exchange and no communication at all.

Each patch therefore reduces only the particles it owns.
This is cheaper than ``kd_amr`` and free of communication, at the cost of no coordination across a patch boundary: a cell straddled by two patches is reduced by each of them independently.

.. warning::

   The caller must *not* fill a ghost halo before calling ``kd_patch``.
   A ghost particle reaching the merge would be merged locally while its true owner merges it too, double-counting its weight.

Nearest-neighbour skin (``"kd_amr_boundary": "nn"``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``"kd_amr_boundary": "nn"`` keeps the tree build and per-cell quota but replaces the carve with the nearest-neighbour pair merge, splitting the particles across two containers so that neither tier can merge what the other already did.

First, ``ParticleManagement::mergeKDInterior`` commits every group that holds **no ghost** into a separate container, and removes its members from the working one.
Holding no ghost is the whole safety condition, and it costs no communication to check: every member of such a group is resident in this patch, and any other patch that draws one of them into a group of its own necessarily sees it as a ghost, which disqualifies that group there by the same test.
No two patches can therefore commit the same particle.
Note this is a *weaker* condition than the carve's -- boundary exposure is not consulted at all, so an exposed but uncontested group merges here rather than going to arbitration, which is what makes the skin smaller.

What remains in the working container is the skin: groups holding a ghost, plus groups too wide to collapse.
It is drained by ``ParticleManagement::mergeNearestNeighborsOneCell`` (see :ref:`above <nn-pair-merging>`), whose search radius is fixed at Chebyshev cell distance 1 and so matches the width-1 halo and the one-cell extent bound exactly.
The skin tier drains each cell not to the full target but to what is *left* of it: every interior super-particle reserves a slot in the cell it landed in, so the two tiers share one budget.
Reservations are counted over ghosts as well as local particles, because the nearest-neighbour tier consults the occupancy of cells owned by a neighbouring patch when it judges a cross-patch pair.

Finally the interior container is folded back in, and under-full cells are brought up to the target in the usual way.

.. important::

   It requires a width-1 particle ghost mask, exactly as the carve does.
   It is tuned by ``nn_iterate``, ``nn_fallback`` and ``nn_max_rounds``, shared with ``nn_amr``; ``nn_max_cell_dist`` does not apply, since the skin tier's radius is structurally fixed at 1.

Because a skin particle and an interior super-particle live in different containers, they can never merge with each other.
A cell holding interior results plus a single leftover skin particle therefore finishes one particle above the target -- the same class of residual as the carve's, and not a conservation error.
