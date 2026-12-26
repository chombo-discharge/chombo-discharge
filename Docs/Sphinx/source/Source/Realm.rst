.. _Chap:Realm:

Realm
=====

A ``Realm`` is one complete AMR hierarchy: the grids of every level (a ``Vector<DisjointBoxLayout>``), the cut-cell geometry on them, and the operators registered on it, such as ghost-cell interpolation and coarsening.
Every realm is owned by :ref:`Chap:AmrMesh`.

.. tip::

   Here is the :doxy:`Realm C++ API <classRealm>`.

Dual grid
---------

Several realms exist so that different parts of an algorithm can be load balanced separately.
All realms have the same boxes on every level; they differ only in which MPI rank owns each box.
A time stepper registers the realms it needs (the realm ``"Primal"`` always exists) and decides how each is load balanced (see :ref:`Chap:TimeStepper`).
Using more than one realm is called a *dual grid*, and is mostly used with particles, whose load is the number of particles in a box rather than its number of cells.

.. _Fig:DualMesh:
.. figure:: /_static/figures/DualMesh.png
   :width: 35%
   :align: center

   Sketch of dual grid approach.
   Each rectangle represents a grid patch and the numbers show MPI ranks. a) Load balancing with the number of grid cells. b) Load balancing with the number of particles.

:numref:`Fig:DualMesh` shows the same boxes of one level assigned to ranks by their number of cells (a) and by their number of particles (b).

.. _Chap:RealmHashGrid:

Patch lookup (tile hash grid)
-----------------------------

Each ``Realm`` maintains, on every grid level, a *tile hash grid* that maps a physical position to the grid box (and the owning MPI rank) that covers it.
Each level is decomposed into tiles of ``mesh.min_block_size`` cells, and every box is registered under each tile it spans.
Because every box is a union of aligned tiles, also when the boxes have different sizes (see :ref:`Chap:MeshGeneration`), the map from tile to box is a hash map keyed by the tile index.
A position is mapped to its box in :math:`\mathcal{O}(1)`: it is converted to a tile by integer division, and the tile is looked up level by level, finest level first.
The hash grid is rebuilt during every regrid, so it always reflects the realm's current grids and rank ownership.

The lookup is exposed through ``Realm::getLevelAndBox``, which returns the finest level whose box covers a given position:

.. code-block:: c++

   const LevelTiles::LevelAndBox result = realm.getLevelAndBox(position);
   // result.level     -- AMR level containing the point (-1 if none)
   // result.gridIndex -- global grid-box index on that level
   // result.rank      -- MPI rank owning that box
   // result.valid     -- false if no box covers the point (i.e. off-domain)

This is the same mapping the particle infrastructure uses to bin particles during ``remap()`` (see :ref:`Chap:Particles`).
``ParticleContainer`` aliases the realm's tile hash grid rather than building its own, so the ``Realm`` is the single source of truth for point-to-patch ownership.

Interacting with realms
-----------------------

Solvers and time steppers do not use ``Realm`` directly, but name a realm when they call :ref:`Chap:AmrMesh`, e.g. to allocate data, fetch the grids or apply an operator.
Data allocated on one realm can only be combined with data on another through ``AmrMesh::copyData`` (see :ref:`Chap:CopyingData`), and :ref:`Chap:AmrMesh` stops the run when it is asked for a realm that is not registered.

The verbosity and profiling of the realms are set in the ``mesh.realm`` and ``mesh.phase_realm`` blocks (see :ref:`Chap:ReferenceCase`).
