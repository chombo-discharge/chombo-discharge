.. _Chap:Overview:

Overview
========

``chombo-discharge`` simulates discharges and other low-temperature plasmas on Cartesian cut-cell grids with adaptive mesh refinement, where the grids follow the solution as the simulation progresses.
A simulation is described in one JSON case file and run with one shared binary; nothing is compiled per case (see :ref:`Chap:FirstCase`).

Two pages are the map of the code, and worth reading before the rest:

* :ref:`Chap:DesignOverview`: how the source is layered, which object owns which, and how the case, the registries, the ``Driver``, the ``AmrMesh``, the time stepper, the solvers and the cell tagger connect.
* :ref:`Chap:RunTime`: what happens from ``discharge run case.json`` to the last time step: reading and checking the case, building the objects, setup, the time-step loop, and settings that change while running.

.. important::

   ``chombo-discharge`` is a research code, not a black box.
   A case is set up without writing code, but using it well takes an understanding of the models and the numerics, and writing new physics takes some familiarity with the data structures and ``Chombo`` (see :ref:`Chap:Basics`).

Capabilities
------------

.. _Tab:KeyCapabilities:
.. list-table:: Key capabilities.
   :widths: 20 50
   :header-rows: 1

   * - Capability
     - Support
   * - Grids
     - Cartesian, with cut cells (embedded boundaries) for electrodes and dielectrics, in 2D, 3D and axisymmetric (RZ) geometry.
   * - Adaptive mesh refinement
     - Patch-based, with a global time step on all levels (no subcycling in time).
   * - Parallelism
     - MPI, OpenMP, or both.
   * - Load balancing
     - Separate load balancing for fluid and particle work (see :ref:`Chap:Realm`).
   * - Particles
     - Computational particles for Ito diffusion, photons and tracers.
   * - Linear solvers
     - Geometric multigrid in complex geometries, optionally PETSc.
   * - Time discretizations
     - Mostly explicit.
   * - I/O
     - Parallel HDF5 plot and checkpoint files; restarts for both fluids and particles.

Fluid and particle models of the plasma are provided as physics modules (see :ref:`Chap:Models`).
New models, solvers and refinement criteria are added as C++ classes registered with the library, without changes to the mesh or geometry code (see :ref:`Chap:LibraryRegistries`).

Organization
------------

.. list-table:: Code organization.
   :widths: 15 50
   :header-rows: 1

   * - Folder
     - Contents
   * - :file:`Source`
     - The library: AMR core, geometry, solvers, the ``Driver`` and the case reader.
   * - :file:`Physics`
     - The physics modules: time steppers, plasma models, cell taggers and the case template of each module.
   * - :file:`Exec`
     - The shared binary (:file:`Exec/Discharge`), examples, regression tests and convergence tests.
   * - :file:`Bin`
     - The ``discharge`` command.
   * - :file:`Lib`
     - The build system: machine-specific settings (:file:`Lib/Local`), the compiled libraries, and the template of a custom binary.
   * - :file:`Submodules`
     - Chombo, EBGeometry and the JSON library.
   * - :file:`Docs`
     - This documentation and the Doxygen configuration.
