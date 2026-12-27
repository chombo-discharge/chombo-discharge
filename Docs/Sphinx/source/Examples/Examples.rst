.. _Chap:Examples:

Examples
========

``chombo-discharge`` comes with example cases for most physics modules, in :file:`$DISCHARGE_HOME/Exec/Examples`.
The examples are set up so that they run on desktops, but scale to supercomputers.
They are organized by physics module, with one directory per example:

.. code-block:: text

   Exec/Examples/
     AdvectionDiffusion/     DiagonalFlowNoEB, PipeFlow
     BrownianWalker/         ParticleMerge
     CdrPlasma/              Bagheri2018, DeterministicAir, ProfiledSurface, Sprite, StochasticAir
     DischargeInception/     MechanicalShaft, PartialDischarge, Vessel, WireWire
     Electrostatics/         Armadillo, DielectricVoid, GECReferenceCell, MechShaft, PETSc, ProfiledSurface
     ItoKMC/                 AirBasic, AirDBD, Bagheri2018, ComparisonCdrPlasma, PartialDischarge, WireWire
     KineticMonteCarlo/      AirDischarge, Schlogl

Each example directory is a case directory: one or more case files, usually an ``.ebg`` geometry file, and the data
files that the cases read, such as transport tables.
A case file is a JSON file whose ``dim`` key states whether it is a 2D (``"2"``), 3D (``"3"``) or axisymmetric
(``"RZ"``) case; most directories have one case file per dimension, e.g. :file:`example2d.json` and
:file:`example3d.json`.
Each directory also contains a :file:`README.md` that describes the example, and some contain a chemistry file with
comments (e.g. :file:`chemistry.json`).
Unless a case names a chemistry file in ``stepper.physics.chemistry_file``, these files are annotated copies of the
chemistry in ``stepper.physics.chemistry`` and are not read when the case runs.

Running an example
------------------

Most examples run with the shared ``chombo-discharge`` binaries, through the ``discharge`` command (see
:ref:`Chap:Install`).
From the example directory:

.. code-block:: bash

   cd $DISCHARGE_HOME/Exec/Examples/CdrPlasma/DeterministicAir
   discharge check positive2d.json
   discharge run positive2d.json -np 8

``check`` reads and validates the case without taking any time steps, and ``run`` runs it, through ``mpirun`` when
``-np`` is given.
Settings are overridden on the command line with dotted paths, which is useful for short test runs:

.. code-block:: bash

   discharge run positive2d.json -np 8 driver.max_steps=10 driver.plot_interval=1

On a cluster, ``discharge binary`` prints the binary that runs a case, so that the job script can launch it directly:

.. code-block:: bash

   mpirun -np 8 $(discharge binary positive2d.json) run positive2d.json

Without an installation, ``discharge`` is :file:`$DISCHARGE_HOME/Bin/discharge`, and it runs the binaries in
:file:`$DISCHARGE_HOME/Exec/Discharge`, which are built with

.. code-block:: bash

   cd $DISCHARGE_HOME/Exec/Discharge
   make -j8 DIM=2
   make -j8 DIM=3
   make -j8 DIM=RZ

The executables are named :file:`main2d.<config>.ex`, :file:`main3d.<config>.ex` and :file:`main2d.<config>.RZ.ex`,
where ``<config>`` encodes the build options.
Cases that use ``FieldSolverAMG`` need binaries built with ``USE_PETSC=TRUE``.

Plot files are written to the :file:`plt` folder of the example directory when ``chombo-discharge`` is built with
HDF5, and the progress of a run can be followed in the :file:`pout.*` files (see :ref:`Chap:pout`).

Examples with their own program
-------------------------------

Six examples add C++ code of their own, such as a time stepper that writes a report, or a program that does not use
the ``Driver`` at all.
These directories have a :file:`main.cpp` and a :file:`GNUmakefile`, and are compiled in place:

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Example
     - What :file:`main.cpp` adds
   * - :file:`BrownianWalker/ParticleMerge`
     - ``ParticleMergeStepper`` and ``ParticleMergeTagger``, which measure the super-particle merging of ``ItoSolver``.
   * - :file:`CdrPlasma/Bagheri2018`
     - A ``CdrPlasmaGodunovStepper`` that writes the streamer length, field, electron number and charge to a report.
   * - :file:`Electrostatics/DielectricVoid`
     - A ``FieldStepper`` that compares the solution with an exact solution after the solve.
   * - :file:`ItoKMC/Bagheri2018`
     - An ``ItoKMCGodunovStepper`` that writes the same report as the ``CdrPlasma`` version.
   * - :file:`KineticMonteCarlo/AirDischarge`
     - A standalone program that advances the ``ItoKMCJSON`` chemistry in a uniform field.
   * - :file:`KineticMonteCarlo/Schlogl`
     - A standalone program that advances the Schlögl model.

The executable takes the case file and command-line overrides in the same way as the shared binaries (see
:ref:`Chap:Control`):

.. code-block:: bash

   cd $DISCHARGE_HOME/Exec/Examples/Electrostatics/DielectricVoid
   make -j8 DIM=2
   mpirun -np 8 ./main2d.<config>.ex example2d.json

Options that only these programs read are in the ``app`` block of their case files.

Examples by module
------------------

.. toctree::
   :maxdepth: 2

   AdvectionDiffusion
   BrownianWalker
   CdrPlasma
   DischargeInception
   Electrostatics
   ItoKMC
   KineticMonteCarlo
