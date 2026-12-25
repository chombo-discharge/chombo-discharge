.. _Chap:FirstCase:

Running a first case
====================

This chapter runs an electrostatics case from start to finish.
It assumes that ``chombo-discharge`` is installed with ``make install`` and that the :file:`bin` directory of the installation is on the ``PATH`` (see :ref:`Chap:Install`).
In a source tree without an installation, ``discharge`` is :file:`$DISCHARGE_HOME/Bin/discharge`, and it runs the shared executables in :file:`$DISCHARGE_HOME/Exec/Discharge` instead.

Making a case directory
-----------------------

A simulation is a *case directory*: one case file, a geometry file, and any data files the case refers to.
Every physics module comes with a template, which ``discharge new`` copies:

.. code-block:: bash

   discharge new Electrostatics rod
   cd rod
   ls

.. code-block:: text

   case.json  roddielectric2d.ebg

:file:`case.json` holds every setting of the simulation.
:file:`roddielectric2d.ebg` is the geometry, written in the geometry language of `EBGeometry <https://ebgeometry.github.io/EBGeometry>`_: a rod electrode above a dielectric.
The modules with templates are ``AdvectionDiffusion``, ``BrownianWalker``, ``CdrPlasma``, ``DischargeInception``, ``Electrostatics``, ``Geometry``, ``ItoKMC``, ``MeshODE``, ``RadiativeTransfer`` and ``TracerParticle``.

The case file
-------------

The case file is JSON. Its top-level blocks are the parts of the simulation:

.. code-block:: json

   {
     "version": 1,
     "dim": "2",
     "driver":   { "max_steps": 0, "plot_interval": 5, "output_names": "simulation" },
     "mesh":     { "lo_corner": [-1, -1, 0], "hi_corner": [1, 1, 0], "coarsest_domain": [64, 64, 0] },
     "geometry": { "file": "roddielectric2d.ebg" },
     "stepper": {
       "type": "FieldStepper",
       "field": {
         "type": "FieldSolverGMG",
         "bc.y.lo": ["dirichlet", 0.0],
         "bc.y.hi": ["dirichlet", 1.0]
       }
     }
   }

* ``dim`` is the dimension the case is written for: ``"2"``, ``"3"``, or ``"RZ"`` for axisymmetric coordinates.
* ``driver`` sets how many steps to run and when to write plot and checkpoint files. ``FieldStepper`` solves once and takes no time steps, so ``max_steps`` is 0.
* ``mesh`` sets the domain, the coarsest grid and the refinement.
* ``geometry`` names the geometry file.
* ``stepper`` chooses the time stepper by its ``type``, and holds its settings and the settings of its solvers.
  Here the ``FieldStepper`` solves the Poisson equation once with the multigrid field solver ``FieldSolverGMG``.

The template sets only the options that have no default and the ones whose value differs from the default. Options that are left out take their defaults.
:ref:`Chap:WritingACase` builds a case from scratch, and :ref:`Chap:CaseFile` describes the format in full.

Checking the case
-----------------

``discharge check`` reads the case, checks every block against the options of the class that reads it, generates the geometry and the coarsest grids, and stops before the first time step.
It writes no files:

.. code-block:: bash

   discharge check case.json

A misspelled key, a value of the wrong type, an unknown class or a value out of range is reported with the path of the key, and the check fails.
Every problem is reported at once.

Running the case
----------------

.. code-block:: bash

   discharge run case.json            # serial
   discharge run case.json -np 8      # 8 MPI ranks, with mpirun

``discharge`` reads ``dim`` from the case and runs the binary of that dimension.
Settings can be changed on the command line with their dotted paths:

.. code-block:: bash

   discharge run case.json -np 8 mesh.max_sim_depth=1 'mesh.coarsest_domain=[128,128,0]'

The run writes into the output directory, by default the directory it runs in:

* :file:`plt` holds the plot files, which `VisIt <https://visit-dav.github.io/visit-website/>`_ reads (see :ref:`Chap:Visualization`);
* :file:`chk` holds the checkpoint files, from which a run can be restarted (see :ref:`Chap:RestartingSimulations`);
* :file:`pout/segment_0/pout.<rank>` holds the progress of each MPI rank;
* :file:`run.log` records the run, and :file:`parameters.0.json` holds the value of every option the run used (see :ref:`Chap:RunSegments`).

:ref:`Chap:OutputFiles` lists every output.

Next steps
----------

* :ref:`Chap:WritingACase` writes a case for an advection-diffusion problem from scratch.
* :ref:`Chap:Models` gives an overview of the time steppers and what they simulate.
* :ref:`Chap:Examples` lists the example cases that come with the code.
* :ref:`Chap:ReferenceCase` lists every option.
