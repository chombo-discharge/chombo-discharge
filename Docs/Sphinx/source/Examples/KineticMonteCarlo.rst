.. _Chap:ExamplesKineticMonteCarlo:

KineticMonteCarlo
=================

The examples in :file:`Exec/Examples/KineticMonteCarlo` exercise the kinetic Monte Carlo solver described in
:ref:`Chap:KineticMonteCarlo` on its own, without a mesh or a time stepper.
Both are standalone programs with their own :file:`main.cpp`.
They read their settings from the ``app`` block of the case file, and write their output to the :file:`pout.*` files
(or files named like them).
When run with MPI, every rank uses a different random seed and writes a different realization.

AirDischarge
------------

:file:`Exec/Examples/KineticMonteCarlo/AirDischarge` advances a simple discharge model in air, without spatial
resolution, in a uniform background field.
The chemistry is read by ``ItoKMCJSON`` from :file:`chemistry.json`, with transport data and rates computed with
BOLSIG+ (:file:`bolsig_air.dat`).

* Case files: :file:`example.json`.
* Build and run with

  .. code-block:: bash

     make -j8 DIM=2
     mpirun -np 8 ./main2d.<config>.ex example.json

.. code-block:: json

   {
     "stepper": {
       "physics": { "type": "ItoKMCJSON", "chemistry_file": "chemistry.json", "algorithm": "prc" }
     },
     "app": { "num_initial_electrons": 100, "E": 10000000.0, "dt": 1e-11, "stop_time": 1e-10 }
   }

``app.num_initial_electrons`` is the initial number of electrons, ``app.E`` the background field in V/m, ``app.dt`` the
time step and ``app.stop_time`` the stop time.
``stepper.physics.algorithm`` selects the reaction algorithm, and the output files are named by it, e.g.
:file:`prc.0` instead of :file:`pout.0`, so that runs with different algorithms can be compared.
Each line holds the time and the population of every species.

Schlogl
-------

:file:`Exec/Examples/KineticMonteCarlo/Schlogl` advances the Schlögl model, with the rate constants of
:cite:t:`Cao2006`.
For each run the population converges to one of the two stable states.
The reactions are defined in :file:`main.cpp`.

* Case files: :file:`example.json`.
* Build and run with

  .. code-block:: bash

     make -j8 DIM=2
     mpirun -np 8 ./main2d.<config>.ex example.json

.. code-block:: json

   {
     "app": {
       "algorithm": "hybrid",
       "nsteps": 100,
       "num_crit": 5,
       "eps": 0.03,
       "num_ssa": 10,
       "ssa_lim": 5.0,
       "max_iter": 15,
       "exit_tol": 1e-06
     }
   }

``app.algorithm`` is ``ssa`` (see :ref:`Chap:KMCSSAAdvance`), ``tau`` (see :ref:`Chap:KMCtauAdvance`) or ``hybrid``
(see :ref:`Chap:KMCHybridAdvance`), and ``app.nsteps`` the number of steps for ``tau`` and ``hybrid``.
The remaining entries are the solver parameters (see :ref:`Chap:KineticMonteCarlo`).
Each line of :file:`pout.*` holds the time and the population.
