.. _Chap:Control:

Running cases
=============

Binaries
--------

``chombo-discharge`` is built once per dimension.
``make install`` installs one binary per dimension, :file:`discharge2d.ex`, :file:`discharge3d.ex` and :file:`dischargerz.ex`, and the ``discharge`` command beside them (see :ref:`Chap:Install`).
In a source tree, the shared executables of :file:`$DISCHARGE_HOME/Exec/Discharge` take their place.

A binary takes a command word, the case file, and overrides:

.. code-block:: bash

   <binary> run case.json [path=value ...]
   <binary> check case.json [path=value ...]
   <binary> case.json [path=value ...]
   <binary> schema

* ``run`` runs the case; it is the same as giving no command word.
* ``check`` reads and validates the case, generates the geometry and the coarsest grids, and stops before the first time step. It writes no files, and reports every invalid option. It fails if the case is not valid.
* ``schema`` writes the schema of the cases the binary runs (see :ref:`Chap:CaseSchema`).

The ``discharge`` command
-------------------------

``discharge`` reads ``dim`` from the case and calls the binary of that dimension:

.. list-table::
   :widths: 40 60
   :header-rows: 1

   * - Command
     - What it does
   * - ``discharge new <module> <dir> [--cpp]``
     - Copies the template case of a physics module into a new directory. With ``--cpp``, it also writes a :file:`main.cpp` and a :file:`GNUmakefile` for a custom binary (below).
   * - ``discharge check case.json [path=value ...]``
     - Checks a case without running it.
   * - ``discharge run case.json [path=value ...] [-np N]``
     - Runs a case, with ``mpirun -np N`` if ``-np`` is given.
   * - ``discharge schema [--dim 2|3|RZ]``
     - Writes the schema of a dimension.
   * - ``discharge binary case.json``
     - Prints the binary that runs a case.
   * - ``discharge convert ...``
     - Converts a ParmParse input file into a case.
   * - ``discharge migrate case.json``
     - Brings a case up to the current case version.

When ``chombo-discharge`` starts, it prints the version, the run command and the parallel configuration:

.. code-block:: text

   ==========================================================================================

         _                     _                     _ _          _                          
     ___| |__   ___  _ __ ___ | |__   ___         __| (_)___  ___| |__   __ _ _ __ __ _  ___ 
    / __| '_ \ / _ \| '_ ` _ \| '_ \ / _ \ _____ / _` | / __|/ __| '_ \ / _` | '__/ _` |/ _ \
   | (__| | | | (_) | | | | | | |_) | (_) |_____| (_| | \__ \ (__| | | | (_| | | | (_| |  __/
    \___|_| |_|\___/|_| |_| |_|_.__/ \___/       \__,_|_|___/\___|_| |_|\__,_|_|  \__, |\___|

     Version:           v26.08-26-ge5f3ef39d
     Working directory: /home/robertm/Projects/chombo-discharge/Exec/Examples/Electrostatics/ProfiledSurface
     Input file:        example2d.json
     Run command:       discharge2d.ex run example2d.json
   --------------------------------------------------------------------------------
     MPI:    TRUE (12 ranks)
     OpenMP: FALSE
     HDF5:   TRUE

Serial and parallel runs
------------------------

A binary built without MPI runs serially, and writes its progress to standard output:

.. code-block:: bash

   discharge run case.json
   discharge run case.json >& status.dat

Parallel with OpenMP
____________________

When running with OpenMP one must specify the number of threads, and possibly also pin threads to CPUs.
``chombo-discharge`` is compiled with run-time thread scheduling (which defaults to static scheduling).
Prior to running with OpenMP, one should define the number of threads, thread placement, and the scheduling.
For example

.. code-block:: bash

   export OMP_NUM_THREADS=8
   export OMP_PLACES=cores
   export OMP_PROC_BIND=true
   export OMP_SCHEDULE="dynamic, 4"
   
   <binary> run case.json


Parallel with MPI
_________________

If the executable was compiled with MPI, one executes with e.g. ``mpirun`` (or one of its aliases):

.. code-block:: bash
	     
   mpirun -np 8 <binary> run case.json

On clusters, this is a little bit different and usually requires passing the above command through a batch system.
Normally, the MPI installation will map processes to cores.
One can use ``--report-bindings`` to verify the mapping.
E.g.,

.. code-block:: bash
	     
   mpirun --report-bindings -np 8 <binary> run case.json

Parallel with MPI+OpenMP
________________________

When running with both MPI and OpenMP the user must

#. Bind each MPI rank to a specified resource (e.g., a node, socket, or list of CPUs).
#. Bind OpenMP threads to resources available to each MPI rank.

For example, the following may not work as expected (because threads may bind to the same CPUs):

.. code-block:: bash

   export OMP_NUM_THREADS=4
   mpiexec -n 2 <binary> run case.json

Each MPI rank may spawn threads on the same physical cores.
With OpenMPI one can map each rank to a specified number of CPUs, and bind threads to those CPUs.
For example, on a local workstation one might do

.. code-block:: bash

   export NRANKS=2		
   export OMP_NUM_THREADS=4
   export OMP_PLACES=cores
   export OMP_PROC_BIND=true
   
   mpiexec --bind-to core --map-by slot:PE=$OMP_NUM_THREADS -n $NRANKS <binary> run case.json

MPI bindings are here bound to cores and will spawn threads only on the cores they are associated with.
It is often useful to verify this by reporting the bindings as follows:

.. code-block:: bash

   mpiexec --report-bindings --bind-to core --map-by slot:PE=$OMP_NUM_THREADS -n $NRANKS <binary> run case.json


.. important::

   More sophisticated architectures (e.g., clusters with NUMA nodes) require careful specification of MPI and thread placement (e.g., binding of MPI ranks to sockets).



.. _Chap:Slurm:

Clusters and Slurm
------------------

Compute nodes often have no Python.
``discharge binary`` prints the binary that runs a case, so a job script can call it directly:

.. code-block:: bash

   #!/bin/bash
   #SBATCH --nodes=4
   #SBATCH --ntasks-per-node=64
   #SBATCH --time=24:00:00

   export CH_OUTPUT_INTERVAL=999999999
   srun $(discharge binary case.json) run case.json

``discharge binary`` runs on the node that submits the job, or wherever the script itself starts, before ``srun`` launches the ranks.
Setting ``CH_OUTPUT_INTERVAL`` limits the :file:`pout` files to rank 0 (see :ref:`Chap:pout`).

.. _Chap:CustomBinary:

Custom binaries
---------------

The installed binaries hold every class of the physics modules.
A case that needs a class of its own, such as a new time stepper, cell tagger or physics model, runs with a custom binary built against the installation:

.. code-block:: bash

   discharge new CdrPlasma mycase --cpp
   cd mycase
   make -j8 DIM=2 main
   mpirun -np 8 ./main2d.<config>.ex run case.json

:file:`main.cpp` registers the classes of the module, then reads and runs the case:

.. code-block:: c++

   int
   main(int argc, char* argv[])
   {
     // Register the classes the cases may name, including classes of your own, before the case is read.
     Physics::CdrPlasma::registerClasses();

     ChomboDischarge::initialize(argc, argv);

     runCase();

     ChomboDischarge::finalize();
   }

Classes of your own are added to the registry of their role before ``initialize``, for example ``TimeStepper::registry().add<MyStepper>()``; the case then names them by the name of their options table.
A custom binary may also declare options of its own for the ``app`` block of the case, by setting ``dischargeApplicationOptions`` before ``initialize``, and read them with ``applicationBlock()``.
``DIM=3`` builds a 3D binary, and ``DIM=RZ`` an axisymmetric one.

.. _Chap:Version:

Version reporting
-----------------

The version string above identifies the source tree that the executable was compiled from, and is
the output of

.. code-block:: bash

   git describe --tags --always --dirty

evaluated in ``$DISCHARGE_HOME`` when the code was compiled.
A version like ``v26.08-26-ge5f3ef39d`` reads as "26 commits past tag ``v26.08``, at commit ``e5f3ef39d``", and a trailing ``-dirty`` means the working tree had uncommitted changes.
The same string is written to every plot and checkpoint file as the ``git_hash`` attribute of the HDF5 root group, so that output data can always be traced back to the code that produced it:

.. code-block:: bash

   h5dump -a /git_hash plt/simulation.step0000000.2d.hdf5

Git is not required in order to build ``chombo-discharge``.
If ``git`` is unavailable, or if the source tree is not a git repository (for example when building from a release tarball), the version is reported as ``unknown`` and the build proceeds normally.

The string is generated by :file:`Lib/GenerateGitHash.sh`, which is run from :file:`Lib/Definitions.make` and writes it into a generated header under :file:`Lib/Generated`.
That header is rewritten only when the version changes, so a new commit recompiles a single object file rather than the whole library.
Note that the version is compiled into the ``chombo-discharge`` library, and an application binary therefore reports the version of the library it was last linked against.

