.. _Chap:Testing:

Code testing
============

To ensure the integrity of ``chombo-discharge``, we include tests in

* :file:`$DISCHARGE_HOME/Exec/Tests` for a functional test suite.
* :file:`$DISCHARGE_HOME/Exec/Convergence` for code verification tests.

.. _Chap:TestSuite:

Test suite
----------

To make sure ``chombo-discharge`` compiles and runs as expected, we include a test suite that runs functional tests of many ``chombo-discharge`` components.
The tests are defined in :file:`$DISCHARGE_HOME/Exec/Tests`, and are organized by application type.
Most tests are case files run by the shared executable of :file:`$DISCHARGE_HOME/Exec/Discharge`, which ``--compile`` builds; a few tests have a :file:`main.cpp` of their own, typically to compare with an exact solution.
Without ``--compare``, every test is a crash check: it must run to the end without failing.

Running the test suite
______________________

To do a clean compile and run of all tests, navigate to ``$DISCHARGE_HOME/Exec/Tests`` and execute the following:

.. code-block:: bash

   python3 tests.py --compile --clean --silent --no_exec -cores X

where ``X`` is the number of cores to use when compiling.
The build options that are not given (``-mpi``, ``-hdf``, ``-dim`` and so on) are taken from :file:`Make.defs.local`.


Advanced configuration
______________________

The following options are available for running the various tests:

* ``--compile`` Compile all tests. 
* ``--clean`` Do a clean recompilation.
* ``--silent`` Turn off terminal output.
* ``--benchmark`` Generate benchmark files.
* ``--no_exec`` Compile, but do not run the test.
* ``--compare`` Run, and compare with benchmark files.
* ``-tolerance <number>`` With ``--compare``, accept differences up to this fraction of the largest value of each plotted variable: the files match if :math:`\max|a-b| \leq \epsilon \max|b|` for every variable, where :math:`b` is the benchmark and the maxima are over the finite values. NaNs and infinities must be at the same places, and the grids must be identical. This needs the Python modules ``h5py`` and ``numpy``. Without it, the comparison is exact.
* ``-dim <2/3/RZ>`` Run only the tests of one dimension; ``RZ`` selects the axisymmetric tests.
* ``-mpi <true/false>`` Use MPI or not.
* ``-hdf <true/false>`` Use HDF5 or not.  
* ``-openmp <true/false>`` Use OpenMP or not.
* ``-petsc <true/false>`` Compile with PETSc.
* ``-debug <true/false>`` Build with debug symbols and assertions.
* ``-opt <high/true/false>`` Optimization level.
* ``-particle_precision <double/float>`` Particle payload precision, see :ref:`Chap:ParticlePrecision`.
* ``-cores <number>`` The number of cores, used both for ``make -j`` and for ``mpirun -np`` (default 2). Benchmarks and comparisons must use the same value, since the domain decomposition depends on it.
* ``-exec_mpi <string>`` MPI run command (default ``mpirun``).
* ``-suites <string>`` Run a specific application test suite.
* ``-tests <string>`` Run a specific test.
* ``-names_report <file>`` With ``--compare``, compare the data of files whose variable names differ but whose number of variables agrees, and append the pairs of names to the file.

For example, to compile with MPI and HDF5 enabled:

.. code-block:: text

   python3 tests.py --compile --clean --silent --no_exec -mpi=true -hdf=true -cores 8

If one only wants to compile a specified test suite:

.. code-block:: text

   python3 tests.py --compile --clean --silent --no_exec -mpi=true -hdf=true -cores 8 -suites Electrostatics

One can also restrict the tests to specific dimensionality, e.g.

.. code-block:: text

   python3 tests.py --compile --clean --silent --no_exec -mpi=true -hdf=true -cores 8 -suites Electrostatics -dim=2

Test definitions
________________

Each suite is a file :file:`Exec/Tests/<Suite>.ini`, with one section per test:

.. code-block:: ini

   [AdvectionDiffusion/Godunov2d]
     directory     = AdvectionDiffusion/Godunov
     dim           = 2
     exec          = main
     binary        = shared
     input         = regression2d.json
     output        = AdvectionDiffusion2d
     benchmark     = AdvectionDiffusion2d_benchmark
     nsteps        = 10
     plot_interval = 5
     restart       = 0
     restart_check = 5
     restart_exact = true

* ``directory``: the directory of the test, relative to :file:`Exec/Tests`.
* ``dim``: the dimension, ``2``, ``3`` or ``RZ``.
* ``binary``: ``shared`` runs the case with the shared executable; without it, the test runs the executable compiled from the :file:`main.cpp` of its directory, named by ``exec``.
* ``input``: the case file.
* ``output`` and ``benchmark``: the names of the plot files of the run and of the benchmark, written to :file:`plt` in the test directory.
* ``nsteps`` and ``plot_interval``: the number of time steps and the steps between plot files.
* ``restart``: the step the run restarts from; 0 starts fresh.
* ``restart_check``: after the run, restart from the checkpoint of this step under the name ``<output>_restart``. With ``--compare``, the plot files of the restart are compared with those of the benchmark's restart.
* ``restart_exact``: also compare the plot files of the restart with those of the run that did not restart. Tests that draw random numbers set it to ``false``, because the random numbers are seeded anew on restart.
* ``restart_relative``: accept differences up to this fraction of each value in that comparison, for tests whose restart sums in another order.
* ``petsc``: the test needs PETSc.

A plot file without a counterpart, or a restart check that writes no plot files, fails the comparison.
The names of the plotted variables are compared as well as the data.

Using benchmark files
_____________________

The test suite can generate benchmark files which can later be compared against new test suite output files.
This is often a good idea if one wants to ensure that modifications to the ``chombo-discharge`` source code do not unintentionally change the output of computer simulations. 
In this case one can run the test suite and generate benchmark files *before* adding changes to ``chombo-discharge``.
Once the code development is completed, the benchmark files can later be bit-wise (using `h5diff <https://support.hdfgroup.org/HDF5/doc/RM/Tools/h5diff.htm>`_) compared against the results of a later test suite.
The comparison is run with ``--exclude-attribute /``, which skips the attributes of the HDF5 root group.
Those attributes include the version of the code that wrote the file (see :ref:`Chap:Version`), which differs between the benchmark and the comparison run by construction.
The simulation data itself, and the per-level attributes, are compared as usual.

This consists of the following steps:

#. *Before* making changes to ``chombo-discharge``, generate benchmark files with

   .. code-block:: text

      python3 tests.py --compile --clean --silent --benchmark -mpi=true -hdf=true -cores 8

#. Make the required changes to the ``chombo-discharge`` code.

#. Run the test suite again, and compare benchmark and output files as follows:

   .. code-block:: text

      python3 tests.py --compile --clean --silent --compare -mpi=true -hdf=true -cores 8

When running the tests this way, the output files are bit-wise compared and a warning is issued if the files do not exactly match.

.. note::

   Benchmark files are not part of the repository; they are generated locally.
   A test that fails to compile is not compared, so check that every test has benchmark and output files before trusting a clean comparison.

.. _Chap:AutomatedTests:      

Automated testing
-----------------

On `GitHub <https://github.com/chombo-discharge/chombo-discharge>`_, the test suite is integrated with GitHub actions and is automatically run when opening a pull request for review. 
In general, all tests must pass before a pull request can be merged.
The test status can be observed either in the pull request, or at `<https://github.com/chombo-discharge/chombo-discharge/actions>`_.
The automated tests run ``chombo-discharge`` with ``DEBUG=TRUE`` and ``OPT=FALSE`` in order to catch assertion errors or other places where the code might break.
An ``Install`` job installs ``chombo-discharge`` with ``make install``, then checks every template and builds and checks a custom binary against the installation.

The automated tests will clone, build, and run the ``chombo-discharge`` test suite for various configurations:

* Parallel and serial.
* With or without HDF5 and OpenMP.
* In 2D and 3D, and one axisymmetric configuration.

The runs are crash checks; they do not compare with benchmark files.

The tests are run with the following compiler suites:

* GNU.
* Intel oneAPI.

.. _Chap:ConvergenceTests:  

Convergence testing
-------------------

To ensure that the various components in ``chombo-discharge`` converge at desired truncation order, many modules are equipped with their own convergence tests.
These are located in :file:`$DISCHARGE_HOME/Exec/Convergence`.
The tests are too extensive to include in continuous integration, and they must be run locally like a regular ``chombo-discharge`` application.
Our approach for convergence testing is found in :ref:`Chap:VV`.

.. _Chap:PerformanceProfiling:

Performance profiling
---------------------

There are two ways to run performance profiling of ``chombo-discharge``:

* A posteriori profiling using Chombo macros.
  Most routines in ``chombo-discharge`` use these macros and they will compute the wall clock time spent in each routine.

  The timers are compiled out by the provided makefiles.
  To use them, build with ``USE_TIMER=TRUE``, either in :file:`Make.defs.local` or on the command line, and set ``CH_TIMER=1`` in the shell where you run your application.
  E.g,

  .. code-block:: bash

     make -j8 USE_TIMER=TRUE
     export CH_TIMER=1

  The library names do not depend on ``USE_TIMER``, so changing it requires a clean rebuild of ``Chombo`` and ``chombo-discharge`` (``make pristine``).

  The ``Chombo`` will not only compute the time spent in each function, but also figure out the parent-child relation between functions, and present the output as a hierarchical structure.
  This is often useful when optimizing functions at the development stage. 

  .. warning::

     ``Chombo``'s timers are not meant to be used with many time steps.
     For efficient use, it is best to use it for a single time step.

* In-place profiling using the ``chombo-discharge`` ``Timer`` class (see :doxy:`Timer <classTimer>` for the C++ API).
  
  Some classes in ``chombo-discharge`` use the ``Timer`` class, and can be used for run-time evaluations of function costs and load imbalance.

  .. warning::

     The ``Timer`` class incurs large performance penalties at high concurrencies (1K CPU cores and above).
