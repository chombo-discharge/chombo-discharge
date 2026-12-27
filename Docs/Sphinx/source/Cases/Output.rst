.. _Chap:OutputFiles:

Output
======

Mesh data from ``chombo-discharge`` simulations is by default written to HDF5 files, and if HDF5 is disabled ``chombo-discharge`` will not write any plot or checkpoint files. 
In addition to plot files, MPI ranks can output simulation meta-information to separate files so that the simulation progress can be monitored individually for each rank. 

``chombo-discharge`` comes with controls for adjusting output.
The option ``driver.output_directory`` sets where output files are placed.
This directory is relative to the location where the application is run.
If this directory does not exist, ``chombo-discharge`` will create it. 
It will also create the following subdirectories given in :numref:`Tab:OutputDirectories`.

.. _Tab:OutputDirectories:
.. list-table:: Simulation output organization.
   :widths: 10 70
   :header-rows: 1

   * - Folder
     - Explanation
   * - :file:`chk`
     - Checkpoint files (these are used for restarting simulations from a specified time step). 
   * - :file:`crash`
     - Plot files written if a simulation crashes. 
   * - :file:`geo`
     - Plot files for geometries (if you run with ``driver.geometry_only`` set to ``true``). 
   * - :file:`mpi`
     - Information about individual MPI ranks, such as computational loads or memory consumption per rank. 
   * - :file:`plt`
     - All plot files.
   * - :file:`regrid`
     - Plot files written during regrids (with ``driver.write_regrid_files``).
   * - :file:`restart`
     - Plot files written during restarts (with ``driver.write_restart_files``).

The reason for the output folder structure is that ``chombo-discharge`` can end up writing thousands of files per simulation and we feel that having a directory structure helps us navigate simulation data.  

Fundamentally, there are only two types of HDF5 files written:

1. Plot files, containing plots of simulation data.
2. Checkpoint files, which are binary files used for restarting a simulation from a given time step. 

The driver writes the output files at the intervals of ``driver.plot_interval`` (or ``driver.output_dt``) and ``driver.checkpoint_interval``, and each solver chooses what goes into the plot files with its ``plt_vars`` option.
For example, the CDR solvers can plot the density ``phi``, the drift velocity ``vel``, the diffusion coefficient ``dco``, the source term ``src`` and the flux at the embedded boundary ``ebflux``:

.. code-block:: json

   "cdr": {
     "type": "CdrCTU",
     "*": { "plt_vars": ["phi", "vel"] }
   }

An empty list, ``[]``, plots none of the solver's variables.
The plotted variables are named as described in :ref:`Chap:CaseVariables`, and the ``derived`` block adds variables of its own.

.. _Chap:pout:

Process output
--------------

By default, ``Chombo`` will write a process output file *per MPI process* and this file will be named :file:`pout.n` where ``n`` is the MPI rank.
With MPI, ``chombo-discharge`` writes these files to :file:`pout/segment_<s>/` in the output directory (``driver.output_directory``), where ``<s>`` is the run segment of the launch (see :ref:`Chap:RunSegments`), so that every launch keeps its own files.
A serial run writes no process output files: its output goes to standard output.
They are *not* related to plot files or checkpoint files.
However, ``chombo-discharge`` prints information to these files as simulations advance (for example by displaying information of the current time step, or convergence rates for multigrid solvers).
To see information regarding the latest time steps, simply print a few lines in these files, e.g.

.. code-block:: bash

   tail -200 pout/segment_0/pout.0

While it is possible to monitor the evolution of ``chombo-discharge`` for each MPI rank, most of these files contain redundant information.
To adjust the number of files that will be written, ``Chombo`` can read an environment variable ``CH_OUTPUT_INTERVAL`` that determines which MPI ranks write :file:`pout.n` files. 
For example, if you only want the master MPI rank to write :file:`pout.0`, you would do

.. code-block:: bash

   export CH_OUTPUT_INTERVAL=999999999

.. important::
   
   If you run simulations at high concurrencies, you *should* turn off the number of process output files since they impact the performance of the file system.

Other files
-----------

The output directory also holds

* :file:`run.log`, the run log, and :file:`parameters.<s>.json`, the options of each run segment (see :ref:`Chap:RunSegments` and :ref:`Chap:ParameterTable`);
* :file:`integrals.<s>.csv`, the integrals of each run segment, if the case has an ``integrals`` block (see :ref:`Chap:Integrals`).

.. _Chap:Visualization:

Visualization
-------------

``chombo-discharge`` output files are always written to HDF5.
The plot files will reside in the ``plt`` subfolder where the application was run.
On a grid whose spacing differs between directions, each level of a plot file carries its spacing as a vector (``vec_dx``) and its refinement ratio per direction (``vec_ref_ratio``), as in ``Chombo``'s anisotropic format, instead of the scalars ``dx`` and ``ref_ratio``.
The plotted boundary area is the area in units of a face normal to :math:`x` (see :ref:`Chap:SpatialDiscretization`), and the plotted normal is the physical unit normal.

Currently, we have only used `VisIt <https://visit-dav.github.io/visit-website/>`_ for visualizing the plot files.
Learning how to use VisIt is not a part of this documentation; there are great tutorials on the `VisIt website <https://visit-dav.github.io/visit-website/>`_.
