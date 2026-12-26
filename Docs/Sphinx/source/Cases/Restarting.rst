.. _Chap:RestartingSimulations:

Restarting simulations
======================

Restarting simulations is done in exactly the same way as running simulations, although the user must set the ``driver.restart`` parameter.
For example,

.. code-block:: bash

   discharge run case.json -np 32 driver.restart=10

will restart from step 10.

Specifying anything but an integer is an error.
When a simulation is restarted, ``chombo-discharge`` will look for a checkpoint file with the ``driver.output_names`` variable and the specified restart step.
It will look for this file in the subfolder :file:`/chk` relative to the execution directory.

If the restart file is not found, restarting will not work and ``chombo-discharge`` will abort.
You must therefore ensure that your executable can locate this file.
This also implies that you cannot change the ``driver.output_names`` or ``driver.output_directory`` variables during restarts, unless you also change the name of your checkpoint file and move it to a new directory.

.. note::

   If you set ``driver.restart=0``, you will get a fresh simulation.

Checkpoint file format
----------------------

The solvers and time steppers declare the data they checkpoint, and ``Driver`` writes it in one of two formats, chosen by the option ``driver.use_old_checkpoint``:

* ``false`` (the default): the mesh variables of a level are written as one multi-component data set per realm and phase, and every particle set as a data set of its own.
  This makes far fewer HDF5 operations per checkpoint file.
* ``true``: every mesh variable and every particle set is written as a data set of its own, the layout of older versions of ``chombo-discharge``.

The same input selects the format that a restart reads, so a checkpoint file must be restarted with the setting it was written with.
A restart with the other setting stops with an error that names the setting to use.
Checkpoint files written by older versions are restarted with ``driver.use_old_checkpoint`` set to ``true``.
The exception is ``ItoKMC`` checkpoint files from the versions in which ``ItoKMC`` alone wrote batched data sets, with names that start with ``ItoKMC::``: they cannot be restarted with either setting.

A restart stops with an error that names the variable or particle set if the checkpoint file lacks one that the simulation reads.
This happens, for example, when ``stepper.ito.*.checkpointing`` is changed between ``particles`` and ``numbers``, when a species is added, or when the file was written by a version that did not checkpoint the variable.

.. _Chap:RunSegments:

Run segments and the run log
----------------------------

Every launch of a simulation is a numbered *run segment* of its output directory.
The first launch in a directory is segment 0, and each further launch gets the next number.
The parent of a restarted segment is the segment that wrote the checkpoint file it restarts from; every checkpoint file records the segment that wrote it.

The output directory holds the run log :file:`run.log`, to which every launch appends.
Each line is one JSON object with a ``record`` field and the ``segment`` it belongs to:

* ``segment_start``: the wall-clock time, the git description of the executable, the executable, the case, the number of MPI ranks and OpenMP threads, and for a restart the checkpoint file with its step and time and the parent segment.
  The parent is ``null`` if the checkpoint file was written by a version that did not record segments.
* ``file``: a plot file (``kind`` is ``plot``) or checkpoint file (``kind`` is ``checkpoint``) that the segment wrote, with its step and time.
* ``regrid``: a regrid, with the step, the time and the finest level.
* ``superseded``: the outputs of earlier segments that the segment superseded (see below).
* ``parameters``: the parameter table of the segment (see :ref:`Chap:ParameterTable`), with the differences from the table of the checkpoint file it restarts from, or ``null`` for a fresh start or a checkpoint file without a table.
* ``parameters_changed``: the differences in the parameter table after the case file changed while running, with the step after which it was read again.
* ``segment_end``: the reason the segment ended, with the final step and time.
  The reason is ``stop_time``, ``max_steps``, ``time_stepper`` (the time stepper stopped the simulation), ``geometry_only`` or ``aborted``.

A segment without a ``segment_end`` record did not finish: it was killed or stopped by an error.

A launch that restarts from step ``N`` supersedes the outputs of earlier segments with a step beyond ``N``, which it would otherwise overwrite one at a time or leave mixed with its own.
A fresh start supersedes all of them.
Only outputs of the current dimension are superseded:

* in :file:`plt`, :file:`chk`, :file:`regrid`, :file:`restart`, :file:`crash`, :file:`mpi/memory` and :file:`mpi/loads` of the output directory, the files named ``<output_names>.<kind><step>.<dim>d.<ext>`` as ``Driver`` writes them, where ``<output_names>`` is ``driver.output_names`` exactly;
* the particle plot files :file:`particles/<species>/<species>.step<step>.<dim>d.h5part`.

The particle plot files are written to :file:`particles` in the directory the simulation runs in, not the output directory, and their names carry no ``driver.output_names``.
Runs that share a run directory therefore share them, and a launch sets aside the particle plot files of the other runs as well.

The input ``driver.superseded`` says what happens to the superseded files:

* ``move`` (the default): they are moved to :file:`superseded/segment_<s>/` in the output directory, where ``<s>`` is the superseding segment, under the same relative paths.
  :file:`plt` and :file:`chk` then hold one consistent series.
  A superseded checkpoint file of a simulation with polyhedral geometry reads its graph file from its own directory, so the graph file goes with it: it is copied on a restart, which still reads it, and moved on a fresh start, which writes a new one.
* ``keep``: they are left where they are.
* ``delete``: they are deleted.
  The graph file of a simulation with polyhedral geometry is not deleted, because every checkpoint file of the simulation reads the same graph file: a restart still reads it, and a fresh start replaces it.

Either way, the ``superseded`` record lists them.
No file is ever overwritten.
If a file cannot be moved or deleted, the launch stops with an error before it writes any output.
No file is overwritten or lost: the files handled before the failure are listed in the ``superseded`` record, and the files that could not be handled in :file:`pout/segment_<s>/pout.0` (standard output for a serial run).
A launch with ``driver.geometry_only`` set to ``true`` supersedes nothing.

To restart from a superseded checkpoint file, copy it back into :file:`chk` in the output directory, together with its graph file for polyhedral geometry, and restart as usual.
Pointing ``driver.output_directory`` into :file:`superseded` instead starts a separate run log there, whose parent segment refers to the run log of the original output directory.

.. _Chap:ParameterTable:

Parameter table
---------------

Once every class has read its block, a launch writes the case with the value of every option, defaults included, to :file:`parameters.<s>.json` in the output directory, where ``<s>`` is the run segment.
The blocks that classes read whole, such as an inline chemistry, are as in the case.
Every checkpoint file stores the table of the run that wrote it.

A restart takes its values from the case, never from the checkpoint file.
The ``parameters`` record of the restarted segment lists each value that differs from the table of the checkpoint file, by its JSON pointer, with the value in each table:

.. code-block:: json

   {"record": "parameters", "segment": 1, "file": "parameters.1.json",
    "changes": {"/driver/restart": {"from": 0, "to": 5}, "/stepper/cfl": {"from": 0.8, "to": 0.4}}}

The differences are also written to :file:`pout.0`.
When the case file changes while running, the differences in the table are recorded in a ``parameters_changed`` record.
Values given on the command line take precedence over the case file, so changing them in the file changes nothing.

Restarting with polyhedral geometry
-----------------------------------

With ``driver.geometry_generation = polyhedral``, a simulation that writes checkpoints (``driver.checkpoint_interval > 0``) also writes the geometry, once, to :file:`chk/<output_names>.graph.<dim>d.hdf5`.
The file holds the grids the geometry was generated on and, for every cell the implicit function was evaluated in, what it gave: the cell and face states and the surface of every cut cell.
Every checkpoint records the file, relative to its own directory, together with an identifier the file carries.
Any simulation that generates its geometry -- a new one, or a restart from a checkpoint without a graph file -- writes a new graph file and replaces one of the same name.

A restart reads the geometry from that file instead of generating it, so the simulation continues on exactly the geometry it was checkpointed with, on any number of MPI ranks.
The settings the geometry was generated with -- the refinement angle (``geometry.refine_angles``, or ``driver.refine_angles``), ``driver.refine_electrodes``, ``driver.refine_dielectrics``, and the EB tile sizes and ghost cells -- are then taken from the file for the geometry, and each one that differs in the case is reported in :file:`pout.0`.
The grid tags still use the values in the case, since they may change during a run; only the geometry is fixed by the file.
The restart aborts if

* the graph file is missing, or carries another identifier, which happens when another simulation with the same ``driver.output_names`` has written over it;
* the graph file lacks part of its header, or its tables are inconsistent, so it is not a complete graph file;
* the case adds or removes a dielectric, so that the geometry has other phases than the file holds;
* the domain, its lower corner, the grid spacing or ``mesh.max_eb_depth`` differ from those the file was written with, since the stored geometry does not fit another index space;
* the case asks for more EB ghost cells than the file was written with.

A checkpoint written without a graph file, by an older version or by another geometry generator, is restarted with the geometry generated from the case, as before.
