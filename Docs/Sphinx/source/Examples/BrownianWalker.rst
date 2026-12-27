.. _Chap:ExamplesBrownianWalker:

BrownianWalker
==============

The example in :file:`Exec/Examples/BrownianWalker` builds on the ``BrownianWalker`` module, which is described in
:ref:`Chap:BrownianWalkerModel`.

ParticleMerge
-------------

:file:`Exec/Examples/BrownianWalker/ParticleMerge` measures what the super-particle merging of ``ItoSolver`` does to a
particle population that is already correct, so that every deviation it reports is caused by the merge.

``ParticleMergeStepper`` derives from ``BrownianWalkerStepper``.
Before every advance, it seeds ``new_particles_per_cell`` fresh unit-weight particles per cell on top of whatever
survived the previous merge; the base stepper then transports the union and merges it back down to the
``particles_per_cell`` of the ``ItoSolver``.
Repeating this exposes errors that compound over many steps.
The cases turn diffusion off and use a constant velocity, so the population translates rigidly and stays uniform, and
there is no geometry and no chemistry.

``ParticleMergeTagger`` refines a fixed slab that spans the domain in all but one direction, so the coarse-fine
boundary is a flat plane that does not move.
The report is broken out per level: sub-cell position histograms and their Fourier amplitudes, the sub-cell spread,
the per-cell density before and after the merge, the density against the position of the cell within its patch, and
the weight distribution of the particles in each cell.
The :file:`README.md` of the example explains each quantity.

* Case files: :file:`example2d.json` (2D, writes the particles), :file:`example3d.json` (3D, writes the statistics).
* The stepper and tagger are compiled into the program of the example:

  .. code-block:: bash

     make -j8 DIM=2
     mpirun -np 8 ./main2d.<config>.ex example2d.json

The settings worth changing are in the stepper, its tagger and the shared ``ItoSolver`` options:

.. code-block:: json

   {
     "stepper": {
       "type": "ParticleMergeStepper",
       "diffusion": false,
       "velocity_field": "constant",
       "constant_velocity": [0, 1, 0],
       "new_particles_per_cell": 32,
       "print_stats": false,
       "plot_particles": true,
       "ito": {
         "type": "ItoSolver",
         "*": { "particles_per_cell": [16], "merge_method": "kd_amr", "kd_partition": "weight", "kd_placement": "centroid" }
       },
       "tagger": {
         "type": "ParticleMergeTagger",
         "ref_boxes": [{ "lo": [-1.0, -0.1, -1.0], "hi": [1.0, 0.1, 1.0], "level": 2 }]
       }
     }
   }

``print_stats`` writes the per-level report to :file:`pout.0` on every step, and ``plot_particles`` writes the
particles to H5Part files in :file:`particles/`.
Changing ``merge_method``, ``kd_placement`` and ``kd_partition`` compares the merge algorithms, and changing
``ref_boxes`` moves the refined slab (an empty list runs on a single level).
