.. _Chap:ExamplesAdvectionDiffusion:

AdvectionDiffusion
==================

The examples in :file:`Exec/Examples/AdvectionDiffusion` use the ``AdvectionDiffusion`` stepper, which advects and
diffuses a Gaussian blob with a ``CdrCTU`` solver and refines the mesh around it with the
``AdvectionDiffusionTagger``.
The model is described in :ref:`Chap:AdvectionDiffusionModel`.

DiagonalFlowNoEB
----------------

:file:`Exec/Examples/AdvectionDiffusion/DiagonalFlowNoEB` advects a blob with a constant velocity diagonal to the grid,
in a domain without embedded boundaries (``"geometry": {"file": "regular"}``).

* Case files: :file:`example2d.json` (2D), :file:`example3d.json` (3D).
* Run with

  .. code-block:: bash

     discharge run example2d.json -np 8

The blob, the transport coefficients and the integrator are stepper options, and the velocity is a function given in
``stepper.velocity``:

.. code-block:: json

   {
     "stepper": {
       "type": "AdvectionDiffusion",
       "integrator": "heun",
       "blob_amplitude": 1.0,
       "blob_radius": 0.1,
       "blob_center": [0, 0, 0],
       "diffco": 0.0001,
       "cfl": 0.7,
       "velocity": { "kind": "constant", "value": [1.0, 1.0, 0.0] },
       "tagger": { "type": "AdvectionDiffusionTagger", "refine_curvature": 0.1, "refine_magnitude": 0.01 }
     }
   }

The domain is :math:`[-1,1]^D` with a :math:`64^D` coarsest grid, and the simulation stops at :math:`t = 1.5`.

PipeFlow
--------

:file:`Exec/Examples/AdvectionDiffusion/PipeFlow` advects and diffuses a blob along a pipe that lies diagonally in the
xy plane.
The geometry :file:`pipe.ebg` fills a pipe of radius 0.25 with gas and makes everything outside it an electrode, so
the blob is transported through embedded boundaries.

* Case files: :file:`example2d.json` (2D), :file:`example3d.json` (3D).
* Run with

  .. code-block:: bash

     discharge run example2d.json -np 8

Compared with ``DiagonalFlowNoEB``, the blob starts at :math:`(-0.5, -0.5)`, the diffusion coefficient is larger
(``"diffco": 0.1``), and diffusion is integrated implicitly with ``"integrator": "imex"``.
The cases run 100 time steps.
