.. _Chap:WritingACase:

Writing a case
==============

This chapter writes a case from scratch: a blob of a scalar density that is advected in a rotating flow and diffuses, around a rod and a dielectric.
It uses the ``AdvectionDiffusion`` time stepper, which solves

.. math::

   \frac{\partial\phi}{\partial t} + \nabla\cdot\left(\mathbf{v}\phi - D\nabla\phi\right) = 0

with a rotating velocity field :math:`\mathbf{v}` and a constant diffusion coefficient :math:`D` (see :ref:`Chap:AdvectionDiffusionModel`).

Every option is listed in :ref:`Chap:ReferenceCase` and the pages after it.
``discharge check case.json`` reports every mistake with its path, so a case can be written a few blocks at a time and checked as it grows.

The header
----------

Every case starts with the format version and the dimension:

.. code-block:: json

   {
     "version": 1,
     "dim": "2"
   }

A binary of another dimension refuses the case.

The driver
----------

The ``driver`` block controls the run: how far to run, and when to write plot files, checkpoint files and new grids.

.. code-block:: json

   "driver": {
     "output_names": "blob",
     "max_steps": 200,
     "stop_time": 10.0,
     "plot_interval": 10,
     "checkpoint_interval": 50,
     "regrid_interval": 5
   }

The run stops at whichever of ``max_steps`` and ``stop_time`` comes first.
Plot files are written to :file:`plt/blob.step<step>.2d.hdf5`.

The mesh
--------

The ``mesh`` block sets the domain and the adaptive grids.
Vectors always have three components; the third is ignored in 2D and RZ.

.. code-block:: json

   "mesh": {
     "lo_corner": [-1, -1, 0],
     "hi_corner": [1, 1, 0],
     "coarsest_domain": [64, 64, 0],
     "max_eb_depth": 2,
     "ref_rat": [2, 2],
     "eb_ghost": 4
   }

The coarsest level has 64 by 64 cells. The geometry is resolved on two finer levels, each refined by a factor of 2, and the simulation uses them all (``max_sim_depth`` limits the levels it uses).
``CdrGodunov`` needs four ghost cells of geometry data (``eb_ghost``); with the default of 2, the run stops at the first regrid.

The geometry
------------

The ``geometry`` block names an ``.ebg`` file, written in the geometry language of `EBGeometry <https://ebgeometry.github.io/EBGeometry>`_, relative to the case directory.
``"regular"`` gives a domain without solids.

.. code-block:: json

   "geometry": {
     "file": "roddielectric2d.ebg"
   }

The values of the ``param`` declarations of the file can be set in ``geometry.params``, for example ``"params": {"rod_radius": 0.1}``.

The time stepper
----------------

The ``stepper`` block chooses the time stepper by its ``type`` and holds its options.
The blocks of its solvers and its cell tagger are inside it.

.. code-block:: json

   "stepper": {
     "type": "AdvectionDiffusion",
     "verbosity": -1,
     "advection": true,
     "diffusion": true,
     "integrator": "imex",
     "diffco": 0.001,
     "omega": 1.0,
     "blob_amplitude": 1.0,
     "blob_radius": 0.05,
     "blob_center": [0, 0.25, 0],
     "cfl": 0.8,
     "min_dt": 0.0,
     "max_dt": 1e99,
     "cdr": {
       "type": "CdrGodunov",
       "*": {
         "plt_vars": ["phi", "vel"]
       }
     }
   }

``cdr`` is the block of the convection-diffusion-reaction solver, whose class is chosen by its ``type``.
A solver that holds species, such as the CDR solvers, has its options under ``"*"``, and they apply to every species.
Options the block leaves out take their defaults; ``AdvectionDiffusion`` options without a default must be given (:ref:`Chap:ReferenceAdvectionDiffusion`).

Refining the grid
-----------------

The cell tagger decides which cells are refined. It is a block of the time stepper.
The ``ExpressionTagger`` refines and coarsens by conditions on expressions of the variables the time stepper publishes (see :ref:`Chap:CaseTaggers`):

.. code-block:: json

   "tagger": {
     "type": "ExpressionTagger",
     "refine": [
       { "name": "steep", "value": "norm(grad(stepper.cdr.phi)) * dx_max", "above": 0.01 }
     ],
     "coarsen": [
       { "name": "flat", "value": "norm(grad(stepper.cdr.phi)) * dx_max", "below": 0.001 }
     ]
   }

A cell is refined where the change of the density across a cell is larger than 0.01, and coarsened where it is smaller than 0.001.

Derived variables and integrals
-------------------------------

The ``derived`` block adds variables to the plot files, and the ``integrals`` block writes integrals to :file:`integrals.<segment>.csv` for every plot file (see :ref:`Chap:DerivedVariables` and :ref:`Chap:Integrals`):

.. code-block:: json

   "derived": {
     "radius": "norm(pos)",
     "flux": "stepper.cdr.phi * stepper.cdr.vel"
   },
   "integrals": {
     "mass": { "integrand": "stepper.cdr.phi", "over": "volume" }
   }

Running it
----------

Put the blocks together in :file:`case.json`, copy :file:`roddielectric2d.ebg` from the ``AdvectionDiffusion`` template (``discharge new AdvectionDiffusion tmp``), and run:

.. code-block:: bash

   discharge check case.json
   discharge run case.json -np 4

:file:`parameters.0.json` in the output directory holds the case with every option the run used, defaults included.
It is a complete case, and a good starting point for the next one.
