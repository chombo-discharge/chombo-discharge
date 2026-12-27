.. _Chap:ExamplesElectrostatics:

Electrostatics
==============

The examples in :file:`Exec/Examples/Electrostatics` solve the Poisson equation once with the ``FieldStepper``,
described in :ref:`Chap:ElectrostaticsModel`, and write the potential and the electric field to the plot files.
They take no time steps (``"driver": {"max_steps": 0}``).
The electrodes, dielectrics and their permittivities are defined in the ``.ebg`` geometry, and the domain boundary
conditions in ``stepper.field``:

.. code-block:: json

   {
     "geometry": { "file": "profile_2d.ebg" },
     "stepper": {
       "type": "FieldStepper",
       "field": {
         "type": "FieldSolverGMG",
         "bc.x.lo": ["dirichlet", 0.0],
         "bc.x.hi": ["dirichlet", 0.0],
         "bc.y.lo": ["dirichlet", 0.0],
         "bc.y.hi": ["neumann", 0.0]
       }
     }
   }

Mesh refinement around the geometry is set by ``driver.refine_electrodes``, ``driver.refine_dielectrics`` and
``driver.refine_angles``.

Armadillo
---------

:file:`Exec/Examples/Electrostatics/Armadillo` computes the electric field around a single electrode in the shape of an
armadillo.
The geometry :file:`armadillo.ebg` reads the surface mesh :file:`armadillo.stl`.

* Case files: :file:`armadillo3d.json` (3D only).
* Run with MPI; it takes several minutes:

  .. code-block:: bash

     discharge run armadillo3d.json -np 8

The figure shows the electric field magnitude on the surface, at an effective resolution of :math:`512^3`.

.. image:: ../../../../Exec/Examples/Electrostatics/Armadillo/ElectricField.png
   :width: 50%

DielectricVoid
--------------

:file:`Exec/Examples/Electrostatics/DielectricVoid` verifies the field solver against an exact solution.
A gas void (a sphere in 3D, a cylinder in 2D) sits inside a dielectric, in a uniform field set up by the potentials 0
and 1 on the low and high y sides of the domain.
The void is small compared to the domain, so the exact solution is that of a void in an infinite dielectric: a uniform
field inside the void, and the uniform field plus a dipole outside it.

After the solve, the program compares the computed potential, the computed field at cell centers and centroids, and
the field of the exact potential, with the exact solution in the cells near the void.
The errors are written to :file:`pout.0` per phase, level and cell type (regular or cut), together with the cut cells
with the largest error.
Neglecting the images of the dipole in the domain sides gives the exact solution an error of the order of
:math:`(r/L)^2` in 2D and :math:`(r/L)^3` in 3D, where :math:`r` is the void radius and :math:`L` the domain size,
which bounds how small the measured errors can become.

* Case files: :file:`example2d.json` (2D), :file:`example3d.json` (3D).
* The diagnostics are compiled into the program of the example. Build with ``USE_PETSC=TRUE`` to be able to use
  ``FieldSolverAMG`` as well as ``FieldSolverGMG``:

  .. code-block:: bash

     make -j8 USE_PETSC=TRUE MPI=TRUE DIM=2
     mpirun -np 8 ./main2d.<config>.ex example2d.json

The void radius and permittivity are geometry parameters, which the program also reads for the exact solution, and
the ``app`` block sets the number of worst cut cells to list and the distance (in void radii) of the cells in the
diagnostics:

.. code-block:: json

   {
     "geometry": { "file": "void.ebg", "params": { "radius": 5e-05, "permittivity": 5.0 } },
     "app": { "num_worst": 10, "max_radius": 3.0 }
   }

The field solver is the class of ``stepper.field``.
To also refine a box, e.g. to put the whole void on the finest level, add a ``RefinementBoxTagger`` to the stepper and
set ``driver.initial_regrids`` to 1:

.. code-block:: json

   {
     "tagger": {
       "type": "RefinementBoxTagger",
       "buffer": 0,
       "ref_boxes": [{ "lo": [-7.5e-05, -7.5e-05, 0.0], "hi": [7.5e-05, 7.5e-05, 0.0], "level": 6 }]
     }
   }

GECReferenceCell
----------------

:file:`Exec/Examples/Electrostatics/GECReferenceCell` computes the field in the GEC reference cell (:file:`gec.ebg`):
two electrode assemblies facing each other across a gap, each an inner electrode (the lower one live), a ring electrode
around it and an insulator behind both, inside a grounded vessel.

* Case files: :file:`example2d.json` (2D), :file:`example3d.json` (3D). The 2D case uses refinement ratios that
  alternate between 4 and 2 (``"ref_rat": [4, 2, 4, 2, 4, 2]``).
* Run with

  .. code-block:: bash

     discharge run example2d.json -np 8

MechShaft
---------

:file:`Exec/Examples/Electrostatics/MechShaft` computes the field around a simplified mechanical bushing: a grooved
dielectric shaft through a live hollow electrode (:file:`shaft.ebg`).

* Case files: :file:`example2d.json` (2D), :file:`example3d.json` (3D). The 3D case takes a few minutes.
* Run with

  .. code-block:: bash

     discharge run example3d.json -np 8

The figure shows the electric field magnitude sliced through the center of the domain.

.. image:: ../../../../Exec/Examples/Electrostatics/MechShaft/example3d.png
   :width: 100%

PETSc
-----

:file:`Exec/Examples/Electrostatics/PETSc` solves the ``ProfiledSurface`` problem with ``FieldSolverAMG``, which
assembles the electrostatic operator as a PETSc matrix and solves it with a PETSc Krylov method preconditioned by
algebraic multigrid.
The case files are those of ``ProfiledSurface`` with a ``FieldSolverAMG`` block in ``stepper.field``.
Its embedded-boundary stencils (``eb_order = 1``, ``eb_weight = 4``) are those of ``FieldSolverGMG`` with
``gmg_bc_order = 1`` and ``gmg_bc_weight = 4``, so the plot files can be compared with those of ``ProfiledSurface``.

* Case files: :file:`example2d.json` (2D), :file:`example3d.json` (3D), and the coarser :file:`regression2d.json` and
  :file:`regression3d.json` for the test suite.
* PETSc must be installed, ``PETSC_DIR`` set, and the binaries built with ``USE_PETSC=TRUE``. Run with

  .. code-block:: bash

     discharge run example2d.json -np 8

The solver settings are PETSc options in ``stepper.field``:

.. code-block:: json

   {
     "field": {
       "type": "FieldSolverAMG",
       "ksp_type": "gmres",
       "pc_type": "gamg",
       "amg_smoother_ksp": "chebyshev",
       "amg_smoother_pc": "sor",
       "ksp_rtol": 1e-10,
       "petsc_verbosity": 1,
       "eb_order": 1,
       "eb_weight": 4
     }
   }

``petsc_verbosity`` prints the residual at every Krylov iteration (1), the true residual as well (2), and the solver
and preconditioner (3).
Other PETSc options are given with the prefix ``-fieldsolveramg_`` through the ``PETSC_OPTIONS`` environment variable,
e.g. ``PETSC_OPTIONS="-fieldsolveramg_ksp_view"``.

ProfiledSurface
---------------

:file:`Exec/Examples/Electrostatics/ProfiledSurface` computes the field around a live wheel electrode above a
dielectric plate with a profiled surface (:file:`profile_2d.ebg`, :file:`profile_3d.ebg`), with ``FieldSolverGMG``.

* Case files: :file:`example2d.json` (2D), :file:`example3d.json` (3D).
* Run with

  .. code-block:: bash

     discharge run example2d.json -np 8

.. image:: ../../../../Exec/Examples/Electrostatics/ProfiledSurface/2d.png
   :width: 48%

.. image:: ../../../../Exec/Examples/Electrostatics/ProfiledSurface/3d.png
   :width: 48%
