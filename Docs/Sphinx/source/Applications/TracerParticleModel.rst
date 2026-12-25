.. _Chap:TracerParticleModel:

Tracer particle model
=====================

The tracer particle model advects massless particles passively in a prescribed, stationary velocity field,

.. math::

   \frac{d\mathbf{X}}{dt} = \mathbf{v}\left(\mathbf{X}\right),

using a :ref:`Chap:TracerParticleSolver`.
It exists to demonstrate that solver: the velocity is stored on the mesh, interpolated to the particles, and the particles are deposited back on the mesh for output.

.. tip::

   The source code is located in :file:`$DISCHARGE_HOME/Physics/TracerParticle`.
   The time stepper is :doxy:`TracerParticleStepper <classPhysics_1_1TracerParticle_1_1TracerParticleStepper>`, which implements :ref:`Chap:TimeStepper`.

Velocity field and initial particles
------------------------------------

``velocity_field`` selects one of two fields:

* ``"diagonal"``: unit velocity (1 m/s) in every coordinate direction.
* ``"rotational"`` (the default): a solid-body rotation about the :math:`z`-axis with angular velocity 1/s, :math:`\mathbf{v} = (-y, x, 0)`.

The field is set on the mesh at the start and after every regrid and restart.
``initial_particles`` particles (10000 by default) of unit weight are drawn uniformly over the domain (uniformly in volume in RZ), and those inside the embedded boundary are removed.

Time stepping
-------------

The particle positions are integrated with the explicit Euler method, Heun's method, or the classical fourth-order Runge-Kutta method, selected by ``integration`` (``"euler"``, ``"rk2"`` or ``"rk4"``, the default).
Each stage interpolates the mesh velocity to the particle positions.
After a step the particles are remapped to the grid; particles that leave the domain are dropped, and those that enter the embedded boundary are removed.

The time step is

.. math::

   \Delta t = \textrm{CFL}\times\min_{p,i}\frac{\Delta x_i}{\left|v_{p,i}\right|},

so that no particle moves more than ``cfl`` cells in any direction.
There is no module-specific cell tagger, so the grid is refined only by the geometric criteria of the :ref:`Chap:Driver`.

Solver configuration
--------------------

The stepper is configured in the ``stepper`` block of the case file, with ``"type": "TracerParticleStepper"``:

* ``velocity_field``, ``initial_particles`` and ``integration``: as above.
* ``cfl``: the CFL number of the time step (1 by default), which must be positive.
* ``tracer``: the options of the tracer particle solver, such as the deposition and interpolation methods and the plot variables.
* ``verbosity``: the amount of diagnostic output from the stepper.

.. code-block:: json

   "stepper": {
     "type": "TracerParticleStepper",
     "velocity_field": "rotational",
     "integration": "rk4",
     "tracer": {
       "deposition": "cic",
       "interpolation": "cic",
       "plot_velocity": true
     }
   }

Every option, with its default and limits, is listed in :ref:`Chap:ReferenceTracerParticleStepper`.

Setting up a new problem
------------------------

Start a case directory from the template of the module:

.. code-block:: bash

   discharge new TracerParticle mycase

The template, :file:`$DISCHARGE_HOME/Physics/TracerParticle/Templates/case.json`, sets the options of ``TracerParticleStepper`` that have no default, and the ones whose value differs from the default, together with the files it refers to.
Check it and run it as in :ref:`Chap:FirstCase`.
The regression test :file:`$DISCHARGE_HOME/Exec/Tests/TracerParticles/CoaxialCable` runs the module in a coaxial cable geometry.
