.. _Chap:TracerParticleModel:

Tracer particle model
=====================

The tracer particle model was written in order to illustrate the usage of :ref:`Chap:TracerParticleSolver`.
The module can trace particles passively in a fixed velocity field.

.. tip::

   The source code is located in :file:`$DISCHARGE_HOME/Physics/TracerParticle`.

The model consists of the following implementation files:

* :file:`CD_TracerParticleStepper.H`, which implements :ref:`Chap:TimeStepper` as a subclass :doxy:`TracerParticleStepper <classPhysics_1_1TracerParticle_1_1TracerParticleStepper>`.

.. note::

   The current implementation does not incorporate solver-based adaptive mesh refinement, so refinement is restricted to refinement and coarsening through the :ref:`Chap:Driver` interface.

Basic problem
-------------

Currently, ``TracerParticleStepper`` simply instantiates a :ref:`Chap:TracerParticleSolver` to advance the particles in a fixed velocity field.
There is currently no handling of particles that fall off the domain.

Initial conditions
__________________

The user can set the velocity field, which is either a velocity field that is diagonal to the Cartesian mesh, or a rotational flow. 
Likewise, the user can set the number of particles, which are sampled uniformly across the domain.

Integration algorithm
_____________________

``TracerParticleStepper`` implements the following algorithms for the particle advection: The explicit Euler method, Heun's method, and the classical fourth order Runge-Kutta method.

Solver configuration
--------------------

The ``TracerParticleStepper`` class is configured in the ``stepper`` block of the case file, with ``"type": "TracerParticleStepper"``.
Its options are:

* ``velocity_field``: ``"diagonal"`` (unit velocity in every coordinate direction) or ``"rotational"`` (rotation about the :math:`z`-axis with an angular velocity of 1/s).
* ``initial_particles``: the number of particles drawn uniformly over the domain at the start. Particles inside the embedded boundary are removed.
* ``integration``: the time integrator for the particle positions, ``"euler"``, ``"rk2"`` (Heun's method) or ``"rk4"``.
* ``cfl``: the time step as a fraction of the largest step at which no particle moves more than one cell in any direction.
* ``tracer``: the options of the tracer particle solver.
* ``verbosity``: the amount of diagnostic output from the stepper.

Every option, with its default and limits, is listed in :ref:`Chap:ReferenceTracerParticleStepper`.

Setting up a new problem
------------------------

Start a case directory from the template of the module:

.. code-block:: bash

   discharge new TracerParticle mycase

The template, :file:`$DISCHARGE_HOME/Physics/TracerParticle/Templates/case.json`, sets the options of ``TracerParticleStepper`` that have no default, and the ones whose value differs from the default, together with the files it refers to.
Check it and run it as in :ref:`Chap:FirstCase`. Every option is listed in :ref:`Chap:ReferenceTracerParticleStepper`.
