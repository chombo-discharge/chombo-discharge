.. _Chap:TracerParticles:

Tracer particles
================

Tracer particles are particles that move along a prescribed velocity field

.. math::

   \frac{\partial\mathbf{X}}{\partial t} = \mathbf{V}

where :math:`\mathbf{X}` is the particle position and :math:`\mathbf{V}` is the particle velocity.
The velocity is interpolated from a mesh-based field as

.. math::

   \mathbf{V} = \mathbf{v}\left(\mathbf{X}\right),

where :math:`\mathbf{v}` is a velocity field defined on the mesh. 
Such particles are useful, for example, for numerical integration along field lines.

.. tip::
   
   The ``chombo-discharge`` tracer particle functionality resides in :file:`$DISCHARGE_HOME/Source/TracerParticles`.

.. _Chap:TracerParticleSolver:

TracerParticleSolver
--------------------

The tracer particle solver is the class template :doxy:`TracerParticleSolver\<P\> <classTracerParticleSolver>`, declared in :doxy:`CD_TracerParticleSolver.H <CD__TracerParticleSolver_8H>`,
where ``P`` is the payload type used for the solver.
The particles are stored Struct-of-Arrays in a :doxy:`ParticleContainer <classParticleContainer>`: the position and weight are
container-owned columns, while ``P`` declares the *extra* payload columns. The template constraints on
``P`` are

#. It *must* expose the velocity as ``SpaceDim`` scalar payload columns named ``D_DECL(v_x, v_y, v_z)``.
#. It *must* have a ``ParticleTraits<P>`` specialization listing its columns (including ``v_x/v_y/v_z``).

Users are free to provide their own payload provided that it meets these constraints.
However, we also define a plug-and-play payload for the tracer-particle stepper, see :ref:`Chap:TracerParticle`.

.. note::

   The ``TracerParticleSolver<P>`` API is available at :doxy:`TracerParticleSolver <classTracerParticleSolver>`.

.. _Chap:TracerParticle:

TracerParticle
--------------

:doxy:`TracerParticle <structTracerParticle>` is the plug-and-play payload used by the tracer-particle stepper.
It declares the interpolated velocity together with Runge-Kutta stage scratch, all as per-component SoA columns, and its
columns are listed in :doxy:`ParticleTraits\<TracerParticle\> <structParticleTraits_3_01TracerParticle_01_4>`.
The velocity columns ``D_DECL(v_x, v_y, v_z)`` are the ones required by the solver; the remaining columns hold
intermediate Runge-Kutta integration state. Weight and position are container-owned and are therefore *not*
payload members.

Initialization
--------------

To initialize the solver, one can use the full constructor, which takes references to :ref:`Chap:AmrMesh` and the computational geometry:

.. code-block:: c++

   TracerParticleSolver<TracerParticle> solver(amrMesh, compGeom);

Getting the particles
---------------------

To obtain the solver particles, simply call ``getParticles()``.
This returns the ``ParticleContainer<P>`` holding the particles. 

Setting :math:`\mathbf{v}`
--------------------------

To set the velocity field on the mesh, use ``setVelocity(const EBAMRCellData& a_velocityField)``.
This will associate the input velocity ``a_velocityField`` with :math:`\mathbf{v}`.

Interpolating velocities
------------------------

To compute :math:`\mathbf{V} = \mathbf{v}\left(\mathbf{X}\right)` for all particles that reside in the solver, use ``interpolateVelocities()``.
This will interpolate the velocities to the particle positions using the user-defined interpolation method (see :ref:`Chap:TracerInputOptions`).

If desirable, one can also interpolate a scalar field defined on the mesh onto the particle weight by calling ``interpolateWeight(const EBAMRCellData& a_scalar)``.

The interpolation function is set by the user, see :ref:`Chap:TracerInputOptions`.
See :ref:`Chap:ParticleMesh` for further details.

Deposit particles
-----------------

To deposit the particles, call ``deposit(EBAMRCellData& a_phi)``.
This will deposit the particle weights onto the input data holder.

The deposition function is set by the user, see :ref:`Chap:TracerInputOptions`.
Complete details regarding how the deposition functions work are available in :ref:`Chap:ParticleMesh`.

.. _Chap:TracerInputOptions:

Options
-------

The options of the tracer particle solver are set in its block of the case file, which is ``stepper.tracer`` in the ``TracerParticle`` and ``DischargeInception`` time steppers.
They are listed with their defaults and descriptions in :ref:`Chap:ReferenceTracerParticleSolver`.
All options can be changed while running.
