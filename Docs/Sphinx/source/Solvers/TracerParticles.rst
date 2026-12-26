.. _Chap:TracerParticles:

Tracer particles
================

Tracer particles move with a velocity field given on the mesh,

.. math::

   \frac{\textrm{d}\mathbf{X}}{\textrm{d}t} = \mathbf{v}\left(\mathbf{X}\right),

where :math:`\mathbf{X}` is the particle position and :math:`\mathbf{v}` the mesh field, interpolated to the particle.
With :math:`\mathbf{v}` the electric field, or its direction, they integrate field lines, as in :ref:`Chap:DischargeInceptionModel`.
Each particle also carries a weight, which can be interpolated from a scalar mesh field, e.g. to integrate a quantity along the path.

.. _Chap:TracerParticleSolver:

TracerParticleSolver
--------------------

:doxy:`TracerParticleSolver\<P\> <classTracerParticleSolver>` holds the particles in a ``ParticleContainer<P>`` (see :ref:`Chap:Particles`), returned by ``getParticles()``.
It provides the mesh-particle coupling, regridding and I/O; the time stepper moves the particles.

* ``setVelocity(v)`` sets the mesh velocity field :math:`\mathbf{v}`, with ``SpaceDim`` components.
* ``interpolateVelocities()`` sets the particle velocities :math:`\mathbf{v}(\mathbf{X})`, with the kernel ``interpolation`` (``ngp`` or ``cic``) and nearest grid point in cut cells.
* ``interpolateWeight(f)`` sets the particle weights to a scalar mesh field :math:`f(\mathbf{X})`.
* ``deposit(phi)`` deposits the weights on the mesh, with the kernel ``deposition`` and the refinement-boundary treatment ``deposition_cf`` (see :ref:`Chap:ParticleMesh`), and no cut-cell treatment, so that a cut cell holds :math:`\kappa n`. With ``volume_scale``, the result is multiplied by the cell volume.
* ``computeDt()`` gives :math:`\Delta x/\max_i|v_i|`, minimized over the particles.

The payload ``P`` must have the velocity as the payload columns ``D_DECL(v_x, v_y, v_z)``, listed in its ``ParticleTraits<P>`` specialization.

.. _Chap:TracerParticle:

TracerParticle
--------------

:doxy:`TracerParticle <structTracerParticle>` is the payload of the tracer particle time steppers: the velocity ``v_x, v_y, v_z`` and the Runge-Kutta stages ``k1``, ``k2`` and ``k3``, one column per component (see :doxy:`ParticleTraits\<TracerParticle\> <structParticleTraits_3_01TracerParticle_01_4>`).

.. _Chap:TracerInputOptions:

Options
-------

The options go in the solver block, ``stepper.tracer`` in the ``TracerParticle`` and ``DischargeInception`` time steppers, and can all be changed while running:

.. code-block:: json

   "tracer": { "interpolation": "cic", "deposition": "cic", "deposition_cf": "transition", "plot_weight": true }

``plot_weight`` adds the deposited weights to plot files, and ``plot_velocity`` the mesh velocity field.
See :ref:`Chap:ReferenceTracerParticleSolver` for all options.
