.. _Chap:BrownianWalkerModel:

Brownian walker
***************

The Brownian walker model runs a single microscopic drift-diffusion using the :ref:`Chap:ItoSolver`, where the underlying transport kernel is

.. math::
   
   d\mathbf{X} = \mathbf{V}dt + \sqrt{2Ddt}\mathbf{W}

where :math:`\mathbf{X}` is the spatial position of a particle, :math:`\mathbf{V}` is the drift velocity and :math:`D` is the diffusion coefficient *in the continuum limit*.

.. tip::

   Source code is located in :file:`$DISCHARGE_HOME/Physics/BrownianWalker`.
   
The model consists of the following implementation files:

* :file:`CD_BrownianWalkerStepper.H/cpp` which implements :ref:`Chap:TimeStepper`. 
* :file:`CD_BrownianWalkerSpecies.H/cpp` which implements initial conditions through :ref:`Chap:ItoSpecies`.

Initial data
------------

The initial particles are drawn from a Gaussian distribution with radius ``blob_radius`` and center ``blob_center``, and each has unit weight.
Their number is ``num_particles``. These three options have no default, so a case must give them.

Transport specification
-----------------------

The default velocity field for this class is

.. math::

   v_x &= -r\omega\sin\theta, \\
   v_y &=  r\omega\cos\theta, \\
   v_z &= 0,

where :math:`r = \sqrt{x^2 + y^2}`, :math:`\tan\theta = \frac{y}{x}`.
I.e. the flow field is a solid-body rotation about the :math:`z`-axis.
The particle mobility is one, so this field is the particle drift velocity.
The diffusion coefficient is the constant ``diffco``, which has no default.

The velocity field can also be made spatially constant by setting ``stepper.velocity_field`` to ``"constant"``, in which case the field is read from ``stepper.constant_velocity`` (one component per coordinate direction, always three of them):

.. code-block:: json

   "stepper": {
     "type": "BrownianWalker",
     "velocity_field": "constant",
     "constant_velocity": [1.0, 0.0, 0.0]
   }

A constant field translates the entire population rigidly, which is useful when the population itself, rather than the flow, is what is under study.

To adjust the velocity field or diffusion coefficients, adjust the configuration options given in :ref:`Chap:BrownianWalkerConfiguration`.

Time stepping
-------------

Time stepping in this module is performed using a simple Euler-Maruyama scheme, i.e.,

.. math::
   
   \mathbf{X}^{k+1} = \mathbf{X}^{k} + \mathbf{V}\Delta t + \sqrt{2D\Delta t}\mathbf{W}

Particles are then remapped to the grid, those that crossed the EB are removed, the superparticles are rebuilt, and the particles are deposited on the mesh.

The time step is ``stepper.cfl`` (1 by default) times the particle time step of the :ref:`Chap:ItoSolver`, evaluated over all particles:

.. math::

   \Delta t = \left[\sum_i\frac{\left|V_i\right|}{\Delta x_i} + 2D\sum_i\frac{1}{\Delta x_i^2}\right]^{-1},

with the advective or diffusive term dropped when advection or diffusion is switched off.


Superparticle handling
----------------------

Superparticle handling in this module occurs via :ref:`Chap:ItoSolver`, so the user needs to specify the superparticle algorithm through the :ref:`Chap:ItoSolver` configuration options.
The target *number* of superparticles per cell is set on the solver, through ``stepper.ito.*.particles_per_cell``, which must be positive.
Setting ``stepper.ito.*.merge_method`` to ``"none"`` turns superparticle handling off.

.. _Chap:BrownianWalkerConfiguration:

Solver configuration
--------------------

The ``BrownianWalkerStepper`` class is configured in the ``stepper`` block of the case file, with ``"type": "BrownianWalker"``.
Its options are listed with their defaults in :ref:`Chap:ReferenceBrownianWalker`, and are declared in ``BrownianWalkerStepper::baseOptions`` (see :doxy:`BrownianWalkerStepper <classPhysics_1_1BrownianWalker_1_1BrownianWalkerStepper>`).
The main choices are:

* ``ito`` and ``tagger``: the Ito solver and the (optional) cell tagger.
* ``advection`` and ``diffusion``: whether the particles drift and diffuse.
* ``velocity_field``: ``"rotational"`` (rotation about the :math:`z`-axis with angular velocity ``omega``) or ``"constant"`` (the velocity ``constant_velocity``), and ``diffco``, the diffusion coefficient.
* ``num_particles``, ``blob_radius`` and ``blob_center``: the initial particles, drawn from a Gaussian blob.
* ``cfl``: the CFL number of the time step.
* ``load_balance`` and ``which_balance``: load balancing of the solver's realm (on by default), with loads estimated from the mesh or the particles.
* ``realm``, ``verify_conservation`` and ``verbosity``: the solver realm, a check that the particle weight is conserved, and diagnostic output.

Setting ``"plot_particles": true`` in ``stepper`` will additionally write the bulk particles to an H5Part file on every plot step.

.. note::

   ``BrownianWalkerStepper`` takes its class name and its table of options as constructor arguments.
   A class deriving from ``BrownianWalkerStepper`` can therefore pass its own name and a table that extends ``BrownianWalkerStepper::baseOptions``, and have every option -- the inherited ones and the ones it adds -- read from the ``stepper`` block and checked under its own ``type``.
   :file:`$DISCHARGE_HOME/Exec/Examples/BrownianWalker/ParticleMerge` does this.

Setting up a new problem
------------------------

Start a case directory from the template of the module:

.. code-block:: bash

   discharge new BrownianWalker mycase

The template, :file:`$DISCHARGE_HOME/Physics/BrownianWalker/Templates/case.json`, sets the options of ``BrownianWalker`` that have no default, and the ones whose value differs from the default, together with the files it refers to.
Check it and run it as in :ref:`Chap:FirstCase`. Every option is listed in :ref:`Chap:ReferenceBrownianWalker`.

Examples
--------

* :file:`$DISCHARGE_HOME/Exec/Examples/BrownianWalker/ParticleMerge` derives a stepper from ``BrownianWalkerStepper`` that reseeds particles before every step, and reports what the superparticle merge does to a population that is already correct.
