.. _Chap:RadiativeTransfer:

Radiative transfer
==================

The radiative transfer solvers transport photons from a volumetric source :math:`\eta` (photons emitted per unit volume and time) to where they are absorbed, with absorption coefficient :math:`\kappa` (the inverse absorption length).
In discharge models this is photoionization: the solver returns where the ionizing photons are absorbed.
There are two solvers with a common interface:

* :ref:`Chap:EddingtonSP1`, a diffusion (Eddington) approximation, which is deterministic and solves an elliptic or parabolic equation on the mesh.
* :ref:`Chap:MonteCarloRTE`, which tracks discrete photons stochastically, including shadows cast by the geometry.

.. _Chap:RtSolver:

RtSolver
--------

:doxy:`RtSolver <classRtSolver>` is the common interface.
It holds the source :math:`\eta` (``setSource`` from mesh data, a constant or a function of position) and the resulting absorbed photon density :math:`\Psi`, and ``advance(dt, phi, source)`` transports the photons over a time step, either instantaneously (stationary) or in time.
The time steppers create one solver per photon group, of the class given by ``stepper.rte.type``, with the options under the ``"*"`` key.

.. _Chap:RtSpecies:

RtSpecies
_________

:doxy:`RtSpecies <classRtSpecies>` describes a photon group: its name, and its absorption coefficient ``getAbsorptionCoefficient(x)``, which may vary in space.
The plasma models build their groups from the case.

.. _Chap:DiffusionRTE:

Diffusion approximation
-----------------------

.. _Chap:EddingtonSP1:

EddingtonSP1
____________

:doxy:`EddingtonSP1 <classEddingtonSP1>` solves the first-order Eddington (:math:`SP_1`) approximation to the radiative transfer equation,

.. math::
   :label: TransientDiffusionRTE

   \frac{1}{c}\partial_t\Psi + \kappa\Psi - \nabla\cdot\left(\frac{1}{3\kappa}\nabla\Psi\right) = \frac{\eta}{c},

for the isotropic photon density :math:`\Psi`, with the radiative flux :math:`\mathbf{F} = -\frac{c}{3\kappa}\nabla\Psi`.
The number of photons absorbed per unit volume and time is :math:`c\kappa\Psi`.
With ``"stationary": true`` (default), photons are absorbed in the step they are emitted, and the solver solves the Helmholtz equation

.. math::
   :label: StationaryDiffusionRTE

   \kappa\Psi - \nabla\cdot\left(\frac{1}{3\kappa}\nabla\Psi\right) = \frac{\eta}{c}.

With ``"stationary": false``, it advances :eq:`TransientDiffusionRTE` with the backward Euler method,

.. math::

   \left(1+ c\kappa \Delta t\right)\Psi^{k+1} - c\Delta t \nabla\cdot\left(\frac{1}{3\kappa}\nabla\Psi^{k+1}\right) = \Psi^{k} + \Delta t\,\eta^{k+1},

which only matters when the photon transit time is comparable to the time step.
Both are solved with the Helmholtz discretization and multigrid solvers of :ref:`Chap:LinearSolvers`; the ``solver``, ``krylov_*`` and ``gmg_*`` options are described in :ref:`Chap:MultigridTuning`.
In cut cells the source is multiplied by the volume fraction (``kappa_scale``), as the volume-weighted operator requires.

.. _Chap:EddingtonSP1BC:

Boundary conditions
^^^^^^^^^^^^^^^^^^^

The domain sides take ``bc.<dir>.<side>`` and the embedded boundary takes ``ebbc``, each a list ``[type, value]``:

* ``["larsen", g]`` (default, with :math:`g=0`): the Marshak-type condition of :cite:`Larsen2002`, a Robin condition that lets photons leave through the boundary. Without reflection and surface source it is :math:`\Psi + \frac{2}{3\kappa}\partial_n\Psi = 0` with :math:`n` the outward normal. ``reflectivity`` (default 0) makes the boundary partially reflecting, and :math:`g` is a surface source.
* ``["dirichlet", value]`` and ``["neumann", value]``: a fixed :math:`\Psi` or :math:`\partial_n\Psi`.
* ``["larsen_custom"]``, ``["dirichlet_custom"]``, ``["neumann_custom"]`` (domain sides only): the value is a function of position and time set in code with ``setDomainSideBcFunction``. The run stops if the function was not set.

On the embedded boundary the Larsen and Dirichlet conditions use a least-squares fit for the gradient, of order ``gmg_bc_order`` and distance weighting ``gmg_bc_weight`` (both 2 by default), with lower orders where the fit would reach too far.
The domain conditions are not used on the axis in RZ.

.. code-block:: json

   "rte": {
     "type": "EddingtonSP1",
     "*": {
       "stationary": true,
       "bc.x.lo": ["larsen", 0.0],
       "bc.x.hi": ["larsen", 0.0],
       "ebbc": ["larsen", 0.0],
       "plt_vars": ["phi", "src"]
     }
   }

All options, with defaults, are in :ref:`Chap:ReferenceEddingtonSP1`.

.. note::

   The diffusion approximation transports photons around obstacles, so it casts no shadows; use ``McPhoto`` where shadows matter.

.. _Chap:EddingtonInputOptions:

.. _Chap:MonteCarloRTE:

Monte Carlo photons
-------------------

:doxy:`McPhoto <classMcPhoto>` transports discrete computational photons.
A photon is a particle (see :ref:`Chap:Particles`) with a weight, a position, and the :doxy:`Photon <structPhoton>` payload: its absorption coefficient and its velocity (speed :math:`c`, isotropic random direction).
The solver keeps photons in five containers:

* ``getPhotons()``: photons in flight.
* ``getBulkPhotons()``: photons absorbed in the gas.
* ``getEbPhotons()`` and ``getDomainPhotons()``: photons absorbed on the embedded and domain boundaries.
* ``getSourcePhotons()``: photons given to the solver from outside, e.g. by a chemistry model, before they are transported.

Photons come from the source photons, or are generated by ``advance`` from the mesh source :math:`\eta`.
In the latter case ``source_type`` says what :math:`\eta` holds (``number`` per cell, per unit ``volume``, per ``volume_rate``, or per unit time, ``rate``), from which the solver finds the number of physical photons in each cell, rounded (``"photon_generation": "deterministic"``) or Poisson-sampled (``stochastic``).
At most ``max_photons_per_cell`` computational photons are generated per cell, with weights above one when there are more physical photons.

Each photon is transported along a straight line:

* With ``"instantaneous": true`` (default), it travels a distance :math:`r` drawn from :math:`p(r) = \kappa e^{-\kappa r}` and is absorbed there, in the same step, however far that is.
* With ``"instantaneous": false``, it travels :math:`c\Delta t` per step, and is absorbed in the gas if the distance drawn from the exponential distribution is shorter; otherwise it stays in flight.

A path that crosses the embedded boundary or a domain side ends there, and the photon goes to the EB or domain container, unless ``transparent_eb`` lets photons pass through the embedded boundary.
``intersection_alg`` selects ray casting (default) or bisection, as for particles (see :ref:`Chap:ParticleIntersection`).
The absorbed photons are deposited on the mesh with ``deposition``, ``deposition_cf`` and ``deposition_irreg`` (see :ref:`Chap:ParticleMesh`), giving the absorbed photon density.

.. code-block:: json

   "rte": {
     "type": "McPhoto",
     "*": {
       "instantaneous": true,
       "max_photons_per_cell": 32,
       "source_type": "number",
       "photon_generation": "stochastic",
       "plt_vars": ["phi", "src", "phot"]
     }
   }

All options, with defaults, are in :ref:`Chap:ReferenceMcPhoto`.
In :ref:`Chap:ItoKMC`, the chemistry creates the photons itself and puts them in the source photons, so the options for generating photons from :math:`\eta` are not used.

.. _Chap:McPhotoOptions:

.. note::

   ``dirty_sampling`` is a cheaper sampling for testing, which ignores boundary intersections and treats transport as instantaneous.

Example applications
--------------------

* :ref:`Chap:RadiativeTransferModel`.
* :ref:`Chap:CdrPlasmaModel`.
* :ref:`Chap:ItoKMC`.
