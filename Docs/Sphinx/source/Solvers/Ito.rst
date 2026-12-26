.. _Chap:ItoDiffusion:

Îto diffusion
=============

The Îto solver moves computational particles as drifting Brownian walkers,

.. math::
   :label: ito_diffusion

   \Delta\mathbf{X} = \left(\mathbf{V} + \nabla D\right)\Delta t + \sqrt{2D\Delta t}\,\mathbf{W},

where :math:`\mathbf{X}` is the particle position, :math:`\mathbf{V}` the drift velocity, :math:`D` the diffusion coefficient, and :math:`\mathbf{W}` a vector of independent standard normal numbers (truncated to :math:`\pm`\ ``normal_max``).
Each computational particle carries a weight, the number of physical particles it represents.
In the continuum limit the particle density :math:`n` obeys the same drift-diffusion equation as the fluid solvers in :ref:`Chap:CDR`.
The solver provides the particle data, the mesh-particle coupling, and the boundary and superparticle handling; the time stepper moves the particles.

.. _Chap:ItoDiffusionGradient:

The :math:`\nabla D` drift correction
-------------------------------------

Without the :math:`\nabla D` term, :eq:`ito_diffusion` is the plain Îto update :math:`\Delta\mathbf{X} = \mathbf{V}\Delta t + \sqrt{2D\Delta t}\mathbf{W}`, whose Fokker-Planck equation is

.. math::

   \frac{\partial n}{\partial t} = -\nabla\cdot\left(\mathbf{V}n\right) + \nabla^2\left(Dn\right),

with the flux :math:`\mathbf{V}n - n\nabla D - D\nabla n`.
:ref:`Chap:CdrSolver` integrates the Fickian flux :math:`\mathbf{V}n - D\nabla n`; the two differ by :math:`n\nabla D` and agree only where :math:`D` is constant.
Adding :math:`\nabla D` to the drift recovers the Fickian form (equivalently, it integrates the stochastic equation in the Hänggi-Klimontovich interpretation).
The correction is on by default (``diffusion_grad_drift``, read once at setup).
``ItoSolver`` computes :math:`\nabla D` from the mesh diffusion coefficient and interpolates it to the particles; the time stepper adds :math:`\Delta t\nabla D` to the displacement.
The plot variable ``grad_dco`` writes :math:`\nabla D`.

.. note::

   The correction assumes a scalar, isotropic :math:`D` that is a mesh field.
   It is meaningless when particles take their diffusion coefficients from their own energy, and the time step estimates below do not include it.

.. _Chap:ItoSolver:

ItoSolver
---------

:doxy:`ItoSolver <classItoSolver>` holds the particles of one species and provides

* the mesh fields of the species: mobility :math:`\mu`, diffusion coefficient :math:`D`, and a velocity field :math:`\mathbf{v}` (in discharge models the electric field), from which the particle drift is :math:`\mathbf{V} = \mu\mathbf{v}`;
* interpolation of these fields to the particles, and deposition of particle quantities on the mesh;
* intersection of particle paths with the embedded boundary (EB) and the domain boundaries;
* merging and splitting of particles (superparticles);
* time step estimates, regridding, plot and checkpoint I/O.

The particles are :doxy:`ItoParticle <structItoParticle>`, a Struct-of-Arrays payload (see :ref:`Chap:ParticleSoA`) with the columns ``mobility``, ``diffusion``, ``energy``, the previous position (``old_x``, ...), the drift velocity (``vx``, ...), and scratch columns, in addition to the position and weight.
They live in several containers, selected with ``getParticles(ItoSolver::WhichContainer)``:

* ``Bulk``: the particles in the gas.
* ``EB`` and ``Domain``: particles that crossed the EB or a domain side in the last step.
* ``Source``: new particles, e.g. from chemistry, before they are added to the bulk.
* ``Covered``: particles inside the EB.
* ``Scratch``: work space.

``remap()``, ``remap(container)`` and ``remapAll()`` send particles to the patches and ranks that own them (see :ref:`Chap:ParticleMapping`).

.. _Chap:ItoInterpolation:

Interpolation
_____________

``interpolateMobilities()`` sets the particle mobilities, ``interpolateVelocities()`` then sets :math:`\mathbf{V} = \mu\,\mathbf{v}(\mathbf{X})`, and ``interpolateDiffusion()`` sets :math:`D(\mathbf{X})`.
The kernel is the deposition kernel (``deposition``), and in cut cells the nearest grid point is used if ``irr_ngp_interp`` is true, so that no value from a covered cell enters.
``mobility_interp`` selects how the mobility is interpolated:

* ``direct``: :math:`\mu = \mu(\mathbf{X})`.
* ``velocity``: :math:`\mu = (\mu|\mathbf{v}|)(\mathbf{X})/|\mathbf{v}(\mathbf{X})|`, so that :math:`\mathbf{V} = (\mu\mathbf{v})(\mathbf{X})`, which keeps the drift smooth where :math:`\mu` varies strongly.

The ghost cells of the mesh fields must be filled before interpolating.

Deposition
__________

``depositParticles()`` deposits the weights of the bulk particles into the density returned by ``getPhi()``, coarsened and with filled ghost cells.
``depositParticles(container)``, ``depositConductivity`` (:math:`\mu W`), ``depositDiffusivity`` (:math:`DW`), ``depositEnergyDensity`` and the general ``depositGathered`` (any per-particle quantity, through a callable) deposit into other mesh data; these leave coarsening and ghost filling to the caller (``coarsenAndFillGhosts``), since a deposit that is one term of a sum only needs synchronizing once the sum is assembled.
The kernel (``deposition``: ``ngp``, ``cic`` or ``tsc``), the refinement-boundary treatment (``deposition_cf``) and the cut-cell treatment (``deposition_irreg``) are the particle-mesh options of :ref:`Chap:ParticleMesh`.
With the default ``"deposition_irreg": "mirror"``, a cut cell holds the density :math:`n`, not :math:`\kappa n` as with the other options.

.. _Chap:ItoBoundaries:

Boundaries
__________

``intersectParticles`` finds the bulk particles whose path from the previous position crossed the EB or a domain side, and moves them to the ``EB`` and ``Domain`` containers (or copies them, if they are not to be deleted).
``intersection_alg`` selects the algorithm (see :ref:`Chap:ParticleIntersection`): ``bisection`` (default) checks the sign of the implicit function every ``bisect_step`` smallest cell widths along the path, and ``raycast`` steps along it by the distance to the boundary, which requires an implicit function that never overstates the distance.
What happens to intersected particles (absorption, secondary emission, surface charge) is decided by the physics module.

.. _Chap:ItoTimeStep:

Time steps
__________

The particle model has no stability limit, but the solver gives limits that mimic those of an explicit fluid model, evaluated over the particles:

.. math::

   \Delta t_A = \min_i \frac{\Delta x_i}{|V_i|},
   \qquad
   \Delta t_D = \frac{1}{2D\sum_i \Delta x_i^{-2}},
   \qquad
   \Delta t = \left(\sum_i\frac{|V_i|}{\Delta x_i} + 2D\sum_i\Delta x_i^{-2}\right)^{-1},

from ``computeAdvectiveDt``, ``computeDiffusiveDt`` and ``computeDt``.
``computeHopDt(N)`` instead bounds the displacement of every particle, drift plus a diffusion hop of ``normal_max`` standard deviations, to :math:`N` cells.

.. _Chap:ItoSuperparticles:

Superparticles
______________

Reactions make particle numbers grow or shrink exponentially, so the solver merges and splits particles towards a target number per cell, ``particles_per_cell``, in ``makeSuperparticles``.
``merge_method`` selects the algorithm:

* ``kd_patch`` (default): one kd tree per patch, with leaves that may straddle cell faces; no communication.
* ``kd_cell``: one kd tree per cell, which keeps the weight of every cell exactly.
* ``kd_amr``: as ``kd_patch``, but resolved across patch and rank boundaries (``kd_amr_boundary``).
* ``nn_amr``: nearest-neighbor pair merging across the hierarchy.
* ``reinitialize``: redraw the particles of each cell with equal integer weights at random positions.
* ``external``: a merger set in code with ``setParticleCellMerger``.
* ``none``.

``kd_partition``, ``kd_placement`` and ``split_placement`` tune the kd-tree methods, and the ``nn_*`` options the nearest-neighbor ones.
The algorithms and the trade-offs of these options are described in :ref:`Chap:SuperParticles`.
``regrid_superparticles`` selects the method applied at regrids.

.. _Chap:ItoSpecies:

ItoSpecies
----------

:doxy:`ItoSpecies <classItoSpecies>` describes a species to the solver: name, charge number, whether it is mobile and diffusive, and the initial data.
The initial data is a list of particles (``getInitialParticles()``) and an initial density (``setInitialDensity``) from which particles are drawn in each cell, ``particles_per_cell`` of them where the density allows, with the number of physical particles rounded stochastically.
Initial particles given on several MPI ranks must not be duplicates; :doxy:`ParticleOps <classParticleOps>` has functions for drawing particles in parallel.
Species can also give the mobility and diffusion coefficient as functions of the particle energy.

.. _Chap:ItoIO:

.. _Chap:ItoInput:

Configuring the solver from a case
----------------------------------

The time stepper creates one solver per species, with the options under the ``"*"`` key of ``stepper.ito``:

.. code-block:: json

   "stepper": {
     "ito": {
       "type": "ItoSolver",
       "*": {
         "particles_per_cell": [32],
         "merge_method": "kd_patch",
         "deposition": "cic",
         "deposition_cf": "transition",
         "deposition_irreg": "mirror",
         "plot_vars": ["phi", "vel", "dco"]
       }
     }
   }

.. _Chap:ItoPlot:

``plot_vars`` selects among ``phi`` (deposited density), ``vel``, ``dco``, ``grad_dco``, the particle counts of the containers (``part``, ``eb_part``, ``dom_part``, ``src_part``, ``covered_part``), ``energy_density`` and ``average_energy``.
``checkpointing`` selects whether checkpoints store every particle (``particles``, exact restart) or only the density (``numbers``, after which ``ppc_restart`` particles per cell are drawn); the writing and the reading run must agree.
All options, with defaults and which can be changed while running, are in :ref:`Chap:ReferenceItoSolver`.

.. warning::

   ``deposition_cf`` values ``halo`` and ``transition`` use particle ghost masks, which do not wrap around periodic boundaries; on periodic domains the run stops, and ``interp`` or ``halo_ngp`` must be used.
   ``"deposition": "ngp"`` cannot be combined with ``"deposition_irreg": "mirror"``.

Example applications
--------------------

* :ref:`Chap:BrownianWalkerModel`, with examples in :ref:`Chap:ExamplesBrownianWalker`.
* :ref:`Chap:ItoKMC`, with examples in :ref:`Chap:ExamplesItoKMC`.
