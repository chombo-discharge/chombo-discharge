.. _Chap:ItoKMC:

Îto-KMC plasma model
********************

The Îto-KMC model advances a low-temperature plasma with particles.
Charged species drift and diffuse as computational particles (Îto diffusion), react through kinetic Monte Carlo (KMC)
inside each grid cell, and ionize the gas through discrete photons.
Species that are better described as densities can be tracked by convection-diffusion-reaction (CDR) solvers in the
same simulation, and dielectric surfaces can carry surface and solid species.

The model consists of

* the time stepper :doxy:`ItoKMCGodunovStepper <classPhysics_1_1ItoKMC_1_1ItoKMCGodunovStepper>`, which couples the
  solvers (base class :doxy:`ItoKMCStepper <classPhysics_1_1ItoKMC_1_1ItoKMCStepper>`);
* the plasma model interface :doxy:`ItoKMCPhysics <classPhysics_1_1ItoKMC_1_1ItoKMCPhysics>`, with the implementation
  ``ItoKMCJSON`` that reads the chemistry from JSON (see :ref:`Chap:ItoKMCJSON`).

A case selects them in the ``stepper`` block:

.. code-block:: json

   {
     "voltage": {"kind": "constant", "value": 15E3},
     "stepper": {
       "type": "ItoKMCGodunovStepper",
       "ito":   {"type": "ItoSolver"},
       "cdr":   {"type": "CdrCTU"},
       "rte":   {"type": "McPhoto"},
       "field": {"type": "FieldSolverGMG"},
       "physics": {
         "type": "ItoKMCJSON",
         "chemistry": { "...": "see below" }
       },
       "tagger": {"type": "ExpressionTagger", "refine": [], "coarsen": []}
     }
   }

The solver blocks are required only for the species the chemistry has: ``stepper.ito`` for Îto species,
``stepper.cdr`` for CDR or solid species, and ``stepper.rte`` (which must be ``McPhoto``) for photon species.
A solver block without species is never read, and the run stops on it like on any other unread block.
The field solver takes the case's ``voltage`` as a function of the time ``t``.
Start a new case with ``discharge new ItoKMC mycase``; the template
:file:`$DISCHARGE_HOME/Physics/ItoKMC/Templates/case.json` sets the options without a default and the ones whose value
differs from the default.
Every option of the stepper is listed in :ref:`Chap:ReferenceItoKMCGodunovStepper`, and the options of ``ItoKMCJSON``
in :ref:`Chap:ReferencePlasmaModels`.
Examples are described in :ref:`Chap:ExamplesItoKMC`.

Physical model
==============

Species
-------

The model distinguishes

* **Îto species**, tracked as computational particles by an :ref:`Chap:ItoSolver`;
* **CDR species**, tracked as densities by a :ref:`Chap:CdrSolver`;
* **photon species**, tracked as discrete photons by the Monte Carlo solver ``McPhoto`` (:ref:`Chap:MonteCarloRTE`);
* **background species**, prescribed neutral densities that enter the reaction rates but are not solved for;
* **surface species** (:ref:`Chap:ItoKMCSurfaceSpecies`), areal densities on dielectric surfaces;
* **solid species** (:ref:`Chap:ItoKMCSolidSpecies`), charge carriers inside dielectrics.

Îto and CDR species are together called *plasma species*.

Transport
---------

An Îto particle moves according to the Îto stochastic differential equation

.. math::

   d\mathbf{X} = \left(\mathbf{V} + \nabla D\right)dt + \sqrt{2D}\,d\mathbf{W},

where :math:`\mathbf{V} = \textrm{sgn}(Z)\mu\mathbf{E}` and :math:`D` are the drift velocity and diffusion coefficient
interpolated to the particle position, and :math:`\mathbf{W}` is a Wiener process.
The :math:`\nabla D` term makes the particles carry the same diffusive flux :math:`-D\nabla n` as a CDR solver (see
:ref:`Chap:ItoDiffusionGradient`).
CDR species obey

.. math::

   \frac{\partial n}{\partial t} + \nabla\cdot\left(\mathbf{v}n - D\nabla n\right) = S,

where :math:`S` is set by the reactions.
Mobilities and diffusion coefficients are fluid coefficients that depend on the position and the electric field.

Field
-----

The field is electrostatic, :math:`\mathbf{E} = -\nabla\Phi`, with

.. math::

   \nabla\cdot\left(\epsilon_r\epsilon_0\nabla\Phi\right) = -\rho,
   \qquad
   \rho = \sum_s q_\textrm{e}Z_sn_s,

and a surface charge :math:`\sigma` on dielectric surfaces (see :ref:`Chap:Electrostatics`).
The surface charge is advanced by the charge of the particles that reach the surface and of the secondaries that
leave it.

Reactions
---------

.. _Chap:ItoKMCPlasmaReaction:

Plasma reactions
________________

Reactions between plasma species are written stoichiometrically,

.. math::

   A + B + \ldots \xrightarrow{c} C + D + \ldots,

and are advanced inside each grid cell with KMC (see :ref:`Chap:KineticMonteCarlo`).
The state of a cell is the number of physical particles :math:`X_i` of each plasma species: the sum of the particle
weights for an Îto species, and :math:`\lfloor \kappa n_i \Delta V\rfloor` for a CDR species, with :math:`\kappa` the
volume fraction and :math:`\Delta V` the cell volume.
Reactants are plasma species; products are plasma or photon species.
Background species do not enter the state, so their densities are absorbed into the rate.

KMC operates with propensities :math:`a_r` and KMC rates :math:`c_r`, not with the rate coefficients :math:`k_r` of the
reaction rate equation.
For :math:`A + B\xrightarrow{c_1}\varnothing` the propensity is :math:`a_1 = c_1X_AX_B`, and for
:math:`A + A\xrightarrow{c_2}\varnothing` it is :math:`a_2 = \tfrac{1}{2}c_2X_A\left(X_A-1\right)`, the number of
distinct pairs.
The fluid limit gives :math:`c_1 = k_1/\Delta V` and :math:`c_2 = 2k_2/\Delta V` when the rate equations are written
:math:`\partial_t n_A = -k_1n_An_B` and :math:`\partial_t n_A = -2k_2n_A^2`.
``ItoKMCJSON`` takes the fluid rates :math:`k` as input and makes this conversion itself.
In a cut cell the particles occupy only the gas part :math:`\kappa\Delta V` of the cell, so ``ItoKMCJSON`` uses the
reaction volume :math:`\max(\kappa, \kappa_\textrm{min})\Delta V`, with :math:`\kappa_\textrm{min}` set by
``min_reaction_kappa`` in the ``physics`` block (default 0.1; 1 uses the whole cell).
The floor is there because the particle count in a sliver cell does not shrink with :math:`\kappa`, and dividing by a
near-zero volume would make the propensities arbitrarily large.
A user implementation of ``ItoKMCPhysics`` sets the KMC rates directly.

How the KMC solver advances the cell (exact SSA, tau leaping or a hybrid of the two) is set by the ``algorithm``
option of ``stepper.physics``; the default is ``hybrid_midpoint``.
The KMC solver yields the number of particles of each species after the step.
New Îto particles are created with integer weights, partitioned into at most ``max_new_particles`` (default 32)
computational particles per cell, species and step, and placed in the cell as described in
:ref:`Chap:ItoKMCJSONParticlePlacement`.
Removed particles are taken from the existing ones.

Photoionization
_______________

Reactions can produce photons, which are emitted at random positions in the cell as at most ``max_new_photons``
(default 256) computational photons per cell, species and step.
``McPhoto`` moves them to their absorption point, where each absorbed photon triggers a photo-reaction

.. math::

   \gamma \xrightarrow{\xi} A + B + \ldots

drawn from the photo-reactions of that photon species with relative probabilities :math:`\xi_j/\sum_j \xi_j`.
The products are placed at the absorption point.

There are two ways of accounting for the photoionization probability.
Scaling the photon-producing reaction by it means that only ionizing photons are created, and the photo-reaction has
:math:`\xi = 1`.
This is the cheaper choice and gives less noise.
Alternatively all photons are created and the photo-reactions carry the absolute probabilities, including an explicit
null pathway :math:`\gamma\xrightarrow{1-\xi}\varnothing`, which is needed when the same photons also cause surface
emission.

Surface processes
-----------------

Particles and photons that reach an electrode, a dielectric, or the domain boundary are absorbed there and can release
secondaries (:ref:`Chap:ItoKMCJSONSecondaryEmission`).
Electrodes and dielectric surfaces can also emit by field emission.
On dielectrics, captured charge can be tracked as surface species, which can desorb, react, and exchange charge with
solid species inside the dielectric.

Time integration
================

``ItoKMCGodunovStepper`` advances one step :math:`\Delta t` by Godunov splitting into a transport step and a reactive
step.
In order, it

#. stores the field :math:`\mathbf{E}^k`;
#. advances the particles, the CDR densities and the field semi-implicitly (below);
#. removes the particles that crossed the embedded boundary or the domain boundary, and exchanges charge between
   surface and solid species;
#. moves the photons;
#. computes the density gradients that the reactions need (only if a reaction uses a gradient correction);
#. resolves secondary emission, if ``secondary_emission`` is ``before_reactions``;
#. advances the reactions in every cell, and places the new particles and photoionization products;
#. merges and splits the computational particles (every ``merge_interval`` steps) to the target
   ``stepper.ito.*.particles_per_cell`` with the solver's ``merge_method``;
#. resolves secondary emission, if ``secondary_emission`` is ``after_reactions`` (the default);
#. updates the mobilities, diffusion coefficients and the physics time step for the next step.

Semi-implicit transport
-----------------------

The particle update is

.. math::

   \mathbf{X}^{k+1} = \mathbf{X}^k + \underbrace{\sqrt{2D^k\Delta t}\,\mathbf{W} + \Delta t\nabla D^k}_{\textrm{explicit}}
   + \underbrace{\Delta t\mu^k\mathbf{E}^{k+1}\left(\mathbf{X}^k\right)}_{\textrm{implicit}},

and the field at the end of the step solves

.. math::

   \nabla\cdot\left[\left(\epsilon + \Delta t\sigma^k\right)\nabla\Phi^{k+1}\right] = -\rho^\dagger,

where :math:`\sigma^k = \sum_s q_\textrm{e}|Z_s|\mu_s n_s` is the conductivity and :math:`\rho^\dagger` is the space charge
deposited from the particles displaced by the explicit part only, plus the CDR densities after their explicit
diffusion.
Because the remaining displacement is linear in :math:`\mathbf{E}^{k+1}`, the update is consistent and the step is not
limited by the dielectric relaxation time.
The particles then drift with :math:`\mu^k\mathbf{E}^{k+1}`, and the CDR species are advanced in the new field.
With ``extend_conductivity`` (default ``true``) the particles absorbed by the embedded boundary in this step are kept
in the conductivity, which avoids an artificial drop of the conductivity next to the boundary.
Solid species are advanced explicitly after the field solve.

Reactive field centering
------------------------

:math:`\mathbf{E}^{k+1}` is the field after the plasma has screened it, and evaluating the reactions there biases the
rates low wherever screening occurs.
The reactions are therefore evaluated at

.. math::

   \mathbf{E} = \left(1-\theta\right)\mathbf{E}^k + \theta\mathbf{E}^{k+1},

where :math:`\theta` is ``reactive_E_centering`` (default 0.5, the time-centered field; values must lie in
:math:`[0,1]`).
The drift keeps using :math:`\mathbf{E}^{k+1}`, which is the pairing the semi-implicit field solve assumes.

The diffusion hop at embedded boundaries
----------------------------------------

The Euler-Maruyama hop :math:`\sqrt{2D\Delta t}\mathbf{W}` does not know about the embedded boundary.
A particle can hop into the solid, and its charge deposited in a covered cell is lost from :math:`\rho^\dagger`.
This shows up as a spurious positive space charge in the cut-cell layer, one cell wide at every resolution, whenever
electrons are Îto particles.
``diffusive_deposit`` selects what happens instead:

.. list-table::
   :header-rows: 1
   :widths: 20 30 50

   * - Setting
     - Particle trajectory
     - :math:`\rho^\dagger` deposit
   * - ``inside``
     - untouched
     - deposited inside the solid, and thus lost
   * - ``cancel``
     - untouched
     - deposited at the pre-hop position
   * - ``reflect_rho``
     - untouched
     - mirrored about the boundary
   * - ``reflect_ito`` (default)
     - mirrored about the boundary
     - follows the corrected hop

The crossing point is found with the intersection algorithm of the Îto solver (``stepper.ito.*.intersection_alg``
and ``bisect_step``), and the overshoot is mirrored about the surface normal there.
A reflection that cannot place the particle back in the fluid, at a concave corner or in a feature thinner than the
hop, is retried once and then falls back to the pre-hop position.
With ``stepper.verbosity`` above 5 the number of corrected hops is printed.
``rho_dagger_hop`` (default ``true``) selects whether the stochastic hop enters :math:`\rho^\dagger` at all; with
``false`` the deposit is displaced by :math:`\Delta t\nabla D` alone.

.. _Chap:ItoKMCDiffusiveDepositApproximation:

.. note::

   ``reflect_ito`` makes the wall reflecting for diffusion while it stays absorbing for drift.
   This is an approximation, chosen because the physical anode depletion layer it suppresses has a thickness
   :math:`D_e/v_{\textrm{drift}}`, below a micron in atmospheric air, far below typical cell sizes, while ``inside``
   replaces it with an artifact of width :math:`\sqrt{2D_e\Delta t}` that does not converge with :math:`\Delta t`
   :cite:`Peters2002`.
   Reconsider the setting if the mesh resolves below about one micron, if the ions are mobile or diffusive enough for
   the sheath to respond, or if anode-sheath dynamics are themselves studied.
   A hop that passes through geometry thinner than ``bisect_step`` is not detected, and a reflected position is not
   tested against the domain boundary.

.. _Chap:ItoKMCCdrProducts:

CDR reaction products
---------------------

Îto products are particles and reach the mesh through the Îto solvers' deposition kernel.
If the CDR products of the same reaction were added to the cell that computed them, an ionization event would spread
the electron's charge over a stencil while leaving the ion's in one cell, a spurious charge separation that is largest
at the streamer head.
``cdr_products`` selects how CDR production reaches the mesh:

``particle`` (default)
   The production becomes transient computational particles (at most ``stepper.physics.max_new_particles`` per cell
   and species, placed like the Îto products), deposited with the Îto solvers' kernel, coarse-fine and cut-cell
   treatment.
   Both halves of a reaction then reach the mesh the same way.
   The placement is stochastic, so the deposited production carries a sampling error.

``mesh``
   The production is added to the cell that produced it.
   ``redistribute_cdr`` (default ``true``) then redistributes the cut-cell part that the volume fraction would damp.

Only production becomes particles: losses are taken from the cell they were computed in.
The ``parent`` placement does not apply to CDR products, which have no parents in the cell, and falls back to
``random``.
Photoionization products of CDR species are always deposited from the absorption point, nearest-grid-point under
``mesh`` and with the Îto solvers' deposition under ``particle``.
Without Îto species, ``particle`` deposits nearest-grid-point.

Space charge and conductivity filtering
---------------------------------------

The space charge can be filtered before the field solve, to damp particle noise:

.. math::

   \rho_i \rightarrow \alpha\rho_i + \frac{1-\alpha}{2}\left(\rho_{i+s} + \rho_{i-s}\right),

applied in each direction for strides :math:`s = 1,\ldots,` ``rho_filter_max_stride``, ``rho_filter_num`` times
(default 0, off), with :math:`\alpha =` ``rho_filter_alpha`` (default 0.5, a bilinear filter).
The stride may not exceed ``mesh.num_ghost``.
The ``cond_filter_*`` options filter the conductivity in the same way.
Filtering smooths physical gradients as well as noise.

.. _Chap:ItoKMCPhysicsDt:

Time step
---------

The scheme has no CFL stability limit, and the time step is chosen from accuracy limits.
With :math:`\Delta t_A`, :math:`\Delta t_D` and :math:`\Delta t_{AD}` the particle advection, diffusion and
advection-diffusion time steps (see :ref:`Chap:ItoTimeStep`), :math:`\Delta t_\textrm{CDR}` the CDR (and solid)
advection-diffusion time step, :math:`\tau = \epsilon_0/\sigma` the dielectric relaxation time and
:math:`\Delta t_\textrm{phys}` the physics time step, the stepper takes

.. math::

   \Delta t = \min\left(C_A\Delta t_A,\, C_D\Delta t_D,\, C_{AD}\Delta t_{AD},\,
   C_\textrm{CDR}\Delta t_\textrm{CDR},\, f_\tau\tau,\, f_\textrm{phys}\Delta t_\textrm{phys}\right),

with the factors ``max_particle_advection_cfl`` (default 10), ``max_particle_diffusion_cfl``,
``max_particle_advection_diffusion_cfl`` (both unlimited by default), ``fluid_advection_diffusion_cfl`` (default 0.5,
at most 0.9), ``relax_dt_factor`` (default 500) and ``physics_dt_factor`` (default 1).
The result is then raised to the lower bounds ``min_particle_*_cfl`` (default 0), limited to grow or shrink by at most
the factors ``max_dt_growth`` and ``max_dt_shrink`` from the previous step, and finally clamped to
[``min_dt``, ``max_dt``], which override everything else.

The physics time step is the smallest, over all cells, of

.. math::

   \Delta t_\textrm{phys} = \min_i\frac{X_i}{\left|\sum_r \nu_{ri} a_r\right|},

where :math:`\nu_{ri}` is the change in species :math:`i` when reaction :math:`r` fires once and the sum runs over the
reactions selected for the time step (all, unless ``include_dt_calc`` says otherwise, see
:ref:`Chap:ItoKMCJSONDt`).
It is evaluated after the reactions and used in the next step.
A cell without electrons but with ions would give a very large time step even if detachment can create electrons at
any moment, so the bound is also evaluated on the states reached by firing each reaction until one of its reactants is
exhausted.
Conversely, detachment can dominate the bound outside the ionization region and make it needlessly small; excluding
such reactions with ``include_dt_calc`` avoids that.

.. _Chap:ItoKMCVariables:

Published variables
-------------------

The stepper publishes the variables of its solvers under their blocks (``stepper.ito.<id>.phi``,
``stepper.cdr.<id>.phi``, ``stepper.rte.<id>.phi``, ``stepper.field.E``, ``stepper.surface.phi``, and
``stepper.surface_species.<id>.phi``), together with

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Variable
     - Content
   * - ``stepper.alpha``, ``stepper.eta``
     - The Townsend ionization and attachment coefficients (1/m) from the plasma model, evaluated from the field in
       each cell.
       They are not plotted, but can be read by derived variables and the ``ExpressionTagger``.
   * - ``stepper.solid``
     - The solid species densities, one component per species (only with solid species).
   * - ``stepper.conductivity``, ``stepper.J``
     - The conductivity and current density, computed for plot files only; enabled by ``plot_vars``.
   * - ``stepper.particles_per_patch``
     - The number of computational particles per patch; enabled by ``plot_vars``.
   * - ``stepper.physics.<name>``
     - The plot variables of the plasma model (for ``ItoKMCJSON``: gas state, molar fractions, reaction rates and
       Townsend coefficients that the chemistry asks to plot).

Streamer cases usually refine where the ionization length is under-resolved (see :ref:`Chap:CaseTaggers`):

.. code-block:: json

   "tagger": {
     "type": "ExpressionTagger",
     "refine":  [{ "name": "ionization", "value": "(stepper.alpha - stepper.eta) * dx_max", "above": 1.0 }],
     "coarsen": [{ "name": "ionization", "value": "(stepper.alpha - stepper.eta) * dx_max", "below": 0.2 }]
   }

Background-field evaluation
---------------------------

The stepper ``ItoKMCBackgroundEvaluator``
(:doxy:`ItoKMCBackgroundEvaluator <classPhysics_1_1ItoKMC_1_1ItoKMCBackgroundEvaluator>`) is
``ItoKMCGodunovStepper`` with a check on how far space charge has changed the field.
It computes the space-charge-free field and stops the run when the largest field has grown by more than
``max_field_growth``, or the field in any cell differs from it by more than ``rel_field_growth`` (relative).
It is used to evolve a background ionization until it starts affecting the field.

.. _Chap:ItoKMCPhysics:

The ItoKMCPhysics interface
===========================

A plasma model derives from :doxy:`ItoKMCPhysics <classPhysics_1_1ItoKMC_1_1ItoKMCPhysics>`.
Its constructor populates the species lists (``m_itoSpecies``, ``m_cdrSpecies``, ``m_rtSpecies``, and optionally the
surface and solid species) and the reaction lists (``m_kmcReactions``, and optionally ``m_photoReactions`` and
``m_surfaceReactions``), and it implements

* ``getNeutralDensity``, ``computeAlpha`` and ``computeEta``: the neutral density and the Townsend coefficients, which
  the stepper publishes as ``stepper.alpha`` and ``stepper.eta``;
* ``computeMobilities`` and ``computeDiffusionCoefficients``: the plasma species' fluid transport coefficients as
  functions of time, position and field;
* ``updateReactionRates``: the KMC rates :math:`c_r` in a cell, given the field, position, particle numbers, densities
  and their gradients, time step, grid spacing and volume fraction;
* ``secondaryEmissionEB`` and ``secondaryEmissionDomain``: the secondaries released at the embedded boundary and the
  domain boundary;
* ``physicsOptions``: the options of the ``physics`` block.

Virtual functions with defaults cover the initial surface charge, surface and solid species, and extra plot
variables.
The KMC options shared by all models (``algorithm``, ``crit_num``, ``SSA_num``, ``SSA_lim``, ``prop_eps``,
``max_iter``, ``exit_tolerance``, ``max_new_particles``, ``max_new_photons`` and ``debug``) are listed in
:ref:`Chap:ReferencePlasmaModels`.

.. _Chap:ItoKMCJSON:

JSON chemistry (ItoKMCJSON)
===========================

``ItoKMCJSON`` reads the species, reactions, transport data and boundary emission from JSON.
The chemistry is given inline as ``stepper.physics.chemistry``, or read from the file named by
``stepper.physics.chemistry_file`` when ``chemistry`` is absent.
A chemistry file may contain comments; a case file, and a chemistry given inline in it, may not.
Other options of the ``physics`` block:

* ``unknown_keys``: ``"abort"`` (default) or ``"warn"``.
  Every object in the chemistry is checked against the keys the parser reads from it, and an unknown key is reported
  with the object it appears in, the allowed key it most likely misspells, and the list of allowed keys.
  Keys that are only read for some settings of another key (e.g. ``species`` of ``particle placement``, read only by
  ``downstream``) are unknown otherwise.
* ``print_rates`` (default ``false``): write the fluid rate :math:`k(E/N)` of every plasma reaction, in the order of
  the chemistry, to ``print_rates_filename`` (default ``fluid_rates.dat``), for :math:`E/N` from
  ``print_rates_minEN`` to ``print_rates_maxEN`` (default 1 to 1000 Td) at ``print_rates_num_points`` points (default
  200) with ``print_rates_spacing`` (default ``exponential``), evaluated at ``print_rates_pos``.
* ``verbosity``: above 0, trace the parser.

The top level of the chemistry has the keys

.. list-table::
   :header-rows: 1
   :widths: 25 10 65

   * - Key
     - Required
     - Content
   * - ``gas``
     - yes
     - Gas law and background species.
   * - ``alpha``, ``eta``
     - yes
     - Townsend ionization and attachment coefficients.
   * - ``plasma species``
     - yes
     - Îto and CDR species.
   * - ``photon species``
     - no
     - Photon species and their absorption coefficients.
   * - ``plasma reactions``
     - no
     - Reactions between plasma species.
   * - ``photoionization``
     - no
     - Photo-reactions.
   * - ``particle placement``
     - no
     - Where new particles are placed.
   * - ``electrode emission``, ``dielectric emission``, ``domain emission``
     - no
     - Secondary emission.
   * - ``field emission``
     - no
     - Field emission.
   * - ``surface species``, ``surface reactions``, ``solid species``
     - no
     - Surface and solid species and their reactions.

All quantities are in SI units unless stated otherwise; :math:`E/N` is in Townsend.
Species names are unique across all kinds of species.
Plasma, photon, surface and solid species names consist of letters, digits and underscores, not starting with a digit,
because expressions refer to them (``stepper.cdr.N2_plus.phi``).

.. _Chap:ItoKMCJSONTables:

Tabulated data
--------------

Coefficients given as ``"type": "table vs E/N"`` are read from column data, e.g. BOLSIG+ output, into a
:ref:`Chap:LookupTable`.
The keys are the same everywhere; ``<q>`` is the name of the tabulated quantity in each context (``alpha/N``,
``eta/N``, ``mu*N``, ``D*N``, ``eV``, ``rate/N``):

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Key
     - Meaning
   * - ``file``
     - Data file (required).
   * - ``header``
     - Read the data from the line that equals this string up to the next empty line, as in BOLSIG+ output. Without
       it the whole file is read. Lines starting with ``#`` or ``/`` are skipped.
   * - ``E/N column``, ``<q> column``
     - Columns holding :math:`E/N` and the quantity (default 0 and 1).
   * - ``scale E/N``, ``scale <q>``
     - Scale factors applied to the columns.
   * - ``min E/N``, ``max E/N``
     - Truncate the table, after scaling.
   * - ``num points``, ``spacing``
     - Resample to this many points (default 1000) with ``exponential`` (default) or ``uniform`` spacing.
   * - ``dump``
     - Write the resampled table to this file.

Gas
---

``gas/law`` holds one or more named gas laws and selects one with ``id``; ``plot: true`` adds the gas pressure,
temperature and number density to the plot files.
The only law type is ``ideal``, with ``temperature`` (K) and ``pressure`` (Pa), from which the number density
:math:`N = pN_\textrm{A}/(RT)` follows.

``gas/background species`` lists the neutral species with densities :math:`N_i = \chi_i(\mathbf{x})N`.
Each has an ``id``, a ``molar fraction``, and optionally ``plot`` (plot the molar fraction).
The molar fraction is either ``{"type": "constant", "value": ...}`` or ``"type": "table vs height"``, read from the
two-column file ``file`` versus the coordinate ``axis`` (``x``, ``y`` or ``z``), with the optional keys
``height column`` (default 0), ``molar fraction column`` (default 1), ``height scale``, ``fraction scale``,
``min height``, ``max height``, ``num points`` (default 1000), ``spacing`` (default ``uniform``) and ``dump``.
Molar fractions are not renormalized; a warning is issued if they do not sum to one at the origin.

.. code-block:: json

   "gas": {
     "law": {
       "id": "air",
       "air": {"type": "ideal", "temperature": 300, "pressure": 1E5}
     },
     "background species": [
       {"id": "N2", "molar fraction": {"type": "constant", "value": 0.8}},
       {"id": "O2", "molar fraction": {"type": "constant", "value": 0.2}, "plot": true}
     ]
   }

Townsend coefficients
---------------------

``alpha`` and ``eta`` are required.
They give ``stepper.alpha`` and ``stepper.eta`` for refinement criteria, and the rates of ``alpha*v`` and ``eta*v``
reactions.
The ``type`` is

* ``constant`` with ``value`` (1/m);
* ``table vs E/N``, tabulating :math:`\alpha/N` (``alpha/N column``, ``scale alpha/N``) or :math:`\eta/N` (``eta/N
  column``, ``scale eta/N``), see :ref:`Chap:ItoKMCJSONTables`;
* ``auto`` with ``species``: computed from the reactions as :math:`\alpha = \sum_r k_r/\left(\mu E\right)`, summed over
  the reactions whose only plasma reactant is ``species`` and that increase it (decrease it for :math:`\eta`), with
  the background densities included and :math:`\mu` the mobility of ``species``.
  This keeps the coefficients consistent with the reactions.
  ``alpha*v`` and ``eta*v`` reactions cannot be used with ``auto``.

``plot: true`` plots the coefficient; ``preview`` writes it versus :math:`E/N` to the named file, controlled by
``preview min E/N``, ``preview max E/N``, ``preview num points``, ``preview spacing`` and ``preview pos``.

Plasma species
--------------

Each entry of ``plasma species`` has

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Key
     - Meaning
   * - ``id``, ``Z``
     - Name and charge number (required).
   * - ``solver``
     - ``ito`` or ``cdr`` (required).
   * - ``mobile``, ``diffusive``
     - Whether the species drifts and diffuses (required). A mobile species needs ``mobility``, a diffusive one
       ``diffusion``.
   * - ``mobility``, ``diffusion``
     - ``{"type": "constant", "value": ...}``, ``{"type": "constant mu*N", "value": ...}`` (resp. ``constant D*N``),
       or ``table vs E/N`` with :math:`\mu N` (resp. :math:`DN`) tabulated.
   * - ``diffusion model``
     - Îto species only: ``isotropic`` (default), ``forward isotropic`` (the component of the hop against the drift
       direction is removed), or ``none``.
   * - ``temperature``
     - ``{"type": "gas"}`` (the default), ``{"type": "constant", "T": ...}``, or ``table vs E/N`` with the mean energy
       in eV tabulated, converted with :math:`T = 2\epsilon/(3k_\textrm{B})`. Used by temperature-dependent rates.
   * - ``initial particles``
     - Initial computational particles, see below.
   * - ``initial density``
     - A uniform initial density. Îto solvers sample it with ``particles_per_cell`` particles per cell.

``initial particles`` is an array whose entries add up; each entry is one of

* ``single particle``: ``position``, ``weight``;
* ``uniform distribution``: ``low corner``, ``high corner``, ``num particles``, ``weight``;
* ``sphere distribution``: ``center``, ``radius``, ``num particles``, ``weight`` (uniform in a ball);
* ``gaussian distribution``: ``center``, ``radius`` (the standard deviation of each coordinate), ``num particles``,
  ``weight``;
* ``list``: particles read from ``file``, with ``x column``, ``y column``, ``z column`` and ``w column`` (default 0 to
  3).

The initial particles of a CDR species are deposited on the mesh with nearest-grid-point.

.. code-block:: json

   "plasma species": [
     {
       "id": "e", "Z": -1, "solver": "ito", "mobile": true, "diffusive": true,
       "mobility":  {"type": "table vs E/N", "file": "bolsig_air.dat",
                     "header": "E/N (Td)\tMobility *N (1/m/V/s)"},
       "diffusion": {"type": "table vs E/N", "file": "bolsig_air.dat",
                     "header": "E/N (Td)\tDiffusion coefficient *N (1/m/s)"},
       "initial particles": [
         {"gaussian distribution": {"center": [0, 0, 0], "radius": 1E-4, "num particles": 1000, "weight": 1}}
       ]
     },
     {"id": "N2_plus", "Z": 1, "solver": "cdr", "mobile": false, "diffusive": false}
   ]

Photon species
--------------

Each entry of ``photon species`` has an ``id`` and an absorption coefficient ``kappa`` (1/m):

* ``{"type": "constant", "value": ...}``;
* ``stochastic A``, which draws a frequency :math:`f` uniformly in :math:`[f_1,f_2]` for every photon and sets

  .. math::

     \kappa = \chi_\textrm{min}p_i\left(\frac{\chi_\textrm{max}}{\chi_\textrm{min}}\right)^{\frac{f-f_1}{f_2-f_1}},

  with keys ``f1``, ``f2``, ``chi min``, ``chi max`` (1/(m Pa)), and ``neutral``, the background species whose partial
  pressure :math:`p_i` is used;
* ``stochastic B``, the same with the exponent a uniform random number in :math:`[0,1]` (keys ``chi min``, ``chi max``,
  ``neutral``).

Plasma reactions
----------------

Each entry of ``plasma reactions`` has a ``reaction`` string and a rate ``type``.

Reaction strings
________________

A reaction string has the form ``"e + N2 -> e + e + N2_plus"``; species are separated by whitespace and ``+``.
Reactants are background or plasma species; products are plasma or photon species.
Background species among the products are ignored, and a product in brackets, ``(O)``, is ignored as well, which
documents products that are not tracked.
A reaction that does not conserve charge gives a warning.
The wildcard ``@`` expands one entry into several: with ``"@": ["A", "B"]``, every ``@`` in the string is replaced by
``A`` in one reaction and by ``B`` in another.

Rates
_____

The rates are the fluid rates :math:`k` of the reaction rate equation, in
:math:`\textrm{m}^{3(n-1)}\textrm{s}^{-1}` for a reaction with :math:`n` reactants (background species included).

.. list-table::
   :header-rows: 1
   :widths: 25 30 45

   * - ``type``
     - Keys
     - Rate
   * - ``constant``
     - ``value``
     - :math:`k`
   * - ``alpha*v``, ``eta*v``
     - ``species``
     - :math:`\alpha\mu E` (resp. :math:`\eta\mu E`), with :math:`\mu` the mobility of ``species``
   * - ``table vs E/N``
     - see :ref:`Chap:ItoKMCJSONTables`, with ``rate/N column``, ``scale rate/N``
     - tabulated :math:`k(E/N)`
   * - ``function E/N exp A``
     - ``c1`` ... ``c5``
     - :math:`c_1\exp\left[-\left(\frac{c_2}{c_3 + c_4E/N}\right)^{c_5}\right]`
   * - ``function T A``
     - ``c1``, ``c2``, ``T``
     - :math:`c_1T^{c_2}`, with :math:`T` the temperature of the species ``T``
   * - ``function T1T2 A``
     - ``c1``, ``c2``, ``T1``, ``T2``
     - :math:`c_1\left(T_1/T_2\right)^{c_2}`

The temperature of a background species is the gas temperature.
:math:`\alpha` and :math:`\eta` already contain the neutral density, so ``alpha*v`` and ``eta*v`` reactions should not
list neutrals as reactants (``"e -> e + e + M_plus"``), or the density enters twice.

Modifiers
_________

The following optional keys multiply the rate; they apply in combination:

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Key
     - Effect
   * - ``scale``
     - :math:`k\rightarrow\nu k`. With :math:`\nu = 0` the reaction stays in the network but never fires.
   * - ``efficiency``
     - :math:`k\rightarrow\nu k`, the same as ``scale``.
   * - ``efficiency vs E/N``, ``efficiency vs E``
     - :math:`k\rightarrow\nu k` with :math:`\nu` read from a two-column file versus :math:`E/N` (Td) or :math:`E`
       (V/m).
   * - ``quenching pressure``
     - :math:`k\rightarrow k\,p_q/\left(p_q + p\right)`, with :math:`p_q` in Pa.
   * - ``quenching rates``
     - :math:`k\rightarrow k\,k_r/\left(k_r + k_p + k_q\right)` with :math:`k_q = (k_q/N)N`; keys ``kr``, ``kp``,
       ``kq/N``.
   * - ``gradient correction``
     - :math:`k\rightarrow k f` with
       :math:`f = 1 + \mathbf{E}\cdot\left(D_i\nabla n_i\right)/\left(n_i\mu_iE^2\right)`, clipped to
       :math:`[0,1]`, for the named species :math:`i`, which must be mobile and diffusive.
       For an ``alpha*v`` ionization this computes the source from the full electron flux, so electrons diffusing
       against the field ionize less.
   * - ``limit max k*dt``
     - Limit :math:`k\prod_jN_j` (the rate with the background densities :math:`N_j` absorbed) to this value divided
       by :math:`\Delta t`. Changes the physics; meaningful for reactions with a single plasma reactant.
   * - ``ppc threshold``
     - Switch the reaction on or off by the number of particles in the cell, see below.

``plot: true`` adds the rate :math:`k` (without the background densities) to the plot files as
``stepper.physics.<description>``, where ``description`` defaults to the reaction string.

.. _Chap:ItoKMCJSONHybrid:

Grid-dependent reactions and hybrid species
___________________________________________

``ppc threshold`` makes a reaction fire only in cells with many or few particles:

.. code-block:: json

   "ppc threshold": {"species": ["e", "e_f"], "ppc": 100, "valid region": "below"}

The reaction is active where the number of physical particles of the listed species, summed, is above (``"valid
region": "above"``) or below (``"below"``) ``ppc``, and inactive elsewhere.
All three keys are required.

This lets one physical species be tracked as particles where it is scarce and as a density where it is abundant.
With an Îto species ``e`` and a CDR species ``e_f`` with the same charge and transport data, two fast first-order
reactions convert between the two representations:

.. code-block:: json

   "plasma reactions": [
     {"reaction": "e -> e_f", "type": "constant", "value": 1E12,
      "ppc threshold": {"species": ["e", "e_f"], "ppc": 1000, "valid region": "above"}},
     {"reaction": "e_f -> e", "type": "constant", "value": 1E12,
      "ppc threshold": {"species": ["e", "e_f"], "ppc": 100, "valid region": "below"}},
     {"reaction": "@ -> @ + @ + N2_plus", "@": ["e", "e_f"], "type": "alpha*v", "species": "e"}
   ]

The gap between the two thresholds keeps cells from switching back and forth.
Every reaction of the species must be given for both representations, which the wildcard makes compact.

.. _Chap:ItoKMCJSONDt:

Reactions in the time step
__________________________

``include_dt_calc`` (default ``true``) selects whether a reaction enters the physics time step
(:ref:`Chap:ItoKMCPhysicsDt`).
Excluding all but the ionizing reactions is usually sufficient, and avoids detachment limiting the time step outside
the ionization region.

.. _Chap:ItoKMCJSONParticlePlacement:

Particle placement
------------------

The reactions give the number of new particles in a cell; ``particle placement`` sets where they go:

``random`` (default)
   Uniformly in the gas part of the cell.

``centroid``
   On the cell centroid. This creates no space charge inside the cell.

``parent``
   On top of a particle of the same species already in the cell, drawn with probability proportional to its weight.
   This introduces no sub-cell transport of its own.
   A cell without particles of that species falls back to ``random``.

``downstream``
   Uniformly in the part of the cell downstream of the particles of ``species`` (an Îto species, usually the
   electrons), computed from an upstream position in the cell.

``random`` and ``centroid`` can put secondary particles in the wake of the primaries, a source of numerical diffusion
that ``parent`` and ``downstream`` avoid.

.. code-block:: json

   "particle placement": {"method": "downstream", "species": "e"}

Photoionization
---------------

Each entry of ``photoionization`` has a ``reaction`` and optionally an ``efficiency`` (default 1); ``@`` wildcards are
allowed.
The left-hand side is one photon species, optionally with background species, which are ignored; plasma species are not
allowed.
The products are plasma species.
With photon production pre-scaled by the photoionization probability:

.. code-block:: json

   "plasma reactions": [
     {"reaction": "e + N2 -> e + Y + (N2)", "type": "alpha*v", "species": "e",
      "efficiency": 0.06, "quenching pressure": 4000.0}
   ],
   "photoionization": [
     {"reaction": "Y + (O2) -> e + O2_plus"}
   ]

With late evaluation, all photons are created and the pathways carry the probabilities; the null pathway must be
written explicitly:

.. code-block:: json

   "photoionization": [
     {"reaction": "Y -> e + O2_plus", "efficiency": 0.1},
     {"reaction": "Y -> (null)",      "efficiency": 0.9}
   ]

.. _Chap:ItoKMCJSONSecondaryEmission:

Secondary emission
------------------

``electrode emission``, ``dielectric emission`` and ``domain emission`` list the reactions triggered when an Îto
particle or a photon reaches an electrode, a dielectric, or a face of the domain.
Each entry has a ``reaction`` with one impinging Îto or photon species on the left-hand side and Îto species (or
``(null)``) on the right-hand side, and either an ``efficiency`` or, with an ``@`` wildcard, an ``efficiencies`` array
with one value per wildcard expansion.
When an impinging particle is absorbed, one of its reactions is drawn with probabilities :math:`\nu_j/\sum_j\nu_j`;
the efficiencies need not sum to one, so a null pathway is required to get an emission probability below one:

.. code-block:: json

   "dielectric emission": [
     {"reaction": "Y -> @", "@": ["e", "(null)"], "efficiencies": [0.1, 0.9]}
   ]

Charged secondaries are released only where the field pushes them away from the surface (negative ones from cathodes,
positive ones from anodes); neutral secondaries are always released.
Secondaries are placed randomly in the gas part of the cut cell.
CDR species neither trigger nor receive secondary emission; their flux into the embedded boundary is outflow.

.. _Chap:ItoKMCDomainEmission:

Emission on the domain boundary
_______________________________

``domain emission`` entries also list the faces they apply to in ``boundaries``, from ``x lo``, ``x hi``, ``y lo``,
``y hi``, ``z lo`` and ``z hi``; faces in a direction the build does not have are skipped, so one chemistry serves 2D
and 3D.
The primaries are the particles and photons that leave the domain through that face; a primary leaving through an edge
or corner cell is assigned to the nearest face, and periodic faces do not emit.
Secondaries are released uniformly in the cell next to the face (in its gas part if the cell is cut).
Domain faces carry no surface charge, and CDR fluxes through them are set by the CDR solver's boundary conditions.

.. _Chap:ItoKMCSurfaceSpecies:

Surface species
---------------

Charged states bound to dielectric surfaces, such as trapped electrons or adsorbed ions, are declared in
``surface species``, each with an ``id``, a charge number ``Z`` and an optional ``initial density``
(:math:`\textrm{m}^{-2}`, default 0).
Each is stored as an areal density on the dielectric cut cells, with its own ``SurfaceODESolver``.

The surface charge :math:`\sigma` remains the record of the charge on the surface; it is updated by the primaries and
secondaries exactly as without surface species, and the initial surface species densities are added to it.
The surface species are a breakdown of :math:`\sigma`.
The step report lists the charge of each surface species and the unassigned part of the surface charge,
:math:`\sigma - \sum_s Z_sq_\textrm{e}n_s` integrated over the surface.
A charged particle that hits a dielectric is always absorbed and its charge always goes into :math:`\sigma`; unless a
reaction assigns it to a surface species, it is unassigned.
Unassigned charge acts on the field but no reaction can consume it.
A warning is issued at start-up for every charged Îto species that has no ``dielectric emission`` reaction with a
surface species.

Surface species may appear on both sides of ``dielectric emission`` reactions, next to the one impinging species, but
not in ``electrode emission`` or ``domain emission``.
Typical reactions are capture, neutralization and photodetachment:

.. code-block:: json

   "dielectric emission": [
     {"reaction": "e -> e_s",                "efficiency": 1.0},
     {"reaction": "O2_plus + e_s -> (null)", "efficiency": 1.0},
     {"reaction": "Y + e_s -> e",            "efficiency": 0.01},
     {"reaction": "Y -> (null)",             "efficiency": 0.99}
   ]

In each cut cell the surface densities are converted to whole numbers of surface particles, and a pathway that
consumes surface species fires at most as often as these are available; where it does not fire, the primary is
absorbed and its charge is unassigned.
A pathway with surface species fires only if all its charged products can be released, and must conserve charge or
the run stops.
Without a neutralization reaction, a positive ion landing on trapped electrons leaves them in place: the total charge
is right, but the number of trapped electrons is too high.

``surface reactions`` holds first-order reactions of the surface species, such as desorption.
Each has one surface species on the left-hand side, Îto or surface species (or ``(null)``) on the right-hand side,
and a ``rate`` (:math:`\textrm{s}^{-1}`):

.. code-block:: json

   "surface reactions": [
     {"reaction": "e_s -> e", "rate": 1E3}
   ]

They are sampled exactly over the step: of the :math:`N` surface particles in a cut cell, a binomial number with
probability :math:`1-\exp\left(-K\Delta t\right)`, :math:`K = \sum_jk_j`, reacts, distributed over the reactions by a
multinomial draw with probabilities :math:`k_j/K`.
A reaction whose charged products the field would push back onto the surface does not fire.
Surface reactions do not restrict the time step.
Restarting from a checkpoint without surface species sets them to zero, with a warning.

.. _Chap:ItoKMCSolidSpecies:

Solid species
-------------

Charge carriers inside dielectrics are declared in ``solid species``, each with an ``id``, a charge number ``Z``,
``mobility`` and ``diffusion`` (both ``{"type": "constant", "value": ...}``; zero turns that transport off), an optional
``initial density`` (:math:`\textrm{m}^{-3}`, default 0), and optional ``domain bc``:

.. code-block:: json

   "solid species": [
     {"id": "e_d", "Z": -1,
      "mobility":  {"type": "constant", "value": 1E-10},
      "diffusion": {"type": "constant", "value": 0.0},
      "domain bc": {"y.lo": "wall"}}
   ]

Each solid species is transported explicitly by its own CDR solver on the solid phase, with drift
:math:`\textrm{sgn}(Z)\mu\mathbf{E}` in the field inside the dielectric, and restricts the time step through its CFL
condition and its relaxation time :math:`\epsilon_0/\sigma_s`, :math:`\sigma_s = \sum_s|Z_s|q_\textrm{e}\mu_sn_s`.
The diffusive flux is zero through all boundaries.
``domain bc`` sets ``outflow`` (default) or ``wall`` per side (``x.lo``, ``x.hi``, ``y.lo``, ...); the ``bc`` options of
the CDR solver class apply to the gas species only.
Their space charge enters the field solve, but their conductivity is not part of the semi-implicit solve.

Solid species exchange charge with the plasma only through the surface species, by ``surface reactions`` entries:

.. code-block:: json

   "surface reactions": [
     {"reaction": "e_s -> e_d", "rate": 1E3},
     {"reaction": "e_d -> e_s"}
   ]

An injection entry (a surface species to solid and optionally surface species, with a ``rate``) is sampled like the
other surface reactions, and moves its charge from the surface charge to the solid species.
Solid species that drift out of the dielectric where it meets the gas arrive at the surface and their charge is added
to the surface charge; an arrival entry (a solid species to surface species, without ``rate``, at most one per solid
species) assigns it to surface species.
Solid species that leave the dielectric elsewhere, e.g. into an electrode or through an ``outflow`` side, leave the
simulation.
Injection and arrival must conserve charge.
In a cut cell with several gas or solid volumes the surface exchanges with the first of each.
The step report lists the solid charge ``Qsolid`` and includes it in ``Qtot``.
Solid species are only solved for when the geometry has dielectrics; restarting from a checkpoint without them sets
them to zero, with a warning.

Field emission
--------------

``field emission`` entries emit a negatively charged Îto ``species`` from cathode surfaces.
``surface`` is ``electrode``, ``dielectric``, ``domain`` (with a ``boundaries`` array as for ``domain emission``), or a
material name (:ref:`Chap:ItoKMCMaterials`).
In each boundary cell a Poisson-distributed number of particles with mean :math:`JA\Delta t/q_\textrm{e}` is placed at
the cell centroid, :math:`A` being the boundary area.
The ``type`` is

* ``fowler-nordheim`` with ``work`` (:math:`\phi`, eV) and ``beta``:

  .. math::

     J = \frac{aF^2}{\phi}\exp\left(-\frac{v(f)\,b\,\phi^{3/2}}{F}\right),\qquad
     F = \beta E\times 10^{-9}\,\textrm{V}/\textrm{nm},

  with :math:`a = 1.541434\times 10^{-6}\,\textrm{A}\,\textrm{eV}\,\textrm{V}^{-2}`,
  :math:`b = 6.830890\,\textrm{eV}^{-3/2}\textrm{V}\,\textrm{nm}^{-1}`, :math:`v(f) = 1 - f + \tfrac{1}{6}f\ln f` and
  :math:`f = 1.439964\,F/\phi^2`;

* ``schottky`` with ``work``, ``beta``, ``temperature`` (:math:`T`, K) and ``lambda``:

  .. math::

     J = \lambda A_0T^2\exp\left(-\frac{\left(\phi-\Delta\phi\right)q_\textrm{e}}{k_\textrm{B}T}\right),\qquad
     \Delta\phi = \sqrt{\frac{q_\textrm{e}\beta E}{4\pi\epsilon_0}},

  with :math:`A_0 = 1.20173\times 10^6\,\textrm{A}\,\textrm{m}^{-2}\textrm{K}^{-2}`.

.. code-block:: json

   "field emission": [
     {"species": "e", "surface": "electrode", "type": "fowler-nordheim", "work": 5.0, "beta": 1},
     {"species": "e", "surface": "domain", "boundaries": ["y lo"],
      "type": "schottky", "work": 5.0, "beta": 1, "temperature": 300, "lambda": 0.5}
   ]

.. warning::

   The emitted current scales with the emitter area, which the model takes as the cut-cell boundary area.
   :math:`\beta` describes field enhancement at unresolved protrusions, but the model has no notion of their effective
   area.

.. _Chap:ItoKMCMaterials:

Surface physics per material
----------------------------

A geometry can name the materials of its electrodes and dielectrics; a geometry read from an ``.ebg`` file names them
after the file's materials (see :ref:`Chap:EBGFile`).
Entries of ``electrode emission``, ``dielectric emission`` and ``surface reactions`` then take an optional
``"surface": "<material>"``, which must be a material of the section's kind; an entry without it applies to every
material of that kind.
In ``field emission``, ``surface`` takes a material of either kind.
Each material gets the entries for all materials of its kind and the entries naming it, in file order, and the entries
add up.
A material the geometry does not have, one of the wrong kind, a geometry material named ``electrode``,
``dielectric`` or ``domain``, or ``"surface": "dielectric"`` in a material entry stops the run.
A cut cell takes the material whose implicit function is closest to zero at its boundary centroid.

.. code-block:: json

   "dielectric emission": [
     {"reaction": "e -> e_s", "efficiency": 1.0, "surface": "glass"}
   ],
   "surface reactions": [
     {"reaction": "e_s -> e", "rate": 1E8, "surface": "glass"}
   ]

.. _Chap:ItoKMCWarnings:

Caveats
=======

* **Rate consistency is the user's responsibility.**
  ``ItoKMCJSON`` does not check that the Townsend coefficients agree with the reactions, nor the units of
  three-body rates.
  BOLSIG+ output for three-body reactions may need rescaling, depending on how the cross sections were scaled, and
  that rescaling is invisible to the :math:`\eta/N` that BOLSIG+ reports.
  ``"type": "auto"`` for the Townsend coefficients avoids the inconsistency.
* **Higher-order reactions in sliver cells** are too slow: below :math:`\kappa = \kappa_\textrm{min}` the reaction
  volume stays at :math:`\kappa_\textrm{min}\Delta V` while the particles occupy only :math:`\kappa\Delta V`.
* **Photoionization probabilities are constants**, and mobilities and diffusion coefficients cannot depend on the
  species densities.
* **Diffusion models other than** ``isotropic`` change the physical diffusion against the drift, not only the
  numerical one.

Stabilizing simulations
-----------------------

As with fluid models, the plasma density can grow without bound, which is linked to the local field approximation and
to numerical diffusion.
The following measures help, at a cost in fidelity that must be checked by convergence studies:

* gradient corrections on the ionization reactions;
* ``downstream`` or ``parent`` particle placement, and Îto rather than CDR species for the ions, so that new charge is
  not placed upstream;
* a kd-tree merge method (``stepper.ito.*.merge_method``) rather than ``reinitialize``, which redraws particles in the
  wake of the old ones;
* ``forward isotropic`` diffusion;
* ``limit max k*dt`` on the fast reactions, which permits larger time steps.
