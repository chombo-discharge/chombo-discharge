.. _Chap:CdrPlasmaModel:

CDR plasma model
****************

The CDR plasma model, in :file:`$DISCHARGE_HOME/Physics/CdrPlasma`, describes a low-temperature plasma in the drift-diffusion approximation, coupled to electrostatics and radiative transfer.
It is selected in a case with one of its time steppers, ``CdrPlasmaGodunovStepper`` or ``CdrPlasmaImExSdcStepper``, and a plasma model in ``stepper.physics``, normally the JSON chemistry ``CdrPlasmaJSON``.

Equations
=========

The model solves

.. math::
   :label: CdrPlasmaEquations

   &\nabla\cdot\left(\epsilon_r\nabla\Phi\right) = -\frac{\rho}{\epsilon_0}, \qquad \rho = e\sum_i Z_i n_i, \\
   &\frac{\partial\sigma}{\partial t} = F_\sigma, \\
   &\frac{\partial n_i}{\partial t} + \nabla\cdot\left(\mathbf{v}_i n_i - D_i\nabla n_i\right) = S_i,

where :math:`\Phi` is the potential, :math:`\mathbf{E} = -\nabla\Phi`, :math:`\sigma` is the surface charge on dielectric surfaces, and :math:`n_i` are the densities of the plasma species with charge numbers :math:`Z_i`.
Each species has its own convection-diffusion-reaction (CDR) solver.
Photons are described either in the diffusive (Eddington) approximation, with one equation per photon species,

.. math::

   \partial_t\Psi + \kappa\Psi - \nabla\cdot\left(\frac{1}{3\kappa}\nabla\Psi\right) = \frac{\eta}{c},

where :math:`\Psi` is the isotropic photon density, :math:`\kappa` the absorption coefficient and :math:`\eta` the photon production per unit volume and time, or by Monte Carlo sampling of discrete photons (see :ref:`Chap:MonteCarloRTE`).
The equations are closed by the plasma model, which provides

.. math::
   :label: CdrPlasmaCoupling

   \mathbf{v}_i &= \mathbf{v}_i\left(t, \mathbf{x}, \mathbf{E}, n\right), \\
   D_i &= D_i\left(t, \mathbf{x}, \mathbf{E}, n\right), \\
   S_i &= S_i\left(t, \mathbf{x}, \mathbf{E}, n, \nabla n, \Psi\right), \\
   \eta &= \eta\left(t, \mathbf{x}, \mathbf{E}, n\right),

together with the fluxes of the plasma species through electrode, dielectric and domain boundaries.
The surface charge changes by the charge that these fluxes carry onto dielectric surfaces.

The model uses the following solvers, each configured in its own block of ``stepper``:

* ``stepper.field``: the electrostatics solver (see :ref:`Chap:FieldSolver`). The applied potential is the case's ``voltage``, a function of the time ``t``.
* ``stepper.cdr``: the CDR solvers (see :ref:`Chap:CdrSolver`), one per plasma species.
* ``stepper.rte``: the radiative transfer solvers (see :ref:`Chap:RtSolver`), one per photon species. The block is required when the plasma model has photon species, and must be left out otherwise.
* ``stepper.surface``: the surface charge solver (see :ref:`Chap:SurfaceODESolver`). It is optional.
* ``stepper.physics``: the plasma model.
* ``stepper.tagger``: the cell tagger, optional.

The C++ base class of the time steppers is :doxy:`CdrPlasmaStepper <classPhysics_1_1CdrPlasma_1_1CdrPlasmaStepper>`, which couples the solvers and calls the plasma model; the steppers below implement its ``advance`` method.

Time integrators
================

Both steppers share the time step limits ``cfl``, ``relax_dt_factor``, ``min_dt`` and ``max_dt``, the options ``fast_poisson`` and ``fast_rte`` that solve the field and the radiative transfer equations only every few steps, and ``source_comp``, which sets how densities enter the reaction terms.
The time step is the smallest of

* ``cfl`` times the explicit transport limit, i.e. advection, plus diffusion when diffusion is explicit,
* ``relax_dt_factor`` times the dielectric relaxation time :math:`\epsilon_0/\sigma_c`, where :math:`\sigma_c = e\sum_i |Z_i|\mu_i n_i` is the conductivity,
* ``max_dt``,

and never smaller than ``min_dt``.
Every option, with its default, is listed in :ref:`Chap:ReferenceCdrPlasmaGodunovStepper` and :ref:`Chap:ReferenceCdrPlasmaImExSdcStepper`.

.. _Chap:godunov:

Godunov operator splitting
--------------------------

:doxy:`CdrPlasmaGodunovStepper <classPhysics_1_1CdrPlasma_1_1CdrPlasmaGodunovStepper>` splits transport from chemistry and is first order in time.
One step of length :math:`\Delta t` is

#. Advance the transport, :math:`\partial_t n_i + \nabla\cdot\left(\mathbf{v}_i n_i - D_i\nabla n_i\right) = 0`.
#. Compute the field. With semi-implicit coupling it was already obtained in the transport step.
#. Advance the reactions, :math:`\partial_t n_i = S_i`, over :math:`\Delta t` in the new field.
#. Advance the radiative transfer equations with the photon production of the reaction step.
#. Recompute the drift velocities and diffusion coefficients for the next step.

The splitting error dominates for large time steps.

**Field coupling** (``field_coupling``).
``"explicit"`` transports the species in the field at the start of the step, which is stable only for time steps up to about the dielectric relaxation time, so it needs ``relax_dt_factor`` of about 1 or less.
``"semi_implicit"`` (the default) first solves

.. math::

   \nabla\cdot\left[\left(\epsilon_r + \frac{\Delta t\,\sigma_c^k}{\epsilon_0}\right)\nabla\Phi^{k+1}\right] = -\frac{1}{\epsilon_0}\left(\rho^k + \Delta t\, e\sum_i Z_i\nabla\cdot\left(D_i\nabla n_i^k\right)\right),

which includes the field change caused by the drift over the step and removes the relaxation time limit, and then transports the species in this field.
``rho_filter_num`` and ``rho_filter_compensate`` smooth the space charge before this solve, which damps grid-scale noise such as that from discrete photons.

**Advection** (``advection_integrator``).
``"muscl"`` (the default) extrapolates the face states to the half step, including transverse terms :cite:`trebotich2015`; it uses one flux evaluation and permits the largest step.
``"euler"`` uses one evaluation without time extrapolation and ``"heun"`` two; both take the smaller unsplit time step.

**Diffusion** (``diffusion_mode``, ``diffusion_order``).
``"explicit"`` (the default) limits the time step by the diffusion CFL condition.
``"implicit"`` solves a Helmholtz equation per diffusive species instead.
``"auto"`` chooses implicit diffusion per species and step when

.. math::

   \frac{\Delta t_{\textrm{A}}}{\Delta t_{\textrm{AD}}} > \epsilon,

where :math:`\Delta t_{\textrm{A}}` and :math:`\Delta t_{\textrm{AD}}` are the advection and advection-diffusion limited time steps and :math:`\epsilon` is ``diffusion_thresh``.
``diffusion_order`` 2 uses Heun's method for explicit and Crank-Nicolson for implicit diffusion; the stepper as a whole stays first order.

**Negative densities.**
With ``floor_cdr`` (the default) negative densities are set to zero after each substep, which adds mass; ``debug`` prints how much.

A typical stepper block reads

.. code-block:: json

   "stepper": {
     "type": "CdrPlasmaGodunovStepper",
     "field_coupling": "semi_implicit",
     "advection_integrator": "muscl",
     "diffusion_mode": "auto",
     "max_dt": 1E-11,
     "field": {"type": "FieldSolverGMG"},
     "cdr": {"type": "CdrGodunov"},
     "rte": {"type": "EddingtonSP1"},
     "physics": {"type": "CdrPlasmaJSON", "chemistry": {}}
   }

where the chemistry is described in :ref:`Chap:CdrPlasmaJSON`.

.. _Chap:SISDC:

Spectral deferred corrections
-----------------------------

:doxy:`CdrPlasmaImExSdcStepper <classPhysics_1_1CdrPlasma_1_1CdrPlasmaImExSdcStepper>` is an implicit-explicit spectral deferred correction (SDC) method :cite:`Dutt2000,Minion2003`: advection and reactions are explicit, diffusion is implicit, and the field is coupled explicitly.
For :math:`\partial_t u = F(u,t)` with an approximation :math:`\widetilde{u}`, the correction :math:`\delta = u - \widetilde{u}` satisfies

.. math::

   \delta(t) = \int_{t_0}^t\left[F\left(\widetilde{u}+\delta, \tau\right) - F\left(\widetilde{u}, \tau\right)\right]d\tau + u_0 + \int_{t_0}^t F\left(\widetilde{u}, \tau\right)d\tau - \widetilde{u}(t).

The step is divided into ``subintervals`` :math:`p` with :math:`p+1` quadrature nodes (``quad_nodes``: ``"lobatto"``, ``"chebyshev"`` or ``"uniform"``).
A predictor advances the nodes with a semi-implicit Euler method, and each of the ``corr_iter`` corrections solves a discretization of the correction equation by the same method, with the integral evaluated by quadrature over the nodes.
Each correction raises the order by one, up to :math:`p+1` :cite:`Layton2005`.
Because each substep is explicit in advection, the step is limited by the advective CFL condition times the largest node spacing; uniform nodes permit the largest step but risk order reduction for many nodes.
With ``adaptive_dt`` the step size is controlled by the difference between the last two corrections, with ``max_error``, ``safety``, ``max_growth``, ``min_cfl`` and ``max_cfl`` as controller settings.

.. note::

   None of the options of ``CdrPlasmaImExSdcStepper`` beyond the shared ones has a default; the case must set all of them (see :ref:`Chap:ReferenceCdrPlasmaImExSdcStepper`).

.. _Chap:CdrPlasmaPhysics:

Plasma model interface
======================

The plasma model is an implementation of :doxy:`CdrPlasmaPhysics <classPhysics_1_1CdrPlasma_1_1CdrPlasmaPhysics>`.
It holds the list of plasma species (:ref:`Chap:CdrSpecies`) and photon species (:ref:`Chap:RtSpecies`), from which the stepper builds one solver each, and implements the closure :eq:`CdrPlasmaCoupling`:

* ``computeAlpha`` and ``computeEta``: the Townsend ionization and attachment coefficients.
* ``advanceReactionNetwork``: the CDR and photon source terms over a time interval.
* ``computeCdrDriftVelocities`` and ``computeCdrDiffusionCoefficients``.
* ``computeCdrElectrodeFluxes``, ``computeCdrDielectricFluxes`` and ``computeCdrDomainFluxes``: the boundary fluxes.
* ``initialSigma``: the initial surface charge.

The stepper calls these functions once per cell, cut cell or boundary face, from several threads.
They are ``const noexcept`` and write their results into output arguments that the caller has sized.
A model can also add plot variables.
``CdrPlasmaJSON`` is the implementation that ships with the shared binary; a new C++ model is compiled into a custom binary (see :ref:`Chap:CustomBinary`).

.. _Chap:CdrPlasmaJSON:

JSON chemistry
==============

:doxy:`CdrPlasmaJSON <classPhysics_1_1CdrPlasma_1_1CdrPlasmaJSON>` builds the plasma model from a chemistry: the background gas, the plasma and photon species, transport data, reactions and boundary reactions.
It is selected with ``"type": "CdrPlasmaJSON"`` in ``stepper.physics``.
The chemistry is given inline as ``stepper.physics.chemistry``, or in a separate JSON file named by ``stepper.physics.chemistry_file`` when ``chemistry`` is not given.
The other options of ``stepper.physics`` are (see :ref:`Chap:ReferenceCdrPlasmaJSON`):

* ``integrator``: the integrator of the reaction ODEs over a time step, ``"euler"``, ``"midpoint"`` (the default), ``"heun"`` or ``"rk4"``, with substeps of at most ``chemistry_dt``. The source term passed to the CDR solvers is :math:`S_i = \left(n_i^{k+1} - n_i^k\right)/\Delta t`. ``"none"`` evaluates the rates once at the start of the step.
* ``discrete_photons``: Poisson-sample the number of photons produced in each cell (see :ref:`Chap:CdrPlasmaDiscretePhotons`).
* ``skip_reactions``: set all reaction terms to zero, for debugging.

The chemistry is checked when the case is read: an unknown key or a value of the wrong type stops the run with a message naming the key and the allowed keys.
Its top-level keys are

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Key
     - Content
   * - ``gas``
     - Required. Gas law and neutral species.
   * - ``alpha``, ``eta``
     - Required. Townsend ionization and attachment coefficients.
   * - ``plasma species``
     - Species with a CDR solver.
   * - ``photon species``
     - Species with a radiative transfer solver.
   * - ``sigma``
     - ``{"initial density": value}``, a constant initial surface charge density (C/m\ :sup:`2`). Zero if left out.
   * - ``plasma reactions``, ``photo reactions``
     - Volumetric reactions.
   * - ``electrode reactions``, ``dielectric reactions``, ``domain reactions``
     - Secondary emission and boundary conditions.

A complete chemistry with a three-species model reads

.. code-block:: json

   "physics": {
     "type": "CdrPlasmaJSON",
     "chemistry": {
       "gas": {"law": "ideal", "temperature": 300, "pressure": 1,
               "neutral species": [{"name": "O2", "molar fraction": 0.2},
                                   {"name": "N2", "molar fraction": 0.8}]},
       "alpha": {"lookup": "morrow-lowke"},
       "eta": {"lookup": "morrow-lowke"},
       "plasma species": [
         {"name": "e", "Z": -1, "mobile": true, "diffusive": true,
          "mobility": {"lookup": "morrow-lowke e"},
          "diffusion": {"lookup": "morrow-lowke e"},
          "initial data": {"uniform": 1E10}},
         {"name": "M_plus", "Z": 1, "initial data": {"uniform": 1E10}},
         {"name": "M_minus", "Z": -1}
       ],
       "plasma reactions": [
         {"reaction": "e -> e + e + M_plus", "lookup": "alpha*v", "species": "e"},
         {"reaction": "e -> M_minus", "lookup": "eta*v", "species": "e"},
         {"reaction": "e + M_plus ->", "lookup": "constant", "rate": 2E-13},
         {"reaction": "M_minus + M_plus ->", "lookup": "constant", "rate": 2E-13}
       ]
     }
   }

The template of the module, :file:`Physics/CdrPlasma/Templates/case.json`, holds a full air chemistry with tabulated BOLSIG+ data and photoionization.

Units are SI throughout, except that the gas pressure is given in atm, :math:`E/N` in Td and energies in eV.

Tabulated data
--------------

Several keys read a column pair from an ASCII file, e.g. BOLSIG+ output.
They share the keys ``file``, ``header`` (the line after which the table starts; reading stops at the first empty line), the column indices (0-based), ``min E/N`` and ``max E/N`` (or ``min energy`` and ``max energy``) that truncate the data, and the optional ``points`` (default 1000), ``spacing`` (``"exponential"``, the default, or ``"uniform"``) and ``dump`` (write the resampled table to a file).
The data need not be sorted or regularly spaced; it is resampled into a lookup table (see :ref:`Chap:LookupTable`).
Outside the truncated range the end values are used.

Gas
---

``gas`` sets the neutral temperature :math:`T`, pressure :math:`p` and number density :math:`N`, and holds the list ``neutral species``, each with ``name`` and ``molar fraction`` (normalized to sum to one).
Neutral species are not stored on the mesh; their densities are the molar fraction times :math:`N`.
``"plot": true`` adds :math:`T`, :math:`p` and :math:`N` to the plot files.
``law`` is one of

* ``"ideal"`` (the default): constant ``temperature`` (K, default 300) and ``pressure`` (atm, default 1), and :math:`N = pN_A/(RT)`.
* ``"troposphere"``: ``temperature`` :math:`T_0`, ``pressure`` :math:`p_0`, ``molar mass`` :math:`M` (g/mol), ``gravity`` :math:`g` and ``lapse rate`` :math:`L` (K/m), all required, give as functions of the height :math:`h` (the last coordinate)

  .. math::

     T(h) = T_0 - Lh, \qquad p(h) = p_0\left(1 - \frac{Lh}{T_0}\right)^{\frac{gM}{RL}}, \qquad N(h) = \frac{p(h)N_A}{RT(h)}.

* ``"table"``: :math:`T`, :math:`p` (Pa) and the mass density (kg/m\ :sup:`3`) read from the columns ``temperature``, ``pressure`` and ``density`` of ``file`` against the height column ``height``, converted to a number density with ``molar mass``, and resampled uniformly between ``min height`` and ``max height`` with resolution ``res height``.

.. _Chap:PlasmaSpeciesJSON:

Plasma species
--------------

Each entry of ``plasma species`` has a ``name`` and a charge number ``Z``, and optionally ``mobile`` and ``diffusive`` (both default false).
Names are letters, digits and underscores, not starting with a digit, because expressions refer to them, as in ``stepper.cdr.N2_plus.phi``: write ``N2_plus`` for :math:`\text{N}_2^+`.
A name may be defined only once across neutral, plasma and photon species.
A charged species drifts with :math:`\mathbf{v} = \operatorname{sign}(Z)\mu\mathbf{E}`.

**Initial data.**
``initial data`` is the sum of any of

* ``uniform``: a constant density.
* ``gauss2`` and ``gauss4``: arrays of seeds with ``radius`` :math:`R`, ``amplitude`` :math:`n_0` and ``position`` :math:`\mathbf{x}_0`, giving :math:`n_0\exp\left(-|\mathbf{x}-\mathbf{x}_0|^2/(2R^2)\right)` and :math:`n_0\exp\left(-|\mathbf{x}-\mathbf{x}_0|^4/(2R^4)\right)`.
* ``height profile``: a density read against the height from ``file``, with the columns ``height`` and ``density``, the range ``min height``, ``max height``, ``res height``, and the optional factors ``scale height`` and ``scale density``.

``initial particles`` adds computational particles, deposited on the mesh with a nearest-grid-point scheme: ``uniform`` (in a box, ``lo corner`` and ``hi corner``), ``sphere`` (``center``, ``radius``), ``gaussian`` (``center`` and standard deviation ``radius``), each with ``number`` and ``weight``, and ``copy``, which copies the particles of a species defined earlier in the list.

.. _Chap:CdrPlasmaJSONMobility:

**Mobility and diffusion.**
A mobile species needs ``mobility`` and a diffusive species ``diffusion``, each with a ``lookup``:

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - ``lookup``
     - Coefficient and keys
   * - ``constant``
     - ``value``.
   * - ``table E/N``
     - Tabulated :math:`\mu N` (column ``mu*N``) or :math:`DN` (column ``D*N``) against :math:`E/N` (column ``E/N``), divided by :math:`N`. Optional ``scale``.
   * - ``table energy``
     - As above, but against the mean energy of the species (column ``eV``, range ``min energy``, ``max energy``).
   * - ``functionEN A``
     - :math:`c_1 E^{c_2}/N^{c_3}`, keys ``c1``, ``c2``, ``c3``.
   * - ``morrow-lowke e``
     - Electron mobility or diffusion coefficient in air :cite:`Morrow1997`.
   * - ``morrow-lowke +``, ``morrow-lowke -``
     - Positive and negative ion mobility in air :cite:`Morrow1997` (mobility only).

**Temperature.**
``temperature`` sets the species temperature, which temperature-dependent rates and energy lookups use.
``"lookup": "constant"`` takes ``value`` (K); ``"lookup": "table E/N"`` reads the mean energy :math:`\epsilon` (column ``eV``) against :math:`E/N` and sets :math:`T = 2\epsilon/(3k_B)`.
Without ``temperature`` the species has the gas temperature.

**Energy transport.**
``"energy transport": true`` adds a second CDR solver, named ``<name> energy_density``, for the energy density :math:`n_\epsilon` (eV/m\ :sup:`3`) of the species.
It requires ``initial energy`` (the initial mean energy in eV, multiplied by the initial density), ``mass`` (kg, or ``"electron"``), and ``energy params`` with ``min`` and ``max`` (bounds of the mean energy :math:`n_\epsilon/n` in eV) and ``safety`` (a density floor in that ratio).
The energy density drifts and diffuses with the coefficients of the species, the drift velocity scaled by 5/3, has the source :math:`-\boldsymbol{\Gamma}\cdot\mathbf{E}` with :math:`\boldsymbol{\Gamma} = \operatorname{sign}(Z)\mu n\mathbf{E} - D\nabla n`, plus the reaction ``energy losses`` below, and leaves electrodes and dielectrics with a thermal flux.
The species temperature is then computed from its mean energy.

Photon species
--------------

Each entry of ``photon species`` has a ``name`` and an absorption coefficient ``kappa``:

* ``"constant"``: :math:`\kappa` = ``value``.
* ``"helmholtz"``: :math:`\kappa = p_X\lambda/\sqrt{3}`, with :math:`p_X` the partial pressure (Pa) of the neutral species ``neutral`` and :math:`\lambda` = ``lambda``. This is the absorption coefficient of the three-term Helmholtz reconstruction of photoionization :cite:`Bourdon2007` (see the ``helmholtz`` photo-reaction below).
* ``"stochastic A"``: :math:`\kappa = K_1\left(K_2/K_1\right)^{(f-f_1)/(f_2-f_1)}` with :math:`K_1 = p_X\chi_{\min}`, :math:`K_2 = p_X\chi_{\max}` and :math:`f` drawn uniformly from :math:`[f_1, f_2]`, keys ``neutral``, ``f1``, ``f2``, ``chi min``, ``chi max`` :cite:`Chanrion2008`. It is meaningful only with discrete photons.

Photons are produced as products of plasma reactions.
The radiative transfer solvers solve for the number of photons that cause photoionization, so :math:`\Psi` is the number of photoionization events during the last time step.

Townsend coefficients
---------------------

``alpha`` and ``eta`` give :math:`\alpha` and :math:`\eta`, which the reactions ``alpha*v`` and ``eta*v`` use and which the stepper publishes for refinement (see :ref:`Chap:CdrPlasmaRefinement`).
``lookup`` is ``"table E/N"`` (columns ``E/N`` and ``alpha/N`` or ``eta/N``, multiplied by :math:`N`) or ``"morrow-lowke"`` (air :cite:`Morrow1997`); ``eta`` also accepts ``"constant"`` with ``value``.
``"plot": true`` adds the coefficient to the plot files.

.. _Chap:CdrPlasmaReactionsJSON:

Plasma reactions
----------------

Each entry of ``plasma reactions`` has a ``reaction`` string and a ``lookup``.
A reaction :math:`A + B + \ldots \rightarrow C + D + \ldots` with rate coefficient :math:`k` has the rate

.. math::

   R = k\, n_A n_B \ldots,

which is subtracted from the source term of a species once for each time it appears on the left and added once for each time it appears on the right.
Neutral densities on the left enter :math:`R` like any other density, so :math:`k` has units of m\ :sup:`3`/s for two-body and m\ :sup:`6`/s for three-body reactions.

The reaction string is parsed as follows:

* Species are separated by whitespace and the sides by ``->``: ``O2+e`` is one species name, ``O2 + e`` two.
* The left side holds plasma and neutral species; the right side plasma, neutral and photon species. A photon product adds :math:`R` to the source of that radiative transfer solver.
* Products in parentheses, such as ``(O)``, are ignored; they document species that are not tracked. The right side may be empty.
* A reaction that does not conserve charge gives a warning.

.. _CdrPlasma:Wildcards:

**Wildcards.**
``@`` in the reaction string stands for each species of the array ``@`` in turn, which adds one reaction per entry with the same rate:

.. code-block:: json

   {"reaction": "N2_plus + N2 + @ -> N4_plus + (@)", "@": ["N2", "O2"], "lookup": "constant", "rate": 5E-41}

**Rate coefficients.**
The ``lookup`` methods are

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - ``lookup``
     - Rate coefficient :math:`k` and keys
   * - ``constant``
     - ``rate``.
   * - ``table E/N``
     - Tabulated against :math:`E/N`, columns ``E/N`` and ``rate``.
   * - ``table energy``
     - Tabulated against the mean energy of the plasma species ``species``, columns ``eV`` and ``rate``, range ``min energy``, ``max energy``.
   * - ``functionEN expA``
     - :math:`c_1\exp\left[-\left(\frac{c_2}{c_3 + c_4 E/N}\right)^{c_5}\right]` with :math:`E/N` in Td, keys ``c1`` to ``c5``.
   * - ``functionT A``
     - :math:`c_1 T^{c_2}`, with :math:`T` the temperature of the species ``T`` (plasma or neutral), keys ``c1``, ``c2``.
   * - ``functionT1T2 A``
     - :math:`c_1\left(T_1/T_2\right)^{c_2}`, with the temperatures of the species ``T1`` and ``T2``, keys ``c1``, ``c2``.
   * - ``alpha*v``, ``eta*v``
     - :math:`\alpha\mu E` and :math:`\eta\mu E`, with :math:`\mu` the mobility of the plasma species ``species``. Used as ``e -> e + e + M_plus``, so :math:`R = \alpha|\mathbf{v}_e|n_e`.

**Modifiers.**
The rate can be modified with

* ``scale``: a factor on :math:`k`.
* ``quenching pressure`` :math:`p_q` (Pa): :math:`k \rightarrow k\,p_q/(p_q + p)`.
* ``photoionization``, with the keys ``kr``, ``kp``, ``kq/N``, ``photoi eff`` and ``excite eff``: :math:`k \rightarrow k\,\frac{k_r}{k_r + k_p + k_q}\,\xi\nu` with :math:`k_q = (k_q/N) N`, for a photon-producing reaction with radiative, predissociation and quenching rates. It cannot be combined with ``quenching pressure``.
* ``soloviev``, with ``correction`` and ``species``: the energy correction of :cite:t:`Soloviev2009`,

  .. math::

     k \rightarrow k\left(1 + \frac{\mathbf{E}\cdot D_s\nabla n_s}{\mu_s n_s E^2}\right),

  where :math:`s` is a mobile and diffusive species. The factor is limited to :math:`[0, 1]`. It is meant for rates that depend only on the field.

``"plot": true`` adds the reaction rate to the plot files under ``description`` (default: the reaction string).
A reaction whose two sides are equal changes nothing and can be used to plot a rate, such as an excitation rate.
``energy losses`` is an array of ``{"species": ..., "eV": ...}`` entries for species with energy transport: a number adds that energy (eV) per reaction to the energy density, and ``"+mean"``, ``"-mean"``, ``"+direct"`` and ``"-direct"`` add or remove the mean energy of the species, or :math:`R` itself.

.. _Chap:PhotoReactionsJSON:

Photo-reactions
---------------

Each entry of ``photo reactions`` has a ``reaction`` whose left side is exactly one photon species and whose right side holds plasma and neutral species, e.g. ``"Y -> e + O2_plus"``.
Wildcards are not supported here.
By default the photoionization rate is

.. math::

   S = \frac{\Psi}{\Delta t},

since :math:`\Psi` is the number of photoionization events in the step.
With ``helmholtz``, whose keys are ``A``, ``lambda`` and the neutral ``species``, it is

.. math::

   S = \frac{c A p_X}{\sqrt{3}\lambda}\Psi,

which completes the three-term Helmholtz reconstruction when the photon species has ``"kappa": "helmholtz"`` with the same :math:`\lambda` (the value is not taken from the photon species) and is produced with the efficiency :math:`\frac{p_q}{p+p_q}\xi\nu` times the impact ionization rate.
``scale`` multiplies the rate and ``energy losses`` takes numbers in eV.

Boundary reactions
------------------

By default the plasma species flow out of the domain: on an electrode, dielectric or domain face, a species with :math:`Z<0` leaves where the field points out of the gas (anode) and a species with :math:`Z>0` where it points in (cathode), with the flux extrapolated from the interior; other species have zero flux.
``electrode reactions``, ``dielectric reactions`` and ``domain reactions`` add inflow, i.e. secondary emission.
A reaction :math:`A \rightarrow B` with ``"lookup": "constant"`` and emission coefficient ``value`` gives an inflow of :math:`B` equal to ``value`` times the outflow of :math:`A`, where :math:`A` is a plasma species or a photon species (then the photon flux onto the surface).
Several species on the left add their outflows; wildcards are allowed; ``scale`` multiplies the coefficient; electrode and dielectric reactions take ``energy losses`` in eV per emitted particle.
Products must be plasma species.
``domain reactions`` also take ``side``, an array of faces ``"x_lo"``, ``"x_hi"``, ``"y_lo"``, and so on.
The product ``extrap``, as in ``"e -> extrap"``, instead lets the species flow through the surface with the extrapolated flux in both directions.

.. code-block:: json

   "electrode reactions": [
     {"reaction": "@ -> e", "@": ["N2_plus", "O2_plus", "Y"], "lookup": "constant", "value": 1E-3}
   ],
   "domain reactions": [
     {"reaction": "e -> extrap", "side": ["y_lo", "y_hi"]}
   ]

.. _Chap:CdrPlasmaDiscretePhotons:

Discrete photons
----------------

With the Monte Carlo solver ``McPhoto`` in ``stepper.rte``, the number of photons generated in a cell is Poisson-sampled either by the plasma model or by the solver:

* ``"discrete_photons": true`` in ``stepper.physics``, with ``"photon_generation": "deterministic"`` and ``"source_type": "number"`` for ``McPhoto``. The source terms then hold the sampled number of photons per cell and step.
* ``"discrete_photons": false``, with ``"photon_generation": "stochastic"`` and ``"source_type": "volume_rate"``. The source terms hold the photon production per volume and time, and the solver samples :math:`P\left(\eta\Delta V\Delta t\right)` photons.

.. code-block:: json

   "physics": {"type": "CdrPlasmaJSON", "discrete_photons": true, "chemistry": {}},
   "rte": {"type": "McPhoto", "*": {"photon_generation": "deterministic", "source_type": "number"}}

Caveats
-------

.. warning::

   The chemistry is integrated as the deterministic rate equations :math:`\partial_t n_i = \sum_r \pm k_r n_j n_k \ldots`.
   Nothing checks the consistency of the reaction set with the Townsend coefficients: e.g. a three-body attachment rate from BOLSIG+ may need scaling (depending on how the cross sections were scaled) that :math:`\eta/N` from the same run does not reflect.
   Check the units of three-body rates in particular.

.. _Chap:CdrPlasmaRefinement:

Published variables and refinement
==================================

Besides the variables of its solvers (e.g. ``stepper.field.E``, ``stepper.cdr.e.phi``), ``CdrPlasmaStepper`` publishes

* ``stepper.alpha`` and ``stepper.eta``: the Townsend coefficients :math:`\alpha(|\mathbf{E}|)` and :math:`\eta(|\mathbf{E}|)` of the plasma model, computed from the field when read. They are not plotted.
* ``stepper.J``: the current density.
* ``stepper.physics``: the plot variables of the plasma model, such as gas quantities and plotted reaction rates.

Refinement uses an ``ExpressionTagger`` (see :ref:`Chap:CaseTaggers`), typically on the effective ionization per cell,

.. math::

   \left(\alpha-\eta\right)\Delta x > \epsilon,

together with a criterion on the field curvature:

.. code-block:: json

   "derived": {"Emag": "norm(stepper.field.E)"},
   "stepper": {
     "tagger": {
       "type": "ExpressionTagger",
       "refine": [
         {"name": "refine_curvature", "value": "norm(grad(Emag)) * dx_max / max(Emag, 1e-30)", "above": 100.0},
         {"name": "refine_ionization", "value": "(stepper.alpha - stepper.eta) * dx_max", "above": 1.0}
       ],
       "coarsen": [
         {"name": "coarsen_curvature", "value": "norm(grad(Emag)) * dx_max / max(Emag, 1e-30)", "below": 100.0},
         {"name": "coarsen_ionization", "value": "(stepper.alpha - stepper.eta) * dx_max", "below": 0.2}
       ]
     }
   }

.. _Chap:CdrPlasmaNewProblem:

Setting up a new problem
========================

Start a case directory from the template of the module:

.. code-block:: bash

   discharge new CdrPlasma mycase

The template, :file:`$DISCHARGE_HOME/Physics/CdrPlasma/Templates/case.json`, runs ``CdrPlasmaGodunovStepper`` with the air chemistry described above, and holds the files it refers to.
Check it and run it as in :ref:`Chap:FirstCase`.
Examples are listed in :ref:`Chap:ExamplesCdrPlasma`.
