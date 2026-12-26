.. _Chap:DischargeInceptionModel:

Discharge inception model
*************************

The discharge inception model, in :file:`$DISCHARGE_HOME/Physics/DischargeInception`, computes inception voltages and inception probabilities for arbitrary geometries and voltage curves.
It is selected with ``"type": "DischargeInceptionStepper"`` (:doxy:`DischargeInceptionStepper <classPhysics_1_1DischargeInception_1_1DischargeInceptionStepper>`) and refines with the ``DischargeInceptionTagger``.

Model
=====

For every possible starting position :math:`\mathbf{x}` of a first electron, the model computes the avalanche integral

.. math::
   :label: K_integral

   K\left(\mathbf{x}\right) = \int_{\mathbf{x}}^{\text{until }\alpha_{\text{eff}} \leq 0} \alpha_{\text{eff}}(E,\mathbf{x}^\prime)\,\text{d}l,

along the electron's path, i.e. along the field line in the direction :math:`-\mathbf{E}`, where :math:`E = |\mathbf{E}|` and :math:`\alpha_{\text{eff}} = \alpha - \eta` is the effective ionization coefficient.
The integration stops where :math:`\alpha_{\text{eff}} \leq 0` or where the path leaves the gas.
A streamer incepts if :math:`K \geq K_c`, with :math:`K_c` set by ``K_inception``.
Optionally (``eval_townsend``, on by default) it also evaluates the Townsend criterion for a self-sustained discharge by ion feedback,

.. math::

   T\left(\mathbf{x}\right) = \gamma\left(\exp\left[K\left(\mathbf{x}\right)\right]-1\right) \geq 1,

where the :math:`\exp(K)-1` positive ions of the avalanche drift along :math:`\mathbf{E}` to a cathode and release secondary electrons with the coefficient :math:`\gamma(E,\mathbf{x})` at the point where they strike it.
The region where :math:`K \geq K_c` or :math:`T \geq 1` is the critical volume :math:`V_c`, and its intersection with cathode surfaces the critical surface :math:`A_c`; both depend on voltage and polarity.

The electric field is a superposition :math:`\mathbf{E} = U\mathbf{E}_1 + \mathbf{E}_\rho`, where :math:`\mathbf{E}_1` is the field with unit potential on the electrodes and :math:`\mathbf{E}_\rho` the field of a given space and surface charge, so only two field solves are needed at the start of the run.

The model runs in one of two modes, set by ``mode``.

.. _Chap:StationaryMode:

Stationary mode
---------------

``"stationary"`` (the default) sweeps the voltage for both polarities:

#. The critical field :math:`E_c`, the root of :math:`\alpha_{\text{eff}}(E) = 0`, is found with Brent's method, evaluating the coefficients at the origin.
#. The sweep starts at :math:`(1 + \Delta_U)E_c/\max|\mathbf{E}_1|`, the lowest voltage at which :math:`\alpha_{\text{eff}} > 0` anywhere, with :math:`\Delta_U` given by ``rel_step_dU``.
#. :math:`K(\mathbf{x}; \pm U)` is computed, and the next voltage is extrapolated from the last two so that the largest :math:`K` grows by ``step_dK``, but by at most a factor :math:`1+\Delta_U`.
#. The sweep stops when the largest :math:`K` reaches ``limit_max_K``, or after 50 voltages.

The streamer inception voltage of each starting position is interpolated linearly between the two sweep voltages whose :math:`K` bracket :math:`K_c`,

.. math::

   U_{\text{inc, streamer}}\left(\mathbf{x}\right) = U_a + \frac{K_c - K_a}{K_b - K_a}\left(U_b - U_a\right),

and the Townsend inception voltage likewise from :math:`T` and 1.
The inception voltage :math:`U_{\text{inc}}(\mathbf{x})` is the smaller of the two, and its minimum over :math:`\mathbf{x}` is the minimum inception voltage, attained for a first electron at the critical position.
``output_file`` (default ``report.txt``) receives the minimum, streamer and Townsend inception voltages of both polarities with their critical positions, and, for each sweep voltage and polarity, the largest :math:`K` and :math:`T` with their positions, the critical volume and surface, and the ionization volume (where :math:`\alpha_{\text{eff}} > 0`).
All work is done at initialization, so the driver can run with ``"max_steps": 0``.

.. _Chap:TransientMode:

Transient mode
--------------

``"transient"`` follows the voltage curve :math:`U(t)` of the case and, at every step, recomputes :math:`K(\mathbf{x},t)`, :math:`T(\mathbf{x},t)`, :math:`V_c(t)` and :math:`A_c(t)`.
It also transports negative ions, whose ensemble-averaged density :math:`\langle n_-\rangle` satisfies

.. math::

   \frac{\partial \langle n_-\rangle}{\partial t} + \nabla\cdot\left(-\mu_-\mathbf{E}\langle n_-\rangle - D_-\nabla\langle n_-\rangle\right) = 0,

where :math:`\mu_-` and :math:`D_-` are the ion mobility and diffusion coefficient.
From these it computes the rate at which first electrons appear in the critical region,

.. math::

   \lambda(t) = \int_{V_c(t)}\left(S_{\text{bg}} + k_d\langle n_-\rangle\right)\left(1 - \frac{\eta}{\alpha}\right)\text{d}V + \int_{A_c(t)}\frac{j_e}{e}\,\text{d}A,

where :math:`S_{\text{bg}}` is the background ionization rate, :math:`k_d` the detachment rate, :math:`1 - \eta/\alpha` the probability that an electron is not attached before it ionizes, and :math:`j_e` the field emission current density, which is counted only where the field points into the surface.
The volume integral runs over valid cells whose :math:`K \geq K_c`.
The inception probability is

.. math::
   :label: DischargeInceptionProbability

   P(t) = 1 - \exp\left(-\int_0^t \lambda\left(t^\prime\right)\text{d}t^\prime\right),

integrated with the trapezoidal rule, and the probability of a first electron in :math:`[t, t+\Delta t]` is :math:`\Delta P = \left[1-P(t)\right]\lambda(t)\Delta t`.
``output_file`` receives the time series of the voltage, :math:`\max K`, :math:`\max T`, :math:`V_c`, :math:`A_c`, the ionization volume, :math:`\lambda`, :math:`P`, :math:`\Delta P`, and the statistical time lag, the average waiting time for the first electron,

.. math::

   \tau(t) = \frac{1}{P(t)}\int_0^t t^\prime\left[1-P(t^\prime)\right]\lambda(t^\prime)\,\text{d}t^\prime.

Other moments, such as the spread of the waiting time, follow from :math:`P` and :math:`\lambda` in the same way.

The time step is the smallest of ``cfl`` times the ion transport limit (with ``ion_transport``), the step over which the voltage changes by the fraction ``voltage_eps`` (the first step is ``first_dt``, and the step changes by at most the fraction ``max_dt_change`` from one step to the next), and ``max_dt``, and at least ``min_dt``.
``transport_integrator`` is the ion transport integrator, ``"euler"``, ``"heun"`` (the default) or ``"imex"`` (see :ref:`Chap:AdvectionDiffusionModel`).
Pay particular attention to the initial ion density, the ion mobility and the detachment rate, which set :math:`\lambda`.

Algorithms
==========

Inception integral
------------------

:math:`K` is computed with tracer particles (see :ref:`Chap:TracerParticleSolver`).
Every cell where :math:`\alpha_{\text{eff}} > 0` is seeded with one particle at its center (centroid in cut cells), and each particle moves along :math:`-\hat{\mathbf{E}}` while accumulating :math:`\alpha_{\text{eff}}` in its weight.
With ``"inception_integrator": "euler"`` a step of length :math:`\Delta X` is

.. math::

   \mathbf{X}^{k+1} = \mathbf{X}^k - \hat{\mathbf{E}}\left(\mathbf{X}^k\right)\Delta X, \qquad
   w^{k+1} = w^k + \alpha_{\text{eff}}\left(\mathbf{X}^k\right)\Delta X,

and with ``"trapz"`` (the default) the trapezoidal rule

.. math::

   \mathbf{X}^\prime &= \mathbf{X}^k - \hat{\mathbf{E}}\left(\mathbf{X}^k\right)\Delta X, \\
   \mathbf{X}^{k+1} &= \mathbf{X}^k - \frac{\Delta X}{2}\left[\hat{\mathbf{E}}\left(\mathbf{X}^k\right) + \hat{\mathbf{E}}\left(\mathbf{X}^\prime\right)\right], \\
   w^{k+1} &= w^k + \frac{\Delta X}{2}\left[\alpha_{\text{eff}}\left(\mathbf{X}^k\right) + \alpha_{\text{eff}}\left(\mathbf{X}^\prime\right)\right].

A particle stops where :math:`\alpha_{\text{eff}} < 0`; a particle that would cross an electrode, dielectric or domain boundary completes a partial step to the intersection and stops.
With ``"full_integration": false`` it also stops when its weight reaches :math:`K_c`, which is cheaper but caps :math:`K` at :math:`K_c` (and :math:`T` at 1).
When all particles have stopped, they are moved back to their starting positions and their weights deposited on the mesh, which gives :math:`K(\mathbf{x})`.
The Townsend criterion uses the same machinery: positive ions move along :math:`+\hat{\mathbf{E}}` in steps of ``townsend_grid_dx`` grid cells and take the value of :math:`\gamma` where they strike a cathode.

.. _Chap:DischargeInceptionStepSizeSelection:

The step length along a field line is

.. math::

   \Delta X &= \min\left(\frac{\Delta_\alpha}{\alpha_{\text{eff}}}, \Delta_{\nabla\alpha}\frac{\alpha_{\text{eff}}}{\left|\nabla\alpha_{\text{eff}}\right|}\right), \\
   \Delta X &\leftarrow \min\left(\max\left(\Delta X, \Delta_{\textrm{grid,min}}\Delta x\right), \Delta_{\textrm{grid,max}}\Delta x\right), \\
   \Delta X &\leftarrow \max\left(\min\left(\Delta X, \Delta_{\textrm{phys,max}}\right), \Delta_{\textrm{phys,min}}\right),

with :math:`\Delta_\alpha` = ``alpha_dx``, :math:`\Delta_{\nabla\alpha}` = ``grad_alpha_dx``, :math:`\Delta_{\textrm{grid,min}}` and :math:`\Delta_{\textrm{grid,max}}` = ``min_grid_dx`` and ``max_grid_dx`` (in units of the grid spacing :math:`\Delta x`) and :math:`\Delta_{\textrm{phys,min}}` and :math:`\Delta_{\textrm{phys,max}}` = ``min_phys_dx`` and ``max_phys_dx`` (in m).
The physical bounds are applied last and take precedence.
``min_grid_dx`` is also the precision of the boundary intersection.

.. _Chap:DischargeInceptionInputData:

Input data
==========

The transport data are function settings (see :ref:`Chap:CaseFunctions`) in ``stepper.physics``:

.. list-table::
   :header-rows: 1
   :widths: 25 20 55

   * - Key
     - Arguments
     - Meaning
   * - ``alpha``, ``eta``
     - ``E``, ``pos``
     - Townsend ionization and attachment coefficients (1/m).
   * - ``background_rate``
     - ``E``, ``pos``
     - Background ionization rate :math:`S_{\text{bg}}` (1/(m\ :sup:`3` s)).
   * - ``detachment_rate``
     - ``E``, ``pos``
     - Detachment rate :math:`k_d` (1/s), with :math:`\text{d}n_e/\text{d}t = k_d n_-`.
   * - ``field_emission``
     - ``E``, ``pos``
     - Field emission current density :math:`j_e` (A/m\ :sup:`2`).
   * - ``secondary_emission``
     - ``E``, ``pos``
     - Secondary emission coefficient :math:`\gamma`.
   * - ``ion_mobility``, ``ion_diffusion``
     - ``E``
     - Negative ion mobility and diffusion coefficient.
   * - ``ion_density``
     - ``pos``
     - Initial negative ion density.
   * - ``rho``, ``sigma``
     - ``pos``
     - Space charge (C/m\ :sup:`3`) and surface charge (C/m\ :sup:`2`) density.

A function that is left out is zero, and any other key in ``stepper.physics`` stops the run.
The voltage curve is the case's ``voltage``, a function of the time ``t``, and is one if the case has none.
``stepper.field`` and ``stepper.cdr`` select the field solver and the ion solver, and ``stepper.tracer`` configures the tracer particle solver.
For example, with tabulated Townsend coefficients scaled by the neutral density:

.. code-block:: json

   {
     "parameters": {
       "pressure": 1.0,
       "temperature": 300.0,
       "N": "pressure * atm / (kB * temperature)"
     },
     "stepper": {
       "type": "DischargeInceptionStepper",
       "K_inception": 12,
       "plot_vars": ["K", "Uinc", "T"],
       "field": {"type": "FieldSolverGMG"},
       "cdr": {"type": "CdrCTU"},
       "physics": {
         "alpha": {"kind": "table", "file": "bolsig_air.dat", "of": "E",
                   "header": "E/N (Td)\tTownsend ioniz. coef. alpha/N (m2)",
                   "scale": ["N * 1E-21", "N"], "range": ["10 * (N * 1E-21)", "2000 * (N * 1E-21)"],
                   "spacing": "exponential", "points": 500},
         "eta": {"kind": "table", "file": "bolsig_air.dat", "of": "E",
                 "header": "E/N (Td)\tTownsend attach. coef. eta/N (m2)",
                 "scale": ["N * 1E-21", "N"], "range": ["10 * (N * 1E-21)", "2000 * (N * 1E-21)"],
                 "spacing": "exponential", "points": 500},
         "secondary_emission": {"kind": "constant", "value": 1E-3}
       },
       "tagger": {"type": "DischargeInceptionTagger", "max_voltage": 2000.0, "buffer": 4}
     }
   }

.. warning::

   The critical field is found from :math:`\alpha` and :math:`\eta` at the origin, between :math:`10^{-10}` and :math:`10^{10}` V/m.
   Coefficients that depend on position, or that have no root of :math:`\alpha_{\text{eff}}` in that range, give a wrong start of the voltage sweep.

.. _Chap:DischargeInceptionConfiguration:

Configuration and output
========================

The main options of the ``stepper`` block are

* ``mode``, ``K_inception`` (required) and ``eval_townsend``.
* ``rel_step_dU``, ``step_dK`` and ``limit_max_K``: the voltage sweep in stationary mode.
* ``inception_integrator`` and ``full_integration``: the integration of :math:`K`.
* ``min_phys_dx``, ``max_phys_dx``, ``min_grid_dx``, ``max_grid_dx``, ``alpha_dx``, ``grad_alpha_dx`` and ``townsend_grid_dx``: the step lengths along field lines.
* ``transport_integrator``, ``ion_transport``, ``cfl``, ``first_dt``, ``min_dt``, ``max_dt``, ``max_dt_change`` and ``voltage_eps``: ion transport and time step in transient mode.
* ``output_file``.

Every option, with its default and limits, is listed in :ref:`Chap:ReferenceDischargeInceptionStepper`.
``plot_vars`` adds data to the plot files: ``field`` (potential, field and charges), ``K``, ``T``, ``Uinc`` (inception voltages), ``alpha``, ``eta``, ``bg_rate``, ``detachment``, ``emission``, and the variables of the ``poisson``, ``tracer`` and ``ions`` solvers.
In stationary mode the plot files hold :math:`K` and :math:`T` for every sweep voltage and both polarities.

Mesh refinement
===============

The ``DischargeInceptionTagger`` refines where

.. math::

   \alpha_{\text{eff}}\left(\left|\mathbf{E}\right|, \mathbf{x}\right)\Delta x > \lambda,

with :math:`\lambda` = ``refine_alpha`` (default 1), :math:`\Delta x` the largest grid spacing, and the field evaluated at the voltage ``max_voltage``, which has no default.
``buffer`` grows the tagged region, and ``"plot": true`` writes :math:`\alpha_{\text{eff}}\Delta x` to the plot files.
In transient mode, set ``max_voltage`` to the peak of the voltage curve.
In stationary mode the voltage range is only known after the run, so one may run once with an estimate and then again with the largest inception voltage from the report.
The tagger requires ``DischargeInceptionStepper``.

.. _Chap:DischargeInceptionSetup:

Setting up a new problem
========================

Start a case directory from the template of the module:

.. code-block:: bash

   discharge new DischargeInception mycase

The template, :file:`$DISCHARGE_HOME/Physics/DischargeInception/Templates/case.json`, runs the stationary mode for a wire-wire geometry in air, and holds the files it refers to.
Check it and run it as in :ref:`Chap:FirstCase`.
Examples are listed in :ref:`Chap:ExamplesDischargeInception`.
