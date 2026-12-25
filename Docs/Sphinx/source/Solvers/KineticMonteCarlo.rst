.. _Chap:KineticMonteCarlo:

Kinetic Monte Carlo
===================

The kinetic Monte Carlo (KMC) solver advances the populations of a well-mixed, chemically reacting system stochastically.
In ``chombo-discharge`` it is the chemistry kernel of :ref:`Chap:ItoKMC`, where it runs independently in every grid cell.

Model
-----

The state is a vector of integer populations :math:`\vec{X} = (X_1, X_2, \ldots)`.
A reaction :math:`r`, e.g. :math:`X_A + X_B \xrightarrow{k} X_C + X_D`, changes the state by :math:`\vec{\nu}_r` each time it fires.
Its propensity :math:`a_r(\vec{X})` is such that :math:`a_r\,\textrm{d}t` is the probability that it fires once in :math:`[t, t+\textrm{d}t]`.
For a reaction that consumes :math:`n_i` particles of each reactant :math:`i`, the propensity is the rate times the number of distinct reactant combinations,

.. math::

   a_r = k\prod_i \binom{X_i}{n_i},

e.g. :math:`kX_AX_B` for :math:`X_A + X_B\rightarrow\ldots` and :math:`\frac{k}{2}X_A(X_A-1)` for :math:`2X_A\rightarrow\ldots`.

The solver offers three algorithms:

#. The stochastic simulation algorithm (SSA) :cite:`Gillespie1977`, which is exact but fires one reaction at a time and becomes expensive when many reactions fire.
#. Tau leaping, which fires each reaction a Poisson-distributed number of times over a step.
#. The hybrid algorithm of :cite:t:`Cao2006`, which uses each of the two in its own limit.

.. _Chap:KMCSSAAdvance:

Stochastic simulation algorithm
-------------------------------

With :math:`A = \sum_r a_r`, the time to the next reaction is

.. math::

   T = \frac{1}{A}\ln\left(\frac{1}{u_1}\right),

and the reaction that fires is the smallest :math:`r_c` with :math:`\sum_{r=1}^{r_c} a_r > u_2A`, where :math:`u_1, u_2` are uniform random numbers in :math:`(0,1)`.
The state becomes :math:`\vec{X} + \vec{\nu}_{r_c}`, and the steps repeat until the end of the interval.

.. _Chap:KMCtauAdvance:

Tau leaping
-----------

Tau leaping advances over a step :math:`\tau` by

.. math::

   \vec{X}\left(t+\tau\right) =  \vec{X}\left(t\right) + \sum_r \vec{\nu}_r\,\mathcal{P}\left(a_r\left[\vec{X}\left(t\right)\right]\tau\right),

where :math:`\mathcal{P}(\lambda)` is a Poisson random number with mean :math:`\lambda`.
The interval given to the solver is divided into leaps that satisfy the leap condition below, and a leap that gives an invalid state (e.g. a negative population) is rejected and retried with half the step.
:math:`\epsilon` thus controls the accuracy, while rejection only guards validity.

Besides this explicit (Euler) leap, the solver has Gillespie's midpoint leap, the Poisson random correction leap of Hu and Li, and an implicit Euler leap.

.. warning::

   Implicit leaps are not suited for growing populations.
   For :math:`\partial_t X = kX` with :math:`k>0`, the implicit Euler update :math:`X^{n+1} = X^n/(1 - k\Delta t)` has a pole at :math:`k\Delta t = 1` and is negative beyond it, while the explicit update :math:`X^{n+1} = (1+k\Delta t)X^n` stays positive for any :math:`\Delta t`.

.. _Chap:KMCLeapCondition:

Leap condition
______________

The leap :math:`\tau` is bounded, for every reactant :math:`X_i` of the leaped reactions, by

.. math::

   \tau \leq \frac{f_i}{\left|\mu_i\right|},\quad
   \tau \leq \frac{f_i^2}{\sigma_i^2},\quad
   \tau \leq \frac{f_i}{\lambda_i},
   \qquad
   f_i = \max\left(\epsilon X_i, 1\right),

where

.. math::

   \mu_i = \sum_r \nu_{ir} a_r,\quad
   \sigma_i^2 = \sum_r \nu_{ir}^2 a_r,\quad
   \lambda_i = \sum_{r:\, \nu_{ir} < 0} \left|\nu_{ir}\right| a_r.

The first two are the bounds of :cite:t:`Cao2006` on the mean and variance of the net change of :math:`X_i`.
The third bounds the gross consumption: the reactions that remove :math:`X_i` may not be expected to fire more than :math:`f_i` times in the leap.
Without it, a fast intermediate in quasi-steady state, whose production and loss nearly cancel, has a small net change, and the sampled firings of its loss routinely exceed its population; rejecting those leaps biases the result towards favorable draws.
For :math:`\epsilon \geq 1` the bounds no longer keep the expected consumption below the population, and validity rests on rejection alone.

.. _Chap:KMCHybridAdvance:

Hybrid algorithm
----------------

The hybrid algorithm :cite:`Cao2006` advances over an interval :math:`\Delta t` as follows, with :math:`\tau` the time advanced so far:

#. Split the reactions into *critical* ones, which can fire fewer than :math:`N_{\textrm{crit}}` times before a reactant runs out, and *non-critical* ones.
#. Compute the leap :math:`\Delta\tau_{\textrm{nc}}` of the non-critical reactions from the leap condition, and :math:`\Delta \tau_{\textrm{leap}} = \min\left(\Delta t - \tau, \Delta \tau_{\textrm{nc}}\right)`.
#. If :math:`A\Delta\tau_{\textrm{leap}}`, the expected number of firings of all reactions, is below a threshold, leaping does not pay: advance all reactions with the SSA over :math:`\Delta\tau_{\textrm{leap}}`, or for at most a given number of steps, and go to 1.
   This is decided before the critical waiting time is drawn, so that it does not depend on that draw.
#. Draw the time :math:`\Delta \tau_{\textrm{c}}` to the next critical reaction, and let :math:`\Delta \tau = \min\left(\Delta \tau_{\textrm{leap}}, \Delta \tau_{\textrm{c}}\right)`.
#. Leap the non-critical reactions over :math:`\Delta\tau`, and if :math:`\Delta\tau_{\textrm{c}} < \Delta\tau_{\textrm{leap}}`, fire one critical reaction chosen as in the SSA.
#. If the state is invalid, reject it, halve :math:`\Delta\tau_{\textrm{nc}}` and go to 2. Otherwise accept it, advance :math:`\tau` by :math:`\Delta\tau`, and go to 1 until :math:`\tau = \Delta t`.

The parameters are :math:`\epsilon`, :math:`N_{\textrm{crit}}`, the SSA threshold and the largest number of SSA steps.

Using the solver from a case
----------------------------

In :ref:`Chap:ItoKMC`, the chemistry algorithm and its parameters are options of ``stepper.physics`` (see :ref:`Chap:ReferenceItoKMCJSON`):

.. code-block:: json

   "physics": {
     "algorithm": "hybrid_midpoint",
     "crit_num": 5,
     "prop_eps": 0.5,
     "SSA_num": 5,
     "SSA_lim": 5.0
   }

``algorithm`` is ``ssa``, one of the leaps ``explicit_euler``, ``midpoint``, ``prc`` and ``implicit_euler``, or the hybrid algorithm with one of them (``hybrid_explicit_euler``, ``hybrid_midpoint`` (default), ``hybrid_prc``, ``hybrid_implicit_euler``).
``crit_num`` is :math:`N_{\textrm{crit}}`, ``prop_eps`` is :math:`\epsilon`, ``SSA_lim`` is the SSA threshold on the expected number of firings, and ``SSA_num`` the largest number of SSA steps taken instead of a leap.
``max_iter`` and ``exit_tolerance`` control the Newton iterations of the implicit leaps.

.. _Chap:KMCSolver:

Implementation
--------------

The solver is the class template :doxy:`KMCSolver <classKMCSolver>`,

.. code-block:: c++

   template <typename R, typename State, typename T = long long>
   class KMCSolver;

defined from a list of reactions (``std::vector<std::shared_ptr<const R>>``).
``T`` is the signed integer type of populations and reaction counts.
``advanceSSA``, ``advanceTau`` and ``advanceHybrid`` advance a state over a time, the latter two with a ``KMCLeapPropagator`` (``ExplicitEuler``, ``Midpoint``, ``PRC`` or ``ImplicitEuler``); ``setSolverParameters(numCrit, numSSA, maxIter, eps, SSAlim, exitTol)`` sets the parameters above.

The solver makes few assumptions about states and reactions, so that both can be defined freely:

* ``State`` must have ``bool isValidState() const``, false for e.g. negative populations.
* ``R`` must have ``Real propensity(const State&) const``, ``T computeCriticalNumberOfReactions(const State&) const``, ``getReactants()`` (a container of reactant identifiers), ``static T population(const Reactant&, const State&)``, and ``void advanceState(State&, const T& numReactions) const``.

:doxy:`KMCSingleState <classKMCSingleState>` with :doxy:`KMCSingleStateReaction <classKMCSingleStateReaction>`, and :doxy:`KMCDualState <classKMCDualState>` with :doxy:`KMCDualStateReaction <classKMCDualStateReaction>`, implement these requirements; the dual state separates species that react from species that are only produced, such as photons.

Verification
------------

The convergence tests in :file:`Exec/Convergence/KineticMonteCarlo` check the solver against known solutions.

C1, avalanche
   :math:`X \xrightarrow{k_i} 2X` and :math:`X \xrightarrow{k_a} \emptyset`, whose mean is :math:`X(0)\exp\left[(k_i-k_a)t\right]` for large :math:`X` (:numref:`Fig:KineticMonteCarloC1`).

C2, Schlögl model
   :math:`B_1 + 2X \rightleftharpoons 3X`, :math:`B_2 \rightleftharpoons X` with buffered :math:`B_1, B_2`, which has two stable states (:numref:`Fig:KineticMonteCarloC2`).

C3, stiff two-group chemistry
   :math:`e \xrightarrow{\nu_i} 2el + M^+` and :math:`el \xrightarrow{\nu_r} e` with :math:`\nu_r \gg \nu_i`, whose first-order moment equations are exact and are integrated for reference (:numref:`Fig:KineticMonteCarloC3`).
   This is the case that needs the consumption bound of the leap condition.

.. _Fig:KineticMonteCarloC1:
.. figure:: /_static/figures/KineticMonteCarloC1.png
   :width: 50%
   :align: center

   Kinetic Monte Carlo against the reaction rate equation for the avalanche problem.

.. _Fig:KineticMonteCarloC2:
.. figure:: /_static/figures/KineticMonteCarloC2.png
   :width: 50%
   :align: center

   Convergence to the bi-stable states of the Schlögl model.

.. _Fig:KineticMonteCarloC3:
.. figure:: /_static/figures/KineticMonteCarloC3.png
   :width: 50%
   :align: center

   Mean populations for the stiff two-group model, hybrid midpoint tau leaping against the moment equations.
