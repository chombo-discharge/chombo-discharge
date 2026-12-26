.. _Chap:KineticMonteCarlo:

Kinetic Monte Carlo
===================

Kinetic Monte Carlo (KMC) algorithms are composed of various methods for stochastically simulating chemically reacting systems.
While various flavors of KMC are encountered in different fields of science, KMC in the context of ``chombo-discharge`` is primarily associated with chemistry kernels.

Concept
-------

In ``chombo-discharge`` the Kinetic Monte Carlo solver advances a state (or multiple states) represented e.g. as state vectors

.. math::

   \vec{X}(t) = \begin{pmatrix}
   X_1(t) \\
   X_2(t) \\
   X_3(t) \\
   \vdots
   \end{pmatrix}

Each row in :math:`\vec{X}` represents the population of some chemical species, and is indexed by an integer.
Reactions between species are represented stoichiometrically as

.. math::

   X_A + X_B + \ldots \xrightarrow{k} X_C + X_D + \ldots,

where :math:`k` is the reaction rate.
Each such reaction is associated with a state change in :math:`\vec{X}`, e.g.

.. math::

   \vec{X}\xrightarrow{r} \vec{X} + \vec{\nu}_r,

where :math:`r` is the reaction type and :math:`\nu_r` is the state change associated with the firing of *one* reaction of type :math:`r`.
A set of such reactions is called the *reaction network* :math:`\vec{R}`.

Propensities :math:`a_r\left(\vec{X}\right)` are defined such that :math:`a_r\left(\vec{X}\right)\textrm{d}t` is the probability that exactly one reaction of type :math:`r` occurs in the time interval :math:`[t, t+\textrm{d}t]`.
For unimolecular reactions of the type

.. math::

   X_A + X_B + \ldots \xrightarrow{k} \emptyset

with :math:`A \neq B \neq \ldots` the propensity function is :math:`k X_A X_B \ldots`.
For bimolecular reactions of the type

.. math::

   2X_A \xrightarrow{k} \emptyset

the propensity is :math:`k \frac{1}{2} X_A(X_A-1)` because there are :math:`\frac{1}{2}X_A(X_A-1)` unique pairs of molecules of type A.
Propensities for higher-order reactions can then be expanded using the binomial theorem.
For example, for a third-order reaction :math:`3X_A\xrightarrow{k} \emptyset` the propensity function is :math:`k\frac{1}{6}X_A(X_A-1)(X_A-2)`. 

Various algorithms can be used for advancing the state :math:`\vec{X}` for an arbitrary reaction network :math:`\vec{R}`.

#. The :ref:`Chap:KMCSSAAdvance` (SSA).
   The SSA is also known as the Gillespie algorithm :cite:`Gillespie1977`, and is an exact stochastic solution to the above problem.
   However, it becomes inefficient as the number of reactions per unit time grows. 
   
#. :ref:`Chap:KMCtauAdvance`, which is an approximation to the SSA which uses Poisson sampling of the underlying reactions. 

#. Hybrid advance that switches between the SSA and tau-leaping in their respective limits, see :ref:`Chap:KMCHybridAdvance`.
   The hybrid algorithm is taken from :cite:t:`Cao2006`, and switches between tau leaping and the SSA in their respective limits.

.. _Chap:KMCSSAAdvance:

Stochastic simulation algorithm
-------------------------------

For the SSA we compute the time until the next reaction by

.. math::

   T = \frac{1}{\sum_{r\in\vec{R}} a_r}\ln\left(\frac{1}{u_1}\right)

where :math:`A = \sum_{r\in\vec{R}} a_r` and :math:`u_1` is a uniformly distributed random variable between :math:`0` and :math:`1`.
The type of reaction that fires is determined from

.. math::

   r_c = \textrm{smallest integer satisfying } \sum_{r^\prime = 1}^{r_c} a_{r^\prime} > u_2A,

where :math:`u_2` is another uniformly distributed random variable between :math:`0` and :math:`1`.
The state is then advanced as

.. math::

   \vec{X}(t+T) = \vec{X}(t) + \vec{\nu}_{r_c}.


.. _Chap:KMCtauAdvance:

Tau leaping
-----------

With tau-leaping the state is advanced over a time :math:`\Delta t` as

.. math::

   \vec{X}\left(t+\Delta t\right) =  \vec{X}\left(t\right) + \sum_{r\in\vec{R}} \vec{\nu}_r\mathcal{P}\left(a_r\left[\vec{X}\left(t\right)\right]\Delta t\right),

   
where :math:`\mathcal{P}` is a Poisson-distributed random variable.
Note that tau leaping may fail to give a thermodynamically valid state, and should thus be used in combination with step rejection.

The interval :math:`\Delta t` handed to the solver is substepped, and each substep is limited such that the propensities change by no more than a relative factor :math:`\epsilon`.
This is the same criterion that the hybrid algorithm applies to its non-critical reactions, see :ref:`Chap:KMCLeapCondition`.
Substeps that yield an invalid state are rejected and retried with a halved time step, so :math:`\epsilon` is what controls the accuracy of the leap while step rejection only guards validity.

.. _Chap:KMCLeapCondition:

Leap condition
______________

The leap :math:`\tau` is bounded, for every reactant :math:`X_i` of the reactions being leaped, by the smallest of

.. math::

   \tau \leq \frac{f_i}{\left|\mu_i\right|},\quad
   \tau \leq \frac{f_i^2}{\sigma_i^2},\quad
   \tau \leq \frac{f_i}{\lambda_i},

where :math:`f_i = \max\left(\epsilon X_i, 1\right)` and

.. math::

   \mu_i = \sum_r \nu_{ir} a_r,\quad
   \sigma_i^2 = \sum_r \nu_{ir}^2 a_r,\quad
   \lambda_i = \sum_{r:\, \nu_{ir} < 0} \left|\nu_{ir}\right| a_r.

The first two bounds are the leap condition of :cite:t:`Cao2006` on the mean and variance of the *net* change in :math:`X_i`.
The third bounds the *gross* consumption of :math:`X_i`: the reactions that remove it may not, between them, be expected to fire more than :math:`f_i` times during the leap.
The net change does not see this when production and loss nearly cancel, as they do for a fast intermediate in quasi-steady state, and the Poisson-sampled firings of the fast reaction then routinely exceed the population they draw on.
Such a leap is rejected and retried with a smaller step, but the accepted step is then conditioned on the outcome of the random draw, which biases the result.
The consumption bound resolves the fast reaction instead, and for a reactant that is only consumed it coincides with the first bound.
Note that :math:`\epsilon` scales all three bounds but never removes them: for :math:`\epsilon \geq 1` the expected consumption of a reactant may reach or exceed its population, so the bounds no longer keep the sampled firings below the populations and the validity of the leap then rests on step rejection alone.
The floor :math:`f_i = 1` at zero population applies for any :math:`\epsilon`.

Tau-leaping variants
____________________

The following forms of tau-leaping are also supported:

#. Midpoint tau-leaping.
#. Poisson random-corrections tau-leaping.
#. Implicit Euler-type tau-leaping. 

These methods can be used either as standalone methods or together with the hybrid algorithm.

.. warning::

   We do not recommend implicit methods for reactive problems.
   The reason for this is that exponential growth follows the equation

   .. math::

      \partial_t X = k X,

   where :math:`k>0` is a growth rate.
   Application of the implicit Euler rule to this system yields

   .. math::

      X^{n+1} = \frac{X^n}{1 - k\Delta t},

   which has a pole at :math:`\Delta t = k^{-1}`, and which is only non-negative for :math:`k\Delta t < 1`.
   Similarly, the discretization can then lead to a large overshoot.   
   In practice, the time step then has to be limited to :math:`\Delta t < k^{-1}`.

   On the other hand, an explicit Euler update would yield

   .. math::

      X^{n+1} = \left(1+k\Delta t\right) X^n,

   which is stable for any :math:`\Delta t` (provided :math:`k` is positive).

.. _Chap:KMCHybridAdvance:

Hybrid algorithm
----------------

The hybrid algorithm is taken from :cite:t:`Cao2006`.
Assume that we wish to integrate over some time :math:`\Delta t`, which proceeds as follows:

#. Let :math:`\tau = 0` be the simulated time within :math:`\Delta t`. 
#. Partition the reaction set :math:`\vec{R}` into *critical* and *non-critical* reactions.
   The critical reactions are defined as the subset of :math:`\vec{R}` that are within :math:`N_{\textrm{crit}}` firings away from exhausting one of its reactants.
   The non-critical reactions are defined as the remaining subset.

#. Compute a time step :math:`\Delta \tau_{\textrm{nc}}` such that the non-critical reactions satisfy the leap condition in :ref:`Chap:KMCLeapCondition`, and let the leap candidate be

   .. math::

      \Delta \tau_{\textrm{leap}} = \min\left(\Delta t - \tau, \Delta \tau_{\textrm{nc}}\right).

#. If :math:`A\Delta\tau_{\textrm{leap}}` is smaller than some specified threshold, where :math:`A` is the total propensity of *all* reactions, tau leaping is inefficient and the whole reaction set is advanced with the SSA over :math:`\Delta\tau_{\textrm{leap}}` (or until a specified number of reactions have fired).
   Let :math:`\tau \rightarrow \tau + \Delta\tau_{\textrm{leap}}` (or the time of the last firing) and return to step 2.
   This decision is made from :math:`\Delta\tau_{\textrm{leap}}` alone, before any critical waiting time is drawn, so that it cannot depend on the value of that draw.

#. Draw the time :math:`\Delta \tau_{\textrm{c}}` until the firing of the next critical reaction and select the reactive substep

   .. math::

      \Delta \tau = \min\left(\Delta \tau_{\textrm{leap}}, \Delta \tau_{\textrm{c}}\right).

#. Resolve reactions as follows:

   a. If :math:`\Delta \tau_{\textrm{c}} < \Delta \tau_{\textrm{leap}}` then one critical reaction fires.
      Advance the state using tau leaping for the non-critical reactions over :math:`\Delta\tau`, and then fire one critical reaction whose type is determined using the SSA algorithm.

   b. Otherwise: No critical reactions fire.
      Advance the state using tau-leaping for the non-critical reactions only.

#. Check if :math:`\vec{X}` is a thermodynamically valid state.

   a. If the state is valid, accept it and let :math:`\tau \rightarrow \tau + \Delta\tau`.

   b. If the state is invalid, reject the advancement.
      Let :math:`\Delta\tau_{\textrm{nc}} \rightarrow \Delta \tau_{\textrm{nc}}/2` and return to step 3).

#. If :math:`\tau < \Delta t`, return to step 2.

The :cite:t:`Cao2006` algorithm requires algorithmic specifications as follows:

* The factor :math:`\epsilon` which determines the non-critical time step.
* The factor :math:`N_{\textrm{crit}}` which determines which reactions are critical or not.
* Factors for determining when and how to switch to the SSA-based algorithm in step 4.

.. _Chap:KMCSolver:

Implementation
--------------

In ``chombo-discharge``, the KMC solver is implemented as the class template :doxy:`KMCSolver <classKMCSolver>`:

.. code-block:: c++

   template <typename R, typename State, typename T = long long>
   class KMCSolver;

It is constructed from a list of reactions, ``KMCSolver<R, State, T>::ReactionList``, which is a ``std::vector<std::shared_ptr<const R>>``.
The template parameters are:

* ``R`` is the type of reaction to advance with.
* ``State`` is the state vector that the KMC and reactions will advance.
* ``T`` is the internal integer representation of populations and reaction counts. It must be a signed integer type, and must agree across ``R``, ``State`` and ``KMCSolver``.

.. tip::

   The ``KMCSolver`` C++ API is found at :doxy:`KMCSolver <classKMCSolver>`.

``KMCSolver`` is designed to operate with the possibility of separating the solver from the reaction and state types.
Several template constraints exist on the reaction type ``R`` as well as the state type ``State``.

State
_____

The ``State`` representation *must* have a member function

.. code-block:: c++

   bool isValidState() const;

This function should return true if the state is a valid one (e.g., no negative populations) and false otherwise. 
The functionality is used when using the hybrid advancement algorithm, see :ref:`Chap:KMCHybridAdvance`.

Reaction(s)
___________

The reaction representation ``R`` *must* have the following member functions:

.. code-block:: c++

   // Population of a reactant in the state
   static T population(const Reactant& a_reactant, const State& a_state);

   // Reaction propensity for the state
   Real propensity(const State& a_state) const;

   // Number of times the reaction can fire before it exhausts one of its reactants
   T computeCriticalNumberOfReactions(const State& a_state) const;

   // The reactants involved in the reaction, in any container
   const std::list<Reactant>& getReactants() const;

   // Advance the state by the number of reactions
   void advanceState(State& a_state, const T& a_numReactions) const;

Here, ``Reactant`` is whatever type the reaction uses to identify a reactant (an index, for example).
:doxy:`KMCSingleStateReaction <classKMCSingleStateReaction>` is an implementation of these requirements.

These template requirements exist so that users can define their states independent of their reactions.
Likewise, reactions can be defined to operate flexibly on state, and the ``KMCSolver`` can be defined without deep restrictions on the states and reactions that are used. 

Defining states
_______________

State representations ``State`` can be defined quite simply (e.g. just a list of indices).
In the absolute simplest case a state can be defined by maintaining a list of populations like below:

.. code-block:: c++

   class MyState {
   public:
      MyState(const size_t numSpecies) {
         m_populations.resize(numSpecies);
      }

      bool isValidState() const {
         return true;
      }
      
      std::vector<long long> m_populations;
   };

More advanced examples can distinguish between different *modes* of populations, e.g. between species that can only appear on the left/right hand side of the reactions.

Defining reactions
__________________

See :ref:`Chap:KMCSolver` for template requirements on state-advancing reactions.
Using ``MyState`` above as an example, a minimal reaction that can advance :math:`A\rightarrow B` with a rate of :math:`k=1` is

.. code-block:: c++

   class MyStateReaction {
   public:

      // List of reactants and products
      MyStateReaction(const size_t a_A, const size_t a_B) {
         m_A = a_A;
         m_B = a_B;	 
      }

      // Compute propensity
      Real propensity(const State& a_state) {
         return a_state[m_A];
      }

      // Never consider these reactions to be "critical"
      long long computeCriticalNumberOfReactions(const Mystate& a_state) {
         return std::numeric_limits<long long>::max();
      }

      // Get a vector/list/deque etc. of the reactant's. <some_container> can be e.g. std::vector<size_t> 
      std::list<size_t> R::getReactants() const {
         return std::list<size_t>{m_A};
      }      

      // Get population
      static long long population(const size_t& a_reactant, const MyState& a_state) {
         return a_state.m_populations[a_reactant];
      }

      // Advance state with reaction A -> B
      void advanceState(MyState& s, const long long& numReactions) const {
         s.m_populations[m_A] -= numReactions;
         s.m_populations[m_B] += numReactions;
      }

   protected:
      size_t m_A;
      size_t m_B;	 
   };

Advancement routines
____________________

Many advancement routines for the ``KMCSolver`` are defined internally.
The most general one that uses the hybrid advance is

.. code-block:: c++

   void advanceHybrid(State& a_state, Real a_dt, const KMCLeapPropagator& a_leapPropagator) const;

which advances ``a_state`` over the time ``a_dt`` with the :cite:t:`Cao2006` hybrid algorithm, possibly with substeps.
The leap propagator (:doxy:`KMCLeapPropagator <CD__KMCSolver_8H>`) is one of ``ExplicitEuler`` (regular tau leaping), ``Midpoint`` (Gillespie's midpoint method), ``PRC`` (Hu and Li's Poisson random correction method) or ``ImplicitEuler`` (implicit Euler tau leaping).

When using the hybrid algorithm, the user should set the hybrid solver parameters through the function

.. code-block:: c++

   void setSolverParameters(T a_numCrit, T a_numSSA, T a_maxIter, Real a_eps, Real a_SSAlim, Real a_exitTol);

where

* ``a_numCrit`` is :math:`N_{\textrm{crit}}`: a reaction is critical if it can fire fewer than this many times before it depletes one of its reactants.
* ``a_numSSA`` is the maximum number of SSA steps to run when switching from tau leaping to SSA.
* ``a_maxIter`` and ``a_exitTol`` are the maximum number of iterations and the exit tolerance of the implicit solver.
* ``a_eps`` is :math:`\epsilon`, the maximum permitted change in the propensities when tau leaping the non-critical reactions.
* ``a_SSAlim`` is the threshold for switching from tau leaping of the non-critical reactions to SSA for all reactions.

State and reaction examples
---------------------------

``chombo-discharge`` maintains some states and reaction methods that can be useful when solving problems with ``KMCSolver``.
The following two implementations are available:

#. ``KMCSingleState``, see the :doxy:`KMCSingleState C++ API <classKMCSingleState>` and the :doxy:`KMCSingleStateReaction C++ API <classKMCSingleStateReaction>`.
#. ``KMCDualState``, see the :doxy:`KMCDualState C++ API <classKMCDualState>` and the :doxy:`KMCDualStateReaction C++ API <classKMCDualStateReaction>`.

Verification
------------

Verification tests for ``KMCSolver`` are given in

* :file:`$DISCHARGE_HOME/Exec/Convergence/KineticMonteCarlo/C1`
* :file:`$DISCHARGE_HOME/Exec/Convergence/KineticMonteCarlo/C2`
* :file:`$DISCHARGE_HOME/Exec/Convergence/KineticMonteCarlo/C3`

C1: Avalanche model
___________________

An electron avalanche model is given in :file:`$DISCHARGE_HOME/Exec/Convergence/KineticMonteCarlo/C1`.
The problem solves for a reaction network

.. math::

   X + \emptyset &\xrightarrow{k_i} X + X + \emptyset \\
   X + \emptyset &\xrightarrow{k_a} \emptyset

In the limit :math:`X\gg 1` the exact solution is

.. math::

   X(t) \approx X(0)\exp\left[(k_i-k_a)t\right].

Figure :numref:`Fig:KineticMonteCarloC1` shows the Kinetic Monte Carlo solution for :math:`k_i = 2k_a = 2` and :math:`X(0) = 10`.

.. _Fig:KineticMonteCarloC1:
.. figure:: /_static/figures/KineticMonteCarloC1.png
   :width: 50%
   :align: center

   Comparison of Kinetic Monte Carlo solution with reaction rate equation for an avalanche-like problem.


C2: Schlögl model
_________________

Solutions to the Schlögl model are given in :file:`$DISCHARGE_HOME/Exec/Convergence/KineticMonteCarlo/C2`.
For the Schlögl model we solve for a single population :math:`X` with the reactions

.. math::

   B_1 + 2X &\xrightarrow{c_1} 3X, \\
   3X  &\xrightarrow{c_2} B1 + 2X, \\
   B2  &\xrightarrow{c_3} X, \\
   X  &\xrightarrow{c_4} B2.   

The states :math:`B_1` and :math:`B_2` are buffered states with populations that do not change during the reactions. 
Figure :numref:`Fig:KineticMonteCarloC2` shows the Kinetic Monte Carlo solutions for rates

.. math::

   c_1 &= 3\times 10^{-7}, \\
   c_2 &= 10^{-4}, \\
   c_3 &= 10^{-3}, \\
   c_4 &= 3.5

and :math:`B_1 = 10^5`, :math:`B_2 = 2\times 10^5`.
The initial state is :math:`X(0) = 250`.

.. _Fig:KineticMonteCarloC2:
.. figure:: /_static/figures/KineticMonteCarloC2.png
   :width: 50%
   :align: center

   Convergence to bi-stable states for the Schlögl model.

C3: Stiff two-group model
_________________________

A stiff two-group electron chemistry is given in :file:`$DISCHARGE_HOME/Exec/Convergence/KineticMonteCarlo/C3`.
A slow branching reaction feeds a fast reaction that relaxes back,

.. math::

   e &\xrightarrow{\nu_i} el + el + M^+, \\
   el &\xrightarrow{\nu_r} e,

with :math:`\nu_i = 7.468\times 10^{9}\,\textrm{s}^{-1}` and :math:`\nu_r = 1.741\times 10^{11}\,\textrm{s}^{-1}`, so that :math:`el` turns over :math:`\nu_r\Delta t = 1.74` times per step of :math:`\Delta t = 10\,\textrm{ps}`.
Every reaction is first order, so the moment equations

.. math::

   \frac{\textrm{d}}{\textrm{d}t}\begin{pmatrix}\langle e\rangle \\ \langle el\rangle\end{pmatrix} = \begin{pmatrix} -\nu_i & \nu_r \\ 2\nu_i & -\nu_r\end{pmatrix}\begin{pmatrix}\langle e\rangle \\ \langle el\rangle\end{pmatrix}

are exact and the program integrates them for reference.
The example runs many realizations from a specified number of initial electrons and prints the mean populations after every step, so both limits can be checked: many realizations, and many initial particles where tau leaping rather than the SSA does the work.
This is the case that requires the consumption bound in :ref:`Chap:KMCLeapCondition`: the net change of :math:`el` is small however many times it turns over, and a leap bounded by the net change alone samples more relaxations than there are :math:`el` particles.
Figure :numref:`Fig:KineticMonteCarloC3` shows the hybrid midpoint solution for :math:`\epsilon = 0.5` and :math:`N_{\textrm{crit}} = 5`, starting from a single electron; the mean of :math:`e + el` at :math:`t = 1\,\textrm{ns}` agrees with the moment equations to within the sampling error of :math:`0.2\%`.

.. _Fig:KineticMonteCarloC3:
.. figure:: /_static/figures/KineticMonteCarloC3.png
   :width: 50%
   :align: center

   Mean populations for the stiff two-group model, hybrid midpoint tau leaping against the moment equations.

