.. _Chap:Random:

Random numbers
==============

``Random`` is a static class for generating pseudo-random numbers, and exists so that all random number operations can be aggregated into a single class.
Internally, ``Random`` uses a Mersenne-Twister random number generator supplied by ``std::random``. 

To use the ``Random`` class, simply include ``<CD_Random.H>``, e.g.,

.. code-block:: c++

   #include <CD_Random.H>

See :doxy:`Random <classRandom>` for the full API.

Drawing random numbers
----------------------

General approach
________________

The general routine for drawing a random number is

.. code-block:: c++

   template <typename T>
   static Real get(T& a_distribution);

Here, the template parameter ``T`` is some distribution that follows the appropriate C++ template constraints of ``<random>``.
For discrete distributions (e.g., ``std::discrete_distribution``), use ``Random::getDiscrete(a_distribution)``, which returns a ``size_t``.
For example:

.. code-block:: c++

   std::uniform_real_distribution<Real> dist(0.0, 100.0);

   const Real randomNumber = Random::get(dist);

Pre-defined distributions
_________________________

Pre-defined distributions exist for the most common operations:

* ``Random::getPoisson<T>(a_mean)`` draws an integer of type ``T`` from a Poisson distribution with mean ``a_mean``. For means of 250 and larger it draws from the normal approximation and rounds to the nearest non-negative integer.
* ``Random::getBinomial<T>(a_N, a_p)`` draws an integer from a binomial distribution with ``a_N`` trials and success probability ``a_p``.
* ``Random::getUniformReal01()`` and ``Random::getUniformReal11()`` draw uniform numbers on :math:`[0,1]` and :math:`[-1,1]`.
* ``Random::getNormal01()`` draws from a normal distribution with zero mean and unit variance.
* ``Random::getDirection()`` draws a random unit vector, and ``Random::getDirection3D()`` a unit vector in three dimensions (used in axisymmetric builds, where particles move in three dimensions).
* ``Random::randomPosition(a_lo, a_hi)`` and ``Random::randomPositionInVolume(a_lo, a_hi)`` draw random positions in a box. The latter is distributed uniformly in the volume the box occupies, which differs from the former in axisymmetric builds.

Further functions for drawing positions inside cut cells are listed in :doxy:`Random <classRandom>`.

Seeding the RNG
---------------

By default, the random number generator is seeded using the MPI rank.
It is necessary to seed MPI ranks using different seeds to avoid them producing the same number sequences.
If using MPI+OpenMP, additional steps are taken to ensure that each OpenMP thread obtains a unique random number generator.

``Driver`` (see :ref:`Chap:Driver`) will seed the random number generator.
The user sets the seed with the ``seed`` key in the ``random`` block of the case file (see :ref:`Chap:CaseFile`), e.g.

.. code-block:: json

   "random": {
     "seed": 42
   }

The default seed is 0.
Every MPI rank and OpenMP thread adds its own index to the seed, so the random numbers depend on the number of ranks and threads.
If the seed is negative, a seed is drawn from the system clock and written to ``pout``, so that the run can be repeated by setting that seed.
If running with MPI, this seed is obtained by only one of the MPI ranks and broadcast to all the other ranks, which then add their own index to it.
A restart seeds the generator again, so a restarted run does not continue the random sequence of the run it restarts from.

