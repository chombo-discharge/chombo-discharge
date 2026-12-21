/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_RandomImplem.H
 * @brief  Implementation of CD_Random.H
 * @author Robert Marskar
 */

#ifndef CD_RANDOMIMPLEM_H
#define CD_RANDOMIMPLEM_H

// Std includes
#include <chrono>
#ifdef _OPENMP
#include <omp.h>
#endif

// Chombo includes
#include <SPMD.H>
#include <CH_Timer.H>

// Our includes
#include <CD_Random.H>
#include <CD_Case.H>
#include <CD_Location.H>
#include <CD_Units.H>
#include <CD_NamespaceHeader.H>

inline const Options&
Random::options()
{
  static const Options table = Options("random", "Random numbers")
                                 .add<int>("seed",
                                           "Seed of the random numbers. Every rank and thread adds its index, so the "
                                           "numbers depend on the number of ranks and threads. Negative draws a seed "
                                           "from the clock and writes it to pout. A restart seeds again")
                                 .defaultValue(0);

  return table;
}

inline void
Random::seed()
{
  if (!s_seeded) {
    const Case::Json block = Case::active().block("random", Random::options(), "Random");

    const int seed = Random::options().value<int>(block, "seed");

    if (seed < 0) {
      Random::setRandomSeed();
    }
    else {
      Random::setSeed(seed);
    }

    s_seeded = true;
  }
}

inline void
Random::setSeed(const int a_seed)
{
#ifdef CH_MPI
#ifdef _OPENMP
#pragma omp parallel
  {
    const int seed = a_seed + procID() * omp_get_num_threads() + omp_get_thread_num();

    s_rng = std::mt19937_64(seed);
  }
#else
  const int seed = a_seed + procID();

  s_rng = std::mt19937_64(seed);
#endif
#else
#ifdef _OPENMP
#pragma omp parallel
  {
    const int seed = a_seed + omp_get_thread_num();

    s_rng = std::mt19937_64(seed);
  }
#else
  const int seed = a_seed;

  s_rng = std::mt19937_64(seed);
#endif
#endif

  s_seeded = true;
}

inline void
Random::setRandomSeed()
{
  // A non-negative seed, so that giving it as random.seed repeats the run.
  int seed = static_cast<int>(std::chrono::system_clock::now().time_since_epoch().count() & 0x7fffffff);

  // Special hook for MPI -- master rank broadcasts the seed and everyone increments by their processor ID.
#ifdef CH_MPI
  MPI_Bcast(&seed, 1, MPI_INT, 0, Chombo_MPI::comm);
#endif

  pout() << "Random::setRandomSeed - drew seed = " << seed << "; set random.seed to it to repeat the run" << endl;

  Random::setSeed(seed);
}

template <typename T, typename>
inline T
Random::getPoisson(const Real a_mean)
{
  CH_assert(s_seeded);

  T ret = (T)0;

  if (a_mean <= 0.0) {
    return ret;
  }

  if (a_mean < 250.0) {
    std::poisson_distribution<T> poisson(a_mean);

    ret = poisson(s_rng);
  }
  else {
    // Normal approximation for large means. The continuous draw is rounded to the nearest integer;
    // truncating it would bias every sample by -1/2.
    std::normal_distribution<Real> normal(a_mean, sqrt(a_mean));

    ret = (T)llround(std::max(normal(s_rng), (Real)0.0));
  }

  return ret;
}

template <typename T, typename>
inline T
Random::getBinomial(const T a_N, const Real a_p) noexcept
{

  CH_assert(s_seeded);

  T ret = 0;

  const bool useNormalApprox = (a_N > (T)9.0 * ((1.0 - a_p) / a_p)) && (a_N > (T)9.0 * a_p / (1.0 - a_p));

  if (useNormalApprox) {
    const Real mean = a_N * a_p;

    std::normal_distribution<Real> normalDist(mean, mean * (1.0 - a_p));

    ret = (T)std::max(normalDist(s_rng), (Real)0.0);
  }
  else {
    std::binomial_distribution<T> binomDist(a_N, a_p);

    ret = binomDist(s_rng);
  }

  return ret;
}

inline Real
Random::getUniformReal01()
{
  CH_assert(s_seeded);

  return s_uniform01(s_rng);
}

inline Real
Random::getUniformReal11()
{
  CH_assert(s_seeded);

  return s_uniform11(s_rng);
}

inline Real
Random::getNormal01()
{
  CH_assert(s_seeded);

  return s_normal01(s_rng);
}

inline std::array<Real, 3>
Random::getDirection3D()
{
  CH_assert(s_seeded);

  const Real z   = 2.0 * Random::getUniformReal01() - 1.0;
  const Real phi = 2.0 * Units::pi * Random::getUniformReal01();
  const Real s   = std::sqrt(std::max(0.0, 1.0 - z * z));

  return {s * std::cos(phi), s * std::sin(phi), z};
}

inline RealVect
Random::getDirection()
{
  CH_assert(s_seeded);

  constexpr Real safety = 1.E-12;

#if CH_SPACEDIM == 2
  Real x1 = 2.0;
  Real x2 = 2.0;
  Real r  = x1 * x1 + x2 * x2;
  while (r >= 1.0 || r < safety) {
    x1 = Random::getUniformReal11();
    x2 = Random::getUniformReal11();
    r  = x1 * x1 + x2 * x2;
  }

  return RealVect(x1, x2) / sqrt(r);
#elif CH_SPACEDIM == 3
  Real x1 = 2.0;
  Real x2 = 2.0;
  Real r  = x1 * x1 + x2 * x2;
  while (r >= 1.0 || r < safety) {
    x1 = Random::getUniformReal11();
    x2 = Random::getUniformReal11();
    r  = x1 * x1 + x2 * x2;
  }

  const Real x = 2 * x1 * sqrt(1 - r);
  const Real y = 2 * x2 * sqrt(1 - r);
  const Real z = 1 - 2 * r;

  return RealVect(x, y, z);
#endif
}

template <typename T>
inline Real
Random::get(T& a_distribution)
{
  CH_assert(s_seeded);

  return a_distribution(s_rng);
}

template <typename T>
inline size_t
Random::getDiscrete(T& a_distribution)
{
  CH_assert(s_seeded);

  return a_distribution(s_rng);
}

inline RealVect
Random::randomPosition(const RealVect& a_cellPos,
                       const RealVect& a_lo,
                       const RealVect& a_hi,
                       const RealVect& a_bndryCentroid,
                       const RealVect& a_bndryNormal,
                       const RealVect& a_dx,
                       const Real      a_kappa) noexcept
{

  RealVect pos;

#ifdef CD_RZ
  // A position in the ring, in unit cell coordinates, see randomPositionInVolume.
  const auto draw = [&]() -> RealVect {
    const RealVect physical = Random::randomPositionInVolume(a_cellPos + a_lo * a_dx, a_cellPos + a_hi * a_dx);

    return (physical - a_cellPos) / a_dx;
  };

  pos = draw();

  if (a_kappa < 1.0) { // Rejection sampling, in the unit cell.
    constexpr int maxIter = 100;

    const RealVect normal = Location::unitCellNormal(a_bndryNormal, a_dx);

    bool valid = (pos - a_bndryCentroid).dotProduct(normal) >= 0.0;

    for (int iter = 0; !valid && iter < maxIter; ++iter) {
      pos   = draw();
      valid = (pos - a_bndryCentroid).dotProduct(normal) >= 0.0;
    }

    if (!valid) {
      pos = a_bndryCentroid;
    }
  }
#else
  if (a_kappa < 1.0) { // Rejection sampling, in the unit cell.
    pos = Random::randomPosition(a_lo, a_hi, a_bndryCentroid, Location::unitCellNormal(a_bndryNormal, a_dx));
  }
  else { // Regular cell. Get a position.
    pos = Random::randomPosition(a_lo, a_hi);
  }
#endif

  // Convert from unit cell coordinates to physical coordinates.
  pos = a_cellPos + pos * a_dx;

  return pos;
}

inline RealVect
Random::randomPosition(const RealVect& a_lo,
                       const RealVect& a_hi,
                       const RealVect& a_bndryCentroid,
                       const RealVect& a_bndryNormal) noexcept
{
  constexpr int maxIter = 100;

  RealVect pos   = Random::randomPosition(a_lo, a_hi);
  bool     valid = (pos - a_bndryCentroid).dotProduct(a_bndryNormal) >= 0.0;

  for (int iter = 0; !valid && iter < maxIter; ++iter) {
    pos   = Random::randomPosition(a_lo, a_hi);
    valid = (pos - a_bndryCentroid).dotProduct(a_bndryNormal) >= 0.0;
  }

  // Fall back to the boundary centroid for degenerate cut-cells where the
  // valid half-space and the bounding box do not overlap.
  if (!valid) {
    pos = a_bndryCentroid;
  }

  return pos;
}

inline RealVect
Random::randomPositionInVolume(const RealVect& a_lo, const RealVect& a_hi) noexcept
{
  RealVect pos = Random::randomPosition(a_lo, a_hi);

#ifdef CD_RZ
  // The distribution function of r in [r_lo, r_hi] is (r^2 - r_lo^2) / (r_hi^2 - r_lo^2)
  const Real r2Lo = a_lo[0] * a_lo[0];
  const Real r2Hi = a_hi[0] * a_hi[0];

  pos[0] = std::sqrt(r2Lo + Random::getUniformReal01() * (r2Hi - r2Lo));
#endif

  return pos;
}

inline RealVect
Random::randomPosition(const RealVect& a_lo, const RealVect& a_hi) noexcept
{

  RealVect pos = RealVect::Zero;

  for (int dir = 0; dir < SpaceDim; dir++) {
    pos[dir] = a_lo[dir] + Random::getUniformReal01() * (a_hi[dir] - a_lo[dir]);
  }

  return pos;
}

#include <CD_NamespaceFooter.H>

#endif
