/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_ParticleOpsImplem.H
 * @brief  Implementation of CD_ParticleOps.H
 * @author Robert Marskar
 */

#ifndef CD_PARTICLEOPSIMPLEM_H
#define CD_PARTICLEOPSIMPLEM_H

// Std includes
#include <cstdint>

// Chombo includes
#include <CH_Timer.H>
#include <PolyGeom.H>

// Our includes
#include <CD_ParticleOps.H>
#include <CD_ParticleLoops.H>
#include <CD_ParallelOps.H>
#include <CD_PolyUtils.H>
#include <CD_Random.H>
#include <CD_NamespaceHeader.H>

inline IntVect
ParticleOps::getParticleCellIndex(const RealVect& a_particlePosition,
                                  const RealVect& a_probLo,
                                  const RealVect& a_dx) noexcept
{
  return IntVect(D_DECL(std::floor((a_particlePosition[0] - a_probLo[0]) / a_dx[0]),
                        std::floor((a_particlePosition[1] - a_probLo[1]) / a_dx[1]),
                        std::floor((a_particlePosition[2] - a_probLo[2]) / a_dx[2])));
}

inline RealVect
ParticleOps::axisymmetricDiffusionStep(const RealVect& a_position, const Real a_sigma) noexcept
{
  CH_assert(SpaceDim == 2);

  const Real dx = a_sigma * Random::getNormal01();
  const Real dy = a_sigma * Random::getNormal01();
  const Real dz = a_sigma * Random::getNormal01();

  const Real x = a_position[0] + dx;

  return RealVect(D_DECL(std::sqrt(x * x + dy * dy), a_position[1] + dz, 0.0));
}

inline RealVect
ParticleOps::axisymmetricFlight(const RealVect&            a_start,
                                const std::array<Real, 3>& a_direction,
                                const Real                 a_distance) noexcept
{
  CH_assert(SpaceDim == 2);

  const Real x = a_start[0] + a_distance * a_direction[0];
  const Real y = a_distance * a_direction[1];
  const Real z = a_start[1] + a_distance * a_direction[2];

  return RealVect(D_DECL(std::sqrt(x * x + y * y), z, 0.0));
}

inline std::array<Real, 3>
ParticleOps::axisymmetricFlightVelocity(const RealVect&            a_start,
                                        const std::array<Real, 3>& a_velocity,
                                        const Real                 a_time) noexcept
{
  CH_assert(SpaceDim == 2);

  const Real x = a_start[0] + a_time * a_velocity[0];
  const Real y = a_time * a_velocity[1];
  const Real r = std::sqrt(x * x + y * y);

  if (r > 0.0) {
    return {(x * a_velocity[0] + y * a_velocity[1]) / r, (x * a_velocity[1] - y * a_velocity[0]) / r, a_velocity[2]};
  }
  else {
    return {std::sqrt(a_velocity[0] * a_velocity[0] + a_velocity[1] * a_velocity[1]), 0.0, a_velocity[2]};
  }
}

inline bool
ParticleOps::axisymmetricDomainIntersection(const RealVect&            a_start,
                                            const std::array<Real, 3>& a_direction,
                                            const Real                 a_distance,
                                            const RealVect&            a_probLo,
                                            const RealVect&            a_probHi,
                                            Real&                      a_s) noexcept
{
  CH_assert(SpaceDim == 2);
  CH_assert(a_distance > 0.0);

  // Along the flight, x(t) = r0 + t ux, y(t) = t uy and z(t) = z0 + t uz, with t the distance flown, so that
  // r(t)^2 = A t^2 + B t + C.
  const Real A = a_direction[0] * a_direction[0] + a_direction[1] * a_direction[1];
  const Real B = 2.0 * a_start[0] * a_direction[0];
  const Real C = a_start[0] * a_start[0];

  Real tExit = std::numeric_limits<Real>::max();

  // the outer cylinder, which the flight leaves at the larger root
  if (A > 0.0) {
    const Real disc = B * B - 4.0 * A * (C - a_probHi[0] * a_probHi[0]);

    if (disc >= 0.0) {
      const Real t = (-B + std::sqrt(disc)) / (2.0 * A);

      if (t > 0.0) {
        tExit = std::min(tExit, t);
      }
    }
  }

  // the inner cylinder of a hollow domain, which the flight enters at the smaller root
  if (a_probLo[0] > 0.0 && A > 0.0) {
    const Real disc = B * B - 4.0 * A * (C - a_probLo[0] * a_probLo[0]);

    if (disc >= 0.0) {
      const Real t = (-B - std::sqrt(disc)) / (2.0 * A);

      if (t > 0.0) {
        tExit = std::min(tExit, t);
      }
    }
  }

  // the planes z = z_lo and z = z_hi
  if (a_direction[2] > 0.0) {
    tExit = std::min(tExit, (a_probHi[1] - a_start[1]) / a_direction[2]);
  }
  else if (a_direction[2] < 0.0) {
    tExit = std::min(tExit, (a_probLo[1] - a_start[1]) / a_direction[2]);
  }

  a_s = tExit / a_distance;

  return tExit <= a_distance;
}

inline bool
ParticleOps::axisymmetricEBIntersectionBisect(const RefCountedPtr<BaseIF>& a_impFunc,
                                              const RealVect&              a_start,
                                              const std::array<Real, 3>&   a_direction,
                                              const Real                   a_distance,
                                              const Real                   a_bisectStep,
                                              Real&                        a_s) noexcept
{
  CH_assert(SpaceDim == 2);

  a_s = std::numeric_limits<Real>::max();

  const auto f = [&](const Real a_t) -> Real {
    return a_impFunc->value(ParticleOps::axisymmetricFlight(a_start, a_direction, a_t));
  };

  const int  numSteps = std::max(1, static_cast<int>(std::ceil(a_distance / a_bisectStep)));
  const Real step     = a_distance / numSteps;

  Real tLower = 0.0;
  Real fLo    = f(tLower);

  for (int istep = 0; istep < numSteps; istep++) {
    const Real tUpper = tLower + step;
    const Real fHi    = f(tUpper);

    if (fLo * fHi <= 0.0) {
      Real a  = tLower;
      Real b  = tUpper;
      Real fa = fLo;

      for (int iter = 0; iter < 60 && (b - a) > 1.E-12 * a_distance; iter++) {
        const Real m  = 0.5 * (a + b);
        const Real fm = f(m);

        if (fa * fm <= 0.0) {
          b = m;
        }
        else {
          a  = m;
          fa = fm;
        }
      }

      a_s = 0.5 * (a + b) / a_distance;

      return true;
    }

    tLower = tUpper;
    fLo    = fHi;
  }

  return false;
}

inline bool
ParticleOps::axisymmetricEBIntersectionRaycast(const RefCountedPtr<BaseIF>& a_impFunc,
                                               const RealVect&              a_start,
                                               const std::array<Real, 3>&   a_direction,
                                               const Real                   a_distance,
                                               const Real                   a_tolerance,
                                               Real&                        a_s) noexcept
{
  CH_assert(SpaceDim == 2);

  a_s = std::numeric_limits<Real>::max();

  const auto dist = [&](const Real a_t) -> Real {
    return std::abs(a_impFunc->value(ParticleOps::axisymmetricFlight(a_start, a_direction, a_t)));
  };

  Real t = 0.0;
  Real d = dist(t);

  while (d < a_distance - t) {
    if (d < a_tolerance) {
      a_s = t / a_distance;

      return true;
    }

    t += d;
    d = dist(t);
  }

  return false;
}

template <typename P, typename Traits>
inline void
ParticleOps::getPhysicalParticlesPerCell(EBAMRCellData& a_ppc, const ParticleContainer<P, Traits>& a_src) noexcept
{
  CH_TIME("ParticleOps::getPhysicalParticlesPerCell(SoA)");

  const RealVect probLo = a_src.getProbLo();

  for (int lvl = 0; lvl <= a_src.getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl = a_src.getGrids()[lvl];
    const DataIterator&      dit = dbl.dataIterator();
    const RealVect           dx  = a_src.getDx()[lvl];

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex&              din  = dit[mybox];
      const ParticleSoA<P, Traits>& leaf = a_src[lvl][din];

      FArrayBox& ppc = (*a_ppc[lvl])[din].getFArrayBox();
      ppc.setVal(0.0);

      for (std::size_t i = 0; i < leaf.size(); i++) {
        const IntVect iv = ParticleOps::getParticleGridCell(leaf.position(i), probLo, dx);

        ppc(iv, 0) += leaf.weight(i);
      }
    }
  }
}

template <typename P, typename Traits>
inline void
ParticleOps::getComputationalParticlesPerCell(EBAMRCellData& a_ppc, const ParticleContainer<P, Traits>& a_src) noexcept
{
  CH_TIME("ParticleOps::getComputationalParticlesPerCell(SoA)");

  const RealVect probLo = a_src.getProbLo();

  for (int lvl = 0; lvl <= a_src.getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl = a_src.getGrids()[lvl];
    const DataIterator&      dit = dbl.dataIterator();
    const RealVect           dx  = a_src.getDx()[lvl];

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex&              din  = dit[mybox];
      const ParticleSoA<P, Traits>& leaf = a_src[lvl][din];

      FArrayBox& ppc = (*a_ppc[lvl])[din].getFArrayBox();
      ppc.setVal(0.0);

      for (std::size_t i = 0; i < leaf.size(); i++) {
        const IntVect iv = ParticleOps::getParticleGridCell(leaf.position(i), probLo, dx);

        ppc(iv, 0) += 1.0;
      }
    }
  }
}

inline IntVect
ParticleOps::getParticleGridCell(const RealVect& a_particlePosition,
                                 const RealVect& a_probLo,
                                 const RealVect& a_dx) noexcept
{
  return IntVect(D_DECL(std::floor((a_particlePosition[0] - a_probLo[0]) / a_dx[0]),
                        std::floor((a_particlePosition[1] - a_probLo[1]) / a_dx[1]),
                        std::floor((a_particlePosition[2] - a_probLo[2]) / a_dx[2])));
}

inline bool
ParticleOps::domainIntersection(const RealVect& a_oldPos,
                                const RealVect& a_newPos,
                                const RealVect& a_probLo,
                                const RealVect& a_probHi,
                                Real&           a_s)
{

  // clang-format off
  // TLDR: This code does a boundary intersection test and returns where on the interval [oldPos, newPos] the intersection
  //       happened. We do this by checking if the particle moves towards a particular domain side and ends up outside of it.
  // clang-format on

  a_s = std::numeric_limits<Real>::max();

  bool crossedDomainBoundary = false;

  const RealVect path = a_newPos - a_oldPos;

  for (int dir = 0; dir < SpaceDim; dir++) {
    for (SideIterator sit; sit.ok(); ++sit) {
      // Normal vector pointing OUT of the domain on side sit and direction dir.
      const Side::LoHiSide side      = sit();
      const RealVect       wallPoint = (side == Side::Lo) ? a_probLo : a_probHi;
      const RealVect       n0        = sign(side) * RealVect(BASISV(dir));
      const Real           normPath  = PolyGeom::dot(n0, path);

      // If normPath > 0 then the particle trajectory points towards the domain edge/face and we can have an
      // intersection.
      if (normPath > 0.0) {

        // s determines the intersection point between the particle path and the plane corresponding to the domain
        // edge/face. Note that we consider the edge/face to be an infinite plane and we just compute the intersection
        // point between each edge/face and select the closest intersection point.
        const Real s = PolyGeom::dot(wallPoint - a_oldPos, n0) / normPath;
        if (s >= 0.0 && s <= 1.0) {
          crossedDomainBoundary = true;

          if (s < a_s) {
            a_s = s;
          }
        }
      }
    }
  }

  return crossedDomainBoundary;
}

inline bool
ParticleOps::ebIntersectionBisect(const RefCountedPtr<BaseIF>& a_impFunc,
                                  const RealVect&              a_oldPos,
                                  const RealVect&              a_newPos,
                                  const Real&                  a_bisectStep,
                                  Real&                        a_s)
{

  // clang-format off
  // TLDR: We compute the intersection point using a bisection algorithm. We divide the full path into intervals and check if an interval
  //       has a root. If it does, we compute it using Brent's algorithm.
  // clang-format on

  a_s = std::numeric_limits<Real>::max();

  bool crossedEB = false;

  const Real     pathLen = (a_newPos - a_oldPos).vectorLength(); // Total path len
  const int      nsteps  = ceil(pathLen / a_bisectStep);         // Number of bisection intervals
  const RealVect dxStep  = (a_newPos - a_oldPos) / nsteps;       // Physical length of each bisection interval

  // Check each interval
  RealVect curPos = a_oldPos;
  for (int istep = 0; istep < nsteps; istep++) {
    // fa: Value of the implicit function at the start of the bisection interval
    // fb: Value of the implicit function at the end of the bisection interval
    const Real fa = a_impFunc->value(curPos);
    const Real fb = a_impFunc->value(curPos + dxStep);

    if (fa * fb <= 0.0) {

      // If this triggered we happen to know that f(pos+dxStep) > 0.0 and f(pos) < 0.0 and so we must have a root on the
      // interval. We now compute the precise location where the particle crossed the EB. For that we use a Brent root
      // finder on the interval [pos, pos+dxStep]. This is a 1D problem.
      const RealVect intersectionPos = PolyUtils::brentRootFinder(a_impFunc, curPos, curPos + dxStep);

      a_s       = (intersectionPos - a_oldPos).vectorLength() / pathLen;
      crossedEB = true;

      break;
    }
    else { // Move to next interval
      curPos += dxStep;
    }
  }

  return crossedEB;
}

inline bool
ParticleOps::ebIntersectionRaycast(const RefCountedPtr<BaseIF>& a_impFunc,
                                   const RealVect&              a_oldPos,
                                   const RealVect&              a_newPos,
                                   const Real&                  a_tolerance,
                                   Real&                        a_s)
{

  a_s = std::numeric_limits<Real>::max();

  bool ret = false;

  // Absolute distance to EB.
  auto dist = [&](const RealVect& x) -> Real {
    return std::abs(a_impFunc->value(x));
  };

  const Real D  = (a_newPos - a_oldPos).vectorLength(); // Total particle path length
  const Real D0 = dist(a_oldPos);                       // Distance to EB from starting position

  // If the distance to the EB from the starting position is smaller than the total path length, we need to check for
  // intersections.
  if (D > D0) {

    const RealVect t = (a_newPos - a_oldPos) / D; // Particle trajectory.

    // Move a_oldPos along +t. If we end up too close to the boundary the particle has intersected the BC. Note that
    // this does NOT check for whether or not the particle moves tangential to the EB surface. The length of each step
    // is the distance to the EB, so if the particle is close to the EB but moves tangentially to it, this routine will
    // be EXTREMELY slow.
    RealVect xa = a_oldPos;
    Real     r  = D;
    Real     d  = dist(xa);

    while (d < r) {

      if (d < a_tolerance) { // We collided.
        a_s = (xa - a_oldPos).vectorLength() / D;
        ret = true;

        break;
      }
      else { // We did not collide.
        xa += t * d;
        r -= d;
        d = dist(xa);
      }
    }
  }

  return ret;
}

template <typename P, typename Traits>
inline void
ParticleOps::copyDestructive(ParticleContainer<P, Traits>& a_dst, ParticleContainer<P, Traits>& a_src) noexcept
{
  CH_TIME("ParticleOps::copyDestructive(ParticleContainer<P, Traits> x2)");

  CH_assert(a_dst.getRealm() == a_src.getRealm());

  for (int lvl = 0; lvl <= a_dst.getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl = a_dst.getGrids()[lvl];
    const DataIterator&      dit = dbl.dataIterator();

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      a_dst[lvl][din].clear();                   // drop the destination leaf's particles
      a_dst[lvl][din].catenate(a_src[lvl][din]); // move the source leaf in (O(1) swap; src emptied)
    }
  }
}

template <typename P, typename Traits>
inline Real
ParticleOps::sum(const ParticleContainer<P, Traits>& a_particles) noexcept
{
  CH_TIME("ParticleOps::sum(ParticleContainer<P>)");

  Real particleSum = 0.0;

  for (int lvl = 0; lvl <= a_particles.getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl = a_particles.getGrids()[lvl];
    const DataIterator&      dit = dbl.dataIterator();

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : particleSum)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex&              din  = dit[mybox];
      const ParticleSoA<P, Traits>& leaf = a_particles[lvl][din];

      const double* w = leaf.weightColumn(); // weight column captured once, OUTSIDE the loop

      // Seed the fold with the running (thread-private) accumulator rather than 0.0 so the
      // summation order is identical to a plain 'particleSum += w[i]' loop across this thread's boxes.
      particleSum = ParticleLoops::reduce(leaf, particleSum, [&](Real acc, std::size_t i) {
        return acc + w[i];
      });
    }
  }

  return ParallelOps::sum(particleSum);
}

template <typename P, typename Traits>
inline void
ParticleOps::setData(ParticleContainer<P, Traits>&                                    a_particles,
                     const std::function<void(ParticleSoA<P, Traits>&, std::size_t)>& a_functor) noexcept
{
  CH_TIME("ParticleOps::setData(ParticleContainer<P>, std::function<void(ParticleSoA<P>&, std::size_t)>)");

  for (int lvl = 0; lvl <= a_particles.getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl = a_particles.getGrids()[lvl];
    const DataIterator&      dit = dbl.dataIterator();

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      ParticleSoA<P, Traits>& leaf = a_particles[lvl][din];

      for (std::size_t i = 0; i < leaf.size(); i++) {
        a_functor(leaf, i);
      }
    }
  }
}

#include <CD_NamespaceFooter.H>

#endif
