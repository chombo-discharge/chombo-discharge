/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_ParticleOps.H
 * @brief  Declaration of a static class containing some common useful particle routines that would otherwise be
 * replicated across classes.
 * @author Robert Marskar
 * @todo   In ebIntersectionRaycast we should check if the path is tangential to the EB since that can consume a lot of
 * resources.
 */

#ifndef CD_PARTICLEOPS_H
#define CD_PARTICLEOPS_H

// Chombo includes
#include <RefCountedPtr.H>
#include <BaseIF.H>
#include <RealVect.H>

// Std includes
#include <array>

// Our includes
#include <CD_EBAMRData.H>
#include <CD_ParticleMap.H>
#include <CD_ParticleContainer.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief A shallow static class for doing various kinds of particle-related operations.
 */
class ParticleOps
{
public:
  /**
   * @brief Get the cell index corresponding to the particle position
   * @param[in] a_particlePosition Particle position
   * @param[in] a_probLo Lower-left corner of computational domain
   * @param[in] a_dx Grid resolution in each direction
   * @return Particle cell index
   */
  static inline IntVect
  getParticleCellIndex(const RealVect& a_particlePosition, const RealVect& a_probLo, const RealVect& a_dx) noexcept;

  /**
   * @brief The position after an isotropic diffusion step in three dimensions, projected onto the (r, z) plane.
   * @details For axisymmetric builds, where a particle in (r, z) stands for a ring. The particle is placed at (r, 0,
   * z), moved by a three-dimensional Gaussian displacement with standard deviation a_sigma in each direction, and
   * mapped back to the radius sqrt((r + dx)^2 + dy^2) and the height z + dz. The step is exact, has no drift singular
   * at the axis, and never gives a negative radius.
   * @param[in] a_position Position (r, z).
   * @param[in] a_sigma    Standard deviation of the displacement in each direction, sqrt(2 D dt).
   * @return The new position (r, z).
   */
  static inline RealVect
  axisymmetricDiffusionStep(const RealVect& a_position, const Real a_sigma) noexcept;

  /**
   * @brief The position at a distance along a straight flight in three dimensions, projected onto the (r, z) plane.
   * @details For axisymmetric builds. The flight starts at (r, 0, z), which stands for a point on the ring at (r, z),
   * and runs along the unit vector a_direction = (x, y, z).
   * @param[in] a_start     Starting position (r, z).
   * @param[in] a_direction Unit direction of flight in three dimensions.
   * @param[in] a_distance  Distance flown.
   * @return The position (sqrt(x^2 + y^2), z) reached.
   */
  static inline RealVect
  axisymmetricFlight(const RealVect& a_start, const std::array<Real, 3>& a_direction, const Real a_distance) noexcept;

  /**
   * @brief The velocity at the end of a straight flight in three dimensions, in the frame of the end point.
   * @details For axisymmetric builds. A particle at (r, z) is placed at (r, 0, z) with the velocity a_velocity =
   * (v_r, v_theta, v_z), and flies in a straight line for the time a_time. The velocity does not change, but the
   * radial and azimuthal directions do: the result is the velocity resolved along the radial, azimuthal and axial
   * directions at the end point, where the particle is placed at azimuth zero again. The angular momentum r*v_theta
   * is conserved. A flight that ends on the axis has no azimuthal direction there, and gets v_theta = 0.
   * @param[in] a_start    Starting position (r, z).
   * @param[in] a_velocity Velocity (v_r, v_theta, v_z) at the start.
   * @param[in] a_time     Time of flight.
   * @return The velocity (v_r, v_theta, v_z) at the end point.
   */
  static inline std::array<Real, 3>
  axisymmetricFlightVelocity(const RealVect&            a_start,
                             const std::array<Real, 3>& a_velocity,
                             const Real                 a_time) noexcept;

  /**
   * @brief Where a straight flight in three dimensions first leaves an axisymmetric domain.
   * @details The domain is the body of revolution of the box (a_probLo, a_probHi) in (r, z): r_lo <= r <= r_hi and
   * z_lo <= z <= z_hi, a cylinder, or a hollow one if r_lo > 0.
   * @param[in]  a_start     Starting position (r, z), inside the domain.
   * @param[in]  a_direction Unit direction of flight in three dimensions.
   * @param[in]  a_distance  Distance flown.
   * @param[in]  a_probLo    Lower corner of the domain.
   * @param[in]  a_probHi    Upper corner of the domain.
   * @param[out] a_s         Fraction of a_distance at which the flight leaves the domain, if it does.
   * @return True if the flight leaves the domain within a_distance.
   */
  static inline bool
  axisymmetricDomainIntersection(const RealVect&            a_start,
                                 const std::array<Real, 3>& a_direction,
                                 const Real                 a_distance,
                                 const RealVect&            a_probLo,
                                 const RealVect&            a_probHi,
                                 Real&                      a_s) noexcept;

  /**
   * @brief Where a straight flight in three dimensions first crosses the EB of an axisymmetric geometry.
   * @details The implicit function is defined in (r, z) and evaluated along the projected path. The path is divided
   * into intervals of length at most a_bisectStep, and the first interval with a sign change is bisected.
   * @param[in]  a_impFunc    Implicit function, in (r, z).
   * @param[in]  a_start      Starting position (r, z).
   * @param[in]  a_direction  Unit direction of flight in three dimensions.
   * @param[in]  a_distance   Distance flown.
   * @param[in]  a_bisectStep Largest interval checked for a sign change.
   * @param[out] a_s          Fraction of a_distance at which the flight crosses the EB, if it does.
   * @return True if the flight crosses the EB within a_distance.
   */
  static inline bool
  axisymmetricEBIntersectionBisect(const RefCountedPtr<BaseIF>& a_impFunc,
                                   const RealVect&              a_start,
                                   const std::array<Real, 3>&   a_direction,
                                   const Real                   a_distance,
                                   const Real                   a_bisectStep,
                                   Real&                        a_s) noexcept;

  /**
   * @brief Where a straight flight in three dimensions first crosses the EB of an axisymmetric geometry, by ray
   * marching.
   * @details The implicit function is defined in (r, z). The distance to the body of revolution from a point in three
   * dimensions equals the distance to its meridional section from the projected point, so the flight marches along the
   * three-dimensional line in steps of |f| at the projected point, as ebIntersectionRaycast does in Cartesian
   * coordinates. The flight has crossed the EB when |f| falls below a_tolerance.
   * @param[in]  a_impFunc   Implicit function, in (r, z).
   * @param[in]  a_start     Starting position (r, z).
   * @param[in]  a_direction Unit direction of flight in three dimensions.
   * @param[in]  a_distance  Distance flown.
   * @param[in]  a_tolerance Distance to the EB at which the flight has crossed it.
   * @param[out] a_s         Fraction of a_distance at which the flight crosses the EB, if it does.
   * @return True if the flight crosses the EB within a_distance.
   */
  static inline bool
  axisymmetricEBIntersectionRaycast(const RefCountedPtr<BaseIF>& a_impFunc,
                                    const RealVect&              a_start,
                                    const std::array<Real, 3>&   a_direction,
                                    const Real                   a_distance,
                                    const Real                   a_tolerance,
                                    Real&                        a_s) noexcept;

  /**
   * @brief Get the number of physical particles per cell (SoA overload).
   * @details Sums the container-owned weight column into a_ppc, deposited NGP by grid cell.
   * @param[out] a_ppc Physical particles per cell.
   * @param[in]  a_src SoA particle source container.
   * @tparam P      Payload type.
   * @tparam Traits Column descriptor for the payload.
   */
  template <typename P, typename Traits>
  static inline void
  getPhysicalParticlesPerCell(EBAMRCellData& a_ppc, const ParticleContainer<P, Traits>& a_src) noexcept;

  /**
   * @brief Get the number of computational particles per cell (SoA overload).
   * @param[out] a_ppc Computational particles per cell.
   * @param[in]  a_src SoA particle source container.
   * @tparam P      Payload type.
   * @tparam Traits Column descriptor for the payload.
   */
  template <typename P, typename Traits>
  static inline void
  getComputationalParticlesPerCell(EBAMRCellData& a_ppc, const ParticleContainer<P, Traits>& a_src) noexcept;

  /**
   * @brief Get the grid cell where the particle lives
   * @param[in] a_particlePosition Physical particle position
   * @param[in] a_probLo           Lower-left physical corner of simulation domain
   * @param[in] a_dx               Grid resolution in each direction.
   * @return Particle grid cell
   */
  static inline IntVect
  getParticleGridCell(const RealVect& a_particlePosition, const RealVect& a_probLo, const RealVect& a_dx) noexcept;

  /**
   * @brief Compute the intersection point between a particle path and a domain side.
   * @details If the particle crossed the domain side, the output argument a_s determines the intersection point by x(s)
   * = x0 + s*(x1-x0) where x0 is the starting position (a_oldPos), x1 is the end position (a_newPos), and x(s) is the
   * intersection point with the boundary.
   * @param[in]  a_oldPos Particle starting position
   * @param[in]  a_newPos Particle end position
   * @param[in]  a_probLo Lower-left corner in physical coordinates
   * @param[in]  a_probHi Upper-right corner in physical coordinates
   * @param[out] a_s      Relative length along the path
   * @return Returns true if the particle crossed the domain boundary.
   */
  static inline bool
  domainIntersection(const RealVect& a_oldPos,
                     const RealVect& a_newPos,
                     const RealVect& a_probLo,
                     const RealVect& a_probHi,
                     Real&           a_s);

  /**
   * @brief Compute the intersection point between a particle path and an implicit function using a bisection algorithm.
   * @details This routine will bisect the particle path into intervals of length a_bisectStep. Each interval is
   * examined for a crossing with the implicit function and if the particle crossed the into the EB, the output argument
   * a_s determines the intersection point by x(s) = x0 + s*(x1-x0) where x0 is the starting position (a_oldPos), x1 is
   * the end position (a_newPos), and x(s) is the intersection point with the geometry.
   * @param[in]  a_impFunc    Implicit function.
   * @param[in]  a_oldPos     Particle starting position
   * @param[in]  a_newPos     Particle end position
   * @param[in]  a_bisectStep Bisection step length
   * @param[out] a_s          Relative length along the path
   * @return Returns true if the particle crossed into the EB.
   */
  static inline bool
  ebIntersectionBisect(const RefCountedPtr<BaseIF>& a_impFunc,
                       const RealVect&              a_oldPos,
                       const RealVect&              a_newPos,
                       const Real&                  a_bisectStep,
                       Real&                        a_s);

  /**
   * @brief Compute the intersection point between a particle path and an implicit function using a ray-casting
   * algorithm.
   * @details This routine will assume that a_impcFunc is an approximation to the signed distance function and compute
   * the intersection point using ray-marching. Starting on the starting position we compute the distance to the EB and
   * move the particle the compute distance along the particle trajectory. If the particle comes too close to the EB
   * (within a_tolerance) we consider it to be absorbed. In that case the output argument a_s determines the
   * intersection point by x(s) = x0 + s*(x1-x0) where x0 is the starting position (a_oldPos), x1 is the end position
   * (a_newPos), and x(s) is the intersection point with the geometry.
   * @param[in]  a_impFunc    Implicit function.
   * @param[in]  a_oldPos     Particle starting position
   * @param[in]  a_newPos     Particle end position
   * @param[out] a_s          Relative length along the path
   * @return Returns true if the particle crossed into the EB.
   * @param[in] a_tolerance Tolerance
   */
  static inline bool
  ebIntersectionRaycast(const RefCountedPtr<BaseIF>& a_impFunc,
                        const RealVect&              a_oldPos,
                        const RealVect&              a_newPos,
                        const Real&                  a_tolerance,
                        Real&                        a_s);

  /**
   * @brief Move all particles from a_src into a_dst (per leaf), emptying a_src. SoA overload.
   * @details Both containers must be defined over the same grids. Per patch, a_dst's leaf is replaced by
   * a_src's (via clear + catenate -- an O(1) arena swap when a_dst's leaf is empty), and a_src is emptied.
   * @param[in,out] a_dst Destination container (its leaves are overwritten).
   * @param[in,out] a_src Source container (emptied).
   * @tparam P      Payload type.
   * @tparam Traits Column descriptor for the payload.
   */
  template <typename P, typename Traits>
  static inline void
  copyDestructive(ParticleContainer<P, Traits>& a_dst, ParticleContainer<P, Traits>& a_src) noexcept;

  /**
   * @brief Global sum of the container-owned weight column (SoA overload).
   * @param[in] a_particles SoA particles.
   * @return Global (MPI-reduced) sum of all valid particle weights.
   * @tparam P      Payload type.
   * @tparam Traits Column descriptor for the payload.
   */
  template <typename P, typename Traits>
  static inline Real
  sum(const ParticleContainer<P, Traits>& a_particles) noexcept;

  /**
   * @brief Set value function for SoA containers. Lets the user set particle parameters via a (leaf, index) callback.
   * @param[in,out] a_particles Particles
   * @param[in]    a_functor   Callback (leaf, index) for setting particle values via payload columns
   * @tparam P      Payload type of the container.
   * @tparam Traits Column descriptor for the payload.
   */
  template <typename P, typename Traits>
  static inline void
  setData(ParticleContainer<P, Traits>&                                    a_particles,
          const std::function<void(ParticleSoA<P, Traits>&, std::size_t)>& a_functor) noexcept;
};

#include <CD_NamespaceFooter.H>

#include <CD_ParticleOpsImplem.H>

#endif
