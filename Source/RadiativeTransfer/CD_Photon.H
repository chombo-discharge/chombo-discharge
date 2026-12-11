/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Photon.H
 * @brief  SoA payload for Monte Carlo radiative-transfer photons
 * @author Robert Marskar
 */

#ifndef CD_PHOTON_H
#define CD_PHOTON_H

// Our includes
#include <CD_ParticleSoA.H>
#include <CD_Random.H>
#include <CD_Units.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief SoA payload for Monte Carlo radiative-transfer photons.
 * @details kappa is the mean absorption coefficient (inverse mean free path); velocity is the photon
 * propagation velocity (one member per spatial dimension; the z-component exists only when
 * CH_SPACEDIM == 3). Weight and position are container-owned columns, NOT payload members. All payload
 * columns (kappa and velocity) are checkpointed; position and weight are always checkpointed by the
 * container, so no h5Columns subset is declared.
 * @details In axisymmetric builds (DIM=RZ) a photon in (r, z) stands for a ring, but flies in a straight line in
 * three dimensions. It is kept at azimuth zero: v_x and v_y are the radial and axial components of its velocity, and
 * v_t is the azimuthal one, which is needed to continue the flight from one step to the next.
 */
struct Photon
{
  ParticleReal kappa = 0.0; ///< Mean absorption coefficient (inverse mean free path).

  ParticleReal v_x = 0.0; ///< Velocity, x-component.
  ParticleReal v_y = 0.0; ///< Velocity, y-component.
#if CH_SPACEDIM == 3
  ParticleReal v_z = 0.0; ///< Velocity, z-component.
#endif
#ifdef CD_RZ
  ParticleReal v_t = 0.0; ///< Velocity, azimuthal component.
#endif
};

/**
 * @brief ParticleTraits specialization listing the payload columns of Photon.
 */
template <>
struct ParticleTraits<Photon>
{
  /// @brief Payload column member-pointers: kappa followed by the per-component velocity.
#ifdef CD_RZ
  static constexpr auto columns = std::make_tuple(&Photon::kappa, &Photon::v_x, &Photon::v_y, &Photon::v_t);
#else
  static constexpr auto columns = std::make_tuple(&Photon::kappa, D_DECL(&Photon::v_x, &Photon::v_y, &Photon::v_z));
#endif

  /**
   * @brief Payload columns written to H5Part visualization files: the absorption coefficient and the
   *        velocity vector (id, position and weight are written automatically).
   */
#ifdef CD_RZ
  static constexpr auto h5PartColumns = std::make_tuple(H5Part::Scalar{"kappa", &Photon::kappa},
                                                        H5Part::Vector{"v", &Photon::v_x, &Photon::v_y},
                                                        H5Part::Scalar{"v_t", &Photon::v_t});
#else
  static constexpr auto h5PartColumns = std::make_tuple(
    H5Part::Scalar{"kappa", &Photon::kappa},
    H5Part::Vector{"v", D_DECL(&Photon::v_x, &Photon::v_y, &Photon::v_z)});
#endif
};

/**
 * @brief A photon that moves at the speed of light in a random direction.
 * @details The direction is drawn uniformly on the unit circle in 2D and on the unit sphere in 3D. In axisymmetric
 * builds it is drawn on the unit sphere in three dimensions, see Photon. The direction is drawn before a_kappa is
 * called, so an absorption coefficient that draws random numbers takes them after the direction.
 * @param[in] a_kappa Callable returning the mean absorption coefficient.
 * @return The photon.
 */
template <typename Kappa>
inline Photon
isotropicPhoton(const Kappa& a_kappa) noexcept
{
#ifdef CD_RZ
  const std::array<Real, 3> d = Random::getDirection3D();

  return Photon{static_cast<ParticleReal>(a_kappa()),
                static_cast<ParticleReal>(Units::c * d[0]),
                static_cast<ParticleReal>(Units::c * d[2]),
                static_cast<ParticleReal>(Units::c * d[1])};
#else
  const RealVect v = Units::c * Random::getDirection();

  return Photon{
    static_cast<ParticleReal>(a_kappa()),
    D_DECL(static_cast<ParticleReal>(v[0]), static_cast<ParticleReal>(v[1]), static_cast<ParticleReal>(v[2]))};
#endif
}

#include <CD_NamespaceFooter.H>

#endif
