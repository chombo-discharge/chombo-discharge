/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_EBParticleMesh.H
 * @brief  Single-patch ParticleSoA deposit/interpolate onto an embedded-boundary mesh.
 * @author Robert Marskar
 * @details
 * Deposits and interpolates ParticleSoA<P, Traits> leaves on a single grid patch. The
 * per-particle EB/cut-cell kernels (the depositParticleXXX / interpolateParticleXXX helpers)
 * are storage-agnostic (position + Real* field + numComp) and take a destination-component
 * offset. The public loops:
 *
 *   - select payload fields with a variadic pack of ParticleSoA payload data-member pointers
 *     (deposit<&Payload::vx, ...>), plus a dedicated depositWeight() for the container-owned
 *     weight column;
 *   - vector fields are per-component (non-contiguous) columns: the loop marshals each
 *     particle's components to/from a stack Real[] scratch the workers consume, promoting
 *     (deposit) / demoting (interpolate) between the column type and Real.
 *
 * <h3>Destination components</h3>
 * Every public deposit/interpolate comes in two forms: a CORE form taking an explicit starting
 * mesh component a_comp (the selected columns map to consecutive components
 * [a_comp, a_comp + nColumns)), and a CONVENIENCE overload that omits a_comp and uses the first
 * components (a_comp == 0).
 *
 * <h3>Why depositWeight is separate</h3>
 * weight is a container-OWNED mandatory column, not a payload member, so it cannot be named by
 * the deposit<&Payload::field> selector. depositWeight() is its entry point. Mechanically it is
 * the same as deposit() -- both are thin wrappers that hand depositCore a strength gatherer --
 * it just gathers from weightColumn() instead of payload columns.
 *
 * @note Per project rule, NO default arguments -- callers specify every argument (the "first
 *       components" behaviour is provided by an overload, not a default).
 * @note depositParticleTSC fixes a partition-of-unity bug present in the original AoS kernels
 *       (see the kernel).
 */

#ifndef CD_EBPARTICLEMESH_H
#define CD_EBPARTICLEMESH_H

// Std includes
#include <algorithm>
#include <vector>
#include <cstddef>
#include <type_traits>
#include <utility>

// Chombo includes
#include <CH_Timer.H>
#include <ProblemDomain.H>
#include <EBISBox.H>
#include <EBCellFAB.H>
#include <RealVect.H>
#include <Box.H>
#include <IntVect.H>

// Our includes
#include <CD_DepositionType.H>
#include <CD_ParticleOps.H>
#include <CD_BoxLoops.H>
#include <CD_ParticleSoA.H>
#include <CD_Measure.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief Deposits/interpolates ParticleSoA leaves on a single patch, with embedded-boundary
 *        (cut-cell) awareness.
 */
class EBParticleMesh
{
public:
  /**
   * @brief Default constructor. Must subsequently call define.
   */
  EBParticleMesh() : m_verbose(false)
  {}

  /**
   * @brief Full constructor; calls define.
   * @param[in] a_domain  Computational domain.
   * @param[in] a_region  Cell-centered valid box.
   * @param[in] a_ebisbox EBIS box.
   * @param[in] a_dx      Grid resolution.
   * @param[in] a_probLo  Lower-left corner of the computational domain.
   */
  EBParticleMesh(const ProblemDomain& a_domain,
                 const Box&           a_region,
                 const EBISBox&       a_ebisbox,
                 const RealVect&      a_dx,
                 const RealVect&      a_probLo)
  {
    this->define(a_domain, a_region, a_ebisbox, a_dx, a_probLo);
  }

  /**
   * @brief Define function.
   * @param[in] a_domain  Computational domain.
   * @param[in] a_region  Cell-centered valid box.
   * @param[in] a_ebisbox EBIS box.
   * @param[in] a_dx      Grid resolution.
   * @param[in] a_probLo  Lower-left corner of the computational domain.
   */
  void
  define(const ProblemDomain& a_domain,
         const Box&           a_region,
         const EBISBox&       a_ebisbox,
         const RealVect&      a_dx,
         const RealVect&      a_probLo)
  {
    CH_TIME("EBParticleMesh::define");

    m_verbose = false;
    m_domain  = a_domain;
    m_region  = a_region;
    m_ebisbox = &a_ebisbox; // alias, NOT a copy -- see m_ebisbox declaration
    m_probLo  = a_probLo;
    m_dx      = a_dx;
  }

  /**
   * @brief Deposit the container-owned weight column onto mesh component a_comp.
   * @details weight is a mandatory column, not a payload member, so it has its own entry point
   * (see the class documentation). Equivalent to deposit() but gathers from weightColumn().
   * @tparam P      Payload type of the ParticleSoA.
   * @tparam Traits Column descriptor of P.
   * @param[in,out] a_meshData       Mesh data (INCREMENTED). Must have at least a_comp+1 components.
   * @param[in]     a_comp           Destination mesh component.
   * @param[in]     a_particles      Particles to deposit.
   * @param[in]     a_depositionType Deposition kernel (NGP/CIC/TSC).
   * @param[in]     a_widthScale     Particle-width multiplier.
   * @param[in]     a_forceIrregNGP  Force NGP in cut cells.
   */
  template <typename P, typename Traits>
  void
  depositWeight(EBCellFAB&                    a_meshData,
                const int                     a_comp,
                const ParticleSoA<P, Traits>& a_particles,
                const DepositionType          a_depositionType,
                const Real                    a_widthScale,
                const bool                    a_forceIrregNGP) const
  {
    CH_TIME("EBParticleMesh::depositWeight");

    this->depositCore(a_meshData,
                      a_comp,
                      a_particles,
                      1,
                      a_depositionType,
                      a_widthScale,
                      a_forceIrregNGP,
                      false,
                      [&](const std::size_t a_i, Real* a_out) {
                        a_out[0] = a_particles.weight(a_i);
                      });
  }

  /**
   * @brief Deposit the weight column onto the first mesh component (a_comp == 0).
   * @tparam P      Payload type of the ParticleSoA.
   * @tparam Traits Column descriptor of P.
   * @param[in,out] a_meshData       Mesh data (INCREMENTED).
   * @param[in]     a_particles      Particles to deposit.
   * @param[in]     a_depositionType Deposition kernel (NGP/CIC/TSC).
   * @param[in]     a_widthScale     Particle-width multiplier.
   * @param[in]     a_forceIrregNGP  Force NGP in cut cells.
   */
  template <typename P, typename Traits>
  void
  depositWeight(EBCellFAB&                    a_meshData,
                const ParticleSoA<P, Traits>& a_particles,
                const DepositionType          a_depositionType,
                const Real                    a_widthScale,
                const bool                    a_forceIrregNGP) const
  {
    CH_TIME("EBParticleMesh::depositWeight");

    this->depositWeight(a_meshData, 0, a_particles, a_depositionType, a_widthScale, a_forceIrregNGP);
  }

  /**
   * @brief Deposit one or more payload columns onto mesh components [a_comp, a_comp + nColumns).
   * @details nColumns = sizeof...(Members) (1 = scalar, SpaceDim = vector). The selected columns
   * map to consecutive mesh components starting at a_comp.
   * @tparam Members Pack of payload data-member pointers selecting the column(s) to deposit.
   * @tparam P       Payload type (deduced).
   * @tparam Traits  Column descriptor (deduced).
   * @param[in,out] a_meshData       Mesh data (INCREMENTED). Needs at least a_comp+sizeof...(Members) components.
   * @param[in]     a_comp           First destination mesh component.
   * @param[in]     a_particles      Particles to deposit.
   * @param[in]     a_depositionType Deposition kernel (NGP/CIC/TSC).
   * @param[in]     a_widthScale     Particle-width multiplier.
   * @param[in]     a_forceIrregNGP  Force NGP in cut cells.
   */
  template <auto... Members, typename P, typename Traits>
  void
  deposit(EBCellFAB&                    a_meshData,
          const int                     a_comp,
          const ParticleSoA<P, Traits>& a_particles,
          const DepositionType          a_depositionType,
          const Real                    a_widthScale,
          const bool                    a_forceIrregNGP) const
  {
    CH_TIME("EBParticleMesh::deposit");

    static_assert(sizeof...(Members) == 1 || sizeof...(Members) == SpaceDim,
                  "deposit selects either one scalar column or SpaceDim vector-component columns");

    this->depositCore(a_meshData,
                      a_comp,
                      a_particles,
                      static_cast<int>(sizeof...(Members)),
                      a_depositionType,
                      a_widthScale,
                      a_forceIrregNGP,
                      false,
                      [&](const std::size_t a_i, Real* a_out) {
                        std::size_t k = 0;
                        ((a_out[k++] = static_cast<Real>(a_particles.template get<Members>(a_i))), ...);
                      });
  }

  /**
   * @brief Deposit payload columns onto the first mesh components (a_comp == 0).
   * @tparam Members Pack of payload data-member pointers selecting the column(s) to deposit.
   * @tparam P       Payload type (deduced).
   * @tparam Traits  Column descriptor (deduced).
   * @param[in,out] a_meshData       Mesh data (INCREMENTED).
   * @param[in]     a_particles      Particles to deposit.
   * @param[in]     a_depositionType Deposition kernel (NGP/CIC/TSC).
   * @param[in]     a_widthScale     Particle-width multiplier.
   * @param[in]     a_forceIrregNGP  Force NGP in cut cells.
   */
  template <auto... Members, typename P, typename Traits>
  void
  deposit(EBCellFAB&                    a_meshData,
          const ParticleSoA<P, Traits>& a_particles,
          const DepositionType          a_depositionType,
          const Real                    a_widthScale,
          const bool                    a_forceIrregNGP) const
  {
    CH_TIME("EBParticleMesh::deposit");

    this->deposit<Members...>(a_meshData, 0, a_particles, a_depositionType, a_widthScale, a_forceIrregNGP);
  }

  /**
   * @brief Deposit a custom per-particle scalar (computed by a_gather) onto mesh component a_comp.
   * @details Generalizes depositWeight() to an arbitrary per-particle value -- e.g. a product of columns
   * such as weight*mobility (conductivity), which is not a single payload column. a_gather is the same
   * (index, out) functor depositCore() uses internally; exactly one component is deposited.
   * @tparam P          Payload type of the ParticleSoA.
   * @tparam Traits     Column descriptor of P.
   * @tparam GatherFunc Callable (std::size_t a_i, Real* a_out) writing the particle's deposited value.
   * @param[in,out] a_meshData       Mesh data (INCREMENTED). Must have at least a_comp+1 components.
   * @param[in]     a_comp           Destination mesh component.
   * @param[in]     a_particles      Particles to deposit.
   * @param[in]     a_depositionType Deposition kernel (NGP/CIC/TSC).
   * @param[in]     a_widthScale     Particle-width multiplier.
   * @param[in]     a_forceIrregNGP  Force NGP in cut cells.
   * @param[in]     a_gather         Per-particle value gatherer.
   */
  template <typename P, typename Traits, typename GatherFunc>
  void
  depositGathered(EBCellFAB&                    a_meshData,
                  const int                     a_comp,
                  const ParticleSoA<P, Traits>& a_particles,
                  const DepositionType          a_depositionType,
                  const Real                    a_widthScale,
                  const bool                    a_forceIrregNGP,
                  GatherFunc&&                  a_gather) const
  {
    CH_TIME("EBParticleMesh::depositGathered");

    this->depositCore(a_meshData,
                      a_comp,
                      a_particles,
                      1,
                      a_depositionType,
                      a_widthScale,
                      a_forceIrregNGP,
                      false,
                      std::forward<GatherFunc>(a_gather));
  }

  /**
   * @brief Deposit the weight column of the GhostType::Coarse particles onto mesh component a_comp, in the valid box.
   * @details The coarse ghosts are copies of coarser-level particles near this patch (see
   * ParticleContainer::fillCoarseGhostParticlesFromMask). Their clouds are clipped to the valid box, and they never
   * deposit by NGP: an NGP cloud of a particle outside the valid box has no part in it, and copies are only made of
   * particles whose coarser cell is not cut when NGP is forced in cut cells.
   * @tparam P      Payload type of the ParticleSoA.
   * @tparam Traits Column descriptor of P.
   * @param[in,out] a_meshData       Mesh data (INCREMENTED). Must have at least a_comp+1 components.
   * @param[in]     a_comp           Destination mesh component.
   * @param[in]     a_particles      Particles; only the GhostType::Coarse ones deposit.
   * @param[in]     a_depositionType Deposition kernel (NGP/CIC/TSC).
   * @param[in]     a_widthScale     Particle-width multiplier.
   */
  template <typename P, typename Traits>
  void
  depositCoarseGhostsWeight(EBCellFAB&                    a_meshData,
                            const int                     a_comp,
                            const ParticleSoA<P, Traits>& a_particles,
                            const DepositionType          a_depositionType,
                            const Real                    a_widthScale) const
  {
    CH_TIME("EBParticleMesh::depositCoarseGhostsWeight");

    this->depositCore(a_meshData,
                      a_comp,
                      a_particles,
                      1,
                      a_depositionType,
                      a_widthScale,
                      false,
                      true,
                      [&](const std::size_t a_i, Real* a_out) {
                        a_out[0] = a_particles.weight(a_i);
                      });
  }

  /**
   * @brief Deposit payload columns of the GhostType::Coarse particles onto mesh components [a_comp, a_comp +
   * nColumns), in the valid box.
   * @details As depositCoarseGhostsWeight, for the columns selected by Members.
   * @tparam Members Pack of payload data-member pointers selecting the column(s) to deposit.
   * @tparam P       Payload type (deduced).
   * @tparam Traits  Column descriptor (deduced).
   * @param[in,out] a_meshData       Mesh data (INCREMENTED). Needs at least a_comp+sizeof...(Members) components.
   * @param[in]     a_comp           First destination mesh component.
   * @param[in]     a_particles      Particles; only the GhostType::Coarse ones deposit.
   * @param[in]     a_depositionType Deposition kernel (NGP/CIC/TSC).
   * @param[in]     a_widthScale     Particle-width multiplier.
   */
  template <auto... Members, typename P, typename Traits>
  void
  depositCoarseGhosts(EBCellFAB&                    a_meshData,
                      const int                     a_comp,
                      const ParticleSoA<P, Traits>& a_particles,
                      const DepositionType          a_depositionType,
                      const Real                    a_widthScale) const
  {
    CH_TIME("EBParticleMesh::depositCoarseGhosts");

    static_assert(sizeof...(Members) == 1 || sizeof...(Members) == SpaceDim,
                  "deposit selects either one scalar column or SpaceDim vector-component columns");

    this->depositCore(a_meshData,
                      a_comp,
                      a_particles,
                      static_cast<int>(sizeof...(Members)),
                      a_depositionType,
                      a_widthScale,
                      false,
                      true,
                      [&](const std::size_t a_i, Real* a_out) {
                        std::size_t k = 0;
                        ((a_out[k++] = static_cast<Real>(a_particles.template get<Members>(a_i))), ...);
                      });
  }

  /**
   * @brief Deposit a custom per-particle scalar of the GhostType::Coarse particles onto mesh component a_comp, in the
   * valid box.
   * @details As depositCoarseGhostsWeight, with the value computed by a_gather.
   * @tparam P          Payload type of the ParticleSoA.
   * @tparam Traits     Column descriptor of P.
   * @tparam GatherFunc Callable (std::size_t a_i, Real* a_out) writing the particle's deposited value.
   * @param[in,out] a_meshData       Mesh data (INCREMENTED). Must have at least a_comp+1 components.
   * @param[in]     a_comp           Destination mesh component.
   * @param[in]     a_particles      Particles; only the GhostType::Coarse ones deposit.
   * @param[in]     a_depositionType Deposition kernel (NGP/CIC/TSC).
   * @param[in]     a_widthScale     Particle-width multiplier.
   * @param[in]     a_gather         Per-particle value gatherer.
   */
  template <typename P, typename Traits, typename GatherFunc>
  void
  depositCoarseGhostsGathered(EBCellFAB&                    a_meshData,
                              const int                     a_comp,
                              const ParticleSoA<P, Traits>& a_particles,
                              const DepositionType          a_depositionType,
                              const Real                    a_widthScale,
                              GatherFunc&&                  a_gather) const
  {
    CH_TIME("EBParticleMesh::depositCoarseGhostsGathered");

    this->depositCore(a_meshData,
                      a_comp,
                      a_particles,
                      1,
                      a_depositionType,
                      a_widthScale,
                      false,
                      true,
                      std::forward<GatherFunc>(a_gather));
  }

  /**
   * @brief Interpolate mesh components [a_comp, a_comp + nColumns) onto one or more payload columns.
   * @details nColumns = sizeof...(Members) (1 = scalar, SpaceDim = vector). Consecutive mesh
   * components starting at a_comp are read into the selected columns.
   * @tparam Members Pack of payload data-member pointers selecting the target column(s).
   * @tparam P       Payload type (deduced).
   * @tparam Traits  Column descriptor (deduced).
   * @param[in,out] a_particles     Particles whose target columns are overwritten.
   * @param[in]     a_meshData      Mesh data. Needs at least a_comp+sizeof...(Members) components.
   * @param[in]     a_comp          First source mesh component.
   * @param[in]     a_interpType    Interpolation kernel (NGP/CIC/TSC).
   * @param[in]     a_forceIrregNGP Force NGP in cut cells.
   */
  template <auto... Members, typename P, typename Traits>
  void
  interpolate(ParticleSoA<P, Traits>& a_particles,
              const EBCellFAB&        a_meshData,
              const int               a_comp,
              const DepositionType    a_interpType,
              const bool              a_forceIrregNGP) const
  {
    CH_TIME("EBParticleMesh::interpolate");

    static_assert(sizeof...(Members) == 1 || sizeof...(Members) == SpaceDim,
                  "interpolate targets either one scalar column or SpaceDim vector-component columns");

    this->interpolateCore(
      a_particles,
      a_meshData,
      a_comp,
      static_cast<int>(sizeof...(Members)),
      a_interpType,
      a_forceIrregNGP,
      [&](const std::size_t a_i, const Real* a_in) {
        std::size_t k = 0;
        ((a_particles.template get<Members>(
            a_i) = static_cast<std::decay_t<decltype(a_particles.template get<Members>(a_i))>>(a_in[k++])),
         ...);
      });
  }

  /**
   * @brief Interpolate the first mesh components (a_comp == 0) onto payload columns.
   * @tparam Members Pack of payload data-member pointers selecting the target column(s).
   * @tparam P       Payload type (deduced).
   * @tparam Traits  Column descriptor (deduced).
   * @param[in,out] a_particles     Particles whose target columns are overwritten.
   * @param[in]     a_meshData      Mesh data.
   * @param[in]     a_interpType    Interpolation kernel (NGP/CIC/TSC).
   * @param[in]     a_forceIrregNGP Force NGP in cut cells.
   */
  template <auto... Members, typename P, typename Traits>
  void
  interpolate(ParticleSoA<P, Traits>& a_particles,
              const EBCellFAB&        a_meshData,
              const DepositionType    a_interpType,
              const bool              a_forceIrregNGP) const
  {
    CH_TIME("EBParticleMesh::interpolate");

    this->interpolate<Members...>(a_particles, a_meshData, 0, a_interpType, a_forceIrregNGP);
  }

  /**
   * @brief Interpolate mesh component a_comp onto the container-owned weight column.
   * @details weight is a mandatory column, not a payload member, so it has its own entry point (the
   * interpolation mirror of depositWeight). Equivalent to interpolate() but scatters into weight().
   * @tparam P      Payload type of the ParticleSoA.
   * @tparam Traits Column descriptor of P.
   * @param[in,out] a_particles     Particles whose weight column is overwritten.
   * @param[in]     a_meshData      Mesh data. Must have at least a_comp+1 components.
   * @param[in]     a_comp          Source mesh component.
   * @param[in]     a_interpType    Interpolation kernel (NGP/CIC/TSC).
   * @param[in]     a_forceIrregNGP Force NGP in cut cells.
   */
  template <typename P, typename Traits>
  void
  interpolateWeight(ParticleSoA<P, Traits>& a_particles,
                    const EBCellFAB&        a_meshData,
                    const int               a_comp,
                    const DepositionType    a_interpType,
                    const bool              a_forceIrregNGP) const
  {
    CH_TIME("EBParticleMesh::interpolateWeight");

    this->interpolateCore(a_particles,
                          a_meshData,
                          a_comp,
                          1,
                          a_interpType,
                          a_forceIrregNGP,
                          [&](const std::size_t a_i, const Real* a_in) {
                            a_particles.weight(a_i) = a_in[0];
                          });
  }

  /**
   * @brief Interpolate the first mesh component (a_comp == 0) onto the weight column.
   * @tparam P      Payload type of the ParticleSoA.
   * @tparam Traits Column descriptor of P.
   * @param[in,out] a_particles     Particles whose weight column is overwritten.
   * @param[in]     a_meshData      Mesh data.
   * @param[in]     a_interpType    Interpolation kernel (NGP/CIC/TSC).
   * @param[in]     a_forceIrregNGP Force NGP in cut cells.
   */
  template <typename P, typename Traits>
  void
  interpolateWeight(ParticleSoA<P, Traits>& a_particles,
                    const EBCellFAB&        a_meshData,
                    const DepositionType    a_interpType,
                    const bool              a_forceIrregNGP) const
  {
    CH_TIME("EBParticleMesh::interpolateWeight");

    this->interpolateWeight(a_particles, a_meshData, 0, a_interpType, a_forceIrregNGP);
  }

protected:
  /**
   * @brief Computational domain.
   */
  ProblemDomain m_domain;

  /**
   * @brief Verbose flag.
   */
  bool m_verbose;

  /**
   * @brief Cell-centered valid box.
   */
  Box m_region;

  /**
   * @brief Non-owning alias to the caller's EBIS box.
   * @details Deliberately a pointer, not a value. EBParticleMesh is constructed per grid patch in the
   * deposition/interpolation hot loops, so storing the EBISBox by value would copy-assign its
   * EBGraph/EBData PIMPL handles on every construction. EBISBox is PIMPL (EBGraph/EBData each hold a
   * RefCountedPtr to their *Implem), so that copy is shallow -- but RefCountedPtr::operator= is guarded
   * by a single global OpenMP critical section (RCPAssign) (plus atomic refcount traffic on the shared,
   * e.g. all-regular, *Implem). In OpenMP builds that serialises the per-patch loop on that global lock;
   * aliasing the EBISBox (which is owned by the EBISLayout and outlives this transient helper) avoids
   * the copy entirely. In pure-MPI builds the difference is negligible, but the alias is strictly cheaper.
   */
  const EBISBox* m_ebisbox = nullptr;

  /**
   * @brief Grid resolution.
   */
  RealVect m_dx;

  /**
   * @brief Lower-left corner of the computational domain.
   */
  RealVect m_probLo;

  /**
   * @brief The largest number of radial cells a cloud may cover in an axisymmetric domain with the axis.
   */
  static constexpr int s_maxRadialCells = 64;

  /**
   * @brief Shared deposition loop: gathers each particle's strength via a_gather, then calls the
   *        storage-agnostic per-particle kernel for the selected deposition type.
   * @tparam P          Payload type.
   * @tparam Traits     Column descriptor.
   * @tparam StrengthFn Callable (std::size_t i, Real* out) filling out[0..numComp).
   * @param[in,out] a_meshData       Mesh data (INCREMENTED).
   * @param[in]     a_comp           First destination mesh component.
   * @param[in]     a_particles      Particles to deposit.
   * @param[in]     a_numComp        Number of components to deposit (1 or SpaceDim).
   * @param[in]     a_depositionType Deposition kernel.
   * @param[in]     a_widthScale     Particle-width multiplier.
   * @param[in]     a_forceIrregNGP  Force NGP in cut cells.
   * @param[in]     a_coarseGhosts   If false, deposit the owned particles into the whole data holder; if true, deposit
   * only the GhostType::Coarse particles, clipped to the valid box (NGP deposits nothing).
   * @param[in]     a_gather         Strength gatherer (promotes column values to Real).
   */
  template <typename P, typename Traits, typename StrengthFn>
  void
  depositCore(EBCellFAB&                    a_meshData,
              const int                     a_comp,
              const ParticleSoA<P, Traits>& a_particles,
              const int                     a_numComp,
              const DepositionType          a_depositionType,
              const Real                    a_widthScale,
              const bool                    a_forceIrregNGP,
              const bool                    a_coarseGhosts,
              StrengthFn                    a_gather) const
  {
    CH_TIME("EBParticleMesh::depositCore");

    CH_assert(a_meshData.nComp() >= a_comp + a_numComp);

    // A coarse ghost's cell lies outside the valid box, so its NGP cloud has no part there.
    if (a_coarseGhosts && a_depositionType == DepositionType::NGP) {
      return;
    }

    const Box clipBox = a_coarseGhosts ? m_region : a_meshData.getFArrayBox().box();

    const std::size_t numParticles = a_particles.size();

    // The coarse ghosts arrive in an order that depends on threads and messages, so they deposit sorted by position
    // and weight. The result then depends only on the set of ghosts, except for the order among ghosts with the same
    // position and weight.
    std::vector<std::size_t> ghostOrder;

    if (a_coarseGhosts) {
      for (std::size_t i = 0; i < numParticles; i++) {
        if (a_particles.ghost(i) == GhostType::Coarse) {
          ghostOrder.push_back(i);
        }
      }

      std::sort(ghostOrder.begin(), ghostOrder.end(), [&](const std::size_t a_left, const std::size_t a_right) -> bool {
        const RealVect& left  = a_particles.position(a_left);
        const RealVect& right = a_particles.position(a_right);

        for (int dir = 0; dir < SpaceDim; dir++) {
          if (left[dir] != right[dir]) {
            return left[dir] < right[dir];
          }
        }

        return a_particles.weight(a_left) < a_particles.weight(a_right);
      });
    }

    const std::size_t numDeposits = a_coarseGhosts ? ghostOrder.size() : numParticles;

    Real invVol = 1.0;
    for (int dir = 0; dir < SpaceDim; dir++) {
      invVol /= m_dx[dir];
    }

    const RealVect cicWidth = 1 * a_widthScale * RealVect::Unit;
    const RealVect tscWidth = 2 * a_widthScale * RealVect::Unit;

    Real ngpFactor = invVol;
    Real cicFactor = invVol;
    Real tscFactor = invVol;
    for (int dir = 0; dir < SpaceDim; dir++) {
      cicFactor *= 1.0 / cicWidth[dir];
      tscFactor *= 2.0 / tscWidth[dir];
    }

    const std::vector<Real> axisTransfer = (a_depositionType == DepositionType::TSC)
                                             ? this->axisTransfer(DepositionType::TSC, tscWidth[0])
                                             : this->axisTransfer(a_depositionType, cicWidth[0]);

    Real strength[SpaceDim];

    switch (a_depositionType) {
    case DepositionType::NGP: {
      for (std::size_t k = 0; k < numDeposits; k++) {
        const std::size_t i = a_coarseGhosts ? ghostOrder[k] : k;

        if (!a_coarseGhosts && a_particles.isGhost(i)) {
          continue;
        }

        a_gather(i, strength);
        this->depositParticleNGP(a_meshData, a_comp, a_particles.position(i), ngpFactor, strength, a_numComp);
      }
      break;
    }
    case DepositionType::CIC: {
      for (std::size_t k = 0; k < numDeposits; k++) {
        const std::size_t i = a_coarseGhosts ? ghostOrder[k] : k;

        if (!a_coarseGhosts && a_particles.isGhost(i)) {
          continue;
        }

        CH_assert(a_coarseGhosts ||
                  m_region.contains(ParticleOps::getParticleCellIndex(a_particles.position(i), m_probLo, m_dx)));

        a_gather(i, strength);
        this->depositParticleCIC(a_meshData,
                                 a_comp,
                                 a_particles.position(i),
                                 cicWidth,
                                 cicFactor,
                                 strength,
                                 a_numComp,
                                 a_forceIrregNGP && !a_coarseGhosts,
                                 clipBox,
                                 axisTransfer);
      }
      break;
    }
    case DepositionType::TSC: {
      for (std::size_t k = 0; k < numDeposits; k++) {
        const std::size_t i = a_coarseGhosts ? ghostOrder[k] : k;

        if (!a_coarseGhosts && a_particles.isGhost(i)) {
          continue;
        }

        CH_assert(a_coarseGhosts ||
                  m_region.contains(ParticleOps::getParticleCellIndex(a_particles.position(i), m_probLo, m_dx)));

        a_gather(i, strength);
        this->depositParticleTSC(a_meshData,
                                 a_comp,
                                 a_particles.position(i),
                                 tscWidth,
                                 tscFactor,
                                 strength,
                                 a_numComp,
                                 a_forceIrregNGP && !a_coarseGhosts,
                                 clipBox,
                                 axisTransfer);
      }
      break;
    }
    default: {
      MayDay::Abort("EBParticleMesh::depositCore -- logic bust");
      break;
    }
    }
  }

  /**
   * @brief Shared interpolation loop: calls the storage-agnostic per-particle kernel into a stack
   *        scratch, then scatters the result into the selected column(s) via a_scatter.
   * @tparam P         Payload type.
   * @tparam Traits    Column descriptor.
   * @tparam ScatterFn Callable (std::size_t i, const Real* in) writing in[0..numComp) to columns.
   * @param[in,out] a_particles     Particles whose target columns are overwritten.
   * @param[in]     a_meshData      Mesh data.
   * @param[in]     a_comp          First source mesh component.
   * @param[in]     a_numComp       Number of components (1 or SpaceDim).
   * @param[in]     a_interpType    Interpolation kernel.
   * @param[in]     a_forceIrregNGP Force NGP in cut cells.
   * @param[in]     a_scatter       Result scatterer (demotes Real to the column type).
   */
  template <typename P, typename Traits, typename ScatterFn>
  void
  interpolateCore(ParticleSoA<P, Traits>& a_particles,
                  const EBCellFAB&        a_meshData,
                  const int               a_comp,
                  const int               a_numComp,
                  const DepositionType    a_interpType,
                  const bool              a_forceIrregNGP,
                  ScatterFn               a_scatter) const
  {
    CH_TIME("EBParticleMesh::interpolateCore");

    CH_assert(a_meshData.nComp() >= a_comp + a_numComp);

    // validBox is where the chosen scheme has enough cells; gatherBox is the read stencil.
    Box validBox;
    Box gatherBox;
    switch (a_interpType) {
    case DepositionType::NGP: {
      validBox  = m_domain.domainBox();
      gatherBox = Box(IntVect::Zero, IntVect::Zero);
      break;
    }
    case DepositionType::CIC: {
      validBox  = grow(m_domain.domainBox(), -1);
      gatherBox = Box(IntVect::Zero, IntVect::Unit);
      break;
    }
    case DepositionType::TSC: {
      validBox  = grow(m_domain.domainBox(), -2);
      gatherBox = Box(IntVect::Zero, 2 * IntVect::Unit);
      break;
    }
    default: {
      MayDay::Error("EBParticleMesh::interpolateCore - logic bust");
    }
    }

    // With the axis, the stencil reaches across it into the mirrored cells, so the axis side needs no fallback.
    if (this->hasAxis()) {
      validBox.setSmall(0, m_domain.domainBox().smallEnd(0));
    }

    const std::size_t numParticles = a_particles.size();

    Real field[SpaceDim];

    switch (a_interpType) {
    case DepositionType::NGP: {
      for (std::size_t i = 0; i < numParticles; i++) {
        this->interpolateParticleNGP(field, a_meshData, a_comp, a_particles.position(i), a_numComp);
        a_scatter(i, field);
      }
      break;
    }
    case DepositionType::CIC: {
      for (std::size_t i = 0; i < numParticles; i++) {
        this->interpolateParticleCIC(field,
                                     a_meshData,
                                     a_comp,
                                     validBox,
                                     gatherBox,
                                     a_particles.position(i),
                                     a_numComp,
                                     a_forceIrregNGP);
        a_scatter(i, field);
      }
      break;
    }
    case DepositionType::TSC: {
      for (std::size_t i = 0; i < numParticles; i++) {
        this->interpolateParticleTSC(field,
                                     a_meshData,
                                     a_comp,
                                     validBox,
                                     gatherBox,
                                     a_particles.position(i),
                                     a_numComp,
                                     a_forceIrregNGP);
        a_scatter(i, field);
      }
      break;
    }
    default: {
      MayDay::Abort("EBParticleMesh::interpolateCore -- logic bust");
      break;
    }
    }
  }

  // ===========================================================================
  // The per-particle EB/cut-cell kernels below are adapted from
  // Source/Particle/CD_EBParticleMeshImplem.H -- storage-agnostic, with an added
  // destination-component offset (a_comp) and the TSC partition-of-unity fix.
  // ===========================================================================

  /**
   * @brief NGP deposition of one particle.
   * @param[in,out] a_rho          Mesh data.
   * @param[in]     a_comp         First destination mesh component.
   * @param[in]     a_position     Particle position.
   * @param[in]     a_volumeFactor Volume factor.
   * @param[in]     a_strength     Per-component strength to deposit.
   * @param[in]     a_numComp      Number of components.
   */
  inline void
  depositParticleNGP(EBCellFAB&      a_rho,
                     const int       a_comp,
                     const RealVect& a_position,
                     const Real&     a_volumeFactor,
                     const Real*     a_strength,
                     const int&      a_numComp) const noexcept
  {
    const IntVect particleIV = ParticleOps::getParticleCellIndex(a_position, m_probLo, m_dx);

    CH_assert(m_region.contains(particleIV));

    FArrayBox& rho = a_rho.getFArrayBox();

    const Real radialFactor = this->radialFactor(particleIV);

    for (int comp = 0; comp < a_numComp; comp++) {
      rho(particleIV, a_comp + comp) += a_strength[comp] * a_volumeFactor * radialFactor;
    }
  }

  /**
   * @brief Cell box that exactly covers the support of a cloud of the given per-direction width.
   * @details Anchored at the cloud's lower/upper edge cells, so the iterated box contains ONLY the
   * cells the cloud can overlap (cells outside it have zero weight and would be wasted scatter
   * updates). For the standard widths this is 2 cells/dir (CIC) or 3 (TSC), versus the
   * over-provisioned centered 3^D/5^D box; the weight clamp still zeroes any boundary cell, so the
   * deposited field is bit-identical.
   * @param[in] a_position      Particle position.
   * @param[in] a_particleWidth Cloud width per direction (in cells).
   * @return Cell box covering the cloud support.
   */
  inline Box
  cloudBox(const RealVect& a_position, const RealVect& a_particleWidth) const noexcept
  {
    RealVect lo;
    RealVect hi;
    for (int dir = 0; dir < SpaceDim; dir++) {
      const Real halfWidth = 0.5 * a_particleWidth[dir] * m_dx[dir];
      lo[dir]              = a_position[dir] - halfWidth;
      hi[dir]              = a_position[dir] + halfWidth;
    }
    return Box(ParticleOps::getParticleCellIndex(lo, m_probLo, m_dx),
               ParticleOps::getParticleCellIndex(hi, m_probLo, m_dx));
  }

  /**
   * @brief The factor that turns a deposit per dx^SpaceDim into one per physical cell volume.
   * @details One in Cartesian coordinates. In an axisymmetric build a cell's volume is 2 pi r_c dr dz, so the deposit
   * is divided by 2 pi r_c: the cloud's weights still sum to one, and the deposited amount times the cell volumes sums
   * to the particle's strength.
   * @param[in] a_cell The cell deposited into.
   * @return dx.product() / Measure::cellVolume.
   */
  inline Real
  radialFactor(const IntVect& a_cell) const noexcept
  {
    return Measure::axisymmetric ? m_dx.product() / Measure::cellVolume(a_cell, m_dx, m_probLo) : 1.0;
  }

  /**
   * @brief The cell a cloud's share for a cell deposits into, which is the cell itself except outside the domain.
   * @details The part of a cloud that lies beyond a non-periodic domain face is mirrored about that face, into the
   * cell reflected across it. This keeps the deposit inside the domain and its total equal to the particle's strength.
   * In an axisymmetric build with the axis on the low r side of the domain, the face at r = 0 is the axis, and the
   * mirrored cell is where that part of the cloud lies on the other side of it.
   * @param[in] a_cell The cell the cloud covers.
   * @return The cell to deposit into.
   */
  inline IntVect
  foldDomain(const IntVect& a_cell) const noexcept
  {
    IntVect cell = a_cell;

    const Box& domainBox = m_domain.domainBox();

    for (int dir = 0; dir < SpaceDim; dir++) {
      if (!m_domain.isPeriodic(dir)) {
        const int lo = domainBox.smallEnd(dir);
        const int hi = domainBox.bigEnd(dir);

        if (cell[dir] < lo) {
          cell[dir] = 2 * lo - 1 - cell[dir];
        }
        else if (cell[dir] > hi) {
          cell[dir] = 2 * hi + 1 - cell[dir];
        }
      }
    }

    return cell;
  }

  /**
   * @brief Whether the clouds are corrected for the axis.
   * @details True in an axisymmetric build whose domain has the axis on its low r side.
   * @return Measure::axisymmetric && m_probLo[0] == 0.
   */
  inline bool
  hasAxis() const noexcept
  {
    return Measure::axisymmetric && m_probLo[0] == 0.0;
  }

  /**
   * @brief The sign of a component read from or deposited into the cell mirrored across the axis.
   * @details The radial component of a vector changes sign across the axis; scalars and the other vector components do
   * not.
   * @param[in] a_cell    The cell the cloud covers, before folding.
   * @param[in] a_comp    The component, counted from the first component of the quantity.
   * @param[in] a_numComp The number of components of the quantity (1 or SpaceDim).
   * @return -1 for the radial component of a vector in a mirrored cell, and +1 otherwise.
   */
  inline Real
  axisParity(const IntVect& a_cell, const int a_comp, const int a_numComp) const noexcept
  {
    const bool mirrored = this->hasAxis() && a_cell[0] < m_domain.domainBox().smallEnd(0);

    return (mirrored && a_comp == 0 && a_numComp == SpaceDim) ? -1.0 : 1.0;
  }

  /**
   * @brief The part of a CIC cloud that overlaps a cell, along one direction.
   * @param[in] a_lo    The cell's lower edge minus the particle position, in cells.
   * @param[in] a_width The cloud width, in cells.
   * @return The overlap length, in cells. Divide by a_width for the share of the cloud.
   */
  static inline Real
  cicOverlap(const Real a_lo, const Real a_width) noexcept
  {
    const Real L = 0.5 * a_width;

    return std::max(0.0, std::min(a_lo + 1.0, L) - std::max(a_lo, -L));
  }

  /**
   * @brief The part of a TSC cloud that overlaps a cell, along one direction.
   * @details The cloud is a hat with half-width a_width/2 and unit peak.
   * @param[in] a_lo    The cell's lower edge minus the particle position, in cells.
   * @param[in] a_width The cloud width, in cells.
   * @return The integral of the hat over the cell. Multiply by 2/a_width for the share of the cloud.
   */
  static inline Real
  tscOverlap(const Real a_lo, const Real a_width) noexcept
  {
    const Real alpha = std::max(a_lo, -0.5 * a_width);
    const Real beta  = std::min(a_lo + 1.0, +0.5 * a_width);

    return (alpha < beta) ? (beta - alpha) - (beta * std::abs(beta) - alpha * std::abs(alpha)) / a_width : 0.0;
  }

  /**
   * @brief The coefficients of the transfer across the radial faces that makes a cloud deposit a uniform density
   * exactly in an axisymmetric domain.
   * @details A cloud with planar radial weights W_j deposits the right amount into every cell away from the axis, but
   * the part folded across the axis adds E_j = 2 int_{rho < 0} W_j(rho) |rho| drho to cell j near it, with rho the
   * particle radius in cells. Moving T_f = K_f W_{f-1} W_f from cell f-1 to cell f, for every face f >= 1, removes
   * that excess when C_f = sum_{j < f} E_j and K_f = C_f / M_f with M_f = int_{rho >= 0} W_{f-1} W_f rho drho. The
   * transfer leaves the cloud total at one. Beyond the reach of the folded part C_f and M_f / f are constant, so
   * K_f = K_F F / f for the faces f past the returned ones. The integrands are piecewise polynomials of degree at
   * most five, so four-point Gauss-Legendre between their breakpoints is exact.
   * @param[in] a_type  CIC or TSC.
   * @param[in] a_width The cloud width, in cells.
   * @return K_1, ..., K_F. Empty for NGP and when there is no axis.
   */
  std::vector<Real>
  axisTransfer(const DepositionType a_type, const Real a_width) const
  {
    std::vector<Real> transfer;

    if (!(this->hasAxis()) || a_type == DepositionType::NGP) {
      return transfer;
    }

    const bool isCIC     = a_type == DepositionType::CIC;
    const Real halfWidth = 0.5 * a_width;
    const Real share     = isCIC ? 1.0 / a_width : 2.0 / a_width;
    const int  numFaces  = static_cast<int>(std::ceil(halfWidth)) + 1;

    // Share of the cloud of a particle at rho that falls in the cell [j, j+1].
    auto weight = [&](const int j, const Real rho) -> Real {
      return share * (isCIC ? cicOverlap(j - rho, a_width) : tscOverlap(j - rho, a_width));
    };

    std::vector<Real> breaks;

    for (int j = -1; j <= numFaces + 1; j++) {
      breaks.push_back(j - halfWidth);
      breaks.push_back(j);
      breaks.push_back(j + halfWidth);
    }

    std::sort(breaks.begin(), breaks.end());

    const Real nodes[4]   = {-0.8611363115775880, -0.3399810435848563, 0.3399810435848563, 0.8611363115775880};
    const Real weights[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538};

    auto integrate = [&](const Real a_lo, const Real a_hi, const auto& a_f) -> Real {
      Real sum  = 0.0;
      Real left = a_lo;

      for (std::size_t k = 0; k <= breaks.size(); k++) {
        const Real right = (k < breaks.size()) ? std::min(std::max(breaks[k], a_lo), a_hi) : a_hi;

        if (right > left) {
          const Real mid  = 0.5 * (left + right);
          const Real half = 0.5 * (right - left);

          for (int q = 0; q < 4; q++) {
            sum += half * weights[q] * a_f(mid + half * nodes[q]);
          }

          left = right;
        }
      }

      return sum;
    };

    Real excess = 0.0;

    for (int f = 1; f <= numFaces; f++) {
      excess += 2.0 * integrate(-halfWidth - 1.0, 0.0, [&](const Real rho) -> Real {
                  return weight(f - 1, rho) * std::abs(rho);
                });

      const Real moment = integrate(0.0, f + halfWidth + 1.0, [&](const Real rho) -> Real {
        return weight(f - 1, rho) * weight(f, rho) * rho;
      });

      transfer.push_back(excess / moment);
    }

    return transfer;
  }

  /**
   * @brief The radial weights of a CIC or TSC cloud in an axisymmetric domain with the axis.
   * @details Fills the planar weights of the cells a_lo to a_hi, unnormalized as cicOverlap and tscOverlap return
   * them, then moves the axisTransfer correction across every face between two cells on the r >= 0 side. Cells
   * across the axis keep their planar weight; the caller folds them.
   * @param[out] a_weights  Weights of the cells a_lo to a_hi, in order.
   * @param[in]  a_position The particle's radial coordinate.
   * @param[in]  a_lo       The first cell.
   * @param[in]  a_hi       The last cell.
   * @param[in]  a_type     CIC or TSC.
   * @param[in]  a_width    The cloud width, in cells.
   * @param[in]  a_transfer The coefficients from axisTransfer for this type and width.
   */
  inline void
  axisRadialWeights(Real*                    a_weights,
                    const Real               a_position,
                    const int                a_lo,
                    const int                a_hi,
                    const DepositionType     a_type,
                    const Real               a_width,
                    const std::vector<Real>& a_transfer) const noexcept
  {
    CH_assert(a_hi - a_lo < s_maxRadialCells);
    CH_assert(!a_transfer.empty());

    const bool isCIC    = a_type == DepositionType::CIC;
    const Real share    = isCIC ? 1.0 / a_width : 2.0 / a_width;
    const int  axis     = m_domain.domainBox().smallEnd(0);
    const int  numFaces = static_cast<int>(a_transfer.size());

    for (int i = a_lo; i <= a_hi; i++) {
      const Real lo = (m_probLo[0] - a_position) / m_dx[0] + i;

      a_weights[i - a_lo] = isCIC ? cicOverlap(lo, a_width) : tscOverlap(lo, a_width);
    }

    // The transfers use the planar weights, so the lower cell's planar weight is carried past the previous face's
    // transfer.
    const int first = std::max(a_lo + 1, axis + 1);

    Real planarBelow = (first <= a_hi) ? a_weights[first - 1 - a_lo] : 0.0;

    for (int i = first; i <= a_hi; i++) {
      const int  f      = i - axis;
      const Real K      = (f <= numFaces) ? a_transfer[f - 1] : a_transfer[numFaces - 1] * numFaces / f;
      const Real planar = a_weights[i - a_lo];
      const Real T      = K * share * planarBelow * planar;

      a_weights[i - 1 - a_lo] -= T;
      a_weights[i - a_lo] += T;

      planarBelow = planar;
    }
  }

  /**
   * @brief CIC deposition of one particle.
   * @param[in,out] a_rho           Mesh data.
   * @param[in]     a_comp          First destination mesh component.
   * @param[in]     a_position      Particle position.
   * @param[in]     a_particleWidth Particle width (relative to grid resolution).
   * @param[in]     a_volumeFactor  Volume factor.
   * @param[in]     a_strength      Per-component strength to deposit.
   * @param[in]     a_numComp       Number of components.
   * @param[in]     a_forceIrregNGP Force NGP in cut cells. Requires the particle's cell to be in the EBISBox.
   * @param[in]     a_clipBox       Cells the cloud may deposit into.
   * @param[in]     a_axisTransfer  The axisTransfer coefficients for this cloud; empty when there is no axis.
   */
  inline void
  depositParticleCIC(EBCellFAB&               a_rho,
                     const int                a_comp,
                     const RealVect&          a_position,
                     const RealVect&          a_particleWidth,
                     const Real&              a_volumeFactor,
                     const Real*              a_strength,
                     const int&               a_numComp,
                     const bool               a_forceIrregNGP,
                     const Box&               a_clipBox,
                     const std::vector<Real>& a_axisTransfer) const noexcept
  {
    const IntVect particleIV = ParticleOps::getParticleCellIndex(a_position, m_probLo, m_dx);

    FArrayBox& rho = a_rho.getFArrayBox();

    // forceIrregNGP first so the common (false) case short-circuits before the EBISBox query.
    if (a_forceIrregNGP && m_ebisbox->isIrregular(particleIV)) {
      const Real radialFactor = this->radialFactor(particleIV);

      for (int comp = 0; comp < a_numComp; comp++) {
        rho(particleIV, a_comp + comp) += a_strength[comp] * a_volumeFactor * radialFactor;
      }
    }
    else {
      const Box cloud = this->cloudBox(a_position, a_particleWidth);

      // In an axisymmetric domain with the axis the radial weights carry the axis correction.
      const bool hasAxis = !a_axisTransfer.empty();

      Real radial[s_maxRadialCells];

      if (hasAxis) {
        this->axisRadialWeights(radial,
                                a_position[0],
                                cloud.smallEnd(0),
                                cloud.bigEnd(0),
                                DepositionType::CIC,
                                a_particleWidth[0],
                                a_axisTransfer);
      }

      auto cicKernel = [&](const IntVect& iv) -> void {
        Real weight = a_volumeFactor;

        for (int dir = 0; dir < SpaceDim; dir++) {
          if (hasAxis && dir == 0) {
            weight *= radial[iv[0] - cloud.smallEnd(0)];

            continue;
          }

          const Real a = (m_probLo[dir] - a_position[dir]) / m_dx[dir] + iv[dir];
          const Real b = a + 1.0;
          const Real L = 0.5 * a_particleWidth[dir];

          weight *= std::max(0.0, std::min(b, L) - std::max(a, -L));
        }

        const IntVect cell = this->foldDomain(iv);

        if (a_clipBox.contains(cell)) {
          weight *= this->radialFactor(cell);

          for (int comp = 0; comp < a_numComp; comp++) {
            rho(cell, a_comp + comp) += this->axisParity(iv, comp, a_numComp) * weight * a_strength[comp];
          }
        }
      };

      BoxLoops::loop<D_DECL(1, 1, 1)>(cloud, cicKernel);
    }
  }

  /**
   * @brief TSC deposition of one particle.
   * @param[in,out] a_rho           Mesh data.
   * @param[in]     a_comp          First destination mesh component.
   * @param[in]     a_position      Particle position.
   * @param[in]     a_particleWidth Particle width (relative to grid resolution).
   * @param[in]     a_volumeFactor  Volume factor.
   * @param[in]     a_strength      Per-component strength to deposit.
   * @param[in]     a_numComp       Number of components.
   * @param[in]     a_forceIrregNGP Force NGP in cut cells. Requires the particle's cell to be in the EBISBox.
   * @param[in]     a_clipBox       Cells the cloud may deposit into.
   * @param[in]     a_axisTransfer  The axisTransfer coefficients for this cloud; empty when there is no axis.
   */
  inline void
  depositParticleTSC(EBCellFAB&               a_rho,
                     const int                a_comp,
                     const RealVect&          a_position,
                     const RealVect&          a_particleWidth,
                     const Real&              a_volumeFactor,
                     const Real*              a_strength,
                     const int&               a_numComp,
                     const bool               a_forceIrregNGP,
                     const Box&               a_clipBox,
                     const std::vector<Real>& a_axisTransfer) const noexcept
  {
    const IntVect particleIV = ParticleOps::getParticleCellIndex(a_position, m_probLo, m_dx);

    FArrayBox& rho = a_rho.getFArrayBox();

    // forceIrregNGP first so the common (false) case short-circuits before the EBISBox query.
    if (a_forceIrregNGP && m_ebisbox->isIrregular(particleIV)) {
      const Real radialFactor = this->radialFactor(particleIV);

      for (int comp = 0; comp < a_numComp; comp++) {
        rho(particleIV, a_comp + comp) += a_strength[comp] * a_volumeFactor * radialFactor;
      }
    }
    else {
      const Box cloud = this->cloudBox(a_position, a_particleWidth);

      // In an axisymmetric domain with the axis the radial weights carry the axis correction.
      const bool hasAxis = !a_axisTransfer.empty();

      Real radial[s_maxRadialCells];

      if (hasAxis) {
        this->axisRadialWeights(radial,
                                a_position[0],
                                cloud.smallEnd(0),
                                cloud.bigEnd(0),
                                DepositionType::TSC,
                                a_particleWidth[0],
                                a_axisTransfer);
      }

      auto tscKernel = [&](const IntVect& iv) -> void {
        Real weight = a_volumeFactor;

        for (int dir = 0; dir < SpaceDim; dir++) {
          if (hasAxis && dir == 0) {
            weight *= radial[iv[0] - cloud.smallEnd(0)];

            continue;
          }

          const Real a = (m_probLo[dir] - a_position[dir]) / m_dx[dir] + iv[dir];
          const Real b = a + 1.0;
          const Real L = a_particleWidth[dir];

          const Real alpha  = std::max(a, -0.5 * L);
          const Real beta   = std::min(b, +0.5 * L);
          const Real factor = (alpha < beta) ? 1.0 : 0.0;

          // factor gates the ENTIRE overlap integral so out-of-support cells contribute zero.
          // This fixes a partition-of-unity bug in the original AoS depositParticleTSC, where
          // factor multiplied only the first term and the cloud over-deposited ~2.33x per
          // dimension.
          weight *= factor * ((beta - alpha) - (beta * std::abs(beta) - alpha * std::abs(alpha)) / L);
        }

        const IntVect cell = this->foldDomain(iv);

        if (a_clipBox.contains(cell)) {
          weight *= this->radialFactor(cell);

          for (int comp = 0; comp < a_numComp; comp++) {
            rho(cell, a_comp + comp) += this->axisParity(iv, comp, a_numComp) * weight * a_strength[comp];
          }
        }
      };

      BoxLoops::loop<D_DECL(1, 1, 1)>(cloud, tscKernel);
    }
  }

  /**
   * @brief NGP interpolation onto one particle.
   * @param[out] a_particleField Per-component field to fill.
   * @param[in]  a_meshData      Mesh data.
   * @param[in]  a_comp          First source mesh component.
   * @param[in]  a_position      Particle position.
   * @param[in]  a_numComp       Number of components.
   */
  inline void
  interpolateParticleNGP(Real*            a_particleField,
                         const EBCellFAB& a_meshData,
                         const int        a_comp,
                         const RealVect&  a_position,
                         const int&       a_numComp) const noexcept
  {
    const IntVect    particleIV = ParticleOps::getParticleCellIndex(a_position, m_probLo, m_dx);
    const FArrayBox& meshData   = a_meshData.getFArrayBox();
    const Real       factor     = m_ebisbox->isCovered(particleIV) ? 0.0 : 1.0;

    for (int comp = 0; comp < a_numComp; comp++) {
      a_particleField[comp] = factor * meshData(particleIV, a_comp + comp);
    }
  }

  /**
   * @brief CIC interpolation onto one particle.
   * @param[out] a_particleField Per-component field to fill.
   * @param[in]  a_meshData      Mesh data.
   * @param[in]  a_comp          First source mesh component.
   * @param[in]  a_validBox      Box in which CIC is valid.
   * @param[in]  a_gatherBox     Read stencil box.
   * @param[in]  a_position      Particle position.
   * @param[in]  a_numComp       Number of components.
   * @param[in]  a_forceIrregNGP Force NGP in cut cells.
   */
  inline void
  interpolateParticleCIC(Real*            a_particleField,
                         const EBCellFAB& a_meshData,
                         const int        a_comp,
                         const Box&       a_validBox,
                         const Box&       a_gatherBox,
                         const RealVect&  a_position,
                         const int&       a_numComp,
                         const bool       a_forceIrregNGP) const noexcept
  {
    const IntVect particleIV = ParticleOps::getParticleCellIndex(a_position, m_probLo, m_dx);
    const IntVect loIndex    = ParticleOps::getParticleCellIndex(a_position - 0.5 * m_dx, m_probLo, m_dx);

    CH_assert(m_region.contains(particleIV));

    const FArrayBox& meshData = a_meshData.getFArrayBox();

    for (int comp = 0; comp < a_numComp; comp++) {
      a_particleField[comp] = 0.0;
    }

    if ((m_ebisbox->isIrregular(particleIV) && a_forceIrregNGP) || !(a_validBox.contains(particleIV))) {
      for (int comp = 0; comp < a_numComp; comp++) {
        a_particleField[comp] = meshData(particleIV, a_comp + comp);
      }
    }
    else if (!(m_ebisbox->isCovered(particleIV))) {
      auto cicKernel = [&](const IntVect& iv) -> void {
        Real weight = 1.0;

        const RealVect L = (m_probLo - a_position) / m_dx + (RealVect(iv) + 0.5 * RealVect::Unit);

        for (int dir = 0; dir < SpaceDim; dir++) {
          weight *= (1. - std::abs(L[dir]));
        }

        const IntVect cell = this->foldDomain(iv);

        for (int comp = 0; comp < a_numComp; comp++) {
          a_particleField[comp] += this->axisParity(iv, comp, a_numComp) * weight * meshData(cell, a_comp + comp);
        }
      };

      const Box gatherBox = a_gatherBox + loIndex;

      BoxLoops::loop<D_DECL(1, 1, 1)>(gatherBox, cicKernel);
    }
  }

  /**
   * @brief TSC interpolation onto one particle.
   * @param[out] a_particleField Per-component field to fill.
   * @param[in]  a_meshData      Mesh data.
   * @param[in]  a_comp          First source mesh component.
   * @param[in]  a_validBox      Box in which TSC is valid.
   * @param[in]  a_gatherBox     Read stencil box.
   * @param[in]  a_position      Particle position.
   * @param[in]  a_numComp       Number of components.
   * @param[in]  a_forceIrregNGP Force NGP in cut cells.
   */
  inline void
  interpolateParticleTSC(Real*            a_particleField,
                         const EBCellFAB& a_meshData,
                         const int        a_comp,
                         const Box&       a_validBox,
                         const Box&       a_gatherBox,
                         const RealVect&  a_position,
                         const int&       a_numComp,
                         const bool       a_forceIrregNGP) const noexcept
  {
    const IntVect particleIV = ParticleOps::getParticleCellIndex(a_position, m_probLo, m_dx);
    const IntVect loIndex    = ParticleOps::getParticleCellIndex(a_position - m_dx, m_probLo, m_dx);

    CH_assert(m_region.contains(particleIV));

    const FArrayBox& meshData = a_meshData.getFArrayBox();

    for (int comp = 0; comp < a_numComp; comp++) {
      a_particleField[comp] = 0.0;
    }

    if ((m_ebisbox->isIrregular(particleIV) && a_forceIrregNGP) || !(a_validBox.contains(particleIV))) {
      for (int comp = 0; comp < a_numComp; comp++) {
        a_particleField[comp] = meshData(particleIV, a_comp + comp);
      }
    }
    else if (!(m_ebisbox->isCovered(particleIV))) {
      auto tscKernel = [&](const IntVect& iv) -> void {
        Real weight = 1.0;

        const RealVect L = (m_probLo - a_position) / m_dx + (RealVect(iv) + 0.5 * RealVect::Unit);

        for (int dir = 0; dir < SpaceDim; dir++) {
          const Real& l = std::abs(L[dir]);

          if (l < 0.5) {
            weight *= 0.75 - l * l;
          }
          else {
            weight *= 0.5 * (1.5 - l) * (1.5 - l);
          }
        }

        const IntVect cell = this->foldDomain(iv);

        for (int comp = 0; comp < a_numComp; comp++) {
          a_particleField[comp] += this->axisParity(iv, comp, a_numComp) * weight * meshData(cell, a_comp + comp);
        }
      };

      const Box gatherBox = a_gatherBox + loIndex;

      BoxLoops::loop<D_DECL(1, 1, 1)>(gatherBox, tscKernel);
    }
  }
};

#include <CD_NamespaceFooter.H>

#endif
