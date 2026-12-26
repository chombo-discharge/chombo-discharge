/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_ItoKMCPhysics.H
 * @brief  Declaration of the Physics::ItoKMC::ItoKMCPhysics abstract base class
 * @author Robert Marskar
 */

#ifndef CD_ITOKMCPHYSICS_H
#define CD_ITOKMCPHYSICS_H

// Std includes
#include <memory>
#include <vector>

// Chombo includes
#include <RealVect.H>
#include <RefCountedPtr.H>
#include <List.H>

// Our includes
#include <CD_ItoSpecies.H>
#include <CD_CdrSpecies.H>
#include <CD_CdrDomainBC.H>
#include <CD_RtSpecies.H>
#include <CD_Photon.H>
#include <CD_ItoParticle.H>
#include <CD_ParticleSoA.H>
#include <CD_ItoKMCPhotoReaction.H>
#include <CD_ItoKMCSurfaceReactionSet.H>
#include <CD_KMCDualState.H>
#include <CD_KMCDualStateReaction.H>
#include <CD_KMCSolver.H>
#include <CD_Registry.H>
#include <CD_Case.H>
#include <CD_Options.H>
#include <CD_NamespaceHeader.H>

class BuildContext;

namespace Physics {
namespace ItoKMC {

/**
 * @brief Floating-point type used to represent particle counts in the KMC state.
 */
using FPR = Real;

/**
 * @brief KMC state (dual-state representation) used in the Kinetic Monte Carlo advancement.
 */
using KMCState = KMCDualState<FPR>;

/**
 * @brief KMC reaction type used in the Kinetic Monte Carlo advancement.
 */
using KMCReaction = KMCDualStateReaction<KMCState, FPR>;

/**
 * @brief KMC solver type used in the Kinetic Monte Carlo advancement.
 */
using KMCSolverType = KMCSolver<KMCReaction, KMCState, FPR>;

/**
 * @brief Basic function for diffusing a particle
 * @details Returns the stochastic diffusion hop only. The grad(D) drift correction that makes the particles
 * transport the same diffusive flux as the CDR solvers is a separate, deterministic term, added to the
 * displacement by the time stepper -- see ItoKMCGodunovStepper::diffuseParticlesEulerMaruyama. When the stepper
 * calls this function the particle's scratch vector columns (p.scratch_x etc.) hold grad(D) at the particle
 * position, which a diffusion model may read but must not assume it can write.
 */
using DiffusionFunction = std::function<RealVect(const ItoParticle& p, const Real& a_dt)>;

/**
 * @brief Tag for distinguishing species solved with an Ito diffusion or CDR fluid formalism.
 */
enum SpeciesType
{
  Ito, ///< Ito stochastic drift-diffusion solver.
  CDR  ///< Convection-diffusion-reaction (fluid) solver.
};

/**
 * @brief Abstract base class coupling Kinetic Monte Carlo chemistry to Ito/CDR plasma solvers.
 * @details Subclasses must implement `updateReactionRates()`, `computeMobilities()`,
 * `computeDiffusionCoefficients()`, `secondaryEmissionEB()`, `secondaryEmissionDomain()`, `computeAlpha()`,
 * `computeEta()`, and `getNeutralDensity()`. The reaction network is specified by populating `m_kmcReactions` and
 * (optionally) `m_photoReactions` and `m_surfaceReactions` in the subclass constructor.
 */
class ItoKMCPhysics
{
public:
  /**
   * @brief The plasma physics classes that a case can name, by name.
   * @details The physics module and custom applications add their classes before the run is set up.
   * @return The registry.
   */
  static Registry<ItoKMCPhysics, BuildContext&>&
  registry();

  /**
   * @brief Constructor. Does nothing.
   */
  inline ItoKMCPhysics() noexcept;

  /**
   * @brief Destructor. Does nothing.
   */
  inline virtual ~ItoKMCPhysics() noexcept;

  /**
   * @brief The options that every ItoKMC plasma model reads, to which a model adds its own.
   * @param[in] a_name        Name of the table.
   * @param[in] a_description Description of the table.
   * @return The options.
   */
  static Options
  baseOptions(const std::string& a_name, const std::string& a_description);

  /**
   * @brief Define the KMC solver and state
   */
  inline void
  defineKMC() const noexcept;

  /**
   * @brief Kill the KMC solver
   */
  inline void
  killKMC() const noexcept;

  /**
   * @brief Get the neutral density at a position in space
   * @param[in] a_pos Physical position
   * @return Neutral density
   */
  virtual Real
  getNeutralDensity(const RealVect& a_pos) const noexcept = 0;

  /**
   * @brief Compute Townsend ionization coefficient
   * @param[in] a_E Electric field magnitude
   * @param[in] a_x Physical coordinate
   * @return Should return the Townsend ionization coefficient.
   */
  virtual Real
  computeAlpha(const Real a_E, const RealVect& a_x) const = 0;

  /**
   * @brief Compute Townsend attachment coefficient
   * @param[in] a_E Electric field magnitude
   * @param[in] a_x Physical coordinate
   * @return Should return the Townsend attachment coefficient.
   */
  virtual Real
  computeEta(const Real a_E, const RealVect& a_x) const = 0;

  /**
   * @brief Get all particle drift-diffusion species
   * @return m_itoSpecies
   */
  const Vector<RefCountedPtr<ItoSpecies>>&
  getItoSpecies() const;

  /**
   * @brief Get all fluid drift-diffusion species
   * @return m_cdrSpecies
   */
  const Vector<RefCountedPtr<CdrSpecies>>&
  getCdrSpecies() const;

  /**
   * @brief Get all photon species
   * @return m_rtSpecies
   */
  const Vector<RefCountedPtr<RtSpecies>>&
  getRtSpecies() const;

  /**
   * @brief Get all surface species.
   * @details Surface species are charged states bound to dielectric surfaces, stored as areal densities
   * (1/m^2). Only the name, the charge number and initialData() of each species are used; initialData() gives the
   * initial areal density. The stepper keeps the surface charge density as its own record and reports the
   * surface species as a breakdown of it.
   * @return m_surfaceSpecies
   */
  const Vector<RefCountedPtr<CdrSpecies>>&
  getSurfaceSpecies() const;

  /**
   * @brief Get all solid species.
   * @details Solid species are charge carriers inside dielectrics, held as volume densities (1/m^3) and transported
   * by CDR solvers on the solid phase. Only the name, the charge number, the mobile and diffusive flags and
   * initialData() of each species are used. The transport coefficients come from computeSolidMobilities() and
   * computeSolidDiffusionCoefficients(), and the domain boundary conditions from getSolidDomainBc().
   * @return m_solidSpecies
   */
  const Vector<RefCountedPtr<CdrSpecies>>&
  getSolidSpecies() const;

  /**
   * @brief Get diffusion functions for all Ito species.
   * @return Vector of per-species diffusion displacement functors.
   */
  const Vector<DiffusionFunction>&
  getItoDiffusionFunctions() const noexcept;

  /**
   * @brief Get plot variable names.
   * @return Vector of variable name strings for extra diagnostic quantities.
   */
  virtual Vector<std::string>
  getPlotVariableNames() const noexcept;

  /**
   * @brief Get plot variables
   * @param[in] a_E       Electric field
   * @param[in] a_pos     Physical position
   * @param[in] a_phi     Plasma species densities
   * @param[in] a_gradPhi Density gradients for plasma species.
   * @param[in] a_dx      Grid resolution in each direction
   * @param[in] a_kappa   Cut-cell volume fraction
   *         @return Plot variables
   */
  virtual Vector<Real>
  getPlotVariables(const RealVect&         a_E,
                   const RealVect&         a_pos,
                   const Vector<Real>&     a_phi,
                   const Vector<RealVect>& a_gradPhi,
                   const RealVect&         a_dx,
                   const Real              a_kappa) const noexcept;

  /**
   * @brief Get number of extra plot variables contributed by this physics model.
   * @return Number of diagnostic plot variables.
   */
  virtual int
  getNumberOfPlotVariables() const noexcept;

  /**
   * @brief Return number of Ito solvers.
   *         @return Num ito species
   */
  inline int
  getNumItoSpecies() const;

  /**
   * @brief Return number of CDR solvers.
   *         @return Num cdr species
   */
  inline int
  getNumCdrSpecies() const;

  /**
   * @brief Return total number of plasma species.
   *         @return Num plasma species
   */
  inline int
  getNumPlasmaSpecies() const;

  /**
   * @brief Return number of RTE solvers.
   *         @return Num photon species
   */
  inline int
  getNumPhotonSpecies() const;

  /**
   * @brief Return the number of surface species.
   * @return Number of entries in m_surfaceSpecies.
   */
  inline int
  getNumSurfaceSpecies() const;

  /**
   * @brief Return the number of solid species.
   * @return Number of entries in m_solidSpecies.
   */
  inline int
  getNumSolidSpecies() const;

  /**
   * @brief Return true if the physics model requires species density gradients.
   * @return True if density gradients must be computed and passed to updateReactionRates().
   */
  virtual bool
  needGradients() const noexcept;

  /**
   * @brief Return true if the physics model reads the density gradient of one particular plasma species.
   * @details Refinement of needGradients(), which answers the same question for the whole model at once.
   * Computing a gradient costs a cross-realm copy, a coarsening and a ghost interpolation over the whole
   * AMR hierarchy, per species -- so a model that consults one species' gradient pays for every species'
   * unless it can say which one it meant.
   *
   * The default is the conservative answer: whatever needGradients() says, for every species. A model
   * that knows better should override this; one that does not keeps working unchanged.
   * @param[in] a_plasmaIndex Plasma species index, in the ordering used by updateReactionRates()'s
   *                          density argument: the Ito species first, then the CDR species.
   * @return True if this species' gradient must be computed.
   */
  virtual bool
  needGradient(const int a_plasmaIndex) const noexcept;

  /**
   * @brief Return true if secondaryEmissionEB() can emit in a step where nothing reached the EB.
   * @details The stepper skips the EB emission pass in a step where no particle or photon reached the EB and
   * no CDR species is mobile, unless this returns true. Field emission is the typical case: it is driven by
   * the electric field alone. The default is the conservative answer, so a model that does not override this
   * has the emission pass run every step.
   * @return True if the EB emission pass must run even when no primaries reached the EB.
   */
  virtual bool
  emitsWithoutPrimariesEB() const noexcept;

  /**
   * @brief Return true if secondaryEmissionDomain() can emit in a step where nothing reached the domain boundary.
   * @details The domain counterpart of emitsWithoutPrimariesEB(), with the same conservative default.
   * @return True if the domain emission pass must run even when no primaries left the domain.
   */
  virtual bool
  emitsWithoutPrimariesDomain() const noexcept;

  /**
   * @brief Get the internal mapping from plasma-species index to solver type and solver index.
   * @return Map from plasma species index to (SpeciesType, solver index) pair.
   */
  inline const std::map<int, std::pair<SpeciesType, int>>&
  getSpeciesMap() const noexcept;

  /**
   * @brief Parse run-time options
   */
  inline virtual void
  parseRuntimeOptions() noexcept;

  /**
   * @brief Give the physics the material names of the geometry's electrodes and dielectrics.
   * @details Called by the stepper once the geometry is known and before any emission. The material index passed to
   * surfaceEmissionEB() and surfaceSolidExchangeEB() indexes these lists: a_electrodeMaterials when the surface is an
   * electrode, a_dielectricMaterials when it is a dielectric. A name is empty where the geometry did not name the
   * material. The default stores the names in m_electrodeMaterials and m_dielectricMaterials.
   * @param[in] a_electrodeMaterials  Material name of each electrode, in the geometry's order.
   * @param[in] a_dielectricMaterials Material name of each dielectric, in the geometry's order.
   */
  virtual void
  defineMaterials(const Vector<std::string>& a_electrodeMaterials,
                  const Vector<std::string>& a_dielectricMaterials) noexcept;

  /**
   * @brief Set initial surface charge. Default is 0, override if you want.
   * @param[in] a_time Simulation time
   * @param[in] a_pos  Physical coordinate
   *         @return Return value
   */
  inline virtual Real
  initialSigma(const Real a_time, const RealVect& a_pos) const;

  /**
   * @brief Compute the Ito solver mobilities.
   * @details Fills a caller-owned buffer rather than returning one. This is called once per grid cell, so a
   * returned Vector<Real> was a heap allocation and a free per cell -- pure overhead, and (with Chombo memory
   * tracking compiled in) a pair of counter updates on top. The caller hoists one buffer per patch instead.
   *
   * Implementations must size a_mobilities to the number of plasma species and fill every entry; a species
   * that is not mobile should be given zero rather than skipped, so the indexing stays dense.
   * @param[out] a_mobilities Non-negative mobility coefficient per plasma species. Resized by the callee.
   * @param[in]  a_time       Time
   * @param[in]  a_pos        Position
   * @param[in]  a_E          Electric field
   */
  virtual void
  computeMobilities(Vector<Real>&   a_mobilities,
                    const Real      a_time,
                    const RealVect& a_pos,
                    const RealVect& a_E) const noexcept = 0;

  /**
   * @brief Compute the Ito solver diffusion coefficients
   * @details Fills a caller-owned buffer; see computeMobilities() for why.
   * @param[out] a_diffusionCoefficients Non-negative diffusion coefficient per plasma species. Resized by
   *                                     the callee.
   * @param[in]  a_time                  Time
   * @param[in]  a_pos                   Position
   * @param[in]  a_E                     Electric field
   */
  virtual void
  computeDiffusionCoefficients(Vector<Real>&   a_diffusionCoefficients,
                               const Real      a_time,
                               const RealVect& a_pos,
                               const RealVect& a_E) const noexcept = 0;

  /**
   * @brief Compute the mobilities of the solid species.
   * @details Called once per solid-phase grid cell. The default implementation sets every mobility to zero.
   * @param[out] a_mobilities Non-negative mobility per solid species. Resized by the callee.
   * @param[in]  a_time       Time
   * @param[in]  a_pos        Position
   * @param[in]  a_E          Electric field inside the dielectric
   */
  virtual void
  computeSolidMobilities(Vector<Real>&   a_mobilities,
                         const Real      a_time,
                         const RealVect& a_pos,
                         const RealVect& a_E) const noexcept;

  /**
   * @brief Compute the diffusion coefficients of the solid species.
   * @details Called once per solid-phase grid cell. The default implementation sets every coefficient to zero.
   * @param[out] a_diffusionCoefficients Non-negative diffusion coefficient per solid species. Resized by the callee.
   * @param[in]  a_time                  Time
   * @param[in]  a_pos                   Position
   * @param[in]  a_E                     Electric field inside the dielectric
   */
  virtual void
  computeSolidDiffusionCoefficients(Vector<Real>&   a_diffusionCoefficients,
                                    const Real      a_time,
                                    const RealVect& a_pos,
                                    const RealVect& a_E) const noexcept;

  /**
   * @brief Get the domain boundary condition of a solid species on one side of the domain.
   * @details The solid species do not use the domain boundary conditions of the gas-phase CDR solvers. The default
   * implementation returns outflow on every side.
   * @param[in] a_species Solid species index.
   * @param[in] a_dir     Coordinate direction normal to the domain face.
   * @param[in] a_side    Low or high side of the domain.
   * @return Boundary condition type, either CdrDomainBC::BcType::Outflow or CdrDomainBC::BcType::Wall.
   */
  virtual CdrDomainBC::BcType
  getSolidDomainBc(const int a_species, const int a_dir, const Side::LoHiSide a_side) const noexcept;

  /**
   * @brief Resolve secondary emission at the EB.
   * @details Routine is here to handle charge injection, secondary emission etc.
   * @param[out] a_secondaryParticles Outgoing plasma species particles.
   * @param[out] a_cdrFluxes          CDR fluxes for CDR species.
   * @param[out] a_secondaryPhotons   Photons injected through the EB.
   * @param[in]  a_primaryParticles   Particles that left the computational domain through the EB.
   * @param[in]  a_cdrFluxesExtrap    Extrapolated CDR fluxes.
   * @param[in]  a_primaryPhotons     Photons that left the computational domain through the EB.
   * @param[in]  a_physicalCellCenter Physical position of the cell center.
   * @param[in]  a_cellCentroid       Cell centroid relative to the cell center (not multiplied by dx).
   * @param[in]  a_bndryCentroid      EB face centroid relative to the cell center (not multiplied by dx).
   * @param[in]  a_bndryNormal        Cut-cell normal vector.
   * @param[in]  a_bndryArea          Cut-cell boundary area - not multiplied by dx (2D) or dx^2 (3D).
   * @param[in]  a_dx                 Grid resolution on this level in each direction.
   * @param[in]  a_dt                 Time step.
   * @param[in]  a_isDielectric       Dielectric or electrode.
   * @param[in]  a_matIndex           Material index (taken from computationalGeometry).
   *         @param[in] a_E E
   */
  virtual void
  secondaryEmissionEB(Vector<ParticleSoA<ItoParticle>>&       a_secondaryParticles,
                      Vector<Real>&                           a_cdrFluxes,
                      Vector<ParticleSoA<Photon>>&            a_secondaryPhotons,
                      const Vector<ParticleSoA<ItoParticle>>& a_primaryParticles,
                      const Vector<Real>&                     a_cdrFluxesExtrap,
                      const Vector<ParticleSoA<Photon>>&      a_primaryPhotons,
                      const RealVect&                         a_E,
                      const RealVect&                         a_physicalCellCenter,
                      const RealVect&                         a_cellCentroid,
                      const RealVect&                         a_bndryCentroid,
                      const RealVect&                         a_bndryNormal,
                      const Real                              a_bndryArea,
                      const RealVect&                         a_dx,
                      const Real                              a_dt,
                      const bool                              a_isDielectric,
                      const int                               a_matIndex) const noexcept = 0;

  /**
   * @brief Resolve secondary emission and surface-species kinetics at the EB.
   * @details This is the EB emission entry point called by the stepper. It takes the same arguments as
   * secondaryEmissionEB() plus the areal densities of the surface species in the cut cell, and returns the change
   * in those densities over the time step. The default implementation sets the change to zero and calls
   * secondaryEmissionEB(), so a model without surface species only needs to implement that function.
   *
   * The stepper keeps the surface charge density as an independent record that is updated by the charge of the
   * primaries and secondaries, exactly as without surface species. Changes in the surface densities do not
   * update the surface charge; they only change how it is broken down. An implementation therefore conserves the
   * breakdown when every change in a surface density is matched by an absorbed primary or an emitted secondary
   * of the same charge.
   * @param[out] a_secondaryParticles     Outgoing plasma species particles.
   * @param[out] a_cdrFluxes              CDR fluxes for CDR species.
   * @param[out] a_secondaryPhotons       Photons injected through the EB.
   * @param[out] a_surfaceDensityChange   Change in the areal density (1/m^2) of each surface species over the
   *                                      time step. Sized to the number of surface species by the caller.
   * @param[in]  a_primaryParticles       Particles that left the computational domain through the EB.
   * @param[in]  a_cdrFluxesExtrap        Extrapolated CDR fluxes.
   * @param[in]  a_primaryPhotons         Photons that left the computational domain through the EB.
   * @param[in]  a_surfaceDensities       Areal density (1/m^2) of each surface species in this cut cell.
   * @param[in]  a_E                      Electric field.
   * @param[in]  a_physicalCellCenter     Physical position of the cell center.
   * @param[in]  a_cellCentroid           Cell centroid relative to the cell center (not multiplied by dx).
   * @param[in]  a_bndryCentroid          EB face centroid relative to the cell center (not multiplied by dx).
   * @param[in]  a_bndryNormal            Cut-cell normal vector.
   * @param[in]  a_bndryArea              Cut-cell boundary area - not multiplied by dx (2D) or dx^2 (3D).
   * @param[in]  a_dx                     Grid resolution on this level in each direction.
   * @param[in]  a_dt                     Time step.
   * @param[in]  a_isDielectric           Dielectric or electrode.
   * @param[in]  a_matIndex               Material index (taken from computationalGeometry).
   */
  virtual void
  surfaceEmissionEB(Vector<ParticleSoA<ItoParticle>>&       a_secondaryParticles,
                    Vector<Real>&                           a_cdrFluxes,
                    Vector<ParticleSoA<Photon>>&            a_secondaryPhotons,
                    Vector<Real>&                           a_surfaceDensityChange,
                    const Vector<ParticleSoA<ItoParticle>>& a_primaryParticles,
                    const Vector<Real>&                     a_cdrFluxesExtrap,
                    const Vector<ParticleSoA<Photon>>&      a_primaryPhotons,
                    const Vector<Real>&                     a_surfaceDensities,
                    const RealVect&                         a_E,
                    const RealVect&                         a_physicalCellCenter,
                    const RealVect&                         a_cellCentroid,
                    const RealVect&                         a_bndryCentroid,
                    const RealVect&                         a_bndryNormal,
                    const Real                              a_bndryArea,
                    const RealVect&                         a_dx,
                    const Real                              a_dt,
                    const bool                              a_isDielectric,
                    const int                               a_matIndex) const noexcept;

  /**
   * @brief Exchange charge between the surface species and the solid species through a dielectric surface.
   * @details Called by the stepper once per time step for each cut cell on the gas side of a gas-dielectric
   * interface, after the solid species have been transported. All quantities are areal densities on the gas side of
   * the cut cell, i.e. numbers of particles divided by the physical boundary area of the gas-side cut cell.
   *
   * a_solidArrival holds the solid carriers that left the dielectric through this surface during the time step.
   * They have already been removed from the solid species and the stepper adds their charge to the surface charge.
   * An implementation assigns them to surface species through a_surfaceDensityChange; carriers that are not
   * assigned stay in the surface charge without belonging to a surface species.
   *
   * a_solidInjection returns the carriers that enter the dielectric from the surface. The stepper adds them to the
   * solid species and subtracts their charge from the surface charge, so an implementation must take the same
   * charge out of the surface species through a_surfaceDensityChange for the breakdown of the surface charge to
   * remain exact.
   *
   * The default implementation assigns nothing and injects nothing.
   * @param[out] a_surfaceDensityChange Change in the areal density (1/m^2) of each surface species. Sized to the
   *                                    number of surface species by the caller.
   * @param[out] a_solidInjection       Areal density (1/m^2) of each solid species injected into the dielectric.
   *                                    Sized to the number of solid species by the caller.
   * @param[in]  a_surfaceDensities     Areal density (1/m^2) of each surface species in this cut cell.
   * @param[in]  a_solidArrival         Areal density (1/m^2) of each solid species that arrived at the surface.
   * @param[in]  a_E                    Electric field on the gas side.
   * @param[in]  a_physicalCellCenter   Physical position of the cell center.
   * @param[in]  a_bndryNormal          Gas-side cut-cell normal vector, pointing into the gas.
   * @param[in]  a_bndryArea            Gas-side cut-cell boundary area - not multiplied by dx (2D) or dx^2 (3D).
   * @param[in]  a_dx                   Grid resolution on this level in each direction.
   * @param[in]  a_dt                   Time step.
   * @param[in]  a_matIndex             Index of the dielectric among the geometry's dielectrics.
   */
  virtual void
  surfaceSolidExchangeEB(Vector<Real>&       a_surfaceDensityChange,
                         Vector<Real>&       a_solidInjection,
                         const Vector<Real>& a_surfaceDensities,
                         const Vector<Real>& a_solidArrival,
                         const RealVect&     a_E,
                         const RealVect&     a_physicalCellCenter,
                         const RealVect&     a_bndryNormal,
                         const Real          a_bndryArea,
                         const RealVect&     a_dx,
                         const Real          a_dt,
                         const int           a_matIndex) const noexcept;

  /**
   * @brief Resolve secondary emission on one face of the computational domain.
   * @details Called once per boundary cell and domain face. A cell on a corner or edge of the domain is
   * called once per face it touches, and each primary is passed to the face it crossed. CDR species do not
   * take part: their domain fluxes are set by the CDR solver's own boundary conditions.
   * @param[out] a_secondaryParticles Outgoing plasma species particles.
   * @param[out] a_secondaryPhotons   Photons injected through the domain face. The stepper does not inject these.
   * @param[in]  a_primaryParticles   Particles that left the computational domain through this face.
   * @param[in]  a_primaryPhotons     Photons that left the computational domain through this face.
   * @param[in]  a_E                  Electric field in the boundary cell.
   * @param[in]  a_cellCenter         Physical position of the cell center.
   * @param[in]  a_cellCentroid       Cell centroid relative to the cell center (not multiplied by dx).
   * @param[in]  a_bndryCentroid      EB centroid relative to the cell center (not multiplied by dx). Zero if the
   *                                  cell is not cut by the EB.
   * @param[in]  a_bndryNormal        EB normal, pointing into the gas. Zero if the cell is not cut by the EB.
   * @param[in]  a_dir                Coordinate direction normal to the domain face.
   * @param[in]  a_side               Low or high side of the domain in a_dir.
   * @param[in]  a_faceArea           Area fraction of the cell's domain face that is open to the gas.
   * @param[in]  a_dx                 Grid resolution on this level in each direction.
   * @param[in]  a_dt                 Time step.
   */
  virtual void
  secondaryEmissionDomain(Vector<ParticleSoA<ItoParticle>>&       a_secondaryParticles,
                          Vector<ParticleSoA<Photon>>&            a_secondaryPhotons,
                          const Vector<ParticleSoA<ItoParticle>>& a_primaryParticles,
                          const Vector<ParticleSoA<Photon>>&      a_primaryPhotons,
                          const RealVect&                         a_E,
                          const RealVect&                         a_cellCenter,
                          const RealVect&                         a_cellCentroid,
                          const RealVect&                         a_bndryCentroid,
                          const RealVect&                         a_bndryNormal,
                          const int                               a_dir,
                          const Side::LoHiSide                    a_side,
                          const Real                              a_faceArea,
                          const RealVect&                         a_dx,
                          const Real                              a_dt) const noexcept = 0;

  /**
   * @brief Advance the reaction network using the KMC algorithm.
   * @param[in,out] a_numParticles  Number of physical particles
   * @param[out]   a_numNewPhotons Number of new physical photons to generate (of each type)
   * @param[out]   a_physicsDt     Reasonable KMC time step computed at end of integration with eps = 1
   * @param[in]    a_phi           Plasma species densities.
   * @param[in]    a_gradPhi       Plasma species density gradients.
   * @param[in]    a_dt            Time step
   * @param[in]    a_E             Electric field
   * @param[in]    a_pos           Physical position
   * @param[in]    a_dx            Grid resolution in each direction
   * @param[in]    a_kappa         Cut-cell volume fraction.
   */
  inline void
  advanceKMC(Vector<FPR>&            a_numParticles,
             Vector<FPR>&            a_numNewPhotons,
             Real&                   a_physicsDt,
             const Vector<Real>&     a_phi,
             const Vector<RealVect>& a_gradPhi,
             const Real              a_dt,
             const RealVect          a_E,
             const RealVect          a_pos,
             const RealVect&         a_dx,
             const Real              a_kappa) const;

  /**
   * @brief Reconcile the number of particles.
   * @details This will add/remove particles and potentially also adjust the particle weights.
   * @param[in,out] a_particles Computational particles
   * @param[in]    a_newNumParticles New number of particles (i.e., after the KMC advance)
   * @param[in]    a_oldNumParticles Previous number of particles (i.e., before the KMC advance)
   * @param[in]    a_electricField   Electric field in cell
   * @param[in]    a_cellPos         Cell center position
   * @param[in]    a_centroidPos     Cell centroid position
   * @param[in]    a_bndryCentroid   Cut-cell boundary centroid
   * @param[in]    a_bndryNormal     Cut-cell normal (pointing into the domain)
   * @param[in]    a_dx              Grid resolution in each direction
   * @param[in]    a_kappa           Cut-cell volume fraction.
   * @note Public because this is called by ItoKMCStepper
   *         @param[in] a_lo Lo
   *         @param[in] a_hi Hi
   */
  inline void
  reconcileParticles(Vector<ParticleSoA<ItoParticle>*>& a_particles,
                     const Vector<FPR>&                 a_newNumParticles,
                     const Vector<FPR>&                 a_oldNumParticles,
                     const RealVect                     a_electricField,
                     const RealVect                     a_cellPos,
                     const RealVect                     a_centroidPos,
                     const RealVect                     a_lo,
                     const RealVect                     a_hi,
                     const RealVect                     a_bndryCentroid,
                     const RealVect                     a_bndryNormal,
                     const RealVect&                    a_dx,
                     const Real                         a_kappa) const noexcept;

  /**
   * @brief Generate new photons.
   * @details This will add photons
   * @param[in] a_newPhotons      New photons
   * @param[in] a_numNewPhotons   Number of physical photons to be generated.
   * @param[in] a_cellPos         Cell center position
   * @param[in] a_centroidPos     Cell centroid position
   * @param[in] a_bndryCentroid   Cut-cell boundary centroid
   * @param[in] a_bndryNormal     Cut-cell normal (pointing into the domain)
   * @param[in] a_dx              Grid resolution in each direction
   * @param[in] a_kappa           Cut-cell volume fraction.
   * @note Public because this is called by ItoKMCStepper
   *         @param[in] a_lo Lo
   *         @param[in] a_hi Hi
   */
  inline void
  reconcilePhotons(Vector<ParticleSoA<Photon>*>& a_newPhotons,
                   const Vector<FPR>&            a_numNewPhotons,
                   const RealVect                a_cellPos,
                   const RealVect                a_centroidPos,
                   const RealVect                a_lo,
                   const RealVect                a_hi,
                   const RealVect                a_bndryCentroid,
                   const RealVect                a_bndryNormal,
                   const RealVect&               a_dx,
                   const Real                    a_kappa) const noexcept;

  /**
   * @brief Reconcile photoionization reactions.
   * @param[in,out] a_cdrParticles      Particle products placed in CDR solvers.
   * @param[in]    a_absorbedPhotons Photons absorbed on the mesh.
   * @details This runs through the photo-reactions and associates photo-ionization products.
   *         @param[in] a_itoParticles Ito particles
   */
  inline void
  reconcilePhotoionization(Vector<ParticleSoA<ItoParticle>*>&  a_itoParticles,
                           Vector<ParticleSoA<NoPayload>*>&    a_cdrParticles,
                           const Vector<ParticleSoA<Photon>*>& a_absorbedPhotons) const noexcept;

  /**
   * @brief Turn the CDR mass created by the reaction network into particles.
   * @details Emitting the production as particles lets the stepper deposit it with the Ito solvers' deposition, so
   * both halves of a reaction reach the mesh the same way. The production is partitioned into at most
   * m_maxNewParticles computational particles of integer weight, exactly as the Ito products are.
   * @note Only production is handled here. Mass removed from a CDR species carries no sub-cell information, so the
   * stepper subtracts it in the cell it was taken from.
   * @note ParticlePlacement::Parent does not apply to these particles -- a CDR product has no parents in the cell,
   * its container holding only what the current step created -- and falls back to a uniformly random position.
   * @param[in,out] a_cdrParticles     Particle products placed in the CDR solvers.
   * @param[in]     a_itoParticles     Ito particles in the cell, used by ParticlePlacement::Downstream.
   * @param[in]     a_numNewParticles  Number of physical particles produced per CDR species. Must be >= 0.
   * @param[in]     a_electricField    Electric field in cell
   * @param[in]     a_cellPos          Cell center position
   * @param[in]     a_centroidPos      Cell centroid position
   * @param[in]     a_lo               Lower corner of the valid region of the cell, in unit coordinates
   * @param[in]     a_hi               Upper corner of the valid region of the cell, in unit coordinates
   * @param[in]     a_bndryCentroid    Cut-cell boundary centroid
   * @param[in]     a_bndryNormal      Cut-cell normal (pointing into the domain)
   * @param[in]     a_dx               Grid resolution in each direction
   * @param[in]     a_kappa            Cut-cell volume fraction.
   * @note Public because this is called by ItoKMCStepper
   */
  inline void
  reconcileCdrParticles(Vector<ParticleSoA<NoPayload>*>&         a_cdrParticles,
                        const Vector<ParticleSoA<ItoParticle>*>& a_itoParticles,
                        const Vector<long long>&                 a_numNewParticles,
                        const RealVect                           a_electricField,
                        const RealVect                           a_cellPos,
                        const RealVect                           a_centroidPos,
                        const RealVect                           a_lo,
                        const RealVect                           a_hi,
                        const RealVect                           a_bndryCentroid,
                        const RealVect                           a_bndryNormal,
                        const RealVect&                          a_dx,
                        const Real                               a_kappa) const noexcept;

protected:
  /**
   * @brief KMC time-stepping algorithms available for advancing the reaction network.
   */
  enum class Algorithm
  {
    SSA,                 ///< Gillespie's Stochastic Simulation Algorithm (exact).
    ExplicitEuler,       ///< Explicit tau-leaping with Euler steps.
    Midpoint,            ///< Explicit tau-leaping with midpoint (second-order) steps.
    PRC,                 ///< Partially-rejected corrections tau-leaping.
    ImplicitEuler,       ///< Implicit tau-leaping with Euler steps.
    HybridExplicitEuler, ///< Hybrid SSA / explicit Euler (Cao et al.).
    HybridMidpoint,      ///< Hybrid SSA / midpoint (Cao et al.).
    HybridPRC,           ///< Hybrid SSA / PRC (Cao et al.).
    HybridImplicitEuler  ///< Hybrid SSA / implicit Euler (Cao et al.).
  };

  /**
   * @brief Strategies for placing secondary particles created during the KMC advance.
   */
  enum class ParticlePlacement
  {
    Random,     ///< Place particles at a uniformly random position within the cell.
    Centroid,   ///< Place particles at the cell centroid.
    Downstream, ///< Place particles in the downstream region relative to the primary particle drift.
    Parent      ///< Place particles on an existing particle, drawn with probability proportional to its weight.
  };

  /**
   * @brief Algorithm to use for KMC advance
   */
  Algorithm m_algorithm;

  /**
   * @brief Particle placement algorithm
   */
  ParticlePlacement m_particlePlacement;

  /**
   * @brief Map for associating a plasma species with an Ito solver or CDR solver.
   */
  std::map<int, std::pair<SpeciesType, int>> m_speciesMap;

  /**
   * @brief Class name. Used for options parsing
   */
  std::string m_className;

  /**
   * @brief The options of the physics block.
   * @return The options.
   */
  virtual const Options&
  physicsOptions() const = 0;

  /**
   * @brief Get an option from the physics block of the case.
   * @param[in] a_key Key of the option.
   * @return The value.
   */
  template <class T>
  T
  option(const std::string& a_key) const;

  /**
   * @brief Turn on/off debugging
   */
  bool m_debug;

  /**
   * @brief Is defined or not
   */
  bool m_isDefined;

  /**
   * @brief Is the KMC solver defined or not.
   */
  static thread_local bool m_hasKMCSolver;

  /**
   * @brief Kinetic Monte Carlo solver used in advanceReactionNetwork.
   */
  static thread_local KMCSolverType m_kmcSolver;

  /**
   * @brief KMC state used in advanceReactionNetwork.
   */
  static thread_local KMCState m_kmcState;

  /**
   * @brief Perturbed KMC state used by the time step tail of advanceKMC.
   * @details The tail probes each reaction by firing it to its critical number and re-evaluating
   * the time step on the result. It needs a state to perturb without disturbing m_kmcState, and
   * reuses this one so that the probe does not allocate once per reaction per grid cell.
   */
  static thread_local KMCState m_kmcStateScratch;

  /**
   * @brief Propensity buffer used by the time step tail of advanceKMC.
   * @details Reused across the tail's probes so the propensities are not returned by value, which
   * allocated once per probe, i.e. once per reaction per grid cell.
   */
  static thread_local std::vector<Real> m_kmcPropensityScratch;

  /**
   * @brief Reusable buffer for ParticleManagement::partitionParticleWeights.
   * @details Reconciliation calls that function once per grid cell per species, from inside an OpenMP
   * region; the vector-returning form allocates every one of those calls. Thread-local because the
   * cell loop is threaded, and never shrunk, so the allocation is paid once per thread rather than
   * once per cell.
   */
  static thread_local std::vector<long long> m_weightScratch;

  /**
   * @brief Running sum of the eligible parent weights in a grid cell, used by ParticlePlacement::Parent.
   * @details Built once per cell and species, so that each of the up to m_maxNewParticles draws is a binary search
   * rather than another walk over the cell's particles. Thread-local for the same reason as m_weightScratch.
   */
  static thread_local std::vector<Real> m_parentWeightScratch;

  /**
   * @brief Thread-local copies of KMC reactions used in advanceReactionNetwork.
   * @details Set up via defineKMC() to ensure OpenMP thread safety; depopulated by killKMC().
   */
  static thread_local std::vector<std::shared_ptr<const KMCReaction>> m_kmcReactionsThreadLocal;

  /**
   * @brief The subset of m_kmcReactionsThreadLocal that takes part in the physics time step calculation.
   * @details Holds the same objects as m_kmcReactionsThreadLocal, not copies, so the per-cell rate updates
   * written through that list are seen here. Built by defineKMC() from m_reactiveDtFactors; see the
   * comment there for why the compaction leaves the computed time step unchanged.
   */
  static thread_local std::vector<std::shared_ptr<const KMCReaction>> m_kmcReactionsDt;

  /**
   * @brief Time-step scaling factors for m_kmcReactionsDt, parallel to it.
   */
  static thread_local std::vector<Real> m_reactiveDtFactorsDt;

  /**
   * @brief Propensity buffer for m_kmcReactionsDt, parallel to it.
   */
  static thread_local std::vector<Real> m_kmcPropensityScratchDt;

  /**
   * @brief List of reactions for the KMC solver
   */
  std::vector<KMCReaction> m_kmcReactions;

  /**
   * @brief Material name of each electrode, in the geometry's order. Set by defineMaterials().
   */
  Vector<std::string> m_electrodeMaterials;

  /**
   * @brief Material name of each dielectric, in the geometry's order. Set by defineMaterials().
   */
  Vector<std::string> m_dielectricMaterials;

  /**
   * @brief List of photoionization reactions
   */
  std::vector<ItoKMCPhotoReaction> m_photoReactions;

  /**
   * @brief List of reactions that are a part of the time step limitation.
   */
  std::vector<Real> m_reactiveDtFactors;

  /**
   * @brief Random number generators for photoionization pathways.
   * @details The first index is the photon index, i.e. entry in m_photonSpecies. The second index in the
   * map is an RNG generator for selecting photo-reactions, and a map which associates the returned
   * reaction from the RNG generator with an index in m_photoReactions.
   */
  std::map<int, std::pair<std::discrete_distribution<int>, std::map<int, int>>> m_photoPathways;

  /**
   * @brief Surface reactions.
   */
  ItoKMCSurfaceReactionSet m_surfaceReactions;

  /**
   * @brief Diffusion functions for the various Ito species
   */
  Vector<DiffusionFunction> m_itoDiffusionFunctions;

  /**
   * @brief List of solver-tracked particle drift-diffusion species.
   */
  Vector<RefCountedPtr<ItoSpecies>> m_itoSpecies;

  /**
   * @brief List of solver-tracked fluid drift-diffusion species.
   */
  Vector<RefCountedPtr<CdrSpecies>> m_cdrSpecies;

  /**
   * @brief List of solver-tracked photon species.
   */
  Vector<RefCountedPtr<RtSpecies>> m_rtSpecies;

  /**
   * @brief List of surface species, bound to dielectric surfaces.
   * @details Only the name, charge number and initial data are used. Empty unless the subclass fills it.
   */
  Vector<RefCountedPtr<CdrSpecies>> m_surfaceSpecies;

  /**
   * @brief List of solid species, transported inside dielectrics.
   * @details Only the name, charge number, mobile and diffusive flags and initial data are used. Empty unless the
   * subclass fills it.
   */
  Vector<RefCountedPtr<CdrSpecies>> m_solidSpecies;

  /**
   * @brief An internal integer describing which species is the "ionizing" species.
   * @details This is used by the particle reconciliation routine when only placing secondary particles
   * in the downstream region of the primary particles.
   */
  int m_downstreamSpecies;

  /**
   * @brief Maximum new number of particles generated by the chemistry advance
   */
  int m_maxNewParticles;

  /**
   * @brief Maximum new number of photons generated by the chemistry advance
   */
  int m_maxNewPhotons;

  /**
   * @brief Solver setting for the Cao et. al algorithm.
   * @details Determines critical reactions. A reaction is critical if it is m_Ncrit firings away from depleting a
   * reactant.
   */
  int m_Ncrit;

  /**
   * @brief Solver setting for the Cao et. al algorithm.
   * @details Maximum number of SSA steps to run when switching into SSA-based advancement for non-critical reactions.
   */
  int m_NSSA;

  /**
   * @brief Maximum number of iterations for implicit KMC-leaping algorithms
   */
  int m_maxIter;

  /**
   * @brief Solver setting for the Cao et. al. algorithm.
   * @details Equal to the maximum permitted change in the relative propensity for non-critical reactions
   */
  Real m_SSAlim;

  /**
   * @brief Solver setting for the Cao et. al. algorithm.
   * @details Equal to the maximum permitted change in the relative propensity for non-critical reactions
   */
  Real m_eps;

  /**
   * @brief Exit tolerance for implicit KMC-leaping algorithms
   */
  Real m_exitTol;

  /**
   * @brief Define method -- defines all the internal machinery
   */
  inline void
  define() noexcept;

  /**
   * @brief Build internal representation of how we distinguish the Ito and CDR solvers
   * @note This should ALWAYS be called after initializing the species since ItoKMCStepper will rely on it.
   */
  inline void
  defineSpeciesMap() noexcept;

  /**
   * @brief Define pathways for photo-reactions
   */
  inline void
  definePhotoPathways() noexcept;

  /**
   * @brief Parse the maximum number of particles generated per cell
   */
  inline void
  parsePPC() noexcept;

  /**
   * @brief Parse the maximum number of particles generated per cell
   */
  inline void
  parseDebug() noexcept;

  /**
   * @brief Parse reaction algorithm
   */
  inline void
  parseAlgorithm() noexcept;

  /**
   * @brief Update reaction rates
   * @param[out] a_kmcReactions Reaction rates to be set.
   * @param[in] a_E       Electric field
   * @param[in] a_pos     Physical position
   * @param[in] a_numParticles Number of reactive particles in the cell, per plasma species.
   * @param[in] a_phi     Plasma species densities
   * @param[in] a_gradPhi Density gradients for plasma species.
   * @param[in] a_dt      Time step
   * @param[in] a_dx      Grid resolution in each direction
   * @param[in] a_kappa   Cut-cell volume fraction
   * @note Must be implemented by the user.
   */
  virtual void
  updateReactionRates(std::vector<std::shared_ptr<const KMCReaction>>& a_kmcReactions,
                      const RealVect                                   a_E,
                      const RealVect                                   a_pos,
                      const Vector<FPR>&                               a_numParticles,
                      const Vector<Real>&                              a_phi,
                      const Vector<RealVect>&                          a_gradPhi,
                      const Real                                       a_dt,
                      const RealVect&                                  a_dx,
                      const Real                                       a_kappa) const noexcept = 0;

  /**
   * @brief Remove particles from the input list.
   * @details This will remove weight from the input particles if we can. Otherwise we remove full particles.
   * @param[in,out] a_particles   List of (super-)particles to remove from.
   * @param[in]    a_numToRemove Number of physical particles to remove from the input list
   */
  inline void
  removeParticles(ParticleSoA<ItoParticle>& a_particles, const long long a_numToRemove) const;

  /**
   * @brief Draw a position for a particle created by the reaction network in a grid cell.
   * @details The single implementation of ParticlePlacement, shared by the Ito and CDR products. The caller supplies
   * the sampled parent (Parent) and the downstream region (Downstream); either may be flagged absent, in which case
   * that mode falls back to a uniformly random position within the cell.
   * @param[in] a_hasParent           True if a_parentPos holds a usable parent position.
   * @param[in] a_hasDownstream       True if the downstream region below is defined.
   * @param[in] a_parentPos           Position of the sampled parent particle. Only read for ParticlePlacement::Parent.
   * @param[in] a_upstreamPos         Upstream position within the cell, in unit coordinates.
   * @param[in] a_upstreamLo          Lower corner of the downstream region, in unit coordinates.
   * @param[in] a_upstreamHi          Upper corner of the downstream region, in unit coordinates.
   * @param[in] a_downstreamDirection Normalized drift direction of the downstream species.
   * @param[in] a_cellPos             Cell center position
   * @param[in] a_centroidPos         Cell centroid position
   * @param[in] a_lo                  Lower corner of the valid region of the cell, in unit coordinates
   * @param[in] a_hi                  Upper corner of the valid region of the cell, in unit coordinates
   * @param[in] a_bndryCentroid       Cut-cell boundary centroid
   * @param[in] a_bndryNormal         Cut-cell normal (pointing into the domain)
   * @param[in] a_dx                  Grid resolution in each direction
   * @param[in] a_kappa               Cut-cell volume fraction
   * @return Physical position for the new particle.
   */
  inline RealVect
  drawNewParticlePosition(const bool      a_hasParent,
                          const bool      a_hasDownstream,
                          const RealVect  a_parentPos,
                          const RealVect  a_upstreamPos,
                          const RealVect  a_upstreamLo,
                          const RealVect  a_upstreamHi,
                          const RealVect  a_downstreamDirection,
                          const RealVect  a_cellPos,
                          const RealVect  a_centroidPos,
                          const RealVect  a_lo,
                          const RealVect  a_hi,
                          const RealVect  a_bndryCentroid,
                          const RealVect  a_bndryNormal,
                          const RealVect& a_dx,
                          const Real      a_kappa) const noexcept;

  /**
   * @brief Draw the position of a parent particle, with probability proportional to particle weight.
   * @details Used by ParticlePlacement::Parent. The caller passes the running weight sum, built by
   * buildParentWeights(), so that a draw is a binary search rather than another walk over the cell's particles.
   * @param[out] a_pos               Position of the drawn parent.
   * @param[in]  a_particles         Candidate parents.
   * @param[in]  a_cumulativeWeights Running weight sum of the eligible leading entries of a_particles.
   * @return True if a parent was drawn, false if there was nothing to draw from.
   */
  inline bool
  sampleParentPosition(RealVect&                       a_pos,
                       const ParticleSoA<ItoParticle>& a_particles,
                       const std::vector<Real>&        a_cumulativeWeights) const noexcept;

  /**
   * @brief Build the running weight sum that sampleParentPosition() draws from.
   * @details Only the leading a_numEligible entries are eligible parents: the reconciliation appends to the same
   * container, and a freshly created particle must not become a parent for its siblings.
   * @param[out] a_cumulativeWeights Receives one running sum per eligible particle; cleared first.
   * @param[in]  a_particles         Candidate parents.
   * @param[in]  a_numEligible       Number of leading entries of a_particles that may be drawn.
   */
  inline void
  buildParentWeights(std::vector<Real>&              a_cumulativeWeights,
                     const ParticleSoA<ItoParticle>& a_particles,
                     const std::size_t               a_numEligible) const noexcept;

  /**
   * @brief Compute the upstream position in a grid cell. Returns false if an upstream position was undefinable.
   * @details This routine will compute the position of the "most upstream" particle in the input list.
   * For all particles we assume that they advect in the direction of Z*E, where Z is the charge number.
   * This routine also computes the minimum bounding box (in unit coordinates) that encloses the downstreamn
   * region within the grid cell.
   * @param[out] a_pos Upstream position.
   * @param[out] a_lo  Minimum coordinate of the downstream region (relative to the unit cell)
   * @param[out] a_hi  Maximum coordinate of the downstream region (relative to the unit cell)
   * @param[in] a_Z Particle charge number
   * @param[in] a_particles Particles where we look for an upstream position.
   * @param[in] a_electricField Electric field vector
   * @param[in] a_cellPos Physical location of the cell center
   * @param[in] a_dx Grid resolution in each direction
   *         @return Computed upstream position
   */
  inline bool
  computeUpstreamPosition(RealVect&                       a_pos,
                          RealVect&                       a_lo,
                          RealVect&                       a_hi,
                          const int&                      a_Z,
                          const ParticleSoA<ItoParticle>& a_particles,
                          const RealVect&                 a_electricField,
                          const RealVect&                 a_cellPos,
                          const RealVect&                 a_dx) const noexcept;

  /**
   * @brief No diffusion function for a particle
   * @param[in] a_particle Particle to diffuse
   * @param[in] a_dt Time step
   * @return Returns the zero vector.
   */
  inline RealVect
  noDiffusion(const ItoParticle& a_particle, const Real a_dt) const noexcept;

  /**
   * @brief Isotropic diffusion function for a particle
   * @details This is the stochastic hop alone; it carries no drift. In particular it does not contain the
   * grad(D) correction that makes the Ito update transport v*n - D*grad(n) rather than v*n - grad(D*n) -- that
   * term is deterministic and is added to the particle displacement by the time stepper.
   * @param[in] a_particle Particle to diffuse
   * @param[in] a_dt Time step
   * @return Returns sqrt(2 * D * a_dt) * N(0,1), where N(0,1) is a normal distribution
   */
  inline RealVect
  isotropicDiffusion(const ItoParticle& a_particle, const Real a_dt) const noexcept;

  /**
   * @brief Quasi-isotropic diffusion function for a particle which does not permit backward diffusion.
   * @param[in] a_particle Particle to diffuse
   * @param[in] a_dt Time step
   * @return Same as isotropic diffusion, but ensures that the particle cannot diffuse backward
   */
  inline RealVect
  forwardIsotropicDiffusion(const ItoParticle& a_particle, const Real a_dt) const noexcept;
};
} // namespace ItoKMC
} // namespace Physics

#include <CD_NamespaceFooter.H>

#include <CD_ItoKMCPhysicsImplem.H>

#endif
