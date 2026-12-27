/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_ItoKMCJSON.H
 * @brief  Declaration of a ItoKMC plasma model which reads reactions from a JSON file.
 * @author Robert Marskar
 */

#ifndef CD_ITOKMCJSON_H
#define CD_ITOKMCJSON_H

// Std includes
#include <array>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

// Third-party includes
#include <nlohmann/json.hpp>

// Our includes
#include <CD_ItoKMCBackgroundSpecies.H>
#include <CD_ItoKMCPhysics.H>
#include <CD_LookupTable.H>
#include <CD_NamespaceHeader.H>

namespace Physics {
namespace ItoKMC {

/**
 * @brief Implementation of ItoKMCPhysics which parses input data from a JSON file
 */
class ItoKMCJSON : public ItoKMCPhysics
{
public:
  /**
   * @brief Function alias for e.g. initial data.
   * @param[in] a_position Physical coordinates
   * @param[in] a_time     Time
   */
  using FunctionXt = std::function<Real(const RealVect& a_position, const Real a_time)>;

  /**
   * @brief Function for encapsulating operations f = f(E,N).
   * field in Townsend units
   * @param[in] a_E Electric field in SI units.
   * @param[in] a_N Neutral density.
   * @return Returns f = f(E,N).
   * @note a_E is in SI units and the neutral density is in m^-3.
   */
  using FunctionEN = std::function<Real(const Real a_E, const Real a_N)>;

  /**
   * @brief Function for encapsulating a function f = f(x) where x is the physical coordinates
   * @param[in] a_position Physical coordinates
   * @return Returns f(x)
   */
  using FunctionX = std::function<Real(const RealVect& a_position)>;

  /**
   * @brief Function for encapsulating a function f = f(E, x) where E is the electric field at physical coordinates x.
   * @param[in] E Electric field magnitude in SI units.
   * @param[in] x Physical coordinates
   */
  using FunctionEX = std::function<Real(const Real E, const RealVect& x)>;

  /**
   * @brief Function for encapsulating a function f = f(E, V, x) where E is the electric field at physical coordinates
   * x, and V is a grid cell volume.
   * @param[in] E Electric field magnitude in SI units.
   * @param[in] V Volume
   * @param[in] dx Grid resolution in each direction
   * @param[in] dt Time step
   * @param[in] x Physical coordinate
   * @param[in] numParticles Number of reactive particles in the cell, per plasma species.
   */
  using FunctionEVXTP = std::function<Real(const Real         E,
                                           const Real         V,
                                           const RealVect&    dx,
                                           const Real         dt,
                                           const RealVect&    x,
                                           const Vector<FPR>& numParticles)>;

  /**
   * @brief Function alias for f = f(N) where N is the number of reactive particles in the cell, per plasma species.
   * @param[in] numParticles Number of reactive particles in the cell, per plasma species.
   */
  using FunctionN = std::function<Real(const Vector<FPR>& numParticles)>;

  /**
   * @brief Function for encapsulating a function f = f(T) where T is the temperature of some species
   * @param[in] a_T Some temperature.
   */
  using FunctionT = std::function<Real(const Real a_T)>;

  /**
   * @brief Function for encapsulating a function f = f(T1, T2) where T1/T2 are temperatures of two species.
   * @param[in] a_T1 Some species temperature.
   * @param[in] a_T2 Some other species temperature.
   */
  using FunctionTT = std::function<Real(const Real a_T1, const Real a_T2)>;

  /**
   * @brief Default constructor. Reads the chemistry from the chemistry file.
   */
  ItoKMCJSON();

  /**
   * @brief Constructor with the chemistry given inline instead of read from the chemistry file.
   * @param[in] a_chemistry The chemistry, in the format of the chemistry file.
   */
  explicit ItoKMCJSON(const nlohmann::json& a_chemistry);

  /**
   * @brief Destructor
   */
  virtual ~ItoKMCJSON() noexcept;

  /**
   * @brief The options of the plasma model.
   * @return The options.
   */
  static const Options&
  options();

  /**
   * @brief Parse run-time options
   */
  virtual void
  parseRuntimeOptions() noexcept override;

  /**
   * @brief Give the physics the material names of the geometry's electrodes and dielectrics.
   * @details Checks every material the chemistry file names against them: the material must exist and be of the kind
   * the entry is for, and no material may be called 'electrode', 'dielectric' or 'domain'. Each material then gets
   * its own emission reactions, surface reactions and field emission: the entries without 'surface' for its kind,
   * and the entries that name it, in the order of the chemistry file. Entries add up; none replaces another.
   * @param[in] a_electrodeMaterials  Material name of each electrode, in the geometry's order.
   * @param[in] a_dielectricMaterials Material name of each dielectric, in the geometry's order.
   */
  virtual void
  defineMaterials(const Vector<std::string>& a_electrodeMaterials,
                  const Vector<std::string>& a_dielectricMaterials) noexcept override;

  /**
   * @brief Get the neutral density at a position in space
   * @param[in] a_pos Physical position
   * @return Neutral density
   */
  virtual Real
  getNeutralDensity(const RealVect& a_pos) const noexcept override;

  /**
   * @brief Compute Townsend ionization coefficient.
   * @param[in] a_E   Electric field magnitude in SI units.
   * @param[in] a_pos Physical coordinates.
   * @return Townsend ionization coefficient @f$ \alpha @f$ in m^-1.
   */
  virtual Real
  computeAlpha(const Real a_E, const RealVect& a_pos) const noexcept override;

  /**
   * @brief Compute Townsend attachment coefficient.
   * @param[in] a_E   Electric field magnitude in SI units.
   * @param[in] a_pos Physical coordinates.
   * @return Townsend attachment coefficient @f$ \eta @f$ in m^-1.
   */
  virtual Real
  computeEta(const Real a_E, const RealVect& a_pos) const noexcept override;

  /**
   * @brief Get plot variable names.
   * @return Vector of name strings for extra diagnostic plot variables.
   */
  virtual Vector<std::string>
  getPlotVariableNames() const noexcept override;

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
                   const Real              a_kappa) const noexcept override;

  /**
   * @brief Get number of extra diagnostic plot variables.
   * @return Number of extra plot variables contributed by this physics model.
   */
  virtual int
  getNumberOfPlotVariables() const noexcept override;

  /**
   * @brief Return true if the physics model requires species density gradients.
   * @return True if density gradients must be computed and passed to updateReactionRates().
   */
  virtual bool
  needGradients() const noexcept override;

  /**
   * @brief Return true if any reaction's gradient correction names this plasma species.
   * @details The gradient corrections parsed out of the chemistry file already carry the species they
   * apply to, so the answer is exact rather than the base class's blanket yes.
   * @param[in] a_plasmaIndex Plasma species index (Ito species first, then CDR species).
   * @return True if this species' gradient is read by at least one reaction.
   */
  virtual bool
  needGradient(const int a_plasmaIndex) const noexcept override;

  /**
   * @brief Return true if field emission is specified on electrodes or dielectrics, or if surface species have
   * first-order surface reactions.
   * @details These are the EB emission processes in this model that do not need a primary particle or photon.
   * @return True if the EB emission pass must run even when no primaries reached the EB.
   */
  virtual bool
  emitsWithoutPrimariesEB() const noexcept override;

  /**
   * @brief Return true if field emission is specified on any domain face.
   * @return True if the domain emission pass must run even when no primaries left the domain.
   */
  virtual bool
  emitsWithoutPrimariesDomain() const noexcept override;

  /**
   * @brief Compute the Ito solver mobilities.
   * @details Fills the caller's buffer; an immobile species carries a constant-zero function and so fills
   * its own slot without a table lookup.
   * @param[out] a_mobilities Non-negative mobility coefficient for every plasma species. Resized here.
   * @param[in]  a_time       Time.
   * @param[in]  a_pos        Physical position.
   * @param[in]  a_E          Electric field vector.
   */
  virtual void
  computeMobilities(Vector<Real>&   a_mobilities,
                    const Real      a_time,
                    const RealVect& a_pos,
                    const RealVect& a_E) const noexcept override;

  /**
   * @brief Compute the Ito solver diffusion coefficients.
   * @details Fills the caller's buffer; a non-diffusive species carries a constant-zero function and so
   * fills its own slot without a table lookup.
   * @param[out] a_diffusionCoefficients Non-negative diffusion coefficient for every plasma species.
   *                                     Resized here.
   * @param[in]  a_time                  Time.
   * @param[in]  a_pos                   Physical position.
   * @param[in]  a_E                     Electric field vector.
   */
  virtual void
  computeDiffusionCoefficients(Vector<Real>&   a_diffusionCoefficients,
                               const Real      a_time,
                               const RealVect& a_pos,
                               const RealVect& a_E) const noexcept override;

  /**
   * @brief Compute the mobilities of the solid species.
   * @param[out] a_mobilities Non-negative mobility for every solid species. Resized here.
   * @param[in]  a_time       Time.
   * @param[in]  a_pos        Physical position.
   * @param[in]  a_E          Electric field vector inside the dielectric.
   */
  virtual void
  computeSolidMobilities(Vector<Real>&   a_mobilities,
                         const Real      a_time,
                         const RealVect& a_pos,
                         const RealVect& a_E) const noexcept override;

  /**
   * @brief Compute the diffusion coefficients of the solid species.
   * @param[out] a_diffusionCoefficients Non-negative diffusion coefficient for every solid species. Resized here.
   * @param[in]  a_time                  Time.
   * @param[in]  a_pos                   Physical position.
   * @param[in]  a_E                     Electric field vector inside the dielectric.
   */
  virtual void
  computeSolidDiffusionCoefficients(Vector<Real>&   a_diffusionCoefficients,
                                    const Real      a_time,
                                    const RealVect& a_pos,
                                    const RealVect& a_E) const noexcept override;

  /**
   * @brief Get the domain boundary condition of a solid species, from its 'domain bc' entry.
   * @param[in] a_species Solid species index.
   * @param[in] a_dir     Coordinate direction normal to the domain face.
   * @param[in] a_side    Low or high side of the domain.
   * @return The boundary condition given for this side, or outflow if none was given.
   */
  virtual CdrDomainBC::BcType
  getSolidDomainBc(const int a_species, const int a_dir, const Side::LoHiSide a_side) const noexcept override;

  /**
   * @brief Exchange charge between the surface species and the solid species through a dielectric surface.
   * @details The surface species are first converted to whole numbers of surface particles in the cut cell, as in
   * surfaceEmissionEB(), and the solid injection reactions of the 'surface reactions' fire on them: each one with
   * probability 1 - exp(-K dt) where K is the sum of the rates of its injection reactions, split over the reactions in
   * proportion to the rates. Then the arriving solid species become the surface products of their arrival reaction.
   * A solid species without an arrival reaction is not assigned to any surface species.
   * @param[out] a_surfaceDensityChange Change in the areal density (1/m^2) of each surface species.
   * @param[out] a_solidInjection       Areal density (1/m^2) of each solid species injected into the dielectric.
   * @param[in]  a_surfaceDensities     Areal density (1/m^2) of each surface species in this cut cell.
   * @param[in]  a_solidArrival         Areal density (1/m^2) of each solid species that arrived at the surface.
   * @param[in]  a_E                    Electric field on the gas side.
   * @param[in]  a_physicalCellCenter   Physical position of the cell center.
   * @param[in]  a_bndryNormal          Gas-side cut-cell normal vector.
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
                         const int           a_matIndex) const noexcept override;

  /**
   * @brief Resolve secondary emission at the EB.
   * @details Calls surfaceEmissionEB() with an empty surface and discards the change in the surface species
   * densities.
   * @param[out] a_secondaryParticles Outgoing plasma species particles.
   * @param[out] a_secondaryCDRFluxes Outgoing plasma species CDR fluxes
   * @param[out] a_secondaryPhotons   Photons injected through the EB
   * @param[in]  a_primaryParticles   Particles that left the computational domain through the EB
   * @param[in]  a_primaryCDRFluxes   CDR fluxes leaving the computational domain through the EB
   * @param[in]  a_primaryPhotons     Photons that left the computational domain through the EB
   * @param[in]  a_cellCenter         Physical position of the cell center.
   * @param[in]  a_cellCentroid       Cell centroid relative to the cell center (not multiplied by dx)
   * @param[in]  a_bndryCentroid      EB face centroid relative to the cell center (not multiplied by dx)
   * @param[in]  a_bndryNormal        Cut-cell normal vector.
   * @param[in]  a_bndryArea          Cut-cell boundary area - not multiplied by dx (2D) or dx^2 (3D)
   * @param[in]  a_dx                 Grid resolution on this level in each direction.
   * @param[in]  a_dt                 Time step
   * @param[in]  a_isDielectric       Dielectric or electrode.
   * @param[in]  a_matIndex           Material index (taken from computationalGeometry)
   *         @param[in] a_E E
   */
  virtual void
  secondaryEmissionEB(Vector<ParticleSoA<ItoParticle>>&       a_secondaryParticles,
                      Vector<Real>&                           a_secondaryCDRFluxes,
                      Vector<ParticleSoA<Photon>>&            a_secondaryPhotons,
                      const Vector<ParticleSoA<ItoParticle>>& a_primaryParticles,
                      const Vector<Real>&                     a_primaryCDRFluxes,
                      const Vector<ParticleSoA<Photon>>&      a_primaryPhotons,
                      const RealVect&                         a_E,
                      const RealVect&                         a_cellCenter,
                      const RealVect&                         a_cellCentroid,
                      const RealVect&                         a_bndryCentroid,
                      const RealVect&                         a_bndryNormal,
                      const Real                              a_bndryArea,
                      const RealVect&                         a_dx,
                      const Real                              a_dt,
                      const bool                              a_isDielectric,
                      const int                               a_matIndex) const noexcept override;

  /**
   * @brief Resolve secondary emission and surface species kinetics at the EB.
   * @details On dielectrics, the surface species densities are converted to whole numbers of surface particles in
   * the cut cell, floor(n*A) with A the physical boundary area, and the 'dielectric emission' reactions consume and
   * produce surface particles alongside the gas secondaries. A pathway with surface reactants fires at most as many
   * times as those reactants allow; the primaries are absorbed either way. A pathway with surface reactants or
   * products only fires if all its plasma products can be released, i.e. if the field pushes them away from the
   * surface. After the impact reactions, the first-order 'surface reactions' fire on the remaining surface
   * particles, each one with probability 1 - exp(-K dt) where K is the sum of the rates of its reactions, and the
   * reaction is chosen in proportion to the rates. On electrodes, and in cut cells with zero boundary area, the
   * surface species do not change.
   * @param[out] a_secondaryParticles   Outgoing plasma species particles.
   * @param[out] a_secondaryCDRFluxes   Outgoing plasma species CDR fluxes
   * @param[out] a_secondaryPhotons     Photons injected through the EB
   * @param[out] a_surfaceDensityChange Change in the areal density (1/m^2) of each surface species.
   * @param[in]  a_primaryParticles     Particles that left the computational domain through the EB
   * @param[in]  a_primaryCDRFluxes     CDR fluxes leaving the computational domain through the EB
   * @param[in]  a_primaryPhotons       Photons that left the computational domain through the EB
   * @param[in]  a_surfaceDensities     Areal density (1/m^2) of each surface species.
   * @param[in]  a_E                    Electric field.
   * @param[in]  a_cellCenter           Physical position of the cell center.
   * @param[in]  a_cellCentroid         Cell centroid relative to the cell center (not multiplied by dx)
   * @param[in]  a_bndryCentroid        EB face centroid relative to the cell center (not multiplied by dx)
   * @param[in]  a_bndryNormal          Cut-cell normal vector.
   * @param[in]  a_bndryArea            Cut-cell boundary area - not multiplied by dx (2D) or dx^2 (3D)
   * @param[in]  a_dx                   Grid resolution on this level in each direction.
   * @param[in]  a_dt                   Time step
   * @param[in]  a_isDielectric         Dielectric or electrode.
   * @param[in]  a_matIndex             Material index (taken from computationalGeometry)
   */
  virtual void
  surfaceEmissionEB(Vector<ParticleSoA<ItoParticle>>&       a_secondaryParticles,
                    Vector<Real>&                           a_secondaryCDRFluxes,
                    Vector<ParticleSoA<Photon>>&            a_secondaryPhotons,
                    Vector<Real>&                           a_surfaceDensityChange,
                    const Vector<ParticleSoA<ItoParticle>>& a_primaryParticles,
                    const Vector<Real>&                     a_primaryCDRFluxes,
                    const Vector<ParticleSoA<Photon>>&      a_primaryPhotons,
                    const Vector<Real>&                     a_surfaceDensities,
                    const RealVect&                         a_E,
                    const RealVect&                         a_cellCenter,
                    const RealVect&                         a_cellCentroid,
                    const RealVect&                         a_bndryCentroid,
                    const RealVect&                         a_bndryNormal,
                    const Real                              a_bndryArea,
                    const RealVect&                         a_dx,
                    const Real                              a_dt,
                    const bool                              a_isDielectric,
                    const int                               a_matIndex) const noexcept override;

  /**
   * @brief Resolve secondary emission on one face of the computational domain.
   * @details Applies the 'domain emission' reactions and the 'domain' field emission specified for this face.
   * Secondaries are released uniformly in the boundary cell, or in the gas part of it if the EB cuts the cell.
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
                          const Real                              a_dt) const noexcept override;

protected:
  /**
   * @brief The options of the physics block.
   * @return The options.
   */
  const Options&
  physicsOptions() const override;
  /**
   * @brief Verbose or not
   */
  bool m_verbose;

  /**
   * @brief Floor on the cut-cell volume fraction in the reaction volume of the higher-order propensities.
   * @details The reaction volume is the cell volume times max(kappa, m_minReactionKappa). A value of 1 uses the whole
   * Cartesian cell.
   */
  Real m_minReactionKappa;

  /**
   * @brief Plot gas pressure, density, and temperature
   */
  bool m_plotGas;

  /**
   * @brief Plot Townsend ionization coefficient
   */
  bool m_plotAlpha;

  /**
   * @brief Plot Townsend attachment coefficient
   */
  bool m_plotEta;

  /**
   * @brief A flag for skipping reactions completely.
   */
  bool m_skipReactions;

  /**
   * @brief Preview rates or not
   */
  bool m_previewRates;

  /**
   * @brief Abort (true) or warn (false) when a JSON object contains a key that the parser does not read.
   * @details Set by ItoKMCJSON.unknown_keys.
   */
  bool m_abortOnUnknownKeys;

  /**
   * @brief Total number of plasma species
   */
  int m_numPlasmaSpecies;

  /**
   * @brief Total number of photon species
   */
  int m_numPhotonSpecies;

  /**
   * @brief Nohmanns implementation of JSON files
   */
  nlohmann::json m_json;

  /**
   * @brief Input JSON file name
   */
  std::string m_jsonFile;

  /**
   * @brief All species that have been defined.
   * @details Only used to make sure we're not doubly defining some species
   */
  std::set<std::string> m_allSpecies;

  /**
   * @brief Map of string-int identifiers for background species
   */
  std::map<std::string, int> m_backgroundSpeciesMap;

  /**
   * @brief Map of int-string identifiers for background species
   */
  std::map<int, std::string> m_backgroundSpeciesMapInverse;

  /**
   * @brief Map of background species.
   * @details Built in initialization order but can look up arbitrary species name but using the maps.
   */
  std::vector<ItoKMCBackgroundSpecies> m_backgroundSpecies;

  /**
   * @brief Plot background species or not
   * @details Built in initialization order but can look up arbitrary species name but using the maps.
   */
  std::vector<bool> m_backgroundSpeciesPlot;

  /**
   * @brief Map for identifying a species name with a solver type
   */
  std::map<std::string, SpeciesType> m_plasmaSpeciesTypes;

  /**
   * @brief Map for indexing from an ID to an Ito solver index
   */
  std::map<std::string, int> m_itoSpeciesMap;

  /**
   * @brief Map for indexing from an ID to an Ito solver index
   */
  std::map<std::string, int> m_cdrSpeciesMap;

  /**
   * @brief Map for indexing a plasma species name to a global index in the solver vectors
   */
  std::map<std::string, int> m_plasmaIndexMap;

  /**
   * @brief Map for indexing a photon species name to a global index in the solver vectors
   */
  std::map<std::string, int> m_photonIndexMap;

  /**
   * @brief Mobilities for the various species
   */
  std::vector<FunctionEX> m_mobilityFunctions;

  /**
   * @brief Diffusion coefficients for the various species
   */
  std::vector<FunctionEX> m_diffusionCoefficients;

  /**
   * @brief Plasma species temperatures
   */
  std::vector<FunctionEX> m_plasmaTemperatures;

  /**
   * @brief Mobilities of the solid species
   */
  std::vector<FunctionEX> m_solidMobilities;

  /**
   * @brief Diffusion coefficients of the solid species
   */
  std::vector<FunctionEX> m_solidDiffusionCoefficients;

  /**
   * @brief Domain boundary conditions of the solid species, one per domain face in the order x.lo, x.hi, y.lo, ...
   */
  std::vector<std::array<CdrDomainBC::BcType, 2 * SpaceDim>> m_solidDomainBcs;

  /**
   * @brief Function-based plasma reaction rates. Same index as the actual reactions.
   */
  std::vector<FunctionEVXTP> m_kmcReactionRates;

  /**
   * @brief Function-based plasma reaction rates as if they appeared in the reaction rate equation. Same index as actual
   * reactions.
   * @details If S = k * n_1 * n_2 * n_3 where n_1, n_2, n_3 is any species, then this contains 'k'.
   */
  std::vector<FunctionEX> m_fluidRates;

  /**
   * @brief List of background species involved in a reaction
   */
  std::vector<std::list<size_t>> m_plasmaReactionBackgroundReactants;

  /**
   * @brief List of plasma species on the left-hand side of a reaction.
   */
  std::vector<std::list<size_t>> m_plasmaReactionPlasmaReactants;

  /**
   * @brief List of plasma species on the right-hand side of a reaction.
   */
  std::vector<std::list<size_t>> m_plasmaReactionPlasmaProducts;

  /**
   * @brief List of photon species on the right-hand side of a reaction.
   */
  std::vector<std::list<size_t>> m_plasmaReactionPhotonProducts;

  /**
   * @brief Whether or not a reaction uses a gradient correction for the rate (Soloviev et. al. paper)
   */
  std::vector<std::pair<bool, std::string>> m_kmcReactionGradientCorrections;

  /**
   * @brief Map of reactions that will be plotted.
   */
  std::vector<std::pair<bool, std::string>> m_kmcReactionRatePlots;

  /**
   * @brief Map of reactions that will be plotted.
   */
  std::map<int, std::pair<bool, int>> m_plasmaReactionSolovievCorrection;

  /**
   * @brief Flag if the user wants to compute the alpha coefficient from the reactions
   */
  std::pair<bool, std::string> m_autoAlpha;

  /**
   * @brief Flag if the user wants to compute the alpha coefficient from the reactions
   */
  std::pair<bool, std::string> m_autoEta;

  /**
   * @brief List of dielectric field emission reactions.
   */
  std::vector<std::pair<int, FunctionEN>> m_dielectricFieldEmission;

  /**
   * @brief List of electrode field emission reactions.
   */
  std::vector<std::pair<int, FunctionEN>> m_electrodeFieldEmission;

  /**
   * @brief Field emission reactions on the domain faces.
   * @details Indexed by 2*dir + side, with the low side first.
   */
  std::array<std::vector<std::pair<int, FunctionEN>>, 2 * SpaceDim> m_domainFieldEmission;

  /**
   * @brief Every field emission reaction on an electrode or dielectric, in the order of the chemistry file.
   * @details Each with the 'surface' it was given: 'electrode', 'dielectric', or a material name.
   */
  std::vector<std::pair<std::string, std::pair<int, FunctionEN>>> m_fieldEmissions;

  /**
   * @brief Every material the chemistry file names, as (material, kind, entry).
   * @details The kind is 'electrode' or 'dielectric' for entries that are only for that kind, and empty for field
   * emission, which takes either. defineMaterials() checks them against the geometry.
   */
  std::vector<std::tuple<std::string, std::string, std::string>> m_materialReferences;

  /**
   * @brief The emission reactions of each electrode, in the geometry's order. Built by defineMaterials().
   */
  std::vector<ItoKMCSurfaceReactionSet> m_electrodeSurfaceReactions;

  /**
   * @brief The emission and surface reactions of each dielectric, in the geometry's order. Built by
   * defineMaterials().
   */
  std::vector<ItoKMCSurfaceReactionSet> m_dielectricSurfaceReactions;

  /**
   * @brief The field emission of each electrode, in the geometry's order. Built by defineMaterials().
   */
  std::vector<std::vector<std::pair<int, FunctionEN>>> m_electrodeMaterialFieldEmission;

  /**
   * @brief The field emission of each dielectric, in the geometry's order. Built by defineMaterials().
   */
  std::vector<std::vector<std::pair<int, FunctionEN>>> m_dielectricMaterialFieldEmission;

  /**
   * @brief Whether defineMaterials() has run.
   */
  bool m_materialsDefined = false;

  /**
   * @brief Townsend ionization coefficient. Defined during parseAlpha
   */
  FunctionEX m_alpha;

  /**
   * @brief Townsend attachment coefficient. Defined during parseEta
   */
  FunctionEX m_eta;

  /**
   * @brief Background gas pressure
   */
  FunctionX m_gasPressure;

  /**
   * @brief Background gas temperature
   */
  FunctionX m_gasTemperature;

  /**
   * @brief Background gas number density
   */
  FunctionX m_gasNumberDensity;

  /**
   * @brief Trim a string. This removes whitespace before/after
   * @param[in] a_string String to be trimmed
   *         @return Return value
   */
  virtual std::string
  trim(const std::string& a_string) const noexcept;

  /**
   * @brief Read the chemistry from the chemistry file.
   */
  virtual void
  parseJSON();

  /**
   * @brief Check the top-level keys of the chemistry.
   */
  void
  checkJSON();

  /**
   * @brief Set up species, transport data and reactions from the chemistry.
   */
  void
  parseChemistry();

  /**
   * @brief Parse chattiness
   */
  virtual void
  parseVerbose() noexcept;

  /**
   * @brief Parse the floor on the volume fraction used in the reaction volume.
   */
  virtual void
  parseReactionVolume() noexcept;

  /**
   * @brief Throw a parser error
   * @param[in] a_error Error code.
   */
  virtual void
  throwParserError(const std::string& a_error) const noexcept;

  /**
   * @brief Stop with a parser error if a species name is not letters, digits and underscores, not starting with a
   * digit. Expressions refer to species by name, as in stepper.cdr.N2_plus.phi.
   * @param[in] a_name  Species name.
   * @param[in] a_error Start of the error message.
   */
  virtual void
  checkSpeciesName(const std::string& a_name, const std::string& a_error) const noexcept;

  /**
   * @brief Throw a parser warning
   *         @param[in] a_warning Warning
   */
  virtual void
  throwParserWarning(const std::string& a_warning) const noexcept;

  /**
   * @brief Report every key in a JSON object that the parser does not read.
   * @details Each unknown key goes through throwParserError() or throwParserWarning(), as selected by
   * ItoKMCJSON.unknown_keys. The report names the object, the key, the allowed key it most likely misspells
   * (if any), and all the allowed keys. Values that are not JSON objects are not checked.
   * @param[in] a_object  JSON object to check.
   * @param[in] a_allowed Keys the parser reads from this object.
   * @param[in] a_context Path to the object in the chemistry file, used in the report.
   */
  virtual void
  checkKeys(const nlohmann::json&        a_object,
            const std::set<std::string>& a_allowed,
            const std::string&           a_context) const noexcept;

  /**
   * @brief Get the keys that parseTableEByN() reads from a table entry.
   * @param[in] a_dataID Data identifier passed to parseTableEByN().
   * @return Keys read by parseTableEByN(), plus 'type'.
   */
  virtual std::set<std::string>
  getTableKeys(const std::string& a_dataID) const noexcept;

  /**
   * @brief Check if a file exists
   * @param[in] a_filename File name
   *         @return Return value
   */
  virtual bool
  doesFileExist(const std::string& a_filename) const noexcept;

  /**
   * @brief Return true if species is a background species
   * @param[in] a_name Species name
   *         @return True if background species, false otherwise
   */
  virtual bool
  isBackgroundSpecies(const std::string& a_name) const noexcept;

  /**
   * @brief Return true if species is a plasma species
   * @param[in] a_name Species name
   *         @return True if plasma species, false otherwise
   */
  virtual bool
  isPlasmaSpecies(const std::string& a_name) const noexcept;

  /**
   * @brief Return true if species is a photon species
   * @param[in] a_name Species name
   *         @return True if photon species, false otherwise
   */
  virtual bool
  isPhotonSpecies(const std::string& a_name) const noexcept;

  /**
   * @brief Get the index of a surface species.
   * @param[in] a_name Species name
   * @return Index in m_surfaceSpecies, or -1 if a_name is not a surface species.
   */
  virtual int
  getSurfaceSpeciesIndex(const std::string& a_name) const noexcept;

  /**
   * @brief Get the index of a solid species.
   * @param[in] a_name Species name
   * @return Index in m_solidSpecies, or -1 if a_name is not a solid species.
   */
  virtual int
  getSolidSpeciesIndex(const std::string& a_name) const noexcept;

  /**
   * @brief Stop the run if a reaction that involves surface species does not conserve charge.
   * @param[in] a_chargeIn  Total charge number of the reactants, including the impinging species.
   * @param[in] a_chargeOut Total charge number of the products.
   * @param[in] a_context   Reaction description used in the error.
   */
  virtual void
  checkSurfaceChargeConservation(const int a_chargeIn, const int a_chargeOut, const std::string& a_context) const;

  /**
   * @brief Check if a string contains the wildcard @ and return true if it does
   * @param[in] a_str Input string
   *         @return Return value
   */
  virtual bool
  containsWildcard(const std::string& a_str) const noexcept;

  /**
   * @brief Check if a string contains standard brackets
   * @param[in] a_str Input string
   *         @return Return value
   */
  virtual bool
  containsBracket(const std::string& a_str) const noexcept;

  /**
   * @brief Check if a string contains starts with '(' and ends with ')'
   * @param[in] a_str Input string
   *         @return True if bracketed, false otherwise
   */
  virtual bool
  isBracketed(const std::string& a_str) const noexcept;

  /**
   * @brief Check that molar fraction is one. Throws a warning if it isn't.
   * @param[in] a_position Physical coordinates
   */
  virtual void
  checkMolarFraction(const RealVect& a_position) const noexcept;

  /**
   * @brief Check that a plasma reaction makes sense. I.e. that all species are properly defined and that it conserves
   * charge.
   * @param[in] a_reactants Reactants
   * @param[in] a_products  Reaction products
   * @param[in] a_reaction  Reaction string
   */
  virtual void
  sanctifyPlasmaReaction(const std::vector<std::string>& a_reactants,
                         const std::vector<std::string>& a_products,
                         const std::string&              a_reaction) const noexcept;

  /**
   * @brief Check that a photo-reaction makes sense. I.e. that all species are properly defined and that it conserves
   * charge.
   * @param[in] a_reactants Reactants
   * @param[in] a_products  Reaction products
   * @param[in] a_reaction  Reaction string
   */
  virtual void
  sanctifyPhotoReaction(const std::vector<std::string>& a_reactants,
                        const std::vector<std::string>& a_products,
                        const std::string&              a_reaction) const noexcept;

  /**
   * @brief Initialize gas law.
   */
  virtual void
  initializeGasLaw();

  /**
   * @brief Initialize the background species.
   */
  virtual void
  initializeBackgroundSpecies();

  /**
   * @brief Parse one of the Townsend coefficients.
   * @param[in] a_coeff Which coefficient. Must be "alpha" or "eta"
   */
  virtual void
  initializeTownsendCoefficient(const std::string& a_coeff);

  /**
   * @brief Initialize automatic Townsend coefficient (ionizatino or attachment) from the reaction rates.
   * @param[in] a_coeff Which coefficient. Must be "alpha" or "eta"
   */
  virtual void
  initializeAutomaticTownsend(const std::string& a_coeff);

  /**
   * @brief Simple function for previewing a rate/coefficient defined as a function f = f(E,x)
   * @param[in] a_json JSON entry containing the previewing information.
   * @param[in] a_function Function to be previewed.
   */
  virtual void
  previewFunctionEX(const nlohmann::json& a_json, const FunctionEX& a_function) const;

  /**
   * @brief Print the fluid-representation of the reaction rates.
   */
  virtual void
  printFluidRates() const noexcept;

  /**
   * @brief Initialize the plasma species
   */
  virtual void
  initializePlasmaSpecies();

  /**
   * @brief Parse initial particles
   */
  virtual void
  initializeParticles();

  /**
   * @brief Parse initial densities for CDR and Ito species.
   */
  virtual void
  initializeDensities();

  /**
   * @brief Initialize mobility functions
   */
  virtual void
  initializeMobilities();

  /**
   * @brief Initialize diffusion coefficients
   */
  virtual void
  initializeDiffusionCoefficients();

  /**
   * @brief Initialize the plasma species temperatures
   */
  virtual void
  initializeTemperatures();

  /**
   * @brief Initialize the photon species
   */
  virtual void
  initializePhotonSpecies();

  /**
   * @brief Initialize the surface species from the 'surface species' array.
   */
  virtual void
  initializeSurfaceSpecies();

  /**
   * @brief Initialize the first-order surface species reactions from the 'surface reactions' array.
   * @details An entry with 'surface' applies only to the dielectric material it names; see appliesToMaterial().
   * @param[in]     a_material  Material whose reactions are wanted. Empty for the reactions of every dielectric.
   * @param[in,out] a_reactions Set the reactions are added to.
   * @param[in]     a_report    Record the materials the entries name (see m_materialReferences). True in the
   *                            constructor's pass only.
   */
  virtual void
  initializeSurfaceReactions(const std::string& a_material, ItoKMCSurfaceReactionSet& a_reactions, const bool a_report);

  /**
   * @brief Initialize the solid species from the 'solid species' array.
   * @details Reads the charge number, the constant mobility and diffusion coefficient, the optional initial density
   * and the optional domain boundary conditions of each species.
   */
  virtual void
  initializeSolidSpecies();

  /**
   * @brief Parse a constant transport coefficient of a solid species.
   * @param[in] a_json    The 'mobility' or 'diffusion' object of the species.
   * @param[in] a_context Species and field name used in errors.
   * @return The coefficient, which is not negative.
   */
  virtual Real
  parseSolidCoefficient(const nlohmann::json& a_json, const std::string& a_context) const;

  /**
   * @brief Initialize plasma reactions
   */
  virtual void
  initializePlasmaReactions();

  /**
   * @brief Initialize photo-reactions
   */
  virtual void
  initializePhotoReactions();

  /**
   * @brief Initialize surface reactions
   * @details An entry of 'dielectric emission' or 'electrode emission' with 'surface' applies only to the material it
   * names; see appliesToMaterial().
   * @param[in]     a_surface   Surface type: 'dielectric', 'electrode', or 'domain'.
   * @param[in]     a_material  Material whose reactions are wanted. Empty for the reactions of every material of the
   *                            kind.
   * @param[in,out] a_reactions Set the reactions are added to.
   * @param[in]     a_report    Record the materials the entries name (see m_materialReferences). True in the
   *                            constructor's pass only. Charged species without surface species reactions are warned
   *                            about in that pass if no entry names a material, else in each dielectric material's
   *                            pass.
   */
  virtual void
  initializeSurfaceEmission(const std::string&        a_surface,
                            const std::string&        a_material,
                            ItoKMCSurfaceReactionSet& a_reactions,
                            const bool                a_report);

  /**
   * @brief Whether an entry of the chemistry file applies to a material.
   * @details An entry without 'surface' applies to every material of its kind. An entry with 'surface' names one
   * material and applies to that material only; the kinds 'electrode', 'dielectric' and 'domain' are not material
   * names and stop the run there.
   * @param[in] a_json     The entry.
   * @param[in] a_kind     Kind of surface the entry is for, 'electrode' or 'dielectric'.
   * @param[in] a_material Material asked about. Empty for every material of the kind.
   * @param[in] a_context  Path to the entry in the chemistry file, used in error messages.
   * @param[in] a_report   Record the material the entry names in m_materialReferences.
   * @return True if the entry applies to a_material.
   */
  bool
  appliesToMaterial(const nlohmann::json& a_json,
                    const std::string&    a_kind,
                    const std::string&    a_material,
                    const std::string&    a_context,
                    const bool            a_report);

  /**
   * @brief The emission and surface reactions of a material.
   * @details Before defineMaterials(), and for an index the geometry does not have, the reactions of every material
   * of the kind. Stops the run if the chemistry file names materials and defineMaterials() was not called.
   * @param[in] a_isDielectric Dielectric or electrode.
   * @param[in] a_matIndex     Index of the material among the geometry's dielectrics or electrodes.
   * @return The reactions.
   */
  const ItoKMCSurfaceReactionSet&
  getSurfaceReactions(const bool a_isDielectric, const int a_matIndex) const noexcept;

  /**
   * @brief The field emission of a material.
   * @details Before defineMaterials(), and for an index the geometry does not have, the field emission of every
   * material of the kind. Stops the run if the chemistry file names materials and defineMaterials() was not called.
   * @param[in] a_isDielectric Dielectric or electrode.
   * @param[in] a_matIndex     Index of the material among the geometry's dielectrics or electrodes.
   * @return The field emission reactions, as (Ito species index, current density) pairs.
   */
  const std::vector<std::pair<int, FunctionEN>>&
  getFieldEmission(const bool a_isDielectric, const int a_matIndex) const noexcept;

  /**
   * @brief Parse the 'boundaries' list of a domain emission entry.
   * @details Each entry is a face name such as "x lo" or "y hi". Faces in a direction that this build does not
   * have ("z lo" and "z hi" in 2D) are skipped, so that one chemistry file serves both 2D and 3D.
   * @param[in] a_json    JSON entry containing the 'boundaries' list.
   * @param[in] a_context Path to the entry in the chemistry file, used in error messages.
   * @return The faces, as (direction, side) pairs.
   */
  virtual std::vector<std::pair<int, Side::LoHiSide>>
  parseDomainBoundaries(const nlohmann::json& a_json, const std::string& a_context) const;

  /**
   * @brief Sample the secondaries released by primaries that hit a surface.
   * @details Shared by secondaryEmissionEB() and secondaryEmissionDomain(). Each primary species with a
   * reaction on this surface triggers a multinomial draw over that species' reactions. Charged products are
   * only released if the field pushes them away from the surface: negative products from a cathode, positive
   * products from an anode.
   * @param[in,out] a_secondaryParticles Secondary particles; products are appended.
   * @param[in]     a_plasmaReactions    Surface reactions triggered by plasma species.
   * @param[in]     a_photonReactions    Surface reactions triggered by photon species.
   * @param[in]     a_primaryParticles   Particles that hit the surface.
   * @param[in]     a_primaryPhotons     Photons that hit the surface.
   * @param[in,out] a_surfaceAvailable   Number of surface particles of each surface species that reactions can
   *                                     still consume. Empty where surface species do not take part.
   * @param[in,out] a_surfaceChange      Net number of surface particles of each surface species created.
   *                                     Same size as a_surfaceAvailable.
   * @param[in]     a_releasePosition    Draws a release position for one group of products.
   * @param[in]     a_isCathode          Whether the surface is a cathode.
   */
  virtual void
  sampleSurfaceEmission(Vector<ParticleSoA<ItoParticle>>&               a_secondaryParticles,
                        const std::map<size_t, ItoKMCSurfaceReactions>& a_plasmaReactions,
                        const std::map<size_t, ItoKMCSurfaceReactions>& a_photonReactions,
                        const Vector<ParticleSoA<ItoParticle>>&         a_primaryParticles,
                        const Vector<ParticleSoA<Photon>>&              a_primaryPhotons,
                        std::vector<long long>&                         a_surfaceAvailable,
                        std::vector<long long>&                         a_surfaceChange,
                        const std::function<RealVect()>&                a_releasePosition,
                        const bool                                      a_isCathode) const noexcept;

  /**
   * @brief Sample the first-order surface species reactions over a time step.
   * @details Each surface particle of a species with total rate K reacts with probability 1 - exp(-K dt), drawn
   * as one binomial over the species, and the reacting particles are split over the competing reactions by a
   * multinomial draw weighted by the rates. A reaction whose plasma products the field would push back onto the
   * surface does not fire.
   * @param[in,out] a_secondaryParticles Secondary particles; products are appended.
   * @param[in]     a_surfaceSpeciesReactions The surface species reactions of the material, indexed by surface species.
   * @param[in,out] a_surfaceAvailable   Number of surface particles of each surface species available to react.
   * @param[in,out] a_surfaceChange      Net number of surface particles of each surface species created.
   * @param[in]     a_releasePosition    Draws a release position for one group of products.
   * @param[in]     a_isCathode          Whether the surface is a cathode.
   * @param[in]     a_dt                 Time step.
   */
  virtual void
  sampleSurfaceSpeciesReactions(Vector<ParticleSoA<ItoParticle>>&          a_secondaryParticles,
                                const std::vector<ItoKMCSurfaceReactions>& a_surfaceSpeciesReactions,
                                std::vector<long long>&                    a_surfaceAvailable,
                                std::vector<long long>&                    a_surfaceChange,
                                const std::function<RealVect()>&           a_releasePosition,
                                const bool                                 a_isCathode,
                                const Real                                 a_dt) const noexcept;

  /**
   * @brief Check if the field pushes all the plasma products of a reaction pathway away from the surface.
   * @param[in] a_products  Plasma (Ito) product indices.
   * @param[in] a_isCathode Whether the surface is a cathode.
   * @return True if every charged product would be released: negative products from a cathode, positive
   * products from an anode.
   */
  virtual bool
  canReleaseProducts(const std::list<size_t>& a_products, const bool a_isCathode) const noexcept;

  /**
   * @brief Sample field emission from a cathode surface.
   * @details Shared by secondaryEmissionEB() and secondaryEmissionDomain(). Only negative species are emitted.
   * @param[in,out] a_secondaryParticles Secondary particles; emitted particles are appended.
   * @param[in]     a_fieldEmission      Field emission reactions on this surface.
   * @param[in]     a_E                  Electric field.
   * @param[in]     a_position           Physical position where emitted particles are released.
   * @param[in]     a_area               Physical area of the emitting surface.
   * @param[in]     a_dt                 Time step.
   */
  virtual void
  sampleFieldEmission(Vector<ParticleSoA<ItoParticle>>&              a_secondaryParticles,
                      const std::vector<std::pair<int, FunctionEN>>& a_fieldEmission,
                      const RealVect&                                a_E,
                      const RealVect&                                a_position,
                      const Real                                     a_area,
                      const Real                                     a_dt) const noexcept;

  /**
   * @brief Initialize field emission reactions
   */
  virtual void
  initializeFieldEmission();

  /**
   * @brief Initialize the particle placement algorithm
   */
  virtual void
  initializeParticlePlacement();

  /**
   * @brief Parses a reaction string into reactangs and products
   * @param[out] a_reactants Left-hand side of reaction
   * @param[out] a_products  Right-hand side of reaction
   * @param[in]  a_reaction  Reaction string. Must be in format "a + b + c -> e + f + g".
   */
  virtual void
  parseReactionString(std::vector<std::string>& a_reactants,
                      std::vector<std::string>& a_products,
                      const std::string&        a_reaction) const noexcept;

  /**
   * @brief Turn reactants and products strings into indices
   * @param[out] a_backgroundReactants Background reactant indices
   * @param[out] a_plasmaReactants Plasma reactant indices
   * @param[out] a_photonReactants Photon reactant indices
   * @param[out] a_backgroundProducts Background product indices
   * @param[out] a_plasmaProducts Plasma product indices
   * @param[out] a_photonProducts Photon product indices
   * @param[in]  a_reactants Reactants
   * @param[in]  a_products Products
   */
  virtual void
  getReactionSpecies(std::list<size_t>&              a_backgroundReactants,
                     std::list<size_t>&              a_plasmaReactants,
                     std::list<size_t>&              a_photonReactants,
                     std::list<size_t>&              a_backgroundProducts,
                     std::list<size_t>&              a_plasmaProducts,
                     std::list<size_t>&              a_photonProducts,
                     const std::vector<std::string>& a_reactants,
                     const std::vector<std::string>& a_products) const noexcept;

  /**
   * @brief Parse a plasma reaction rate and turn it into a function
   * @param[in] a_reactionJSON Reaction entry in JSON file
   * @param[in] a_backgroundReactants List of background species appearing on the left hand side of the reaction
   * @param[in] a_plasmaReactants List of plasma species appearing on the left-hand side of the reaction
   * @return This should return a tuple of KMC and fluid rates. The KMC rate will also be multiplied by background
   * species on the left hand side of the reaction.
   */
  virtual std::pair<FunctionEVXTP, FunctionEX>
  parsePlasmaReactionRate(const nlohmann::json&    a_reactionJSON,
                          const std::list<size_t>& a_backgroundReactants,
                          const std::list<size_t>& a_plasmaReactants) const;

  /**
   * @brief Parse whether or not a reaction rate should be plotted
   * @param[in] a_reactionJSON Reaction entry in JSON file
   *         @return Return value
   */
  virtual std::pair<bool, std::string>
  parsePlasmaReactionPlot(const nlohmann::json& a_reactionJSON) const;

  /**
   * @brief Parse whether or not a reaction uses a gradient correction for the rate.
   * @param[in] a_reactionJSON Reaction entry in JSON file
   *         @return Return value
   */
  virtual std::pair<bool, std::string>
  parsePlasmaReactionGradientCorrection(const nlohmann::json& a_reactionJSON) const;

  /**
   * @brief Parse whether or not a reaction should be a part of the time step calculation. Returns 1 if the reaction is
   * a part of it.
   * @return Return value
   * @param[in,out] a_reactionJSON Description
   */
  virtual Real
  parsePlasmaReactionDt(const nlohmann::json& a_reactionJSON) const;

  /**
   * @brief Parse a table which is stored in E/N format
   * @param[in] a_tableEntry Table entry in JSON format.
   * @param[in] a_dataID     Data identifier
   *         @return Return value
   */
  virtual LookupTable1D<Real, 1>
  parseTableEByN(const nlohmann::json& a_tableEntry, const std::string& a_dataID) const;

  /**
   * @brief Make a reaction set into a superset. This parses wildcards '@' in reaction string.
   * @param[in] a_reactants List of reactants. Can contain wildcard.
   * @param[in] a_products List of products. Can contain wildcard.
   * @param[in] a_reactionJSON  JSON reaction entry.
   * @return Returns a list of reactants and products with wildcards replaced. The tuple entries are: <wildcard,
   * reactants, products>
   */
  virtual std::vector<std::tuple<std::string, std::vector<std::string>, std::vector<std::string>>>
  parseReactionWildcards(const std::vector<std::string>& a_reactants,
                         const std::vector<std::string>& a_products,
                         const nlohmann::json&           a_reactionJSON) const noexcept;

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
   * @param[in] a_kappa   Cut-cell volume fraction. Higher-order propensities divide by the cell volume times
   *                      max(a_kappa, m_minReactionKappa).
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
                      const Real                                       a_kappa) const noexcept override;

  /**
   * @brief Sample a multinomial distribution with N samples
   * @param[in] a_distribution Discrete distribution
   *         @return Return value
   *         @param[in] N N
   */
  std::vector<size_t>
  multinomial(const size_t N, const std::discrete_distribution<int>& a_distribution) const noexcept;
};
} // namespace ItoKMC
} // namespace Physics

#include <CD_NamespaceFooter.H>

#endif
