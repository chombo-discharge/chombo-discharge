/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_CdrPlasmaGodunovStepper.H
 * @brief  Declaration of Physics::CdrPlasma::CdrPlasmaGodunovStepper, a split-step Godunov CDR plasma stepper
 * @author Robert Marskar
 */

#ifndef CD_CDRPLASMAGODUNOVSTEPPER_H
#define CD_CDRPLASMAGODUNOVSTEPPER_H

// Std includes
#include <memory>

// Our includes
#include <CD_AmrMesh.H>
#include <CD_CdrPlasmaStepper.H>
#include <CD_CdrIterator.H>
#include <CD_RtIterator.H>
#include <CD_Timer.H>
#include <CD_CheckpointData.H>
#include <CD_NamespaceHeader.H>

namespace Physics {
namespace CdrPlasma {

/**
 * @brief CdrPlasmaStepper subclass that advances plasma equations using a split-step Godunov method.
 * @details This class implements an operator-split advance in which transport (advection and diffusion)
 * and reactions are handled separately. Three electric field coupling strategies are supported:
 * - Explicit: the electric field is updated from Poisson once per step.
 * - SemiImplicit: a semi-implicit Poisson equation is formed that couples the field to the conductivity,
 * stabilizing the dielectric relaxation time constraint.
 *
 * Multiple advection solvers (Euler, RK2, MUSCL) and diffusion treatments (Explicit, Implicit, Automatic)
 * are configurable at runtime. Per-step storage is fetched from the scratch pool through the inner classes
 * CdrStorage, FieldStorage, and RtStorage.
 */
class CdrPlasmaGodunovStepper : public CdrPlasmaStepper
{
public:
  // Forward declared utility classes for handling the extra memory when advancing the solvers.
  class CdrStorage;
  class FieldStorage;
  class RtStorage;

  /**
   * @brief Disallowed constructor -- use strong construction
   */
  CdrPlasmaGodunovStepper() = delete;

  /**
   * @brief Full constructor
   * @param[in] a_physics Reference to the plasma physics implementation.
   */
  CdrPlasmaGodunovStepper(RefCountedPtr<CdrPlasmaPhysics>& a_physics);

  /**
   * @brief Destructor
   */
  ~CdrPlasmaGodunovStepper() override;

  /**
   * @brief The options of the stepper.
   * @return The options.
   */
  static const Options&
  options();

  CdrPlasmaGodunovStepper(const CdrPlasmaGodunovStepper&) = delete;
  CdrPlasmaGodunovStepper&
  operator=(const CdrPlasmaGodunovStepper&)          = delete;
  CdrPlasmaGodunovStepper(CdrPlasmaGodunovStepper&&) = delete;
  CdrPlasmaGodunovStepper&
  operator=(CdrPlasmaGodunovStepper&&) = delete;

  /**
   * @brief Parse startup options
   */
  void
  parseOptions() override;

  /**
   * @brief Parse run-time adjustable parameters
   */
  void
  parseRuntimeOptions() override;

  /**
   * @brief Implementation of the advance method
   * @details This will switch between the various available implementations.
   * @param[in] a_dt Time step to try
   * @return Returns a_dt (no adjustable time step for this class)
   */
  Real
  advance(Real a_dt) override;

  /**
   * @brief Pre-regrid method. Used for storing important variables for the solvers
   * @details This is overridden because the semi-implicit scheme requires us to store some extra variables on the old
   * grids.
   * @param[in] a_lbase        Coarsest level that changes during the regrid.
   * @param[in] a_finestLevel  The finest level before the regrid.
   */
  void
  preRegrid(int a_lbase, int a_finestLevel) override;

  /**
   * @brief Regrid method.
   * @details This overrides the parent class regrid method when using a semi-implicit scheme.
   * @param[in] a_lmin           The coarsest level that changed.
   * @param[in] a_oldFinestLevel The finest level before the regrid.
   * @param[in] a_newFinestLevel The finest level after the regrid.
   */
  void
  regrid(int a_lmin, int a_oldFinestLevel, int a_newFinestLevel) override;

  /**
   * @brief Perform post-regrid operations.
   * @details This releases transient memory needed during the regrid.
   */
  void
  postRegrid() override;

  /**
   * @brief Compute the time step -- this will be different for the different supported algorithms.
   * @return Computed dt
   */
  Real
  computeDt() override;

  /**
   * @brief Run post-checkpoint setup operations.
   * @details The override is only relevant for the semi-implicit scheme because the field needs to be computed from a
   * different equation. Fortunately, we've stored the necessary quantities (conductivity and space charge) to HDF5 so
   * we can just set up a standard semi-implicit Poisson solve here.
   */
  void
  postCheckpointSetup() override;

protected:
  /**
   * @brief The options of the stepper block.
   * @return The options.
   */
  const Options&
  stepperOptions() const override;
  /**
   * @brief Coupling strategy between the electric field and charge transport.
   */
  enum class FieldCoupling
  {
    Explicit,    ///< Solve Poisson explicitly once per time step.
    SemiImplicit ///< Semi-implicit Poisson coupling through the conductivity.
  };

  /**
   * @brief Advection solver used for the CDR transport step.
   */
  enum class AdvectionSolver
  {
    Euler, ///< First-order explicit Euler advection.
    RK2,   ///< Second-order Runge-Kutta (Heun) advection.
    MUSCL  ///< MUSCL-slope-limited upwind advection.
  };

  /**
   * @brief Diffusion treatment strategy for the CDR equations.
   */
  enum class DiffusionAlgorithm
  {
    Explicit,  ///< Explicit (forward Euler) diffusion.
    Implicit,  ///< Implicit (Crank-Nicholson) diffusion for all species.
    Automatic, ///< Implicit for diffusion-dominated species, explicit otherwise.
  };

  /**
   * @brief For figuring out which transport algorithm we use.
   */
  FieldCoupling m_fieldCoupling;

  /**
   * @brief For figuring out how we handle diffusion.
   */
  DiffusionAlgorithm m_diffusionAlgorithm;

  /**
   * @brief Advection solver
   */
  AdvectionSolver m_advectionSolver;

  /**
   * @brief Timer for run-time profiling
   */
  std::unique_ptr<Timer> m_timer;

  /**
   * @brief Use for holding the "space charge" when doing semi-implicit solves.
   * @details This is different from the actual space charge because it also includes a diffusive contribution
   */
  EBAMRCellData m_semiImplicitRho;

  /**
   * @brief Used for storing conductivity*dt/eps0 on the cell center.
   */
  EBAMRCellData m_conductivityFactorCell;

  /**
   * @brief Used for storing conductivity*dt/eps0 on the face centers.
   */
  EBAMRFluxData m_conductivityFactorFace;

  /**
   * @brief Used for storing conductivity*dt/eps0 on the EB centers.
   */
  EBAMRIVData m_conductivityFactorEB;

  /**
   * @brief Scratch storage for storing m_semiImplicitRho on the old grids during regrid operations.
   */
  EBAMRCellData m_scratchSemiImplicitRho;

  /**
   * @brief Scratch storage for storing m_conductivityFactorCell on the old grids during regrid operations.
   */
  EBAMRCellData m_scratchConductivity;

  /**
   * @brief A special flag for letting the CDR solvers know that we want to compute advective derivatives at half time
   * steps
   */
  bool m_extrapAdvect;

  /**
   * @brief Enable for debugging this class.
   */
  bool m_debug;

  /**
   * @brief Enable performance profiling
   */
  bool m_profile;

  /**
   * @brief True if we floor the CDR densities. Due to reactions/EBs, they are not generally non-negative
   */
  bool m_floor;

  /**
   * @brief Regrid slopes or not
   */
  bool m_regridSlopes;

  /**
   * @brief Use compensation step in filter or not
   */
  bool m_filterCompensate;

  /**
   * @brief Diffusion threshold factor
   * @details With automatic diffusion, a species uses implicit diffusion when dt_A/dt_AD exceeds this, where dt_A is
   * its advective time step and dt_AD its explicit advection-diffusion time step.
   */
  Real m_implicitDiffusionThreshold;

  /**
   * @brief Integration order for diffusion equations
   */
  int m_diffusionOrder;

  /**
   * @brief Number of filterings for space charge
   */
  int m_numFilterRho;

  /**
   * @brief If true, we are using implicit diffusion. Otherwise it's explicit diffusion
   */
  std::vector<bool> m_useImplicitDiffusion;

  /**
   * @brief For regridding internal storage. Does nothing.
   * @param[in] a_lmin           The coarsest level that changed.
   * @param[in] a_oldFinestLevel The finest level before the regrid.
   * @param[in] a_newFinestLevel The finest level after the regrid.
   */
  void
  regridInternals(int a_lmin, int a_oldFinestLevel, int a_newFinestLevel) override;

  /**
   * @brief Allocate internal storage.
   * @details This will set up extra memory needed in the semi-implicit coupling.
   */
  void
  allocateInternals() override;

  /**
   * @brief Deallocate transient memory
   */
  void
  deallocateInternals() override;

  /**
   * @brief Compute electric field into scratch storage.
   * @details This computes the electric field into the per-step field storage.
   * @param[in] a_fieldStorage Per-step storage of the electric field.
   */
  void
  computeElectricFieldIntoScratch(const FieldStorage& a_fieldStorage);

  /**
   * @brief Compute gradients of the CDR densities into scratch storage
   * @param[in] a_cdrStorage   Per-step storage of the CDR species.
   */
  void
  computeCdrGradients(const Vector<RefCountedPtr<CdrStorage>>& a_cdrStorage);

  /**
   * @brief Extrapolate cell-centered states with the source term
   * @details This will compute cell-centered states (in the scratch storage) as n = n(t) + 0.5*a_dt * S(t)
   * @param[in] a_dt Time step size.
   * @param[in] a_cdrStorage   Per-step storage of the CDR species.
   */
  void
  extrapolateWithSourceTerm(Real a_dt, const Vector<RefCountedPtr<CdrStorage>>& a_cdrStorage);

  /**
   * @brief Extrapolate the cell-centered states to the EB.
   * @param[in] a_cdrStorage   Per-step storage of the CDR species.
   */
  void
  extrapolateCdrToEB(const Vector<RefCountedPtr<CdrStorage>>& a_cdrStorage);

  /**
   * @brief Compute the CDR boundary condition fluxes on the EBs.
   * @details Prior to calling this routine, one must extrapolated the CDR states to the EB (calling extrapolateCdrToEB)
   * @param[in] a_cdrStorage   Per-step storage of the CDR species.
   * @param[in] a_rteStorage   Per-step storage of the RTE species.
   * @param[in] a_fieldStorage Per-step storage of the electric field.
   */
  void
  computeCdrFluxesEB(const Vector<RefCountedPtr<CdrStorage>>& a_cdrStorage,
                     const Vector<RefCountedPtr<RtStorage>>&  a_rteStorage,
                     const FieldStorage&                      a_fieldStorage);

  /**
   * @brief Extrapolate the CDR cell-centered densities to domain edges/face
   * @param[in] a_cdrStorage   Per-step storage of the CDR species.
   */
  void
  extrapolateCdrToDomain(const Vector<RefCountedPtr<CdrStorage>>& a_cdrStorage);

  /**
   * @brief Compute the CDR boundary condition fluxes on the domain faces.
   * @details Prior to calling this routine, one must extrapolated the CDR states to the domain faces (calling
   * extrapolateCdrToDomain)
   * @param[in] a_cdrStorage   Per-step storage of the CDR species.
   * @param[in] a_rteStorage   Per-step storage of the RTE species.
   * @param[in] a_fieldStorage Per-step storage of the electric field.
   */
  void
  computeCdrDomainFluxes(const Vector<RefCountedPtr<CdrStorage>>& a_cdrStorage,
                         const Vector<RefCountedPtr<RtStorage>>&  a_rteStorage,
                         const FieldStorage&                      a_fieldStorage);

  /**
   * @brief Compute the surface flux for the surface charge solver.
   */
  void
  computeSigmaFlux();

  /**
   * @brief Advance the transport problem.
   * @param[in] a_dt Time step.
   * @param[in] a_cdrStorage   Per-step storage of the CDR species.
   * @param[in] a_rteStorage   Per-step storage of the RTE species.
   * @param[in] a_fieldStorage Per-step storage of the electric field.
   * @note This will switch between transport algorithms and call the other methods.
   */
  void
  advanceTransport(Real                                     a_dt,
                   const Vector<RefCountedPtr<CdrStorage>>& a_cdrStorage,
                   const Vector<RefCountedPtr<RtStorage>>&  a_rteStorage,
                   const FieldStorage&                      a_fieldStorage);

  /**
   * @brief Advance the transport problem using the explicit or explicit-implicit Euler rule
   * @param[in] a_dt Time step.
   * @param[in] a_cdrStorage   Per-step storage of the CDR species.
   * @param[in] a_rteStorage   Per-step storage of the RTE species.
   * @param[in] a_fieldStorage Per-step storage of the electric field.
   */
  void
  advanceTransportExplicitField(Real                                     a_dt,
                                const Vector<RefCountedPtr<CdrStorage>>& a_cdrStorage,
                                const Vector<RefCountedPtr<RtStorage>>&  a_rteStorage,
                                const FieldStorage&                      a_fieldStorage);

  /**
   * @brief Advance the transport problem using a semi-implicit formulation for the electric field.
   * @details Under the hood, this is still an Euler solve.
   * @param[in] a_dt Time step.
   * @param[in] a_cdrStorage   Per-step storage of the CDR species.
   * @param[in] a_rteStorage   Per-step storage of the RTE species.
   * @param[in] a_fieldStorage Per-step storage of the electric field.
   */
  void
  advanceTransportSemiImplicit(Real                                     a_dt,
                               const Vector<RefCountedPtr<CdrStorage>>& a_cdrStorage,
                               const Vector<RefCountedPtr<RtStorage>>&  a_rteStorage,
                               const FieldStorage&                      a_fieldStorage);

  /**
   * @brief Advance the reactive problem over a time step dt.
   * @param[in] a_dt Time step
   * @note Only does the CDR solvers.
   */
  void
  advanceCdrReactions(Real a_dt);

  /**
   * @brief Advance the radiative transfer problem.
   * @param[in] a_dt Time step
   * @note This should be called after advanceReactions because that routine sets up the source terms
   */
  void
  advanceRadiativeTransfer(Real a_dt);

  /**
   * @brief Print how much mass was injected into the system.
   * @details Occasionally, mass injection can be necessary due to negative densities arising the reactive problem, or
   * due to redistribution near the embedded boundaries (which does not preserve non-negativeness).
   * @param[in] a_message Base message
   * @param[in] a_solver  Which CDR solver to compute the mass for.
   * @param[in] a_data Description
   */
  void
  floorMass(EBAMRCellData& a_data, const std::string& a_message, const RefCountedPtr<CdrSolver>& a_solver) const;

  /**
   * @brief Perform post-step operations
   */
  void
  postStep();

  /**
   * @brief Compute CDR drift velocities
   * @details This is just like the parent method, except that we use the electric field stored in the scratch storage.
   * @param[in] a_time Time step
   * @param[in] a_fieldStorage Per-step storage of the electric field.
   */
  void
  computeCdrDriftVelocities(Real a_time, const FieldStorage& a_fieldStorage);

  /**
   * @brief Compute CDR diffusion coefficients
   * @details This is just like the parent method, except that we use the electric field stored in the scratch storage.
   * @param[in] a_time Time step
   * @param[in] a_fieldStorage Per-step storage of the electric field.
   */
  void
  computeCdrDiffusionCoefficients(Real a_time, const FieldStorage& a_fieldStorage);

  /**
   * @brief Compute source terms for the CDR and RTE equations
   * @param[in] a_dt Time step
   * @param[in] a_cdrStorage   Per-step storage of the CDR species.
   * @param[in] a_fieldStorage Per-step storage of the electric field.
   */
  void
  computeSourceTerms(Real                                     a_dt,
                     const Vector<RefCountedPtr<CdrStorage>>& a_cdrStorage,
                     const FieldStorage&                      a_fieldStorage);

  /**
   * @brief Parse centering for the advective integrator.
   */
  void
  parseAdvection();

  /**
   * @brief Parse how we handle diffusion.
   */
  void
  parseDiffusion();

  /**
   * @brief Parse the transport algorithm
   */
  void
  parseField();

  /**
   * @brief Parse whether or not we should floor the mass
   */
  void
  parseFloor();

  /**
   * @brief Parse debug mode
   */
  void
  parseDebug();

  /**
   * @brief Parse profiling mode
   */
  void
  parseProfile();

  /**
   * @brief Parse whether or not to use slopes when regridding
   */
  void
  parseRegridSlopes();

  /**
   * @brief Parse filtering settings
   */
  void
  parseFiltering();

  /**
   * @brief Solve the semi-implicit Poisson equation
   * @note This is just like the parent method for solving it, except that we use m_semiImplicitRho for the space charge
   * density. Note that the user should first have set up the semi-implicit Poisson equation by computing the
   * conductivities and calling CdrPlasma::setupSemiImplicitPoisson.
   * @return Return value
   */
  bool
  solveSemiImplicitPoisson();

#ifdef CH_USE_HDF5
  /**
   * @brief Write checkpoint data to file.
   * @details Overridden because semi-implicit scheme requires additional stuff in HDF5 files.
   * @param[in,out] a_checkpoint Data of the level of the checkpoint file.
   * @param[in]    a_lvl    Grid level
   */
  void
  writeCheckpointData(CheckpointData& a_checkpoint, int a_lvl) const override;
#endif

#ifdef CH_USE_HDF5
  /**
   * @brief Read checkpoint data from file. Used for restarts.
   * @details Overridden because semi-implicit scheme requires additional stuff in HDF5 files.
   * @param[in,out] a_checkpoint Data of the level of the checkpoint file.
   * @param[in]    a_lvl    Grid level
   */
  void
  readCheckpointData(CheckpointData& a_checkpoint, int a_lvl) override;
#endif
};
} // namespace CdrPlasma
} // namespace Physics

#include <CD_NamespaceFooter.H>

#endif
