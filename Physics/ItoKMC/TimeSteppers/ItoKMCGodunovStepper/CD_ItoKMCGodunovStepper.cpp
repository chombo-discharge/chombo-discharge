/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_ItoKMCGodunovStepper.cpp
 * @brief  Implementation of CD_ItoKMCGodunovStepper.H
 * @author Robert Marskar
 */

// Std includes
#include <filesystem>
#include <optional>

// Our includes
#include <CD_ItoKMCGodunovStepper.H>
#include <CD_Timer.H>
#include <CD_ParallelOps.H>
#include <CD_DataOps.H>
#include <CD_ParticleLoops.H>
#include <CD_ParticleOps.H>
#include <CD_Units.H>
#include <CD_Photon.H>
#include <CD_DischargeIO.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::ItoKMC;

namespace {
// Deposit an SoA point-particle container's weight onto a_phi through the Ito solver's own deposition routine, so
// that the point particles land on the mesh in the same normalization as the solver's own particles. Going through
// the solver -- rather than calling AmrMesh::depositWeight directly -- is what picks up the solver's cut-cell
// deposition flag and its redistribution, and what guarantees the realm and phase are the solver's own.
//
// No coarsenAndFillGhosts() here: every caller sums these deposits into rho or the cell conductivity and then
// coarsens and fills ghost cells on that sum, so doing it per species would only produce values that are
// immediately overwritten.
void
depositPointParticlesLikeSolver(const RefCountedPtr<ItoSolver>&     a_solver,
                                EBAMRCellData&                      a_phi,
                                const ParticleContainer<NoPayload>& a_particles) noexcept
{
  a_solver->depositWeight(a_phi, a_particles, a_solver->getDeposition(), a_solver->getCoarseFineDeposition());
}

} // namespace

ItoKMCGodunovStepper::ItoKMCGodunovStepper(RefCountedPtr<ItoKMCPhysics>& a_physics,
                                           const std::string&            a_itoSolver,
                                           const std::string&            a_cdrSolver,
                                           const std::string&            a_rteSolver,
                                           const std::string&            a_fieldSolver,
                                           bool                          a_parseOptions)
  : ItoKMCStepper(a_physics, a_itoSolver, a_cdrSolver, a_rteSolver, a_fieldSolver)
{
  CH_TIME("ItoKMCGodunovStepper::ItoKMCGodunovStepper");

  this->m_name                     = "ItoKMCGodunovStepper";
  this->m_prevDt                   = 0.0;
  this->m_writeCheckpointParticles = false;
  this->m_readCheckpointParticles  = false;
  this->m_extendConductivityEB     = false;
  this->m_diffusiveDeposit         = DiffusiveDeposit::Inside;
  this->m_rhoDaggerHop             = true;
  this->m_canRegridOnRestart       = true;
  this->m_prevDt                   = 0.0;
  this->m_maxFieldAbort            = std::numeric_limits<Real>::max();

  if (a_parseOptions) {
    this->parseOptions();
  }
}

ItoKMCGodunovStepper::~ItoKMCGodunovStepper()
{
  CH_TIME("ItoKMCGodunovStepper::~ItoKMCGodunovStepper");
  if (this->m_verbosity > 5) {
    pout() << "ItoKMCGodunovStepper::~ItoKMCGodunovStepper" << endl;
  }
}

void
ItoKMCGodunovStepper::registerOperators() noexcept
{
  CH_TIME("ItoKMCGodunovStepper::registerOperators");
  if (this->m_verbosity > 5) {
    pout() << "ItoKMCGodunovStepper::registerOperators" << endl;
  }

  ItoKMCStepper::registerOperators();

  // Register this because we must be able to deposit particles inside dielectrics (due to particle diffusion across the
  // EB).
  (this->m_amr)->registerOperator(s_particle_mesh, this->m_particleRealm, phase::solid);
}

void
ItoKMCGodunovStepper::allocate() noexcept
{
  CH_TIME("ItoKMCGodunovStepper::allocate");
  if (this->m_verbosity > 5) {
    pout() << "ItoKMCGodunovStepper::allocate" << endl;
  }

  ItoKMCStepper::allocate();

  // Now allocate for the conductivity particles and rho^dagger particles. This is only done in the 'allocate' routine
  // and not in 'allocateInternals' because that would discard the particles during regrids. That has definitely never
  // happen, and there's no way I've spent countless hours tracking down such a bug.
  const int numItoSpecies = this->m_physics->getNumItoSpecies();

  m_conductivityParticles.resize(numItoSpecies);
  m_irregularParticles.resize(numItoSpecies);
  m_rhoDaggerParticles.resize(numItoSpecies);

  for (auto solverIt = (this->m_ito)->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    m_conductivityParticles[idx] = RefCountedPtr<ParticleContainer<NoPayload>>(new ParticleContainer<NoPayload>());
    m_irregularParticles[idx]    = RefCountedPtr<ParticleContainer<NoPayload>>(new ParticleContainer<NoPayload>());
    m_rhoDaggerParticles[idx]    = RefCountedPtr<ParticleContainer<NoPayload>>(new ParticleContainer<NoPayload>());

    (this->m_amr)->allocate(*m_conductivityParticles[idx], this->m_particleRealm);
    (this->m_amr)->allocate(*m_irregularParticles[idx], this->m_particleRealm);
    (this->m_amr)->allocate(*m_rhoDaggerParticles[idx], this->m_particleRealm);
  }
}

void
ItoKMCGodunovStepper::allocateInternals() noexcept
{
  CH_TIME("ItoKMCGodunovStepper::allocateInternals");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::allocateInternals" << endl;
  }

  ItoKMCStepper::allocateInternals();

  this->m_amr->allocate(m_semiImplicitRhoCDR, this->m_fluidRealm, this->m_plasmaPhase, 1);
  this->m_amr->allocate(m_semiImplicitConductivityCDR, this->m_fluidRealm, this->m_plasmaPhase, 1);

  // AmrMesh::allocate does not initialize. Both fields are consumed by regrid(), which may run before an
  // advance has filled them, so give them a defined value here. Later regrids overwrite them through
  // interpToNewGrids.
  DataOps::setValue(m_semiImplicitRhoCDR, 0.0);
  DataOps::setValue(m_semiImplicitConductivityCDR, 0.0);
}

void
ItoKMCGodunovStepper::barrier() const noexcept
{
  CH_TIME("ItoKMCGodunovStepper::barrier");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::barrier" << endl;
  }

  if ((this->m_profile)) {
    ParallelOps::barrier();
  }
}

Options
ItoKMCGodunovStepper::godunovOptions(const std::string& a_name, const std::string& a_description)
{
  return ItoKMCStepper::baseOptions(a_name, a_description)
    .add<bool>("extend_conductivity",
               "Include the particles absorbed by the embedded boundary in this step's conductivity, which avoids an "
               "artificial drop of the conductivity next to the boundary")
    .defaultValue(true)
    .runtime()
    .add<std::string>("algorithm", "Integrator of the particle transport. Only 'euler_maruyama' is available")
    .choices({"euler_maruyama"})
    .defaultValue(std::string("euler_maruyama"))
    .runtime()
    .add<Real>("abort_max_field",
               "Stop the run when the largest reduced electric field exceeds this. 0 or less never stops")
    .defaultValue(0.0)
    .unit("Td")
    .runtime()
    .add<int>("rho_filter_num",
              "Number of filter passes over the space charge, to damp particle noise. 0 disables the filter")
    .defaultValue(0)
    .minimum(0)
    .runtime()
    .add<int>("rho_filter_max_stride",
              "Each pass over the space charge filters with strides 1 up to this. It may not exceed mesh.num_ghost")
    .defaultValue(1)
    .minimum(1)
    .runtime()
    .add<Real>("rho_filter_alpha",
               "Weight of the cell itself in the space charge filter, between 0 and 1 exclusive; 0.5 is a bilinear "
               "filter")
    .defaultValue(0.5)
    .minimum(0.0)
    .maximum(1.0)
    .runtime()
    .add<int>("cond_filter_num",
              "Number of filter passes over the conductivity, to damp particle noise. 0 disables the filter")
    .defaultValue(0)
    .minimum(0)
    .runtime()
    .add<int>("cond_filter_max_stride",
              "Each pass over the conductivity filters with strides 1 up to this. It may not exceed mesh.num_ghost")
    .defaultValue(1)
    .minimum(1)
    .runtime()
    .add<Real>("cond_filter_alpha",
               "Weight of the cell itself in the conductivity filter, between 0 and 1 exclusive; 0.5 is a bilinear "
               "filter")
    .defaultValue(0.5)
    .minimum(0.0)
    .maximum(1.0)
    .runtime()
    .add<bool>("checkpoint_particles",
               "Write the point particles of the semi-implicit field update to checkpoint files. Without them a "
               "restart cannot regrid at once")
    .defaultValue(true)
    .runtime()
    .add<std::string>("secondary_emission",
                      "Whether secondary particles from the boundaries are emitted before the reactions, so they react "
                      "in the same step, or after")
    .choices({"before_reactions", "after_reactions"})
    .defaultValue(std::string("after_reactions"))
    .runtime()
    .add<std::string>("diffusive_deposit",
                      "How a particle whose diffusion step crosses the embedded boundary is treated in the "
                      "semi-implicit field update. 'reflect_ito' reflects the diffusion step; 'reflect_rho' reflects "
                      "only the charge deposit; 'cancel' deposits the charge where the particle started; 'inside' "
                      "deposits it inside the solid, where it is lost to the field")
    .choices({"inside", "cancel", "reflect_rho", "reflect_ito"})
    .defaultValue(std::string("reflect_ito"))
    .runtime()
    .add<bool>("rho_dagger_hop",
               "Include the stochastic diffusion step in the predicted space charge of the semi-implicit field update. "
               "Turning it off makes the predicted charge less noisy but ignores diffusion in the field update")
    .defaultValue(true)
    .runtime()
    .add<Real>("reactive_E_centering",
               "Where in the step the field used by the reactions is taken: 0 is the field at the start of the step, 1 "
               "the field at the end, 0.5 the time-centred field")
    .defaultValue(0.5)
    .minimum(0.0)
    .maximum(1.0)
    .runtime()
    .add<bool>("plot_particles", "Write the Ito particles to H5Part files in particles/ at every plot file")
    .defaultValue(false)
    .runtime();
}

const Options&
ItoKMCGodunovStepper::options()
{
  static const Options table = ItoKMCGodunovStepper::godunovOptions(
    "ItoKMCGodunovStepper",
    "Advances the ItoKMC equations with a Godunov splitting");

  return table;
}

const Options&
ItoKMCGodunovStepper::stepperOptions() const
{
  return ItoKMCGodunovStepper::options();
}

void
ItoKMCGodunovStepper::parseOptions() noexcept
{
  CH_TIME("ItoKMCGodunovStepper::parseOptions");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::parseOptions" << endl;
  }

  ItoKMCStepper::parseOptions();

  this->parseAlgorithm();
  this->parseFiltering();
  this->parseCheckpointParticles();
  this->parseSecondaryEmissionSpecification();
  this->parseDiffusiveDeposit();
  this->parseRhoDaggerHop();
  this->parseReactiveFieldCentering();
}

void
ItoKMCGodunovStepper::parseRuntimeOptions() noexcept
{
  CH_TIME("ItoKMCGodunovStepper::parseRuntimeOptions");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::parseRuntimeOptions" << endl;
  }

  ItoKMCStepper::parseRuntimeOptions();

  this->parseAlgorithm();
  this->parseFiltering();
  this->parseCheckpointParticles();
  this->parseSecondaryEmissionSpecification();
  this->parseDiffusiveDeposit();
  this->parseRhoDaggerHop();
  this->parseReactiveFieldCentering();
}

void
ItoKMCGodunovStepper::parseAlgorithm() noexcept
{
  CH_TIME("ItoKMCGodunovStepper::parseAlgorithm");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::parseAlgorithm" << endl;
  }
  std::string str;

  m_extendConductivityEB = this->option<bool>("extend_conductivity");
  str                    = this->option<std::string>("algorithm");
  m_maxFieldAbort        = this->option<Real>("abort_max_field");

  // Get algorithm
  if (str == "euler_maruyama") {
    m_algorithm = WhichAlgorithm::EulerMaruyama;
  }
  else {
    MayDay::Abort("ItoKMCGodunovStepper::parseAlgorithm - unknown algorithm requested");
  }
}

void
ItoKMCGodunovStepper::parseFiltering() noexcept
{
  CH_TIME("ItoKMCGodunovStepper::parseFiltering");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::parseFiltering" << endl;
  }
  std::string str;

  m_rhoFilterNum       = -1;
  m_rhoFilterMaxStride = 1;
  m_rhoFilterAlpha     = 0.5;

  m_condFilterNum       = -1;
  m_condFilterMaxStride = 1;
  m_condFilterAlpha     = 0.5;

  m_rhoFilterNum       = this->option<int>("rho_filter_num");
  m_rhoFilterMaxStride = this->option<int>("rho_filter_max_stride");
  m_rhoFilterAlpha     = this->option<Real>("rho_filter_alpha");

  m_condFilterNum       = this->option<int>("cond_filter_num");
  m_condFilterMaxStride = this->option<int>("cond_filter_max_stride");
  m_condFilterAlpha     = this->option<Real>("cond_filter_alpha");

  if (m_rhoFilterAlpha <= 0.0 || m_rhoFilterAlpha >= 1.0) {
    MayDay::Abort("ItoKMCGodunovStepper::parseFiltering -- cannot have alpha <= 0 or alpha >= 1 for rho_filter");
  }
  if (m_condFilterAlpha <= 0.0 || m_condFilterAlpha >= 1.0) {
    MayDay::Abort("ItoKMCGodunovStepper::parseFiltering -- cannot have alpha <= 0 or alpha >= 1 for cond_filter");
  }
}

void
ItoKMCGodunovStepper::parseCheckpointParticles() noexcept
{
  CH_TIME("ItoKMCGodunovStepper::parseCheckpointParticles");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::parseCheckpointParticles" << endl;
  }

  m_writeCheckpointParticles = this->option<bool>("checkpoint_particles");
}

void
ItoKMCGodunovStepper::parseSecondaryEmissionSpecification() noexcept
{
  CH_TIME("ItoKMCGodunovStepper::parseSecondaryEmissionSpecifiation");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::parseSecondaryEmissionSpecification" << endl;
  }

  std::string str;

  str = this->option<std::string>("secondary_emission");

  if (str == "before_reactions") {
    m_emitSecondaryParticlesBeforeReactions = true;
  }
  else if (str == "after_reactions") {
    m_emitSecondaryParticlesBeforeReactions = false;
  }
  else {
    std::string err;

    err = "ItoKMCGodunovStepper::parseSecondaryEmissionSpecification - expected 'before_reactions' or 'after_reactions'";
    err += "but got" + str;

    MayDay::Abort(err.c_str());
  }
}

RealVect
ItoKMCGodunovStepper::reflectDiffusionHop(const RealVect&      a_pos,
                                          const RealVect&      a_disp,
                                          const Real           a_fOld,
                                          const RealVect&      a_dx,
                                          const EBIntersection a_intersectionAlg,
                                          const Real           a_bisectStep) const noexcept
{
  // One reflection places the particle in the fluid unless the surface curves back on it, so the second attempt is
  // for concave corners and thin features. There is no third: the fallback is always available and always safe.
  constexpr int numAttempts = 2;

  // Ray-cast collision tolerance, relative to the smallest grid spacing. Same value the solvers use for their own
  // intersection tests.
  constexpr Real raycastTolerance = 1.E-3;

  const RefCountedPtr<BaseIF>& baseif = (this->m_amr)->getBaseImplicitFunction(this->m_plasmaPhase);

  // Which sign of the implicit function is the fluid, taken from a position known to be in it. Nothing here assumes
  // which side the implicit function calls positive.
  const Real fluidSign = (a_fOld > 0.0) ? 1.0 : -1.0;
  const Real dxMin     = a_dx[a_dx.minDir(false)];
  const Real h         = 1.E-2 * dxMin;

  const auto inFluid = [&](const RealVect& a_x) -> bool {
    return fluidSign * baseif->value(a_x) > 0.0;
  };

  // The crossing point along [a_pos, a_end], located with whichever algorithm the owning solver was configured with
  // so that reflection and the absorption test later in the advance agree on where the surface is.
  const auto findCrossing = [&](const RealVect& a_end, Real& a_s) -> bool {
    switch (a_intersectionAlg) {
    case EBIntersection::Bisection: {
      return ParticleOps::ebIntersectionBisect(baseif, a_pos, a_end, a_bisectStep * dxMin, a_s);
    }
    case EBIntersection::Raycast: {
      return ParticleOps::ebIntersectionRaycast(baseif, a_pos, a_end, raycastTolerance * dxMin, a_s);
    }
    default: {
      MayDay::Abort("ItoKMCGodunovStepper::reflectDiffusionHop - unsupported EB intersection requested");

      return false;
    }
    }
  };

  RealVect end = a_pos + a_disp;

  for (int attempt = 0; attempt < numAttempts; attempt++) {
    Real s = std::numeric_limits<Real>::max();

    // Always bracketed from a_pos rather than from the previous crossing point. a_pos is in the fluid and the current
    // end is not, so the bracket is valid on every attempt, and no search is started from a point on the surface --
    // where both intersection routines would report a crossing at zero path length and reflect about it forever.
    if (!findCrossing(end, s)) {

      // No crossing on the segment. Either the reflected point is reachable without one, or the routine could not
      // resolve the feature that put it inside; the implicit function decides which.
      return inFluid(end) ? (end - a_pos) : RealVect::Zero;
    }

    const RealVect cross = a_pos + s * (end - a_pos);

    // Surface normal from the gradient of the implicit function at the crossing point.
    RealVect grad = RealVect::Zero;

    for (int dir = 0; dir < SpaceDim; dir++) {
      RealVect lo = cross;
      RealVect hi = cross;

      lo[dir] -= h;
      hi[dir] += h;

      grad[dir] = (baseif->value(hi) - baseif->value(lo)) / (2.0 * h);
    }

    const Real gradLen = grad.vectorLength();

    if (gradLen <= 0.0) {
      return RealVect::Zero;
    }

    const RealVect n = grad / gradLen;

    // Mirror the part of the path that lies beyond the surface back across it, so a point that would have landed at
    // depth d inside comes to rest at depth d outside.
    const RealVect overshoot = end - cross;

    end = cross + overshoot - 2.0 * overshoot.dotProduct(n) * n;

    if (inFluid(end)) {
      return end - a_pos;
    }
  }

  return RealVect::Zero;
}

void
ItoKMCGodunovStepper::parseDiffusiveDeposit() noexcept
{
  CH_TIME("ItoKMCGodunovStepper::parseDiffusiveDeposit");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::parseDiffusiveDeposit" << endl;
  }

  std::string str;

  str = this->option<std::string>("diffusive_deposit");

  if (str == "inside") {
    m_diffusiveDeposit = DiffusiveDeposit::Inside;
  }
  else if (str == "cancel") {
    m_diffusiveDeposit = DiffusiveDeposit::Cancel;
  }
  else if (str == "reflect_rho") {
    m_diffusiveDeposit = DiffusiveDeposit::ReflectRho;
  }
  else if (str == "reflect_ito") {
    m_diffusiveDeposit = DiffusiveDeposit::ReflectIto;
  }
  else {
    const std::string err = "ItoKMCGodunovStepper::parseDiffusiveDeposit - expected 'inside', 'cancel', "
                            "'reflect_rho' or 'reflect_ito' but got '" +
                            str + "'";

    MayDay::Abort(err.c_str());
  }
}

void
ItoKMCGodunovStepper::parseRhoDaggerHop() noexcept
{
  CH_TIME("ItoKMCGodunovStepper::parseRhoDaggerHop");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::parseRhoDaggerHop" << endl;
  }

  m_rhoDaggerHop = this->option<bool>("rho_dagger_hop");
}

void
ItoKMCGodunovStepper::parseReactiveFieldCentering() noexcept
{
  CH_TIME("ItoKMCGodunovStepper::parseReactiveFieldCentering");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::parseReactiveFieldCentering" << endl;
  }

  m_reactiveFieldCentering = this->option<Real>("reactive_E_centering");

  // Anything outside [0,1] extrapolates past the two fields that were actually solved for, which has no
  // physical justification.
  if (m_reactiveFieldCentering < 0.0 || m_reactiveFieldCentering > 1.0) {
    MayDay::Abort("ItoKMCGodunovStepper::parseReactiveFieldCentering -- 'reactive_E_centering' must lie in [0,1]");
  }
}

Real
ItoKMCGodunovStepper::computeDt()
{
  CH_TIME("ItoKMCGodunovStepper::computeDt");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::computeDt" << endl;
  }

  Real dt = ItoKMCStepper::computeDt();

  if ((this->m_maxReducedField > m_maxFieldAbort) && (m_maxFieldAbort > 0.0)) {
    pout() << this->m_name + " stopping because maximum field is too high (" << this->m_maxReducedField << ")" << endl;

    this->m_keepGoing = false;
  }

  return dt;
}

Real
ItoKMCGodunovStepper::advance(const Real a_dt)
{
  CH_TIME("ItoKMCGodunovStepper::advance");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::advance" << endl;
  }

  // Special flag for telling the class that we have the necessary things in place for doing a regrid. This is
  // an if-but-maybe situation where the user chose not to checkpoint the particles we need for regrids, yet tries
  // to restart a simulation and regrid without all the prerequisites being in place. This flag is set to true
  // because these requirements are checked during the regrid routine.
  m_canRegridOnRestart = true;

  m_timer = Timer("ItoKMCGodunovStepper::advance");

  // Previous time step is needed when regridding.
  this->m_prevDt = a_dt;

  // Store E^k -- the field the step starts from. The chemistry is later evaluated at an interpolant between
  // this field and the one that comes out of the semi-implicit transport step. At theta == 1 that interpolant
  // is E^(k+1) alone, so the buffer would only ever hold a copy that the blend below overwrites in full;
  // advanceReactionNetwork is handed m_electricFieldFluid directly in that case and the buffer is not fetched.
  // The buffer is held until the reaction network has run.
  std::optional<Scratch<EBAMRCellData>> reactiveElectricField;

  m_timer.startEvent("Store E^k");
  if (m_reactiveFieldCentering < 1.0) {
    reactiveElectricField.emplace((this->m_amr)
                                    ->template fetchScratch<EBAMRCellData>(this->m_fluidRealm,
                                                                           this->m_plasmaPhase,
                                                                           SpaceDim,
                                                                           (this->m_amr)->getNumberOfGhostCells()));

    DataOps::copy(**reactiveElectricField, this->m_electricFieldFluid);
  }
  m_timer.stopEvent("Store E^k");

  // ====== BEGIN TRANSPORT STEP ======
  // Semi-implicitly advance the particles and the field.
  switch (m_algorithm) {
  case WhichAlgorithm::EulerMaruyama: {
    this->advanceEulerMaruyama(a_dt);

    break;
  }
  default: {
    MayDay::Abort("ItoKMCGodunovStepper::advance - logic bust");

    break;
  }
  }

  // Do intersection test and remove particles that struck the EB or domain. Transfer them to appropriate containers.
  // Then recompute the number of particles per cell.
  this->barrier();
  m_timer.startEvent("EB/Particle intersection");
  if (m_extendConductivityEB) {

    // clang-format off
    // TLDR: This hook does a special intersection routine where instead of transferring the particles that were intersected, they
    //       are put in a separate data container. We want to do this in order to reduce artificial gradients in the particle
    //       densities near the EB. The way we do this is that we flag the particles during the intersection; particles that are flagged
    //       are transferred to a container which is added to the conductivity-related particles. The particles are later removed.
    // clang-format on
    const std::function<void(ParticleSoA<ItoParticle>&, std::size_t)> setFlag = [](ParticleSoA<ItoParticle>& leaf,
                                                                                   const std::size_t i) -> void {
      leaf.template get<&ItoParticle::scratch>(i) = 1.0;
    };
    const std::function<void(ParticleSoA<ItoParticle>&, std::size_t)> nonDeletionModifier =
      [](ParticleSoA<ItoParticle>& leaf, const std::size_t i) -> void {
      leaf.template get<&ItoParticle::scratch>(i) = -1.0;
    };

    // Set flag for identifying which particles were intersected by not removed. Only the subset that the
    // intersection below runs over can ever be flagged, so a stationary species' population is not walked
    // here -- nor in the deletion sweep at the end of this block, which uses the same subset.
    for (auto it = this->m_ito->iterator(); it.ok(); ++it) {
      const RefCountedPtr<ItoSolver>& solver = it();

      if (solver->isMobile() || solver->isDiffusive()) {
        ParticleOps::setData(solver->getParticles(ItoSolver::WhichContainer::Bulk), setFlag);
      }
    }

    // Intersect particles, but don't remove them. The particles were not remapped after the Euler-Maruyama step
    // -- a remap drops every particle that left the domain -- so that the intersection test can put the ones
    // that crossed the domain boundary in the domain containers. Remap the rest now.
    const bool deleteParticles = false;
    this->intersectParticles(SpeciesSubset::AllMobileOrDiffusive, deleteParticles, nonDeletionModifier);
    this->remapParticles(SpeciesSubset::AllMobileOrDiffusive);

    // Particles that were not removed are copied to a separate data container.
    for (auto it = this->m_ito->iterator(); it.ok(); ++it) {
      const RefCountedPtr<ItoSolver>&  solver  = it();
      const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();

      const int idx = it.index();
      const int Z   = species->getChargeNumber();

      ParticleContainer<NoPayload>&   irregParticles = *m_irregularParticles[idx];
      ParticleContainer<ItoParticle>& ebParticles    = solver->getParticles(ItoSolver::WhichContainer::EB);
      ParticleContainer<ItoParticle>& bulkParticles  = it()->getParticles(ItoSolver::WhichContainer::Bulk);

      irregParticles.clearParticles();

      if (Z != 0 && solver->isMobile()) {
        for (int lvl = 0; lvl <= (this->m_amr)->getFinestLevel(); lvl++) {
          const DisjointBoxLayout& dbl = (this->m_amr)->getGrids((this->m_particleRealm))[lvl];
          const DataIterator&      dit = dbl.dataIterator();

          const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
          for (int mybox = 0; mybox < nbox; mybox++) {
            const DataIndex& din = dit[mybox];

            ParticleSoA<NoPayload>&         pointParticles = irregParticles[lvl][din];
            const ParticleSoA<ItoParticle>& leaf           = bulkParticles[lvl][din];

            for (std::size_t i = 0; i < leaf.size(); i++) {
              if (leaf.template get<&ItoParticle::scratch>(i) < 0.0) {
                const RealVect pos      = leaf.position(i);
                const Real     weight   = leaf.weight(i);
                const Real     mobility = leaf.template get<&ItoParticle::mobility>(i);

                pointParticles.append(pos, weight * mobility);
              }
            }
          }
        }
      }
    }

    // Finally, delete the original particles that were flagged (scratch < 0) via swap-and-pop on the SoA leaves.
    for (auto it = this->m_ito->iterator(); it.ok(); ++it) {
      const RefCountedPtr<ItoSolver>& solver = it();

      if (!(solver->isMobile() || solver->isDiffusive())) {
        continue;
      }

      ParticleContainer<ItoParticle>& bulkParticles = solver->getParticles(ItoSolver::WhichContainer::Bulk);

      for (int lvl = 0; lvl <= (this->m_amr)->getFinestLevel(); lvl++) {
        const DisjointBoxLayout& dbl = (this->m_amr)->getGrids((this->m_particleRealm))[lvl];
        const DataIterator&      dit = dbl.dataIterator();

        const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
        for (int mybox = 0; mybox < nbox; mybox++) {
          const DataIndex& din = dit[mybox];

          ParticleSoA<ItoParticle>& leaf = bulkParticles[lvl][din];

          std::size_t i = 0;
          while (i < leaf.size()) {
            if (leaf.template get<&ItoParticle::scratch>(i) < 0.0) {
              leaf.remove(i);
            }
            else {
              i++;
            }
          }
        }
      }
    }
  }
  else {
    const bool deleteParticles = true;

    // See above for why the remap comes after the intersection test.
    this->intersectParticles(SpeciesSubset::AllMobileOrDiffusive, deleteParticles);
    this->remapParticles(SpeciesSubset::AllMobileOrDiffusive);
  }

  // The intersection tests above may not have caught all particles -- do a cleanup sweep where particles on the wrong
  // side of the EB are put on the EB.
  //
  // Deliberately over every species, not just the ones that moved: the chemistry draws new particles at
  // random positions within a cell, so a stationary species can acquire a particle on the solid side of a
  // cut cell without ever taking a step. This sweep is the only thing that catches those -- the covered-cell
  // removal below runs on AllMobileOrDiffusive.
  for (auto it = this->m_ito->iterator(); it.ok(); ++it) {
    const RefCountedPtr<ItoSolver>& solver = it();

    ParticleContainer<ItoParticle>& ebParticles   = solver->getParticles(ItoSolver::WhichContainer::EB);
    ParticleContainer<ItoParticle>& bulkParticles = solver->getParticles(ItoSolver::WhichContainer::Bulk);

    this->m_amr->transferIrregularParticles(ebParticles, bulkParticles, this->m_plasmaPhase);
  }
  m_timer.stopEvent("EB/Particle intersection");

  // Hand the solid carriers that reached the dielectric surface to the surface, and inject carriers from it.
  this->barrier();
  m_timer.startEvent("Surface-solid exchange");
  this->exchangeSurfaceSolid(a_dt);
  m_timer.stopEvent("Surface-solid exchange");
  // ====== END TRANSPORT STEP ======

  // Photon transport
  this->barrier();
  m_timer.startEvent("Photon transport");
  this->advancePhotons(a_dt);
  m_timer.stopEvent("Photon transport");

  // Compute the gradients of the various species densities - this is used in the KMC kernels. The handles are held
  // until the reaction network has run.
  std::vector<Scratch<EBAMRCellData>> densityStorage;
  Vector<const EBAMRCellData*>        densitiesIto;
  Vector<const EBAMRCellData*>        densityGradientsIto;
  Vector<const EBAMRCellData*>        densityGradientsCDR;

  m_timer.startEvent("Gradient calculation");
  if ((this->m_physics)->needGradients()) {

    // Only the species computeDensityGradients() actually differentiates. The rest read shared zero fields,
    // so depositing them here bought nothing but a halo deposit, a redistribution and
    // a coarsen-and-fill-ghosts apiece -- and a chemistry typically corrects on one or two species out of
    // the set. The mesh densities of the skipped species are stale until prePlot() re-deposits all of them,
    // which is ahead of every reader that wants them current.
    for (auto solverIt = (this->m_ito)->iterator(); solverIt.ok(); ++solverIt) {
      if ((this->m_physics)->needGradient(solverIt.index())) {
        solverIt()->depositParticles();
      }
    }
  }

  this->computeDensityGradients(densityStorage,
                                densitiesIto,
                                densityGradientsIto,
                                densityGradientsCDR,
                                (this->m_physics)->needGradients());
  m_timer.stopEvent("Gradient calculation");

  // Resolve secondary emission. We have filled the relevant particles in the transport step -- this can be done
  // either before or after the reactions.
  if (m_emitSecondaryParticlesBeforeReactions) {
    this->barrier();
    m_timer.startEvent("EB particle injection");
    if (this->needSecondaryEmissionEB()) {
      std::vector<Scratch<EBAMRIVData>> cdrFluxesScratch;
      Vector<EBAMRIVData*>              cdrFluxes;

      this->fetchSecondaryEmissionFluxesEB(cdrFluxesScratch, cdrFluxes);
      this->fillSecondaryEmissionEB(cdrFluxes, a_dt);
      this->resolveSecondaryEmissionEB(cdrFluxes, a_dt);
    }
    m_timer.stopEvent("EB particle injection");

    m_timer.startEvent("Domain particle injection");
    if (this->needSecondaryEmissionDomain()) {
      this->fillSecondaryEmissionDomain(a_dt);
      this->resolveSecondaryEmissionDomain();
    }
    m_timer.stopEvent("Domain particle injection");
  }

  // Sort the particles and photons per cell so we can call reaction algorithms
  this->barrier();
  m_timer.startEvent("Sort by cell");
  (this->m_ito)->organizeParticlesByCell(ItoSolver::WhichContainer::Bulk);
  this->sortPhotonsByCell(McPhoto::WhichContainer::Bulk);
  this->sortPhotonsByCell(McPhoto::WhichContainer::Source);
  m_timer.stopEvent("Sort by cell");

  // Run the Kinetic Monte Carlo reaction kernels. These are evaluated at (1-theta)*E^k + theta*E^(k+1) rather
  // than at the end-of-step field: in the semi-implicit formulation E^(k+1) is the already-screened field, so
  // evaluating the whole reactive substep there biases the rate coefficients low wherever the plasma screens
  // the field. reactiveElectricField holds E^k, and m_electricFieldFluid holds E^(k+1) at this point.
  //
  // NOTE: This centering applies to the reactions only. The drift update must keep using E^(k+1) with the
  //       lagged mobility mu^k because that is the pairing the semi-implicit Poisson operator was built for.
  // The non-critical KMC time step per cell, from the reaction network to the physics time step at the end.
  Scratch<EBAMRCellData> physicsDt = (this->m_amr)
                                       ->template fetchScratch<EBAMRCellData>(this->m_fluidRealm,
                                                                              this->m_plasmaPhase,
                                                                              1,
                                                                              (this->m_amr)->getNumberOfGhostCells());

  this->barrier();
  m_timer.startEvent("Reaction network");
  if (m_reactiveFieldCentering >= 1.0) {
    // Pure E^(k+1). reactiveElectricField was never fetched -- see "Store E^k" above.
    this->advanceReactionNetwork(physicsDt,
                                 this->m_electricFieldFluid,
                                 densitiesIto,
                                 densityGradientsIto,
                                 densityGradientsCDR,
                                 a_dt);
  }
  else {
    // Pure E^k needs no blending; reactiveElectricField already holds it.
    if (m_reactiveFieldCentering > 0.0) {
      DataOps::scale(**reactiveElectricField, 1.0 - m_reactiveFieldCentering);
      DataOps::incr(**reactiveElectricField, this->m_electricFieldFluid, m_reactiveFieldCentering);
    }

    this->advanceReactionNetwork(physicsDt,
                                 **reactiveElectricField,
                                 densitiesIto,
                                 densityGradientsIto,
                                 densityGradientsCDR,
                                 a_dt);
  }
  m_timer.stopEvent("Reaction network");

  // Release the reaction inputs before the merging and the coefficient updates fetch their own scratch.
  densityStorage.clear();
  reactiveElectricField.reset();

  // Merge super-particles down to the target after the chemistry advance created/removed particles.
  // Routed through the public ItoSolver::makeSuperparticles() so both per-cell and AMR-wide
  // (nn_amr, any nn_search backend) merge algorithms run, chosen by ItoSolver.merge_method.
  // makeSuperparticles() cell-sorts internally as needed and returns the container patch-organized.
  this->barrier();
  m_timer.startEvent("Make superparticles");
  if (this->m_mergeInterval > 0 && (this->m_timeStep + 1) % this->m_mergeInterval == 0) {
    (this->m_ito)->makeSuperparticles(ItoSolver::WhichContainer::Bulk);
  }
  m_timer.stopEvent("Make superparticles");

  // Sort particles per patch.
  this->barrier();
  m_timer.startEvent("Sort by patch");
  (this->m_ito)->organizeParticlesByPatch(ItoSolver::WhichContainer::Bulk);
  this->sortPhotonsByPatch(McPhoto::WhichContainer::Bulk);
  this->sortPhotonsByPatch(McPhoto::WhichContainer::Source);
  m_timer.stopEvent("Sort by patch");

  // Resolve secondary emission. We have filled the relevant particles in the transport step -- this can be done
  // either before or after the reactions.
  if (!m_emitSecondaryParticlesBeforeReactions) {
    this->barrier();
    m_timer.startEvent("EB particle injection");
    if (this->needSecondaryEmissionEB()) {
      std::vector<Scratch<EBAMRIVData>> cdrFluxesScratch;
      Vector<EBAMRIVData*>              cdrFluxes;

      this->fetchSecondaryEmissionFluxesEB(cdrFluxesScratch, cdrFluxes);
      this->fillSecondaryEmissionEB(cdrFluxes, a_dt);
      this->resolveSecondaryEmissionEB(cdrFluxes, a_dt);
    }
    m_timer.stopEvent("EB particle injection");

    m_timer.startEvent("Domain particle injection");
    if (this->needSecondaryEmissionDomain()) {
      this->fillSecondaryEmissionDomain(a_dt);
      this->resolveSecondaryEmissionDomain();
    }
    m_timer.stopEvent("Domain particle injection");
  }

  // Remove particles that are inside the EB -- this is not a part of the algorithm, just a safety measure to make sure
  // we don't do things with particles that lie inside the EB.
  this->barrier();
  m_timer.startEvent("Remove covered");
  this->removeCoveredParticles(SpeciesSubset::AllMobileOrDiffusive, EBRepresentation::Discrete, this->m_toleranceEB);
  m_timer.stopEvent("Remove covered");

  // Clear BC data holders.
  for (auto solverIt = (this->m_ito)->iterator(); solverIt.ok(); ++solverIt) {
    solverIt()->clear(ItoSolver::WhichContainer::EB);
    solverIt()->clear(ItoSolver::WhichContainer::Domain);
  }

  // Prepare for the next time step. This is computeDriftVelocities() minus setItoVelocityFunctions():
  // that call rebuilds the mesh field sgn(Z)*E from m_electricFieldParticle, and no Poisson solve has run
  // since "Step-compute v" built exactly the same field from exactly the same E. interpolateVelocities()
  // only reads it, so it is still valid; the particles moved, not the field.
  //
  // setCdrVelocityFunctions() is NOT redundant in the same way and is kept:
  // multiplyCdrVelocitiesByMobilities() scales the CDR velocity in place, so the field has to be reset to
  // sgn(Z)*E before each scaling or the mobility compounds across steps.
  this->barrier();
  m_timer.startEvent("Post-compute v");
  this->setCdrVelocityFunctions();
  this->computeMobilities();
  for (auto solverIt = (this->m_ito)->iterator(); solverIt.ok(); ++solverIt) {
    solverIt()->interpolateVelocities();
  }
  this->multiplyCdrVelocitiesByMobilities();
  m_timer.stopEvent("Post-compute v");

  this->barrier();
  m_timer.startEvent("Post-compute D");
  this->computeDiffusionCoefficients();
  m_timer.stopEvent("Post-compute D");

  this->computePhysicsDt(physicsDt);

  if ((this->m_profile)) {
    m_timer.eventReport(pout(), false);
  }

  m_timer.clear();

  // Compute the maximum field (in Townsend).
  this->m_maxReducedField = this->computeMaxReducedElectricField(this->m_plasmaPhase);

  return a_dt;
}

void
ItoKMCGodunovStepper::preRegrid(const int a_lmin, const int a_oldFinestLevel) noexcept
{
  CH_TIME("ItoKMCGodunovStepper::preRegrid");
  if (this->m_verbosity > 5) {
    pout() << "ItoKMCGodunovStepper::preRegrid" << endl;
  }

  const int numItoSpecies    = (this->m_physics)->getNumItoSpecies();
  const int numPlasmaSpecies = (this->m_physics)->getNumPlasmaSpecies();
  const int numPhotonSpecies = (this->m_physics)->getNumPhotonSpecies();

  ItoKMCStepper::preRegrid(a_lmin, a_oldFinestLevel);

  for (auto solverIt = (this->m_ito)->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    m_conductivityParticles[idx]->preRegrid();
    m_irregularParticles[idx]->preRegrid();
    m_rhoDaggerParticles[idx]->preRegrid();
  }

  this->m_amr->allocate(m_scratchSemiImplicitRhoCDR, this->m_fluidRealm, this->m_plasmaPhase, 1);
  this->m_amr->allocate(m_scratchSemiImplicitConductivityCDR, this->m_fluidRealm, this->m_plasmaPhase, 1);

  DataOps::copy(m_scratchSemiImplicitRhoCDR, m_semiImplicitRhoCDR);
  DataOps::copy(m_scratchSemiImplicitConductivityCDR, m_semiImplicitConductivityCDR);

  m_semiImplicitRhoCDR.clear();
  m_semiImplicitConductivityCDR.clear();
}

void
ItoKMCGodunovStepper::regrid(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel) noexcept
{
  CH_TIME("ItoKMCGodunovStepper::regrid");
  if (this->m_verbosity > 5) {
    pout() << "ItoKMCGodunovStepper::regrid" << endl;
  }

  m_timer = Timer("ItoKMCGodunovStepper::regrid");

  // A special flag for aborting the simulation if the user did NOT put checkpoint particles in the checkpoint
  // file but still try to regrid on restart.
  if (!m_canRegridOnRestart) {
    const std::string baseErr = "ItoKMCGodunovStepper::regrid -- can't regrid because";
    const std::string err1    = "checkpoint file does not contain particles. Set driver.initial_regrids = 0";

    pout() << baseErr + err1 << endl;

    MayDay::Error((baseErr + err1).c_str());
  }

  // Regrid solvers
  m_timer.startEvent("Regrid ItoSolver");
  (this->m_ito)->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
  if (this->m_timeStep == 0) {
    // Necessary because first time step is not semi-implicit, so it will use the densities from the
    // Ito and CDr solvers. However,  ItoSolver does not re-deposit the particles during regrid, so we
    // enforce it here.
    (this->m_ito)->depositParticles();
  }
  m_timer.stopEvent("Regrid ItoSolver");

  m_timer.startEvent("Regrid CdrSolver");
  (this->m_cdr)->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
  (this->m_cdrSolid)->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
  m_timer.stopEvent("Regrid CdrSolver");

  m_timer.startEvent("Regrid FieldSolver");
  (this->m_fieldSolver)->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
  m_timer.stopEvent("Regrid FieldSolver");

  m_timer.startEvent("Regrid RTE");
  (this->m_rte)->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
  m_timer.stopEvent("Regrid RTE");

  m_timer.startEvent("Regrid SurfaceODESolver");
  this->m_sigmaSolver->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);

  for (int i = 0; i < this->m_surfaceSolvers.size(); i++) {
    this->m_surfaceSolvers[i]->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
  }

  m_timer.stopEvent("Regrid SurfaceODESolver");

  // Allocate internal memory for ItoKMCGodunovStepper now....
  m_timer.startEvent("Allocate internals");
  this->allocateInternals();
  m_timer.stopEvent("Allocate internals");

  // We need to remap/regrid the stored data required for the semi-implicit update as well.
  m_timer.startEvent("Remap algorithm-particles");
  for (auto solverIt = (this->m_ito)->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();
    (this->m_amr)->remapToNewGrids(*m_rhoDaggerParticles[idx], a_lmin, a_newFinestLevel);
    (this->m_amr)->remapToNewGrids(*m_conductivityParticles[idx], a_lmin, a_newFinestLevel);
    (this->m_amr)->remapToNewGrids(*m_irregularParticles[idx], a_lmin, a_newFinestLevel);
  }
  m_timer.stopEvent("Remap algorithm-particles");

  // Also regrid the space charge density contribution from the CDR equations
  this->m_amr->interpToNewGrids(m_semiImplicitRhoCDR,
                                m_scratchSemiImplicitRhoCDR,
                                this->m_plasmaPhase,
                                a_lmin,
                                a_oldFinestLevel,
                                a_newFinestLevel,
                                EBCoarseToFineInterp::Type::ConservativeMinMod);

  this->m_amr->interpToNewGrids(m_semiImplicitConductivityCDR,
                                m_scratchSemiImplicitConductivityCDR,
                                this->m_plasmaPhase,
                                a_lmin,
                                a_oldFinestLevel,
                                a_newFinestLevel,
                                EBCoarseToFineInterp::Type::ConservativeMinMod);

  // Set up the field solver with standard coefficients or with
  // modified coefficients if we are reusing data from the last time step.
  m_timer.startEvent("Setup field solver");
  (this->m_fieldSolver)->setupSolver();
  {
    Scratch<EBAMRCellData> conductivityCell = (this->m_amr)
                                                ->template fetchScratch<EBAMRCellData>(
                                                  this->m_fluidRealm,
                                                  this->m_plasmaPhase,
                                                  1,
                                                  (this->m_amr)->getNumberOfGhostCells());
    Scratch<EBAMRFluxData> conductivityFace = (this->m_amr)
                                                ->template fetchScratch<EBAMRFluxData>(
                                                  this->m_fluidRealm,
                                                  this->m_plasmaPhase,
                                                  1,
                                                  (this->m_amr)->getNumberOfGhostCells());
    Scratch<EBAMRIVData> conductivityEB = (this->m_amr)
                                            ->template fetchScratch<EBAMRIVData>(
                                              this->m_fluidRealm,
                                              this->m_plasmaPhase,
                                              1,
                                              (this->m_amr)->getNumberOfGhostCells());

    this->computeConductivities(conductivityCell, conductivityFace, conductivityEB, m_conductivityParticles, true);
    this->setupSemiImplicitPoisson(conductivityFace, conductivityEB, this->m_prevDt);
  }
  m_timer.stopEvent("Setup field solver");

  // Solve the Poisson equation.
  m_timer.startEvent("Solve Poisson");
  if (this->m_timeStep == 0) {
    this->computeSpaceChargeDensity();
  }
  else {
    this->depositPointParticles(m_rhoDaggerParticles, SpeciesSubset::All);
    this->computeSemiImplicitRho();
  }

  const bool converged = this->solvePoisson();

  if (!converged) {
    const std::string errMsg = "ItoKMCGodunovStepper::regrid - Poisson solve did not converge after regrid";

    pout() << errMsg << endl;

    if (this->m_abortOnFailure) {
      MayDay::Error(errMsg.c_str());
    }
  }
  m_timer.stopEvent("Solve Poisson");

  // The regrid super-particle merge now runs inside ItoSolver::regrid() -- above, in the "Regrid Ito
  // solvers" event -- so that the de-refinement pile-up is merged while it is still held as the reduced
  // 53 B particle rather than the full 149 B ItoParticle. Two consequences worth knowing:
  //
  //   - This timer loses its "Make superparticles" line for the regrid. The advance() one stays, since
  //     merge_interval stays. Profile ItoSolver directly if the regrid merge needs attributing again;
  //     it keeps its own CH_TIME.
  //   - The merge now happens BEFORE the semi-implicit Poisson solve above rather than after it, which
  //     is what the base ItoKMCStepper::regrid() already did. Only observable at m_timeStep == 0, where
  //     computeSpaceChargeDensity() deposits the bulk particles; every later step solves from
  //     m_rhoDaggerParticles, and the conductivity comes from m_conductivityParticles. A merge
  //     conserves total weight, so the deposited density is preserved to the merge's spatial accuracy.

  // Now let Ihe ito solver deposit its actual particles... In the above it deposit m_rhoDaggerParticles.
  m_timer.startEvent("Deposit particles");
  (this->m_ito)->depositParticles();
  m_timer.stopEvent("Deposit particles");

  // Recompute new velocities and diffusion coefficients
  m_timer.startEvent("Prepare next step");
  this->computeDiffusionCoefficients();
  this->computeDriftVelocities();
  m_timer.stopEvent("Prepare next step");

  m_timer.eventReport(pout(), false);

  // No reason to have these lying around.
  m_scratchSemiImplicitRhoCDR.clear();
  m_scratchSemiImplicitConductivityCDR.clear();

  // Fill the neutral density on the mesh
  this->fillNeutralDensity();
}

void
ItoKMCGodunovStepper::setOldPositions() noexcept
{
  CH_TIME("ItoKMCGodunovStepper::setOldPositions");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::setOldPositions" << endl;
  }

  for (auto solverIt = (this->m_ito)->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<ItoSolver>& solver = solverIt();

    for (int lvl = 0; lvl <= (this->m_amr)->getFinestLevel(); lvl++) {
      const DisjointBoxLayout& dbl = (this->m_amr)->getGrids((this->m_particleRealm))[lvl];
      const DataIterator&      dit = dbl.dataIterator();

      auto& particles = solver->getParticles(ItoSolver::WhichContainer::Bulk)[lvl];

      const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        ParticleSoA<ItoParticle>& leaf = particles[din];

        double* const pos[SpaceDim] = {D_DECL(leaf.positionColumn(0), leaf.positionColumn(1), leaf.positionColumn(2))};
        double* const oldPos[SpaceDim] = {D_DECL(leaf.template column<&ItoParticle::old_x>(),
                                                 leaf.template column<&ItoParticle::old_y>(),
                                                 leaf.template column<&ItoParticle::old_z>())};

        ParticleLoops::loop(leaf, [&](const std::size_t i) {
          D_DECL(oldPos[0][i] = pos[0][i], oldPos[1][i] = pos[1][i], oldPos[2][i] = pos[2][i]);
        });
      }
    }
  }
}

void
ItoKMCGodunovStepper::remapPointParticles(Vector<RefCountedPtr<ParticleContainer<NoPayload>>>& a_particles,
                                          const SpeciesSubset                                  a_subset) noexcept
{
  CH_TIME("ItoKMCGodunovStepper::remapPointParticles");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::remapPointParticles" << endl;
  }

  for (auto solverIt = (this->m_ito)->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<ItoSolver>&        solver  = solverIt();
    const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();

    const int idx = solverIt.index();

    const bool mobile    = solver->isMobile();
    const bool diffusive = solver->isDiffusive();
    const bool charged   = species->getChargeNumber() != 0;

    switch (a_subset) {
    case SpeciesSubset::All: {
      a_particles[idx]->remap();

      break;
    }
    case SpeciesSubset::AllMobile: {
      if (mobile) {
        a_particles[idx]->remap();
      }

      break;
    }
    case SpeciesSubset::AllDiffusive: {
      if (diffusive) {
        a_particles[idx]->remap();
      }

      break;
    }
    case SpeciesSubset::AllMobileOrDiffusive: {
      if (mobile || diffusive) {
        a_particles[idx]->remap();
      }

      break;
    }
    case SpeciesSubset::AllMobileAndDiffusive: {
      if (mobile && diffusive) {
        a_particles[idx]->remap();
      }

      break;
    }
    case SpeciesSubset::Charged: {
      if (charged) {
        a_particles[idx]->remap();
      }

      break;
    }
    case SpeciesSubset::ChargedMobile: {
      if (charged && mobile) {
        a_particles[idx]->remap();
      }

      break;
    }
    case SpeciesSubset::ChargedDiffusive: {
      if (charged && diffusive) {
        a_particles[idx]->remap();
      }

      break;
    }
    case SpeciesSubset::ChargedMobileOrDiffusive: {
      if (charged && (mobile || diffusive)) {
        a_particles[idx]->remap();
      }

      break;
    }
    case SpeciesSubset::ChargedMobileAndDiffusive: {
      if (charged && (mobile && diffusive)) {
        a_particles[idx]->remap();
      }

      break;
    }
    case SpeciesSubset::Stationary: {
      if (!mobile && !diffusive) {
        a_particles[idx]->remap();
      }

      break;
    }
    default: {
      MayDay::Abort("ItoKMCGodunovStepper::remapPointParticles - logic bust");

      break;
    }
    }
  }
}

void
ItoKMCGodunovStepper::depositPointParticles(const Vector<RefCountedPtr<ParticleContainer<NoPayload>>>& a_particles,
                                            const SpeciesSubset a_subset) noexcept
{
  CH_TIME("ItoKMCGodunovStepper::depositPointParticles");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::depositPointParticles" << endl;
  }

  for (auto solverIt = (this->m_ito)->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<ItoSolver>&        solver  = solverIt();
    const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();

    const int idx = solverIt.index();

    const bool mobile    = solver->isMobile();
    const bool diffusive = solver->isDiffusive();
    const bool charged   = species->getChargeNumber() != 0;

    switch (a_subset) {
    case SpeciesSubset::All: {
      depositPointParticlesLikeSolver(solver, solver->getPhi(), *a_particles[idx]);

      break;
    }
    case SpeciesSubset::AllMobile: {
      if (mobile) {
        depositPointParticlesLikeSolver(solver, solver->getPhi(), *a_particles[idx]);
      }

      break;
    }
    case SpeciesSubset::AllDiffusive: {
      if (diffusive) {
        depositPointParticlesLikeSolver(solver, solver->getPhi(), *a_particles[idx]);
      }

      break;
    }
    case SpeciesSubset::AllMobileOrDiffusive: {
      if (mobile || diffusive) {
        depositPointParticlesLikeSolver(solver, solver->getPhi(), *a_particles[idx]);
      }
      break;
    }
    case SpeciesSubset::AllMobileAndDiffusive: {
      if (mobile && diffusive) {
        depositPointParticlesLikeSolver(solver, solver->getPhi(), *a_particles[idx]);
      }
      break;
    }
    case SpeciesSubset::Charged: {
      if (charged) {
        depositPointParticlesLikeSolver(solver, solver->getPhi(), *a_particles[idx]);
      }
      break;
    }
    case SpeciesSubset::ChargedMobile: {
      if (charged && mobile) {
        depositPointParticlesLikeSolver(solver, solver->getPhi(), *a_particles[idx]);
      }
      break;
    }
    case SpeciesSubset::ChargedDiffusive: {
      if (charged && diffusive) {
        depositPointParticlesLikeSolver(solver, solver->getPhi(), *a_particles[idx]);
      }

      break;
    }
    case SpeciesSubset::ChargedMobileOrDiffusive: {
      if (charged && (mobile || diffusive)) {
        depositPointParticlesLikeSolver(solver, solver->getPhi(), *a_particles[idx]);
      }

      break;
    }
    case SpeciesSubset::ChargedMobileAndDiffusive: {
      if (charged && (mobile && diffusive)) {
        depositPointParticlesLikeSolver(solver, solver->getPhi(), *a_particles[idx]);
      }

      break;
    }
    case SpeciesSubset::Stationary: {
      if (!mobile && !diffusive) {
        depositPointParticlesLikeSolver(solver, solver->getPhi(), *a_particles[idx]);
      }

      break;
    }
    default: {
      MayDay::Abort("ItoKMCGodunovStepper::depositPointParticles - logic bust");

      break;
    }
    }
  }
}

void
ItoKMCGodunovStepper::clearPointParticles(const Vector<RefCountedPtr<ParticleContainer<NoPayload>>>& a_particles,
                                          const SpeciesSubset                                        a_subset) noexcept
{
  CH_TIME("ItoKMCGodunovStepper::clearPointParticles");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::clearPointParticles" << endl;
  }

  for (auto solverIt = (this->m_ito)->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<ItoSolver>&        solver  = solverIt();
    const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();

    const int idx = solverIt.index();

    const bool mobile    = solver->isMobile();
    const bool diffusive = solver->isDiffusive();
    const bool charged   = species->getChargeNumber() != 0;

    switch (a_subset) {
    case SpeciesSubset::All: {
      a_particles[idx]->clearParticles();

      break;
    }
    case SpeciesSubset::AllMobile: {
      if (mobile) {
        a_particles[idx]->clearParticles();
      }

      break;
    }
    case SpeciesSubset::AllDiffusive: {
      if (diffusive) {
        a_particles[idx]->clearParticles();
      }

      break;
    }
    case SpeciesSubset::AllMobileOrDiffusive: {
      if (mobile || diffusive) {
        a_particles[idx]->clearParticles();
      }

      break;
    }
    case SpeciesSubset::AllMobileAndDiffusive: {
      if (mobile && diffusive) {
        a_particles[idx]->clearParticles();
      }

      break;
    }
    case SpeciesSubset::Charged: {
      if (charged) {
        a_particles[idx]->clearParticles();
      }

      break;
    }
    case SpeciesSubset::ChargedMobile: {
      if (charged && mobile) {
        a_particles[idx]->clearParticles();
      }

      break;
    }
    case SpeciesSubset::ChargedDiffusive: {
      if (charged && diffusive) {
        a_particles[idx]->clearParticles();
      }

      break;
    }
    case SpeciesSubset::ChargedMobileOrDiffusive: {
      if (charged && (mobile || diffusive)) {
        a_particles[idx]->clearParticles();
      }

      break;
    }
    case SpeciesSubset::ChargedMobileAndDiffusive: {
      if (charged && (mobile && diffusive)) {
        a_particles[idx]->clearParticles();
      }

      break;
    }
    case SpeciesSubset::Stationary: {
      if (!mobile && !diffusive) {
        a_particles[idx]->clearParticles();
      }

      break;
    }
    default: {
      MayDay::Abort("ItoKMCGodunovStepper::clearPointParticles - logic bust");

      break;
    }
    }
  }
}

void
ItoKMCGodunovStepper::computeCdrConductivity() noexcept
{
  CH_TIME("ItoKMCGodunovStepper::computeCdrConductivity");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::computeCdrConductivity" << endl;
  }

  Scratch<EBAMRCellData> fluidScratch1 = this->m_amr->template fetchScratch<EBAMRCellData>(
    this->m_fluidRealm,
    this->m_plasmaPhase,
    1,
    this->m_amr->getNumberOfGhostCells());

  DataOps::setValue(m_semiImplicitConductivityCDR, 0.0);

  for (auto solverIt = (this->m_cdr)->iterator(); solverIt.ok(); ++solverIt) {
    const RefCountedPtr<CdrSolver>&  solver  = solverIt();
    const RefCountedPtr<CdrSpecies>& species = solver->getSpecies();

    const int index = solverIt.index();
    const int Z     = species->getChargeNumber();

    if (Z != 0 && solver->isMobile()) {
      const EBAMRCellData& phi = solver->getPhi();
      const EBAMRCellData& mu  = this->m_cdrMobilities[index];

      DataOps::copy(*fluidScratch1, phi);
      DataOps::multiply(*fluidScratch1, mu);

      DataOps::incr(m_semiImplicitConductivityCDR, *fluidScratch1, 1.0 * std::abs(Z));
    }
  }
}

void
ItoKMCGodunovStepper::computeConductivities(EBAMRCellData& a_conductivityCell,
                                            EBAMRFluxData& a_conductivityFace,
                                            EBAMRIVData&   a_conductivityEB,
                                            const Vector<RefCountedPtr<ParticleContainer<NoPayload>>>& a_particles,
                                            const bool a_useStoredCdrConductivity) noexcept
{
  CH_TIME("ItoKMCGodunovStepper::computeConductivities");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::computeConductivities" << endl;
  }

  this->computeCellConductivity(a_conductivityCell, a_particles, a_useStoredCdrConductivity);
  this->computeFaceConductivity(a_conductivityFace, a_conductivityEB, a_conductivityCell);
}

void
ItoKMCGodunovStepper::computeCellConductivity(EBAMRCellData& a_conductivityCell,
                                              const Vector<RefCountedPtr<ParticleContainer<NoPayload>>>& a_particles,
                                              const bool a_useStoredCdrConductivity) noexcept
{
  CH_TIME("ItoKMCGodunovStepper::computeCellConductivity(EBAMRCellData, ParticleContainer)");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::computeCellConductivity(EBAMRCellData, ParticleContainer)" << endl;
  }

  Scratch<EBAMRCellData> fluidScratch1 = this->m_amr->template fetchScratch<EBAMRCellData>(
    this->m_fluidRealm,
    this->m_plasmaPhase,
    1,
    this->m_amr->getNumberOfGhostCells());
  Scratch<EBAMRCellData> particleScratch1 = this->m_amr->template fetchScratch<EBAMRCellData>(
    this->m_particleRealm,
    this->m_plasmaPhase,
    1,
    this->m_amr->getNumberOfGhostCells());
  Scratch<EBAMRCellData> particleScratchSum = this->m_amr->template fetchScratch<EBAMRCellData>(
    this->m_particleRealm,
    this->m_plasmaPhase,
    1,
    this->m_amr->getNumberOfGhostCells());

  DataOps::setValue(a_conductivityCell, 0.0);

  // Contribution from Ito solvers. The |Z|-weighted sum is formed on the particle realm and crossed to the
  // fluid realm once: the deposit has to happen per species (each has its own container, and the deposit
  // resets its target rather than incrementing it), but the cross-realm copy does not, and under dual-grid
  // it is a Copier exchange over the whole hierarchy.
  DataOps::setValue(*particleScratchSum, 0.0);

  bool anyItoConductivity = false;

  for (auto solverIt = (this->m_ito)->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<ItoSolver>&        solver  = solverIt();
    const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();

    const int idx = solverIt.index();
    const int Z   = species->getChargeNumber();

    if (Z != 0 && solver->isMobile()) {
      // Deposit on the particle realm. No zeroing first -- the deposition resets a_phi itself.
      depositPointParticlesLikeSolver(solver, *particleScratch1, *a_particles[idx]);

      DataOps::incr(*particleScratchSum, *particleScratch1, 1.0 * std::abs(Z));

      anyItoConductivity = true;
    }
  }

  if (anyItoConductivity) {
    // Zeroed because the copy below fills the valid region only, and DataOps::incr adds the whole FAB. The
    // ghost cells that neither the copy nor the later coarsen/interpolate/exchange reaches -- the ones
    // outside the physical domain -- would otherwise carry whatever the last user of the scratch left there.
    DataOps::setValue(*fluidScratch1, 0.0);

    (this->m_amr)->copyData(*fluidScratch1, *particleScratchSum);
    DataOps::incr(a_conductivityCell, *fluidScratch1, 1.0);
  }

  // Contribution from the CDR solvers, always taken from m_semiImplicitConductivityCDR. The flag decides only
  // whether that buffer is refreshed from the solver states first, which it must not be inside regrid(), where
  // the mobilities it is built from are not valid for the current grids.
  if (!a_useStoredCdrConductivity) {
    this->computeCdrConductivity();
  }

  DataOps::incr(a_conductivityCell, m_semiImplicitConductivityCDR, 1.0);

  // Conductivity is mobility * weight * Q
  DataOps::scale(a_conductivityCell, Units::Qe);

  // Coarsen, update ghost cells and interpolate to centroids. User can ask for bi/tri-linear filtering.
  (this->m_amr)->arithmeticAverage(a_conductivityCell, this->m_fluidRealm, (this->m_plasmaPhase));
  (this->m_amr)->interpGhostPwl(a_conductivityCell, this->m_fluidRealm, (this->m_plasmaPhase));

  // User can choose to filter the conductivity. Need to sync after each smoothing.
  if (m_condFilterNum > 0 && m_condFilterMaxStride > 0) {
    for (int i = 0; i < m_condFilterNum; i++) {
      for (int curStride = 1; curStride <= m_condFilterMaxStride; curStride++) {
        DataOps::filterSmooth(a_conductivityCell, m_condFilterAlpha, curStride, true);

        (this->m_amr)->arithmeticAverage(a_conductivityCell, this->m_fluidRealm, (this->m_plasmaPhase));
        (this->m_amr)->interpGhostPwl(a_conductivityCell, this->m_fluidRealm, (this->m_plasmaPhase));
      }
    }
  }

  (this->m_amr)->interpToCentroids(a_conductivityCell, this->m_fluidRealm, (this->m_plasmaPhase));

  // The sum itself is non-negative, but the CDR part is interpolated across regrids, filterSmooth may smooth
  // it, and interpToCentroids uses stencils with negative weights. Floor after the last of those so that the
  // bound holds where the data is consumed -- a negative conductivity enters the field solve as
  // eps + sigma*dt/eps0 < eps.
  DataOps::floor(a_conductivityCell, 0.0, (this->m_amr)->getVofIterator(this->m_fluidRealm, this->m_plasmaPhase));
}

void
ItoKMCGodunovStepper::computeFaceConductivity(EBAMRFluxData&       a_conductivityFace,
                                              EBAMRIVData&         a_conductivityEB,
                                              const EBAMRCellData& a_conductivityCell) noexcept
{
  CH_TIME("ItoKMCGodunovStepper::computeFaceConductivity");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::computeFaceConductivity" << endl;
  }

  DataOps::setValue(a_conductivityFace, 0.0);
  DataOps::setValue(a_conductivityEB, 0.0);

  // Average the cell-centered conductivity to faces. Note that this includes one "ghost face", which we need
  // because the multigrid solver will interpolate face-centered conductivities to face centroids.
  const Average  average  = Average::Arithmetic;
  const int      tanGhost = 1;
  const Interval interv(0, 0);

  DataOps::averageCellToFace(
    a_conductivityFace,
    a_conductivityCell,
    (this->m_amr)->getDomains(),
    tanGhost,
    interv,
    interv,
    average,
    (this->m_amr)->getFaceIteratorWithTangentialGhosts(this->m_fluidRealm, this->m_plasmaPhase),
    (this->m_amr)->getDomainFaceIteratorWithTangentialGhosts(this->m_fluidRealm, this->m_plasmaPhase, Side::Lo),
    (this->m_amr)->getDomainFaceIteratorWithTangentialGhosts(this->m_fluidRealm, this->m_plasmaPhase, Side::Hi));

  // Set the EB conductivity.
  DataOps::incr(a_conductivityEB,
                a_conductivityCell,
                1.0,
                (this->m_amr)->getVofIterator(this->m_fluidRealm, this->m_plasmaPhase));
}

void
ItoKMCGodunovStepper::computeSemiImplicitRho() noexcept
{
  CH_TIMERS("ItoKMCGodunovStepper::computeSemiImplicitRho");
  CH_TIMER("ItoKMCGodunovStepper::computeSemiImplicitRho::plasma_phase", t1);
  CH_TIMER("ItoKMCGodunovStepper::computeSemiImplicitRho::solid_phase", t2);
  CH_TIMER("ItoKMCGodunovStepper::computeSemiImplicitRho::filter", t3);
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::computeSemiImplicitRho" << endl;
  }

  Scratch<EBAMRCellData> fluidScratch1 = this->m_amr->template fetchScratch<EBAMRCellData>(
    this->m_fluidRealm,
    this->m_plasmaPhase,
    1,
    this->m_amr->getNumberOfGhostCells());
  Scratch<EBAMRCellData> particleScratchSum = this->m_amr->template fetchScratch<EBAMRCellData>(
    this->m_particleRealm,
    this->m_plasmaPhase,
    1,
    this->m_amr->getNumberOfGhostCells());

  // Soft requirement?
  CH_assert(this->m_plasmaPhase == phase::gas);

  const RefCountedPtr<MultiFluidIndexSpace>& mfis        = (this->m_computationalGeometry)->getMfIndexSpace();
  const Vector<Dielectric>&                  dielectrics = (this->m_computationalGeometry)->getDielectrics();

  const bool hasDielectrics = (mfis->numPhases() > 1) && (dielectrics.size() > 0);

  MFAMRCellData& rho    = this->m_fieldSolver->getRho();
  EBAMRCellData  rhoGas = (this->m_amr)->alias(phase::gas, rho);
  EBAMRCellData  rhoSolid;

  if (hasDielectrics) {
    rhoSolid = (this->m_amr)->alias(phase::solid, rho);
  }

  DataOps::setValue(rho, 0.0);

  // Contribution from Ito solvers to the gas-side space charge density. The Z-weighted sum is formed on the
  // particle realm -- where every solver's density already lives -- and crossed to the fluid realm once
  // instead of once per species. See computeCellConductivity(), which does the same for the conductivity.
  CH_START(t1);
  DataOps::setValue(*particleScratchSum, 0.0);

  bool anyItoCharge = false;

  for (auto solverIt = this->m_ito->iterator(); solverIt.ok(); ++solverIt) {
    const RefCountedPtr<ItoSolver>&  solver  = solverIt();
    const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();
    const int                        Z       = species->getChargeNumber();

    if (Z != 0) {
      // The per-species weight stays Z*Qe rather than being factored out of the loop: the terms are then
      // summed in the same order and with the same values as when each was incremented into rhoGas
      // separately, so the result is bit-for-bit what it was before the accumulation moved realms.
      DataOps::incr(*particleScratchSum, solver->getPhi(), 1.0 * Z * Units::Qe);

      anyItoCharge = true;
    }
  }

  if (anyItoCharge) {
    // See computeCellConductivity() for why the landing buffer is zeroed first.
    DataOps::setValue(*fluidScratch1, 0.0);

    (this->m_amr)->copyData(*fluidScratch1, *particleScratchSum);
    DataOps::incr(rhoGas, *fluidScratch1, 1.0);
  }

  // Contribution from CDR equations to the gas-side space charge density.
  DataOps::incr(rhoGas, m_semiImplicitRhoCDR, 1.0);
  CH_STOP(t1);

  // Contribution from gas-side particles that diffused into EBs. This might be necessary near dielectric EBs as a
  // comparatively small correction in the space charge density. There should be no contribution from the CDR solvers
  // because the diffusion-only divergence term was computed using homogeneous Neumann boundary conditions.
  if (hasDielectrics) {
    CH_START(t2);

    const int ghost = (this->m_amr)->getNumberOfGhostCells();

    Scratch<EBAMRCellData> particleScratchSolid = (this->m_amr)
                                                    ->template fetchScratch<EBAMRCellData>(this->m_particleRealm,
                                                                                           phase::solid,
                                                                                           1,
                                                                                           ghost);
    Scratch<EBAMRCellData> particleScratchSumSolid = (this->m_amr)
                                                       ->template fetchScratch<EBAMRCellData>(this->m_particleRealm,
                                                                                              phase::solid,
                                                                                              1,
                                                                                              ghost);
    Scratch<EBAMRCellData> fluidScratchSolid = (this->m_amr)
                                                 ->template fetchScratch<EBAMRCellData>(this->m_fluidRealm,
                                                                                        phase::solid,
                                                                                        1,
                                                                                        ghost);

    DataOps::setValue(*particleScratchSumSolid, 0.0);

    bool anySolidCharge = false;

    for (auto solverIt = (this->m_ito)->iterator(); solverIt.ok(); ++solverIt) {
      const RefCountedPtr<ItoSolver>&  solver  = solverIt();
      const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();
      const int                        Z       = species->getChargeNumber();

      if (Z != 0) {
        // The cut-cell strategy is a literal here, and must stay one: this deposits onto phase::solid, whose
        // ebisbox.normal() points into the SOLID. Routing a solver's own setting here would mirror across the
        // same embedded boundary with the fluid side swapped, pushing particles that were deliberately placed
        // inside the dielectric back out into the gas. NGP reproduces the historical behaviour exactly.
        //
        // No zeroing first -- the deposition resets its target itself.
        (this->m_amr)
          ->depositWeight(*particleScratchSolid,
                          this->m_particleRealm,
                          phase::solid,
                          *m_rhoDaggerParticles[solverIt.index()],
                          DepositionType::CIC,
                          CoarseFineDeposition::Halo,
                          IrregularDeposition::NGP);

        // Weighted per species, not once at the end -- see the gas-phase loop above.
        DataOps::incr(*particleScratchSumSolid, *particleScratchSolid, 1.0 * Z * Units::Qe);

        anySolidCharge = true;
      }
    }

    if (anySolidCharge) {
      // See computeCellConductivity() for why the landing buffer is zeroed first.
      DataOps::setValue(*fluidScratchSolid, 0.0);

      (this->m_amr)->copyData(*fluidScratchSolid, *particleScratchSumSolid);
      DataOps::incr(rhoSolid, *fluidScratchSolid, 1.0);
    }

    // Space charge of the solid species, at the start of the step. Their conductivity is not in the semi-implicit
    // field solve.
    for (auto solverIt = (this->m_cdrSolid)->iterator(); solverIt.ok(); ++solverIt) {
      const int Z = solverIt()->getSpecies()->getChargeNumber();

      if (Z != 0) {
        DataOps::incr(rhoSolid, solverIt()->getPhi(), 1.0 * Z * Units::Qe);
      }
    }

    CH_STOP(t2);
  }

  // Sync across levels
  this->m_amr->arithmeticAverage(rho, this->m_fluidRealm);
  this->m_amr->interpGhostPwl(rho, this->m_fluidRealm);

  // User can choose to filter the space charge density. Need to sync after each smoothing.
  if (m_rhoFilterNum > 0 && m_rhoFilterMaxStride > 0) {
    CH_START(t3);
    for (int i = 0; i < m_rhoFilterNum; i++) {
      for (int curStride = 1; curStride <= m_rhoFilterMaxStride; curStride++) {

        DataOps::filterSmooth(rhoGas, m_rhoFilterAlpha, curStride, true);

        this->m_amr->arithmeticAverage(rhoGas, this->m_fluidRealm, this->m_plasmaPhase);
        this->m_amr->interpGhost(rhoGas, this->m_fluidRealm, this->m_plasmaPhase);
      }
    }
    CH_STOP(t3);
  }

  // Put data on centroids.
  this->m_amr->interpToCentroids(rhoGas, this->m_fluidRealm, phase::gas);
  if (hasDielectrics) {
    this->m_amr->interpToCentroids(rhoSolid, this->m_fluidRealm, phase::solid);
  }
}

void
ItoKMCGodunovStepper::setupSemiImplicitPoisson(const EBAMRFluxData& a_conductivityFace,
                                               const EBAMRIVData&   a_conductivityEB,
                                               const Real           a_dt) noexcept
{
  CH_TIME("ItoKMCGodunovStepper::setupSemiImplicitPoisson");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::setupSemiImplicitPoisson" << endl;
  }

  // Set coefficients as usual
  (this->m_fieldSolver)->setPermittivities();

  // Get the permittivities
  MFAMRCellData& permCell = (this->m_fieldSolver)->getPermittivityCell();
  MFAMRFluxData& permFace = (this->m_fieldSolver)->getPermittivityFace();
  MFAMRIVData&   permEB   = (this->m_fieldSolver)->getPermittivityEB();

  // Get handles to the gas-phase permittivities.
  EBAMRFluxData permFaceGas = (this->m_amr)->alias((this->m_plasmaPhase), permFace);
  EBAMRIVData   permEBGas   = (this->m_amr)->alias((this->m_plasmaPhase), permEB);

  // Increment the field solver permittivities by a_factor*sigma. After this, the "permittivities" are
  // given by epsr + a_factor*sigma
  DataOps::incr(permFaceGas, a_conductivityFace, a_dt / Units::eps0);
  DataOps::incr(permEBGas,
                a_conductivityEB,
                a_dt / Units::eps0,
                (this->m_amr)->getVofIterator(this->m_fluidRealm, this->m_plasmaPhase));

  // Coarsen coefficients.
  (this->m_amr)->arithmeticAverage(permFaceGas, this->m_fluidRealm, (this->m_plasmaPhase));
  (this->m_amr)->arithmeticAverage(permEBGas, this->m_fluidRealm, (this->m_plasmaPhase));

  // Set up the solver with the "permittivities"
  (this->m_fieldSolver)->setSolverPermittivities(permCell, permFace, permEB);
}

void
ItoKMCGodunovStepper::removeCoveredPointParticles(Vector<RefCountedPtr<ParticleContainer<NoPayload>>>& a_particles,
                                                  const EBRepresentation                               a_representation,
                                                  const Real a_tolerance) const noexcept
{
  CH_TIME("ItoKMCGodunovStepper::removeCoveredPointParticles");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::removeCoveredPointParticles" << endl;
  }

  for (int i = 0; i < a_particles.size(); i++) {
    if (a_particles[i] != nullptr) {
      ParticleContainer<NoPayload>& particles = *a_particles[i];

      switch (a_representation) {
      case EBRepresentation::Discrete: {
        (this->m_amr)->removeCoveredParticlesDiscrete(particles, (this->m_plasmaPhase), a_tolerance);

        break;
      }
      case EBRepresentation::ImplicitFunction: {
        (this->m_amr)->removeCoveredParticlesIF(particles, (this->m_plasmaPhase), a_tolerance);

        break;
      }
      case EBRepresentation::Voxel: {
        (this->m_amr)->removeCoveredParticlesVoxels(particles, (this->m_plasmaPhase));

        break;
      }
      default: {
        MayDay::Error("ItoKMCGodunovStepper::removeCoveredParticles - logic bust");
      }
      }
    }
  }
}

void
ItoKMCGodunovStepper::copyConductivityParticles(
  Vector<RefCountedPtr<ParticleContainer<NoPayload>>>& a_conductivityParticles) noexcept
{
  CH_TIME("ItoKMCGodunovStepper::copyConductivityParticles");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::copyConductivityParticles" << endl;
  }

  // Clear particles first.
  this->clearPointParticles(a_conductivityParticles, SpeciesSubset::All);

  for (auto solverIt = (this->m_ito)->iterator(); solverIt.ok(); ++solverIt) {
    const RefCountedPtr<ItoSolver>&  solver  = solverIt();
    const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();

    const int idx = solverIt.index();
    const int Z   = species->getChargeNumber();

    if (Z != 0 && solver->isMobile()) {
      const ParticleContainer<ItoParticle>& solverParticles = solver->getParticles(ItoSolver::WhichContainer::Bulk);

      for (int lvl = 0; lvl <= (this->m_amr)->getFinestLevel(); lvl++) {
        const DisjointBoxLayout& dbl = (this->m_amr)->getGrids((this->m_particleRealm))[lvl];
        const DataIterator&      dit = dbl.dataIterator();

        const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
        for (int mybox = 0; mybox < nbox; mybox++) {
          const DataIndex& din = dit[mybox];

          const ParticleSoA<ItoParticle>& leaf = solverParticles[lvl][din];

          ParticleSoA<NoPayload>& pointParticles = (*a_conductivityParticles[idx])[lvl][din];
          ParticleSoA<NoPayload>& irregParticles = (*m_irregularParticles[idx])[lvl][din];

          // One point particle per particle, plus whatever the catenate below brings. Reserved in one go
          // because reserve() sizes the capacity exactly: reserving only the loop's own count would leave
          // the container full, and the catenate would immediately reallocate it.
          pointParticles.reserve(pointParticles.size() + leaf.size() + irregParticles.size());

          for (std::size_t i = 0; i < leaf.size(); i++) {
            const RealVect pos      = leaf.position(i);
            const Real     weight   = leaf.weight(i);
            const Real     mobility = leaf.template get<&ItoParticle::mobility>(i);

            pointParticles.append(pos, weight * mobility);
          }

          pointParticles.catenate(irregParticles);
        }
      }
    }
  }
}

bool
ItoKMCGodunovStepper::solvePoisson() noexcept
{
  CH_TIME("ItoKMCGodunovStepper::solvePoisson()");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::solvePoisson()" << endl;
  }

  // Solve the Poisson equation and compute the cell-centered electric field.
  MFAMRCellData& phi   = this->m_fieldSolver->getPotential();
  MFAMRCellData& rho   = this->m_fieldSolver->getRho();
  EBAMRIVData&   sigma = this->m_sigmaSolver->getPhi();

  const bool converged = (this->m_fieldSolver)->solve(phi, rho, sigma, false);

  (this->m_fieldSolver)->computeElectricField();

  // Copy the electric field to appropriate data holders and perform center-to-centroid
  // interpolation.
  EBAMRCellData E;
  (this->m_amr)->allocatePointer(E, this->m_fluidRealm);
  (this->m_amr)->alias(E, this->m_plasmaPhase, (this->m_fieldSolver)->getElectricField());

  // Fluid realm
  (this->m_amr)->copyData(this->m_electricFieldFluid, E);
  (this->m_amr)->conservativeAverage(this->m_electricFieldFluid, this->m_fluidRealm, this->m_plasmaPhase);
  (this->m_amr)->interpGhostPwl(this->m_electricFieldFluid, this->m_fluidRealm, this->m_plasmaPhase);
  (this->m_amr)->interpToCentroids(this->m_electricFieldFluid, this->m_fluidRealm, this->m_plasmaPhase);

  // Particle realm
  (this->m_amr)->copyData(this->m_electricFieldParticle, E);
  (this->m_amr)->conservativeAverage(this->m_electricFieldParticle, this->m_particleRealm, this->m_plasmaPhase);
  (this->m_amr)->interpGhostPwl(this->m_electricFieldParticle, this->m_particleRealm, this->m_plasmaPhase);
  (this->m_amr)->interpToCentroids(this->m_electricFieldParticle, this->m_particleRealm, this->m_plasmaPhase);

  return converged;
}

void
ItoKMCGodunovStepper::advanceEulerMaruyama(const Real a_dt) noexcept
{
  CH_TIME("ItoKMCGodunovStepper::advanceEulerMaruyama");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::advanceEulerMaruyama" << endl;
  }

  // Store X^k positions.
  this->setOldPositions();

  // Compute the explicit displacement -- the diffusion hop plus the lagged dt*grad(D) drift. This copies onto
  // m_rhoDaggerParticles and stores the displacement on the full particles. We need to remap the particle
  // species that moved.
  this->barrier();
  m_timer.startEvent("Diffuse particles");
  this->diffuseParticlesEulerMaruyama(m_rhoDaggerParticles, a_dt);
  this->remapPointParticles(m_rhoDaggerParticles, SpeciesSubset::ChargedDiffusive);
  m_timer.stopEvent("Diffuse particles");

  // kappa*div(D*grad(phi)) of the diffusive CDR species, from the explicit diffusion advance to the Euler-Maruyama
  // step. The entries of the other species are null.
  const int numCdrSpecies = (this->m_physics)->getNumCdrSpecies();

  std::vector<Scratch<EBAMRCellData>> cdrDivDScratch;
  cdrDivDScratch.reserve(numCdrSpecies);

  Vector<EBAMRCellData*> cdrDivD(numCdrSpecies, nullptr);

  for (auto solverIt = (this->m_cdr)->iterator(); solverIt.ok(); ++solverIt) {
    if (solverIt()->isDiffusive()) {
      cdrDivDScratch.emplace_back((this->m_amr)
                                    ->template fetchScratch<EBAMRCellData>(this->m_fluidRealm,
                                                                           this->m_plasmaPhase,
                                                                           1,
                                                                           (this->m_amr)->getNumberOfGhostCells()));

      cdrDivD[solverIt.index()] = &(*cdrDivDScratch.back());
    }
  }

  // Perform the diffusive CDR advance.
  this->barrier();
  m_timer.startEvent("Diffuse CDR");
  this->computeDiffusionTermCDR(cdrDivD, m_semiImplicitRhoCDR, a_dt);
  m_timer.stopEvent("Diffuse CDR");

  // Compute the conductivity on the mesh. This deposits q_e * Z * w * mu on the mesh.
  this->barrier();
  m_timer.startEvent("Compute conductivities");
  this->copyConductivityParticles(m_conductivityParticles);
  {
    Scratch<EBAMRCellData> conductivityCell = (this->m_amr)
                                                ->template fetchScratch<EBAMRCellData>(
                                                  this->m_fluidRealm,
                                                  this->m_plasmaPhase,
                                                  1,
                                                  (this->m_amr)->getNumberOfGhostCells());
    Scratch<EBAMRFluxData> conductivityFace = (this->m_amr)
                                                ->template fetchScratch<EBAMRFluxData>(
                                                  this->m_fluidRealm,
                                                  this->m_plasmaPhase,
                                                  1,
                                                  (this->m_amr)->getNumberOfGhostCells());
    Scratch<EBAMRIVData> conductivityEB = (this->m_amr)
                                            ->template fetchScratch<EBAMRIVData>(
                                              this->m_fluidRealm,
                                              this->m_plasmaPhase,
                                              1,
                                              (this->m_amr)->getNumberOfGhostCells());

    this->computeConductivities(conductivityCell, conductivityFace, conductivityEB, m_conductivityParticles, false);
    m_timer.stopEvent("Compute conductivities");

    // Set up the semi-implicit Poisson solver with the computed conductivities.
    this->barrier();
    m_timer.startEvent("Setup Poisson");
    this->setupSemiImplicitPoisson(conductivityFace, conductivityEB, a_dt);
    m_timer.stopEvent("Setup Poisson");
  }

  // Compute space charge density arising from the displaced particle positions X^k + sqrt(2*D*dt)*W + dt*grad(D).
  // Only need to do the diffusive and charged species.
  this->barrier();
  m_timer.startEvent("Deposit point particles");
  this->depositPointParticles(m_rhoDaggerParticles, SpeciesSubset::Charged);
  this->computeSemiImplicitRho();
  m_timer.stopEvent("Deposit point particles");

  // Solve the semi-implicit Poisson equation.
  this->barrier();
  m_timer.startEvent("Solve Poisson");
  const bool converged = this->solvePoisson();
  if (!converged) {
    const std::string errMsg = "ItoKMCGodunovStepper::advanceEulerMaruyama - Poisson solve did not converge";

    pout() << errMsg << endl;

    if (this->m_abortOnFailure) {
      MayDay::Error(errMsg.c_str());
    }
  }
  m_timer.stopEvent("Solve Poisson");

  // Recompute velocities with the new electric field. This interpolates the velocities to the current particle
  // positions, i.e. we compute V^(k+1)(X^k) = mu^k * E^(k+1)(X^k)
  this->barrier();
  m_timer.startEvent("Step-compute v");
#if 1 // This is what the algorithm says.
  this->setCdrVelocityFunctions();
  this->setItoVelocityFunctions();
  (this->m_ito)->interpolateVelocities();
  this->multiplyCdrVelocitiesByMobilities();
#else // Have to use this for LEA - need to debug.
  this->computeDriftVelocities();
#endif
  m_timer.stopEvent("Step-compute v");

  // Finalize the Euler-Maruyama update.
  this->barrier();
  m_timer.startEvent("Euler-Maruyama step");
  this->stepEulerMaruyamaParticles(a_dt);
  this->stepEulerMaruyamaCDR(cdrDivD, a_dt);
  m_timer.stopEvent("Euler-Maruyama step");

  // Transport the solid species in the new field.
  this->barrier();
  m_timer.startEvent("Solid species step");
  this->advanceSolidSpecies(a_dt);
  m_timer.stopEvent("Solid species step");
}

void
ItoKMCGodunovStepper::diffuseParticlesEulerMaruyama(
  Vector<RefCountedPtr<ParticleContainer<NoPayload>>>& a_rhoDaggerParticles,
  const Real                                           a_dt) noexcept
{
  CH_TIME("ItoKMCGodunovStepper::diffuseParticlesEulerMaruyama");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::diffuseParticlesEulerMaruyama" << endl;
  }

  this->clearPointParticles(a_rhoDaggerParticles, SpeciesSubset::All);

  // Hops that would have carried a particle, or its charge, inside the boundary and were corrected instead.
  long long numCrossings     = 0;
  long long numTotalTested   = 0;
  long long numReflectFailed = 0;

  for (auto solverIt = (this->m_ito)->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<ItoSolver>&        solver  = solverIt();
    const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();

    const int idx = solverIt.index();

    const bool mobile    = solver->isMobile();
    const bool diffusive = solver->isDiffusive();
    const int  Z         = species->getChargeNumber();

    const auto& diffusionFunction = (this->m_physics)->getItoDiffusionFunctions()[idx];

    // The grad(D) drift correction. An Ito-interpretation Euler-Maruyama update with a drift of v alone
    // transports the flux v*n - grad(D*n); the drift has to be v + grad(D) for the particles to transport
    // v*n - D*grad(n), which is what CdrSolver integrates.
    //
    // The correction belongs here, with the hop, and not in the particle velocities: it is lagged and
    // independent of E^(k+1), so it goes into the explicit half of the semi-implicit split, where the
    // rho^dagger deposit accounts for it exactly. Putting it in the velocities would add a term that is not
    // proportional to E^(k+1) to the implicit half, which is the half the semi-implicit Poisson operator was
    // built for. This mirrors what computeDiffusionTermCDR does with the explicit dt*div(D*grad(phi^k)).
    const bool gradientDrift = diffusive && solver->isDiffusionGradientDrift();

    std::optional<Scratch<EBAMRCellData>> diffusionGradient;

    if (gradientDrift) {
      diffusionGradient.emplace((this->m_amr)
                                  ->template fetchScratch<EBAMRCellData>(this->m_particleRealm,
                                                                         this->m_plasmaPhase,
                                                                         SpaceDim,
                                                                         (this->m_amr)->getNumberOfGhostCells()));

      solver->computeDiffusionGradient(*diffusionGradient);
    }

    for (int lvl = 0; lvl <= (this->m_amr)->getFinestLevel(); lvl++) {
      const DisjointBoxLayout& dbl = (this->m_amr)->getGrids((this->m_particleRealm))[lvl];
      const DataIterator&      dit = dbl.dataIterator();

      // For the boundary test on the diffusion hop below. The intersection algorithm and its path-march length come
      // from the solver that owns the particles, so that the crossing point reflection mirrors about and the one the
      // absorption test finds later in the advance are located the same way.
      const RefCountedPtr<BaseIF>& baseif          = (this->m_amr)->getBaseImplicitFunction(this->m_plasmaPhase);
      const RealVect               dx              = (this->m_amr)->getDx()[lvl];
      const EBIntersection         intersectionAlg = solver->getIntersectionAlgorithm();
      const Real                   bisectStep      = solver->getBisectionStep();

      const bool checkEB = (m_diffusiveDeposit != DiffusiveDeposit::Inside) && !baseif.isNull();

      // Where a deposit displaced from the particle lands. In an axisymmetric build a displacement that carries the
      // charge through r = 0 continues on the other side of the axis, at the radius |r|.
      const auto depositPosition = [](const RealVect& a_position) -> RealVect {
        RealVect position = a_position;
#ifdef CD_RZ
        position[0] = std::abs(position[0]);
#endif
        return position;
      };

      // ReflectIto is the one setting that corrects the particle's displacement rather than only its deposit.
      const bool correctTrajectory = (m_diffusiveDeposit == DiffusiveDeposit::ReflectIto);

      auto& particles = solver->getParticles(ItoSolver::WhichContainer::Bulk)[lvl];

      const int nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : numCrossings, numTotalTested, numReflectFailed)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        ParticleSoA<ItoParticle>& leaf           = particles[din];
        ParticleSoA<NoPayload>&   pointParticles = (*a_rhoDaggerParticles[idx])[lvl][din];

        // A depositing species produces exactly one point particle per particle -- in the first pass if its
        // displacement stayed in the fluid, otherwise in one of the two correction passes below, never both.
        // The count is therefore known here, and reserving it keeps the appends from walking the doubling
        // ladder: growing from 16 to a patch's population copies the arena roughly twice over, every step.
        if (Z != 0) {
          pointParticles.reserve(pointParticles.size() + leaf.size());
        }

        // Puts (grad D)(X_p) on the scratch vector columns. Those columns are also where the total explicit
        // displacement ends up, so each particle's gradient is read into a local below before being
        // overwritten, within the same loop iteration.
        if (gradientDrift) {
          solver->interpolateDiffusionGradient(lvl, din, (*(**diffusionGradient)[lvl])[din]);
        }

        // The trajectory and the deposit are corrected independently, and are only the same correction when the
        // deposit carries the hop. Two crossing lists rather than one, because a particle can cross on one
        // displacement and not the other: with the hop left out of rho^dagger the deposit moves by dt*grad(D)
        // alone, which can land inside the solid on its own or fail to when the full hop would have. Only the
        // crossings are carried, so both stay empty -- and unallocated -- for every box away from the geometry.
        const bool depositFollowsHop = correctTrajectory && m_rhoDaggerHop;

        // Particles whose own displacement crossed. Filled only when the trajectory is corrected.
        std::vector<std::size_t> hopCrossings;
        std::vector<Real>        hopCrossingsFOld;

        // Charged particles whose DEPOSIT displacement crossed, when the deposit does not simply follow the
        // corrected trajectory. Carries that displacement, which is not recoverable from the scratch columns.
        std::vector<std::size_t> depositCrossings;
        std::vector<Real>        depositCrossingsFOld;
        std::vector<RealVect>    depositCrossingsDisp;

        // First pass: the displacement for every particle, and the cheap test for whether it crossed.
        for (std::size_t i = 0; i < leaf.size(); i++) {
          const Real     weight = leaf.weight(i);
          const RealVect pos    = leaf.position(i);

          // Compute a particle hop and store it on the run-time storage. The DiffusionFunction reads payload
          // columns (diffusion/velocity/scratch), so materialize the payload via gather(). Note that the
          // scratch vector columns hold grad(D) at this point, which a custom diffusion model may use.
          const ItoParticle p   = leaf.gather(i);
          RealVect          hop = diffusive ? diffusionFunction(p, a_dt) : RealVect::Zero;

#ifdef CD_RZ
          // In an axisymmetric build the particle stands for a ring, and the hop is a step in three dimensions from
          // (r, 0, z): its components in r and z are those drawn above, and the one out of the plane has the same
          // spread, sqrt(2 D dt). The step projected back onto (r, z) is the hop taken.
          if (hop != RealVect::Zero) {
            const Real sigma = std::sqrt(2.0 * static_cast<Real>(p.diffusion) * a_dt);
            const Real x     = pos[0] + hop[0];
            const Real y     = sigma * Random::getNormal01();

            hop[0] = std::sqrt(x * x + y * y) - pos[0];
          }
#endif

          const RealVect gradD = gradientDrift ? RealVect(D_DECL(p.scratch_x, p.scratch_y, p.scratch_z))
                                               : RealVect::Zero;

          // The total explicit displacement: the stochastic hop plus the lagged grad(D) drift. Under ReflectIto the
          // second pass may correct this in place; under every other setting it is already final and the boundary
          // handling touches only where the charge is deposited.
          const RealVect disp = hop + a_dt * gradD;

          D_DECL(leaf.template get<&ItoParticle::scratch_x>(i) = static_cast<ParticleReal>(disp[0]),
                 leaf.template get<&ItoParticle::scratch_y>(i) = static_cast<ParticleReal>(disp[1]),
                 leaf.template get<&ItoParticle::scratch_z>(i) = static_cast<ParticleReal>(disp[2]));

          // What the rho^dagger deposit displaces by. The hop can be left out of it while the particle still takes
          // it; the grad(D) drift never is, being deterministic mean transport that the explicit half must account
          // for.
          const RealVect depositDisp = m_rhoDaggerHop ? disp : a_dt * gradD;

          const bool deposits = (Z != 0);

          if (!checkEB) {
            if (deposits) {
              pointParticles.append(depositPosition(pos + depositDisp), weight);
            }

            continue;
          }

          // A sign CHANGE rather than a sign, so nothing here assumes which side the implicit function calls
          // positive. pos is known to be in the fluid because the particle is there now.
          const Real fOld = baseif->value(pos);

          const auto crosses = [&](const RealVect& a_disp) -> bool {
            return fOld * baseif->value(pos + a_disp) < 0.0;
          };

          // The trajectory correction, which only ReflectIto applies, and which applies to every species rather
          // than only those that deposit.
          bool hopCrossed = false;

          if (correctTrajectory) {
            numTotalTested++;

            hopCrossed = crosses(disp);

            if (hopCrossed) {
              hopCrossings.push_back(i);
              hopCrossingsFOld.push_back(fOld);
            }
          }

          if (!deposits) {
            continue;
          }

          // The deposit. It follows the corrected trajectory when it carries the hop, and is otherwise tested and
          // corrected on its own displacement -- which is the case the trajectory test cannot stand in for.
          if (depositFollowsHop) {
            if (!hopCrossed) {
              pointParticles.append(depositPosition(pos + depositDisp), weight);
            }
          }
          else {

            // A second, genuinely distinct test when the deposit does not carry the hop, so it counts separately.
            numTotalTested++;

            if (crosses(depositDisp)) {
              depositCrossings.push_back(i);
              depositCrossingsFOld.push_back(fOld);
              depositCrossingsDisp.push_back(depositDisp);
            }
            else {
              pointParticles.append(depositPosition(pos + depositDisp), weight);
            }
          }
        }

        // Second pass, trajectories: mirror the particle's own displacement about the boundary. Zero is
        // unambiguous -- a displacement that crossed cannot reflect to exactly no displacement, so it is the
        // routine reporting that it could not place the particle back in the fluid, and cancelling the hop is
        // always safe from a position known to be there.
        for (std::size_t k = 0; k < hopCrossings.size(); k++) {
          const std::size_t i    = hopCrossings[k];
          const Real        fOld = hopCrossingsFOld[k];

          const RealVect pos  = leaf.position(i);
          const RealVect disp = RealVect(D_DECL(leaf.template get<&ItoParticle::scratch_x>(i),
                                                leaf.template get<&ItoParticle::scratch_y>(i),
                                                leaf.template get<&ItoParticle::scratch_z>(i)));

          numCrossings++;

          const RealVect correctedDisp = this->reflectDiffusionHop(pos, disp, fOld, dx, intersectionAlg, bisectStep);

          if (correctedDisp == RealVect::Zero) {
            numReflectFailed++;
          }

          D_DECL(leaf.template get<&ItoParticle::scratch_x>(i) = static_cast<ParticleReal>(correctedDisp[0]),
                 leaf.template get<&ItoParticle::scratch_y>(i) = static_cast<ParticleReal>(correctedDisp[1]),
                 leaf.template get<&ItoParticle::scratch_z>(i) = static_cast<ParticleReal>(correctedDisp[2]));

          // The deposit rides along when it carries the hop; otherwise it was handled on its own displacement.
          if (Z != 0 && depositFollowsHop) {
            pointParticles.append(depositPosition(pos + correctedDisp), leaf.weight(i));
          }
        }

        // Second pass, deposits: create the point particle at the position it keeps. Cancel deposits at the
        // pre-hop position, which conserves the charge but biases the density towards where it started, and a
        // reflection that could not reach the fluid falls through to the same place.
        for (std::size_t k = 0; k < depositCrossings.size(); k++) {
          const std::size_t i           = depositCrossings[k];
          const Real        fOld        = depositCrossingsFOld[k];
          const RealVect    depositDisp = depositCrossingsDisp[k];

          const RealVect pos = leaf.position(i);

          numCrossings++;

          RealVect correctedDisp = RealVect::Zero;

          if (m_diffusiveDeposit != DiffusiveDeposit::Cancel) {
            correctedDisp = this->reflectDiffusionHop(pos, depositDisp, fOld, dx, intersectionAlg, bisectStep);

            if (correctedDisp == RealVect::Zero) {
              numReflectFailed++;
            }
          }

          pointParticles.append(depositPosition(pos + correctedDisp), leaf.weight(i));
        }
      }
    }
  }

  // Reduced unconditionally: these are collectives and the condition below is not one.
  numCrossings     = ParallelOps::sum(numCrossings);
  numTotalTested   = ParallelOps::sum(numTotalTested);
  numReflectFailed = ParallelOps::sum(numReflectFailed);

  if (this->m_verbosity > 5 && numTotalTested > 0) {
    const std::string what = (m_diffusiveDeposit == DiffusiveDeposit::ReflectIto) ? "particle hops"
                                                                                  : "rho^dagger deposits";

    pout() << this->m_name + "::diffuseParticlesEulerMaruyama - "
           << ((m_diffusiveDeposit == DiffusiveDeposit::Cancel) ? "cancelled " : "reflected ") << numCrossings << " of "
           << numTotalTested << " " << what << " (" << (100.0 * numCrossings) / numTotalTested
           << "%) that would have crossed the EB";

    if (m_diffusiveDeposit != DiffusiveDeposit::Cancel) {
      pout() << "; " << numReflectFailed << " could not be reflected into the fluid and were cancelled";
    }

    pout() << endl;
  }
}

void
ItoKMCGodunovStepper::computeDiffusionTermCDR(Vector<EBAMRCellData*>& a_cdrDivD,
                                              EBAMRCellData&          a_semiImplicitRhoCDR,
                                              const Real              a_dt) noexcept
{
  CH_TIME("ItoKMCGodunovStepper::diffuseCDREulerMaruyama");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::diffuseCDREulerMaruyama" << endl;
  }

  Scratch<EBAMRCellData> fluidScratch1 = this->m_amr->template fetchScratch<EBAMRCellData>(
    this->m_fluidRealm,
    this->m_plasmaPhase,
    1,
    this->m_amr->getNumberOfGhostCells());

  DataOps::setValue(a_semiImplicitRhoCDR, 0.0);

  for (auto solverIt = this->m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const RefCountedPtr<CdrSolver>&  solver  = solverIt();
    const RefCountedPtr<CdrSpecies>& species = solver->getSpecies();

    const int index = solverIt.index();
    const int Z     = species->getChargeNumber();

    const EBAMRCellData& phi = solver->getPhi();

    // Compute the conservative finite-volume approximation to kappa*div(D*grad(phi)). It is stabilized together with
    // the advective term in stepEulerMaruyamaCDR, since the two enter the same update.
    if (solver->isDiffusive()) {
      solver->computeDivD(*a_cdrDivD[index], solver->getPhi(), a_dt, true, false, false);
    }

    // Update the space charge density arising from the update phi^dagger = phi^k + dt * div(D*grad(phi^k)), with the
    // diffusive term stabilized on its own. stepEulerMaruyamaCDR stabilizes the advective and diffusive terms together,
    // which with state redistribution is not the same as stabilizing them separately: the diffusive part of the update
    // differs from the one that the field solve sees by the difference of the stabilizations. Hybrid (volume)
    // redistribution is linear, so there the two agree up to round-off.
    if (Z != 0) {
      DataOps::incr(a_semiImplicitRhoCDR, phi, 1.0 * Z);
      if (solver->isDiffusive()) {
        DataOps::copy(*fluidScratch1, *a_cdrDivD[index]);

        solver->redistributeDivergence(*fluidScratch1, phi, -a_dt);

        DataOps::incr(a_semiImplicitRhoCDR, *fluidScratch1, 1.0 * Z * a_dt);
      }
    }
  }

  DataOps::scale(a_semiImplicitRhoCDR, Units::Qe);

  this->m_amr->arithmeticAverage(a_semiImplicitRhoCDR, this->m_fluidRealm, this->m_plasmaPhase);
  this->m_amr->interpGhostPwl(a_semiImplicitRhoCDR, this->m_fluidRealm, this->m_plasmaPhase);
}

void
ItoKMCGodunovStepper::stepEulerMaruyamaParticles(const Real a_dt) noexcept
{
  CH_TIME("ItoKMCGodunovStepper::stepEulerMaruyamaParticles");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::stepEulerMaruyamaParticles" << endl;
  }

  for (auto solverIt = (this->m_ito)->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<ItoSolver>& solver = solverIt();

    const bool mobile    = solver->isMobile();
    const bool diffusive = solver->isDiffusive();

    const Real f = mobile ? a_dt : 0.0;
    const Real g = diffusive ? 1.0 : 0.0;

    if (mobile || diffusive) {
      for (int lvl = 0; lvl <= (this->m_amr)->getFinestLevel(); lvl++) {
        const DisjointBoxLayout& dbl = (this->m_amr)->getGrids((this->m_particleRealm))[lvl];
        const DataIterator&      dit = dbl.dataIterator();

        auto& particles = solver->getParticles(ItoSolver::WhichContainer::Bulk)[lvl];

        const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
        for (int mybox = 0; mybox < nbox; mybox++) {
          const DataIndex& din = dit[mybox];

          ParticleSoA<ItoParticle>& leaf = particles[din];

          double* const pos[SpaceDim] = {
            D_DECL(leaf.positionColumn(0), leaf.positionColumn(1), leaf.positionColumn(2))};
          double* const       oldPos[SpaceDim] = {D_DECL(leaf.template column<&ItoParticle::old_x>(),
                                                   leaf.template column<&ItoParticle::old_y>(),
                                                   leaf.template column<&ItoParticle::old_z>())};
          ParticleReal* const vel[SpaceDim]    = {D_DECL(leaf.template column<&ItoParticle::vx>(),
                                                      leaf.template column<&ItoParticle::vy>(),
                                                      leaf.template column<&ItoParticle::vz>())};
          ParticleReal* const disp[SpaceDim]   = {D_DECL(leaf.template column<&ItoParticle::scratch_x>(),
                                                       leaf.template column<&ItoParticle::scratch_y>(),
                                                       leaf.template column<&ItoParticle::scratch_z>())};

          ParticleLoops::loop(leaf, [&](const std::size_t i) {
            // Add in the advective contribution and the explicit displacement (hop + dt*grad(D)).
            for (int dir = 0; dir < SpaceDim; dir++) {
              pos[dir][i] = oldPos[dir][i] + f * vel[dir][i] + g * disp[dir][i];
            }

#ifdef CD_RZ
            // A particle that the step carries through r = 0 continues on the other side of the axis, at the radius
            // |r|. The axis is not a boundary, so it must not reach the domain intersection test with r < 0.
            pos[0][i] = std::abs(pos[0][i]);
#endif
          });
        }
      }
    }
  }
}

void
ItoKMCGodunovStepper::stepEulerMaruyamaCDR(const Vector<EBAMRCellData*>& a_cdrDivD, const Real a_dt) noexcept
{
  CH_TIME("ItoKMCGodunovStepper::stepEulerMaruyamaCDR");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::stepEulerMaruyamaCDR" << endl;
  }

  Scratch<EBAMRCellData> fluidScratch1 = this->m_amr->template fetchScratch<EBAMRCellData>(
    this->m_fluidRealm,
    this->m_plasmaPhase,
    1,
    this->m_amr->getNumberOfGhostCells());

  for (auto solverIt = (this->m_cdr)->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<CdrSolver>& solver = solverIt();

    const int index = solverIt.index();

    EBAMRCellData& phi = solver->getPhi();

    // A diffusive solver arrives here already synchronized and does not pay for it again. Its coarse valid
    // cells were averaged after the last write to phi -- by coarsenCDRSolvers() at the end of the reaction
    // advance, or by resolveSecondaryEmissionEB(), or by CdrSolver::regrid()/initialData() on the entry
    // paths -- and its ghost cells were filled earlier in THIS step by CdrMultigrid::computeDivD(), which
    // interpolates them itself before differencing. Nothing writes phi in between. A solver that is mobile
    // but not diffusive gets no computeDivD, so it still needs the fill before computeDivF reads across
    // patch boundaries.
    if (!solver->isDiffusive()) {
      this->m_amr->conservativeAverage(phi, this->m_fluidRealm, this->m_plasmaPhase);
      this->m_amr->interpGhostPwl(phi, this->m_fluidRealm, this->m_plasmaPhase);
    }

    // The update is phi^(k+1) = phi^k - dt*(div(F) - div(D*grad(phi))). The advective and diffusive terms are added
    // together as conservative divergences and then stabilized once, since the cut-cell stabilization of a sum is not
    // the sum of the stabilizations (see EBRedistribution).
    if (solver->isMobile() || solver->isDiffusive()) {
      DataOps::setValue(*fluidScratch1, 0.0);

      // Compute the FV approximation to kappa*div(F). If the underlying CDR solver is a CTU solver, we also add in the
      // transverse terms. The BC comes later.
      if (solver->isMobile()) {
        DataOps::setValue(solver->getEbFlux(), 0.0);

        solver->computeDivF(*fluidScratch1, phi, a_dt, a_dt, true, true, true);
      }

      // Subtract kappa*div(D*grad(phi)) from computeDiffusionTermCDR.
      if (solver->isDiffusive()) {
        DataOps::incr(*fluidScratch1, *a_cdrDivD[index], -1.0);
      }

      solver->redistributeDivergence(*fluidScratch1, phi, a_dt);

      DataOps::incr(phi, *fluidScratch1, -a_dt);
    }

    DataOps::floor(phi, 0.0, this->m_amr->getVofIterator(this->m_fluidRealm, this->m_plasmaPhase));
  }

  this->coarsenCDRSolvers(true);
}

#ifdef CH_USE_HDF5
void
ItoKMCGodunovStepper::writeCheckpointHeader(HDF5HeaderData& a_header) const noexcept
{
  CH_TIME("ItoKMCGodunovStepper::writeCheckpointHeader");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::writeCheckpointHeader" << endl;
  }

  ItoKMCStepper::writeCheckpointHeader(a_header);

  a_header.m_real["prev_dt"]             = this->m_prevDt;
  a_header.m_real["physics_dt"]          = this->m_physicsDt;
  a_header.m_int["checkpoint_particles"] = m_writeCheckpointParticles ? 1 : 0;
}
#endif

#ifdef CH_USE_HDF5
void
ItoKMCGodunovStepper::readCheckpointHeader(HDF5HeaderData& a_header) noexcept
{
  CH_TIME("ItoKMCGodunovStepper::readCheckpointHeader");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::readCheckpointHeader" << endl;
  }

  ItoKMCStepper::readCheckpointHeader(a_header);

  this->m_prevDt    = a_header.m_real["prev_dt"];
  this->m_physicsDt = a_header.m_real["physics_dt"];

  m_readCheckpointParticles = (a_header.m_int["checkpoint_particles"] != 0) ? true : false;
  m_canRegridOnRestart      = m_readCheckpointParticles;
}
#endif

#ifdef CH_USE_HDF5
void
ItoKMCGodunovStepper::writeCheckpointData(CheckpointData& a_checkpoint, const int a_lvl) const noexcept
{
  CH_TIME("ItoKMCGodunovStepper::writeCheckpointData");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::writeCheckpointData" << endl;
  }

  ItoKMCStepper::writeCheckpointData(a_checkpoint, a_lvl);

  // Write the point-particles.
  if (m_writeCheckpointParticles) {
    for (int i = 0; i < (this->m_physics)->getNumItoSpecies(); i++) {
      a_checkpoint.writeParticles("ItoKMCGodunovStepper::conductivityParticles_" + std::to_string(i),
                                  (*m_conductivityParticles[i])[a_lvl]);
      a_checkpoint.writeParticles("ItoKMCGodunovStepper::spaceChargeParticles_" + std::to_string(i),
                                  (*m_rhoDaggerParticles[i])[a_lvl]);
    }
  }

  // Write data required for the semi-implicit regrid.
  if (this->m_physics->getNumCdrSpecies() > 0) {
    a_checkpoint.writeVariable("ItoKMCGodunovStepper::semiImplicitRhoCDR",
                               this->m_fluidRealm,
                               this->m_plasmaPhase,
                               *m_semiImplicitRhoCDR[a_lvl]);
    a_checkpoint.writeVariable("ItoKMCGodunovStepper::semiImplicitConductivityCDR",
                               this->m_fluidRealm,
                               this->m_plasmaPhase,
                               *m_semiImplicitConductivityCDR[a_lvl]);
  }
}
#endif

#ifdef CH_USE_HDF5
void
ItoKMCGodunovStepper::readCheckpointData(CheckpointData& a_checkpoint, const int a_lvl) noexcept
{
  CH_TIME("ItoKMCGodunovStepper::readCheckpointData");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::readCheckpointData" << endl;
  }

  ItoKMCStepper::readCheckpointData(a_checkpoint, a_lvl);

  // Read the point-particles.
  if (m_readCheckpointParticles) {
    for (int i = 0; i < (this->m_physics)->getNumItoSpecies(); i++) {
      a_checkpoint.readParticles("ItoKMCGodunovStepper::conductivityParticles_" + std::to_string(i),
                                 (*m_conductivityParticles[i])[a_lvl]);
      a_checkpoint.readParticles("ItoKMCGodunovStepper::spaceChargeParticles_" + std::to_string(i),
                                 (*m_rhoDaggerParticles[i])[a_lvl]);
    }
  }

  // Read in data that is required for the semi-implicit regrid.
  if (this->m_physics->getNumCdrSpecies() > 0) {
    a_checkpoint.readVariable("ItoKMCGodunovStepper::semiImplicitRhoCDR",
                              this->m_fluidRealm,
                              this->m_plasmaPhase,
                              *m_semiImplicitRhoCDR[a_lvl]);
    a_checkpoint.readVariable("ItoKMCGodunovStepper::semiImplicitConductivityCDR",
                              this->m_fluidRealm,
                              this->m_plasmaPhase,
                              *m_semiImplicitConductivityCDR[a_lvl]);
  }
}
#endif

void
ItoKMCGodunovStepper::prePlot() noexcept
{
  CH_TIME("ItoKMCGodunovStepper::prePlot");
  if (this->m_verbosity > 5) {
    pout() << "ItoKMCGodunovStepper::prePlot" << endl;
  }

  ItoKMCStepper::prePlot();

  // The conductivity of the last semi-implicit field solve. The conductivity particles and the stored CDR
  // conductivity are kept between steps and remapped at regrids, so this reproduces it.
  if (this->m_plotConductivity) {
    this->computeCellConductivity(this->m_conductivityCell, m_conductivityParticles, true);
  }

  // Deposit the photons that were absorbed on the mesh during the last advance. This used to run at the top
  // of every advance(); it belongs here because McPhoto's mesh density has exactly two readers, both of them
  // output paths (McPhoto's plot variables and McPhoto::writeCheckpointLevel), and a full deposit is a halo
  // exchange plus a hybrid-divergence redistribution per photon species. The checkpoint writer has no
  // pre-write hook, so a checkpoint written on a non-plot step now records the density from the last plot
  // rather than from the last step -- nothing reads that field back on restart, where the photons are
  // restored from their own particle datasets.
  for (auto solverIt = (this->m_rte)->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<McPhoto> solver = solverIt();

    EBAMRCellData&             phi     = solver->getPhi();
    ParticleContainer<Photon>& photons = solver->getBulkPhotons();

    solver->depositPhotons(phi, photons, DepositionType::NGP);
  }
}

void
ItoKMCGodunovStepper::postPlot() noexcept
{
  CH_TIME("ItoKMCGodunovStepper::postPlot");
  if (this->m_verbosity > 5) {
    pout() << this->m_name + "::postPlot" << endl;
  }

  ItoKMCStepper::postPlot();

  this->plotParticles();
}

void
ItoKMCGodunovStepper::plotParticles() const noexcept
{
  CH_TIME("ItoKMCGodunovStepper::plotParticles");
  if (this->m_verbosity > 2) {
    pout() << this->m_name + "::plotParticles" << endl;
  }

  const bool plotParticles = this->option<bool>("plot_particles");

  if (plotParticles) {

    for (auto solverIt = (this->m_ito)->iterator(); solverIt.ok(); ++solverIt) {
      const RefCountedPtr<ItoSolver>&       solver    = solverIt();
      const ParticleContainer<ItoParticle>& particles = solver->getParticles(ItoSolver::WhichContainer::Bulk);

      // Create the output folder on the master rank. The other ranks wait for it before opening the file.
      const std::filesystem::path dir = std::filesystem::path("particles") / solver->getName();

      if (procID() == 0) {
        std::error_code error;

        std::filesystem::create_directories(dir, error);

        if (error) {
          MayDay::Error("ItoKMCGodunovStepper::plotParticles - could not create 'particles' directory");
        }
      }

#ifdef CH_MPI
      MPI_Barrier(Chombo_MPI::comm);
#endif

      // Set plot file name
      const std::string prefix = "./particles/" + solver->getName() + "/" + solver->getName();
      char              fileChar[1000];
      sprintf(fileChar, "%s.step%07d.%dd.h5part", prefix.c_str(), this->m_timeStep, SpaceDim);

      // Plot the particles directly from the live SoA container. The output datasets (id, position, weight
      // and the selected ItoParticle payload columns) are derived from ParticleTraits<ItoParticle>::h5PartColumns.
      DischargeIO::writeH5Part(std::string(fileChar), particles, this->m_amr->getProbLo(), this->m_time);
    }
  }
}

#include <CD_NamespaceFooter.H>
