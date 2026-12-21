/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_AdvectionDiffusionStepper.cpp
 * @brief  Implementation of CD_AdvectionDiffusionStepper.H
 * @author Robert Marskar
 * @date   March 2020
 */

// Our includes
#include <CD_AdvectionDiffusionStepper.H>
#include <CD_Case.H>
#include <CD_AdvectionDiffusionSpecies.H>
#include <CD_DataOps.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::AdvectionDiffusion;

AdvectionDiffusionStepper::AdvectionDiffusionStepper()
  : m_realm(Realm::Primal),
    m_phase(phase::gas),
    m_minDt(0.0),
    m_maxDt(std::numeric_limits<Real>::max()),
    m_forceCFL(-1.0),
    m_debug(false)
{
  CH_TIME("AdvectionDiffusionStepper::AdvectionDiffusionStepper");

  const Options&   options = AdvectionDiffusionStepper::options();
  const Case::Json block   = Case::active().block("stepper", options, "AdvectionDiffusion");

  m_debug     = options.value<bool>(block, "debug");
  m_verbosity = options.value<int>(block, "verbosity");
  m_cfl       = options.value<Real>(block, "cfl");
  m_minDt     = options.value<Real>(block, "min_dt");
  m_maxDt     = options.value<Real>(block, "max_dt");
  m_mobile    = options.value<bool>(block, "advection");
  m_diffusive = options.value<bool>(block, "diffusion");

  // Parse the default velocity and diffusion coefficients
  const Real     diffCo        = options.value<Real>(block, "diffco");
  const Real     omega         = options.value<Real>(block, "omega");
  const Real     blobAmplitude = options.value<Real>(block, "blob_amplitude");
  const Real     blobRadius    = options.value<Real>(block, "blob_radius");
  const RealVect blobCenter    = options.value<RealVect>(block, "blob_center");

  // Set the default velocity and diffusion fields.
  m_velocity = [omega](const RealVect& pos) -> RealVect {
    const Real r     = sqrt(pos[0] * pos[0] + pos[1] * pos[1]);
    const Real theta = atan2(pos[1], pos[0]);

    return RealVect(D_DECL(-r * omega * sin(theta), r * omega * cos(theta), 0.));
  };

  m_diffCo = [diffCo](const RealVect& /*pos*/) -> Real {
    return diffCo;
  };

  m_initialData = [r = blobRadius, a = blobAmplitude, c = blobCenter](const RealVect& x) -> Real {
    const Real d = (x - c).dotProduct(x - c);
    return a * exp(-d * d / (2 * r * r * r * r));
  };

  this->parseIntegrator();
}

const Options&
AdvectionDiffusionStepper::options()
{
  static const Options
    table = Options("AdvectionDiffusion", "Advances one advection-diffusion equation")
              .add<bool>("debug",
                         "Print the relative change of the total mass after every step (rank 0, standard output)")
              .defaultValue(false)
              .advanced()
              .add<int>("verbosity",
                        "Amount of diagnostic output from the time stepper; above 5 every function call is traced")
              .defaultValue(-1)
              .runtime()
              .add<Real>(
                "cfl",
                "Time step as a fraction of the stability limit: for heun the combined advection-diffusion limit, "
                "for imex the advective limit only, since diffusion is implicit")
              .defaultValue(0.8)
              .minimum(0.0)
              .runtime()
              .add<Real>(
                "min_dt",
                "Lower bound on the time step. It is applied after the stability limit, so a positive value can make "
                "the step unstable")
              .defaultValue(0.0)
              .unit("s")
              .minimum(0.0)
              .runtime()
              .add<Real>("max_dt", "Upper bound on the time step")
              .defaultValue(1.E99)
              .unit("s")
              .minimum(0.0)
              .runtime()
              .add<bool>("advection",
                         "Transport the density with the velocity field. advection and diffusion cannot both be false")
              .defaultValue(true)
              .add<bool>("diffusion", "Diffuse the density with the diffusion coefficient")
              .defaultValue(true)
              .add<std::string>(
                "integrator",
                "Time integrator: 'heun' (explicit second-order Runge-Kutta for advection and diffusion) or "
                "'imex' (explicit CTU advection and implicit Crank-Nicolson diffusion; needs advection)")
              .defaultValue(std::string("imex"))
              .choices({"heun", "imex"})
              .runtime()
              .add<Real>("diffco", "Constant diffusion coefficient, used when the case gives no diffusion_coefficient")
              .defaultValue(1.E-3)
              .unit("m^2/s")
              .minimum(0.0)
              .add<Real>("omega",
                         "Angular velocity of the rotation about the z axis, used when the case gives no velocity")
              .defaultValue(1.0)
              .unit("1/s")
              .add<Real>("blob_amplitude",
                         "Peak value a of the initial blob a exp(-|x - x0|^4 / (2 R^4)), used when the case gives no "
                         "initial_data")
              .defaultValue(1.0)
              .add<Real>("blob_radius", "Radius R of the initial blob")
              .defaultValue(0.05)
              .unit("m")
              .minimum(0.0)
              .add<RealVect>("blob_center", "Centre x0 of the initial blob")
              .defaultValue(RealVect(D_DECL(0.0, 0.25, 0.0)))
              .unit("m")
              .object("cdr", "Options of the CDR solver")
              .object("tagger", "Options of the cell tagger")
              .optional()
              .functions("initial_data", "Initial density as a function of position; replaces the blob")
              .optional()
              .functions("velocity", "Velocity as a function of position; replaces the rotation set by omega")
              .optional()
              .functions("diffusion_coefficient", "Diffusion coefficient as a function of position; replaces diffco")
              .optional();

  return table;
}

AdvectionDiffusionStepper::AdvectionDiffusionStepper(RefCountedPtr<CdrSolver>& a_solver) : AdvectionDiffusionStepper()
{
  CH_TIME("AdvectionDiffusionStepper::AdvectionDiffusionStepper(full)");

  m_solver = a_solver;
}

AdvectionDiffusionStepper::~AdvectionDiffusionStepper()
{
  CH_TIME("AdvectionDiffusionStepper::~AdvectionDiffusionStepper");
}

void
AdvectionDiffusionStepper::parseRuntimeOptions()
{
  CH_TIME("AdvectionDiffusionStepper::parseRuntimeOptions");
  if (m_verbosity > 5) {
    pout() << "AdvectionDiffusionStepper::parseRuntimeOptions" << endl;
  }

  const Options&   options = AdvectionDiffusionStepper::options();
  const Case::Json block   = Case::active().block("stepper", options, "AdvectionDiffusion");

  m_verbosity = options.value<int>(block, "verbosity");
  m_minDt     = options.value<Real>(block, "min_dt");
  m_maxDt     = options.value<Real>(block, "max_dt");
  m_cfl       = options.value<Real>(block, "cfl");

  this->parseIntegrator();

  m_solver->parseRuntimeOptions();
}

void
AdvectionDiffusionStepper::parseIntegrator()
{
  CH_TIME("AdvectionDiffusionStepper::parseIntegrator");
  if (m_verbosity > 5) {
    pout() << "AdvectionDiffusionStepper::parseIntegrator" << endl;
  }

  const Options&    options = AdvectionDiffusionStepper::options();
  const Case::Json  block   = Case::active().block("stepper", options, "AdvectionDiffusion");
  const std::string str     = options.value<std::string>(block, "integrator");

  if (str == "heun") {
    m_integrator = Integrator::Heun;
  }
  else if (str == "imex") {
    m_integrator = Integrator::IMEX;
  }
  else {
    MayDay::Error("AdvectionDiffusionStepper::parseIntegrator -- logic bust");
  }

  // The imex time step is the advective limit, which does not bound the step when advection is off.
  if (m_integrator == Integrator::IMEX && !m_mobile) {
    MayDay::Error("AdvectionDiffusionStepper::parseIntegrator -- integrator 'imex' needs advection; use 'heun'");
  }
}

void
AdvectionDiffusionStepper::setupSolvers()
{
  CH_TIME("AdvectionDiffusionStepper::setupSolvers");
  if (m_verbosity > 5) {
    pout() << "AdvectionDiffusionStepper::setupSolvers" << endl;
  }

  CH_assert(!m_solver.isNull());

  // Instantiate the species.
  m_species = RefCountedPtr<AdvectionDiffusionSpecies>(
    new AdvectionDiffusionSpecies(m_initialData, m_mobile, m_diffusive));

  // Prep the solver.
  m_solver->setVerbosity(m_verbosity);
  m_solver->setSpecies(m_species);
  m_solver->parseOptions();
  m_solver->setPhase(m_phase);
  m_solver->setAmr(m_amr);
  m_solver->setComputationalGeometry(m_computationalGeometry);
  m_solver->setRealm(m_realm);

  if (!m_solver->isMobile() && !m_solver->isDiffusive()) {
    MayDay::Error("AdvectionDiffusionStepper::setupSolvers - can't turn off both advection AND diffusion");
  }
}

std::vector<std::pair<std::string, Solver*>>
AdvectionDiffusionStepper::solvers() const
{
  CH_TIME("AdvectionDiffusionStepper::solvers");

  std::vector<std::pair<std::string, Solver*>> ret;

  if (!(m_solver.isNull())) {
    ret.emplace_back("cdr", &(*m_solver));
  }

  return ret;
}

void
AdvectionDiffusionStepper::registerRealms()
{
  CH_TIME("AdvectionDiffusionStepper::registerRealms");
  if (m_verbosity > 5) {
    pout() << "AdvectionDiffusionStepper::registerRealms" << endl;
  }

  m_amr->registerRealm(m_realm);
}

void
AdvectionDiffusionStepper::initialData()
{
  CH_TIME("AdvectionDiffusionStepper::initialData");
  if (m_verbosity > 5) {
    pout() << "AdvectionDiffusionStepper::initialData" << endl;
  }

  // Fill the solver with initial data from the species.
  m_solver->initialData();

  // Set velocity, diffusion coefficient, and boundary conditions.
  m_solver->setSource(0.0);
  m_solver->setEbFlux(0.0);
  if (m_solver->isDiffusive()) {
    m_solver->setDiffusionCoefficient(m_diffCo);
  }
  if (m_solver->isMobile()) {
    m_solver->setVelocity(m_velocity);
  }
}

void
AdvectionDiffusionStepper::postCheckpointSetup()
{
  CH_TIME("AdvectionDiffusionStepper::postCheckpointSetup");
  if (m_verbosity > 5) {
    pout() << "AdvectionDiffusionStepper::postCheckpointSetup" << endl;
  }

  // Set velocity, diffusion coefficient, and boundary conditions.
  m_solver->setSource(0.0);
  m_solver->setEbFlux(0.0);
  if (m_solver->isDiffusive()) {
    m_solver->setDiffusionCoefficient(m_diffCo);
  }
  if (m_solver->isMobile()) {
    m_solver->setVelocity(m_velocity);
  }
}

Real
AdvectionDiffusionStepper::computeDt()
{
  CH_TIME("AdvectionDiffusionStepper::computeDt");
  if (m_verbosity > 5) {
    pout() << "AdvectionDiffusionStepper::computeDt" << endl;
  }

  // TLDR: If we run explicit advection but implicit diffusion then we are only limited by the advective CFL. Otherwise,
  //       if diffusion is also explicit we need the advection-diffusion limited time step.

  // A weird thing, but sometimes we want to be able to force the CFL so that
  // we override run-time configurations of the CFL number. This code does that.
  Real cfl = 0.0;
  if (m_forceCFL > 0.0) {
    cfl = m_forceCFL;
  }
  else {
    cfl = m_cfl;
  }

  Real dt = std::numeric_limits<Real>::max();

  switch (m_integrator) {
  case Integrator::Heun: {
    // Heun extrapolates to the faces without transverse terms, so its advective time step is the unsplit bound
    // dx/sum(|v_d|) of CdrSolver, not the CTU bound that CdrCTU::computeAdvectionDt returns. With diffusion,
    // computeAdvectionDiffusionDt already uses the unsplit bound.
    if (m_solver->isMobile() && !m_solver->isDiffusive()) {
      dt = cfl * m_solver->CdrSolver::computeAdvectionDt();
    }
    else {
      dt = cfl * m_solver->computeAdvectionDiffusionDt();
    }

    break;
  }
  case Integrator::IMEX: {
    dt = cfl * m_solver->computeAdvectionDt();

    break;
  }
  default: {
    MayDay::Error("AdvectionDiffusionStepper::computeDt - logic bust");

    break;
  }
  }

  dt = std::max(dt, m_minDt);
  dt = std::min(dt, m_maxDt);

  return dt;
}

Real
AdvectionDiffusionStepper::advance(const Real a_dt)
{
  CH_TIME("AdvectionDiffusionStepper::advance");
  if (m_verbosity > 5) {
    pout() << "AdvectionDiffusionStepper::advance" << endl;
  }

  // State to be advanced.
  EBAMRCellData& state = m_solver->getPhi();

  // Compute mass before advance.
  const Real initialMass = m_solver->computeMass();

  switch (m_integrator) {
  case Integrator::Heun: {
    const bool conservativeOnly = false;
    const bool addEbFlux        = true;
    const bool addDomainFlux    = true;

    // Transient storage
    Scratch<EBAMRCellData> yp = m_amr->fetchScratch<EBAMRCellData>(m_realm, m_phase, 1, m_amr->getNumberOfGhostCells());
    Scratch<EBAMRCellData> k1 = m_amr->fetchScratch<EBAMRCellData>(m_realm, m_phase, 1, m_amr->getNumberOfGhostCells());
    Scratch<EBAMRCellData> k2 = m_amr->fetchScratch<EBAMRCellData>(m_realm, m_phase, 1, m_amr->getNumberOfGhostCells());

    // Compute k1 coefficient
    m_solver->computeDivJ(k1, state, 0.0, a_dt, conservativeOnly, addEbFlux, addDomainFlux);
    DataOps::copy(yp, state);
    DataOps::incr(yp, k1, -a_dt);

    // Compute k2 coefficient and final state
    m_solver->computeDivJ(k2, yp, 0.0, a_dt, conservativeOnly, addEbFlux, addDomainFlux);
    DataOps::incr(state, k1, -0.5 * a_dt);
    DataOps::incr(state, k2, -0.5 * a_dt);

    break;
  }
  case Integrator::IMEX: {
    const bool addEbFlux     = true;
    const bool addDomainFlux = true;

    // Transient storage
    Scratch<EBAMRCellData> k1 = m_amr->fetchScratch<EBAMRCellData>(m_realm, m_phase, 1, m_amr->getNumberOfGhostCells());
    Scratch<EBAMRCellData> k2 = m_amr->fetchScratch<EBAMRCellData>(m_realm, m_phase, 1, m_amr->getNumberOfGhostCells());

    if (m_solver->isDiffusive()) {

      // Compute the finite volume approximation to kappa*div(F). The second "hook" is a debugging hook that includes
      // redistribution when computing kappa*div(F). It exists only for debugging/assurance reasons.
      if (false) {
        const bool conservativeOnly = true;

        m_solver->computeDivF(k1, state, a_dt, a_dt, conservativeOnly, addEbFlux, addDomainFlux);
      }
      else {
        const bool conservativeOnly = false;

        m_solver->computeDivF(k1, state, a_dt, a_dt, conservativeOnly, addEbFlux, addDomainFlux);
      }

      DataOps::kappaScale(k1, m_amr->getVofIterator(m_realm, m_phase));
      DataOps::scale(k1, -1.0);

      // Use k1 as the old solution.
      DataOps::copy(k2, state);

      // Do the Euler solve.
      m_solver->advanceCrankNicholson(state, k2, k1, a_dt);
    }
    else { // Purely inviscid advance.
      m_solver->computeDivF(k1, state, a_dt, a_dt, false, addEbFlux, addDomainFlux);

      DataOps::incr(state, k1, -a_dt);
    }

    break;
  }
  default:
    MayDay::Error("AdvectionDiffusionStepper - unknown integrator requested");
    break;
  }

  m_amr->conservativeAverage(state, m_realm, m_phase);
  m_amr->interpGhost(state, m_realm, m_phase);

  // Compute final mass.
  const Real finalMass = m_solver->computeMass();

  if (procID() == 0 && m_debug) {
    std::cout << "step = " << m_timeStep + 1 << "\t\t\t"
              << "mass conservation % = " << 100. * (finalMass - initialMass) / initialMass << endl;
  }

  return a_dt;
}

void
AdvectionDiffusionStepper::regrid(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel)
{
  CH_TIME("AdvectionDiffusionStepper::regrid");
  if (m_verbosity > 5) {
    pout() << "AdvectionDiffusionStepper::regrid" << endl;
  }

  // Regrid CDR solver and set up the flow fields
  m_solver->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
  m_solver->setSource(0.0);
  m_solver->setEbFlux(0.0);

  if (m_solver->isDiffusive()) {
    m_solver->setDiffusionCoefficient(m_diffCo);
  }
  if (m_solver->isMobile()) {
    m_solver->setVelocity(m_velocity);
  }
}

void
AdvectionDiffusionStepper::setCFL(const Real a_cfl)
{
  CH_TIME("AdvectionDiffusionStepper::setCFL");
  if (m_verbosity > 5) {
    pout() << "AdvectionDiffusionStepper::setCFL" << endl;
  }

  m_forceCFL = a_cfl;
}

void
AdvectionDiffusionStepper::setInitialData(const std::function<Real(const RealVect& a_position)>& a_initData) noexcept
{
  CH_TIME("AdvectionDiffusionStepper::setInitialData");
  if (m_verbosity > 5) {
    pout() << "AdvectionDiffusionStepper::setInitialData" << endl;
  }

  m_initialData = a_initData;
}

void
AdvectionDiffusionStepper::setVelocity(const std::function<RealVect(const RealVect& a_position)>& a_velocity) noexcept
{
  CH_TIME("AdvectionDiffusionStepper::setVelocity");
  if (m_verbosity > 5) {
    pout() << "AdvectionDiffusionStepper::setVelocity" << endl;
  }

  m_velocity = a_velocity;
}

void
AdvectionDiffusionStepper::setDiffusionCoefficient(
  const std::function<Real(const RealVect& a_position)>& a_diffusion) noexcept
{
  CH_TIME("AdvectionDiffusionStepper::setDiffusionCoefficient");
  if (m_verbosity > 5) {
    pout() << "AdvectionDiffusionStepper::setDiffusionCoefficient" << endl;
  }

  m_diffCo = a_diffusion;
}

const RefCountedPtr<CdrSolver>&
AdvectionDiffusionStepper::getSolver() const noexcept
{
  CH_TIME("AdvectionDiffusionStepper::getSolver");

  return m_solver;
}

#include <CD_NamespaceFooter.H>
