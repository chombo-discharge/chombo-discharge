/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_RadiativeTransferStepper.cpp
 * @brief  Implementation of CD_RadiativeTransferStepper.H
 * @author Robert Marskar
 */

// Std includes
#include <math.h>

// Chombo includes
#include <CH_Timer.H>
#include <PolyGeom.H>

// Our includes
#include <CD_RadiativeTransferStepper.H>
#include <CD_Case.H>
#include <CD_RadiativeTransferSpecies.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::RadiativeTransfer;

const Options&
RadiativeTransferStepper::options()
{
  static const Options
    table = Options("RadiativeTransferStepper", "Solves the radiative transfer equation")
              .add<int>("verbosity", "Amount of diagnostic output from the time stepper. Negative is silent")
              .defaultValue(-1)
              .runtime()
              .add<std::string>("realm", "Name of the grid realm the radiative transfer solver lives on")
              .defaultValue(std::string("primal"))
              .add<Real>(
                "dt",
                "Fixed time step. Sets the implicit step of a time-dependent EddingtonSP1 solver and the photon "
                "flight time of a non-instantaneous McPhoto solver; for stationary solvers it only sets the output "
                "cadence. Must be positive")
              .defaultValue(1.E-10)
              .unit("s")
              .minimum(0.0)
              .runtime()
              .add<Real>("kappa", "Absorption coefficient: the inverse of the photon mean free path")
              .unit("1/m")
              .add<Real>(
                "blob_amplitude",
                "Peak value of the Gaussian source term (photons produced per unit volume and time, as the solver "
                "interprets its source)")
              .add<Real>("blob_radius", "Standard deviation R of the Gaussian source exp(-|x-x0|^2/(2R^2))")
              .defaultValue(0.05)
              .unit("m")
              .add<RealVect>("blob_center", "Centre x0 of the Gaussian source")
              .unit("m")
              .object("rte", "Options of the radiative transfer solver; its type selects EddingtonSP1 or McPhoto");

  return table;
}

RadiativeTransferStepper::RadiativeTransferStepper(const std::string& a_rtSolver) : m_rtSolverType(a_rtSolver)
{
  CH_TIME("RadiativeTransferStepper::RadiativeTransferStepper");

  const Options&   options = RadiativeTransferStepper::options();
  const Case::Json block   = Case::active().block("stepper", options, "RadiativeTransferStepper");

  m_verbosity     = options.value<int>(block, "verbosity");
  m_realm         = options.value<std::string>(block, "realm");
  m_dt            = options.value<Real>(block, "dt");
  m_blobAmplitude = options.value<Real>(block, "blob_amplitude");
  m_blobRadius    = options.value<Real>(block, "blob_radius");
  m_blobCenter    = options.value<RealVect>(block, "blob_center");

  if (m_dt <= 0.0) {
    MayDay::Error("RadiativeTransferStepper -- 'dt' must be positive");
  }

  m_forceDt = -1.0;
}

RadiativeTransferStepper::~RadiativeTransferStepper()
{
  CH_TIME("RadiativeTransferStepper::~RadiativeTransferStepper");
  if (m_verbosity > 5) {
    pout() << "RadiativeTransferStepper::~RadiativeTransferStepper" << endl;
  }
}

void
RadiativeTransferStepper::setupSolvers()
{
  CH_TIME("RadiativeTransferStepper::setupSolvers");
  if (m_verbosity > 5) {
    pout() << "RadiativeTransferStepper::setupSolvers" << endl;
  }

  const Options&   options = RadiativeTransferStepper::options();
  const Case::Json block   = Case::active().block("stepper", options, "RadiativeTransferStepper");

  m_species = RefCountedPtr<RtSpecies>(new RadiativeTransferSpecies(options.value<Real>(block, "kappa")));

  // Solver setup
  m_solver = RtSolver::registry().make(m_rtSolverType);
  m_solver->setVerbosity(m_verbosity);
  m_solver->setRtSpecies(m_species);
  m_solver->parseOptions();
  m_solver->setPhase(phase::gas);
  m_solver->setAmr(m_amr);
  m_solver->setComputationalGeometry(m_computationalGeometry);
  m_solver->setRealm(m_realm);
}

std::vector<std::pair<std::string, Solver*>>
RadiativeTransferStepper::solvers() const
{
  CH_TIME("RadiativeTransferStepper::solvers");

  std::vector<std::pair<std::string, Solver*>> ret;

  if (!(m_solver.isNull())) {
    ret.emplace_back("rte", &(*m_solver));
  }

  return ret;
}

void
RadiativeTransferStepper::parseRuntimeOptions()
{
  CH_TIME("RadiativeTransferStepper::parseRuntimeOptions");
  if (m_verbosity > 5) {
    pout() << "RadiativeTransferStepper::parseRuntimeOptions" << endl;
  }

  const Options&   options = RadiativeTransferStepper::options();
  const Case::Json block   = Case::active().block("stepper", options, "RadiativeTransferStepper");

  m_verbosity = options.value<int>(block, "verbosity");
  m_dt        = options.value<Real>(block, "dt");

  if (m_dt <= 0.0) {
    MayDay::Error("RadiativeTransferStepper::parseRuntimeOptions -- 'dt' must be positive");
  }

  m_solver->parseRuntimeOptions();
}

void
RadiativeTransferStepper::initialData()
{
  CH_TIME("RadiativeTransferStepper::initialData");
  if (m_verbosity > 5) {
    pout() << "RadiativeTransferStepper::initialData" << endl;
  }

  m_solver->initialData();
  this->setGaussianSource();

  if (m_solver->isStationary()) {
    m_solver->advance(0.0, false);
  }
}

void
RadiativeTransferStepper::postInitialize()
{
  CH_TIME("RadiativeTransferStepper::postInitialize");
  if (m_verbosity > 5) {
    pout() << "RadiativeTransferStepper::postInitialize" << endl;
  }
}

void
RadiativeTransferStepper::forceDt(const Real a_dt)
{
  CH_TIME("RadiativeTransferStepper::forceDt");
  if (m_verbosity > 5) {
    pout() << "RadiativeTransferStepper::forceDt" << endl;
  }

  m_forceDt = a_dt;
}

void
RadiativeTransferStepper::postCheckpointSetup()
{
  CH_TIME("RadiativeTransferStepper::postCheckpointSetup");
  if (m_verbosity > 5) {
    pout() << "RadiativeTransferStepper::postCheckpointSetup" << endl;
  }

  this->setGaussianSource();
}

Real
RadiativeTransferStepper::computeDt()
{
  CH_TIME("RadiativeTransferStepper::computeDt");
  if (m_verbosity > 5) {
    pout() << "RadiativeTransferStepper::computeDt" << endl;
  }

  Real dt = m_dt;

  if (m_forceDt > 0.0) {
    dt = m_forceDt;
  }

  return dt;
}

Real
RadiativeTransferStepper::advance(const Real a_dt)
{
  CH_TIME("RadiativeTransferStepper::advance");
  if (m_verbosity > 5) {
    pout() << "RadiativeTransferStepper::advance" << endl;
  }

  m_solver->advance(a_dt);

  return a_dt;
}

void
RadiativeTransferStepper::synchronizeSolverTimes(const int a_step, const Real a_time, const Real a_dt)
{
  CH_TIME("RadiativeTransferStepper::synchronizeSolverTimes");
  if (m_verbosity > 5) {
    pout() << "RadiativeTransferStepper::synchronizeSolverTimes" << endl;
  }

  // The solver gets the time step taken by the Driver. m_dt keeps the time step from the input options, which
  // computeDt() returns.
  m_timeStep = a_step;
  m_time     = a_time;

  m_solver->setTime(m_timeStep, m_time, a_dt);
}

void
RadiativeTransferStepper::printStepReport()
{
  CH_TIME("RadiativeTransferStepper::printStepReport");
  if (m_verbosity > 5) {
    pout() << "RadiativeTransferStepper::printStepReport" << endl;
  }
}

void
RadiativeTransferStepper::registerRealms()
{
  CH_TIME("RadiativeTransferStepper::registerRealms");
  if (m_verbosity > 5) {
    pout() << "RadiativeTransferStepper::registerRealms" << endl;
  }

  m_amr->registerRealm(m_realm);
}

void
RadiativeTransferStepper::regrid(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel)
{
  CH_TIME("RadiativeTransferStepper::regrid");
  if (m_verbosity > 5) {
    pout() << "RadiativeTransferStepper::regrid" << endl;
  }

  m_solver->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
}

void
RadiativeTransferStepper::postRegrid()
{
  CH_TIME("RadiativeTransferStepper::postRegrid");
  if (m_verbosity > 5) {
    pout() << "RadiativeTransferStepper::postRegrid" << endl;
  }

  this->setGaussianSource();
}

const EBAMRCellData&
RadiativeTransferStepper::getPhi() const
{
  CH_TIME("RadiativeTransferStepper::getPhi");
  if (m_verbosity > 5) {
    pout() << "RadiativeTransferStepper::getPhi" << endl;
  }

  return m_solver->getPhi();
}

void
RadiativeTransferStepper::setGaussianSource()
{
  CH_TIME("RadiativeTransferStepper::setGaussianSource");
  if (m_verbosity > 5) {
    pout() << "RadiativeTransferStepper::setGaussianSource" << endl;
  }

  auto sourceFunction =
    [blobAmp = m_blobAmplitude, blobRad = m_blobRadius, blobCenter = m_blobCenter](const RealVect a_position) -> Real {
    const RealVect dist  = a_position - blobCenter;
    const Real     dist2 = dist.dotProduct(dist);
    return blobAmp * exp(-dist2 / (2 * blobRad * blobRad));
  };

  m_solver->setSource(sourceFunction);
}

#include <CD_NamespaceFooter.H>
