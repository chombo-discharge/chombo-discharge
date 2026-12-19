/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_MeshODEStepper.cpp
 * @brief  Implementation of CD_MeshODEStepper.H
 * @author Robert Marskar
 */

// Std includes
#include <cmath>

// Chombo includes
#include <CH_Timer.H>
#include <ParmParse.H>

// Our includes
#include <CD_MeshODEStepper.H>
#include <CD_DataOps.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::MeshODE;

MeshODEStepper::MeshODEStepper()
{
  CH_TIME("MeshODEStepper::MeshODEStepper");

  m_verbosity     = 10;
  m_realm         = Realm::Primal;
  m_phase         = phase::gas;
  m_numComponents = 1;

  this->parseOptions();
}

MeshODEStepper::~MeshODEStepper()
{
  CH_TIME("MeshODEStepper::~MeshODEStepper");
  if (m_verbosity > 5) {
    pout() << "MeshODEStepper::~MeshODEStepper" << endl;
  }
}

void
MeshODEStepper::setupSolvers()
{
  CH_TIME("MeshODEStepper::setupSolvers");
  if (m_verbosity > 5) {
    pout() << "MeshODEStepper::setupSolvers" << endl;
  }

  m_solver = RefCountedPtr<MeshODESolver>(new MeshODESolver(m_amr, m_numComponents));

  m_solver->setPhase(m_phase);
  m_solver->setRealm(m_realm);
  m_solver->parseOptions();
}

inline std::vector<std::pair<std::string, Solver*>>
MeshODEStepper::solvers() const
{
  CH_TIME("MeshODEStepper::solvers");

  std::vector<std::pair<std::string, Solver*>> ret;

  if (!(m_solver.isNull())) {
    ret.emplace_back("ode", &(*m_solver));
  }

  return ret;
}

void
MeshODEStepper::initialData()
{
  CH_TIME("MeshODEStepper::initialData()");
  if (m_verbosity > 5) {
    pout() << "MeshODEStepper::initialData()" << endl;
  }

  m_solver->setPhi(m_initialData);
  m_solver->computeRHS(m_rhsFunction);
}

void
MeshODEStepper::postInitialize()
{
  CH_TIME("MeshODEStepper::postInitialize()");
  if (m_verbosity > 5) {
    pout() << "MeshODEStepper::postInitialize()" << endl;
  }
}

void
MeshODEStepper::postCheckpointSetup()
{
  CH_TIME("MeshODEStepper::postCheckpointSetup()");
  if (m_verbosity > 5) {
    pout() << "MeshODEStepper::postCheckpointSetup()" << endl;
  }

  m_solver->computeRHS(m_rhsFunction);
}

void
MeshODEStepper::registerRealms()
{
  CH_TIME("MeshODEStepper::registerRealms()");
  if (m_verbosity > 5) {
    pout() << "MeshODEStepper::registerRealms()" << endl;
  }

  m_amr->registerRealm(Realm::Primal);
}

void
MeshODEStepper::parseOptions()
{
  CH_TIME("MeshODEStepper::parseOptions()");
  if (m_verbosity > 5) {
    pout() << "MeshODEStepper::parseOptions()" << endl;
  }

  this->parseIntegrator();
  this->parseVerbosity();
  this->parseProblem();
}

void
MeshODEStepper::parseRuntimeOptions()
{
  CH_TIME("MeshODEStepper::parseRuntimeOptions()");
  if (m_verbosity > 5) {
    pout() << "MeshODEStepper::parseRuntimeOptions()" << endl;
  }

  m_solver->parseRuntimeOptions();

  this->parseIntegrator();
  this->parseVerbosity();
}

void
MeshODEStepper::parseProblem()
{
  CH_TIME("MeshODEStepper::parseProblem()");
  if (m_verbosity > 5) {
    pout() << "MeshODEStepper::parseProblem()" << endl;
  }

  ParmParse pp("MeshODEStepper");

  Real initPhi   = 0.0;
  Real frequency = 0.0;

  pp.get("init_phi", initPhi);
  pp.get("frequency", frequency);
  pp.get("dt", m_dt);
  pp.query("components", m_numComponents);

  if (m_numComponents < 1) {
    MayDay::Error("MeshODEStepper::parseProblem -- 'components' must be at least 1");
  }

  m_initialData = [initPhi, n = m_numComponents](const RealVect& a_pos, Real* a_y) -> void {
    for (int i = 0; i < n; i++) {
      a_y[i] = initPhi;
    }
  };

  m_rhsFunction = [frequency, n = m_numComponents](const Real* a_y, const Real t, Real* a_f) -> void {
    for (int i = 0; i < n; i++) {
      a_f[i] = cos(2 * M_PI * frequency * t);
    }
  };
}

int
MeshODEStepper::getNumberOfComponents() const noexcept
{
  return m_numComponents;
}

void
MeshODEStepper::setRightHandSide(const MeshODESolver::RHSFunction& a_rhs) noexcept
{
  CH_TIME("MeshODEStepper::setRightHandSide");

  m_rhsFunction = a_rhs;
}

void
MeshODEStepper::setInitialData(const MeshODESolver::PhiFunction& a_initialData) noexcept
{
  CH_TIME("MeshODEStepper::setInitialData");

  m_initialData = a_initialData;
}

Real
MeshODEStepper::computeDt()
{
  CH_TIME("MeshODEStepper::computeDt()");
  if (m_verbosity > 5) {
    pout() << "MeshODEStepper::computeDt()" << endl;
  }

  return m_dt;
}

Real
MeshODEStepper::advance(const Real a_dt)
{
  CH_TIME("MeshODEStepper::advance(Real)");
  if (m_verbosity > 5) {
    pout() << "MeshODEStepper::advance(Real)" << endl;
  }

  switch (m_algorithm) {
  case IntegrationAlgorithm::Euler: {
    this->advanceEuler(a_dt);

    break;
  }
  case IntegrationAlgorithm::RK2: {
    this->advanceRK2(a_dt);

    break;
  }
  case IntegrationAlgorithm::RK4: {
    this->advanceRK4(a_dt);

    break;
  }
  default: {
    MayDay::Error("MeshODEStepper::advance -- logic bust");

    break;
  }
  }

  // Update the source term at the end of the step, where the solution now is.
  m_solver->setTime(m_timeStep + 1, m_time + a_dt, a_dt);
  m_solver->computeRHS(m_rhsFunction);

  return a_dt;
}

void
MeshODEStepper::synchronizeSolverTimes(const int a_step, const Real a_time, const Real a_dt)
{
  CH_TIME("MeshODEStepper::synchronizeSolverTimes(int, Real, Real)");
  if (m_verbosity > 5) {
    pout() << "MeshODEStepper::synchronizeSolverTimes(int, Real, Real)" << endl;
  }

  m_timeStep = a_step;
  m_time     = a_time;

  m_solver->setTime(a_step, a_time, a_dt);
}

void
MeshODEStepper::regrid(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel)
{
  CH_TIME("MeshODEStepper::regrid(int, int, int)");
  if (m_verbosity > 5) {
    pout() << "MeshODEStepper::regrid(int, int, int)" << endl;
  }

  m_solver->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
}

void
MeshODEStepper::postRegrid()
{
  CH_TIME("MeshODEStepper::postRegrid()");
  if (m_verbosity > 5) {
    pout() << "MeshODEStepper::postRegrid()" << endl;
  }

  // Compute new right-hand side.
  m_solver->computeRHS(m_rhsFunction);
}

void
MeshODEStepper::parseIntegrator()
{
  CH_TIME("MeshODEStepper::parseIntegrator()");
  if (m_verbosity > 5) {
    pout() << "MeshODEStepper::parseIntegrator()" << endl;
  }

  ParmParse pp("MeshODEStepper");

  std::string str;

  pp.get("integration", str);
  if (str == "euler") {
    m_algorithm = IntegrationAlgorithm::Euler;
  }
  else if (str == "rk2") {
    m_algorithm = IntegrationAlgorithm::RK2;
  }
  else if (str == "rk4") {
    m_algorithm = IntegrationAlgorithm::RK4;
  }
  else {
    MayDay::Error("MeshODEStepper::parseIntegrator -- logic bust");
  }
}

void
MeshODEStepper::parseVerbosity()
{
  CH_TIME("MeshODEStepper::parseVerbosity()");
  if (m_verbosity > 5) {
    pout() << "MeshODEStepper::parseVerbosity()" << endl;
  }

  ParmParse pp("MeshODEStepper");

  pp.get("verbosity", m_verbosity);
}

void
MeshODEStepper::advanceEuler(const Real a_dt)
{
  CH_TIME("MeshODEStepper::advanceEuler()");
  if (m_verbosity > 5) {
    pout() << "MeshODEStepper::advanceEuler()" << endl;
  }

  // Let Y = Y + S * dt
  EBAMRCellData& phi = m_solver->getPhi();
  EBAMRCellData& rhs = m_solver->getRHS();

  m_solver->computeRHS(rhs, m_rhsFunction);

  DataOps::incr(phi, rhs, a_dt);
}

void
MeshODEStepper::advanceRK2(const Real a_dt)
{
  CH_TIME("MeshODEStepper::advanceRK2()");
  if (m_verbosity > 5) {
    pout() << "MeshODEStepper::advanceRK2()" << endl;
  }

  EBAMRCellData& phi = m_solver->getPhi();

  Scratch<EBAMRCellData> k1 = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                 m_phase,
                                                                 m_numComponents,
                                                                 m_amr->getNumberOfGhostCells());
  Scratch<EBAMRCellData> k2 = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                 m_phase,
                                                                 m_numComponents,
                                                                 m_amr->getNumberOfGhostCells());

  // The right-hand side is computed in the valid cells only, but the stages are added over the ghost cells too.
  DataOps::setValue(k1, 0.0);
  DataOps::setValue(k2, 0.0);

  m_solver->computeRHS(k1, m_rhsFunction);
  DataOps::incr(phi, k1, a_dt);

  // The second stage is evaluated at the end of the step.
  m_solver->setTime(m_timeStep + 1, m_time + a_dt, a_dt);
  m_solver->computeRHS(k2, m_rhsFunction);

  DataOps::incr(phi, k2, 0.5 * a_dt);
  DataOps::incr(phi, k1, -0.5 * a_dt);
}

void
MeshODEStepper::advanceRK4(const Real a_dt)
{
  CH_TIME("MeshODEStepper::advanceRK4()");
  if (m_verbosity > 5) {
    pout() << "MeshODEStepper::advanceRK4()" << endl;
  }

  MayDay::Error("MeshODEStepper::advanceRK4 -- not implemented");
}

#include <CD_NamespaceFooter.H>
