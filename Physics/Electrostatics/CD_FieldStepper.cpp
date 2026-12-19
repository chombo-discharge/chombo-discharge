/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_FieldStepper.cpp
 * @brief  Implementation of CD_FieldStepper.H
 * @author Robert Marskar
 */

// Std includes
#include <math.h>

// Chombo includes
#include <CH_Timer.H>

// Our includes
#include <CD_FieldStepper.H>
#include <CD_Case.H>
#include <CD_DataOps.H>
#include <CD_NamespaceHeader.H>

namespace Physics {
namespace Electrostatics {

const Options&
FieldStepper::options()
{
  static const Options table = Options("FieldStepper", "Solves the Poisson equation once")
                                 .add<Real>("init_rho",
                                            "Amplitude of the Gaussian space charge, unless the case gives rho")
                                 .unit("C/m^3")
                                 .add<Real>("rho_radius", "Radius of the Gaussian space charge")
                                 .unit("m")
                                 .add<RealVect>("rho_center", "Center of the Gaussian space charge")
                                 .unit("m")
                                 .add<Real>("init_sigma", "Surface charge density, unless the case gives sigma")
                                 .unit("C/m^2")
                                 .add<bool>("load_balance", "Load balance the realm of the field solver")
                                 .add<std::string>("box_sorting", "Box sorting when load balancing")
                                 .choices({"none", "std", "shuffle", "morton", "hilbert"})
                                 .add<std::string>("realm", "Realm of the field solver")
                                 .add<int>("verbosity", "Verbosity")
                                 .object("field", "The field solver")
                                 .object("surface", "The surface charge solver")
                                 .optional()
                                 .object("tagger", "The cell tagger")
                                 .optional()
                                 .functions("rho", "Space charge density, as a function of position")
                                 .optional()
                                 .functions("sigma", "Surface charge density, as a function of position")
                                 .optional();

  return table;
}

FieldStepper::FieldStepper(const std::string& a_fieldSolver) : m_fieldSolverType(a_fieldSolver)
{
  CH_TIME("FieldStepper::FieldStepper");

  m_verbosity = -1;
  m_voltage   = [](const Real a_time) -> Real {
    return 1.0;
  };

  const Options&   options = FieldStepper::options();
  const Case::Json block   = Case::active().block("stepper", options, "FieldStepper");

  const Real        rho0       = options.value<Real>(block, "init_rho");
  const Real        sigma0     = options.value<Real>(block, "init_sigma");
  const Real        blobRadius = options.value<Real>(block, "rho_radius");
  const RealVect    blobCenter = options.value<RealVect>(block, "rho_center");
  const std::string str        = options.value<std::string>(block, "box_sorting");

  m_loadBalance = options.value<bool>(block, "load_balance");
  m_realm       = options.value<std::string>(block, "realm");
  m_verbosity   = options.value<int>(block, "verbosity");

  m_rhoGas = [a = rho0, c = blobCenter, r = blobRadius](const RealVect x) -> Real {
    const Real d = (x - c).dotProduct(x - c);
    return a * exp(-d / (2 * r * r));
  };

  m_rhoDielectric        = m_rhoGas;
  m_surfaceChargeDensity = [s = sigma0](const RealVect& x) -> Real {
    return s;
  };

  if (str == "none") {
    m_boxSort = BoxSorting::None;
  }
  else if (str == "std") {
    m_boxSort = BoxSorting::Std;
  }
  else if (str == "shuffle") {
    m_boxSort = BoxSorting::Shuffle;
  }
  else if (str == "morton") {
    m_boxSort = BoxSorting::Morton;
  }
  else if (str == "hilbert") {
    m_boxSort = BoxSorting::Hilbert;
  }
  else {
    MayDay::Error("FieldStepper::FieldStepper - unknown box sorting method requested for argument 'BoxSorting'");
  }
}

FieldStepper::~FieldStepper()
{
  CH_TIME("FieldStepper::~FieldStepper");
}

void
FieldStepper::setupSolvers()
{
  CH_TIME("FieldStepper::setupSolvers");
  if (m_verbosity > 5) {
    pout() << "FieldStepper::setupSolvers" << endl;
  }

  // Instantiate the FieldSolver and set it up.
  m_fieldSolver = FieldSolver::registry().make(m_fieldSolverType);
  m_fieldSolver->parseOptions();
  m_fieldSolver->setAmr(m_amr);
  m_fieldSolver->setComputationalGeometry(m_computationalGeometry);
  m_fieldSolver->setVoltage(m_voltage);
  m_fieldSolver->setRealm(m_realm);
  m_fieldSolver->setTime(0, 0.0, 0.0);
  m_fieldSolver->setVerbosity(m_verbosity);

  // Instantiate the surface charge solver and set it up.
  m_sigma = RefCountedPtr<SurfaceODESolver<1>>(new SurfaceODESolver<1>(m_amr));
  m_sigma->setPhase(phase::gas);
  m_sigma->setRealm(m_realm);
  m_sigma->setName("Surface charge");
  m_sigma->parseOptions();
  m_sigma->setTime(0, 0.0, 0.0);
  m_sigma->setVerbosity(m_verbosity);
}

std::vector<std::pair<std::string, Solver*>>
FieldStepper::solvers() const
{
  CH_TIME("FieldStepper::solvers");

  std::vector<std::pair<std::string, Solver*>> ret;

  if (!(m_fieldSolver.isNull())) {
    ret.emplace_back("field", &(*m_fieldSolver));
  }
  if (!(m_sigma.isNull())) {
    ret.emplace_back("surface", &(*m_sigma));
  }

  return ret;
}

void
FieldStepper::registerRealms()
{
  CH_TIME("FieldStepper::registerRealms");
  if (m_verbosity > 5) {
    pout() << "FieldStepper::registerRealms" << endl;
  }

  m_amr->registerRealm(m_realm);
}

MFAMRCellData&
FieldStepper::getPotential()
{
  CH_TIME("FieldStepper::getPotential");
  if (m_verbosity > 5) {
    pout() << "FieldStepper::getPotential" << endl;
  }

  return m_fieldSolver->getPotential();
}

void
FieldStepper::initialData()
{
  CH_TIME("FieldStepper::initialData");
  if (m_verbosity > 5) {
    pout() << "FieldStepper::initialData" << endl;
  }
}

void
FieldStepper::solvePoisson()
{
  CH_TIME("FieldStepper::solvePoisson");
  if (m_verbosity > 5) {
    pout() << "FieldStepper::solvePoisson" << endl;
  }

  // Solve using rho from fieldsolver and sigma from SurfaceODESolver.
  MFAMRCellData& phi   = m_fieldSolver->getPotential();
  MFAMRCellData& rho   = m_fieldSolver->getRho();
  EBAMRIVData&   sigma = m_sigma->getPhi();

  // Solve and issue error message if we did not converge.
  const bool converged = m_fieldSolver->solve(phi, rho, sigma);

  if (!converged) {
    MayDay::Warning("FieldStepper::solvePoisson - did not converge");
  }

  // Compute the electric field.
  m_fieldSolver->computeElectricField();
}

void
FieldStepper::postInitialize()
{
  CH_TIME("FieldStepper::postInitialize");
  if (m_verbosity > 5) {
    pout() << "FieldStepper::postInitialize" << endl;
  }

  // Fetch the potential and surface/space charges and initialize them. The potential is set to zero
  // and the space/surface charge set from m_rhoGas, m_rhoDielectric, and m_surfaceChargeDensity
  MFAMRCellData& state = m_fieldSolver->getPotential();
  EBAMRIVData&   sigma = m_sigma->getPhi();

  DataOps::setValue(state, 0.0);
  DataOps::setValue(sigma,
                    m_surfaceChargeDensity,
                    m_amr->getProbLo(),
                    m_amr->getDx(),
                    0,
                    m_amr->getVofIterator(m_realm, phase::gas));
  m_sigma->resetElectrodes(sigma, 0.0);

  // The space charge is set per phase: m_rhoGas in the gas and m_rhoDielectric in the dielectrics. DataOps::setValue
  // leaves a phase alone when it gets no iterators for it.
  MFAMRCellData& rho = m_fieldSolver->getRho();

  const Vector<RefCountedPtr<LayoutData<VoFIterator>>> noIterators;

  DataOps::setValue(rho,
                    m_rhoGas,
                    m_amr->getProbLo(),
                    m_amr->getDx(),
                    0,
                    m_amr->getVofIterator(m_realm, phase::gas),
                    noIterators);
  DataOps::setValue(rho,
                    m_rhoDielectric,
                    m_amr->getProbLo(),
                    m_amr->getDx(),
                    0,
                    noIterators,
                    m_amr->getVofIterator(m_realm, phase::solid));

  m_amr->conservativeAverage(rho, m_realm);
  m_amr->interpGhost(rho, m_realm);

  // Solve Poisson equation.
  this->solvePoisson();
}

Real
FieldStepper::advance(const Real a_dt)
{
  CH_TIME("FieldStepper::advance");
  if (m_verbosity > 5) {
    pout() << "FieldStepper::advance" << endl;
  }

  MayDay::Error("FieldStepper::advance - calling this is an error. Please set Driver.max_steps = 0");

  return std::numeric_limits<Real>::max();
}

#ifdef CH_USE_HDF5
void
FieldStepper::writeCheckpointData(CheckpointData& a_checkpoint, const int a_lvl) const
{
  CH_TIME("FieldStepper::writeCheckpointData");
  if (m_verbosity > 5) {
    pout() << "FieldStepper::writeCheckpointData" << endl;
  }
}
#endif

#ifdef CH_USE_HDF5
void
FieldStepper::readCheckpointData(CheckpointData& a_checkpoint, const int a_lvl)
{
  CH_TIME("FieldStepper::readCheckpointData");
  if (m_verbosity > 5) {
    pout() << "FieldStepper::readCheckpointData" << endl;
  }

  MayDay::Error("FieldStepper::readCheckpointData - checkpointing not supported for this module");
}
#endif

void
FieldStepper::synchronizeSolverTimes(const int a_step, const Real a_time, const Real a_dt)
{
  CH_TIME("FieldStepper::synchronizeSolverTimes");
  if (m_verbosity > 5) {
    pout() << "FieldStepper::synchronizeSolverTimes" << endl;
  }

  m_timeStep = a_step;
  m_time     = a_time;
  m_dt       = a_dt;

  m_fieldSolver->setTime(a_step, a_time, a_dt);
}

void
FieldStepper::regrid(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel)
{
  CH_TIME("FieldStepper::regrid");
  if (m_verbosity > 5) {
    pout() << "FieldStepper::regrid" << endl;
  }

  // TLDR: The FieldSolver regrid methods just regrids the data -- it does not re-solve the Poisson equation. Here,
  //       that is done in postRegrid.

  m_fieldSolver->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
  m_sigma->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
}

void
FieldStepper::postRegrid()
{
  CH_TIME("FieldStepper::postRegrid");
  if (m_verbosity > 5) {
    pout() << "FieldStepper::postRegrid" << endl;
  }

  this->solvePoisson();
}

bool
FieldStepper::loadBalanceThisRealm(const std::string& a_realm) const
{
  CH_TIME("FieldStepper::loadBalanceThisRealm");
  if (m_verbosity > 5) {
    pout() << "FieldStepper::loadBalanceThisRealm" << endl;
  }

  return (a_realm == m_realm) && m_loadBalance;
}

void
FieldStepper::loadBalanceBoxes(Vector<Vector<int>>&             a_procs,
                               Vector<Vector<Box>>&             a_boxes,
                               const std::string&               a_realm,
                               const Vector<DisjointBoxLayout>& a_grids,
                               const int                        a_lmin,
                               const int                        a_finestLevel)
{
  CH_TIME("FieldStepper::loadBalanceBoxes");
  if (m_verbosity > 5) {
    pout() << "FieldStepper::loadBalanceBoxes" << endl;
  }

  CH_assert(m_loadBalance && a_realm == m_realm);

  // clang-format off
  // TLDR: This code tries to compute a load for each grid patch by applying a relaxation operator to each box. This means that the load
  //       should be a decent estimate that takes into account boundary conditions, coarse-fine interface arithmetic, and enlargened stencils
  //       near the embedded boundary.
  // clang-format on

  a_procs.resize(1 + a_finestLevel);
  a_boxes.resize(1 + a_finestLevel);

  // We need to make AmrMesh restore some operators that we need in order to create a multigrid object. Fortunately,
  // FieldSolver has routines for doing that but it will not know if AmrMesh has updated it's operators or not. So, we
  // need to regrid them.
  m_amr->regridOperators(a_lmin);

  Loads rankLoads;
  rankLoads.resetLoads();

  // Field solver implementation gets the responsibility of computing loads on each level.
  for (int lvl = 0; lvl <= a_finestLevel; lvl++) {
    Vector<long long> boxLoads = m_fieldSolver->computeLoads(a_grids[lvl], lvl);

    // Do the desired sorting and load balancing
    a_boxes[lvl] = a_grids[lvl].boxArray();

    LoadBalancing::sort(a_boxes[lvl], boxLoads, m_boxSort);
    LoadBalancing::makeBalance(a_procs[lvl], rankLoads, boxLoads, a_boxes[lvl]);
  }
}

void
FieldStepper::setRho(const std::function<Real(const RealVect& a_pos)>& a_rho, const phase::which_phase a_phase) noexcept
{
  CH_TIME("FieldStepper::setRho");
  if (m_verbosity > 5) {
    pout() << "FieldStepper::setRho" << endl;
  }

  if (a_phase == phase::gas) {
    m_rhoGas = a_rho;
  }
  else if (a_phase == phase::solid) {
    m_rhoDielectric = a_rho;
  }
}

void
FieldStepper::setSigma(const std::function<Real(const RealVect& a_pos)>& a_sigma) noexcept
{
  CH_TIME("FieldStepper::setSigma");
  if (m_verbosity > 5) {
    pout() << "FieldStepper::setSigma" << endl;
  }

  m_surfaceChargeDensity = a_sigma;
}

void
FieldStepper::setVoltage(const std::function<Real(const Real a_time)>& a_voltage) noexcept
{
  CH_TIME("FieldStepper::setVoltage");
  if (m_verbosity > 5) {
    pout() << "FieldStepper::setVoltage" << endl;
  }

  m_voltage = a_voltage;
}
} // namespace Electrostatics
} // namespace Physics

#include <CD_NamespaceFooter.H>
