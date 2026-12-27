/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_TimeStepper.cpp
 * @brief  Implementation of CD_TimeStepper.H
 * @author Robert Marskar
 */

// Our includes
#include <CD_TimeStepper.H>
#include <CD_LoadBalancing.H>
#include <CD_NamespaceHeader.H>

TimeStepper::TimeStepper() : m_time(0.0), m_keepGoing(true)
{}

TimeStepper::~TimeStepper() = default;

void
TimeStepper::setAmr(const RefCountedPtr<AmrMesh>& a_amr)
{
  CH_TIME("TimeStepper::setAmr(RefCountedPtr<AmrMesh>)");
  if (m_verbosity > 5) {
    pout() << "TimeStepper::setAmr(RefCountedPtr<AmrMesh>)" << endl;
  }

  CH_assert(!a_amr.isNull());

  m_amr = a_amr;
}

void
TimeStepper::setComputationalGeometry(const RefCountedPtr<ComputationalGeometry>& a_computationalGeometry)
{
  CH_TIME("TimeStepper::setComputationalGeometry(RefCountedPtr<ComputationalGeometry>)");
  if (m_verbosity > 5) {
    pout() << "TimeStepper::setComputationalGeometry(RefCountedPtr<ComputationalGeometry>)" << endl;
  }

  CH_assert(!a_computationalGeometry.isNull());

  m_computationalGeometry = a_computationalGeometry;
}

bool
TimeStepper::keepGoing() const
{
  CH_TIME("TimeStepper::keepGoing()");

  return m_keepGoing;
}

bool
TimeStepper::needToRegrid()
{
  CH_TIME("TimeStepper::needToRegrid()");
  if (m_verbosity > 5) {
    pout() << "TimeStepper::needToRegrid()" << endl;
  }

  return false;
}

void
TimeStepper::parseRuntimeOptions()
{
  CH_TIME("TimeStepper::parseRuntimeOptions()");
  if (m_verbosity > 5) {
    pout() << "TimeStepper::parseRuntimeOptions()" << endl;
  }
}

Vector<long int>
TimeStepper::getCheckpointLoads(const std::string& a_realm, int a_level) const
{
  CH_TIME("TimeStepper::getCheckpointLoads(string, int)");
  if (m_verbosity > 5) {
    pout() << "TimeStepper::getCheckpointLoads(string, int)" << endl;
  }

  const DisjointBoxLayout& dbl      = m_amr->getGrids(a_realm)[a_level];
  const Vector<Box>&       boxArray = dbl.boxArray();

  Vector<long int> loads(boxArray.size(), 0L);
  for (int i = 0; i < boxArray.size(); i++) {
    loads[i] = static_cast<long>(boxArray[i].numPts());
  }

  return loads;
}

bool
TimeStepper::loadBalanceThisRealm(const std::string& /*a_realm*/) const
{
  CH_TIME("TimeStepper::loadBalanceThisRealm(string)");
  if (m_verbosity > 5) {
    pout() << "TimeStepper::loadBalanceThisRealm(string)" << endl;
  }

  return false;
}

void
TimeStepper::loadBalanceBoxes(Vector<Vector<int>>& a_procs,
                              Vector<Vector<Box>>& a_boxes,
                              const std::string& /*a_realm*/,
                              const Vector<DisjointBoxLayout>& a_grids,
                              int /*a_lmin*/,
                              int a_finestLevel)
{
  CH_TIME("TimeStepper::loadBalanceBoxes");
  if (m_verbosity > 5) {
    pout() << "TimeStepper::loadBalanceBoxes" << endl;
  }

  a_procs.resize(1 + a_finestLevel);
  a_boxes.resize(1 + a_finestLevel);

  Loads rankLoads;
  rankLoads.resetLoads();

  for (int lvl = 0; lvl <= a_finestLevel; lvl++) {
    a_boxes[lvl] = a_grids[lvl].boxArray();

    Vector<long int> boxLoads(a_boxes[lvl].size());

    for (int ibox = 0; ibox < a_boxes[lvl].size(); ibox++) {
      boxLoads[ibox] = static_cast<long>(a_boxes[lvl][ibox].numPts());
    }

    LoadBalancing::makeBalance(a_procs[lvl], rankLoads, boxLoads, a_boxes[lvl]);
  }
}

#ifdef CH_USE_HDF5
void
TimeStepper::readCheckpointHeader(HDF5HeaderData& a_header)
{}
#endif

#ifdef CH_USE_HDF5
void
TimeStepper::writeCheckpointHeader(HDF5HeaderData& a_header) const
{}
#endif

void
TimeStepper::prePlot()
{}

void
TimeStepper::postPlot()
{}

int
TimeStepper::getNumberOfPlotVariables() const
{
  CH_TIME("TimeStepper::getNumberOfPlotVariables");

  return this->variables().numberOfPlotComponents();
}

Vector<std::string>
TimeStepper::getPlotVariableNames() const
{
  CH_TIME("TimeStepper::getPlotVariableNames");

  return this->variables().plotNames();
}

void
TimeStepper::writePlotData(LevelData<EBCellFAB>& a_output,
                           int&                  a_icomp,
                           const std::string&    a_outputRealm,
                           const int             a_level) const
{
  CH_TIME("TimeStepper::writePlotData");

  CH_assert(a_level >= 0);
  CH_assert(a_level <= m_amr->getFinestLevel());

  this->variables().writePlotData(a_output, a_icomp, a_outputRealm, a_level);
}

Registry<TimeStepper, BuildContext&>&
TimeStepper::registry()
{
  static Registry<TimeStepper, BuildContext&> registry("time stepper");

  return registry;
}

std::vector<std::pair<std::string, Solver*>>
TimeStepper::solvers() const
{
  CH_TIME("TimeStepper::solvers");

  return std::vector<std::pair<std::string, Solver*>>();
}

void
TimeStepper::allocate()
{
  CH_TIME("TimeStepper::allocate");

  for (const auto& solver : this->solvers()) {
    solver.second->allocate();
  }
}

void
TimeStepper::initialData()
{
  CH_TIME("TimeStepper::initialData");
}

void
TimeStepper::postInitialize()
{
  CH_TIME("TimeStepper::postInitialize");
}

void
TimeStepper::postCheckpointSetup()
{
  CH_TIME("TimeStepper::postCheckpointSetup");
}

void
TimeStepper::printStepReport()
{
  CH_TIME("TimeStepper::printStepReport");
}

void
TimeStepper::registerOperators()
{
  CH_TIME("TimeStepper::registerOperators");

  for (const auto& solver : this->solvers()) {
    solver.second->registerOperators();
  }
}

#ifdef CH_USE_HDF5
void
TimeStepper::writeCheckpointData(CheckpointData& a_checkpoint, const int a_lvl) const
{
  CH_TIME("TimeStepper::writeCheckpointData");

  for (const auto& solver : this->solvers()) {
    solver.second->writeCheckpointLevel(a_checkpoint, a_lvl);
  }
}
#endif

#ifdef CH_USE_HDF5
void
TimeStepper::readCheckpointData(CheckpointData& a_checkpoint, const int a_lvl)
{
  CH_TIME("TimeStepper::readCheckpointData");

  for (const auto& solver : this->solvers()) {
    solver.second->readCheckpointLevel(a_checkpoint, a_lvl);
  }
}
#endif

VariableTable
TimeStepper::variables() const
{
  CH_TIME("TimeStepper::variables");

  VariableTable table;

  for (const auto& solver : this->solvers()) {
    table.append(solver.second->variables(), solver.first);
  }

  return table;
}

void
TimeStepper::synchronizeSolverTimes(const int a_step, const Real a_time, const Real a_dt)
{
  CH_TIME("TimeStepper::synchronizeSolverTimes");

  m_timeStep = a_step;
  m_time     = a_time;
  m_dt       = a_dt;

  for (const auto& solver : this->solvers()) {
    solver.second->setTime(a_step, a_time, a_dt);
  }
}

void
TimeStepper::preRegrid(const int a_lmin, const int a_oldFinestLevel)
{
  CH_TIME("TimeStepper::preRegrid");

  for (const auto& solver : this->solvers()) {
    solver.second->preRegrid(a_lmin, a_oldFinestLevel);
  }
}

void
TimeStepper::regrid(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel)
{
  CH_TIME("TimeStepper::regrid");

  for (const auto& solver : this->solvers()) {
    solver.second->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
  }
}

void
TimeStepper::postRegrid()
{
  CH_TIME("TimeStepper::postRegrid");
}

Real
TimeStepper::getTime() const noexcept
{
  return m_time;
}

#include <CD_NamespaceFooter.H>
#include <utility>
