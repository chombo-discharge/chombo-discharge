/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_MeshODESolverImplem.H
 * @brief  Implementation of CD_MeshODESolver.H
 * @author Robert Marskar
 */

#ifndef CD_MESHODESOLVERIMPLEM_H
#define CD_MESHODESOLVERIMPLEM_H

// Chombo includes
#include <CH_Timer.H>

// Our includes
#include <CD_ParmParseBridge.H>
#include <CD_MeshODESolver.H>
#include <CD_DischargeIO.H>
#include <CD_BoxLoops.H>
#include <CD_Location.H>
#include <CD_NamespaceHeader.H>

template <size_t N>
MeshODESolver<N>::MeshODESolver()
  : m_verbosity(-1), m_name("MeshODESolver"), m_className("MeshODESolver"), m_realm(Realm::Primal), m_phase(phase::gas)
{
  CH_TIME("MeshODESolver::MeshODESolver()");

  m_optionsTable = &MeshODESolver<N>::options();

  this->parseOptions();
}

template <size_t N>
MeshODESolver<N>::MeshODESolver(const RefCountedPtr<AmrMesh>& a_amr) noexcept : MeshODESolver<N>()
{
  CH_TIME("MeshODESolver::MeshODESolver(AMR)");

  m_amr = a_amr;
}

template <size_t N>
MeshODESolver<N>::~MeshODESolver()
{
  CH_TIME("MeshODESolver::~MeshODESolver");
}

template <size_t N>
void
MeshODESolver<N>::setAmr(const RefCountedPtr<AmrMesh>& a_amrMesh) noexcept
{
  CH_TIME("MeshODESolver::setAmr");
  if (m_verbosity > 5) {
    pout() << m_name + "::setAmr" << endl;
  }

  m_amr = a_amrMesh;
}

template <size_t N>
const Options&
MeshODESolver<N>::options()
{
  static const Options table = Options("MeshODESolver", "The solver of ODEs in each cell")
                                 .add<int>("verbosity", "Verbosity of the solver")
                                 .defaultValue(-1)
                                 .runtime()
                                 .add<std::vector<std::string>>("plt_vars", "Plot variables: phi, rhs")
                                 .defaultValue(std::vector<std::string>{"phi", "rhs"})
                                 .runtime()
                                 .add<bool>("use_regrid_slopes", "Use slopes when regridding")
                                 .defaultValue(false)
                                 .runtime();

  return table;
}

template <size_t N>
void
MeshODESolver<N>::parseOptions() noexcept
{
  CH_TIME("MeshODESolver::parseOptions");

  this->readCaseBlock();

  m_verbosity    = this->option<int>("verbosity");
  m_regridSlopes = this->option<bool>("use_regrid_slopes");

  this->parsePlotVariables();

  if (m_verbosity > 5) {
    pout() << m_name + "::parseOptions()" << endl;
  }
}

template <size_t N>
void
MeshODESolver<N>::parseRuntimeOptions() noexcept
{
  CH_TIME("MeshODESolver::parseRuntimeOptions()");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseRuntimeOptions()" << endl;
  }

  this->readCaseBlock();

  m_verbosity    = this->option<int>("verbosity");
  m_regridSlopes = this->option<bool>("use_regrid_slopes");

  this->parsePlotVariables();
}

template <size_t N>
void
MeshODESolver<N>::parsePlotVariables() noexcept
{
  CH_TIME("MeshODESolver::parsePlotVariables()");
  if (m_verbosity > 5) {
    pout() << m_name + "::parsePlotVariables()" << endl;
  }

  m_plotPhi = false;
  m_plotRHS = false;

  const std::vector<std::string> str = this->option<std::vector<std::string>>("plt_vars");

  const int num = static_cast<int>(str.size());

  if (num > 0) {

    for (int i = 0; i < num; i++) {
      if (str[i] == "phi") {
        m_plotPhi = true;
      }
      else if (str[i] == "rhs") {
        m_plotRHS = true;
      }
    }
  }
}

template <size_t N>
EBAMRCellData&
MeshODESolver<N>::getPhi() noexcept
{
  CH_TIME("MeshODESolver::getPhi()");
  if (m_verbosity > 5) {
    pout() << m_name + "::getPhi()" << endl;
  }

  return m_phi;
}

template <size_t N>
const EBAMRCellData&
MeshODESolver<N>::getPhi() const noexcept
{
  CH_TIME("MeshODESolver::getPhi()");
  if (m_verbosity > 5) {
    pout() << m_name + "::getPhi()" << endl;
  }

  return m_phi;
}

template <size_t N>
EBAMRCellData&
MeshODESolver<N>::getRHS() noexcept
{
  CH_TIME("MeshODESolver::getRHS()");
  if (m_verbosity > 5) {
    pout() << m_name + "::getRHS()" << endl;
  }

  return m_rhs;
}

template <size_t N>
const EBAMRCellData&
MeshODESolver<N>::getRHS() const noexcept
{
  CH_TIME("MeshODESolver::getRHS()");
  if (m_verbosity > 5) {
    pout() << m_name + "::getRHS()" << endl;
  }

  return m_rhs;
}

template <size_t N>
void
MeshODESolver<N>::setPhi(const std::function<Real(const RealVect& a_pos)>& a_phiFunc, const size_t a_comp) noexcept
{
  CH_TIME("MeshODESolver::setPhi(std::function, size_t)");
  if (m_verbosity > 5) {
    pout() << m_name + "::setPhi(std::function, size_t)" << endl;
  }

  DataOps::setValue(m_phi,
                    a_phiFunc,
                    m_amr->getProbLo(),
                    m_amr->getDx(),
                    a_comp,
                    m_amr->getMultiCutVofIterator(m_realm, m_phase));
}

template <size_t N>
void
MeshODESolver<N>::setPhi(const std::function<std::array<Real, N>(const RealVect& a_pos)>& a_phiFunc) noexcept
{
  CH_TIME("MeshODESolver::setPhi(std::function)");
  if (m_verbosity > 5) {
    pout() << m_name + "::setPhi(std::function)" << endl;
  }

  constexpr int comp = 0;

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl    = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit    = dbl.dataIterator();
    const RealVect&          dx     = m_amr->getDx()[lvl];
    const EBISLayout&        ebisl  = m_amr->getEBISLayout(m_realm, m_phase)[lvl];
    const RealVect&          probLo = m_amr->getProbLo();

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      EBCellFAB&           phi        = (*m_phi[lvl])[din];
      const EBISBox&       ebisbox    = ebisl[din];
      FArrayBox&           phiFAB     = phi.getFArrayBox();
      const BaseFab<bool>& validCells = (*m_amr->getValidCells(m_realm)[lvl])[din];

      // Regular kernel. Only do cells that are not covered by a finer grid.
      auto regularKernel = [&](const IntVect& iv) -> void {
        std::array<Real, N> y{};

        if (validCells(iv, comp) && ebisbox.isRegular(iv)) {
          const RealVect pos = probLo + (0.5 * RealVect::Unit + RealVect(iv)) * dx;

          y = a_phiFunc(pos);
        }

        // Put right-hand side in mesh data. This is set to zero if the cell is covered by a finer grid cell.
        for (size_t i = 0; i < N; i++) {
          phiFAB(iv, static_cast<int>(i)) = y[i];
        }
      };

      // Irregular kernel. Only do cells that are not covered by a finer grid.
      auto irregularKernel = [&](const VolIndex& vof) -> void {
        std::array<Real, N> y{};
        const IntVect       iv = vof.gridIndex();

        if (validCells(iv, comp)) {
          const RealVect pos = probLo + Location::position(Location::Cell::Centroid, vof, ebisbox, dx);

          y = a_phiFunc(pos);
        }

        // Put right-hand side in mesh data. This is set to zero if the cell is covered by a finer grid cell.
        for (size_t i = 0; i < N; i++) {
          phi(vof, i) = y[i];
        }
      };

      // Kernel regions.
      const Box    cellBox = dbl[din];
      VoFIterator& vofit   = (*m_amr->getVofIterator(m_realm, m_phase)[lvl])[din];

      // Run the kernels. Not vectorizable: a_phiFunc(pos) is a std::function callback per cell.
      // Multi-cut N/A: the regular kernel uses the cell-CENTER position while the irregular kernel uses the
      // CENTROID (a_phiFunc is position-dependent), so singly-cut cells cannot fold into the regular kernel.
      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
      BoxLoops::loop(vofit, irregularKernel);
    }
  }
}

template <size_t N>
void
MeshODESolver<N>::setRHS(const std::function<Real(const RealVect& a_pos)>& a_srcFunc, const size_t a_comp) noexcept
{
  CH_TIME("MeshODESolver::setRHS(std::function, size_t)");
  if (m_verbosity > 5) {
    pout() << m_name + "::setRHS(std::function, size_t)" << endl;
  }

  DataOps::setValue(m_rhs,
                    a_srcFunc,
                    m_amr->getProbLo(),
                    m_amr->getDx(),
                    a_comp,
                    m_amr->getMultiCutVofIterator(m_realm, m_phase));
}

template <size_t N>
void
MeshODESolver<N>::computeRHS(const RHSFunction& a_rhsFunction) noexcept
{
  CH_TIME("MeshODESolver::computeRHS(std::function<std::array<Real, N>(...)>)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeRHS(std::function<std::array<Real, N>(...)>)" << endl;
  }

  this->computeRHS(m_rhs, a_rhsFunction);
}

template <size_t N>
void
MeshODESolver<N>::computeRHS(EBAMRCellData& a_rhs, const RHSFunction& a_rhsFunction) const noexcept
{
  CH_TIME("MeshODESolver::computeRHS(EBAMRCellData, std::function<std::array<Real, N>(...)>)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeRHS(EBAMRCellData, std::function<std::array<Real, N>(...)>)" << endl;
  }

  constexpr int comp = 0;

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl   = m_amr->getGrids(m_realm)[lvl];
    const EBISLayout&        ebisl = m_amr->getEBISLayout(m_realm, m_phase)[lvl];
    const DataIterator&      dit   = dbl.dataIterator();

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      EBCellFAB&       rhs     = (*a_rhs[lvl])[din];
      const EBCellFAB& phi     = (*m_phi[lvl])[din];
      const EBISBox&   ebisbox = ebisl[din];

      FArrayBox&       rhsFAB = rhs.getFArrayBox();
      const FArrayBox& phiFAB = phi.getFArrayBox();

      const BaseFab<bool>& validCells = (*m_amr->getValidCells(m_realm)[lvl])[din];

      // Regular kernel. Only do cells that are not covered by a finer grid.
      auto regularKernel = [&](const IntVect& iv) -> void {
        std::array<Real, N> y{};
        std::array<Real, N> f{};

        if (validCells(iv, comp) && ebisbox.isRegular(iv)) {

          // Make y from the mesh data.
          for (size_t i = 0; i < N; i++) {
            y[i] = phiFAB(iv, static_cast<int>(i));
          }

          // Compute the right-hand side.
          f = a_rhsFunction(y, m_time);
        }

        // Put right-hand side in mesh data. This is set to zero if the cell is covered by a finer grid cell.
        for (size_t i = 0; i < N; i++) {
          rhsFAB(iv, static_cast<int>(i)) = f[i];
        }
      };

      // Irregular kernel. Only do cells that are not covered by a finer grid.
      auto irregularKernel = [&](const VolIndex& vof) -> void {
        std::array<Real, N> y{};
        std::array<Real, N> f{};

        const IntVect iv = vof.gridIndex();

        if (validCells(iv, comp)) {

          // Make y from the mesh data.
          for (size_t i = 0; i < N; i++) {
            y[i] = phi(vof, i);
          }

          // Compute the right-hand side.
          f = a_rhsFunction(y, m_time);
        }

        // Put right-hand side in mesh data. This is set to zero if the cell is covered by a finer grid cell.
        for (size_t i = 0; i < N; i++) {
          rhs(vof, i) = f[i];
        }
      };

      // Kernel regions.
      const Box    cellBox = dbl[din];
      VoFIterator& vofit   = (*m_amr->getVofIterator(m_realm, m_phase)[lvl])[din];

      // Run the kernels. Not vectorizable: a_rhsFunction(y, m_time) is a std::function callback per cell.
      // Multi-cut investigated, NOT applied: a_rhsFunction is position-independent so singly-cut cells could
      // in principle fold into the regular kernel (not-covered mask + getMultiCutVofIterator). Not done
      // because the not-covered mask also includes multi-valued cells, and letting the regular kernel write
      // their single-valued-FAB entry (today left at 0) is not provably observationally-neutral; the gain is
      // marginal since the per-cell std::function call dominates and stays non-vectorizable regardless.
      BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
      BoxLoops::loop(vofit, irregularKernel);
    }
  }
}

template <size_t N>
void
MeshODESolver<N>::allocate() noexcept
{
  CH_TIME("MeshODESolver::allocate()");
  if (m_verbosity > 5) {
    pout() << m_name + "::allocate()" << endl;
  }

  m_amr->allocate(m_phi, m_realm, m_phase, N);
  m_amr->allocate(m_rhs, m_realm, m_phase, N);
}

template <size_t N>
void
MeshODESolver<N>::preRegrid(const int /*a_lbase*/, const int /*a_oldFinestLevel*/) noexcept
{
  CH_TIME("MeshODESolver::preRegrid(int, int)");
  if (m_verbosity > 5) {
    pout() << m_name + "::preRegrid(int, int)" << endl;
  }

  m_amr->allocate(m_cache, m_realm, m_phase, N);
  m_amr->copyData(m_cache, m_phi);

  m_phi.clear();
}

template <size_t N>
void
MeshODESolver<N>::regrid(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel) noexcept
{
  CH_TIME("MeshODESolver::regrid(int, int, int)");
  if (m_verbosity > 5) {
    pout() << m_name + "::regrid(int, int, int)" << endl;
  }

  this->allocate();

  const EBCoarseToFineInterp::Type interpType = m_regridSlopes ? EBCoarseToFineInterp::Type::ConservativeMinMod
                                                               : EBCoarseToFineInterp::Type::ConservativePWC;

  m_amr->interpToNewGrids(m_phi, m_cache, m_phase, a_lmin, a_oldFinestLevel, a_newFinestLevel, interpType);

  m_amr->conservativeAverage(m_phi, m_realm, m_phase);
  m_amr->interpGhost(m_phi, m_realm, m_phase);

  m_cache.clear();
}

template <size_t N>
std::string
MeshODESolver<N>::getRealm() const noexcept
{
  CH_TIME("MeshODESolver::getRealm()");
  if (m_verbosity > 5) {
    pout() << m_name + "::getRealm()" << endl;
  }

  return m_realm;
}

template <size_t N>
std::string
MeshODESolver<N>::getName() const noexcept
{
  CH_TIME("MeshODESolver::getName()");
  if (m_verbosity > 5) {
    pout() << m_name + "::getName()" << endl;
  }

  return m_name;
}

template <size_t N>
void
MeshODESolver<N>::setName(const std::string& a_name) noexcept
{
  CH_TIME("MeshODESolver::setName()");
  if (m_verbosity > 5) {
    pout() << m_name + "::setName()" << endl;
  }

  m_name = a_name;
}

template <size_t N>
void
MeshODESolver<N>::registerOperators() const noexcept
{
  CH_TIME("MeshODESolver::registerOperators()");
  if (m_verbosity > 5) {
    pout() << m_name + "::registerOperators()" << endl;
  }

  CH_assert(!m_amr.isNull());

  m_amr->registerOperator(s_eb_coar_ave, m_realm, m_phase);
  m_amr->registerOperator(s_eb_fill_patch, m_realm, m_phase);
  m_amr->registerOperator(s_eb_fine_interp, m_realm, m_phase);
}

template <size_t N>
void
MeshODESolver<N>::setRealm(const std::string& a_realm) noexcept
{
  CH_TIME("MeshODESolver::setRealm(std::string)");
  if (m_verbosity > 5) {
    pout() << m_name + "::setRealm(std::string)" << endl;
  }

  m_realm.assign(a_realm);
}

template <size_t N>
void
MeshODESolver<N>::setPhase(phase::which_phase a_phase) noexcept
{
  CH_TIME("MeshODESolver::setPhase(phase)");
  if (m_verbosity > 5) {
    pout() << m_name + "::setPhase(phase)" << endl;
  }

  m_phase = a_phase;
}

template <size_t N>
void
MeshODESolver<N>::setVerbosity(const int a_verbosity) noexcept
{
  CH_TIME("MeshODESolver::setVerbosity(int)");
  if (m_verbosity > 5) {
    pout() << m_name + "::setVerbosity(int)" << endl;
  }

  m_verbosity = a_verbosity;
}

template <size_t N>
void
MeshODESolver<N>::setTime(const int a_step, const Real a_time, const Real a_dt) noexcept
{
  CH_TIME("MeshODESolver::setTime(int, Real, Real)");
  if (m_verbosity > 5) {
    pout() << m_name + "::setTime(int, Real, Real)" << endl;
  }

  m_timeStep = a_step;
  m_time     = a_time;
  m_dt       = a_dt;
}

template <size_t N>
void
MeshODESolver<N>::writePlotFile() const noexcept
{
  CH_TIME("MeshODESolver::writePlotFile()");
  if (m_verbosity > 5) {
    pout() << m_name + "::writePlotFile()" << endl;
  }

  // Number of output components and their names
  const int                 numPlotVars  = this->getNumberOfPlotVariables();
  const Vector<std::string> plotVarNames = this->getPlotVariableNames();

  // Allocate storage
  EBAMRCellData output;
  m_amr->allocate(output, m_realm, m_phase, numPlotVars);
  DataOps::setValue(output, 0.0);

  int icomp = 0;
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    this->writePlotData(*output[lvl], icomp, m_realm, lvl);
  }

  char filename[100];
  sprintf(filename, "%s.step%07d.%dd.hdf5", m_name.c_str(), m_timeStep, SpaceDim);
  std::string fname(filename);

  // Alias, because Chombo's EBAMRIO wants raw pointers (but we stick to smart pointers, like God intended).
  Vector<LevelData<EBCellFAB>*> outputPtr;
  m_amr->alias(outputPtr, output);

#ifdef CH_USE_HDF5
  constexpr int numPlotGhost = 0;

  DischargeIO::writeEBHDF5(fname,
                           plotVarNames,
                           m_amr->getGrids(m_realm),
                           outputPtr,
                           m_amr->getDomains(),
                           m_amr->getDx(),
                           m_amr->getRefinementRatios(),
                           m_dt,
                           m_time,
                           m_amr->getProbLo(),
                           DischargeIO::getUseProbLo(),
                           m_amr->getFinestLevel() + 1,
                           numPlotGhost);
#endif
}

template <size_t N>
int
MeshODESolver<N>::getNumberOfPlotVariables() const noexcept
{
  CH_TIME("MeshODESolver::getNumberOfPlotVariables()");
  if (m_verbosity > 5) {
    pout() << m_name + "::getNumberOfPlotVariables()" << endl;
  }

  return this->variables().numberOfPlotComponents();
}

template <size_t N>
Vector<std::string>
MeshODESolver<N>::getPlotVariableNames() const noexcept
{
  CH_TIME("MeshODESolver::getPlotVariableNames()");
  if (m_verbosity > 5) {
    pout() << m_name + "::getPlotVariableNames()" << endl;
  }

  return this->variables().plotNames();
}

template <size_t N>
VariableTable
MeshODESolver<N>::variables() const
{
  CH_TIME("MeshODESolver::variables()");
  if (m_verbosity > 5) {
    pout() << m_name + "::variables()" << endl;
  }

  using Kind = VariableTable::Kind;

  const auto names = [this](const std::string& a_name) -> std::vector<std::string> {
    std::vector<std::string> ret;

    for (size_t i = 0; i < N; i++) {
      ret.emplace_back(m_name + " " + a_name + "-" + std::to_string(i));
    }

    return ret;
  };

  const auto mesh = [this](const EBAMRCellData& a_data) -> VariableTable::Plot {
    const EBAMRCellData* data = &a_data;

    return
      [this,
       data](LevelData<EBCellFAB>& a_output, int& a_comp, const std::string& a_outputRealm, const int a_level) -> void {
        this->writeData(a_output, a_comp, *data, a_outputRealm, a_level, false, true);
      };
  };

  VariableTable table;

  table.add("phi", "", Kind::Cell, Location::Cell::Center, names("phi"), m_plotPhi, mesh(m_phi));
  table.add("rhs", "", Kind::Cell, Location::Cell::Center, names("source"), m_plotRHS, mesh(m_rhs));

  return table;
}

template <size_t N>
void
MeshODESolver<N>::writePlotData(LevelData<EBCellFAB>& a_output,
                                int&                  a_icomp,
                                const std::string&    a_outputRealm,
                                const int             a_level) const noexcept
{
  CH_TIME("MeshODESolver::writePlotData");
  if (m_verbosity > 5) {
    pout() << m_name + "::writePlotData" << endl;
  }

  this->variables().writePlotData(a_output, a_icomp, a_outputRealm, a_level);
}

template <size_t N>
void
MeshODESolver<N>::writeData(LevelData<EBCellFAB>& a_output,
                            int&                  a_comp,
                            const EBAMRCellData&  a_data,
                            const std::string     a_outputRealm,
                            const int             a_level,
                            const bool            a_interpToCentroids,
                            const bool            a_interpGhost) const noexcept

{
  CH_TIMERS("MeshODESolver::writeData");
  CH_TIMER("MeshODESolver::writeData::allocate", t1);
  CH_TIMER("MeshODESolver::writeData::local_copy", t2);
  CH_TIMER("MeshODESolver::writeData::interp_ghost", t3);
  CH_TIMER("MeshODESolver::writeData::interp_centroid", t4);
  CH_TIMER("MeshODESolver::writeData::final_copy", t5);
  if (m_verbosity > 5) {
    pout() << m_name + "::writeData" << endl;
  }

  // Number of components we are working with.
  const int numComp = a_data[a_level]->nComp();

  // Component ranges that we copy to/from.
  const Interval srcInterv(0, numComp - 1);
  const Interval dstInterv(a_comp, a_comp + numComp - 1);

  CH_START(t1);
  Scratch<LevelData<EBCellFAB>> scratch = m_amr->fetchLevelScratch(m_realm,
                                                                   m_phase,
                                                                   a_level,
                                                                   numComp,
                                                                   m_amr->getNumberOfGhostCells());
  CH_STOP(t1);

  CH_START(t2);
  m_amr->copyData(*scratch, *a_data[a_level], a_level, m_realm, m_realm);
  CH_STOP(t2);

  // Interpolate ghost cells
  CH_START(t3);
  if (a_level > 0 && a_interpGhost) {
    m_amr->interpGhost(scratch, *a_data[a_level - 1], a_level, m_realm, m_phase);
  }
  CH_STOP(t3);

  CH_START(t4);
  if (a_interpToCentroids) {
    m_amr->interpToCentroids(scratch, m_realm, m_phase, a_level);
  }
  CH_STOP(t4);

  DataOps::setCoveredValue(scratch, *m_amr->getCoveredCells(m_realm, m_phase)[a_level], 0.0);

  CH_START(t5);
  m_amr->copyData(a_output, *scratch, a_level, a_outputRealm, m_realm, dstInterv, srcInterv);
  CH_STOP(t5);

  a_comp += numComp;
}

#ifdef CH_USE_HDF5
template <size_t N>
void
MeshODESolver<N>::writeCheckpointLevel(CheckpointData& a_checkpoint, const int a_level) const noexcept
{
  CH_TIME("MeshODESolver::writeCheckpointLevel(CheckpointData, int)");
  if (m_verbosity > 5) {
    pout() << m_name + "::writeCheckpointLevel(CheckpointData, int)" << endl;
  }

  a_checkpoint.writeVariable(m_name, m_realm, m_phase, *m_phi[a_level]);
  a_checkpoint.writeVariable(m_name + "_src", m_realm, m_phase, *m_rhs[a_level]);
}
#endif

#ifdef CH_USE_HDF5
template <size_t N>
void
MeshODESolver<N>::readCheckpointLevel(CheckpointData& a_checkpoint, const int a_level) noexcept
{
  CH_TIME("MeshODESolver::readCheckpointLevel(CheckpointData, int)");
  if (m_verbosity > 5) {
    pout() << m_name + "::readCheckpointLevel(CheckpointData, int)" << endl;
  }

  a_checkpoint.readVariable(m_name, m_realm, m_phase, *m_phi[a_level]);
  a_checkpoint.readVariable(m_name + "_src", m_realm, m_phase, *m_rhs[a_level]);
}
#endif

template <size_t N>
void
MeshODESolver<N>::readCaseBlock()
{
  CH_TIME("MeshODESolver::readCaseBlock()");

  CH_assert(m_optionsTable != nullptr);

  const Case::Json block = ParmParseBridge::block("stepper.ode", *m_optionsTable, m_className);

  if (!(m_caseBlock.is_null())) {
    m_optionsTable->reportStaticChanges(block, m_caseBlock, "stepper.ode");
  }

  m_caseBlock = block;
}

template <size_t N>
template <class T>
T
MeshODESolver<N>::option(const std::string& a_key) const
{
  CH_assert(m_optionsTable != nullptr);

  return m_optionsTable->value<T>(m_caseBlock, a_key);
}

#include <CD_NamespaceFooter.H>

#endif
