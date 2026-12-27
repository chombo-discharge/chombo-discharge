/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_FieldSolverMG.cpp
 * @brief  Implementation of CD_FieldSolverMG.H
 * @author Robert Marskar
 */

// Std includes
#include <algorithm>

// Chombo includes
#include <CH_Timer.H>

// Our includes
#include <CD_FieldSolverMG.H>
#include <CD_DataOps.H>
#include <CD_NamespaceHeader.H>

FieldSolverMG::FieldSolverMG()
  : m_isSolverSetup(false),
    m_bcOrder(1),
    m_bcWeight(0),
    m_hasSolverPermittivities(false)
#ifdef CH_USE_PETSC
    ,
    m_amgFallback(false),
    m_amgLatched(false),
    m_amgRetryInterval(1),
    m_solvesSinceProbe(0)
#endif
{
  CH_TIME("FieldSolverMG::FieldSolverMG()");

  m_className    = "FieldSolverMG";
  m_optionsTable = &FieldSolverMG::options();

  m_gmg = RefCountedPtr<FieldSolverGMG>(new FieldSolverGMG());
}

FieldSolverMG::~FieldSolverMG()
{
  CH_TIME("FieldSolverMG::~FieldSolverMG()");
}

const Options&
FieldSolverMG::options()
{
  static const Options table = []() {
    Options ret = FieldSolver::baseOptions("FieldSolverMG");

    ret
      .add<int>("bc_order",
                "Order of the least-squares fit for the gradient on electrodes and dielectric surfaces, in both "
                "geometric and algebraic multigrid. Needs mesh.num_ghost, mesh.eb_ghost and, for the algebraic "
                "fallback, mesh.mg_interp_radius at least this large")
      .defaultValue(2)
      .minimum(1)
      .atRegrid()
      .add<int>("bc_weight",
                "Distance weighting of that fit: points are weighted by distance to the power -weight, and 0 weights "
                "them all equally")
      .defaultValue(2)
      .minimum(0)
      .atRegrid()
      .add<bool>("amg_fallback",
                 "When geometric multigrid fails, solve again with PETSc's algebraic multigrid. Needs a PETSc build "
                 "and is ignored otherwise. Not available for periodic domains")
      .defaultValue(true)
      .runtime()
      .add<int>("amg_retry_interval",
                "After algebraic multigrid has rescued a solve, try geometric multigrid again only every this many "
                "solves. 1 tries it on every solve")
      .defaultValue(10)
      .minimum(1)
      .runtime()
      .advanced();

    EllipticSolverChain::addOptions(ret, "gmg_", {"bicgstab", "gmres"}, 10);
    FieldSolverGMG::addMultigridOptions(ret);

    FieldSolverMG::addAlgebraicMultigridOptions(ret);

    return ret;
  }();

  return table;
}

void
FieldSolverMG::addAlgebraicMultigridOptions(Options& a_table)
{
  a_table.add<std::string>("ksp_type", "PETSc Krylov solver, e.g. gmres, fgmres, bicgstab or cg")
    .defaultValue(std::string("gmres"))
    .add<int>("ksp_gmres_restart", "Restart length of GMRES and FGMRES")
    .defaultValue(30)
    .minimum(1)
    .add<std::string>("pc_type",
                      "PETSc preconditioner, e.g. gamg or hypre. With dielectrics it is applied to each phase "
                      "separately")
    .defaultValue(std::string("gamg"))
    .add<std::string>("amg_smoother_ksp",
                      "PETSc Krylov type of the smoother on each level, e.g. chebyshev or richardson")
    .defaultValue(std::string("chebyshev"))
    .advanced()
    .add<std::string>("amg_smoother_pc", "PETSc preconditioner of the smoother on each level, e.g. sor or jacobi")
    .defaultValue(std::string("sor"))
    .advanced()
    .add<int>("amg_smoother_its", "Number of smoothing steps on each level")
    .defaultValue(2)
    .minimum(1)
    .advanced()
    .add<Real>("gamg_threshold", "Threshold below which GAMG drops weak connections; a negative value keeps them all")
    .defaultValue(0.02)
    .advanced()
    .add<int>("gamg_aggressive_coarsening", "Number of levels that GAMG coarsens aggressively")
    .defaultValue(1)
    .minimum(0)
    .advanced()
    .add<Real>("ksp_rtol",
               "Relative tolerance of the PETSc solver. It is measured on the volume-weighted system and, for GMRES, "
               "in the preconditioned norm, so the true residual can be larger")
    .defaultValue(1.E-10)
    .minimum(0.0)
    .add<Real>("ksp_atol", "Absolute tolerance of the PETSc solver; the default effectively turns it off")
    .defaultValue(1.E-50)
    .minimum(0.0)
    .advanced()
    .add<int>("ksp_max_iter", "Maximum number of Krylov iterations")
    .defaultValue(200)
    .minimum(1)
    .add<int>("petsc_verbosity",
              "PETSc output: the residual of each iteration (1), also the true residual (2), and the solver setup (3)")
    .defaultValue(-1);
}

void
FieldSolverMG::parseOptions()
{
  CH_TIME("FieldSolverMG::parseOptions()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverMG::parseOptions()" << endl;
  }

  this->readCaseBlock();
  this->parseVerbosity();
  this->parseDomainBc();
  this->parseVoltage();
  this->parsePlotVariables();
  this->parseRegridSlopes();
  this->parseFillElectrodePotential();
  this->parseSolverSettings();

  // The interface condition is fixed after the first parse, as in FieldSolverGMG. FieldSolverAMG reads it in
  // parseSolverSettings.
  m_gmg->parseJumpBC();
}

void
FieldSolverMG::parseRuntimeOptions()
{
  CH_TIME("FieldSolverMG::parseRuntimeOptions()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverMG::parseRuntimeOptions()" << endl;
  }

  this->readCaseBlock();
  this->parseVerbosity();
  this->parsePlotVariables();
  this->parseRegridSlopes();
  this->parseFillElectrodePotential();
  this->parseSolverSettings();
}

void
FieldSolverMG::parseSolverSettings()
{
  CH_TIME("FieldSolverMG::parseSolverSettings()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverMG::parseSolverSettings()" << endl;
  }

  m_bcOrder  = this->option<int>("bc_order");
  m_bcWeight = this->option<int>("bc_weight");

  if (m_bcOrder < 1 || m_bcWeight < 0) {
    MayDay::Abort("FieldSolverMG::parseSolverSettings -- 'bc_order' must be at least 1 and 'bc_weight' non-negative");
  }

  // The geometric multigrid solver reads its settings under this class's name. Its stencil settings come from
  // bc_order/bc_weight.
  m_gmg->m_className    = m_className;
  m_gmg->m_verbosity    = m_verbosity;
  m_gmg->m_optionsTable = m_optionsTable;
  m_gmg->m_caseBlock    = m_caseBlock;

  m_gmg->parseMultigridSettings();
  m_gmg->parseKrylovSettings("gmg_");
  m_gmg->parseKappaSource();

  m_gmg->m_multigridBcOrder    = m_bcOrder;
  m_gmg->m_multigridBcWeight   = m_bcWeight;
  m_gmg->m_multigridJumpOrder  = m_bcOrder;
  m_gmg->m_multigridJumpWeight = m_bcWeight;

  const bool amgFallback      = this->option<bool>("amg_fallback");
  const int  amgRetryInterval = this->option<int>("amg_retry_interval");

#ifdef CH_USE_PETSC
  m_amgFallback      = amgFallback;
  m_amgRetryInterval = std::max(1, amgRetryInterval);

  if (m_amgFallback) {
    // The algebraic multigrid solver also reads its settings under this class's name, and uses the same EB stencils
    // as geometric multigrid. Its settings cannot change while running, so they are read when the solver is made.
    if (m_amg.isNull()) {
      m_amg = RefCountedPtr<FieldSolverAMG>(new FieldSolverAMG());

      m_amg->m_className    = m_className;
      m_amg->m_optionsTable = m_optionsTable;
      m_amg->m_caseBlock    = m_caseBlock;

      m_amg->parseSolverSettings();
    }

    m_amg->m_verbosity = m_verbosity;

    m_amg->m_ebOrder  = m_bcOrder;
    m_amg->m_ebWeight = m_bcWeight;
  }
  else {
    m_amg        = RefCountedPtr<FieldSolverAMG>();
    m_amgLatched = false;
  }
#else
  (void)amgRetryInterval;

  if (amgFallback) {
    pout() << "FieldSolverMG -- 'amg_fallback' is ignored because chombo-discharge was built without PETSc" << endl;
  }
#endif
}

void
FieldSolverMG::syncSolvers()
{
  CH_TIME("FieldSolverMG::syncSolvers()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverMG::syncSolvers()" << endl;
  }

  m_gmg->aliasState(*this);

#ifdef CH_USE_PETSC
  if (!m_amg.isNull()) {
    m_amg->aliasState(*this);
  }
#endif
}

void
FieldSolverMG::registerOperators()
{
  CH_TIME("FieldSolverMG::registerOperators()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverMG::registerOperators()" << endl;
  }

  CH_assert(!m_amr.isNull());

  // The operators of geometric multigrid include all those that algebraic multigrid needs.
  this->syncSolvers();

  m_gmg->registerOperators();
}

void
FieldSolverMG::allocate()
{
  CH_TIME("FieldSolverMG::allocate()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverMG::allocate()" << endl;
  }

  FieldSolver::allocate();

  this->syncSolvers();
}

void
FieldSolverMG::deallocate()
{
  CH_TIME("FieldSolverMG::deallocate()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverMG::deallocate()" << endl;
  }

  FieldSolver::deallocate();

  m_hasSolverPermittivities = false;

  m_solverPermCell.clear();
  m_solverPermFace.clear();
  m_solverPermEB.clear();

  // The solvers must not keep the old data alive.
  this->syncSolvers();
}

void
FieldSolverMG::setupSolver()
{
  CH_TIME("FieldSolverMG::setupSolver()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverMG::setupSolver()" << endl;
  }

  this->syncSolvers();

  m_gmg->setupSolver();

#ifdef CH_USE_PETSC
  if (!m_amg.isNull()) {
    m_amg->invalidateSolver();
  }
#endif

  // As in FieldSolverGMG and FieldSolverAMG, a setup restores the permittivities.
  m_hasSolverPermittivities = false;

  m_solverPermCell.clear();
  m_solverPermFace.clear();
  m_solverPermEB.clear();

  m_isSolverSetup = true;
}

void
FieldSolverMG::invalidateSolver()
{
  CH_TIME("FieldSolverMG::invalidateSolver()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverMG::invalidateSolver()" << endl;
  }

  m_gmg->invalidateSolver();

#ifdef CH_USE_PETSC
  if (!m_amg.isNull()) {
    m_amg->invalidateSolver();
  }
#endif

  m_isSolverSetup = false;
}

void
FieldSolverMG::setSolverPermittivities(const MFAMRCellData& a_permittivityCell,
                                       const MFAMRFluxData& a_permittivityFace,
                                       const MFAMRIVData&   a_permittivityEB)
{
  CH_TIME("FieldSolverMG::setSolverPermittivities()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverMG::setSolverPermittivities()" << endl;
  }

  if (!m_isSolverSetup) {
    MayDay::Error("FieldSolverMG::setSolverPermittivities -- must set up solver first!");
  }

  m_gmg->setSolverPermittivities(a_permittivityCell, a_permittivityFace, a_permittivityEB);

  // Keep the coefficients for algebraic multigrid, which may be set up later. The copies share the caller's storage.
  m_hasSolverPermittivities = true;

  m_solverPermCell = a_permittivityCell;
  m_solverPermFace = a_permittivityFace;
  m_solverPermEB   = a_permittivityEB;

#ifdef CH_USE_PETSC
  if (!m_amg.isNull() && m_amg->m_isSolverSetup) {
    m_amg->setSolverPermittivities(a_permittivityCell, a_permittivityFace, a_permittivityEB);
  }
#endif
}

void
FieldSolverMG::preRegrid(const int a_lbase, const int a_oldFinestLevel)
{
  CH_TIME("FieldSolverMG::preRegrid(int, int)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverMG::preRegrid(int, int)" << endl;
  }

  FieldSolver::preRegrid(a_lbase, a_oldFinestLevel);

  this->invalidateSolver();
}

void
FieldSolverMG::regrid(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel)
{
  CH_TIME("FieldSolverMG::regrid(int, int, int)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverMG::regrid(int, int, int)" << endl;
  }

  FieldSolver::regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);

  this->invalidateSolver();
}

bool
FieldSolverMG::solve(MFAMRCellData& a_phi, const MFAMRCellData& a_rho, const EBAMRIVData& a_sigma, const bool a_zeroPhi)
{
  CH_TIME("FieldSolverMG::solve(MFAMRCellData, MFAMRCellData, EBAMRIVData, bool)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverMG::solve(MFAMRCellData, MFAMRCellData, EBAMRIVData, bool)" << endl;
  }

  if (!m_isSolverSetup) {
    this->setupSolver();
  }

  // Pass on the time, which the boundary conditions and the covered-cell potential depend on.
  this->syncSolvers();

#ifdef CH_USE_PETSC
  std::string reason;

  const bool useAMG = m_amgFallback && this->isAMGSupported(reason);

  if (useAMG) {
    // While latched onto algebraic multigrid, geometric multigrid is only re-tried every m_amgRetryInterval solves.
    bool tryGMG = true;

    if (m_amgLatched) {
      m_solvesSinceProbe++;

      if (m_solvesSinceProbe < m_amgRetryInterval) {
        tryGMG = false;
      }
      else {
        m_solvesSinceProbe = 0;
      }
    }

    if (a_zeroPhi) {
      DataOps::setValue(a_phi, 0.0);
    }

    if (tryGMG) {
      // Initial guess of this solve. Algebraic multigrid starts from it when geometric multigrid fails.
      Scratch<MFAMRCellData> phiStart = m_amr->fetchScratch<MFAMRCellData>(m_realm,
                                                                           m_nComp,
                                                                           m_amr->getNumberOfGhostCells());

      DataOps::copy(phiStart, a_phi);

      if (m_gmg->solve(a_phi, a_rho, a_sigma, false)) {
        if (m_amgLatched) {
          pout() << "FieldSolverMG::solve -- geometric multigrid converged again" << endl;
        }

        m_amgLatched       = false;
        m_solvesSinceProbe = 0;

        return true;
      }

      // Algebraic multigrid starts from the same initial guess as geometric multigrid did.
      DataOps::copy(a_phi, phiStart);

      if (!m_amgLatched) {
        pout() << "FieldSolverMG::solve -- geometric multigrid did not converge; falling back to algebraic multigrid"
               << endl;
      }
    }

    const bool converged = this->solveAMG(a_phi, a_rho, a_sigma);

    if (converged) {
      m_amgLatched = true;
    }
    else {
      pout() << "FieldSolverMG::solve -- algebraic multigrid did not converge either" << endl;
    }

    return converged;
  }

  const bool converged = m_gmg->solve(a_phi, a_rho, a_sigma, a_zeroPhi);

  if (!converged && m_amgFallback) {
    pout() << "FieldSolverMG::solve -- geometric multigrid did not converge, and the algebraic multigrid fallback is "
           << "not available: " << reason << endl;
  }

  return converged;
#else
  return m_gmg->solve(a_phi, a_rho, a_sigma, a_zeroPhi);
#endif
}

#ifdef CH_USE_PETSC
bool
FieldSolverMG::isAMGSupported(std::string& a_reason) const
{
  CH_TIME("FieldSolverMG::isAMGSupported(std::string)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverMG::isAMGSupported(std::string)" << endl;
  }

  const ProblemDomain& domain = m_amr->getDomains()[0];

  for (int dir = 0; dir < SpaceDim; dir++) {
    if (domain.isPeriodic(dir)) {
      a_reason = "the domain is periodic";

      return false;
    }
  }

  // The EB stencils of algebraic multigrid reach as far as their order, which the coarse-fine interpolators must
  // cover.
  for (int lvl = 1; lvl <= m_amr->getFinestLevel(); lvl++) {
    const RefCountedPtr<EBMultigridInterpolator>& interp = m_amr->getMultigridInterpolator(m_realm, phase::gas)[lvl];

    if (!interp.isNull() && m_bcOrder > interp->getGhostCF()) {
      a_reason = "bc_order is larger than the coarse-fine interpolation radius (AmrMesh.mg_interp_radius)";

      return false;
    }
  }

  return true;
}

bool
FieldSolverMG::solveAMG(MFAMRCellData& a_phi, const MFAMRCellData& a_rho, const EBAMRIVData& a_sigma)
{
  CH_TIME("FieldSolverMG::solveAMG(MFAMRCellData, MFAMRCellData, EBAMRIVData)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverMG::solveAMG(MFAMRCellData, MFAMRCellData, EBAMRIVData)" << endl;
  }

  CH_assert(!m_amg.isNull());

  // Algebraic multigrid is set up on demand, with the permittivities that geometric multigrid currently uses.
  if (!m_amg->m_isSolverSetup) {
    m_amg->setupSolver();

    if (m_hasSolverPermittivities) {
      m_amg->setSolverPermittivities(m_solverPermCell, m_solverPermFace, m_solverPermEB);
    }
  }

  const bool converged = m_amg->solve(a_phi, a_rho, a_sigma, false);

  // As in FieldSolverGMG: optionally fill the covered cells with the electrode potential, for visualization.
  if (m_fillElectrodePotential) {
    this->fillCoveredPotential(a_phi);
  }

  return converged;
}
#endif

void
FieldSolverMG::computeElectricField(MFAMRCellData& a_E, const MFAMRCellData& a_potential) const
{
  CH_TIME("FieldSolverMG::computeElectricField(MFAMRCellData, MFAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverMG::computeElectricField(MFAMRCellData, MFAMRCellData)" << endl;
  }

  m_gmg->computeElectricField(a_E, a_potential);
}

void
FieldSolverMG::computeElectricField(MFAMRFluxData& a_E, const MFAMRCellData& a_potential) const
{
  CH_TIME("FieldSolverMG::computeElectricField(MFAMRFluxData, MFAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverMG::computeElectricField(MFAMRFluxData, MFAMRCellData)" << endl;
  }

  m_gmg->computeElectricField(a_E, a_potential);
}

void
FieldSolverMG::computeElectricField(EBAMRCellData&           a_E,
                                    const phase::which_phase a_phase,
                                    const MFAMRCellData&     a_potential) const
{
  CH_TIME("FieldSolverMG::computeElectricField(EBAMRCellData, phase, MFAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverMG::computeElectricField(EBAMRCellData, phase, MFAMRCellData)" << endl;
  }

  m_gmg->computeElectricField(a_E, a_phase, a_potential);
}

void
FieldSolverMG::computeElectricField(EBAMRFluxData&           a_E,
                                    const phase::which_phase a_phase,
                                    const MFAMRCellData&     a_potential) const
{
  CH_TIME("FieldSolverMG::computeElectricField(EBAMRFluxData, phase, MFAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverMG::computeElectricField(EBAMRFluxData, phase, MFAMRCellData)" << endl;
  }

  m_gmg->computeElectricField(a_E, a_phase, a_potential);
}

Vector<long long>
FieldSolverMG::computeLoads(const DisjointBoxLayout& a_dbl, const int a_level)
{
  CH_TIME("FieldSolverMG::computeLoads(DisjointBoxLayout, int)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverMG::computeLoads(DisjointBoxLayout, int)" << endl;
  }

  this->syncSolvers();

  return m_gmg->computeLoads(a_dbl, a_level);
}

#include <CD_NamespaceFooter.H>
