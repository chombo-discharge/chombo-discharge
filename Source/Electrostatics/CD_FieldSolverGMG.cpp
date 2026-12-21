/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_FieldSolverGMG.cpp
 * @brief  Implementation of FieldSolverGMG.H
 * @author Robert Marskar
 * @todo   Once the new operator is in, check the computeLoads routine.
 */

// Our includes
#include <CD_FieldSolverGMG.H>
#include <CD_DataOps.H>
#include <CD_MultifluidAlias.H>
#include <CD_MFMultigridInterpolator.H>
#include <CD_MFHelmholtzElectrostaticDomainBCFactory.H>
#include <CD_MFHelmholtzElectrostaticEBBCFactory.H>
#include <CD_MFHelmholtzJumpBCFactory.H>
#include <CD_MFHelmholtzSaturationChargeJumpBCFactory.H>
#include <CD_Units.H>
#include <CD_NamespaceHeader.H>

constexpr Real FieldSolverGMG::m_alpha;
constexpr Real FieldSolverGMG::m_beta;

FieldSolverGMG::FieldSolverGMG() : m_isSolverSetup(false)
{
  CH_TIME("FieldSolverGMG::FieldSolverGMG()");

  m_className    = "FieldSolverGMG";
  m_optionsTable = &FieldSolverGMG::options();
}

FieldSolverGMG::~FieldSolverGMG()
{
  CH_TIME("FieldSolverGMG::~FieldSolverGMG()");
}

const Options&
FieldSolverGMG::options()
{
  static const Options table = []() {
    Options ret = FieldSolver::baseOptions("FieldSolverGMG");

    EllipticSolverChain::addOptions(ret, "", {"bicgstab", "gmres"}, 10);
    FieldSolverGMG::addMultigridOptions(ret);
    FieldSolverGMG::addStencilOptions(ret);

    return ret;
  }();

  return table;
}

void
FieldSolverGMG::addMultigridOptions(Options& a_table)
{
  a_table
    .add<int>("gmg_verbosity",
              "Convergence output of multigrid and of the bicgstab and gmres solvers: from 1 a summary of each solve, "
              "from 3 every iteration")
    .defaultValue(-1)
    .atRegrid()
    .add<std::string>("gmg_cycle", "Multigrid cycle: 'vcycle', or 'wcycle', which does more work on coarse levels")
    .defaultValue(std::string("vcycle"))
    .choices({"vcycle", "wcycle"})
    .atRegrid()
    .tokens("gmg_smoother",
            "Multigrid smoother: ['jacobi'], ['red_black'] or ['multi_color'] Gauss-Seidel, ['chebyshev', order, "
            "eigenvalue ratio], or ['ras', n], restricted additive Schwarz with n sweeps on each box per relaxation")
    .defaultValue(Case::Json::array({"red_black"}))
    .atRegrid()
    .add<Real>("gmg_relax_factor", "Damping (over-relaxation) factor of each smoother update, at most 2")
    .defaultValue(1.0)
    .minimum(0.0)
    .maximum(2.0)
    .atRegrid()
    .advanced()
    .add<int>("gmg_pre_smooth", "Number of relaxations on each level before coarsening")
    .defaultValue(8)
    .minimum(0)
    .atRegrid()
    .add<int>("gmg_post_smooth", "Number of relaxations on each level after the coarse-level correction")
    .defaultValue(8)
    .minimum(0)
    .atRegrid()
    .add<int>("gmg_bott_smooth",
              "Number of relaxations on the coarsest multigrid level before the bottom solver is called")
    .defaultValue(0)
    .minimum(0)
    .atRegrid()
    .add<int>("gmg_precond_smooth",
              "Number of relaxations used as the preconditioner of a bicgstab or gmres bottom solver. Not used with a "
              "simple bottom solver")
    .defaultValue(4)
    .minimum(0)
    .atRegrid()
    .advanced()
    .add<int>("gmg_min_iter",
              "Smallest number of multigrid iterations in a solve, also when the tolerance is met earlier. Only used "
              "when solver contains 'gmg'")
    .defaultValue(1)
    .minimum(0)
    .atRegrid()
    .add<int>("gmg_max_iter",
              "Largest number of multigrid iterations before the solve counts as failed and the next solver in the "
              "chain is tried. Only used when solver contains 'gmg'")
    .defaultValue(50)
    .minimum(1)
    .atRegrid()
    .add<Real>("gmg_exit_tol",
               "Multigrid stops when the residual is this fraction of the residual of a zero solution. No solve is "
               "done when the starting guess already meets it. The Krylov tolerance is krylov_eps")
    .defaultValue(1.E-10)
    .minimum(0.0)
    .atRegrid()
    .add<Real>("gmg_exit_hang",
               "Multigrid counts as stalled, and the next solver in the chain is tried, when an iteration reduces the "
               "residual by less than this fraction. Only used when solver contains 'gmg'")
    .defaultValue(0.2)
    .minimum(0.0)
    .maximum(1.0)
    .atRegrid()
    .add<int>("gmg_min_cells",
              "Multigrid coarsens the coarsest grid level until its shortest side has fewer than twice this many "
              "cells. Smaller values give more multigrid levels and a cheaper bottom solve, but a coarser geometry on "
              "the coarsest levels")
    .defaultValue(16)
    .minimum(2)
    .add<int>("gmg_drop_order",
              "Use first-order EB stencils on every level, including coarsened multigrid levels, whose domain has at "
              "most this many cells in some direction. 0 turns this off")
    .defaultValue(0)
    .minimum(0)
    .atRegrid()
    .advanced()
    .add<bool>("gmg_reduce_order",
               "Use first-order EB stencils in cells covered by a finer level and on the coarsened multigrid levels. "
               "Makes multigrid more robust without changing the solution on the finest cells")
    .defaultValue(true)
    .atRegrid()
    .advanced()
    .tokens("gmg_bottom_solver",
            "Solver on the coarsest multigrid level: ['simple', N] runs N relaxations, and ['bicgstab'] or ['gmres'] "
            "run a Krylov solver")
    .defaultValue(Case::Json::array({"simple", 16}))
    .atRegrid()
    .add<int>("gmg_bottom_verbosity", "Convergence output of a bicgstab or gmres bottom solver")
    .defaultValue(-1)
    .atRegrid()
    .add<std::string>("gmg_coarse_fine_fluxes",
                      "How the coarse-side fluxes on refinement boundaries are found: 'reflux' corrects the coarse "
                      "flux afterwards, and 'coarsen' averages the fine fluxes. The two give the same result")
    .defaultValue(std::string("reflux"))
    .choices({"reflux", "coarsen"})
    .atRegrid()
    .advanced();
}

void
FieldSolverGMG::addStencilOptions(Options& a_table)
{
  a_table
    .add<int>("gmg_bc_order",
              "Order of the least-squares fit for the gradient on electrode surfaces. Needs mesh.num_ghost "
              "and mesh.eb_ghost at least this large")
    .defaultValue(2)
    .minimum(1)
    .atRegrid()
    .add<int>("gmg_bc_weight",
              "Distance weighting of the fit on electrode surfaces: points are weighted by distance to the power "
              "-weight, and 0 weights them all equally")
    .defaultValue(2)
    .minimum(0)
    .atRegrid()
    .add<int>("gmg_jump_order",
              "Order of the least-squares fit for the gradient on surfaces between gas and dielectrics. Needs "
              "mesh.num_ghost at least this large")
    .defaultValue(2)
    .minimum(1)
    .atRegrid()
    .add<int>("gmg_jump_weight",
              "Distance weighting of the fit on surfaces between gas and dielectrics: points are weighted by distance "
              "to the power -weight, and 0 weights them all equally")
    .defaultValue(2)
    .minimum(0)
    .atRegrid();
}

void
FieldSolverGMG::parseOptions()
{
  CH_TIME("FieldSolverGMG::parseOptions()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::parseOptions()" << endl;
  }

  this->readCaseBlock();
  this->parseVerbosity();
  this->parseDomainBc();
  this->parseVoltage();
  this->parsePlotVariables();
  this->parseMultigridSettings();
  this->parseStencilSettings();
  this->parseKrylovSettings("");
  this->parseKappaSource();
  this->parseJumpBC();
  this->parseRegridSlopes();
  this->parseFillElectrodePotential();
}

void
FieldSolverGMG::parseRuntimeOptions()
{
  CH_TIME("FieldSolverGMG::parseRuntimeOptions()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::parseRuntimeOptions()" << endl;
  }

  this->readCaseBlock();
  this->parseVerbosity();
  this->parseMultigridSettings();
  this->parseStencilSettings();
  this->parseKrylovSettings("");
  this->parseKappaSource();
  this->parsePlotVariables();
  this->parseRegridSlopes();
  this->parseFillElectrodePotential();
}

void
FieldSolverGMG::parseKappaSource()
{
  CH_TIME("FieldSolverGMG::parseKappaSource()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::parseKappaSource()" << endl;
  }
  m_kappaSource = this->option<bool>("kappa_source");
}

void
FieldSolverGMG::parseMultigridSettings()
{
  CH_TIME("FieldSolverGMG::parseMultigridSettings()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::parseMultigridSettings()" << endl;
  }
  m_multigridRefluxFree = false;

  std::string str;
  m_multigridVerbosity             = this->option<int>("gmg_verbosity");
  m_multigridPreSmooth             = this->option<int>("gmg_pre_smooth");
  m_multigridPostSmooth            = this->option<int>("gmg_post_smooth");
  m_multigridBottomSmooth          = this->option<int>("gmg_bott_smooth");
  m_multigridPreCondSmooth         = this->option<int>("gmg_precond_smooth");
  m_multigridMaxIterations         = this->option<int>("gmg_max_iter");
  m_multigridMinIterations         = this->option<int>("gmg_min_iter");
  m_multigridExitTolerance         = this->option<Real>("gmg_exit_tol");
  m_multigridExitHang              = this->option<Real>("gmg_exit_hang");
  m_minCellsBottom                 = this->option<int>("gmg_min_cells");
  m_domainDropOrder                = this->option<int>("gmg_drop_order");
  m_multigridDropOrder             = this->option<bool>("gmg_reduce_order");
  m_multigridRelaxFactor           = this->option<Real>("gmg_relax_factor");
  m_multigridBottomSolverVerbosity = this->option<int>("gmg_bottom_verbosity");
  m_multigridRefluxFree            = (this->option<std::string>("gmg_coarse_fine_fluxes") == "coarsen");

  // Fetch the desired bottom solver from the input script. We look for things like FieldSolverGMG.gmg_bottom_solver =
  // bicgstab or '= simple <number>' where <number> is the number of relaxation for the smoothing solver.
  const Case::Json bottomSolver = this->option<Case::Json>("gmg_bottom_solver");

  const int num = static_cast<int>(bottomSolver.size());
  if (num == 1) {
    str = Options::token<std::string>(bottomSolver, 0, "gmg_bottom_solver");
    if (str == "bicgstab") {
      m_bottomSolverType = BottomSolverType::BiCGStab;
    }
    else if (str == "gmres") {
      m_bottomSolverType = BottomSolverType::GMRES;
    }
    else {
      MayDay::Error(
        "FieldSolverGMG::parseMultigridSettings() - logic bust, you've specified one parameter and I expected either 'bicgstab' or 'gmres'");
    }
  }
  else if (num == 2) {
    int numSmooth;
    str       = Options::token<std::string>(bottomSolver, 0, "gmg_bottom_solver");
    numSmooth = Options::token<int>(bottomSolver, 1, "gmg_bottom_solver");
    if (str == "simple") {
      m_bottomSolverType = BottomSolverType::Simple;
      m_mfsolver.setNumSmooths(numSmooth);
    }
    else {
      MayDay::Error(
        "FieldSolverGMG::parseMultigridSettings() - logic bust, you've specified two parameters and I expected 'simple <number>'");
    }
  }
  else {
    MayDay::Error(
      "FieldSolverGMG::parseMultigridSettings() - logic bust in bottom solver. You must specify ' = bicgstab', ' = gmres', or ' = simple <number>'");
  }

  // Get a string for the multigrid smoother. The Chebyshev smoother takes two extra arguments,
  // i.e. 'gmg_smoother = chebyshev <order> <eig_ratio>', and the restricted additive Schwarz smoother takes one,
  // i.e. 'gmg_smoother = ras <inner_sweeps>'.
  m_multigridChebyOrder     = 3;
  m_multigridChebyEigRatio  = 4.0;
  m_multigridRasInnerSweeps = 2;

  const Case::Json smoother = this->option<Case::Json>("gmg_smoother");

  str = Options::token<std::string>(smoother, 0, "gmg_smoother");
  if (str == "jacobi") {
    m_multigridRelaxMethod = MFHelmholtzOp::Smoother::PointJacobi;
  }
  else if (str == "red_black") {
    m_multigridRelaxMethod = MFHelmholtzOp::Smoother::GauSaiRedBlack;
  }
  else if (str == "multi_color") {
    m_multigridRelaxMethod = MFHelmholtzOp::Smoother::GauSaiMultiColor;
  }
  else if (str == "chebyshev") {
    m_multigridRelaxMethod = MFHelmholtzOp::Smoother::Chebyshev;

    if (smoother.size() != 3) {
      MayDay::Error(
        "FieldSolverGMG::parseMultigridSettings() - the Chebyshev smoother requires 'gmg_smoother = chebyshev <order> <eig_ratio>'");
    }

    m_multigridChebyOrder    = Options::token<int>(smoother, 1, "gmg_smoother");
    m_multigridChebyEigRatio = Options::token<Real>(smoother, 2, "gmg_smoother");
  }
  else if (str == "ras") {
    m_multigridRelaxMethod = MFHelmholtzOp::Smoother::RestrictedAdditiveSchwarz;

    if (smoother.size() != 2) {
      MayDay::Error(
        "FieldSolverGMG::parseMultigridSettings() - the restricted additive Schwarz smoother requires 'gmg_smoother = ras <inner_sweeps>'");
    }

    m_multigridRasInnerSweeps = Options::token<int>(smoother, 1, "gmg_smoother");
  }
  else {
    MayDay::Error("FieldSolverGMG::parseMultigridSettings() - unsupported relaxation method requested");
  }

  // Cycle type
  str = this->option<std::string>("gmg_cycle");
  if (str == "vcycle") {
    m_multigridType = MultigridType::VCycle;
  }
  else if (str == "wcycle") {
    m_multigridType = MultigridType::WCycle;
  }
  else {
    MayDay::Error(
      "FieldSolverGMG::parseMultigridSettings - unsupported multigrid cycle type requested. Use 'vcycle' or 'wcycle'.");
  }

  // No lower than 2.
  if (m_minCellsBottom < 2) {
    m_minCellsBottom = 2;
  }

  // Things won't run unless this is fulfilled.
  CH_assert(m_minCellsBottom >= 2);
  CH_assert(m_multigridPreSmooth >= 0);
  CH_assert(m_multigridPostSmooth >= 0);
  CH_assert(m_multigridBottomSmooth >= 0);
}

void
FieldSolverGMG::parseStencilSettings()
{
  CH_TIME("FieldSolverGMG::parseStencilSettings()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::parseStencilSettings()" << endl;
  }
  m_multigridBcOrder    = this->option<int>("gmg_bc_order");
  m_multigridBcWeight   = this->option<int>("gmg_bc_weight");
  m_multigridJumpOrder  = this->option<int>("gmg_jump_order");
  m_multigridJumpWeight = this->option<int>("gmg_jump_weight");

  CH_assert(m_multigridBcOrder > 0);
  CH_assert(m_multigridBcWeight >= 0);
  CH_assert(m_multigridJumpOrder > 0);
  CH_assert(m_multigridJumpWeight >= 0);
}

void
FieldSolverGMG::parseKrylovSettings(const std::string& a_keyPrefix)
{
  CH_TIME("FieldSolverGMG::parseKrylovSettings(std::string)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::parseKrylovSettings(std::string)" << endl;
  }
  const std::string solverKey = a_keyPrefix + "solver";
  const std::string krylovKey = a_keyPrefix + "krylov_";

  // Outer solver path: 'solver' = gmg | gmres | bicgstab (a space-separated list is a fallback chain), plus the
  // krylov_* settings. When the solver is not gmg, the multigrid settings configure the V-cycle that preconditions
  // the outer Krylov solver. These are read here (mandatory, like the gmg_* keys) and passed to the Krylov driver.
  const std::vector<std::string> solvers = this->option<std::vector<std::string>>(solverKey);

  const int numKrylovSolvers = static_cast<int>(solvers.size());
  if (numKrylovSolvers < 1) {
    const std::string err = "FieldSolverGMG::parseKrylovSettings - '" + solverKey +
                            "' must list at least one of 'gmg', 'gmres', 'bicgstab'";

    MayDay::Error(err.c_str());
  }

  m_krylovSettings.solvers.resize(numKrylovSolvers);

  for (int i = 0; i < numKrylovSolvers; i++) {
    m_krylovSettings.solvers[i] = EllipticSolverChain::toSolverType(solvers[i]);
  }

  m_krylovSettings.eps        = this->option<Real>(krylovKey + "eps");
  m_krylovSettings.maxIter    = this->option<int>(krylovKey + "max_iter");
  m_krylovSettings.restart    = this->option<int>(krylovKey + "restart");
  m_krylovSettings.numVCycles = this->option<int>(krylovKey + "vcycles");

  // Re-probe GMG every this many solves while latched onto the Krylov fallback (1 = always retry
  // GMG first); larger values approach a permanent latch. State persists across regrids (see FallbackPolicy).
  m_fallbackPolicy.retryInterval = this->option<int>(krylovKey + "retry_interval");

  // Adaptive early re-probe: if the Krylov fallback converges in <= this many iterations the V-cycle
  // preconditioner is clearly strong, so re-probe GMG on the next solve. 0 disables it (only retry_interval applies).
  m_fallbackPolicy.reprobeIters = this->option<int>(krylovKey + "reprobe_iters");
  m_krylovSettings.verbosity    = m_multigridVerbosity; // The Krylov solvers reuse the gmg_verbosity setting.
}

void
FieldSolverGMG::parseJumpBC()
{
  CH_TIME("FieldSolverGMG::parseJumpBC()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::parseJumpBC()" << endl;
  }
  std::string str;

  str = this->option<std::string>("jump_bc");

  if (str == "natural") {
    m_jumpBcType = JumpBCType::Natural;
  }
  else if (str == "saturation_charge") {
    m_jumpBcType = JumpBCType::SaturationCharge;
  }
  else {
    const std::string errorString = "FieldSolverGMG::parseJumpBC -- error, argument '" + str + "' not recognized";

    MayDay::Error(errorString.c_str());
  }
}

bool
FieldSolverGMG::solve(MFAMRCellData&       a_phi,
                      const MFAMRCellData& a_rho,
                      const EBAMRIVData&   a_sigma,
                      const bool           a_zeroPhi)
{
  CH_TIMERS("FieldSolverGMG::solve");
  CH_TIMER("FieldSolverGMG::solve::alloc_temps", t1);
  CH_TIMER("FieldSolverGMG::solve::set_temps", t2);
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::solve(MFAMRCellData, MFAMRCellData, EBAMRIVData, bool)" << endl;
  }

  // TLDR: This is the main solve routine. The operator factory was set up as kappa*L(phi) = -kappa*div(eps*grad(phi))
  //       which we use to solve the Poisson equation div(eps*grad(phi)) = -rho/eps0.
  //
  //       So, we must scale rho (which is defined on centroids) by kappa and divide by eps0. The minus-sign provided in
  //       the operator through the b-coefficient. (So really, we're actually solving kappa*[-div(eps*grad(phi))] =
  //       kappa*(rho/eps0)

  CH_assert(a_phi[0]->nComp() == 1);
  CH_assert(a_rho[0]->nComp() == 1);
  CH_assert(a_sigma[0]->nComp() == 1);

  bool converged = false;

  // Set up multigrid solver if it is not already done.
  if (!m_isSolverSetup) {
    this->setupSolver();
  }

  // Define temporaries; the incoming data might need to be scaled but we don't want to
  // alter it directly.
  CH_START(t1);
  const int ghost = m_amr->getNumberOfGhostCells();

  Scratch<MFAMRCellData> zero           = m_amr->fetchScratch<MFAMRCellData>(m_realm, m_nComp, ghost);
  Scratch<MFAMRCellData> kappaRhoByEps0 = m_amr->fetchScratch<MFAMRCellData>(m_realm, m_nComp, ghost);
  Scratch<EBAMRIVData>   sigmaByEps0    = m_amr->fetchScratch<EBAMRIVData>(m_realm, phase::gas, m_nComp, ghost);
  CH_STOP(t1);

  // Scale data as appropriate.
  CH_START(t2);
  DataOps::setValue(zero, 0.0);

  // Do the scaled space charge density.
  DataOps::copy(kappaRhoByEps0, a_rho);
  DataOps::scale(kappaRhoByEps0, 1. / (Units::eps0));

  // Special flag for when a_rho is on the centroid but was not scaled by kappa on input. The multigrid operator solves
  // kappa*L(phi) = kappa*rho so the right-hand side must be kappa-weighted.
  if (m_kappaSource) {
    DataOps::kappaScale(kappaRhoByEps0,
                        m_amr->getVofIterator(m_realm, phase::gas),
                        m_amr->getVofIterator(m_realm, phase::solid));
  }

  m_amr->conservativeAverage(a_phi, m_realm);
  m_amr->interpGhost(a_phi, m_realm);
  m_amr->arithmeticAverage(kappaRhoByEps0, m_realm);
  m_amr->interpGhost(kappaRhoByEps0, m_realm);

  // Do the scaled surface charge
  DataOps::copy(sigmaByEps0, a_sigma);
  DataOps::scale(sigmaByEps0, 1. / (Units::eps0), m_amr->getVofIterator(m_realm, phase::gas));
  CH_STOP(t2);

  // Factory needs knowledge of the new surface charge -- it passes this data by reference to the multigrid operators
  // (MFHelmholtzOps).
  m_helmholtzOpFactory->setJump(sigmaByEps0, 1.0);

  // Multigrid residual. The solver redefines it from the right-hand side and zeroes it before use.
  Scratch<MFAMRCellData> residual = m_amr->fetchScratch<MFAMRCellData>(m_realm,
                                                                       m_nComp,
                                                                       m_amr->getNumberOfGhostCells());

  // Aliasing, because Chombo is not too smart about smart pointers.
  Vector<LevelData<MFCellFAB>*> phi; // Raw pointers of a_phi
  Vector<LevelData<MFCellFAB>*> rhs; // Raw pointers of kappaRhoByEps0
  Vector<LevelData<MFCellFAB>*> res; // Raw pointers of residual
  Vector<LevelData<MFCellFAB>*> zer; // Raw pointers of zero

  m_amr->alias(phi, a_phi);
  m_amr->alias(rhs, *kappaRhoByEps0);
  m_amr->alias(res, *residual);
  m_amr->alias(zer, *zero);

  // GMG solve. Use phi = zero as initial metric. We want to reduce this by m_multigridExitTolerance, in which case
  // multigrid has "converged".
  const int coarsestLevel = 0;
  const int finestLevel   = m_amr->getFinestLevel();

  // This is the residue rho - L(phi)
  const Real phiResid = m_multigridSolver->computeAMRResidual(phi, rhs, finestLevel, 0);

  // This is the residue rho - L(phi=0)
  const Real zeroResid = m_multigridSolver->computeAMRResidual(zer, rhs, finestLevel, 0);

  // Convergence criterion.
  const Real convergedResid = zeroResid * m_multigridExitTolerance;

  // If the residue rho - L(phi) is too large then we must get a new solution. The solver chain is tried in order
  // (e.g. 'gmg gmres' tries stand-alone multigrid, then GMRES if it fails). A failed attempt is kept as the warm
  // start for the next solver only if it reduced the residual below the initial residual (see keepOrRestore);
  // otherwise the next solver restarts from the initial-residual solution.
  if (phiResid > convergedResid) {
    // Begin the chain at the policy's preferred index: normally 0 (try GMG first), but the index of the first Krylov
    // solver while latched onto the fallback (re-probing GMG only every krylov_retry_interval solves).
    // Establish and snapshot the chain's starting solution (the "initial-residual solution"). Every fallback attempt
    // starts from this same guess, except that a failed attempt which actually reduced the residual is kept as the
    // warm start for the next solver (see keepOrRestore below).
    if (a_zeroPhi) {
      DataOps::setValue(a_phi, 0.0);
    }

    const bool useChain = m_krylovSettings.solvers.size() > 1 && m_krylovSettings.usesKrylov();

    if (useChain) {
      m_krylov.snapshotGuess(phi, rhs);
    }

    const int startIdx = m_fallbackPolicy.startIndex(m_krylovSettings.solvers);

    bool gmgAttempted = false;
    bool gmgConverged = false;

    for (int i = startIdx; i < m_krylovSettings.solvers.size() && !converged; i++) {
      const EllipticSolverChain::SolverType solverType = m_krylovSettings.solvers[i];
      const bool                            zeroPhi    = false; // phi already holds the starting solution

      if (i > startIdx && m_krylovSettings.verbosity >= 1) {
        pout() << "FieldSolverGMG::solve - '" << EllipticSolverChain::solverTypeName(m_krylovSettings.solvers[i - 1])
               << "' did not converge; falling back to '" << EllipticSolverChain::solverTypeName(solverType) << "'"
               << endl;
      }

      if (solverType == EllipticSolverChain::SolverType::GMG) {
        m_multigridSolver->m_convergenceMetric = zeroResid;
        m_multigridSolver->solveNoInitResid(phi, res, rhs, finestLevel, coarsestLevel, zeroPhi);

        const int status = m_multigridSolver->m_exitStatus; // 1 => Initial norm sufficiently reduced

        converged    = (status == 1 || status == 8); // 8 => Norm sufficiently small
        gmgAttempted = true;
        gmgConverged = converged;
      }
      else {
        // Outer Krylov solve with the V-cycle as preconditioner (residual-correction form; the inhomogeneous BC
        // contribution enters through the initial residual computed inside the driver).
        converged = m_krylov.solve(phi, rhs, zeroPhi, solverType, m_krylovSettings);
      }

      // Warm-start rule: keep a failed attempt only if it reduced the residual below the chain's initial residual;
      // otherwise revert to the initial-residual solution before trying the next solver.
      if (!converged && useChain && i + 1 < m_krylovSettings.solvers.size()) {
        m_krylov.keepOrRestore(phi, rhs);
      }
    }

    m_fallbackPolicy.recordOutcome(gmgAttempted,
                                   gmgConverged,
                                   m_krylov.lastKrylovIterations(),
                                   m_krylovSettings.verbosity,
                                   "FieldSolverGMG::solve");
  }
  else {
    converged = true;
  }

  m_multigridSolver->revert(phi, rhs, finestLevel, 0);

  // Coarsen/update ghosts before computing the field.
  m_amr->conservativeAverage(a_phi, m_realm);
  m_amr->interpGhostPwl(a_phi, m_realm);

  this->computeElectricField(m_electricField, a_phi);

  // If we are also solving for the saturation charge we get that solution from the factory (it can be a free parameter
  // in the Helmholtz solve).
  if (m_jumpBcType == JumpBCType::SaturationCharge) {
    const EBAMRIVData& factorySigma = m_helmholtzOpFactory->getSigma();

    DataOps::copy(m_sigma, factorySigma);
    DataOps::scale(m_sigma, Units::eps0, m_amr->getVofIterator(m_realm, phase::gas));

    m_amr->conservativeAverage(m_sigma, m_realm, phase::gas);
  }

  // Hook for filling the electrode potentials directly from the geometry. Useful only for visualization purposes.
  if (m_fillElectrodePotential) {
    this->fillCoveredPotential(a_phi);
  }

  return converged;
}

void
FieldSolverGMG::preRegrid(const int a_lbase, const int a_oldFinestLevel)
{
  CH_TIME("FieldSolverGMG::preRegrid(int, int)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::preRegrid(int, int)" << endl;
  }

  FieldSolver::preRegrid(a_lbase, a_oldFinestLevel);

  this->invalidateSolver();
}

void
FieldSolverGMG::invalidateSolver()
{
  CH_TIME("FieldSolverGMG::invalidateSolver()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::invalidateSolver()" << endl;
  }

  // The multigrid solver holds the factory by reference, so it goes first.
  m_multigridSolver    = RefCountedPtr<AMRMultiGrid<LevelData<MFCellFAB>>>();
  m_helmholtzOpFactory = RefCountedPtr<MFHelmholtzOpFactory>();

  m_isSolverSetup = false;
}

void
FieldSolverGMG::regrid(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel)
{
  CH_TIME("FieldSolverGMG::regrid(int, int, int)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::regrid(int, int, int)" << endl;
  }

  FieldSolver::regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);

  this->invalidateSolver();
}

void
FieldSolverGMG::registerOperators()
{
  CH_TIME("FieldSolverGMG::registerOperators()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::registerOperators()" << endl;
  }

  CH_assert(!m_amr.isNull());

  m_amr->registerOperator(s_eb_gradient, m_realm, phase::gas);
  m_amr->registerOperator(s_eb_gradient, m_realm, phase::solid);
  m_amr->registerOperator(s_eb_coar_ave, m_realm, phase::gas);
  m_amr->registerOperator(s_eb_coar_ave, m_realm, phase::solid);
  m_amr->registerOperator(s_eb_fill_patch, m_realm, phase::gas);
  m_amr->registerOperator(s_eb_fill_patch, m_realm, phase::solid);
  m_amr->registerOperator(s_eb_fine_interp, m_realm, phase::gas);
  m_amr->registerOperator(s_eb_fine_interp, m_realm, phase::solid);
  m_amr->registerOperator(s_eb_irreg_interp, m_realm, phase::gas);
  m_amr->registerOperator(s_eb_irreg_interp, m_realm, phase::solid);
  m_amr->registerOperator(s_eb_flux_reg, m_realm, phase::gas);
  m_amr->registerOperator(s_eb_flux_reg, m_realm, phase::solid);
  m_amr->registerOperator(s_eb_multigrid, m_realm, phase::gas);
  m_amr->registerOperator(s_eb_multigrid, m_realm, phase::solid);
  m_amr->registerMultigrid(m_realm, m_minCellsBottom);
}

void
FieldSolverGMG::setupSolver()
{
  CH_TIME("FieldSolverGMG::setupSolver()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::setupSolver()" << endl;
  }

  this->setupHelmholtzFactory(); // Set up the operator factory
  this->setupMultigrid();        // Set up the AMR multigrid solver

  m_isSolverSetup = true;
}

void
FieldSolverGMG::setSolverPermittivities(const MFAMRCellData& a_permittivityCell,
                                        const MFAMRFluxData& a_permittivityFace,
                                        const MFAMRIVData&   a_permittivityEB)
{
  CH_TIME("FieldSolverGMG::setSolverPermittivities()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::setSolverPermittivities()" << endl;
  }

  if (!m_isSolverSetup) {
    MayDay::Error("FieldSolverGMG::setSolverPermittivities -- must set up solver first!");
  }

  // Get the AMR operators and update the coefficients.
  Vector<AMRLevelOp<LevelData<MFCellFAB>>*>& operatorsAMR = m_multigridSolver->getAMROperators();

  CH_assert(operatorsAMR.size() == 1 + m_amr->getFinestLevel());

  // Set coefficients for the AMR levels.
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    CH_assert(!(operatorsAMR[lvl] == nullptr));

    auto& op = static_cast<MFHelmholtzOp&>(*operatorsAMR[lvl]);

    op.setAcoAndBco(a_permittivityCell[lvl], a_permittivityFace[lvl], a_permittivityEB[lvl]);
  }

  // The factory coarsens the multigrid coefficients from its AMR-level coefficients, so point those at the new
  // permittivities.
  m_helmholtzOpFactory->setAmrCoefficients(a_permittivityCell.getData(),
                                           a_permittivityFace.getData(),
                                           a_permittivityEB.getData());

  // Get the deeper multigrid levels and coarsen onto that data as well. Strictly speaking, we don't
  // have to do this but it facilitates multigrid convergence and is therefore good practice. The operator
  // factory has routines for the coefficients that belong to the multigrid levels. The factory does not
  // have access to the operator, so we fetch those using AMRMultiGrid and call setAcoAndBco from there.
  // access to the operator.
  m_helmholtzOpFactory->coarsenCoefficientsMG();
  Vector<Vector<MGLevelOp<LevelData<MFCellFAB>>*>> operatorsMG = m_multigridSolver->getOperatorsMG();

  for (int amrLevel = 0; amrLevel < operatorsMG.size(); amrLevel++) {
    for (int mgLevel = 0; mgLevel < operatorsMG[amrLevel].size(); mgLevel++) {
      CH_assert(!(operatorsMG[amrLevel][mgLevel] == nullptr));

      auto& op = static_cast<MFHelmholtzOp&>(*operatorsMG[amrLevel][mgLevel]);

      op.setAcoAndBco(op.getAcoef(), op.getBcoef(), op.getBcoefIrreg());
    }
  }
}

void
FieldSolverGMG::setupHelmholtzFactory()
{
  CH_TIME("FieldSolverGMG::setupHelmholtzFactory()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::setupHelmholtzFactory()" << endl;
  }

  // Kill the simulation if the use asked for stencils that are unreachable due to too few ghost cells.
  if (m_multigridBcOrder > m_amr->getNumberOfGhostCells()) {
    MayDay::Abort("FieldSolverGMG.gmg_bc_order is larger than number of ghost cells");
  }
  if (m_multigridJumpOrder > m_amr->getNumberOfGhostCells()) {
    MayDay::Abort("FieldSolverGMG.gmg_jump_order is larger than number of ghost cells");
  }
  if (!(m_multigridRelaxFactor > 0.0 && m_multigridRelaxFactor <= 2.0)) {
    MayDay::Abort("FieldSolverGMG.gmg_relax_factor must be 0 < gmg_relax_factor <= 2 ");
  }

  // clang-format off
  // TLDR: This routine sets up a Helmholtz factory for creating MFHelmholtzOps which are used by Chombo's AMRMultiGrid. We
  //       should already have registered the operators when we come to this routine.
  // clang-format on

  const RefCountedPtr<EBIndexSpace>& ebisGas = m_multifluidIndexSpace->getEBIndexSpace(phase::gas);
  const RefCountedPtr<EBIndexSpace>& ebisSol = m_multifluidIndexSpace->getEBIndexSpace(phase::solid);

  // First, set up multifluid wrappers. These wrappers are just code-saving constructs for multifluid problems -- they
  // are essentially just a size-two vector containing the operators for each phase.
  const int finestLevel = m_amr->getFinestLevel();
  const int numPhases   = m_multifluidIndexSpace->numPhases();

  Vector<MFLevelGrid>             mflg(1 + finestLevel);
  Vector<MFMultigridInterpolator> mfInterp(1 + finestLevel);
  Vector<MFReflux>                mfFluxReg(1 + finestLevel);
  Vector<MFCoarAve>               mfCoarAve(1 + finestLevel);

  Vector<Vector<RefCountedPtr<EBMGRestrict>>> amrRestrictions(1 + finestLevel);
  Vector<Vector<RefCountedPtr<EBMGProlong>>>  amrProlongations(1 + finestLevel);

  for (int lvl = 0; lvl <= finestLevel; lvl++) {
    Vector<RefCountedPtr<EBMultigridInterpolator>> interpPhases(numPhases);
    Vector<RefCountedPtr<EBReflux>>                fluxRegPhases(numPhases);
    Vector<RefCountedPtr<EBCoarAve>>               avePhases(numPhases);

    if (!ebisGas.isNull()) {
      interpPhases[phase::gas] = (m_amr->getMultigridInterpolator(m_realm, phase::gas)[lvl]);
    }
    if (!ebisSol.isNull()) {
      interpPhases[phase::solid] = (m_amr->getMultigridInterpolator(m_realm, phase::solid)[lvl]);
    }

    if (!ebisGas.isNull()) {
      fluxRegPhases[phase::gas] = (m_amr->getFluxRegister(m_realm, phase::gas)[lvl]);
    }
    if (!ebisSol.isNull()) {
      fluxRegPhases[phase::solid] = (m_amr->getFluxRegister(m_realm, phase::solid)[lvl]);
    }

    if (!ebisGas.isNull()) {
      avePhases[phase::gas] = (m_amr->getCoarseAverage(m_realm, phase::gas)[lvl]);
    }
    if (!ebisSol.isNull()) {
      avePhases[phase::solid] = (m_amr->getCoarseAverage(m_realm, phase::solid)[lvl]);
    }

    amrRestrictions[lvl].resize(numPhases);
    amrProlongations[lvl].resize(numPhases);

    if (!ebisGas.isNull()) {
      amrRestrictions[lvl][phase::gas]  = m_amr->getMultigridRestriction(m_realm, phase::gas)[lvl];
      amrProlongations[lvl][phase::gas] = m_amr->getMultigridProlongation(m_realm, phase::gas)[lvl];
    }
    if (!ebisSol.isNull()) {
      amrRestrictions[lvl][phase::solid]  = m_amr->getMultigridRestriction(m_realm, phase::solid)[lvl];
      amrProlongations[lvl][phase::solid] = m_amr->getMultigridProlongation(m_realm, phase::solid)[lvl];
    }

    mflg[lvl] = *(m_amr->getMFLevelGrid(m_realm)[lvl]);
    mfInterp[lvl].define(interpPhases);
    mfFluxReg[lvl].define(fluxRegPhases);
    mfCoarAve[lvl].define(avePhases);
  }

  // The multigrid levels, the restriction, prolongation and coarse averaging between them, and the coarsened grids
  // between AMR levels, all from the realm. The coarse averaging is wrapped per phase in the same way as the AMR
  // operators above, and the restriction and prolongation are listed per phase.
  const Vector<Vector<RefCountedPtr<MFLevelGrid>>>& realmMgLevels = m_amr->getMultigridMFLevelGrids(m_realm);

  Vector<Vector<MFLevelGrid>>                         mgLevelGrids(1 + finestLevel);
  Vector<Vector<Vector<RefCountedPtr<EBMGRestrict>>>> mgRestrictions(1 + finestLevel);
  Vector<Vector<Vector<RefCountedPtr<EBMGProlong>>>>  mgProlongations(1 + finestLevel);
  Vector<Vector<MFCoarAve>>                           mgCoarAve(1 + finestLevel);
  Vector<MFLevelGrid>                                 mflgCoFi(1 + finestLevel);

  for (int lvl = 0; lvl <= finestLevel; lvl++) {
    const int numMgLevels = static_cast<int>(realmMgLevels[lvl].size());

    for (int img = 0; img < numMgLevels; img++) {
      mgLevelGrids[lvl].push_back(*realmMgLevels[lvl][img]);
    }

    for (int img = 0; img < numMgLevels - 1; img++) {
      Vector<RefCountedPtr<EBCoarAve>>    avePhases(numPhases);
      Vector<RefCountedPtr<EBMGRestrict>> restrictPhases(numPhases);
      Vector<RefCountedPtr<EBMGProlong>>  prolongPhases(numPhases);

      if (!ebisGas.isNull()) {
        avePhases[phase::gas]      = m_amr->getMultigridCoarseAverage(m_realm, phase::gas)[lvl][img];
        restrictPhases[phase::gas] = m_amr->getMultigridLevelRestriction(m_realm, phase::gas)[lvl][img];
        prolongPhases[phase::gas]  = m_amr->getMultigridLevelProlongation(m_realm, phase::gas)[lvl][img];
      }
      if (!ebisSol.isNull()) {
        avePhases[phase::solid]      = m_amr->getMultigridCoarseAverage(m_realm, phase::solid)[lvl][img];
        restrictPhases[phase::solid] = m_amr->getMultigridLevelRestriction(m_realm, phase::solid)[lvl][img];
        prolongPhases[phase::solid]  = m_amr->getMultigridLevelProlongation(m_realm, phase::solid)[lvl][img];
      }

      mgCoarAve[lvl].push_back(MFCoarAve(avePhases));
      mgRestrictions[lvl].push_back(restrictPhases);
      mgProlongations[lvl].push_back(prolongPhases);
    }

    if (lvl < finestLevel) {
      mflgCoFi[lvl] = *(m_amr->getMFLevelGridCoFi(m_realm)[lvl]);
    }
  }

  // Find the coarsest domain used for multigrid. The user will have specified the minimum number of cells in any
  // coordinate direction (m_minCellsBottom), and we coarsen until we have a domain which satisfies that constraint.
  // MFHelmholtzOpFactory will not generate multigrid operators below that depth.
  ProblemDomain bottomDomain = m_amr->getDomains()[0];
  while (bottomDomain.domainBox().shortside() >= 2 * m_minCellsBottom) {
    bottomDomain.coarsen(2);
  }

  // Number of ghost cells in data holders. This is needed because EBHelmholtzOp uses restriction/prolongation objects
  // from Chombo, and they need to know explicit object size to optimize irregular access.
  const IntVect ghostPhi = m_amr->getNumberOfGhostCells() * IntVect::Unit;
  const IntVect ghostRhs = m_amr->getNumberOfGhostCells() * IntVect::Unit;

  // BC factories. Fortunately, MFHelmholtzOp/EBHelmholtzOp have sane interfaces which allowed us to code up
  // boundary condition objects and factories.
  auto ebbcFactory = RefCountedPtr<MFHelmholtzElectrostaticEBBCFactory>(
    new MFHelmholtzElectrostaticEBBCFactory(m_multigridBcOrder, m_multigridBcWeight, m_ebBc));

  auto domainBcFactory = RefCountedPtr<MFHelmholtzDomainBCFactory>(
    new MFHelmholtzElectrostaticDomainBCFactory(m_domainBc));

  if (m_multigridBcOrder > m_amr->getNumberOfGhostCells() || m_multigridBcOrder > m_amr->getNumberOfEbGhostCells()) {
    MayDay::Abort("CD_FieldMultigrid::setupHelmholtzFactory -- not enough ghost cells!");
  }

  // Set the BC jump factory. This is either the "natural" factory or the saturation charge BC.
  RefCountedPtr<MFHelmholtzJumpBCFactory> jumpBcFactory;
  switch (m_jumpBcType) {
  case JumpBCType::Natural: {
    jumpBcFactory = RefCountedPtr<MFHelmholtzJumpBCFactory>(new MFHelmholtzJumpBCFactory());

    break;
  }
  case JumpBCType::SaturationCharge: {
    jumpBcFactory = RefCountedPtr<MFHelmholtzJumpBCFactory>(new MFHelmholtzSaturationChargeJumpBCFactory(phase::gas));

    break;
  }
  }

  // Drop order stuff for EB stencils -- can facilitate safer GMG relaxations
  // on deeper multigrid levels.
  ebbcFactory->setDomainDropOrder(m_domainDropOrder);
  jumpBcFactory->setDomainDropOrder(m_domainDropOrder);

  if (m_multigridDropOrder) {
    ebbcFactory->setCoarseGridDropOrder(true);
    jumpBcFactory->setCoarseGridDropOrder(true);
  }
  else {
    ebbcFactory->setCoarseGridDropOrder(false);
    jumpBcFactory->setCoarseGridDropOrder(false);
  }

  // Create the factory. Note that we pass m_permittivityCell in through the a-coefficient, but we also set alpha to
  // zero so there is no diagonal term in the operator after all.
  m_helmholtzOpFactory = RefCountedPtr<MFHelmholtzOpFactory>(
    new MFHelmholtzOpFactory(m_multifluidIndexSpace,
                             m_dataLocation,
                             m_alpha,
                             m_beta,
                             m_amr->getProbLo(),
                             mflg,
                             m_amr->getValidCells(m_realm),
                             mfInterp,
                             mfFluxReg,
                             mfCoarAve,
                             m_amr->getRefinementRatios(),
                             m_amr->getDx(),
                             m_permittivityCell.getData(), // Dummy argument (recall m_alpha = 0.0)
                             m_permittivityFace.getData(),
                             m_permittivityEB.getData(),
                             domainBcFactory,
                             ebbcFactory,
                             jumpBcFactory,
                             ghostPhi,
                             ghostRhs,
                             m_multigridRelaxMethod,
                             m_multigridRelaxFactor,
                             m_multigridChebyOrder,
                             m_multigridChebyEigRatio,
                             m_multigridRasInnerSweeps,
                             m_multigridJumpOrder,
                             m_multigridJumpWeight,
                             m_multigridPreCondSmooth,
                             mgLevelGrids,
                             mgRestrictions,
                             mgProlongations,
                             mgCoarAve,
                             mflgCoFi,
                             amrRestrictions,
                             amrProlongations,
                             bottomDomain,
                             m_multigridRefluxFree));
}

void
FieldSolverGMG::setupMultigrid()
{
  CH_TIME("FieldSolverGMG::setupMultigrid()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::setupMultigrid()" << endl;
  }

  // This routine sets up a standard Chombo multigrid solver using the AMRMultiGrid template. Fortunately, MFHelmholtzOp
  // implements the required functions and we have already set up the factory.

  // Select the bottom solver -- the user will have specified this when parseMultigridSettings() was called.
  LinearSolver<LevelData<MFCellFAB>>* bottomSolver = nullptr;
  switch (m_bottomSolverType) {
  case BottomSolverType::Simple: {
    bottomSolver = &m_mfsolver;

    break;
  }
  case BottomSolverType::BiCGStab: {
    bottomSolver = &m_bicgstab;

    m_bicgstab.m_verbosity = m_multigridBottomSolverVerbosity;

    break;
  }
  case BottomSolverType::GMRES: {
    bottomSolver = &m_gmres;

    m_gmres.m_verbosity = m_multigridBottomSolverVerbosity;

    break;
  }
  default: {
    MayDay::Error("FieldSolverGMG::setupMultigrid - logic bust in bottom solver");

    break;
  }
  }

  // Select the multigrid type. Again, the user will have specified this when parseMultigridSettings was called.
  int gmgType;
  switch (m_multigridType) {
  case MultigridType::VCycle: {
    gmgType = 1;

    break;
  }
  case MultigridType::WCycle: {
    gmgType = 2;

    break;
  }
  default: {
    MayDay::Error("FieldSolverGMG::setupMultigrid - logic bust in multigrid type selection");

    break;
  }
  }

  // AMRMultiGrid requires the finest level and the coarsest domain.
  const int           finestLevel    = m_amr->getFinestLevel();
  const ProblemDomain coarsestDomain = m_amr->getDomains()[0];

  // Define the Chombo multigrid solver
  m_multigridSolver = RefCountedPtr<AMRMultiGrid<LevelData<MFCellFAB>>>(new AMRMultiGrid<LevelData<MFCellFAB>>);
  m_multigridSolver->define(coarsestDomain, *m_helmholtzOpFactory, bottomSolver, 1 + finestLevel);
  m_multigridSolver->setSolverParameters(m_multigridPreSmooth,
                                         m_multigridPostSmooth,
                                         m_multigridBottomSmooth,
                                         gmgType,
                                         m_multigridMaxIterations,
                                         m_multigridExitTolerance,
                                         m_multigridExitHang,
                                         1.E-99);

  // Minimum number of iterations.
  m_multigridSolver->m_imin    = m_multigridMinIterations;
  m_multigridSolver->m_iterMin = m_multigridMinIterations;

  // Multigrid verbosity, in case user wants to see convergence rates etc.
  m_multigridSolver->m_verbosity = m_multigridVerbosity;

  // Create some dummy storage for multigrid initialization. This is needed because
  // AMRMultiGrid must allocate the operators.
  const int ghost = m_amr->getNumberOfGhostCells();

  Scratch<MFAMRCellData> dummy1 = m_amr->fetchScratch<MFAMRCellData>(m_realm, m_nComp, ghost);
  Scratch<MFAMRCellData> dummy2 = m_amr->fetchScratch<MFAMRCellData>(m_realm, m_nComp, ghost);

  DataOps::setValue(dummy1, 0.0);
  DataOps::setValue(dummy2, 0.0);

  // Aliasing because AMRMultigrid@Chombo is not too clever when it comes to smart pointers.
  Vector<LevelData<MFCellFAB>*> phi;
  Vector<LevelData<MFCellFAB>*> rhs;

  m_amr->alias(phi, *dummy1);
  m_amr->alias(rhs, *dummy2);

  // Init the solver. This instantiates the all the operators in AMRMultiGrid so we can just call "solve"
  m_multigridSolver->init(phi, rhs, finestLevel, 0);

  // If an outer Krylov solver is requested, set the bottom solver once (AMRVCycle needs it) and define the adapter
  // that exposes the V-cycle as a preconditioner. Reuses the just-initialised multigrid solver and its operators.
  if (m_krylovSettings.usesKrylov()) {
    m_multigridSolver->setBottomSolver(finestLevel, 0);

    Vector<DisjointBoxLayout> grids  = m_amr->getGrids(m_realm);
    Vector<int>               refRat = m_amr->getRefinementRatios();
    Vector<RealVect>          dxScal = m_amr->getDx();

    grids.resize(1 + finestLevel);
    refRat.resize(1 + finestLevel);
    dxScal.resize(1 + finestLevel);

    m_krylov.define(&(*m_multigridSolver),
                    m_amr->getValidCells(m_realm),
                    dxScal,
                    0,
                    finestLevel,
                    m_krylovSettings.numVCycles);
  }
}

Vector<long long>
FieldSolverGMG::computeLoads(const DisjointBoxLayout& /*a_dbl*/, const int a_level)
{
  CH_TIME("FieldSolverGMG::computeLoads(DisjointBoxLayout, int)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::computeLoads(DisjointBoxLayout, int)" << endl;
  }

  // This routine estimates the computational loads on a grid level. It does that by creating an operator (which we
  // later delete) on the grid level corresponding to a_level. It then uses a TimedDataIterator in the input
  // DisjointBoxLayout to estimate the compute time spent when visiting each patch during a typical smoothing step. This
  // step is defined in MFHelmholtzOp::computeOperatorLoads and consists of coarse-fine interpolation, updating BCs, and
  // calling the smoothing kernel (e.g. red-black Gauss-seidel). Fortunately this will provide this class with the
  // opportunity to use introspective load balancing.

  constexpr int numApply = 50;

  // Set up the multigrid solver if that has not already been done.
  if (!m_isSolverSetup) {
    this->setupSolver();
  }

  // Allocate a dummy storage that we can operate on.
  Scratch<MFAMRCellData> dummy = m_amr->fetchScratch<MFAMRCellData>(m_realm, m_nComp, m_amr->getNumberOfGhostCells());

  // Create the operator and run a couple of kernels that involve coarse-fine interpolation, BC updates, and smoothing
  // kernels.
  auto* oper = m_helmholtzOpFactory->MGnewOp(m_amr->getDomains()[a_level], 0, false);

  const Vector<long long> loads = oper->computeOperatorLoads(*(*dummy)[a_level], numApply);

  delete oper;

  return loads;
}

void
FieldSolverGMG::computeElectricField(MFAMRCellData& a_electricField, const MFAMRCellData& a_potential) const
{
  CH_TIME("FieldSolverGMG::computeElectricField(MFAMRCellData, MFAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::computeElectricField(MFAMRCellData, MFAMRCellData)" << endl;
  }

  CH_assert(a_electricField[0]->nComp() == SpaceDim);
  CH_assert(a_potential[0]->nComp() == 1);

  // Update ghost cells. Use scratch storage for this. Also, we use the multigrid interpolator to do this
  // because that is what is consistent with the Helmholtz discretization. Hence the call to interpGhostMG rather
  // than interpGhostPwl or interpGhost here.
  Scratch<MFAMRCellData> scratch = m_amr->fetchScratch<MFAMRCellData>(m_realm, m_nComp, m_amr->getNumberOfGhostCells());
  m_amr->copyData(*scratch, a_potential);
  m_amr->interpGhostMG(scratch, m_realm);

  // Compute the cell-centered gradient everywhere.
  m_amr->computeGradient(a_electricField, scratch, m_realm);
  DataOps::scale(a_electricField, -1.0);

  // Coarsen solution and update ghost cells.
  m_amr->conservativeAverage(a_electricField, m_realm);
  m_amr->interpGhost(a_electricField, m_realm);
}

void
FieldSolverGMG::computeElectricField(MFAMRFluxData& a_electricField, const MFAMRCellData& a_potential) const
{
  CH_TIME("FieldSolverGMG::computeElectricField(MFAMRFluxData, MFAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::computeElectricField(MFAMRFluxData, MFAMRCellData)" << endl;
  }

  CH_assert(a_electricField[0]->nComp() == SpaceDim);
  CH_assert(a_potential[0]->nComp() == 1);

  // Update ghost cells. Use scratch storage for this. Also, we use the multigrid interpolator to do this
  // because that is what is consistent with the Helmholtz discretization. Hence the call to interpGhostMG rather
  // than interpGhostPwl or interpGhost here.
  Scratch<MFAMRCellData> scratch = m_amr->fetchScratch<MFAMRCellData>(m_realm, m_nComp, m_amr->getNumberOfGhostCells());
  m_amr->copyData(*scratch, a_potential);
  m_amr->interpGhostMG(scratch, m_realm);

  // Compute the cell-centered gradient everywhere.
  m_amr->computeGradient(a_electricField, scratch, m_realm);
  DataOps::scale(a_electricField, -1.0);
}

void
FieldSolverGMG::computeElectricField(EBAMRCellData&           a_electricField,
                                     const phase::which_phase a_phase,
                                     const MFAMRCellData&     a_potential) const
{
  CH_TIME("FieldSolverGMG::computeElectricField(EBAMRCellData, phase, MFAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::computeElectricField(EBAMRCellData, phase, MFAMRCellData)" << endl;
  }

  CH_assert(a_electricField[0]->nComp() == SpaceDim);
  CH_assert(a_potential[0]->nComp() == 1);

  // Update ghost cells. Use scratch storage for this. Also, we use the multigrid interpolator to do this
  // because that is what is consistent with the Helmholtz discretization. Hence the call to interpGhostMG rather
  // than interpGhostPwl or interpGhost here.
  Scratch<EBAMRCellData> scratch = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                      a_phase,
                                                                      m_nComp,
                                                                      m_amr->getNumberOfGhostCells());
  EBAMRCellData          potentialPhase;

  m_amr->allocatePointer(potentialPhase, m_realm);
  m_amr->alias(potentialPhase, a_phase, a_potential);

  m_amr->copyData(*scratch, potentialPhase);
  m_amr->interpGhostMG(scratch, m_realm, a_phase);

  // Use EBGradient for computing the gradient.
  m_amr->computeGradient(a_electricField, scratch, m_realm, a_phase);
  DataOps::scale(a_electricField, -1.0);

  // Coarsen solution and update ghost cells.
  m_amr->conservativeAverage(a_electricField, m_realm, a_phase);
  m_amr->interpGhost(a_electricField, m_realm, a_phase);
}

void
FieldSolverGMG::computeElectricField(EBAMRFluxData&           a_electricField,
                                     const phase::which_phase a_phase,
                                     const MFAMRCellData&     a_potential) const
{
  CH_TIME("FieldSolverGMG::computeElectricField(EBAMRFluxData, phase, MFAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverGMG::computeElectricField(EBAMRFluxData, phase, MFAMRCellData)" << endl;
  }

  CH_assert(a_electricField[0]->nComp() == SpaceDim);
  CH_assert(a_potential[0]->nComp() == 1);

  // Update ghost cells. Use scratch storage for this. Also, we use the multigrid interpolator to do this
  // because that is what is consistent with the Helmholtz discretization. Hence the call to interpGhostMG rather
  // than interpGhostPwl or interpGhost here.
  Scratch<EBAMRCellData> scratch = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                      a_phase,
                                                                      m_nComp,
                                                                      m_amr->getNumberOfGhostCells());
  EBAMRCellData          potentialPhase;

  m_amr->allocatePointer(potentialPhase, m_realm);
  m_amr->alias(potentialPhase, a_phase, a_potential);

  m_amr->copyData(*scratch, potentialPhase);
  m_amr->interpGhostMG(scratch, m_realm, a_phase);

  // Use EBGradient for computing the gradient.
  m_amr->computeGradient(a_electricField, scratch, m_realm, a_phase);
  DataOps::scale(a_electricField, -1.0);
}

#include <CD_NamespaceFooter.H>
