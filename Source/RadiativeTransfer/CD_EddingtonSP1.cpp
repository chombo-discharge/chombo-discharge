/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_EddingtonSP1.cpp
 * @brief  Implementation of CD_EddingtonSP1.H
 * @author Robert Marskar
 * @todo   Stencil weights and order need to be input parameters!
 */

// Std includes
#include <chrono>
#include <ctime>

// Chombo includes
#include <EBAMRIO.H>

// Our includes
#include <CD_EddingtonSP1.H>
#include <CD_DataOps.H>
#include <CD_Units.H>
#include <CD_DischargeIO.H>
#include <CD_EBHelmholtzDirichletEBBCFactory.H>
#include <CD_EBHelmholtzNeumannEBBCFactory.H>
#include <CD_EBHelmholtzLarsenEBBCFactory.H>
#include <CD_EBHelmholtzEddingtonSP1DomainBCFactory.H>
#include <CD_NamespaceHeader.H>

constexpr Real EddingtonSP1::m_alpha;
constexpr Real EddingtonSP1::m_beta;

Real
EddingtonSP1::s_defaultDomainBcFunction(const RealVect& /*a_position*/, const Real /*a_time*/)
{
  return 1.0;
}

EddingtonSP1::EddingtonSP1() : m_isSolverSetup(false), m_regridSlopes(true)
{

  // Default settings
  m_name         = "EddingtonSP1";
  m_className    = "EddingtonSP1";
  m_optionsTable = &EddingtonSP1::options();

  m_verbosity = -1;

  m_dataLocation = Location::Cell::Center;

  // This fills m_domainBcFunctions with s_defaultDomainBcFunction on every domain side.
  this->setDefaultDomainBcFunctions();
}

EddingtonSP1::~EddingtonSP1() = default;

const Options&
EddingtonSP1::options()
{
  static const Options table = []() {
    Options ret = RtSolver::baseOptions("EddingtonSP1");

    ret
      .add<bool>("stationary",
                 "Solve the stationary equation, in which photons are absorbed in the step they are emitted. With "
                 "false the transient equation is advanced with the time step, which matters only when the photon "
                 "transit time is comparable to the time step")
      .defaultValue(true)
      .add<Real>("reflectivity",
                 "Reflectivity of the boundaries with a Larsen condition, from 0 (absorbing) to below 1. Not used by "
                 "Dirichlet and Neumann conditions")
      .defaultValue(0.0)
      .minimum(0.0)
      .add<bool>("kappa_scale",
                 "Multiply the source by the volume fraction in cut cells before solving, as the cut-cell operator "
                 "requires. Turn it off only if the source passed to the solver is already multiplied by the volume "
                 "fraction")
      .defaultValue(true)
      .runtime()
      .advanced()
      .add<std::vector<std::string>>("plt_vars",
                                     "Variables written to plot files: 'phi' (isotropic photon density) and 'src' "
                                     "(source term)")
      .defaultValue(std::vector<std::string>{"phi", "src"})
      .choices({"phi", "src"})
      .runtime()
      .add<bool>("use_regrid_slopes",
                 "Interpolate the photon density to newly refined cells with limited (minmod) slopes instead of "
                 "piecewise constant values. In stationary mode this only changes the starting guess of the next solve")
      .defaultValue(true)
      .atRegrid()
      .tokens("ebbc",
              "Condition on the embedded boundary: ['larsen', g] (absorbing, with surface source g, normally 0), "
              "['dirichlet', value] or ['neumann', value]")
      .defaultValue(Case::Json::array({"larsen", 0.0}));

    for (const std::string& dir : std::vector<std::string>{D_DECL("x", "y", "z")}) {
      for (const std::string side : {"lo", "hi"}) {
        ret
          .tokens("bc." + dir + "." + side,
                  "Condition on the " + side + " side in " + dir +
                    ": ['larsen', g] (absorbing, with surface source g), ['dirichlet', value], ['neumann', value], "
                    "or ['larsen_custom'], ['dirichlet_custom'] or ['neumann_custom'] for a function set in code. Not "
                    "used on the axis in RZ")
          .defaultValue(Case::Json::array({"larsen", 0.0}));
      }
    }

    EllipticSolverChain::addOptions(ret, "", {"gmg", "gmres"}, 1);

    ret
      .add<int>("gmg_verbosity",
                "How much the radiative transfer solver writes to pout. Above 0 writes the multigrid residuals and a "
                "line per Krylov solve, 4 or more the Krylov residual histories")
      .defaultValue(-1)
      .atRegrid()
      .add<int>("gmg_pre_smooth", "Number of smoother sweeps on each level before coarsening")
      .defaultValue(8)
      .minimum(0)
      .atRegrid()
      .add<int>("gmg_post_smooth", "Number of smoother sweeps on each level after the coarse-level correction")
      .defaultValue(8)
      .minimum(0)
      .atRegrid()
      .add<int>("gmg_bott_smooth",
                "Number of smoother sweeps on the coarsest multigrid level before the bottom solver is called")
      .defaultValue(8)
      .minimum(0)
      .atRegrid()
      .add<int>("gmg_min_iter",
                "Smallest number of multigrid iterations in a solve, also when the tolerance is met earlier. Only used "
                "when solver contains 'gmg'")
      .defaultValue(5)
      .minimum(0)
      .atRegrid()
      .add<int>("gmg_max_iter",
                "Largest number of multigrid iterations before the solve counts as failed and the next solver in the "
                "chain is tried. Only used when solver contains 'gmg'")
      .defaultValue(32)
      .minimum(1)
      .atRegrid()
      .add<Real>("gmg_exit_tol",
                 "Multigrid stops when the residual is this fraction of the residual of a zero solution. Only used "
                 "when solver contains 'gmg'; the Krylov tolerance is krylov_eps")
      .defaultValue(1.E-10)
      .minimum(0.0)
      .atRegrid()
      .add<Real>("gmg_exit_hang",
                 "Multigrid counts as stalled, and the next solver in the chain is tried, when an iteration reduces "
                 "the residual by less than this fraction. Only used when solver contains 'gmg'")
      .defaultValue(0.2)
      .minimum(0.0)
      .maximum(1.0)
      .atRegrid()
      .add<int>("gmg_min_cells",
                "Multigrid coarsens the coarsest grid level until its shortest side has fewer than twice this many "
                "cells. Smaller values give more multigrid levels and a cheaper bottom solve")
      .defaultValue(16)
      .minimum(2)
      .tokens("gmg_bottom_solver",
              "Solver on the coarsest multigrid level: ['simple', N] runs N smoother sweeps, and ['bicgstab'] or "
              "['gmres'] run a Krylov solver")
      .defaultValue(Case::Json::array({"bicgstab"}))
      .atRegrid()
      .add<std::string>("gmg_cycle", "Multigrid cycle: 'vcycle', or 'wcycle', which does more work on coarse levels")
      .defaultValue(std::string("vcycle"))
      .choices({"vcycle", "wcycle"})
      .atRegrid()
      .add<int>("gmg_bc_order",
                "Order of the least-squares fit for the gradient on the embedded boundary, used by the Larsen and "
                "Dirichlet conditions. Lower orders are used where the fit would reach too far")
      .defaultValue(2)
      .minimum(1)
      .atRegrid()
      .add<int>("gmg_bc_weight",
                "Distance weighting of that fit: points are weighted by distance to the power -weight, and 0 weights "
                "them all equally")
      .defaultValue(2)
      .minimum(0)
      .atRegrid()
      .tokens("gmg_smoother",
              "Multigrid smoother: ['jacobi'], ['red_black'] or ['multi_color'] Gauss-Seidel, ['chebyshev', order, "
              "eigenvalue ratio], or ['ras', inner sweeps] (restricted additive Schwarz)")
      .defaultValue(Case::Json::array({"red_black"}))
      .atRegrid()
      .add<std::string>("gmg_coarse_fine_fluxes",
                        "How the coarse-side fluxes on refinement boundaries are found: 'reflux' corrects the coarse "
                        "flux afterwards, and 'coarsen' averages the fine fluxes. The two give the same result")
      .defaultValue(std::string("reflux"))
      .choices({"reflux", "coarsen"})
      .atRegrid()
      .advanced();

    return ret;
  }();

  return table;
}

void
EddingtonSP1::parseOptions()
{
  CH_TIME("EddingtonSP1::parseOptions");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseOptions" << endl;
  }

  this->readCaseBlock();
  this->parseVerbosity();         // Parse verbosity
  this->parseDomainBC();          // Parses domain bc
  this->parseEBBC();              // Parse ebbc
  this->parseReflection();        // Parses "reflection coefficients"
  this->parseStationary();        // Parse stationary solver
  this->parsePlotVariables();     // Parses plot variables
  this->parseMultigridSettings(); // Parses solver parameters for geometric multigrid
  this->parseKappaScale();        // Parses kappa-scaling
  this->parseRegridSlopes();      // Slopes on/off when regridding
}

void
EddingtonSP1::parseRuntimeOptions()
{
  CH_TIME("EddingtonSP1::parseRuntimeOptions");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseRuntimeOptions" << endl;
  }

  this->readCaseBlock();
  this->parseVerbosity();         // Parse verbosity
  this->parsePlotVariables();     // Parses plot variables
  this->parseMultigridSettings(); // Parses solver parameters for geometric multigrid
  this->parseKappaScale();        // Parses kappa-scaling
  this->parseRegridSlopes();      // Slopes on/off when regridding
}

void
EddingtonSP1::setDefaultDomainBcFunctions()
{
  CH_TIME("EddingtonSP1::setDefaultDomainBcFunctions");
  if (m_verbosity > 5) {
    pout() << m_name + "::setDefaultDomainBcFunctions" << endl;
  }

  m_domainBcFunctions.clear();
  for (int dir = 0; dir < SpaceDim; dir++) {
    for (SideIterator sit; sit.ok(); ++sit) {
      m_domainBcFunctions.emplace(std::make_pair(dir, sit()), EddingtonSP1::s_defaultDomainBcFunction);
    }
  }
}

void
EddingtonSP1::setDomainSideBcFunction(const int                               a_dir,
                                      const Side::LoHiSide                    a_side,
                                      const EddingtonSP1DomainBc::BcFunction& a_function)
{
  CH_TIME("EddingtonSP1::setDomainSideBcFunction");
  if (m_verbosity > 4) {
    pout() << m_name + "::setDomainSideBcFunction" << endl;
  }

  const EddingtonSP1DomainBc::DomainSide domainSide = std::make_pair(a_dir, a_side);

  m_domainBcFunctions.at(domainSide) = a_function;
}

std::string
EddingtonSP1::makeBcString(const int a_dir, const Side::LoHiSide a_side) const
{
  CH_TIME("EddingtonSP1::makeBcString");
  if (m_verbosity > 5) {
    pout() << m_name + "::makeBcString" << endl;
  }

  // TLDR: Returns string in format "bc.x.lo"
  std::string strDir;
  std::string strSide;

  if (a_dir == 0) {
    strDir = "x";
  }
  else if (a_dir == 1) {
    strDir = "y";
  }
  else if (a_dir == 2) {
    strDir = "z";
  }

  if (a_side == Side::Lo) {
    strSide = "lo";
  }
  else if (a_side == Side::Hi) {
    strSide = "hi";
  }

  const std::string ret = std::string("bc.") + strDir + std::string(".") + strSide;

  return ret;
}

EddingtonSP1DomainBc::BcType
EddingtonSP1::parseBcString(const std::string& a_str) const
{
  CH_TIME("EddingtonSP1::parseBcString");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseBcString" << endl;
  }

  EddingtonSP1DomainBc::BcType ret;

  if (a_str == "dirichlet") {
    ret = EddingtonSP1DomainBc::BcType::Dirichlet;
  }
  else if (a_str == "neumann") {
    ret = EddingtonSP1DomainBc::BcType::Neumann;
  }
  else if (a_str == "larsen") {
    ret = EddingtonSP1DomainBc::BcType::Larsen;
  }
  else {
    MayDay::Error("EddingtonSP1DomainBc::BcType - unknown BC type!");
  }

  return ret;
}

void
EddingtonSP1::parseDomainBC()
{
  CH_TIME("EddingtonSP1::parseDomainBC");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseDomainBC" << endl;
  }

  // clang-format off
  // TLDR: This routine might seem big and complicated. What we are doing is that we are creating one function object which returns some value
  //       anywhere in space and time on a domain edge (face). The code below simply creates those functions and associates them with an edge (face in 3D)
  //
  //       Because of the stationary interface of EBHelmholtzOp and the transient interface of the radiative transfer solvers, we capture the time by solver
  //       time (RtSolver::m_time) by reference in these functions. That allows us to pass the functions in as stationary-looking functions in EBHelmholtzOp,
  //       yet retain transient BCs.
  //
  //       For flexibility we want to be able to specify the BC functions in two forms, using a multiplier or not. The specification for this is e.g.
  //       "dirichlet <number>" in which case the bc function is multiplied by <number>. Use "dirichlet_custom" to use the bc functions directly.
  // clang-format on

  for (int dir = 0; dir < SpaceDim; dir++) {
    for (SideIterator sit; sit.ok(); ++sit) {
      const EddingtonSP1DomainBc::DomainSide domainSide = std::make_pair(dir, sit());
      const std::string                      bcString   = this->makeBcString(dir, sit());
      const Case::Json                       tokens     = this->option<Case::Json>(bcString);
      const int                              num        = static_cast<int>(tokens.size());

      std::string str;

      EddingtonSP1DomainBc::BcType      bcType; // Will be set based on what comes in through the input script
      EddingtonSP1DomainBc::BcFunction& bcFunc = m_domainBcFunctions.at(
        domainSide); // Will be set based on what comes in through the input script

      std::function<Real(const RealVect, const Real)> curFunc;

      switch (num) {
      case 1: { // If only providing dirichlet_custom, neumann_custom, larsen_custom, the second value is overridden and
                // only the function is used as BC.
        str = Options::token<std::string>(tokens, 0, bcString);

        // Set the function. Capture solver time by reference.
        curFunc = [&bcFunc, &time = this->m_time](const RealVect& a_pos, const Real /*a_time*/) {
          return bcFunc(a_pos, time);
        };

        // Ensure that we actually have a valid BC.
        if (str == "dirichlet_custom") {
          bcType = EddingtonSP1DomainBc::BcType::Dirichlet;
        }
        else if (str == "neumann_custom") {
          bcType = EddingtonSP1DomainBc::BcType::Neumann;
        }
        else if (str == "larsen_custom") {
          bcType = EddingtonSP1DomainBc::BcType::Larsen;
        }
        else {
          MayDay::Error(
            "EddingtonSP1::parseDomainBC -- got only one argument but this argument was not in the form of e.g. 'neumann_custom'!");
        }

        break;
      }
      case 2: { // Had two arguments in input, e.g. neumann 0.0. In this case we set the BC to be the specified function
                // times the value.
        str = Options::token<std::string>(tokens, 0, bcString);

        const Real val = Options::token<Real>(tokens, 1, bcString);

        bcType = this->parseBcString(str);

        curFunc = [&bcFunc, &time = this->m_time, val](const RealVect& a_pos, const Real /*a_time*/) {
          return bcFunc(a_pos, time) * val;
        };

        break;
      }
      default:
        MayDay::Error("EddingtonSP1::parseDomainBC -- unknown argument to domain bc");
        break;
      }

      m_domainBc.setBc(domainSide, std::make_pair(bcType, curFunc));
    }
  }
}

void
EddingtonSP1::parseEBBC()
{
  CH_TIME("EddingtonSP1::parseEBBC");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseEBBC" << endl;
  }

  const std::string bcString = "ebbc";
  const Case::Json  tokens   = this->option<Case::Json>(bcString);
  const int         num      = static_cast<int>(tokens.size());

  if (num == 2) {
    const std::string str = Options::token<std::string>(tokens, 0, bcString);
    const Real        val = Options::token<Real>(tokens, 1, bcString);

    EBBCType bcType;

    if (str == "dirichlet") {
      bcType = EBBCType::Dirichlet;
    }
    else if (str == "neumann") {
      bcType = EBBCType::Neumann;
    }
    else if (str == "larsen") {
      bcType = EBBCType::Larsen;
    }
    else {
      MayDay::Error("EddingtonSP1::parseEBBC -- not dirichlet/neumann/larsen!");
    }

    m_ebbc = std::make_pair(bcType, val);
  }
  else {
    MayDay::Error(
      "EddingtonSP1::parseEBBC -- bad input argument. Should be in the form 'larsen 0.0', 'dirichlet 0.0', etc");
  }
}

void
EddingtonSP1::parseStationary()
{
  CH_TIME("EddingtonSP1::parseStationary");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseStationary" << endl;
  }

  m_stationary = this->option<bool>("stationary");
}

void
EddingtonSP1::parsePlotVariables()
{
  CH_TIME("EddingtonSP1::parsePlotVariables");
  if (m_verbosity > 5) {
    pout() << m_name + "::parsePlotVariables" << endl;
  }

  m_plotPhi    = false;
  m_plotSource = false;

  const std::vector<std::string> str = this->option<std::vector<std::string>>("plt_vars");

  const int num = static_cast<int>(str.size());

  for (int i = 0; i < num; i++) {
    if (str[i] == "phi") {
      m_plotPhi = true;
    }
    else if (str[i] == "src") {
      m_plotSource = true;
    }
  }
}

void
EddingtonSP1::parseKappaScale()
{
  m_kappaScale = this->option<bool>("kappa_scale");
}

void
EddingtonSP1::parseMultigridSettings()
{
  m_multigridRefluxFree = false;

  std::string str;

  m_multigridVerbosity     = this->option<int>("gmg_verbosity");
  m_multigridPreSmooth     = this->option<int>("gmg_pre_smooth");
  m_multigridPostSmooth    = this->option<int>("gmg_post_smooth");
  m_multigridBottomSmooth  = this->option<int>("gmg_bott_smooth");
  m_multigridMaxIterations = this->option<int>("gmg_max_iter");
  m_multigridMinIterations = this->option<int>("gmg_min_iter");
  m_multigridExitTolerance = this->option<Real>("gmg_exit_tol");
  m_multigridExitHang      = this->option<Real>("gmg_exit_hang");
  m_minCellsBottom         = this->option<int>("gmg_min_cells");
  m_multigridBcOrder       = this->option<int>("gmg_bc_order");
  m_multigridBcWeight      = this->option<int>("gmg_bc_weight");
  m_multigridRefluxFree    = (this->option<std::string>("gmg_coarse_fine_fluxes") == "coarsen");

  // Fetch the desired bottom solver from the input script. We look for things like EddingtonSP1.gmg_bottom_solver =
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
        "EddingtonSP1::parseMultigridSettings - logic bust, you've specified one parameter and I expected either 'bicgstab' or 'gmres'");
    }
  }
  else if (num == 2) {
    int numSmooth;
    str       = Options::token<std::string>(bottomSolver, 0, "gmg_bottom_solver");
    numSmooth = Options::token<int>(bottomSolver, 1, "gmg_bottom_solver");
    if (str == "simple") {
      m_bottomSolverType = BottomSolverType::Simple;
      m_simpleSolver.setNumSmooths(numSmooth);
    }
    else {
      MayDay::Error(
        "EddingtonSP1::parseMultigridSettings - logic bust, you've specified two parameters and I expected 'simple <number>'");
    }
  }
  else {
    MayDay::Error(
      "EddingtonSP1::parseMultigridSettings - logic bust in bottom solver. You must specify ' = bicgstab', ' = gmres', or ' = simple <number>'");
  }

  // Relaxation type. The Chebyshev smoother takes two extra arguments,
  // i.e. 'gmg_smoother = chebyshev <order> <eig_ratio>', and the restricted additive Schwarz smoother takes one,
  // i.e. 'gmg_smoother = ras <inner_sweeps>'.
  m_multigridChebyOrder     = 3;
  m_multigridChebyEigRatio  = 4.0;
  m_multigridRasInnerSweeps = 2;

  const Case::Json smoother = this->option<Case::Json>("gmg_smoother");

  str = Options::token<std::string>(smoother, 0, "gmg_smoother");
  if (str == "jacobi") {
    m_multigridRelaxMethod = EBHelmholtzOp::Smoother::PointJacobi;
  }
  else if (str == "red_black") {
    m_multigridRelaxMethod = EBHelmholtzOp::Smoother::GauSaiRedBlack;
  }
  else if (str == "multi_color") {
    m_multigridRelaxMethod = EBHelmholtzOp::Smoother::GauSaiMultiColor;
  }
  else if (str == "chebyshev") {
    m_multigridRelaxMethod = EBHelmholtzOp::Smoother::Chebyshev;

    if (smoother.size() != 3) {
      MayDay::Error(
        "EddingtonSP1::parseMultigridSettings - the Chebyshev smoother requires 'gmg_smoother = chebyshev <order> <eig_ratio>'");
    }

    m_multigridChebyOrder    = Options::token<int>(smoother, 1, "gmg_smoother");
    m_multigridChebyEigRatio = Options::token<Real>(smoother, 2, "gmg_smoother");
  }
  else if (str == "ras") {
    m_multigridRelaxMethod = EBHelmholtzOp::Smoother::RestrictedAdditiveSchwarz;

    if (smoother.size() != 2) {
      MayDay::Error(
        "EddingtonSP1::parseMultigridSettings - the restricted additive Schwarz smoother requires 'gmg_smoother = ras <inner_sweeps>'");
    }

    m_multigridRasInnerSweeps = Options::token<int>(smoother, 1, "gmg_smoother");
  }
  else {
    MayDay::Error("EddingtonSP1::parseMultigridSettings - unknown relaxation method requested");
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
    MayDay::Error("EddingtonSP1::parseMultigridSettings - unknown cycle type requested. Use 'vcycle' or 'wcycle'.");
  }

  // No lower than 2.
  if (m_minCellsBottom < 2) {
    m_minCellsBottom = 2;
  }

  // Outer solver path: 'solver' = gmg | gmres | bicgstab (a space-separated list is a fallback chain), plus the
  // krylov_* settings. When the solver is not gmg, the gmg_* settings above configure the V-cycle that preconditions
  // the outer Krylov solver. These are read here (mandatory, like the gmg_* keys) and passed to the Krylov driver.
  const std::vector<std::string> solvers = this->option<std::vector<std::string>>("solver");

  const int numKrylovSolvers = static_cast<int>(solvers.size());

  if (numKrylovSolvers < 1) {
    MayDay::Error("EddingtonSP1::parseMultigridSettings - 'solver' must list at least one of 'gmg', 'gmres', "
                  "'bicgstab'");
  }
  m_krylovSettings.solvers.resize(numKrylovSolvers);
  for (int i = 0; i < numKrylovSolvers; i++) {
    m_krylovSettings.solvers[i] = EllipticSolverChain::toSolverType(solvers[i]);
  }

  m_krylovSettings.eps        = this->option<Real>("krylov_eps");
  m_krylovSettings.maxIter    = this->option<int>("krylov_max_iter");
  m_krylovSettings.restart    = this->option<int>("krylov_restart");
  m_krylovSettings.numVCycles = this->option<int>("krylov_vcycles");

  // Re-probe GMG every this many solves while latched onto the Krylov fallback (1 = always retry
  // GMG first); larger values approach a permanent latch. State persists across regrids (see FallbackPolicy).
  m_fallbackPolicy.retryInterval = this->option<int>("krylov_retry_interval");

  // Adaptive early re-probe: if the Krylov fallback converges in <= this many iterations the V-cycle
  // preconditioner is clearly strong, so re-probe GMG on the next solve. 0 disables it (only retry_interval applies).
  m_fallbackPolicy.reprobeIters = this->option<int>("krylov_reprobe_iters");

  // The Krylov solvers reuse the gmg_verbosity setting.
  m_krylovSettings.verbosity = m_multigridVerbosity;
}

void
EddingtonSP1::parseReflection()
{
  CH_TIME("EddingtonSP1::parse_reflectivity");
  if (m_verbosity > 5) {
    pout() << m_name + "::parse_reflectivity" << endl;
  }

  const Real r = this->option<Real>("reflectivity");

  if (r >= 1.0) {
    MayDay::Abort("EddingtonSP1::parseReflection -- 'reflectivity' must be below 1");
  }

  m_reflectCoefOne = r / (2.0);
  m_reflectCoefTwo = r / (3.0);
}

void
EddingtonSP1::parseRegridSlopes()
{
  CH_TIME("EddingtonSP1::parseRegridSlopes()");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseRegridSlopes()" << endl;
  }

  m_regridSlopes = this->option<bool>("use_regrid_slopes");
}

void
EddingtonSP1::preRegrid(const int /*a_base*/, const int /*a_oldFinestLevel*/)
{
  CH_TIME("EddingtonSP1::preRegrid");
  if (m_verbosity > 5) {
    pout() << m_name + "::preRegrid" << endl;
  }

  m_amr->allocate(m_cachePhi, m_realm, m_phase, m_nComp);
  m_amr->allocate(m_cacheSrc, m_realm, m_phase, m_nComp);

  m_amr->copyData(m_cachePhi, m_phi);
  m_amr->copyData(m_cacheSrc, m_source);

  this->deallocate();
}

void
EddingtonSP1::allocate()
{
  CH_TIME("EddingtonSP1::allocate");
  if (m_verbosity > 5) {
    pout() << m_name + "::allocate" << endl;
  }

#ifdef CD_RZ
  // On the axis the solution is symmetric. No flux crosses an r-face at r = 0, but the ghost cells there feed the
  // gradients, so the low side in r takes a homogeneous Neumann condition whatever bc.x.lo says.
  if (m_amr->getProbLo()[0] == 0.0) {
    const std::function<Real(const RealVect, const Real)> zero = [](const RealVect /*a_pos*/, const Real /*a_time*/) {
      return 0.0;
    };

    m_domainBc.setBc(std::make_pair(0, Side::Lo), std::make_pair(EddingtonSP1DomainBc::BcType::Neumann, zero));
  }
#endif

  m_amr->allocate(m_helmAco, m_realm, m_phase, m_nComp);
  m_amr->allocate(m_helmBco, m_realm, m_phase, m_nComp);
  m_amr->allocate(m_helmBcoIrreg, m_realm, m_phase, m_nComp);
  m_amr->allocate(m_phi, m_realm, m_phase, m_nComp);
  m_amr->allocate(m_source, m_realm, m_phase, m_nComp);

  DataOps::setValue(m_phi, 0.0);
  DataOps::setValue(m_source, 0.0);

  this->setHelmholtzCoefficients();
}

void
EddingtonSP1::deallocate()
{
  CH_TIME("EddingtonSP1::deallocate");
  if (m_verbosity > 5) {
    pout() << m_name + "::deallocate" << endl;
  }

  m_helmAco.clear();
  m_helmBco.clear();
  m_helmBcoIrreg.clear();
  m_phi.clear();
  m_source.clear();
}

void
EddingtonSP1::regrid(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel)
{
  CH_TIME("EddingtonSP1::regrid");
  if (m_verbosity > 5) {
    pout() << m_name + "::regrid" << endl;
  }

  const Interval interv(m_comp, m_comp);

  // Allocate storage.
  this->allocate();

  const EBCoarseToFineInterp::Type interpType = m_regridSlopes ? EBCoarseToFineInterp::Type::ConservativeMinMod
                                                               : EBCoarseToFineInterp::Type::ConservativePWC;

  // Regrid phi and source
  m_amr->interpToNewGrids(m_phi, m_cachePhi, m_phase, a_lmin, a_oldFinestLevel, a_newFinestLevel, interpType);
  m_amr->interpToNewGrids(m_source, m_cacheSrc, m_phase, a_lmin, a_oldFinestLevel, a_newFinestLevel, interpType);

  // Coarsen and update ghost cells.
  m_amr->conservativeAverage(m_phi, m_realm, m_phase);
  m_amr->interpGhost(m_phi, m_realm, m_phase);

  m_isSolverSetup = false;

  // Deallocate the scratch data.
  m_cachePhi.clear();
  m_cacheSrc.clear();
}

void
EddingtonSP1::registerOperators()
{
  CH_TIME("EddingtonSP1::registerOperators");
  if (m_verbosity > 5) {
    pout() << m_name + "::registerOperators" << endl;
  }

  if (m_amr.isNull()) {
    MayDay::Error("EddingtonSP1::registerOperators - need to set AmrMesh!");
  }
  else {
    m_amr->registerOperator(s_eb_coar_ave, m_realm, m_phase);
    m_amr->registerOperator(s_eb_fill_patch, m_realm, m_phase);
    m_amr->registerOperator(s_eb_flux_reg, m_realm, m_phase);
    m_amr->registerOperator(s_eb_gradient, m_realm, m_phase);
    m_amr->registerOperator(s_eb_irreg_interp, m_realm, m_phase);
    m_amr->registerOperator(s_eb_fine_interp, m_realm, m_phase);
    m_amr->registerOperator(s_eb_multigrid, m_realm, m_phase);
    m_amr->registerMultigrid(m_realm, m_minCellsBottom);
  }
}

bool
EddingtonSP1::advance(const Real a_dt, EBAMRCellData& a_phi, const EBAMRCellData& a_source, const bool a_zeroPhi)
{
  CH_TIME("EddingtonSP1::advance(ebamrcell, ebamrcell)");
  if (m_verbosity > 5) {
    pout() << m_name + "::advance(ebamrcell, ebamrcell)" << endl;
  }

  // TLDR: We are solving the equation
  //
  // (1/c) d(Phi)/dt + kappa*Phi - div(1/(3*kappa) grad(Phi)) = eta/c
  //
  // Our EBHelmholtzOp takes the A-coefficient as and the b-coefficient as 1/(3*kappa). Other than that,
  // the only weird thing about our discretization is that we solve for the "time" c*dt and scale the isotropic
  // term by c

  bool converged = false;

  if (!m_isSolverSetup) {
    this->setupSolver();
  }

  const int ghost = m_amr->getNumberOfGhostCells();

  Scratch<EBAMRCellData> zero         = m_amr->fetchScratch<EBAMRCellData>(m_realm, m_phase, 1, ghost);
  Scratch<EBAMRCellData> scaledSource = m_amr->fetchScratch<EBAMRCellData>(m_realm, m_phase, 1, ghost);

  DataOps::setValue(zero, 0.0);

  // Modify the source term.  Operator is scaled by kappa and source term might also have to be scaled by kappa
  // Source should be scaled by 1./c0 (due to the way we do the EBHelmholtzOp coefficients)
  DataOps::copy(scaledSource, a_source); // Copy source term
  DataOps::scale(scaledSource, 1. / Units::c);

  if (m_stationary) {

    // If we're doing a stationary solve, we must scale the source term by kappa (unless it's otherwise been done).
    if (m_kappaScale) {
      DataOps::kappaScale(scaledSource, m_amr->getVofIterator(m_realm, m_phase));
    }

    // Multigrid residual. The solver redefines it from the right-hand side and zeroes it before use.
    Scratch<EBAMRCellData> residual = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                         m_phase,
                                                                         m_nComp,
                                                                         m_amr->getNumberOfGhostCells());

    // Aliasing, because Chombo is not too smart.
    Vector<LevelData<EBCellFAB>*> phi;
    Vector<LevelData<EBCellFAB>*> rhs;
    Vector<LevelData<EBCellFAB>*> res;
    Vector<LevelData<EBCellFAB>*> zer;

    m_amr->alias(phi, a_phi);
    m_amr->alias(rhs, *scaledSource);
    m_amr->alias(res, *residual);
    m_amr->alias(zer, *zero);

    const int coarsestLevel = 0;
    const int finestLevel   = m_amr->getFinestLevel();

    // Compute the residual and determine if we must enter multigrid.
    const Real phiResid  = m_multigridSolver->computeAMRResidual(phi, rhs, finestLevel, coarsestLevel);
    const Real zeroResid = m_multigridSolver->computeAMRResidual(zer, rhs, finestLevel, coarsestLevel);

    if (phiResid > zeroResid * m_multigridExitTolerance) {
      // Establish and snapshot the chain's starting solution. Every fallback attempt starts from this same guess,
      // except that a failed attempt which reduced the residual is kept as the warm start (see keepOrRestore). Begin
      // at the policy's preferred index, which skips a persistently-failing GMG while latched onto the fallback.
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
          pout() << "EddingtonSP1::advance - '" << EllipticSolverChain::solverTypeName(m_krylovSettings.solvers[i - 1])
                 << "' did not converge; falling back to '" << EllipticSolverChain::solverTypeName(solverType) << "'"
                 << endl;
        }

        if (solverType == EllipticSolverChain::SolverType::GMG) {
          m_multigridSolver->m_convergenceMetric = zeroResid;
          m_multigridSolver->solveNoInitResid(phi, res, rhs, finestLevel, coarsestLevel, zeroPhi);

          const int status = m_multigridSolver->m_exitStatus; // 1 => Initial norm sufficiently reduced

          converged    = (status == 1 || status == 8 || status == 9);
          gmgAttempted = true;
          gmgConverged = converged;
        }
        else {
          // Outer Krylov solve with the V-cycle as preconditioner.
          converged = m_krylov.solve(phi, rhs, zeroPhi, solverType, m_krylovSettings);
        }

        // Warm-start rule: keep a failed attempt only if it reduced the residual below the chain's initial residual.
        if (!converged && useChain && i + 1 < m_krylovSettings.solvers.size()) {
          m_krylov.keepOrRestore(phi, rhs);
        }
      }

      m_fallbackPolicy.recordOutcome(gmgAttempted,
                                     gmgConverged,
                                     m_krylov.lastKrylovIterations(),
                                     m_krylovSettings.verbosity,
                                     "EddingtonSP1::advance");
    }
    else {
      // Solution is already good enough
      converged = true;
    }
    m_multigridSolver->revert(phi, rhs, finestLevel, 0);

    DataOps::setCoveredValue(a_phi, m_amr->getCoveredCells(m_realm, m_phase), 0, 0.0);
  }
  else {
    this->advanceEuler(a_phi, scaledSource, Units::c * a_dt, a_zeroPhi);

    const int status = m_multigridSolver->m_exitStatus; // 1 => Initial norm sufficiently reduced

    if (status == 1 || status == 8 || status == 9) { // 8 => Norm sufficiently small
      converged = true;
    }
  }

  DataOps::setCoveredValue(a_phi, m_amr->getCoveredCells(m_realm, m_phase), 0.0);

  m_amr->conservativeAverage(a_phi, m_realm, m_phase);
  m_amr->interpGhost(a_phi, m_realm, m_phase);

  return converged;
}

void
EddingtonSP1::advanceEuler(EBAMRCellData&       a_phi,
                           const EBAMRCellData& a_source,
                           const Real           a_dt,
                           const bool           a_zeroPhi) noexcept
{
  CH_TIME("EddingtonSP1::advanceEuler");
  if (m_verbosity > 5) {
    pout() << m_name + "::advanceEuler" << endl;
  }

  // Set up the multigrid solver
  if (!m_isSolverSetup) {
    this->setupSolver();
  }

  const int ghost = m_amr->getNumberOfGhostCells();

  Scratch<EBAMRCellData> zero    = m_amr->fetchScratch<EBAMRCellData>(m_realm, m_phase, 1, ghost);
  Scratch<EBAMRCellData> scratch = m_amr->fetchScratch<EBAMRCellData>(m_realm, m_phase, 1, ghost);

  // Make the right-hand side for the Euler equation advance. First compute kappa*acoef*(phi^k) + dt*kappa*S, which
  // is the right-hand side of our system.
  DataOps::setValue(zero, 0.0);
  DataOps::copy(scratch, a_phi);

  // Compute the diagonal scaling of the operator.
  Vector<AMRLevelOp<LevelData<EBCellFAB>>*> amrOps = m_multigridSolver->getAMROperators();
  Vector<MGLevelOp<LevelData<EBCellFAB>>*>  mgOps  = m_multigridSolver->getAllOperators();

  for (int i = 0; i < amrOps.size(); i++) {
    auto* helmholtzOperator = (TGAHelmOp<LevelData<EBCellFAB>>*)amrOps[i];

    helmholtzOperator->diagonalScale(*(*scratch)[i], false);
  }

  // Set coefficients for multigrid solve.
  for (int i = 0; i < mgOps.size(); i++) {
    auto* helmholtzOperator = (TGAHelmOp<LevelData<EBCellFAB>>*)mgOps[i];

    helmholtzOperator->setAlphaAndBeta(1.0, -a_dt);
  }

  DataOps::incr(scratch, a_source, a_dt);

  if (m_kappaScale) {
    DataOps::kappaScale(scratch, m_amr->getVofIterator(m_realm, m_phase));
  }

  Vector<LevelData<EBCellFAB>*> newPhi;
  Vector<LevelData<EBCellFAB>*> eulerRHS;
  Vector<LevelData<EBCellFAB>*> zer;

  m_amr->alias(newPhi, a_phi);
  m_amr->alias(eulerRHS, *scratch);
  m_amr->alias(zer, *zero);

  const int coarsestLevel = 0;
  const int finestLevel   = m_amr->getFinestLevel();

  // Figure out how far away we are from a "converged" solution and set the convergence metric. Then solve, trying
  // the solver chain in order (e.g. 'gmg gmres') and warm-starting each attempt from the previous one.
  const Real zeroResid = m_multigridSolver->computeAMRResidual(zer, eulerRHS, finestLevel, coarsestLevel);

  // Establish and snapshot the chain's starting solution; failed attempts revert to it unless they reduced the
  // residual (see keepOrRestore).
  if (a_zeroPhi) {
    DataOps::setValue(a_phi, 0.0);
  }

  const bool useChain = m_krylovSettings.solvers.size() > 1 && m_krylovSettings.usesKrylov();

  if (useChain) {
    m_krylov.snapshotGuess(newPhi, eulerRHS);
  }

  const int startIdx = m_fallbackPolicy.startIndex(m_krylovSettings.solvers);

  bool converged    = false;
  bool gmgAttempted = false;
  bool gmgConverged = false;

  for (int i = startIdx; i < m_krylovSettings.solvers.size() && !converged; i++) {
    const EllipticSolverChain::SolverType solverType = m_krylovSettings.solvers[i];
    const bool                            zeroPhi    = false; // newPhi already holds the starting solution

    if (i > startIdx && m_krylovSettings.verbosity >= 1) {
      pout() << "EddingtonSP1::advanceEuler - '" << EllipticSolverChain::solverTypeName(m_krylovSettings.solvers[i - 1])
             << "' did not converge; falling back to '" << EllipticSolverChain::solverTypeName(solverType) << "'"
             << endl;
    }

    if (solverType == EllipticSolverChain::SolverType::GMG) {
      m_multigridSolver->m_convergenceMetric = zeroResid;
      m_multigridSolver->solve(newPhi, eulerRHS, finestLevel, coarsestLevel, zeroPhi);

      const int status = m_multigridSolver->m_exitStatus;

      converged    = (status == 1 || status == 8 || status == 9);
      gmgAttempted = true;
      gmgConverged = converged;
    }
    else {
      converged = m_krylov.solve(newPhi, eulerRHS, zeroPhi, solverType, m_krylovSettings);
    }

    // Warm-start rule: keep a failed attempt only if it reduced the residual below the chain's initial residual.
    if (!converged && useChain && i + 1 < m_krylovSettings.solvers.size()) {
      m_krylov.keepOrRestore(newPhi, eulerRHS);
    }
  }

  m_fallbackPolicy.recordOutcome(gmgAttempted,
                                 gmgConverged,
                                 m_krylov.lastKrylovIterations(),
                                 m_krylovSettings.verbosity,
                                 "EddingtonSP1::advanceEuler");
}

void
EddingtonSP1::setupSolver()
{
  CH_TIME("EddingtonSP1::setupSolver");
  if (m_verbosity > 5) {
    pout() << m_name + "::setupSolver" << endl;
  }

  this->setHelmholtzCoefficients(); // Set coefficients, kappa, aco, bco
  this->setupHelmholtzFactory();    // Set up the Helmholtz operator factory
  this->setupMultigrid();           // Set up the AMR multigrid solver

  m_isSolverSetup = true;
}

void
EddingtonSP1::setHelmholtzCoefficients()
{
  CH_TIME("EddingtonSP1::setHelmholtzCoefficients");
  if (m_verbosity > 5) {
    pout() << m_name + "::setHelmholtzCoefficients" << endl;
  }

  // This loop fills aco with kappa and bco_irreg with 1./kappa
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit = dbl.dataIterator();

    LevelData<EBCellFAB>&       helmAco      = *m_helmAco[lvl];
    LevelData<EBFluxFAB>&       helmBco      = *m_helmBco[lvl];
    LevelData<BaseIVFAB<Real>>& helmBcoIrreg = *m_helmBcoIrreg[lvl];

    // Fill data in each grid patch.
    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      this->setHelmholtzCoefficientsBox(helmAco[din], helmBco[din], helmBcoIrreg[din], lvl, din);
    }
  }
}

void
EddingtonSP1::setHelmholtzCoefficientsBox(EBCellFAB&       a_helmAco,
                                          EBFluxFAB&       a_helmBco,
                                          BaseIVFAB<Real>& a_helmBcoIrreg,
                                          const int        a_lvl,
                                          const DataIndex& a_dit)
{
  CH_TIME("EddingtonSP1::setHelmholtzCoefficientsBox");
  if (m_verbosity > 10) {
    pout() << m_name + "::setHelmholtzCoefficientsBox" << endl;
  }

  CH_assert(a_helmAco.nComp() == 1);
  CH_assert(a_helmBco.nComp() == 1);
  CH_assert(a_helmBcoIrreg.nComp() == 1);
  CH_assert(a_helmAco.box() == a_helmBco.box());

  // Setting this to trigger debugging.
#ifndef NDEBUG
  a_helmAco.setVal(std::numeric_limits<Real>::max());
  a_helmBco.setVal(std::numeric_limits<Real>::max());
  a_helmBcoIrreg.setVal(std::numeric_limits<Real>::max());
#endif

  // clang-format off
  // TLDR: This routine is for setting coefficients in the Helmholtz operator. These coefficients are set as A = kappa, B = 1/(3*kappa). We happen to know that
  //       the interior face stencils are interpolated using the neighboring face, so we must fill the "ghost faces" around the B-coefficient grid patch.
  // clang-format on

  const RealVect probLo = m_amr->getProbLo();
  const RealVect dx     = m_amr->getDx()[a_lvl];

  const EBISBox& ebisbox = a_helmAco.getEBISBox();
  const EBGraph& ebgraph = ebisbox.getEBGraph();

  const Box cellBox = m_amr->getGrids(m_realm)[a_lvl][a_dit];

  // Regular A-coefficient kernel. Recall that the A-coefficient only affects the diagonal part of the stencil so
  // there's no need to fill anything outside of the cell-centered grid patch.
  BaseFab<Real>& helmAcoReg       = a_helmAco.getSingleValuedFAB();
  auto           regularAcoKernel = [&](const IntVect& iv) -> void {
    const RealVect pos   = probLo + (0.5 * RealVect::Unit + RealVect(iv)) * dx;
    const Real     kappa = m_rtSpecies->getAbsorptionCoefficient(pos);

    helmAcoReg(iv, m_comp) = kappa;
  };

  // Not vectorizable: getAbsorptionCoefficient(pos) is an out-of-line species callback per cell. One-time
  // coefficient setup (not per-timestep). Multi-cut not applied here: the irregular kernel below overwrites
  // (=) every cut cell with the m_dataLocation value (which differs from the cell-center value when
  // m_dataLocation is Centroid), so folding singly-cut cells into this regular kernel would be wrong for the
  // centroid discretization; the redundant cut-cell fill is overwritten and harmless on a setup routine.
  BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularAcoKernel); // Fill single-valued a-coefficient.

  // Regular B-coefficient. Recall that EBHelmholtzOp sets up the face centroid fluxes by interpolating with neighboring
  // face-centered fluxes. The interpolating stencil will have a radius of 1, so we need to fill one of the ghost faces
  // outside of the grid patch. Only the ones that are "tangential" to the face direction are necessary to fill.
  for (int dir = 0; dir < SpaceDim; dir++) {
    EBFaceFAB& helmBcoFace = a_helmBco[dir];

    // Kernel region -- make a cell-centered box, grown by one in every direction except 'dir'. This box will also
    // contain the "ghost faces".
    Box grownCellBox = cellBox;
    for (int otherDir = 0; otherDir < SpaceDim; otherDir++) {
      if (otherDir != dir) {
        grownCellBox.grow(otherDir, 1);
      }
    }
    grownCellBox &= m_amr->getDomains()[a_lvl];

    // Actual kernel region. The face-centered box which also contains the "ghost faces" and a FaceIterator for
    // doing the irregular face stuff. Only multi-cut cells need the irregular kernel since singly-cut faces are
    // already covered by the regular box loop above.
    const Box    faceBox = surroundingNodes(grownCellBox, dir);
    FaceIterator faceit(ebisbox.getMultiCells(grownCellBox), ebgraph, dir, FaceStop::SurroundingWithBoundary);

    // Regular kernel.
    BaseFab<Real>& helmBcoReg       = helmBcoFace.getSingleValuedFAB();
    auto           regularBcoKernel = [&](const IntVect& iv) -> void {
      const RealVect pos   = probLo + dx * ((RealVect(iv) + 0.5 * RealVect::Unit) - 0.5 * BASISREALV(dir));
      const Real     kappa = m_rtSpecies->getAbsorptionCoefficient(pos);

      helmBcoReg(iv, m_comp) = 1. / (3.0 * kappa);
    };

    // Irregular Bco-kernel. Does exactly the same.
    auto irregularBcoKernel = [&](const FaceIndex& face) -> void {
      const RealVect pos   = probLo + Location::position(Location::Face::Center, face, ebisbox, dx);
      const Real     kappa = m_rtSpecies->getAbsorptionCoefficient(pos);

      helmBcoFace(face, m_comp) = 1. / (3.0 * kappa);
    };

    // Run the kernels. Not vectorizable: getAbsorptionCoefficient(pos) is an out-of-line species callback
    // per face. Multi-cut ALREADY applied: faceit iterates only getMultiCells (multi-cut faces); singly-cut
    // faces are handled by the regular box loop, valid because both use the face-CENTER location.
    BoxLoops::loop<D_DECL(1, 1, 1)>(faceBox, regularBcoKernel);
    BoxLoops::loop(faceit, irregularBcoKernel);
  }

  // Fill A-coefficient in cut-cells and the EB-centered B-coefficient. Again, the A-part is diagonal so we don't need
  // to fill anything outside the grid patch. For the B-coefficient on the EB face then the stencil in the cut-cell will
  // not reach into neighboring EB faces (really, it shouldn't!) so no need for filling things outside the grid patch
  // here, either. Kernel region for cut-cells
  VoFIterator& vofit           = (*m_amr->getVofIterator(m_realm, m_phase)[a_lvl])[a_dit];
  auto         irregularKernel = [&](const VolIndex& vof) -> void {
    const RealVect pos   = probLo + Location::position(m_dataLocation, vof, ebisbox, dx);
    const Real     kappa = m_rtSpecies->getAbsorptionCoefficient(pos);

    a_helmAco(vof, m_comp)      = kappa;
    a_helmBcoIrreg(vof, m_comp) = 1. / (3.0 * kappa);
  };

  // Run the irregular kernel
  BoxLoops::loop(vofit, irregularKernel);
}

void
EddingtonSP1::setupHelmholtzFactory()
{
  CH_TIME("EddingtonSP1::setupHelmholtzFactory");
  if (m_verbosity > 5) {
    pout() << m_name + "::setupHelmholtzFactory" << endl;
  }

  const Vector<RefCountedPtr<EBLevelGrid>>&             levelGrids   = m_amr->getEBLevelGrid(m_realm, m_phase);
  const Vector<RefCountedPtr<EBCoarAve>>&               coarAve      = m_amr->getCoarseAverage(m_realm, m_phase);
  const Vector<RefCountedPtr<EBReflux>>&                fluxReg      = m_amr->getFluxRegister(m_realm, m_phase);
  const Vector<RefCountedPtr<EBMultigridInterpolator>>& interpolator = m_amr->getMultigridInterpolator(m_realm,
                                                                                                       m_phase);

  // Coarsest domain used for multigrid. The user specifies the minimum number of cells in any
  // coordinate direction, and we coarsen until we have a domain which satisfies that constraint.
  ProblemDomain bottomDomain = m_amr->getDomains()[0];
  while (bottomDomain.domainBox().shortside() >= 2 * m_minCellsBottom) {
    bottomDomain.coarsen(2);
  }

  // Number of ghost cells in data holders
  const IntVect ghostPhi = m_amr->getNumberOfGhostCells() * IntVect::Unit;
  const IntVect ghostRhs = m_amr->getNumberOfGhostCells() * IntVect::Unit;

  // Handle to boundary condition factories for domain and EB in an EBHelmholtzOp context.
  RefCountedPtr<EBHelmholtzDomainBCFactory> domainBcFactory;
  RefCountedPtr<EBHelmholtzEBBCFactory>     ebbcFactory;

  // Domain bcs use a wrapper for fetching the bc function on a specified edge
  domainBcFactory = RefCountedPtr<EBHelmholtzDomainBCFactory>(
    new EBHelmholtzEddingtonSP1DomainBCFactory(m_domainBc, m_rtSpecies, m_reflectCoefOne, m_reflectCoefTwo));

  // For EBs we run with only one type of BC (for now). This code sets up the embedded boundary conditions. In parseEBBC
  // we happened to read a line from the input script in the format = <type> <value> which was put into a function.
  // Associate that function here.
  switch (m_ebbc.first) {
  case EBBCType::Dirichlet:
    ebbcFactory = RefCountedPtr<EBHelmholtzDirichletEBBCFactory>(
      new EBHelmholtzDirichletEBBCFactory(m_multigridBcOrder, m_multigridBcWeight, m_ebbc.second));
    break;
  case EBBCType::Neumann:
    ebbcFactory = RefCountedPtr<EBHelmholtzEBBCFactory>(new EBHelmholtzNeumannEBBCFactory(m_ebbc.second));
    break;
  case EBBCType::Larsen: {
    ebbcFactory = RefCountedPtr<EBHelmholtzEBBCFactory>(new EBHelmholtzLarsenEBBCFactory(m_multigridBcOrder,
                                                                                         m_multigridBcWeight,
                                                                                         m_rtSpecies,
                                                                                         m_reflectCoefOne,
                                                                                         m_reflectCoefTwo,
                                                                                         m_ebbc.second));
    break;
  }
  default:
    MayDay::Error("EddingtonSP1::setupHelmholtzFactory - logic bust in EB BC factory");
    break;
  }

  // Set up the operator
  const Real relaxFactor = 1.0;

  m_helmholtzOpFactory = RefCountedPtr<EBHelmholtzOpFactory>(
    new EBHelmholtzOpFactory(m_dataLocation,
                             m_alpha,
                             m_beta,
                             m_amr->getProbLo(),
                             levelGrids,
                             m_amr->getValidCells(m_realm),
                             interpolator,
                             fluxReg,
                             coarAve,
                             m_amr->getRefinementRatios(),
                             m_amr->getDx(),
                             m_helmAco.getData(),
                             m_helmBco.getData(),
                             m_helmBcoIrreg.getData(),
                             domainBcFactory,
                             ebbcFactory,
                             ghostPhi,
                             ghostRhs,
                             m_multigridRelaxMethod,
                             relaxFactor,
                             m_multigridChebyOrder,
                             m_multigridChebyEigRatio,
                             m_multigridRasInnerSweeps,
                             m_amr->getMultigridLevelGrids(m_realm, m_phase),
                             m_amr->getMultigridLevelRestriction(m_realm, m_phase),
                             m_amr->getMultigridLevelProlongation(m_realm, m_phase),
                             m_amr->getMultigridCoarseAverage(m_realm, m_phase),
                             m_amr->getEBLevelGridCoFi(m_realm, m_phase),
                             m_amr->getMultigridRestriction(m_realm, m_phase),
                             m_amr->getMultigridProlongation(m_realm, m_phase),
                             bottomDomain,
                             m_multigridRefluxFree));
}

void
EddingtonSP1::setupMultigrid()
{
  CH_TIME("EddingtonSP1::setupMultigrid");
  if (m_verbosity > 5) {
    pout() << m_name + "::setupMultigrid" << endl;
  }

  // Select the bottom solver
  LinearSolver<LevelData<EBCellFAB>>* botsolver = nullptr;
  if (m_bottomSolverType == BottomSolverType::Simple) {
    botsolver = &m_simpleSolver;
  }
  else if (m_bottomSolverType == BottomSolverType::BiCGStab) {
    botsolver = &m_bicgstab;
  }
  else if (m_bottomSolverType == BottomSolverType::GMRES) {
    botsolver           = &m_gmres;
    m_gmres.m_verbosity = 0; // Shut up.
  }

  // Make m_multigridType into an int for multigrid
  int gmgType;
  switch (m_multigridType) {
  case MultigridType::VCycle:
    gmgType = 1;
    break;
  case MultigridType::WCycle:
    gmgType = 2;
    break;
  default:
    MayDay::Error("EddingtonSP1::setupMultigrid -- logic bust in multigrid type selection");
  }

  const int           finestLevel    = m_amr->getFinestLevel();
  const ProblemDomain coarsestDomain = m_amr->getDomains()[0];

  // Define AMRMultiGrid
  m_multigridSolver = RefCountedPtr<AMRMultiGrid<LevelData<EBCellFAB>>>(new AMRMultiGrid<LevelData<EBCellFAB>>());

  m_multigridSolver->define(coarsestDomain, *m_helmholtzOpFactory, botsolver, 1 + finestLevel);
  m_multigridSolver->setSolverParameters(m_multigridPreSmooth,
                                         m_multigridPostSmooth,
                                         m_multigridBottomSmooth,
                                         gmgType,
                                         m_multigridMaxIterations,
                                         m_multigridExitTolerance,
                                         m_multigridExitHang,
                                         1.E-99); // Residue set through other means

  m_multigridSolver->m_imin      = m_multigridMinIterations;
  m_multigridSolver->m_iterMin   = m_multigridMinIterations;
  m_multigridSolver->m_verbosity = m_multigridVerbosity;

  // Dummies for init
  const int ghost = m_amr->getNumberOfGhostCells();

  Scratch<EBAMRCellData> dummy1 = m_amr->fetchScratch<EBAMRCellData>(m_realm, m_phase, m_nComp, ghost);
  Scratch<EBAMRCellData> dummy2 = m_amr->fetchScratch<EBAMRCellData>(m_realm, m_phase, m_nComp, ghost);

  DataOps::setValue(dummy1, 0.0);
  DataOps::setValue(dummy2, 0.0);

  // Aliasing
  Vector<LevelData<EBCellFAB>*> phi;
  Vector<LevelData<EBCellFAB>*> rhs;

  m_amr->alias(phi, *dummy1);
  m_amr->alias(rhs, *dummy2);

  // Init solver. This instantiates all the operators in AMRMultiGrid so we can just call "solve"
  m_multigridSolver->init(phi, rhs, finestLevel, 0);

  // Define the outer-Krylov adapter if requested (reuses the just-initialized multigrid solver as preconditioner).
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

void
EddingtonSP1::computeBoundaryFlux(EBAMRIVData& a_ebFlux, const EBAMRCellData& a_phi)
{
  CH_TIME("EddingtonSP1::computeBoundaryFlux");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeBoundaryFlux" << endl;
  }

  // TLDR: Equations say boundary flux => F_n = c*Psi/2, so we
  //       extrapolate the solution to the boundary and multiply by c/2.

  m_amr->interpToEB(a_ebFlux, a_phi, m_realm, m_phase);
  m_amr->conservativeAverage(a_ebFlux, m_realm, m_phase);

  DataOps::scale(a_ebFlux, 0.5 * Units::c, m_amr->getVofIterator(m_realm, m_phase));
}

void
EddingtonSP1::computeDomainFlux(EBAMRIFData& a_domainflux, const EBAMRCellData& a_data)
{
  CH_TIME("EddingtonSP1::computeDomainFlux");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeDomainFlux" << endl;
  }

  // Equations say boundary flux => F_n = c*Psi/2.
  // This code simply extrapolates to the boundary, using linear interpolation if it can.
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {

    const DisjointBoxLayout& dbl   = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit   = dbl.dataIterator();
    const EBISLayout&        ebisl = m_amr->getEBISLayout(m_realm, m_phase)[lvl];

    // Cached iterators over the domain faces of each valid box.
    LayoutData<std::array<FaceIterator, SpaceDim>>& domainFacesLo = *m_amr->getDomainFaceIterator(m_realm,
                                                                                                  m_phase,
                                                                                                  Side::Lo)[lvl];
    LayoutData<std::array<FaceIterator, SpaceDim>>& domainFacesHi = *m_amr->getDomainFaceIterator(m_realm,
                                                                                                  m_phase,
                                                                                                  Side::Hi)[lvl];

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const EBCellFAB&     data     = (*a_data[lvl])[din];
      const EBISBox&       ebisbox  = ebisl[din];
      const BaseFab<Real>& data_fab = data.getSingleValuedFAB();

      for (int dir = 0; dir < SpaceDim; dir++) {
        for (SideIterator sit; sit.ok(); ++sit) {
          BaseIFFAB<Real>& extrap = (*a_domainflux[lvl])[din](dir, sit());

          // Extrapolate to the domain faces of the valid box. Use face-centered stuff for all faces (also multivalued
          // ones)
          FaceIterator& faceit = (sit() == Side::Lo) ? domainFacesLo[din][dir] : domainFacesHi[din][dir];

          auto kernel = [&](const FaceIndex& face) -> void {
            const int sgn = sign(sit()); // Lo = -1, Hi = 1

            const VolIndex& vof = face.getVoF(flip(sit()));
            const IntVect   iv0 = vof.gridIndex();
            const IntVect   iv1 = iv0 - sgn * BASISV(dir);

            if (ebisbox.isCovered(iv0)) { // Just provide some bogus data because the face
              extrap(face, m_comp) = 0.0;
            }
            else {
              if (!ebisbox.isCovered(iv1)) { // linear extrapolation
                extrap(face, m_comp) = 1.5 * data_fab(iv0, m_comp) - 0.5 * data_fab(iv1, m_comp); // Should be ok
              }
              else { // Not enough cells available, use cell-centered only
                extrap(face, m_comp) = data_fab(iv0, m_comp);
              }
            }

            // Necessary scaling
            extrap(face, m_comp) = 0.5 * Units::c * extrap(face, m_comp);
          };

          BoxLoops::loop(faceit, kernel);
        }
      }
    }
  }
}

void
EddingtonSP1::computeFlux(EBAMRCellData& a_flux, const EBAMRCellData& a_phi)
{
  CH_TIME("EddingtonSP1::computeFlux");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeFlux" << endl;
  }

  // Equations say flux = -c/(3*kappa)*grad(Psi).
  //
  // We happen that our discretization uses Aco = kappa, so we just divide by it rather than computing
  // it on the mesh again.

  Scratch<EBAMRCellData> scratch = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                      m_phase,
                                                                      m_nComp,
                                                                      m_amr->getNumberOfGhostCells());

  DataOps::copy(scratch, a_phi);
  m_amr->interpGhostMG(scratch, m_realm, m_phase);
  m_amr->computeGradient(a_flux, a_phi, m_realm, m_phase); // flux = grad(phi)

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    DataOps::divideByScalar(*a_flux[lvl], *m_helmAco[lvl]);   // flux = grad(phi)/(c*kappa)
    DataOps::scale(*a_flux[lvl], -Units::c * Units::c / 3.0); // flux = -c*grad(phi)/3.
  }

  m_amr->conservativeAverage(a_flux, m_realm, m_phase);
  m_amr->interpGhost(a_flux, m_realm, m_phase);
}

void
EddingtonSP1::computeDensity(EBAMRCellData& a_isotropic, const EBAMRCellData& a_phi)
{
  CH_TIME("EddingtonSP1::computeDensity");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeDensity" << endl;
  }

  // For EddingtonSP1, the solution vector is only the isotropic part of the RTE, so just copy over.
  const Interval interv(m_comp, m_comp);
  m_amr->copyData(a_isotropic, a_phi, interv, interv, CopyStrategy::ValidGhost, CopyStrategy::ValidGhost);
}

void
EddingtonSP1::writePlotFile()
{
  CH_TIME("EddingtonSP1::writePlotFile");
  if (m_verbosity > 5) {
    pout() << m_name + "::writePlotFile" << endl;
  }

  char file_char[1000];
  sprintf(file_char, "%s.step%07d.%dd.hdf5", m_name.c_str(), m_timeStep, SpaceDim);

  const int      ncomps = 2 + SpaceDim;
  Vector<string> names(ncomps);
  names[0] = "density";
  names[1] = "x-flux";
  names[2] = "y-flux";
  if (SpaceDim == 3) {
    names[3] = "z-flux";
    names[4] = "isotropic source";
  }
  else {
    names[3] = "isotropic source";
  }

  // Compute the flux
  Scratch<EBAMRCellData> flux = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                   m_phase,
                                                                   SpaceDim,
                                                                   m_amr->getNumberOfGhostCells());
  this->computeFlux(flux, m_phi);

  // Allocate output storage
  EBAMRCellData output;
  m_amr->allocate(output, m_realm, m_phase, ncomps, 1);

  // Copy data to put data holder
  m_amr->copyData(output, m_phi, Interval(0, 0), Interval(0, 0), CopyStrategy::ValidGhost, CopyStrategy::ValidGhost);
  m_amr->copyData(output,
                  *flux,
                  Interval(1, SpaceDim),
                  Interval(0, SpaceDim - 1),
                  CopyStrategy::ValidGhost,
                  CopyStrategy::ValidGhost);
  m_amr->copyData(output,
                  m_source,
                  Interval(1 + SpaceDim, 1 + SpaceDim),
                  Interval(0, 0),
                  CopyStrategy::ValidGhost,
                  CopyStrategy::ValidGhost);

  // Transform to centroid-centered
  m_amr->interpToCentroids(output, m_realm, phase::gas);

  // Alias this stuff
  Vector<LevelData<EBCellFAB>*> output_ptr;
  m_amr->alias(output_ptr, output);

  Vector<Real> covered_values(ncomps, 0.0);
  string       fname(file_char);

#ifdef CH_USE_HDF5
  constexpr int numPlotGhost = 0;

  DischargeIO::writeEBHDF5(fname,
                           names,
                           m_amr->getGrids(m_realm),
                           output_ptr,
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

#ifdef CH_USE_HDF5
void
EddingtonSP1::writeCheckpointLevel(CheckpointData& a_checkpoint, const int a_level) const
{
  CH_TIME("EddingtonSP1::writeCheckpointLevel");
  if (m_verbosity > 5) {
    pout() << m_name + "::writeCheckpointLevel" << endl;
  }

  a_checkpoint.writeVariable(m_name + "_phi", m_realm, m_phase, *m_phi[a_level]);
  a_checkpoint.writeVariable(m_name + "_src", m_realm, m_phase, *m_source[a_level]);
}
#endif

#ifdef CH_USE_HDF5
void
EddingtonSP1::readCheckpointLevel(CheckpointData& a_checkpoint, const int a_level)
{
  CH_TIME("EddingtonSP1::readCheckpointLevel");
  if (m_verbosity > 5) {
    pout() << m_name + "::readCheckpointLevel" << endl;
  }

  a_checkpoint.readVariable(m_name + "_phi", m_realm, m_phase, *m_phi[a_level]);
  a_checkpoint.readVariable(m_name + "_src", m_realm, m_phase, *m_source[a_level]);
}
#endif

#include <CD_NamespaceFooter.H>
