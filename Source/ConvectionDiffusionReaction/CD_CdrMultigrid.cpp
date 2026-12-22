/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_CdrMultigrid.cpp
 * @brief  Implementation of CD_CdrMultigrid.H
 * @author Robert Marskar
 */

// Std includes
#include <optional>

// Chombo includes
#include <EBAMRIO.H>

// Our includes
#include <CD_CdrMultigrid.H>
#include <CD_DataOps.H>
#include <CD_EBHelmholtzNeumannDomainBCFactory.H>
#include <CD_EBHelmholtzDirichletDomainBCFactory.H>
#include <CD_EBHelmholtzNeumannEBBCFactory.H>
#include <CD_NamespaceHeader.H>

CdrMultigrid::CdrMultigrid() : m_hasMultigridSolver(false)
{
  CH_TIME("CdrMultigrid::CdrMultigrid()");

  // Default settings
  m_name      = "CdrMultigrid";
  m_className = "CdrMultigrid";
}

CdrMultigrid::~CdrMultigrid() = default;

void
CdrMultigrid::registerOperators()
{
  CH_TIME("CdrMultigrid::registerOperators()");
  if (m_verbosity > 5) {
    pout() << m_name + "::registerOperators()" << endl;
  }

  // Need to register everything that the base class registered, plus the amr interpolator
  CdrSolver::registerOperators();

  m_amr->registerOperator(s_eb_multigrid, m_realm, m_phase);
  m_amr->registerMultigrid(m_realm, m_minCellsBottom);
  m_amr->registerOperator(s_eb_flux_reg, m_realm, m_phase);
}

void
CdrMultigrid::allocate()
{
  CH_TIME("CdrMultigrid::allocate()");
  if (m_verbosity > 5) {
    pout() << m_name + "::allocate()" << endl;
  }

  CdrSolver::allocate();

  // The multigrid solver lives on the grids it was set up on.
  m_hasMultigridSolver = false;
}

void
CdrMultigrid::preRegrid(const int a_lbase, const int a_oldFinestLevel)
{
  CH_TIME("CdrMultigrid::preRegrid");
  if (m_verbosity > 5) {
    pout() << m_name + "::preRegrid" << endl;
  }

  CdrSolver::preRegrid(a_lbase, a_oldFinestLevel);

  m_hasMultigridSolver = false;
}

void
CdrMultigrid::resetAlphaAndBeta(const Real a_alpha, const Real a_beta)
{
  CH_TIME("CdrMultigrid::resetAlphaAndBeta(Real, Real");
  if (m_verbosity > 5) {
    pout() << m_name + "::resetAlphaAndBeta(Real, Real)" << endl;
  }

  if (m_isDiffusive) {
    Vector<MGLevelOp<LevelData<EBCellFAB>>*> multigridOperators = m_multigridSolver->getAllOperators();

    for (int i = 0; i < multigridOperators.size(); i++) {
      auto* helmholtzOperator = (TGAHelmOp<LevelData<EBCellFAB>>*)multigridOperators[i];

      helmholtzOperator->setAlphaAndBeta(a_alpha, a_beta);
    }
  }
}

void
CdrMultigrid::setMultigridSolverCoefficients()
{
  CH_TIME("CdrMultigrid::setMultigridSolverCoefficients()");
  if (m_verbosity > 5) {
    pout() << "CdrMultigrid::setMultigridSolverCoefficients" << endl;
  }

  if (!m_hasMultigridSolver) {
    MayDay::Error("CdrMultigrid::setMultigridSolverCoefficients -- must set up solver first!");
  }

  // Get the AMR operators and update the coefficients.
  Vector<AMRLevelOp<LevelData<EBCellFAB>>*>& operatorsAMR = m_multigridSolver->getAMROperators();

  CH_assert(operatorsAMR.size() == 1 + m_amr->getFinestLevel());

  // Set coefficients for the AMR levels.
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    CH_assert(!(operatorsAMR[lvl] == nullptr));

    auto& op = static_cast<EBHelmholtzOp&>(*operatorsAMR[lvl]);

    op.setAcoAndBco(m_helmAcoef[lvl], m_faceCenteredDiffusionCoefficient[lvl], m_ebCenteredDiffusionCoefficient[lvl]);
  }

  // Get the deeper multigrid levels and coarsen onto that data as well. Strictly speaking, we don't
  // have to do this but it facilitates multigrid convergence and is therefore good practice. The operator
  // factory has routines for the coefficients that belong to the multigrid levels. The factory does not
  // have access to the operator, so we fetch those using AMRMultiGrid and call setAcoAndBco from there.
  // access to the operator.
  m_helmholtzOpFactory->coarsenCoefficientsMG();
  Vector<Vector<MGLevelOp<LevelData<EBCellFAB>>*>> operatorsMG = m_multigridSolver->getOperatorsMG();

  for (int amrLevel = 0; amrLevel < operatorsMG.size(); amrLevel++) {
    for (int mgLevel = 0; mgLevel < operatorsMG[amrLevel].size(); mgLevel++) {
      CH_assert(!(operatorsMG[amrLevel][mgLevel] == nullptr));

      auto& op = static_cast<EBHelmholtzOp&>(*operatorsMG[amrLevel][mgLevel]);

      op.setAcoAndBco(op.getAcoef(), op.getBcoef(), op.getBcoefIrreg());
    }
  }
}

void
CdrMultigrid::computeKappaLphi(EBAMRCellData& a_kappaLphi, const EBAMRCellData& a_phi)
{
  CH_TIME("CdrMultigrid::computeKappaLphi(EBAMRCellData, EBAMRCellData)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeKappaLphi(EBAMRCellData, EBAMRCellData)" << endl;
  }

  const int coarsestLevel = 0;
  const int finestLevel   = m_amr->getFinestLevel();

  Vector<LevelData<EBCellFAB>*> LphiPtr;
  Vector<LevelData<EBCellFAB>*> phiPtr;

  m_amr->alias(LphiPtr, a_kappaLphi);
  m_amr->alias(phiPtr, a_phi);

  // Need to reset to make sure we are computing kappa*div(D*grad(phi)) and not something like kappa*(phi -
  // div(D*grad(phi))).
  this->resetAlphaAndBeta(0.0, 1.0);

  m_multigridSolver->computeAMROperator(LphiPtr, phiPtr, finestLevel, coarsestLevel, false);
}

void
CdrMultigrid::advanceEuler(EBAMRCellData&       a_newPhi,
                           const EBAMRCellData& a_oldPhi,
                           const EBAMRCellData& a_source,
                           const Real           a_dt)
{
  CH_TIME("CdrMultigrid::advanceEuler(EBAMRCellData, EBAMRCellData, EBAMRCellData, Real)");
  if (m_verbosity > 5) {
    pout() << m_name + "::advanceEuler(EBAMRCellData, EBAMRCellData, EBAMRCellData, Real)" << endl;
  }

  if (m_isDiffusive) {
    // Allocate some data = 0 which we use for computing the residual.
    Scratch<EBAMRCellData> zero    = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                     m_phase,
                                                                     1,
                                                                     m_amr->getNumberOfGhostCells());
    Scratch<EBAMRCellData> scratch = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                        m_phase,
                                                                        1,
                                                                        m_amr->getNumberOfGhostCells());

    DataOps::setValue(zero, 0.0);

    // TLDR: Recall that the elliptic operator solves
    //
    //          kappa*L(phi) = kappa*rho
    //
    //       rather than L(phi) = rho. So this means that our right-hand side needs to be kappa-weighted before we pass
    //       this into multigrid. We assume that the user has provided a source-term that comes in is already weighted,
    //       but that the old solution comes in unweighted.

    // Set up multigrid again because the diffusion coefficients might have changed underneath us.
    if (!m_hasMultigridSolver) {
      this->setupDiffusionSolver();
    }
    else {
      this->setMultigridSolverCoefficients();
    }

    // Make the right-hand side for the Euler equation. Since we are solving
    //
    //     kappa * phi^(k+1) - kappa*dt*L(phi^(k+1)) = kappa * phi^k + kappa*dt*S
    //
    // we need to put the right-hand side somewhere. We use scratch for holding kappa*phi^k + kappa*dt*S. Note that we
    // assume that S comes in weighted.
    DataOps::copy(scratch, a_oldPhi);
    DataOps::kappaScale(scratch, m_amr->getVofIterator(m_realm, m_phase));
    DataOps::incr(scratch, a_source, a_dt);

    // As above, the alpha and beta-coefficients for the Helmholtz operator need to be 1 and -a_dt. The kappas on the
    // left-hand side in the above equation are absorbed into the Helmholtz operator so we don't need to worry about
    // those.
    this->resetAlphaAndBeta(1.0, -a_dt);

    // Multigrid residual. The solver redefines it from the right-hand side and zeroes it before use.
    Scratch<EBAMRCellData> residual = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                         m_phase,
                                                                         m_nComp,
                                                                         m_amr->getNumberOfGhostCells());

    // Aliasing because Chombo did not always use smart pointers.
    Vector<LevelData<EBCellFAB>*> newPhi;
    Vector<LevelData<EBCellFAB>*> eulerRHS;
    Vector<LevelData<EBCellFAB>*> resid;
    Vector<LevelData<EBCellFAB>*> zer;

    m_amr->alias(newPhi, a_newPhi);
    m_amr->alias(eulerRHS, *scratch);
    m_amr->alias(resid, *residual);
    m_amr->alias(zer, *zero);

    const int coarsestLevel = 0;
    const int finestLevel   = m_amr->getFinestLevel();

    // Figure out how far away we are form a "converged" solution.
    const Real zeroResid = m_multigridSolver->computeAMRResidual(zer, eulerRHS, finestLevel, coarsestLevel);

    // Set the convergence metric.
    m_multigridSolver->m_convergenceMetric = zeroResid;

    // Always from previous solution (warm start).
    DataOps::copy(a_newPhi, a_oldPhi);

    // Do the multigrid solve, trying the solver chain in order (e.g. 'gmg gmres'). Each attempt warm-starts from the
    // previous one (a_newPhi is updated in place). Begin at the policy's preferred index, which skips a
    // persistently-failing GMG while latched onto the fallback.
    // Snapshot the warm-start solution (the copy of the old state); a failed attempt reverts to it unless it reduced
    // the residual (see keepOrRestore).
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

      if (i > startIdx && m_krylovSettings.verbosity >= 1) {
        pout() << "CdrMultigrid - '" << EllipticSolverChain::solverTypeName(m_krylovSettings.solvers[i - 1])
               << "' did not converge; falling back to '" << EllipticSolverChain::solverTypeName(solverType) << "'"
               << endl;
      }

      if (solverType == EllipticSolverChain::SolverType::GMG) {
        m_multigridSolver->solveNoInitResid(newPhi, resid, eulerRHS, finestLevel, coarsestLevel, false);

        const int status = m_multigridSolver->m_exitStatus;

        converged    = (status == 1 || status == 8);
        gmgAttempted = true;
        gmgConverged = converged;
      }
      else {
        converged = m_krylov.solve(newPhi, eulerRHS, false, solverType, m_krylovSettings);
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
                                   "CdrMultigrid");
  }
  else {
    DataOps::copy(a_newPhi, a_oldPhi);
  }
}

void
CdrMultigrid::advanceCrankNicholson(EBAMRCellData&       a_newPhi,
                                    const EBAMRCellData& a_oldPhi,
                                    const EBAMRCellData& a_source,
                                    const Real           a_dt)
{
  CH_TIME("CdrMultigrid::advanceCrankNicholson(EBAMRCellData, EBAMRCellData, EBAMRCellData, Real)");
  if (m_verbosity > 5) {
    pout() << m_name + "::advanceCrankNicholson(EBAMRCellData, EBAMRCellData, EBAMRCellData, Real)" << endl;
  }

  if (m_isDiffusive) {
    // Allocate some data = 0 which we use for computing the residual.
    Scratch<EBAMRCellData> zero    = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                     m_phase,
                                                                     1,
                                                                     m_amr->getNumberOfGhostCells());
    Scratch<EBAMRCellData> scratch = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                        m_phase,
                                                                        1,
                                                                        m_amr->getNumberOfGhostCells());

    DataOps::setValue(zero, 0.0);

    const int coarsestLevel = 0;
    const int finestLevel   = m_amr->getFinestLevel();

    // TLDR: Recall that the elliptic operator solves
    //
    //          kappa*L(phi) = kappa*rho
    //
    //       rather than L(phi) = rho. So this means that our right-hand side needs to be kappa-weighted before we pass
    //       this into multigrid. We assume that the user has provided a source-term that comes in is already weighted,
    //       but that the old solution comes in unweighted.

    // Set up multigrid again because the diffusion coefficients might have changed underneath us.
    if (!m_hasMultigridSolver) {
      this->setupDiffusionSolver();
    }
    else {
      this->setMultigridSolverCoefficients();
    }

    // Make the right-hand side for the Euler equation. Since we are solving
    //
    //     kappa * phi^(k+1) - 0.5 * kappa*dt*L(phi^(k+1)) = kappa * phi^k + 0.5 * kappa*dt*L(phi^k) +
    //     kappa*dt*S^(k+1/2)
    //
    // we need to put the right-hand side somewhere. We use scratch for holding the right-hand side. Note that S^(k+1/2)
    // should come in weighted and the old solution come in unweighted.

    // First, put kappa*phi^k in scratch.
    DataOps::copy(scratch, a_oldPhi);
    DataOps::kappaScale(scratch, m_amr->getVofIterator(m_realm, m_phase));

    // Add the source term, which by assumption comes in weighted by the volume fraction.
    DataOps::incr(scratch, a_source, a_dt);

    // Compute kappa*L(phi^k) and add it to the scratch data holder.
    Scratch<EBAMRCellData> kappaLphi  = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                          m_phase,
                                                                          1,
                                                                          m_amr->getNumberOfGhostCells());
    Scratch<EBAMRCellData> phiScratch = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                           m_phase,
                                                                           1,
                                                                           m_amr->getNumberOfGhostCells());

    DataOps::copy(phiScratch, a_oldPhi);

    this->computeKappaLphi(kappaLphi, phiScratch);

    // After this we have scratch = kappa * phi^k + 0.5 * kappa*dt*L(phi^k) + kappa*dt*S^(k+1/2)
    DataOps::incr(scratch, kappaLphi, 0.5 * a_dt);

    // From the equation above, the alpha and beta-coefficients for the Helmholtz operator need to be 1 and -0.5*a_dt.
    // The kappas on the left-hand side in the above equation are absorbed into the Helmholtz operator so we don't need
    // to worry about those.
    this->resetAlphaAndBeta(1.0, -0.5 * a_dt);

    // Multigrid residual. The solver redefines it from the right-hand side and zeroes it before use.
    Scratch<EBAMRCellData> residual = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                         m_phase,
                                                                         m_nComp,
                                                                         m_amr->getNumberOfGhostCells());

    // Aliasing because Chombo did not always use smart pointers.
    Vector<LevelData<EBCellFAB>*> newPhi;
    Vector<LevelData<EBCellFAB>*> eulerRHS;
    Vector<LevelData<EBCellFAB>*> resid;
    Vector<LevelData<EBCellFAB>*> zer;

    m_amr->alias(newPhi, a_newPhi);
    m_amr->alias(eulerRHS, *scratch);
    m_amr->alias(resid, *residual);
    m_amr->alias(zer, *zero);

    // Figure out how far away we are form a "converged" solution.
    const Real zeroResid = m_multigridSolver->computeAMRResidual(zer, eulerRHS, finestLevel, coarsestLevel);

    // Set the convergence metric.
    m_multigridSolver->m_convergenceMetric = zeroResid;

    // Always from previous solution (warm start).
    DataOps::copy(a_newPhi, a_oldPhi);

    // Do the multigrid solve, trying the solver chain in order (e.g. 'gmg gmres'). Each attempt warm-starts from the
    // previous one (a_newPhi is updated in place). Begin at the policy's preferred index, which skips a
    // persistently-failing GMG while latched onto the fallback.
    // Snapshot the warm-start solution (the copy of the old state); a failed attempt reverts to it unless it reduced
    // the residual (see keepOrRestore).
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

      if (i > startIdx && m_krylovSettings.verbosity >= 1) {
        pout() << "CdrMultigrid - '" << EllipticSolverChain::solverTypeName(m_krylovSettings.solvers[i - 1])
               << "' did not converge; falling back to '" << EllipticSolverChain::solverTypeName(solverType) << "'"
               << endl;
      }

      if (solverType == EllipticSolverChain::SolverType::GMG) {
        m_multigridSolver->solveNoInitResid(newPhi, resid, eulerRHS, finestLevel, coarsestLevel, false);

        const int status = m_multigridSolver->m_exitStatus;

        converged    = (status == 1 || status == 8);
        gmgAttempted = true;
        gmgConverged = converged;
      }
      else {
        converged = m_krylov.solve(newPhi, eulerRHS, false, solverType, m_krylovSettings);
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
                                   "CdrMultigrid");
  }
  else {
    DataOps::copy(a_newPhi, a_oldPhi);
  }
}

void
CdrMultigrid::setupDiffusionSolver()
{
  CH_TIME("CdrMultigrid::setupDiffusionSolver()");
  if (m_verbosity > 5) {
    pout() << m_name + "::setupDiffusionSolver()" << endl;
  }

  // This is storage which is needed if we are doing an implicit diffusion solve. I know that not all
  // diffusion solves are implicit, but this is really the easiest way of
  if (m_isDiffusive) {
    m_amr->allocate(m_helmAcoef, m_realm, m_phase, m_nComp);

    DataOps::setValue(m_helmAcoef, 1.0);

    // This sets up the multigrid Helmholtz solver.
    this->setupHelmholtzFactory();
    this->setupMultigrid();

    m_hasMultigridSolver = true;
  }
}

void
CdrMultigrid::setupHelmholtzFactory()
{
  CH_TIME("CdrMultigrid::setupHelmholtzFactory()");
  if (m_verbosity > 5) {
    pout() << m_name + "::setupHelmholtzFactory()" << endl;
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
  auto domainBcFactory = RefCountedPtr<EBHelmholtzDomainBCFactory>(new EBHelmholtzNeumannDomainBCFactory(0.0));
  auto ebbcFactory     = RefCountedPtr<EBHelmholtzEBBCFactory>(new EBHelmholtzNeumannEBBCFactory(0.0));

  // Temp alpha and beta. Diffusion solvers will reset these later.
  const Real alpha = 1.0;
  const Real beta  = 1.0;

  // We need to have the Helmholtz A-coefficient=1 because we will end up solving equations like
  //
  //    phi^(k+1) - dt*Div(D*Grad(phi^(k+1)) = phi^k + dt*rho
  //
  // and in that case we have alpha * A = 1 and beta = -dt. EBHelmholtzOpFactory shouldn't be doing anything
  // with this data but diffusion solvers might change the alpha and beta under us. We set the A-coefficient to one.
  DataOps::setValue(m_helmAcoef, 1.0);

  // Set up the operator
  const Real relaxFactor = 1.0;

  m_helmholtzOpFactory = RefCountedPtr<EBHelmholtzOpFactory>(
    new EBHelmholtzOpFactory(Location::Cell::Center,
                             alpha,
                             beta,
                             m_amr->getProbLo(),
                             levelGrids,
                             m_amr->getValidCells(m_realm),
                             interpolator,
                             fluxReg,
                             coarAve,
                             m_amr->getRefinementRatios(),
                             m_amr->getDx(),
                             m_helmAcoef.getData(),
                             m_faceCenteredDiffusionCoefficient.getData(),
                             m_ebCenteredDiffusionCoefficient.getData(),
                             domainBcFactory,
                             ebbcFactory,
                             ghostPhi,
                             ghostRhs,
                             m_smoother,
                             relaxFactor,
                             m_chebyOrder,
                             m_chebyEigRatio,
                             m_rasInnerSweeps,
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
CdrMultigrid::setupMultigrid()
{
  CH_TIME("CdrMultigrid::setupMultigrid()");
  if (m_verbosity > 5) {
    pout() << m_name + "::setupMultigrid()" << endl;
  }

  // Select the bottom solver
  LinearSolver<LevelData<EBCellFAB>>* botsolver = nullptr;
  switch (m_bottomSolverType) {
  case BottomSolverType::Simple: {
    botsolver = &m_simpleSolver;

    break;
  }
  case BottomSolverType::BiCGStab: {
    botsolver = &m_bicgstab;

    break;
  }
  case BottomSolverType::GMRES: {
    botsolver = &m_gmres;

    m_gmres.m_verbosity = 0; // Shut up.

    break;
  }
  default: {
    MayDay::Error("CdrMultigrid::setupMultigrid() - logic bust in bottom solver setup");

    break;
  }
  }

  // Make m_multigridType into an int for multigrid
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
    MayDay::Error("CdrMultigrid::setupMultigrid() -- logic bust in multigrid type selection");

    break;
  }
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
  Scratch<EBAMRCellData> dummy1 = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                     m_phase,
                                                                     m_nComp,
                                                                     m_amr->getNumberOfGhostCells());
  Scratch<EBAMRCellData> dummy2 = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                     m_phase,
                                                                     m_nComp,
                                                                     m_amr->getNumberOfGhostCells());

  DataOps::setValue(dummy1, 0.0);
  DataOps::setValue(dummy2, 0.0);

  // Aliasing
  Vector<LevelData<EBCellFAB>*> phi;
  Vector<LevelData<EBCellFAB>*> rhs;

  m_amr->alias(phi, *dummy1);
  m_amr->alias(rhs, *dummy2);

  // Init solver. This instantiates all the operators in AMRMultiGrid so we can just call "solve"
  m_multigridSolver->init(phi, rhs, finestLevel, 0);

  // Define the outer-Krylov adapter if requested (reuses the just-initialised multigrid solver as preconditioner).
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
CdrMultigrid::computeDivJ(EBAMRCellData& a_divJ,
                          EBAMRCellData& a_phi,
                          const Real     a_extrapDt,
                          const Real     a_dt,
                          const bool     a_conservativeOnly,
                          const bool     a_ebFlux,
                          const bool     a_domainFlux)
{
  CH_TIME("CdrMultigrid::computeDivJ(EBAMRCellData, EBAMRCellData, Real, Real, bool, bool, bool)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeDivJ(EBAMRCellData, EBAMRCellData, Real, Real, bool, bool, bool)" << endl;
  }

  if (m_isMobile || m_isDiffusive) {
    Scratch<EBAMRFluxData> scratchFlux = m_amr->fetchScratch<EBAMRFluxData>(m_realm,
                                                                            m_phase,
                                                                            m_nComp,
                                                                            m_amr->getNumberOfGhostCells());

    // Fill ghost cells
    m_amr->interpGhostPwl(a_phi, m_realm, m_phase);

    // We will let scratchFlux hold the total flux = advection + diffusion fluxes
    DataOps::setValue(scratchFlux, 0.0);

    if (m_isMobile && !m_isDiffusive) {
      m_amr->interpGhostPwl(m_cellVelocity, m_realm, m_phase);

      // Face velocities and states are scratch for the advective flux below.
      Scratch<EBAMRFluxData> faceVelocity = m_amr->fetchScratch<EBAMRFluxData>(m_realm,
                                                                               m_phase,
                                                                               m_nComp,
                                                                               m_amr->getNumberOfGhostCells());
      Scratch<EBAMRFluxData> faceStates   = m_amr->fetchScratch<EBAMRFluxData>(m_realm,
                                                                             m_phase,
                                                                             m_nComp,
                                                                             m_amr->getNumberOfGhostCells());

      // Update face velocity and advect to faces.
      this->averageVelocityToFaces(faceVelocity, m_cellVelocity);
      this->advectToFaces(faceStates, a_phi, faceVelocity, a_extrapDt, a_dt);
      this->computeAdvectionFlux(scratchFlux, faceVelocity, faceStates, a_domainFlux);
    }
    else if (!m_isMobile && m_isDiffusive) {
      this->computeDiffusionFlux(scratchFlux, a_phi, a_domainFlux); // Domain flux needs to come in through here.
      DataOps::scale(scratchFlux, -1.0);
    }
    else if (m_isMobile && m_isDiffusive) { //
      m_amr->interpGhostPwl(m_cellVelocity, m_realm, m_phase);

      // Face velocities and states are scratch for the advective flux below.
      Scratch<EBAMRFluxData> faceVelocity = m_amr->fetchScratch<EBAMRFluxData>(m_realm,
                                                                               m_phase,
                                                                               m_nComp,
                                                                               m_amr->getNumberOfGhostCells());
      Scratch<EBAMRFluxData> faceStates   = m_amr->fetchScratch<EBAMRFluxData>(m_realm,
                                                                             m_phase,
                                                                             m_nComp,
                                                                             m_amr->getNumberOfGhostCells());

      this->averageVelocityToFaces(faceVelocity, m_cellVelocity);
      this->advectToFaces(faceStates, a_phi, faceVelocity, a_extrapDt, a_dt);

      this->computeAdvectionDiffusionFlux(scratchFlux,
                                          a_phi,
                                          faceStates,
                                          faceVelocity,
                                          m_faceCenteredDiffusionCoefficient,
                                          a_domainFlux);
    }

    // General divergence computation. Also inject charge. Domain fluxes came in above but eb fluxes come in here.
    // Without the stored EB flux, the EB faces get a zero flux.
    std::optional<Scratch<EBAMRIVData>> ebZero;

    if (!a_ebFlux) {
      ebZero.emplace(m_amr->fetchScratch<EBAMRIVData>(m_realm, m_phase, m_nComp, m_amr->getNumberOfGhostCells()));

      DataOps::setValue(**ebZero, 0.0);
    }

    const EBAMRIVData& ebflux = a_ebFlux ? m_ebFlux : **ebZero;
    this->computeDivG(a_divJ, scratchFlux, ebflux, a_phi, a_dt, a_conservativeOnly);
  }
  else {
    DataOps::setValue(a_divJ, 0.0);
  }
}

void
CdrMultigrid::computeDivF(EBAMRCellData& a_divF,
                          EBAMRCellData& a_phi,
                          const Real     a_extrapDt,
                          const Real     a_dt,
                          const bool     a_conservativeOnly,
                          const bool     a_ebFlux,
                          const bool     a_domainFlux)
{
  CH_TIME("CdrMultigrid::computeDivF(EBAMRCellData, EBAMRCellData, Real, Real, bool, bool, bool)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeDivF(EBAMRCellData, EBAMRCellData, Real, Real, bool, bool, bool)" << endl;
  }

  if (m_isMobile) {
    Scratch<EBAMRFluxData> scratchFlux = m_amr->fetchScratch<EBAMRFluxData>(m_realm,
                                                                            m_phase,
                                                                            m_nComp,
                                                                            m_amr->getNumberOfGhostCells());

    // Fill ghost cells
    m_amr->interpGhostPwl(a_phi, m_realm, m_phase);
    m_amr->interpGhostPwl(m_cellVelocity, m_realm, m_phase);

    // Cell-centered velocities become face-centered velocities. Both they and the face states are scratch for the
    // advective flux.
    Scratch<EBAMRFluxData> faceVelocity = m_amr->fetchScratch<EBAMRFluxData>(m_realm,
                                                                             m_phase,
                                                                             m_nComp,
                                                                             m_amr->getNumberOfGhostCells());
    Scratch<EBAMRFluxData> faceStates   = m_amr->fetchScratch<EBAMRFluxData>(m_realm,
                                                                           m_phase,
                                                                           m_nComp,
                                                                           m_amr->getNumberOfGhostCells());

    this->averageVelocityToFaces(faceVelocity, m_cellVelocity);

    // Face extrapolation to cell-centered faces.
    this->advectToFaces(faceStates, a_phi, faceVelocity, a_extrapDt, a_dt);

    // Compute face-centered fluxes
    this->computeAdvectionFlux(scratchFlux, faceVelocity, faceStates, a_domainFlux);

    // Without the stored EB flux, the EB faces get a zero flux.
    std::optional<Scratch<EBAMRIVData>> ebZero;

    if (!a_ebFlux) {
      ebZero.emplace(m_amr->fetchScratch<EBAMRIVData>(m_realm, m_phase, m_nComp, m_amr->getNumberOfGhostCells()));

      DataOps::setValue(**ebZero, 0.0);
    }

    const EBAMRIVData& ebflux = a_ebFlux ? m_ebFlux : **ebZero;

    // Compute div(F) -- this includes interpolation to centroids and redistribution.
    this->computeDivG(a_divF, scratchFlux, ebflux, a_phi, a_dt, a_conservativeOnly);
  }
  else {
    DataOps::setValue(a_divF, 0.0);
  }
}

void
CdrMultigrid::computeDivD(EBAMRCellData& a_divD,
                          EBAMRCellData& a_phi,
                          const Real     a_dt,
                          const bool     a_conservativeOnly,
                          const bool     a_ebFlux,
                          const bool     a_domainFlux)
{
  CH_TIME("CdrMultigrid::computeDivD(EBAMRCellData, EBAMRCellData, Real, bool, bool, bool)");
  if (m_verbosity > 5) {
    pout() << m_name + "::computeDivD(EBAMRCellData, EBAMRCellData, Real, bool, bool, bool)" << endl;
  }

  if (m_isDiffusive) {
    Scratch<EBAMRFluxData> scratchFlux = m_amr->fetchScratch<EBAMRFluxData>(m_realm,
                                                                            m_phase,
                                                                            m_nComp,
                                                                            m_amr->getNumberOfGhostCells());

    // Fill ghost cells
    m_amr->interpGhostPwl(a_phi, m_realm, m_phase);

    this->computeDiffusionFlux(scratchFlux, a_phi, a_domainFlux); // Compute the face-centered diffusion flux

    // Without the stored EB flux, the EB faces get a zero flux.
    std::optional<Scratch<EBAMRIVData>> ebZero;

    if (!a_ebFlux) {
      ebZero.emplace(m_amr->fetchScratch<EBAMRIVData>(m_realm, m_phase, m_nComp, m_amr->getNumberOfGhostCells()));

      DataOps::setValue(**ebZero, 0.0);
    }

    const EBAMRIVData& ebflux = a_ebFlux ? m_ebFlux : **ebZero;
    // The update is phi + a_dt*div(D*grad(phi)) = phi - (-a_dt)*div(D*grad(phi)), so the update time step that the
    // stabilization sees is -a_dt.
    this->computeDivG(a_divD, scratchFlux, ebflux, a_phi, -a_dt, a_conservativeOnly);

    m_amr->conservativeAverage(a_divD, m_realm, m_phase);
    m_amr->interpGhost(a_divD, m_realm, m_phase);
  }
  else {
    DataOps::setValue(a_divD, 0.0);
  }
}

void
CdrMultigrid::addMultigridOptions(Options& a_table)
{
  EllipticSolverChain::addOptions(a_table, "", {"bicgstab", "gmres"}, 1);

  a_table
    .add<int>("gmg_verbosity",
              "How much the diffusion solvers write to pout. Above 0 writes the multigrid residuals and a line per "
              "Krylov solve, 4 or more the Krylov residual histories")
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
               "Multigrid stops when the residual is this fraction of the residual of a zero solution. Only used when "
               "solver contains 'gmg'; the Krylov tolerance is krylov_eps")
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
              "cells. Smaller values give more multigrid levels and a cheaper bottom solve")
    .defaultValue(16)
    .minimum(2)
    .tokens("gmg_bottom_solver",
            "Solver on the coarsest multigrid level: ['simple', N] runs N smoother sweeps, and ['bicgstab'] or "
            "['gmres'] run a Krylov solver")
    .defaultValue(Case::Json::array({"simple", 16}))
    .atRegrid()
    .add<std::string>("gmg_cycle", "Multigrid cycle: 'vcycle', or 'wcycle', which does more work on coarse levels")
    .defaultValue(std::string("vcycle"))
    .choices({"vcycle", "wcycle"})
    .atRegrid()
    .tokens("gmg_smoother",
            "Multigrid smoother: ['jacobi'], ['red_black'] or ['multi_color'] Gauss-Seidel, ['chebyshev', order, "
            "eigenvalue ratio], or ['ras', inner sweeps] (restricted additive Schwarz)")
    .defaultValue(Case::Json::array({"red_black"}))
    .atRegrid()
    .add<std::string>(
      "gmg_coarse_fine_fluxes",
      "How the coarse-side fluxes on refinement boundaries are found: 'reflux' corrects the coarse flux "
      "afterwards, and 'coarsen' averages the fine fluxes. The two give the same result")
    .defaultValue(std::string("reflux"))
    .choices({"reflux", "coarsen"})
    .atRegrid()
    .advanced();
}

void
CdrMultigrid::parseMultigridSettings()
{
  CH_TIME("CdrMultigrid::parseMultigridSettings()");
  if (m_verbosity > 5) {
    pout() << m_name + "::parseMultigridSettings()" << endl;
  }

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
  m_multigridRefluxFree    = (this->option<std::string>("gmg_coarse_fine_fluxes") == "coarsen");

  // Fetch the desired bottom solver from the input script. We look for things like CdrMultigrid.gmg_bottom_solver =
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
        "CdrMultigrid::parseMultigridSettings - logic bust, you've specified one parameter and I expected either 'bicgstab' or 'gmres'");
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
        "CdrMultigrid::parseMultigridSettings - logic bust, you've specified two parameters and I expected 'simple <number>'");
    }
  }
  else {
    MayDay::Error(
      "CdrMultigrid::parseMultigridSettings - logic bust in bottom solver. You must specify ' = bicgstab', ' = gmres', or ' = simple <number>'");
  }

  // Relaxation type. The Chebyshev smoother takes two extra arguments,
  // i.e. 'gmg_smoother = chebyshev <order> <eig_ratio>', and the restricted additive Schwarz smoother takes one,
  // i.e. 'gmg_smoother = ras <inner_sweeps>'.
  m_chebyOrder     = 3;
  m_chebyEigRatio  = 4.0;
  m_rasInnerSweeps = 2;

  const Case::Json smoother = this->option<Case::Json>("gmg_smoother");

  str = Options::token<std::string>(smoother, 0, "gmg_smoother");
  if (str == "jacobi") {
    m_smoother = EBHelmholtzOp::Smoother::PointJacobi;
  }
  else if (str == "red_black") {
    m_smoother = EBHelmholtzOp::Smoother::GauSaiRedBlack;
  }
  else if (str == "multi_color") {
    m_smoother = EBHelmholtzOp::Smoother::GauSaiMultiColor;
  }
  else if (str == "chebyshev") {
    m_smoother = EBHelmholtzOp::Smoother::Chebyshev;

    if (smoother.size() != 3) {
      MayDay::Error(
        "CdrMultigrid::parseMultigridSettings - the Chebyshev smoother requires 'gmg_smoother = chebyshev <order> <eig_ratio>'");
    }

    m_chebyOrder    = Options::token<int>(smoother, 1, "gmg_smoother");
    m_chebyEigRatio = Options::token<Real>(smoother, 2, "gmg_smoother");
  }
  else if (str == "ras") {
    m_smoother = EBHelmholtzOp::Smoother::RestrictedAdditiveSchwarz;

    if (smoother.size() != 2) {
      MayDay::Error(
        "CdrMultigrid::parseMultigridSettings - the restricted additive Schwarz smoother requires 'gmg_smoother = ras <inner_sweeps>'");
    }

    m_rasInnerSweeps = Options::token<int>(smoother, 1, "gmg_smoother");
  }
  else {
    MayDay::Error("CdrMultigrid::parseMultigridSettings - unknown relaxation method requested");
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
    MayDay::Error("CdrMultigrid::parseMultigridSettings - unknown cycle type requested. Use 'vcycle' or 'wcycle'.");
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
    MayDay::Error("CdrMultigrid::parseMultigridSettings - 'solver' must list at least one of 'gmg', 'gmres', "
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

#include <CD_NamespaceFooter.H>
