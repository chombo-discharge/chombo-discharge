/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_FieldSolverAMG.cpp
 * @brief  Implementation of CD_FieldSolverAMG.H
 * @author Robert Marskar
 */

#ifdef CH_USE_PETSC

// Std includes
#include <algorithm>
#include <string>
#include <vector>

// Chombo includes
#include <CH_Timer.H>

// Our includes
#include <CD_FieldSolverAMG.H>
#include <CD_FieldSolverMG.H>
#include <CD_PetscHelmholtzElectrostaticDomainBC.H>
#include <CD_PetscHelmholtzElectrostaticEBBC.H>
#include <CD_PetscHelmholtzNaturalJumpBC.H>
#include <CD_PetscHelmholtzSaturationChargeJumpBC.H>
#include <CD_DataOps.H>
#include <CD_Units.H>
#include <CD_NamespaceHeader.H>

constexpr Real FieldSolverAMG::m_alpha;
constexpr Real FieldSolverAMG::m_beta;

FieldSolverAMG::FieldSolverAMG()
  : m_isSolverSetup(false),
    m_ksp(nullptr),
    m_petscVerbosity(-1),
    m_monitorZeroResidNorm(0.0),
    m_monitorFirstNorm(0.0),
    m_monitorPreviousNorm(0.0)
{
  CH_TIME("FieldSolverAMG::FieldSolverAMG()");

  m_className    = "FieldSolverAMG";
  m_optionsTable = &FieldSolverAMG::options();
}

const Options&
FieldSolverAMG::options()
{
  static const Options table = []() {
    Options ret = FieldSolver::baseOptions("FieldSolverAMG");

    FieldSolverMG::addAlgebraicMultigridOptions(ret);

    ret
      .add<int>("eb_order",
                "Highest order of the least-squares fit for the gradient on electrodes and dielectric surfaces")
      .defaultValue(1)
      .minimum(1)
      .add<int>("eb_weight",
                "Distance weighting of that fit: points are weighted by distance to the power -weight, and 0 weights "
                "them all equally")
      .defaultValue(2)
      .minimum(0);

    return ret;
  }();

  return table;
}

FieldSolverAMG::~FieldSolverAMG()
{
  CH_TIME("FieldSolverAMG::~FieldSolverAMG()");

  // A solver that outlives ChomboDischarge::finalize is destroyed after PETSc has released its objects, which must
  // then not be destroyed again.
  if (!PetscFinalizeCalled) {
    this->destroySolver();
  }
}

void
FieldSolverAMG::parseOptions()
{
  CH_TIME("FieldSolverAMG::parseOptions()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverAMG::parseOptions()" << endl;
  }

  this->readCaseBlock();
  this->parseVerbosity();
  this->parseDomainBc();
  this->parseVoltage();
  this->parsePlotVariables();
  this->parseSolverSettings();
  this->parseStencilSettings();
  this->parseRegridSlopes();
}

void
FieldSolverAMG::parseRuntimeOptions()
{
  CH_TIME("FieldSolverAMG::parseRuntimeOptions()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverAMG::parseRuntimeOptions()" << endl;
  }

  this->readCaseBlock();
  this->parseVerbosity();
  this->parsePlotVariables();
  this->parseRegridSlopes();
  this->parseFillElectrodePotential();

  m_kappaSource = this->option<bool>("kappa_source");
}

void
FieldSolverAMG::parseSolverSettings()
{
  CH_TIME("FieldSolverAMG::parseSolverSettings()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverAMG::parseSolverSettings()" << endl;
  }
  // The outer Krylov solver is any PETSc KSP type (checked by PETSc in setupSolver), with 'bicgstab' accepted for
  // PETSc's 'bcgs'.
  m_kspType = this->option<std::string>("ksp_type");

  if (m_kspType == "bicgstab") {
    m_kspType = KSPBCGS;
  }

  m_kspGmresRestart = this->option<int>("ksp_gmres_restart");
  m_pcType          = this->option<std::string>("pc_type");

  // The smoother on each level of a multigrid preconditioner (e.g. gamg): its KSP and PC types, and the number of
  // smoothing steps.
  m_amgSmootherKsp = this->option<std::string>("amg_smoother_ksp");
  m_amgSmootherPc  = this->option<std::string>("amg_smoother_pc");
  m_amgSmootherIts = this->option<int>("amg_smoother_its");

  // GAMG's coarsening: the graph threshold below which weak connections are dropped, and the number of levels that
  // are coarsened aggressively. Other preconditioners ignore them.
  m_gamgThreshold            = this->option<Real>("gamg_threshold");
  m_gamgAggressiveCoarsening = this->option<int>("gamg_aggressive_coarsening");
  m_kspRtol                  = this->option<Real>("ksp_rtol");
  m_kspAtol                  = this->option<Real>("ksp_atol");
  m_kspMaxIter               = this->option<int>("ksp_max_iter");
  m_petscVerbosity           = this->option<int>("petsc_verbosity");
  m_kappaSource              = this->option<bool>("kappa_source");

  std::string jumpBc;

  jumpBc = this->option<std::string>("jump_bc");

  if (jumpBc == "natural") {
    m_jumpBcType = JumpBCType::Natural;
  }
  else if (jumpBc == "saturation_charge") {
    m_jumpBcType = JumpBCType::SaturationCharge;
  }
  else {
    MayDay::Abort("FieldSolverAMG::parseSolverSettings -- 'jump_bc' must be 'natural' or 'saturation_charge'");
  }
}

void
FieldSolverAMG::parseStencilSettings()
{
  CH_TIME("FieldSolverAMG::parseStencilSettings()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverAMG::parseStencilSettings()" << endl;
  }
  // EB face stencils, for the electrodes and the interface between the gas and the dielectrics.
  m_ebOrder  = this->option<int>("eb_order");
  m_ebWeight = this->option<int>("eb_weight");
}

bool
FieldSolverAMG::solve(MFAMRCellData&       a_potential,
                      const MFAMRCellData& a_rho,
                      const EBAMRIVData&   a_sigma,
                      const bool           a_zeroPhi)
{
  CH_TIME("FieldSolverAMG::solve(MFAMRCellData, MFAMRCellData, EBAMRIVData, bool)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverAMG::solve(MFAMRCellData, MFAMRCellData, EBAMRIVData, bool)" << endl;
  }

  CH_assert(a_potential[0]->nComp() == 1);
  CH_assert(a_rho[0]->nComp() == 1);

  if (!m_isSolverSetup) {
    this->setupSolver();
  }

  const RefCountedPtr<PetscGrid>& petscGrid = m_amr->getPetscGrid(m_realm);

  // Right-hand side rho/eps0, with the boundary data parts of the domain, electrode and interface fluxes moved into
  // it. The surface charge enters through the interface fluxes.
  Scratch<MFAMRCellData> rhoByEps0 = m_amr->fetchScratch<MFAMRCellData>(m_realm,
                                                                        m_nComp,
                                                                        m_amr->getNumberOfGhostCells());
  DataOps::copy(rhoByEps0, a_rho);
  DataOps::scale(rhoByEps0, 1.0 / Units::eps0);

  // The operator rows are kappa-weighted, so the right-hand side must be too. As in FieldSolverGMG, the space charge
  // is either kappa-weighted already or weighted here.
  if (m_kappaSource) {
    DataOps::kappaScale(rhoByEps0,
                        m_amr->getVofIterator(m_realm, phase::gas),
                        m_amr->getVofIterator(m_realm, phase::solid));
  }

  Vec b;
  Vec x;

  petscGrid->create(b);
  petscGrid->create(x);

  // The jump condition is eps_0 * D_0 + eps_1 * D_1 = sigma/eps0, as in FieldSolverGMG.
  Scratch<EBAMRIVData> sigmaByEps0 = m_amr->fetchScratch<EBAMRIVData>(m_realm,
                                                                      phase::gas,
                                                                      m_nComp,
                                                                      m_amr->getNumberOfGhostCells());
  DataOps::copy(sigmaByEps0, a_sigma);
  DataOps::scale(sigmaByEps0, 1.0 / Units::eps0, m_amr->getVofIterator(m_realm, phase::gas));

  petscGrid->putChomboInPetsc(b, rhoByEps0);
  m_petscOp->addBoundaryConditionsToRHS(b, sigmaByEps0);

  // The matrix rows are weighted per cell (PetscHelmholtzOp::getRowWeight), and the right-hand side must be too. The
  // unweighted norm of b is kept for reporting the residual as it was before the weighting.
  PetscReal zeroResidNormUnweighted;

  PetscCallAbort(Chombo_MPI::comm, VecNorm(b, NORM_2, &zeroResidNormUnweighted));

  m_petscOp->scaleRows(b, false);

  if (a_zeroPhi) {
    petscGrid->setValue(x, 0.0);
  }
  else {
    petscGrid->putChomboInPetsc(x, a_potential);
  }

  // Residual r = b - A*x. As in FieldSolverGMG's Krylov solvers, the residual is reported in the 2-norm and relative
  // to the zero-residual b - A*0 = b, which does not depend on the initial guess. This is the true residual of the
  // matrix, not the (possibly preconditioned) residual that the KSP tests convergence on.
  PetscReal zeroResidNorm;

  PetscCallAbort(Chombo_MPI::comm, VecNorm(b, NORM_2, &zeroResidNorm));

  m_monitorZeroResidNorm = zeroResidNorm;

  PetscCallAbort(Chombo_MPI::comm, KSPSetInitialGuessNonzero(m_ksp, a_zeroPhi ? PETSC_FALSE : PETSC_TRUE));
  PetscCallAbort(Chombo_MPI::comm, KSPSolve(m_ksp, b, x));

  KSPConvergedReason reason;
  PetscInt           numIter;

  PetscCallAbort(Chombo_MPI::comm, KSPGetConvergedReason(m_ksp, &reason));
  PetscCallAbort(Chombo_MPI::comm, KSPGetIterationNumber(m_ksp, &numIter));

  const bool converged = (reason > 0);

  // The true residual is only reported.
  if (m_verbosity > 1) {
    Vec       r;
    PetscReal residNorm;
    PetscReal residNormUnweighted;

    petscGrid->create(r);

    PetscCallAbort(Chombo_MPI::comm, MatResidual(m_petscOp->getMatrix(), b, x, r));
    PetscCallAbort(Chombo_MPI::comm, VecNorm(r, NORM_2, &residNorm));

    // Remove the row weights, so that the residual is that of the unweighted divergence.
    m_petscOp->scaleRows(r, true);

    PetscCallAbort(Chombo_MPI::comm, VecNorm(r, NORM_2, &residNormUnweighted));

    petscGrid->destroy(r);

    KSPType kspType;

    PetscCallAbort(Chombo_MPI::comm, KSPGetType(m_ksp, &kspType));

    const Real relResid           = (zeroResidNorm > 0.0) ? residNorm / zeroResidNorm : residNorm;
    const Real relResidUnweighted = (zeroResidNormUnweighted > 0.0) ? residNormUnweighted / zeroResidNormUnweighted
                                                                    : residNormUnweighted;

    pout() << "FieldSolverAMG - " << kspType << (converged ? " converged" : " did NOT converge")
           << " (rel.res = " << relResid << ", unweighted rel.res = " << relResidUnweighted << ", |r| = " << residNorm
           << ", |r_zero| = " << zeroResidNorm << ", iters = " << numIter
           << ", reason = " << KSPConvergedReasons[reason] << ")" << endl;
  }

  // The solver and the preconditioner, e.g. the levels of the algebraic multigrid hierarchy. PETSc writes this to
  // standard output.
  if (m_petscVerbosity >= 3) {
    PetscCallAbort(Chombo_MPI::comm, KSPView(m_ksp, PETSC_VIEWER_STDOUT_(Chombo_MPI::comm)));
  }

  // Closures whose jump data is an output (saturation charge) compute it from the solution and keep it.
  m_petscJumpBc->updateJumpData(x, m_solverPermEB);

  petscGrid->putPetscInChombo(a_potential, x);

  petscGrid->destroy(b);
  petscGrid->destroy(x);

  // Coarsen and update ghost cells before computing the field, as FieldSolverGMG does.
  m_amr->conservativeAverage(a_potential, m_realm);
  m_amr->interpGhostPwl(a_potential, m_realm);

  this->computeElectricField(m_electricField, a_potential);

  // With the saturation charge the surface charge density is an output of the solve, which FieldSolverGMG also copies
  // into m_sigma.
  if (m_jumpBcType == JumpBCType::SaturationCharge) {
    const auto& jumpBc = static_cast<const PetscHelmholtzSaturationChargeJumpBC&>(*m_petscJumpBc);

    DataOps::copy(m_sigma, jumpBc.getSigma());
    DataOps::scale(m_sigma, Units::eps0, m_amr->getVofIterator(m_realm, phase::gas));

    m_amr->conservativeAverage(m_sigma, m_realm, phase::gas);
  }

  return converged;
}

void
FieldSolverAMG::setupSolver()
{
  CH_TIME("FieldSolverAMG::setupSolver()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverAMG::setupSolver()" << endl;
  }

  this->destroySolver();

  auto domainBc = RefCountedPtr<PetscHelmholtzDomainBC>(new PetscHelmholtzElectrostaticDomainBC(m_domainBc));

  // Electrode and interface conditions. One order and one weight apply to all EB face stencils.
  m_petscEbBc = RefCountedPtr<PetscHelmholtzEBBC>(new PetscHelmholtzElectrostaticEBBC(m_ebBc));

  switch (m_jumpBcType) {
  case JumpBCType::Natural: {
    m_petscJumpBc = RefCountedPtr<PetscHelmholtzJumpBC>(new PetscHelmholtzNaturalJumpBC());

    break;
  }
  case JumpBCType::SaturationCharge: {
    m_petscJumpBc = RefCountedPtr<PetscHelmholtzJumpBC>(new PetscHelmholtzSaturationChargeJumpBC(phase::gas));

    break;
  }
  default: {
    MayDay::Abort("FieldSolverAMG::setupSolver -- logic bust");

    break;
  }
  }

  m_petscEbBc->setOrder(m_ebOrder);
  m_petscEbBc->setWeight(m_ebWeight);
  m_petscJumpBc->setOrder(m_ebOrder);
  m_petscJumpBc->setWeight(m_ebWeight);

  // The coarse-fine interpolators of both phases on each level, in the phase order of the PetscGrid.
  const RefCountedPtr<EBIndexSpace>& ebisGas = m_multifluidIndexSpace->getEBIndexSpace(phase::gas);
  const RefCountedPtr<EBIndexSpace>& ebisSol = m_multifluidIndexSpace->getEBIndexSpace(phase::solid);

  const int finestLevel = m_amr->getFinestLevel();
  const int numPhases   = m_multifluidIndexSpace->numPhases();

  Vector<MFMultigridInterpolator> interpolators(1 + finestLevel);

  for (int lvl = 0; lvl <= finestLevel; lvl++) {
    Vector<RefCountedPtr<EBMultigridInterpolator>> interpPhases(numPhases);

    if (!(ebisGas.isNull())) {
      interpPhases[phase::gas] = m_amr->getMultigridInterpolator(m_realm, phase::gas)[lvl];
    }
    if (!(ebisSol.isNull())) {
      interpPhases[phase::solid] = m_amr->getMultigridInterpolator(m_realm, phase::solid)[lvl];
    }

    interpolators[lvl].define(interpPhases);
  }

  m_petscOp = RefCountedPtr<PetscHelmholtzOp>(new PetscHelmholtzOp());
  m_petscOp->define(m_amr->getPetscGrid(m_realm),
                    interpolators,
                    domainBc,
                    m_petscEbBc,
                    m_petscJumpBc,
                    m_permittivityCell,
                    m_permittivityFace,
                    m_permittivityEB,
                    m_amr->getProbLo(),
                    m_amr->getDx(),
                    m_alpha,
                    m_beta);

  // Cut cells whose least-squares fits were all rejected have no flux through their EB face, and their potential
  // floats. The electrode and the interface conditions compute the stencils of the same cells, so one count covers
  // both.
  const long long numWithoutStencil = m_petscEbBc->getNumCellsWithoutStencil();

  if (numWithoutStencil > 0 && m_verbosity > 0) {
    pout() << "FieldSolverAMG::setupSolver -- " << numWithoutStencil
           << " cut cells (counted per phase) have no EB stencil, and no flux through their EB face" << endl;
  }

  // The settings from the input file are the defaults. They can be overridden with PETSc options that carry the prefix
  // 'fieldsolveramg_', given through the PETSC_OPTIONS environment variable (or, for options without a value, on the
  // command line), e.g. -fieldsolveramg_ksp_monitor.
  PC pc;

  PetscCallAbort(Chombo_MPI::comm, KSPCreate(Chombo_MPI::comm, &m_ksp));

  // The prefix is set first, since the solvers of the fields of a field split take theirs from it when they are
  // created.
  PetscCallAbort(Chombo_MPI::comm, KSPSetOptionsPrefix(m_ksp, "fieldsolveramg_"));
  PetscCallAbort(Chombo_MPI::comm, KSPSetOperators(m_ksp, m_petscOp->getMatrix(), m_petscOp->getMatrix()));
  PetscCallAbort(Chombo_MPI::comm, KSPSetType(m_ksp, m_kspType.c_str()));
  PetscCallAbort(Chombo_MPI::comm, KSPGetPC(m_ksp, &pc));

  // The level smoothers of a multigrid preconditioner, and the solvers of the fields of a field split, are only created
  // when the preconditioner is set up, so their settings go into the options database, where they are picked up from.
  // They are written on every setup, so that a change of the input options takes effect, except where the user gave the
  // option to PETSc (PETSC_OPTIONS or the command line), which is recorded before this class first writes it. All
  // FieldSolverAMG instances share the 'fieldsolveramg_' prefix, and the smoothers read the options when the
  // preconditioner is set up, at the first solve. So with two instances whose amg_smoother_* or gamg_* inputs differ,
  // the last setupSolver before a solve decides: last writer wins. With identical inputs, the normal case, this does
  // not matter. Preconditioners that are not multigrid ignore the amg_smoother_* and gamg_* settings.
  static const std::vector<std::string> userOptions = []() -> std::vector<std::string> {
    std::vector<std::string> ret;

    for (const std::string prefix :
         {"-fieldsolveramg_", "-fieldsolveramg_fieldsplit_gas_", "-fieldsolveramg_fieldsplit_solid_"}) {
      for (const std::string option : {"mg_levels_ksp_type",
                                       "mg_levels_pc_type",
                                       "mg_levels_ksp_max_it",
                                       "pc_gamg_threshold",
                                       "pc_gamg_aggressive_coarsening",
                                       "ksp_type",
                                       "pc_type"}) {
        PetscBool isSet = PETSC_FALSE;

        PetscCallAbort(Chombo_MPI::comm, PetscOptionsHasName(nullptr, nullptr, (prefix + option).c_str(), &isSet));

        if (isSet == PETSC_TRUE) {
          ret.push_back(prefix + option);
        }
      }
    }

    return ret;
  }();

  auto isUserOption = [](const std::string& a_name) -> bool {
    return std::find(userOptions.begin(), userOptions.end(), a_name) != userOptions.end();
  };

  auto setDefaultOption = [&isUserOption](const std::string& a_name, const std::string& a_value) -> void {
    if (!isUserOption(a_name)) {
      PetscCallAbort(Chombo_MPI::comm, PetscOptionsSetValue(nullptr, a_name.c_str(), a_value.c_str()));
    }
  };

  // With the saturation charge, the gas side of the interface has no flux, so no gas row depends on a solid row. An
  // algebraic multigrid hierarchy over the whole matrix forms coarse unknowns across the interface, and does not
  // converge. The preconditioner is then a field split with one field per phase, with the preconditioner from the input
  // file (pc_type) on each field. The fields are solved one after the other, gas first, which is exact for this block
  // lower-triangular matrix. The natural jump couples the phases both ways, and the preconditioner from the input file
  // is applied to the whole matrix. So is it with a single phase, which has no interface, and where the user gave
  // -fieldsolveramg_pc_type to PETSc, which replaces the field split.
  const RefCountedPtr<PetscGrid>& petscGrid = m_amr->getPetscGrid(m_realm);

  const bool splitPhases = (m_jumpBcType == JumpBCType::SaturationCharge) && (petscGrid->getNumPhases() == 2) &&
                           !isUserOption("-fieldsolveramg_pc_type");

  // Option prefixes of the preconditioner from the input file: the whole matrix, or each field.
  std::vector<std::string> pcPrefixes;

  if (splitPhases) {
    const char* fieldNames[2] = {"gas", "solid"};

    PetscCallAbort(Chombo_MPI::comm, PCSetType(pc, PCFIELDSPLIT));
    PetscCallAbort(Chombo_MPI::comm, PCFieldSplitSetType(pc, PC_COMPOSITE_MULTIPLICATIVE));

    for (int iphase = 0; iphase < 2; iphase++) {
      const Vector<PetscInt> rows = petscGrid->getLocalRows(iphase);

      IS rowSet;

      PetscCallAbort(
        Chombo_MPI::comm,
        ISCreateGeneral(Chombo_MPI::comm, rows.size(), rows.constStdVector().data(), PETSC_COPY_VALUES, &rowSet));
      PetscCallAbort(Chombo_MPI::comm, PCFieldSplitSetIS(pc, fieldNames[iphase], rowSet));
      PetscCallAbort(Chombo_MPI::comm, ISDestroy(&rowSet));

      pcPrefixes.push_back(std::string("-fieldsolveramg_fieldsplit_") + fieldNames[iphase] + "_");
    }
  }
  else {
    PetscCallAbort(Chombo_MPI::comm, PCSetType(pc, m_pcType.c_str()));

    pcPrefixes.push_back("-fieldsolveramg_");
  }

  // Keep PETSc's divergence tolerance. PETSC_DEFAULT is deprecated for this from PETSc 3.22, which has PETSC_CURRENT.
#if PETSC_VERSION_GE(3, 22, 0)
  constexpr PetscReal keepDivergenceTol = PETSC_CURRENT;
#else
  constexpr PetscReal keepDivergenceTol = PETSC_DEFAULT;
#endif

  PetscCallAbort(Chombo_MPI::comm, KSPSetTolerances(m_ksp, m_kspRtol, m_kspAtol, keepDivergenceTol, m_kspMaxIter));

  // No effect unless the KSP is GMRES or FGMRES.
  PetscCallAbort(Chombo_MPI::comm, KSPGMRESSetRestart(m_ksp, m_kspGmresRestart));

  for (const std::string& prefix : pcPrefixes) {
    setDefaultOption(prefix + "mg_levels_ksp_type", m_amgSmootherKsp);
    setDefaultOption(prefix + "mg_levels_pc_type", m_amgSmootherPc);
    setDefaultOption(prefix + "mg_levels_ksp_max_it", std::to_string(m_amgSmootherIts));
    setDefaultOption(prefix + "pc_gamg_threshold", std::to_string(m_gamgThreshold));
    setDefaultOption(prefix + "pc_gamg_aggressive_coarsening", std::to_string(m_gamgAggressiveCoarsening));

    // Each field is solved by one application of its preconditioner.
    if (splitPhases) {
      setDefaultOption(prefix + "ksp_type", "preonly");
      setDefaultOption(prefix + "pc_type", m_pcType);
    }
  }

  PetscCallAbort(Chombo_MPI::comm, KSPSetFromOptions(m_ksp));

  if (m_petscVerbosity >= 1) {
    PetscCallAbort(Chombo_MPI::comm, KSPMonitorSet(m_ksp, FieldSolverAMG::monitorResidual, this, nullptr));
  }

  m_solverPermEB  = m_permittivityEB;
  m_isSolverSetup = true;
}

PetscErrorCode
FieldSolverAMG::monitorResidual(KSP a_ksp, PetscInt a_iteration, PetscReal a_residualNorm, void* a_context)
{
  CH_TIME("FieldSolverAMG::monitorResidual");

  FieldSolverAMG* solver = static_cast<FieldSolverAMG*>(a_context);

  if (a_iteration == 0) {
    solver->m_monitorFirstNorm    = a_residualNorm;
    solver->m_monitorPreviousNorm = a_residualNorm;
  }

  const Real scale = (solver->m_monitorFirstNorm > 0.0) ? solver->m_monitorFirstNorm : 1.0;

  pout() << "      FieldSolverAMG:: iteration = " << a_iteration << ", rel. residual = " << a_residualNorm / scale;

  if (a_iteration > 0) {
    pout() << ", rate = " << ((a_residualNorm > 0.0) ? solver->m_monitorPreviousNorm / a_residualNorm : 0.0);
  }

  // The true residual is built from the current solution, which for GMRES costs a solution update and a matrix-vector
  // product.
  if (solver->m_petscVerbosity >= 2) {
    Vec       residual = nullptr;
    PetscReal trueNorm;

    PetscCall(KSPBuildResidual(a_ksp, nullptr, nullptr, &residual));
    PetscCall(VecNorm(residual, NORM_2, &trueNorm));
    PetscCall(VecDestroy(&residual));

    const Real zeroResid = solver->m_monitorZeroResidNorm;

    pout() << ", true rel. residual = " << ((zeroResid > 0.0) ? trueNorm / zeroResid : trueNorm);
  }

  pout() << endl;

  solver->m_monitorPreviousNorm = a_residualNorm;

  return PETSC_SUCCESS;
}

void
FieldSolverAMG::destroySolver()
{
  CH_TIME("FieldSolverAMG::destroySolver()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverAMG::destroySolver()" << endl;
  }

  if (m_ksp != nullptr) {
    PetscCallAbort(Chombo_MPI::comm, KSPDestroy(&m_ksp));
  }

  if (!m_petscOp.isNull()) {
    m_petscOp->clear();
  }

  m_petscOp       = RefCountedPtr<PetscHelmholtzOp>();
  m_petscEbBc     = RefCountedPtr<PetscHelmholtzEBBC>();
  m_petscJumpBc   = RefCountedPtr<PetscHelmholtzJumpBC>();
  m_isSolverSetup = false;
}

void
FieldSolverAMG::setSolverPermittivities(const MFAMRCellData& a_permittivityCell,
                                        const MFAMRFluxData& a_permittivityFace,
                                        const MFAMRIVData&   a_permittivityEB)
{
  CH_TIME("FieldSolverAMG::setSolverPermittivities()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverAMG::setSolverPermittivities()" << endl;
  }

  // As in FieldSolverGMG, the solver must be set up first; the coefficients then replace the ones it was set up with
  // until the next setup (e.g. after a regrid). The matrix is refilled with the same sparsity pattern, which depends on
  // the geometry only, and handing it to the KSP again makes PETSc rebuild the preconditioner at the next solve.
  if (!m_isSolverSetup) {
    MayDay::Error("FieldSolverAMG::setSolverPermittivities -- must set up solver first!");
  }

  m_petscOp->setCoefficients(a_permittivityCell, a_permittivityFace, a_permittivityEB);
  m_petscOp->fillMatrix();

  m_solverPermEB = a_permittivityEB;

  PetscCallAbort(Chombo_MPI::comm, KSPSetOperators(m_ksp, m_petscOp->getMatrix(), m_petscOp->getMatrix()));
}

void
FieldSolverAMG::regrid(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel)
{
  CH_TIME("FieldSolverAMG::regrid(int, int, int)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverAMG::regrid(int, int, int)" << endl;
  }

  FieldSolver::regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);

  this->invalidateSolver();
}

void
FieldSolverAMG::invalidateSolver()
{
  CH_TIME("FieldSolverAMG::invalidateSolver()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverAMG::invalidateSolver()" << endl;
  }

  this->destroySolver();
}

void
FieldSolverAMG::registerOperators()
{
  CH_TIME("FieldSolverAMG::registerOperators()");
  if (m_verbosity > 5) {
    pout() << "FieldSolverAMG::registerOperators()" << endl;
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
  m_amr->registerOperator(s_eb_multigrid, m_realm, phase::gas);
  m_amr->registerOperator(s_eb_multigrid, m_realm, phase::solid);
}

void
FieldSolverAMG::computeElectricField(MFAMRCellData& a_electricField, const MFAMRCellData& a_potential) const
{
  CH_TIME("FieldSolverAMG::computeElectricField(MFAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverAMG::computeElectricField(MFAMRCellData)" << endl;
  }

  CH_assert(a_electricField[0]->nComp() == SpaceDim);
  CH_assert(a_potential[0]->nComp() == 1);

  // As in FieldSolverGMG: fill ghost cells with the multigrid interpolator, which is consistent with the
  // discretization, then compute the gradient.
  Scratch<MFAMRCellData> scratch = m_amr->fetchScratch<MFAMRCellData>(m_realm, m_nComp, m_amr->getNumberOfGhostCells());
  m_amr->copyData(*scratch, a_potential);
  m_amr->interpGhostMG(scratch, m_realm);

  m_amr->computeGradient(a_electricField, scratch, m_realm);
  DataOps::scale(a_electricField, -1.0);

  m_amr->conservativeAverage(a_electricField, m_realm);
  m_amr->interpGhost(a_electricField, m_realm);
}

void
FieldSolverAMG::computeElectricField(MFAMRFluxData& a_electricField, const MFAMRCellData& a_potential) const
{
  CH_TIME("FieldSolverAMG::computeElectricField(MFAMRFluxData)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverAMG::computeElectricField(MFAMRFluxData)" << endl;
  }

  CH_assert(a_electricField[0]->nComp() == SpaceDim);
  CH_assert(a_potential[0]->nComp() == 1);

  Scratch<MFAMRCellData> scratch = m_amr->fetchScratch<MFAMRCellData>(m_realm, m_nComp, m_amr->getNumberOfGhostCells());
  m_amr->copyData(*scratch, a_potential);
  m_amr->interpGhostMG(scratch, m_realm);

  m_amr->computeGradient(a_electricField, scratch, m_realm);
  DataOps::scale(a_electricField, -1.0);
}

void
FieldSolverAMG::computeElectricField(EBAMRCellData&           a_electricField,
                                     const phase::which_phase a_phase,
                                     const MFAMRCellData&     a_potential) const
{
  CH_TIME("FieldSolverAMG::computeElectricField(EBAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverAMG::computeElectricField(EBAMRCellData)" << endl;
  }

  CH_assert(a_electricField[0]->nComp() == SpaceDim);
  CH_assert(a_potential[0]->nComp() == 1);

  Scratch<EBAMRCellData> scratch = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                      a_phase,
                                                                      m_nComp,
                                                                      m_amr->getNumberOfGhostCells());
  EBAMRCellData          potentialPhase;

  m_amr->allocatePointer(potentialPhase, m_realm);
  m_amr->alias(potentialPhase, a_phase, a_potential);

  m_amr->copyData(*scratch, potentialPhase);
  m_amr->interpGhostMG(scratch, m_realm, a_phase);

  m_amr->computeGradient(a_electricField, scratch, m_realm, a_phase);
  DataOps::scale(a_electricField, -1.0);

  m_amr->conservativeAverage(a_electricField, m_realm, a_phase);
  m_amr->interpGhost(a_electricField, m_realm, a_phase);
}

void
FieldSolverAMG::computeElectricField(EBAMRFluxData&           a_electricField,
                                     const phase::which_phase a_phase,
                                     const MFAMRCellData&     a_potential) const
{
  CH_TIME("FieldSolverAMG::computeElectricField(EBAMRFluxData)");
  if (m_verbosity > 5) {
    pout() << "FieldSolverAMG::computeElectricField(EBAMRFluxData)" << endl;
  }

  CH_assert(a_electricField[0]->nComp() == SpaceDim);
  CH_assert(a_potential[0]->nComp() == 1);

  Scratch<EBAMRCellData> scratch = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                      a_phase,
                                                                      m_nComp,
                                                                      m_amr->getNumberOfGhostCells());
  EBAMRCellData          potentialPhase;

  m_amr->allocatePointer(potentialPhase, m_realm);
  m_amr->alias(potentialPhase, a_phase, a_potential);

  m_amr->copyData(*scratch, potentialPhase);
  m_amr->interpGhostMG(scratch, m_realm, a_phase);

  m_amr->computeGradient(a_electricField, scratch, m_realm, a_phase);
  DataOps::scale(a_electricField, -1.0);
}

#include <CD_NamespaceFooter.H>

#endif
