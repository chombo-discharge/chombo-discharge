/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_CdrPlasmaStepper.cpp
 * @brief  Implementation of CD_CdrPlasmaStepper.H
 * @author Robert Marskar
 */

// Chombo includes
#include <EBArith.H>
#include <PolyGeom.H>

// Our includes
#include <CD_CdrPlasmaStepper.H>
#include <CD_CdrIterator.H>
#include <CD_RtIterator.H>
#include <CD_Units.H>
#include <CD_Timer.H>
#include <CD_BoxLoops.H>
#include <CD_ParallelOps.H>
#include <CD_Measure.H>
#include <CD_NamespaceHeader.H>

using namespace Physics::CdrPlasma;

CdrPlasmaStepper::CdrPlasmaStepper() : m_realm(Realm::Primal), m_className("CdrPlasmaStepper"), m_phase(phase::gas)
{
  CH_TIME("CdrPlasmaStepper::CdrPlasmaStepper()");

  // Default settings

  m_verbosity = -1;
}

CdrPlasmaStepper::CdrPlasmaStepper(RefCountedPtr<CdrPlasmaPhysics>& a_physics) : CdrPlasmaStepper()
{
  CH_TIME("CdrPlasmaStepper::CdrPlasmaStepper(RefCountedPtr<CdrPlasmaPhysics>)");

  m_physics = a_physics;
}

void
CdrPlasmaStepper::postInitialize()
{
  CH_TIME("CdrPlasmaStepper::postInitialize()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::postInitialize()" << endl;
  }
}

void
CdrPlasmaStepper::registerRealms()
{
  CH_TIME("CdrPlasmaStepper::registerRealms()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::registerRealms()" << endl;
  }

  CH_assert(!m_amr.isNull());

  m_amr->registerRealm(m_realm);
}

void
CdrPlasmaStepper::postRegrid()
{
  CH_TIME("CdrPlasmaStepper::postRegrid()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::postRegrid()" << endl;
  }
}

CdrPlasmaStepper::~CdrPlasmaStepper()
{
  CH_TIME("CdrPlasmaStepper::~CdrPlasmaStepper()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::~CdrPlasmaStepper()" << endl;
  }
}

bool
CdrPlasmaStepper::stationaryRTE()
{
  CH_TIME("CdrPlasmaStepper::stationaryRTE()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::stationaryRTE()" << endl;
  }

  return m_rte->isStationary();
}

void
CdrPlasmaStepper::computeSpaceChargeDensity()
{
  CH_TIME("CdrPlasmaStepper::computeSpaceChargeDensity()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeSpaceChargeDensity()" << endl;
  }

  this->computeSpaceChargeDensity(m_fieldSolver->getRho(), m_cdr->getPhis());
}

void
CdrPlasmaStepper::computeSpaceChargeDensity(MFAMRCellData& a_rho, const Vector<EBAMRCellData*>& a_cdrDensities)
{
  CH_TIME("CdrPlasmaStepper::computeSpaceChargeDensity(MFAMRCellData, Vector(EBAMRCellData))");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeSpaceChargeDensity(MFAMRCellData, Vector(EBAMRCellData))" << endl;
  }

  CH_assert(a_rho[0]->nComp() == 1);

  // Set space charge to zero everywhere. We will then compute the space charge on
  // the gas phase (solid phase space charge is always zero in the CdrPlasma module).
  DataOps::setValue(a_rho, 0.0);

  // Get the data holder for the gas phase (the MFAMRCellData holds data on both phases)
  EBAMRCellData rhoGas = m_amr->alias(phase::gas, a_rho);

  // Go through the CDR solvers and add their space charge density.
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const EBAMRCellData&             density = *(a_cdrDensities[solverIt.index()]);
    const RefCountedPtr<CdrSpecies>& spec    = solverIt.getSpecies();
    const int                        Z       = spec->getChargeNumber();

    CH_assert(density[0]->nComp() == 1);

    if (Z != 0) {
      DataOps::incr(rhoGas, density, Real(Z));
    }
  }

  // Scale by electron charge.
  DataOps::scale(a_rho, Units::Qe);

  // Above, we computed the cell-centered space charge. We must have centroid-centered.
  m_amr->conservativeAverage(a_rho, m_realm);
  m_amr->interpGhostPwl(a_rho, m_realm);
  m_amr->interpToCentroids(rhoGas, m_realm, phase::gas);

  DataOps::setCoveredValue(rhoGas, m_amr->getCoveredCells(m_realm, phase::gas), 0, 0.0);
}

void
CdrPlasmaStepper::computeCellConductivity(EBAMRCellData& a_cellConductivity) const
{
  CH_TIME("CdrPlasmaStepper::computeCellConductivity(EBAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeCellConductivity(EBAMRCellData)" << endl;
  }

  CH_assert(a_cellConductivity[0]->nComp() == 1);

  // Get a handle to the
  const EBAMRCellData cellCenteredElectricField = m_amr->alias(m_phase, m_fieldSolver->getElectricField());

  // Allocate some storage for holding the electric field magnitude and one species conductivity.

  Scratch<EBAMRCellData> fieldMagnitude      = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                             m_phase,
                                                                             1,
                                                                             m_amr->getNumberOfGhostCells());
  Scratch<EBAMRCellData> speciesConductivity = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                                  m_phase,
                                                                                  1,
                                                                                  m_amr->getNumberOfGhostCells());

  // Compute the electric field magnitude
  DataOps::vectorLength(fieldMagnitude,
                        cellCenteredElectricField,
                        m_amr->getNotCoveredCells(m_realm, m_phase),
                        m_amr->getMultiCutVofIterator(m_realm, m_phase));

  // Reset the conductivity.
  DataOps::setValue(a_cellConductivity, 0.0);

  // Increment the conductivity by the drift contribution from each CDR species.
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const RefCountedPtr<CdrSolver>&  solver  = solverIt();
    const RefCountedPtr<CdrSpecies>& species = solverIt.getSpecies();

    // Compute the conductivity for this species. This is just Z*mu*n.
    if (solver->isMobile()) {
      const EBAMRCellData& cellVel = solver->getCellCenteredVelocity();
      const EBAMRCellData& phi     = solver->getPhi();

      const int Z = species->getChargeNumber();

      // In the below comments, f = speciesConductivity. The loop just adds to the total conductivity.
      if (Z != 0) {
        DataOps::vectorLength(speciesConductivity,
                              cellVel,
                              m_amr->getNotCoveredCells(m_realm, m_phase),
                              m_amr->getMultiCutVofIterator(m_realm, m_phase)); // Compute f = |v|
        DataOps::divideByScalar(speciesConductivity, fieldMagnitude);           // Compute f = |v|/|E| = |mu|
        DataOps::multiply(speciesConductivity, phi);                            // Compute f = mu*n

        // Add to total conductivity.
        DataOps::incr(a_cellConductivity, speciesConductivity, 1.0 * std::abs(Z));
      }
    }
  }

  // Need to scale by electron charge.
  DataOps::scale(a_cellConductivity, Units::Qe);

  // Fill ghost cells.
  m_amr->arithmeticAverage(a_cellConductivity, m_realm, phase::gas);
  m_amr->interpGhostPwl(a_cellConductivity, m_realm, phase::gas);

#if 0
  // Interpolate to centroids
  m_amr->interpToCentroids(a_cellConductivity, m_realm, m_phase);
#endif
}

void
CdrPlasmaStepper::computeFaceConductivity(EBAMRFluxData&       a_conductivityFace,
                                          EBAMRIVData&         a_conductivityEB,
                                          const EBAMRCellData& a_conductivityCell) const
{
  CH_TIME("CdrPlasmaStepper::computeFaceConductivity(EBAMRFluxData, EBAMRIVData, EBAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeFaceConductivity(EBAMRFluxData, EBAMRIVData, EBAMRCellData)" << endl;
  }

  CH_assert(a_conductivityFace[0]->nComp() == 1);
  CH_assert(a_conductivityEB[0]->nComp() == 1);
  CH_assert(a_conductivityCell[0]->nComp() == 1);

  // Init to something stupid in order to catch errors.
  DataOps::setValue(a_conductivityFace, std::numeric_limits<Real>::max());
  DataOps::setValue(a_conductivityEB, std::numeric_limits<Real>::max());

  // Average the cell-centered conductivity to faces. Note that this includes one "ghost face", which we need
  // because the multigrid solver will interpolate face-centered conductivities to face centroids.
  const Average  average  = Average::Arithmetic;
  const int      tanGhost = 1;
  const Interval interv   = Interval(0, 0);

  DataOps::averageCellToFace(a_conductivityFace,
                             a_conductivityCell,
                             m_amr->getDomains(),
                             tanGhost,
                             interv,
                             interv,
                             average,
                             m_amr->getFaceIteratorWithTangentialGhosts(m_realm, m_phase),
                             m_amr->getDomainFaceIteratorWithTangentialGhosts(m_realm, m_phase, Side::Lo),
                             m_amr->getDomainFaceIteratorWithTangentialGhosts(m_realm, m_phase, Side::Hi));

#if 1 // Don't do this if the cell-centered values were interpolated to centroids.
  m_amr->interpToEB(a_conductivityEB, a_conductivityCell, m_realm, m_phase);
#else
  DataOps::setValue(a_conductivityEB, 0.0);
  DataOps::incr(a_conductivityEB, a_conductivityCell, 1.0);
#endif

  DataOps::floor(a_conductivityEB, 0.0, m_amr->getVofIterator(m_realm, m_phase));

  // Coarsen coefficients.
  m_amr->arithmeticAverage(a_conductivityFace, m_realm, phase::gas);
  m_amr->arithmeticAverage(a_conductivityEB, m_realm, phase::gas);
}

void
CdrPlasmaStepper::setupSemiImplicitPoisson(const Real a_dt)
{
  CH_TIME("CdrPlasmaStepper::setupSemiImplicitPoisson(Real)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::setupSemiImplicitPoisson(Real)" << endl;
  }

  CH_assert(a_dt >= 0.0);

  // Storage that is needed.

  Scratch<EBAMRCellData> conductivityCell = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                               phase::gas,
                                                                               1,
                                                                               m_amr->getNumberOfGhostCells());
  Scratch<EBAMRFluxData> conductivityFace = m_amr->fetchScratch<EBAMRFluxData>(m_realm,
                                                                               phase::gas,
                                                                               1,
                                                                               m_amr->getNumberOfGhostCells());
  Scratch<EBAMRIVData>   conductivityEB   = m_amr->fetchScratch<EBAMRIVData>(m_realm,
                                                                         phase::gas,
                                                                         1,
                                                                         m_amr->getNumberOfGhostCells());

  // Compute the cell-centered conductivity first. Then compute the face- and EB-centered conductivities by averaging
  // the cell-centered conductivity.
  this->computeCellConductivity(conductivityCell);
  this->computeFaceConductivity(conductivityFace, conductivityEB, conductivityCell);

  // Set up the semi implicit Poisson equation. Note that the Poisson equation will have modified face-centered
  // permittivities.
  this->setupSemiImplicitPoisson(conductivityFace, conductivityEB, a_dt / Units::eps0);
}

void
CdrPlasmaStepper::setupSemiImplicitPoisson(const EBAMRFluxData& a_conductivityFace,
                                           const EBAMRIVData&   a_conductivityEB,
                                           const Real           a_factor)
{
  CH_TIME("CdrPlasmaStepper::setupSemiImplicitPoisson(EBAMRFluxData, EBAMRIVData, Real)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::setupSemiImplicitPoisson(EBAMRFluxData, EBAMRIVData, Real)" << endl;
  }

  // TLDR: This routine will set up the field solver from an equation
  //
  // div(B*grad(phi)) where B = epsr + a_factor*sigma and sigma = conductivity.

  CH_assert(a_conductivityFace[0]->nComp() == 1);
  CH_assert(a_conductivityEB[0]->nComp() == 1);
  CH_assert(a_factor >= 0.0);

  // The "permittivities" that we are after are eps = epsr + dt*sigma/eps0 (but we only have plasma on the gas phase).
  // The field solver computes epsr, including the ghost faces, when the grids change. Copy its face and EB
  // permittivities, including the ghost faces, into the stepper's storage; the cell permittivities are not changed.
  const MFAMRFluxData& epsFace = m_fieldSolver->getPermittivityFace();
  const MFAMRIVData&   epsEB   = m_fieldSolver->getPermittivityEB();

  if (m_semiImplicitPermittivityFace.size() == 0) {
    m_amr->allocate(m_semiImplicitPermittivityFace, m_realm, epsFace[0]->nComp(), epsFace[0]->ghostVect()[0]);
    m_amr->allocate(m_semiImplicitPermittivityEB, m_realm, epsEB[0]->nComp(), epsEB[0]->ghostVect()[0]);
  }

  MFAMRCellData& permCell = m_fieldSolver->getPermittivityCell();
  MFAMRFluxData& permFace = m_semiImplicitPermittivityFace;
  MFAMRIVData&   permEB   = m_semiImplicitPermittivityEB;

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    CH_assert(epsFace[lvl]->ghostVect() == permFace[lvl]->ghostVect());
    CH_assert(epsEB[lvl]->ghostVect() == permEB[lvl]->ghostVect());

    // The face data is copied box by box over the region of each face FAB, which is clipped to the domain.
    // LevelData::localCopyTo copies over the grown box without clipping it.
    const DataIterator& dit = m_amr->getGrids(m_realm)[lvl].dataIterator();

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      (*permFace[lvl])[din].copy((*epsFace[lvl])[din]);
    }

    epsEB[lvl]->localCopyTo(*permEB[lvl]);
  }

  // Get handles to the gas-phase permittivities.
  EBAMRFluxData permFaceGas = m_amr->alias(phase::gas, permFace);
  EBAMRIVData   permEBGas   = m_amr->alias(phase::gas, permEB);

  // Increment the field solver permittivities by a_factor*sigma. After this, the "permittivities" are
  // given by epsr + a_factor*sigma
  DataOps::incr(permFaceGas, a_conductivityFace, a_factor);
  DataOps::incr(permEBGas, a_conductivityEB, a_factor, m_amr->getVofIterator(m_realm, phase::gas));

  // Coarsen coefficients.
  m_amr->arithmeticAverage(permFaceGas, m_realm, phase::gas);
  m_amr->arithmeticAverage(permEBGas, m_realm, phase::gas);

  // Set up the solver with the new "permittivities".
  m_fieldSolver->setSolverPermittivities(permCell, permFace, permEB);
}

bool
CdrPlasmaStepper::solvePoisson()
{
  CH_TIME("CdrPlasmaStepper::solvePoisson()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::solvePoisson()" << endl;
  }

  return this->solvePoisson(m_fieldSolver->getPotential(),
                            m_fieldSolver->getRho(),
                            m_cdr->getPhis(),
                            m_sigma->getPhi());
}

bool
CdrPlasmaStepper::solvePoisson(MFAMRCellData&                a_potential,
                               MFAMRCellData&                a_rho,
                               const Vector<EBAMRCellData*>& a_cdrDensities,
                               const EBAMRIVData&            a_sigma)
{
  CH_TIME("CdrPlasmaStepper::solvePoisson(MFAMRCellData, MFAMRCellData, Vector<EBAMRCellData*>, EBAMRIVData)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::solvePoisson(MFAMRCellData, MFAMRCellData, Vector<EBAMRCellData*>, EBAMRIVData)"
           << endl;
  }

  CH_assert(a_potential[0]->nComp() == 1);
  CH_assert(a_rho[0]->nComp() == 1);
  CH_assert(a_sigma[0]->nComp() == 1);

  // Compute the space charge density onto the input data holder.
  this->computeSpaceChargeDensity(a_rho, a_cdrDensities);

  // Field solver solves for the potential.
  const bool converged = m_fieldSolver->solve(a_potential, a_rho, a_sigma, false);

  // Return whether or not the field solve converged.
  return converged;
}

void
CdrPlasmaStepper::allocateInternals()
{
  CH_TIME("CdrPlasmaStepper::allocateInternals");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::allocateInternals" << endl;
  }

  m_amr->allocate(m_currentDensity, m_realm, phase::gas, SpaceDim);
  DataOps::setValue(m_currentDensity, 0.0);

  // Allocated by setupSemiImplicitPoisson on first use on the new grids.
  m_semiImplicitPermittivityFace.clear();
  m_semiImplicitPermittivityEB.clear();

  const int numPhysPlotVars = m_physics->getNumberOfPlotVariables();

  if (numPhysPlotVars > 0) {
    m_amr->allocate(m_physicsPlotVars, m_realm, phase::gas, numPhysPlotVars);

    DataOps::setValue(m_physicsPlotVars, 0.0);
  }
  else {
    m_amr->allocatePointer(m_physicsPlotVars, m_realm);
  }
}

void
CdrPlasmaStepper::deallocateInternals()
{
  CH_TIME("CdrPlasmaStepper::deallocateInternals");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::deallocateInternals" << endl;
  }

  /// Do nothing
}

void
CdrPlasmaStepper::advanceReactionNetwork(const Real a_time, const Real a_dt)
{
  CH_TIME("CdrPlasmaStepper::advanceReactionNetwork(Real, Real)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::advanceReactionNetwork(Real, Real)" << endl;
  }

  CH_assert(a_dt >= 0.0);

  // Compute the electric field on the compute phase.
  Scratch<EBAMRCellData> E = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                m_cdr->getPhase(),
                                                                SpaceDim,
                                                                m_amr->getNumberOfGhostCells());
  this->computeElectricField(E, m_cdr->getPhase(), m_fieldSolver->getPotential());

  // Get the source terms and densities from the solvers.
  Vector<EBAMRCellData*> cdrSources   = m_cdr->getSources();
  Vector<EBAMRCellData*> rteSources   = m_rte->getSources();
  Vector<EBAMRCellData*> cdrDensities = m_cdr->getPhis();
  Vector<EBAMRCellData*> rteDensities = m_rte->getPhis();

  // Call the other version (without the gradient)
  this->advanceReactionNetwork(cdrSources, rteSources, cdrDensities, rteDensities, E, a_time, a_dt);
}

void
CdrPlasmaStepper::advanceReactionNetwork(Vector<EBAMRCellData*>&       a_cdrSources,
                                         Vector<EBAMRCellData*>&       a_rteSources,
                                         const Vector<EBAMRCellData*>& a_cdrDensities,
                                         const Vector<EBAMRCellData*>& a_rteDensities,
                                         const EBAMRCellData&          a_E,
                                         const Real&                   a_time,
                                         const Real&                   a_dt)
{
  CH_TIME("CdrPlasmaStepper::advanceReactionNetwork(Vector<EBAMRCellData>x4, EBAMRCellData, Real, Real)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::advanceReactionNetwork(Vector<EBAMRCellData>x4, EBAMRCellData, Real, Real)" << endl;
  }

  // TLDR: This version of advanceReactionNetwork will compute the gradients of the plasma species densities and then
  //       call the general version. The gradients are needed for various purposes.

  CH_assert(a_E[0]->nComp() == SpaceDim);
  CH_assert(a_dt >= 0.0);

  // Allocate scratch data which we will use to compute the gradient.
  Scratch<EBAMRCellData> scratch = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                      m_cdr->getPhase(),
                                                                      1,
                                                                      m_amr->getNumberOfGhostCells());

  // Number of CDR solvers.
  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  // Compute the cell-centered gradient for each plasma species.
  std::vector<Scratch<EBAMRCellData>> cdrGradientsScratch;
  Vector<EBAMRCellData*>              cdrGradients(numCdrSpecies);

  cdrGradientsScratch.reserve(numCdrSpecies);

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    cdrGradientsScratch.emplace_back(
      m_amr->fetchScratch<EBAMRCellData>(m_realm, m_cdr->getPhase(), SpaceDim, m_amr->getNumberOfGhostCells()));
    cdrGradients[idx] = &(*cdrGradientsScratch.back());

    // Copy the cell-centered density to the scratch data holder. Need to do this because the CDR solvers may not
    // have updated their ghost cells.
    DataOps::copy(scratch, *a_cdrDensities[idx]);
    m_amr->interpGhostPwl(scratch, m_realm, m_cdr->getPhase());

    // Compute the gradient and coarsen the result.
    m_amr->computeGradient(*cdrGradients[idx], scratch, m_realm, m_cdr->getPhase());
    m_amr->arithmeticAverage(*cdrGradients[idx], m_realm, m_cdr->getPhase());
    m_amr->interpGhost(*cdrGradients[idx], m_realm, m_cdr->getPhase());
  }

  // Call the other version.
  this->advanceReactionNetwork(a_cdrSources,
                               a_rteSources,
                               a_cdrDensities,
                               cdrGradients,
                               a_rteDensities,
                               a_E,
                               a_time,
                               a_dt);
}

void
CdrPlasmaStepper::advanceReactionNetwork(Vector<EBAMRCellData*>&       a_cdrSources,
                                         Vector<EBAMRCellData*>&       a_rteSources,
                                         const Vector<EBAMRCellData*>& a_cdrDensities,
                                         const Vector<EBAMRCellData*>& a_cdrGradients,
                                         const Vector<EBAMRCellData*>& a_rteDensities,
                                         const EBAMRCellData&          a_E,
                                         const Real&                   a_time,
                                         const Real&                   a_dt)
{
  CH_TIME("CdrPlasmaStepper::advanceReactionNetwork(Vector<EBAMRCellData>x5, EBAMRCellData, Real, Real)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::advanceReactionNetwork(Vector<EBAMRCellData>x5, EBAMRCellData, Real, Real)" << endl;
  }

  // TLDR: This is the general version for computing the CDR and RTE source terms. This will call the level version.

  CH_assert(a_E[0]->nComp() == SpaceDim);
  CH_assert(a_dt >= 0.0);

  // Number of CDR and RTE solvers.
  const int numCdrSpecies = m_physics->getNumCdrSpecies();
  const int numRteSpecies = m_physics->getNumRtSpecies();

  CH_assert(a_cdrSources.size() == numCdrSpecies);
  CH_assert(a_rteSources.size() == numRteSpecies);
  CH_assert(a_cdrDensities.size() == numCdrSpecies);
  CH_assert(a_cdrGradients.size() == numCdrSpecies);
  CH_assert(a_rteDensities.size() == numRteSpecies);

  // This is a special option in case we use upwinding. In that case we need to allocate
  // storage for holding the upwind-weighted data for each cdr solver.
  std::vector<Scratch<EBAMRCellData>> cdrStatesScratch;
  Vector<EBAMRCellData*>              cdrStates(numCdrSpecies);

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    // Do the upwind magic, but only for the first species (which we assume are electrons)
    if (m_whichSourceTermComputation == SourceTermComputation::Upwind && idx == 0) {

      // Allocate some storage and compute an upwind approximation to the cell-centered density. This is the Villa et.
      // al magic for stabilizing the drift-reaction mechanism. Only use if you absolute know what you're doing.
      cdrStatesScratch.emplace_back(
        m_amr->fetchScratch<EBAMRCellData>(m_realm, m_cdr->getPhase(), 1, m_amr->getNumberOfGhostCells()));
      cdrStates[idx] = &(*cdrStatesScratch.back());

      // Compute the upwind approximation.
      solverIt()->weightedUpwind(*cdrStates[idx], m_upwindFactor);
    }
    else {
      cdrStates[idx] = a_cdrDensities[idx];
    }
  }

  // Level loop. We expose the entire reaction network method as a level version.
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {

    // Things to be exposed by level.
    Vector<LevelData<EBCellFAB>*> cdrSources(numCdrSpecies);
    Vector<LevelData<EBCellFAB>*> rteSources(numRteSpecies);
    Vector<LevelData<EBCellFAB>*> cdrDensities(numCdrSpecies);
    Vector<LevelData<EBCellFAB>*> cdrGradients(numCdrSpecies);
    Vector<LevelData<EBCellFAB>*> rteDensities(numRteSpecies);

    // Get the CDR stuff on this level.
    for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
      const int idx = solverIt.index();

      cdrSources[idx]   = (*a_cdrSources[idx])[lvl];
      cdrDensities[idx] = (*cdrStates[idx])[lvl];
      cdrGradients[idx] = (*a_cdrGradients[idx])[lvl];
    }

    // Get the RTE stuff on this level.
    for (auto solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
      const int idx = solverIt.index();

      rteSources[idx]   = (*a_rteSources[idx])[lvl];
      rteDensities[idx] = (*a_rteDensities[idx])[lvl];
    }

    // Now call the level version.
    this->advanceReactionNetwork(cdrSources,
                                 rteSources,
                                 cdrDensities,
                                 cdrGradients,
                                 rteDensities,
                                 *a_E[lvl],
                                 a_time,
                                 a_dt,
                                 lvl);
  }
}

void
CdrPlasmaStepper::advanceReactionNetwork(Vector<LevelData<EBCellFAB>*>&       a_cdrSources,
                                         Vector<LevelData<EBCellFAB>*>&       a_rteSources,
                                         const Vector<LevelData<EBCellFAB>*>& a_cdrDensities,
                                         const Vector<LevelData<EBCellFAB>*>& a_cdrGradients,
                                         const Vector<LevelData<EBCellFAB>*>& a_rteDensities,
                                         const LevelData<EBCellFAB>&          a_E,
                                         const Real&                          a_time,
                                         const Real&                          a_dt,
                                         const int                            a_lvl)
{
  CH_TIME("CdrPlasmaStepper::advanceReactionNetwork(Vector<LD<EBCellFAB>x5, LD<EBCellFAB>, Real, Real, int)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::advanceReactionNetwork(Vector<LD<EBCellFAB>x5, LD<EBCellFAB>, Real, Real, int)"
           << endl;
  }

  // clang-format off
  // TLDR: This is the level version of advanceReactionNetwork. It's purpose is to compute the source terms for the CDR and RTE equations. It will expose
  //       all the input parameters on a per-patch basis and then call the patch version.
  // clang-format on

  CH_assert(a_E.nComp() == SpaceDim);
  CH_assert(a_dt >= 0.0);

  constexpr int comp = 0;

  // Number of species involved.
  const int numRteSpecies = m_physics->getNumRtSpecies();
  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_cdrSources.size() == numCdrSpecies);
  CH_assert(a_rteSources.size() == numRteSpecies);
  CH_assert(a_cdrDensities.size() == numCdrSpecies);
  CH_assert(a_cdrGradients.size() == numCdrSpecies);
  CH_assert(a_rteDensities.size() == numRteSpecies);

  // Grids and EBIS information for this grid level.
  const DisjointBoxLayout& dbl = m_amr->getGrids(m_realm)[a_lvl];
  const DataIterator&      dit = dbl.dataIterator();
  const RealVect           dx  = m_amr->getDx()[a_lvl];

  // The kernels use the densities, gradients and electric field on the cell centroids. Interpolate them once for the
  // whole level, into temporaries from the scratch pool. The regular cells hold the cell-centered values.
  std::vector<Scratch<LevelData<EBCellFAB>>> centroidCdrDensities;
  std::vector<Scratch<LevelData<EBCellFAB>>> centroidCdrGradients;
  std::vector<Scratch<LevelData<EBCellFAB>>> centroidRteDensities;

  centroidCdrDensities.reserve(numCdrSpecies);
  centroidCdrGradients.reserve(numCdrSpecies);
  centroidRteDensities.reserve(numRteSpecies);

  for (int idx = 0; idx < numCdrSpecies; idx++) {
    const LevelData<EBCellFAB>& density  = *a_cdrDensities[idx];
    const LevelData<EBCellFAB>& gradient = *a_cdrGradients[idx];

    centroidCdrDensities.emplace_back(
      m_amr->fetchLevelScratch(m_realm, m_phase, a_lvl, density.nComp(), density.ghostVect()[0]));
    centroidCdrGradients.emplace_back(
      m_amr->fetchLevelScratch(m_realm, m_phase, a_lvl, gradient.nComp(), gradient.ghostVect()[0]));

    m_amr->interpToCentroids(*centroidCdrDensities.back(), density, m_realm, m_phase, a_lvl);
    m_amr->interpToCentroids(*centroidCdrGradients.back(), gradient, m_realm, m_phase, a_lvl);
  }

  for (int idx = 0; idx < numRteSpecies; idx++) {
    const LevelData<EBCellFAB>& density = *a_rteDensities[idx];

    centroidRteDensities.emplace_back(
      m_amr->fetchLevelScratch(m_realm, m_phase, a_lvl, density.nComp(), density.ghostVect()[0]));

    m_amr->interpToCentroids(*centroidRteDensities.back(), density, m_realm, m_phase, a_lvl);
  }

  Scratch<LevelData<EBCellFAB>> centroidField = m_amr->fetchLevelScratch(m_realm,
                                                                         m_phase,
                                                                         a_lvl,
                                                                         a_E.nComp(),
                                                                         a_E.ghostVect()[0]);

  m_amr->interpToCentroids(*centroidField, a_E, m_realm, m_phase, a_lvl);

  // Grid loop
  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box cellBox = dbl[din];

    // Things that are passed into the kernels. The stuff with EBCellFAB* signatures is for the irregular kernel. The
    // vectors with FArrayBox* signatures are for the regular kernels.
    Vector<EBCellFAB*> cdrSources(numCdrSpecies, nullptr);
    Vector<EBCellFAB*> cdrDensities(numCdrSpecies, nullptr);
    Vector<EBCellFAB*> cdrGradients(numCdrSpecies, nullptr);
    Vector<EBCellFAB*> cdrVelocities(numCdrSpecies, nullptr);
    Vector<EBCellFAB*> rteSources(numRteSpecies, nullptr);
    Vector<EBCellFAB*> rteDensities(numRteSpecies, nullptr);

    Vector<FArrayBox*> cdrSourcesFAB(numCdrSpecies, nullptr);
    Vector<FArrayBox*> cdrDensitiesFAB(numCdrSpecies, nullptr);
    Vector<FArrayBox*> cdrGradientsFAB(numCdrSpecies, nullptr);
    Vector<FArrayBox*> cdrVelocitiesFAB(numCdrSpecies, nullptr);
    Vector<FArrayBox*> rteSourcesFAB(numRteSpecies, nullptr);
    Vector<FArrayBox*> rteDensitiesFAB(numRteSpecies, nullptr);

    // Fetch things for the CDR solvres.
    for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
      const RefCountedPtr<CdrSolver>& solver = solverIt();

      const int idx = solverIt.index();

      // Sources, and the densities and gradients on the cell centroids.
      cdrSources[idx]   = &(*a_cdrSources[idx])[din];
      cdrDensities[idx] = &(*centroidCdrDensities[idx])[din];
      cdrGradients[idx] = &(*centroidCdrGradients[idx])[din];

      // Handle to regular data for source, density, and gradient
      cdrSourcesFAB[idx]   = &(cdrSources[idx]->getFArrayBox());
      cdrDensitiesFAB[idx] = &(cdrDensities[idx]->getFArrayBox());
      cdrGradientsFAB[idx] = &(cdrGradients[idx]->getFArrayBox());

      // If the solver is mobile, fetch it's (cell-centered) velocity.
      if (solver->isMobile()) {
        const EBAMRCellData& velo = solver->getCellCenteredVelocity();

        cdrVelocities[idx] = &((*velo[a_lvl])[din]);

        cdrVelocitiesFAB[idx] = &(cdrVelocities[idx]->getFArrayBox());
      }
    }

    // Fetch things from the RTE solvers.
    for (auto solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
      const int idx = solverIt.index();

      // Sources, and the densities on the cell centroids.
      rteSources[idx]   = &(*a_rteSources[idx])[din];
      rteDensities[idx] = &(*centroidRteDensities[idx])[din];

      // Handle to regular data.
      rteSourcesFAB[idx]   = &(rteSources[idx]->getFArrayBox());
      rteDensitiesFAB[idx] = &(rteDensities[idx]->getFArrayBox());
    }

    // Electric field on the cell centroids.
    const EBCellFAB& E = (*centroidField)[din];

    // Do regular cells (actually also does irregular cells but those are redone using correct arithmetic in the call
    // below).
    this->advanceReactionNetworkRegularCells(cdrSourcesFAB,
                                             rteSourcesFAB,
                                             cdrDensitiesFAB,
                                             cdrGradientsFAB,
                                             rteDensitiesFAB,
                                             E.getFArrayBox(),
                                             a_time,
                                             a_dt,
                                             dx,
                                             cellBox);

    // The regular cell loop will also do the irregular cells, so we redo the irregular cells here.
    this->advanceReactionNetworkIrreg(cdrSources,
                                      rteSources,
                                      cdrDensities,
                                      cdrGradients,
                                      cdrVelocities,
                                      rteDensities,
                                      E,
                                      a_time,
                                      a_dt,
                                      dx,
                                      cellBox,
                                      a_lvl,
                                      din);

    // Covered cells are bogus.
    for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
      const int idx = solverIt.index();

      cdrSources[idx]->setCoveredCellVal(0.0, comp);
    }

    // Covered cells are bogus.
    for (auto solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
      const int idx = solverIt.index();

      rteSources[idx]->setCoveredCellVal(0.0, comp);
    };
  }
}

void
CdrPlasmaStepper::advanceReactionNetworkRegularCells(Vector<FArrayBox*>&       a_cdrSources,
                                                     Vector<FArrayBox*>&       a_rteSources,
                                                     const Vector<FArrayBox*>& a_cdrDensities,
                                                     const Vector<FArrayBox*>& a_cdrGradients,
                                                     const Vector<FArrayBox*>& a_rteDensities,
                                                     const FArrayBox&          a_E,
                                                     const Real&               a_time,
                                                     const Real&               a_dt,
                                                     const RealVect&           a_dx,
                                                     const Box&                a_cellBox)
{
  CH_TIME("CdrPlasmaStepper::advanceReactionNetworkRegularCells(Vector<FArrayBox*>x5, FArrayBox, Realx3, Box)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::advanceReactionNetworkRegularCells(Vector<FArrayBox*>x5, FArrayBox, Realx3, Box)"
           << endl;
  }

  CH_assert(a_E.nComp() == SpaceDim);
  CH_assert(a_dt >= 0.0);
  CH_assert(a_dx >= RealVect::Zero);
  CH_assert(a_cellBox.cellCentered());

  constexpr int comp = 0;

  constexpr Real zero  = 0.0;
  constexpr Real kappa = 1.0;

  // Number of CDR and RTE solvers.
  const int numCdrSpecies = m_physics->getNumCdrSpecies();
  const int numRteSpecies = m_physics->getNumRtSpecies();

  CH_assert(a_cdrSources.size() == numCdrSpecies);
  CH_assert(a_rteSources.size() == numRteSpecies);
  CH_assert(a_cdrDensities.size() == numCdrSpecies);
  CH_assert(a_cdrGradients.size() == numCdrSpecies);
  CH_assert(a_rteDensities.size() == numRteSpecies);

  // Lower-left corner -- physical coordinates.
  const RealVect probLo = m_amr->getProbLo();

  // Create some transient storage on which we store the source terms for this grid patch.
  FArrayBox cdrSrc(a_cellBox, numCdrSpecies);
  FArrayBox rteSrc(a_cellBox, numRteSpecies);

  cdrSrc.setVal(0.0);
  rteSrc.setVal(0.0);

  // These things that are passed into CdrPlasmaPhysics
  Vector<Real>     cdrSources(numCdrSpecies, 0.0);
  Vector<Real>     rteSources(numRteSpecies, 0.0);
  Vector<Real>     cdrDensities(numCdrSpecies, 0.0);
  Vector<RealVect> cdrGradients(numCdrSpecies, RealVect::Zero);
  Vector<Real>     rteDensities(numRteSpecies, 0.0);

  // Regular kernel. We reconstructor the various cell-centered quantities and put them in the data structure required
  // by CdrPlasmaPhysics.
  auto regularKernel = [&](const IntVect& iv) -> void {
    // Create the position and electric field.
    const RealVect pos = probLo + (0.5 * RealVect::Unit + RealVect(iv)) * a_dx;
    const RealVect E   = RealVect(D_DECL(a_E(iv, 0), a_E(iv, 1), a_E(iv, 2)));

    // Get the cell-centered CDR density and gradient.
    for (int idx = 0; idx < numCdrSpecies; idx++) {
      const Real phi = (*a_cdrDensities[idx])(iv, comp);

      cdrDensities[idx] = std::max(zero, phi);
      cdrGradients[idx] = RealVect(
        D_DECL((*a_cdrGradients[idx])(iv, 0), (*a_cdrGradients[idx])(iv, 1), (*a_cdrGradients[idx])(iv, 2)));
    }

    // Get the cell-centered radiative transfer densities.
    for (int idx = 0; idx < numRteSpecies; idx++) {
      const Real phi = (*a_rteDensities[idx])(iv, comp);

      rteDensities[idx] = std::max(zero, phi);
    }

    // Physics now solves for the source terms.
    m_physics->advanceReactionNetwork(cdrSources,
                                      rteSources,
                                      cdrDensities,
                                      cdrGradients,
                                      rteDensities,
                                      E,
                                      pos,
                                      a_dx,
                                      a_dt,
                                      a_time,
                                      kappa);

    // Put CDR source terms into temporary data holders.
    for (int idx = 0; idx < numCdrSpecies; idx++) {
      cdrSrc(iv, idx) = cdrSources[idx];
    }

    // Put RTE source terms into temporary dataholders.
    for (int idx = 0; idx < numRteSpecies; idx++) {
      rteSrc(iv, idx) = rteSources[idx];
    }
  };

  // Execute the kernel. This puts the source terms in cdrSrc and rteSrc, but our target data holders are the input data
  // holders with single components. So, copy the result back to these. Not vectorizable:
  // m_physics->advanceReactionNetwork is a virtual call per cell with per-cell Vector<Real> state (the hot reaction
  // kernel -- inherently scalar).
  BoxLoops::loop<D_DECL(1, 1, 1)>(a_cellBox, regularKernel);

  // Do it for the CDR solvers.
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    (*a_cdrSources[idx]).setVal(0.0);
    (*a_cdrSources[idx]).plus(cdrSrc, idx, comp);
  }

  // Do it for the RTE solvers.
  for (auto solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    (*a_rteSources[idx]).setVal(0.0);
    (*a_rteSources[idx]).plus(rteSrc, idx, comp);
  }
}

void
CdrPlasmaStepper::advanceReactionNetworkIrreg(Vector<EBCellFAB*>&       a_cdrSources,
                                              Vector<EBCellFAB*>&       a_rteSources,
                                              const Vector<EBCellFAB*>& a_cdrDensities,
                                              const Vector<EBCellFAB*>& a_cdrGradients,
                                              const Vector<EBCellFAB*>& a_cdrVelocities,
                                              const Vector<EBCellFAB*>& a_rteDensities,
                                              const EBCellFAB&          a_E,
                                              const Real&               a_time,
                                              const Real&               a_dt,
                                              const RealVect&           a_dx,
                                              const Box&                a_cellBox,
                                              const int                 a_lvl,
                                              const DataIndex&          a_dit)
{
  CH_TIME("CdrPlasmaStepper::advanceReactionNetworkIrreg(Vector<EBCellFAB*>x6, ...)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::advanceReactionNetworkRegularCells(Vector<EBCellFAB*>x6, ...)" << endl;
  }

  CH_assert(a_E.nComp() == SpaceDim);
  CH_assert(a_dt >= 0.0);
  CH_assert(a_dx >= RealVect::Zero);
  CH_assert(a_cellBox.cellCentered());

  switch (m_whichSourceTermComputation) {
  case SourceTermComputation::Interpolated: {
    this->advanceReactionNetworkIrregInterp(a_cdrSources,
                                            a_rteSources,
                                            a_cdrDensities,
                                            a_cdrGradients,
                                            a_cdrVelocities,
                                            a_rteDensities,
                                            a_E,
                                            a_time,
                                            a_dt,
                                            a_dx,
                                            a_cellBox,
                                            a_lvl,
                                            a_dit);
    break;
  }
  case SourceTermComputation::Upwind: {
    this->advanceReactionNetworkIrregUpwind(a_cdrSources,
                                            a_rteSources,
                                            a_cdrDensities,
                                            a_cdrGradients,
                                            a_cdrVelocities,
                                            a_rteDensities,
                                            a_E,
                                            a_time,
                                            a_dt,
                                            a_dx,
                                            a_cellBox,
                                            a_lvl,
                                            a_dit);
    break;
  }
  default: {
    MayDay::Error("CdrPlasmaStepper::advanceReactionNetworkIrreg - logic bust");

    break;
  }
  }
}

void
CdrPlasmaStepper::advanceReactionNetworkIrregInterp(Vector<EBCellFAB*>&       a_cdrSources,
                                                    Vector<EBCellFAB*>&       a_rteSources,
                                                    const Vector<EBCellFAB*>& a_cdrDensities,
                                                    const Vector<EBCellFAB*>& a_cdrGradients,
                                                    const Vector<EBCellFAB*>& /*a_cdrVelocities*/,
                                                    const Vector<EBCellFAB*>& a_rteDensities,
                                                    const EBCellFAB&          a_E,
                                                    const Real&               a_time,
                                                    const Real&               a_dt,
                                                    const RealVect&           a_dx,
                                                    const Box&                a_cellBox,
                                                    const int                 a_lvl,
                                                    const DataIndex&          a_dit)
{
  CH_TIME("CdrPlasmaStepper::advanceReactionNetworkIrregInterp(Vector<EBCellFAB*>x6, ...)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::advanceReactionNetworkIrregInterp(Vector<EBCellFAB*>x6, ...)" << endl;
  }

  CH_assert(a_E.nComp() == SpaceDim);
  CH_assert(a_dt >= 0.0);
  CH_assert(a_dx >= RealVect::Zero);
  CH_assert(a_cellBox.cellCentered());

  constexpr int  comp = 0;
  constexpr Real zero = 0.0;

  // Number of CDR and RTE solvers.
  const int numRteSpecies = m_physics->getNumRtSpecies();
  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_cdrSources.size() == numCdrSpecies);
  CH_assert(a_rteSources.size() == numRteSpecies);
  CH_assert(a_cdrDensities.size() == numCdrSpecies);
  CH_assert(a_cdrGradients.size() == numCdrSpecies);
  CH_assert(a_rteDensities.size() == numRteSpecies);

  // EB box.
  const EBISBox& ebisbox = m_amr->getEBISLayout(m_realm, m_phase)[a_lvl][a_dit];

  // Lower-left corner in physical coordinates
  const RealVect probLo = m_amr->getProbLo();

  // Things that are passed into CdrPlasmaPhysics
  Vector<Real>     cdrSources(numCdrSpecies, 0.);
  Vector<Real>     cdrDensities(numCdrSpecies, 0.);
  Vector<Real>     rteSources(numRteSpecies, 0.);
  Vector<Real>     rteDensities(numRteSpecies, 0.);
  Vector<RealVect> cdrGradients(numCdrSpecies, RealVect::Zero);

  // Irregular grid kernel.
  auto irregularKernel = [&](const VolIndex& vof) -> void {
    const Real     kappa = ebisbox.volFrac(vof);
    const RealVect pos   = probLo + Location::position(Location::Cell::Centroid, vof, ebisbox, a_dx);
    // Electric field
    const RealVect E = RealVect(D_DECL(a_E(vof, 0), a_E(vof, 1), a_E(vof, 2)));

    // CDR species densities
    for (int idx = 0; idx < numCdrSpecies; idx++) {
      cdrDensities[idx] = (*a_cdrDensities[idx])(vof, comp);
      cdrDensities[idx] = std::max(cdrDensities[idx], zero);

      cdrGradients[idx] = RealVect(
        D_DECL((*a_cdrGradients[idx])(vof, 0), (*a_cdrGradients[idx])(vof, 1), (*a_cdrGradients[idx])(vof, 2)));
    }

    // RTE densities
    for (int idx = 0; idx < numRteSpecies; idx++) {
      rteDensities[idx] = (*a_rteDensities[idx])(vof, 0);
      rteDensities[idx] = std::max(zero, rteDensities[idx]);
    }

    // Call the plasma-kinetics framework and have it fill the source terms over a time step a_dt.
    m_physics->advanceReactionNetwork(cdrSources,
                                      rteSources,
                                      cdrDensities,
                                      cdrGradients,
                                      rteDensities,
                                      E,
                                      pos,
                                      a_dx,
                                      a_dt,
                                      a_time,
                                      kappa);

    // Iterate through the CDR solvers and set the source terms.
    for (int idx = 0; idx < numCdrSpecies; idx++) {
      (*a_cdrSources[idx])(vof, comp) = cdrSources[idx];
    }

    // Iterate through the RTE solvers and set the source terms.
    for (int idx = 0; idx < numRteSpecies; idx++) {
      (*a_rteSources[idx])(vof, comp) = rteSources[idx];
    }
  };

  // Region for kernel.
  VoFIterator& vofit = (*m_amr->getVofIterator(m_realm, m_phase)[a_lvl])[a_dit];

  // Execute the kernel.
  BoxLoops::loop(vofit, irregularKernel);
}

void
CdrPlasmaStepper::advanceReactionNetworkIrregUpwind(Vector<EBCellFAB*>&       a_cdrSources,
                                                    Vector<EBCellFAB*>&       a_rteSources,
                                                    const Vector<EBCellFAB*>& a_cdrDensities,
                                                    const Vector<EBCellFAB*>& a_cdrGradients,
                                                    const Vector<EBCellFAB*>& /*a_cdrVelocities*/,
                                                    const Vector<EBCellFAB*>& a_rteDensities,
                                                    const EBCellFAB&          a_E,
                                                    const Real&               a_time,
                                                    const Real&               a_dt,
                                                    const RealVect&           a_dx,
                                                    const Box& /*a_cellBox*/,
                                                    const int        a_lvl,
                                                    const DataIndex& a_dit)
{
  CH_TIME("CdrPlasmaStepper::advanceReactionNetworkIrregUpwind(Vector<EBCellFAB*>x6, ...)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::advanceReactionNetworkIrregUpwind(Vector<EBCellFAB*>x6, ...)" << endl;
  }

  constexpr int  comp = 0;
  constexpr Real zero = 0.0;

  // Number of CDR and RTE solvers.
  const int numRteSpecies = m_physics->getNumRtSpecies();
  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_cdrSources.size() == numCdrSpecies);
  CH_assert(a_rteSources.size() == numRteSpecies);
  CH_assert(a_cdrDensities.size() == numCdrSpecies);
  CH_assert(a_cdrGradients.size() == numCdrSpecies);
  CH_assert(a_rteDensities.size() == numRteSpecies);

  // EB box.
  const EBISBox& ebisbox = m_amr->getEBISLayout(m_realm, m_phase)[a_lvl][a_dit];

  // Lower-left corner in physical coordinates.
  const RealVect probLo = m_amr->getProbLo();

  // Things that are passed into CdrPlasmaPhysics
  Vector<Real>     cdrSources(numCdrSpecies, 0.);
  Vector<Real>     cdrDensities(numCdrSpecies, 0.);
  Vector<Real>     rteSources(numRteSpecies, 0.);
  Vector<Real>     rteDensities(numRteSpecies, 0.);
  Vector<RealVect> cdrGradients(numCdrSpecies, RealVect::Zero);

  // Mobility and charge number of each CDR species.
  Vector<int> isMobile(numCdrSpecies, 0);
  Vector<int> chargeNumbers(numCdrSpecies, 0);

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    isMobile[idx]      = solverIt()->isMobile();
    chargeNumbers[idx] = solverIt.getSpecies()->getChargeNumber();
  }

  // This is the kernel that we run.
  auto irregularKernel = [&](const VolIndex& vof) -> void {
    const Real     kappa = ebisbox.volFrac(vof);
    const RealVect pos   = probLo + Location::position(Location::Cell::Centroid, vof, ebisbox, a_dx);

    // The input electric field is on the cell center but we need it on the centroid.
    const RealVect E = RealVect(D_DECL(a_E(vof, 0), a_E(vof, 1), a_E(vof, 2)));

    // Project the electric field on the EB normal (recall, it points inwards into the plasma)
    const Real EdotN = E.dotProduct(ebisbox.normal(vof));

    // Compute the CDR densities that go into the reaction kernel. Note that since we upwind, we check if the
    // flow is into or away from the boundary. If the flow is away from the boundary we don't really have an upwind
    // side so we set the density to zero in that case. This is not really captured by CdrSolver::weightedUpwind because
    // the fallback option is to use the cell-centered value (that is the correct design, when we don't have reactive
    // plasmas). We fix that here.
    for (int idx = 0; idx < numCdrSpecies; idx++) {
      const int Z = chargeNumbers[idx];

      // Check if the EB is an "inflow" face. If it is, we will turn off this species in the reaction network.
      bool inflow = false;
      if (isMobile[idx] && Real(Z) * EdotN > 0.0) {
        inflow = true;
      }

      // If it's not an inflow face, interpolate the data to the cell centroid. Otherwise, set the
      // species density to zero.
      if (!inflow) {
        cdrDensities[idx] = (*a_cdrDensities[idx])(vof, comp);
        cdrDensities[idx] = std::max(zero, cdrDensities[idx]);
      }
      else {
        cdrDensities[idx] = zero;
      }

      cdrGradients[idx] = RealVect(
        D_DECL((*a_cdrGradients[idx])(vof, 0), (*a_cdrGradients[idx])(vof, 1), (*a_cdrGradients[idx])(vof, 2)));
    }

    // Interpolate the RTE densities to the centroid.
    for (int idx = 0; idx < numRteSpecies; idx++) {
      rteDensities[idx] = (*a_rteDensities[idx])(vof, comp);
      rteDensities[idx] = std::max(zero, rteDensities[idx]);
    }

    // Call the plasma-kinetics framework and have it fill the source terms over a time step a_dt.
    m_physics->advanceReactionNetwork(cdrSources,
                                      rteSources,
                                      cdrDensities,
                                      cdrGradients,
                                      rteDensities,
                                      E,
                                      pos,
                                      a_dx,
                                      a_dt,
                                      a_time,
                                      kappa);

    // Iterate through the CDR solvers and set the source terms.
    for (int idx = 0; idx < numCdrSpecies; idx++) {
      (*a_cdrSources[idx])(vof, comp) = cdrSources[idx];
    }

    // Iterate through the RTE solvers and set the source terms.
    for (int idx = 0; idx < numRteSpecies; idx++) {
      (*a_rteSources[idx])(vof, comp) = rteSources[idx];
    }
  };

  // Kernel region.
  VoFIterator& vofit = (*m_amr->getVofIterator(m_realm, m_phase)[a_lvl])[a_dit];

  // Run the kernel
  BoxLoops::loop(vofit, irregularKernel);
}

void
CdrPlasmaStepper::computeCdrDiffusion()
{
  CH_TIME("CdrPlasmaStepper::computeCdrDiffusion()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeCdrDiffusion()" << endl;
  }

  // Allocate storage for the electric field.

  Scratch<EBAMRCellData> electricFieldCell = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                                m_cdr->getPhase(),
                                                                                SpaceDim,
                                                                                m_amr->getNumberOfGhostCells());
  Scratch<EBAMRIVData>   electricFieldEB   = m_amr->fetchScratch<EBAMRIVData>(m_realm,
                                                                          m_cdr->getPhase(),
                                                                          SpaceDim,
                                                                          m_amr->getNumberOfGhostCells());

  // Compute field on cell center and on EB centroid.
  this->computeElectricField(electricFieldCell, m_cdr->getPhase(), m_fieldSolver->getPotential());
  this->computeElectricField(electricFieldEB, m_cdr->getPhase(), electricFieldCell);

  // Call the other version.
  this->computeCdrDiffusion(electricFieldCell, electricFieldEB);
}

void
CdrPlasmaStepper::computeCdrDiffusion(const EBAMRCellData& a_electricFieldCell, const EBAMRIVData& a_electricFieldEB)
{
  CH_TIME("CdrPlasmaStepper::computeCdrDiffusion(EBAMRCellData, EBAMRIVData)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeCdrDiffusion(EBAMRCellData, EBAMRIVData)" << endl;
  }

  // clang-format off
  // TLDR: We want to compute the CDR solver diffusion coefficients on the face centers (very important) and on the EB (less important). When we do the faces
  //       we actually compute the diffusion coefficient on the cell center, which we later average to faces. This is what computeCdrDiffusionFace does. On the EB,
  //       we instead extrapolate the things that we need directly to it, and call the same physics coupling function as we did for the cells.
  // clang-format on

  CH_assert(a_electricFieldCell[0]->nComp() == SpaceDim);
  CH_assert(a_electricFieldEB[0]->nComp() == SpaceDim);

  constexpr int numComp = 1;

  // First, compute the diffusion coefficients on face centers.

  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  // We will fill cdrDcoFace (face-centered diffusion coefficients) and cdrDcoEB. cdrDensities are the cell-centered
  // densities from the CDR solver.
  Vector<EBAMRFluxData*>       cdrDcoFace   = m_cdr->getFaceCenteredDiffusionCoefficient();
  Vector<EBAMRIVData*>         cdrDcoEB     = m_cdr->getEbCenteredDiffusionCoefficient();
  const Vector<EBAMRCellData*> cdrDensities = m_cdr->getPhis();

  // 1. Compute the diffusion coefficients on faces.
  this->computeCdrDiffusionFace(cdrDcoFace, cdrDensities, a_electricFieldCell, m_time);

  // clang-format off
  // 2a. Allocate some storage that allows us to extrapolate the CDR densities to the EB so we can call the same physics on the EB instead of the
  //     grid faces.
  // clang-format on
  std::vector<Scratch<EBAMRIVData>> cdrDensitiesExtrapScratch;
  Vector<EBAMRIVData*>              cdrDensitiesExtrap(numCdrSpecies, nullptr);

  cdrDensitiesExtrapScratch.reserve(numCdrSpecies);

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    cdrDensitiesExtrapScratch.emplace_back(
      m_amr->fetchScratch<EBAMRIVData>(m_realm, m_cdr->getPhase(), numComp, m_amr->getNumberOfGhostCells()));
    cdrDensitiesExtrap[idx] = &(*cdrDensitiesExtrapScratch.back());

    // Extrapolate the cell-centered densities to the EB.
    m_amr->interpToEB(*cdrDensitiesExtrap[idx], *cdrDensities[idx], m_realm, m_cdr->getPhase());
  }

  // 2b. Compute the diffusion coefficients on the EB.
  this->computeCdrDiffusionEb(cdrDcoEB, cdrDensitiesExtrap, a_electricFieldEB, m_time);
}

void
CdrPlasmaStepper::computeCdrDiffusionCell(Vector<EBAMRCellData>&        a_cdrDcoCell,
                                          const Vector<EBAMRCellData*>& a_cdrDensities,
                                          const EBAMRCellData&          a_electricFieldCell,
                                          const Real&                   a_time)
{
  CH_TIME(
    "CdrPlasmaStepper::computeCdrDiffusionCell(Vector<EBAMRCellData*>, Vector<EBAMRCellData*>, EBAMRCellData, Real)");
  if (m_verbosity > 5) {
    pout()
      << "CdrPlasmaStepper::computeCdrDiffusionCell(Vector<EBAMRCellData*>, Vector<EBAMRCellData*>, EBAMRCellData, Real)"
      << endl;
  }

  CH_assert(a_electricFieldCell[0]->nComp() == SpaceDim);

  // Number of CDR solvers.
  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_cdrDcoCell.size() == numCdrSpecies);
  CH_assert(a_cdrDensities.size() == numCdrSpecies);

  // List of CDR diffusion coefficients and states. Will be populated on each grid level.
  Vector<LevelData<EBCellFAB>*> cdrDcoCell(numCdrSpecies, nullptr);
  Vector<LevelData<EBCellFAB>*> cdrDensities(numCdrSpecies, nullptr);

  // Level loop
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {

    // Populate the Vectors.
    for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
      const int idx = solverIt.index();

      cdrDcoCell[idx]   = a_cdrDcoCell[idx][lvl];
      cdrDensities[idx] = (*a_cdrDensities[idx])[lvl];
    }

    // Call the level version
    this->computeCdrDiffusionCell(cdrDcoCell, cdrDensities, *a_electricFieldCell[lvl], lvl, a_time);
  }
}

void
CdrPlasmaStepper::computeCdrDiffusionCell(Vector<LevelData<EBCellFAB>*>&       a_cdrDcoCell,
                                          const Vector<LevelData<EBCellFAB>*>& a_cdrDensities,
                                          const LevelData<EBCellFAB>&          a_electricFieldCell,
                                          const int                            a_lvl,
                                          const Real&                          a_time)
{
  CH_TIME("CdrPlasmaStepper::computeCdrDiffusionCell(Vector<LD<EBCellFAB>* >x2, LD<EBCellFAB, int, Real)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeCdrDiffusionCell(Vector<LD<EBCellFAB>* >x2, LD<EBCellFAB, int, Real)" << endl;
  }

  CH_assert(a_electricFieldCell.nComp() == SpaceDim);

  constexpr int comp = 0;

  // Number of CDR solvers.
  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_cdrDcoCell.size() == numCdrSpecies);
  CH_assert(a_cdrDensities.size() == numCdrSpecies);

  // Grids on this level.
  const DisjointBoxLayout& dbl = m_amr->getGrids(m_realm)[a_lvl];
  const DataIterator&      dit = dbl.dataIterator();

  // The irregular kernels need the electric field and the densities on the cell centroids. Interpolate them once for
  // the whole level, into temporaries from the scratch pool.
  Scratch<LevelData<EBCellFAB>> centroidField = m_amr->fetchLevelScratch(m_realm,
                                                                         m_phase,
                                                                         a_lvl,
                                                                         SpaceDim,
                                                                         a_electricFieldCell.ghostVect()[0]);

  m_amr->interpToCentroids(*centroidField, a_electricFieldCell, m_realm, m_phase, a_lvl);

  std::vector<Scratch<LevelData<EBCellFAB>>> centroidDensities;

  centroidDensities.reserve(numCdrSpecies);

  for (int idx = 0; idx < numCdrSpecies; idx++) {
    centroidDensities.emplace_back(
      m_amr->fetchLevelScratch(m_realm, m_phase, a_lvl, 1, a_cdrDensities[idx]->ghostVect()[0]));

    m_amr->interpToCentroids(*centroidDensities.back(), *a_cdrDensities[idx], m_realm, m_phase, a_lvl);
  }

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    // Computational region for the kernels.
    const Box cellBox = dbl[din];

    // Handle to the electric field.
    const EBCellFAB& electricField    = a_electricFieldCell[din];
    const FArrayBox& electricFieldFAB = electricField.getFArrayBox();

    // Get handle to the cell-centered diffusion coefficients and densities for the current patch.
    Vector<EBCellFAB*> cdrDcoCell(numCdrSpecies, nullptr);
    Vector<EBCellFAB*> cdrDensities(numCdrSpecies, nullptr);

    Vector<FArrayBox*> cdrDcoCellFAB(numCdrSpecies, nullptr);
    Vector<FArrayBox*> cdrDensitiesFAB(numCdrSpecies, nullptr);

    for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
      const int idx = solverIt.index();

      cdrDcoCell[idx]   = &(*a_cdrDcoCell[idx])[din];
      cdrDensities[idx] = &(*a_cdrDensities[idx])[din];

      cdrDcoCellFAB[idx]   = &(cdrDcoCell[idx]->getFArrayBox());
      cdrDensitiesFAB[idx] = &(cdrDensities[idx]->getFArrayBox());
    }

    // Do the regular cells. This will also do irregular cells but we re-do those below.
    this->computeCdrDiffusionCellRegular(cdrDcoCellFAB,
                                         cdrDensitiesFAB,
                                         electricFieldFAB,
                                         cellBox,
                                         m_amr->getDx()[a_lvl],
                                         a_time);

    // Re-do the irregular cells, using the data on the cell centroids.
    Vector<EBCellFAB*> centroidDensitiesPatch(numCdrSpecies, nullptr);

    for (int idx = 0; idx < numCdrSpecies; idx++) {
      centroidDensitiesPatch[idx] = &(*centroidDensities[idx])[din];
    }

    this->computeCdrDiffusionCellIrregular(cdrDcoCell,
                                           centroidDensitiesPatch,
                                           (*centroidField)[din],
                                           m_amr->getDx()[a_lvl],
                                           a_time,
                                           a_lvl,
                                           din);

    // Covered data is bogus.
    for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
      const int idx = solverIt.index();

      cdrDcoCell[idx]->setCoveredCellVal(0.0, comp);
    }
  }
}

void
CdrPlasmaStepper::computeCdrDiffusionCellRegular(Vector<FArrayBox*>&       a_cdrDcoCell,
                                                 const Vector<FArrayBox*>& a_cdrDensities,
                                                 const FArrayBox&          a_electricFieldCell,
                                                 const Box                 a_cellBox,
                                                 const RealVect&           a_dx,
                                                 const Real                a_time)
{
  CH_TIME("CdrPlasmaStepper::computeCdrDiffusionCellRegular(Vector<FArrayBox*>x2, FArrayBox, Box, Real, Real)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeCdrDiffusionCellRegular(Vector<FArrayBox*>x2, FArrayBox, Box, Real, Real)"
           << endl;
  }

  CH_assert(a_electricFieldCell.nComp() == SpaceDim);
  CH_assert(a_cellBox.cellCentered());

  constexpr Real zero = 0.0;
  constexpr int  comp = 0;

  // Number of CDR solvers.
  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_cdrDcoCell.size() == numCdrSpecies);
  CH_assert(a_cdrDensities.size() == numCdrSpecies);

  // Lower-left corner of physical domain.
  const RealVect probLo = m_amr->getProbLo();

  // Densities passed into m_physics, and diffusion coefficients filled by m_physics.
  Vector<Real> cdrDensities(numCdrSpecies, 0.0);
  Vector<Real> Dcos(numCdrSpecies, 0.0);

  // Computed coefficients terms go onto here -- then we extract the data later.
  FArrayBox diffusionCoefficients(a_cellBox, numCdrSpecies);

  // Regular kernel. We just fetch everything on the cell center and then call the physics framework.
  auto regularKernel = [&](const IntVect iv) -> void {
    // Physical position and electric field.
    const RealVect pos = probLo + (0.5 * RealVect::Unit + RealVect(iv)) * a_dx;
    const RealVect E   = RealVect(
      D_DECL(a_electricFieldCell(iv, 0), a_electricFieldCell(iv, 1), a_electricFieldCell(iv, 2)));

    // Get the CDR densities in the current cell.
    for (int idx = 0; idx < numCdrSpecies; idx++) {
      const Real phi = (*a_cdrDensities[idx])(iv, comp);

      cdrDensities[idx] = std::max(zero, phi);
    }

    // Compute the diffusion coefficients.
    m_physics->computeCdrDiffusionCoefficients(Dcos, a_time, pos, E, cdrDensities);

    // Set the diffusion coefficients in the temporary data holder.
    for (int idx = 0; idx < numCdrSpecies; idx++) {
      diffusionCoefficients(iv, idx) = Dcos[idx];
    }
  };

  // Launch the kernel over the input box. Not vectorizable: m_physics->computeCdrDiffusionCoefficients is a virtual
  // call per cell.
  BoxLoops::loop<D_DECL(1, 1, 1)>(a_cellBox, regularKernel);

  // Linearize back -- we had all the diffusion coefficients stored in the temporary data holder -- now put them in the
  // output data holders.
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    // The check here is important because the input FArrayBox points can be null if the species is not diffusive.
    if (solverIt()->isDiffusive()) {
      (*a_cdrDcoCell[idx]).setVal(0.0);
      (*a_cdrDcoCell[idx]).plus(diffusionCoefficients, idx, comp);
    }
  }
}

void
CdrPlasmaStepper::computeCdrDiffusionCellIrregular(Vector<EBCellFAB*>&       a_cdrDcoCell,
                                                   const Vector<EBCellFAB*>& a_cdrDensities,
                                                   const EBCellFAB&          a_electricFieldCell,
                                                   const RealVect&           a_dx,
                                                   const Real&               a_time,
                                                   const int                 a_lvl,
                                                   const DataIndex&          a_dit)
{
  CH_TIME(
    "CdrPlasmaStepper::computeCdrDiffusionCellIrregular(Vector<EBCellFAB*>x2, EBCellFAB, Real, Real, int DataIndex)");
  if (m_verbosity > 5) {
    pout()
      << "CdrPlasmaStepper::computeCdrDiffusionCellIrregular(Vector<EBCellFAB*>x2, EBCellFAB, Real, Real, int DataIndex)"
      << endl;
  }

  CH_assert(a_electricFieldCell.nComp() == SpaceDim);

  constexpr int comp = 0;

  constexpr Real zero = 0.0;

  // Number of CDR solvers
  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_cdrDcoCell.size() == numCdrSpecies);
  CH_assert(a_cdrDensities.size() == numCdrSpecies);

  // EBISBox and graph
  const EBISBox& ebisbox = a_electricFieldCell.getEBISBox();

  // Lower left corner (physical coordinates)
  const RealVect probLo = m_amr->getProbLo();

  // Things that are passed into CdrPlasmaPhysics, and the diffusion coefficients that it fills.
  Vector<Real> cdrDensities(numCdrSpecies, 0.0);
  Vector<Real> Dcos(numCdrSpecies, 0.0);

  // Which species are diffusive. The output data holders of the other species are nullptr.
  Vector<int> isDiffusive(numCdrSpecies, 0);

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    isDiffusive[solverIt.index()] = solverIt()->isDiffusive();
  }

  // The electric field and the densities hold the cell centroid values in the irregular cells.
  const EBCellFAB& Efield = a_electricFieldCell;

  // Irreegular kernel.
  auto irregularKernel = [&](const VolIndex& vof) -> void {
    const RealVect pos = probLo + Location::position(Location::Cell::Center, vof, ebisbox, a_dx);
    const RealVect E   = RealVect(D_DECL(Efield(vof, 0), Efield(vof, 1), Efield(vof, 2)));

    // Get CDR densities. They should also be on the centroid.
    for (int idx = 0; idx < numCdrSpecies; idx++) {
      cdrDensities[idx] = std::max(zero, (*a_cdrDensities[idx])(vof, comp));
    }

    // Let our nifty plasma physics framework take care of the diffusion coefficients.
    m_physics->computeCdrDiffusionCoefficients(Dcos, a_time, pos, E, cdrDensities);

    // Put the result in the correct diffusion coefficient data holder.
    for (int idx = 0; idx < numCdrSpecies; idx++) {
      if (isDiffusive[idx]) {
        (*a_cdrDcoCell[idx])(vof, comp) = Dcos[idx];
      }
    }
  };

  // Kernel region.
  VoFIterator& vofit = (*m_amr->getVofIterator(m_realm, m_phase)[a_lvl])[a_dit];

  // Launch the kernel.
  BoxLoops::loop(vofit, irregularKernel);
}

void
CdrPlasmaStepper::computeCdrDiffusionFace(Vector<EBAMRFluxData*>&       a_cdrDcoFace,
                                          const Vector<EBAMRCellData*>& a_cdrDensities,
                                          const EBAMRCellData&          a_electricFieldCell,
                                          const Real&                   a_time)
{
  CH_TIME(
    "CdrPlasmaStepper::computeCdrDiffusionFace(Vector<EBAMRFluxData*>, Vector<EBAMRCellData*>, EBAMRCellData, Real)");
  if (m_verbosity > 5) {
    pout()
      << "CdrPlasmaStepper::computeCdrDiffusionFace(Vector<EBAMRFluxData*>, Vector<EBAMRCellData*>, EBAMRCellData, Real)"
      << endl;
  }

  // clang-format off
  // TLDR: This is a routine for computing the CDR diffusion coefficients on face centers (not centroids!). It does so by first
  //       computing the diffusion coefficient on cell centers and then averaging those to face centers. To do this, we need
  //       to allocate some transient memory (which is automatically released).
  //
  //       The cell-to-face averaging will also fill one ghost face. This is important because the CDR solvers will interpolate
  //       face-centered fluxes to face centroids and will thus reach into one ghost face.
  // clang-format on

  CH_assert(a_electricFieldCell[0]->nComp() == SpaceDim);

  const int nComp = 1;

  // Number of CDR solvers
  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_cdrDcoFace.size() == numCdrSpecies);
  CH_assert(a_cdrDensities.size() == numCdrSpecies);

  // Cell-centered diffusion coefficients. computeCdrDiffusionCell takes a vector of data holders, so cdrDcoCell holds
  // shallow copies of the pooled temporaries.
  std::vector<Scratch<EBAMRCellData>> cdrDcoCellScratch;
  Vector<EBAMRCellData>               cdrDcoCell(numCdrSpecies);

  cdrDcoCellScratch.reserve(numCdrSpecies);

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    cdrDcoCellScratch.emplace_back(
      m_amr->fetchScratch<EBAMRCellData>(m_realm, m_cdr->getPhase(), nComp, m_amr->getNumberOfGhostCells()));
    cdrDcoCell[idx] = *cdrDcoCellScratch.back();
  }

  // Compute the diffusion coefficients on cell centers.
  this->computeCdrDiffusionCell(cdrDcoCell, a_cdrDensities, a_electricFieldCell, a_time);

  // Now compute face-centered things by taking the average of cell-centered things. Note that this will include
  // one ghost face because the CDR solvers will interpolate the face-centered diffusion coefficients to face centroids.
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const RefCountedPtr<CdrSolver>& solver = solverIt();

    // The check here is important because some EBAMRFluxData input pointers will be nullptr when the species is not
    // diffusive.
    if (solver->isDiffusive()) {
      const int idx = solverIt.index();

      // Set to something stupendously large to spot errors.
      DataOps::setValue(*a_cdrDcoFace[idx], std::numeric_limits<Real>::max());

      // Coarsen the cell-centered diffusion coefficient before averaging to faces.
      m_amr->arithmeticAverage(cdrDcoCell[idx], m_realm, m_cdr->getPhase());
      m_amr->interpGhostPwl(cdrDcoCell[idx], m_realm, m_cdr->getPhase());

      // Average to cell faces. Note that this call also includes one ghost face.
      const int      tanGhost = 1;
      const Interval interv   = Interval(0, 0);
      const Average  average  = Average::Arithmetic;

      DataOps::averageCellToFace(*a_cdrDcoFace[idx],
                                 cdrDcoCell[idx],
                                 m_amr->getDomains(),
                                 tanGhost,
                                 interv,
                                 interv,
                                 average,
                                 m_amr->getFaceIteratorWithTangentialGhosts(m_realm, m_phase),
                                 m_amr->getDomainFaceIteratorWithTangentialGhosts(m_realm, m_phase, Side::Lo),
                                 m_amr->getDomainFaceIteratorWithTangentialGhosts(m_realm, m_phase, Side::Hi));
    }
  }
}

void
CdrPlasmaStepper::computeCdrDiffusionEb(Vector<EBAMRIVData*>&       a_cdrDcoEB,
                                        const Vector<EBAMRIVData*>& a_cdrDensitiesEB,
                                        const EBAMRIVData&          a_electricFieldEB,
                                        const Real&                 a_time)
{
  CH_TIME("CdrPlasmaStepper::computeCdrDiffusionEb(Vector<EBAMRIVData*>x2, EBAMRIVData, Real)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeCdrDiffusionEb(Vector<EBAMRIVData*>x2, EBAMRIVData, Real)" << endl;
  }

  // clang-format off
  // TLDR: This is responsible for computing the CDR diffusion coefficients on EB faces. This is necessary because the finite-volume
  //       method needs it. This routine will go through each level and call an equivalent routine.
  // clang-format on

  CH_assert(a_electricFieldEB[0]->nComp() == SpaceDim);

  // Number of CDR species.
  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_cdrDcoEB.size() == numCdrSpecies);
  CH_assert(a_cdrDensitiesEB.size() == numCdrSpecies);

  // Level loop.
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {

    // Populate the level-view of the diffusion coefficients and CDR densities.
    Vector<LevelData<BaseIVFAB<Real>>*> cdrDcoEB(numCdrSpecies, nullptr);
    Vector<LevelData<BaseIVFAB<Real>>*> cdrDensitiesEB(numCdrSpecies, nullptr);

    for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
      const int idx = solverIt.index();

      cdrDcoEB[idx]       = (*a_cdrDcoEB[idx])[lvl];
      cdrDensitiesEB[idx] = (*a_cdrDensitiesEB[idx])[lvl];
    }

    // Call the level version.
    this->computeCdrDiffusionEb(cdrDcoEB, cdrDensitiesEB, *a_electricFieldEB[lvl], a_time, lvl);
  }
}

void
CdrPlasmaStepper::computeCdrDiffusionEb(Vector<LevelData<BaseIVFAB<Real>>*>&       a_cdrDcoEB,
                                        const Vector<LevelData<BaseIVFAB<Real>>*>& a_cdrDensitiesEB,
                                        const LevelData<BaseIVFAB<Real>>&          a_electricFieldEB,
                                        const Real&                                a_time,
                                        const int                                  a_lvl)
{
  CH_TIME("CdrPlasmaStepper::computeCdrDiffusionEb(Vector<LD<BaseIVFAB<Real> >* >x2, LD<BaseIVFAB<Real> >, Real, int)");
  if (m_verbosity > 5) {
    pout()
      << "CdrPlasmaStepper::computeCdrDiffusionEb(Vector<LD<BaseIVFAB<Real> >* >x2, LD<BaseIVFAB<Real> >, Real, int)"
      << endl;
  }

  // clang-format off
  // TLDR: This is the level version which computes the CDR diffusion coefficients on EB centroids. It will go through all patches and
  //       call an irregular kernel.
  // clang-format on

  CH_assert(a_electricFieldEB.nComp() == SpaceDim);

  constexpr int  comp = 0;
  constexpr Real zero = 0.0;

  // Number of CDR solvers
  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_cdrDcoEB.size() == numCdrSpecies);
  CH_assert(a_cdrDensitiesEB.size() == numCdrSpecies);

  // Physical coordinates of lower left corner
  const RealVect probLo = m_amr->getProbLo();

  // Which species are diffusive. The output data holders of the other species are nullptr.
  Vector<int> isDiffusive(numCdrSpecies, 0);

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    isDiffusive[solverIt.index()] = solverIt()->isDiffusive();
  }

  // Grids on this level.
  const DisjointBoxLayout& dbl   = m_amr->getGrids(m_realm)[a_lvl];
  const DataIterator&      dit   = dbl.dataIterator();
  const EBISLayout&        ebisl = m_amr->getEBISLayout(m_realm, m_cdr->getPhase())[a_lvl];
  const RealVect           dx    = m_amr->getDx()[a_lvl];

  // Grid patch loop.
  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    // This is passed into the plasma kinetics framework, which fills the diffusion coefficients.
    Vector<Real> cdrDensitiesEB(numCdrSpecies, 0.0);
    Vector<Real> Dcos(numCdrSpecies, 0.0);

    const EBISBox& ebisbox = ebisl[din];

    // Electric field in this grid patch.
    const BaseIVFAB<Real>& electricFieldPatchEB = a_electricFieldEB[din];

    // Irregular kernel.
    auto irregularKernel = [&](const VolIndex& vof) -> void {
      // Physical coordinates and electric field.
      const RealVect pos = probLo + Location::position(Location::Cell::Boundary, vof, ebisbox, dx);
      const RealVect E   = RealVect(
        D_DECL(electricFieldPatchEB(vof, 0), electricFieldPatchEB(vof, 1), electricFieldPatchEB(vof, 2)));

      // Construct the CDR densities on the EB -- it needs to be in a form understandable by CdrPlasmaPhysics
      for (int idx = 0; idx < numCdrSpecies; idx++) {
        const Real phi = (*a_cdrDensitiesEB[idx])[din](vof, comp);

        cdrDensitiesEB[idx] = std::max(zero, phi);
      }

      // Call our nifty plasma kinetics framework for computing the diffusion coefficients.
      m_physics->computeCdrDiffusionCoefficients(Dcos, a_time, pos, E, cdrDensitiesEB);

      // CdrPlasmaPhysics fills the diffusion coefficients in the definition order -- we need to put the coefficients
      // in the solver data holders now.
      for (int idx = 0; idx < numCdrSpecies; idx++) {
        if (isDiffusive[idx]) {
          (*a_cdrDcoEB[idx])[din](vof, comp) = Dcos[idx];
        }
      }
    };

    // Kernel region.
    VoFIterator& vofit = (*m_amr->getVofIterator(m_realm, m_phase)[a_lvl])[din];

    // Launch the kernel.
    BoxLoops::loop(vofit, irregularKernel);
  }
}

void
CdrPlasmaStepper::computeCdrDriftVelocities()
{
  CH_TIME("CdrPlasmaStepper::computeCdrDriftVelocities()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeCdrDriftVelocities()" << endl;
  }

  // Compute the electric field first.
  Scratch<EBAMRCellData> E = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                m_cdr->getPhase(),
                                                                SpaceDim,
                                                                m_amr->getNumberOfGhostCells());
  this->computeElectricField(E, m_cdr->getPhase(), m_fieldSolver->getPotential());

  // Get handle to CDR drift velocities and densities.
  Vector<EBAMRCellData*>       cdrVelocities = m_cdr->getVelocities();
  const Vector<EBAMRCellData*> cdrDensities  = m_cdr->getPhis();

  // Call the other version.
  this->computeCdrDriftVelocities(cdrVelocities, cdrDensities, E, m_time);
}

void
CdrPlasmaStepper::computeCdrDriftVelocities(Vector<EBAMRCellData*>&       a_cdrVelocities,
                                            const Vector<EBAMRCellData*>& a_cdrDensities,
                                            const EBAMRCellData&          a_electricField,
                                            const Real&                   a_time)
{
  CH_TIME("CdrPlasmaStepper::computeCdrDriftVelocities(Vector<EBAMRCellData*>x2, EBAMRCellData, Real)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeCdrDriftVelocities(Vector<EBAMRCellData*>x2, EBAMRCellData, Real)" << endl;
  }

  // Number of CDR solvers/species.
  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_electricField[0]->nComp() == SpaceDim);
  CH_assert(a_cdrVelocities.size() == numCdrSpecies);
  CH_assert(a_cdrDensities.size() == numCdrSpecies);

  // Level loop -- we will just call the level version.
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {

    // Vectors for exposing the data on each level.
    Vector<LevelData<EBCellFAB>*> cdrVelocities(numCdrSpecies, nullptr);
    Vector<LevelData<EBCellFAB>*> cdrDensities(numCdrSpecies, nullptr);

    // Fetch data on each level.
    for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
      const int idx = solverIt.index();

      cdrVelocities[idx] = (*a_cdrVelocities[idx])[lvl];
      cdrDensities[idx]  = (*a_cdrDensities[idx])[lvl];
    }

    // Call the level version.
    this->computeCdrDriftVelocities(cdrVelocities, cdrDensities, *a_electricField[lvl], lvl, a_time);
  }

  // Coarsen and update ghost cells
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    if (solverIt()->isMobile()) {
      m_amr->arithmeticAverage(*a_cdrVelocities[idx], m_realm, m_cdr->getPhase());
      m_amr->interpGhostPwl(*a_cdrVelocities[idx], m_realm, m_cdr->getPhase());
    }
  }
}

void
CdrPlasmaStepper::computeCdrDriftVelocities(Vector<LevelData<EBCellFAB>*>&       a_cdrVelocities,
                                            const Vector<LevelData<EBCellFAB>*>& a_cdrDensities,
                                            const LevelData<EBCellFAB>&          a_electricField,
                                            const int                            a_lvl,
                                            const Real&                          a_time)
{
  CH_TIME("CdrPlasmaStepper::computeCdrDriftVelocities(Vector<LD<EBCellFAB>*>x2, LD<EBCellFAB>, int, Real)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeCdrDriftVelocities(Vector<LD<EBCellFAB>*>x2, LD<EBCellFAB>, int, Real)" << endl;
  }

  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_electricField.nComp() == SpaceDim);
  CH_assert(a_cdrVelocities.size() == numCdrSpecies);
  CH_assert(a_cdrDensities.size() == numCdrSpecies);

  // Grid level and resolution
  const DisjointBoxLayout& dbl = m_amr->getGrids(m_realm)[a_lvl];
  const DataIterator&      dit = dbl.dataIterator();
  const RealVect           dx  = m_amr->getDx()[a_lvl];

  // The irregular kernels need the electric field and the densities on the cell centroids. Interpolate them once for
  // the whole level, into temporaries from the scratch pool.
  Scratch<LevelData<EBCellFAB>> centroidField = m_amr->fetchLevelScratch(m_realm,
                                                                         m_phase,
                                                                         a_lvl,
                                                                         SpaceDim,
                                                                         a_electricField.ghostVect()[0]);

  m_amr->interpToCentroids(*centroidField, a_electricField, m_realm, m_phase, a_lvl);

  std::vector<Scratch<LevelData<EBCellFAB>>> centroidDensities;

  centroidDensities.reserve(numCdrSpecies);

  for (int idx = 0; idx < numCdrSpecies; idx++) {
    centroidDensities.emplace_back(
      m_amr->fetchLevelScratch(m_realm, m_phase, a_lvl, 1, a_cdrDensities[idx]->ghostVect()[0]));

    m_amr->interpToCentroids(*centroidDensities.back(), *a_cdrDensities[idx], m_realm, m_phase, a_lvl);
  }

  // Grid loop
  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    // Computational region.
    const Box cellBox = dbl[din];

    // Data holding velocities and densities on each grid patch.
    Vector<EBCellFAB*> cdrVelocities(numCdrSpecies, nullptr);
    Vector<EBCellFAB*> cdrDensities(numCdrSpecies, nullptr);

    Vector<FArrayBox*> cdrVelocitiesFAB(numCdrSpecies, nullptr);
    Vector<FArrayBox*> cdrDensitiesFAB(numCdrSpecies, nullptr);

    // Data holding the electric field.
    const EBCellFAB& electricField    = a_electricField[din];
    const FArrayBox& electricFieldFAB = electricField.getFArrayBox();

    // Populate the patch data.
    for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
      const int idx = solverIt.index();

      // If the species is mobile we fetch the data holding it's cell centered velocity. If it's not, the data holder
      // will be nullptr (because the solver did not allocate the data).
      if (solverIt()->isMobile()) {
        cdrVelocities[idx]    = &(*a_cdrVelocities[idx])[din];
        cdrVelocitiesFAB[idx] = &(cdrVelocities[idx]->getFArrayBox());
      }

      // Densities -- this is always allocated.
      cdrDensities[idx]    = &(*a_cdrDensities[idx])[din];
      cdrDensitiesFAB[idx] = &(cdrDensities[idx]->getFArrayBox());
    }

    // Call the regular version. This will also do irregular cells but we have to redo those below (because there might
    // be multicells here, also).
    this->computeCdrDriftVelocitiesRegular(cdrVelocitiesFAB, cdrDensitiesFAB, electricFieldFAB, cellBox, a_time, dx);

    // Do the irregular and multi-valued cells, using the data on the cell centroids.
    Vector<EBCellFAB*> centroidDensitiesPatch(numCdrSpecies, nullptr);

    for (int idx = 0; idx < numCdrSpecies; idx++) {
      centroidDensitiesPatch[idx] = &(*centroidDensities[idx])[din];
    }

    this->computeCdrDriftVelocitiesIrregular(cdrVelocities,
                                             centroidDensitiesPatch,
                                             (*centroidField)[din],
                                             a_time,
                                             dx,
                                             a_lvl,
                                             din);

    // Velocities in covered cells are always bogus.
    for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
      const int idx = solverIt.index();

      // If it's mobile, set all velocity components to zero in the cut-cells.
      if (solverIt()->isMobile()) {
        for (int dir = 0; dir < SpaceDim; dir++) {
          cdrVelocities[idx]->setCoveredCellVal(0.0, dir);
        }
      }
    }
  }
}

void
CdrPlasmaStepper::computeCdrDriftVelocitiesRegular(Vector<FArrayBox*>&       a_cdrVelocities,
                                                   const Vector<FArrayBox*>& a_cdrDensities,
                                                   const FArrayBox&          a_electricField,
                                                   const Box&                a_cellBox,
                                                   const Real&               a_time,
                                                   const RealVect&           a_dx)
{
  CH_TIME("CdrPlasmaStepper::computeCdrDriftVelocitiesRegular(Vector<FArrayBox*>x2, FArrayBox, Box, Real, Real)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeCdrDriftVelocitiesRegular(Vector<FArrayBox*>x2, FArrayBox, Box, Real, Real)"
           << endl;
  }

  // TLDR: This code will go through all single-valued grid cells and compute the drift velocities from our nifty
  //       little plasma physics framework.

  constexpr int  comp = 0;
  constexpr Real zero = 0.0;

  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_cdrVelocities.size() == numCdrSpecies);
  CH_assert(a_cdrDensities.size() == numCdrSpecies);
  CH_assert(a_electricField.nComp() == SpaceDim);

  // Lower-left corner in physical coordinates.
  const RealVect probLo = m_amr->getProbLo();

  // To be populated in each grid cell.
  Vector<Real>     cdrDensities(numCdrSpecies, 0.0);
  Vector<RealVect> velocities(numCdrSpecies, RealVect::Zero);

  // Which species are mobile. The output data holders of the other species are nullptr.
  Vector<int> isMobile(numCdrSpecies, 0);

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    isMobile[solverIt.index()] = solverIt()->isMobile();
  }

  // Regular kernel. This will fill the velocities in all the input cells.
  auto regularKernel = [&](const IntVect& iv) -> void {
    // Physical position and electric field
    const RealVect pos = probLo + (0.5 * RealVect::Unit + RealVect(iv)) * a_dx;
    const RealVect E   = RealVect(D_DECL(a_electricField(iv, 0), a_electricField(iv, 1), a_electricField(iv, 2)));

    // Get all the densities in this grid cell.
    for (int idx = 0; idx < numCdrSpecies; idx++) {
      const Real phi = (*a_cdrDensities[idx])(iv, comp);

      cdrDensities[idx] = std::max(phi, zero);
    }

    // Compute velocities
    m_physics->computeCdrDriftVelocities(velocities, a_time, pos, E, cdrDensities);

    // Put velocities in the appropriate place.
    for (int idx = 0; idx < numCdrSpecies; idx++) {
      // The check here is important because if the solver was not mobile then the memory for the velocity data holder
      // was not allocated either.
      if (isMobile[idx]) {
        for (int dir = 0; dir < SpaceDim; dir++) {
          (*a_cdrVelocities[idx])(iv, dir) = velocities[idx][dir];
        }
      }
    }
  };

  // Launch the kernel. Not vectorizable: m_physics->computeCdrDriftVelocities is a virtual call per cell.
  BoxLoops::loop<D_DECL(1, 1, 1)>(a_cellBox, regularKernel);
}

void
CdrPlasmaStepper::computeCdrDriftVelocitiesIrregular(Vector<EBCellFAB*>&       a_cdrVelocities,
                                                     const Vector<EBCellFAB*>& a_cdrDensities,
                                                     const EBCellFAB&          a_electricField,
                                                     const Real&               a_time,
                                                     const RealVect&           a_dx,
                                                     const int                 a_lvl,
                                                     const DataIndex&          a_dit)
{
  CH_TIME(
    "CdrPlasmaStepper::computeCdrDriftVelocitiesIrregular(Vector<EBCellFAB*>x2, EBCellFAB, Real, Real, int, DataIndex)");
  if (m_verbosity > 5) {
    pout()
      << "CdrPlasmaStepper::computeCdrDriftVelocitiesIrregular(Vector<EBCellFAB*>x2, EBCellFAB, Real, Real, int, DataIndex)"
      << endl;
  }

  // TLDR: This will compute the drift velocities in each irregular grid cell. This also includes multi-valued cells if
  // they are there.
  constexpr int  comp = 0;
  constexpr Real zero = 0.0;

  // Number of CDR solvers.
  const int numCdrSpecies = m_physics->getNumCdrSpecies();

  CH_assert(a_cdrVelocities.size() == numCdrSpecies);
  CH_assert(a_cdrDensities.size() == numCdrSpecies);
  CH_assert(a_electricField.nComp() == SpaceDim);

  // Lower-left corner in physical coordinates.
  const RealVect probLo = m_amr->getProbLo();

  // EB box
  const EBISBox& ebisBox = a_electricField.getEBISBox();

  // CDR densities -- will be populated in each grid cell. The velocities are filled by m_physics.
  Vector<Real>     cdrDensities(numCdrSpecies, 0.0);
  Vector<RealVect> velocities(numCdrSpecies, RealVect::Zero);

  // Which species are mobile. The output data holders of the other species are nullptr.
  Vector<int> isMobile(numCdrSpecies, 0);

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    isMobile[solverIt.index()] = solverIt()->isMobile();
  }

  // The electric field and the densities hold the cell centroid values in the irregular cells.
  const EBCellFAB& Efield = a_electricField;

  // Irregular kernel.
  auto irregularKernel = [&](const VolIndex& vof) -> void {
    const RealVect pos = probLo + Location::position(Location::Cell::Center, vof, ebisBox, a_dx);
    const RealVect E   = RealVect(D_DECL(Efield(vof, 0), Efield(vof, 1), Efield(vof, 2)));

    // Get CDR densities. They should also be on the centroid.
    for (int idx = 0; idx < numCdrSpecies; idx++) {
      cdrDensities[idx] = std::max(zero, (*a_cdrDensities[idx])(vof, comp));
    }

    // Plasma physics framework computes the velocities.
    m_physics->computeCdrDriftVelocities(velocities, a_time, pos, E, cdrDensities);

    // Put velocities in the appropriate place.
    for (int idx = 0; idx < numCdrSpecies; idx++) {
      if (isMobile[idx]) {
        // Set each velocity component.
        for (int dir = 0; dir < SpaceDim; dir++) {
          (*a_cdrVelocities[idx])(vof, dir) = velocities[idx][dir];
        }
      }
    }
  };

  // Kernel region
  VoFIterator& vofit = (*m_amr->getVofIterator(m_realm, m_phase)[a_lvl])[a_dit];

  // Launch the kernel
  BoxLoops::loop(vofit, irregularKernel);
}

void
CdrPlasmaStepper::computeCdrFluxes(Vector<EBAMRIVData*>&       a_cdrFluxesEB,
                                   const Vector<EBAMRIVData*>& a_extrapCdrFluxes,
                                   const Vector<EBAMRIVData*>& a_extrapCdrDensities,
                                   const Vector<EBAMRIVData*>& a_extrapCdrVelocities,
                                   const Vector<EBAMRIVData*>& a_extrapCdrGradients,
                                   const Vector<EBAMRIVData*>& a_extrapRteFluxes,
                                   const EBAMRIVData&          a_electricField,
                                   const Real&                 a_time)
{
  CH_TIME("CdrPlasmaStepper::computeCdrFluxes(Vector<EBAMRIVData*>x6, EBAMRIVData, Real)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeCdrFluxes(Vector<EBAMRIVData*>x6, EBAMRIVData, Real)" << endl;
  }

  // TLDR: This is the coupling function that computes the CDR fluxes on EB grid cells. It will call the level version.

  // Number of CDR and RTE species.
  const int numCdrSpecies = m_physics->getNumCdrSpecies();
  const int numRteSpecies = m_physics->getNumRtSpecies();

  // Basic assertions.
  CH_assert(a_cdrFluxesEB.size() == numCdrSpecies);
  CH_assert(a_extrapCdrFluxes.size() == numCdrSpecies);
  CH_assert(a_extrapCdrDensities.size() == numCdrSpecies);
  CH_assert(a_extrapCdrVelocities.size() == numCdrSpecies);
  CH_assert(a_extrapCdrGradients.size() == numCdrSpecies);
  CH_assert(a_extrapRteFluxes.size() == numRteSpecies);
  CH_assert(a_electricField[0]->nComp() == SpaceDim);

  // Go through each grid level.
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    Vector<LevelData<BaseIVFAB<Real>>*> cdrFluxes(numCdrSpecies, nullptr);
    Vector<LevelData<BaseIVFAB<Real>>*> extrapCdrFluxes(numCdrSpecies, nullptr);
    Vector<LevelData<BaseIVFAB<Real>>*> extrapCdrDensities(numCdrSpecies, nullptr);
    Vector<LevelData<BaseIVFAB<Real>>*> extrapCdrVelocities(numCdrSpecies, nullptr);
    Vector<LevelData<BaseIVFAB<Real>>*> extrapCdrGradients(numCdrSpecies, nullptr);
    Vector<LevelData<BaseIVFAB<Real>>*> extrapRteFluxes(numRteSpecies, nullptr);

    // Populate the level data for the CDR quantities.
    for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
      const int idx = solverIt.index();

      cdrFluxes[idx]           = (*a_cdrFluxesEB[idx])[lvl];
      extrapCdrFluxes[idx]     = (*a_extrapCdrFluxes[idx])[lvl];
      extrapCdrDensities[idx]  = (*a_extrapCdrDensities[idx])[lvl];
      extrapCdrVelocities[idx] = (*a_extrapCdrVelocities[idx])[lvl];
      extrapCdrGradients[idx]  = (*a_extrapCdrGradients[idx])[lvl];
    }

    // Populate the level data for the RTE quantities.
    for (auto solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
      const int idx = solverIt.index();

      extrapRteFluxes[idx] = (*a_extrapRteFluxes[idx])[lvl];
    }

    // Now call the level version
    this->computeCdrFluxes(cdrFluxes,
                           extrapCdrFluxes,
                           extrapCdrDensities,
                           extrapCdrVelocities,
                           extrapCdrGradients,
                           extrapRteFluxes,
                           *a_electricField[lvl],
                           a_time,
                           lvl);
  }
}

void
CdrPlasmaStepper::computeCdrFluxes(Vector<LevelData<BaseIVFAB<Real>>*>&       a_cdrFluxesEB,
                                   const Vector<LevelData<BaseIVFAB<Real>>*>& a_extrapCdrFluxes,
                                   const Vector<LevelData<BaseIVFAB<Real>>*>& a_extrapCdrDensities,
                                   const Vector<LevelData<BaseIVFAB<Real>>*>& a_extrapCdrVelocities,
                                   const Vector<LevelData<BaseIVFAB<Real>>*>& a_extrapCdrGradients,
                                   const Vector<LevelData<BaseIVFAB<Real>>*>& a_extrapRteFluxes,
                                   const LevelData<BaseIVFAB<Real>>&          a_electricField,
                                   const Real&                                a_time,
                                   const int                                  a_lvl)
{
  CH_TIME("CdrPlasmaStepper::computeCdrFluxes(Vector<LD<BaseIVFAB<Real> >*>x6, LD<BaseIVFAB<Real> >, Real)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeCdrFluxes(Vector<LD<BaseIVFAB<Real> >*>x6, LD<BaseIVFAB<Real> >, Real)" << endl;
  }

  constexpr int comp = 0;

  // Number of CDR and RTE species.
  const int numCdrSpecies = m_physics->getNumCdrSpecies();
  const int numRteSpecies = m_physics->getNumRtSpecies();

  // Basic assertions.
  CH_assert(a_cdrFluxesEB.size() == numCdrSpecies);
  CH_assert(a_extrapCdrFluxes.size() == numCdrSpecies);
  CH_assert(a_extrapCdrDensities.size() == numCdrSpecies);
  CH_assert(a_extrapCdrVelocities.size() == numCdrSpecies);
  CH_assert(a_extrapCdrGradients.size() == numCdrSpecies);
  CH_assert(a_extrapRteFluxes.size() == numRteSpecies);
  CH_assert(a_electricField.nComp() == SpaceDim);

  // Lower left corner (physical coordinates).
  const RealVect probLo = m_amr->getProbLo();

  // Grids and EB information on this level.
  const DisjointBoxLayout& dbl   = m_amr->getGrids(m_realm)[a_lvl];
  const DataIterator&      dit   = dbl.dataIterator();
  const EBISLayout&        ebisl = m_amr->getEBISLayout(m_realm, m_cdr->getPhase())[a_lvl];
  const RealVect           dx    = m_amr->getDx()[a_lvl];
  const MFLevelGrid&       mflg  = *(m_amr->getMFLevelGrid(m_realm)[a_lvl]);

  // Patch loop
  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box&     cellBox = dbl[din];
    const EBISBox& ebisBox = ebisl[din];
    const EBGraph& ebgraph = ebisBox.getEBGraph();

    // These are the dielectric and electrode cells in the current grid patch. They form a complete set of
    // cut-cells.
    const IntVectSet& dielectricCells = mflg.interfaceRegion(cellBox, din);
    const IntVectSet& electrodeCells  = ebisBox.getIrregIVS(cellBox) - dielectricCells;

    // Electric field in this patch.
    const BaseIVFAB<Real>& electricField = a_electricField[din];

    // Things that will be passed into our nifty little plasma physics framework.
    Vector<Real> extrapCdrFluxes(numCdrSpecies, 0.0);
    Vector<Real> extrapCdrDensities(numCdrSpecies, 0.0);
    Vector<Real> extrapCdrVelocities(numCdrSpecies, 0.0);
    Vector<Real> extrapCdrGradients(numCdrSpecies, 0.0);
    Vector<Real> extrapRteFluxes(numRteSpecies, 0.0);

    // The EB fluxes that the plasma physics framework fills.
    Vector<Real> cdrFluxes(numCdrSpecies, 0.0);

    // Kernel for generating boundary conditions on an electrode cut-cell. This kernel will call the CdrPlasmaPhysics
    // routine which computes the electrode EB boundary fluxes.
    auto electrodeKernel = [&](const VolIndex& vof) -> void {
      // Position, normal vector, and electric field.
      const RealVect pos    = probLo + Location::position(Location::Cell::Boundary, vof, ebisBox, dx);
      const RealVect normal = ebisBox.normal(vof);
      const RealVect E      = RealVect(D_DECL(electricField(vof, 0), electricField(vof, 1), electricField(vof, 2)));

      // Populate the CDR related quantities.
      for (int idx = 0; idx < numCdrSpecies; idx++) {
        extrapCdrFluxes[idx]     = (*a_extrapCdrFluxes[idx])[din](vof, comp);
        extrapCdrDensities[idx]  = (*a_extrapCdrDensities[idx])[din](vof, comp);
        extrapCdrVelocities[idx] = (*a_extrapCdrVelocities[idx])[din](vof, comp);
        extrapCdrGradients[idx]  = (*a_extrapCdrGradients[idx])[din](vof, comp);
      }

      // Populate the RTE related quantities.
      for (int idx = 0; idx < numRteSpecies; idx++) {
        extrapRteFluxes[idx] = (*a_extrapRteFluxes[idx])[din](vof, comp);
      }

      // Compute the CDR fluxes using our framework.
      m_physics->computeCdrElectrodeFluxes(cdrFluxes,
                                           a_time,
                                           pos,
                                           normal,
                                           E,
                                           extrapCdrDensities,
                                           extrapCdrVelocities,
                                           extrapCdrGradients,
                                           extrapRteFluxes,
                                           extrapCdrFluxes);

      // Put the fluxes in their respective place
      for (int idx = 0; idx < numCdrSpecies; idx++) {
        (*a_cdrFluxesEB[idx])[din](vof, comp) = cdrFluxes[idx];
      }
    };

    // Kernel for generating boundary conditions on a dielectric cut-cell. This kernel will call the CdrPlasmaPhysics
    // routine which computes the dielectric EB boundary fluxes.
    auto dielectricKernel = [&](const VolIndex& vof) -> void {
      // Position, normal vector, and electric field.
      const RealVect pos    = probLo + Location::position(Location::Cell::Boundary, vof, ebisBox, dx);
      const RealVect normal = ebisBox.normal(vof);
      const RealVect E      = RealVect(D_DECL(electricField(vof, 0), electricField(vof, 1), electricField(vof, 2)));

      // Populate the CDR related quantities.
      for (int idx = 0; idx < numCdrSpecies; idx++) {
        extrapCdrFluxes[idx]     = (*a_extrapCdrFluxes[idx])[din](vof, comp);
        extrapCdrDensities[idx]  = (*a_extrapCdrDensities[idx])[din](vof, comp);
        extrapCdrVelocities[idx] = (*a_extrapCdrVelocities[idx])[din](vof, comp);
        extrapCdrGradients[idx]  = (*a_extrapCdrGradients[idx])[din](vof, comp);
      }

      // Populate the RTE related quantities.
      for (int idx = 0; idx < numRteSpecies; idx++) {
        extrapRteFluxes[idx] = (*a_extrapRteFluxes[idx])[din](vof, comp);
      }

      // Compute the CDR fluxes using our framework.
      m_physics->computeCdrDielectricFluxes(cdrFluxes,
                                            a_time,
                                            pos,
                                            normal,
                                            E,
                                            extrapCdrDensities,
                                            extrapCdrVelocities,
                                            extrapCdrGradients,
                                            extrapRteFluxes,
                                            extrapCdrFluxes);

      // Put the fluxes in their respective place
      for (int idx = 0; idx < numCdrSpecies; idx++) {
        (*a_cdrFluxesEB[idx])[din](vof, comp) = cdrFluxes[idx];
      }
    };

    // Kernel regions.
    VoFIterator vofitElectrode(electrodeCells, ebgraph);
    VoFIterator vofitDielectric(dielectricCells, ebgraph);

    // Launch the kernels
    BoxLoops::loop(vofitElectrode, electrodeKernel);
    BoxLoops::loop(vofitDielectric, dielectricKernel);
  }
}

void
CdrPlasmaStepper::computeCdrDomainFluxes(Vector<EBAMRIFData*>&       a_cdrFluxes,
                                         const Vector<EBAMRIFData*>& a_extrapCdrFluxes,
                                         const Vector<EBAMRIFData*>& a_extrapCdrDensities,
                                         const Vector<EBAMRIFData*>& a_extrapCdrVelocities,
                                         const Vector<EBAMRIFData*>& a_extrapCdrGradients,
                                         const Vector<EBAMRIFData*>& a_extrapRteFluxes,
                                         const EBAMRIFData&          a_electricField,
                                         const Real&                 a_time)
{
  CH_TIME("CdrPlasmaStepper::computeCdrDomainFluxes(Vector<EBAMRIFData*>x6, EBAMRIFData, Real)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeCdrDomainFluxes(Vector<EBAMRIFData*>x6, EBAMRIFData, Real)" << endl;
  }

  // Number of CDR and RTE solvers that we have.
  const int numCdrSpecies = m_physics->getNumCdrSpecies();
  const int numRteSpecies = m_physics->getNumRtSpecies();

  CH_assert(a_cdrFluxes.size() == numCdrSpecies);
  CH_assert(a_extrapCdrFluxes.size() == numCdrSpecies);
  CH_assert(a_extrapCdrVelocities.size() == numCdrSpecies);
  CH_assert(a_extrapCdrVelocities.size() == numCdrSpecies);
  CH_assert(a_extrapCdrGradients.size() == numCdrSpecies);
  CH_assert(a_extrapRteFluxes.size() == numRteSpecies);

  // Level loop.
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {

    // Holders where we populate pointers to level-data.
    Vector<LevelData<DomainFluxIFFAB>*> cdrFluxes(numCdrSpecies, nullptr);
    Vector<LevelData<DomainFluxIFFAB>*> extrapCdrFluxes(numCdrSpecies, nullptr);
    Vector<LevelData<DomainFluxIFFAB>*> extrapCdrDensities(numCdrSpecies, nullptr);
    Vector<LevelData<DomainFluxIFFAB>*> extrapCdrVelocities(numCdrSpecies, nullptr);
    Vector<LevelData<DomainFluxIFFAB>*> extrapCdrGradients(numCdrSpecies, nullptr);
    Vector<LevelData<DomainFluxIFFAB>*> extrapRteFluxes(numRteSpecies, nullptr);

    // Populate the CDR species stuff. Note that if species are immobile, we can have
    // that the velocity pointers exist but don't point to valid memory blocks (because the memory is not allocated).
    // This is by design because we don't allocate memory for drift velocities if they are not used.
    for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
      const int idx = solverIt.index();

      cdrFluxes[idx]           = (*a_cdrFluxes[idx])[lvl];
      extrapCdrFluxes[idx]     = (*a_extrapCdrFluxes[idx])[lvl];
      extrapCdrDensities[idx]  = (*a_extrapCdrDensities[idx])[lvl];
      extrapCdrVelocities[idx] = (*a_extrapCdrVelocities[idx])[lvl];
      extrapCdrGradients[idx]  = (*a_extrapCdrGradients[idx])[lvl];
    }

    // Populated the RTE things. This means the fluxes on the domain faces.
    for (auto solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
      const int idx = solverIt.index();

      extrapRteFluxes[idx] = (*a_extrapRteFluxes[idx])[lvl];
    }

    // Call the level version
    this->computeCdrDomainFluxes(cdrFluxes,
                                 extrapCdrFluxes,
                                 extrapCdrDensities,
                                 extrapCdrVelocities,
                                 extrapCdrGradients,
                                 extrapRteFluxes,
                                 *a_electricField[lvl],
                                 a_time,
                                 lvl);
  }
}

void
CdrPlasmaStepper::computeCdrDomainFluxes(Vector<LevelData<DomainFluxIFFAB>*>        a_cdrFluxes,
                                         const Vector<LevelData<DomainFluxIFFAB>*>& a_extrapCdrFluxes,
                                         const Vector<LevelData<DomainFluxIFFAB>*>& a_extrapCdrDensities,
                                         const Vector<LevelData<DomainFluxIFFAB>*>& a_extrapCdrVelocities,
                                         const Vector<LevelData<DomainFluxIFFAB>*>& a_extrapCdrGradients,
                                         const Vector<LevelData<DomainFluxIFFAB>*>& a_extrapRteFluxes,
                                         const LevelData<DomainFluxIFFAB>&          a_electricField,
                                         const Real&                                a_time,
                                         const int                                  a_lvl)
{
  CH_TIME("CdrPlasmaStepper::computeCdrDomainFluxes(Vector<LD<DomainFluxIFFAB>*>x6, DomainFluxIFFAB, Real, int)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeCdrDomainFluxes(Vector<LD<DomainFluxIFFAB>*>x6, DomainFluxIFFAB, Real, int)"
           << endl;
  }

  constexpr int comp = 0;

  // Number of CDR and RTE solvers that we have.
  const int numCdrSpecies = m_physics->getNumCdrSpecies();
  const int numRteSpecies = m_physics->getNumRtSpecies();

  CH_assert(a_cdrFluxes.size() == numCdrSpecies);
  CH_assert(a_extrapCdrFluxes.size() == numCdrSpecies);
  CH_assert(a_extrapCdrVelocities.size() == numCdrSpecies);
  CH_assert(a_extrapCdrVelocities.size() == numCdrSpecies);
  CH_assert(a_extrapCdrGradients.size() == numCdrSpecies);
  CH_assert(a_extrapRteFluxes.size() == numRteSpecies);

  // Fetch various grid information on this level. I.e, the box distribution, the EB description, resolution, and
  // physical corner.
  const DisjointBoxLayout& dbl    = m_amr->getGrids(m_realm)[a_lvl];
  const DataIterator&      dit    = dbl.dataIterator();
  const EBISLayout&        ebisl  = m_amr->getEBISLayout(m_realm, m_cdr->getPhase())[a_lvl];
  const RealVect           dx     = m_amr->getDx()[a_lvl];
  const RealVect           probLo = m_amr->getProbLo();

  // Cached iterators over the domain faces of each valid box.
  LayoutData<std::array<FaceIterator, SpaceDim>>& domainFacesLo = *m_amr->getDomainFaceIterator(m_realm,
                                                                                                m_cdr->getPhase(),
                                                                                                Side::Lo)[a_lvl];
  LayoutData<std::array<FaceIterator, SpaceDim>>& domainFacesHi = *m_amr->getDomainFaceIterator(m_realm,
                                                                                                m_cdr->getPhase(),
                                                                                                Side::Hi)[a_lvl];

  // Iterate through patches on this level.
  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const EBISBox& ebisBox = ebisl[din];

    // These are data holders that we will pass into CdrPlasmaPhysics
    Vector<Real> extrapCdrFluxes(numCdrSpecies, 0.0);
    Vector<Real> extrapCdrDensities(numCdrSpecies, 0.0);
    Vector<Real> extrapCdrVelocities(numCdrSpecies, 0.0);
    Vector<Real> extrapCdrGradients(numCdrSpecies, 0.0);
    Vector<Real> extrapRteFluxes(numRteSpecies, 0.0);

    // The domain fluxes that CdrPlasmaPhysics fills.
    Vector<Real> fluxes(numCdrSpecies, 0.0);

    // Go through each coordinate direction
    for (int dir = 0; dir < SpaceDim; dir++) {

      // and then go through high/low side. On the inside of this loop we are visiting exactly one of the domain
      // edges/faces.
      for (SideIterator sit; sit.ok(); ++sit) {

        // Iterate through the domain faces of the valid box on this side.
        FaceIterator& faceit = (sit() == Side::Lo) ? domainFacesLo[din][dir] : domainFacesHi[din][dir];

        for (faceit.reset(); faceit.ok(); ++faceit) {

          // Note that we fill the fluxes on the face centers because CdrSolver will
          // interpolate those fluxes to the face centroids when it computes the divergences.
          const FaceIndex& face = faceit();
          const RealVect   pos  = probLo + Location::position(Location::Face::Center, face, ebisBox, dx);

          // Get the electric field on the current face.
          const RealVect E = RealVect(D_DECL((a_electricField)[din](dir, sit())(face, 0),
                                             (a_electricField)[din](dir, sit())(face, 1),
                                             (a_electricField)[din](dir, sit())(face, 2)));

          // Get the CDR densities on the current face.
          for (int idx = 0; idx < numCdrSpecies; idx++) {
            extrapCdrFluxes[idx]     = (*a_extrapCdrFluxes[idx])[din](dir, sit())(face, comp);
            extrapCdrDensities[idx]  = (*a_extrapCdrDensities[idx])[din](dir, sit())(face, comp);
            extrapCdrVelocities[idx] = (*a_extrapCdrVelocities[idx])[din](dir, sit())(face, comp);
            extrapCdrGradients[idx]  = (*a_extrapCdrGradients[idx])[din](dir, sit())(face, comp);
          }

          // Get the RTE fluxes on the current face.
          for (int idx = 0; idx < numRteSpecies; idx++) {
            extrapRteFluxes[idx] = (*a_extrapRteFluxes[idx])[din](dir, sit())(face, comp);
          }

          // Call CdrPlasmaPhysics -- it will compute the domain fluxes for us.
          m_physics->computeCdrDomainFluxes(fluxes,
                                            a_time,
                                            pos,
                                            dir,
                                            sit(),
                                            E,
                                            extrapCdrDensities,
                                            extrapCdrVelocities,
                                            extrapCdrGradients,
                                            extrapRteFluxes,
                                            extrapCdrFluxes);

          // Put fluxes back into the CDR solvers.
          for (int idx = 0; idx < numCdrSpecies; idx++) {
            (*a_cdrFluxes[idx])[din](dir, sit())(face, comp) = fluxes[idx];
          }
        }
      }
    }
  }
}

void
CdrPlasmaStepper::computeExtrapolatedFluxes(Vector<EBAMRIVData*>&         a_extrapCdrFluxesEB,
                                            const Vector<EBAMRCellData*>& a_cdrDensities,
                                            const Vector<EBAMRCellData*>& a_cdrVelocities,
                                            const phase::which_phase      a_phase)
{
  CH_TIME("CdrPlasmaStepper::computeExtrapolatedFluxes(Vector<EBAMRIVData*>, Vector<EBAMRCellData*>x2, phase)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeExtrapolatedFluxes(Vector<EBAMRIVData*>, Vector<EBAMRCellData*>x2, phase)"
           << endl;
  }

  // Number of CDR solvers that we have
  const int numCdrSolvers = m_physics->getNumCdrSpecies();

  CH_assert(a_extrapCdrFluxesEB.size() == numCdrSolvers);
  CH_assert(a_cdrDensities.size() == numCdrSolvers);
  CH_assert(a_cdrVelocities.size() == numCdrSolvers);

  // This is how we do it: We extrapolate everything to the BC first. Then we compute the flux and project it along the
  // EB. We do this because extrapolation stencils may have negative weights, and v*n may therefore nonphysically change
  // sign. Better to compute F = v_extrap*Max(0.0, phi_extrap) since we expect v to be "smooth" and phi_extrap to be a
  // noisy bastard

  // Allocate some data holders we can use for holding the fluxes.

  Scratch<EBAMRIVData> ebFlux = m_amr->fetchScratch<EBAMRIVData>(m_realm,
                                                                 a_phase,
                                                                 SpaceDim,
                                                                 m_amr->getNumberOfGhostCells());
  Scratch<EBAMRIVData> ebVel  = m_amr->fetchScratch<EBAMRIVData>(m_realm,
                                                                a_phase,
                                                                SpaceDim,
                                                                m_amr->getNumberOfGhostCells());
  Scratch<EBAMRIVData> ebPhi  = m_amr->fetchScratch<EBAMRIVData>(m_realm, a_phase, 1, m_amr->getNumberOfGhostCells());

  // Go through the CDR solvers.
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    RefCountedPtr<CdrSolver>& solver = solverIt();

    // If the solver is mobile we compute the extrapolated fluxes -- otherwise it is zero (this is only drift fluxes).
    if (solver->isMobile()) {

      // Compute the velocity and density on the EB.
      m_amr->interpToEB(ebVel, *a_cdrVelocities[idx], m_realm, a_phase);
      m_amr->interpToEB(ebPhi, *a_cdrDensities[idx], m_realm, a_phase);

      // No negative densities please.
      DataOps::floor(ebPhi, 0.0, m_amr->getVofIterator(m_realm, a_phase));

      // Now compute v*phi on the EB -- stored in an EBAMRIVData holder with SpaceDim components.
      DataOps::setValue(ebFlux, 0.0);
      DataOps::incr(ebFlux, ebVel, 1.0, m_amr->getVofIterator(m_realm, a_phase));
      DataOps::multiplyScalar(ebFlux, ebPhi, m_amr->getVofIterator(m_realm, a_phase));

      // Project the flux in order to only get the normal component.
      this->projectFlux(*a_extrapCdrFluxesEB[idx], ebFlux);

      // Synchronize with deeper levels.
      m_amr->conservativeAverage(*a_extrapCdrFluxesEB[idx], m_realm, a_phase);
    }
    else {
      DataOps::setValue(*a_extrapCdrFluxesEB[idx], 0.0);
    }
  }
}

void
CdrPlasmaStepper::computeExtrapolatedDomainFluxes(Vector<EBAMRIFData*>&         a_cdrDomainFluxes,
                                                  const Vector<EBAMRCellData*>& a_cdrDensities,
                                                  const Vector<EBAMRCellData*>& a_cdrVelocities,
                                                  const phase::which_phase      a_phase)
{
  CH_TIME("CdrPlasmaStepper::computeExtrapolatedDomainFluxes(Vector<EBAMRIFData*>, Vector<EBAMRCellData>x2, phase)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeExtrapolatedDomainFluxes(Vector<EBAMRIFData*>, Vector<EBAMRCellData>x2, phase)"
           << endl;
  }

  // Number of CDR solvers that we have
  const int numCdrSolvers = m_physics->getNumCdrSpecies();

  CH_assert(a_cdrDomainFluxes.size() == numCdrSolvers);
  CH_assert(a_cdrDensities.size() == numCdrSolvers);
  CH_assert(a_cdrVelocities.size() == numCdrSolvers);

  // Allocate some storage for holding the cell-centered flux and the domain-centered flux (with SpaceDim components).
  // We will take the domain-centered flux and project it on the domain faces.

  Scratch<EBAMRCellData> cellCenteredFlux   = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                               a_phase,
                                                                               SpaceDim,
                                                                               m_amr->getNumberOfGhostCells());
  Scratch<EBAMRIFData>   domainCenteredFlux = m_amr->fetchScratch<EBAMRIFData>(m_realm,
                                                                             a_phase,
                                                                             SpaceDim,
                                                                             m_amr->getNumberOfGhostCells());

  // Go through the CDR solvers and extrapolated everything.
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    const RefCountedPtr<CdrSolver>& solver = solverIt();

    // If the solver is mobile, do the extrapolation (this only does drift fluxes).
    if (solver->isMobile()) {

      // Copy velocity to scratch data holder and multiply by density so we get F = n*v
      DataOps::copy(cellCenteredFlux, *a_cdrVelocities[idx]);
      DataOps::multiplyScalar(cellCenteredFlux, *a_cdrDensities[idx]);

      // Extrapolate n*v to to domain faces
      this->extrapolateToDomainFaces(domainCenteredFlux, a_phase, cellCenteredFlux);

      // Project normal component onto domain face
      this->projectDomain(*a_cdrDomainFluxes[idx], domainCenteredFlux, a_phase);
    }
    else {
      DataOps::setValue(*a_cdrDomainFluxes[idx], 0.0);
    }
  }
}

void
CdrPlasmaStepper::computeExtrapolatedVelocities(Vector<EBAMRIVData*>&         a_cdrVelocitiesEB,
                                                const Vector<EBAMRCellData*>& a_cdrVelocitiesCell,
                                                const phase::which_phase      a_phase)
{
  CH_TIME("CdrPlasmaStepper::computeExtrapolatedVelocities(Vector<EBAMRIVData*>, Vector<EBAMRCellData*>, phase)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeExtrapolatedVelocities(Vector<EBAMRIVData*>, Vector<EBAMRCellData*>, phase)"
           << endl;
  }

  // Number of CDR solvers that we have
  const int numCdrSolvers = m_physics->getNumCdrSpecies();

  CH_assert(a_cdrVelocitiesEB.size() == numCdrSolvers);
  CH_assert(a_cdrVelocitiesCell.size() == numCdrSolvers);

  // Allocate some scratch data -- it is used for extrapolating the well-centered data to the EB.
  Scratch<EBAMRIVData> scratch = m_amr->fetchScratch<EBAMRIVData>(m_realm,
                                                                  a_phase,
                                                                  SpaceDim,
                                                                  m_amr->getNumberOfGhostCells());

  //  for (int i = 0; i < a_cdrVelocitiesEB.size(); i++){
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const int idx = solverIt.index();

    const RefCountedPtr<CdrSolver>& solver = solverIt();

    // If solver is mobile, extrapolate the flux to the EB and project it along the normal.
    if (solver->isMobile()) {

      // Extrapolate all SpaceDim components.
      this->extrapolateToEb(scratch, a_phase, *a_cdrVelocitiesCell[idx]);

      // Project along EB normal
      this->projectFlux(*a_cdrVelocitiesEB[idx], scratch);
    }
    else {
      DataOps::setValue(*a_cdrVelocitiesEB[idx], 0.0);
    }
  }
}

void
CdrPlasmaStepper::extrapolateVectorToDomainFaces(Vector<EBAMRIFData*>&         a_domainData,
                                                 const phase::which_phase      a_phase,
                                                 const Vector<EBAMRCellData*>& a_cellData)
{
  CH_TIME("CdrPlasmaStepper::extrapolateVectorToDomainFaces(Vector<EBAMRIFData*>, phase, Vector<EBAMRCellData*>)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::extrapolateVectorToDomainFaces(Vector<EBAMRIFData*>, phase, Vector<EBAMRCellData*>)"
           << endl;
  }

  CH_assert(a_domainData.size() == a_cellData.size());

  // Call the other AMR version.
  for (int i = 0; i < a_domainData.size(); i++) {
    this->extrapolateVectorToDomainFaces(*a_domainData[i], a_phase, *a_cellData[i]);
  }
}

void
CdrPlasmaStepper::extrapolateVectorToDomainFaces(EBAMRIFData&             a_domainData,
                                                 const phase::which_phase a_phase,
                                                 const EBAMRCellData&     a_cellData)
{
  CH_TIME("CdrPlasmaStepper::extrapolateVectorToDomainFaces(EBAMRIFData, phase, EBAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::extrapolateVectorToDomainFaces(EBAMRIFData, phase, EBAMRCellData)" << endl;
  }

  CH_assert(a_domainData[0]->nComp() == 1);
  CH_assert(a_cellData[0]->nComp() == SpaceDim);

  // Allocate some memory we need for holding domain-centered data with SpaceDim components.
  Scratch<EBAMRIFData> domainVector = m_amr->fetchScratch<EBAMRIFData>(m_realm,
                                                                       a_phase,
                                                                       SpaceDim,
                                                                       m_amr->getNumberOfGhostCells());

  // Extrapolate the cell data to the domain faces.
  this->extrapolateToDomainFaces(domainVector, a_phase, a_cellData);

  // Now project it.
  this->projectDomain(a_domainData, domainVector, a_phase);
}

void
CdrPlasmaStepper::extrapolateVelocitiesToDomainFaces(Vector<EBAMRIFData*>&         a_domainVelocities,
                                                     const phase::which_phase      a_phase,
                                                     const Vector<EBAMRCellData*>& a_cellVelocities)
{
  CH_TIME("CdrPlasmaStepper::extrapolateVelocitiesToDomainFaces(Vector<EBAMRIFData*>, phase, Vector<EBAMRCellData*>)");
  if (m_verbosity > 5) {
    pout()
      << "CdrPlasmaStepper::extrapolateVelocitiesToDomainFaces(Vector<EBAMRIFData*>, phase, Vector<EBAMRCellData*>)"
      << endl;
  }

  CH_assert(a_domainVelocities.size() == a_cellVelocities.size());

  // Go through CDR solvers and call the general extrapolation function.
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const RefCountedPtr<CdrSolver>& solver = solverIt();

    const int idx = solverIt.index();

    // If the solver is mobile, extrapolate. Otherwise, set the domain data to zero.
    if (solver->isMobile()) {
      this->extrapolateVectorToDomainFaces(*a_domainVelocities[idx], a_phase, *a_cellVelocities[idx]);
    }
    else {
      DataOps::setValue(*a_domainVelocities[idx], 0.0);
    }
  }
}

void
CdrPlasmaStepper::preRegrid(const int a_lmin, const int a_oldFinestLevel)
{
  CH_TIME("CdrPlasmaStepper::preRegrid(int, int)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::preRegrid(int, int)" << endl;
  }

  // Solvers do pre-regridding shit.
  m_cdr->preRegrid(a_lmin, a_oldFinestLevel);
  m_fieldSolver->preRegrid(a_lmin, a_oldFinestLevel);
  m_rte->preRegrid(a_lmin, a_oldFinestLevel);
  m_sigma->preRegrid(a_lmin, a_oldFinestLevel);

  m_currentDensity.clear();
  m_physicsPlotVars.clear();
}

void
CdrPlasmaStepper::preRegridInternals(const int /*a_lbase*/, const int /*a_oldFinestLevel*/)
{
  CH_TIME("CdrPlasmaStepper::preRegridInternals(int, int)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::preRegridInternals(int, int)" << endl;
  }
}

void
CdrPlasmaStepper::computeJ(EBAMRCellData& a_J) const
{
  CH_TIME("CdrPlasmaStepper::computeJ(amr)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeJ(amr)" << endl;
  }

  CH_assert(a_J[0]->nComp() == SpaceDim);

  DataOps::setValue(a_J, 0.0);

  // Allocate scratch storage for holding the cell-centered diffusion coefficient and
  // D * grad(phi)

  Scratch<EBAMRCellData> scratchONE = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                         m_phase,
                                                                         1,
                                                                         m_amr->getNumberOfGhostCells());
  Scratch<EBAMRCellData> scratchDIM = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                         m_phase,
                                                                         SpaceDim,
                                                                         m_amr->getNumberOfGhostCells());

  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const RefCountedPtr<CdrSolver>&  solver  = solverIt();
    const RefCountedPtr<CdrSpecies>& species = solverIt.getSpecies();

    const int  Z           = species->getChargeNumber();
    const bool isMobile    = solver->isMobile();
    const bool isDiffusive = solver->isDiffusive();

    // Cell-centered density
    const EBAMRCellData& phi = solver->getPhi();

    // Add the drift contribution to the current. We compute v*n*Z and add it to J
    if (Z != 0 && isMobile) {

      // Cell-centered velocity
      const EBAMRCellData& vel = solver->getCellCenteredVelocity();

      // Now compute vel*phi and add the contribution to the current density.
      DataOps::copy(scratchDIM, vel);
      DataOps::multiplyScalar(scratchDIM, phi);
      DataOps::incr(a_J, scratchDIM, Real(Z));
    }

    // Add the diffusive contribution to the current.
    if (Z != 0 && isDiffusive) {

      // We need updated ghost cells when computing the gradient so we use scratchONE as a scratch data holder when we
      // compute grad(phi)
      DataOps::copy(scratchONE, phi);

      m_amr->arithmeticAverage(scratchONE, m_realm, m_phase);
      m_amr->interpGhostPwl(scratchONE, m_realm, m_phase);
      m_amr->computeGradient(scratchDIM, scratchONE, m_realm, m_phase);

      // scratchONE now holds grad(phi). We need to put the diffusion coefficient on the cell center now.
      const EBAMRFluxData& diffusionCoefficientFace = solver->getFaceCenteredDiffusionCoefficient();

      DataOps::averageFaceToCell(scratchONE,
                                 diffusionCoefficientFace,
                                 m_amr->getDomains(),
                                 m_amr->getVofIterator(m_realm, m_phase));

      // Now make DgradPhi = D * grad(Phi)
      DataOps::multiplyScalar(scratchDIM, scratchONE);

      // Add contribution -Z * D * grad(Phi) to the current
      DataOps::incr(a_J, scratchDIM, -Real(Z));
    }
  }

  // Now scale by electron charge.
  DataOps::scale(a_J, Units::Qe);

  // Coarsen and update ghost cells
  m_amr->arithmeticAverage(a_J, m_realm, m_phase);
  m_amr->interpGhostPwl(a_J, m_realm, m_phase);
}

void
CdrPlasmaStepper::computeElectricField(MFAMRCellData& a_E, const MFAMRCellData& a_potential) const
{
  CH_TIME("CdrPlasmaStepper::computeElectricField(MFAMRCellData, MFAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeElectricField(MFAMRCellData, MFAMRCellData)" << endl;
  }

  CH_assert(a_E[0]->nComp() == SpaceDim);
  CH_assert(a_potential[0]->nComp() == 1);

  // Field solver computes.
  m_fieldSolver->computeElectricField(a_E, a_potential);

  // Update ghost cells.
  m_amr->arithmeticAverage(a_E, m_realm);
  m_amr->interpGhostPwl(a_E, m_realm);
}

void
CdrPlasmaStepper::computeElectricField(EBAMRCellData& a_E, const phase::which_phase a_phase) const
{
  CH_TIME("CdrPlasmaStepper::computeElectricField(EBAMRCellData, phase)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeElectricField(EBAMRCellData, phase)" << endl;
  }

  CH_assert(a_E[0]->nComp() == SpaceDim);

  this->computeElectricField(a_E, a_phase, m_fieldSolver->getPotential());
}

void
CdrPlasmaStepper::computeElectricField(EBAMRCellData&           a_E,
                                       const phase::which_phase a_phase,
                                       const MFAMRCellData&     a_potential) const
{
  CH_TIME("CdrPlasmaStepper::computeElectricField(EBAMRCellData, phase, MFAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeElectricField(EBAMRCellData, phase, MFAMRCellData)" << endl;
  }

  CH_assert(a_E[0]->nComp() == SpaceDim);
  CH_assert(a_potential[0]->nComp() == 1);

  m_fieldSolver->computeElectricField(a_E, a_phase, a_potential);

  m_amr->arithmeticAverage(a_E, m_realm, a_phase);
  m_amr->interpGhostPwl(a_E, m_realm, a_phase);
}

void
CdrPlasmaStepper::computeElectricField(EBAMRFluxData& a_electricFieldFace,
                                       const phase::which_phase /*a_phase*/,
                                       const EBAMRCellData& a_electricFieldCell) const
{
  CH_TIME("CdrPlasmaStepper::computeElectricField(EBAMRFluxData, phase, EBAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeElectricField(EBAMRFluxData, phase, EBAMRCellData)" << endl;
  }

  // TLDR: This will compute the electric field on grid faces as an arithmetic average
  //       of the cell-centered field.

  CH_assert(a_electricFieldFace[0]->nComp() == SpaceDim);
  CH_assert(a_electricFieldCell[0]->nComp() == SpaceDim);

  // Grid loop.
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {

    // Patch distribution and EB information on this level.
    const DisjointBoxLayout& dbl = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit = dbl.dataIterator();

    // Patch loop
    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      // Do faces in all directions.
      for (int dir = 0; dir < SpaceDim; dir++) {
        EBFaceFAB& electricFieldFace = (*a_electricFieldFace[lvl])[din][dir];

        electricFieldFace.setVal(0.0);

        // Average to faces.
        MayDay::Abort("CdrPlasmaStepper::computeElectricField(face) -- not called?");
        // EBLevelDataOps::averageCellToFace(electricFieldFace,
        //                                   electricFieldCell,
        //                                   ebgraph,
        //                                   cellBox,
        //                                   0,
        //                                   dir,
        //                                   domain,
        //                                   dir,
        //                                   dir);
      }
    }
    //    DataOps::averageCellToFace(*a_electricFieldFace[lvl], *a_electricFieldCell[lvl], m_amr->getDomains()[lvl]);
    a_electricFieldFace[lvl]->exchange();
  }
}

void
CdrPlasmaStepper::computeElectricField(EBAMRIVData&             a_electricFieldEB,
                                       const phase::which_phase a_phase,
                                       const EBAMRCellData&     a_electricFieldCell) const
{
  CH_TIME("CdrPlasmaStepper::computeElectricField(EBAMRIVData, phase, EBAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeElectricField(EBAMRIVData, phase, EBAMRCellData)" << endl;
  }

  CH_assert(a_electricFieldEB[0]->nComp() == SpaceDim);
  CH_assert(a_electricFieldCell[0]->nComp() == SpaceDim);

  // Interpolate to the EB centroid
  m_amr->interpToEB(a_electricFieldEB, a_electricFieldCell, m_realm, a_phase);
}

void
CdrPlasmaStepper::computeMaxElectricField(Real& a_maximumElectricField, const phase::which_phase a_phase)
{
  CH_TIME("CdrPlasmaStepper::computeMaxElectricField(Real, phase)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeMaxElectricField(Real, phase)" << endl;
  }

  // Compute the electric field on the input phase and interpolate it to centroids.
  Scratch<EBAMRCellData> E = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                a_phase,
                                                                SpaceDim,
                                                                m_amr->getNumberOfGhostCells());

  this->computeElectricField(E, a_phase, m_fieldSolver->getPotential());
  m_amr->interpToCentroids(E, m_realm, a_phase);

  // Get the maximum and minimum values of |E|.
  Real max = -std::numeric_limits<Real>::max();
  Real min = std::numeric_limits<Real>::max();

  DataOps::getMaxMinNorm(max, min, E, m_amr->getMultiCutVofIterator(m_realm, a_phase));

  a_maximumElectricField = max;
}

void
CdrPlasmaStepper::deallocateSolverInternals()
{
  CH_TIME("CdrPlasmaStepper::deallocateSolverInternals()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::deallocateSolverInternals()" << endl;
  }

  m_cdr->deallocate();
  m_rte->deallocate();
  m_fieldSolver->deallocate();
  m_sigma->deallocate();
}

void
CdrPlasmaStepper::extrapolateToEb(Vector<EBAMRIVData*>&         a_ebData,
                                  const phase::which_phase      a_phase,
                                  const Vector<EBAMRCellData*>& a_cellData)
{
  CH_TIME("CdrPlasmaStepper::extrapolateToEb(Vector<EBAMRIVData*>, phase, Vector<EBAMRCellData*>)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::extrapolateToEb(Vector<EBAMRIVData*>, phase, Vector<EBAMRCellData*>)" << endl;
  }

  CH_assert(a_ebData.size() == a_cellData.size());

  // Call the other AMR version.
  for (int i = 0; i < a_ebData.size(); i++) {
    this->extrapolateToEb(*a_ebData[i], a_phase, *a_cellData[i]);
  }
}

void
CdrPlasmaStepper::extrapolateToEb(EBAMRIVData&             a_ebData,
                                  const phase::which_phase a_phase,
                                  const EBAMRCellData&     a_cellData)
{
  CH_TIME("CdrPlasmaStepper::extrapolateToEb(EBAMRIVData, phase, EBAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::extrapolateToEb(EBAMRIVData, phase, EBAMRCellData)" << endl;
  }

  // Call the level version.
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    this->extrapolateToEb(*a_ebData[lvl], a_phase, *a_cellData[lvl], lvl);
  }
}

void
CdrPlasmaStepper::extrapolateToEb(LevelData<BaseIVFAB<Real>>& a_ebData,
                                  const phase::which_phase    a_phase,
                                  const LevelData<EBCellFAB>& a_cellData,
                                  const int                   a_lvl)
{
  CH_TIME("CdrPlasmaStepper::extrapolateToEb(LD<BaseIVFAB<Real> >, phase, LD<EBCellFAB>, int)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::extrapolateToEb(LD<BaseIVFAB<Real> >, phase, LD<EBCellFAB>, int)" << endl;
  }

  CH_assert(a_ebData.nComp() == a_cellData.nComp());

  // Get the stencil for movign cell-centered data to the EB.
  m_amr->interpToEB(a_ebData, a_cellData, m_realm, a_phase, a_lvl);
}

void
CdrPlasmaStepper::extrapolateToDomainFaces(Vector<EBAMRIFData*>&         a_domainData,
                                           const phase::which_phase      a_phase,
                                           const Vector<EBAMRCellData*>& a_cellData)
{
  CH_TIME("CdrPlasmaStepper::extrapolateToDomainFaces(Vector<EBAMRIFData*>, phase, Vector<EBAMRCellData*>)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::extrapolateToDomainFaces(Vector<EBAMRIFData*>, phase, Vector<EBAMRCellData*>)" << endl;
  }

  CH_assert(a_domainData.size() == a_cellData.size());

  // Call the AMR version.
  for (int i = 0; i < a_domainData.size(); i++) {
    this->extrapolateToDomainFaces(*a_domainData[i], a_phase, *a_cellData[i]);
  }
}

void
CdrPlasmaStepper::extrapolateToDomainFaces(EBAMRIFData&             a_domainData,
                                           const phase::which_phase a_phase,
                                           const EBAMRCellData&     a_cellData)
{
  CH_TIME("CdrPlasmaStepper::extrapolateToDomainFaces(EBAMRIFData, phase, EBAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::extrapolateToDomainFaces(EBAMRIFData, phase, EBAMRCellData)" << endl;
  }

  CH_assert(a_domainData[0]->nComp() == a_cellData[0]->nComp());

  // Call the level version.
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    this->extrapolateToDomainFaces(*a_domainData[lvl], a_phase, *a_cellData[lvl], lvl);
  }
}

void
CdrPlasmaStepper::extrapolateToDomainFaces(LevelData<DomainFluxIFFAB>& a_domainData,
                                           const phase::which_phase    a_phase,
                                           const LevelData<EBCellFAB>& a_cellData,
                                           const int                   a_lvl)
{
  CH_TIME("CdrPlasmaStepper::extrapolateToDomainFaces(LD<DomainFluxIFFAB>, phase, LD<EBCellFAB>, int)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::extrapolateToDomainFaces(LD<DomainFluxIFFAB>, phase, LD<EBCellFAB>, int)" << endl;
  }

  const int nComp = a_cellData.nComp();

  CH_assert(a_domainData.nComp() == nComp);
  CH_assert(a_cellData.nComp() == nComp);

  // Fetch patch distribution and EB information on this grid.
  const DisjointBoxLayout& dbl   = m_amr->getGrids(m_realm)[a_lvl];
  const DataIterator&      dit   = dbl.dataIterator();
  const EBISLayout&        ebisl = m_amr->getEBISLayout(m_realm, a_phase)[a_lvl];

  // Cached iterators over the domain faces of each valid box.
  LayoutData<std::array<FaceIterator, SpaceDim>>& domainFacesLo = *m_amr->getDomainFaceIterator(m_realm,
                                                                                                a_phase,
                                                                                                Side::Lo)[a_lvl];
  LayoutData<std::array<FaceIterator, SpaceDim>>& domainFacesHi = *m_amr->getDomainFaceIterator(m_realm,
                                                                                                a_phase,
                                                                                                Side::Hi)[a_lvl];

  // Grid loop.
  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const EBCellFAB&     cellData    = a_cellData[din];
    const EBISBox&       ebisBox     = ebisl[din];
    const BaseFab<Real>& cellDataReg = cellData.getSingleValuedFAB();

    // Go through each coordinate direction and side.
    for (int dir = 0; dir < SpaceDim; dir++) {
      for (SideIterator sit; sit.ok(); ++sit) {

        // Get a handle to the domain-centered data.
        BaseIFFAB<Real>& extrap = a_domainData[din](dir, sit());

        // Face loop over the domain faces of the valid box on this side.
        FaceIterator& faceit = (sit() == Side::Lo) ? domainFacesLo[din][dir] : domainFacesHi[din][dir];

        for (faceit.reset(); faceit.ok(); ++faceit) {
          const FaceIndex& face = faceit();

          // Extrapolate to the boundary. Use face-centered stuff for all faces (also multivalued ones)
          const int sgn = sign(sit()); // Lo = -1, Hi = 1

          // Get the cells in the two nearest strips closest to the current domain side.
          const VolIndex& vof = face.getVoF(flip(sit()));
          const IntVect   iv0 = vof.gridIndex();
          const IntVect   iv1 = iv0 - sgn * BASISV(dir);

          // If the closest cell is covered, so is the face.
          if (ebisBox.isCovered(iv0)) { // Just provide some bogus data because the face
            for (int comp = 0; comp < nComp; comp++) {
              extrap(face, comp) = 0.0;
            }
          }
          else {

            if (!ebisBox.isCovered(iv1)) {
              // We have two cells available so we use linear extrapolation. I don't care about multi-cells here -- if
              // this every breaks then we have a multi-valued cell close to the boundary and we won't be able to do
              // this extrapolation.
              for (int comp = 0; comp < nComp; comp++) {
                extrap(face, comp) = 1.5 * cellDataReg(iv0, comp) - 0.5 * cellDataReg(iv1, comp);
              }
            }
            else {
              // Only the closest cell is available. Use it.
              for (int comp = 0; comp < nComp; comp++) {
                extrap(face, comp) = cellDataReg(iv0, comp);
              }
            }
          }
        }
      }
    }
  }
}

void
CdrPlasmaStepper::getCdrMax(Real& a_cdrMax, std::string& a_solverName) const
{
  CH_TIME("CdrPlasmaStepper::getCdrMax(Real, std::string)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::getCdrMax(Real, std::string)" << endl;
  }

  constexpr int comp = 0;

  // Need to initialize.
  a_cdrMax     = -std::numeric_limits<Real>::max();
  a_solverName = "invalid solver";

  // Go through each solver and find the max/min values.
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<CdrSolver>& solver = solverIt();

    Real min = std::numeric_limits<Real>::max();
    Real max = -std::numeric_limits<Real>::max();

    DataOps::getMaxMin(max, min, solver->getPhi(), comp, m_amr->getMultiCutVofIterator(m_realm, m_phase));

    if (max > a_cdrMax) {
      a_cdrMax     = max;
      a_solverName = solver->getName();
    }
  }
}

const RefCountedPtr<CdrPlasmaPhysics>&
CdrPlasmaStepper::getPhysics() const noexcept
{
  return m_physics;
}

void
CdrPlasmaStepper::setCdrSolvers(RefCountedPtr<CdrLayout<CdrSolver>>& a_cdr)
{
  CH_TIME("CdrPlasmaStepper::setCdrSolvers(RefCountedPtr<CdrLayout<CdrSolver> >)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::setCdrSolvers(RefCountedPtr<CdrLayout<CdrSolver> >)" << endl;
  }
  m_cdr = a_cdr;
}

void
CdrPlasmaStepper::setFieldSolver(RefCountedPtr<FieldSolver>& a_fieldSolver)
{
  CH_TIME("CdrPlasmaStepper::setFieldSolver(RefCountedPtr<FieldSolver>)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::setFieldSolver(RefCountedPtr<FieldSolver>)" << endl;
  }

  m_fieldSolver = a_fieldSolver;
}

void
CdrPlasmaStepper::setRadiativeTransferSolvers(RefCountedPtr<RtLayout<RtSolver>>& a_rte)
{
  CH_TIME("CdrPlasmaStepper::setRadiativeTransferSolvers(RefCountedPtr<RtLayout<RtSolver> >)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::setRadiativeTransferSolvers(RefCountedPtr<RtLayout<RtSolver> >)" << endl;
  }

  m_rte = a_rte;
}

void
CdrPlasmaStepper::setupSolvers()
{
  CH_TIME("CdrPlasmaStepper::setupSolvers()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::setupSolvers()" << endl;
  }

  this->parseOptions();

  // Make solvers
  this->setupCdr();
  this->setupRadiativeTransfer();
  this->setupPoisson();
  this->setupSigma();

  // Allocate internal memory
  this->allocateInternals();
}

std::vector<std::pair<std::string, Solver*>>
CdrPlasmaStepper::solvers() const
{
  CH_TIME("CdrPlasmaStepper::solvers");

  std::vector<std::pair<std::string, Solver*>> ret;

  if (!(m_fieldSolver.isNull())) {
    ret.emplace_back("field", &(*m_fieldSolver));
  }
  if (!(m_sigma.isNull())) {
    ret.emplace_back("surface", &(*m_sigma));
  }

  if (!(m_cdr.isNull())) {
    for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
      ret.emplace_back("cdr." + solverIt()->getName(), &(*solverIt()));
    }
  }

  if (!(m_rte.isNull())) {
    for (auto solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
      ret.emplace_back("rte." + solverIt()->getName(), &(*solverIt()));
    }
  }

  return ret;
}

void
CdrPlasmaStepper::initialData()
{
  CH_TIME("CdrPlasmaStepper::initialData");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::initialData" << endl;
  }

  m_cdr->initialData();               // Initial data comes in through CdrSpecies, in this case supplied by physics
  m_fieldSolver->setPermittivities(); // Set permittivities for Poisson operator
  if (!m_rte->isStationary()) {
    m_rte->initialData();
  }
  this->initialSigma();

  // Solve Poisson equation
  this->solvePoisson();

  // Fill solvers with velocity and diffusion
  this->computeCdrDriftVelocities();
  this->computeCdrDiffusion();
}

void
CdrPlasmaStepper::initialSigma()
{
  CH_TIME("CdrPlasmaStepper::initialSigma()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::initialSigma()" << endl;
  }

  // Physical coordinates of lower-left corner
  const RealVect probLo = m_amr->getProbLo();

  EBAMRIVData& sigma = m_sigma->getPhi();

  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {

    // Get grid information on this level.
    const DisjointBoxLayout& dbl   = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit   = dbl.dataIterator();
    const EBISLayout&        ebisl = m_amr->getEBISLayout(m_realm, phase::gas)[lvl];
    const RealVect           dx    = m_amr->getDx()[lvl];

    // Patch loop.
    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      BaseIVFAB<Real>& state = (*sigma[lvl])[din];

      const EBISBox& ebisbox = ebisl[din];

      // Kernel.
      auto irregularKernel = [&](const VolIndex& vof) -> void {
        const RealVect pos = probLo + Location::position(Location::Cell::Boundary, vof, ebisbox, dx);

        for (int comp = 0; comp < state.nComp(); comp++) {
          state(vof, comp) = m_physics->initialSigma(m_time, pos);
        }
      };

      // Kernel region.
      const IntVectSet& ivs     = state.getIVS();
      const EBGraph&    ebgraph = state.getEBGraph();

      VoFIterator vofit(ivs, ebgraph);

      // Launch the kernel.
      BoxLoops::loop(vofit, irregularKernel);
    }
  }

  // Coarsen the data
  m_amr->arithmeticAverage(sigma, m_realm, phase::gas);

  // Set surface charge to zero on electrode interface cells.
  m_sigma->resetElectrodes(sigma, 0.0);
}

void
CdrPlasmaStepper::projectFlux(EBAMRIVData& a_projectedFlux, const EBAMRIVData& a_flux)
{
  CH_TIME("CdrPlasmaStepper::projectFlux(EBAMRIVData, EBAMRIVData)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::projectFlux(EBAMRIVData, EBAMRIVData)" << endl;
  }

  // Call the level version.
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    this->projectFlux(*a_projectedFlux[lvl], *a_flux[lvl], lvl);
  }
}

void
CdrPlasmaStepper::projectFlux(LevelData<BaseIVFAB<Real>>&       a_projectedFlux,
                              const LevelData<BaseIVFAB<Real>>& a_flux,
                              const int                         a_lvl)
{
  CH_TIME("CdrPlasmaStepper::projectFlux(LD<BaseIVFAB<Real> >x2, int)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::projectFlux(LD<BaseIVFAB<Real> >x2, int)" << endl;
  }

  constexpr int comp = 0;

  CH_assert(a_projectedFlux.nComp() == 1);
  CH_assert(a_flux.nComp() == SpaceDim);

  // Get the grid information on this level.
  const DisjointBoxLayout& dbl   = m_amr->getGrids(m_realm)[a_lvl];
  const DataIterator&      dit   = dbl.dataIterator();
  const EBISLayout&        ebisl = m_amr->getEBISLayout(m_realm, m_cdr->getPhase())[a_lvl];

  // Iterate through grid patches.
  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const EBISBox& ebisbox = ebisl[din];

    BaseIVFAB<Real>&       projectedFlux = a_projectedFlux[din];
    const BaseIVFAB<Real>& flux          = a_flux[din];

    // This is our kernel.
    auto irregularKernel = [&](const VolIndex& vof) -> void {
      const RealVect& normal = ebisbox.normal(vof);
      const RealVect  F      = RealVect(D_DECL(flux(vof, 0), flux(vof, 1), flux(vof, 2)));

      // For EB's, the geometrical normal vector is opposite of the finite volume method normal
      projectedFlux(vof, comp) = PolyGeom::dot(F, -normal);
    };

    // Kernel region
    VoFIterator& vofit = (*m_amr->getVofIterator(m_realm, m_phase)[a_lvl])[din];

    // Launch the kernel
    BoxLoops::loop(vofit, irregularKernel);
  }
}

void
CdrPlasmaStepper::projectDomain(EBAMRIFData&             a_projectedFlux,
                                const EBAMRIFData&       a_flux,
                                const phase::which_phase a_phase)
{
  CH_TIME("CdrPlasmaStepper::projectDomain(EBAMRIFDatax2)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::projectDomain(EBAMRIFDatax2)" << endl;
  }

  constexpr int comp = 0;

  // Go through all AMR levels.
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {

    CH_assert(a_projectedFlux[lvl]->nComp() == 1);
    CH_assert(a_flux[lvl]->nComp() == SpaceDim);

    const DisjointBoxLayout& dbl = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit = dbl.dataIterator();

    // Cached iterators over the domain faces of each valid box.
    LayoutData<std::array<FaceIterator, SpaceDim>>& domainFacesLo = *m_amr->getDomainFaceIterator(m_realm,
                                                                                                  a_phase,
                                                                                                  Side::Lo)[lvl];
    LayoutData<std::array<FaceIterator, SpaceDim>>& domainFacesHi = *m_amr->getDomainFaceIterator(m_realm,
                                                                                                  a_phase,
                                                                                                  Side::Hi)[lvl];

    // Go through grid patches.
    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      // Loop through each coordinate direction and low/high side.
      for (int dir = 0; dir < SpaceDim; dir++) {
        for (SideIterator sit; sit.ok(); ++sit) {

          // Handle to projected flux and full flux.
          BaseIFFAB<Real>&       projectedFlux = (*a_projectedFlux[lvl])[din](dir, sit());
          const BaseIFFAB<Real>& flux          = (*a_flux[lvl])[din](dir, sit());

          // Normal vector sign.
          const int sgn = sign(sit());

          // Our kernel.
          auto irregularKernel = [&](const FaceIndex& face) -> void {
            projectedFlux(face, comp) = sgn * flux(face, dir);
          };

          // Kernel region: the domain faces of the valid box on this side.
          FaceIterator& faceIt = (sit() == Side::Lo) ? domainFacesLo[din][dir] : domainFacesHi[din][dir];

          // Launch our kernel.
          BoxLoops::loop(faceIt, irregularKernel);
        }
      }
    }
  }
}

void
CdrPlasmaStepper::regrid(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel)
{
  CH_TIME("CdrPlasmaStepper::regrid");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::regrid" << endl;
  }

  // Allocate internal memory.
  this->allocateInternals();

  // Solvers and CdrPlasmaStepper implementations do their regrid.
  this->regridSolvers(a_lmin, a_oldFinestLevel, a_newFinestLevel);
  this->regridInternals(a_lmin, a_oldFinestLevel, a_newFinestLevel);

  // Solvers have been regridded. Now resolve the Poisson equation with the new data. If this
  // is the first time step, we can skip this call because it's done in the initialData routine.
  if (m_timeStep > 0) {
    const bool converged = this->solvePoisson();

    // If we don't converge, try new Poisson solver settings
    if (!converged) {
      if (m_verbosity > 0) {
        pout() << "CdrPlasmaStepper::regrid - Poisson solver failed to converge." << endl;
      }
    }

    // Compute stuff that is important for the CDR solvers.
    this->computeCdrDriftVelocities();
    this->computeCdrDiffusion();

    // If we're doing a stationary RTE, we should update the elliptic equations. The RTE solvers should
    // have regridded the source term in that case.
    if (this->stationaryRTE()) {
      constexpr Real dummyDt = 0.0;

      this->solveRadiativeTransfer(dummyDt);
    }
  }
}

void
CdrPlasmaStepper::regridSolvers(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel)
{
  CH_TIME("CdrPlasmaStepper::regridSolvers(int, int, int)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::regridSolvers(int, int, int)" << endl;
  }

  m_cdr->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
  m_fieldSolver->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
  m_rte->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
  m_sigma->regrid(a_lmin, a_oldFinestLevel, a_newFinestLevel);
}

void
CdrPlasmaStepper::resetDielectricCells(EBAMRIVData& a_data) const
{
  CH_TIME("CdrPlasmaStepper::resetDielectricCells(EBAMRIVData)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::resetDielectricCells(EBAMRIVData)" << endl;
  }

  // Go through all AMR levels.
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {

    // Number of components that we have on this level.
    const int nComp = a_data[lvl]->nComp();

    // Get handle to grid information on this level.
    const DisjointBoxLayout& dbl  = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit  = dbl.dataIterator();
    const MFLevelGrid&       mflg = *m_amr->getMFLevelGrid(m_realm)[lvl];

    // Grid loop -- go through all patches.
    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box        box  = dbl.get(din);
      BaseIVFAB<Real>& data = (*a_data[lvl])[din];

      // Our kernel.
      auto irregularKernel = [&](const VolIndex& vof) -> void {
        for (int comp = 0; comp < nComp; comp++) {
          data(vof, comp) = 0.0;
        }
      };

      // Kernel region.
      const IntVectSet ivs     = data.getIVS() & mflg.interfaceRegion(box, din);
      const EBGraph&   ebgraph = data.getEBGraph();
      VoFIterator      vofit(ivs, ebgraph);

      // Launch the kernel
      BoxLoops::loop(vofit, irregularKernel);
    }
  }
}

void
CdrPlasmaStepper::sanityCheck() const
{
  CH_TIME("CdrPlasmaStepper::sanityCheck()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::sanityCheck()" << endl;
  }

  CH_assert(!m_computationalGeometry.isNull());
  CH_assert(!m_physics.isNull());
  CH_assert(!m_amr.isNull());
}

Options
CdrPlasmaStepper::baseOptions(const std::string& a_name, const std::string& a_description)
{
  return Options(a_name, a_description)
    .add<int>("verbosity",
              "How much the stepper prints to the pout files. -1 prints nothing; values above 5 trace every function "
              "call")
    .defaultValue(-1)
    .runtime()
    .add<Real>("cfl",
               "Courant number. The time step is this fraction of the largest stable explicit transport step "
               "(advection, plus diffusion when diffusion is explicit). Values of 1 or more are generally unstable")
    .defaultValue(0.8)
    .minimum(0.0)
    .runtime()
    .add<Real>("relax_dt_factor",
               "Limits the time step to this multiple of the dielectric relaxation time eps0/sigma. Use a value of "
               "about 1 or less with explicit field coupling. With semi-implicit coupling the limit is not needed, and "
               "a large value switches it off")
    .defaultValue(1.E99)
    .minimum(0.0)
    .runtime()
    .add<Real>("min_dt",
               "Smallest time step. It overrides the stability limits, so keep it at 0 unless the run must not slow "
               "down")
    .defaultValue(0.0)
    .unit("s")
    .minimum(0.0)
    .runtime()
    .add<Real>("max_dt", "Largest time step. It also limits how far the plasma moves between two regrids")
    .defaultValue(1.E99)
    .unit("s")
    .minimum(0.0)
    .runtime()
    .add<int>("fast_rte",
              "Solve the radiative transfer equations every this many time steps, reusing the last photon densities "
              "in between. 1 solves every step")
    .defaultValue(1)
    .minimum(1)
    .advanced()
    .runtime()
    .add<int>("fast_poisson",
              "Solve the Poisson equation every this many time steps, reusing the last field in between. Ignored with "
              "semi-implicit field coupling, which solves the field every step")
    .defaultValue(1)
    .minimum(1)
    .advanced()
    .runtime()
    .tokens(
      "source_comp",
      "How densities enter the reaction terms. [\"interp\"] uses cell-centered densities, interpolated to cut-cell "
      "centroids. [\"upwind\", p] uses, for the first plasma species only, an upwind density weighted by face "
      "velocity to the power p, which can stabilize the electron drift-ionization coupling")
    .defaultValue(std::vector<std::string>{"interp"})
    .runtime()
    .object("physics", "The plasma model: species, reactions, transport data and boundary conditions")
    .object("field", "The field solver")
    .object("cdr", "The CDR solvers")
    .object("rte", "The radiative transfer solvers, required when the plasma model has photon species")
    .optional()
    .object("surface",
            "Options of the solver for the surface charge on dielectric surfaces. Leave it out to use the solver "
            "defaults")
    .optional()
    .object("tagger", "The cell tagger")
    .optional();
}

Case::Json
CdrPlasmaStepper::caseBlock() const
{
  CH_TIME("CdrPlasmaStepper::caseBlock()");

  return Case::active().block("stepper", this->stepperOptions(), m_className);
}

void
CdrPlasmaStepper::parseVerbosity()
{
  CH_TIME("CdrPlasmaStepper::parseVerbosity()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::parseVerbosity()" << endl;
  }
  m_verbosity = this->option<int>("verbosity");
}

void
CdrPlasmaStepper::parseCFL()
{
  CH_TIME("CdrPlasmaStepper::parseCFL()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::parseCFL()" << endl;
  }
  m_cfl = this->option<Real>("cfl");

  if (m_cfl < 0.0) {
    MayDay::Error("CdrPlasmaStepper::parseCFL - CFL cannot be negative!");
  }
}

void
CdrPlasmaStepper::parseRelaxationTime()
{
  CH_TIME("CdrPlasmaStepper::parseRelaxationTime()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::parseRelaxationTime()" << endl;
  }
  m_relaxTime = this->option<Real>("relax_dt_factor");

  if (m_relaxTime < 0.0) {
    MayDay::Error("CdrPlasmaStepper::parseRelaxationTime - relaxation time cannot be negative");
  }
}

void
CdrPlasmaStepper::parseMinDt()
{
  CH_TIME("CdrPlasmaStepper::parseMinDt()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::parseMinDt()" << endl;
  }
  m_minDt = this->option<Real>("min_dt");

  if (m_minDt < 0.0) {
    MayDay::Error("CdrPlasmaStepper::parseMinDt - value cannot be negative");
  }
}

void
CdrPlasmaStepper::parseMaxDt()
{
  CH_TIME("CdrPlasmaStepper::parseMaxDt()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::parseMaxDt()" << endl;
  }
  m_maxDt = this->option<Real>("max_dt");

  if (m_maxDt < 0.0) {
    MayDay::Error("CdrPlasmaStepper::parseMaxDt - value cannot be negative");
  }
}

void
CdrPlasmaStepper::parseFastRadiativeTransfer()
{
  CH_TIME("CdrPlasmaStepper::parseFastRadiativeTransfer()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::parseFastRadiativeTransfer()" << endl;
  }
  m_fastRTE = this->option<int>("fast_rte");

  if (m_fastRTE <= 0) {
    MayDay::Error("CdrPlasmaStepper::parseFastRadiativeTransfer - value must be non-negative");
  }
}

void
CdrPlasmaStepper::parseFastPoisson()
{
  CH_TIME("CdrPlasmaStepper::parseFastPoisson()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::parseFastPoisson()" << endl;
  }
  m_fastPoisson = this->option<int>("fast_poisson");

  if (m_fastPoisson <= 0) {
    MayDay::Abort("CdrPlasmaStepper::parseFastPoisson - value must be non-negative");
  }
}

void
CdrPlasmaStepper::parseSourceComputation()
{
  CH_TIME("CdrPlasmaStepper::parseSourceComputation()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::parseSourceComputation()" << endl;
  }

  // Parse the source term computation. We support:
  //    'Interpolated', which interpolates cell-centered data to centroids before reaction terms.
  //    'CellAverage', which uses centroid-centered data
  //    'Upwind', which uses the Villa et. al upwind methodology.

  const Case::Json  tokens = this->option<Case::Json>("source_comp");
  const std::string str    = Options::token<std::string>(tokens, 0, "source_comp");

  if (str == "interp" && tokens.size() == 1) {
    m_whichSourceTermComputation = SourceTermComputation::Interpolated;
  }
  else if (str == "upwind" && tokens.size() == 2) {
    m_whichSourceTermComputation = SourceTermComputation::Upwind;
    m_upwindFactor               = Options::token<int>(tokens, 1, "source_comp");
  }
  else {
    MayDay::Error("CdrPlasmaStepper::parseSourceComputation -- expected 'interp' or 'upwind <integer>'");
  }
}

void
CdrPlasmaStepper::setupCdr()
{
  CH_TIME("CdrPlasmaStepper::setupCdr()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::setupCdr()" << endl;
  }

  m_cdr->parseOptions();
  m_cdr->setAmr(m_amr);
  m_cdr->setComputationalGeometry(m_computationalGeometry);
  m_cdr->setPhase(phase::gas);
  m_cdr->setRealm(m_realm);
}

void
CdrPlasmaStepper::setupPoisson()
{
  CH_TIME("CdrPlasmaStepper::setupPoisson()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::setupPoisson()" << endl;
  }

  m_fieldSolver->parseOptions();
  m_fieldSolver->setAmr(m_amr);
  m_fieldSolver->setComputationalGeometry(m_computationalGeometry);
  m_fieldSolver->setRealm(m_realm);
}

void
CdrPlasmaStepper::setupRadiativeTransfer()
{
  CH_TIME("CdrPlasmaStepper::setupRadiativeTransfer()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::setupRadiativeTransfer()" << endl;
  }

  m_rte->parseOptions();
  m_rte->setPhase(phase::gas);
  m_rte->setAmr(m_amr);
  m_rte->setComputationalGeometry(m_computationalGeometry);
  m_rte->sanityCheck();
  m_rte->setRealm(m_realm);
}

void
CdrPlasmaStepper::setupSigma()
{
  CH_TIME("CdrPlasmaStepper::setupSigma");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::setupSigma" << endl;
  }

  m_sigma = RefCountedPtr<SurfaceODESolver<1>>(new SurfaceODESolver<1>(m_amr));
  m_sigma->setRealm(m_realm);
  m_sigma->setPhase(phase::gas);
  m_sigma->parseOptions();
  m_sigma->setName("Surface charge");
  m_sigma->setTime(0, 0.0, 0.0);
}

void
CdrPlasmaStepper::solverDump()
{
  CH_TIME("CdrPlasmaStepper::solverDump()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::solverDump()" << endl;
  }

  m_cdr->writePlotFile();
  m_fieldSolver->writePlotFile();
  m_rte->writePlotFile();
}

void
CdrPlasmaStepper::solveRadiativeTransfer(const Real a_dt)
{
  CH_TIME("CdrPlasmaStepper::solveRadiativeTransfer(Real)");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::solveRadiativeTransfer(Real)" << endl;
  }

  // Iterate through all RTE solvers and call their advance method.
  for (auto solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<RtSolver>& solver = solverIt();

    EBAMRCellData&       phi    = solver->getPhi();
    const EBAMRCellData& source = solver->getSource();

    solver->advance(a_dt, phi, source);
  }
}

Real
CdrPlasmaStepper::computeElectrodeCurrent()
{
  CH_TIME("CdrPlasmaStepper::computeElectrodeCurrent()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeElectrodeCurrent()" << endl;
  }

  constexpr int comp = 0;

  // clang-format off
  // TLDR: We first compute the total charge flux on the EB and then reset the flux (i.e., set it to zero) on dielectric interface cells. After
  //       that we simply integrate the contribution.
  // clang-format on

  // Allocate a data holder for storing the total charge flux, i.e. J.
  Scratch<EBAMRIVData> currentDensity = m_amr->fetchScratch<EBAMRIVData>(m_realm,
                                                                         m_cdr->getPhase(),
                                                                         1,
                                                                         m_amr->getNumberOfGhostCells());
  DataOps::setValue(currentDensity, 0.0);

  // Iterate through all CDR solvers and add their EB BC flux to the current density data holder.
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const RefCountedPtr<CdrSolver>&  solver     = solverIt();
    const RefCountedPtr<CdrSpecies>& species    = solverIt.getSpecies();
    const EBAMRIVData&               solverFlux = solver->getEbFlux();

    const int Z = species->getChargeNumber();

    // Add the flux to the total charge flux.
    if (Z != 0) {
      DataOps::incr(currentDensity,
                    solverFlux,
                    species->getChargeNumber() * Units::Qe,
                    m_amr->getVofIterator(m_realm, m_cdr->getPhase()));
    }
  }

  // Reset the current density only dielectric interface cells so we get the electrode cells. We also
  // coarsen the currentDensity so that we can perform the integration on the coarsest grid level.
  this->resetDielectricCells(currentDensity);
  m_amr->arithmeticAverage(currentDensity, m_realm, m_cdr->getPhase());

  // Next, we integrate the current over the EB surface on the coarsest level only.
  const int integrationLevel = 0;

  // Handles to grid information on the coarsest level.
  const DisjointBoxLayout& dbl   = m_amr->getGrids(m_realm)[integrationLevel];
  const DataIterator&      dit   = dbl.dataIterator();
  const EBISLayout&        ebisl = m_amr->getEBISLayout(m_realm, m_phase)[integrationLevel];

  // Local value of the current -- need to sum this over all ranks later.
  Real current = 0.0;

  // Iterate over grid patches.
  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : current)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box&             cellBox      = dbl[din];
    const EBISBox&         ebisBox      = ebisl[din];
    const BaseIVFAB<Real>& patchCurrent = (*(*currentDensity)[integrationLevel])[din];

    const RealVect dxLevel = m_amr->getDx()[integrationLevel];
    const RealVect probLo  = m_amr->getProbLo();

    // Grid kernel. The boundary area is stored in units of the area of an x-face, which is multiplied in below. In an
    // axisymmetric build the area of the boundary also carries the cell's radius, see Measure::ebArea.
    auto irregularKernel = [&](const VolIndex& vof) -> void {
      const Real  bndryFrac = ebisBox.bndryArea(vof) * (Measure::ebArea(1.0, vof.gridIndex(), dxLevel, probLo) /
                                                       D_TERM(1.0, *dxLevel[1], *dxLevel[2]));
      const Real& flux      = patchCurrent(
        vof,
        comp); // Recall -- this holds the normal component of the current density on the EB surface.

      current += flux * bndryFrac;
    };

    // Kernel region.
    const IntVectSet ivs = patchCurrent.getIVS() &
                           cellBox; // Integration restricted to cellBox because I don't want to include ghost cells.
    VoFIterator vofit(ivs, patchCurrent.getEBGraph());

    // Launch kernel.
    BoxLoops::loop(vofit, irregularKernel);
  }

  // Normalize by surface area. The boundary area is stored in units of the area of an x-face.
  const RealVect dx = m_amr->getDx()[integrationLevel];
  current *= D_TERM(1.0, *dx[1], *dx[2]);

  // Sum over ranks
  current = ParallelOps::sum(current);

  return current;
}

Real
CdrPlasmaStepper::computeDielectricCurrent()
{
  CH_TIME("CdrPlasmaStepper::computeDielectricCurrent()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeDielectricCurrent()" << endl;
  }

  constexpr int comp = 0;

  // clang-format off
  // TLDR: We first compute the total charge flux on the EB and then reset the flux (i.e., set it to zero) on electrode interface cells. After
  //       that we simply integrate the contribution.
  // clang-format on

  // Allocate a data holder for storing the total charge flux, i.e. J.
  Scratch<EBAMRIVData> currentDensity = m_amr->fetchScratch<EBAMRIVData>(m_realm,
                                                                         m_cdr->getPhase(),
                                                                         1,
                                                                         m_amr->getNumberOfGhostCells());
  DataOps::setValue(currentDensity, 0.0);

  // Iterate through all CDR solvers and add their EB BC flux to the current density data holder.
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const RefCountedPtr<CdrSolver>&  solver     = solverIt();
    const RefCountedPtr<CdrSpecies>& species    = solverIt.getSpecies();
    const EBAMRIVData&               solverFlux = solver->getEbFlux();

    const int Z = species->getChargeNumber();

    // Add the flux to the total charge flux.
    if (Z != 0) {
      DataOps::incr(currentDensity,
                    solverFlux,
                    species->getChargeNumber() * Units::Qe,
                    m_amr->getVofIterator(m_realm, m_cdr->getPhase()));
    }
  }

  // Reset the current density only electrode interface cells so we get the electrode cells. We also
  // coarsen the currentDensity so that we can perform the integration on the coarsest grid level.
  m_sigma->resetElectrodes(currentDensity, 0.0);
  m_amr->arithmeticAverage(currentDensity, m_realm, m_cdr->getPhase());

  // Next, we integrate the current over the EB surface on the coarsest level only.
  const int integrationLevel = 0;

  // Handles to grid information on the coarsest level.
  const DisjointBoxLayout& dbl   = m_amr->getGrids(m_realm)[integrationLevel];
  const DataIterator&      dit   = dbl.dataIterator();
  const EBISLayout&        ebisl = m_amr->getEBISLayout(m_realm, m_phase)[integrationLevel];

  // Local value of the current -- need to sum this over all ranks later.
  Real current = 0.0;

  // Iterate over grid patches.
  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : current)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box&             cellBox      = dbl[din];
    const EBISBox&         ebisBox      = ebisl[din];
    const BaseIVFAB<Real>& patchCurrent = (*(*currentDensity)[integrationLevel])[din];

    const RealVect dxLevel = m_amr->getDx()[integrationLevel];
    const RealVect probLo  = m_amr->getProbLo();

    // Grid kernel. The boundary area is stored in units of the area of an x-face, which is multiplied in below. In an
    // axisymmetric build the area of the boundary also carries the cell's radius, see Measure::ebArea.
    auto irregularKernel = [&](const VolIndex& vof) -> void {
      const Real bndryFrac = ebisBox.bndryArea(vof) * (Measure::ebArea(1.0, vof.gridIndex(), dxLevel, probLo) /
                                                       D_TERM(1.0, *dxLevel[1], *dxLevel[2]));

      // Recall -- this holds the normal component of the current density on the EB surface.
      const Real& flux = patchCurrent(vof, comp);

      current += flux * bndryFrac;
    };

    // Kernel region - restricted to cell box because I don't want to include ghost cells.
    const IntVectSet ivs = patchCurrent.getIVS() & cellBox;
    VoFIterator      vofit(ivs, patchCurrent.getEBGraph());

    // Launch kernel.
    BoxLoops::loop(vofit, irregularKernel);
  }

  // Normalize by surface area. The boundary area is stored in units of the area of an x-face.
  const RealVect dx = m_amr->getDx()[integrationLevel];
  current *= D_TERM(1.0, *dx[1], *dx[2]);

  // Sum over ranks
  current = ParallelOps::sum(current);

  return current;
}

Real
CdrPlasmaStepper::computeDomainCurrent()
{
  CH_TIME("CdrPlasmaStepper::computeDomainCurrent()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeDomainCurrent()" << endl;
  }

  // TLDR: We fetch the domain boundary condition flux from the CDR solvers and compute the current from that.

  constexpr int comp = 0;

  // Create a data holder that allows us to hold the current density on the surface. I.e., this is
  // the projection of the current density J along the domain normal n.
  EBAMRIFData currentDensity;
  m_amr->allocate(currentDensity, m_realm, m_cdr->getPhase(), 1);
  DataOps::setValue(currentDensity, 0.0);

  // Iterate through the CDR solvers and add contributions to the current density.
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const RefCountedPtr<CdrSolver>&  solver  = solverIt();
    const RefCountedPtr<CdrSpecies>& species = solverIt.getSpecies();

    const int Z = species->getChargeNumber();

    if (Z != 0) {
      const EBAMRIFData& solverFlux = solver->getDomainFlux();

      DataOps::incr(currentDensity, solverFlux, Z * Units::Qe);
    }
  }

  // Integrate the current on the coarsest grid level.
  const int integrationLevel = 0;
  Real      current          = 0.0;

  const DisjointBoxLayout& dbl = m_amr->getGrids(m_realm)[integrationLevel];
  const DataIterator&      dit = dbl.dataIterator();

  // Iterate through patches on the integration level.
  const int      nbox   = dit.size();
  const RealVect dx     = m_amr->getDx()[integrationLevel];
  const RealVect probLo = m_amr->getProbLo();

#pragma omp parallel for schedule(runtime) reduction(+ : current)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box              cellBox = dbl[din];
    const DomainFluxIFFAB& flux    = (*currentDensity[integrationLevel])[din];

    for (int dir = 0; dir < SpaceDim; dir++) {
      for (SideIterator sit; sit.ok(); ++sit) {
        const BaseIFFAB<Real>& fluxdir = flux(dir, sit());

        // -1 on the low side and +1 on the high side.
        const int s = sign(sit());

        // This is our kernel. A face normal to dir has the volume of the cell divided by its width along dir as area.
        auto kernel = [&](const FaceIndex& face) -> void {
          const IntVect cell = face.getVoF(flip(sit())).gridIndex();

          current += s * fluxdir(face, comp) * Measure::faceArea(cell, dir, sit(), dx, probLo);
        };

        // Kernel region. We only do boundary faces and no ghost faces.
        FaceStop::WhichFaces stopcrit = FaceStop::AllBoundaryOnly;
        const IntVectSet     ivs      = fluxdir.getIVS() & cellBox;
        ;
        const EBGraph& ebgraph = fluxdir.getEBGraph();

        FaceIterator faceit(ivs, ebgraph, dir, stopcrit);

        // Launch the kernel
        BoxLoops::loop(faceit, kernel);
      }
    }
  }

  // Sum over MPI ranks.
  current = ParallelOps::sum(current);

  return current;
}

Real
CdrPlasmaStepper::computeOhmicInductionCurrent()
{
  CH_TIME("CdrPlasmaStepper::computeOhmicInductionCurrent");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeOhmicInductionCurrent" << endl;
  }

  Real current = 0.0;

  // Allocate data that can holder the various parts.

  Scratch<EBAMRCellData> J     = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                m_phase,
                                                                SpaceDim,
                                                                m_amr->getNumberOfGhostCells());
  Scratch<EBAMRCellData> E     = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                m_phase,
                                                                SpaceDim,
                                                                m_amr->getNumberOfGhostCells());
  Scratch<EBAMRCellData> JdotE = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                    m_phase,
                                                                    1,
                                                                    m_amr->getNumberOfGhostCells());

  // Compute the electric field and the current density.
  this->computeElectricField(E, m_cdr->getPhase(), m_fieldSolver->getPotential());
  this->computeJ(J);

  // Compute the dot product between E and J and coarsen it.
  DataOps::dotProduct(JdotE, J, E, m_amr->getMultiCutVofIterator(m_realm, m_phase));

  // Coarsen so we can integrate on the coarsest level.
  m_amr->arithmeticAverage(JdotE, m_realm, m_cdr->getPhase());

  // Integrate on the coarsest level.
  const int      integrationLevel = 0;
  const RealVect dx               = m_amr->getDx()[integrationLevel];

  // In an axisymmetric build the cell volumes differ, and multiply the integrand before the sum.
  if (Measure::axisymmetric) {
    DataOps::volumeScale(*(*JdotE)[integrationLevel], dx, m_amr->getProbLo());
  }

  DataOps::kappaSum(current,
                    *(*JdotE)[integrationLevel],
                    *m_amr->getRegularCells(m_realm, m_phase)[integrationLevel],
                    0,
                    *m_amr->getVofIterator(m_realm, m_phase)[integrationLevel]);

  // kappaSum only does the sum, we need int(dV) so multiply by dx^SpaceDim.
  if (!Measure::axisymmetric) {
    current *= dx.product();
  }

  return current;
}

Real
CdrPlasmaStepper::computeRelaxationTime()
{
  CH_TIME("CdrPlasmaStepper::computeRelaxationTime()");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::computeRelaxationTime()" << endl;
  }

  // TLDR: This computes the relaxation time as t = eps0/conductivity. Simple as that.

  // Allocate some data that can hold the conductivity and eps0/conductivity.

  Scratch<EBAMRCellData> relaxTime    = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                        phase::gas,
                                                                        1,
                                                                        m_amr->getNumberOfGhostCells());
  Scratch<EBAMRCellData> conductivity = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                           phase::gas,
                                                                           1,
                                                                           m_amr->getNumberOfGhostCells());

  // Compute the conductivity.
  this->computeCellConductivity(conductivity);

  // Coarsen it and put it on centroids.
  m_amr->arithmeticAverage(conductivity, m_realm, phase::gas);
  m_amr->interpGhostPwl(conductivity, m_realm, phase::gas);

  m_amr->interpToCentroids(conductivity, m_realm, phase::gas);

  // Compute relaxTime = eps0/conductivity
  DataOps::setValue(relaxTime, Units::eps0);
  DataOps::divideByScalar(relaxTime, conductivity);

  // Get the largest/smallest value in the data holder and return the smallest. This will be our relaxation time.
  Real maxVal = -std::numeric_limits<Real>::max();
  Real minVal = std::numeric_limits<Real>::max();

  DataOps::getMaxMinNorm(maxVal, minVal, relaxTime, m_amr->getMultiCutVofIterator(m_realm, phase::gas));

  return minVal;
}

Real
CdrPlasmaStepper::getTime() const
{
  return m_time;
}

Real
CdrPlasmaStepper::getDt()
{
  return m_dt;
}

void
CdrPlasmaStepper::deallocate()
{
  CH_TIME("CdrPlasmaStepper::deallocate()");
  if (m_verbosity > 3) {
    pout() << "CdrPlasmaStepper::deallocate()" << endl;
  }

  this->deallocateInternals();
  this->deallocateSolverInternals();
}

#ifdef CH_USE_HDF5
void
CdrPlasmaStepper::writeCheckpointData(CheckpointData& a_checkpoint, const int a_lvl) const
{
  CH_TIME("CdrPlasmaStepper::writeCheckpointData(CheckpointData, int)");
  if (m_verbosity > 3) {
    pout() << "CdrPlasmaStepper::writeCheckpointData(CheckpointData, int)" << endl;
  }

  // CDR solvers checkpoint their data
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    const RefCountedPtr<CdrSolver>& solver = solverIt();
    solver->writeCheckpointLevel(a_checkpoint, a_lvl);
  }

  // RTE solvers checkpoint their data
  for (auto solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
    const RefCountedPtr<RtSolver>& solver = solverIt();
    solver->writeCheckpointLevel(a_checkpoint, a_lvl);
  }

  m_fieldSolver->writeCheckpointLevel(a_checkpoint, a_lvl);
  m_sigma->writeCheckpointLevel(a_checkpoint, a_lvl);
}
#endif

#ifdef CH_USE_HDF5
void
CdrPlasmaStepper::readCheckpointData(CheckpointData& a_checkpoint, const int a_lvl)
{
  CH_TIME("CdrPlasmaStepper::readCheckpointData(CheckpointData, int)");
  if (m_verbosity > 3) {
    pout() << "CdrPlasmaStepper::readCheckpointData(CheckpointData, int)" << endl;
  }

  // CDR solvers read checkpoint data.
  for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<CdrSolver>& solver = solverIt();
    solver->readCheckpointLevel(a_checkpoint, a_lvl);
  }

  // RTE solvers read checkpoint data.
  for (auto solverIt = m_rte->iterator(); solverIt.ok(); ++solverIt) {
    RefCountedPtr<RtSolver>& solver = solverIt();
    solver->readCheckpointLevel(a_checkpoint, a_lvl);
  }

  m_fieldSolver->readCheckpointLevel(a_checkpoint, a_lvl);
  m_sigma->readCheckpointLevel(a_checkpoint, a_lvl);
}
#endif

VariableTable
CdrPlasmaStepper::variables() const
{
  CH_TIME("CdrPlasmaStepper::variables()");
  if (m_verbosity > 3) {
    pout() << "CdrPlasmaStepper::variables()" << endl;
  }

  VariableTable table = TimeStepper::variables();

  table.add(
    "J",
    "A/m^2",
    VariableTable::Kind::Cell,
    Location::Cell::Center,
    VariableTable::vectorComponents(),
    true,
    [this](LevelData<EBCellFAB>& a_output, int& a_comp, const std::string& a_outputRealm, const int a_level) -> void {
      this->writeData(a_output, a_comp, m_currentDensity, a_outputRealm, a_level, false, true);
    });

  // The Townsend coefficients are computed from the field when read, e.g. by an ExpressionTagger, and not plotted.
  table.add(
    "alpha",
    "1/m",
    VariableTable::Kind::Cell,
    Location::Cell::Center,
    {},
    false,
    [this](LevelData<EBCellFAB>& a_output, int& a_comp, const std::string& a_outputRealm, const int a_level) -> void {
      this->writeTownsendCoefficient(a_output, a_comp, a_outputRealm, a_level, true);
    });
  table.add(
    "eta",
    "1/m",
    VariableTable::Kind::Cell,
    Location::Cell::Center,
    {},
    false,
    [this](LevelData<EBCellFAB>& a_output, int& a_comp, const std::string& a_outputRealm, const int a_level) -> void {
      this->writeTownsendCoefficient(a_output, a_comp, a_outputRealm, a_level, false);
    });

  // The physics variables are computed per cell before plotting.
  if (m_physics->getNumberOfPlotVariables() > 0) {
    Vector<std::string> physicsNames = m_physics->getPlotVariableNames();

    table.add(
      "physics",
      "",
      VariableTable::Kind::Cell,
      Location::Cell::Center,
      std::vector<std::string>(physicsNames.stdVector()),
      true,
      [this](LevelData<EBCellFAB>& a_output, int& a_comp, const std::string& a_outputRealm, const int a_level) -> void {
        this->writeData(a_output, a_comp, m_physicsPlotVars, a_outputRealm, a_level, false, true);
      });
  }

  return table;
}

void
CdrPlasmaStepper::writeTownsendCoefficient(LevelData<EBCellFAB>& a_output,
                                           int&                  a_comp,
                                           const std::string&    a_outputRealm,
                                           const int             a_level,
                                           const bool            a_ionization) const noexcept
{
  CH_TIME("CdrPlasmaStepper::writeTownsendCoefficient");
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::writeTownsendCoefficient" << endl;
  }

  CH_assert(a_level >= 0);
  CH_assert(a_level <= m_amr->getFinestLevel());

  Scratch<LevelData<EBCellFAB>> scratch = m_amr->fetchLevelScratch(m_realm,
                                                                   m_phase,
                                                                   a_level,
                                                                   1,
                                                                   m_amr->getNumberOfGhostCells());

  const EBAMRCellData      electricField = m_amr->alias(m_phase, m_fieldSolver->getElectricField());
  const DisjointBoxLayout& dbl           = m_amr->getGrids(m_realm)[a_level];
  const DataIterator&      dit           = dbl.dataIterator();
  const RealVect           dx            = m_amr->getDx()[a_level];
  const RealVect           probLo        = m_amr->getProbLo();
  const int                nbox          = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    FArrayBox&       coefficient = (*scratch)[din].getFArrayBox();
    const FArrayBox& E           = (*electricField[a_level])[din].getFArrayBox();

    auto kernel = [&](const IntVect& iv) -> void {
      const RealVect pos = probLo + (RealVect(iv) + 0.5 * RealVect::Unit) * dx;
      const Real     e   = RealVect(D_DECL(E(iv, 0), E(iv, 1), E(iv, 2))).vectorLength();

      coefficient(iv, 0) = a_ionization ? m_physics->computeAlpha(e, pos) : m_physics->computeEta(e, pos);
    };

    BoxLoops::loop(dbl[din], kernel);
  }

  DataOps::setCoveredValue(scratch, *m_amr->getCoveredCells(m_realm, m_phase)[a_level], 0.0);

  m_amr->copyData(a_output, *scratch, a_level, a_outputRealm, m_realm, Interval(a_comp, a_comp), Interval(0, 0));

  a_comp++;
}

void
CdrPlasmaStepper::writeData(LevelData<EBCellFAB>& a_output,
                            int&                  a_comp,
                            const EBAMRCellData&  a_data,
                            const std::string&    a_outputRealm,
                            const int             a_level,
                            const bool            a_interpToCentroids,
                            const bool            a_interpGhost) const noexcept

{
  CH_TIMERS("CdrPlasmaStepper::writeData");
  CH_TIMER("CdrPlasmaStepper::writeData::allocate", t1);
  CH_TIMER("CdrPlasmaStepper::writeData::local_copy", t2);
  CH_TIMER("CdrPlasmaStepper::writeData::interp_ghost", t3);
  CH_TIMER("CdrPlasmaStepper::writeData::interp_centroid", t4);
  CH_TIMER("CdrPlasmaStepper::writeData::final_copy", t5);
  if (m_verbosity > 5) {
    pout() << "CdrPlasmaStepper::writeData" << endl;
  }

  CH_assert(a_level >= 0);
  CH_assert(a_level <= m_amr->getFinestLevel());
  CH_assert(a_data[a_level]->nComp() > 0);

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
  m_amr->copyData(*scratch, *a_data[a_level], a_level, m_realm, a_data.getRealm());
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

void
CdrPlasmaStepper::writeJ(LevelData<EBCellFAB>& a_output,
                         int&                  a_icomp,
                         const std::string&    a_outputRealm,
                         const int             a_level) const
{
  CH_TIMERS("CdrPlasmaStepper::writeJ");
  CH_TIMER("CdrPlasmaStepper::writeJ::allocate", t1);
  if (m_verbosity > 3) {
    pout() << "CdrPlasmaStepper::writeJ" << endl;
  }

  CH_assert(a_level >= 0);
  CH_assert(a_level <= m_amr->getFinestLevel());

  // Allocates storage for computing J.
  Scratch<EBAMRCellData> scratch = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                      phase::gas,
                                                                      SpaceDim,
                                                                      m_amr->getNumberOfGhostCells());

  // Compute the current density.
  this->computeJ(scratch);

  // Add the current density to the a_output data holder, starting on component a_icomp.
  const Interval srcInterv(0, SpaceDim - 1);
  const Interval dstInterv(a_icomp, a_icomp + SpaceDim - 1);
  m_amr->copyData(a_output, *(*scratch)[a_level], a_level, a_outputRealm, m_realm, dstInterv, srcInterv);

  // Need to inform the outside world about the change in starting component.
  a_icomp += SpaceDim;
}

void
CdrPlasmaStepper::prePlot()
{
  CH_TIME("CdrPlasmaStepper::prePlot");
  if (m_verbosity > 3) {
    pout() << "CdrPlasmaStepper::prePlot" << endl;
  }
  this->computePhysicsPlotVars(m_physicsPlotVars);
}

void
CdrPlasmaStepper::computePhysicsPlotVars(EBAMRCellData& a_plotVars) const noexcept
{
  CH_TIME("CdrPlasmaStepper::computePhysicsPlotVars");
  if (m_verbosity > 3) {
    pout() << "CdrPlasmaStepper::computePhysicsPlotVars" << endl;
  }

  // Number of output variables from CdrPlasmaPhysics
  const int numVars = m_physics->getNumberOfPlotVariables();

  if (numVars > 0) {

    const int numCdrSpecies = m_physics->getNumCdrSpecies();

    // Compute the electric field
    Scratch<EBAMRCellData> E = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                  phase::gas,
                                                                  SpaceDim,
                                                                  m_amr->getNumberOfGhostCells());
    this->computeElectricField(E, m_cdr->getPhase(), m_fieldSolver->getPotential());

    // Scratch data.
    Scratch<EBAMRCellData> scratch = m_amr->fetchScratch<EBAMRCellData>(m_realm,
                                                                        phase::gas,
                                                                        1,
                                                                        m_amr->getNumberOfGhostCells());

    // CDR and RTE densities
    const Vector<EBAMRCellData*> cdrDensities = m_cdr->getPhis();
    const Vector<EBAMRCellData*> rteDensities = m_rte->getPhis();

    // Compute the gradient of each species.
    std::vector<Scratch<EBAMRCellData>> cdrGradients;
    cdrGradients.reserve(numCdrSpecies);

    for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
      const int idx = solverIt.index();

      cdrGradients.emplace_back(
        m_amr->fetchScratch<EBAMRCellData>(m_realm, m_cdr->getPhase(), SpaceDim, m_amr->getNumberOfGhostCells()));

      // Copy the densities to a scratch data holder so we can compute the gradient. Must do this because
      // the gradient is a two-level AMR operator.
      DataOps::copy(scratch, *cdrDensities[idx]);
      m_amr->interpGhostPwl(scratch, m_realm, m_cdr->getPhase());

      // Now compute the gradient and coarsen/interpolate the invalid regions.
      m_amr->computeGradient(*cdrGradients[idx], scratch, m_realm, m_cdr->getPhase());
      m_amr->arithmeticAverage(*cdrGradients[idx], m_realm, m_cdr->getPhase());
      m_amr->interpGhost(*cdrGradients[idx], m_realm, m_cdr->getPhase());
    }

    // E and the gradients can be put on the centroids immediately because their lifetimes are limited to
    // this function.
    m_amr->interpToCentroids(E, m_realm, phase::gas);
    for (auto& grad : cdrGradients) {
      m_amr->interpToCentroids(*grad, m_realm, phase::gas);
    }

    // Level loop.
    for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
      const DisjointBoxLayout& dbl   = m_amr->getGrids(m_realm)[lvl];
      const DataIterator&      dit   = dbl.dataIterator();
      const EBISLayout&        ebisl = m_amr->getEBISLayout(m_realm, phase::gas)[lvl];
      const RealVect           dx    = m_amr->getDx()[lvl];

      // Patch loop.
      const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        const Box&     cellBox = dbl[din]; // <--- regular region.
        const EBISBox& ebisBox = ebisl[din];

        // This is stuff that is on a per-cell basis. We visit each cell and populate these fields and then pass them to
        // our nifty plasma physics object.
        Vector<Real>     localCdrDensities(cdrDensities.size(), 0.0);
        Vector<RealVect> localCdrGradients(cdrDensities.size(), RealVect::Zero);
        Vector<Real>     localRteDensities(rteDensities.size(), 0.0);
        Vector<Real>     plotVars(numVars, 0.0);

        // Irregular region.
        VoFIterator& vofit = (*m_amr->getVofIterator(m_realm, m_phase)[lvl])[din];

        // Output data holder.
        EBCellFAB&     output      = (*a_plotVars[lvl])[din];
        BaseFab<Real>& regularData = (*a_plotVars[lvl])[din].getSingleValuedFAB();

        // Regular kernel.
        auto regularKernel = [&](const IntVect& iv) -> void {
          const RealVect position = m_amr->getProbLo() + (0.5 * RealVect::Unit + RealVect(iv)) * dx;
          const RealVect localE   = RealVect(D_DECL((*(*E)[lvl])[din].getSingleValuedFAB()(iv, 0),
                                                  (*(*E)[lvl])[din].getSingleValuedFAB()(iv, 1),
                                                  (*(*E)[lvl])[din].getSingleValuedFAB()(iv, 2)));

          for (int i = 0; i < cdrDensities.size(); i++) {
            localCdrDensities[i] = (*(*cdrDensities[i])[lvl])[din].getSingleValuedFAB()(iv, 0);
          }

          for (int i = 0; i < numCdrSpecies; i++) {
            localCdrGradients[i] = RealVect(D_DECL((*(*cdrGradients[i])[lvl])[din].getSingleValuedFAB()(iv, 0),
                                                   (*(*cdrGradients[i])[lvl])[din].getSingleValuedFAB()(iv, 1),
                                                   (*(*cdrGradients[i])[lvl])[din].getSingleValuedFAB()(iv, 2)));
          }

          for (int i = 0; i < rteDensities.size(); i++) {
            localRteDensities[i] = (*(*rteDensities[i])[lvl])[din].getSingleValuedFAB()(iv, 0);
          }

          // Get plot variables from plasma physics.
          m_physics->getPlotVariables(plotVars,
                                      localCdrDensities,
                                      localCdrGradients,
                                      localRteDensities,
                                      localE,
                                      position,
                                      dx,
                                      m_dt,
                                      m_time,
                                      1.0);

          for (int icomp = 0; icomp < numVars; icomp++) {
            regularData(iv, icomp) = plotVars[icomp];
          }
        };

        auto irregularKernel = [&](const VolIndex& vof) -> void {
          const RealVect position = m_amr->getProbLo() + Location::position(Location::Cell::Centroid, vof, ebisBox, dx);
          const RealVect localE   = RealVect(
            D_DECL((*(*E)[lvl])[din](vof, 0), (*(*E)[lvl])[din](vof, 1), (*(*E)[lvl])[din](vof, 2)));

          for (int i = 0; i < cdrDensities.size(); i++) {
            localCdrDensities[i] = (*(*cdrDensities[i])[lvl])[din](vof, 0);
          }

          for (int i = 0; i < numCdrSpecies; i++) {
            localCdrGradients[i] = RealVect(D_DECL((*(*cdrGradients[i])[lvl])[din](vof, 0),
                                                   (*(*cdrGradients[i])[lvl])[din](vof, 1),
                                                   (*(*cdrGradients[i])[lvl])[din](vof, 2)));
          }

          for (int i = 0; i < rteDensities.size(); i++) {
            localRteDensities[i] = (*(*rteDensities[i])[lvl])[din](vof, 0);
          }

          // Get plot variables from plasma physics.
          m_physics->getPlotVariables(plotVars,
                                      localCdrDensities,
                                      localCdrGradients,
                                      localRteDensities,
                                      localE,
                                      position,
                                      dx,
                                      m_dt,
                                      m_time,
                                      ebisBox.volFrac(vof));

          for (int icomp = 0; icomp < numVars; icomp++) {
            output(vof, icomp) = plotVars[icomp];
          }
        };

        // Execute the kernels. Not vectorizable: m_physics->getPlotVariables is a virtual call per cell. Plot output.
        BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
        BoxLoops::loop(vofit, irregularKernel);
      }
    }

    // I want to coarsen and interpolate this data because it might otherwise contain bogus values.
    const Interval interv(0, numVars - 1);
    m_amr->arithmeticAverage(a_plotVars, m_realm, phase::gas, interv);
    m_amr->interpGhostPwl(a_plotVars, m_realm, phase::gas);
  }
}

void
CdrPlasmaStepper::postCheckpointSetup()
{
  CH_TIME("CdrPlasmaStepper::postCheckpointSetup()");
  if (m_verbosity > 3) {
    pout() << "CdrPlasmaStepper::postCheckpointSetup()" << endl;
  }

  // TLDR: This does all the post-operations after reading data from the checkpoint file.

  // Solve Poisson equation again.
  this->solvePoisson();

  // Update RTE solvers if the solver was stationary.
  if (this->stationaryRTE()) {
    constexpr Real dummyDt = 0.0;

    this->solveRadiativeTransfer(dummyDt);
  }

  // Prepare internal storage for time stepper
  this->allocateInternals();

  // Fill solvers with important stuff
  this->computeCdrDriftVelocities();
  this->computeCdrDiffusion();
}

void
CdrPlasmaStepper::printStepReport()
{
  CH_TIME("CdrPlasmaStepper::printStepReport()");
  if (m_verbosity > 4) {
    pout() << "CdrPlasmaStepper::printStepReport()" << endl;
  }

  // Compute the maximum electric field
  Real Emax = -std::numeric_limits<Real>::max();
  this->computeMaxElectricField(Emax, phase::gas);

  //
  Real        cdrMax    = -std::numeric_limits<Real>::max();
  std::string solverMax = "invalid solver";

  this->getCdrMax(cdrMax, solverMax);

  const Real dtCFL = m_dtCFL;

  std::string str;
  if (m_timeCode == TimeCode::Advection) {
    str = " (Restricted by advection)";
  }
  else if (m_timeCode == TimeCode::AdvectionDiffusion) {
    str = " (Restricted by advection-diffusion)";
  }
  else if (m_timeCode == TimeCode::Error) {
    str = " (Restricted by error)";
  }
  else if (m_timeCode == TimeCode::Diffusion) {
    str = " (Restricted by diffusion)";
  }
  else if (m_timeCode == TimeCode::Source) {
    MayDay::Error("CdrPlasmaStepper::stepReport - shouldn't happen, source term has been taken out of the design");
    str = " (Restricted by source term)";
  }
  else if (m_timeCode == TimeCode::RelaxationTime) {
    str = " (Restricted by relaxation time)";
  }
  else if (m_timeCode == TimeCode::Restricted) {
    str = " (Restricted by time stepper)";
  }
  else if (m_timeCode == TimeCode::Hardcap) {
    str = " (Restricted by a hardcap)";
  }
  pout() << "                                   mode  = " << str << endl
         << "                                   cfl   = " << m_dt / dtCFL << endl
         << "                                   Emax  = " << Emax << endl
         << "                                   n_max = " << cdrMax << "(" + solverMax + ")" << endl;
}

#include <CD_NamespaceFooter.H>
#include <utility>
