/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_FieldSolver.cpp
 * @brief  Implementation of CD_FieldSolver.H
 * @author Robert Marskar
 */

// Std includes
#include <iostream>

// Chombo includes
#include <EBArith.H>
#include <MFAMRIO.H>
#include <EBAMRIO.H>

// Our includes
#ifdef CH_USE_PETSC
#include <CD_FieldSolverAMG.H>
#endif
#include <CD_FieldSolverMG.H>
#include <CD_FieldSolverGMG.H>
#include <CD_FieldSolver.H>
#include <CD_Case.H>
#include <CD_BuildContext.H>
#include <CD_MultifluidAlias.H>
#include <CD_DataOps.H>
#include <CD_DischargeIO.H>
#include <CD_Units.H>
#include <CD_BoxLoops.H>
#include <CD_Measure.H>
#include <CD_NamespaceHeader.H>

constexpr int FieldSolver::m_comp;
constexpr int FieldSolver::m_nComp;

FieldSolver::FieldSolver()
  : m_realm(Realm::Primal),
    m_regridSlopes(true),
    m_fillElectrodePotential(false),
    m_verbosity(-1),
    m_timeStep(0),
    m_dt(0.0),
    m_time(0.0)
{
  CH_TIME("FieldSolver::FieldSolver()");

  m_className = "FieldSolver";
  m_casePath  = "stepper.field";

  // Default settings. The voltage is 1 V until the case or the program sets it.
  m_voltage = [](const Real /*a_time*/) -> Real {
    return 1.0;
  };

  this->setDataLocation(Location::Cell::Center);
  this->setDefaultDomainBcFunctions();
}

FieldSolver::~FieldSolver() = default;

Options
FieldSolver::baseOptions(const std::string& a_name)
{
  Options table = Options(a_name, "The field solver");

  table
    .add<int>("verbosity",
              "Amount of diagnostic output from the field solver; above 5 every call is traced. The convergence "
              "output of the linear solvers is set separately")
    .defaultValue(-1)
    .runtime()
    .add<std::string>("jump_bc",
                      "Condition on surfaces between gas and dielectrics. 'natural': the surface charge is given and "
                      "sets the jump in the displacement field. 'saturation_charge': the normal field on the gas side "
                      "is zero, and the surface charge is whatever makes it so. Not used without dielectrics")
    .defaultValue(std::string("natural"))
    .choices({"natural", "saturation_charge"});

  for (const std::string& dir : std::vector<std::string>{D_DECL("x", "y", "z")}) {
    for (const std::string side : {"lo", "hi"}) {
      table
        .tokens("bc." + dir + "." + side,
                "Condition on the " + side + " side in " + dir +
                  ": ['dirichlet', f] is the potential f times the applied voltage, ['neumann', g] the normal "
                  "derivative of the potential, g in V/m, ['dirichlet_custom'] or ['neumann_custom'] a function set "
                  "in code, and ['file', 'dirichlet' or 'neumann', path, points or identifier, f] or "
                  "['file_radial', 'dirichlet' or 'neumann', path, points, f] values read from a file, scaled by f "
                  "(and by the voltage for Dirichlet). Not used on the axis in RZ")
        .defaultValue(Case::Json::array({"dirichlet", 0.0}));
    }
  }

  table
    .add<std::vector<std::string>>("plot_vars",
                                   "Variables written to plot files: 'phi' (potential), 'rho' (space charge density), "
                                   "'E' (electric field), 'Esol' (electric field inside dielectrics), 'perm' "
                                   "(relative permittivity) and 'sigma' (surface charge density)")
    .defaultValue(std::vector<std::string>{"phi", "rho", "E"})
    .choices({"phi", "rho", "E", "Esol", "perm", "sigma"})
    .runtime()
    .add<bool>("use_regrid_slopes",
               "Interpolate the potential to new grids with limited slopes rather than piecewise constant values. The "
               "result is only the starting guess of the next solve")
    .defaultValue(true)
    .atRegrid()
    .add<bool>("fill_electrode_potential",
               "Write the electrode potential into cells inside electrodes, so that plots show the electrodes at their "
               "potential. Only affects plots")
    .defaultValue(false)
    .runtime()
    .advanced()
    .add<bool>("kappa_source",
               "Multiply the space charge density by the cut-cell volume fraction before solving. Set it to false only "
               "when the program already passes volume-weighted charge")
    .defaultValue(true)
    .runtime()
    .advanced();

  return table;
}

void
FieldSolver::setDataLocation(const Location::Cell a_dataLocation)
{
  CH_TIME("FieldSolver::setDataLocation(Location::Cell)");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::setDataLocation(Location::Cell)" << endl;
  }

  // This sets the data location for the FieldSolver -- we issue a warning regarding centroid discretizations because
  // the rest of chombo-discharge has not caught up with the centroid formulation.

  switch (a_dataLocation) {
  case Location::Cell::Center: {
    m_dataLocation = a_dataLocation;
    m_faceLocation = Location::Face::Center;

    break;
  }
  case Location::Cell::Centroid: {
    MayDay::Error(
      "FieldSolver::setDataLocation - centroid discretization is not yet fully supported in chombo-discharge");

    m_dataLocation = a_dataLocation;
    m_faceLocation = Location::Face::Centroid;

    break;
  }
  default: {
    MayDay::Error("FieldSolver::setDataLocation - location must be either cell center or cell centroid");

    break;
  }
  }
}

bool
FieldSolver::solve(const bool a_zeroPhi)
{
  CH_TIME("FieldSolver::solve(bool)");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::solve(bool)" << endl;
  }

  const bool converged = this->solve(m_potential, m_rho, a_zeroPhi);

  return converged;
}

bool
FieldSolver::solve(MFAMRCellData& a_potential, const bool a_zeroPhi)
{
  CH_TIME("FieldSolver::solve(MFAMRCellData, bool)");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::solve(MFAMRCellData, bool)" << endl;
  }

  const bool converged = this->solve(a_potential, m_rho, a_zeroPhi);

  return converged;
}

void
FieldSolver::setSolverPermittivities(const MFAMRCellData& /*a_permittivityCell*/,
                                     const MFAMRFluxData& /*a_permittivityFace*/,
                                     const MFAMRIVData& /*a_permittivityEB*/)
{
  CH_TIME("FieldSolver::setSolverPermittivities");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::setSolverPermittivities" << endl;
  }
}

void
FieldSolver::computeElectricField()
{
  CH_TIME("FieldSolver::computeElectricField()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::computeElectricField()" << endl;
  }

  this->computeElectricField(m_electricField, m_potential);
}

void
FieldSolver::allocate()
{
  CH_TIME("FieldSolver::allocate()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::allocate()" << endl;
  }

#ifdef CD_RZ
  // On the axis the solution is symmetric. No flux crosses an r-face at r = 0, but the ghost cells there feed the
  // gradients, so the low side in r takes a homogeneous Neumann condition whatever bc.x.lo says.
  if (m_amr->getProbLo()[0] == 0.0) {
    const std::function<Real(const RealVect, const Real)> zero = [](const RealVect /*a_pos*/, const Real /*a_time*/) {
      return 0.0;
    };

    m_domainBc.setBc(std::make_pair(0, Side::Lo), std::make_pair(ElectrostaticDomainBc::BcType::Neumann, zero));
  }
#endif

  m_amr->allocate(m_potential, m_realm, m_nComp);
  m_amr->allocate(m_rho, m_realm, m_nComp);
  m_amr->allocate(m_permittivityCell, m_realm, m_nComp);
  m_amr->allocate(m_permittivityFace, m_realm, m_nComp);
  m_amr->allocate(m_permittivityEB, m_realm, m_nComp);
  m_amr->allocate(m_electricField, m_realm, SpaceDim);

  m_amr->allocate(m_sigma, m_realm, phase::gas, m_nComp);

  DataOps::setValue(m_potential, 0.0);
  DataOps::setValue(m_rho, 0.0);
  DataOps::setValue(m_sigma, 0.0);
  DataOps::setValue(m_electricField, 0.0);

  // Set permittivities
  this->setPermittivities();
}

void
FieldSolver::preRegrid(const int /*a_lbase*/, const int /*a_oldFinestLevel*/)
{
  CH_TIME("FieldSolver::preRegrid(int, int)");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::preRegrid(int, int)" << endl;
  }

  // TLDR: This version does a backup of m_potential on the old grid. This is later used for interpolating onto
  //       the new grid (in the regrid routine).

  m_amr->allocate(m_cache, m_realm, m_nComp);
  m_amr->copyData(m_cache, m_potential);

  this->deallocate();
}

void
FieldSolver::computeDisplacementField(MFAMRCellData& a_displacementField, const MFAMRCellData& a_electricField)
{
  CH_TIME("FieldSolver::computeDisplacementField(MFAMRCellData, MFAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::computeDisplacementField(MFAMRCellData, MFAMRCellData)" << endl;
  }

  CH_assert(a_displacementField[0]->nComp() == SpaceDim);
  CH_assert(a_electricField[0]->nComp() == SpaceDim);

  // clang-format off
  // TLDR: This computes the displacement field D = eps*E on both phases. The data is either cell-centered or centroid-centered, and the
  //       permittivity can be spatially varying (in the dielectric). So, for the gas phase we only need to compute eps0*E while for the
  //       dielectric phase we have to iterate through each cell and find the corresponding permittivity.
  // clang-format on

  const Vector<Dielectric>& dielectrics = m_computationalGeometry->getDielectrics();

  // Make D = eps0*E
  DataOps::copy(a_displacementField, a_electricField);
  DataOps::scale(a_displacementField, Units::eps0);

  if (m_multifluidIndexSpace->numPhases() > 1 && dielectrics.size() > 0) {

    // Iterate through data
    for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
      const RealVect           dx     = m_amr->getDx()[lvl];
      const RealVect           probLo = m_amr->getProbLo();
      const DisjointBoxLayout& dbl    = m_amr->getGrids(m_realm)[lvl];
      const EBISLayout&        ebisl  = m_amr->getEBISLayout(m_realm, phase::solid)[lvl];
      const DataIterator&      dit    = dbl.dataIterator();

      const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        const Box      cellBox = dbl[din];
        const EBISBox& ebisbox = ebisl[din];
        VoFIterator&   vofit   = (*m_amr->getVofIterator(m_realm, phase::solid)[lvl])[din];

        // Get handle to data on the solid phase
        MFCellFAB& D    = (*a_displacementField[lvl])[din];
        EBCellFAB& Dsol = D.getPhase(phase::solid);
        FArrayBox& Dreg = Dsol.getFArrayBox();

        // Regular kernel
        auto regularKernel = [&](const IntVect& iv) -> void {
          if (ebisbox.isRegular(iv)) {
            const RealVect pos    = probLo + (0.5 * RealVect::Unit + RealVect(iv)) * dx;
            const Real     epsRel = this->getDielectricPermittivity(pos);

            for (int comp = 0; comp < SpaceDim; comp++) {
              Dreg(iv, comp) *= epsRel;
            }
          }
        };

        // Irregular kernel
        auto irregularKernel = [&](const VolIndex& vof) -> void {
          const RealVect pos    = probLo + Location::position(m_dataLocation, vof, ebisbox, dx);
          const Real     epsRel = this->getDielectricPermittivity(pos);

          for (int comp = 0; comp < SpaceDim; comp++) {
            Dsol(vof, comp) *= epsRel;
          }
        };

        // Not vectorizable: getDielectricPermittivity makes virtual BaseIF::value calls per cell.
        // Multi-cut N/A: singly-cut cells must use centroid position (irregular path).
        BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
        BoxLoops::loop(vofit, irregularKernel);
      }
    }
  }
}

Real
FieldSolver::computeEnergy(const MFAMRCellData& a_electricField)
{
  CH_TIME("FieldSolver::computeEnergy(MFAMRCellData)");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::computeEnergy(MFAMRCellData)" << endl;
  }

  CH_assert(a_electricField[0]->nComp() == SpaceDim);

  // clang-format off
  // TLDR: This routine computes Int(E*D dV) over the entire domain. Since we use conservative averaging, we coarsen E*D onto
  //       the coarsest grid level and do the integratino there.
  // clang-format on

  const bool reallyMultiPhase = (m_multifluidIndexSpace->numPhases() > 1);

  const int ghost = m_amr->getNumberOfGhostCells();

  Scratch<MFAMRCellData> D     = m_amr->fetchScratch<MFAMRCellData>(m_realm, SpaceDim, ghost);
  Scratch<MFAMRCellData> EdotD = m_amr->fetchScratch<MFAMRCellData>(m_realm, 1, ghost);

  // Compute D = eps*E and then the dot product E*D.
  this->computeDisplacementField(D, a_electricField);
  DataOps::dotProduct(EdotD, D, a_electricField);
  m_amr->conservativeAverage(EdotD, m_realm);

  // This defines a lambda which computes the energy in a specified phase
  auto phaseEnergy = [&EdotD, &amr = this->m_amr, this](const phase::which_phase a_phase) -> Real {
    const EBAMRCellData phaseEdotD = amr->alias(a_phase, *EdotD);

    Real energy = 0.0;

    for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
      const RealVect           dx    = m_amr->getDx()[lvl];
      const DisjointBoxLayout& dbl   = m_amr->getGrids(m_realm)[lvl];
      const EBISLayout&        ebisl = m_amr->getEBISLayout(m_realm, a_phase)[lvl];
      const DataIterator&      dit   = dbl.dataIterator();
      const RealVect           lo    = m_amr->getProbLo();

      const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din     = dit[mybox];
        const Box        cellBox = dbl[din];
        const EBISBox&   ebisbox = ebisl[din];

        const EBCellFAB&     data       = (*phaseEdotD[lvl])[din];
        const FArrayBox&     dataReg    = data.getFArrayBox();
        const BaseFab<bool>& validCells = (*m_amr->getValidCells(m_realm)[lvl])[din];

        Real localEnergy = 0.0;

        auto regularKernel = [&](const IntVect& iv) -> void {
          if (validCells(iv) && ebisbox.isRegular(iv)) {
            localEnergy += dataReg(iv, 0) * Measure::cellVolume(iv, dx, lo);
          }
        };

        // isIrregular guard removed: vofit already iterates only cut cells.
        auto irregularKernel = [&](const VolIndex& vof) -> void {
          const IntVect iv = vof.gridIndex();
          if (validCells(iv)) {
            const Real kappa = ebisbox.volFrac(vof);

            localEnergy += data(vof, 0) * kappa * Measure::cellVolume(iv, dx, lo);
          }
        };

        VoFIterator& vofit = (*m_amr->getVofIterator(m_realm, a_phase)[lvl])[din];

        // Not vectorizable: isRegular out-of-line + FP sum reduction.
        // Multi-cut N/A: singly-cut cells need kappa weighting (irregular path).
        BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
        BoxLoops::loop(vofit, irregularKernel);

#pragma omp atomic
        energy += localEnergy;
      }
    }

    return ParallelOps::sum(energy);
  };

  // Contributions from each phase.
  const Real Ug = phaseEnergy(phase::gas);
  const Real Us = reallyMultiPhase ? phaseEnergy(phase::solid) : 0.0;

  return 0.5 * (Ug + Us);
}

Real
FieldSolver::computeCapacitance()
{
  CH_TIME("FieldSolver::computeCapacitance()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::computeCapacitance()" << endl;
  }

  // clang-format off
  // TLDR: The energy density U = 0.5*C*V^2, or U = Int(E*D dV). We set the potential to one and solve the Poisson equation.
  //       We then compute U from E*D without sources and use C = 2*U/(V*V). The caveat to this approach is that the solver
  //       may have been set with a zero voltage, non-zero space charge and non-zero surface charge. Here, we do a "clean" solve
  //       with voltage set to 1, and without charges.
  // clang-format on

  const int ghost = m_amr->getNumberOfGhostCells();

  Scratch<MFAMRCellData> phi    = m_amr->fetchScratch<MFAMRCellData>(m_realm, 1, ghost);
  Scratch<MFAMRCellData> E      = m_amr->fetchScratch<MFAMRCellData>(m_realm, SpaceDim, ghost);
  Scratch<MFAMRCellData> source = m_amr->fetchScratch<MFAMRCellData>(m_realm, 1, ghost);
  Scratch<EBAMRIVData>   sigma  = m_amr->fetchScratch<EBAMRIVData>(m_realm, phase::gas, 1, ghost);

  DataOps::setValue(phi, 0.0);
  DataOps::setValue(E, 0.0);
  DataOps::setValue(source, 0.0);
  DataOps::setValue(sigma, 0.0);

  // Do a backup of the voltage.
  auto voltageBackup = m_voltage;
  auto voltageOne    = [](const Real /*a_time*/) -> Real {
    return 1.0;
  };

  // Set the voltage to one and use that to compute the potential/E-field
  this->setVoltage(voltageOne);

  // Do a solve without a source term.
  this->setPermittivities();
  this->solve(phi, source, sigma, true);
  this->computeElectricField(E, phi);

  // The energy is U = 0.5*CV^2 so we can just compute the electrostatic energy and revert that expression.
  const Real U = this->computeEnergy(E); // Electrostatic energy
  const Real C = 2.0 * U;                // C = 2*U/(V*V) but voltage is 1.

  // Set the voltage back to what it was.
  this->setVoltage(voltageBackup);

  return C;
}

void
FieldSolver::deallocate()
{
  CH_TIME("FieldSolver::deallocate()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::deallocate()" << endl;
  }

  m_potential.clear();
  m_electricField.clear();
  m_rho.clear();
  m_sigma.clear();
  m_permittivityCell.clear();
  m_permittivityFace.clear();
  m_permittivityEB.clear();
  m_grownCellVofIter.resize(0);
}

void
FieldSolver::regrid(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel)
{
  CH_TIME("FieldSolver::regrid(int, int, int)");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::regrid(int, int, int)" << endl;
  }

  const Interval interv(m_comp, m_comp);

  // Reallocate internals
  this->allocate();

  const EBCoarseToFineInterp::Type interpType = m_regridSlopes ? EBCoarseToFineInterp::Type::ConservativeMinMod
                                                               : EBCoarseToFineInterp::Type::ConservativePWC;

  // Regrid potential data holder
  m_amr->interpToNewGrids(m_potential, m_cache, a_lmin, a_oldFinestLevel, a_newFinestLevel, interpType);

  // Synchronize over levels.
  m_amr->conservativeAverage(m_potential, m_realm);
  m_amr->interpGhost(m_potential, m_realm);

  // Recompute E from the new potential.
  this->computeElectricField();

  // Deallocate the scratch storage.
  m_cache.clear();
}

void
FieldSolver::setRho(const Real a_rho)
{
  CH_TIME("FieldSolver::setRho(Real");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::setRho(Real)" << endl;
  }

  DataOps::setValue(m_rho, a_rho);

  m_amr->conservativeAverage(m_rho, m_realm);
  m_amr->interpGhost(m_rho, m_realm);
}

void
FieldSolver::setRho(const std::function<Real(const RealVect)>& a_rho)
{
  CH_TIME("FieldSolver::setRho(std::function<Real(const RealVect)>)");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::setRho(std::function<Real(const RealVect)>))" << endl;
  }

  DataOps::setValue(m_rho,
                    a_rho,
                    m_amr->getProbLo(),
                    m_amr->getDx(),
                    m_comp,
                    m_amr->getVofIterator(m_realm, phase::gas),
                    m_amr->getVofIterator(m_realm, phase::solid));

  m_amr->conservativeAverage(m_rho, m_realm);
  m_amr->interpGhost(m_rho, m_realm);
}

void
FieldSolver::setSigma(const Real a_sigma)
{
  CH_TIME("FieldSolver::setSigma(Real");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::setSigma(Real)" << endl;
  }

  DataOps::setValue(m_sigma, a_sigma);

  m_amr->arithmeticAverage(m_sigma, m_realm, phase::gas);
}

void
FieldSolver::setSigma(const std::function<Real(const RealVect)>& a_sigma)
{
  CH_TIME("FieldSolver::setSigma(std::function<Real(const RealVect)>)");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::setSigma(std::function<Real(const RealVect)>))" << endl;
  }

  DataOps::setValue(m_sigma,
                    a_sigma,
                    m_amr->getProbLo(),
                    m_amr->getDx(),
                    m_comp,
                    m_amr->getVofIterator(m_realm, phase::gas));

  m_amr->arithmeticAverage(m_sigma, m_realm, phase::gas);
}

void
FieldSolver::setComputationalGeometry(const RefCountedPtr<ComputationalGeometry>& a_computationalGeometry)
{
  CH_TIME("FieldSolver::setComputationalGeometry(RefCountedPtr<ComputationalGeometry>)");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::setComputationalGeometry(RefCountedPtr<ComputationalGeometry>)" << endl;
  }

  CH_assert(!a_computationalGeometry.isNull());

  m_computationalGeometry = a_computationalGeometry;
  m_multifluidIndexSpace  = m_computationalGeometry->getMfIndexSpace();

  this->setDefaultEbBcFunctions();
}

void
FieldSolver::setAmr(const RefCountedPtr<AmrMesh>& a_amr)
{
  CH_TIME("FieldSolver::setAmr(RefCountedPtr<AmrMesh>)");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::setAmr(RefCountedPtr<AmrMesh>)" << endl;
  }

  CH_assert(!a_amr.isNull());

  m_amr = a_amr;
}

void
FieldSolver::setVoltage(std::function<Real(const Real a_time)> a_voltage)
{
  CH_TIME("FieldSolver::setVoltage(std::function<Real(const Real a_time)>)");
  if (m_verbosity > 4) {
    pout() << "FieldSolver::setVoltage(std::function<Real(const Real a_time)>)" << endl;
  }

  m_voltage = std::move(a_voltage);
}

void
FieldSolver::setElectrodeDirichletFunction(const int a_electrode, const ElectrostaticEbBc::BcFunction& a_function)
{
  CH_TIME("FieldSolver::setElectrodeDirichletFunction(int, ElectrostaticEbBc::BcFunction)");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::setElectrodeDirichletFunction(int, ElectrostaticEbBc::BcFunction)" << endl;
  }

  m_ebBc.setEbBc(a_electrode, a_function);
}

void
FieldSolver::setVerbosity(const int a_verbosity)
{
  CH_TIME("FieldSolver::setVerbosity(int)");
  m_verbosity = a_verbosity;

  if (m_verbosity > 4) {
    pout() << "FieldSolver::setVerbosity(int)" << endl;
  }
}

void
FieldSolver::setTime(const int a_timeStep, const Real a_time, const Real a_dt)
{
  CH_TIME("FieldSolver::setTime(int, Real, Real)");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::setTime(int, Real, Real)" << endl;
  }

  m_timeStep = a_timeStep;
  m_time     = a_time;
  m_dt       = a_dt;
}

void
FieldSolver::setRealm(const std::string& a_realm)
{
  CH_TIME("FieldSolver::setRealm(std::string)");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::setRealm(std::string)" << endl;
  }

  m_realm = a_realm;
}

std::string
FieldSolver::getRealm() const
{
  CH_TIME("FieldSolver::getRealm()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::getRealm()" << endl;
  }

  return m_realm;
}

std::string
FieldSolver::getName() const
{
  return m_className;
}

void
FieldSolver::parseVerbosity()
{
  CH_TIME("FieldSolver::parseVerbosity()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::parseVerbosity()" << endl;
  }

  m_verbosity = this->option<int>("verbosity");
}

void
FieldSolver::parsePlotVariables()
{
  CH_TIME("FieldSolver::parsePlotVariables()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::parsePlotVariables()" << endl;
  }

  m_plotPotential          = false;
  m_plotRho                = false;
  m_plotElectricField      = false;
  m_plotPermittivity       = false;
  m_plotSigma              = false;
  m_plotElectricFieldSolid = false;

  const std::vector<std::string> str = this->option<std::vector<std::string>>("plot_vars");
  const int                      num = static_cast<int>(str.size());

  if (num > 0) {
    for (int i = 0; i < num; i++) {
      if (str[i] == "phi") {
        m_plotPotential = true;
      }
      else if (str[i] == "rho") {
        m_plotRho = true;
      }
      else if (str[i] == "E") {
        m_plotElectricField = true;
      }
      else if (str[i] == "Esol") {
        m_plotElectricFieldSolid = true;
      }
      else if (str[i] == "sigma") {
        m_plotSigma = true;
      }
      else if (str[i] == "perm") {
        m_plotPermittivity = true;
      }
      else {
        const std::string err = "FieldSolver::parsePlotVariables - unknown plot variable '" + str[i] +
                                "' (valid: 'phi', 'rho', 'E', 'perm', 'sigma', 'Esol')";

        MayDay::Error(err.c_str());
      }
    }
  }
}

void
FieldSolver::parseRegridSlopes()
{
  CH_TIME("FieldSolver::parseRegridSlopes()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::parseRegridSlopes()" << endl;
  }

  m_regridSlopes = this->option<bool>("use_regrid_slopes");
}

void
FieldSolver::parseFillElectrodePotential()
{
  CH_TIME("FieldSolver::parseFillElectrodePotential()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::parseFillElectrodePotential()" << endl;
  }

  m_fillElectrodePotential = this->option<bool>("fill_electrode_potential");
}

void
FieldSolver::parseVoltage()
{
  CH_TIME("FieldSolver::parseVoltage()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::parseVoltage()" << endl;
  }

  if (Case::hasActive() && Case::active().has("voltage")) {
    const Case::Json& caseJson = Case::active().json();

    this->setVoltage(BuildContext::caseVoltage(caseJson, BuildContext::makeOperators(caseJson)));
  }
}

std::string
FieldSolver::makeBcString(const int a_dir, const Side::LoHiSide a_side) const
{
  CH_TIME("FieldSolver::makeBcString(int, Side::LoHiSide)");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::makeBcString(int, Side::LoHiSide)" << endl;
  }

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

ElectrostaticDomainBc::BcType
FieldSolver::parseBcString(const std::string& a_str) const
{
  CH_TIME("FieldSolver::parseBcString(std::string)");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::parseBcString(std::string)" << endl;
  }

  ElectrostaticDomainBc::BcType ret;

  if (a_str == "dirichlet") {
    ret = ElectrostaticDomainBc::BcType::Dirichlet;
  }
  else if (a_str == "neumann") {
    ret = ElectrostaticDomainBc::BcType::Neumann;
  }
  else {
    MayDay::Error("ElectrostaticDomainBc::BcType - unknown BC type!");
  }

  return ret;
}

void
FieldSolver::setDefaultDomainBcFunctions()
{
  CH_TIME("FieldSolver::setDefaultDomainBcFunctions()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::setDefaultDomainBcFunctions()" << endl;
  }

  // Default space/time dependency of domain BCs.
  auto defaultDomainBcFunction = [](const RealVect& /*a_position*/, const Real /*a_time*/) -> Real {
    return 1.0;
  };

  m_domainBcFunctions.clear();
  for (int dir = 0; dir < SpaceDim; dir++) {
    for (SideIterator sit; sit.ok(); ++sit) {
      m_domainBcFunctions.emplace(std::make_pair(dir, sit()), defaultDomainBcFunction);
    }
  }
}

void
FieldSolver::setDefaultEbBcFunctions()
{
  CH_TIME("FieldSolver::setDefaultEbBcFunctions()");
  CH_assert(!m_computationalGeometry.isNull());
  if (m_verbosity > 5) {
    pout() << "FieldSolver::setDefaultEbBcFunctions()" << endl;
  }

  // TLDR: This sets the default potential function on the electrodes. We use a lambda for passing in
  //       some member variables (m_voltage, m_time) and get other parameters directly from the electrodes.
  //       We create one such voltage function for each electrode so that the voltage can be obtained
  //       anywhere on the electrode.

  const Vector<Electrode> electrodes = m_computationalGeometry->getElectrodes();

  for (int i = 0; i < electrodes.size(); i++) {
    const Electrode& elec = electrodes[i];

    const Real val  = (elec.isLive()) ? 1.0 : 0.0;
    const Real frac = elec.getFraction();

    ElectrostaticEbBc::BcFunction curFunc =
      [&, &time = this->m_time, &voltage = this->m_voltage, val, frac](const RealVect& /*a_position*/,
                                                                       const Real /*a_time*/) {
        return voltage(time) * val * frac;
      };

    m_ebBc.addEbBc(elec, curFunc);
  }
}

void
FieldSolver::setDomainSideBcFunction(const int                                a_dir,
                                     const Side::LoHiSide                     a_side,
                                     const ElectrostaticDomainBc::BcFunction& a_function)
{
  CH_TIME("FieldSolver::setDomainSideBcFunction(int, Side::LoHiSide, ElectrostaticDomainBc::BcFunction)");
  if (m_verbosity > 4) {
    pout() << "FieldSolver::setDomainSideBcFunction(int, Side::LoHiSide, ElectrostaticDomainBc::BcFunction)" << endl;
  }

  const ElectrostaticDomainBc::DomainSide domainSide = std::make_pair(a_dir, a_side);

  m_domainBcFunctions.at(domainSide) = a_function;
}

void
FieldSolver::parseDomainBc()
{
  CH_TIME("FieldSolver::parseDomainBc()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::parseDomainBc()" << endl;
  }

  // clang-format off
  // TLDR: This routine might seem big and complicated. What we are doing is that we are creating one function object which returns some value
  //       anywhere in space and time on a domain edge (face). The FieldSolver class supports Dirichlet and Neumann, and the below code simply
  //       creates those functions and associates them with an edge.
  //
  //       For flexibility we want to be able to specify the potential directly without invoking m_voltage, while at the same time we want to offer
  //       the simplistic method of setting a domain side to be "grounded", "live", or otherwise given by some fraction of m_voltage.
  //       We thus make a distinction between "dirichlet" and "dirichlet_custom". The difference between these is that for "dirichlet_custom" the contents
  //       of m_domainBcFunctions are used as boundary conditions. For "dirichlet 0.5" the contents of m_domainBcFunctions are multiplied by 0.5*m_voltage.
  //       The same approach is used for Neumann boundary conditions.
  // clang-format on

  for (int dir = 0; dir < SpaceDim; dir++) {
    for (SideIterator sit; sit.ok(); ++sit) {

      const ElectrostaticDomainBc::DomainSide domainSide = std::make_pair(dir, sit());
      const std::string                       bcString   = this->makeBcString(dir, sit());
      const Case::Json                        tokens     = this->option<Case::Json>(bcString);
      const int                               num        = static_cast<int>(tokens.size());

      const std::string str = Options::token<std::string>(tokens, 0, bcString);

      ElectrostaticDomainBc::BcType      bcType;
      ElectrostaticDomainBc::BcFunction& bcFunc = m_domainBcFunctions.at(domainSide); // = F(x,t) in the comments below

      std::function<Real(const RealVect, const Real)> curFunc;

      if (str == "file") {
        // Format: file <dirichlet|neumann> <path> <numPts_or_id> <multiplier>
        if (num != 5) {
          MayDay::Error("FieldSolver::parseDomainBc -- 'file' BC requires 5 arguments: "
                        "file <dirichlet|neumann> <path> <numPts_or_id> <multiplier>");
        }

        std::string bcTypeStr;
        std::string filename;

        Real val;

        bcTypeStr = Options::token<decltype(bcTypeStr)>(tokens, 1, bcString);
        filename  = Options::token<decltype(filename)>(tokens, 2, bcString);
        val       = Options::token<decltype(val)>(tokens, 4, bcString);

        bcType = this->parseBcString(bcTypeStr);

#if CH_SPACEDIM == 2
        int numPoints;
        numPoints = Options::token<decltype(numPoints)>(tokens, 3, bcString);

        auto table = std::make_shared<LookupTable1D<Real, 1>>(DataParser::simpleFileReadASCII(filename));
        table->prepareTable(0, static_cast<size_t>(numPoints), LookupTable::Spacing::Uniform);

        const int tangDir = 1 - dir; // sole tangential direction in 2D

        switch (bcType) {
        case ElectrostaticDomainBc::BcType::Dirichlet: {
          curFunc = [table, &voltage = this->m_voltage, &time = this->m_time, val, tangDir](const RealVect& a_pos,
                                                                                            const Real /*a_time*/) {
            return table->interpolate<0>(a_pos[tangDir]) * voltage(time) * val;
          };

          break;
        }
        case ElectrostaticDomainBc::BcType::Neumann: {
          curFunc = [table, val, tangDir](const RealVect& a_pos, const Real /*a_time*/) {
            return table->interpolate<0>(a_pos[tangDir]) * val;
          };

          break;
        }
        default: {
          MayDay::Error("FieldSolver::parseDomainBc -- unsupported BC type for file-based BC!");
          break;
        }
        }

#elif CH_SPACEDIM == 3
        std::string identifier;
        identifier = Options::token<decltype(identifier)>(tokens, 3, bcString);

        auto triColl = std::make_shared<TriangleCollection>(filename, identifier);

        switch (bcType) {
        case ElectrostaticDomainBc::BcType::Dirichlet: {
          curFunc = [triColl, &voltage = this->m_voltage, &time = this->m_time, val](const RealVect a_pos,
                                                                                     const Real     a_time) {
            const TriangleCollection::Vec3 queryPt{a_pos[0], a_pos[1], a_pos[2]};

            return triColl->interpolate(queryPt) * voltage(time) * val;
          };

          break;
        }
        case ElectrostaticDomainBc::BcType::Neumann: {
          curFunc = [triColl, val](const RealVect a_pos, const Real a_time) {
            const TriangleCollection::Vec3 queryPt{a_pos[0], a_pos[1], a_pos[2]};

            return triColl->interpolate(queryPt) * val;
          };

          break;
        }
        default: {
          MayDay::Error("FieldSolver::parseDomainBc -- unsupported BC type for file-based BC!");

          break;
        }
        }
#endif
      }
      else if (str == "file_radial") {
        // Format: file_radial <dirichlet|neumann> <path> <numPts> <multiplier>
        if (num != 5) {
          MayDay::Error("FieldSolver::parseDomainBc -- 'file_radial' BC requires 5 arguments: "
                        "file_radial <dirichlet|neumann> <path> <numPts> <multiplier>");
        }

        std::string bcTypeStr;
        std::string filename;
        int         numPoints;
        Real        val;

        bcTypeStr = Options::token<decltype(bcTypeStr)>(tokens, 1, bcString);
        filename  = Options::token<decltype(filename)>(tokens, 2, bcString);
        numPoints = Options::token<decltype(numPoints)>(tokens, 3, bcString);
        val       = Options::token<decltype(val)>(tokens, 4, bcString);

        bcType = this->parseBcString(bcTypeStr);

        auto table = std::make_shared<LookupTable1D<Real, 1>>(DataParser::simpleFileReadASCII(filename));
        table->prepareTable(0, static_cast<size_t>(numPoints), LookupTable::Spacing::Uniform);

        switch (bcType) {
        case ElectrostaticDomainBc::BcType::Dirichlet: {
          curFunc = [table, &voltage = this->m_voltage, &time = this->m_time, val, dir](const RealVect& a_pos,
                                                                                        const Real /*a_time*/) {
            Real r2 = 0.0;
            for (int d = 0; d < SpaceDim; d++) {
              if (d != dir) {
                r2 += a_pos[d] * a_pos[d];
              }
            }
            return table->interpolate<1>(std::sqrt(r2)) * voltage(time) * val;
          };

          break;
        }
        case ElectrostaticDomainBc::BcType::Neumann: {
          curFunc = [table, val, dir](const RealVect& a_pos, const Real /*a_time*/) {
            Real r2 = 0.0;
            for (int d = 0; d < SpaceDim; d++) {
              if (d != dir) {
                r2 += a_pos[d] * a_pos[d];
              }
            }
            return table->interpolate<1>(std::sqrt(r2)) * val;
          };

          break;
        }
        default: {
          MayDay::Error("FieldSolver::parseDomainBc -- unsupported BC type for file_radial BC!");

          break;
        }
        }
      }
      else if (str == "dirichlet_custom" || str == "neumann_custom") {
        if (num != 1) {
          MayDay::Error("FieldSolver::parseDomainBc -- dirichlet/neumann_custom takes exactly 1 argument");
        }

        curFunc = [&bcFunc, &time = this->m_time](const RealVect& a_pos, const Real /*a_time*/) {
          return bcFunc(a_pos, time);
        };

        bcType = (str == "dirichlet_custom") ? ElectrostaticDomainBc::BcType::Dirichlet
                                             : ElectrostaticDomainBc::BcType::Neumann;
      }
      else if (str == "dirichlet" || str == "neumann") {
        if (num != 2) {
          MayDay::Error("FieldSolver::parseDomainBc -- dirichlet/neumann takes exactly 2 arguments");
        }

        Real val;

        val = Options::token<decltype(val)>(tokens, 1, bcString);

        bcType = this->parseBcString(str);

        switch (bcType) {
        case ElectrostaticDomainBc::BcType::Dirichlet: {
          curFunc = [&bcFunc, &voltage = this->m_voltage, &time = this->m_time, val](const RealVect& a_pos,
                                                                                     const Real /*a_time*/) {
            return bcFunc(a_pos, time) * voltage(time) * val;
          };

          break;
        }
        case ElectrostaticDomainBc::BcType::Neumann: {
          curFunc = [&bcFunc, &time = this->m_time, val](const RealVect& a_pos, const Real /*a_time*/) {
            return bcFunc(a_pos, time) * val;
          };

          break;
        }
        default: {
          MayDay::Error("FieldSolver::parseDomainBc -- unsupported boundary condition requested!");

          break;
        }
        }
      }
      else {
        std::string errorString = "FieldSolver::parseDomainBc -- unknown BC keyword '";
        errorString += str;
        errorString += "' for ";
        errorString += bcString;
        MayDay::Error(errorString.c_str());
      }

      m_domainBc.setBc(domainSide, std::make_pair(bcType, curFunc));
    }
  }
}

void
FieldSolver::setPermittivities()
{
  CH_TIME("FieldSolver::setPermittivities()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::setPermittivities()" << endl;
  }

  const Real relEpsGas = m_computationalGeometry->getGasPermittivity();

  DataOps::setValue(m_permittivityCell, relEpsGas);
  DataOps::setValue(m_permittivityFace, relEpsGas);
  DataOps::setValue(m_permittivityEB, relEpsGas);

  const Vector<Dielectric>& dielectrics = m_computationalGeometry->getDielectrics();

  if (dielectrics.size() > 0 && m_multifluidIndexSpace->numPhases() > 1) {

    // Pre-build grown-box VoF iterators for the solid phase. These are used by setCellPermittivities.
    m_grownCellVofIter.resize(1 + m_amr->getFinestLevel());
    for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
      const DisjointBoxLayout& dbl2   = m_amr->getGrids(m_realm)[lvl];
      const EBISLayout&        ebisl2 = m_amr->getEBISLayout(m_realm, phase::solid)[lvl];
      const ProblemDomain&     dom    = m_amr->getDomains()[lvl];

      m_grownCellVofIter[lvl] = RefCountedPtr<LayoutData<VoFIterator>>(new LayoutData<VoFIterator>(dbl2));

      for (DataIterator dit2 = dbl2.dataIterator(); dit2.ok(); ++dit2) {
        const Box      grownBox = grow(dbl2[dit2], 1) & dom;
        const EBISBox& ebisbox2 = ebisl2[dit2()];
        (*m_grownCellVofIter[lvl])[dit2()].define(ebisbox2.getIrregIVS(grownBox), ebisbox2.getEBGraph());
      }
    }

    for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
      const DisjointBoxLayout& dbl    = m_amr->getGrids(m_realm)[lvl];
      const DataIterator&      dit    = dbl.dataIterator();
      const RealVect           dx     = m_amr->getDx()[lvl];
      const RealVect           probLo = m_amr->getProbLo();

      LevelData<EBCellFAB>       cellPerm;
      LevelData<EBFluxFAB>       facePerm;
      LevelData<BaseIVFAB<Real>> ebPerm;

      MultifluidAlias::aliasMF(cellPerm, phase::solid, *m_permittivityCell[lvl]);
      MultifluidAlias::aliasMF(facePerm, phase::solid, *m_permittivityFace[lvl]);
      MultifluidAlias::aliasMF(ebPerm, phase::solid, *m_permittivityEB[lvl]);

      const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        EBCellFAB&       cellPermFAB = cellPerm[din];
        EBFluxFAB&       facePermFAB = facePerm[din];
        BaseIVFAB<Real>& ebPermFAB   = ebPerm[din];
        const Box        cellBox     = dbl[din];
        const EBISBox&   ebisbox     = cellPermFAB.getEBISBox();

        this->setCellPermittivities(cellPermFAB, cellBox, ebisbox, probLo, dx, (*m_grownCellVofIter[lvl])[din]);
        this->setFacePermittivities(facePermFAB,
                                    cellBox,
                                    ebisbox,
                                    probLo,
                                    dx,
                                    (*m_amr->getFaceIterator(m_realm, phase::solid)[lvl])[din]);
        this->setEbPermittivities(ebPermFAB,
                                  cellBox,
                                  ebisbox,
                                  probLo,
                                  dx,
                                  (*m_amr->getVofIterator(m_realm, phase::solid)[lvl])[din]);
      }
    }
  }

  // The cut-face fluxes of the solvers interpolate face fluxes to the face centroid, and the interpolation can reach
  // tangential faces outside the grid patch, in the same phase. Those ghost faces must carry the permittivity of their
  // phase, but the code above leaves the solid-phase ghost cells and faces at the gas permittivity. So, per phase, fill
  // the ghost cells of the cell-centered permittivity, and average it onto the faces, including one layer of tangential
  // ghost faces.
  const Average  average  = Average::Arithmetic;
  const int      tanGhost = 1;
  const Interval interv   = Interval(0, 0);

  EBAMRCellData permCellGas;
  EBAMRCellData permCellSol;
  EBAMRFluxData permFluxGas;
  EBAMRFluxData permFluxSol;
  EBAMRIVData   permEBGas;
  EBAMRIVData   permEBSol;

  const RefCountedPtr<EBIndexSpace>& ebisGas = m_multifluidIndexSpace->getEBIndexSpace(phase::gas);
  const RefCountedPtr<EBIndexSpace>& ebisSol = m_multifluidIndexSpace->getEBIndexSpace(phase::solid);

  // Do the gas-phase.
  if (!(ebisGas.isNull())) {
    permCellGas = m_amr->alias(phase::gas, m_permittivityCell);
    permFluxGas = m_amr->alias(phase::gas, m_permittivityFace);
    permEBGas   = m_amr->alias(phase::gas, m_permittivityEB);

    // Coarsen cell and EB data.
    m_amr->average(permCellGas, m_realm, phase::gas, average);
    m_amr->average(permEBGas, m_realm, phase::gas, average);

    // Interpolate cell-centered permittivities to ghost cells; then average
    // cell-centered data to faces, including one ghost face.
    m_amr->interpGhost(permCellGas, m_realm, phase::gas);

    DataOps::averageCellToFace(permFluxGas,
                               permCellGas,
                               m_amr->getDomains(),
                               tanGhost,
                               interv,
                               interv,
                               average,
                               m_amr->getFaceIteratorWithTangentialGhosts(m_realm, phase::gas),
                               m_amr->getDomainFaceIteratorWithTangentialGhosts(m_realm, phase::gas, Side::Lo),
                               m_amr->getDomainFaceIteratorWithTangentialGhosts(m_realm, phase::gas, Side::Hi));

    m_amr->average(permFluxGas, m_realm, phase::gas, average);
  }

  if (!(ebisSol.isNull())) {
    permCellSol = m_amr->alias(phase::solid, m_permittivityCell);
    permFluxSol = m_amr->alias(phase::solid, m_permittivityFace);
    permEBSol   = m_amr->alias(phase::solid, m_permittivityEB);

    // Coarsen cell and EB data.
    m_amr->average(permCellSol, m_realm, phase::solid, average);
    m_amr->average(permEBSol, m_realm, phase::solid, average);

    // Interpolate cell-centered permittivities to ghost cells; then average
    // cell-centered data to faces, including one ghost face.
    m_amr->interpGhost(permCellSol, m_realm, phase::solid);

    DataOps::averageCellToFace(permFluxSol,
                               permCellSol,
                               m_amr->getDomains(),
                               tanGhost,
                               interv,
                               interv,
                               average,
                               m_amr->getFaceIteratorWithTangentialGhosts(m_realm, phase::solid),
                               m_amr->getDomainFaceIteratorWithTangentialGhosts(m_realm, phase::solid, Side::Lo),
                               m_amr->getDomainFaceIteratorWithTangentialGhosts(m_realm, phase::solid, Side::Hi));

    m_amr->average(permFluxSol, m_realm, phase::solid, average);
  }
}

void
FieldSolver::setCellPermittivities(EBCellFAB&      a_relPerm,
                                   const Box&      a_cellBox,
                                   const EBISBox&  a_ebisbox,
                                   const RealVect& a_probLo,
                                   const RealVect& a_dx,
                                   VoFIterator&    a_vofit)
{
  CH_TIME("FieldSolver::setCellPermittivities(EBCellFAB, Box, EBISBox, RealVect, Real)");
  if (m_verbosity > 10) {
    pout() << "FieldSolver::setCellPermittivities(EBCellFAB, Box, EBISBox, RealVect, Real)" << endl;
  }

  CH_assert(a_relPerm.nComp() == 1);

  BaseFab<Real>& relPermFAB = a_relPerm.getSingleValuedFAB();

  // Regular kernel
  auto regularKernel = [&](const IntVect& iv) -> void {
    if (a_ebisbox.isRegular(iv)) {
      const RealVect pos     = a_probLo + (0.5 * RealVect::Unit + RealVect(iv)) * a_dx;
      relPermFAB(iv, m_comp) = this->getDielectricPermittivity(pos);
    }
  };

  // Irregular kernel
  auto irregularKernel = [&](const VolIndex& vof) -> void {
    const RealVect pos     = a_probLo + Location::position(m_dataLocation, vof, a_ebisbox, a_dx);
    a_relPerm(vof, m_comp) = this->getDielectricPermittivity(pos);
  };

  // Not vectorizable: getDielectricPermittivity is an out-of-line call per cell.
  // Multi-cut N/A: singly-cut cells must use centroid position (irregular path).
  BoxLoops::loop<D_DECL(1, 1, 1)>(a_cellBox, regularKernel);
  BoxLoops::loop(a_vofit, irregularKernel);
}

void
FieldSolver::setFacePermittivities(EBFluxFAB&                          a_relPerm,
                                   const Box&                          a_cellBox,
                                   const EBISBox&                      a_ebisbox,
                                   const RealVect&                     a_probLo,
                                   const RealVect&                     a_dx,
                                   std::array<FaceIterator, SpaceDim>& a_faceIter)
{
  CH_TIME("FieldSolver::setFacePermittivities(EBFluxFAB, Box, EBISBox, RealVect, Real)");
  if (m_verbosity > 10) {
    pout() << "FieldSolver::setFacePermittivities(EBFluxFAB, Box, EBISBox, RealVect, Real)" << endl;
  }

  CH_assert(a_relPerm.nComp() == 1);

  for (int dir = 0; dir < SpaceDim; dir++) {

    // Kernel regions.
    const Box     facebox = surroundingNodes(a_cellBox, dir);
    FaceIterator& faceit  = a_faceIter[dir];

    // Single-valued data.
    BaseFab<Real>& relPermFAB = a_relPerm[dir].getSingleValuedFAB();

    // Regular kernel
    auto regularKernel = [&](const IntVect& iv) -> void {
      const RealVect pos     = a_probLo + a_dx * (RealVect(iv) + 0.5 * RealVect::Unit) - 0.5 * a_dx * BASISREALV(dir);
      relPermFAB(iv, m_comp) = this->getDielectricPermittivity(pos);
    };

    // Irregular kernel.
    auto irregularKernel = [&](const FaceIndex& face) -> void {
      const RealVect pos           = a_probLo + Location::position(m_faceLocation, face, a_ebisbox, a_dx);
      a_relPerm[dir](face, m_comp) = this->getDielectricPermittivity(pos);
    };

    // Not vectorizable: getDielectricPermittivity is an out-of-line call per cell.
    BoxLoops::loop<D_DECL(1, 1, 1)>(facebox, regularKernel);
    BoxLoops::loop(faceit, irregularKernel);
  }
}

void
FieldSolver::setEbPermittivities(BaseIVFAB<Real>& a_relPerm,
                                 const Box& /*a_cellBox*/,
                                 const EBISBox& a_ebisbox,
                                 const RealVect& /*a_probLo*/,
                                 const RealVect& a_dx,
                                 VoFIterator&    a_vofit)
{
  CH_TIME("FieldSolver::setEbPermittivities(BaseIVFAB<Real>, Box, EBISBox, RealVect, Real)");
  if (m_verbosity > 10) {
    pout() << "FieldSolver::setEbPermittivities(BaseIVFAB<Real>, Box, EBISBox, RealVect, Real)" << endl;
  }

  CH_assert(a_relPerm.nComp() == 1);

  auto kernel = [&](const VolIndex& vof) -> void {
    const RealVect pos = Location::position(Location::Cell::Boundary, vof, a_ebisbox, a_dx);

    a_relPerm(vof, m_comp) = this->getDielectricPermittivity(pos);
  };

  BoxLoops::loop(a_vofit, kernel);
}

void
FieldSolver::writePlotFile()
{
  CH_TIME("FieldSolver::writePlotFile()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::writePlotFile()" << endl;
  }

  // Number of output components
  const int numPlotVars = this->getNumberOfPlotVariables();

  // Get plot variable names
  const Vector<std::string> plotVarNames = getPlotVariableNames();

  // Allocate storage for output
  EBAMRCellData output;
  m_amr->allocate(output, m_realm, phase::gas, numPlotVars);

  // Copy internal data to be plotted over to 'output'
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    int icomp = 0;

    this->writePlotData(*output[lvl], icomp, m_realm, lvl, true);
  }

  // Filename
  char file_char[1000];
  sprintf(file_char, "%s.step%07d.%dd.hdf5", m_className.c_str(), m_timeStep, SpaceDim);

  // Need to alias because EBHDF5 is not too smart.
  Vector<LevelData<EBCellFAB>*> outputPtr(1 + m_amr->getFinestLevel());
  m_amr->alias(outputPtr, output);

  Vector<Real> covered_values(numPlotVars, 0.0);
  string       fname(file_char);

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

#ifdef CH_USE_HDF5
void
FieldSolver::writeCheckpointLevel(CheckpointData& a_checkpoint, const int a_level) const
{
  CH_TIME("FieldSolver::writeCheckpointLevel(CheckpointData, int)");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::writeCheckpointLevel(CheckpointData, int)" << endl;
  }

  // The potential is written per phase, through aliases of the multifluid data.
  for (const phase::which_phase curPhase : {phase::gas, phase::solid}) {
    if (!(m_multifluidIndexSpace->getEBIndexSpace(curPhase).isNull())) {
      RefCountedPtr<LevelData<EBCellFAB>> potential(new LevelData<EBCellFAB>());

      MultifluidAlias::aliasMF(*potential, curPhase, *m_potential[a_level]);

      const std::string name = (curPhase == phase::gas) ? "FieldSolver::m_potential(gas)"
                                                        : "FieldSolver::m_potential(solid)";

      a_checkpoint.writeVariable(name, m_realm, curPhase, potential);
    }
  }
}
#endif

#ifdef CH_USE_HDF5
void
FieldSolver::readCheckpointLevel(CheckpointData& a_checkpoint, const int a_level)
{
  CH_TIME("FieldSolver::readCheckpointLevel(CheckpointData, int)");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::readCheckpointLevel(CheckpointData, int)" << endl;
  }

  // The potential is read per phase, into aliases of the multifluid data.
  for (const phase::which_phase curPhase : {phase::gas, phase::solid}) {
    if (!(m_multifluidIndexSpace->getEBIndexSpace(curPhase).isNull())) {
      RefCountedPtr<LevelData<EBCellFAB>> potential(new LevelData<EBCellFAB>());

      MultifluidAlias::aliasMF(*potential, curPhase, *m_potential[a_level]);

      const std::string name = (curPhase == phase::gas) ? "FieldSolver::m_potential(gas)"
                                                        : "FieldSolver::m_potential(solid)";

      a_checkpoint.readVariable(name, m_realm, curPhase, potential);
    }
  }
}
#endif

void
FieldSolver::postCheckpoint()
{
  CH_TIME("FieldSolver::postCheckpoint()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::postCheckpoint()" << endl;
  }
}

void
FieldSolver::writePlotData(LevelData<EBCellFAB>& a_output,
                           int&                  a_comp,
                           const std::string&    a_outputRealm,
                           const int             a_level,
                           const bool            a_forceNoInterp) const noexcept
{
  CH_TIME("FieldSolver::writePlotData");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::writePlotData" << endl;
  }

  CH_assert(a_level >= 0);
  CH_assert(a_level <= m_amr->getFinestLevel());

  this->makeVariables(a_forceNoInterp).writePlotData(a_output, a_comp, a_outputRealm, a_level);
}

VariableTable
FieldSolver::variables() const
{
  CH_TIME("FieldSolver::variables");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::variables" << endl;
  }

  return this->makeVariables(false);
}

VariableTable
FieldSolver::makeVariables(const bool a_forceNoInterp) const
{
  CH_TIME("FieldSolver::makeVariables");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::makeVariables" << endl;
  }

  // Plotting writes the potential and the field on the centroids. If they are stored on the centers they are moved to
  // the centroids, unless a_forceNoInterp is true.
  const bool doInterp = (m_dataLocation == Location::Cell::Center) && !a_forceNoInterp;

  const auto multifluid =
    [this](const MFAMRCellData& a_data, const phase::which_phase a_phase, const bool a_interp) -> VariableTable::Plot {
    const MFAMRCellData* data = &a_data;

    return [this, data, a_phase, a_interp](LevelData<EBCellFAB>& a_output,
                                           int&                  a_comp,
                                           const std::string&    a_outputRealm,
                                           const int             a_level) -> void {
      this->writeMultifluidData(a_output, a_comp, *data, a_phase, a_outputRealm, a_level, a_interp);
    };
  };

  using Kind = VariableTable::Kind;

  VariableTable table;

  table.add("phi",
            "V",
            Kind::Multiphase,
            m_dataLocation,
            {},
            m_plotPotential,
            multifluid(m_potential, phase::gas, doInterp));
  table.add("rho", "C/m^3", Kind::Multiphase, m_dataLocation, {}, m_plotRho, multifluid(m_rho, phase::gas, false));
  table.add(
    "sigma",
    "C/m^2",
    Kind::Irregular,
    Location::Cell::Boundary,
    {},
    m_plotSigma,
    [this](LevelData<EBCellFAB>& a_output, int& a_comp, const std::string& a_outputRealm, const int a_level) -> void {
      this->writeSurfaceData(a_output, a_comp, *m_sigma[a_level], a_outputRealm, a_level);
    });
  table.add("perm",
            "1",
            Kind::Multiphase,
            m_dataLocation,
            {},
            m_plotPermittivity,
            multifluid(m_permittivityCell, phase::gas, false));
  table.add("E",
            "V/m",
            Kind::Multiphase,
            m_dataLocation,
            VariableTable::vectorComponents(),
            m_plotElectricField,
            multifluid(m_electricField, phase::gas, doInterp));
  table.add("Esol",
            "V/m",
            Kind::Multiphase,
            m_dataLocation,
            VariableTable::vectorComponents(),
            m_plotElectricFieldSolid,
            multifluid(m_electricField, phase::solid, doInterp));

  return table;
}

void
FieldSolver::writeMultifluidData(LevelData<EBCellFAB>&    a_output,
                                 int&                     a_comp,
                                 const MFAMRCellData&     a_data,
                                 const phase::which_phase a_phase,
                                 const std::string&       a_outputRealm,
                                 const int                a_level,
                                 const bool               a_interp) const noexcept

{
  CH_TIMERS("FieldSolver::writeMultifluidData");
  CH_TIMER("FieldSolver::writeMultifluidData::allocate", t1);
  CH_TIMER("FieldSolver::writeMultifluidData::local_copy", t2);
  CH_TIMER("FieldSolver::writeMultifluidData::interp_ghost", t3);
  CH_TIMER("FieldSolver::writeMultifluidData::centroid_interp", t4);
  CH_TIMER("FieldSolver::writeMultifluidData::set_data", t5);
  CH_TIMER("FieldSolver::writeMultifluidData::copy_to_output", t6);
  if (m_verbosity > 5) {
    pout() << "FieldSolver::writeMultifluidData" << endl;
  }

  CH_assert(a_level >= 0);
  CH_assert(a_level <= m_amr->getFinestLevel());

  // So the problem with the Chombo HDF5 I/O routines is that they are not really designed for multiphase. We happen to
  // know that a_data can be multifluid data which we want to put onto a single-phase data holder. There is ambiguity
  // only in the cut-cells because the data there has multiple degrees of freedom. We also happen to know that a_output
  // is on the gas phase. Our issue is that we need to decide if the gas-side or solid-side data goes into the output
  // data holder.
  const RefCountedPtr<EBIndexSpace>& ebisSol = m_multifluidIndexSpace->getEBIndexSpace(phase::solid);

  const bool reallyMultiPhase = !(ebisSol.isNull());

  // Allocate some scratch data that we can use. We happen to know that the
  // output data is always on the gas phase realm.
  const int numComp = a_data[0]->nComp();

  LevelData<EBCellFAB> scratchGas;
  LevelData<EBCellFAB> scratchSolid;
  LevelData<EBCellFAB> scratchGasCoar;
  LevelData<EBCellFAB> scratchSolidCoar;

  // Allocate the scratch storages.
  CH_START(t1);
  if (reallyMultiPhase) {
    m_amr->allocate(scratchGas, m_realm, phase::gas, a_level, numComp);
    m_amr->allocate(scratchSolid, m_realm, phase::solid, a_level, numComp);

    if (a_level > 0) {
      m_amr->allocate(scratchGasCoar, m_realm, phase::gas, a_level - 1, numComp);
      m_amr->allocate(scratchSolidCoar, m_realm, phase::solid, a_level - 1, numComp);
    }
  }
  else {
    m_amr->allocate(scratchGas, m_realm, phase::gas, a_level, numComp);

    if (a_level > 0) {
      m_amr->allocate(scratchGasCoar, m_realm, phase::gas, a_level - 1, numComp);
    }
  }
  CH_STOP(t1);

  // Copy into a_data into scratch storages.
  CH_START(t2);
  if (reallyMultiPhase) {
    LevelData<EBCellFAB> aliasGas;
    LevelData<EBCellFAB> aliasSolid;
    LevelData<EBCellFAB> aliasGasCoar;
    LevelData<EBCellFAB> aliasSolidCoar;

    MultifluidAlias::aliasMF(aliasGas, phase::gas, *a_data[a_level]);
    MultifluidAlias::aliasMF(aliasSolid, phase::solid, *a_data[a_level]);

    m_amr->copyData(scratchGas, aliasGas, a_level, m_realm, m_realm);
    m_amr->copyData(scratchSolid, aliasSolid, a_level, m_realm, m_realm);

    scratchGas.exchange();
    scratchSolid.exchange();

    if (a_level > 0) {
      MultifluidAlias::aliasMF(aliasGasCoar, phase::gas, *a_data[a_level - 1]);
      MultifluidAlias::aliasMF(aliasSolidCoar, phase::solid, *a_data[a_level - 1]);

      m_amr->copyData(scratchGasCoar, aliasGasCoar, a_level - 1, m_realm, m_realm);
      m_amr->copyData(scratchSolidCoar, aliasSolidCoar, a_level - 1, m_realm, m_realm);
    }
  }
  else {
    LevelData<EBCellFAB> aliasGas;
    LevelData<EBCellFAB> aliasGasCoar;

    MultifluidAlias::aliasMF(aliasGas, phase::gas, *a_data[a_level]);

    m_amr->copyData(scratchGas, aliasGas, a_level, m_realm, m_realm);

    if (a_level > 0) {
      MultifluidAlias::aliasMF(aliasGasCoar, phase::gas, *a_data[a_level - 1]);

      m_amr->copyData(scratchGasCoar, aliasGasCoar, a_level - 1, m_realm, m_realm);
    }

    scratchGas.exchange();
  }
  CH_STOP(t2);

  // Interpolate ghost cells on both phases.
  CH_START(t3);
  if (a_level > 0) {
    for (int icomp = 0; icomp < numComp; icomp++) {
      LevelData<EBCellFAB> data;
      LevelData<EBCellFAB> coarData;

      aliasLevelData<EBCellFAB>(data, &scratchGas, Interval(icomp, icomp));
      aliasLevelData<EBCellFAB>(coarData, &scratchGasCoar, Interval(icomp, icomp));

      m_amr->interpGhost(data, coarData, a_level, m_realm, phase::gas);
    }

    if (reallyMultiPhase) {
      for (int icomp = 0; icomp < numComp; icomp++) {
        LevelData<EBCellFAB> data;
        LevelData<EBCellFAB> coarData;

        aliasLevelData<EBCellFAB>(data, &scratchSolid, Interval(icomp, icomp));
        aliasLevelData<EBCellFAB>(coarData, &scratchSolidCoar, Interval(icomp, icomp));

        m_amr->interpGhost(data, coarData, a_level, m_realm, phase::solid);
      }
    }
  }
  CH_STOP(t3);

  // Put cell-centered data on centroid.
  CH_START(t4);
  if (a_interp) {
    m_amr->interpToCentroids(scratchGas, m_realm, phase::gas, a_level);

    if (reallyMultiPhase) {
      m_amr->interpToCentroids(scratchSolid, m_realm, phase::solid, a_level);
    }
  }
  CH_STOP(t4);

  // Go through all levels and grid patches and replace the covered gas-side scratch data with the regular solid-side
  // scratch data. On cut-cells we determine the data based on the a_phase input flag.
  CH_START(t5);
  if (reallyMultiPhase) {
    const ProblemDomain&     domain     = m_amr->getDomains()[a_level];
    const DisjointBoxLayout& dbl        = m_amr->getGrids(m_realm)[a_level];
    const EBISLayout&        ebislGas   = m_amr->getEBISLayout(m_realm, phase::gas)[a_level];
    const EBISLayout&        ebislSolid = m_amr->getEBISLayout(m_realm, phase::solid)[a_level];
    const DataIterator&      dit        = dbl.dataIterator();

    const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const EBISBox& ebisBoxGas   = ebislGas[din];
      const EBISBox& ebisBoxSolid = ebislSolid[din];

      const bool isGasRegular   = ebisBoxGas.isAllRegular();
      const bool isGasCovered   = ebisBoxGas.isAllCovered();
      const bool isGasIrregular = !isGasRegular && !isGasCovered;

      const bool isSolidRegular   = ebisBoxSolid.isAllRegular();
      const bool isSolidCovered   = ebisBoxSolid.isAllCovered();
      const bool isSolidIrregular = !isSolidRegular && !isSolidCovered;

      FArrayBox&       fabGas   = scratchGas[din].getFArrayBox();
      const FArrayBox& fabSolid = scratchSolid[din].getFArrayBox();

      // This is true if the current EBISBox covers a region that is either inside the gas phase
      // or inside the solid phase.
      const bool validData = !(isGasCovered && isSolidCovered);
      if (validData) {

        int comp;

        auto kernel = [&](const IntVect& iv) -> void {
          const bool coveredGas = ebisBoxGas.isCovered(iv);
          const bool irregGas   = ebisBoxGas.isIrregular(iv);

          const bool coveredSolid = ebisBoxSolid.isCovered(iv);
          const bool irregSolid   = ebisBoxSolid.isIrregular(iv);
          const bool regularSolid = ebisBoxSolid.isRegular(iv);

          if (regularSolid && coveredGas) {
            fabGas(iv, comp) = fabSolid(iv, comp);
          }
          else if (irregGas && irregSolid) {
            if (a_phase == phase::solid) {
              fabGas(iv, comp) = fabSolid(iv, comp);
            }
          }
          else if (irregGas && coveredSolid) {
            if (a_phase == phase::solid) {
              fabGas(iv, comp) = 0.0;
            }
          }
          else if (coveredGas && coveredSolid) {
            if (a_phase == phase::solid) {
              fabGas(iv, comp) = 0.0;
            }
          }
          else if (coveredGas && irregSolid) {
            fabGas(iv, comp) = fabSolid(iv, comp);
          }
          else if (irregSolid) {
            if (a_phase == phase::solid) {
              fabGas(iv, comp) = fabSolid(iv, comp);
            }
          }
        };

        if (isSolidRegular) {
          // In this case we are purely inside the solid region -- take the data from the solid phase.
          fabGas.copy(fabSolid);
        }
        else if (isSolidIrregular || (isSolidCovered && isGasIrregular)) {
          for (comp = 0; comp < numComp; comp++) {
            BoxLoops::loop<D_DECL(1, 1, 1)>(fabGas.box() & domain, kernel);
          }
        }
        else if (isGasIrregular && isSolidIrregular) {
          // In this case we are looking at a grid patch that lies on the gas-solid boundary. We need to determine which
          // cells go into the output region. We happen to know that all gas-side data is already filled, so we only
          // need to grok the solid-side data. Not vectorizable: multiple per-cell EB queries + dense data-dependent
          // branching (plot output only).
          for (comp = 0; comp < numComp; comp++) {
            BoxLoops::loop<D_DECL(1, 1, 1)>(fabGas.box() & domain, kernel);
          }
        }
        else if (isSolidCovered && isGasIrregular) {
          // In this case we are looking at a grid patch that lies on the gas-electrode boundary.
          // Not vectorizable: multiple per-cell EB queries + dense data-dependent branching (plot output only).
          for (comp = 0; comp < numComp; comp++) {
            BoxLoops::loop<D_DECL(1, 1, 1)>(fabGas.box() & domain, kernel);
          }
        }
      }
    }
  }
  CH_STOP(t5);

  // Copy the single-phase data to the output data holder.
  const Interval srcInterv(0, numComp - 1);
  const Interval dstInterv(a_comp, numComp - 1 + a_comp);

  CH_START(t6);
  m_amr->copyData(a_output,
                  scratchGas,
                  a_level,
                  a_outputRealm,
                  m_realm,
                  dstInterv,
                  srcInterv,
                  CopyStrategy::ValidGhost,
                  CopyStrategy::ValidGhost);
  CH_STOP(t6);

  a_comp += numComp;
}

void
FieldSolver::writeSurfaceData(LevelData<EBCellFAB>&             a_output,
                              int&                              a_comp,
                              const LevelData<BaseIVFAB<Real>>& a_data,
                              const std::string&                a_outputRealm,
                              const int                         a_level) const noexcept
{
  CH_TIME("FieldSolver::writeSurfaceData");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::writeSurfaceData" << endl;
  }

  CH_assert(a_level >= 0);
  CH_assert(a_level <= m_amr->getFinestLevel());

  const int numComp = a_data.nComp();

  // Put a_data in volume format.
  Scratch<LevelData<EBCellFAB>> scratch = m_amr->fetchLevelScratch(m_realm,
                                                                   phase::gas,
                                                                   a_level,
                                                                   numComp,
                                                                   m_amr->getNumberOfGhostCells());

  DataOps::setValue(scratch, 0.0);
  DataOps::incr(scratch, a_data, 1.0, (*m_amr->getVofIterator(m_realm, phase::gas)[a_level]));

  // Copy to a_output
  const Interval srcInterv = Interval(0, 0);
  const Interval dstInterv = Interval(a_comp, a_comp);
  m_amr->copyData(a_output,
                  *scratch,
                  a_level,
                  a_outputRealm,
                  m_realm,
                  dstInterv,
                  srcInterv,
                  CopyStrategy::ValidGhost,
                  CopyStrategy::ValidGhost);

  a_comp += numComp;
}

int
FieldSolver::getNumberOfPlotVariables() const
{
  CH_TIME("FieldSolver::getNumberOfPlotVariables()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::getNumberOfPlotVariables()" << endl;
  }

  return this->variables().numberOfPlotComponents();
}

Vector<std::string>
FieldSolver::getPlotVariableNames() const
{
  CH_TIME("FieldSolver::getPlotVariableNames()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::getPlotVariableNames()" << endl;
  }

  return this->variables().plotNames();
}

Vector<long long>
FieldSolver::computeLoads(const DisjointBoxLayout& a_dbl, const int /*a_level*/)
{
  CH_TIME("FieldSolver::computeLoads(DisjointBoxLayout, int)");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::computeLoads(DisjointBoxLayout, int)" << endl;
  }

  // TLDR: Compute the number of cells in each grid patch and return the result.

  Vector<long long> loads(a_dbl.size(), 0);

  const DataIterator& dit = a_dbl.dataIterator();

  const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din     = dit[mybox];
    const int        intCode = din.intCode();

    loads[intCode] = static_cast<long long>(a_dbl[din].numPts());
  }

  ParallelOps::sum(loads);

  return loads;
}

const std::function<Real(const Real a_time)>&
FieldSolver::getVoltage() const
{
  CH_TIME("FieldSolver::getVoltage()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::getVoltage()" << endl;
  }

  return m_voltage;
}

Real
FieldSolver::getCurrentVoltage() const
{
  CH_TIME("FieldSolver::getCurrentVoltage()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::getCurrentVoltage()" << endl;
  }

  return m_voltage(m_time);
}

Real
FieldSolver::getTime() const
{
  CH_TIME("FieldSolver::getTime()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::getTime()" << endl;
  }

  return m_time;
}

MFAMRCellData&
FieldSolver::getPotential()
{
  CH_TIME("FieldSolver::getPotential()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::getPotential()" << endl;
  }

  return m_potential;
}

MFAMRCellData&
FieldSolver::getElectricField()
{
  CH_TIME("FieldSolver::getElectricField()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::getElectricField()" << endl;
  }

  return m_electricField;
}

MFAMRCellData&
FieldSolver::getRho()
{
  CH_TIME("FieldSolver::getRho()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::getRho()" << endl;
  }

  return m_rho;
}

EBAMRIVData&
FieldSolver::getSigma()
{
  CH_TIME("FieldSolver::getSigma()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::getSigma()" << endl;
  }

  return m_sigma;
}

MFAMRCellData&
FieldSolver::getPermittivityCell()
{
  CH_TIME("FieldSolver::getPermittivityCell()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::getPermittivityCell()" << endl;
  }

  return m_permittivityCell;
}

MFAMRFluxData&
FieldSolver::getPermittivityFace()
{
  CH_TIME("FieldSolver::getPermittivityFace()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::getPermittivityFace()" << endl;
  }

  return m_permittivityFace;
}

MFAMRIVData&
FieldSolver::getPermittivityEB()
{
  CH_TIME("FieldSolver::getPermittivityEB()");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::getPermittivityEB()" << endl;
  }

  return m_permittivityEB;
}

void
FieldSolver::fillCoveredPotential(MFAMRCellData& a_phi) const noexcept
{
  CH_TIME("FieldSolver::fillCoveredPotential");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::fillCoveredPotential" << endl;
  }

  const Vector<Electrode>& electrodes = m_computationalGeometry->getElectrodes();

  if (electrodes.size() != 0) {
    EBAMRCellData phiGas = m_amr->alias(phase::gas, a_phi);

    // Lambda which returns the electrode potential at some position.
    auto potential = [&electrodes, this](const RealVect& pos) -> Real {
      Real minDist = std::numeric_limits<Real>::infinity();
      int  closest = 0;

      for (int i = 0; i < electrodes.size(); i++) {
        const RefCountedPtr<BaseIF> func = electrodes[i].getImplicitFunction();

        const Real curDist = std::abs(func->value(pos));

        if (curDist <= minDist) {
          minDist = curDist;
          closest = i;
        }
      }

      const bool live     = electrodes[closest].isLive();
      const Real U        = m_voltage(m_time);
      const Real fraction = electrodes[closest].getFraction();

      return live ? fraction * U : 0.0;
    };

    for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
      const DisjointBoxLayout& dbl    = m_amr->getGrids(m_realm)[lvl];
      const DataIterator&      dit    = dbl.dataIterator();
      const EBISLayout&        ebisl  = m_amr->getEBISLayout(m_realm, phase::gas)[lvl];
      const RealVect           dx     = m_amr->getDx()[lvl];
      const RealVect           probLo = m_amr->getProbLo();

      const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din     = dit[mybox];
        const EBISBox&   ebisbox = ebisl[din];
        const Box        cellBox = dbl[din];

        EBCellFAB& data    = (*phiGas[lvl])[din];
        FArrayBox& dataReg = data.getFArrayBox();

        auto regularKernel = [&](const IntVect& iv) -> void {
          if (ebisbox.isCovered(iv)) {
            const RealVect pos = probLo + (RealVect(iv) + 0.5 * RealVect::Unit) * dx;

            dataReg(iv, 0) = potential(pos);
          }
        };

        // Not vectorizable: potential(pos) makes virtual BaseIF::value calls per cell.
        BoxLoops::loop<D_DECL(1, 1, 1)>(cellBox, regularKernel);
      }
    }
  }
}

void
FieldSolver::aliasState(const FieldSolver& a_owner)
{
  CH_TIME("FieldSolver::aliasState");
  if (m_verbosity > 5) {
    pout() << "FieldSolver::aliasState" << endl;
  }

  // The data holders are vectors of reference-counted pointers to the level data, so copying them shares the storage.
  m_potential        = a_owner.m_potential;
  m_electricField    = a_owner.m_electricField;
  m_rho              = a_owner.m_rho;
  m_sigma            = a_owner.m_sigma;
  m_permittivityCell = a_owner.m_permittivityCell;
  m_permittivityFace = a_owner.m_permittivityFace;
  m_permittivityEB   = a_owner.m_permittivityEB;

  m_dataLocation           = a_owner.m_dataLocation;
  m_faceLocation           = a_owner.m_faceLocation;
  m_realm                  = a_owner.m_realm;
  m_multifluidIndexSpace   = a_owner.m_multifluidIndexSpace;
  m_computationalGeometry  = a_owner.m_computationalGeometry;
  m_amr                    = a_owner.m_amr;
  m_regridSlopes           = a_owner.m_regridSlopes;
  m_fillElectrodePotential = a_owner.m_fillElectrodePotential;
  m_verbosity              = a_owner.m_verbosity;
  m_timeStep               = a_owner.m_timeStep;
  m_dt                     = a_owner.m_dt;
  m_time                   = a_owner.m_time;
  m_domainBc               = a_owner.m_domainBc;
  m_ebBc                   = a_owner.m_ebBc;
  m_domainBcFunctions      = a_owner.m_domainBcFunctions;
  m_electrodeBcFunctions   = a_owner.m_electrodeBcFunctions;
  m_voltage                = a_owner.m_voltage;
}

const Registry<FieldSolver>&
FieldSolver::registry()
{
  static const Registry<FieldSolver> table = []() {
    Registry<FieldSolver> ret("field solver");

    ret.add<FieldSolverGMG>();
    ret.add<FieldSolverMG>();
#ifdef CH_USE_PETSC
    ret.add<FieldSolverAMG>();
#endif

    return ret;
  }();

  return table;
}

#include <CD_NamespaceFooter.H>
#include <utility>
