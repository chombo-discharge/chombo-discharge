/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   main.cpp
 * @brief  The positive-streamer comparison of Bagheri et al., Plasma Sources Sci. Technol. 27 095002 (2018).
 * @author Robert Marskar
 */

// Std includes
#include <fstream>
#include <limits>

// Chombo includes
#include <CD_Initialize.H>

// Our includes
#include <CD_Driver.H>
#include <CD_FieldSolverFactory.H>
#include <CD_FieldSolverGMG.H>
#include <CD_CdrLayoutImplem.H>
#include <CD_CdrCTU.H>
#include <CD_RtLayoutImplem.H>
#include <CD_EddingtonSP1.H>
#include <CD_CdrPlasmaJSON.H>
#include <CD_CdrPlasmaGodunovStepper.H>
#include <CD_CdrPlasmaStreamerTagger.H>
#include <CD_Location.H>
#include <CD_ParallelOps.H>
#include <CD_ComputationalGeometry.H>
#include <CD_Units.H>

using namespace ChomboDischarge;
using namespace Physics::CdrPlasma;

/**
 * @brief The Godunov stepper, which also writes the quantities the comparison reports, at a fixed interval.
 * @details Each line of the report holds the time (ns), the streamer length L = L_z - z_max (cm), where z_max is the
 * height of the largest field strength, the largest field strength E_max (kV/cm), the number of electrons N_e, and the
 * total charge Q (nC). These are the quantities of the paper's figures 5-7, 8-11 and 13-14.
 */
class Bagheri2018Stepper : public CdrPlasmaGodunovStepper
{
public:
  /**
   * @brief Constructor.
   * @param[in] a_physics  Plasma physics.
   * @param[in] a_file     File the report is written to.
   * @param[in] a_interval Time between two lines of the report.
   */
  Bagheri2018Stepper(RefCountedPtr<CdrPlasmaPhysics>& a_physics, const std::string& a_file, const Real a_interval)
    : CdrPlasmaGodunovStepper(a_physics), m_file(a_file), m_interval(a_interval), m_nextReport(0.0)
  {}

  /**
   * @brief Advance the solver times, and write a line of the report when the next report time has been reached.
   * @param[in] a_step Time step number.
   * @param[in] a_time Time.
   * @param[in] a_dt   Time step.
   */
  void
  synchronizeSolverTimes(const int a_step, const Real a_time, const Real a_dt) override
  {
    CdrPlasmaGodunovStepper::synchronizeSolverTimes(a_step, a_time, a_dt);

    // The Driver also sets the solver times during the setup, before the solvers hold any data.
    const MFAMRCellData& E = m_fieldSolver->getElectricField();

    if (E.size() == 0 || E[0].isNull()) {
      return;
    }

    if (a_time >= m_nextReport) {
      this->report(a_time);

      while (m_nextReport <= a_time) {
        m_nextReport += m_interval;
      }
    }
  }

protected:
  /**
   * @brief File the report is written to.
   */
  std::string m_file;

  /**
   * @brief Time between two lines of the report.
   */
  Real m_interval;

  /**
   * @brief Time of the next line of the report.
   */
  Real m_nextReport;

  /**
   * @brief Write one line of the report.
   * @param[in] a_time Time.
   */
  void
  report(const Real a_time)
  {
    // The largest field strength in the valid cells of all levels, and its height.
    Real     maxE = 0.0;
    RealVect xMax = RealVect::Zero;

    const EBAMRCellData E = m_amr->alias(phase::gas, m_fieldSolver->getElectricField());

    for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
      const DisjointBoxLayout& dbl    = m_amr->getGrids(m_realm)[lvl];
      const EBISLayout&        ebisl  = m_amr->getEBISLayout(m_realm, phase::gas)[lvl];
      const RealVect           dx     = m_amr->getDx()[lvl];
      const RealVect           probLo = m_amr->getProbLo();

      for (DataIterator dit(dbl); dit.ok(); ++dit) {
        const EBISBox&       ebisbox    = ebisl[dit()];
        const BaseFab<bool>& validCells = (*m_amr->getValidCells(m_realm)[lvl])[dit()];
        const EBCellFAB&     field      = (*E[lvl])[dit()];
        const IntVectSet     cells(dbl[dit()]);

        for (VoFIterator vofit(cells, ebisbox.getEBGraph()); vofit.ok(); ++vofit) {
          const VolIndex& vof = vofit();

          if (validCells(vof.gridIndex())) {
            const Real e = RealVect(D_DECL(field(vof, 0), field(vof, 1), field(vof, 2))).vectorLength();

            if (e > maxE) {
              maxE = e;
              xMax = probLo + Location::position(Location::Cell::Center, vof, ebisbox, dx);
            }
          }
        }
      }
    }

    // The largest field over all ranks, and where it is.
    const std::pair<Real, RealVect> globalMax = ParallelOps::max(maxE, xMax);

    maxE = globalMax.first;

    const Real zMax = globalMax.second[SpaceDim - 1];

    // The number of electrons and the total charge.
    Real numElectrons = 0.0;
    Real charge       = 0.0;

    for (auto solverIt = m_cdr->iterator(); solverIt.ok(); ++solverIt) {
      const RefCountedPtr<CdrSolver>&  solver  = solverIt();
      const RefCountedPtr<CdrSpecies>& species = solverIt.getSpecies();

      const Real number = solver->computeMass();

      charge += species->getChargeNumber() * Units::Qe * number;

      if (species->getName() == "e") {
        numElectrons = number;
      }
    }

    if (procID() == 0) {
      const bool    first = (m_nextReport == 0.0);
      std::ofstream out(m_file, first ? std::ios::trunc : std::ios::app);

      if (first) {
        out << "# t (ns)\tL (cm)\tE_max (kV/cm)\tN_e\tQ (nC)\n";
      }

      out << a_time * 1.E9 << "\t" << (m_amr->getProbHi()[SpaceDim - 1] - zMax) * 1.E2 << "\t" << maxE * 1.E-5 << "\t"
          << numElectrons << "\t" << charge * 1.E9 << "\n";
    }
  }
};

/**
 * @brief The options of the app block of the case.
 * @return The options.
 */
static const Options&
applicationOptions()
{
  static const Options table = Options("app", "Options of the Bagheri2018 example")
                                 .add<Real>("voltage", "Applied voltage")
                                 .unit("V")
                                 .add<std::string>("report_file", "File the report is written to")
                                 .add<Real>("report_interval", "Time between reports")
                                 .unit("s");

  return table;
}

int
main(int argc, char* argv[])
{
  dischargeApplicationOptions = &applicationOptions();

  ChomboDischarge::initialize(argc, argv);

  const Case::Json  app      = applicationBlock();
  const Real        voltage  = applicationOptions().value<Real>(app, "voltage");
  const std::string report   = applicationOptions().value<std::string>(app, "report_file");
  const Real        interval = applicationOptions().value<Real>(app, "report_interval");

  // With ComputationalGeometry.file = regular the electrodes are the domain boundaries, as in the paper; rod.ebg adds
  // a rod electrode.
  auto compgeom = RefCountedPtr<ComputationalGeometry>(new ComputationalGeometry());

  auto amr         = RefCountedPtr<AmrMesh>(new AmrMesh());
  auto physics     = RefCountedPtr<CdrPlasmaPhysics>(new CdrPlasmaJSON());
  auto timestepper = RefCountedPtr<CdrPlasmaStepper>(new Bagheri2018Stepper(physics, report, interval));
  auto tagger      = RefCountedPtr<CellTagger>(new CdrPlasmaStreamerTagger(physics, timestepper, amr, compgeom));

  auto poiFactory = new FieldSolverFactory<FieldSolverGMG>();
  auto cdrFactory = new CdrFactory<CdrSolver, CdrCTU>();
  auto rteFactory = new RtFactory<RtSolver, EddingtonSP1>();

  auto poi = poiFactory->newSolver();
  auto cdr = cdrFactory->newLayout(physics->getCdrSpecies());
  auto rte = rteFactory->newLayout(physics->getRtSpecies());

  timestepper->setFieldSolver(poi);
  timestepper->setCdrSolvers(cdr);
  timestepper->setRadiativeTransferSolvers(rte);

  timestepper->setVoltage([voltage](const Real /*a_time*/) -> Real {
    return voltage;
  });

  auto engine = RefCountedPtr<Driver>(new Driver(compgeom, timestepper, amr, tagger));

  engine->setupAndRun();

  delete poiFactory;
  delete cdrFactory;
  delete rteFactory;

  ChomboDischarge::finalize();
}
