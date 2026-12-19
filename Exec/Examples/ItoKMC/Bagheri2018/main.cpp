/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   main.cpp
 * @brief  Ito-KMC version of the positive-streamer comparison of Bagheri et al., Plasma Sources Sci. Technol. 27
 * 095002 (2018).
 * @author Robert Marskar
 */

// Std includes
#include <fstream>

// Chombo includes
#include <CD_Initialize.H>

// Our includes
#include <CD_Driver.H>
#include <CD_FieldSolverGMG.H>
#include <CD_CdrCTU.H>
#include <CD_ItoSolver.H>
#include <CD_McPhoto.H>
#include <CD_ItoKMCJSON.H>
#include <CD_ItoKMCGodunovStepper.H>
#include <CD_ItoKMCStreamerTagger.H>
#include <CD_Location.H>
#include <CD_ParallelOps.H>
#include <CD_ComputationalGeometry.H>
#include <CD_Units.H>

using namespace ChomboDischarge;
using namespace Physics::ItoKMC;

/**
 * @brief The Godunov stepper, which also writes the quantities the comparison reports, at a fixed interval.
 * @details Each line of the report holds the time (ns), the streamer length L = L_z - z_max (cm), where z_max is the
 * height of the largest field strength, the largest field strength E_max (kV/cm), the number of electrons N_e, and the
 * total charge Q (nC). These are the quantities of the paper's figures 5-7, 8-11 and 13-14.
 */
class Bagheri2018Stepper : public ItoKMCGodunovStepper
{
public:
  /**
   * @brief Constructor.
   * @param[in] a_physics  Plasma physics.
   * @param[in] a_file     File the report is written to.
   * @param[in] a_interval Time between two lines of the report.
   */
  Bagheri2018Stepper(RefCountedPtr<ItoKMCPhysics>& a_physics, const std::string& a_file, const Real a_interval)
    : ItoKMCGodunovStepper(a_physics, "ItoSolver", "CdrCTU", "McPhoto", "FieldSolverGMG"),
      m_file(a_file),
      m_interval(a_interval),
      m_nextReport(0.0)
  {}

  /**
   * @brief Advance the solver times, and write a line of the report when the next report time has been reached.
   * @param[in] a_step Time step number.
   * @param[in] a_time Time.
   * @param[in] a_dt   Time step.
   */
  void
  synchronizeSolverTimes(const int a_step, const Real a_time, const Real a_dt) noexcept override
  {
    ItoKMCGodunovStepper::synchronizeSolverTimes(a_step, a_time, a_dt);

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

    const EBAMRCellData E = m_amr->alias(m_plasmaPhase, m_fieldSolver->getElectricField());

    for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
      const DisjointBoxLayout& dbl    = m_amr->getGrids(m_fluidRealm)[lvl];
      const EBISLayout&        ebisl  = m_amr->getEBISLayout(m_fluidRealm, m_plasmaPhase)[lvl];
      const RealVect           dx     = m_amr->getDx()[lvl];
      const RealVect           probLo = m_amr->getProbLo();

      const DataIterator& dit  = dbl.dataIterator();
      const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex&     din        = dit[mybox];
        const EBISBox&       ebisbox    = ebisl[din];
        const BaseFab<bool>& validCells = (*m_amr->getValidCells(m_fluidRealm)[lvl])[din];
        const EBCellFAB&     field      = (*E[lvl])[din];
        const IntVectSet     cells(dbl[din]);

        // The largest field strength in this box.
        Real     boxMaxE = 0.0;
        RealVect boxXMax = RealVect::Zero;

        for (VoFIterator vofit(cells, ebisbox.getEBGraph()); vofit.ok(); ++vofit) {
          const VolIndex& vof = vofit();

          if (validCells(vof.gridIndex())) {
            const Real e = RealVect(D_DECL(field(vof, 0), field(vof, 1), field(vof, 2))).vectorLength();

            if (e > boxMaxE) {
              boxMaxE = e;
              boxXMax = probLo + Location::position(Location::Cell::Center, vof, ebisbox, dx);
            }
          }
        }

#pragma omp critical(Bagheri2018Stepper_maxE)
        {
          if (boxMaxE > maxE) {
            maxE = boxMaxE;
            xMax = boxXMax;
          }
        }
      }
    }

    // The largest field over all ranks, and where it is.
    const std::pair<Real, RealVect> globalMax = ParallelOps::max(maxE, xMax);

    maxE = globalMax.first;

    const Real zMax = globalMax.second[SpaceDim - 1];

    // The number of electrons and the total charge: the particle weights of the Ito species, and the mass of the CDR
    // species.
    Real numElectrons = 0.0;
    Real charge       = 0.0;

    for (auto solverIt = m_ito->iterator(); solverIt.ok(); ++solverIt) {
      const RefCountedPtr<ItoSolver>&  solver  = solverIt();
      const RefCountedPtr<ItoSpecies>& species = solver->getSpecies();

      const ParticleContainer<ItoParticle>& particles = solver->getParticles(ItoSolver::WhichContainer::Bulk);

      Real number = 0.0;

      for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
        const DisjointBoxLayout& dbl = m_amr->getGrids(m_particleRealm)[lvl];

        const DataIterator& dit  = dbl.dataIterator();
        const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : number)
        for (int mybox = 0; mybox < nbox; mybox++) {
          const ParticleSoA<ItoParticle>& leaf = particles[lvl][dit[mybox]];

          for (std::size_t i = 0; i < leaf.size(); i++) {
            number += leaf.weight(i);
          }
        }
      }

      number = ParallelOps::sum(number);

      charge += species->getChargeNumber() * Units::Qe * number;

      if (species->getName() == "e") {
        numElectrons = number;
      }
    }

    // Species that ItoKMCJSON gives to CDR solvers, e.g. immobile ions with "solver": "cdr".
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

  // Seed the RNG.
  Random::seed();

  const Case::Json  app      = applicationBlock();
  const Real        voltage  = applicationOptions().value<Real>(app, "voltage");
  const std::string report   = applicationOptions().value<std::string>(app, "report_file");
  const Real        interval = applicationOptions().value<Real>(app, "report_interval");

  // With ComputationalGeometry.file = regular the electrodes are the domain boundaries, as in the paper; rod.ebg adds
  // a rod electrode.
  auto compgeom = RefCountedPtr<ComputationalGeometry>(new ComputationalGeometry());
  auto amr      = RefCountedPtr<AmrMesh>(new AmrMesh());
  auto physics  = RefCountedPtr<ItoKMCPhysics>(new ItoKMCJSON());
  auto stepper  = RefCountedPtr<ItoKMCStepper>(new Bagheri2018Stepper(physics, report, interval));
  auto tagger   = RefCountedPtr<CellTagger>(new ItoKMCStreamerTagger(physics, stepper, amr));

  stepper->setVoltage([voltage](const Real /*a_time*/) -> Real {
    return voltage;
  });

  auto engine = RefCountedPtr<Driver>(new Driver(compgeom, stepper, amr, tagger));

  engine->setupAndRun();

  ChomboDischarge::finalize();
}
