/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   main.cpp
 * @brief  Mirror deposition of a uniform particle density around a sphere on the axis, in axisymmetric coordinates.
 * @author Robert Marskar
 */

// Std includes
#include <cmath>

// Chombo includes
#include <CD_Initialize.H>

// Our includes
#include <CD_Driver.H>
#include <CD_ItoSolver.H>
#include <CD_Measure.H>
#include <CD_ParallelOps.H>
#include <CD_Random.H>
#include <CD_ComputationalGeometry.H>
#include <CD_BrownianWalkerStepper.H>

using namespace ChomboDischarge;
using namespace Physics::BrownianWalker;

/**
 * @brief Abort with a message if a condition does not hold.
 * @param[in] a_condition Condition.
 * @param[in] a_what      What failed.
 */
void
check(const bool a_condition, const std::string& a_what)
{
  if (!a_condition) {
    MayDay::Abort(("AxisymmetricMirror test failed: " + a_what).c_str());
  }
}

/**
 * @brief Deposit a uniform particle density around an electrode on the axis, with mirrored cut-cell deposition.
 * @details The electrode is a sphere centered on the axis, or a rod along the axis. The particles are drawn uniformly
 * in the three-dimensional volume of the domain, i.e. with r distributed as sqrt(u), and those inside the electrode
 * are removed. The density in the gas is then n0 = N*w/(pi*R^2*H). Native deposition leaves kappa*n0 in a cut cell,
 * and mirror deposition n0. The test checks the mean of phi/n0 over the cut cells, and the mean over regular cells
 * away from the electrode as a check of the sampling. The rod surface is a straight line in (r, z), so there the
 * reflection in (r, z) is exact and the factor r'/r in the Jacobian is all that makes the cut cells right.
 */
/**
 * @brief The options of the app block of the case.
 * @return The options.
 */
static const Options&
applicationOptions()
{
  static const Options table = Options("app", "Options of the AxisymmetricMirror test")
                                 .add<int>("num_particles", "Number of particles")
                                 .add<Real>("tolerance", "Statistical tolerance");

  return table;
}

int
main(int argc, char* argv[])
{
  dischargeApplicationOptions = &applicationOptions();

  ChomboDischarge::initialize(argc, argv);

  const int  numParticles = applicationOptions().value<int>(applicationBlock(), "num_particles");
  const Real tolerance    = applicationOptions().value<Real>(applicationBlock(), "tolerance");

  // The electrode on the axis, a sphere or a rod, comes from ComputationalGeometry.file.
  auto compgeom    = RefCountedPtr<ComputationalGeometry>(new ComputationalGeometry());
  auto amr         = RefCountedPtr<AmrMesh>(new AmrMesh());
  auto solver      = RefCountedPtr<ItoSolver>(new ItoSolver());
  auto timestepper = RefCountedPtr<TimeStepper>(new BrownianWalkerStepper(solver));
  auto tagger      = RefCountedPtr<CellTagger>(nullptr);
  auto engine      = RefCountedPtr<Driver>(new Driver(compgeom, timestepper, amr, tagger));

  engine->setupAndRun();

  const RealVect probLo = amr->getProbLo();
  const RealVect probHi = amr->getProbHi();

  check(probLo[0] == 0.0, "the domain must start at the axis");

  // Each rank draws its share of the particles, uniformly in the three-dimensional volume of the domain.
  const int  myParticles = numParticles / numProc() + ((procID() < numParticles % numProc()) ? 1 : 0);
  const Real weight      = 1.0;

  ParticleSoA<ItoParticle> drawn;

  for (int i = 0; i < myParticles; i++) {
    const Real r = probHi[0] * std::sqrt(Random::getUniformReal01());
    const Real z = probLo[1] + (probHi[1] - probLo[1]) * Random::getUniformReal01();

    drawn.append(RealVect(r, z), weight);
  }

  ParticleContainer<ItoParticle>& particles = solver->getParticles(ItoSolver::WhichContainer::Bulk);

  particles.clearParticles();
  particles.addParticlesDestructive(drawn);

  solver->removeCoveredParticles(EBRepresentation::ImplicitFunction, 0.0);

  const Real volume = Units::pi * probHi[0] * probHi[0] * (probHi[1] - probLo[1]);
  const Real n0     = numParticles * weight / volume;

  solver->depositParticles();

  const EBAMRCellData& phi = solver->getPhi();

  // Mean of phi/n0 over the cut cells and over the regular cells clear of the electrode and of the domain walls,
  // weighted by the volume of gas in each cell.
  const RefCountedPtr<BaseIF>& impFunc = compgeom->getGasImplicitFunction();

  Real cutSum    = 0.0;
  Real cutVol    = 0.0;
  Real nativeSum = 0.0;
  Real bulkSum   = 0.0;
  Real bulkVol   = 0.0;

  for (int lvl = 0; lvl <= amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl   = amr->getGrids(Realm::Primal)[lvl];
    const EBISLayout&        ebisl = amr->getEBISLayout(Realm::Primal, phase::gas)[lvl];
    const RealVect           dx    = amr->getDx()[lvl];

    for (DataIterator dit(dbl); dit.ok(); ++dit) {
      const EBISBox&       ebisbox    = ebisl[dit()];
      const BaseFab<bool>& validCells = (*amr->getValidCells(Realm::Primal)[lvl])[dit()];
      const IntVectSet     cells(dbl[dit()]);

      for (VoFIterator vofit(cells, ebisbox.getEBGraph()); vofit.ok(); ++vofit) {
        const VolIndex& vof = vofit();
        const IntVect   iv  = vof.gridIndex();
        const RealVect  pos = probLo + (RealVect(iv) + 0.5 * RealVect::Unit) * dx;

        // Deposition is not mirrored at the domain walls, so cells within reach of them are left out.
        const bool nearWall = pos[0] > probHi[0] - 3.0 * dx[0] || pos[1] < probLo[1] + 3.0 * dx[1] ||
                              pos[1] > probHi[1] - 3.0 * dx[1];

        if (!validCells(iv) || nearWall) {
          continue;
        }

        const Real kappa = ebisbox.volFrac(vof);
        const Real V     = kappa * Measure::cellVolume(iv, dx, probLo);
        const Real ratio = (*phi[lvl])[dit()](vof, 0) / n0;

        if (ebisbox.isIrregular(iv)) {
          cutSum += ratio * V;
          cutVol += V;
          nativeSum += kappa * V;
        }
        else if (kappa == 1.0 && std::abs(impFunc->value(pos)) > 4.0 * dx[0]) {
          bulkSum += ratio * V;
          bulkVol += V;
        }
      }
    }
  }

  cutSum    = ParallelOps::sum(cutSum);
  cutVol    = ParallelOps::sum(cutVol);
  nativeSum = ParallelOps::sum(nativeSum);
  bulkSum   = ParallelOps::sum(bulkSum);
  bulkVol   = ParallelOps::sum(bulkVol);

  const Real cutMean  = cutSum / cutVol;
  const Real bulkMean = bulkSum / bulkVol;

  pout() << "AxisymmetricMirror: mean phi/n0 in cut cells = " << cutMean << " (native deposition would give about "
         << nativeSum / cutVol << "), in regular cells = " << bulkMean << endl;

  check(cutVol > 0.0, "no cut cells");
  check(std::abs(bulkMean - 1.0) <= tolerance, "the density in the regular cells differs from n0");
  check(std::abs(cutMean - 1.0) <= tolerance, "the density in the cut cells differs from n0");

  ChomboDischarge::finalize();
}
