/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   main.cpp
 * @brief  Brownian walkers in axisymmetric (r, z) coordinates against the moments of three-dimensional diffusion.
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
#include <CD_ComputationalGeometry.H>
#include <CD_BrownianWalkerStepper.H>
#include <CD_DataOps.H>

using namespace ChomboDischarge;
using namespace Physics::BrownianWalker;

/**
 * @brief Abort with a message unless a condition holds.
 * @param[in] a_condition Condition.
 * @param[in] a_what      What failed.
 */
void
check(const bool a_condition, const std::string& a_what)
{
  if (!a_condition) {
    MayDay::Abort(("Axisymmetric test failed: " + a_what).c_str());
  }
}

/**
 * @details The walkers start in a blob centered on the axis, with each Cartesian component of the starting point drawn
 * from a normal distribution with the variance sigma^2. Diffusion adds 2 D t to each. With r^2 = x^2 + y^2 the exact
 * moments at the time t are
 *
 *   <r^2> = 2 (sigma^2 + 2 D t), and <(z - z0)^2> = sigma^2 + 2 D t.
 *
 * Both are compared with the weighted particle averages, within a statistical tolerance. The particles deposited on the
 * mesh, times the cell volumes of the bodies of revolution, must also sum to the total particle weight.
 *
 * A lattice of particles weighted as a uniform density then checks the cloud kernels next to the axis: CIC and TSC
 * must deposit the uniform density in every cell, and must interpolate the linear field E = (r, z) exactly, with the
 * radial component odd across the axis.
 */
/**
 * @brief The options of the app block of the case.
 * @return The options.
 */
static const Options&
applicationOptions()
{
  static const Options table = Options("app", "Options of the Axisymmetric test")
                                 .add<Real>("tolerance", "Statistical tolerance of the particle moments");

  return table;
}

int
main(int argc, char* argv[])
{
  dischargeApplicationOptions = &applicationOptions();

  ChomboDischarge::initialize(argc, argv);

  const Real              sigma     = dischargeCase->value("stepper.blob_radius").get<Real>();
  const Real              diffco    = dischargeCase->value("stepper.diffco").get<Real>();
  const std::vector<Real> v         = dischargeCase->value("stepper.blob_center").get<std::vector<Real>>();
  const Real              stopTime  = dischargeCase->value("driver.stop_time").get<Real>();
  const Real              tolerance = applicationOptions().value<Real>(applicationBlock(), "tolerance");

  check(v[0] == 0.0, "the blob must be centered on the axis");

  auto compgeom    = RefCountedPtr<ComputationalGeometry>(new ComputationalGeometry());
  auto amr         = RefCountedPtr<AmrMesh>(new AmrMesh());
  auto solver      = RefCountedPtr<ItoSolver>(new ItoSolver());
  auto timestepper = RefCountedPtr<TimeStepper>(new BrownianWalkerStepper(solver));
  auto tagger      = RefCountedPtr<CellTagger>(nullptr);
  auto engine      = RefCountedPtr<Driver>(new Driver(compgeom, timestepper, amr, tagger));

  engine->setupAndRun();

  // Weighted second moments of the particles.
  const ParticleContainer<ItoParticle>& particles = solver->getParticles(ItoSolver::WhichContainer::Bulk);

  Real sumW  = 0.0;
  Real sumR2 = 0.0;
  Real sumZ2 = 0.0;

  for (int lvl = 0; lvl <= particles.getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl = particles.getGrids()[lvl];

    for (DataIterator dit(dbl); dit.ok(); ++dit) {
      const auto& leaf = particles[lvl][dit()];

      for (std::size_t i = 0; i < leaf.size(); i++) {
        const RealVect& x = leaf.position(i);
        const Real      w = leaf.weight(i);

        sumW += w;
        sumR2 += w * x[0] * x[0];
        sumZ2 += w * (x[1] - v[1]) * (x[1] - v[1]);
      }
    }
  }

  sumW  = ParallelOps::sum(sumW);
  sumR2 = ParallelOps::sum(sumR2);
  sumZ2 = ParallelOps::sum(sumZ2);

  const Real component = sigma * sigma + 2.0 * diffco * stopTime;
  const Real errorR2   = std::abs(sumR2 / sumW - 2.0 * component) / (2.0 * component);
  const Real errorZ2   = std::abs(sumZ2 / sumW - component) / component;

  pout() << "Axisymmetric: <r^2> = " << sumR2 / sumW << " (exact " << 2.0 * component
         << "), <(z-z0)^2> = " << sumZ2 / sumW << " (exact " << component << ")" << endl;

  // The deposited density times the cell volumes, over the valid cells.
  solver->depositParticles();

  const EBAMRCellData& phi = solver->getPhi();

  Real mass = 0.0;

  for (int lvl = 0; lvl <= amr->getFinestLevel(); lvl++) {
    const DisjointBoxLayout& dbl    = amr->getGrids(Realm::Primal)[lvl];
    const EBISLayout&        ebisl  = amr->getEBISLayout(Realm::Primal, phase::gas)[lvl];
    const RealVect           dx     = amr->getDx()[lvl];
    const RealVect           probLo = amr->getProbLo();

    for (DataIterator dit(dbl); dit.ok(); ++dit) {
      const EBISBox&       ebisbox    = ebisl[dit()];
      const BaseFab<bool>& validCells = (*amr->getValidCells(Realm::Primal)[lvl])[dit()];
      const IntVectSet     cells(dbl[dit()]);

      for (VoFIterator vofit(cells, ebisbox.getEBGraph()); vofit.ok(); ++vofit) {
        const VolIndex& vof = vofit();

        if (validCells(vof.gridIndex())) {
          mass += (*phi[lvl])[dit()](vof, 0) * ebisbox.volFrac(vof) * Measure::cellVolume(vof.gridIndex(), dx, probLo);
        }
      }
    }
  }

  mass = ParallelOps::sum(mass);

  const Real massError = std::abs(mass - sumW) / sumW;

  pout() << "Axisymmetric: total weight = " << sumW << ", deposited = " << mass
         << ", relative difference = " << massError << endl;

  check(errorR2 <= tolerance, "<r^2> differs from three-dimensional diffusion");
  check(errorZ2 <= tolerance, "<(z-z0)^2> differs from three-dimensional diffusion");
  check(massError <= 1.E-10, "the deposited particles do not sum to the total weight");

  // A lattice of particles, numSub per cell and direction, with the weights 2 pi r dr dz of a uniform density one.
  const int      numSub = 8;
  const RealVect probLo = amr->getProbLo();
  const RealVect probHi = amr->getProbHi();
  const RealVect dx     = amr->getDx()[0];
  const Box      domain = amr->getDomains()[0].domainBox();
  const RealVect h      = dx / numSub;

  ParticleContainer<ItoParticle>& lattice = solver->getParticles(ItoSolver::WhichContainer::Bulk);

  lattice.clearParticles();

  ParticleSoA<ItoParticle> buffer;

  if (procID() == 0) {
    for (int i = 0; i < numSub * domain.size(0); i++) {
      for (int j = 0; j < numSub * domain.size(1); j++) {
        const RealVect x = probLo + RealVect(D_DECL(i + 0.5, j + 0.5, 0.0)) * h;

        buffer.append(x, 2.0 * M_PI * x[0] * h[0] * h[1]);
      }
    }
  }

  lattice.addParticlesDestructive(buffer);

  // Cells and particles at least three cells from the outer domain faces; the axis side is kept.
  auto interior = [&](const RealVect& a_x) -> bool {
    return a_x[0] < probHi[0] - 3.0 * dx[0] && a_x[1] > probLo[1] + 3.0 * dx[1] && a_x[1] < probHi[1] - 3.0 * dx[1];
  };

  const std::string        realm = solver->getRealm();
  const phase::which_phase phase = solver->getPhase();

  for (const DepositionType kernel : {DepositionType::CIC, DepositionType::TSC}) {
    const std::string name = (kernel == DepositionType::CIC) ? "CIC" : "TSC";

    // Every cell must receive the density one, the cells next to the axis included.
    EBAMRCellData rho;

    amr->allocate(rho, realm, phase, 1);

    DataOps::setValue(rho, 0.0);

    amr->depositWeight(rho,
                       realm,
                       phase,
                       lattice,
                       kernel,
                       CoarseFineDeposition::Transition,
                       IrregularDeposition::Native);

    Real densityError = 0.0;

    for (DataIterator dit(amr->getGrids(realm)[0]); dit.ok(); ++dit) {
      const FArrayBox& rhoFAB = (*rho[0])[dit()].getFArrayBox();

      for (BoxIterator bit(amr->getGrids(realm)[0][dit()]); bit.ok(); ++bit) {
        const IntVect  iv = bit();
        const RealVect x  = probLo + (RealVect(iv) + 0.5 * RealVect::Unit) * dx;

        if (interior(x)) {
          densityError = std::max(densityError, std::abs(rhoFAB(iv, 0) - 1.0));
        }
      }
    }

    densityError = ParallelOps::max(densityError);

    pout() << "Axisymmetric: " << name << " deposit of a uniform density, largest error = " << densityError << endl;

    check(densityError <= 1.E-2, name + " deposit of a uniform density is not uniform");

    // The field E = (r, z) at the cell centers must interpolate exactly, also next to the axis where the stencil reads
    // the mirrored cells.
    EBAMRCellData field;

    amr->allocate(field, realm, phase, SpaceDim);

    for (DataIterator dit(amr->getGrids(realm)[0]); dit.ok(); ++dit) {
      FArrayBox& fieldFAB = (*field[0])[dit()].getFArrayBox();

      for (BoxIterator bit(fieldFAB.box()); bit.ok(); ++bit) {
        const IntVect iv = bit();

        for (int dir = 0; dir < SpaceDim; dir++) {
          fieldFAB(iv, dir) = probLo[dir] + (iv[dir] + 0.5) * dx[dir];
        }
      }
    }

    amr->interpolateParticles<D_DECL(&ItoParticle::vx, &ItoParticle::vy, &ItoParticle::vz)>(lattice,
                                                                                            realm,
                                                                                            phase,
                                                                                            field,
                                                                                            kernel,
                                                                                            false);

    Real fieldError = 0.0;

    for (DataIterator dit(lattice.getGrids()[0]); dit.ok(); ++dit) {
      const auto& leaf = lattice[0][dit()];

      for (std::size_t i = 0; i < leaf.size(); i++) {
        const RealVect& x = leaf.position(i);

        if (interior(x)) {
          fieldError = std::max(fieldError, std::abs(Real(leaf.get<&ItoParticle::vx>(i)) - x[0]));
          fieldError = std::max(fieldError, std::abs(Real(leaf.get<&ItoParticle::vy>(i)) - x[1]));
        }
      }
    }

    fieldError = ParallelOps::max(fieldError);

    pout() << "Axisymmetric: " << name << " interpolation of E = (r, z), largest error = " << fieldError << endl;

    check(fieldError <= 1.E-5, name + " interpolation of a linear field is not exact");
  }

  ChomboDischarge::finalize();
}
