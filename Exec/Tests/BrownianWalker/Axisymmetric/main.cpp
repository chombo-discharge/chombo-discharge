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
#include <ParmParse.H>

// Our includes
#include <CD_Driver.H>
#include <CD_ItoSolver.H>
#include <CD_Measure.H>
#include <CD_ParallelOps.H>
#include <CD_RegularGeometry.H>
#include <CD_BrownianWalkerStepper.H>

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
 * @details The walkers start in a blob centred on the axis, each at a distance from the centre drawn from a Gaussian of
 * width sigma and in an isotropic direction in three dimensions, so every Cartesian component has the variance
 * sigma^2/3. Diffusion adds 2 D t to each. With r^2 = x^2 + y^2 the exact moments at the time t are
 *
 *   <r^2> = 2 (sigma^2/3 + 2 D t), and <(z - z0)^2> = sigma^2/3 + 2 D t.
 *
 * Both are compared with the weighted particle averages, within a statistical tolerance. The particles deposited on the
 * mesh, times the cell volumes of the bodies of revolution, must also sum to the total particle weight.
 */
int
main(int argc, char* argv[])
{
  ChomboDischarge::initialize(argc, argv);

  ParmParse pp("BrownianWalker");

  Real         sigma;
  Real         diffco;
  Real         stopTime;
  Real         tolerance;
  Vector<Real> v(SpaceDim);

  pp.get("blob_radius", sigma);
  pp.get("diffco", diffco);
  pp.getarr("blob_center", v, 0, SpaceDim);
  ParmParse("Driver").get("stop_time", stopTime);
  ParmParse("Axisymmetric").get("tolerance", tolerance);

  check(v[0] == 0.0, "the blob must be centred on the axis");

  auto compgeom    = RefCountedPtr<ComputationalGeometry>(new RegularGeometry());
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

  const Real component = sigma * sigma / 3.0 + 2.0 * diffco * stopTime;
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

  ChomboDischarge::finalize();
}
