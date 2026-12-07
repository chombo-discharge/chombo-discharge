/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   main.cpp
 * @brief  Monte Carlo photons in axisymmetric (r, z) coordinates against the moments of three-dimensional transport.
 * @author Robert Marskar
 */

// Std includes
#include <cmath>

// Chombo includes
#include <ParmParse.H>

// Our includes
#include <CD_Driver.H>
#include <CD_McPhoto.H>
#include <CD_Measure.H>
#include <CD_ParallelOps.H>
#include <CD_RegularGeometry.H>
#include <CD_RadiativeTransferStepper.H>

using namespace ChomboDischarge;
using namespace Physics::RadiativeTransfer;

/**
 * @brief Abort with a message unless a condition holds.
 * @param[in] a_condition Condition.
 * @param[in] a_what      What failed.
 */
void
check(const bool a_condition, const std::string& a_what)
{
  if (!a_condition) {
    MayDay::Abort(("AxisymmetricMcPhoto test failed: " + a_what).c_str());
  }
}

/**
 * @details Photons are emitted from a Gaussian source exp(-R^2/(2 sigma^2)) centred on the axis, which in three
 * dimensions puts the variance sigma^2 in each Cartesian component of the emission point. They fly in isotropic
 * directions and are absorbed after exponentially distributed distances with the mean 1/kappa, whose second moment is
 * 2/kappa^2. With R the distance from the centre of the source, the absorbed photons therefore have
 *
 *   <R^2> = 3 sigma^2 + 2/kappa^2.
 *
 * The moment is taken over the deposited density, with the volumes of the bodies of revolution, and compared within a
 * statistical tolerance.
 */
int
main(int argc, char* argv[])
{
  ChomboDischarge::initialize(argc, argv);

  ParmParse pp("RadiativeTransferStepper");

  Real         kappa;
  Real         sigma;
  Real         tolerance;
  Vector<Real> v(SpaceDim);

  pp.get("kappa", kappa);
  pp.get("blob_radius", sigma);
  pp.getarr("blob_center", v, 0, SpaceDim);
  ParmParse("AxisymmetricMcPhoto").get("tolerance", tolerance);

  check(v[0] == 0.0, "the source must be centred on the axis");

  auto compgeom    = RefCountedPtr<ComputationalGeometry>(new RegularGeometry());
  auto amr         = RefCountedPtr<AmrMesh>(new AmrMesh());
  auto tagger      = RefCountedPtr<CellTagger>(nullptr);
  auto timestepper = RefCountedPtr<RadiativeTransferStepper<McPhoto>>(new RadiativeTransferStepper<McPhoto>());
  auto engine      = RefCountedPtr<Driver>(new Driver(compgeom, timestepper, amr, tagger));

  engine->setupAndRun();

  const EBAMRCellData& phi = timestepper->getPhi();

  Real sum   = 0.0;
  Real sumR2 = 0.0;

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
        const IntVect   iv  = vof.gridIndex();

        if (validCells(iv)) {
          const Real     n   = (*phi[lvl])[dit()](vof, 0) * ebisbox.volFrac(vof) * Measure::cellVolume(iv, dx, probLo);
          const RealVect pos = probLo + (RealVect(iv) + 0.5 * RealVect::Unit) * dx;
          const Real     R2  = pos[0] * pos[0] + (pos[1] - v[1]) * (pos[1] - v[1]);

          sum += n;
          sumR2 += n * R2;
        }
      }
    }
  }

  sum   = ParallelOps::sum(sum);
  sumR2 = ParallelOps::sum(sumR2);

  const Real exact = 3.0 * sigma * sigma + 2.0 / (kappa * kappa);
  const Real error = std::abs(sumR2 / sum - exact) / exact;

  pout() << "AxisymmetricMcPhoto: absorbed photons = " << sum << ", <R^2> = " << sumR2 / sum << " (exact " << exact
         << "), relative error = " << error << endl;

  check(sum > 0.0, "no photons were absorbed");
  check(error <= tolerance, "<R^2> differs from three-dimensional transport");

  ChomboDischarge::finalize();
}
