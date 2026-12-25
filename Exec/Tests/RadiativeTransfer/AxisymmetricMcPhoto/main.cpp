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
#include <memory>

// Chombo includes
#include <CD_Initialize.H>

// Our includes
#include <CD_Driver.H>
#include <CD_McPhoto.H>
#include <CD_Measure.H>
#include <CD_ParallelOps.H>
#include <CD_ComputationalGeometry.H>
#include <CD_EBGeometryIF.H>
#include <CD_RadiativeTransferStepper.H>
#include <CD_ParticleOps.H>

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
 * @details Photons are emitted from a Gaussian source exp(-R^2/(2 sigma^2)) centered on the axis, which in three
 * dimensions puts the variance sigma^2 in each Cartesian component of the emission point. They fly in isotropic
 * directions and are absorbed after exponentially distributed distances with the mean 1/kappa, whose second moment is
 * 2/kappa^2. With R the distance from the center of the source, the absorbed photons therefore have
 *
 *   <R^2> = 3 sigma^2 + 2/kappa^2.
 *
 * The moment is taken over the deposited density, with the volumes of the bodies of revolution, and compared within a
 * statistical tolerance. *
 * Flights in three dimensions against a sphere centered on the axis then check the EB intersection algorithms: raycast
 * and bisection must both find where the line first crosses the sphere.
 */
/**
 * @brief The options of the app block of the case.
 * @return The options.
 */
static const Options&
applicationOptions()
{
  static const Options table = Options("app", "Options of the AxisymmetricMcPhoto test")
                                 .add<Real>("tolerance", "Statistical tolerance of the photon counts");

  return table;
}

int
main(int argc, char* argv[])
{
  dischargeApplicationOptions = &applicationOptions();

  ChomboDischarge::initialize(argc, argv);

  const Case::Json stepperBlock = dischargeCase->block("stepper",
                                                       RadiativeTransferStepper::options(),
                                                       "RadiativeTransferStepper");

  const Real     kappa     = RadiativeTransferStepper::options().value<Real>(stepperBlock, "kappa");
  const Real     sigma     = RadiativeTransferStepper::options().value<Real>(stepperBlock, "blob_radius");
  const RealVect v         = RadiativeTransferStepper::options().value<RealVect>(stepperBlock, "blob_center");
  const Real     tolerance = applicationOptions().value<Real>(applicationBlock(), "tolerance");

  check(v[0] == 0.0, "the source must be centered on the axis");

  auto compgeom    = RefCountedPtr<ComputationalGeometry>(new ComputationalGeometry());
  auto amr         = RefCountedPtr<AmrMesh>(new AmrMesh());
  auto tagger      = RefCountedPtr<CellTagger>(nullptr);
  auto timestepper = RefCountedPtr<RadiativeTransferStepper>(new RadiativeTransferStepper("McPhoto"));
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

  // Flights from a lattice of starting points, in directions spread over the unit sphere, against a sphere of radius
  // a centered on the axis. Both EB intersection algorithms must find the first crossing of the three-dimensional line
  // with the sphere. Flights that cross at a grazing angle or pass the sphere within a small margin are skipped.
  const Real                  a      = 0.25;
  const Real                  zc     = 0.1;
  const Real                  length = 1.0;
  const RefCountedPtr<BaseIF> sphere(
    new EBGeometryIF(std::make_shared<EBGeometry::Pool>(EBGeometry::hostMemoryResource()),
                     EBGeometry::SphereSDF<Real>(EBGeometry::Vec3T<Real>(0.0, zc, 0.0), a),
                     true,
                     0.0));

  const int  numDirections = 200;
  const Real golden        = M_PI * (3.0 - std::sqrt(5.0));

  int  numHits      = 0;
  Real raycastError = 0.0;
  Real bisectError  = 0.0;

  for (int i = 0; i < 10; i++) {
    for (int j = 0; j < 10; j++) {
      const RealVect start(D_DECL(0.05 * i, zc - 0.5 + 0.1 * j, 0.0));

      const Real px = start[0];
      const Real pz = start[1] - zc;

      // Starting points inside the sphere or on its surface.
      if (std::sqrt(px * px + pz * pz) < a + 1.E-2) {
        continue;
      }

      for (int k = 0; k < numDirections; k++) {
        const Real cosTheta = 1.0 - 2.0 * (k + 0.5) / numDirections;
        const Real sinTheta = std::sqrt(1.0 - cosTheta * cosTheta);
        const Real phi      = golden * k;

        const std::array<Real, 3> d = {sinTheta * std::cos(phi), sinTheta * std::sin(phi), cosTheta};

        // |P + t d|^2 = a^2 with P = (px, 0, pz).
        const Real b    = px * d[0] + pz * d[2];
        const Real c    = px * px + pz * pz - a * a;
        const Real disc = b * b - c;

        bool exactHit = false;
        Real tExact   = 0.0;

        if (disc > 0.0) {
          tExact   = -b - std::sqrt(disc);
          exactHit = tExact > 0.0 && tExact < length;
        }

        // Skip near-misses, grazing crossings, and crossings near the end of the flight.
        if (std::abs(disc) < 1.E-2 * a * a || std::abs(tExact - length) < 1.E-2) {
          continue;
        }

        Real sRaycast = 0.0;
        Real sBisect  = 0.0;

        const bool raycastHit = ParticleOps::axisymmetricEBIntersectionRaycast(sphere,
                                                                               start,
                                                                               d,
                                                                               length,
                                                                               1.E-10,
                                                                               sRaycast);
        const bool bisectHit  = ParticleOps::axisymmetricEBIntersectionBisect(sphere, start, d, length, 1.E-2, sBisect);

        check(raycastHit == exactHit, "raycast does not agree with the exact crossing of the sphere");
        check(bisectHit == exactHit, "bisection does not agree with the exact crossing of the sphere");

        if (exactHit) {
          numHits++;

          raycastError = std::max(raycastError, std::abs(sRaycast * length - tExact));
          bisectError  = std::max(bisectError, std::abs(sBisect * length - tExact));
        }
      }
    }
  }

  pout() << "AxisymmetricMcPhoto: " << numHits << " flights cross the sphere, largest error raycast = " << raycastError
         << ", bisection = " << bisectError << endl;

  check(numHits > 0, "no flight crosses the sphere");
  check(raycastError <= 1.E-8, "raycast misplaces the crossing of the sphere");
  check(bisectError <= 1.E-8, "bisection misplaces the crossing of the sphere");

  ChomboDischarge::finalize();
}
