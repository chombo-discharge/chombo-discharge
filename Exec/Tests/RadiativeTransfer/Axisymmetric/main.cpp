/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   main.cpp
 * @brief  The stationary Eddington SP1 equation in axisymmetric (r, z) coordinates, against its exact solution.
 * @author Robert Marskar
 */

// Std includes
#include <cmath>

// Chombo includes
#include <CD_Initialize.H>

// Our includes
#include <CD_Driver.H>
#include <CD_EddingtonSP1.H>
#include <CD_Location.H>
#include <CD_Measure.H>
#include <CD_ParallelOps.H>
#include <CD_ComputationalGeometry.H>
#include <CD_Units.H>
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
    MayDay::Abort(("Axisymmetric test failed: " + a_what).c_str());
  }
}

/**
 * @brief The exact solution of the stationary SP1 equation kappa Psi - div(grad(Psi)/(3 kappa)) = eta/c in free space,
 * for the Gaussian source eta = A exp(-R^2/(2 sigma^2)) centered on the axis.
 * @details With lambda^2 = 3 kappa^2 the equation is the screened Poisson equation lap(Psi) - lambda^2 Psi = -3 kappa
 * eta/c, whose solution for a normalized Gaussian of width sigma is
 *
 *   u(R) = exp(lambda^2 sigma^2/2) / (8 pi R) * [exp(-lambda R) erfc((lambda sigma^2 - R)/(sqrt(2) sigma))
 *                                              - exp(lambda R) erfc((lambda sigma^2 + R)/(sqrt(2) sigma))].
 *
 * @param[in] a_R     Distance from the center of the source.
 * @param[in] a_kappa Absorption coefficient.
 * @param[in] a_amp   Source amplitude A.
 * @param[in] a_sigma Source width.
 * @return Psi(R).
 */
Real
exactPsi(const Real a_R, const Real a_kappa, const Real a_amp, const Real a_sigma)
{
  const Real lambda = std::sqrt(3.0) * a_kappa;
  const Real s2     = std::sqrt(2.0) * a_sigma;
  const Real scale  = 3.0 * a_kappa * a_amp / Units::c * std::pow(2.0 * Units::pi * a_sigma * a_sigma, 1.5);

  // the limit R -> 0, which the cell centers never reach exactly but may come close to
  const Real R = std::max(a_R, 1.E-12);

  const Real u = std::exp(0.5 * lambda * lambda * a_sigma * a_sigma) / (8.0 * Units::pi * R) *
                 (std::exp(-lambda * R) * std::erfc((lambda * a_sigma * a_sigma - R) / s2) -
                  std::exp(lambda * R) * std::erfc((lambda * a_sigma * a_sigma + R) / s2));

  return scale * u;
}

/**
 * @brief The L1 error on the coarsest level, relative to the L1 norm of the exact solution, with the volumes of the
 * bodies of revolution.
 * @param[in] a_amr  The mesh.
 * @param[in] a_phi  The solution.
 * @param[in] a_ctr  z-coordinate of the source center.
 * @param[in] a_kap  Absorption coefficient.
 * @param[in] a_amp  Source amplitude.
 * @param[in] a_sig  Source width.
 * @return The relative L1 error.
 */
Real
computeError(const AmrMesh&       a_amr,
             const EBAMRCellData& a_phi,
             const Real           a_ctr,
             const Real           a_kap,
             const Real           a_amp,
             const Real           a_sig)
{
  const RealVect           dx     = a_amr.getDx()[0];
  const RealVect           probLo = a_amr.getProbLo();
  const DisjointBoxLayout& dbl    = a_amr.getGrids(Realm::Primal)[0];
  const EBISLayout&        ebisl  = a_amr.getEBISLayout(Realm::Primal, phase::gas)[0];
  const DataIterator&      dit    = dbl.dataIterator();
  const int                nbox   = dit.size();

  Real error = 0.0;
  Real norm  = 0.0;

#pragma omp parallel for schedule(runtime) reduction(+ : error, norm)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din     = dit[mybox];
    const EBISBox&   ebisbox = ebisl[din];
    const EBCellFAB& phi     = (*a_phi[0])[din];
    const IntVectSet cells(dbl[din]);

    for (VoFIterator vofit(cells, ebisbox.getEBGraph()); vofit.ok(); ++vofit) {
      const VolIndex& vof   = vofit();
      const Real      cellV = ebisbox.volFrac(vof) * Measure::cellVolume(vof.gridIndex(), dx, probLo);
      const RealVect  pos   = probLo + Location::position(Location::Cell::Center, vof, ebisbox, dx);
      const Real      R     = std::sqrt(pos[0] * pos[0] + (pos[1] - a_ctr) * (pos[1] - a_ctr));
      const Real      exact = exactPsi(R, a_kap, a_amp, a_sig);

      error += std::abs(phi(vof, 0) - exact) * cellV;
      norm += std::abs(exact) * cellV;
    }
  }

  return ParallelOps::sum(error) / ParallelOps::sum(norm);
}

/**
 * @brief The options of the app block of the case.
 * @return The options.
 */
static const Options&
applicationOptions()
{
  static const Options table = Options("app", "Options of the Axisymmetric test")
                                 .add<Real>("min_order", "Smallest order of convergence of the error");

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

  const Real     kappa    = RadiativeTransferStepper::options().value<Real>(stepperBlock, "kappa");
  const Real     amp      = RadiativeTransferStepper::options().value<Real>(stepperBlock, "blob_amplitude");
  const Real     sigma    = RadiativeTransferStepper::options().value<Real>(stepperBlock, "blob_radius");
  const RealVect v        = RadiativeTransferStepper::options().value<RealVect>(stepperBlock, "blob_center");
  const Real     minOrder = applicationOptions().value<Real>(applicationBlock(), "min_order");

  check(v[0] == 0.0, "the source must be centered on the axis");

  const Case::Json& cells = dischargeCase->value("mesh.coarsest_domain");

  const IntVect coarseCells(D_DECL(cells[0].get<int>(), cells[1].get<int>(), cells[2].get<int>()));

  Real errors[2];

  for (int i = 0; i < 2; i++) {
    auto compgeom    = RefCountedPtr<ComputationalGeometry>(new ComputationalGeometry());
    auto amr         = RefCountedPtr<AmrMesh>(new AmrMesh());
    auto tagger      = RefCountedPtr<CellTagger>(nullptr);
    auto timestepper = RefCountedPtr<RadiativeTransferStepper>(new RadiativeTransferStepper("EddingtonSP1"));

    amr->setCoarsestGrid((1 << i) * coarseCells);
    amr->buildDomains();

    auto engine = RefCountedPtr<Driver>(new Driver(compgeom, timestepper, amr, tagger));

    engine->setupAndRun();

    errors[i] = computeError(*amr, timestepper->getPhi(), v[1], kappa, amp, sigma);

    pout() << "Axisymmetric: dx = " << amr->getDx()[0] << ", relative L1 error = " << errors[i] << endl;
  }

  const Real order = std::log2(errors[0] / errors[1]);

  pout() << "Axisymmetric: order of convergence = " << order << endl;

  check(order >= minOrder, "the order of convergence is below the minimum");

  ChomboDischarge::finalize();
}
