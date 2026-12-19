/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   main.cpp
 * @brief  Advection and diffusion in axisymmetric (r, z) coordinates: conservation, and an exact diffusion solution.
 * @author Robert Marskar
 */

// Std includes
#include <cmath>
#include <string>

// Our includes
#include <CD_Driver.H>
#include <CD_CdrCTU.H>
#include <CD_Location.H>
#include <CD_Measure.H>
#include <CD_ParallelOps.H>
#include <CD_ComputationalGeometry.H>
#include <CD_AdvectionDiffusionStepper.H>
#include <CD_Initialize.H>

using namespace ChomboDischarge;
using namespace Physics::AdvectionDiffusion;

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
 * @brief The volume-weighted L1 error on the coarsest level against a function of position.
 * @param[in] a_amr   The mesh.
 * @param[in] a_phi   The solution.
 * @param[in] a_exact The exact solution.
 * @return The L1 error over the gas volume.
 */
Real
computeError(const AmrMesh& a_amr, const EBAMRCellData& a_phi, const std::function<Real(const RealVect&)>& a_exact)
{
  const RealVect           dx     = a_amr.getDx()[0];
  const RealVect           probLo = a_amr.getProbLo();
  const DisjointBoxLayout& dbl    = a_amr.getGrids(Realm::Primal)[0];
  const EBISLayout&        ebisl  = a_amr.getEBISLayout(Realm::Primal, phase::gas)[0];
  const DataIterator&      dit    = dbl.dataIterator();
  const int                nbox   = dit.size();

  Real error  = 0.0;
  Real volume = 0.0;

#pragma omp parallel for schedule(runtime) reduction(+ : error, volume)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din     = dit[mybox];
    const EBISBox&   ebisbox = ebisl[din];
    const EBCellFAB& phi     = (*a_phi[0])[din];
    const IntVectSet cells(dbl[din]);

    for (VoFIterator vofit(cells, ebisbox.getEBGraph()); vofit.ok(); ++vofit) {
      const VolIndex& vof   = vofit();
      const Real      kappa = ebisbox.volFrac(vof);
      const Real      cellV = Measure::cellVolume(vof.gridIndex(), dx, probLo);
      const RealVect  pos   = probLo + Location::position(Location::Cell::Center, vof, ebisbox, dx);

      error += std::abs(phi(vof, 0) - a_exact(pos)) * kappa * cellV;
      volume += kappa * cellV;
    }
  }

  return ParallelOps::sum(error) / ParallelOps::sum(volume);
}

/**
 * @brief The options of the app block of the case. Each mode reads its own options.
 * @return The options.
 */
static const Options&
applicationOptions()
{
  static const Options table = Options("app", "Options of the Axisymmetric test")
                                 .add<std::string>("mode", "Which test to run")
                                 .choices({"conservation", "diffusion", "converging"})
                                 .add<Real>("tolerance", "Tolerance of the conservation and converging tests")
                                 .optional()
                                 .add<Real>("omega", "Rotation rate of the conservation test")
                                 .optional()
                                 .add<Real>("blob_radius",
                                            "Radius of the blob of the conservation and converging tests")
                                 .optional()
                                 .add<std::vector<Real>>("blob_center", "Centre of the blob of the conservation test")
                                 .optional()
                                 .add<int>("steps", "Number of steps of the conservation test")
                                 .optional()
                                 .add<Real>("diffco", "Diffusion coefficient of the diffusion test")
                                 .optional()
                                 .add<Real>("t0", "Time of the initial solution of the diffusion test")
                                 .optional()
                                 .add<Real>("source_center", "Axial position of the point source of the diffusion test")
                                 .optional()
                                 .add<Real>("min_order", "Smallest order of convergence of the diffusion test")
                                 .optional()
                                 .add<Real>("contraction", "Radial contraction rate of the converging test")
                                 .optional()
                                 .add<Real>("axial_velocity", "Axial velocity of the converging test")
                                 .optional()
                                 .add<Real>("blob_center_z", "Axial centre of the blob of the converging test")
                                 .optional();

  return table;
}

/**
 * @brief Advect and diffuse a blob around a sphere that crosses the axis, with closed domain walls and an EB that lets
 * nothing through. The velocity is a rotation about the sphere's centre, tangent to the sphere. The total mass must not
 * change by more than a tolerance relative to the initial mass.
 */
void
conservation()
{
  const Options&          options      = applicationOptions();
  const Case::Json        app          = applicationBlock();
  const Real              omega        = options.value<Real>(app, "omega");
  const Real              blobRadius   = options.value<Real>(app, "blob_radius");
  const std::vector<Real> v            = options.value<std::vector<Real>>(app, "blob_center");
  const Real              tolerance    = options.value<Real>(app, "tolerance");
  const Real              sphereCenter = dischargeCase->value("geometry.params.center").get<Real>();
  const int               steps        = options.value<int>(app, "steps");

  const RealVect blobCenter = RealVect(D_DECL(v[0], v[1], v[2]));

  // The total mass after a number of steps, starting from the same initial state every time.
  const auto massAfter = [&](const int a_steps) -> Real {
    dischargeCase->addOverride("driver.max_steps=" + std::to_string(a_steps));

    auto compgeom    = RefCountedPtr<ComputationalGeometry>(new ComputationalGeometry());
    auto amr         = RefCountedPtr<AmrMesh>(new AmrMesh());
    auto solver      = RefCountedPtr<CdrSolver>(new CdrCTU());
    auto timestepper = RefCountedPtr<AdvectionDiffusionStepper>(new AdvectionDiffusionStepper(solver));
    auto tagger      = RefCountedPtr<CellTagger>(nullptr);
    auto engine      = RefCountedPtr<Driver>(new Driver(compgeom, timestepper, amr, tagger));

    timestepper->setInitialData([blobCenter, blobRadius](const RealVect& a_pos) -> Real {
      const RealVect d = a_pos - blobCenter;

      return std::exp(-d.dotProduct(d) / (blobRadius * blobRadius));
    });

    timestepper->setVelocity([omega, sphereCenter](const RealVect& a_pos) -> RealVect {
      return omega * RealVect(D_DECL(-(a_pos[1] - sphereCenter), a_pos[0], 0.0));
    });

    engine->setupAndRun();

    return solver->computeMass();
  };

  const Real initialMass = massAfter(0);
  const Real finalMass   = massAfter(steps);
  const Real change      = std::abs(finalMass - initialMass) / initialMass;

  pout() << "Axisymmetric: initial mass = " << initialMass << ", mass after " << steps << " steps = " << finalMass
         << ", relative change = " << change << endl;

  check(change <= tolerance, "the total mass changed");
}

/**
 * @brief Diffuse a point source in 3D, which is axisymmetric, starting from its exact solution at the time t0 and
 * comparing with the exact solution at the stop time, on the coarsest grid of the input and one twice as fine.
 * @details The exact solution is (t0/t)^(3/2) exp(-R^2 / (4 D t)), with R the distance from a point on the axis.
 */
void
diffusion()
{
  const Options&   options  = applicationOptions();
  const Case::Json app      = applicationBlock();
  const Real       diffco   = options.value<Real>(app, "diffco");
  const Real       t0       = options.value<Real>(app, "t0");
  const Real       center   = options.value<Real>(app, "source_center");
  const Real       minOrder = options.value<Real>(app, "min_order");
  const Real       stopTime = dischargeCase->value("driver.stop_time").get<Real>();

  const auto exact = [diffco, t0, center](const RealVect& a_pos, const Real a_time) -> Real {
    const Real R2 = a_pos[0] * a_pos[0] + (a_pos[1] - center) * (a_pos[1] - center);

    return std::pow(t0 / a_time, 1.5) * std::exp(-R2 / (4.0 * diffco * a_time));
  };

  const Case::Json& cells = dischargeCase->value("mesh.coarsest_domain");

  const IntVect coarseCells(D_DECL(cells[0].get<int>(), cells[1].get<int>(), cells[2].get<int>()));

  Real errors[2];

  for (int i = 0; i < 2; i++) {
    auto compgeom    = RefCountedPtr<ComputationalGeometry>(new ComputationalGeometry());
    auto amr         = RefCountedPtr<AmrMesh>(new AmrMesh());
    auto solver      = RefCountedPtr<CdrSolver>(new CdrCTU());
    auto timestepper = RefCountedPtr<AdvectionDiffusionStepper>(new AdvectionDiffusionStepper(solver));
    auto tagger      = RefCountedPtr<CellTagger>(nullptr);

    amr->setCoarsestGrid((1 << i) * coarseCells);
    amr->buildDomains();

    auto engine = RefCountedPtr<Driver>(new Driver(compgeom, timestepper, amr, tagger));

    timestepper->setInitialData([&exact, t0](const RealVect& a_pos) -> Real {
      return exact(a_pos, t0);
    });
    timestepper->setDiffusionCoefficient([diffco](const RealVect&) -> Real {
      return diffco;
    });

    engine->setupAndRun();

    // the run starts at t = 0 with the solution at t0, and ends at the stop time
    const Real time = t0 + stopTime;

    errors[i] = computeError(*amr, solver->getPhi(), [&exact, time](const RealVect& a_pos) -> Real {
      return exact(a_pos, time);
    });

    pout() << "Axisymmetric: dx = " << amr->getDx()[0] << ", time = " << time << ", L1 error = " << errors[i] << endl;
  }

  const Real order = std::log2(errors[0] / errors[1]);

  pout() << "Axisymmetric: order of convergence = " << order << endl;

  check(order >= minOrder, "the order of convergence is below the minimum");
}

/**
 * @brief Advect a blob that is even in r with the converging velocity v = (-c r, w), without diffusion, and compare
 * with the exact solution n(r, z, t) = exp(2ct) n0(r exp(ct), z - wt). Reports the ratio of the computed to the exact
 * density in the cells next to the axis, where an axis artefact would show, and checks that the axis column is no
 * further from the exact solution than the fourth column.
 */
void
converging()
{
  const Options&   options       = applicationOptions();
  const Case::Json app           = applicationBlock();
  const Real       tolerance     = options.value<Real>(app, "tolerance");
  const Real       contraction   = options.value<Real>(app, "contraction");
  const Real       axialVelocity = options.value<Real>(app, "axial_velocity");
  const Real       blobRadius    = options.value<Real>(app, "blob_radius");
  const Real       blobCenter    = options.value<Real>(app, "blob_center_z");
  const Real       stopTime      = dischargeCase->value("driver.stop_time").get<Real>();

  const auto exact = [=](const RealVect& a_pos, const Real a_time) -> Real {
    const Real r  = a_pos[0] * std::exp(contraction * a_time);
    const Real dz = a_pos[1] - axialVelocity * a_time - blobCenter;

    return std::exp(2.0 * contraction * a_time) * std::exp(-(r * r + dz * dz) / (blobRadius * blobRadius));
  };

  auto compgeom    = RefCountedPtr<ComputationalGeometry>(new ComputationalGeometry());
  auto amr         = RefCountedPtr<AmrMesh>(new AmrMesh());
  auto solver      = RefCountedPtr<CdrSolver>(new CdrCTU());
  auto timestepper = RefCountedPtr<AdvectionDiffusionStepper>(new AdvectionDiffusionStepper(solver));
  auto tagger      = RefCountedPtr<CellTagger>(nullptr);
  auto engine      = RefCountedPtr<Driver>(new Driver(compgeom, timestepper, amr, tagger));

  timestepper->setInitialData([&exact](const RealVect& a_pos) -> Real {
    return exact(a_pos, 0.0);
  });
  timestepper->setVelocity([contraction, axialVelocity](const RealVect& a_pos) -> RealVect {
    return RealVect(D_DECL(-contraction * a_pos[0], axialVelocity, 0.0));
  });

  engine->setupAndRun();

  const Real               time   = stopTime;
  const RealVect           dx     = amr->getDx()[0];
  const RealVect           probLo = amr->getProbLo();
  const DisjointBoxLayout& dbl    = amr->getGrids(Realm::Primal)[0];
  const EBAMRCellData&     phi    = solver->getPhi();

  // The ratio computed/exact in the first columns, in the row closest to the blob centre, and the largest ratio of
  // the axis column to the fourth column over the rows where the blob is.
  const int numCols = 6;
  const int row     = static_cast<int>(std::floor((blobCenter + axialVelocity * time - probLo[1]) / dx[1]));

  Vector<Real> ratio(numCols, 0.0);
  Real         worstAxisExcess = 0.0;

  for (DataIterator dit(dbl); dit.ok(); ++dit) {
    const BaseFab<Real>& n   = (*phi[0])[dit()].getSingleValuedFAB();
    const Box&           box = dbl[dit()];

    for (BoxIterator bit(box); bit.ok(); ++bit) {
      const IntVect  iv  = bit();
      const RealVect pos = probLo + (RealVect(iv) + 0.5 * RealVect::Unit) * dx;

      if (iv[1] == row && iv[0] < numCols) {
        ratio[iv[0]] = n(iv, 0) / exact(pos, time);
      }

      if (iv[0] == 0 && exact(pos, time) > 0.1 * std::exp(2.0 * contraction * time)) {
        const IntVect  iv4  = iv + 4 * BASISV(0);
        const RealVect pos4 = probLo + (RealVect(iv4) + 0.5 * RealVect::Unit) * dx;

        if (box.contains(iv4)) {
          worstAxisExcess = std::max(worstAxisExcess, (n(iv, 0) / exact(pos, time)) / (n(iv4, 0) / exact(pos4, time)));
        }
      }
    }
  }

  for (int i = 0; i < numCols; i++) {
    ratio[i] = ParallelOps::sum(ratio[i]);
  }

  worstAxisExcess = ParallelOps::max(worstAxisExcess);

  pout() << "Axisymmetric: converging flow, dx = " << dx << ", time = " << time << endl;
  pout() << "Axisymmetric: computed/exact in columns 0.." << numCols - 1 << " at the blob centre:";
  for (int i = 0; i < numCols; i++) {
    pout() << " " << ratio[i];
  }
  pout() << endl;
  pout() << "Axisymmetric: largest (axis column)/(column 4) of computed/exact = " << worstAxisExcess << endl;

  check(std::abs(worstAxisExcess - 1.0) <= tolerance, "the axis column differs from the columns off the axis");
}

int
main(int argc, char* argv[])
{
  dischargeApplicationOptions = &applicationOptions();

  ChomboDischarge::initialize(argc, argv);

  const std::string mode = applicationOptions().value<std::string>(applicationBlock(), "mode");

  if (mode == "conservation") {
    conservation();
  }
  else if (mode == "diffusion") {
    diffusion();
  }
  else if (mode == "converging") {
    converging();
  }
  else {
    MayDay::Abort("Axisymmetric -- 'mode' must be 'conservation', 'diffusion' or 'converging'");
  }

  ChomboDischarge::finalize();
}
