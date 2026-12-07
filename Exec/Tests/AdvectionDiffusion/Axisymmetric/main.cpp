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

// Chombo includes
#include <ParmParse.H>
#include <EllipsoidIF.H>

// Our includes
#include <CD_Driver.H>
#include <CD_CdrCTU.H>
#include <CD_Location.H>
#include <CD_Measure.H>
#include <CD_ParallelOps.H>
#include <CD_RegularGeometry.H>
#include <CD_AdvectionDiffusionStepper.H>

using namespace ChomboDischarge;
using namespace Physics::AdvectionDiffusion;

/**
 * @brief A sphere electrode centred on the axis, a ball in (r, z).
 */
class AxisymmetricSphere : public ComputationalGeometry
{
public:
  /**
   * @brief Constructor. Reads the radius and the z-coordinate of the centre.
   */
  AxisymmetricSphere()
  {
    ParmParse pp("Axisymmetric.sphere");

    Real radius;
    Real center;

    pp.get("radius", radius);
    pp.get("center", center);

    // positive inside the electrode, negative in the gas
    m_electrodes.push_back(Electrode(
      RefCountedPtr<BaseIF>(new EllipsoidIF(radius * RealVect::Unit, RealVect(D_DECL(0.0, center, 0.0)), false)),
      true,
      1.0));
  }
};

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
 * @brief Advect and diffuse a blob around a sphere that crosses the axis, with closed domain walls and an EB that lets
 * nothing through. The velocity is a rotation about the sphere's centre, tangent to the sphere. The total mass must not
 * change by more than a tolerance relative to the initial mass.
 */
void
conservation()
{
  ParmParse pp("Axisymmetric");

  Real         omega;
  Real         blobRadius;
  Real         sphereCenter;
  Real         tolerance;
  Vector<Real> v(SpaceDim);

  pp.get("omega", omega);
  pp.get("blob_radius", blobRadius);
  pp.getarr("blob_center", v, 0, SpaceDim);
  pp.get("tolerance", tolerance);
  ParmParse("Axisymmetric.sphere").get("center", sphereCenter);

  const RealVect blobCenter = RealVect(D_DECL(v[0], v[1], v[2]));

  int steps;

  pp.get("steps", steps);

  // The total mass after a number of steps, starting from the same initial state every time.
  const auto massAfter = [&](const int a_steps) -> Real {
    ParmParse().addEntries("Driver.max_steps = " + std::to_string(a_steps));

    auto compgeom    = RefCountedPtr<ComputationalGeometry>(new AxisymmetricSphere());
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
  ParmParse pp("Axisymmetric");

  Real diffco;
  Real t0;
  Real stopTime;
  Real center;
  Real minOrder;

  pp.get("diffco", diffco);
  pp.get("t0", t0);
  pp.get("source_center", center);
  pp.get("min_order", minOrder);
  ParmParse("Driver").get("stop_time", stopTime);

  const auto exact = [diffco, t0, center](const RealVect& a_pos, const Real a_time) -> Real {
    const Real R2 = a_pos[0] * a_pos[0] + (a_pos[1] - center) * (a_pos[1] - center);

    return std::pow(t0 / a_time, 1.5) * std::exp(-R2 / (4.0 * diffco * a_time));
  };

  Vector<int> cells(SpaceDim);

  ParmParse("AmrMesh").getarr("coarsest_domain", cells, 0, SpaceDim);

  const IntVect coarseCells(D_DECL(cells[0], cells[1], cells[2]));

  Real errors[2];

  for (int i = 0; i < 2; i++) {
    auto compgeom    = RefCountedPtr<ComputationalGeometry>(new RegularGeometry());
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

int
main(int argc, char* argv[])
{
  ChomboDischarge::initialize(argc, argv);

  std::string mode;

  ParmParse("Axisymmetric").get("mode", mode);

  if (mode == "conservation") {
    conservation();
  }
  else if (mode == "diffusion") {
    diffusion();
  }
  else {
    MayDay::Abort("Axisymmetric -- 'mode' must be 'conservation' or 'diffusion'");
  }

  ChomboDischarge::finalize();
}
