// The potential between concentric spheres with a dielectric shell, in axisymmetric (r, z) coordinates. The
// geometry, coaxial2d.ebg, is made of circles centred at the origin, which in (r, z) are spheres. The inner
// electrode (radius a) is at potential one, the outer electrode (radius b) is grounded, and a dielectric with
// relative permittivity eps fills the space between the inner electrode and the radius c. With R the distance from
// the origin the exact potential is
//
//   phi = 1 + B1 (1/R - 1/a) in the dielectric, and phi = B2 (1/R - 1/b) in the gas,
//
// with eps B1 = B2 and phi continuous at R = c. The axis, r = 0, has a homogeneous Neumann condition. The problem is
// solved on the coarsest grid of the input and on one twice as fine in every direction, and the order of convergence
// of the volume-weighted L1 error must not fall below a minimum.
#include <CD_Driver.H>
#include <CD_FieldSolverGMG.H>
#include <CD_ComputationalGeometry.H>
#include <CD_FieldStepper.H>
#include <CD_Location.H>
#include <CD_Measure.H>
#include <CD_ParallelOps.H>
#include <ParmParse.H>

using namespace ChomboDischarge;
using namespace Physics::Electrostatics;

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
 * @brief Compute the volume-weighted L1 error of the potential in both phases against the exact solution, at the
 * cell centers where the potential is stored.
 * @details The volumes are those of the bodies of revolution, see Measure::cellVolume.
 * @param[in] a_amr       The mesh.
 * @param[in] a_potential The potential.
 * @return The L1 error divided by the volume of both phases.
 */
Real
computeError(AmrMesh& a_amr, MFAMRCellData& a_potential)
{
  Real a;
  Real b;
  Real c;
  Real eps;

  ParmParse("ComputationalGeometry.param").get("r_inner", a);
  ParmParse("ComputationalGeometry.param").get("r_outer", b);
  ParmParse("ComputationalGeometry.param").get("r_dielectric", c);
  ParmParse("ComputationalGeometry.param").get("eps", eps);

  const Real B1 = 1.0 / (eps * (1.0 / c - 1.0 / b) - (1.0 / c - 1.0 / a));
  const Real B2 = eps * B1;

  const auto exact = [&](const RealVect& a_pos, const phase::which_phase a_phase) -> Real {
    const Real R = a_pos.vectorLength();

    return (a_phase == phase::gas) ? B2 * (1.0 / R - 1.0 / b) : 1.0 + B1 * (1.0 / R - 1.0 / a);
  };

  const RealVect           dx       = a_amr.getDx()[0];
  const RealVect           probLo   = a_amr.getProbLo();
  const DisjointBoxLayout& dbl      = a_amr.getGrids(Realm::Primal)[0];
  const DataIterator&      dit      = dbl.dataIterator();
  const int                nbox     = dit.size();
  const phase::which_phase phases[] = {phase::gas, phase::solid};

  Real error  = 0.0;
  Real volume = 0.0;

  for (const phase::which_phase curPhase : phases) {
    const EBAMRCellData phi   = a_amr.alias(curPhase, a_potential);
    const EBISLayout&   ebisl = a_amr.getEBISLayout(Realm::Primal, curPhase)[0];

#pragma omp parallel for schedule(runtime) reduction(+ : error, volume)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din     = dit[mybox];
      const EBISBox&   ebisbox = ebisl[din];
      const EBCellFAB& phiFAB  = (*phi[0])[din];
      const IntVectSet cells(dbl[din]);

      for (VoFIterator vofit(cells, ebisbox.getEBGraph()); vofit.ok(); ++vofit) {
        const VolIndex& vof    = vofit();
        const Real      kappa  = ebisbox.volFrac(vof);
        const Real      cellV  = Measure::cellVolume(vof.gridIndex(), dx, probLo);
        const RealVect  pos    = probLo + Location::position(Location::Cell::Center, vof, ebisbox, dx);
        const Real      phiVoF = phiFAB(vof, 0);

        error += std::abs(phiVoF - exact(pos, curPhase)) * kappa * cellV;
        volume += kappa * cellV;
      }
    }
  }

  return ParallelOps::sum(error) / ParallelOps::sum(volume);
}

int
main(int argc, char* argv[])
{
  ChomboDischarge::initialize(argc, argv);

  ParmParse pp("Axisymmetric");

  Real minOrder;

  pp.get("min_order", minOrder);

  auto compgeom    = RefCountedPtr<ComputationalGeometry>(new ComputationalGeometry());
  auto amr         = RefCountedPtr<AmrMesh>(new AmrMesh());
  auto tagger      = RefCountedPtr<CellTagger>(nullptr);
  auto timestepper = RefCountedPtr<FieldStepper<FieldSolverGMG>>(new FieldStepper<FieldSolverGMG>());

  Vector<int> cells(SpaceDim);

  ParmParse("AmrMesh").getarr("coarsest_domain", cells, 0, SpaceDim);

  const IntVect coarseCells(D_DECL(cells[0], cells[1], cells[2]));

  Real errors[2];

  for (int i = 0; i < 2; i++) {
    amr->setCoarsestGrid((1 << i) * coarseCells);
    amr->buildDomains();

    auto engine = RefCountedPtr<Driver>(new Driver(compgeom, timestepper, amr, tagger));

    engine->setupAndRun();

    errors[i] = computeError(*amr, timestepper->getPotential());

    pout() << "Axisymmetric: dx = " << amr->getDx()[0] << ", L1 error = " << errors[i] << endl;
  }

  const Real order = std::log2(errors[0] / errors[1]);

  pout() << "Axisymmetric: order of convergence = " << order << endl;

  check(order >= minOrder, "the order of convergence is below the minimum");

  ChomboDischarge::finalize();
}
