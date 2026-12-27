// The potential in a coaxial cable with a dielectric, on a grid whose spacing differs between directions. The inner
// electrode (radius a) is at potential one, the outer electrode (radius b) is grounded, and a dielectric with relative
// permittivity eps fills the space between the inner electrode and the radius c. The exact potential is
//
//   phi = 1 + B1 ln(r/a) in the dielectric, and phi = B2 ln(r/b) in the gas,
//
// with eps B1 = B2 and phi continuous at r = c. In 3D the cable runs along z through the domain, with homogeneous
// Neumann conditions on the z faces. The problem is solved on the coarsest grid of the input and on one twice as fine
// in every direction, and the order of convergence of the volume-weighted L1 error must not fall below a minimum.
#include <CD_Driver.H>
#include <CD_FieldSolverGMG.H>
#include <CD_ComputationalGeometry.H>
#include <CD_FieldStepper.H>
#include <CD_Location.H>
#include <CD_ParallelOps.H>
#include <CD_Initialize.H>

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
    MayDay::Abort(("Anisotropic test failed: " + a_what).c_str());
  }
}

/**
 * @brief Compute the volume-weighted L1 error of the potential in both phases against the exact solution, at the
 * cell centers where the potential is stored.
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

  a   = dischargeCase->value("geometry.params.r_inner").get<Real>();
  b   = dischargeCase->value("geometry.params.r_outer").get<Real>();
  c   = dischargeCase->value("geometry.params.r_dielectric").get<Real>();
  eps = dischargeCase->value("geometry.params.eps").get<Real>();

  const Real B1 = 1.0 / (eps * std::log(c / b) - std::log(c / a));
  const Real B2 = eps * B1;

  const auto exact = [&](const RealVect& a_pos, const phase::which_phase a_phase) -> Real {
    const Real r = std::sqrt(a_pos[0] * a_pos[0] + a_pos[1] * a_pos[1]);

    return (a_phase == phase::gas) ? B2 * std::log(r / b) : 1.0 + B1 * std::log(r / a);
  };

  const RealVect           dx       = a_amr.getDx()[0];
  const RealVect           probLo   = a_amr.getProbLo();
  const Real               cellVol  = dx.product();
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
        const VolIndex& vof   = vofit();
        const Real      kappa = ebisbox.volFrac(vof);
        const RealVect  pos   = probLo + Location::position(Location::Cell::Center, vof, ebisbox, dx);

        error += std::abs(phiFAB(vof, 0) - exact(pos, curPhase)) * kappa * cellVol;
        volume += kappa * cellVol;
      }
    }
  }

  return ParallelOps::sum(error) / ParallelOps::sum(volume);
}

/**
 * @brief The options of the app block of the case.
 * @return The options.
 */
const Options&
applicationOptions()
{
  static const Options table = Options("app", "Options of the Anisotropic test")
                                 .add<Real>("min_order", "Smallest order of convergence of the L1 error")
                                 .minimum(0.0);

  return table;
}

int
main(int argc, char* argv[])
{
  dischargeApplicationOptions = &applicationOptions();

  ChomboDischarge::initialize(argc, argv);

  const Real minOrder = applicationOptions().value<Real>(applicationBlock(), "min_order");

  auto compgeom    = RefCountedPtr<ComputationalGeometry>(new ComputationalGeometry());
  auto amr         = RefCountedPtr<AmrMesh>(new AmrMesh());
  auto tagger      = RefCountedPtr<CellTagger>(nullptr);
  auto timestepper = RefCountedPtr<FieldStepper>(new FieldStepper("FieldSolverGMG"));

  const Case::Json& cells = dischargeCase->value("mesh.coarsest_domain");

  const IntVect coarseCells(D_DECL(cells[0].get<int>(), cells[1].get<int>(), cells[2].get<int>()));

  Real errors[2];

  for (int i = 0; i < 2; i++) {
    amr->setCoarsestGrid((1 << i) * coarseCells);
    amr->buildDomains();

    auto engine = RefCountedPtr<Driver>(new Driver(compgeom, timestepper, amr, tagger));

    engine->setupAndRun();

    errors[i] = computeError(*amr, timestepper->getPotential());

    pout() << "Anisotropic: dx = " << amr->getDx()[0] << ", L1 error = " << errors[i] << endl;
  }

  const Real order = std::log2(errors[0] / errors[1]);

  pout() << "Anisotropic: order of convergence = " << order << endl;

  check(order >= minOrder, "the order of convergence is below the minimum");

  ChomboDischarge::finalize();
}
