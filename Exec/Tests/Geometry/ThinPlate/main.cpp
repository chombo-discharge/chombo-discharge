// An infinite plate, rotated 45 degrees about z, thinner than a cell.  A cell straddling it has
// its two corners along the (1,1) diagonal in the gas and the other two inside the plate, which is the
// alternating configuration -- the fluid is two lumps and the surface enters as two sheets. In gap.ebg the plate is a
// gap of gas through solid: the solid is two lumps around one thin piece of fluid.
#include <CD_Driver.H>
#include <CD_GeometryStepper.H>
#include <CD_ComputationalGeometry.H>

using namespace ChomboDischarge;
using namespace Physics::Geometry;

int
main(int argc, char* argv[])
{
  ChomboDischarge::initialize(argc, argv);

  auto compgeom    = RefCountedPtr<ComputationalGeometry>(new ComputationalGeometry());
  auto amr         = RefCountedPtr<AmrMesh>(new AmrMesh());
  auto tagger      = RefCountedPtr<CellTagger>(nullptr);
  auto timestepper = RefCountedPtr<GeometryStepper>(new GeometryStepper());
  auto engine      = RefCountedPtr<Driver>(new Driver(compgeom, timestepper, amr, tagger));

  engine->setupAndRun();

  ChomboDischarge::finalize();
}
