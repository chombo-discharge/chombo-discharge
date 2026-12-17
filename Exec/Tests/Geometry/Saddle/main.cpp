// The plane z = b just below the node plane z = 0, with spheres of radius a on two diagonal nodes of one face of the
// node plane. The face's corners alternate between solid and gas, and with b < 0 the face joins its fluid corners, so
// the cell above holds two solid tips of height about a in a cell of fluid, and the cell below holds a strip of fluid.
// saddle3d.inputs makes the tips real geometry, a = 0.4 cell widths: the cell above is kept, its fluid one piece.
// saddle_roundoff3d.inputs dials a down to 1E-11, a nearly flat surface whose corner signs still alternate. Its edge
// crossings then lie closer to the nodes than the polyhedral weld, and the sanity check finds open edges, so that input
// is not part of the regression suite.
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
