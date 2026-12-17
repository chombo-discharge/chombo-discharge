#include <CD_Driver.H>
#include <CD_McPhoto.H>
#include <CD_ComputationalGeometry.H>
#include <CD_RadiativeTransferStepper.H>

using namespace ChomboDischarge;
using namespace Physics::RadiativeTransfer;

int
main(int argc, char* argv[])
{
  ChomboDischarge::initialize(argc, argv);

  auto compgeom    = RefCountedPtr<ComputationalGeometry>(new ComputationalGeometry());
  auto amr         = RefCountedPtr<AmrMesh>(new AmrMesh());
  auto tagger      = RefCountedPtr<CellTagger>(NULL);
  auto timestepper = RefCountedPtr<RadiativeTransferStepper<McPhoto>>(new RadiativeTransferStepper<McPhoto>());
  auto engine      = RefCountedPtr<Driver>(new Driver(compgeom, timestepper, amr, tagger));

  engine->setupAndRun();

  ChomboDischarge::finalize();
}
