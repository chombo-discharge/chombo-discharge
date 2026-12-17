#include <CD_Driver.H>
#include <CD_ComputationalGeometry.H>
#include <CD_TracerParticleStepper.H>

using namespace ChomboDischarge;
using namespace Physics::TracerParticle;

int
main(int argc, char* argv[])
{
  ChomboDischarge::initialize(argc, argv);

  auto compgeom    = RefCountedPtr<ComputationalGeometry>(new ComputationalGeometry());
  auto amr         = RefCountedPtr<AmrMesh>(new AmrMesh());
  auto timestepper = RefCountedPtr<TimeStepper>(new TracerParticleStepper<TracerParticle>());
  auto engine      = RefCountedPtr<Driver>(new Driver(compgeom, timestepper, amr));

  engine->setupAndRun();

  ChomboDischarge::finalize();
}
