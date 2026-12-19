#include <CD_Driver.H>
#include <CD_ItoKMCJSON.H>
#include <CD_Initialize.H>

using namespace ChomboDischarge;
using namespace Physics::ItoKMC;

/**
 * @brief The options of the app block of the case.
 * @return The options.
 */
static const Options&
applicationOptions()
{
  static const Options table = Options("app", "Options of the AirDischarge example")
                                 .add<Real>("num_initial_electrons", "Number of initial electrons")
                                 .add<Real>("E", "Background field")
                                 .unit("V/m")
                                 .add<Real>("dt", "Time step")
                                 .unit("s")
                                 .add<Real>("stop_time", "Stop time")
                                 .unit("s");

  return table;
}

int
main(int argc, char* argv[])
{
  dischargeApplicationOptions = &applicationOptions();

  ChomboDischarge::initialize(argc, argv);

  Random::seed();

  setPoutBaseName(dischargeCase->value("stepper.physics.algorithm").get<std::string>());

  auto      physics          = RefCountedPtr<ItoKMCPhysics>(new ItoKMCJSON());
  const int numPlasmaSpecies = physics->getNumPlasmaSpecies();
  const int numPhotonSpecies = physics->getNumPhotonSpecies();

  Vector<Real>     particles(numPlasmaSpecies, 0.0);
  Vector<Real>     photons(numPhotonSpecies, 0.0);
  Vector<Real>     phi(numPlasmaSpecies, 0.0);
  Vector<RealVect> gradPhi(numPlasmaSpecies, RealVect::Zero);

  const Options&   options       = applicationOptions();
  const Case::Json app           = applicationBlock();
  const Real       initParticles = options.value<Real>(app, "num_initial_electrons");
  const Real       dt            = options.value<Real>(app, "dt");
  const Real       E             = options.value<Real>(app, "E");
  const Real       stopTime      = options.value<Real>(app, "stop_time");

  Real physicsDt;

  particles[0] = initParticles;

  Real t = 0.0;

  auto printToFile = [&]() -> void {
    pout() << t << "\t";
    for (int i = 0; i < numPlasmaSpecies; i++) {
      pout() << llround(particles[i]) << "\t";
    }
    pout() << endl;
  };

  physics->defineKMC();
  while (t < stopTime) {
    printToFile();

    physics->advanceKMC(particles,
                        photons,
                        physicsDt,
                        phi,
                        gradPhi,
                        dt,
                        E * RealVect::Unit,
                        RealVect::Zero,
                        RealVect::Unit,
                        1.0);

    t += dt;
  }
  printToFile();

  physics->killKMC();

  ChomboDischarge::finalize();
}
