#include <CD_Driver.H>
#include <CD_KMCSolver.H>
#include <CD_KMCSingleStateReaction.H>
#include <CD_Initialize.H>

using namespace ChomboDischarge;

// FPR is the state representation. Integer and floating point
// types should both work.
using FPR           = long long;
using KMCState      = KMCSingleState<FPR>;
using KMCReaction   = KMCSingleStateReaction<KMCState, FPR>;
using KMCSolverType = KMCSolver<KMCReaction, KMCState, FPR>;

/**
 * @brief The options of the app block of the case.
 * @return The options.
 */
static const Options&
applicationOptions()
{
  static const Options table = Options("app", "Options of the Avalanche example")
                                 .add<int>("nsteps", "Number of time steps")
                                 .add<Real>("stop_time", "Stop time")
                                 .add<Real>("ionization_rate", "Ionization rate")
                                 .add<Real>("attachment_rate", "Attachment rate")
                                 .add<int>("initial_particles", "Initial number of particles")
                                 .add<std::string>("algorithm", "Integration algorithm")
                                 .add<int>("num_crit",
                                           "Firings from a negative population that make a reaction critical")
                                 .add<int>("num_ssa", "Number of SSA steps when tau-leaping is inefficient")
                                 .add<Real>("eps", "Largest relative change of the propensities in a step")
                                 .add<Real>("ssa_lim", "When to switch from tau-leaping to SSA")
                                 .add<int>("max_iter", "Maximum number of iterations of implicit algorithms")
                                 .add<Real>("exit_tol", "Exit tolerance of implicit algorithms");

  return table;
}

int
main(int argc, char* argv[])
{
  dischargeApplicationOptions = &applicationOptions();

  ChomboDischarge::initialize(argc, argv);

  Random::setRandomSeed();

  // State that we advance.
  KMCState state(1);

  // Define list of reactions.
  std::vector<std::shared_ptr<const KMCReaction>> reactionList;

  // Define reaction e + null -> e + e + null
  auto ionization = std::make_shared<KMCReaction>(std::list<size_t>{0}, std::list<size_t>{0, 0});

  // Define e -> null
  auto attachment = std::make_shared<KMCReaction>(std::list<size_t>{0}, std::list<size_t>{});

  reactionList.emplace_back(attachment);
  reactionList.emplace_back(ionization);

  // Read initial values.
  Real& ionizationRate = ionization->rate();
  Real& attachmentRate = attachment->rate();

  Real stopTime = 0.0;
  Real SSAlim   = 0.1;
  Real eps      = 0.3;
  Real exitTol  = 1.E-6;
  int  initVal  = 0;
  int  numSteps = 100;
  int  numCrit  = 5;
  int  numSSA   = 5;
  int  maxIter  = 10;

  std::string alg;

  const Case::Json app = applicationBlock();

  // Read program input variables
  numSteps       = applicationOptions().value<int>(app, "nsteps");
  stopTime       = applicationOptions().value<Real>(app, "stop_time");
  ionizationRate = applicationOptions().value<Real>(app, "ionization_rate");
  attachmentRate = applicationOptions().value<Real>(app, "attachment_rate");
  initVal        = applicationOptions().value<int>(app, "initial_particles");
  alg            = applicationOptions().value<std::string>(app, "algorithm");
  numCrit        = applicationOptions().value<int>(app, "num_crit");
  numSSA         = applicationOptions().value<int>(app, "num_ssa");
  eps            = applicationOptions().value<Real>(app, "eps");
  SSAlim         = applicationOptions().value<Real>(app, "ssa_lim");
  maxIter        = applicationOptions().value<int>(app, "max_iter");
  exitTol        = applicationOptions().value<Real>(app, "exit_tol");

  state[0] = (long long)initVal;

  // Define the Kinetic Monte Carlo solver and run it until time = 10.
  KMCSolverType kmcSolver(reactionList);

  kmcSolver.setSolverParameters(numCrit, numSSA, maxIter, eps, SSAlim, exitTol);

  // Advance problem.
  Real       curDt   = 0.0;
  const Real effRate = ionizationRate - attachmentRate;
  while (curDt < stopTime) {
    pout() << curDt << "\t" << state[0] << "\t" << 1.0 * initVal * exp(effRate * curDt) << endl;

    Real nextDt = std::numeric_limits<Real>::max();
    if (alg == "ssa") {
      nextDt = kmcSolver.getCriticalTimeStep(state);

      kmcSolver.stepSSA(state);
    }
    else if (alg == "explicit_euler") {
      nextDt = stopTime / numSteps;

      kmcSolver.advanceTau(state, nextDt, KMCLeapPropagator::ExplicitEuler);
    }
    else if (alg == "midpoint") {
      nextDt = stopTime / numSteps;

      kmcSolver.advanceTau(state, nextDt, KMCLeapPropagator::Midpoint);
    }
    else if (alg == "prc") {
      nextDt = stopTime / numSteps;

      kmcSolver.advanceTau(state, nextDt, KMCLeapPropagator::PRC);
    }
    else if (alg == "implicit_euler") {
      nextDt = stopTime / numSteps;

      kmcSolver.advanceTau(state, nextDt, KMCLeapPropagator::ImplicitEuler);
    }
    else if (alg == "hybrid_explicit_euler") {
      nextDt = stopTime / numSteps;

      kmcSolver.advanceHybrid(state, nextDt, KMCLeapPropagator::ExplicitEuler);
    }
    else if (alg == "hybrid_midpoint") {
      nextDt = stopTime / numSteps;

      kmcSolver.advanceHybrid(state, nextDt, KMCLeapPropagator::Midpoint);
    }
    else if (alg == "hybrid_prc") {
      nextDt = stopTime / numSteps;

      kmcSolver.advanceHybrid(state, nextDt, KMCLeapPropagator::PRC);
    }
    else if (alg == "hybrid_implicit_euler") {
      nextDt = stopTime / numSteps;

      kmcSolver.advanceHybrid(state, nextDt, KMCLeapPropagator::ImplicitEuler);
    }
    else {
      const std::string err = "algorithm '" + alg + "' is not supported";

      MayDay::Error(err.c_str());
    }

    curDt += nextDt;
  }

  ChomboDischarge::finalize();
}
