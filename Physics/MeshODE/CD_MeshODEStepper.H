/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_MeshODEStepper.H
 * @brief  Declaration of the Physics::MeshODE::MeshODEStepper TimeStepper
 * @author Robert Marskar
 */

#ifndef CD_MESHODESTEPPER_H
#define CD_MESHODESTEPPER_H

// Our includes
#include <CD_TimeStepper.H>
#include <CD_MeshODESolver.H>
#include <CD_CheckpointData.H>
#include <CD_Options.H>
#include <CD_NamespaceHeader.H>

namespace Physics {
namespace MeshODE {

/**
 * @brief Time integration algorithms available for advancing the ODE.
 */
enum class IntegrationAlgorithm
{
  Euler, ///< Explicit forward Euler (first order).
  RK2,   ///< Explicit second-order Runge-Kutta (Heun's method).
  RK4    ///< Explicit classical fourth-order Runge-Kutta.
};

/**
 * @brief TimeStepper for advancing a system of coupled ODEs on an AMR mesh.
 * @details At each time step the right-hand side @f$ \mathbf{f}(\mathbf{y}, t) @f$ is evaluated
 * point-wise on the mesh and the ODE @f$ \dot{\mathbf{y}} = \mathbf{f}(\mathbf{y},t) @f$ is
 * integrated with the chosen algorithm (Euler, RK2, or RK4). The option components sets the number of solution
 * components stored per cell.
 *
 * The right-hand side and the initial data are set from the options frequency and init_phi, and can be replaced with
 * setRightHandSide() and setInitialData() before Driver calls setupSolvers().
 */
class MeshODEStepper : public TimeStepper
{
public:
  /**
   * @brief Constructor. Does nothing.
   */
  MeshODEStepper();

  /**
   * @brief Copy constructor. Disallowed.
   */
  MeshODEStepper(const MeshODEStepper&) = delete;

  /**
   * @brief Move constructor. Disallowed.
   */
  MeshODEStepper(const MeshODEStepper&&) = delete;

  /**
   * @brief Destructor.
   */
  virtual ~MeshODEStepper();

  /**
   * @brief The options of the stepper.
   * @return The options.
   */
  static const Options&
  options();

  /**
   * @brief Copy assignment operator. Disallowed.
   */
  MeshODEStepper&
  operator=(const MeshODEStepper&) = delete;

  /**
   * @brief Move assignment operator. Disallowed.
   */
  MeshODEStepper&
  operator=(const MeshODEStepper&&) = delete;

  /**
   * @brief Instantiate the ODE solver.
   */
  void
  setupSolvers() override;

  /**
   * @brief The solvers of the time stepper.
   * @return The instance names and the solvers.
   */
  std::vector<std::pair<std::string, Solver*>>
  solvers() const override;

  /**
   * @brief Fill problem with initial data.
   */
  void
  initialData() override;

  /**
   * @brief Perform any post-initialization steps.
   */
  void
  postInitialize() override;

  /**
   * @brief Post checkpoint operations.
   */
  void
  postCheckpointSetup() override;

  /**
   * @brief Register realms. Primal is the only realm we need.
   */
  void
  registerRealms() override;

  /**
   * @brief Parse options
   */
  void
  parseOptions();

  /**
   * @brief Parse runtime options
   */
  void
  parseRuntimeOptions() override;

  /**
   * @brief Compute a time step.
   * @return The fixed time step m_dt read from input options.
   */
  virtual Real
  computeDt() override;

  /**
   * @brief Advancement method. Swaps between various kernels.
   * @param[in] a_dt Time step to be used for advancement
   * @return    Returns the time step that was used (equal to a_dt in this case).
   */
  virtual Real
  advance(const Real a_dt) override;

  /**
   * @brief Synchronize solver times and time steps.
   * @param[in] a_step Current time step number.
   * @param[in] a_time Current simulation time in seconds.
   * @param[in] a_dt   Time step that was used.
   */
  virtual void
  synchronizeSolverTimes(const int a_step, const Real a_time, const Real a_dt) override;

  /**
   * @brief Print a step report.
   * @details This is called by Driver after time step. The routine can be used to display use information about the
   * simulation progress. Not used by this class.
   */
  virtual void
  printStepReport() override
  {}

  /**
   * @brief Time stepper regrid method.
   * @param[in] a_lmin           The coarsest level that changed.
   * @param[in] a_oldFinestLevel The finest level before the regrid.
   * @param[in] a_newFinestLevel The finest level after the regrid.
   */
  virtual void
  regrid(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel) override;

  /**
   * @brief Perform post-regrid operations.
   * @details This includes all operations to be done AFTER interpolating data to new grids.
   */
  virtual void
  postRegrid() override;

  /**
   * @brief Get the number of solution components per cell.
   * @return The number of components.
   */
  int
  getNumberOfComponents() const noexcept;

  /**
   * @brief Replace the right-hand side.
   * @param[in] a_rhs Right-hand side f(y, t), with one value per component.
   */
  void
  setRightHandSide(const MeshODESolver::RHSFunction& a_rhs) noexcept;

  /**
   * @brief Replace the initial data.
   * @param[in] a_initialData Initial state y0(x), with one value per component.
   */
  void
  setInitialData(const MeshODESolver::PhiFunction& a_initialData) noexcept;

protected:
  /**
   * @brief Integration algorithm
   */
  IntegrationAlgorithm m_algorithm;

  /**
   * @brief Time step to use
   */
  Real m_dt;

  /**
   * @brief Realm where solver and m_velocity lives.
   */
  std::string m_realm;

  /**
   * @brief Phase (gas/solid) where the solver lives.
   */
  phase::which_phase m_phase;

  /**
   * @brief MeshODE solver holding the solution on the AMR hierarchy.
   */
  RefCountedPtr<MeshODESolver> m_solver;

  /**
   * @brief Number of solution components per cell.
   */
  int m_numComponents;

  /**
   * @brief Right-hand side function @f$ \mathbf{f}(\mathbf{y}, t) @f$ evaluated point-wise on the mesh.
   */
  MeshODESolver::RHSFunction m_rhsFunction;

  /**
   * @brief Callable that returns the initial state @f$ \mathbf{y}_0(\mathbf{x}) @f$ at a given position.
   */
  MeshODESolver::PhiFunction m_initialData;

  /**
   * @brief Parse integrator
   */
  virtual void
  parseIntegrator();

  /**
   * @brief Parse chattiness
   */
  virtual void
  parseVerbosity();

  /**
   * @brief Parse the problem type.
   */
  virtual void
  parseProblem();

  /**
   * @brief Advance using the explicit Euler rule
   * @param[in] a_dt Advanced time step
   */
  virtual void
  advanceEuler(const Real a_dt);

  /**
   * @brief Advance using a second-order Runge-Kutta method.
   * @param[in] a_dt Advanced time step
   */
  virtual void
  advanceRK2(const Real a_dt);

  /**
   * @brief Advance using a fourth order Runge-Kutta method.
   * @param[in] a_dt Advanced time step
   */
  virtual void
  advanceRK4(const Real a_dt);
};
} // namespace MeshODE
} // namespace Physics

#include <CD_NamespaceFooter.H>

#endif
