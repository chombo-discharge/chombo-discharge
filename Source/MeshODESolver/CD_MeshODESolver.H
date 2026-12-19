/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_MeshODESolver.H
 * @brief  Encapsulation of an ODE solver on the mesh.
 * @author Robert Marskar
 */

#ifndef CD_MESHODESOLVER_H
#define CD_MESHODESOLVER_H

// Std includes
#include <array>

// Our includes
#include <CD_Options.H>
#include <CD_AmrMesh.H>
#include <CD_CheckpointData.H>
#include <CD_VariableTable.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief Class for solving dy/dt = f on an AMR hierarchy.
 * @details The template parameter is the number of variables in y and f.
 */
template <size_t N = 1>
class MeshODESolver
{
public:
  /**
   * @brief Alias for right-hand side
   */
  using RHSFunction = std::function<std::array<Real, N>(const std::array<Real, N>&, const Real)>;

  /**
   * @brief Default constructor. Must subsequently set everything through public member functions.
   */
  MeshODESolver();

  /**
   * @brief Full constructor.
   * @param[in] a_amr AMR core.
   */
  MeshODESolver(const RefCountedPtr<AmrMesh>& a_amr) noexcept;

  /**
   * @brief Disallowed copy constructor
   */
  MeshODESolver(const MeshODESolver&) = delete;

  /**
   * @brief Disallowed move constructor
   */
  MeshODESolver(const MeshODESolver&&) = delete;

  /**
   * @brief Destructor
   */
  virtual ~MeshODESolver();

  /**
   * @brief Disallowed assignment operator
   */
  MeshODESolver&
  operator=(const MeshODESolver&) = delete;

  /**
   * @brief Disallowed move assignment operator
   */
  MeshODESolver&
  operator=(const MeshODESolver&&) = delete;

  /**
   * @brief Set AmrMesh.
   * @param[in] a_amrMesh AmrMesh
   */
  virtual void
  setAmr(const RefCountedPtr<AmrMesh>& a_amrMesh) noexcept;

  /**
   * @brief Parse class options.
   */
  virtual void
  parseOptions() noexcept;

  /**
   * @brief The options of the solver.
   * @return The options.
   */
  static const Options&
  options();

  /**
   * @brief Parse run-time configurable class options.
   */
  virtual void
  parseRuntimeOptions() noexcept;

  /**
   * @brief Allocate internal storage
   */
  virtual void
  allocate() noexcept;

  /**
   * @brief Set phi for a specific component.
   * @param[in] a_phiFunc Phi function
   * @param[in] a_comp    Component
   */
  virtual void
  setPhi(const std::function<Real(const RealVect& a_pos)>& a_phiFunc, size_t a_comp) noexcept;

  /**
   * @brief Set phi everywhere.
   * @param[in] a_phiFunc Phi function.
   */
  virtual void
  setPhi(const std::function<std::array<Real, N>(const RealVect& a_pos)>& a_phiFunc) noexcept;

  /**
   * @brief Set right-hand side for specified component.
   * @param[in] a_srcFunc Source term function.
   * @param[in] a_comp    Component
   */
  virtual void
  setRHS(const std::function<Real(const RealVect& a_pos)>& a_srcFunc, size_t a_comp) noexcept;

  /**
   * @brief Compute right-hand side from left-hand side. I.e. compute f = f(y,t).
   * @param[in] a_rhsFunction Function for computing the right-hand side.
   */
  virtual void
  computeRHS(const RHSFunction& a_rhsFunction) noexcept;

  /**
   * @brief Compute right-hand side from left-hand side. I.e. compute f = f(y,t).
   * @param[out] a_rhs         Right-hand side on the mesh.
   * @param[in]  a_rhsFunction Function for computing the right-hand side.
   */
  virtual void
  computeRHS(EBAMRCellData& a_rhs, const RHSFunction& a_rhsFunction) const noexcept;

  /**
   * @brief Get the solution vector (left-hand side of equation).
   * @return m_phi
   */
  EBAMRCellData&
  getPhi() noexcept;

  /**
   * @brief Get the solution vector (left-hand side of equation). Const version.
   * @return m_phi
   */
  const EBAMRCellData&
  getPhi() const noexcept;

  /**
   * @brief Get the right-hand side vector.
   * @return m_rhs
   */
  EBAMRCellData&
  getRHS() noexcept;

  /**
   * @brief Get the right-hand side vector. Const version.
   * @return m_rhs
   */
  const EBAMRCellData&
  getRHS() const noexcept;

  /**
   * @brief Perform pre-regrid operations.
   * @param[in] a_lbase          Coarsest level that changed during regrid.
   * @param[in] a_oldFinestLevel Finest grid level before the regrid operation.
   * @note This copies m_phi onto m_cache
   */
  virtual void
  preRegrid(int a_lbase, int a_oldFinestLevel) noexcept;

  /**
   * @brief Regrid this solver.
   * @param[in] a_lmin           Coarsest level where grids did not change.
   * @param[in] a_oldFinestLevel Finest AMR level before the regrid.
   * @param[in] a_newFinestLevel Finest AMR level after the regrid.
   * @details This linearly interpolates (potentially with limiters) m_phi to the new grids.
   */
  virtual void
  regrid(int a_lmin, int a_oldFinestLevel, int a_newFinestLevel) noexcept;

  /**
   * @brief Get the realm where this solver is registered.
   * @return Returns realm name.
   */
  virtual std::string
  getRealm() const noexcept;

  /**
   * @brief Get solver name.
   * @note Not necessarily equal to class name (we can have many MeshODESolvers instantiated).
   * @return m_name
   */
  virtual std::string
  getName() const noexcept;

  /**
   * @brief Set solver name
   * @param[in] a_name Solver name
   */
  virtual void
  setName(const std::string& a_name) noexcept;

  /**
   * @brief Register operators for AMR operations
   * @note This includes operators for redistribution, flux registers, regridding, ghost cell interpolation, and
   * conservative coarsening.
   */
  virtual void
  registerOperators() const noexcept;

  /**
   * @brief Set the realm for this solver.
   * @param[in] a_realm Realm identifier
   */
  virtual void
  setRealm(const std::string& a_realm) noexcept;

  /**
   * @brief Set phase.
   * @param[in] a_phase Phase.
   */
  virtual void
  setPhase(phase::which_phase a_phase) noexcept;

  /**
   * @brief Set verbosity.
   * @param[in] a_verbosity Verbosity level.
   */
  virtual void
  setVerbosity(int a_verbosity) noexcept;

  /**
   * @brief Set the time for this solver.
   * @param[in] a_step Time step number
   * @param[in] a_time Time (in seconds)
   * @param[in] a_dt   Time step increment
   * @note This sets m_step=a_step, m_time=a_time, m_dt=a_dt
   */
  virtual void
  setTime(int a_step, Real a_time, Real a_dt) noexcept;

  /**
   * @brief Write plot file
   * @details The name of the plot file is m_name.stepXXXXX.DIM.hdf5
   * @note This calls writePlotData(...)
   */
  virtual void
  writePlotFile() const noexcept;

  /**
   * @brief Get number of output fields
   * @return Returns number of plot variables include in writePlotFile() and writePlotData()
   */
  virtual int
  getNumberOfPlotVariables() const noexcept;

  /**
   * @brief Get output plot names
   * @return Return a list of plot variable names.
   */
  virtual Vector<std::string>
  getPlotVariableNames() const noexcept;

  /**
   * @brief The variables this solver publishes: the solution and the right-hand side, with N components each.
   * @return The variables.
   */
  virtual VariableTable
  variables() const;

  /**
   * @brief Write plot data to output holder.
   * @param[in,out] a_output            Output data holder.
   * @param[in,out] a_icomp             Starting component in a_output to begin at.
   * @param[in]    a_outputRealm       Realm where a_output belongs
   * @param[in]    a_level             Grid level
   */
  virtual void
  writePlotData(LevelData<EBCellFAB>& a_output,
                int&                  a_icomp,
                const std::string&    a_outputRealm,
                int                   a_level) const noexcept;

  /**
   * @brief Write checkpoint data into HDF5 file.
   * @param[in,out] a_checkpoint Data of the level of the checkpoint file.
   * @param[in]   a_level Grid level
   */
#ifdef CH_USE_HDF5
  virtual void
  writeCheckpointLevel(CheckpointData& a_checkpoint, int a_level) const noexcept;
#endif

  /**
   * @brief Read checkpoint data from HDF5 file.
   * @param[in,out] a_checkpoint Data of the level of the checkpoint file.
   * @param[in] a_level Grid level
   */
#ifdef CH_USE_HDF5
  virtual void
  readCheckpointLevel(CheckpointData& a_checkpoint, int a_level) noexcept;
#endif

protected:
  /**
   * @brief AMR mesh reference
   */
  RefCountedPtr<AmrMesh> m_amr;

  /**
   * @brief Chattiness
   */
  int m_verbosity;

  /**
   * @brief Time step
   */
  int m_timeStep;

  /**
   * @brief Current time
   */
  Real m_time;

  /**
   * @brief Last time step increment.
   */
  Real m_dt;

  /**
   * @brief Plot solution vector or not.
   */
  bool m_plotPhi;

  /**
   * @brief Plot source term or not.
   */
  bool m_plotRHS;

  /**
   * @brief Use slopes when regridding
   */
  bool m_regridSlopes;

  /**
   * @brief Solver name
   */
  std::string m_name;

  /**
   * @brief Class name.
   * @details This will be different for different implementations of CdrSolver
   */
  std::string m_className;

  /**
   * @brief The options the solver reads its block with.
   */
  const Options* m_optionsTable = nullptr;

  /**
   * @brief The block of the solver (stepper.ode), as last read.
   */
  Case::Json m_caseBlock;

  /**
   * @brief Read the block of the solver into m_caseBlock, reporting changes to options that cannot change while
   * running.
   */
  void
  readCaseBlock();

  /**
   * @brief Get an option from the block of the solver.
   * @param[in] a_key Key of the option.
   * @return The value.
   */
  template <class T>
  T
  option(const std::string& a_key) const;

  /**
   * @brief Realm where solver is registered
   */
  std::string m_realm;

  /**
   * @brief Phase where solver data lives.
   */
  phase::which_phase m_phase;

  /**
   * @brief Solution vector (left hand side of equation).
   */
  EBAMRCellData m_phi;

  /**
   * @brief Source term (right-hand side of equation).
   */
  EBAMRCellData m_rhs;

  /**
   * @brief Cache storage when doing regrids.
   */
  EBAMRCellData m_cache;

  /**
   * @brief Write data to output. Convenience function.
   * @param[in,out] a_output            Output data holder.
   * @param[in,out] a_comp              Starting component where this solver begins writing the output.
   * @param[in]    a_data              Data to write.
   * @param[in]    a_outputRealm       Realm where a_output belongs.
   * @param[in]    a_level             Grid level.
   * @param[in]    a_interpToCentroids If true, a_data will be interpolated to cell centroids before writing to
   * a_output.
   * @param[in]    a_interpGhost       If true, interpolate ghost cells.
   */
  virtual void
  writeData(LevelData<EBCellFAB>& a_output,
            int&                  a_comp,
            const EBAMRCellData&  a_data,
            std::string           a_outputRealm,
            int                   a_level,
            bool                  a_interpToCentroids,
            bool                  a_interpGhost) const noexcept;

  /**
   * @brief Parse plot variables
   */
  virtual void
  parsePlotVariables() noexcept;
};

#include <CD_NamespaceFooter.H>

#include <CD_MeshODESolverImplem.H>

#endif
