/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_TracerParticleSolver.H
 * @brief  Declaration of a solver class that advances tracer particles.
 * @author Robert Marskar
 */

#ifndef CD_TRACERPARTICLESOLVER_H
#define CD_TRACERPARTICLESOLVER_H

// Our includes
#include <CD_Options.H>
#include <CD_AmrMesh.H>
#include <CD_ComputationalGeometry.H>
#include <CD_ParticleContainer.H>
#include <CD_CheckpointData.H>
#include <CD_VariableTable.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief Base class for a tracer particle solver. This solver can advance particles in a pre-defined velocity field.
 * @details The user can set the velocity field through public member functions. This class is templated so the user can
 * switch tracer particle implementations.
 *
 * This is a single-phase solver -- i.e. the particles only live on one of the phases. Extensions to multiphase
 * is certainly possible.
 *
 * The particles are stored Struct-of-Arrays (ParticleContainer). P is the user PAYLOAD type; the
 * position and weight are container-owned columns (not payload members). The template requirements on
 * the payload type P are:
 * 1) It must expose the velocity as SpaceDim scalar payload columns named D_DECL(v_x, v_y, v_z), so the
 *    solver can interpolate the mesh velocity field into them and compute the advective time step.
 * 2) It must have a ParticleTraits<P> specialization listing its columns (including v_x/v_y/v_z).
 */
template <typename P>
class TracerParticleSolver
{
public:
  /**
   * @brief Default constructor
   */
  TracerParticleSolver();

  /**
   * @brief Disallowed constructor.
   * @param[in] a_other Other solver.
   */
  TracerParticleSolver(const TracerParticleSolver& a_other) = delete;

  /**
   * @brief Disallowed move constructor.
   * @param[in] a_other Other solver.
   */
  TracerParticleSolver(const TracerParticleSolver&& a_other) = delete;

  /**
   * @brief Full constructor
   * @param[in] a_amr      Handle to AmrMesh.
   * @param[in] a_compGeom Computational geometry.
   */
  TracerParticleSolver(const RefCountedPtr<AmrMesh>& a_amr, const RefCountedPtr<ComputationalGeometry>& a_compGeom);

  /**
   * @brief Disallowed assignment operator.
   * @param[in] a_other Other solver.
   */
  TracerParticleSolver&
  operator=(const TracerParticleSolver& a_other) = delete;

  /**
   * @brief Disallowed move assignment operator.
   * @param[in] a_other Other solver.
   */
  TracerParticleSolver&
  operator=(const TracerParticleSolver&& a_other) = delete;

  /**
   * @brief Destructor
   */
  virtual ~TracerParticleSolver();

  /**
   * @brief Allocate storage for this solver.
   */
  virtual void
  allocate();

  /**
   * @brief Register operators needed for AMR core functionality.
   */
  virtual void
  registerOperators() const;

  /**
   * @brief Set AmrMesh.
   * @param[in] a_amrMesh AmrMesh
   */
  virtual void
  setAmr(const RefCountedPtr<AmrMesh>& a_amrMesh);

  /**
   * @brief Set the computational geometry.
   * @param[in] a_compGeom Computational geometry
   */
  virtual void
  setComputationalGeometry(const RefCountedPtr<ComputationalGeometry>& a_compGeom);

  /**
   * @brief Set the solver name
   * @param[in] a_name Solver name
   */
  virtual void
  setName(const std::string& a_name) noexcept;

  /**
   * @brief Turn on/off volume scaling.
   * @param[in] a_scale Volume scale or not.
   */
  virtual void
  setVolumeScale(const bool a_scale) noexcept;

  /**
   * @brief Set the solver realm.
   * @param[in] a_realm Realm name.
   */
  virtual void
  setRealm(const std::string& a_realm);

  /**
   * @brief Set the solver phase.
   * @param[in] a_phase Phase
   */
  virtual void
  setPhase(const phase::which_phase& a_phase);

  /**
   * @brief Set the time for this solver.
   * @param[in] a_step Time step number
   * @param[in] a_time Time (in seconds)
   * @param[in] a_dt   Time step increment
   * @note This sets m_step=a_step, m_time=a_time, m_dt=a_dt
   */
  virtual void
  setTime(const int a_step, const Real a_time, const Real a_dt);

  /**
   * @brief Set the tracer particle velocity field.
   * @param[in] a_velocityField Velocity field.
   */
  virtual void
  setVelocity(const EBAMRCellData& a_velocityField);

  /**
   * @brief Perform pre-regrid operations.
   * @param[in] a_lbase          Coarsest level that changed during regrid.
   * @param[in] a_oldFinestLevel Finest grid level before the regrid operation.
   * @note This stores m_phi and m_source.
   */
  virtual void
  preRegrid(const int a_lbase, const int a_oldFinestLevel);

  /**
   * @brief Regrid this solver.
   * @param[in] a_lmin           Coarsest level where grids did not change.
   * @param[in] a_oldFinestLevel Finest AMR level before the regrid.
   * @param[in] a_newFinestLevel Finest AMR level after the regrid.
   * @note The velocity is NOT remeshed -- the user is responsible for setting this after the regrid.
   */
  virtual void
  regrid(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel);

  /**
   * @brief Remap particles.
   */
  virtual void
  remap();

  /**
   * @brief Set deposition method
   * @param[in] a_deposition Deposition method
   */
  virtual void
  setDeposition(const DepositionType a_deposition) noexcept;

  /**
   * @brief Deposit particle weight on mesh.
   * @param[out] a_phi Deposited weight.
   */
  virtual void
  deposit(EBAMRCellData& a_phi) const noexcept;

  /**
   * @brief Interpolate a scalar field onto the particle weight.
   * @param[in] a_scalar Scalar field to interpolate from.
   */
  virtual void
  interpolateWeight(const EBAMRCellData& a_scalar) noexcept;

  /**
   * @brief Interpolate particles velocities.
   */
  virtual void
  interpolateVelocities();

  /**
   * @brief Parse solver options.
   */
  virtual void
  parseOptions();

  /**
   * @brief The options of the solver.
   * @return The options.
   */
  static const Options&
  options();

  /**
   * @brief Parse solver run-time options.
   */
  virtual void
  parseRuntimeOptions();

  /**
   * @brief Write plot file
   * @details The name of the plot file is m_name.stepXXXXX.DIM.hdf5
   * @note This calls writePlotData(...)
   */
  virtual void
  writePlotFile();

  /**
   * @brief Get the number of plot variables
   * @return Returns number of plot variables.
   */
  virtual int
  getNumberOfPlotVariables() const;

  /**
   * @brief Get plot variable names
   * @return List of plot variable names.
   */
  virtual Vector<std::string>
  getPlotVariableNames() const;

  /**
   * @brief The variables this solver publishes: the particle weights deposited on the mesh, and the velocity field.
   * @return The variables.
   */
  virtual VariableTable
  variables() const;

  /**
   * @brief Write plot data.
   * @param[in,out] a_output      Output data holder.
   * @param[in,out] a_comp        Starting component where this solver begins writing the output.
   * @param[in]    a_outputRealm Realm where a_output belongs.
   * @param[in]    a_level       Grid level.
   * @note This will write the plot data in this solver to a_output, starting on a_comp.
   */
  virtual void
  writePlotData(LevelData<EBCellFAB>& a_output,
                int&                  a_comp,
                const std::string&    a_outputRealm,
                const int             a_level) const noexcept;

#ifdef CH_USE_HDF5
  /**
   * @brief Write checkpoint data into HDF5 file.
   * @param[in,out] a_checkpoint Data of the level of the checkpoint file.
   * @param[in]  a_level  Grid level.
   */
  virtual void
  writeCheckpointLevel(CheckpointData& a_checkpoint, const int a_level) const;
#endif

#ifdef CH_USE_HDF5
  /**
   * @brief Read checkpoint data from HDF5 file.
   * @param[in,out] a_checkpoint Data of the level of the checkpoint file.
   * @param[in] a_level  Grid level.
   */
  virtual void
  readCheckpointLevel(CheckpointData& a_checkpoint, const int a_level);
#endif

  /**
   * @brief Compute dt = dx/max(v_x, v_y, v_z) minimized over all particles.
   * @return Stable advection time step.
   */
  virtual Real
  computeDt() const;

  /**
   * @brief Get all particles.
   * @return m_particles
   */
  virtual ParticleContainer<P>&
  getParticles();

  /**
   * @brief Get all particles. Const version.
   * @return m_particles
   */
  virtual const ParticleContainer<P>&
  getParticles() const;

  /**
   * @brief Return the velocity field
   * @return m_velocityField
   */
  const EBAMRCellData&
  getVelocityField() const;

  /**
   * @brief Get the deposition type.
   * @return Active deposition type.
   */
  virtual DepositionType
  getDepositionType() const;

  /**
   * @brief Get the coarse-fine deposition type.
   * @return Active coarse-fine deposition strategy.
   */
  virtual CoarseFineDeposition
  getCoarseFineDepositionType() const;

  /**
   * @brief Get the interpolation type.
   * @return Active interpolation type.
   */
  virtual DepositionType
  getInterpolationType() const;

protected:
  /**
   * @brief Handle to AMR mesh.
   */
  RefCountedPtr<AmrMesh> m_amr;

  /**
   * @brief Handle to computational geometry.
   */
  RefCountedPtr<ComputationalGeometry> m_computationalGeometry;

  /**
   * @brief Deposition type when depositing particles to grid.
   */
  DepositionType m_deposition;

  /**
   * @brief Deposition type when interpolating to particles.
   */
  DepositionType m_interpolation;

  /**
   * @brief Coarse-fine deposition strategy.
   */
  CoarseFineDeposition m_coarseFineDeposition;

  /**
   * @brief Realm where this solver lives
   */
  std::string m_realm;

  /**
   * @brief Solver name
   */
  std::string m_name;

  /**
   * @brief Class name
   */
  std::string m_className;

  /**
   * @brief The options the solver reads its block with.
   */
  const Options* m_optionsTable = nullptr;

  /**
   * @brief The block of the solver (stepper.tracer), as last read.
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
   * @brief Phase where this solver lives
   */
  phase::which_phase m_phase;

  /**
   * @brief Time step
   */
  Real m_dt;

  /**
   * @brief Time
   */
  Real m_time;

  /**
   * @brief Time step
   */
  int m_timeStep;

  /**
   * @brief Verbosity level
   */
  int m_verbosity;

  /**
   * @brief Hook for adding weight to plot file.
   */
  bool m_plotWeight;

  /**
   * @brief Hook for adding velocity field to plot file.
   */
  bool m_plotVelocity;

  /**
   * @brief Do volumetric scaling when depositing (or not).
   */
  bool m_volumeScale;

  /**
   * @brief Mesh-based velocity field. Must be set through setVelocity
   */
  EBAMRCellData m_velocityField;

  /**
   * @brief Computational particles.
   */
  ParticleContainer<P> m_particles;

  /**
   * @brief Parse deposition method
   */
  void
  parseDeposition();

  /**
   * @brief Parse plot variables.
   */
  void
  parsePlotVariables();

  /**
   * @brief Parse solver verbosity.
   */
  void
  parseVerbosity();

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
            const std::string     a_outputRealm,
            const int             a_level,
            const bool            a_interpToCentroids,
            const bool            a_interpGhost) const noexcept;
};

#include <CD_NamespaceFooter.H>

#include <CD_TracerParticleSolverImplem.H>

#endif
