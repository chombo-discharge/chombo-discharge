/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_RtSolver.H
 * @brief  Abstract parent class for various radiative transfer solvers
 * @author Robert Marskar
 */

#ifndef CD_RTSOLVER_H
#define CD_RTSOLVER_H

// Std includes
#include <functional>

// Our includes
#include <CD_Registry.H>
#include <CD_Options.H>
#include <CD_ComputationalGeometry.H>
#include <CD_AmrMesh.H>
#include <CD_RtSpecies.H>
#include <CD_Location.H>
#include <CD_CheckpointData.H>
#include <CD_VariableTable.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief Abstract RTE solver class for doing various kinds of radiative transfer equations. This class
 * is a pure class and it is basically just an interface.
 */
class RtSolver
{
public:
  /**
   * @brief The classes that can be this solver, by name.
   * @return The registry.
   */
  static const Registry<RtSolver>&
  registry();

  /**
   * @brief Constructor
   */
  RtSolver();

  /**
   * @brief Constructor (does nothing)
   */
  virtual ~RtSolver();

  /**
   * @brief Get solver name.
   * @return m_name
   */
  virtual std::string
  getName();

  /**
   * @brief Get the realm where the solver lives.
   * @return m_realm
   */
  virtual std::string
  getRealm() const;

  /**
   * @brief Parse options
   */
  virtual void
  parseOptions() = 0;

  /**
   * @brief The options every radiative transfer solver has, to which a solver adds its own.
   * @param[in] a_name Name of the table, the class name.
   * @return The options.
   */
  static Options
  baseOptions(const std::string& a_name);

  /**
   * @brief Parse runtime options
   */
  virtual void
  parseRuntimeOptions() = 0;

  /**
   * @brief Advance equation one time step
   * @param[in] a_dt      Time step
   * @param[in] a_zeroPhi An optional argument for e.g. elliptic solves which can start from previous solution or zero.
   * @return Time step used
   */
  virtual bool
  advance(const Real a_dt, const bool a_zeroPhi = false);

  /**
   * @brief Advance method. Advances one time step.
   * @param[in] a_dt      Time step
   * @param[in] a_phi     Mesh solution
   * @param[in] a_zeroPhi An optional argument for e.g. elliptic solves which can start from previous solution or zero.
   * @return Time step used
   */
  virtual bool
  advance(const Real a_dt, EBAMRCellData& a_phi, const bool a_zeroPhi = false);

  /**
   * @brief Advance method. Advances one time step.
   * @param[in] a_dt      Time step
   * @param[in] a_phi     Mesh solution
   * @param[in] a_source  Source term
   * @param[in] a_zeroPhi An optional argument for e.g. elliptic solves which can start from previous solution or zero.
   * @return Time step used
   */
  virtual bool
  advance(const Real a_dt, EBAMRCellData& a_phi, const EBAMRCellData& a_source, const bool a_zeroPhi = false) = 0;

  /**
   * @brief Set realm where this solver lives.
   * @param[in] a_realm Realm
   */
  virtual void
  setRealm(const std::string& a_realm);

  /**
   * @brief Set the radiative transfer species (RtSpecies)
   * @param[in] a_RtSpecies Species (see RtSpecies.H)
   */
  virtual void
  setRtSpecies(const RefCountedPtr<RtSpecies>& a_RtSpecies);

  /**
   * @brief Set computational geometry
   * @param[in] a_computationalGeometry Computational geometry
   */
  virtual void
  setComputationalGeometry(const RefCountedPtr<ComputationalGeometry>& a_computationalGeometry);

  /**
   * @brief Get computational loads for a specific grid level
   * @param[out] a_loads Grid loads for this level.
   * @param[in] a_dbl Grids on input level
   * @param[in] a_level Input level
   * @note The return vector should have the same order as the boxes in a_dbl. E.g. ret[0] must be the load for
   * a_dbl.boxArray()[0];
   * @details The default implementation returns the number of cells in the grid patch as a proxy for the load.
   */
  virtual void
  computeLoads(Vector<long long>& a_loads, const DisjointBoxLayout& a_dbl, const int a_level) const noexcept;

  /**
   * @brief Set the amr object
   * @param[in] a_amr AmrMesh object.
   */
  virtual void
  setAmr(const RefCountedPtr<AmrMesh>& a_amr);

  /**
   * @brief Set phase
   * @param[in] a_phase Phase (gas/solid) where the solver lives.
   * @details This must be done BEFORE callilng setComputationalGeometry
   */
  virtual void
  setPhase(phase::which_phase a_phase = phase::gas);

  /**
   * @brief Set verbosity.
   * @param[in] a_verbosity Verbosity level.
   */
  virtual void
  setVerbosity(const int a_verbosity);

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
   * @brief Set stationary solver or not
   * @param[in] a_stationary If true, the solver is set to stationary mode.
   */
  virtual void
  setStationary(const bool a_stationary);

  /**
   * @brief Sanity check
   */
  virtual void
  sanityCheck();

  /**
   * @brief Check if solver is stationary
   * @return True if stationary, false otherwise
   */
  virtual bool
  isStationary();

  /**
   * @brief Compute the boundary flux given a state (a_phi will be different for different RTE approximations)
   * @param[in,out] a_ebFlux The flux on the EB
   * @param[in]    a_phi    Cell-centered solution for the RTE state (e.g. for Eddington this is just the isotropic
   * part).
   */
  virtual void
  computeBoundaryFlux(EBAMRIVData& a_ebFlux, const EBAMRCellData& a_phi) = 0;

  /**
   * @brief Compute the domain flux given a state (a_phi will be different for different RTE approximations)
   * @param[in]    a_phi        Cell-centered solution for the RTE state (e.g. for Eddington this is just the isotropic
   * part).
   * @param[in] a_domainflux Domainflux
   */
  virtual void
  computeDomainFlux(EBAMRIFData& a_domainflux, const EBAMRCellData& a_phi) = 0;

  /**
   * @brief Compute the flux
   * @param[in,out] a_flux The RTE flux on the domain wall
   * @param[in]    a_phi  Cell-centered solution for the RTE state (e.g. for Eddington this is just the isotropic part).
   * @details For diffusive models, the flux will be something like grad(a_phi). For higher-order models, the flux
   * will be contained in a_phi (somehow).
   */
  virtual void
  computeFlux(EBAMRCellData& a_flux, const EBAMRCellData& a_phi) = 0;

  /**
   * @brief Get isotropic part.
   * @param[in,out] a_isotropic Isotropic part of the RTE solution
   * @param[in]    a_phi       Full RTE solution.
   * @details This is normally just a copy, but I need the function signature in order to have a clear plasma-coupling
   * interface
   */
  virtual void
  computeDensity(EBAMRCellData& a_isotropic, const EBAMRCellData& a_phi) = 0;

  /**
   * @brief Allocate internal storage
   */
  virtual void
  allocate() = 0;

  /**
   * @brief Deallocate internal storage
   */
  virtual void
  deallocate() = 0;

  /**
   * @brief Perform pre-regrid operations.
   * @param[in] a_lbase          Coarsest level that changed during regrid.
   * @param[in] a_oldFinestLevel Finest grid level before the regrid operation.
   */
  virtual void
  preRegrid(const int a_lbase, const int a_oldFinestLevel) = 0;

  /**
   * @brief Regrid this solver.
   * @param[in] a_lmin           Coarsest level where grids did not change.
   * @param[in] a_oldFinestLevel Finest AMR level before the regrid.
   * @param[in] a_newFinestLevel Finest AMR level after the regrid.
   */
  virtual void
  regrid(const int a_lmin, const int a_oldFinestLevel, const int a_newFinestLevel) = 0;

  /**
   * @brief Register operators
   */
  virtual void
  registerOperators() = 0;

  /**
   * @brief Fill solver with initial data. By default, this sets internal data to zero.
   * @details Default implementation sets to zero -- override if you want to have different initial conditions.
   */
  virtual void
  initialData();

  /**
   * @brief Set source term
   * @param[in] a_source Source term
   */
  virtual void
  setSource(const EBAMRCellData& a_source);

  /**
   * @brief Set source
   * @param[in] a_source Source term
   */
  virtual void
  setSource(const Real a_source);

  /**
   * @brief Set source
   * @param[in] a_source Source term (varies in space)
   */
  virtual void
  setSource(const std::function<Real(const RealVect a_pos)>& a_source);

  /**
   * @brief Write plot file
   */
  virtual void
  writePlotFile() = 0;

  /**
   * @brief Get number of output fields
   * @return Returns number of variables that will be plotted to file.
   */
  virtual int
  getNumberOfPlotVariables() const;

  /**
   * @brief Get output plot names
   * @return Plot variable names
   */
  virtual Vector<std::string>
  getPlotVariableNames() const;

  /**
   * @brief The variables this solver publishes: the isotropic photon density and the source term.
   * @return The variables.
   */
  virtual VariableTable
  variables() const;

  /**
   * @brief Write output data to a_output
   * @param[in,out] a_output      Output data holder.
   * @param[in]    a_outputRealm Realm where a_output belongs
   * @param[in]    a_level       Grid level
   * @note This routine writes m_phi on centroids (and not cell-centers).
   * @param[in] a_comp Comp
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
   * @param[in]   a_level Grid level
   */
  virtual void
  writeCheckpointLevel(CheckpointData& a_checkpoint, const int a_level) const = 0;
#endif

#ifdef CH_USE_HDF5
  /**
   * @brief Read checkpoint data from HDF5 file.
   * @param[in,out] a_checkpoint Data of the level of the checkpoint file.
   * @param[in] const int a_level Grid level
   */
  virtual void
  readCheckpointLevel(CheckpointData& a_checkpoint, const int a_level) = 0;
#endif

  /**
   * @brief Get current time
   * @return Returns m_time
   */
  virtual Real
  getTime() const;

  /**
   * @brief Get the RTE phase
   * @return Returns m_phase
   */
  virtual phase::which_phase
  getPhase();

  /**
   * @brief Get solver state.
   * @return Returns m_phi. For diffusive solves this will have a single component.
   */
  virtual EBAMRCellData&
  getPhi();

  /**
   * @brief Get multifluid source
   * @return Returns m_source. For diffusive solves this will have a single component.
   */
  virtual EBAMRCellData&
  getSource();

  /**
   * @brief Get the absorption length.
   * @return m_kappa
   */
  virtual EBAMRFluxData&
  getKappa();

  /**
   * @brief Get the absorption coefficient on irregular EB faces
   * @return m_kappaEB
   */
  virtual EBAMRIVData&
  getKappaEb();

  /**
   * @brief Get species
   * @return Species
   */
  virtual RefCountedPtr<RtSpecies>&
  getSpecies();

protected:
  /**
   * @brief Default component that we solve for
   */
  static constexpr int m_comp = 0;

  /**
   * @brief Default number of components
   */
  static constexpr int m_nComp = 1;

  /**
   * @brief Data location
   */
  Location::Cell m_dataLocation;

  /**
   * @brief Realm where this solver lives.
   */
  std::string m_realm;

  /**
   * @brief EBIndexSpace for this solver.
   */
  RefCountedPtr<EBIndexSpace> m_ebis;

  /**
   * @brief Radiative transfer species (contains meta-information like initial conditions)
   */
  RefCountedPtr<RtSpecies> m_rtSpecies;

  /**
   * @brief Computational geometry.
   */
  RefCountedPtr<ComputationalGeometry> m_computationalGeometry;

  /**
   * @brief AMR; needed for grid stuff
   */
  RefCountedPtr<AmrMesh> m_amr;

  /**
   * @brief Phase
   */
  phase::which_phase m_phase;

  /**
   * @brief Name for this solver.
   */
  std::string m_name = "RtSolver";

  /**
   * @brief Class name -- needed because inherited classes will be named different.
   */
  std::string m_className = "RtSolver";

  /**
   * @brief The options the solver reads its block with.
   */
  const Options* m_optionsTable = nullptr;

  /**
   * @brief The block of the solver (stepper.rte), as last read.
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
   * @brief Cached state used for regridding
   */
  EBAMRCellData m_cachePhi;

  /**
   * @brief Internal state.
   * @details For diffusive models, this will only contain the isotropic density. For higher order models, this should
   * also include the flux, Eddigton tensor etc.
   */
  EBAMRCellData m_phi;

  /**
   * @brief Source term
   * @details For diffusive models, this will only contain the isotropic source. For higher order models, this should
   * also include beam sources.
   */
  EBAMRCellData m_source;

  /**
   * @brief Absorption coefficient.
   */
  EBAMRFluxData m_kappa;

  /**
   * @brief Absorption coefficient on EB faces.
   */
  EBAMRIVData m_kappaEB;

  /**
   * @brief Time
   */
  Real m_time;

  /**
   * @brief Time increment
   */
  Real m_dt;

  /**
   * @brief Stationary solver or not
   */
  bool m_stationary;

  /**
   * @brief Output state
   */
  bool m_plotPhi;

  /**
   * @brief Output source term
   */
  bool m_plotSource;

  /**
   * @brief
   */
  /** @brief Verbosity. */
  int m_verbosity = -1;

  /**
   * @brief Time step
   */
  int m_timeStep;

  /**
   * @brief Set ebis
   * @param[in,out] a_ebis Description
   */
  void
  setEbIndexSpace(const RefCountedPtr<EBIndexSpace>& a_ebis);

  /**
   * @brief Parse verbosity
   */
  void
  parseVerbosity() noexcept;

  /**
   * @brief Write data to output. Convenience function.
   * @param[in,out] a_output Output data holder.
   * @param[in]    a_data   Data to write.
   * @param[in]    a_level  Grid level
   * @param[in]    a_outputRealm Realm to which a_output belongs
   * @param[in]    a_interpToCentroids If true, a_data will be interpolated to cell centroids before writing to
   * a_output.
   * @param[in]    a_interpGhost If true, interpolate ghost cells
   * @param[in] a_comp Comp
   */
  virtual void
  writeData(LevelData<EBCellFAB>& a_output,
            int&                  a_comp,
            const EBAMRCellData&  a_data,
            const std::string&    a_outputRealm,
            const int             a_level,
            const bool            a_interpToCentroids,
            const bool            a_interpGhost) const noexcept;
};

template <class T>
T
RtSolver::option(const std::string& a_key) const
{
  CH_assert(m_optionsTable != nullptr);

  return m_optionsTable->value<T>(m_caseBlock, a_key);
}

#include <CD_NamespaceFooter.H>

#endif
