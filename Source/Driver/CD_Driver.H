/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Driver.H
 * @brief  Declaration of the simulation driver class for chombo-discharge.
 * @author Robert Marskar
 */

#ifndef CD_DRIVER_H
#define CD_DRIVER_H

// Std includes
#include <string>
#include <utility>
#include <vector>

// Chombo includes
#include <RefCountedPtr.H>

// Our includes
#include <CD_ComputationalGeometry.H>
#include <CD_TimeStepper.H>
#include <CD_AmrMesh.H>
#include <CD_CellTagger.H>
#include <CD_MultiFluidIndexSpace.H>
#include <CD_Initialize.H>
#include <CD_CheckpointData.H>
#include <CD_Options.H>
#include <CD_RunLog.H>
#include <CD_DerivedVariables.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief Main class for time/space advancement of streamer equations.
 * @details This class runs a simulation and controls input/output, regrid intervals etc.
 */
class Driver
{
public:
  /**
   * @brief Weak constructor. Not allowed.
   */
  Driver() = delete;

  /**
   * @brief Full constructor.
   * @param[in] a_computationalGeometry Computational geometry.
   * @param[in] a_timeStepper           The time stepper
   * @param[in] a_amrMesh               AmrMesh core class.
   * @param[in] a_cellTagger            Cell tagger which flags cell for refinement.
   */
  Driver(const RefCountedPtr<ComputationalGeometry>& a_computationalGeometry,
         const RefCountedPtr<TimeStepper>&           a_timeStepper,
         const RefCountedPtr<AmrMesh>&               a_amrMesh,
         const RefCountedPtr<CellTagger>&            a_cellTagger = RefCountedPtr<CellTagger>(nullptr));

  /**
   * @brief Destructor (does nothing)
   */
  virtual ~Driver();

  /**
   * @brief Setup and run simulations.
   */
  void
  setupAndRun();

  /**
   * @brief The options of the Driver, which form the driver block of a case.
   * @return The options.
   */
  static const Options&
  options();

  /**
   * @brief Options of a diagnostic: one entry of the diagnostics block of a case, an integral or a value.
   * @return The options.
   */
  static const Options&
  diagnosticOptions();

protected:
  /**
   * @brief The driver block as last read, for checking changes when it is re-read.
   */
  Case::Json m_caseBlock;

  /**
   * @brief If true, plot files carry the lower-left corner of the domain in their header.
   */
  bool m_useProbLo;

  /**
   * @brief Index space
   */
  RefCountedPtr<MultiFluidIndexSpace> m_multifluidIndexSpace;

  /**
   * @brief AMR
   */
  RefCountedPtr<AmrMesh> m_amr;

  /**
   * @brief Geometry
   */
  RefCountedPtr<ComputationalGeometry> m_computationalGeometry;

  /**
   * @brief Time stepper
   */
  RefCountedPtr<TimeStepper> m_timeStepper;

  /**
   * @brief Cell tagger
   */
  RefCountedPtr<CellTagger> m_cellTagger;

  /**
   * @brief Input file
   */
  std::string m_inputFile;

  /**
   * @brief Name of realm where Driver allocates his data. This is always Realm::Primal.
   */
  std::string m_realm;

  /**
   * @brief Geometry generation method -- can choose between native Chombo or chombo-discharge
   */
  std::string m_geometryGeneration;

  /**
   * @brief Output directory for output files.
   */
  std::string m_outputDirectory;

  /**
   * @brief Prefix for all output files
   */
  std::string m_outputFileNames;

  /**
   * @brief Verbosity
   */
  int m_verbosity;

  /**
   * @brief Irregular tag growth
   */
  int m_irregTagGrowth;

  /**
   * @brief Geometry scan level.
   * @details This is a special option for when we use chombo-discharge's geometry generation method.
   */
  int m_geoScanLevel;

  /**
   * @brief Time step
   */
  int m_timeStep;

  /**
   * @brief Regrid interval
   */
  int m_regridInterval;

  /**
   * @brief Checkpoint interval
   */
  int m_checkpointInterval;

  /**
   * @brief Plot interval
   */
  int m_plotInterval;

  /**
   * @brief Geometric tag depth
   */
  int m_geometricTagsDepth;

  /**
   * @brief Geometric tag depth for conductors
   */
  int m_conductorTagsDepth;

  /**
   * @brief Geometric tag depth for dielectrics
   */
  int m_dielectricTagsDepth;

  /**
   * @brief Maximum number of steps
   */
  int m_maxSteps;

  /**
   * @brief Maximum plot depth
   */
  int m_maxPlotLevel;

  /**
   * @brief What a new run segment does with the outputs of earlier segments that it supersedes: "move", "keep" or
   * "delete".
   */
  std::string m_superseded;

  /**
   * @brief Log of the run segments in the output directory.
   */
  RefCountedPtr<RunLog> m_runLog;

  /**
   * @brief The derived variables of the case, or nullptr if it has none.
   */
  RefCountedPtr<DerivedVariables> m_derived;

  /**
   * @brief Names of the diagnostics of the case, in the order of the case.
   */
  std::vector<std::string> m_diagnosticNames;

  /**
   * @brief What each diagnostic is: "volume" or "surface" for an integral, and empty for a value.
   */
  std::vector<std::string> m_diagnosticOver;

  /**
   * @brief Surface group of geometry.domain that each surface integral is restricted to, or empty for the whole
   * embedded boundary.
   */
  std::vector<std::string> m_diagnosticGroups;

  /**
   * @brief Simulation time between rows of the diagnostics file. When positive, a row is written at the first step
   * that reaches or passes each multiple.
   */
  Real m_diagnosticsDt;

  /**
   * @brief Steps between rows of the diagnostics file, when m_diagnosticsDt is not positive. Zero or less writes a row
   * with each plot file.
   */
  int m_diagnosticsInterval;

  /**
   * @brief Simulation time of the last row of the diagnostics file.
   */
  Real m_diagnosticsLastTime;

  /**
   * @brief Whether the diagnostics file of this run has been started: written afresh, or cut back to the restart step.
   */
  bool m_diagnosticsFileReady;

  /**
   * @brief The parameter table of the run, see Case::parameters(), as last recorded in the run log.
   */
  Case::Json m_parameters;

  /**
   * @brief The parameter table stored in the checkpoint the run restarts from, or null.
   */
  Case::Json m_parentParameters;

  /**
   * @brief Number of initial regrids
   */
  int m_initialRegrids;

  /**
   * @brief Number of ghost cells to plot
   */
  int m_numPlotGhost;

  /**
   * @brief Restart step
   */
  int m_restartStep;

  /**
   * @brief Grow tagged cells
   */
  int m_growTags;

  /**
   * @brief Tags
   */
  Vector<IntVectSet> m_geomTags;

  /**
   * @brief Tags
   */
  EBAMRTags m_tags;

  /**
   * @brief Cached tags. This is done so that when we regrid and change box ownership we can copy the tags around.
   */
  EBAMRBool m_cachedTags;

  /**
   * @brief Time between outputs
   */
  Real m_outputDt;

  /**
   * @brief Simulation start time
   */
  Real m_startTime;

  /**
   * @brief Simulation stop time
   */
  Real m_stopTime;

  /**
   * @brief Time increment
   */
  Real m_dt;

  /**
   * @brief Time
   */
  Real m_time;

  /**
   * @brief Capacitance of the geometry (used for electrical energy calculations).
   */
  Real m_capacitance;

  /**
   * @brief MPI timer
   */
  Real m_wallClockStart;

  /**
   * @brief MPI timer
   */
  Real m_wallClockOne;

  /**
   * @brief MPI timer
   */
  Real m_wallClockTwo;

  /**
   * @brief Angle refinement threshold
   */
  Real m_refineAngle;

  /**
   * @brief Profile or not
   */
  bool m_profile;

  /**
   * @brief Special option for when geometric tags are changed during a simulation.
   * @details This becomes = true in parseGeometryRefinement every time the geometric refinement criteria changed, and
   * it always becomes false after a regrid.
   */
  bool m_needsNewGeometricTags;

  /**
   * @brief Write regrid files or not
   */
  bool m_writeRegridFiles;

  /**
   * @brief Write restart files or not
   */
  bool m_writeRestartFiles;

  /**
   * @brief Allow grid coarsening
   */
  bool m_allowCoarsening;

  /**
   * @brief Do init load balancing.
   */
  bool m_doInitLoadBalancing;

  /**
   * @brief Write memory report
   */
  bool m_writeMemory;

  /**
   * @brief Write loads to file or not
   */
  bool m_writeLoads;

  /**
   * @brief Restart or not
   */
  bool m_restart;

  /**
   * @brief Geometry only
   */
  bool m_geometryOnly;

  /**
   * @brief Use memory as load balance for EBIS
   */
  bool m_ebisMemoryLoadBalance;

  /**
   * @brief Plot tagged cells
   */
  bool m_plotTags;

  /**
   * @brief Plot MPI ranks
   */
  bool m_plotRanks;

  /**
   * @brief Plot patch loads
   */
  bool m_plotLoads;

  /**
   * @brief Plot level sets
   */
  bool m_plotLevelset;

  /**
   * @brief Run a simulation for a specific time, or until a maximum number of steps have been performed.
   * @param[in] a_startTime Starting time of simulation
   * @param[in] a_endTime   Simulation end time
   * @param[in] a_maxSteps  Maximum number of steps.
   */
  void
  run(const Real a_startTime, const Real a_endTime, const int a_maxSteps);

  /**
   * @brief Setup function
   * @param[in] a_inputFile      Input file containing all tunable simulation parameters.
   * @param[in] a_initialRegrids Number of initial regrids to perform
   * @param[in] a_restart        Do a restart or not
   * @param[in] a_restartFile    Name of restart file (if restarting from a previous time step)
   */
  void
  setup(const std::string& a_inputFile,
        const int          a_initialRegrids,
        const bool         a_restart,
        const std::string& a_restartFile);

  /**
   * @brief Set amr
   * @param[in] a_amrMesh AmrMesh
   */
  void
  setAmr(const RefCountedPtr<AmrMesh>& a_amrMesh);

  /**
   * @brief Sanity check
   */
  void
  sanityCheck();

  /**
   * @brief Parse options
   * @details Called at the beginning of the simulation.
   */
  void
  parseOptions();

  /**
   * @brief Parse runtime options
   * @details Called every time step.
   */
  void
  parseRuntimeOptions();

  /**
   * @brief Parse geometrical refinement
   * @details This parses settings for how deep to refine geometries, either based on curvature or a hard limit for
   * electrodes/dielectrics.
   */
  void
  parseGeometryRefinement();

  /**
   * @brief Parse plot variables
   */
  void
  parsePlotVariables();

  /**
   * @brief Parse option for geometry generation.
   * @details This sets the geometry-generation load balancing method to either use Chombo or chombo-discharge.
   */
  void
  parseGeometryGeneration();

  /**
   * @brief Parse irregular tag growth
   * @details This parses m_irregTagGrowth, which is used to grow cut-cell tags.
   */
  void
  parseIrregTagGrowth();

  /**
   * @brief Create output directories
   */
  void
  createOutputDirectories();

  /**
   * @brief Start the run segment of this launch.
   * @details Records the start of the segment in the run log and, unless only the geometry is generated, handles the
   * outputs of earlier segments with a time step beyond the one the segment starts from, as Driver.superseded says.
   * @param[in] a_restart     True if the simulation restarts from a checkpoint file.
   * @param[in] a_restartFile Checkpoint file the simulation restarts from.
   */
  void
  startRunSegment(const bool a_restart, const std::string& a_restartFile);

#ifdef CH_USE_HDF5
  /**
   * @brief Read the polyhedral graph file that a checkpoint file reads its geometry from.
   * @details Reads the file directly, without MPI, so it is called on one rank.
   * @param[in] a_checkpointFile Checkpoint file.
   * @return The graph file relative to the checkpoint file's directory, or an empty string if the checkpoint file has
   * none or cannot be read.
   */
  std::string
  readGraphReference(const std::string& a_checkpointFile) const;
#endif

  /**
   * @brief Find the outputs of earlier run segments with a time step beyond a given one.
   * @details These are the files in the plt, chk, regrid, restart, crash, mpi/memory and mpi/loads directories of the
   * output directory named &lt;output_names&gt;.&lt;tag&gt;&lt;step&gt;.&lt;dim&gt;d.&lt;extension&gt; as Driver writes
   * them, and the particle plot files named
   * particles/&lt;species&gt;/&lt;species&gt;.step&lt;step&gt;.&lt;dim&gt;d.h5part in the working directory. Only files
   * of this dimension are returned.
   * @param[in] a_step Files with a time step beyond this are returned.
   * @return Paths of the files, and the path of each relative to the directory it is moved from.
   */
  std::vector<std::pair<std::string, std::string>>
  findSupersededOutputs(const int a_step) const;

  /**
   * @brief Allocate internal storage for Driver.
   */
  void
  allocateInternals();

  /**
   * @brief Cache tags for use after regrid.
   * @param[in] a_tags Tags to cache.
   */
  void
  cacheTags(const EBAMRTags& a_tags);

  /**
   * @brief Write the geometry to file
   */
  void
  writeEBIS();

  /**
   * @brief Get geometric tags
   * @details This fills m_geomTags with irregular cell tags, using information that was passed into Driver from the
   * input script. This includes adding tags that refine surfaces to a certain depth, or tags where the curvature of the
   * surface exceeds a specified value.
   */
  void
  getGeometryTags();

  /**
   * @brief Get statistics about a DisjointBoxLaout. This will compute the number of grid cells and patches both locally
   * and globally.
   * @param[out] a_numLocalCells       Local number of grid cells, excluding ghost cells.
   * @param[out] a_numLocalCellsGhosts Local number of grid cells, including ghost cells.
   * @param[out] a_numLocalBoxes       Local number of grid patches (over all levels)
   * @param[out] a_numTotalCells       Total number of grid cells, excluding ghost cells.
   * @param[out] a_numTotalCellsGhosts Total number of grid cells, including ghost cells.
   * @param[out] a_numTotalBoxes       Total number of grid patches
   * @param[out] a_numLocalLevelBoxes  Local number of grid boxes (per level)
   * @param[out] a_numTotalLevelBoxes  Total number of grid boxes (per level)
   * @param[out] a_numLocalLevelCells  Local number of grid cells (per level)
   * @param[out] a_numTotalLevelCells  Total number of grid cells (per level)
   * @param[in]  a_finestLevel         Finest AMR level
   * @param[in]  a_grids               Input grids
   */
  void
  getCellsAndBoxes(long long&                       a_numLocalCells,
                   long long&                       a_numLocalCellsGhosts,
                   long long&                       a_numLocalBoxes,
                   long long&                       a_numTotalCells,
                   long long&                       a_numTotalCellsGhosts,
                   long long&                       a_numTotalBoxes,
                   Vector<long long>&               a_numLocalLevelBoxes,
                   Vector<long long>&               a_numTotalLevelBoxes,
                   Vector<long long>&               a_numLocalLevelCells,
                   Vector<long long>&               a_numTotalLevelCells,
                   const int&                       a_finestLevel,
                   const Vector<DisjointBoxLayout>& a_grids);

  /**
   * @brief Print regrid report.
   */
  void
  gridReport();

#ifdef CH_USE_HDF5
  /**
   * @brief Read checkpoint file
   * @details This will read grids and computational loads from an HDF5 file and restart the simulation from that.
   * @param[in] a_restartFile Which file to read
   */
  void
  readCheckpointFile(const std::string& a_restartFile);
#endif

  /**
   * @brief Do a regrid step.
   * @param[in] a_lmin           Coarsest level that is allowed to change during regrid
   * @param[in] a_lmax           Finest level that can be generated during the regrid step.
   * @param[in] a_useInitialData If true, fill solvers with initial data after making the new grids.
   */
  void
  regrid(const int a_lmin, const int a_lmax, const bool a_useInitialData);

  /**
   * @brief Regrid internal storage for this class
   * @param[in] a_oldFinestLevel Finest level before the regrid
   * @param[in] a_newFinestLevel Finest level before the regrid
   */
  void
  regridInternals(const int a_oldFinestLevel, const int a_newFinestLevel);

  /**
   * @brief Set the computational geometry
   * @param[in] a_computationalGeometry Computational geometry
   */
  void
  setComputationalGeometry(const RefCountedPtr<ComputationalGeometry>& a_computationalGeometry);

  /**
   * @brief Set the time stepper
   * @param[in] a_timeStepper Time stepper
   */
  void
  setTimeStepper(const RefCountedPtr<TimeStepper>& a_timeStepper);

  /**
   * @brief Set the cell tagger
   * @param[in] a_cellTagger Cell tagger
   */
  void
  setCellTagger(const RefCountedPtr<CellTagger>& a_cellTagger);

  /**
   * @brief Build the grids the index space is generated over, from the start domain to the finest domain.
   * @details Hands ComputationalGeometry::makeGrids the start domain and its spacing, the domain on level max_eb_depth
   * as the stop domain, the domains the geometric tags refine electrode and dielectric surfaces down to
   * (Driver.refine_electrodes and Driver.refine_dielectrics, at most max_eb_depth), the domains of the AMR levels from
   * the coarsest to max_eb_depth, and the simulation's EB ghost count and refinement angle. Runs before the geometry is
   * built, since the generators read the grids it makes.
   * @param[in] a_startDomain Coarsest domain built whole; the same domain the scan-based generators begin on.
   */
  void
  buildGeometryGrids(const ProblemDomain& a_startDomain);

  /**
   * @brief The domain the geometry is generated from, from Driver.geometry_scan_level.
   * @details A negative level coarsens the coarsest AMR level that many times, stopping before a side would drop
   * below two cells; a non-negative level is that AMR level, at most max_eb_depth.
   * @return The domain.
   */
  ProblemDomain
  getScanDomain() const;

  /**
   * @brief The file a polyhedral geometry's graph is written to, beside the checkpoints.
   * @return The file name.
   */
  std::string
  getGraphFileName() const;

  /**
   * @brief Find the graph file a checkpoint was written with, and have the geometry read from it.
   * @details A checkpoint without one, written before graph files existed or by another generator, has the geometry
   * generated from the inputs, and written to a new graph file if this run checkpoints.
   * @param[in] a_restartFile The checkpoint.
   */
  void
  findGraphFile(const std::string& a_restartFile);

  /**
   * @brief Setup function for fresh (non-restart) simulations.
   * @param[in] a_initialRegrids Number of initial regrids to perform during setup.
   */
  void
  setupFresh(const int a_initialRegrids);

  /**
   * @brief Set for restart
   */
#ifdef CH_USE_HDF5
  void
  setupForRestart(const int a_initialRegrids, const std::string& a_restartFile);
#endif

  /**
   * @brief Set up for geometry only
   */
  void
  setupGeometryOnly();

  /**
   * @brief Check if restart file exists and abort if not found.
   * @param[in] a_restartFile Path to the restart file.
   */
  void
  checkRestartFile(const std::string& a_restartFile) const;

  /**
   * @brief Write a time step report to stdout.
   * @param[in] a_startTime Simulation start time.
   * @param[in] a_endTime   Simulation end time.
   * @param[in] a_maxSteps  Maximum number of time steps.
   */
  void
  stepReport(const Real a_startTime, const Real a_endTime, const int a_maxSteps);

  /**
   * @brief Write a plot file to the specified path.
   * @param[in] a_filename File name including path. E.g. /crash/abc.hdf5.
   */
  void
  writePlotFile(const std::string& a_filename);

  /**
   * @brief Write a plot file. This writes to plt/
   */
  void
  writePlotFile();

  /**
   * @brief Write a regrid file.
   * @details This writes a regular plot file to /regrid
   */
  void
  writePreRegridFile();

  /**
   * @brief Write a regrid file.
   * @details This writes a regular plot file to /regrid
   */
  void
  writePostRegridFile();

  /**
   * @brief Write a restart file
   * @details This writes a regular plot file to /restart
   */
  void
  writeRestartFile();

  /**
   * @brief Write a crash file
   * @details This writes a regular plot file to /crash
   */
  void
  writeCrashFile();

  /**
   * @brief Write the memory usage to file
   */
  void
  writeMemoryUsage();

  /**
   * @brief Write computational loads
   */
  void
  writeComputationalLoads();

  /**
   * @brief Write a checkpoint file
   */
  void
  writeCheckpointFile();

#ifdef CH_USE_HDF5
  /**
   * @brief Write tags to checkpoint file
   * @details The tags are written as integer mesh data on the valid cells, with 1 in tagged cells and 0 elsewhere.
   * @param[in] a_handle HDF5 file
   * @param[in] a_level  Grid level
   */
  void
  writeCheckpointTags(HDF5Handle& a_handle, const int a_level);
#endif

#ifdef CH_USE_HDF5
  /**
   * @brief Write computational loads to checkpoint file
   * @details The loads of each realm are written as a table with one entry per box, in the order of the boxes in the
   * layout.
   * @param[in] a_handle HDF5 file
   * @param[in] a_level  Grid level
   */
  void
  writeCheckpointRealmLoads(HDF5Handle& a_handle, const int a_level);
#endif

#ifdef CH_USE_HDF5
  /**
   * @brief Read checkpoint data from HDF5 file.
   * @details Reads the tags, either as integer mesh data or, from older files, as floating-point EB mesh data.
   * @param[in,out] a_handle HDF5 file handle.
   * @param[in]     a_level  Grid level.
   */
  void
  readCheckpointLevel(HDF5Handle& a_handle, const int a_level);
#endif

#ifdef CH_USE_HDF5
  /**
   * @brief Read realm loads from HDF5 file.
   * @details Reads the loads either from a table with one entry per box or, from older files, from mesh data with the
   * load of a box in all of its cells. a_loads must be sized to the number of boxes on the level.
   * @param[out] a_loads  Loaded computational loads.
   * @param[in,out] a_handle HDF5 file handle.
   * @param[in]  a_realm  Realm identifier.
   * @param[in]  a_level  Grid level.
   */
  void
  readCheckpointRealmLoads(Vector<long int>&  a_loads,
                           HDF5Handle&        a_handle,
                           const std::string& a_realm,
                           const int          a_level);
#endif

  /**
   * @brief Write the geometry to file.
   */
  void
  writeGeometry();

  /**
   * @brief Tag cells for refinement. Computes cell tags and global tags (union of cell tags with geometric tags).
   * @param[out] a_allTags   Global tags (cell + geometric).
   * @param[out] a_cellTags  Tags from cell tagger only.
   * @return True if any tags changed.
   */
  bool
  tagCells(Vector<IntVectSet>& a_allTags, EBAMRTags& a_cellTags);

  /**
   * @brief Coarsen the refinement tags so that every level below a tag is tagged as well.
   * @param[in,out] a_cellTags Tags to coarsen.
   */
  void
  coarsenTags(EBAMRTags& a_cellTags) const noexcept;

  /**
   * @brief The variables Driver publishes: the cell tags, the ranks and loads of each realm, and the level-sets.
   * @return The variables.
   */
  VariableTable
  variables() const;

  /**
   * @brief Get number of plot variables
   * @return Returns the number of internal plot variables that Driver will write to file.
   */
  int
  getNumberOfPlotVariables() const;

  /**
   * @brief Get the string identifiers for the internal plot variables from Driver.
   * @return Names of the internal plot variables.
   */
  Vector<std::string>
  getPlotVariableNames() const;

  /**
   * @brief Write internal plot data
   * @param[in,out] a_output Output data holder
   * @param[in,out] a_comp   Starting component
   * @param[in]    a_level  AMR level
   * @details This will copy Driver's plot data into a_output, starting on component a_comp.
   */
  virtual void
  writePlotData(LevelData<EBCellFAB>& a_output, int& a_comp, const int a_level) const noexcept;

  /**
   * @brief Write cell tags to file
   * @param[in,out] a_output Output data holder
   * @param[in,out] a_comp   Starting component
   * @param[in]    a_level  AMR level
   * @details This will write cell tags data into a_output, starting on component a_comp.
   */
  virtual void
  writeTags(LevelData<EBCellFAB>& a_output, int& a_comp, const int a_level) const noexcept;

  /**
   * @brief Write MPI ranks to output
   * @param[in,out] a_output Output data holder
   * @param[in,out] a_comp   Starting component
   * @param[in]    a_level  AMR level
   * @details This adds data to a_output where the data in each grid patch is the MPI rank.
   */
  virtual void
  writeRanks(LevelData<EBCellFAB>& a_output, int& a_comp, const int a_level) const noexcept;

  /**
   * @brief Write level sets
   * @param[in,out] a_output Output data holder.
   * @param[in,out] a_comp   Starting component.
   * @param[in]    a_level  AMR level.
   * @details This adds data to a_output where the cell-centered data is the level-set value.
   * @note This writes directly to a_output.
   */
  virtual void
  writeLevelset(LevelData<EBCellFAB>& a_output, int& a_comp, const int a_level) const noexcept;

  /**
   * @brief Write computational loads to output
   * @param[in,out] a_output Output data holder
   * @param[in,out] a_comp   Starting component
   * @param[in]    a_level  AMR level
   * @details This adds data to a_output where the data in each grid patch is the MPI rank.
   */
  virtual void
  writeLoads(LevelData<EBCellFAB>& a_output, int& a_comp, const int a_level) const noexcept;

  /**
   * @brief Return the finest AMR level that contains any cell tags.
   * @param[in] a_cellTags Cell tags on all AMR levels.
   * @return Finest AMR level with at least one tagged cell.
   */
  int
  getFinestTagLevel(const EBAMRTags& a_cellTags) const;

  /**
   * @brief The variables that the time stepper, the cell tagger and the Driver publish, under stepper, tagger and
   * driver.
   * @return The variables.
   */
  VariableTable
  publishedVariables() const;

  /**
   * @brief Read the diagnostics block of the case, and add each integrand to the derived variables as a hidden
   * expression and each value as a value.
   */
  void
  parseDiagnostics();

  /**
   * @brief Check the diagnostics once the derived variables are checked.
   * @details Stops the run if an integrand is not a scalar, or if a surface group is not a surface group of
   * geometry.domain.
   */
  void
  checkDiagnostics() const;

  /**
   * @brief Whether rows of the diagnostics file follow their own schedule rather than the plot files.
   * @return True if the case has diagnostics and driver.diagnostics_dt or driver.diagnostics_interval is positive.
   */
  bool
  diagnosticsScheduled() const noexcept;

  /**
   * @brief Prepare the plot-time data of the time stepper and the cell tagger, evaluate the derived variables, and
   * append a row to the diagnostics file. No plot file is written.
   */
  void
  writeDiagnosticsRow();

  /**
   * @brief Compute the diagnostics from the last evaluation of the derived variables, and append a row to
   * diagnostics.csv in the output directory.
   * @details A volume integral sums value * volume fraction * cell volume over the valid cells that are not covered. A
   * surface integral sums value * boundary area over the valid cut cells, restricted to the cut cells whose boundary
   * centroid lies closest to the surface group when one is given. A value is written as it is, a vector as one column
   * per component. The first row of a run starts the file, see startDiagnosticsFile().
   */
  void
  writeDiagnostics();

  /**
   * @brief Start the diagnostics file of this run, on the master rank.
   * @details A fresh run writes the file afresh. A restart keeps the rows up to the restart step and drops the rest,
   * unless the columns changed: then the old file is renamed diagnostics.to_step_\<step\>.csv, after its last step,
   * and a new file is started.
   * @param[in] a_file   The diagnostics file.
   * @param[in] a_header The header row.
   */
  void
  startDiagnosticsFile(const std::string& a_file, const std::string& a_header) const;

  /**
   * @brief Read the case again, if its file changed.
   * @return True if the case changed.
   */
  bool
  rereadCase();

  /**
   * @brief Write the parameter table of the run segment beside the run log, and record it and its differences from
   * the table of the checkpoint the segment restarts from.
   */
  void
  writeParameters();

  /**
   * @brief Record the differences between the parameter table and the one last recorded, if any.
   */
  void
  recordParameterChanges();
};

#include <CD_NamespaceFooter.H>

#endif
