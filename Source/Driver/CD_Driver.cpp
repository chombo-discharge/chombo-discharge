/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Driver.cpp
 * @brief  Implementation of CD_Driver.H
 * @author Robert Marskar
 */

// Std includes
#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <regex>
#include <sstream>
#include <system_error>
#include <tuple>
#include <utility>
#include <vector>

// Chombo includes
#include <BRMeshRefine.H>
#include <EBArith.H>
#include <PolyGeom.H>
#include <EBAlias.H>
#include <LevelData.H>
#include <EBCellFAB.H>
#include <EBAMRIO.H>
#include <EBAMRDataOps.H>
#include <SPMD.H>
#include <ParticleIO.H>

// Our includes
#include <CD_Driver.H>
#include <CD_Random.H>
#include <CD_VofUtils.H>
#include <CD_DataOps.H>
#include <CD_BoxLoops.H>
#include <CD_MultifluidAlias.H>
#include <CD_Units.H>
#include <CD_MemoryReport.H>
#include <CD_Timer.H>
#include <CD_ParallelOps.H>
#include <CD_DischargeIO.H>
#include <CD_OpenMP.H>
#include <CD_Measure.H>
#include <CD_Case.H>
#include <CD_BuildContext.H>
#include <CD_NamespaceHeader.H>

namespace {
/**
 * @brief HDF5 checkpoint header key holding the git description of the executable that wrote the
 * file.
 */
constexpr const char* gitHashKey = "git_hash";

/**
 * @brief HDF5 checkpoint header key holding the polyhedral graph file the geometry was built from, relative to the
 * checkpoint's directory.
 */
constexpr const char* graphFileKey = "polyhedral_graph_file";

/**
 * @brief HDF5 checkpoint header key holding the identifier of the polyhedral graph file.
 */
constexpr const char* graphIdKey = "polyhedral_graph_id";

/**
 * @brief HDF5 checkpoint header key holding the coordinate system, see Measure::coordinateSystem. A checkpoint without
 * it was written in Cartesian coordinates.
 */
constexpr const char* coordinateSystemKey = "coordinate_system";

/**
 * @brief HDF5 checkpoint header key holding the run segment that wrote the file.
 */
constexpr const char* runSegmentKey = "run_segment";

/**
 * @brief Name of the checkpoint dataset holding the parameter table of the run that wrote the file.
 */
constexpr const char* parametersKey = "parameters";

/**
 * @brief HDF5 checkpoint header key that is present if the solver data is written in the batched format.
 */
constexpr const char* batchedCheckpointKey = "batched_checkpoint";

/**
 * @brief Checkpoint data set holding the cell tags of a level as integer mesh data.
 */
constexpr const char* checkpointTagsKey = "tags";

/**
 * @brief Checkpoint data set holding the cell tags of a level as floating-point EB mesh data, the layout of
 * older checkpoint files. It is only read.
 */
constexpr const char* legacyCheckpointTagsKey = "tagged_cells";

/**
 * @brief Suffix, after the realm name, of the checkpoint data set holding one load per box of a level.
 */
constexpr const char* checkpointLoadsSuffix = "_box_loads";

/**
 * @brief Suffix, after the realm name, of the checkpoint data set holding the loads of a level as mesh data with the
 * load of a box in all of its cells, the layout of older checkpoint files. It is only read.
 */
constexpr const char* legacyCheckpointLoadsSuffix = "_loads";
} // namespace

Driver::Driver(const RefCountedPtr<ComputationalGeometry>& a_computationalGeometry,
               const RefCountedPtr<TimeStepper>&           a_timeStepper,
               const RefCountedPtr<AmrMesh>&               a_amr,
               const RefCountedPtr<CellTagger>&            a_cellTagger)
  : m_realm(Realm::Primal), m_verbosity(-1), m_timeStep(0), m_outputDt(-1.0), m_dt(0.0), m_time(0.0), m_profile(false)
{
  CH_TIME("Driver::Driver");

  m_diagnosticsDt        = -1.0;
  m_diagnosticsInterval  = 0;
  m_diagnosticsLastTime  = 0.0;
  m_diagnosticsFileReady = false;

  this->setComputationalGeometry(a_computationalGeometry); // Set computational geometry
  this->setTimeStepper(a_timeStepper);                     // Set time stepper
  this->setAmr(a_amr);                                     // Set amr
  this->setCellTagger(a_cellTagger);                       // Set cell tagger

  // AMR does its thing
  m_amr->sanityCheck();  // Sanity check, make sure everything is set up correctly
  m_amr->buildDomains(); // Build domains and resolutions, nothing else

  // Parse some class options and create the output directories for the simulation.
  this->parseOptions();

  // Always register this Realm and these operators.
  m_amr->registerRealm(m_realm);
  m_amr->registerOperator(s_eb_fill_patch, m_realm, phase::gas);

  // Seed the RNG.
  Random::seed();

  m_time = m_startTime; // NOLINT(cppcoreguidelines-prefer-member-initializer) -- depends on parseOptions()
}

Driver::~Driver()
{
  CH_TIME("Driver::~Driver()");
}

int
Driver::getNumberOfPlotVariables() const
{
  CH_TIME("Driver::getNumberOfPlotVariables()");
  if (m_verbosity > 5) {
    pout() << "Driver::getNumberOfPlotVariables()" << endl;
  }

  return this->variables().numberOfPlotComponents();
}

Vector<std::string>
Driver::getPlotVariableNames() const
{
  CH_TIME("Driver::getPlotVariableNames()");
  if (m_verbosity > 5) {
    pout() << "Driver::getPlotVariableNames()" << endl;
  }

  return this->variables().plotNames();
}

VariableTable
Driver::variables() const
{
  CH_TIME("Driver::variables()");
  if (m_verbosity > 5) {
    pout() << "Driver::variables()" << endl;
  }

  using Kind = VariableTable::Kind;

  // Driver's writers take no realm because they always write to Driver's realm.
  using Writer = void (Driver::*)(LevelData<EBCellFAB>&, int&, const int) const noexcept;

  const auto plot = [this](const Writer a_writer) -> VariableTable::Plot {
    return [this, a_writer](LevelData<EBCellFAB>& a_output,
                            int&                  a_comp,
                            const std::string& /*a_outputRealm*/,
                            const int a_level) -> void {
      (this->*a_writer)(a_output, a_comp, a_level);
    };
  };

  // The ranks and loads have one component per realm, labeled by the realm.
  std::vector<std::string> realmNames;

  for (const auto& realm : m_amr->getRealms()) {
    realmNames.emplace_back(realm);
  }

  VariableTable table;

  table.add("tags", "1", Kind::Cell, Location::Cell::Center, {}, m_plotTags, plot(&Driver::writeTags));
  table.add("ranks", "1", Kind::Cell, Location::Cell::Center, realmNames, m_plotRanks, plot(&Driver::writeRanks));
  table.add("levelset",
            "m",
            Kind::Cell,
            Location::Cell::Center,
            {"gas", "solid"},
            m_plotLevelset,
            plot(&Driver::writeLevelset));
  table.add("loads", "1", Kind::Cell, Location::Cell::Center, realmNames, m_plotLoads, plot(&Driver::writeLoads));

  return table;
}

void
Driver::allocateInternals()
{
  CH_TIME("Driver::allocateInternals()");
  if (m_verbosity > 5) {
    pout() << "Driver::allocateInternals()" << endl;
  }

  // We define a DenseIntVectSet (because it's fast) to hold the tags that CellTagger creates. This is defined
  // over the primal realm.

  const int finestLevel = m_amr->getFinestLevel();

  m_tags.resize(1 + finestLevel);

  for (int lvl = 0; lvl <= finestLevel; lvl++) {
    const DisjointBoxLayout& dbl = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit = dbl.dataIterator();

    m_tags[lvl] = RefCountedPtr<LayoutData<DenseIntVectSet>>(new LayoutData<DenseIntVectSet>(dbl));

    const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      DenseIntVectSet& ivs = (*m_tags[lvl])[din];

      ivs = DenseIntVectSet(dbl[din], false);
    }
  }
}

void
Driver::cacheTags(const EBAMRTags& /*a_tags*/)
{
  CH_TIME("Driver::cacheTags(EBAMRTags)");
  if (m_verbosity > 5) {
    pout() << "Driver::cacheTags(EBAMRTags)" << endl;
  }

  constexpr int comp  = 0;
  constexpr int ncomp = 1;

  const int finestLevel = m_amr->getFinestLevel();
  const int ghost       = 0;

  m_amr->allocate(m_cachedTags, m_realm, ncomp, ghost);

  m_cachedTags.resize(1 + finestLevel);

  for (int lvl = 0; lvl <= finestLevel; lvl++) {
    const DisjointBoxLayout& dbl = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit = dbl.dataIterator();

    // Copy tags onto boolean mask. Unlike DenseIntVectSet, BaseFab<bool> can be put in LevelData<BaseFab<bool> > so
    // we can copy it to the new grid after regridding.
    const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      BaseFab<bool>& cachedTags = (*m_cachedTags[lvl])[din];

      // Default is false, but we set cells to true if they were tagged earlier.
      cachedTags.setVal(false);

      const IntVectSet ivs = IntVectSet((*m_tags[lvl])[din]);
      for (IVSIterator ivsIt(ivs); ivsIt.ok(); ++ivsIt) {
        cachedTags(ivsIt(), comp) = true;
      }
    }
  }
}

void
Driver::getGeometryTags()
{
  CH_TIME("Driver::getGeometryTags()");
  if (m_verbosity > 5) {
    pout() << "Driver::getGeometryTags()" << endl;
  }

  // TLDR: This routine fetches cut-cell indexes using various criteria (supplied through the input script).

  // Tags are needed up to the level below the finest domain, since the grids of a level are generated from the tags
  // on the level below it. Geometric tags come only from levels the geometry resolves, up to max_eb_depth, so they
  // refine at most one level finer than that; the finer simulation levels follow the cell tagger.
  const int maxDepth = std::min(m_amr->getMaxDomainDepth(), m_amr->getMaxEbDepth() + 1);

  m_geomTags.resize(maxDepth);

  const RefCountedPtr<EBIndexSpace>& ebisSol = m_multifluidIndexSpace->getEBIndexSpace(phase::solid);

  for (int lvl = 0; lvl < maxDepth; lvl++) {
    const ProblemDomain& curDomain = m_amr->getDomains()[lvl]; // Domain we're looking at right now.

    IntVectSet condTags; // Irregular cells on electrodes
    IntVectSet dielTags; // Irregular cells on dielectrics

    // Conductor cells
    if (m_conductorTagsDepth > lvl) {
      const IntVectSet gasCutCells = m_computationalGeometry->irregCells(phase::gas, curDomain);

      condTags = gasCutCells;

      if (!ebisSol.isNull()) {
        const IntVectSet solidCutCells = m_computationalGeometry->irregCells(phase::solid, curDomain);

        condTags |= solidCutCells;
        condTags -= m_multifluidIndexSpace->interfaceRegion(gasCutCells, solidCutCells);
      }
    }

    // Dielectric cells
    if (m_dielectricTagsDepth > lvl) {
      if (!ebisSol.isNull()) {
        dielTags = m_computationalGeometry->irregCells(phase::solid, curDomain);
      }
    }

    IntVectSet& geomTags = m_geomTags[lvl];
    geomTags.makeEmpty();

    // Evaluate angles between cut-cells and refine based on that.
    // Need one ghost cell because we fetch normal vectors from neighboring cut-cells.
    const int nGhost = std::min(2, m_amr->getNumberOfGhostCells());

    for (const phase::which_phase curPhase : {phase::gas, phase::solid}) {
      const RefCountedPtr<EBIndexSpace>& ebis = m_multifluidIndexSpace->getEBIndexSpace(curPhase);

      if (!(ebis.isNull())) {
        DisjointBoxLayout irregGrids = m_computationalGeometry->irregGrids(curPhase, curDomain);
        EBISLayout        ebisl;
        ebis->fillEBISLayout(ebisl, irregGrids, curDomain, nGhost);

        const DataIterator dit = irregGrids.dataIterator();

        const int nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : geomTags)
        for (int mybox = 0; mybox < nbox; mybox++) {
          const DataIndex& din = dit[mybox];

          const Box        box     = irregGrids[din];
          const EBISBox&   ebisbox = ebisl[din];
          const EBGraph&   ebgraph = ebisbox.getEBGraph();
          const IntVectSet irreg   = ebisbox.getIrregIVS(box);

          VoFIterator vofit(irreg, ebgraph);

          auto kernel = [&](const VolIndex& vof) -> void {
            const IntVect  iv     = vof.gridIndex();
            const RealVect normal = ebisbox.normal(vof);

            // Check the angle between the normal vector in this irregular cell and neighboring irregular cells. If the
            // angle exceeds a specified threshold the cell is refined.
            const Vector<VolIndex> otherVofs = VofUtils::getVofsInRadius(vof,
                                                                         ebisbox,
                                                                         nGhost,
                                                                         VofUtils::Connectivity::MonotonePath,
                                                                         false);

            for (int i = 0; i < otherVofs.size(); i++) {
              const VolIndex& curVof = otherVofs[i];

              if (ebisbox.isIrregular(curVof.gridIndex())) {
                const RealVect curNormal        = ebisbox.normal(curVof);
                const Real     degreesPerRadian = 180.0 / Units::pi;
                const Real     normLength       = normal.vectorLength();
                const Real     curNormLength    = curNormal.vectorLength();
                const Real     cosAngle         = PolyGeom::dot(normal, curNormal) / (normLength * curNormLength);
                const Real     theta            = acos(cosAngle) * degreesPerRadian;

                // Refine if angle exceeds threshold
                if (std::abs(theta) > m_refineAngle) {
                  geomTags |= iv;
                }
              }
            }
          };

          BoxLoops::loop(vofit, kernel);

          // Always refine multi-valued cells.
          geomTags |= ebisbox.getMultiCells(box);
        }
      }
    }

    // Things from depth specifications
    geomTags |= dielTags;
    geomTags |= condTags;

    // Let the geometry restrict where, and how far, geometric tags refine.
    if (!geomTags.isEmpty()) {
      const RealVect probLo = m_amr->getProbLo();
      const RealVect dx     = m_amr->getDx()[lvl];

      IntVectSet rejected;

      for (IVSIterator ivsIt(geomTags); ivsIt.ok(); ++ivsIt) {
        const IntVect  iv  = ivsIt();
        const RealVect pos = probLo + (RealVect(iv) + 0.5 * RealVect::Unit) * dx;

        if (lvl >= m_computationalGeometry->getMaxGeometricTagDepth(pos, dx)) {
          rejected |= iv;
        }
      }

      geomTags -= rejected;
    }
  }

  // Grow tags with specified factor.
  for (int lvl = 0; lvl < maxDepth; lvl++) {
    m_geomTags[lvl].grow(m_irregTagGrowth);
  }

  // Processes may not agree what is the maximum tag depth. Make sure they're all on the same page.
  int deepestTagLevel = 0;
  for (int lvl = 0; lvl < m_geomTags.size(); lvl++) {
    if (!m_geomTags[lvl].isEmpty()) {
      deepestTagLevel = lvl;
    }
  }

  m_geometricTagsDepth = ParallelOps::max(deepestTagLevel);
}

void
Driver::getCellsAndBoxes(long long&                       a_numLocalCells,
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
                         const Vector<DisjointBoxLayout>& a_grids)
{
  CH_TIME("Driver::getCellsAndBoxes(long long x6, Vector<long long> x4, int, Vector<DisjointBoxLayout>)");
  if (m_verbosity > 5) {
    pout() << "Driver::getCellsAndBoxes(long long x6, Vector<long long> x4, int, Vector<DisjointBoxLayout>)" << endl;
  }

  a_numLocalCells       = 0;
  a_numLocalCellsGhosts = 0;
  a_numLocalBoxes       = 0;

  a_numTotalCells       = 0;
  a_numTotalCellsGhosts = 0;
  a_numTotalBoxes       = 0;

  a_numLocalLevelBoxes.resize(1 + a_finestLevel);
  a_numTotalLevelBoxes.resize(1 + a_finestLevel);
  a_numLocalLevelCells.resize(1 + a_finestLevel);
  a_numTotalLevelCells.resize(1 + a_finestLevel);

  const int ghost = m_amr->getNumberOfGhostCells();

  for (int lvl = 0; lvl <= a_finestLevel; lvl++) {
    const DisjointBoxLayout& dbl  = a_grids[lvl];
    const DataIterator&      dit  = dbl.dataIterator();
    const int                nbox = dit.size();

    // Number of cells/boxes -- local to each MPI rank.
    long long numCellsNoGhosts   = 0;
    long long numCellsWithGhosts = 0;
    long long numBoxes           = 0;

#pragma omp parallel for schedule(runtime) reduction(+ : numCellsNoGhosts, numCellsWithGhosts, numBoxes)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box box      = dbl[din];
      const Box grownBox = grow(dbl[din], ghost);

      numCellsNoGhosts += static_cast<long long>(box.numPts());
      numCellsWithGhosts += static_cast<long long>(grownBox.numPts());
      numBoxes += 1;
    }

    const long long cellsThisLevel       = ParallelOps::sum(numCellsNoGhosts);
    const long long cellsThisLevelGhosts = ParallelOps::sum(numCellsWithGhosts);
    const long long boxesThisLevel       = ParallelOps::sum(numBoxes);

    // Total for this level
    a_numLocalCells += numCellsNoGhosts;
    a_numLocalCellsGhosts += numCellsWithGhosts;
    a_numLocalBoxes += numBoxes;

    a_numTotalCells += cellsThisLevel;
    a_numTotalCellsGhosts += cellsThisLevelGhosts;
    a_numTotalBoxes += boxesThisLevel;

    a_numLocalLevelBoxes[lvl] = numBoxes;
    a_numTotalLevelBoxes[lvl] = boxesThisLevel;
    a_numLocalLevelCells[lvl] = numCellsNoGhosts;
    a_numTotalLevelCells[lvl] = cellsThisLevel;
  }
}

void
Driver::gridReport()
{
  CH_TIME("Driver::gridReport()");
  if (m_verbosity > 5) {
    pout() << "Driver::gridReport()" << endl;
  }

  pout() << endl;

  const int                    finestLevel = m_amr->getFinestLevel();
  const Vector<ProblemDomain>& domains     = m_amr->getDomains();
  const Vector<RealVect>       dx          = m_amr->getDx();

  // Grid stuff goes into here
  long long totalCells;
  long long totalCellsGhosts;
  long long totalBoxes;
  long long localCells;
  long long localCellsGhosts;
  long long localBoxes;

  Vector<long long> localLevelBoxes;
  Vector<long long> totalLevelBoxes;
  Vector<long long> localLevelCells;
  Vector<long long> totalLevelCells;
  Vector<long long> validLevelCells;

  // Total number of grid points for a Cartesian grid covering entire finest domain. Used for "grid sparsity".
  const auto uniformPoints = static_cast<long long>((domains[finestLevel].domainBox()).numPts());

  // Some stuff
  const ProblemDomain coarsest_domain = m_amr->getDomains()[0];
  const ProblemDomain finest_domain   = m_amr->getDomains()[finestLevel];
  const Box           finestBox       = finest_domain.domainBox();
  const Box           coarsestBox     = coarsest_domain.domainBox();
  Vector<int>         refRat          = m_amr->getRefinementRatios();
  Vector<int>         ref_rat(finestLevel);
  for (int lvl = 0; lvl < finestLevel; lvl++) {
    ref_rat[lvl] = refRat[lvl];
  }

  this->getCellsAndBoxes(localCells,
                         localCellsGhosts,
                         localBoxes,
                         totalCells,
                         totalCellsGhosts,
                         totalBoxes,
                         localLevelBoxes,
                         totalLevelBoxes,
                         localLevelCells,
                         totalLevelCells,
                         finestLevel,
                         m_amr->getGrids(m_realm));

  long long totalValidCells = totalLevelCells[finestLevel];

  validLevelCells = totalLevelCells;

  for (int lvl = 0; lvl < finestLevel; lvl++) {
    validLevelCells[lvl] -= llround(static_cast<int>(totalLevelCells[lvl + 1]) / std::pow(refRat[lvl], SpaceDim));

    totalValidCells += validLevelCells[lvl];
  }

#ifdef _OPENMP
  int numThreads = 0;
#pragma omp parallel reduction(+ : numThreads)
  {
    numThreads += 1;
  }
#endif

  // Begin writing a report.
  pout() << "=======================================================================" << endl
         << "Driver::Grid report - timestep = " << m_timeStep << endl
         << "---------------------------------------------------------" << endl
#ifdef CH_MPI
         << "\tMPI ranks................ = " << numProc() << endl
#endif
#ifdef _OPENMP
         << "\tOpenMP threads........... = " << numThreads << endl
#endif
         << "\tFinest level............. = " << finestLevel << endl
#if CH_SPACEDIM == 2
         << "\tFinest AMR domain........ = " << finestBox.size()[0] << " x " << finestBox.size()[1] << endl
         << "\tCoarsest AMR domain...... = " << coarsestBox.size()[0] << " x " << coarsestBox.size()[1] << endl
#elif CH_SPACEDIM == 3
         << "\tFinest AMR domain........ = " << finestBox.size()[0] << " x " << finestBox.size()[1] << " x "
         << finestBox.size()[2] << endl
         << "\tCoarsest AMR domain...... = " << coarsestBox.size()[0] << " x " << coarsestBox.size()[1] << " x "
         << coarsestBox.size()[2] << endl
#endif
         << "\tRefinement ratios........ = " << ref_rat << endl
         << "\tGrid sparsity............ = "
         << 1.0 * static_cast<double>(totalCells) / static_cast<double>(uniformPoints) << endl
         << "\tFinest dx................ = " << dx[finestLevel] << endl
         << "\tTotal number boxes....... = " << DischargeIO::numberFmt(totalBoxes) << endl
         << "\tNumber of cells.......... = " << DischargeIO::numberFmt(totalCells) << endl
         << "\tIncluding ghost cells.... = " << DischargeIO::numberFmt(totalCellsGhosts) << endl
         << "\tValid # of cells......... = " << DischargeIO::numberFmt(totalValidCells) << endl
         << "\tTotal # of boxes (lvl)... = " << DischargeIO::numberFmt(totalLevelBoxes) << endl
         << "\tTotal # of cells (lvl)... = " << DischargeIO::numberFmt(totalLevelCells) << endl
         << "\tValid # of cells (lvl)... = " << DischargeIO::numberFmt(validLevelCells) << endl;

  // Do a local report for each Realm
  const std::vector<std::string> realms = m_amr->getRealms();

  for (const auto& str : realms) {
    this->getCellsAndBoxes(localCells,
                           localCellsGhosts,
                           localBoxes,
                           totalCells,
                           totalCellsGhosts,
                           totalBoxes,
                           localLevelBoxes,
                           totalLevelBoxes,
                           localLevelCells,
                           totalLevelCells,
                           finestLevel,
                           m_amr->getGrids(str));

    pout() << "\t**************" << endl
           << "\tRealm = " << str << endl
           << "\t...Proc. # of valid cells... = " << DischargeIO::numberFmt(localCells) << endl
           << "\t...Including ghost cells.... = " << DischargeIO::numberFmt(localCellsGhosts) << endl
           << "\t...Proc. # of boxes......... = " << DischargeIO::numberFmt(localBoxes) << endl
           << "\t...Proc. # of boxes (lvl)... = " << DischargeIO::numberFmt(localLevelBoxes) << endl
           << "\t...Proc. # of cells (lvl)... = " << DischargeIO::numberFmt(localLevelCells) << endl;
  }

  MemoryReport::printMemoryTable(pout(), "\t");

  pout() << "=======================================================================" << endl;

  pout() << endl;
}

void
Driver::regrid(const int a_lmin, const int a_lmax, const bool a_useInitialData)
{
  CH_TIMERS("Driver::regrid");
  CH_TIMER("Driver::regrid::compact_tags", t1);
  if (m_verbosity > 2) {
    pout() << "Driver::regrid" << endl;
  }

  // Use a timer here because I want to be able to put some diagnostics into this function.
  Timer timer("Driver::regrid(int, int, bool)");

  // We are allowing geometric tags to change under the hood, but we need a method for detecting if they changed. If
  // they did, we certainly have to regrid.
  timer.startEvent("Get geometry tags");
  Vector<IntVectSet> tags;

  if (m_needsNewGeometricTags) {
    this->getGeometryTags();
  }
  timer.stopEvent("Get geometry tags");

  timer.startEvent("Tag cells");
  const bool newCellTags = this->tagCells(tags, m_tags); // Tag cells using the cell tagger
  timer.stopEvent("Tag cells");

  if (!newCellTags && !m_needsNewGeometricTags) {
    if (a_useInitialData) {
      m_timeStepper->initialData();
    }

    if (m_verbosity > 1) {
      pout() << "\nDriver::regrid - Didn't find any new cell tags. Skipping the regrid step\n" << endl;
    }
    return;
  }
  else { // Compact tags
    CH_START(t1);
    for (int i = 0; i < tags.size(); i++) {
      tags[i].compact();
    }
    CH_STOP(t1);
  }

  // Store things that need to be regridded
  timer.startEvent("Pre-regrid");
  this->cacheTags(m_tags); // Cache m_tags because after regrid, ownership will change
  m_timeStepper->preRegrid(a_lmin, m_amr->getFinestLevel());
  if (!(m_cellTagger.isNull())) {
    m_cellTagger->preRegrid();
  }
  m_amr->preRegrid();
  timer.stopEvent("Pre-regrid");

  // Regrid AMR. Only levels [lmin, lmax] are allowed to change.
  timer.startEvent("Regrid AmrMesh");
  const int oldFinestLevel = m_amr->getFinestLevel();
  m_amr->regridAmr(tags, a_lmin, a_lmax);
  const int newFinestLevel = m_amr->getFinestLevel();
  timer.stopEvent("Regrid AmrMesh");

  // Load balance and regrid the various Realms
  timer.startEvent("Load balancing");
  const std::vector<std::string>& Realms = m_amr->getRealms();
  for (const auto& str : Realms) {
    if (m_timeStepper->loadBalanceThisRealm(str)) {

      Vector<Vector<int>> procs;
      Vector<Vector<Box>> boxes;

      m_timeStepper->loadBalanceBoxes(procs, boxes, str, m_amr->getProxyGrids(), a_lmin, newFinestLevel);

      m_amr->regridRealm(str, procs, boxes, a_lmin);
    }
  }
  timer.stopEvent("Load balancing");

  // Regrid the operators
  timer.startEvent("Regrid operators");
  m_amr->regridOperators(a_lmin);
  m_amr->postRegrid();
  timer.stopEvent("Regrid operators");

  // Regrid Driver, timestepper, and celltagger
  timer.startEvent("Regrid timestepper");
  this->regridInternals(oldFinestLevel, newFinestLevel);         // Regrid internals for Driver
  m_timeStepper->regrid(a_lmin, oldFinestLevel, newFinestLevel); // Regrid solvers
  if (a_useInitialData) {
    m_timeStepper->initialData();
  }
  timer.stopEvent("Regrid timestepper");

  // Regrid cell tagger if we have one.
  if (!m_cellTagger.isNull()) {
    timer.startEvent("Regrid celltagger");
    m_cellTagger->regrid();
    timer.stopEvent("Regrid celltagger");
  }

  // If it wants to, TimeStepper can do a postRegrid operation.
  timer.startEvent("Post-regrid");
  m_timeStepper->postRegrid();
  timer.stopEvent("Post-regrid");

  m_needsNewGeometricTags = false;

  if (!m_runLog.isNull()) {
    m_runLog->regrid(m_timeStep, m_time, newFinestLevel);
  }

  if (m_profile) {
    timer.eventReport(pout(), true);
  }
}

void
Driver::regridInternals(const int a_oldFinestLevel, const int a_newFinestLevel)
{
  CH_TIME("Driver::regridInternals(int, int)");
  if (m_verbosity > 2) {
    pout() << "Driver::regridInternals(int, int)" << endl;
  }

  constexpr int comp  = 0;
  constexpr int nComp = 1;

  // Allocate internals -- this allocates m_tags
  this->allocateInternals();

  // Copy cached tags back over to m_tags
  for (int lvl = 0; lvl <= std::min(a_oldFinestLevel, a_newFinestLevel); lvl++) {
    const DisjointBoxLayout& dbl  = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit  = dbl.dataIterator();
    const int                nbox = dit.size();

    LevelData<BaseFab<bool>> tmp;
    tmp.define(dbl, nComp, IntVect::Zero);

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      tmp[din].setVal(false);
    }

    // Ideally we'd use a pre-defined Copier here. But since this is only called once per regrid it should be fine.
    m_cachedTags[lvl]->copyTo(tmp);

    // m_cachedTags was allocated on the grids while tmp is allocated on the new. Look through
    // the bools in tmp and reconstruct the tags.
#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const BaseFab<bool>& tmpFab = tmp[din];
      const Box&           box    = dbl[din];

      DenseIntVectSet& tags = (*m_tags[lvl])[din];

      auto kernel = [&](const IntVect& iv) -> void {
        if (tmpFab(iv, comp)) {
          tags |= iv;
        }
      };

      // Not vectorizable: data-dependent DenseIntVectSet insertion (loop-carried). One-time regrid.
      BoxLoops::loop<D_DECL(1, 1, 1)>(box, kernel);
    }
  }
}

void
Driver::run(const Real a_startTime, const Real a_endTime, const int a_maxSteps)
{
  CH_TIME("Driver::run(Real, Real, int)");
  if (m_verbosity > 1) {
    pout() << "Driver::run(Real, Real, int)" << endl;
  }

  constexpr Real abortThreshold = 1.E-5;

  if (m_verbosity > 0) {
    pout() << "=================================" << endl;
    if (!m_restart) {
      pout() << "Driver::run -- starting run" << endl;
    }
    else {
      pout() << "Driver::run -- restarting run" << endl;
    }
  }

  if (a_maxSteps > 0) {
    if (!m_restart) {
      m_time     = a_startTime;
      m_timeStep = 0;
    }

    m_dt = m_timeStepper->computeDt();
    m_timeStepper->synchronizeSolverTimes(m_timeStep, m_time, m_dt);

    bool isLastStep  = false;
    bool isFirstStep = true;

    // Store the initial dt in case we have to abort (in case the time step became too small for some reason).
    const Real initDt = m_dt;

    if (m_verbosity > 0) {
      this->gridReport();
    }

    // Store the initial time before we starting stepping. This is used for giving an estimate
    // for how long the simulation will run.
    m_wallClockStart = Timer::wallClock();

    // Diagnostics on their own schedule start with a row for the initial state. A restart has that row already.
    m_diagnosticsLastTime = m_time;

    if (this->diagnosticsScheduled() && !m_restart) {
      this->writeDiagnosticsRow();
    }

    while (m_time < a_endTime && m_timeStep < a_maxSteps && !isLastStep && m_timeStepper->keepGoing()) {
      const int maxSimDepth = m_amr->getMaxSimulationDepth();

      // Check if we should regrid. This can be due to regular intervals, or the TimeStepper can call for it.
      const bool canRegrid         = maxSimDepth > 0 && m_regridInterval > 0;
      const bool regridStep        = canRegrid && m_timeStep % m_regridInterval == 0;
      const bool regridTimeStepper = m_timeStepper->needToRegrid();
      if (canRegrid && (regridStep || regridTimeStepper)) {
        if (!isFirstStep) {

          // Regrid all levels, but restrict the addition to one at a time. As always, new grids on level l are
          // generated through tags on levels (l-1); This means that if we refine, we can only add one level at a time.
          const int lmin = 0;
          const int lmax = m_amr->getFinestLevel() + 1;

          if (m_writeRegridFiles) {
            this->writePreRegridFile();
          }

          this->regrid(lmin, lmax, false);

          // Write a grid report, displaying information about the new grids. Can also write
          // a regrid file if necessary.
          if (m_verbosity > 0) {
            this->gridReport();
          }
          if (m_writeRegridFiles) {
            this->writePostRegridFile();
          }
        }
      }

      // Compute a time step for the TimeStepper::advance(...) method.
      if (!isFirstStep) {
        m_dt = m_timeStepper->computeDt();
      }
      else { // In this case we already had one.
        isFirstStep = false;
      }

      // Abort if the time step became too small.
      if (m_dt < abortThreshold * initDt) {
        m_timeStep++;

        if (m_writeMemory) {
          this->writeMemoryUsage();
        }
        if (m_writeLoads) {
          this->writeComputationalLoads();
        }
        this->writeCrashFile();

        if (!m_runLog.isNull()) {
          m_runLog->segmentEnd("aborted", m_timeStep, m_time, "the time step became too small");
        }

        MayDay::Error("Driver::run(Real, Real, int) - the time step became too small.");
      }

      // Adjust time step to conform with the specified output intervals
      bool writePltFile = false;

      if (m_outputDt > 0.0) {
        const int k = std::floor(m_time / m_outputDt);

        Real nextOutputTime = (k + 1) * m_outputDt;

        const Real thresh = 1.E-10 * m_outputDt;

        // Weird, but can happen due to flooring when m_time is an integer multiple of m_outputDt
        if (std::abs(m_time - nextOutputTime) < thresh) {
          nextOutputTime += m_outputDt;
        }

        // Adjust dt so that we land on the next output interval
        if ((m_time + m_dt) >= nextOutputTime) {
          m_dt = nextOutputTime - m_time;
        }

        // Write plot file if we're landing on the next output time.
        if (std::abs((m_time + m_dt) - nextOutputTime) <= thresh) {
          writePltFile = true;
        }
      }

      // Adjust last time step -- it can be smaller than the one we computed because we want to
      // end the simulation at a_endTime.
      if (m_time + m_dt > a_endTime) {
        m_dt = a_endTime - m_time;

        isLastStep = true;
      }

      // Time stepper advances solutions. Note that the time stepper can choose to use a time step different
      // from the one we computed (because some time-steppers use adaptive time-stepping).
      m_wallClockOne      = Timer::wallClock();
      const Real actualDt = m_timeStepper->advance(m_dt);
      m_wallClockTwo      = Timer::wallClock();

      // Synchronize times
      m_dt = actualDt;
      m_time += actualDt;
      m_timeStep += 1;
      m_timeStepper->synchronizeSolverTimes(m_timeStep, m_time, m_dt);

      // Check if this was the last step.
      if (std::abs(m_time - a_endTime) < m_dt * 1.E-5) {
        isLastStep = true;
      }
      if (m_timeStep == m_maxSteps) {
        isLastStep = true;
      }

      // Graceful stop requested by TimeStepper (e.g. space-charge threshold exceeded)
      if (!m_timeStepper->keepGoing()) {
        isLastStep = true;
      }

      // Print step report
      if (m_verbosity > 0) {
        this->stepReport(a_startTime, a_endTime, a_maxSteps);
      }

#ifdef CH_USE_HDF5
      // Write plot files, memory files, loads, checkpoint etc.
      if (m_plotInterval > 0 || m_outputDt > 0.0) {

        // Aux data
        if (m_writeMemory) {
          this->writeMemoryUsage();
        }
        if (m_writeLoads) {
          this->writeComputationalLoads();
        }

        // Check if we should output this time step anyways.
        if (m_outputDt <= 0.0) {
          writePltFile = (m_timeStep % m_plotInterval == 0) || isLastStep == true;
        }

        if (writePltFile) {
          if (m_verbosity > 2) {
            pout() << "Driver::run -- Writing plot file" << endl;
          }

          // Write plot file.
          this->writePlotFile();
        }
      }

      // Write checkpoint file
      if (m_checkpointInterval > 0) {
        if (m_timeStep % m_checkpointInterval == 0 || isLastStep == true) {
          if (m_verbosity > 2) {
            pout() << "Driver::run -- Writing checkpoint file" << endl;
          }
          this->writeCheckpointFile();
        }
      }
#endif

      // Diagnostics on their own schedule never change the time step: a row is written at the first step that reaches
      // or passes each multiple of diagnostics_dt.
      if (this->diagnosticsScheduled()) {
        bool due = false;

        if (m_diagnosticsDt > 0.0) {
          const Real tolerance = 1.E-10 * m_diagnosticsDt;

          due = std::floor((m_time + tolerance) / m_diagnosticsDt) >
                std::floor((m_diagnosticsLastTime + tolerance) / m_diagnosticsDt);
        }
        else {
          due = (m_timeStep % m_diagnosticsInterval == 0);
        }

        if (due) {
          this->writeDiagnosticsRow();

          m_diagnosticsLastTime = m_time;
        }
      }

      // Read the case again. Some parameters are allowed to change during runtime.
      const bool caseChanged = this->rereadCase();

      this->parseRuntimeOptions();
      m_amr->parseRuntimeOptions();
      m_timeStepper->parseRuntimeOptions();
      if (!m_cellTagger.isNull()) {
        m_cellTagger->parseRuntimeOptions();
      }

      if (caseChanged) {
        this->recordParameterChanges();
      }

      // No temporary may be held from one time step to the next. Checked at the end of the step, so that the regrid,
      // the time step computation, the advance and the output of the step are all covered.
      m_amr->assertScratchReturned();
    }
  }

  // Why the segment ended: no steps were allowed, the time stepper stopped it, the stop time was reached, or else a
  // maximum number of steps, which may have been lowered while running.
  std::string reason = "max_steps";

  if (a_maxSteps > 0 && !m_timeStepper->keepGoing()) {
    reason = "time_stepper";
  }
  else if (a_maxSteps > 0 && m_time >= a_endTime - std::abs(m_dt) * 1.E-5) {
    reason = "stop_time";
  }

  if (!m_runLog.isNull()) {
    m_runLog->segmentEnd(reason, m_timeStep, m_time, "");
  }

  if (m_verbosity > 0) {
    pout() << "==================================" << endl;
    pout() << "Driver::run -- ending run  " << endl;
    pout() << "==================================" << endl;

    MemoryReport::getMaxMinMemoryUsage();

    // Chombo tracks the largest message it actually posted, but nothing ever printed it. Report it
    // alongside the memory usage: it is the only way to tell whether a run comes anywhere near
    // CH_MAX_MPI_MESSAGE_SIZE, above which a single peer's message is split across several MPI
    // requests. A max send or receive size equal to the limit means that splitting has occurred.
    reportMPIStats();
  }
}

void
Driver::setupAndRun()
{
  CH_TIME("Driver::setupAndRun(std::string)");
  if (m_verbosity > 0) {
    pout() << "Driver::setupAndRun(std::string)" << endl;
  }

  // TLDR: Call setup(...), which will select among the various setup functions.

  char suffix[32];
  snprintf(suffix, sizeof(suffix), ".check%07d.%dd.hdf5", m_restartStep, SpaceDim);
  const std::string restartFile = m_outputDirectory + "/chk/" + m_outputFileNames + suffix;

  this->setup(dischargeInputFile, m_initialRegrids, m_restart, restartFile);

  // Every class has read its block by now, so a block that nothing read is a mistake in the case. Generating only the
  // geometry builds no time stepper, so its blocks are unread and its variables unpublished, and neither is checked.
  if (dischargeCase != nullptr && !m_geometryOnly) {
    dischargeCase->checkUnread();
  }

  // The expressions of the derived variables can be checked once every class publishes its variables.
  if (!(m_derived.isNull()) && !m_geometryOnly) {
    m_derived->check(this->publishedVariables());

    this->checkDiagnostics();
  }

  // A check ends here: every class has read its block and the expressions are checked.
  if (dischargeCheckOnly) {
    if (procID() == 0) {
      std::cout << dischargeInputFile << ": the case is valid" << std::endl;
    }

    return;
  }

  this->writeParameters();

  // Run the simulation.
  if (!m_geometryOnly) {
    this->run(m_startTime, m_stopTime, m_maxSteps);
  }
  else {
    if (!m_runLog.isNull()) {
      m_runLog->segmentEnd("geometry_only", m_timeStep, m_time, "");
    }
  }
}

bool
Driver::rereadCase()
{
  CH_TIME("Driver::rereadCase()");
  if (m_verbosity > 5) {
    pout() << "Driver::rereadCase()" << endl;
  }

  // Case broadcasts the case from rank 0, and keeps the previous settings if the file cannot be read or parsed.
  return (dischargeCase != nullptr) && dischargeCase->reread();
}

void
Driver::writeParameters()
{
  CH_TIME("Driver::writeParameters()");
  if (m_verbosity > 5) {
    pout() << "Driver::writeParameters()" << endl;
  }

  if (dischargeCase == nullptr || m_runLog.isNull()) {
    return;
  }

  m_parameters = dischargeCase->parameters();

  const std::string file = "parameters." + std::to_string(m_runLog->getSegment()) + ".json";

  if (procID() == 0) {
    std::ofstream stream(m_outputDirectory + "/" + file);

    stream << m_parameters.dump(2) << '\n';

    if (!stream) {
      MayDay::Warning(("Driver::writeParameters - could not write '" + m_outputDirectory + "/" + file + "'").c_str());
    }
  }

  if (m_parentParameters.is_null()) {
    m_runLog->parameters(file, Case::Json(nullptr));
  }
  else {
    const Case::Json changes = RunLog::changes(m_parentParameters, m_parameters);

    m_runLog->parameters(file, changes);

    if (!(changes.empty())) {
      pout() << "Driver::writeParameters - parameters that differ from the restart checkpoint:" << endl;

      for (const auto& [pointer, change] : changes.items()) {
        pout() << "  " << pointer << ": " << change["from"].dump() << " -> " << change["to"].dump() << endl;
      }
    }
  }
}

void
Driver::recordParameterChanges()
{
  CH_TIME("Driver::recordParameterChanges()");
  if (m_verbosity > 5) {
    pout() << "Driver::recordParameterChanges()" << endl;
  }

  if (dischargeCase == nullptr || m_runLog.isNull()) {
    return;
  }

  // Only the options that may be changed while running take the new values. The others keep the values the run
  // reads, and the classes report that their changes have no effect.
  const Case::Json parameters = dischargeCase->parameters();
  const Case::Json changes    = RunLog::changes(m_parameters, parameters);
  const Case::Json current    = parameters.flatten();

  Case::Json applied   = Case::Json::object();
  Case::Json flattened = m_parameters.flatten();

  for (const auto& [pointer, change] : changes.items()) {
    if (dischargeCase->isRuntime(pointer)) {
      applied[pointer] = change;

      if (current.contains(pointer)) {
        flattened[pointer] = current[pointer];
      }
      else {
        flattened.erase(pointer);
      }
    }
  }

  if (!(applied.empty())) {
    m_runLog->parametersChanged(m_timeStep, m_time, applied);

    m_parameters = flattened.unflatten();
  }
}

void
Driver::setComputationalGeometry(const RefCountedPtr<ComputationalGeometry>& a_computationalGeometry)
{
  CH_TIME("Driver::setComputationalGeometry(RefCountedPtr<ComputationalGeometry>");
  if (m_verbosity > 5) {
    pout() << "Driver::setComputationalGeometry(RefCountedPtr<ComputationalGeometry>)" << endl;
  }

  CH_assert(!a_computationalGeometry.isNull());

  m_computationalGeometry = a_computationalGeometry;
  m_multifluidIndexSpace  = a_computationalGeometry->getMfIndexSpace();
}

void
Driver::setTimeStepper(const RefCountedPtr<TimeStepper>& a_timeStepper)
{
  CH_TIME("Driver::setTimeStepper(RefCountedPtr<TimeStepper>)");
  if (m_verbosity > 5) {
    pout() << "Driver::setTimeStepper(RefCountedPtr<TimeStepper>)" << endl;
  }

  CH_assert(!a_timeStepper.isNull());

  m_timeStepper = a_timeStepper;
}

void
Driver::setCellTagger(const RefCountedPtr<CellTagger>& a_cellTagger)
{
  CH_TIME("Driver::setCellTagger(RefCountedPtr<CellTagger>)");
  if (m_verbosity > 5) {
    pout() << "Driver::setCellTagger(RefCountedPtr<CellTagger>)" << endl;
  }

  m_cellTagger = a_cellTagger;

  if (!a_cellTagger.isNull()) {
    m_cellTagger->parseOptions();
  }
}

const Options&
Driver::options()
{
  static const Options
    table = Options("driver", "Time stepping, output and regrids")
              .add(&Driver::m_verbosity,
                   "verbosity",
                   "How much the Driver writes to pout. 0 or less writes nothing, 1 adds a report of the grids and of "
                   "every time step, and higher values trace the Driver's work in more detail")
              .defaultValue(2)
              .runtime()
              .add(&Driver::m_profile,
                   "profile",
                   "Write the time spent in each part of every regrid, plot file and checkpoint file to pout")
              .defaultValue(false)
              .advanced()
              .add<std::string>(
                "geometry_generation",
                "The cut-cell geometry generator: 'polyhedral' (polyhedral cut cells; needed in RZ, for "
                "a cell spacing that differs between directions, and for simulation levels finer than "
                "mesh.max_eb_depth), 'chombo-discharge' (Chombo's moments, generated in parallel), or "
                "'chombo' (Chombo's own serial generator, for testing)")
              .defaultValue(std::string("polyhedral"))
              .choices({"chombo-discharge", "chombo", "polyhedral"})
              .add<int>(
                "geometry_scan_level",
                "Level where the geometry generator starts looking for cut cells: 0 is the coarsest AMR level, "
                "a positive value a finer AMR level (at most mesh.max_eb_depth), and a negative value that many "
                "coarsenings of the coarsest level. Starting coarser can speed up large domains. Not used by "
                "the 'chombo' generator")
              .defaultValue(0)
              .advanced()
              .add(&Driver::m_ebisMemoryLoadBalance,
                   "ebis_memory_load_balance",
                   "With the 'chombo' generator, balance the geometry generation by memory instead of by cell count. "
                   "Ignored by the other generators")
              .defaultValue(false)
              .advanced()
              .add(&Driver::m_outputDt,
                   "output_dt",
                   "Simulation time between plot files. When positive, plot files are written at every multiple of "
                   "it, the time step is shortened to land there, and plot_interval is not used. Zero or less writes "
                   "plot files by step count")
              .defaultValue(-1.0)
              .unit("s")
              .runtime()
              .add(&Driver::m_plotInterval,
                   "plot_interval",
                   "Steps between plot files; the last step always writes one. Zero or less writes no plot files, "
                   "unless output_dt is positive")
              .defaultValue(50)
              .runtime()
              .add(&Driver::m_diagnosticsDt,
                   "diagnostics_dt",
                   "Simulation time between rows of the diagnostics file. When positive, a row is written at the "
                   "first step that reaches or passes each multiple of it; the time step is not changed, and "
                   "diagnostics_interval is not used")
              .defaultValue(-1.0)
              .unit("s")
              .runtime()
              .add(&Driver::m_diagnosticsInterval,
                   "diagnostics_interval",
                   "Steps between rows of the diagnostics file, when diagnostics_dt is not positive: 1 writes a row "
                   "every step. Zero or less writes a row with each plot file")
              .defaultValue(0)
              .runtime()
              .add(&Driver::m_checkpointInterval,
                   "checkpoint_interval",
                   "Steps between checkpoint files; the last step always writes one. Zero or less writes none, and "
                   "with polyhedral geometry no graph file either")
              .defaultValue(500)
              .runtime()
              .add(&Driver::m_regridInterval,
                   "regrid_interval",
                   "Steps between regrids. Zero or less never regrids. Has no effect when mesh.max_sim_depth is 0, "
                   "and without a cell tagger a regrid only follows changes of the geometric refinement")
              .defaultValue(2)
              .runtime()
              .add(&Driver::m_writeRegridFiles,
                   "write_regrid_files",
                   "Write a plot file just before and just after every regrid, into regrid/. For debugging regrids")
              .defaultValue(false)
              .runtime()
              .advanced()
              .add(&Driver::m_writeRestartFiles,
                   "write_restart_files",
                   "Write a plot file right after a restart has read its checkpoint, into restart/")
              .defaultValue(false)
              .runtime()
              .advanced()
              .add(&Driver::m_initialRegrids,
                   "initial_regrids",
                   "Regrids done before the first time step, on a fresh run and on a restart. On a fresh run the "
                   "initial data is set again on the new grids, so the cell tagger can refine the initial data")
              .defaultValue(0)
              .minimum(0)
              .add(&Driver::m_doInitLoadBalancing,
                   "do_init_load_balance",
                   "On a fresh run, load balance the grids with the time stepper's loads once the initial data is "
                   "set, before the first step")
              .defaultValue(false)
              .add(&Driver::m_startTime,
                   "start_time",
                   "Simulation time at the start of a fresh run. A restart uses the time in the checkpoint file")
              .defaultValue(0.0)
              .unit("s")
              .add(&Driver::m_stopTime,
                   "stop_time",
                   "Simulation time at which the run stops; the last step is shortened to end there. The run stops at "
                   "whichever of stop_time and max_steps comes first")
              .defaultValue(1.0)
              .unit("s")
              .runtime()
              .add(&Driver::m_maxSteps,
                   "max_steps",
                   "Step number at which the run stops, counted from the start of the simulation, so a restart from "
                   "step N takes max_steps - N more steps. 0 sets up, writes the initial output and stops")
              .defaultValue(100)
              .minimum(0)
              .runtime()
              .add(&Driver::m_geometryOnly,
                   "geometry_only",
                   "Build the geometry and the grids it refines, write them to a plot file in geo/ and stop, without "
                   "setting up the time stepper")
              .defaultValue(false)
              .add(&Driver::m_writeMemory,
                   "write_memory",
                   "Write the peak and unfreed memory of every rank to mpi/memory/ at every step. Needs a build with "
                   "memory tracking, and plot files switched on")
              .defaultValue(false)
              .runtime()
              .advanced()
              .add(&Driver::m_writeLoads,
                   "write_loads",
                   "Write the computational load of every rank to mpi/loads/ at every step. Needs plot files switched "
                   "on")
              .defaultValue(false)
              .runtime()
              .advanced()
              .add(&Driver::m_outputDirectory,
                   "output_directory",
                   "Directory of the plot files, checkpoint files, run log and other output. Created if it does not "
                   "exist")
              .defaultValue(std::string("./"))
              .add(&Driver::m_outputFileNames,
                   "output_names",
                   "Stem of the output file names, as in <stem>.step0000010.2d.hdf5. A restart reads "
                   "chk/<stem>.check<step>.<dim>d.hdf5")
              .defaultValue(std::string("simulation"))
              .add(&Driver::m_maxPlotLevel,
                   "max_plot_depth",
                   "Finest level written to plot files; negative writes every level. Lowering it makes plot files "
                   "smaller")
              .defaultValue(-1)
              .runtime()
              .add(&Driver::m_numPlotGhost,
                   "num_plot_ghost",
                   "Ghost cells around every box in plot files. 0 makes the files smaller; visualization tools use "
                   "the ghost cells to render smoothly across boxes")
              .defaultValue(1)
              .minimum(0)
              .runtime()
              .add<std::vector<std::string>>("plt_vars",
                                             "Driver variables written to plot files: 'tags' (cells tagged for "
                                             "refinement), 'mpi_rank' (rank owning each box), 'levelset' (the "
                                             "level-set function of the geometry) and 'loads' (computational load of "
                                             "each box). An empty list writes none")
              .defaultValue(std::vector<std::string>{"levelset"})
              .choices({"tags", "mpi_rank", "levelset", "loads"})
              .runtime()
              .add(&Driver::m_restartStep,
                   "restart",
                   "Step of the checkpoint file to restart from; 0 or less starts a fresh run")
              .defaultValue(0)
              .add(&Driver::m_superseded,
                   "superseded",
                   "What a run does with output files of earlier runs whose step is later than its own start step: "
                   "'move' them to superseded/segment_<s>/, 'keep' them in place, where they may be overwritten, or "
                   "'delete' them")
              .defaultValue(std::string("move"))
              .choices({"move", "keep", "delete"})
              .add(&Driver::m_allowCoarsening,
                   "allow_coarsening",
                   "If true, the geometric refinement (refine_electrodes, refine_dielectrics, refine_angles) is kept "
                   "only up to the finest level the cell tagger tags, so levels are removed when the tagger no longer "
                   "asks for them. If false, the geometric refinement is always kept")
              .defaultValue(true)
              .atRegrid()
              .add<int>("grow_geo_tags",
                        "Cells by which the geometric refinement tags are grown, so that refined regions extend this "
                        "far from the surface")
              .defaultValue(2)
              .minimum(0)
              .atRegrid()
              .add<Real>(
                "refine_angles",
                "Refine cut cells whose normal differs by more than this angle from that of a nearby cut "
                "cell, i.e. refine curved surfaces. 180 or more refines none by curvature. Where the polyhedral "
                "geometry is resolved is geometry.refine_angles")
              .defaultValue(30.0)
              .minimum(0.0)
              .unit("degree")
              .atRegrid()
              .add<int>("refine_electrodes",
                        "Level to which every electrode surface is refined. 0 refines none, and a negative value "
                        "refines to mesh.max_eb_depth")
              .defaultValue(0)
              .atRegrid()
              .add<int>("refine_dielectrics",
                        "Level to which every dielectric surface is refined. 0 refines none, and a negative value "
                        "refines to mesh.max_eb_depth")
              .defaultValue(0)
              .atRegrid()
              .add(&Driver::m_useProbLo,
                   "use_prob_lo",
                   "Write the lower corner of the domain to the plot files, so that visualization tools show the "
                   "domain at its true position. Without it the domain is drawn with its lower corner at the origin")
              .defaultValue(false)
              .advanced();

  return table;
}

void
Driver::parseOptions()
{
  CH_TIME("Driver::parseOptions()");

  m_caseBlock = Case::active().block("driver", Driver::options(), "Driver");

  Driver::options().read(*this, m_caseBlock, "driver");

  DischargeIO::setUseProbLo(m_useProbLo);

  if (m_verbosity > 5) {
    pout() << "Driver::parseOptions()" << endl;
  }

  m_restart = (m_restartStep > 0) ? true : false;

  // Stuff that's a little too verbose to include here directly.
  this->parsePlotVariables();
  this->parseGeometryGeneration();
  this->parseGeometryRefinement();
  this->parseIrregTagGrowth();

  // Derived variables, which are evaluated for each plot file.
  if (Case::active().has("derived")) {
    Case::active().markRead("derived");

    m_derived = RefCountedPtr<DerivedVariables>(
      new DerivedVariables(Case::active().value("derived"), BuildContext::makeOperators(Case::active().json())));
  }

  this->parseDiagnostics();
}

const Options&
Driver::diagnosticOptions()
{
  static const Options table = Options("diagnostic",
                                       "A column of the diagnostics file: an integral over the gas volume or the "
                                       "embedded boundary (integrand and over), or a value")
                                 .add<std::string>("integrand", "Scalar expression to integrate")
                                 .optional()
                                 .add<std::string>("over", "Domain of integration")
                                 .choices({"volume", "surface"})
                                 .optional()
                                 .add<std::string>("surface_group",
                                                   "Surface group of geometry.domain that a surface integral is "
                                                   "restricted to. Without it, the whole embedded boundary")
                                 .optional()
                                 .add<std::string>("value",
                                                   "Expression evaluated once per row, instead of an integral: "
                                                   "the reductions max_all, min_all, argmax and argmin of variables, "
                                                   "the time t, and the constants and parameters. A vector is "
                                                   "written as one column per component")
                                 .optional();

  return table;
}

void
Driver::parseDiagnostics()
{
  CH_TIME("Driver::parseDiagnostics");

  m_diagnosticNames.clear();
  m_diagnosticOver.clear();
  m_diagnosticGroups.clear();

  if (!(Case::active().has("diagnostics"))) {
    return;
  }

  Case::active().markRead("diagnostics");

  const Case::Json& diagnostics = Case::active().value("diagnostics");

  if (!(diagnostics.is_object())) {
    MayDay::Error("Driver::parseDiagnostics - diagnostics must be an object of named diagnostics");
  }

  if (m_derived.isNull()) {
    m_derived = RefCountedPtr<DerivedVariables>(
      new DerivedVariables(Case::Json::object(), BuildContext::makeOperators(Case::active().json())));
  }

  for (const auto& [name, value] : diagnostics.items()) {
    const std::string path  = "diagnostics." + name;
    const Case::Json  block = Case::active().block(path, Driver::diagnosticOptions(), "diagnostic");

    if (!(OperatorTable::isValidName(name))) {
      MayDay::Error(("Driver::parseDiagnostics - " + path +
                     ": not a valid name: use letters, digits and _, not starting with a digit")
                      .c_str());
    }

    const bool isValue    = block.contains("value");
    const bool isIntegral = block.contains("integrand") || block.contains("over");

    if (isValue == isIntegral) {
      MayDay::Error(("Driver::parseDiagnostics - " + path + ": give either value, or integrand and over").c_str());
    }

    if (isValue) {
      if (block.contains("surface_group")) {
        MayDay::Error(("Driver::parseDiagnostics - " + path + ": surface_group belongs to a surface integral").c_str());
      }

      m_diagnosticNames.emplace_back(name);
      m_diagnosticOver.emplace_back("");
      m_diagnosticGroups.emplace_back("");

      m_derived->addValue(path, Driver::diagnosticOptions().value<std::string>(block, "value"));

      continue;
    }

    if (!(block.contains("integrand")) || !(block.contains("over"))) {
      MayDay::Error(("Driver::parseDiagnostics - " + path + ": an integral needs both integrand and over").c_str());
    }

    const std::string over = Driver::diagnosticOptions().value<std::string>(block, "over");

    if (block.contains("surface_group") && over != "surface") {
      MayDay::Error(("Driver::parseDiagnostics - " + path + ": surface_group needs over = surface").c_str());
    }

    m_diagnosticNames.emplace_back(name);
    m_diagnosticOver.emplace_back(over);
    m_diagnosticGroups.emplace_back(block.contains("surface_group") ? block.at("surface_group").get<std::string>()
                                                                    : std::string());

    m_derived->addHidden(path, Driver::diagnosticOptions().value<std::string>(block, "integrand"));
  }
}

void
Driver::checkDiagnostics() const
{
  CH_TIME("Driver::checkDiagnostics");

  for (int i = 0; i < static_cast<int>(m_diagnosticNames.size()); i++) {
    const std::string path = "diagnostics." + m_diagnosticNames[i];

    if (!(m_diagnosticOver[i].empty()) && !(m_derived->isScalar(path))) {
      MayDay::Error(("Driver::checkDiagnostics - the integrand of " + path + " is not a scalar").c_str());
    }

    if (!(m_diagnosticGroups[i].empty())) {
      const std::vector<std::string>& groups = m_computationalGeometry->getSurfaceGroups();

      if (std::find(groups.begin(), groups.end(), m_diagnosticGroups[i]) == groups.end()) {
        MayDay::Error(("Driver::checkDiagnostics - " + path + ": '" + m_diagnosticGroups[i] +
                       "' is not a surface group of geometry.domain")
                        .c_str());
      }
    }
  }
}

bool
Driver::diagnosticsScheduled() const noexcept
{
  return !(m_diagnosticNames.empty()) && (m_diagnosticsDt > 0.0 || m_diagnosticsInterval > 0);
}

void
Driver::writeDiagnosticsRow()
{
  CH_TIME("Driver::writeDiagnosticsRow");
  if (m_verbosity > 2) {
    pout() << "Driver::writeDiagnosticsRow" << endl;
  }

  // The plot-time data that published variables read. The post-plot hooks are not called: they write particle files.
  m_timeStepper->prePlot();
  if (!(m_cellTagger.isNull())) {
    m_cellTagger->prePlot();
  }

  m_derived->evaluate(this->publishedVariables(), m_amr, m_realm, m_time);

  this->writeDiagnostics();

  m_derived->clear();
}

void
Driver::writeDiagnostics()
{
  CH_TIME("Driver::writeDiagnostics");

  if (m_diagnosticNames.empty()) {
    return;
  }

  const RealVect probLo = m_amr->getProbLo();
  const AMRMask& mask   = m_amr->getValidCells(m_realm);

  std::vector<std::string> columns;
  std::vector<Real>        row;

  for (int i = 0; i < static_cast<int>(m_diagnosticNames.size()); i++) {
    const std::string& name = m_diagnosticNames[i];
    const std::string  path = "diagnostics." + name;

    // A value is written as it is, a vector as one column per component.
    if (m_diagnosticOver[i].empty()) {
      const std::vector<Real>& value = *(m_derived->value(path));

      if (m_derived->isVector(path)) {
        const std::vector<std::string> components = VariableTable::vectorComponents();

        for (int dir = 0; dir < SpaceDim; dir++) {
          columns.emplace_back(name + "." + components[dir]);
          row.emplace_back(value[dir]);
        }
      }
      else {
        columns.emplace_back(name);
        row.emplace_back(value[0]);
      }

      continue;
    }

    const EBAMRCellData& integrand = *(m_derived->data(path));

    const bool surface = (m_diagnosticOver[i] == "surface");

    const std::vector<std::string>& groups = m_computationalGeometry->getSurfaceGroups();

    const int group = m_diagnosticGroups[i].empty()
                        ? -1
                        : static_cast<int>(std::find(groups.begin(), groups.end(), m_diagnosticGroups[i]) -
                                           groups.begin());

    Real integral = 0.0;

    for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
      const DisjointBoxLayout& dbl  = m_amr->getGrids(m_realm)[lvl];
      const DataIterator&      dit  = dbl.dataIterator();
      const int                nbox = dit.size();
      const RealVect           dx   = m_amr->getDx()[lvl];

      // Partial sums per box, added in box order so that the result does not depend on the threads.
      std::vector<Real> partial(nbox, 0.0);

#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        // The integrand holds one value per cell, also in cells with several volumes, so it is read from the regular
        // data.
        const EBCellFAB&     integrandBox = (*integrand[lvl])[din];
        const FArrayBox&     values       = integrandBox.getFArrayBox();
        const EBISBox&       ebisbox      = integrandBox.getEBISBox();
        const BaseFab<bool>& isValid      = (*mask[lvl])[din];

        Real sum = 0.0;

        for (BoxIterator bit(dbl[din]); bit.ok(); ++bit) {
          const IntVect iv = bit();

          if (!isValid(iv) || ebisbox.isCovered(iv) || (surface && !(ebisbox.isIrregular(iv)))) {
            continue;
          }

          const Vector<VolIndex> vofs = ebisbox.getVoFs(iv);

          for (int ivof = 0; ivof < vofs.size(); ivof++) {
            const VolIndex& vof = vofs[ivof];

            if (surface) {
              if (group >= 0) {
                const RealVect point = probLo + (RealVect(iv) + 0.5 * RealVect::Unit + ebisbox.bndryCentroid(vof)) * dx;

                if (m_computationalGeometry->getSurfaceGroup(point) != group) {
                  continue;
                }
              }

              sum += values(iv, 0) * Measure::ebArea(ebisbox.bndryArea(vof), iv, dx, probLo);
            }
            else {
              sum += values(iv, 0) * ebisbox.volFrac(vof) * Measure::cellVolume(iv, dx, probLo);
            }
          }
        }

        partial[mybox] = sum;
      }

      for (const Real sum : partial) {
        integral += sum;
      }
    }

    columns.emplace_back(name);
    row.emplace_back(ParallelOps::sum(integral));
  }

  if (procID() == 0) {
    const std::string file = m_outputDirectory + "/diagnostics.csv";

    std::string header = "step,time";

    for (const auto& column : columns) {
      header += "," + column;
    }

    if (!m_diagnosticsFileReady) {
      this->startDiagnosticsFile(file, header);
    }

    std::ofstream stream(file, std::ios::app);

    if (!(stream.good())) {
      MayDay::Warning(("Driver::writeDiagnostics - could not write '" + file + "'").c_str());
    }
    else {
      stream.precision(17);

      stream << m_timeStep << "," << m_time;

      for (const Real value : row) {
        stream << "," << value;
      }

      stream << "\n";
    }
  }

  m_diagnosticsFileReady = true;
}

void
Driver::startDiagnosticsFile(const std::string& a_file, const std::string& a_header) const
{
  CH_TIME("Driver::startDiagnosticsFile");

  // The rows of the file that a restart keeps: those up to the restart step, if the columns did not change.
  std::vector<std::string> kept;

  if (m_restart && std::filesystem::exists(a_file)) {
    std::ifstream            input(a_file);
    std::string              line;
    std::vector<std::string> rows;
    std::string              oldHeader;

    std::getline(input, oldHeader);

    while (std::getline(input, line)) {
      if (!(line.empty())) {
        rows.emplace_back(line);
      }
    }

    input.close();

    const auto stepOf = [](const std::string& a_row) -> long {
      return std::stol(a_row.substr(0, a_row.find(',')));
    };

    if (oldHeader == a_header) {
      for (const auto& row : rows) {
        if (stepOf(row) <= m_restartStep) {
          kept.emplace_back(row);
        }
      }
    }
    else {
      const long        lastStep = rows.empty() ? m_restartStep : stepOf(rows.back());
      const std::string renamed  = m_outputDirectory + "/diagnostics.to_step_" + std::to_string(lastStep) + ".csv";

      std::error_code error;

      std::filesystem::rename(a_file, renamed, error);

      if (error) {
        MayDay::Warning(("Driver::startDiagnosticsFile - could not rename '" + a_file + "'").c_str());
      }
      else {
        pout() << "Driver::startDiagnosticsFile - the diagnostics changed; the old file is now '" << renamed << "'"
               << endl;
      }
    }
  }

  std::ofstream output(a_file, std::ios::trunc);

  if (!(output.good())) {
    MayDay::Warning(("Driver::startDiagnosticsFile - could not write '" + a_file + "'").c_str());

    return;
  }

  output << a_header << "\n";

  for (const auto& row : kept) {
    output << row << "\n";
  }
}

VariableTable
Driver::publishedVariables() const
{
  CH_TIME("Driver::publishedVariables()");

  VariableTable table;

  table.append(m_timeStepper->variables(), "stepper");

  if (!(m_cellTagger.isNull())) {
    table.append(m_cellTagger->variables(), "tagger");
  }

  table.append(this->variables(), "driver");

  return table;
}

void
Driver::parseRuntimeOptions()
{
  CH_TIME("Driver::parseRuntimeOptions()");

  Case::Json block = Case::active().block("driver", Driver::options(), "Driver");

  Driver::options().readRuntime(*this, block, m_caseBlock, "driver");

  DischargeIO::setUseProbLo(m_useProbLo);

  m_caseBlock = block;

  if (m_verbosity > 5) {
    pout() << "Driver::parseRuntimeOptions()" << endl;
  }

  this->parseGeometryRefinement();
  this->parsePlotVariables();
  this->parseIrregTagGrowth();
}

void
Driver::parsePlotVariables()
{
  CH_TIME("Driver::parsePlotVariables()");
  if (m_verbosity > 5) {
    pout() << "Driver::parsePlotVariables()" << endl;
  }

  // False by default.
  m_plotTags     = false;
  m_plotRanks    = false;
  m_plotLevelset = false;
  m_plotLoads    = false;

  // Check input script to see which variables to include in plot files.
  const std::vector<std::string> str = Driver::options().value<std::vector<std::string>>(m_caseBlock, "plt_vars");

  for (const auto& var : str) {
    if (var == "tags") {
      m_plotTags = true;
    }
    else if (var == "mpi_rank") {
      m_plotRanks = true;
    }
    else if (var == "levelset") {
      m_plotLevelset = true;
    }
    else if (var == "loads") {
      m_plotLoads = true;
    }
  }
}

void
Driver::parseIrregTagGrowth()
{
  CH_TIME("Driver::parseIrregTagGrowth()");
  if (m_verbosity > 5) {
    pout() << "Driver::parseIrregTagGrowth()" << endl;
  }

  m_irregTagGrowth = std::max(0, Driver::options().value<int>(m_caseBlock, "grow_geo_tags"));
}

void
Driver::parseGeometryGeneration()
{
  CH_TIME("Driver::parseGeometryGeneration()");
  if (m_verbosity > 5) {
    pout() << "Driver::parseGeometryGeneration()" << endl;
  }

  m_geometryGeneration = Driver::options().value<std::string>(m_caseBlock, "geometry_generation");
  m_geoScanLevel       = Driver::options().value<int>(m_caseBlock, "geometry_scan_level");

  if (!(m_geometryGeneration == "chombo-discharge" || m_geometryGeneration == "chombo" ||
        m_geometryGeneration == "polyhedral")) {
    MayDay::Abort("Driver:parseGeometryGeneration - unsupported argument requested");
  }

#ifdef CD_RZ
  if (m_geometryGeneration != "polyhedral") {
    MayDay::Abort("Driver::parseGeometryGeneration - axisymmetric coordinates (DIM=RZ) require 'polyhedral'");
  }
#endif
}

void
Driver::parseGeometryRefinement()
{
  CH_TIME("Driver::parseGeometryRefinement()");
  if (m_verbosity > 5) {
    pout() << "Driver::parseGeometryRefinement()" << endl;
  }

  // This routine parses the default depth at which we refine EBs, and also the refinement angle. This is used for
  // setting up grids where only flags on the EB are involved.
  //
  const auto c1 = m_refineAngle;
  const auto c2 = m_conductorTagsDepth;
  const auto c3 = m_dielectricTagsDepth;

  m_refineAngle         = Driver::options().value<Real>(m_caseBlock, "refine_angles");
  m_conductorTagsDepth  = Driver::options().value<int>(m_caseBlock, "refine_electrodes");
  m_dielectricTagsDepth = Driver::options().value<int>(m_caseBlock, "refine_dielectrics");
  if (m_conductorTagsDepth < 0) {
    m_conductorTagsDepth = m_amr->getMaxEbDepth();
  }
  if (m_dielectricTagsDepth < 0) {
    m_dielectricTagsDepth = m_amr->getMaxEbDepth();
  }

  // We are also allowing geometry refinement criteria to change as simulations progress (i.e. m_timeStep > 0) where we
  // call this routine again. But we need something to tell us that we got new refinement criteria for geometric tags so
  // we can avoid regrid if they didn't change. This is my clunky way of doing that.
  if (m_timeStep >
      0) { // Simulation is already running, and we need to check if we need new geometric tags for regridding.
    if (c1 != m_refineAngle || c2 != m_conductorTagsDepth || c3 != m_dielectricTagsDepth) {
      m_needsNewGeometricTags = true;
    }

    // The polyhedral geometry is resolved where the depths read at setup refine, and nowhere else.
    if (m_geometryGeneration == "polyhedral" && (c2 != m_conductorTagsDepth || c3 != m_dielectricTagsDepth)) {
      MayDay::Warning("Driver::parseGeometryRefinement - Driver.refine_electrodes or Driver.refine_dielectrics changed "
                      "during the run; the polyhedral geometry stays resolved to the depths it was built with");
    }
  }
  else { // Fresh simulation -- we should have gotten geometric tags before entering regrid so we can set this to false.
    m_needsNewGeometricTags = false;
  }
}

void
Driver::createOutputDirectories()
{
  CH_TIME("Driver::createOutputDirectories()");
  if (m_verbosity > 5) {
    pout() << "Driver::createOutputDirectories()" << endl;
  }

  // TLDR: Master rank creates the output directories for everyone.
  if (procID() == 0) {
    int success;

    std::string cmd;

    cmd     = "mkdir -p " + m_outputDirectory;
    success = system(cmd.c_str());
    if (success != 0) {
      std::cout << "Driver::createOutputDirectories - master could not create directory" << endl;
    }

    cmd     = "mkdir -p " + m_outputDirectory + "/plt";
    success = system(cmd.c_str());
    if (success != 0) {
      std::cout << "Driver::createOutputDirectories - master could not create plot directory" << endl;
    }

    cmd     = "mkdir -p " + m_outputDirectory + "/geo";
    success = system(cmd.c_str());
    if (success != 0) {
      std::cout << "Driver::createOutputDirectories - master could not create geo directory" << endl;
    }

    cmd     = "mkdir -p " + m_outputDirectory + "/chk";
    success = system(cmd.c_str());
    if (success != 0) {
      std::cout << "Driver::createOutputDirectories - master could not create checkpoint directory" << endl;
    }

    cmd     = "mkdir -p " + m_outputDirectory + "/mpi";
    success = system(cmd.c_str());
    if (success != 0) {
      std::cout << "Driver::createOutputDirectories - master could not create mpi directory" << endl;
    }

    cmd     = "mkdir -p " + m_outputDirectory + "/mpi/memory";
    success = system(cmd.c_str());
    if (success != 0) {
      std::cout << "Driver::createOutputDirectories - master could not create mpi/memory directory" << endl;
    }

    cmd     = "mkdir -p " + m_outputDirectory + "/mpi/loads";
    success = system(cmd.c_str());
    if (success != 0) {
      std::cout << "Driver::createOutputDirectories - master could not create mpi/loads directory" << endl;
    }

    cmd     = "mkdir -p " + m_outputDirectory + "/regrid";
    success = system(cmd.c_str());
    if (success != 0) {
      std::cout << "Driver::createOutputDirectories - master could not create regrid directory" << endl;
    }

    cmd     = "mkdir -p " + m_outputDirectory + "/restart";
    success = system(cmd.c_str());
    if (success != 0) {
      std::cout << "Driver::createOutputDirectories - master could not create restart directory" << endl;
    }

    cmd     = "mkdir -p " + m_outputDirectory + "/crash";
    success = system(cmd.c_str());
    if (success != 0) {
      std::cout << "Driver::createOutputDirectories - master could not create crash directory" << endl;
    }
  }

  ParallelOps::barrier();
}

void
Driver::startRunSegment(const bool a_restart, const std::string& a_restartFile)
{
  CH_TIME("Driver::startRunSegment");
  if (m_verbosity > 5) {
    pout() << "Driver::startRunSegment" << endl;
  }

  // The first run segment of a launch takes the segment number that initialize() found when it set up the pout files,
  // unless it could not read the output directory there. Every later Driver of the same launch takes a new number, so
  // that no two run segments share one.
  const int segment = (dischargeRunSegment >= 0) ? dischargeRunSegment : RunLog::findNewSegment(m_outputDirectory);

  dischargeRunSegment = -1;

  m_runLog = RefCountedPtr<RunLog>(new RunLog(m_outputDirectory, segment));

  // The step, time and run segment of the checkpoint file a restart starts from. A checkpoint file written without a
  // run segment has an unknown parent.
  int  startStep     = -1;
  int  parentSegment = -1;
  Real startTime     = 0.0;

#ifdef CH_USE_HDF5
  if (a_restart) {

    // The restart file must exist and be an HDF5 file before anything is superseded. Rank 0 checks and broadcasts.
    int restartFileOk = 0;

    if (procID() == 0) {
      std::error_code error;

      if (std::filesystem::is_regular_file(a_restartFile, error) && H5Fis_hdf5(a_restartFile.c_str()) > 0) {
        restartFileOk = 1;
      }
    }

#ifdef CH_MPI
    MPI_Bcast(&restartFileOk, 1, MPI_INT, 0, Chombo_MPI::comm);
#endif

    if (restartFileOk == 0) {
      MayDay::Error(("Driver::startRunSegment - cannot open the restart file '" + a_restartFile + "'").c_str());
    }

    HDF5Handle     handle(a_restartFile, HDF5Handle::OPEN_RDONLY);
    HDF5HeaderData header;

    header.readFromFile(handle);

    // The parameter table of the run that wrote the checkpoint. A checkpoint written without one has none.
    const std::string parameters = DischargeIO::readH5Text(handle, parametersKey);

    handle.close();

    if (!(parameters.empty())) {
      m_parentParameters = Case::Json::parse(parameters, nullptr, false);

      if (m_parentParameters.is_discarded()) {
        MayDay::Warning("Driver::startRunSegment - the parameter table of the restart file cannot be parsed");

        m_parentParameters = Case::Json(nullptr);
      }
    }

    startStep = header.m_int["step"];
    startTime = header.m_real["time"];

    if (header.m_int.find(runSegmentKey) != header.m_int.end()) {
      parentSegment = header.m_int[runSegmentKey];
    }
  }
#endif

  m_runLog->segmentStart(m_inputFile,
                         a_restart,
                         parentSegment,
                         std::filesystem::path(a_restartFile).lexically_normal().string(),
                         startStep,
                         startTime);

  // Outputs of earlier segments with a time step beyond the one this segment starts from would otherwise be overwritten
  // one at a time, or left mixed with the outputs of this segment. A fresh start supersedes all of them. Generating
  // only the geometry writes no such outputs, and supersedes nothing. Rank 0 handles the files and broadcasts the
  // number of failures, so that all ranks stop together, before any output is written, if a file could not be handled.
  if (!m_geometryOnly) {
    const std::filesystem::path supersededDirectory = (std::filesystem::path(m_outputDirectory) / "superseded" /
                                                       ("segment_" + std::to_string(segment)))
                                                        .lexically_normal();

    int numFailures = 0;

    if (procID() == 0) {
      std::vector<std::string> handled;
      std::vector<std::string> failed;

      try {
        const std::vector<std::pair<std::string, std::string>> superseded = this->findSupersededOutputs(startStep);

        // The files to handle, each with its destination and whether it is copied rather than moved. A superseded
        // checkpoint file reads its polyhedral graph from a path relative to its own directory, so the graph goes to
        // the superseded checkpoint's directory too: copied on a restart, which reads the graph itself, and moved on a
        // fresh start, which writes a new one.
        std::vector<std::tuple<std::filesystem::path, std::filesystem::path, bool>> transfers;

        for (const auto& file : superseded) {
          transfers.emplace_back(std::filesystem::path(file.first), supersededDirectory / file.second, false);
        }

#ifdef CH_USE_HDF5
        if (m_superseded == "move") {
          std::vector<std::filesystem::path> graphs;

          for (const auto& file : superseded) {
            const std::filesystem::path source(file.first);

            if (source.parent_path().filename() == "chk") {
              const std::string graph = this->readGraphReference(source.string());

              if (!graph.empty()) {
                const std::filesystem::path relative = std::filesystem::path(graph).lexically_normal();

                // Only a graph in the checkpoint's own directory can be carried along under the same relative path.
                if (relative.has_parent_path() || relative.is_absolute()) {
                  MayDay::Warning(("Driver::startRunSegment - the superseded checkpoint file '" + file.first +
                                   "' reads its graph from '" + graph + "', which is not moved with it")
                                    .c_str());
                }
                else {
                  const std::filesystem::path graphSource = source.parent_path() / relative;

                  std::error_code error;

                  if (std::filesystem::exists(graphSource, error) &&
                      std::find(graphs.begin(), graphs.end(), graphSource) == graphs.end()) {
                    graphs.emplace_back(graphSource);

                    transfers.emplace_back(graphSource,
                                           supersededDirectory / std::filesystem::path(file.second).parent_path() /
                                             relative,
                                           a_restart);
                  }
                }
              }
            }
          }
        }
#endif

        if (m_superseded == "move") {

          // No destination may exist, and all destination directories must be creatable, before any file is moved.
          for (const auto& transfer : transfers) {
            const std::filesystem::path& destination = std::get<1>(transfer);

            std::error_code error;

            if (std::filesystem::exists(destination, error) || error) {
              failed.emplace_back(destination.string() + " (exists)");
            }
            else {
              std::filesystem::create_directories(destination.parent_path(), error);

              if (error) {
                failed.emplace_back(destination.parent_path().string() + " (" + error.message() + ")");
              }
            }
          }

          if (failed.empty()) {
            for (const auto& transfer : transfers) {
              const std::filesystem::path& source      = std::get<0>(transfer);
              const std::filesystem::path& destination = std::get<1>(transfer);
              const bool                   copyOnly    = std::get<2>(transfer);

              std::error_code error;

              bool done = false;

              if (!copyOnly) {
                std::filesystem::rename(source, destination, error);

                done = !error;
              }

              // A copy, or a move that a rename cannot do because it crosses file systems: copy without overwriting,
              // and for a move remove the source only once the copy exists.
              if (!done) {
                error.clear();

                std::filesystem::copy_file(source, destination, std::filesystem::copy_options::none, error);

                if (!error && !copyOnly) {
                  std::filesystem::remove(source, error);
                }

                done = !error;
              }

              if (done) {
                handled.emplace_back(source.lexically_normal().string());
              }
              else {
                failed.emplace_back(source.string() + " (" + error.message() + ")");

                break;
              }
            }
          }
        }
        else if (m_superseded == "delete") {
          for (const auto& file : superseded) {
            std::error_code error;

            std::filesystem::remove(file.first, error);

            if (error) {
              failed.emplace_back(file.first + " (" + error.message() + ")");

              break;
            }

            handled.emplace_back(std::filesystem::path(file.first).lexically_normal().string());
          }
        }
        else {
          for (const auto& file : superseded) {
            handled.emplace_back(std::filesystem::path(file.first).lexically_normal().string());
          }
        }
      } catch (const std::exception& e) {
        failed.emplace_back(e.what());
      }

      if (!handled.empty()) {
        m_runLog->superseded(m_superseded, supersededDirectory.string(), handled);
      }

      for (const auto& f : failed) {
        pout() << "Driver::startRunSegment - could not " << m_superseded << " " << f << endl;
      }

      numFailures = static_cast<int>(failed.size());
    }

#ifdef CH_MPI
    MPI_Bcast(&numFailures, 1, MPI_INT, 0, Chombo_MPI::comm);
#endif

    if (numFailures > 0) {
#ifdef CH_MPI
      const std::string poutName = "pout/segment_" + std::to_string(segment) + "/pout.0";
#else
      const std::string poutName = "the standard output";
#endif

      MayDay::Error(("Driver::startRunSegment - could not " + m_superseded +
                     " the outputs of earlier run segments, see " + poutName + ". No file was overwritten or lost")
                      .c_str());
    }
  }
}

#ifdef CH_USE_HDF5
std::string
Driver::readGraphReference(const std::string& a_checkpointFile) const
{
  CH_TIME("Driver::readGraphReference");
  if (m_verbosity > 5) {
    pout() << "Driver::readGraphReference" << endl;
  }

  std::string reference;

  // Read without the HDF5 error stack being printed for files that have no graph.
  H5E_auto2_t errorFunction;
  void*       errorData;

  H5Eget_auto2(H5E_DEFAULT, &errorFunction, &errorData);
  H5Eset_auto2(H5E_DEFAULT, nullptr, nullptr);

  const hid_t file = H5Fopen(a_checkpointFile.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);

  if (file >= 0) {
    if (H5Aexists_by_name(file, "/", graphFileKey, H5P_DEFAULT) > 0) {
      const hid_t attribute = H5Aopen_by_name(file, "/", graphFileKey, H5P_DEFAULT, H5P_DEFAULT);
      const hid_t type      = H5Aget_type(attribute);

      if (H5Tget_class(type) == H5T_STRING && !H5Tis_variable_str(type)) {
        std::string buffer(H5Tget_size(type), '\0');

        if (H5Aread(attribute, type, &buffer[0]) >= 0) {
          reference = buffer.substr(0, buffer.find('\0'));
        }
      }

      H5Tclose(type);
      H5Aclose(attribute);
    }

    H5Fclose(file);
  }

  H5Eset_auto2(H5E_DEFAULT, errorFunction, errorData);

  return reference;
}
#endif

std::vector<std::pair<std::string, std::string>>
Driver::findSupersededOutputs(const int a_step) const
{
  CH_TIME("Driver::findSupersededOutputs");
  if (m_verbosity > 5) {
    pout() << "Driver::findSupersededOutputs" << endl;
  }

  std::vector<std::pair<std::string, std::string>> superseded;

  // The time step in a file name that matches a pattern with the step as its second group, or a negative number if the
  // name does not match.
  auto stepOf = [](const std::string& a_name, const std::regex& a_pattern) -> int {
    std::smatch match;

    int step = -1;

    if (std::regex_match(a_name, match, a_pattern)) {
      step = std::stoi(match[2].str());
    }

    return step;
  };

  // Escape the characters of a name that have a meaning in a regular expression.
  auto escape = [](const std::string& a_name) -> std::string {
    static const std::regex special(R"([.^$|()\[\]{}*+?\\])");

    return std::regex_replace(a_name, special, R"(\$&)");
  };

  const std::string dim = std::to_string(SpaceDim) + "d";

  // The outputs Driver writes in the output directory: <output_names>.<tag><step>.<dim>d.<extension>.
  const std::regex driverPattern(
    "^" + escape(m_outputFileNames) +
    R"(\.(step|check|preRegrid|postRegrid|restart|crash|memory\.step|loads\.step)([0-9]{7})\.)" + dim +
    R"(\.(hdf5|dat)$)");

  const std::vector<std::string> directories = {"plt", "chk", "regrid", "restart", "crash", "mpi/memory", "mpi/loads"};

  for (const auto& directory : directories) {
    const std::filesystem::path path = std::filesystem::path(m_outputDirectory) / directory;

    std::error_code error;

    if (std::filesystem::is_directory(path, error)) {
      for (std::filesystem::directory_iterator it(path, error); !error && it != std::filesystem::directory_iterator();
           it.increment(error)) {
        const std::string name = it->path().filename().string();

        std::error_code fileError;

        if (it->is_regular_file(fileError) && stepOf(name, driverPattern) > a_step) {
          superseded.emplace_back(it->path().string(), (std::filesystem::path(directory) / name).string());
        }
      }
    }
  }

  // The particle plot files, which the time steppers write to particles/<species>/<species>.step<step>.<dim>d.h5part in
  // the working directory. Their names do not carry Driver.output_names, so they belong to whichever run writes to the
  // working directory.
  const std::filesystem::path particles("particles");

  std::error_code error;

  if (std::filesystem::is_directory(particles, error)) {
    for (std::filesystem::directory_iterator dirIt(particles, error);
         !error && dirIt != std::filesystem::directory_iterator();
         dirIt.increment(error)) {
      std::error_code dirError;

      if (dirIt->is_directory(dirError)) {
        const std::string species = dirIt->path().filename().string();
        const std::regex  particlePattern("^" + escape(species) + R"(\.(step)([0-9]{7})\.)" + dim + R"(\.h5part$)");

        for (std::filesystem::directory_iterator it(dirIt->path(), dirError);
             !dirError && it != std::filesystem::directory_iterator();
             it.increment(dirError)) {
          const std::string name = it->path().filename().string();

          std::error_code fileError;

          if (it->is_regular_file(fileError) && stepOf(name, particlePattern) > a_step) {
            superseded.emplace_back(it->path().string(), it->path().string());
          }
        }
      }
    }
  }

  return superseded;
}

void
Driver::setAmr(const RefCountedPtr<AmrMesh>& a_amrMesh)
{
  CH_TIME("Driver::setAmr(RefCountedPtr<AmrMesh>)");
  if (m_verbosity > 5) {
    pout() << "Driver::setAmr(RefCountedPtr<AmrMesh>)" << endl;
  }

  CH_assert(!a_amrMesh.isNull());

  m_amr = a_amrMesh;
  m_amr->setMultifluidIndexSpace(m_computationalGeometry->getMfIndexSpace());
}

void
Driver::setup(const std::string& a_inputFile,
              const int          a_initialRegrids,
              const bool         a_restart,
              const std::string& a_restartFile)
{
  CH_TIME("Driver::setup(string, int, bool, string)");
  if (m_verbosity > 5) {
    pout() << "Driver::setup(string, int, bool, string)" << endl;
  }

  m_inputFile = a_inputFile;

  this->createOutputDirectories();

  this->startRunSegment(a_restart, a_restartFile);

  // The levels finer than max_eb_depth have their cut cells cut from the polyhedra of the resolved levels. The
  // geometry generator refines every cell that would fall into more than one piece when cut to max_eb_depth, but
  // it cannot see further than that.
  if (m_geometryGeneration == "polyhedral" && m_amr->getMaxSimulationDepth() > m_amr->getMaxEbDepth() &&
      procID() == 0) {
    MayDay::Warning("Driver::setup - mesh.max_sim_depth is finer than mesh.max_eb_depth. The cut cells of the "
                    "finer levels are cut from the polyhedra of the coarser ones, and a cell whose fluid falls into "
                    "more than one piece there is not refined away. geometry.polyhedral.split_check_refinement "
                    "counts such cells; raise mesh.max_eb_depth to remove them");
  }

  if (m_geometryOnly) {
    this->setupGeometryOnly();
  }
  else {
    if (!a_restart) {
      this->setupFresh(a_initialRegrids);
#ifdef CH_USE_HDF5
      if (m_plotInterval > 0 || m_outputDt > 0.0) {
        if (m_writeMemory) {
          this->writeMemoryUsage();
        }
        if (m_writeLoads) {
          this->writeComputationalLoads();
        }

        this->writePlotFile();
      }
#endif
    }
    else {
#ifdef CH_USE_HDF5
      this->setupForRestart(a_initialRegrids, a_restartFile);
#else
      this->setupFresh(a_initialRegrids);
#endif
    }
  }
}

void
Driver::setupGeometryOnly()
{
  CH_TIME("Driver::setupGeometryOnly");
  if (m_verbosity > 5) {
    pout() << "Driver::setupGeometryOnly" << endl;
  }

  this->sanityCheck();

  const Real t0 = Timer::wallClock();

  // Need to activate some flags that trigger Chombo or chombo-discharge geo-generation method.
  if (m_geometryGeneration == "chombo-discharge" || m_geometryGeneration == "polyhedral") {

    // We will run with ScanShop, which builds the EBIndexSpace map using recursive pruning of
    // regions that don't contain cut-cells. The user asks for a coarsening/refinement of the
    // base AMR level, which we make here.
    const ProblemDomain scanDomain = this->getScanDomain();

    EBISLevel::s_distributedData = true;

    if (m_geometryGeneration == "polyhedral") {
      m_computationalGeometry->usePolyhedralShop(scanDomain);

      this->buildGeometryGrids(scanDomain);
    }
    else {
      m_computationalGeometry->useScanShop(scanDomain);
    }
  }
  else if (m_geometryGeneration == "chombo") {
    m_computationalGeometry->useChomboShop();

    if (m_ebisMemoryLoadBalance) {
      EBIndexSpace::s_useMemoryLoadBalance = true;
    }
    else {
      EBIndexSpace::s_useMemoryLoadBalance = false;
    }
  }

  const int numCoarsenings = -1;

  m_computationalGeometry->buildGeometries(m_amr->getFinestDomain(),
                                           m_amr->getDomains()[m_amr->getMaxDomainDepth()],
                                           m_amr->getProbLo(),
                                           m_amr->getFinestDx(),
                                           m_amr->getMaxEbisBoxSize(),
                                           m_amr->getNumberOfEbGhostCells(),
                                           numCoarsenings);
  const Real t1 = Timer::wallClock();
  if (procID() == 0) {
    std::cout << "geotime = " << t1 - t0 << endl;
  }

  // Set implicit functions now.
  m_amr->setBaseImplicitFunction(phase::gas, m_computationalGeometry->getGasImplicitFunction());
  m_amr->setBaseImplicitFunction(phase::solid, m_computationalGeometry->getSolidImplicitFunction());

  if (m_writeMemory) {
    this->writeMemoryUsage();
  }

  this->getGeometryTags(); // Get geometric tags.

  if (m_writeMemory) {
    this->writeMemoryUsage();
  }

  // Regrid using geometric tags only.
  m_amr->regridAmr(m_geomTags, 0);

  if (m_verbosity > 0) {
    this->gridReport();
  }

  //  this->writeMemoryUsage();
  if (m_plotInterval > 0 || m_outputDt > 0.0) {
    this->writeGeometry(); // Write geometry only
  }
}

void
Driver::buildGeometryGrids(const ProblemDomain& a_startDomain)
{
  CH_TIME("Driver::buildGeometryGrids");
  if (m_verbosity > 5) {
    pout() << "Driver::buildGeometryGrids" << endl;
  }

  // The stop domain is the deepest level the geometry is resolved on. The start domain may be coarser than the
  // coarsest AMR level, so its spacing is scaled off the stop domain's.
  const int            stopLevel  = m_amr->getMaxEbDepth();
  const ProblemDomain& stopDomain = m_amr->getDomains()[stopLevel];
  const RealVect       stopDx     = m_amr->getDx()[stopLevel];
  const RealVect       startDx    = stopDx *
                           static_cast<Real>(stopDomain.domainBox().size(0) / a_startDomain.domainBox().size(0));

  // The geometric tags refine electrode and dielectric surfaces down to these levels, so the geometry resolves them
  // there too.
  const int electrodeLevel  = std::min(m_conductorTagsDepth, stopLevel);
  const int dielectricLevel = std::min(m_dielectricTagsDepth, stopLevel);

  Vector<ProblemDomain> amrDomains;

  for (int lvl = 0; lvl <= stopLevel; lvl++) {
    amrDomains.push_back(m_amr->getDomains()[lvl]);
  }

  m_computationalGeometry->makeGrids(a_startDomain,
                                     stopDomain,
                                     m_amr->getDomains()[electrodeLevel],
                                     m_amr->getDomains()[dielectricLevel],
                                     amrDomains,
                                     m_amr->getProbLo(),
                                     startDx,
                                     m_amr->getNumberOfEbGhostCells(),
                                     m_amr->getEbMinBlockSize(),
                                     m_amr->getEbMaxBlockSize());
}

ProblemDomain
Driver::getScanDomain() const
{
  CH_TIME("Driver::getScanDomain");
  if (m_verbosity > 5) {
    pout() << "Driver::getScanDomain" << endl;
  }

  // The geometry is generated from a coarsening of the coarsest AMR level, at most down to a domain whose shortest side
  // is two cells, or from a finer AMR level, at most max_eb_depth.
  ProblemDomain scanDomain;

  if (m_geoScanLevel < 0) {
    scanDomain  = m_amr->getDomains()[0];
    int numCoar = 0;

    while (scanDomain.domainBox().shortside() >= 4 && numCoar < std::abs(m_geoScanLevel)) {
      scanDomain.coarsen(2);
      numCoar++;
    }
  }
  else {
    const int amrLevel = std::min(m_geoScanLevel, m_amr->getMaxEbDepth());
    scanDomain         = m_amr->getDomains()[amrLevel];
  }

  return scanDomain;
}

std::string
Driver::getGraphFileName() const
{
  return m_outputDirectory + "/chk/" + m_outputFileNames + ".graph." + std::to_string(SpaceDim) + "d.hdf5";
}

void
Driver::findGraphFile(const std::string& a_restartFile)
{
  CH_TIME("Driver::findGraphFile");
  if (m_verbosity > 5) {
    pout() << "Driver::findGraphFile" << endl;
  }

#ifdef CH_USE_HDF5
  HDF5Handle     handle(a_restartFile, HDF5Handle::OPEN_RDONLY);
  HDF5HeaderData header;

  header.readFromFile(handle);
  handle.close();

  if (header.m_string.find(graphFileKey) != header.m_string.end()) {
    const std::filesystem::path checkpointDirectory = std::filesystem::path(a_restartFile).parent_path();
    const std::filesystem::path graphFile = (checkpointDirectory / header.m_string[graphFileKey]).lexically_normal();

    pout() << "Driver::findGraphFile - the geometry is read from " << graphFile.string() << endl;

    m_computationalGeometry->readGraphFrom(graphFile.string(), header.m_string[graphIdKey]);
  }
  else {
    pout() << "Driver::findGraphFile - the checkpoint names no graph file, so the geometry is generated from the inputs"
           << endl;

    if (m_checkpointInterval > 0) {
      m_computationalGeometry->writeGraphTo(this->getGraphFileName());
    }
  }
#endif
}

void
Driver::setupFresh(const int a_initialRegrids)
{
  CH_TIME("Driver::setupFresh");
  if (m_verbosity > 5) {
    pout() << "Driver::setupFresh" << endl;
  }

  this->sanityCheck(); // Sanity check before doing anything expensive

  // Need to specify geometry generation method.
  if (m_geometryGeneration == "chombo-discharge" || m_geometryGeneration == "polyhedral") {
    // We will run with ScanShop, which builds the EBIndexSpace map using recursive pruning of
    // regions that don't contain cut-cells. The user asks for a coarsening/refinement of the
    // base AMR level, which we make here.
    const ProblemDomain scanDomain = this->getScanDomain();

    EBISLevel::s_distributedData = true;

    if (m_geometryGeneration == "polyhedral") {
      m_computationalGeometry->usePolyhedralShop(scanDomain);

#ifdef CH_USE_HDF5
      // A run that checkpoints keeps the graph, so that a restart continues on exactly this geometry.
      if (m_checkpointInterval > 0) {
        m_computationalGeometry->writeGraphTo(this->getGraphFileName());
      }
#endif

      this->buildGeometryGrids(scanDomain);
    }
    else {
      m_computationalGeometry->useScanShop(scanDomain);
    }
  }
  else if (m_geometryGeneration == "chombo") {
    if (m_ebisMemoryLoadBalance) {
      EBIndexSpace::s_useMemoryLoadBalance = true;
    }
    else {
      EBIndexSpace::s_useMemoryLoadBalance = false;
    }
    m_computationalGeometry->useChomboShop();
  }

  const int numCoarsenings = -1;
  m_computationalGeometry->buildGeometries(m_amr->getFinestDomain(),
                                           m_amr->getDomains()[m_amr->getMaxDomainDepth()],
                                           m_amr->getProbLo(),
                                           m_amr->getFinestDx(),
                                           m_amr->getMaxEbisBoxSize(),
                                           m_amr->getNumberOfEbGhostCells(),
                                           numCoarsenings);

  // Register Realms
  m_timeStepper->setAmr(m_amr);
  m_timeStepper->registerRealms();

  // Set implicit functions now.
  m_amr->setBaseImplicitFunction(phase::gas, m_computationalGeometry->getGasImplicitFunction());
  m_amr->setBaseImplicitFunction(phase::solid, m_computationalGeometry->getSolidImplicitFunction());

  // Get geometry tags
  this->getGeometryTags();

  // TLDR:
  // -----
  // The stuff below here might seem a bit convoluted, but we are first letting AmrMesh compute a set of grids which
  // is load balanced by the patch volume. All realms and operators are set up with this initial set of grids. We then
  // use those grids to let the time stepper predict computational loads, which we use to regrid both the realms and the
  // time stepper.

  // When we're setting up fresh, we need to regrid everything from the
  // base level and upwards, so no hardcap on the permitted grids.
  const int lmin    = 0;
  const int hardcap = -1;
  m_amr->regridAmr(m_geomTags, lmin, hardcap);
  const int lmax = m_amr->getFinestLevel();

  // Allocate internal storage
  this->allocateInternals();

  // Provide TimeStepper with geometry in case it needs it.
  m_timeStepper->setComputationalGeometry(m_computationalGeometry);

  // TimeStepper setup. This instantiatse solvers (but does not necessarily fill them with data).
  m_timeStepper->setupSolvers();
  m_timeStepper->synchronizeSolverTimes(m_timeStep, m_time, m_dt);

  // Set up the AMR operators
  m_timeStepper->registerOperators();
  m_amr->regridOperators(lmin);

  // Fill solves with initial data
  m_timeStepper->allocate();
  m_timeStepper->initialData();

  // If called for -- we can perform a
  if (m_doInitLoadBalancing) {
    this->cacheTags(m_tags);
    m_timeStepper->preRegrid(lmin, lmax);
    if (!(m_cellTagger.isNull())) {
      m_cellTagger->preRegrid();
    }
    for (const auto& str : m_amr->getRealms()) {
      if (m_timeStepper->loadBalanceThisRealm(str)) {

        Vector<Vector<int>> procs;
        Vector<Vector<Box>> boxes;

        const int lmin = 0;
        const int lmax = m_amr->getFinestLevel();

        m_timeStepper->loadBalanceBoxes(procs, boxes, str, m_amr->getProxyGrids(), lmin, lmax);

        m_amr->regridRealm(str, procs, boxes, lmin);
      }
    }
    m_amr->regridOperators(lmin);            // Regrid operators again.
    this->regridInternals(lmax, lmax);       // Regrid internals for Driver.
    m_timeStepper->regrid(lmin, lmax, lmax); // Regrid solvers.
    m_timeStepper->initialData();            // Need to fill with initial data again.
  }

  // CellTagger
  if (!m_cellTagger.isNull()) {
    m_cellTagger->regrid();
  }

  // Do a grid report of the initial grid
  if (m_verbosity > 0) {
    this->gridReport();
  }

  // Initial regrids
  for (int i = 0; i < a_initialRegrids; i++) {
    if (m_verbosity > 5) {
      pout() << "Driver -- initial regrid # " << i + 1 << endl;
    }

    const int lmin = 0;
    const int lmax = m_amr->getFinestLevel() + 1;
    this->regrid(lmin, lmax, true);

    if (m_verbosity > 0) {
      this->gridReport();
    }
  }

  // Do post initialize stuff
  m_timeStepper->postInitialize();
}

#ifdef CH_USE_HDF5
void
Driver::setupForRestart(const int a_initialRegrids, const std::string& a_restartFile)
{
  CH_TIME("Driver::setupForRestart");
  if (m_verbosity > 5) {
    pout() << "Driver::setupForRestart" << endl;
  }

  this->checkRestartFile(a_restartFile);

  this->sanityCheck(); // Sanity check before doing anything expensive

  // Need to activate some flags that trigger Chombo or chombo-discharge geo-generation method.
  if (m_geometryGeneration == "chombo-discharge" || m_geometryGeneration == "polyhedral") {
    EBISLevel::s_distributedData = true;

    const ProblemDomain scanDomain = this->getScanDomain();

    if (m_geometryGeneration == "polyhedral") {
      m_computationalGeometry->usePolyhedralShop(scanDomain);

      this->findGraphFile(a_restartFile);

      this->buildGeometryGrids(scanDomain);
    }
    else {
      m_computationalGeometry->useScanShop(scanDomain);
    }
  }
  else if (m_geometryGeneration == "chombo") {
    m_computationalGeometry->useChomboShop();

    if (m_ebisMemoryLoadBalance) {
      EBIndexSpace::s_useMemoryLoadBalance = true;
    }
    else {
      EBIndexSpace::s_useMemoryLoadBalance = false;
    }
  }

  const int numCoarsenings = -1;

  m_computationalGeometry->buildGeometries(m_amr->getFinestDomain(),
                                           m_amr->getDomains()[m_amr->getMaxDomainDepth()],
                                           m_amr->getProbLo(),
                                           m_amr->getFinestDx(),
                                           m_amr->getMaxEbisBoxSize(),
                                           m_amr->getNumberOfEbGhostCells(),
                                           numCoarsenings);

  this->getGeometryTags(); // Get geometric tags.

  m_timeStepper->setAmr(m_amr);                                     // Set amr
  m_timeStepper->registerRealms();                                  // Register Realms
  m_timeStepper->setComputationalGeometry(m_computationalGeometry); // Set computational geometry

  // Set implicit functions now.
  m_amr->setBaseImplicitFunction(phase::gas, m_computationalGeometry->getGasImplicitFunction());
  m_amr->setBaseImplicitFunction(phase::solid, m_computationalGeometry->getSolidImplicitFunction());

  // Read checkpoint file
  this->readCheckpointFile(a_restartFile);

  // Time stepper does post checkpoint setup
  m_timeStepper->postCheckpointSetup();

  // Prepare storage for CellTagger
  if (!m_cellTagger.isNull()) {
    m_cellTagger->regrid();
  }

  if (m_writeRestartFiles) {
    this->writeRestartFile();
  }

  // Initial regrids
  for (int i = 0; i < a_initialRegrids; i++) {
    if (m_verbosity > 0) {
      pout() << "Driver -- initial regrid # " << i + 1 << endl;
    }

    if (m_writeRegridFiles) {
      this->writePreRegridFile();
    }

    const int lmin = 0;
    const int lmax = m_amr->getFinestLevel() + 1;

    this->regrid(lmin, lmax, false);

    if (m_writeRegridFiles) {
      this->writePostRegridFile();
    }

    if (m_verbosity > 0) {
      this->gridReport();
    }
  }
}
#endif

void
Driver::checkRestartFile(const std::string& a_restartFile) const
{
  CH_TIME("Driver::checkRestartFile");
  if (m_verbosity > 4) {
    pout() << "Driver::checkRestartFile" << endl;
  }

  ifstream f(a_restartFile.c_str());
  if (!f.good()) {
    pout() << "Driver::checkRestartFile - could not find file = " << a_restartFile << endl;
    MayDay::Abort("Driver::checkRestartFile - abort, could not find file");
  }
}

void
Driver::sanityCheck()
{
  CH_TIME("Driver::sanityCheck");
  if (m_verbosity > 4) {
    pout() << "Driver::sanityCheck" << endl;
  }

  CH_assert(!m_timeStepper.isNull());
}

void
Driver::stepReport(const Real a_startTime, const Real a_endTime, const int a_maxSteps)
{
  CH_TIME("Driver::stepReport");
  if (m_verbosity > 5) {
    pout() << "Driver::stepReport" << endl;
  }

  pout() << endl;
  pout() << "Driver::Time step report -- Time step #" << m_timeStep << endl
         << "                                   Time  = " << m_time << endl
         << "                                   dt    = " << m_dt << endl;

  m_timeStepper->printStepReport();

  char metrics[300];

  // Percentage completed of time steps
  const Real percentStep = (1.0 * m_timeStep / a_maxSteps) * 100.;
  sprintf(metrics, "%31c -- %5.2f percentage of time steps completed", ' ', percentStep);
  pout() << metrics << endl;

  const Real percentTime = ((m_time - a_startTime) / (a_endTime - a_startTime)) * 100.;
  sprintf(metrics, "%31c -- %5.2f percentage of simulation time completed", ' ', percentTime);
  pout() << metrics << endl;

  // Hours, minutes, seconds and millisecond of the previous iteration
  const Real elapsed    = m_wallClockTwo - m_wallClockStart;
  const int  elapsedHrs = floor(elapsed / 3600);
  const int  elapsedMin = floor((elapsed - 3600 * elapsedHrs) / 60);
  const int  elapsedSec = floor(elapsed - 3600 * elapsedHrs - 60 * elapsedMin);
  const int  elapsedMs  = floor((elapsed - 3600 * elapsedHrs - 60 * elapsedMin - elapsedSec) * 1000);

  // Write a string with total elapsed time
  sprintf(metrics,
          "%31c -- Elapsed time             : %3.3ih %2.2im %2.2is %3.3ims",
          ' ',
          elapsedHrs,
          elapsedMin,
          elapsedSec,
          elapsedMs);
  pout() << metrics << endl;

  // Hours, minutes, seconds and millisecond of the previous iteration
  const Real lastadv = m_wallClockTwo - m_wallClockOne;
  const int  advHrs  = floor(lastadv / 3600);
  const int  advMin  = floor((lastadv - 3600 * advHrs) / 60);
  const int  advSec  = floor(lastadv - 3600 * advHrs - 60 * advMin);
  const int  advMs   = floor((lastadv - 3600 * advHrs - 60 * advMin - advSec) * 1000);

  // Write a string with the previous iteration metrics
  sprintf(metrics,
          "%31c -- Last time step           : %3.3ih %2.2im %2.2is %3.3ims",
          ' ',
          advHrs,
          advMin,
          advSec,
          advMs);
  pout() << metrics << endl;

  if (m_dt > 0.0 && lastadv > 0.0) {
    constexpr std::array<std::pair<Real, const char*>, 6> siUnits{
      {{1e-15, "fs"}, {1e-12, "ps"}, {1e-9, "ns"}, {1e-6, "us"}, {1e-3, "ms"}, {1.0, "s"}}};

    // Pick the smallest SI unit that keeps wall-time-per-unit >= 1 second.
    const Real  minScale  = m_dt / lastadv;
    Real        unitScale = siUnits.back().first;
    const char* unitName  = siUnits.back().second;
    for (const auto& unit : siUnits) {
      if (unit.first >= minScale) {
        unitScale = unit.first;
        unitName  = unit.second;
        break;
      }
    }

    const Real wt_per_unit = lastadv * unitScale / m_dt;
    const int  wt_Hrs      = floor(wt_per_unit / 3600);
    const int  wt_Min      = floor((wt_per_unit - 3600 * wt_Hrs) / 60);
    const int  wt_Sec      = floor(wt_per_unit - 3600 * wt_Hrs - 60 * wt_Min);
    const int  wt_Ms       = floor((wt_per_unit - 3600 * wt_Hrs - 60 * wt_Min - wt_Sec) * 1000);
    sprintf(metrics,
            "%31c -- Wall time per %-2s         : %3.3ih %2.2im %2.2is %3.3ims",
            ' ',
            unitName,
            wt_Hrs,
            wt_Min,
            wt_Sec,
            wt_Ms);
    pout() << metrics << endl;
  }

  // This is the time remaining
  const Real maxPercent = Max(percentTime, percentStep);

  if (maxPercent > 0.0) {
    const Real remaining = 100. * elapsed / maxPercent - elapsed;
    const int  remHrs    = floor(remaining / 3600);
    const int  remMin    = floor((remaining - 3600 * remHrs) / 60);
    const int  remSec    = floor(remaining - 3600 * remHrs - 60 * remMin);
    const int  remMs     = floor((remaining - 3600 * remHrs - 60 * remMin - remSec) * 1000);

    sprintf(metrics,
            "%31c -- Estimated remaining      : %3.3ih %2.2im %2.2is %3.3ims",
            ' ',
            remHrs,
            remMin,
            remSec,
            remMs);
    pout() << metrics << endl;
  }

  MemoryReport::printMemoryTable(pout(), "                                -- ");
}

int
Driver::getFinestTagLevel(const EBAMRTags& a_cellTags) const
{
  CH_TIME("Driver::getFinestTagLevel");
  if (m_verbosity > 5) {
    pout() << "Driver::getFinestTagLevel" << endl;
  }

  int finestTagLevel = -1;
  for (int lvl = 0; lvl < a_cellTags.size(); lvl++) {
    const DisjointBoxLayout& dbl = m_amr->getGrids(m_realm)[lvl];
    const DataIterator&      dit = dbl.dataIterator();

    const int nbox = dit.size();
#pragma omp parallel for schedule(runtime) reduction(max : finestTagLevel)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const DenseIntVectSet& tags = (*a_cellTags[lvl])[din];

      if (!tags.isEmpty()) {
        finestTagLevel = std::max(finestTagLevel, lvl);
      }
    }
  }

  return ParallelOps::max(finestTagLevel);
}

void
Driver::coarsenTags(EBAMRTags& a_cellTags) const noexcept
{
  CH_TIME("Driver::coarsenTags(EBAMRTags)");
  if (m_verbosity > 5) {
    pout() << "Driver::coarsenTags(EBAMRTags)" << endl;
  }

  constexpr int comp  = 0;
  constexpr int nComp = 1;

  const int          finestLevel = m_amr->getFinestLevel();
  const Vector<int>& refRat      = m_amr->getRefinementRatios();

  for (int lvl = finestLevel; lvl > 0; lvl--) {
    const DisjointBoxLayout& fineDbl   = m_amr->getGrids(m_realm)[lvl];
    const DisjointBoxLayout& coarDbl   = m_amr->getGrids(m_realm)[lvl - 1];
    const int                refToCoar = refRat[lvl - 1];

    CH_assert(fineDbl.coarsenable(refToCoar));

    // The tags on this level, coarsened in place. This layout has the same boxes and the same ranks as the fine
    // level, so the coarsening itself is purely local and only the copyTo below communicates.
    DisjointBoxLayout coarFineDbl;
    coarsen(coarFineDbl, fineDbl, refToCoar);

    LevelData<BaseFab<bool>> coarFineTags(coarFineDbl, nComp, IntVect::Zero);
    LevelData<BaseFab<bool>> coarTags(coarDbl, nComp, IntVect::Zero);

    const DataIterator& fineDit  = fineDbl.dataIterator();
    const int           fineNbox = fineDit.size();

    // Set the tags as a BaseFab<bool> on the original grids
#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < fineNbox; mybox++) {
      const DataIndex& din = fineDit[mybox];

      BaseFab<bool>&         coarFineFab = coarFineTags[din];
      const DenseIntVectSet& tags        = (*a_cellTags[lvl])[din];

      coarFineFab.setVal(false);

      auto kernel = [&](const IntVect& iv) -> void {
        if (tags[iv]) {
          coarFineFab(coarsen(iv, refToCoar), comp) = true;
        }
      };

      // Not vectorizable: data-dependent DenseIntVectSet membership query + conditional write. One-time per regrid.
      BoxLoops::loop<D_DECL(1, 1, 1)>(fineDbl[din], kernel);
    }

    // Reset tags on the coarse grids -- this is the scratch BaseFab<bool>, not our DenseIntVectSet target
    const DataIterator& coarDit  = coarDbl.dataIterator();
    const int           coarNbox = coarDit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < coarNbox; mybox++) {
      const DataIndex& din = coarDit[mybox];

      coarTags[din].setVal(false);
    }

    // The coarsened fine boxes are disjoint, so no coarse cell is written twice and a plain copy is enough.
    coarFineTags.copyTo(coarTags);

    // Go through the coarse grid; if a tag came in as a result of coarsening, we add it to the coarse grid.
#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < coarNbox; mybox++) {
      const DataIndex& din = coarDit[mybox];

      const BaseFab<bool>& coarFab = coarTags[din];

      DenseIntVectSet& tags = (*a_cellTags[lvl - 1])[din];

      auto kernel = [&](const IntVect& iv) -> void {
        if (coarFab(iv, comp)) {
          tags |= iv;
        }
      };

      // Not vectorizable: data-dependent DenseIntVectSet insertion (loop-carried). One-time per regrid.
      BoxLoops::loop<D_DECL(1, 1, 1)>(coarDbl[din], kernel);
    }
  }
}

bool
Driver::tagCells(Vector<IntVectSet>& a_allTags, EBAMRTags& a_cellTags)
{
  CH_TIME("Driver::tagCells");
  if (m_verbosity > 5) {
    pout() << "Driver::tagCells" << endl;
  }

  // TLDR: This routine collects tags from both the cell tagger (which is user-provided) and from geometric tags in
  //       the Driver class. These are aggregated on an IntVectSet on each level.

  bool gotNewTags = false;

  // Note that when we regrid we add at most one level at a time. This means that if we have a
  // simulation with AMR depth l and we want to add a level l+1, we need tags on levels 0 through l.
  const int finestLevel = m_amr->getFinestLevel();
  a_allTags.resize(1 + finestLevel, IntVectSet());

  if (!m_cellTagger.isNull()) {
    gotNewTags = m_cellTagger->tagCells(a_cellTags);

    // Tags on a level are what keeps the levels below it alive, so a tag on level l must exist on levels 0 to l-1
    // as well. Without this the mesh can coarsen past the cell tagger's maximum coarsening level.
    this->coarsenTags(a_cellTags);
  }

  // Gather tags from the cell tagger.
  for (int lvl = 0; lvl <= finestLevel; lvl++) {
    const DataIterator& dit  = a_cellTags[lvl]->dataIterator();
    const int           nbox = dit.size();

    IntVectSet& tags = a_allTags[lvl];

#pragma omp parallel for schedule(runtime) reduction(+ : tags)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      // Implicitly converts to TreeIntVecSet
      tags |= IntVectSet((*a_cellTags[lvl])[din]);
    }

    // Grow tags with cell taggers buffer
    if (!m_cellTagger.isNull()) {
      const int buf = m_cellTagger->getBuffer();

      tags.grow(buf);
    }
  }

  // Add geometric tags.
  if (m_allowCoarsening) {
    const int finestTagLevel = this->getFinestTagLevel(a_cellTags);

    for (int lvl = 0; lvl <= finestLevel; lvl++) {
      if (lvl <= finestTagLevel && lvl < m_geomTags.size()) {
        a_allTags[lvl] |= m_geomTags[lvl];
      }
    }
  }
  else {
    // Loop only goes to the current finest level because we only add one level at a time
    for (int lvl = 0; lvl <= finestLevel; lvl++) {
      if (lvl < m_geomTags.size()) { // Geometric tags don't exist on the finest level with a domain
        a_allTags[lvl] |= m_geomTags[lvl];
      }
    }
  }

  return gotNewTags;
}

void
Driver::writeMemoryUsage()
{
  CH_TIME("Driver::writeMemoryUsage()");
  if (m_verbosity > 3) {
    pout() << "Driver::writeMemoryUsage()" << endl;
  }

#ifdef CH_USE_MEMORY_TRACKING
  char              suffix[32];
  const std::string prefix = m_outputDirectory + "/mpi/memory/" + m_outputFileNames;
  snprintf(suffix, sizeof(suffix), ".memory.step%07d.%dd.dat", m_timeStep, SpaceDim);
  std::string fname = prefix + suffix;

  // Get memory stuff
  Vector<Real> peakMemory;
  Vector<Real> unfreedMemory;
  MemoryReport::getMemoryUsage(peakMemory, unfreedMemory);

  // Begin writing output
  if (procID() == 0) {
    std::ofstream f;
    f.open(fname, std::ios_base::trunc);
    const int width = 12;

    // Write header
    f << std::left << std::setw(width) << "# MPI rank" << "\t" << std::left << std::setw(width) << "Peak memory" << "\t"
      << std::left << std::setw(width) << "Unfreed memory" << "\t" << endl;

    // Write memory
    for (int i = 0; i < numProc(); i++) {
      f << std::left << std::setw(width) << i << "\t" << std::left << std::setw(width) << peakMemory[i] << "\t"
        << std::left << std::setw(width) << unfreedMemory[i] << "\t" << endl;
    }
  }
#endif
}

void
Driver::writeComputationalLoads()
{
  CH_TIME("Driver::writeComputationalLoads()");
  if (m_verbosity > 3) {
    pout() << "Driver::writeComputationalLoads()" << endl;
  }

  // TLDR: This routine writes loads to files. The file format is in the form
  //
  // rank realm1_loads realm2_loads
  // 0       X             Y
  // 1       XX            YY

  const int nProc = static_cast<int>(numProc());

  // Filename for output.
  char              suffix[32];
  const std::string prefix = m_outputDirectory + "/mpi/loads/" + m_outputFileNames;
  snprintf(suffix, sizeof(suffix), ".loads.step%07d.%dd.dat", m_timeStep, SpaceDim);
  std::string fname = prefix + suffix;

  // Get sum of all loads on all realms
  std::map<std::string, Vector<long int>> realmLoads;
  for (const auto& r : m_amr->getRealms()) {

    // Compute total loads on each rank. This does a call to m_timeStepper to fetch the loads
    // on each realm, which we put in sumLoads, the loads for realm 'r'. Note that each rank
    // only fills the sum of the loads for the patches the it own, so we need to accumulate the result.
    Vector<long int> sumLoads(nProc, 0L);
    for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
      const Vector<long int> boxLoads = m_timeStepper->getCheckpointLoads(r, lvl);

      const DisjointBoxLayout& dbl  = m_amr->getGrids(r)[lvl];
      const DataIterator&      dit  = dbl.dataIterator();
      const int                nbox = dit.size();

      long int& load = sumLoads[procID()];

#pragma omp parallel for schedule(runtime) reduction(+ : load)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din     = dit[mybox];
        const int        intCode = din.intCode();

        load += boxLoads[intCode];
      }
    }

    ParallelOps::sum(sumLoads);

    realmLoads.emplace(r, sumLoads);
  }

  // When we're here we have a global view of all the loads for all the realms.
#ifdef CH_MPI
  if (procID() == 0) {
#endif
    const int width = 16;

    std::ofstream f;
    f.open(fname, std::ios_base::trunc);

    // Write header
    std::stringstream ss;
    ss << std::left << std::setw(width) << "# Rank";
    for (const auto& r : realmLoads) {
      ss << std::left << std::setw(width) << r.first;
    }
    f << ss.str() << endl;

    // Write data.
    for (int irank = 0; irank < nProc; irank++) {
      std::stringstream ds;

      ds << std::left << std::setw(width) << irank;
      for (auto r : realmLoads) {
        ds << std::left << std::setw(width) << r.second[irank];
      }
      f << ds.str() << endl;
    }

    f.close();
#ifdef CH_MPI
  }
#endif
}

void
Driver::writeGeometry()
{
  CH_TIME("Driver::writeGeometry()");
  if (m_verbosity > 3) {
    pout() << "Driver::writeGeometry()" << endl;
  }

  // This is a special routine that writes a plot file containing only the level-set function. Very useful when
  // adjusting the geometry.

  const int ncomp = 2;

  EBAMRCellData output;
  m_amr->allocate(output, m_realm, phase::gas, ncomp);
  DataOps::setValue(output, 0.0);

  // Names
  Vector<std::string> names(2);
  names[0] = "levelset_1";
  names[1] = "levelset_2";

  // Write levelsets
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    int icomp = 0;
    this->writeLevelset(*output[lvl], icomp, lvl);
  }

  // Use raw pointers because Chombo IO is not too smart.
  Vector<LevelData<EBCellFAB>*> outputPtr(1 + m_amr->getFinestLevel());
  m_amr->alias(outputPtr, output);

  // Dummy file name
  char              suffix[32];
  const std::string prefix = m_outputDirectory + "/geo/" + m_outputFileNames;
  snprintf(suffix, sizeof(suffix), ".geometry.%dd.hdf5", SpaceDim);
  string fname = prefix + suffix;

#ifdef CH_USE_HDF5
  DischargeIO::writeEBHDF5(fname,
                           names,
                           m_amr->getGrids(m_realm),
                           outputPtr,
                           m_amr->getDomains(),
                           m_amr->getDx(),
                           m_amr->getRefinementRatios(),
                           m_dt,
                           m_time,
                           m_amr->getProbLo(),
                           m_useProbLo,
                           1 + m_amr->getFinestLevel(),
                           m_numPlotGhost);
#endif
}

void
Driver::writePlotFile()
{
  CH_TIME("Driver::writePlotFile()");
  if (m_verbosity > 3) {
    pout() << "Driver::writePlotFile()" << endl;
  }

  // TLDR: This writes a plot file to the /plt/ folder

  // Filename
  char              suffix[32];
  const std::string prefix = m_outputDirectory + "/plt/" + m_outputFileNames;
  snprintf(suffix, sizeof(suffix), ".step%07d.%dd.hdf5", m_timeStep, SpaceDim);
  string fname = prefix + suffix;

  // Write.
  this->writePlotFile(fname);

  if (!m_runLog.isNull()) {
    m_runLog->outputFile("plot", "plt/" + m_outputFileNames + suffix, m_timeStep, m_time);
  }
}

void
Driver::writePreRegridFile()
{
  CH_TIME("Driver::writePreRegridFile()");
  if (m_verbosity > 3) {
    pout() << "Driver::writePreRegridFile()" << endl;
  }

  // Filename
  char              suffix[32];
  const std::string prefix = m_outputDirectory + "/regrid/" + m_outputFileNames;
  snprintf(suffix, sizeof(suffix), ".preRegrid%07d.%dd.hdf5", m_timeStep, SpaceDim);
  string fname = prefix + suffix;

  this->writePlotFile(fname);
}

void
Driver::writePostRegridFile()
{
  CH_TIME("Driver::writePostRegridFile()");
  if (m_verbosity > 3) {
    pout() << "Driver::writePostRegridFile()" << endl;
  }

  // Filename
  char              suffix[32];
  const std::string prefix = m_outputDirectory + "/regrid/" + m_outputFileNames;
  snprintf(suffix, sizeof(suffix), ".postRegrid%07d.%dd.hdf5", m_timeStep, SpaceDim);
  string fname = prefix + suffix;

  this->writePlotFile(fname);
}

void
Driver::writeRestartFile()
{
  CH_TIME("Driver::writeRestartFile()");
  if (m_verbosity > 3) {
    pout() << "Driver::writeRestartFile()" << endl;
  }

  // Filename
  char              suffix[32];
  const std::string prefix = m_outputDirectory + "/restart/" + m_outputFileNames;
  snprintf(suffix, sizeof(suffix), ".restart%07d.%dd.hdf5", m_timeStep, SpaceDim);
  string fname = prefix + suffix;

  this->writePlotFile(fname);
}

void
Driver::writeCrashFile()
{
  CH_TIME("Driver::writeCrashFile()");
  if (m_verbosity > 3) {
    pout() << "Driver::writeCrashFile()" << endl;
  }

  // Filename
  char              suffix[32];
  const std::string prefix = m_outputDirectory + "/crash/" + m_outputFileNames;
  snprintf(suffix, sizeof(suffix), ".crash%07d.%dd.hdf5", m_timeStep, SpaceDim);
  string fname = prefix + suffix;

  this->writePlotFile(fname);
}

void
Driver::writePlotFile(const std::string& a_filename)
{
  CH_TIMERS("Driver::writePlotFile(string)");
  CH_TIMER("Driver::writePlotFile::allocate", t1);
  CH_TIMER("Driver::writePlotFile::assemble", t2);
  CH_TIMER("Driver::writePlotFile::interp_exchange", t3);
  CH_TIMER("Driver::writePlotFile::copy_internal", t4);
  CH_TIMER("Driver::writePlotFile::hdf5_write", t5);

  if (m_verbosity >= 1) {
    pout() << "Driver::writePlotFile(string)" << endl;
  }

  Timer timer("Driver::writePlotFile");

  // Time stepper does pre-plot operations
  timer.startEvent("Pre-plot");
  m_timeStepper->prePlot();
  if (!(m_cellTagger.isNull())) {
    m_cellTagger->prePlot();
  }
  timer.stopEvent("Pre-plot");

  // Derived variables are evaluated once the time stepper has its plot-time data.
  if (!(m_derived.isNull())) {
    timer.startEvent("Derived variables");
    m_derived->evaluate(this->publishedVariables(), m_amr, m_realm, m_time);
    timer.stopEvent("Derived variables");
  }

  // Get total number of components for output
  int numOutputComp = m_timeStepper->getNumberOfPlotVariables();
  if (!m_cellTagger.isNull()) {
    numOutputComp += m_cellTagger->getNumberOfPlotVariables();
  }
  numOutputComp += this->getNumberOfPlotVariables();
  if (!(m_derived.isNull())) {
    numOutputComp += m_derived->numberOfPlotComponents();
  }

  if (numOutputComp > 0) {
    // Users get to restrict the maximum plot depth.
    const int finestLevel   = m_amr->getFinestLevel();
    const int maxPlotLevel  = (m_maxPlotLevel < 0) ? finestLevel : std::min(m_maxPlotLevel, finestLevel);
    const int numPlotLevels = maxPlotLevel + 1;

    // The plot variables are named by their published names, in the order the time stepper, the cell tagger and the
    // Driver write them.
    Vector<std::string> plotVariableNames = this->publishedVariables().plotNames();
    if (!(m_derived.isNull())) {
      plotVariableNames.append(m_derived->plotNames());
    }

    if (static_cast<int>(plotVariableNames.size()) != numOutputComp) {
      MayDay::Error("Driver::writePlotFile - the number of plot variable names differs from the number of components");
    }

    // Create the file and write the HDF5 header. The file stays open while the levels are written.
#ifdef CH_USE_HDF5
    timer.startEvent("Open file");
    HDF5Handle handle(a_filename, HDF5Handle::CREATE);
    timer.stopEvent("Open file");

    timer.startEvent("Header");
    DischargeIO::writeEBHDF5Header(handle, numPlotLevels, m_amr->getProbLo(), m_useProbLo, plotVariableNames);
    timer.stopEvent("Header");
#endif

    for (int lvl = 0; lvl <= maxPlotLevel; lvl++) {
      timer.startEvent("Allocate");
      LevelData<EBCellFAB> outputData;
      m_amr->allocate(outputData, m_realm, phase::gas, lvl, numOutputComp);
      DataOps::setValue(outputData, 0.0);
      timer.stopEvent("Allocate");

      // Relevant components collect data for IO.
      int comp = 0;
      timer.startEvent("Assemble data");
      if (m_verbosity > 2) {
        pout() << "Driver::writePlotFile -- assembling data on level = " << lvl << endl;
      }
      m_timeStepper->writePlotData(outputData, comp, m_realm, lvl);
      if (!(m_cellTagger.isNull())) {
        m_cellTagger->writePlotData(outputData, comp, m_realm, lvl);
      }
      this->writePlotData(outputData, comp, lvl);
      if (!(m_derived.isNull())) {
        m_derived->writePlotData(outputData, comp, lvl);
      }
      timer.stopEvent("Assemble data");

      // Do the HDF5 write.
#ifdef CH_USE_HDF5
      if (m_verbosity > 2) {
        pout() << "Driver::writePlotFile -- HDF5 write on level = " << lvl << endl;
        MemoryReport::getMaxMinMemoryUsage();
      }

      timer.startEvent("HDF5 write");
      const int refRat = (lvl < m_amr->getFinestLevel()) ? m_amr->getRefinementRatios()[lvl] : 1;
      DischargeIO::writeEBHDF5Level(handle,
                                    outputData,
                                    m_amr->getDomains()[lvl],
                                    m_amr->getDx()[lvl],
                                    m_dt,
                                    m_time,
                                    lvl,
                                    refRat,
                                    m_numPlotGhost);
      timer.stopEvent("HDF5 write");

      if (m_verbosity > 2) {
        MemoryReport::getMaxMinMemoryUsage();
      }
#endif
    }

#ifdef CH_USE_HDF5
    timer.startEvent("Close file");
    handle.close();
    timer.stopEvent("Close file");
#endif
  }
  else {
    const std::string msg1 = "Driver::writePlotFile - skipping file '";
    const std::string msg2 = "' since there is nothing to write";

    pout() << msg1 << a_filename.c_str() << msg2 << endl;
  }

  if (!(m_derived.isNull())) {
    if (!(this->diagnosticsScheduled())) {
      this->writeDiagnostics();
    }

    m_derived->clear();
  }

  // TimeStepper does post-plot operations.
  timer.startEvent("Post-plot");
  m_timeStepper->postPlot();
  timer.stopEvent("Post-plot");

  if (m_profile) {
    timer.eventReport(pout(), false);
  }
}

void
Driver::writePlotData(LevelData<EBCellFAB>& a_output, int& a_comp, const int a_level) const noexcept
{
  CH_TIME("Driver::writePlotData(LevelData<EBCellFAB>, int, int)");
  if (m_verbosity > 3) {
    pout() << "Driver::writePlotData(LevelData<EBCellFAB>, int, int)" << endl;
  }

  CH_assert(a_level >= 0);
  CH_assert(a_level <= m_amr->getFinestLevel());

  this->variables().writePlotData(a_output, a_comp, m_realm, a_level);
}

void
Driver::writeTags(LevelData<EBCellFAB>& a_output, int& a_comp, const int a_level) const noexcept
{
  CH_TIME("Driver::writeTags");
  if (m_verbosity > 3) {
    pout() << "Driver::writeTags" << endl;
  }

  CH_assert(a_level >= 0);
  CH_assert(a_level <= m_amr->getFinestLevel());
  CH_assert(a_output.nComp() > a_comp);

  // Need some scratch storage for the tags because DenseIntVectSet can't be written to file. We just run through
  // the cells and set data == 1 if a cell had been flagged for refinement.
  Scratch<LevelData<EBCellFAB>> scratch = m_amr->fetchLevelScratch(m_realm,
                                                                   phase::gas,
                                                                   a_level,
                                                                   1,
                                                                   m_amr->getNumberOfGhostCells());
  DataOps::setValue(scratch, 0.0);

  // Set tagged cells = 1
  const DisjointBoxLayout& dbl  = m_amr->getGrids(m_realm)[a_level];
  const DataIterator&      dit  = dbl.dataIterator();
  const int                nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    FArrayBox&             regTags = (*scratch)[din].getFArrayBox();
    const DenseIntVectSet& ivs     = (*m_tags[a_level])[din];

    auto kernel = [&](const IntVect& iv) -> void {
      if (ivs[iv]) {
        regTags(iv, 0) = 1.0;
      }
    };

    // Not vectorizable: data-dependent DenseIntVectSet membership query + conditional write. Plot output.
    BoxLoops::loop<D_DECL(1, 1, 1)>(dbl[din], kernel);
  }

  // Copy 'tags' over to 'a_output', starting on component a_comp.
  const Interval srcInterv(0, 0);
  const Interval dstInterv(a_comp, a_comp);

  m_amr->copyData(a_output, *scratch, a_level, m_realm, m_realm, dstInterv, srcInterv);

  a_comp++;
}

void
Driver::writeRanks(LevelData<EBCellFAB>& a_output, int& a_comp, const int a_level) const noexcept
{
  CH_TIME("Driver::writeRanks");
  if (m_verbosity > 3) {
    pout() << "Driver::writeRanks" << endl;
  }

  CH_assert(a_level >= 0);
  CH_assert(a_level <= m_amr->getFinestLevel());

  for (const auto& r : m_amr->getRealms()) {
    CH_assert(a_output.nComp() > a_comp);

    Scratch<LevelData<EBCellFAB>> scratch = m_amr->fetchLevelScratch(r,
                                                                     phase::gas,
                                                                     a_level,
                                                                     1,
                                                                     m_amr->getNumberOfGhostCells());

    DataOps::setValue(scratch, 1.0 * procID());

    const Interval srcInterv(0, 0);
    const Interval dstInterv(a_comp, a_comp);

    m_amr->copyData(a_output, *scratch, a_level, m_realm, r, dstInterv, srcInterv);

    a_comp++;
  }
}

void
Driver::writeLevelset(LevelData<EBCellFAB>& a_output, int& a_comp, const int a_level) const noexcept
{
  CH_TIME("Driver::writeLevelset");
  if (m_verbosity > 3) {
    pout() << "Driver::writeLevelset" << endl;
  }

  CH_assert(a_level >= 0);
  CH_assert(a_level <= m_amr->getFinestLevel());
  CH_assert(a_output.nComp() > a_comp + 1);

  const RefCountedPtr<BaseIF>& lsf1 = m_computationalGeometry->getGasImplicitFunction();
  const RefCountedPtr<BaseIF>& lsf2 = m_computationalGeometry->getSolidImplicitFunction();

  const DisjointBoxLayout& dbl    = m_amr->getGrids(m_realm)[a_level];
  const RealVect           dx     = m_amr->getDx()[a_level];
  const RealVect           probLo = m_amr->getProbLo();
  const DataIterator&      dit    = dbl.dataIterator();

  const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    FArrayBox& fab = a_output[din].getFArrayBox();

    fab.setVal(std::numeric_limits<Real>::max(), a_comp);
    fab.setVal(std::numeric_limits<Real>::max(), a_comp + 1);

    auto kernel = [&](const IntVect& iv) -> void {
      const RealVect pos = probLo + (RealVect(iv) + 0.5 * RealVect::Unit) * dx;

      if (!lsf1.isNull()) {
        fab(iv, a_comp) = lsf1->value(pos);
      }
      if (!lsf2.isNull()) {
        fab(iv, a_comp + 1) = lsf2->value(pos);
      }
    };

    // Not vectorizable: virtual BaseIF::value(pos) call on the implicit function per cell. Plot output.
    BoxLoops::loop<D_DECL(1, 1, 1)>(fab.box(), kernel);
  }

  a_comp = a_comp + 2;
}

void
Driver::writeLoads(LevelData<EBCellFAB>& a_output, int& a_comp, const int a_level) const noexcept
{
  CH_TIME("Driver::writeLoads");
  if (m_verbosity > 3) {
    pout() << "Driver::writeLoads" << endl;
  }

  CH_assert(a_level >= 0);
  CH_assert(a_level <= m_amr->getFinestLevel());

  for (const auto& r : m_amr->getRealms()) {
    CH_assert(a_output.nComp() > a_comp);

    Scratch<LevelData<EBCellFAB>> scratch = m_amr->fetchLevelScratch(r,
                                                                     phase::gas,
                                                                     a_level,
                                                                     1,
                                                                     m_amr->getNumberOfGhostCells());

    const Vector<long int> loads = m_timeStepper->getCheckpointLoads(r, a_level);

    const DisjointBoxLayout& dbl = m_amr->getGrids(r)[a_level];
    const DataIterator&      dit = dbl.dataIterator();

    const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      (*scratch)[din].setVal(static_cast<double>(loads[din.intCode()]));
    }

    const Interval srcInterv(0, 0);
    const Interval dstInterv(a_comp, a_comp);

    m_amr->copyData(a_output, *scratch, a_level, m_realm, r, dstInterv, srcInterv);

    a_comp++;
  }
}

void
Driver::writeCheckpointFile()
{
  CH_TIME("Driver::writeCheckpointFile()");
  if (m_verbosity >= 1) {
    pout() << "Driver::writeCheckpointFile()" << endl;
  }

#ifdef CH_USE_HDF5
  const int finestLevel = m_amr->getFinestLevel();

  // Write header containing time step information, grid resolution, etc.
  HDF5HeaderData header;
  header.m_int["finest_eb_lvl"]    = m_amr->getMaxEbDepth();
  header.m_realvect["coarsest_dx"] = m_amr->getDx()[0];
  header.m_real["time"]            = m_time;
  header.m_real["dt"]              = m_dt;
  header.m_int["step"]             = m_timeStep;
  header.m_int["finestLevel"]      = finestLevel;

  // Provenance -- the git description of the executable that wrote this file, and the run segment.
  header.m_string[gitHashKey] = DischargeIO::gitHash();

  // The coordinate system, which a restart must use too. Cartesian files carry no key, as files written before it.
  if (Measure::axisymmetric) {
    header.m_string[coordinateSystemKey] = Measure::coordinateSystem();
  }

  if (!m_runLog.isNull()) {
    header.m_int[runSegmentKey] = m_runLog->getSegment();
  }

  // The solver data is written in the batched format. Files in the older per-variable format carry no key.
  header.m_int[batchedCheckpointKey] = 1;

  // The graph the geometry was built from, relative to the checkpoint directory, and the identifier that tells it
  // from a graph file another run has written over it.
  const std::string& graphFile = m_computationalGeometry->getGraphFile();

  if (m_geometryGeneration == "polyhedral" && !graphFile.empty()) {
    const std::filesystem::path checkpointDirectory(m_outputDirectory + "/chk");

    header.m_string[graphFileKey] = std::filesystem::proximate(graphFile, checkpointDirectory).string();
    header.m_string[graphIdKey]   = m_computationalGeometry->getGraphId();
  }

  // Write realm names -- these are needed because we also write computational loads to checkpoint files
  // so we can load balance on immediately restart, using the checkpointed loads.
  for (const auto& r : m_amr->getRealms()) {
    header.m_string[r] = r;
  }

  // Time stepper writes necessary meta-data to header.
  m_timeStepper->writeCheckpointHeader(header);

  // Create the output file name.
  char              suffix[32];
  const std::string prefix = m_outputDirectory + "/chk/" + m_outputFileNames;
  snprintf(suffix, sizeof(suffix), ".check%07d.%dd.hdf5", m_timeStep, SpaceDim);
  const std::string str = prefix + suffix;

  Timer timer("Driver::writeCheckpointFile");
  if (m_verbosity >= 3) {
    pout() << "Driver::writeCheckpointFile - writing checkpoint file..." << endl;
  }

  // Output file
  if (m_profile) {
    timer.startEvent("Open file");
  }

  HDF5Handle handleOut(str, HDF5Handle::CREATE);
  header.writeToFile(handleOut);

  // The parameter table, for reporting what a restart changes. It may be longer than an HDF5 attribute can hold.
  DischargeIO::writeH5Text(handleOut, parametersKey, m_parameters.is_null() ? std::string() : m_parameters.dump());

  if (m_profile) {
    timer.stopEvent("Open file");
  }

  for (int lvl = 0; lvl <= finestLevel; lvl++) {
    if (m_verbosity >= 4) {
      pout() << "Driver::writeCheckpointFile -- writing level = " << lvl << endl;
    }

    handleOut.setGroupToLevel(lvl);

    // Write amr grids
    if (m_profile) {
      timer.startEvent("Box layout");
    }

    write(handleOut, m_amr->getGrids(m_realm)[lvl]);

    if (m_profile) {
      timer.stopEvent("Box layout");
      timer.startEvent("Solver data");
    }

    // Time stepper declares the solver data, which is then written.
    const bool     perVariableFormat = false;
    CheckpointData checkpointData(m_amr, lvl, perVariableFormat);

    m_timeStepper->writeCheckpointData(checkpointData, lvl);

    checkpointData.writeToFile(handleOut);

    if (m_profile) {
      timer.stopEvent("Solver data");
      timer.startEvent("Tags");
    }

    // Driver checkpoints internal data. This involves the cell tags and the computational loads on the various realms.
    this->writeCheckpointTags(handleOut, lvl);

    if (m_profile) {
      timer.stopEvent("Tags");
      timer.startEvent("Loads");
    }

    this->writeCheckpointRealmLoads(handleOut, lvl);

    if (m_profile) {
      timer.stopEvent("Loads");
    }
  }

  if (m_profile) {
    timer.startEvent("Close file");
  }

  handleOut.close();

  if (!m_runLog.isNull()) {
    m_runLog->outputFile("checkpoint", "chk/" + m_outputFileNames + suffix, m_timeStep, m_time);
  }

  if (m_profile) {
    timer.stopEvent("Close file");
    timer.eventReport(pout(), false);
  }
#endif
}

#ifdef CH_USE_HDF5
void
Driver::writeCheckpointTags(HDF5Handle& a_handle, const int a_level)
{
  CH_TIME("Driver::writeCheckpointTags(HDF5Handle, int)");
  if (m_verbosity > 5) {
    pout() << "Driver::writeCheckpointTags(HDF5Handle, int)" << endl;
  }

  // The tags are written as integer mesh data on the valid cells, with 1 in tagged cells and 0 elsewhere. Covered
  // cells are never written as tagged.
  const DisjointBoxLayout& dbl   = m_amr->getGrids(m_realm)[a_level];
  const EBISLayout&        ebisl = m_amr->getEBISLayout(m_realm, phase::gas)[a_level];
  const DataIterator&      dit   = dbl.dataIterator();

  LevelData<BaseFab<int>> scratch(dbl, 1, IntVect::Zero);

  const int nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    BaseFab<int>&          fab     = scratch[din];
    const EBISBox&         ebisbox = ebisl[din];
    const DenseIntVectSet& tags    = (*m_tags[a_level])[din];

    fab.setVal(0);

    auto kernel = [&](const IntVect& iv) -> void {
      if (tags[iv] && !ebisbox.isCovered(iv)) {
        fab(iv, 0) = 1;
      }
    };

    // Not vectorizable: data-dependent DenseIntVectSet membership query + conditional write. One-time
    // checkpoint output.
    BoxLoops::loop<D_DECL(1, 1, 1)>(dbl[din], kernel);
  }

  write(a_handle, scratch, checkpointTagsKey);
}
#endif

#ifdef CH_USE_HDF5
void
Driver::writeCheckpointRealmLoads(HDF5Handle& a_handle, const int a_level)
{
  CH_TIME("Driver::writeCheckpointRealmLoads(HDF5Handle, int)");
  if (m_verbosity > 5) {
    pout() << "Driver::writeCheckpointRealmLoads(HDF5Handle, int)" << endl;
  }

  // The loads are written as one table per realm with one entry per box, in the order of the boxes in the layout.
  // getCheckpointLoads returns the loads of all boxes on every rank, so the table is written from the master rank.
  for (const auto& r : m_amr->getRealms()) {
    Vector<long int> loads = m_timeStepper->getCheckpointLoads(r, a_level);

    write_vect_to_header(a_handle, loads.stdVector(), H5T_NATIVE_LONG, r + checkpointLoadsSuffix);
  }
}
#endif

#ifdef CH_USE_HDF5
void
Driver::readCheckpointFile(const std::string& a_restartFile)
{
  CH_TIME("Driver::readCheckpointFile(string)");
  if (m_verbosity > 0) {
    pout() << "Driver::readCheckpointFile(string)" << endl;
  }

  // Time stepper can register realms immediately.
  m_timeStepper->registerRealms();

  // Read the header that was written by new_readCheckpointFile
  HDF5Handle     handle_in(a_restartFile, HDF5Handle::OPEN_RDONLY);
  HDF5HeaderData header;
  header.readFromFile(handle_in);

  m_time     = header.m_real["time"];
  m_dt       = header.m_real["dt"];
  m_timeStep = header.m_int["step"];

  // The coarsest spacing per direction, or the one spacing of a checkpoint written before the spacing could differ
  // between directions.
  const RealVect coarsestDx = (header.m_realvect.find("coarsest_dx") != header.m_realvect.end())
                                ? header.m_realvect["coarsest_dx"]
                                : header.m_real["coarsest_dx"] * RealVect::Unit;

  const int baseLevel   = 0;
  const int finestLevel = header.m_int["finestLevel"];
  const int prevMaxEB   = header.m_int["finest_eb_lvl"];

  if (prevMaxEB != m_amr->getMaxEbDepth()) {
    const std::string err = "Driver::readCheckpointFile -- max EB level changed. Proceed at your own peril";

    MayDay::Warning(err.c_str());
  }

  // A checkpoint is read in the coordinate system it was written in. Files without the key are Cartesian.
  const std::string checkpointCoordinates = (header.m_string.find(coordinateSystemKey) != header.m_string.end())
                                              ? header.m_string[coordinateSystemKey]
                                              : std::string("cartesian");

  if (checkpointCoordinates != Measure::coordinateSystem()) {
    MayDay::Error(("Driver::readCheckpointFile -- the checkpoint file was written in " + checkpointCoordinates +
                   " coordinates, and this build uses " + Measure::coordinateSystem() + " coordinates")
                    .c_str());
  }

  // The solver data is read in the format the file was written in: batched, or one data set per variable.
  const bool perVariableFormat = header.m_int.find(batchedCheckpointKey) == header.m_int.end();

  // Get the names of the realms that were checkpointed. This is a part of the HDF header, where each realm is written
  // with its name as both key and value. The header also carries other strings, such as the git description of the
  // writing executable and the polyhedral graph file, which are not realms -- taking one for a realm would send
  // readCheckpointRealmLoads looking for a loads data set named after the value, which does not exist.
  std::map<std::string, Vector<Vector<long int>>> checkpointedLoads;
  for (const auto& s : header.m_string) {
    if (s.first == s.second) {
      checkpointedLoads.emplace(s.second, Vector<Vector<long int>>());
    }
  }

  // Get then names of the realms that will be used for simulations. These are not necessarily the same because users
  // can restart with a different number of realms. If the user uses a new realm, the computational load is taken as
  // the primal realm load, i.e. volume-based.
  std::map<std::string, Vector<Vector<long int>>> simulationLoads;
  for (const auto& iRealm : m_amr->getRealms()) {
    simulationLoads.emplace(iRealm, Vector<Vector<long int>>());
  }

  // Print checkpointed Realm names.
  if (m_verbosity > 2) {
    pout() << "Driver::readCheckpointFile - checked Realms are: ";
    for (const auto& r : checkpointedLoads) {
      pout() << '"' << r.first << '"' << "\t";
    }
    pout() << endl;
  }

  m_timeStepper->readCheckpointHeader(header);

  // Abort if base resolution has changed.
  if (coarsestDx != m_amr->getDx()[0]) {
    MayDay::Error(
      "Driver::readCheckpointFile - coarsestDx != dx[0], did you change the base level resolution when restarting?!?");
  }

  // Read in grids. If the file has no grids then something has gone wrong.
  Vector<Vector<Box>> boxes(1 + finestLevel);
  for (int lvl = 0; lvl <= finestLevel; lvl++) {
    handle_in.setGroupToLevel(lvl);

    const int status = read(handle_in, boxes[lvl]);

    if (status != 0) {
      MayDay::Error("Driver::readCheckpointFile - file has no grids");
    }
  }

  // Read in the computational loads from the HDF5 file.
  for (auto& r : checkpointedLoads) {
    const std::string&        realmName  = r.first;
    Vector<Vector<long int>>& realmLoads = r.second;

    realmLoads.resize(1 + finestLevel);
    for (int lvl = 0; lvl <= finestLevel; lvl++) {
      realmLoads[lvl].resize(boxes[lvl].size(), 0L);

      this->readCheckpointRealmLoads(realmLoads[lvl], handle_in, realmName, lvl);
    }
  }

  // In case we restart with more or fewer realms, we need to decide how to assign the computational loads. If the realm
  // was a new realm we may not have the computational loads for that. in that case we take the computational loads from
  // the primal realm which we know is always there.
  for (auto& s : simulationLoads) {

    const std::string&        curRealm = s.first;
    Vector<Vector<long int>>& curLoads = s.second;

    // For every realm in the restarted simulation, check if there was an equivalent checkpointed realm. If there was,
    // fetch the loads from that realm.
    bool foundCheckedLoads = false;
    for (const auto& c : checkpointedLoads) {
      if (curRealm == c.first) {
        foundCheckedLoads = true;
      }
    }

    CH_assert(checkpointedLoads.count(Realm::Primal) > 0);

    curLoads = (foundCheckedLoads) ? checkpointedLoads.at(curRealm) : checkpointedLoads.at(Realm::Primal);
  }

  // Define AmrMesh and Realms.
  m_amr->setFinestLevel(finestLevel);
  m_amr->setGrids(boxes, simulationLoads);

  // Instantiate solvers and register operators
  m_timeStepper->setupSolvers();
  m_timeStepper->registerOperators();
  m_timeStepper->synchronizeSolverTimes(m_timeStep, m_time, m_dt);
  m_amr->regridOperators(baseLevel);
  m_timeStepper->allocate();

  // Allocate internal stuff (e.g. space for tags)
  this->allocateInternals();

  // Go through level by level and have solvers extract their data
  for (int lvl = 0; lvl <= m_amr->getFinestLevel(); lvl++) {
    handle_in.setGroupToLevel(lvl);

    // Time stepper declares the solver data, which is then read.
    CheckpointData checkpointData(m_amr, lvl, perVariableFormat);

    m_timeStepper->readCheckpointData(checkpointData, lvl);

    checkpointData.readFromFile(handle_in);

    // Read in internal data
    readCheckpointLevel(handle_in, lvl);
  }

  // Close input file
  handle_in.close();

  if (m_verbosity > 0) {
    pout() << "Driver::readCheckpointFile(string) -- DONE!" << endl;
  }
}
#endif

#ifdef CH_USE_HDF5
void
Driver::readCheckpointLevel(HDF5Handle& a_handle, const int a_level)
{
  CH_TIME("Driver::readCheckpointLevel(HDF5Handle, int)");
  if (m_verbosity > 5) {
    pout() << "Driver::readCheckpointLevel(HDF5Handle, int)" << endl;
  }

  const DisjointBoxLayout& dbl  = m_amr->getGrids(m_realm)[a_level];
  const DataIterator&      dit  = dbl.dataIterator();
  const int                nbox = dit.size();

  // Checkpoint files hold the tags either as integer mesh data, with 1 in tagged cells, or, in older files, as
  // floating-point EB mesh data with 1.0 in tagged cells. The data set name tells them apart.
  const std::string tagsData = std::string(checkpointTagsKey) + ":datatype=0";

  if (H5Lexists(a_handle.groupID(), tagsData.c_str(), H5P_DEFAULT) > 0) {
    LevelData<BaseFab<int>> scratch(dbl, 1, IntVect::Zero);

    read<BaseFab<int>>(a_handle, scratch, checkpointTagsKey, dbl, Interval(0, 0), false);

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      DenseIntVectSet&    taggedCells = (*m_tags[a_level])[din];
      const BaseFab<int>& scratchFAB  = scratch[din];

      auto kernel = [&](const IntVect& iv) -> void {
        if (scratchFAB(iv, 0) > 0) {
          taggedCells |= iv;
        }
      };

      // Not vectorizable: data-dependent DenseIntVectSet insertion (loop-carried). One-time checkpoint read.
      BoxLoops::loop<D_DECL(1, 1, 1)>(dbl[din], kernel);
    }
  }
  else {
    const EBISLayout& ebisl = m_amr->getEBISLayout(m_realm, phase::gas)[a_level];

    LevelData<EBCellFAB> scratch(dbl, 1, IntVect::Zero, EBCellFactory(ebisl));
    DataOps::setValue(scratch, 0.0);

    read<EBCellFAB>(a_handle, scratch, legacyCheckpointTagsKey, dbl, Interval(0, 0), false);

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      DenseIntVectSet& taggedCells = (*m_tags[a_level])[din];
      FArrayBox&       scratchFAB  = scratch[din].getFArrayBox();

      auto kernel = [&](const IntVect& iv) -> void {
        if (scratchFAB(iv, 0) > 0.9999) {
          taggedCells |= iv;
        }
      };

      // Not vectorizable: data-dependent DenseIntVectSet insertion (loop-carried). One-time checkpoint read.
      BoxLoops::loop<D_DECL(1, 1, 1)>(dbl[din], kernel);
    }
  }
}
#endif

#ifdef CH_USE_HDF5
void
Driver::readCheckpointRealmLoads(Vector<long int>&  a_loads,
                                 HDF5Handle&        a_handle,
                                 const std::string& a_realm,
                                 const int          a_level)
{
  CH_TIME("Driver::readCheckpointRealmLoads(Vector<long int>, HDF5Handle, string, int)");
  if (m_verbosity > 5) {
    pout() << "Driver::readCheckpointRealmLoads((Vector<long int>, HDF5Handle, string, int))" << endl;
  }

  // Checkpoint files hold the loads either as a table with one entry per box or, in older files, as mesh data with the
  // load of a box in all of its cells. The data set name tells them apart.
  const std::string tableName = a_realm + checkpointLoadsSuffix;

  // The table sits in the level group. The current group is restored afterwards.
  const std::string currentGroup = a_handle.getGroup();

  a_handle.setGroupToLevel(a_level);

  const bool foundTable = H5Lexists(a_handle.groupID(), tableName.c_str(), H5P_DEFAULT) > 0;

  if (foundTable) {
    read_vect_from_header(a_handle, a_loads.stdVector(), H5T_NATIVE_LONG, tableName);
  }

  a_handle.setGroup(currentGroup);

  if (foundTable) {
    return;
  }

  // Mesh data layout: every cell of a box holds the load of the box.
  const std::string str = a_realm + legacyCheckpointLoadsSuffix;

#ifdef CH_MPI
  const int                 nBoxes   = static_cast<int>(a_loads.size());
  const std::pair<int, int> beginEnd = ParallelOps::partition(nBoxes);

  for (int i = 0; i < nBoxes; i++) {
    a_loads[i] = 0L;
  }

  for (int ibox = beginEnd.first; ibox <= beginEnd.second; ibox++) {
    FArrayBox fab;

    readFArrayBox(a_handle, fab, a_level, ibox, Interval(0, 0), str);

    a_loads[ibox] = lround(fab.max());
  }

  ParallelOps::sum(a_loads);
#else
  FArrayBox fab;

  for (int ibox = 0; ibox < a_loads.size(); ibox++) {
    readFArrayBox(a_handle, fab, a_level, ibox, Interval(0, 0), str);

    a_loads[ibox] = lround(fab.max());
  }
#endif
}
#endif

#include <CD_NamespaceFooter.H>
