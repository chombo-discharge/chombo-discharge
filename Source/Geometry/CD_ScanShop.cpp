/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_ScanShop.cpp
 * @brief  Implementation of CD_ScanShop.H
 * @author Robert Marskar
 */

// Std includes
#include <chrono>

// Chombo includes
#include <BRMeshRefine.H>

// Our includes
#include <CD_ScanShop.H>
#include <CD_Case.H>
#include <CD_LoadBalancing.H>
#include <CD_NamespaceHeader.H>

ScanShop::ScanShop(const BaseIF&        a_localGeom,
                   int                  a_verbosity,
                   Real                 a_dx,
                   const RealVect&      a_probLo,
                   const ProblemDomain& a_finestDomain,
                   const ProblemDomain& a_scanLevel,
                   int                  a_ebGhost,
                   Real                 a_thrshdVoF)
  : GeometryShop(a_localGeom, a_verbosity, a_dx * RealVect::Unit, a_thrshdVoF),
    m_fileName("ScanShopReport.dat"),
    m_boxSorting(BoxSorting::Morton),
    m_profile(false),
    m_distanceSkip(false),
    m_ebGhost(a_ebGhost),
    m_baseIF(&a_localGeom),
    m_hasScanLevel(false)
{

  CH_TIME("ScanShop::ScanShop(BaseIF, int, Real, RealVect, ProblemDomain, ProblemDomain, int, Real)");

  // EBISLevel doesn't give resolution, origin, and problem domains through makeGrids, so we
  // need to construct these here, and then extract the proper resolution when we actually call makeGrids
  ScanShop::makeDomains(a_dx, a_probLo, a_finestDomain, a_scanLevel);

  // These are settings that I want to hide from the user.
  const Case::Json block = Case::active().block("geometry.scan", ScanShop::options(), "ScanShop");

  m_profile      = ScanShop::options().value<bool>(block, "profile");
  m_distanceSkip = ScanShop::options().value<bool>(block, "distance_skip");

  const std::string str = ScanShop::options().value<std::string>(block, "box_sorting");

  if (str == "none") {
    m_boxSorting = BoxSorting::None;
  }
  else if (str == "std") {
    m_boxSorting = BoxSorting::Std;
  }
  else if (str == "morton") {
    m_boxSorting = BoxSorting::Morton;
  }
  else if (str == "hilbert") {
    m_boxSorting = BoxSorting::Hilbert;
  }
  else if (str == "shuffle") {
    m_boxSorting = BoxSorting::Shuffle;
  }

  m_timer = Timer("ScanShop");
}

const Options&
ScanShop::options()
{
  static const Options table = Options("scan", "Options of the chombo-discharge geometry generator")
                                 .add<bool>("profile",
                                            "Write the time spent in each step of the chombo-discharge geometry "
                                            "generation to pout and to ScanShopReport.dat")
                                 .defaultValue(false)
                                 .advanced()
                                 .add<bool>("distance_skip",
                                            "Skip cells whose distance from the surface, read from the implicit "
                                            "function, shows that they hold no cut cell. Correct only for functions "
                                            "that never overstate the distance to the surface; set it to false for "
                                            "geometries with Perlin noise")
                                 .defaultValue(true)
                                 .advanced()
                                 .add<std::string>("box_sorting",
                                                   "Order of the geometry boxes before they are distributed to ranks, "
                                                   "with the same choices as mesh.box_sorting. 'shuffle' can balance "
                                                   "the generation better when the cut cells cluster")
                                 .defaultValue(std::string("morton"))
                                 .choices({"none", "std", "morton", "hilbert", "shuffle"})
                                 .advanced();

  return table;
}

ScanShop::~ScanShop()
{
  CH_TIME("ScanShop::~ScanShop()");

  if (m_profile) {
    m_timer.writeReportToFile(m_fileName);
    m_timer.eventReport(pout(), false);
  }
}

void
ScanShop::setProfileFileName(std::string a_fileName)
{
  m_fileName = std::move(a_fileName);

  m_timer = Timer(m_fileName);
}

void
ScanShop::makeDomains(Real                 a_dx,
                      const RealVect&      a_probLo,
                      const ProblemDomain& a_finestDomain,
                      const ProblemDomain& a_scanLevel)
{
  CH_TIME("ScanShop::makeDomains(Real, RealVect, ProblemDomain, ProblemDomain)");

  m_probLo = a_probLo;

  m_dx.resize(0);
  m_domains.resize(0);

  m_dx.push_back(a_dx);
  m_domains.push_back(a_finestDomain);

  const int ref = 2;
  for (int lvl = 0;; lvl++) {
    Real          dx     = m_dx[lvl];
    ProblemDomain domain = m_domains[lvl];

    if (a_scanLevel.domainBox() == domain.domainBox()) {
      m_scanLevel = lvl;
    }

    if (domain.domainBox().coarsenable(ref)) {
      domain.coarsen(ref);
      dx *= ref;

      m_dx.push_back(dx);
      m_domains.push_back(domain);
    }
    else {
      break;
    }
  }

  // These will be built when they are needed.
  m_grids.resize(m_domains.size());
  m_boxMap.resize(m_domains.size());
  m_hasThisLevel.resize(m_domains.size(), false);
}

void
ScanShop::makeGrids(const ProblemDomain& a_domain,
                    DisjointBoxLayout&   a_grids,
                    const int&           a_maxGridSize,
                    const int& /*a_maxIrregGridSize*/)
{
  CH_TIME("ScanShop::makeGrids(ProblemDomain, DisjointBoxLayout, int, int)");
  m_timer.startEvent("Make grids");

  // Build the scan level first
  if (!m_hasScanLevel) {
    m_timer.startEvent("Build coarse");
    for (int lvl = static_cast<int>(m_domains.size()) - 1; lvl >= m_scanLevel; lvl--) {
      ScanShop::buildCoarseLevel(lvl, a_maxGridSize); // Coarser levels built in the same way as the scan level
    }
    m_timer.stopEvent("Build coarse");
    m_timer.startEvent("Build fine");
    ScanShop::buildFinerLevels(m_scanLevel, a_maxGridSize); // Traverse towards finer levels
    m_timer.stopEvent("Build fine");

    m_hasScanLevel = true;
  }

  // Find the level corresponding to a_domain
  int whichLevel = -1;
  for (int lvl = 0; lvl < m_domains.size(); lvl++) {
    if (m_domains[lvl].domainBox() == a_domain.domainBox()) {
      whichLevel = lvl;
      break;
    }
  }
  CH_assert(whichLevel >= 0);

  if (m_hasThisLevel[whichLevel]) {
    a_grids = m_grids[whichLevel];
  }
  else {
    // Development code. Break up a_domnain in a_maxGridSize chunks, load balance trivially and return the dbl

    MayDay::Warning(
      "ScanShop::makeGrids -- decomposing by breaking up the domain into maxGridSize chunks. This should not happen!");

    Vector<Box> boxes;
    Vector<int> procs;

    domainSplit(a_domain, boxes, a_maxGridSize);
    LoadBalancing::sort(boxes, m_boxSorting);

    // Set proxy loads
    const Vector<long int> loads(boxes.size(), 1);

    Loads rankLoads;
    rankLoads.resetLoads();

    LoadBalancing::makeBalance(procs, rankLoads, loads, boxes);

    a_grids.define(boxes, procs, a_domain);
  }

  m_timer.stopEvent("Make grids");
}

void
ScanShop::buildCoarseLevel(int a_level, int a_maxGridSize)
{
  CH_TIME("ScanShop::buildCoarseLevel(int, int)");

  // This function does the following:
  // 1. Break up the domain into chunks of max size a_maxGridSize and load balance them based on their volumes.
  // 2. Search through all the boxes and label them as regular/covered/irregular.
  // 3. Call defineLevel which creates a "map" of the grid boxes.

  Vector<Box> boxes;
  Vector<int> procs;
  domainSplit(m_domains[a_level], boxes, a_maxGridSize);

  const Vector<long int> loads(boxes.size(), 1);

  Loads rankLoads;
  rankLoads.resetLoads();

  LoadBalancing::makeBalance(procs, rankLoads, loads, boxes);

  // 2.
  DisjointBoxLayout dbl(boxes, procs, m_domains[a_level]);

  Vector<Box> coveredBoxes;
  Vector<Box> cutCellBoxes;
  Vector<Box> regularBoxes;

  const DataIterator& dit = dbl.dataIterator();

  const int nbox = dit.size();
#pragma omp parallel
  {

    Vector<Box> localCoveredBoxes;
    Vector<Box> localCutCellBoxes;
    Vector<Box> localRegularBoxes;

#pragma omp for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box box      = dbl[din];
      const Box grownBox = grow(box, m_ebGhost) & m_domains[a_level];

      const bool isRegular = ScanShop::isRegular(grownBox, m_probLo, m_dx[a_level]);
      const bool isCovered = ScanShop::isCovered(grownBox, m_probLo, m_dx[a_level]);

      if (isCovered && !isRegular) {
        localCoveredBoxes.push_back(box);
      }
      else if (isRegular && !isCovered) {
        localRegularBoxes.push_back(box);
      }
      else if (!isRegular && !isCovered) {
        localCutCellBoxes.push_back(box);
      }
      else {
        MayDay::Error("ScanShop::buildCoarseLevel - logic bust");
      }
    }

#pragma omp critical
    {
      coveredBoxes.append(localCoveredBoxes);
      cutCellBoxes.append(localCutCellBoxes);
      regularBoxes.append(localRegularBoxes);
    }
  }

  this->defineLevel(coveredBoxes, regularBoxes, cutCellBoxes, a_level);

  m_hasThisLevel[a_level] = true;
}

void
ScanShop::buildFinerLevels(int a_coarserLevel, int a_maxGridSize)
{
  CH_TIME("ScanShop::buildFinerLevels(int, int)");

  if (a_coarserLevel > 0) {

    m_timer.startEvent("Fine from coar");
    const int coarLvl = a_coarserLevel;
    const int fineLvl = coarLvl - 1;

    // Find out which boxes were covered/regular/cut on the coarse level. Every box that had cut-cells
    // is split up into new boxes. We will redo these boxes later.
    const DisjointBoxLayout& dblCoar = m_grids[coarLvl];
    const DataIterator&      dit     = dblCoar.dataIterator();

    Vector<Box> coveredBoxes;
    Vector<Box> regularBoxes;
    Vector<Box> cutCellBoxes;

    const int nbox = dit.size();
#pragma omp parallel
    {

      Vector<Box> localCoveredBoxes;
      Vector<Box> localRegularBoxes;
      Vector<Box> localCutCellBoxes;

#pragma omp for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        const Box coarBox = dblCoar[din];
        const Box fineBox = refine(coarBox, 2);

        const GeometryService::InOut& boxType = (*m_boxMap[coarLvl])[din];

        if (boxType == GeometryService::Covered) {
          localCoveredBoxes.push_back(fineBox);
        }
        else if (boxType == GeometryService::Regular) {
          localRegularBoxes.push_back(fineBox);
        }
        else if (boxType == GeometryService::Irregular) {
          Vector<Box> boxes;
          domainSplit(fineBox, boxes, a_maxGridSize, a_maxGridSize);

          for (const auto& box : boxes.stdVector()) {
            const Box grownBox = grow(box, m_ebGhost) & m_domains[fineLvl];

            const bool isRegular = ScanShop::isRegular(grownBox, m_probLo, m_dx[fineLvl]);
            const bool isCovered = ScanShop::isCovered(grownBox, m_probLo, m_dx[fineLvl]);

            if (isCovered) {
              localCoveredBoxes.push_back(box);
            }
            else if (isRegular) {
              localRegularBoxes.push_back(box);
            }
            else if (!isRegular && !isCovered) {
              localCutCellBoxes.push_back(box);
            }
            else {
              MayDay::Error("ScanShop::buildFinerLevels - logic bust!");
            }
          }
        }
      }

#pragma omp critical
      {
        coveredBoxes.append(localCoveredBoxes);
        cutCellBoxes.append(localCutCellBoxes);
        regularBoxes.append(localRegularBoxes);
      }
    }
    m_timer.stopEvent("Fine from coar");

    m_timer.startEvent("Define level");
    this->defineLevel(coveredBoxes, regularBoxes, cutCellBoxes, fineLvl);
    m_timer.stopEvent("Define level");

    m_hasThisLevel[fineLvl] = true;

    // Now recurse into finer levels.
    ScanShop::buildFinerLevels(fineLvl, a_maxGridSize);
  }
}

void
ScanShop::defineLevel(Vector<Box>& a_coveredBoxes,
                      Vector<Box>& a_regularBoxes,
                      Vector<Box>& a_cutCellBoxes,
                      int          a_level)
{
  CH_TIME("ScanShop::defineLevel");

  // Gather boxes and loads for regular/covered and cut-cell regions.
  m_timer.startEvent("Gather boxes");
  LoadBalancing::gatherBoxes(a_coveredBoxes);
  LoadBalancing::gatherBoxes(a_regularBoxes);
  LoadBalancing::gatherBoxes(a_cutCellBoxes);
  m_timer.stopEvent("Gather boxes");

  // This is needed because when we join the regular and covered boxes onto the same "load" when we sort them, but we
  // need to have the indexing correctly. For the cut-cell boxes we load balance them independently.
  m_timer.startEvent("Sort boxes");
  const Vector<int> coveredTypes(a_coveredBoxes.size(), 0);
  const Vector<int> regularTypes(a_regularBoxes.size(), 1);
  const Vector<int> cutCellTypes(a_cutCellBoxes.size(), 2);

  Vector<Box> reguCovBoxes;
  Vector<int> reguCovTypes;

  reguCovBoxes.append(a_coveredBoxes);
  reguCovBoxes.append(a_regularBoxes);

  reguCovTypes.append(coveredTypes);
  reguCovTypes.append(regularTypes);

  //   LoadBalancing::sort(  reguCovBoxes, reguCovTypes, m_boxSorting); Don't need to sort these, I think.
  // We don't need to track the "type" for cut-cell boxes because this call only sorts one type of box.
  LoadBalancing::sort(a_cutCellBoxes, m_boxSorting);
  m_timer.stopEvent("Sort boxes");

  // Load balance the boxes - we do not care about accumulated load imbalance across levels here. If it becomes
  // a problem (never has been in the past) we can easily add accumulated load factor.
  m_timer.startEvent("Make balance");
  const Vector<long> reguCovLoads(reguCovBoxes.size(), 1L);
  const Vector<long> cutCellLoads(a_cutCellBoxes.size(), 1L);

  Vector<int> reguCovProcs;
  Vector<int> cutCellProcs;

  Loads rankLoads1;
  Loads rankLoads2;

  rankLoads1.resetLoads();
  rankLoads2.resetLoads();

  LoadBalancing::makeBalance(reguCovProcs, rankLoads1, reguCovLoads, reguCovBoxes);
  LoadBalancing::makeBalance(cutCellProcs, rankLoads2, cutCellLoads, a_cutCellBoxes);
  m_timer.stopEvent("Make balance");

  // We load balanced the regular/covered and cut-cell regions independently, but now we need to create a box-to-rank
  // map that is usable by Chombo's DisjointBoxLayout.
  m_timer.startEvent("Vector append");
  Vector<Box> allBoxes;
  Vector<int> allProcs;
  Vector<int> allTypes;

  allBoxes.append(reguCovBoxes);
  allBoxes.append(a_cutCellBoxes);

  allProcs.append(reguCovProcs);
  allProcs.append(cutCellProcs);

  allTypes.append(reguCovTypes);
  allTypes.append(cutCellTypes);
  m_timer.stopEvent("Vector append");

  // This is something that I fucking HATE, but DisjointBoxLayout sorts the boxes using lexicographical sorting, and we
  // must do the same if we want to be able to globally index correctly into the box types. So, create a view of the
  // boxes and box types that is consistent with what we will have in the DataIterator. This means that we must
  // lexicographically sort the boxes.
  m_timer.startEvent("Lexi-sort");
  const std::vector<std::pair<Box, int>> sortedBoxesAndTypes = this->getSortedBoxesAndTypes(allBoxes, allTypes);
  m_timer.stopEvent("Lexi-sort");

  // Define shit.
  m_timer.startEvent("Define grids");
  m_grids[a_level] = DisjointBoxLayout(allBoxes, allProcs, m_domains[a_level]);
  m_timer.stopEvent("Define grids");
  m_timer.startEvent("Define map");
  m_boxMap[a_level] = RefCountedPtr<LayoutData<GeometryService::InOut>>(
    new LayoutData<GeometryService::InOut>(m_grids[a_level]));
  m_timer.stopEvent("Define map");

  m_timer.startEvent("Set box types");
  const DataIterator& dit = m_grids[a_level].dataIterator();

  const int nbox = dit.size();
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box box  = sortedBoxesAndTypes[din.intCode()].first;
    const int type = sortedBoxesAndTypes[din.intCode()].second;

    // This is an error.
    if (box != m_grids[a_level][din]) {
      MayDay::Error("ScanShop::defineLevel -- logic bust, boxes should be the same!");
    }

    // Otherwise we are fine, set the map to what it should be.
    if (type == 0) {
      (*m_boxMap[a_level])[din] = GeometryService::Covered;
    }
    else if (type == 1) {
      (*m_boxMap[a_level])[din] = GeometryService::Regular;
    }
    else if (type == 2) {
      (*m_boxMap[a_level])[din] = GeometryService::Irregular;
    }
    else {
      MayDay::Error("ScanShop::defineLevel - logic bust, did not find type!");
    }
  }

  if (m_profile) {
    pout() << "ScanShop::defineLevel  domain = " << m_domains[a_level] << ":" << endl
           << "\t Covered  boxes = " << a_coveredBoxes.size() << endl
           << "\t Regular  boxes = " << a_regularBoxes.size() << endl
           << "\t Cut-cell boxes = " << a_cutCellBoxes.size() << endl
           << endl;
  }

  m_timer.stopEvent("Set box types");
}

GeometryService::InOut
ScanShop::InsideOutside(const Box&           a_region,
                        const ProblemDomain& a_domain,
                        const RealVect&      a_probLo,
                        const Real&          a_dx,
                        const DataIndex&     a_dit) const
{
  CH_TIME("ScanShop::InsideOutSide(Box, ProblemDomain, RealVect, Real, DataIndex)");

  // Find the level corresponding to a_domain
  int  whichLevel = -1;
  bool foundLevel = false;
  for (int lvl = 0; lvl < m_domains.size(); lvl++) {
    if (m_domains[lvl].domainBox() == a_domain.domainBox()) {
      whichLevel = lvl;
      foundLevel = true;
      break;
    }
  }

  // A strang but true thing. This function is used in EBISLevel::simplifyGraphFromGeo and that function can send in
  // a_domain and a_dx on different levels....
  ProblemDomain domain;
  if (a_dx < m_dx[whichLevel] && whichLevel > 0) {
    domain = m_domains[whichLevel - 1];

    MayDay::Error("ScanShop::InsideOutside - logic bust 1");
  }

  GeometryService::InOut ret;

  if (foundLevel && m_hasThisLevel[whichLevel]) {
    ret = (*m_boxMap[whichLevel])[a_dit];
  }
  else {
    MayDay::Error("ScanShop::InsideOutSide -- logic bust 2");

    ret = GeometryService::InsideOutside(a_region, domain, a_probLo, a_dx, a_dit);
  }

  return ret;
}

void
ScanShop::fillGraph(BaseFab<int>&        a_regIrregCovered,
                    Vector<IrregNode>&   a_nodes,
                    const Box&           a_validRegion,
                    const Box&           a_ghostRegion,
                    const ProblemDomain& a_domain,
                    const RealVect&      a_probLo,
                    const Real&          a_dx,
                    const DataIndex&     a_di) const
{
  CH_TIME("ScanShop::fillGraph");

  if (m_profile) {
    m_timer.startEvent("Fill graph");
  }

  GeometryShop::fillGraph(a_regIrregCovered, a_nodes, a_validRegion, a_ghostRegion, a_domain, a_probLo, a_dx, a_di);

  if (m_profile) {
    m_timer.stopEvent("Fill graph");
  }
}

#include <CD_NamespaceFooter.H>
#include <utility>
