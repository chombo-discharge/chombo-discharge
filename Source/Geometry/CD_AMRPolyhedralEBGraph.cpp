/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_AMRPolyhedralEBGraph.cpp
 * @brief  Implementation of CD_AMRPolyhedralEBGraph.H
 * @author Robert Marskar
 */

// Std includes
#include <algorithm>
#include <numeric>

// Chombo includes
#include <BoxIterator.H>
#include <CH_assert.H>
#include <CH_Timer.H>
#include <MayDay.H>

// Our includes
#include <CD_AMRPolyhedralEBGraph.H>
#include <CD_PolyhedralEBGraph.H>
#include <CD_CutCellBody.H>
#include <CD_NamespaceHeader.H>

AMRPolyhedralEBGraph::AMRPolyhedralEBGraph() noexcept
{
  m_isDefined       = false;
  m_ghost           = 0;
  m_numSourceLevels = 0;
}

AMRPolyhedralEBGraph::~AMRPolyhedralEBGraph() noexcept
{}

template <class T>
void
AMRPolyhedralEBGraph::allocate(std::vector<std::vector<RefCountedPtr<LayoutData<T>>>>& a_data,
                               const std::vector<DisjointBoxLayout>&                   a_grids,
                               const int                                               a_numSourceLevels)
{
  CH_TIME("AMRPolyhedralEBGraph::allocate");

  a_data.assign(a_grids.size(), {});

  for (std::size_t i = 0; i < a_grids.size(); i++) {
    a_data[i].resize(a_numSourceLevels);

    for (int lvl = 0; lvl < a_numSourceLevels; lvl++) {
      a_data[i][lvl] = RefCountedPtr<LayoutData<T>>(new LayoutData<T>(a_grids[i]));
    }
  }
}

void
AMRPolyhedralEBGraph::define(const std::vector<DisjointBoxLayout>& a_grids,
                             const std::vector<ProblemDomain>&     a_domains,
                             const std::vector<int>&               a_geometryLevels,
                             const int                             a_numSourceLevels,
                             const int                             a_ghost,
                             const std::function<GeometryService::InOut(const Box&, const ProblemDomain&)>& a_classify)
{
  CH_TIME("AMRPolyhedralEBGraph::define");

  CH_assert(a_grids.size() == a_domains.size());
  CH_assert(a_grids.size() == a_geometryLevels.size());
  CH_assert(a_numSourceLevels >= 0);
  CH_assert(a_ghost >= 0);

  m_grids           = a_grids;
  m_domains         = a_domains;
  m_geometryLevels  = a_geometryLevels;
  m_numSourceLevels = a_numSourceLevels;
  m_ghost           = a_ghost;
  m_classify        = a_classify;

  allocate(m_pieces, a_grids, a_numSourceLevels);
  allocate(m_pieceOffsets, a_grids, a_numSourceLevels);
  allocate(m_states, a_grids, a_numSourceLevels);
  allocate(m_surfaceCells, a_grids, a_numSourceLevels);
  allocate(m_surfaces, a_grids, a_numSourceLevels);
  allocate(m_faceOverrides, a_grids, a_numSourceLevels);
  allocate(m_binSize, a_grids, a_numSourceLevels);
  allocate(m_binBox, a_grids, a_numSourceLevels);
  allocate(m_binOffsets, a_grids, a_numSourceLevels);
  allocate(m_binPieces, a_grids, a_numSourceLevels);

  for (std::size_t i = 0; i < a_grids.size(); i++) {
    for (int lvl = 0; lvl < a_numSourceLevels; lvl++) {
      const DataIterator& dit  = a_grids[i].dataIterator();
      const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        (*m_pieceOffsets[i][lvl])[din].assign(1, 0);
      }
    }
  }

  m_isDefined = true;
}

bool
AMRPolyhedralEBGraph::isDefined() const noexcept
{
  return m_isDefined;
}

int
AMRPolyhedralEBGraph::getNumLevels() const noexcept
{
  return static_cast<int>(m_grids.size());
}

int
AMRPolyhedralEBGraph::getNumSourceLevels() const noexcept
{
  return m_numSourceLevels;
}

int
AMRPolyhedralEBGraph::getGhost() const noexcept
{
  return m_ghost;
}

const DisjointBoxLayout&
AMRPolyhedralEBGraph::getGrids(const int a_level) const noexcept
{
  CH_assert(a_level >= 0 && a_level < static_cast<int>(m_grids.size()));

  return m_grids[a_level];
}

const ProblemDomain&
AMRPolyhedralEBGraph::getDomain(const int a_level) const noexcept
{
  CH_assert(a_level >= 0 && a_level < static_cast<int>(m_grids.size()));

  return m_domains[a_level];
}

int
AMRPolyhedralEBGraph::getGeometryLevel(const int a_level) const noexcept
{
  CH_assert(a_level >= 0 && a_level < static_cast<int>(m_grids.size()));

  return m_geometryLevels[a_level];
}

void
AMRPolyhedralEBGraph::getCutCells(std::vector<PolyhedralEB::CutCellDescription>& a_cells,
                                  const int                                      a_level,
                                  const DataIndex&                               a_dit,
                                  const IntVect&                                 a_cell) const
{
  CH_assert(m_isDefined);
  CH_assert(a_level >= 0 && a_level < static_cast<int>(m_grids.size()));

  a_cells.clear();

  const int geometryLevel = m_geometryLevels[a_level];

  for (int lvl = 0; lvl < m_numSourceLevels; lvl++) {
    const std::vector<Box>& pieces = this->getPieces(a_level, a_dit, lvl);

    if (pieces.empty()) {
      continue;
    }

    if (lvl == geometryLevel) {
      if (this->getSourceState(a_level, a_dit, lvl, a_cell) == PolyhedralEBGraph::s_cut) {
        this->describe(a_cells, a_level, a_dit, lvl, a_cell);
      }
    }
    else if (lvl < geometryLevel) {
      const IntVect ancestor = coarsen(a_cell, 1 << (geometryLevel - lvl));

      if (this->getSourceState(a_level, a_dit, lvl, ancestor) == PolyhedralEBGraph::s_cut) {
        this->describe(a_cells, a_level, a_dit, lvl, ancestor);
      }
    }
    else {
      // Every cut cell of the finer level under this one. A cut cell holds a surface, and the cells that hold one are
      // kept in order, so only the stretch of them between the corners of the cells under this one is looked at.
      const Box children = refine(Box(a_cell, a_cell), 1 << (lvl - geometryLevel));

      const std::vector<IntVect>& withSurface = this->getSurfaceCells(a_level, a_dit, lvl);

      const auto first = std::lower_bound(withSurface.begin(),
                                          withSurface.end(),
                                          children.smallEnd(),
                                          PolyhedralEB::CutCellFaceOverrides::precedes);

      for (auto it = first; it != withSurface.end(); ++it) {
        if (PolyhedralEB::CutCellFaceOverrides::precedes(children.bigEnd(), *it)) {
          break;
        }

        if (children.contains(*it) && this->getSourceState(a_level, a_dit, lvl, *it) == PolyhedralEBGraph::s_cut) {
          this->describe(a_cells, a_level, a_dit, lvl, *it);
        }
      }
    }
  }
}

int
AMRPolyhedralEBGraph::getState(const int a_level, const DataIndex& a_dit, const IntVect& a_cell) const
{
  CH_assert(m_isDefined);
  CH_assert(a_level >= 0 && a_level < static_cast<int>(m_grids.size()));
  CH_assert(m_classify);

  const int geometryLevel = m_geometryLevels[a_level];

  bool anyRegular = false;
  bool anyCovered = false;
  bool anyCut     = false;

  // whether a piece of the cell's own level or a coarser one holds the cell, all of it
  bool whole = false;

  const auto take = [&](const int a_state) {
    anyRegular = anyRegular || a_state == PolyhedralEBGraph::s_regular;
    anyCovered = anyCovered || a_state == PolyhedralEBGraph::s_covered;
    anyCut     = anyCut || a_state == PolyhedralEBGraph::s_cut;
  };

  for (int lvl = 0; lvl < m_numSourceLevels; lvl++) {
    const std::vector<Box>& pieces = this->getPieces(a_level, a_dit, lvl);

    if (pieces.empty()) {
      continue;
    }

    if (lvl <= geometryLevel) {
      const int state = this->getSourceState(a_level, a_dit, lvl, coarsen(a_cell, 1 << (geometryLevel - lvl)));

      whole = whole || state != s_unowned;

      take(state);
    }
    else {
      const Box children = refine(Box(a_cell, a_cell), 1 << (lvl - geometryLevel));

      std::vector<int> near;

      this->piecesNear(near, a_level, a_dit, lvl, children);

      for (const int p : near) {
        const Box overlap = pieces[p] & children;

        if (overlap.isEmpty()) {
          continue;
        }

        for (BoxIterator bit(overlap); bit.ok(); ++bit) {
          take(this->getSourceState(a_level, a_dit, lvl, bit()));
        }
      }
    }
  }

  // The part of the cell no piece holds, read from the geometry's boxes at the finest level holding any of it. The box
  // holds a cell only within its ring and outside the finer destination level, which is where nothing is answered. A
  // cell a piece of its own level or a coarser one holds leaves no such part.
  if (!anyCut && !whole && this->holds(a_level, a_dit, a_cell)) {
    int finest = geometryLevel;

    for (int lvl = geometryLevel + 1; lvl < m_numSourceLevels; lvl++) {
      if (!this->getPieces(a_level, a_dit, lvl).empty()) {
        finest = lvl;
      }
    }

    const Box region = (finest > geometryLevel) ? refine(Box(a_cell, a_cell), 1 << (finest - geometryLevel))
                                                : Box(a_cell, a_cell);

    // the destination's own domain when nothing finer holds part of the cell, which may lie past the geometry's levels
    const ProblemDomain onFinest = (finest > geometryLevel) ? refine(m_domains[a_level], 1 << (finest - geometryLevel))
                                                            : m_domains[a_level];

    IntVectSet rest(region);

    for (int lvl = 0; lvl <= std::min(finest, m_numSourceLevels - 1) && !rest.isEmpty(); lvl++) {
      for (const Box& piece : this->getPieces(a_level, a_dit, lvl)) {
        const Box onFinest = refine(piece, 1 << (finest - lvl));

        if (onFinest.intersects(region)) {
          rest -= onFinest;
        }
      }
    }

    if (!rest.isEmpty()) {
      const Vector<Box> boxes = rest.boxes();

      for (int i = 0; i < boxes.size(); i++) {
        const GeometryService::InOut type = m_classify(boxes[i], onFinest);

        anyRegular = anyRegular || type != GeometryService::Covered;
        anyCovered = anyCovered || type != GeometryService::Regular;
      }
    }
  }

  if (anyCut || (anyRegular && anyCovered)) {
    return PolyhedralEBGraph::s_cut;
  }

  if (anyRegular) {
    return PolyhedralEBGraph::s_regular;
  }

  if (anyCovered) {
    return PolyhedralEBGraph::s_covered;
  }

  return s_unowned;
}

bool
AMRPolyhedralEBGraph::holds(const int a_level, const DataIndex& a_dit, const IntVect& a_cell) const
{
  CH_assert(a_level >= 0 && a_level < static_cast<int>(m_grids.size()));

  const ProblemDomain& domain = m_domains[a_level];
  const Box            box    = m_grids[a_level][a_dit];

  if (!(grow(box, m_ghost) & domain.domainBox()).contains(a_cell)) {
    return false;
  }

  if (a_level + 1 < static_cast<int>(m_grids.size())) {
    const int ratio = 1 << (m_geometryLevels[a_level + 1] - m_geometryLevels[a_level]);

    Vector<int> hits;

    m_grids[a_level + 1].intersecting(refine(Box(a_cell, a_cell), ratio), hits);

    if (hits.size() > 0) {
      return false;
    }
  }

  return true;
}

const std::vector<Box>&
AMRPolyhedralEBGraph::getPieces(const int a_level, const DataIndex& a_dit, const int a_sourceLevel) const noexcept
{
  CH_assert(a_level >= 0 && a_level < static_cast<int>(m_grids.size()));
  CH_assert(a_sourceLevel >= 0 && a_sourceLevel < m_numSourceLevels);

  return (*m_pieces[a_level][a_sourceLevel])[a_dit];
}

int
AMRPolyhedralEBGraph::getSourceState(const int        a_level,
                                     const DataIndex& a_dit,
                                     const int        a_sourceLevel,
                                     const IntVect&   a_sourceCell) const
{
  CH_assert(a_level >= 0 && a_level < static_cast<int>(m_grids.size()));
  CH_assert(a_sourceLevel >= 0 && a_sourceLevel < m_numSourceLevels);

  const std::vector<Box>&         pieces  = (*m_pieces[a_level][a_sourceLevel])[a_dit];
  const std::vector<int>&         offsets = (*m_pieceOffsets[a_level][a_sourceLevel])[a_dit];
  const std::vector<signed char>& states  = (*m_states[a_level][a_sourceLevel])[a_dit];

  if (pieces.empty()) {
    return s_unowned;
  }

  const int     binSize    = (*m_binSize[a_level][a_sourceLevel])[a_dit];
  const Box&    binBox     = (*m_binBox[a_level][a_sourceLevel])[a_dit];
  const auto&   binOffsets = (*m_binOffsets[a_level][a_sourceLevel])[a_dit];
  const auto&   binPieces  = (*m_binPieces[a_level][a_sourceLevel])[a_dit];
  const IntVect bin        = coarsen(a_sourceCell, binSize);

  CH_assert(!binOffsets.empty());

  if (!binBox.contains(bin)) {
    return s_unowned;
  }

  const long b = binBox.index(bin);

  for (int k = binOffsets[b]; k < binOffsets[b + 1]; k++) {
    const int p = binPieces[k];

    if (pieces[p].contains(a_sourceCell)) {
      return states[offsets[p] + pieces[p].index(a_sourceCell)];
    }
  }

  return s_unowned;
}

const std::vector<IntVect>&
AMRPolyhedralEBGraph::getSurfaceCells(const int a_level, const DataIndex& a_dit, const int a_sourceLevel) const noexcept
{
  CH_assert(a_level >= 0 && a_level < static_cast<int>(m_grids.size()));
  CH_assert(a_sourceLevel >= 0 && a_sourceLevel < m_numSourceLevels);

  return (*m_surfaceCells[a_level][a_sourceLevel])[a_dit];
}

const PolyhedralEB::CutCellSurface*
AMRPolyhedralEBGraph::getSourceSurface(const int        a_level,
                                       const DataIndex& a_dit,
                                       const int        a_sourceLevel,
                                       const IntVect&   a_sourceCell) const
{
  using PolyhedralEB::CutCellFaceOverrides;

  CH_assert(a_level >= 0 && a_level < static_cast<int>(m_grids.size()));
  CH_assert(a_sourceLevel >= 0 && a_sourceLevel < m_numSourceLevels);

  const std::vector<IntVect>& cells = (*m_surfaceCells[a_level][a_sourceLevel])[a_dit];

  const auto it = std::lower_bound(cells.begin(), cells.end(), a_sourceCell, CutCellFaceOverrides::precedes);

  if (it == cells.end() || *it != a_sourceCell) {
    return nullptr;
  }

  return &(*m_surfaces[a_level][a_sourceLevel])[a_dit][it - cells.begin()];
}

const PolyhedralEB::CutCellFaceOverrides&
AMRPolyhedralEBGraph::getFaceOverrides(const int        a_level,
                                       const DataIndex& a_dit,
                                       const int        a_sourceLevel) const noexcept
{
  CH_assert(a_level >= 0 && a_level < static_cast<int>(m_grids.size()));
  CH_assert(a_sourceLevel >= 0 && a_sourceLevel < m_numSourceLevels);

  return (*m_faceOverrides[a_level][a_sourceLevel])[a_dit];
}

PolyhedralEB::CutCellFaceOverrides&
AMRPolyhedralEBGraph::getFaceOverrides(const int a_level, const DataIndex& a_dit, const int a_sourceLevel) noexcept
{
  CH_assert(a_level >= 0 && a_level < static_cast<int>(m_grids.size()));
  CH_assert(a_sourceLevel >= 0 && a_sourceLevel < m_numSourceLevels);

  return (*m_faceOverrides[a_level][a_sourceLevel])[a_dit];
}

void
AMRPolyhedralEBGraph::addPiece(const int          a_level,
                               const DataIndex&   a_dit,
                               const int          a_sourceLevel,
                               const Box&         a_region,
                               const signed char* a_states)
{
  CH_assert(a_level >= 0 && a_level < static_cast<int>(m_grids.size()));
  CH_assert(a_sourceLevel >= 0 && a_sourceLevel < m_numSourceLevels);

  std::vector<Box>&         pieces  = (*m_pieces[a_level][a_sourceLevel])[a_dit];
  std::vector<int>&         offsets = (*m_pieceOffsets[a_level][a_sourceLevel])[a_dit];
  std::vector<signed char>& states  = (*m_states[a_level][a_sourceLevel])[a_dit];

  pieces.push_back(a_region);
  states.insert(states.end(), a_states, a_states + a_region.numPts());
  offsets.push_back(static_cast<int>(states.size()));
}

void
AMRPolyhedralEBGraph::addSurface(const int                           a_level,
                                 const DataIndex&                    a_dit,
                                 const int                           a_sourceLevel,
                                 const IntVect&                      a_sourceCell,
                                 const PolyhedralEB::CutCellSurface& a_surface)
{
  CH_assert(a_level >= 0 && a_level < static_cast<int>(m_grids.size()));
  CH_assert(a_sourceLevel >= 0 && a_sourceLevel < m_numSourceLevels);

  (*m_surfaceCells[a_level][a_sourceLevel])[a_dit].push_back(a_sourceCell);
  (*m_surfaces[a_level][a_sourceLevel])[a_dit].push_back(a_surface);
}

void
AMRPolyhedralEBGraph::piecesNear(std::vector<int>& a_pieces,
                                 const int         a_level,
                                 const DataIndex&  a_dit,
                                 const int         a_sourceLevel,
                                 const Box&        a_region) const
{
  CH_assert(a_level >= 0 && a_level < static_cast<int>(m_grids.size()));
  CH_assert(a_sourceLevel >= 0 && a_sourceLevel < m_numSourceLevels);

  a_pieces.clear();

  const std::vector<Box>& pieces = (*m_pieces[a_level][a_sourceLevel])[a_dit];

  if (pieces.empty()) {
    return;
  }

  const int   binSize    = (*m_binSize[a_level][a_sourceLevel])[a_dit];
  const Box&  binBox     = (*m_binBox[a_level][a_sourceLevel])[a_dit];
  const auto& binOffsets = (*m_binOffsets[a_level][a_sourceLevel])[a_dit];
  const auto& binPieces  = (*m_binPieces[a_level][a_sourceLevel])[a_dit];

  const Box bins = coarsen(a_region, binSize) & binBox;

  for (BoxIterator bit(bins); bit.ok(); ++bit) {
    const long b = binBox.index(bit());

    for (int k = binOffsets[b]; k < binOffsets[b + 1]; k++) {
      a_pieces.push_back(binPieces[k]);
    }
  }

  std::sort(a_pieces.begin(), a_pieces.end());

  a_pieces.erase(std::unique(a_pieces.begin(), a_pieces.end()), a_pieces.end());
}

void
AMRPolyhedralEBGraph::finish()
{
  CH_TIME("AMRPolyhedralEBGraph::finish");

  CH_assert(m_isDefined);

  using PolyhedralEB::CutCellFaceOverrides;
  using PolyhedralEB::CutCellSurface;

  for (std::size_t i = 0; i < m_grids.size(); i++) {
    for (int lvl = 0; lvl < m_numSourceLevels; lvl++) {
      const DataIterator& dit  = m_grids[i].dataIterator();
      const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        std::vector<IntVect>&        cells    = (*m_surfaceCells[i][lvl])[din];
        std::vector<CutCellSurface>& surfaces = (*m_surfaces[i][lvl])[din];

        std::vector<std::size_t> order(cells.size());

        std::iota(order.begin(), order.end(), 0);

        std::sort(order.begin(), order.end(), [&cells](const std::size_t a_first, const std::size_t a_second) -> bool {
          return CutCellFaceOverrides::precedes(cells[a_first], cells[a_second]);
        });

        std::vector<IntVect>        sortedCells(cells.size());
        std::vector<CutCellSurface> sortedSurfaces(surfaces.size());

        for (std::size_t n = 0; n < order.size(); n++) {
          sortedCells[n]    = cells[order[n]];
          sortedSurfaces[n] = surfaces[order[n]];
        }

        cells.swap(sortedCells);
        surfaces.swap(sortedSurfaces);

        // the pieces' index: bins as wide as the widest piece, so a piece reaches at most two bins a direction
        const std::vector<Box>& pieces = (*m_pieces[i][lvl])[din];

        int& binSize = (*m_binSize[i][lvl])[din];
        Box& binBox  = (*m_binBox[i][lvl])[din];

        std::vector<int>& binOffsets = (*m_binOffsets[i][lvl])[din];
        std::vector<int>& binPieces  = (*m_binPieces[i][lvl])[din];

        binSize = 1;
        binBox  = Box();

        binOffsets.clear();
        binPieces.clear();

        if (pieces.empty()) {
          continue;
        }

        Box hull = pieces[0];

        for (const Box& piece : pieces) {
          hull = minBox(hull, piece);

          for (int d = 0; d < SpaceDim; d++) {
            binSize = std::max(binSize, piece.size(d));
          }
        }

        binBox = coarsen(hull, binSize);

        std::vector<int> counts(binBox.numPts(), 0);

        for (const Box& piece : pieces) {
          for (BoxIterator bit(coarsen(piece, binSize)); bit.ok(); ++bit) {
            counts[binBox.index(bit())]++;
          }
        }

        binOffsets.assign(counts.size() + 1, 0);

        for (std::size_t b = 0; b < counts.size(); b++) {
          binOffsets[b + 1] = binOffsets[b] + counts[b];
        }

        binPieces.assign(binOffsets.back(), -1);

        std::vector<int> fill(binOffsets.begin(), binOffsets.end() - 1);

        for (std::size_t p = 0; p < pieces.size(); p++) {
          for (BoxIterator bit(coarsen(pieces[p], binSize)); bit.ok(); ++bit) {
            binPieces[fill[binBox.index(bit())]++] = static_cast<int>(p);
          }
        }
      }
    }
  }
}

void
AMRPolyhedralEBGraph::describe(std::vector<PolyhedralEB::CutCellDescription>& a_cells,
                               const int                                      a_level,
                               const DataIndex&                               a_dit,
                               const int                                      a_sourceLevel,
                               const IntVect&                                 a_sourceCell) const
{
  using PolyhedralEB::CutCellDescription;
  using PolyhedralEB::CutCellFaceOverrides;

  CH_assert(a_level >= 0 && a_level < static_cast<int>(m_grids.size()));
  CH_assert(a_sourceLevel >= 0 && a_sourceLevel < m_numSourceLevels);

  const PolyhedralEB::CutCellSurface* surface = this->getSourceSurface(a_level, a_dit, a_sourceLevel, a_sourceCell);

  CH_assert(surface != nullptr);

  CutCellDescription description;

  description.m_level   = a_sourceLevel;
  description.m_cell    = a_sourceCell;
  description.m_state   = this->getSourceState(a_level, a_dit, a_sourceLevel, a_sourceCell);
  description.m_surface = *surface;

  // the cell's own entry, copied out of the box's overrides through their linear form
  const CutCellFaceOverrides& overrides = this->getFaceOverrides(a_level, a_dit, a_sourceLevel);

  const int entry = overrides.find(a_sourceCell);

  if (entry >= 0) {
    std::vector<char> buffer(overrides.linearSize(entry));

    overrides.linearOut(buffer.data(), entry);

    description.m_overrides.linearIn(buffer.data(), a_sourceCell);
  }

  a_cells.push_back(description);
}

void
AMRPolyhedralEBGraph::fillNodes(BaseFab<int>&        a_regIrregCovered,
                                Vector<IrregNode>&   a_nodes,
                                long long&           a_numCollapsed,
                                long long&           a_numFiner,
                                const int            a_level,
                                const DataIndex&     a_dit,
                                const BaseFab<bool>& a_compute,
                                const bool           a_cutRing,
                                const RealVect&      a_dx,
                                const RealVect&      a_probLo) const
{
  CH_TIME("AMRPolyhedralEBGraph::fillNodes");

  CH_assert(m_isDefined);

  using PolyhedralEB::CutCellBody;
  using PolyhedralEB::CutCellDescription;

  const ProblemDomain& domain        = this->getDomain(a_level);
  const int            geometryLevel = this->getGeometryLevel(a_level);
  const Box            box           = this->getGrids(a_level)[a_dit];
  const Box            region        = grow(box, 2) & domain.domainBox();
  const Box            nodeRegion    = grow(box, 1) & domain.domainBox();

  // the ring's bodies are read only when the ring is cut, and a ring left alone needs the copy one cell wide
  CH_assert(this->getGhost() >= (a_cutRing ? 2 : 1));
  CH_assert(a_compute.box().contains(region));

  a_regIrregCovered.define(region, 1);
  a_nodes.resize(0);

  // What every cell is, and the body of every cut cell in the region: all of them are known before any node is, since a
  // node reads the cells across its faces, and the bodies of those on its low sides.
  std::vector<IntVect>     cutCells;
  std::vector<CutCellBody> cutBodies;

  // whether each body is that of a cell owned at the box's level, rather than cut from an ancestor
  std::vector<char> cutOwned;

  BaseFab<int> bodyIndex(region, 1);

  bodyIndex.setVal(-1);

  std::vector<CutCellDescription> described;

  CutCellBody body;
  CutCellBody childBody;

  // The bodies of the cells a level coarser than the box's that cells of the region are cut from, each built once and
  // shared by its children, with how many steps on the way down to it fell into more than one piece.
  BaseFab<int> parentIndex(coarsen(region, 2), 1);

  parentIndex.setVal(-1);

  std::vector<CutCellBody> parentBodies;
  std::vector<int>         parentCollapsed;

  for (BoxIterator bit(region); bit.ok(); ++bit) {
    const IntVect iv = bit();

    if (!a_compute(iv, 0)) {
      a_regIrregCovered(iv, 0) = 0;

      continue;
    }

    // beyond the first ghost ring a cell only gives the faces of ghost cells, which a box keeping its own moments drops
    if (!a_cutRing && !nodeRegion.contains(iv)) {
      a_regIrregCovered(iv, 0) = -1;

      continue;
    }

    const int state = this->getState(a_level, a_dit, iv);

    if (state == PolyhedralEBGraph::s_regular) {
      a_regIrregCovered(iv, 0) = 1;

      continue;
    }

    if (state == PolyhedralEBGraph::s_covered) {
      a_regIrregCovered(iv, 0) = -1;

      continue;
    }

    a_regIrregCovered(iv, 0) = 0;

    if (state != PolyhedralEBGraph::s_cut) {
      continue;
    }

    // the counts are over the cells nodes are written for
    const bool counted = nodeRegion.contains(iv);

    this->getCutCells(described, a_level, a_dit, iv);

    // a cell holding regular and covered fluid with no cut cell of its own lies over finer geometry
    if (described.empty() || described.front().m_level > geometryLevel) {
      a_numFiner += counted ? 1 : 0;

      continue;
    }

    CH_assert(described.size() == 1);

    const CutCellDescription& cell = described.front();

    if (!a_cutRing && cell.m_level < geometryLevel && !box.contains(iv)) {
      a_regIrregCovered(iv, 0) = s_ringFromCoarser;

      continue;
    }

    // Only the child on the way to a cell is cut. One whose fluid is in more than one piece is kept as one and counted.
    // A cut that fails, or a child in one piece that does not close, has lost fluid its parent holds.
    const auto cutDown = [&](const CutCellBody& a_parent, const IntVect& a_parentCell, const IntVect& a_child) -> int {
      int which = 0;

      for (int d = 0; d < SpaceDim; d++) {
        which |= (a_child[d] - 2 * a_parentCell[d]) << d;
      }

      bool connected = false;

      if (!a_parent.subdivideChild(childBody, connected, which)) {
#pragma omp critical(AMRPolyhedralEBGraph_fatal)
        {
          pout() << "AMRPolyhedralEBGraph::fillNodes - cell " << a_child << " could not be cut from " << a_parentCell
                 << endl;

          MayDay::Error("AMRPolyhedralEBGraph::fillNodes - a subdivision does not reproduce its parent");
        }
      }

      return connected ? 0 : 1;
    };

    if (cell.m_level == geometryLevel) {
      if (!body.define(cell.m_surface, cell.m_overrides, cell.m_cell)) {
#pragma omp critical(AMRPolyhedralEBGraph_fatal)
        {
          pout() << "AMRPolyhedralEBGraph::fillNodes - cell " << cell.m_cell << " could not be built" << endl;

          MayDay::Error("AMRPolyhedralEBGraph::fillNodes - a cut cell's body could not be built");
        }
      }
    }
    else {
      // A coarser cell is cut down a level at a time, keeping the child on the way to this cell. The way down to the
      // parent is the same for the parent's every child, so it is taken once and the parent kept for its siblings.
      const IntVect parentCell = coarsen(iv, 2);

      int& slot = parentIndex(parentCell, 0);

      if (slot < 0) {
        CutCellBody ancestor;

        if (!ancestor.define(cell.m_surface, cell.m_overrides, cell.m_cell)) {
#pragma omp critical(AMRPolyhedralEBGraph_fatal)
          {
            pout() << "AMRPolyhedralEBGraph::fillNodes - cell " << cell.m_cell << " on level " << cell.m_level
                   << " could not be built" << endl;

            MayDay::Error("AMRPolyhedralEBGraph::fillNodes - a cut cell's body could not be built");
          }
        }

        int numCollapsed = 0;

        IntVect parent = cell.m_cell;

        for (int k = cell.m_level + 1; k < geometryLevel; k++) {
          const IntVect child = coarsen(iv, 1 << (geometryLevel - k));

          numCollapsed += cutDown(ancestor, parent, child);

          ancestor = childBody;
          parent   = child;
        }

        slot = parentBodies.size();

        parentBodies.push_back(ancestor);
        parentCollapsed.push_back(numCollapsed);
      }

      const int lastCollapsed = cutDown(parentBodies[slot], parentCell, iv);

      a_numCollapsed += counted ? (parentCollapsed[slot] + lastCollapsed) : 0;

      body = childBody;
    }

    if (body.numPolygons() > 0 && body.closureResidual() > 1.0E-9) {
#pragma omp critical(AMRPolyhedralEBGraph_fatal)
      {
        pout() << "AMRPolyhedralEBGraph::fillNodes - cell " << iv << " did not close" << endl;

        MayDay::Error("AMRPolyhedralEBGraph::fillNodes - a subdivided cell did not close");
      }
    }

    a_regIrregCovered(iv, 0) = body.childState();

    if (a_regIrregCovered(iv, 0) == 0) {
      bodyIndex(iv, 0) = cutBodies.size();

      cutCells.push_back(iv);
      cutBodies.push_back(body);
      cutOwned.push_back(cell.m_level == geometryLevel ? 1 : 0);
    }
  }

  for (std::size_t n = 0; n < cutCells.size(); n++) {
    const IntVect& cell = cutCells[n];

    if (!nodeRegion.contains(cell)) {
      continue;
    }

    IrregNode node;

    cutBodies[n].fillNode(node, a_regIrregCovered, cell, domain, a_dx, a_probLo);

    // A face is the regular cell's if one side is regular, open over all of it. Otherwise it is the owned cell's where
    // the other is cut from an ancestor, and the low cell's where both are alike: both sides write it from the same
    // cell, where they would otherwise compute it each over its own polygon and to different roundings. Every box
    // holding the face then holds the same bits, whichever box writes it into a layout, and a box that keeps only its
    // own moments needs no body for a ghost cell cut from an ancestor.
    for (int dir = 0; dir < SpaceDim; dir++) {
      for (SideIterator sit; sit.ok(); ++sit) {
        const IntVect across = cell + sign(sit()) * BASISV(dir);
        const int     index  = IrregNode::index(dir, sit());

        if (!region.contains(across)) {
          continue;
        }

        if (a_regIrregCovered(across, 0) == 1) {
          node.m_arc[index]          = Vector<int>(1, 0);
          node.m_areaFrac[index]     = Vector<Real>(1, 1.0);
          node.m_faceCentroid[index] = Vector<RealVect>(1, RealVect::Zero);
        }
        else if (bodyIndex(across, 0) >= 0) {
          const int  other     = bodyIndex(across, 0);
          const bool alike     = cutOwned[n] == cutOwned[other];
          const bool fromOther = alike ? (sit() == Side::Lo) : (cutOwned[other] != 0);

          if (!fromOther) {
            continue;
          }

          const CutCellBody&   otherBody = cutBodies[other];
          const Side::LoHiSide otherSide = flip(sit());

          if (otherBody.areaFraction(dir, otherSide) > 0.0) {
            Real     aperture;
            RealVect centroid;

            otherBody.nodeFace(aperture, centroid, dir, otherSide, across, a_dx, a_probLo);

            node.m_arc[index]          = Vector<int>(1, 0);
            node.m_areaFrac[index]     = Vector<Real>(1, aperture);
            node.m_faceCentroid[index] = Vector<RealVect>(1, centroid);
          }
          else {
            node.m_arc[index].resize(0);
            node.m_areaFrac[index].resize(0);
            node.m_faceCentroid[index].resize(0);
          }
        }
      }
    }

    a_nodes.push_back(node);
  }
}

#include <CD_NamespaceFooter.H>
