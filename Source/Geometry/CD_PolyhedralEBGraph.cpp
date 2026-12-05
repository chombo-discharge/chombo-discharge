/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_PolyhedralEBGraph.cpp
 * @brief  Implementation of CD_PolyhedralEBGraph.H
 * @author Robert Marskar
 */

// Std includes
#include <algorithm>
#include <iomanip>

// Chombo includes
#include <BoxIterator.H>
#include <CH_Timer.H>
#include <Copier.H>
#include <MayDay.H>
#ifdef CH_USE_HDF5
#include <CH_HDF5.H>
#endif

// Our includes
#include <CD_PolyhedralEBGraph.H>
#include <CD_PolyhedralEBUtils.H>
#include <CD_CutCellBody.H>
#include <CD_LoadBalancing.H>
#include <CD_ParallelOps.H>
#include <CD_NamespaceHeader.H>

PolyhedralEBGraph::PolyhedralEBGraph()
  : m_isDefined(false), m_numGhost(0), m_dx(RealVect::Zero), m_probLo(RealVect::Zero), m_domain(ProblemDomain())
{
  CH_TIME("PolyhedralEBGraph::PolyhedralEBGraph");
}

PolyhedralEBGraph::~PolyhedralEBGraph()
{
  CH_TIME("PolyhedralEBGraph::~PolyhedralEBGraph");
}

void
PolyhedralEBGraph::define(const BaseIF&            a_function,
                          const Vector<Box>&       a_cutTiles,
                          const ProblemDomain&     a_domain,
                          const RealVect&          a_probLo,
                          const RealVect&          a_dx,
                          const int                a_numGhost,
                          const Vector<Box>&       a_covered,
                          const PolyhedralEBGraph* a_coarser,
                          const bool               a_fillSplitFluid,
                          HDF5Handle* const        a_handle)
{
  CH_TIME("PolyhedralEBGraph::define");

  if (a_dx[a_dx.minDir(false)] <= 0.0) {
    MayDay::Error("PolyhedralEBGraph::define - the grid spacing must be positive");
  }
  if (a_numGhost < 1) {
    MayDay::Error("PolyhedralEBGraph::define - at least one ghost cell is needed to see across a box boundary");
  }

  m_domain   = a_domain;
  m_probLo   = a_probLo;
  m_dx       = a_dx;
  m_numGhost = a_numGhost;
  m_covered  = a_covered;

  this->defineGrids(a_cutTiles);
  this->markRefined();

  // one on every cell some tile of this level carries, zero elsewhere, with one ghost cell
  LevelData<BaseFab<signed char>> carried;

  this->markCarried(carried);

  // what the coarser level filled beside this level's tiles, which closes the faces onto it
  LevelData<BaseFab<signed char>> coarserFilled;

  if (a_coarser != nullptr) {
    this->markCoarserFilled(coarserFilled, *a_coarser, 1);
  }

  this->defineCells(a_function, carried, (a_coarser != nullptr) ? &coarserFilled : nullptr, a_fillSplitFluid, a_handle);
  this->defineOuterFaces(carried);

  m_isDefined = true;
}

void
PolyhedralEBGraph::define(HDF5Handle&          a_handle,
                          const Vector<Box>&   a_cutTiles,
                          const ProblemDomain& a_domain,
                          const RealVect&      a_probLo,
                          const RealVect&      a_dx,
                          const int            a_numGhost,
                          const Vector<Box>&   a_covered)
{
  CH_TIME("PolyhedralEBGraph::define(file)");

  using PolyhedralEB::CutCellSurface;

  if (a_dx[a_dx.minDir(false)] <= 0.0) {
    MayDay::Error("PolyhedralEBGraph::define(file) - the grid spacing must be positive");
  }
  if (a_numGhost < 1) {
    MayDay::Error("PolyhedralEBGraph::define(file) - at least one ghost cell is needed to see across a box boundary");
  }

  m_domain   = a_domain;
  m_probLo   = a_probLo;
  m_dx       = a_dx;
  m_numGhost = a_numGhost;
  m_covered  = a_covered;

  this->defineGrids(a_cutTiles);
  this->markRefined();

  LevelData<BaseFab<signed char>> carried;

  this->markCarried(carried);

  LayoutData<Vector<CutCellSurface>> kept(m_grids);

#ifdef CH_USE_HDF5
  this->readCells(a_handle, kept);
#else
  MayDay::Error("PolyhedralEBGraph::define(file) - reading the graph needs HDF5");
#endif

  this->finishCells(carried, kept);
  this->defineOuterFaces(carried);

  m_isDefined = true;
}

#ifdef CH_USE_HDF5
void
PolyhedralEBGraph::writeCells(HDF5Handle&                                             a_handle,
                              const LayoutData<Vector<PolyhedralEB::CutCellSurface>>& a_kept) const
{
  CH_TIME("PolyhedralEBGraph::writeCells");

  using PolyhedralEB::CutCellSurface;

  const DataIterator& dit  = m_grids.dataIterator();
  const int           nbox = dit.size();

  // One record per cell: its state, whether a surface is kept for it, and its face states. The states come with the
  // ghost cells, which hold what the function says of the cells no tile carries.
  LevelData<BaseFab<signed char>> cells(m_grids, s_numCellRecords, m_numGhost * IntVect::Unit);

  // The surfaces of the valid cells; the sets hold no ghost cells yet.
  LevelData<IVSFAB<CutCellSurface>> surfaces(m_grids, 1, IntVect::Zero, IVSFABFactory<CutCellSurface>(m_surfaceCells));

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box box = m_grids[din];

    BaseFab<signed char>& record = cells[din];

    record.setVal(0);
    record.copy(m_cellStates[din], 0, 0, 1);
    record.copy(m_faceStates[din], 0, 2, 2 * SpaceDim);

    const IntVectSet&             withSurface = m_surfaceCells[din];
    const Vector<CutCellSurface>& kept        = a_kept[din];

    IVSFAB<CutCellSurface>& stored = surfaces[din];

    int next = 0;

    for (BoxIterator bit(box); bit.ok(); ++bit) {
      const IntVect iv = bit();

      if (withSurface.contains(iv)) {
        record(iv, 1) = 1;
        stored(iv, 0) = kept[next++];
      }
    }

    CH_assert(next == kept.size());
  }

  write(a_handle, cells, "cells", m_numGhost * IntVect::Unit);
  write(a_handle, surfaces, "surfaces", IntVect::Zero);
}

void
PolyhedralEBGraph::readCells(HDF5Handle& a_handle, LayoutData<Vector<PolyhedralEB::CutCellSurface>>& a_kept)
{
  CH_TIME("PolyhedralEBGraph::readCells");

  using PolyhedralEB::CutCellSurface;

  LevelData<BaseFab<signed char>> cells;

  if (read(a_handle, cells, "cells", m_grids, Interval(), true) != 0) {
    MayDay::Error("PolyhedralEBGraph::readCells - could not read the cells");
  }
  if (cells.nComp() != s_numCellRecords || cells.ghostVect() != m_numGhost * IntVect::Unit) {
    MayDay::Error("PolyhedralEBGraph::readCells - the cells were written with another layout of records or ghosts");
  }

  const DataIterator& dit  = m_grids.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box box = m_grids[din];

    const BaseFab<signed char>& record  = cells[din];
    const BaseFab<signed char>& refined = m_refined[din];

    m_cellStates[din].copy(record, 0, 0, 1);
    m_faceStates[din].copy(record, 2, 0, 2 * SpaceDim);

    IntVectSet& cut         = m_cutCells[din];
    IntVectSet& withSurface = m_surfaceCells[din];

    for (BoxIterator bit(box); bit.ok(); ++bit) {
      const IntVect iv = bit();

      if (record(iv, 0) == s_cut && refined(iv, 0) == 0) {
        cut |= iv;
      }
      if (record(iv, 1) != 0) {
        withSurface |= iv;
      }
    }
  }

  LevelData<IVSFAB<CutCellSurface>> surfaces(m_grids, 1, IntVect::Zero, IVSFABFactory<CutCellSurface>(m_surfaceCells));

  if (read(a_handle, surfaces, "surfaces", m_grids, Interval(), false) != 0) {
    MayDay::Error("PolyhedralEBGraph::readCells - could not read the surfaces");
  }

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box               box         = m_grids[din];
    const IntVectSet&       withSurface = m_surfaceCells[din];
    IVSFAB<CutCellSurface>& stored      = surfaces[din];

    Vector<CutCellSurface>& kept = a_kept[din];

    kept.resize(0);

    for (BoxIterator bit(box); bit.ok(); ++bit) {
      const IntVect iv = bit();

      if (withSurface.contains(iv)) {
        kept.push_back(stored(iv, 0));
      }
    }
  }
}
#endif

void
PolyhedralEBGraph::defineGrids(const Vector<Box>& a_cutTiles)
{
  CH_TIME("PolyhedralEBGraph::defineGrids");

  // Balanced by cell count, as AmrMesh balances its grids before it knows anything better.
  Vector<long> loads(a_cutTiles.size());

  for (int i = 0; i < a_cutTiles.size(); i++) {
    loads[i] = a_cutTiles[i].numPts();
  }

  Vector<int> ranks;

  LoadBalancing::makeBalance(ranks, loads, a_cutTiles);

  m_grids.define(a_cutTiles, ranks, m_domain);
  m_grids.close();

  this->defineData();
}

void
PolyhedralEBGraph::defineData()
{
  CH_TIME("PolyhedralEBGraph::defineData");

  m_cutCells.define(m_grids);
  m_surfaceCells.define(m_grids);
  m_faceOverrides.define(m_grids);
  m_cellStates.define(m_grids, 1, m_numGhost * IntVect::Unit);
  m_faceStates.define(m_grids, 2 * SpaceDim, IntVect::Zero);
  m_refined.define(m_grids, 1, std::max(2, m_numGhost) * IntVect::Unit);

  // Each box's cut-cell set is a bitmap over the box and its ghost ring, which is where its cells come from: a
  // set that starts empty would be a tree, several kilobytes for a few hundred scattered cells, and the surface
  // container keeps a copy of it.
  const DataIterator& dit  = m_grids.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box grown = grow(m_grids[din], m_numGhost) & m_domain.domainBox();

    m_cutCells[din]     = IntVectSet(DenseIntVectSet(grown, false));
    m_surfaceCells[din] = IntVectSet(DenseIntVectSet(grown, false));
  }
}

void
PolyhedralEBGraph::findUnresolvedCells(BaseFab<signed char>& a_unresolved,
                                       const BaseIF&         a_function,
                                       const BaseFab<Real>&  a_nodeValues,
                                       const Box&            a_region,
                                       const Vector<Box>&    a_covered,
                                       const RealVect&       a_probLo,
                                       const RealVect&       a_dx,
                                       const bool            a_fillSplitFluid)
{
  CH_TIME("PolyhedralEBGraph::findUnresolvedCells");

  CH_assert(a_dx[a_dx.minDir(false)] > 0.0);
  CH_assert(a_nodeValues.box().contains(surroundingNodes(a_region)));
  CH_assert(a_unresolved.box().contains(a_region));

  using PolyhedralEB::CutCellBody;
  using PolyhedralEB::CutCellSurface;

  a_unresolved.setVal(s_notFilled);

  // What the finer level carries here. Such a cell is described up there, so whatever this level makes of it is
  // not what gets used, and filling it would coarsen a feature the mesh has already resolved.
  BaseFab<bool> covered(a_region, 1);

  covered.setVal(false);

  for (int i = 0; i < a_covered.size(); i++) {
    const Box overlap = a_covered[i] & a_region;

    if (!overlap.isEmpty()) {
      covered.setVal(true, overlap, 0);
    }
  }

  // Only the combinatorics matter, so the crossings are placed at the middle of the edges that carry one rather
  // than being solved for: where an edge carries a crossing follows from its ends, and that is all the sheet
  // count reads.
  // The sheets a set of corner values makes, with the crossings placed at the middle of the edges that carry one.
  auto sheetsOf = [](CutCellSurface& a_surface) -> int {
    for (int e = 0; e < CutCellSurface::s_numEdges; e++) {
      int low  = 0;
      int high = 0;

      PolyhedralEB::detail::edgeCorners(e, low, high);

      const bool crosses = PolyhedralEB::isFluid(a_surface.m_corner[low]) !=
                           PolyhedralEB::isFluid(a_surface.m_corner[high]);

      a_surface.m_crossing[e] = crosses ? 0.5 : CutCellSurface::s_noCrossing;
    }

    return CutCellBody::numSheets(a_surface);
  };

  // The pieces of fluid a surface makes, joined the way the body joins them: two fluid corners are one piece if an
  // edge runs between them, or if they are opposite corners of a face that joins its fluid corners. The
  // interior is never tunnelled through, so a pair of fluid corners at the ends of a body diagonal stays apart.
  auto fluidPiecesOf = [](const CutCellSurface& a_surface) -> int {
    int root[CutCellSurface::s_numCorners];

    for (int c = 0; c < CutCellSurface::s_numCorners; c++) {
      root[c] = c;
    }

    auto find = [&root](int a_corner) -> int {
      while (root[a_corner] != a_corner) {
        a_corner = root[a_corner];
      }

      return a_corner;
    };

    auto join = [&](const int a_first, const int a_second) -> void {
      root[find(a_first)] = find(a_second);
    };

    for (int e = 0; e < CutCellSurface::s_numEdges; e++) {
      int low  = 0;
      int high = 0;

      PolyhedralEB::detail::edgeCorners(e, low, high);

      if (PolyhedralEB::isFluid(a_surface.m_corner[low]) && PolyhedralEB::isFluid(a_surface.m_corner[high])) {
        join(low, high);
      }
    }

    for (int d1 = 0; d1 < SpaceDim; d1++) {
      for (int d2 = d1 + 1; d2 < SpaceDim; d2++) {
        for (int base = 0; base < CutCellSurface::s_numCorners; base++) {
          if (((base >> d1) & 1) != 0 || ((base >> d2) & 1) != 0) {
            continue;
          }

          const int c00 = base;
          const int c10 = base | (1 << d1);
          const int c11 = base | (1 << d1) | (1 << d2);
          const int c01 = base | (1 << d2);

          const Real f00 = a_surface.m_corner[c00];
          const Real f10 = a_surface.m_corner[c10];
          const Real f11 = a_surface.m_corner[c11];
          const Real f01 = a_surface.m_corner[c01];

          const bool alternating = PolyhedralEB::isFluid(f00) == PolyhedralEB::isFluid(f11) &&
                                   PolyhedralEB::isFluid(f10) == PolyhedralEB::isFluid(f01) &&
                                   PolyhedralEB::isFluid(f00) != PolyhedralEB::isFluid(f10);

          if (!alternating) {
            continue;
          }

          // the face decision the body pairs its chords by
#if CH_SPACEDIM == 3
          const int normal = SpaceDim - d1 - d2;
          const int bit    = 2 * normal + ((base >> normal) & 1);
#else
          const int bit = 0;
#endif

          if (((a_surface.m_fluidJoined >> bit) & 1) != 0) {
            if (PolyhedralEB::isFluid(f00)) {
              join(c00, c11);
            }
            else {
              join(c10, c01);
            }
          }
        }
      }
    }

    int numPieces = 0;

    for (int c = 0; c < CutCellSurface::s_numCorners; c++) {
      if (PolyhedralEB::isFluid(a_surface.m_corner[c]) && find(c) == c) {
        numPieces++;
      }
    }

    return numPieces;
  };

  // the crossings a body is built from, bisected once per edge for the cells that need a body here
  BaseFab<Real> intercept[SpaceDim];

  PolyhedralEB::defineIntercepts(intercept, a_region);

  for (BoxIterator bit(a_region); bit.ok(); ++bit) {
    const IntVect iv = bit();

    if (covered(iv, 0)) {
      continue;
    }

    CutCellSurface surface;

    PolyhedralEB::fillCorners(surface, a_nodeValues, iv);
    PolyhedralEB::decideFaces(surface, a_function, iv, a_probLo, a_dx);

    if (sheetsOf(surface) <= 1) {
      continue;
    }

    // Two pieces of fluid are two cells' worth of fluid, which one VoF cannot keep apart however well each is
    // resolved. Filled, unless the fluid is the smaller part of the cell and the caller keeps such a cell: the body
    // then holds the pieces as one, which joins pockets of fluid the solid separates but keeps the solid's shape, where
    // filling would square it off. A body that cannot be built is filled.
    if (fluidPiecesOf(surface) > 1) {
      if (a_fillSplitFluid) {
        a_unresolved(iv, 0) = s_filledPieces;

        continue;
      }

      CutCellBody body;

      PolyhedralEB::buildSurface(intercept, surface, a_function, a_nodeValues, iv, a_probLo, a_dx);

      if (!body.define(surface) || body.volumeFraction() >= 0.5) {
        a_unresolved(iv, 0) = s_filledPieces;
      }

      continue;
    }

    // One piece of fluid in more than one sheet means more than one piece of solid, which is either a gap of fluid
    // between two solid lobes or solid pieces that merely sit apart in a cell of fluid, such as two tips at opposite
    // corners of a face. The two have the same topology and the same corners, and a pattern that repeats at every
    // scale -- a surface lying in a node plane -- looks the same in every subcell too. What tells them apart is which
    // phase is the thin one: the cell is filled when its fluid is the smaller part of it, erring toward blocking a
    // gap, and kept, as one body with several sheets of interface, when the fluid fills most of it. A body that
    // cannot be built is filled.
    CutCellBody body;

    PolyhedralEB::buildSurface(intercept, surface, a_function, a_nodeValues, iv, a_probLo, a_dx);

    if (!body.define(surface) || body.volumeFraction() < 0.5) {
      a_unresolved(iv, 0) = s_filledGap;
    }
  }
}

bool
PolyhedralEBGraph::isFilled(const BaseFab<signed char>&                 a_states,
                            const BaseFab<signed char>&                 a_refined,
                            const IntVectSet&                           a_withSurface,
                            const IVSFAB<PolyhedralEB::CutCellSurface>& a_surfaces,
                            const IntVect&                              a_cell)
{
  using PolyhedralEB::CutCellBody;

  // Covered, and yet its corners disagree: the graph filled it. A cell the finer level carries reads covered whenever
  // its corners do, but it is described up there, and a covered cell whose corners agree closes its faces already.
  if (!a_states.box().contains(a_cell) || a_states(a_cell, 0) != s_covered) {
    return false;
  }

  if (a_refined.box().contains(a_cell) && a_refined(a_cell, 0) != 0) {
    return false;
  }

  return a_withSurface.contains(a_cell) && CutCellBody::classify(a_surfaces(a_cell, 0)) == CutCellBody::Kind::Cut;
}

void
PolyhedralEBGraph::defineCells(const BaseIF&                          a_function,
                               const LevelData<BaseFab<signed char>>& a_carried,
                               const LevelData<BaseFab<signed char>>* a_coarserFilled,
                               const bool                             a_fillSplitFluid,
                               HDF5Handle* const                      a_handle)
{
  CH_TIME("PolyhedralEBGraph::defineCells");

  using PolyhedralEB::CutCellBody;
  using PolyhedralEB::CutCellSurface;

  // The surfaces of a box's cut cells are kept in the order a BoxIterator meets the cells, and moved into the
  // level container once every box's cut-cell set is known; the container is defined over those sets.
  LayoutData<Vector<CutCellSurface>> kept(m_grids);

  long long numFilled = 0;

  const DataIterator& dit  = m_grids.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : numFilled)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box box = m_grids[din];

    BaseFab<signed char>& states = m_cellStates[din];
    BaseFab<signed char>& faces  = m_faceStates[din];
    IntVectSet&           cut    = m_cutCells[din];

    IntVectSet& withSurface = m_surfaceCells[din];

    Vector<CutCellSurface>& surfaces = kept[din];

    // a neighbour filled on this level, or a cell the coarser level filled
    auto filledNeighbour = [&](const IntVect& a_other, const BaseFab<signed char>& a_unresolved) -> bool {
      if (a_unresolved.box().contains(a_other) && a_unresolved(a_other, 0) != s_notFilled) {
        return true;
      }

      return a_coarserFilled != nullptr && (*a_coarserFilled)[din].box().contains(a_other) &&
             (*a_coarserFilled)[din](a_other, 0) != 0;
    };

    // Ghost cells are filled afterwards: by exchange where another tile carries them, from the function where
    // none does. Until then, and outside the domain for good, they are regular so that nothing reads them as a
    // boundary of the fluid.
    states.setVal(s_regular);
    faces.setVal(s_faceClosed);

    const BaseFab<signed char>& refined = m_refined[din];

    // Node values once per node and each crossed edge bisected once, shared by the cells of the box, as the
    // generator does when it builds a box.
    BaseFab<Real> nodeValues;
    BaseFab<Real> intercept[SpaceDim];

    // One cell wider than the box, so that every node of the box has all the cells around it to hand: the snap
    // below decides a node from the cells it is a corner of, and a node on the box's boundary has cells on the
    // other side. Both boxes then reach the same verdict for the nodes they share without being told.
    const Box grown = grow(box, 1) & m_domain.domainBox();

    PolyhedralEB::fillNodeValues(nodeValues, a_function, grown, m_probLo, m_dx);
    PolyhedralEB::defineIntercepts(intercept, box);

    // Which cells cannot be described at all, decided before any of them is classified.
    BaseFab<signed char> unresolved(grown, 1);

    PolyhedralEBGraph::findUnresolvedCells(unresolved,
                                           a_function,
                                           nodeValues,
                                           grown,
                                           m_covered,
                                           m_probLo,
                                           m_dx,
                                           a_fillSplitFluid);

    // Counted over the cells this box owns, not over the ring it also filled: neighbouring boxes reach into
    // one another's ring, and a cell counted there would be reported once per box that reaches it.
    for (BoxIterator bit(box); bit.ok(); ++bit) {
      if (unresolved(bit(), 0) != s_notFilled) {
        numFilled++;
      }
    }

    for (BoxIterator bit(box); bit.ok(); ++bit) {
      const IntVect iv = bit();

      CutCellSurface surface;

      // A cell the finer level carries is described there. It is classified from its corners so that its
      // neighbours read a state for it, but no crossing is solved for, no body is built, and it is not a cut cell
      // of this level; its faces stay closed, since what opens onto it is the finer level's to say.
      if (refined(iv, 0) != 0) {
        PolyhedralEB::fillCorners(surface, nodeValues, iv);

        const CutCellBody::Kind corners = CutCellBody::classify(surface);

        states(iv, 0) = (corners == CutCellBody::Kind::Covered) ? s_covered
                        : (corners == CutCellBody::Kind::Cut)   ? s_cut
                                                                : s_regular;

        continue;
      }

      PolyhedralEB::buildSurface(intercept, surface, a_function, nodeValues, iv, m_probLo, m_dx);

      // A cell whose fluid falls into two pieces cannot be described by one body: read from the nodes, a plate
      // through the middle comes out as two slivers hugging opposite edges, and the fluid runs straight through a
      // barrier that should stop it. The cell is filled, which is the only reading that stays single valued and
      // keeps the barrier a barrier, and it errs toward blocking rather than leaking; so is a cell that is mostly a
      // gap of fluid between solid pieces. A cell of one piece of fluid that fills most of it is built as one body
      // holding all of its sheets. Unlike
      // moving a node, this changes no value another level reads, so the children a coarse cell restricts against
      // still agree with it about every edge.
      const CutCellBody::Kind kind = (unresolved(iv, 0) != s_notFilled) ? CutCellBody::Kind::Covered
                                                                        : CutCellBody::classify(surface);

      // A cell filled next door leaves this one with a face onto nothing. A cell whose corners make it regular
      // is then not regular at all: it is full, but that face is closed and the fluid it used to open onto is
      // gone, so what closes the cell there is interface lying in the plane of that face. It is kept as a cut
      // cell holding the whole of itself, which is what the index space does through
      // GeometryShop::fixRegularCellsNextToCovered, and the closure check reads a regular cell against a covered
      // one as a fault for exactly this reason.
      bool nextToFilled = false;

      for (int dir = 0; dir < SpaceDim && !nextToFilled; dir++) {
        for (int side = 0; side < 2 && !nextToFilled; side++) {
          const IntVect other = iv + (2 * side - 1) * BASISV(dir);

          nextToFilled = filledNeighbour(other, unresolved);
        }
      }

      int state = s_regular;

      CutCellBody body;

      if (kind == CutCellBody::Kind::Covered) {
        state = s_covered;
      }
      else if (kind == CutCellBody::Kind::Cut || nextToFilled) {
        if (!body.define(surface)) {
#pragma omp critical(PolyhedralEBGraph_report)
          {
            pout() << "PolyhedralEBGraph::defineCells - cell " << iv << " did not close" << endl;

            MayDay::Error("PolyhedralEBGraph::defineCells - a cut cell's body did not close");
          }
        }

        // A body with nothing in it is a regular cell. Nothing else is discarded: a cell's interface is what
        // closes the surface against its neighbours, so a cell dropped for holding little would leave a hole
        // exactly the size of what it held, and no repair on the neighbours' faces can put it back. The volume
        // threshold that keeps such cells out of the index space is applied where the index space is built,
        // which is where its reason -- a solver that would rather not see a cell of no volume -- applies.
        if (PolyhedralEB::isDust(body) && !nextToFilled) {
          state = s_regular;
        }
        else {
          state = s_cut;
        }
      }

      states(iv, 0) = state;

      // The apertures decide whether a face is open; what lies across an open face is decided afterwards.
      for (int dir = 0; dir < SpaceDim; dir++) {
        for (int side = 0; side < 2; side++) {
          bool open = false;

          const IntVect other = iv + (2 * side - 1) * BASISV(dir);

          const bool ontoFilled = filledNeighbour(other, unresolved);

          if (ontoFilled) {
            open = false;
          }
          else if (state == s_regular) {
            open = true;
          }
          else if (state == s_cut) {
            open = body.areaFraction(dir, (side == 0) ? Side::Lo : Side::Hi) > 0.0;
          }

          faces(iv, 2 * dir + side) = open ? s_faceSameLevel : s_faceClosed;
        }
      }

      if (state == s_cut) {
        cut |= iv;
      }

      // The surface is kept wherever the corners disagree, whatever the cell became: a cell dropped as dust or
      // filled still has its crossings on edges its neighbours and the coarser level share, and those are data the
      // coarser level stitches from, never recomputed from the function.
      //
      // A cell beside one the finer level carries keeps its surface whatever it is: the finer level may describe the
      // face between them otherwise than this cell's corners do, and the cell is then made cut when the level is
      // stitched, from its surface.
      bool besideFiner = false;

      for (int dir = 0; dir < SpaceDim && !besideFiner; dir++) {
        for (int side = 0; side < 2 && !besideFiner; side++) {
          const IntVect other = iv + (2 * side - 1) * BASISV(dir);

          besideFiner = m_domain.contains(other) && refined(other, 0) != 0;
        }
      }

      if (state == s_cut || besideFiner || CutCellBody::classify(surface) == CutCellBody::Kind::Cut) {
        withSurface |= iv;

        surfaces.push_back(surface);
      }
    }
  }

  // ghost cells another tile carries take that tile's state, the rest are classified from the function
  m_cellStates.exchange();

  this->defineGhostCells(a_function, a_carried);

  const long long totalFilled = ParallelOps::sum(numFilled);

  if (totalFilled > 0 && procID() == 0) {
    pout() << "PolyhedralEBGraph::defineCells - filled " << totalFilled
           << " cells holding a feature thinner than themselves" << endl;
  }

  // Everything this level reads from the function is known here, and nothing after this point reads it.
#ifdef CH_USE_HDF5
  if (a_handle != nullptr) {
    this->writeCells(*a_handle, kept);
  }
#else
  if (a_handle != nullptr) {
    MayDay::Error("PolyhedralEBGraph::defineCells - writing the graph needs HDF5");
  }
#endif

  this->finishCells(a_carried, kept);
}

void
PolyhedralEBGraph::finishCells(const LevelData<BaseFab<signed char>>&                  a_carried,
                               const LayoutData<Vector<PolyhedralEB::CutCellSurface>>& a_kept)
{
  CH_TIME("PolyhedralEBGraph::finishCells");

  using PolyhedralEB::CutCellSurface;

  // the ghost cut cells some tile carries enter the sets
  this->addCarriedGhostCutCells(a_carried);

  this->beginAnchoring(a_carried);

  this->addGhostSurfaceCells();

  m_surfaces.define(m_grids, 1, m_numGhost * IntVect::Unit, IVSFABFactory<CutCellSurface>(m_surfaceCells));

  const DataIterator& dit  = m_grids.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box         box         = m_grids[din];
    const IntVectSet& withSurface = m_surfaceCells[din];
    const auto&       surfaces    = a_kept[din];

    IVSFAB<CutCellSurface>& stored = m_surfaces[din];

    int next = 0;

    for (BoxIterator bit(box); bit.ok(); ++bit) {
      const IntVect iv = bit();

      if (withSurface.contains(iv)) {
        stored(iv, 0) = surfaces[next++];
      }
    }

    CH_assert(next == surfaces.size());
  }

  m_surfaces.exchange();
}

void
PolyhedralEBGraph::beginAnchoring(const LevelData<BaseFab<signed char>>& a_carried)
{
  CH_TIME("PolyhedralEBGraph::beginAnchoring");

  const Box& domainBox = m_domain.domainBox();

  m_anchored.define(m_grids, 2, m_numGhost * IntVect::Unit);

  const DataIterator& dit  = m_grids.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box box   = m_grids[din];
    const Box grown = grow(box, m_numGhost) & domainBox;

    BaseFab<signed char>&       anchor  = m_anchored[din];
    const BaseFab<signed char>& states  = m_cellStates[din];
    const BaseFab<signed char>& carried = a_carried[din];
    const BaseFab<signed char>& refined = m_refined[din];

    anchor.setVal(0);

    for (BoxIterator bit(grown); bit.ok(); ++bit) {
      const IntVect iv = bit();

      if (box.contains(iv)) {
        anchor(iv, 0) = (states(iv, 0) == s_regular && refined(iv, 0) == 0) ? 1 : 0;
      }
      else if (carried(iv, 0) == 0) {
        // a ghost cell some tile carries arrives with the exchange
        if (states(iv, 0) == s_regular) {
          anchor(iv, 0) = 1;
        }
        else if (states(iv, 0) == s_cut && refined(iv, 0) == 0) {
          anchor(iv, 1) = 1;
        }
      }
    }
  }
}

long long
PolyhedralEBGraph::spreadAnchors()
{
  CH_TIME("PolyhedralEBGraph::spreadAnchors");

  CH_assert(m_anchored.isDefined());

  const Box& domainBox = m_domain.domainBox();

  const DataIterator& dit  = m_grids.dataIterator();
  const int           nbox = dit.size();

  long long totalNew = 0;

  while (true) {
    m_anchored.exchange();

    long long numNew = 0;

#pragma omp parallel for schedule(runtime) reduction(+ : numNew)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box box = m_grids[din];

      BaseFab<signed char>&       anchor  = m_anchored[din];
      const BaseFab<signed char>& states  = m_cellStates[din];
      const BaseFab<signed char>& faces   = m_faceStates[din];
      const BaseFab<signed char>& refined = m_refined[din];

      // A face is open unless it is closed or lies on the domain boundary. By the time anchoring runs, an open face
      // onto a cell no tile of this level carries reads as a face onto the coarser level, and it joins the fluid
      // as much as any other.
      auto open = [&](const IntVect& a_cell, const int a_face) -> bool {
        const int state = faces(a_cell, a_face);

        return state != s_faceClosed && state != s_faceBoundary;
      };

      // a cut cell of this box that anchoring can still pass into
      auto passable = [&](const IntVect& a_cell) -> bool {
        return box.contains(a_cell) && anchor(a_cell, 0) == 0 && states(a_cell, 0) == s_cut && refined(a_cell, 0) == 0;
      };

      auto reaches = [&](const IntVect& a_cell) -> bool {
        for (int dir = 0; dir < SpaceDim; dir++) {
          for (int side = 0; side < 2; side++) {
            const IntVect other = a_cell + (2 * side - 1) * BASISV(dir);

            if (open(a_cell, 2 * dir + side) && domainBox.contains(other) && anchor(other, 0) != 0) {
              return true;
            }
          }
        }

        return false;
      };

      std::vector<IntVect> front;

      for (BoxIterator bit(box); bit.ok(); ++bit) {
        if (passable(bit()) && reaches(bit())) {
          anchor(bit(), 0) = 1;

          front.push_back(bit());

          numNew++;
        }
      }

      while (!front.empty()) {
        const IntVect iv = front.back();

        front.pop_back();

        for (int dir = 0; dir < SpaceDim; dir++) {
          for (int side = 0; side < 2; side++) {
            const IntVect other = iv + (2 * side - 1) * BASISV(dir);

            if (open(iv, 2 * dir + side) && passable(other)) {
              anchor(other, 0) = 1;

              front.push_back(other);

              numNew++;
            }
          }
        }
      }
    }

    numNew = ParallelOps::sum(numNew);

    if (numNew == 0) {
      break;
    }

    totalNew += numNew;
  }

  return totalNew;
}

long long
PolyhedralEBGraph::anchorAcrossLevels(PolyhedralEBGraph& a_coarse, PolyhedralEBGraph& a_fine)
{
  CH_TIME("PolyhedralEBGraph::anchorAcrossLevels");

  CH_assert(a_coarse.m_anchored.isDefined());
  CH_assert(a_fine.m_anchored.isDefined());

  if (refine(a_coarse.m_domain, 2) != a_fine.m_domain) {
    MayDay::Error("PolyhedralEBGraph::anchorAcrossLevels - the fine domain is not the coarse domain refined by two");
  }

  long long numNew = 0;

  DisjointBoxLayout coarsenedFine;

  coarsen(coarsenedFine, a_fine.m_grids, 2);

  const DataIterator& ditCoarsenedFine  = coarsenedFine.dataIterator();
  const DataIterator& ditCoar           = a_coarse.m_grids.dataIterator();
  const DataIterator& ditFine           = a_fine.m_grids.dataIterator();
  const int           nboxCoarsenedFine = ditCoarsenedFine.size();
  const int           nboxCoar          = ditCoar.size();
  const int           nboxFine          = ditFine.size();

  // Up: a coarse cell the fine level carries is anchored when any of its children is.
  {
    LevelData<BaseFab<signed char>> children(coarsenedFine, 1, IntVect::Zero);
    LevelData<BaseFab<signed char>> onCoarse(a_coarse.m_grids, 1, a_coarse.m_numGhost * IntVect::Unit);

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nboxCoarsenedFine; mybox++) {
      const DataIndex& din = ditCoarsenedFine[mybox];

      BaseFab<signed char>&       up     = children[din];
      const BaseFab<signed char>& anchor = a_fine.m_anchored[din];

      up.setVal(0);

      for (BoxIterator bit(coarsenedFine[din]); bit.ok(); ++bit) {
        for (BoxIterator fit(refine(Box(bit(), bit()), 2)); fit.ok(); ++fit) {
          if (anchor(fit(), 0) != 0) {
            up(bit(), 0) = 1;
          }
        }
      }
    }

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nboxCoar; mybox++) {
      const DataIndex& din = ditCoar[mybox];

      onCoarse[din].setVal(0);
    }

    const Copier copier(coarsenedFine, a_coarse.m_grids, a_coarse.m_domain, a_coarse.m_numGhost * IntVect::Unit);

    children.copyTo(Interval(0, 0), onCoarse, Interval(0, 0), copier);

    const Box& domainBox = a_coarse.m_domain.domainBox();

#pragma omp parallel for schedule(runtime) reduction(+ : numNew)
    for (int mybox = 0; mybox < nboxCoar; mybox++) {
      const DataIndex& din = ditCoar[mybox];

      const Box grown = grow(a_coarse.m_grids[din], a_coarse.m_numGhost) & domainBox;

      BaseFab<signed char>&       anchor  = a_coarse.m_anchored[din];
      const BaseFab<signed char>& up      = onCoarse[din];
      const BaseFab<signed char>& refined = a_coarse.m_refined[din];

      for (BoxIterator bit(grown); bit.ok(); ++bit) {
        if (refined(bit(), 0) != 0 && up(bit(), 0) != 0 && anchor(bit(), 0) == 0) {
          anchor(bit(), 0) = 1;

          numNew++;
        }
      }
    }
  }

  // Down: a cut ghost cell of the fine level that the coarse level describes is anchored when the coarse cell over
  // it is, and when the coarse level holds nothing there.
  {
    LevelData<BaseFab<signed char>> parents(coarsenedFine, 1, IntVect::Unit);

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nboxCoarsenedFine; mybox++) {
      const DataIndex& din = ditCoarsenedFine[mybox];

      parents[din].setVal(1);
    }

    const Copier copier(a_coarse.m_grids, coarsenedFine, a_coarse.m_domain, IntVect::Unit);

    a_coarse.m_anchored.copyTo(Interval(0, 0), parents, Interval(0, 0), copier);

    const Box& domainBox = a_fine.m_domain.domainBox();

#pragma omp parallel for schedule(runtime) reduction(+ : numNew)
    for (int mybox = 0; mybox < nboxFine; mybox++) {
      const DataIndex& din = ditFine[mybox];

      const Box grown = grow(a_fine.m_grids[din], a_fine.m_numGhost) & domainBox;

      BaseFab<signed char>&       anchor = a_fine.m_anchored[din];
      const BaseFab<signed char>& parent = parents[din];

      for (BoxIterator bit(grown); bit.ok(); ++bit) {
        const IntVect iv = bit();

        if (anchor(iv, 1) != 0 && anchor(iv, 0) == 0 && parent(coarsen(iv, 2), 0) != 0) {
          anchor(iv, 0) = 1;

          numNew++;
        }
      }
    }
  }

  return ParallelOps::sum(numNew);
}

void
PolyhedralEBGraph::anchorUncarriedCells()
{
  CH_TIME("PolyhedralEBGraph::anchorUncarriedCells");

  CH_assert(m_anchored.isDefined());

  const DataIterator& dit  = m_grids.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    BaseFab<signed char>& anchor = m_anchored[din];

    for (BoxIterator bit(anchor.box()); bit.ok(); ++bit) {
      if (anchor(bit(), 1) != 0) {
        anchor(bit(), 0) = 1;
      }
    }
  }
}

long long
PolyhedralEBGraph::fillSealedCells()
{
  CH_TIME("PolyhedralEBGraph::fillSealedCells");

  CH_assert(m_anchored.isDefined());

  const Box& domainBox = m_domain.domainBox();

  long long numSealed = 0;

  const DataIterator& dit  = m_grids.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : numSealed)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box box = m_grids[din];

    const BaseFab<signed char>& anchor  = m_anchored[din];
    const BaseFab<signed char>& refined = m_refined[din];
    BaseFab<signed char>&       states  = m_cellStates[din];
    BaseFab<signed char>&       faces   = m_faceStates[din];

    IntVectSet& cut = m_cutCells[din];

    for (BoxIterator bit(box); bit.ok(); ++bit) {
      const IntVect iv = bit();

      if (states(iv, 0) != s_cut || refined(iv, 0) != 0 || anchor(iv, 0) != 0) {
        continue;
      }

      states(iv, 0) = s_covered;

      for (int face = 0; face < 2 * SpaceDim; face++) {
        faces(iv, face) = s_faceClosed;
      }

      cut -= iv;

      numSealed++;
    }
  }

  m_anchored.clear();

  const long long totalSealed = ParallelOps::sum(numSealed);

  // the ghost cells take the new states, and a ghost cut cell that was filled leaves the sets
  if (totalSealed > 0) {
    m_cellStates.exchange();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box box   = m_grids[din];
      const Box grown = grow(box, m_numGhost) & domainBox;

      const BaseFab<signed char>& states = m_cellStates[din];

      IntVectSet& cut = m_cutCells[din];

      for (BoxIterator bit(grown); bit.ok(); ++bit) {
        if (!box.contains(bit()) && cut.contains(bit()) && states(bit(), 0) != s_cut) {
          cut -= bit();
        }
      }
    }

    if (procID() == 0) {
      pout() << "PolyhedralEBGraph::fillSealedCells - filled " << totalSealed
             << " cells whose fluid reaches no regular cell" << endl;
    }
  }

  return totalSealed;
}

void
PolyhedralEBGraph::defineGhostCells(const BaseIF& a_function, const LevelData<BaseFab<signed char>>& a_carried)
{
  CH_TIME("PolyhedralEBGraph::defineGhostCells");

  using PolyhedralEB::CutCellBody;
  using PolyhedralEB::CutCellSurface;

  const Box& domainBox = m_domain.domainBox();

  const DataIterator& dit  = m_grids.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box box   = m_grids[din];
    const Box grown = grow(box, m_numGhost) & domainBox;

    BaseFab<signed char>&       states  = m_cellStates[din];
    const BaseFab<signed char>& carried = a_carried[din];

    // A ghost cell no tile carries is classified from its corners alone: regular or covered where the tiles end
    // because the surface does, and possibly cut where they end because the coarser level describes the cells
    // beyond -- such a cell has no surface here, and the face onto it says to ask the coarser level. The cells
    // are a shell on the outside of the tiled region, so the function is evaluated at a node only when a cell
    // that needs it comes by, and each node once.
    Box nodeBox = grown;
    nodeBox.surroundingNodes();

    BaseFab<Real>        nodeValues(nodeBox, 1);
    BaseFab<signed char> nodeKnown(nodeBox, 1);

    nodeKnown.setVal(0);

    for (BoxIterator bit(grown); bit.ok(); ++bit) {
      const IntVect iv = bit();

      if (box.contains(iv)) {
        continue;
      }

      if (carried(iv, 0) == 0) {
        CutCellSurface surface;

        for (int c = 0; c < CutCellSurface::s_numCorners; c++) {
          IntVect node = iv;

          for (int d = 0; d < SpaceDim; d++) {
            node[d] += (c >> d) & 1;
          }

          if (nodeKnown(node, 0) == 0) {
            RealVect x = m_probLo;

            for (int d = 0; d < SpaceDim; d++) {
              x[d] += m_dx[d] * static_cast<Real>(node[d]);
            }

            nodeValues(node, 0) = PolyhedralEB::snappedValue(a_function, x, m_dx);
            nodeKnown(node, 0)  = 1;
          }

          surface.m_corner[c] = nodeValues(node, 0);
        }

        switch (CutCellBody::classify(surface)) {
        case CutCellBody::Kind::Covered: {
          states(iv, 0) = s_covered;

          break;
        }
        case CutCellBody::Kind::Cut: {
          states(iv, 0) = s_cut;

          break;
        }
        default: {
          states(iv, 0) = s_regular;

          break;
        }
        }
      }
    }
  }
}

void
PolyhedralEBGraph::addCarriedGhostCutCells(const LevelData<BaseFab<signed char>>& a_carried)
{
  CH_TIME("PolyhedralEBGraph::addCarriedGhostCutCells");

  const Box& domainBox = m_domain.domainBox();

  const DataIterator& dit  = m_grids.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box box   = m_grids[din];
    const Box grown = grow(box, m_numGhost) & domainBox;

    const BaseFab<signed char>& states  = m_cellStates[din];
    const BaseFab<signed char>& carried = a_carried[din];
    const BaseFab<signed char>& refined = m_refined[din];

    IntVectSet& cut = m_cutCells[din];

    // The surfaces are kept with ghost cells, so that a box holds its neighbours' cut cells' surfaces as well: each
    // box's set takes in the ghost cells that are cut and that some tile carries, which is exactly the set the owning
    // tiles hold in that region, and an exchange fills them.
    for (BoxIterator bit(grown); bit.ok(); ++bit) {
      const IntVect iv = bit();

      if (!box.contains(iv) && carried(iv, 0) != 0 && states(iv, 0) == s_cut && refined(iv, 0) == 0) {
        cut |= iv;
      }
    }
  }
}

void
PolyhedralEBGraph::define(const PolyhedralEBGraph& a_source, const DisjointBoxLayout& a_grids, const BaseIF& a_function)
{
  CH_TIME("PolyhedralEBGraph::define(copy)");

  using PolyhedralEB::CutCellSurface;

  if (!a_source.isDefined()) {
    MayDay::Error("PolyhedralEBGraph::define - the source graph is not defined");
  }

  // The layouts are global, so the coverage is checked by cell count: a layout that covers other cells would
  // leave cut cells without surfaces, and outer faces pointing the wrong way.
  long long numCells       = 0;
  long long numSourceCells = 0;

  for (LayoutIterator lit = a_grids.layoutIterator(); lit.ok(); ++lit) {
    numCells += a_grids[lit()].numPts();
  }

  for (LayoutIterator lit = a_source.m_grids.layoutIterator(); lit.ok(); ++lit) {
    numSourceCells += a_source.m_grids[lit()].numPts();
  }

  if (numCells != numSourceCells) {
    MayDay::Error("PolyhedralEBGraph::define - the layout does not cover the cells of the source graph");
  }

  m_domain   = a_source.m_domain;
  m_probLo   = a_source.m_probLo;
  m_dx       = a_source.m_dx;
  m_numGhost = a_source.m_numGhost;
  m_covered  = a_source.m_covered;
  m_grids    = a_grids;

  this->defineData();
  this->markRefined();

  LevelData<BaseFab<signed char>> carried;

  this->markCarried(carried);

  // Valid cells by copy, ghost cells by exchange; the states of the ghost cells no tile carries from the
  // function, and the cut-cell sets from the states, before the surfaces have a container to land in.
  const Copier copier(a_source.m_grids, m_grids, m_domain);

  const DataIterator& dit  = m_grids.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    m_cellStates[din].setVal(s_regular);
    m_faceStates[din].setVal(s_faceClosed);
  }

  a_source.m_cellStates.copyTo(Interval(0, 0), m_cellStates, Interval(0, 0), copier);
  a_source.m_faceStates.copyTo(Interval(0, 2 * SpaceDim - 1), m_faceStates, Interval(0, 2 * SpaceDim - 1), copier);

  m_cellStates.exchange();

  // A valid cell holds a surface when the source's does, which the states cannot say for a cell that is not cut.
  LevelData<BaseFab<signed char>> sourceMask;
  LevelData<BaseFab<signed char>> mask(m_grids, 1, IntVect::Zero);

  a_source.markSurfaces(sourceMask);

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    mask[din].setVal(0);
  }

  sourceMask.copyTo(Interval(0, 0), mask, Interval(0, 0), copier);

  // The refined mask is not copied: it reaches into ghost cells no tile of this level carries, which an
  // exchange cannot fill, and it follows from the covered region, which the copy takes from the source and marks
  // from above. A face state copied as finer stays finer, and linking the copy to its finer level checks the mask.

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box box = m_grids[din];

    const BaseFab<signed char>& states  = m_cellStates[din];
    const BaseFab<signed char>& refined = m_refined[din];
    const BaseFab<signed char>& marked  = mask[din];

    IntVectSet& cut         = m_cutCells[din];
    IntVectSet& withSurface = m_surfaceCells[din];

    for (BoxIterator bit(box); bit.ok(); ++bit) {
      if (states(bit(), 0) == s_cut && refined(bit(), 0) == 0) {
        cut |= bit();
      }

      if (marked(bit(), 0) != 0) {
        withSurface |= bit();
      }
    }
  }

  this->defineGhostCells(a_function, carried);
  this->addCarriedGhostCutCells(carried);

  this->addGhostSurfaceCells();

  m_surfaces.define(m_grids, 1, m_numGhost * IntVect::Unit, IVSFABFactory<CutCellSurface>(m_surfaceCells));

  a_source.m_surfaces.copyTo(Interval(0, 0), m_surfaces, Interval(0, 0), copier);

  m_surfaces.exchange();

  m_isDefined = true;
}

bool
PolyhedralEBGraph::equals(const PolyhedralEBGraph& a_other) const
{
  CH_TIME("PolyhedralEBGraph::equals");

  using PolyhedralEB::CutCellSurface;

  if (!m_isDefined || !a_other.m_isDefined || !(m_grids == a_other.m_grids)) {
    MayDay::Error("PolyhedralEBGraph::equals - both graphs must be defined over the same layout");
  }

  int same = 1;

  const DataIterator& dit  = m_grids.dataIterator();
  const int           nbox = dit.size();

  // Each thread's copy starts true and stays false once a box of that thread differs, so the result is false
  // exactly when any box differs.
#pragma omp parallel for schedule(runtime) reduction(&& : same)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const BaseFab<signed char>& states      = m_cellStates[din];
    const BaseFab<signed char>& otherStates = a_other.m_cellStates[din];
    const BaseFab<signed char>& faces       = m_faceStates[din];
    const BaseFab<signed char>& otherFaces  = a_other.m_faceStates[din];
    const BaseFab<signed char>& refined     = m_refined[din];
    const BaseFab<signed char>& otherRef    = a_other.m_refined[din];

    for (BoxIterator bit(states.box() & m_domain.domainBox()); bit.ok(); ++bit) {
      same = same && (states(bit(), 0) == otherStates(bit(), 0));
    }

    for (BoxIterator bit(faces.box()); bit.ok(); ++bit) {
      for (int comp = 0; comp < 2 * SpaceDim; comp++) {
        same = same && (faces(bit(), comp) == otherFaces(bit(), comp));
      }
    }

    for (BoxIterator bit(refined.box() & m_domain.domainBox()); bit.ok(); ++bit) {
      same = same && (refined(bit(), 0) == otherRef(bit(), 0));
    }

    const IntVectSet& cut      = m_cutCells[din];
    const IntVectSet& otherCut = a_other.m_cutCells[din];

    const IntVectSet& withSurface      = m_surfaceCells[din];
    const IntVectSet& otherWithSurface = a_other.m_surfaceCells[din];

    same = same && (cut == otherCut) && (withSurface == otherWithSurface);

    same = same && m_faceOverrides[din].equals(a_other.m_faceOverrides[din]);

    if (same) {
      const IVSFAB<CutCellSurface>& surfaces      = m_surfaces[din];
      const IVSFAB<CutCellSurface>& otherSurfaces = a_other.m_surfaces[din];

      for (IVSIterator ivsit(withSurface); ivsit.ok(); ++ivsit) {
        const CutCellSurface& a = surfaces(ivsit(), 0);
        const CutCellSurface& b = otherSurfaces(ivsit(), 0);

        for (int e = 0; e < CutCellSurface::s_numEdges; e++) {
          same = same && (a.m_crossing[e] == b.m_crossing[e]);
        }

        for (int c = 0; c < CutCellSurface::s_numCorners; c++) {
          same = same && (a.m_corner[c] == b.m_corner[c]);
        }

        same = same && (a.m_fluidJoined == b.m_fluidJoined);
        same = same && (a.m_role == b.m_role);
      }
    }
  }

  return ParallelOps::min(same) == 1;
}

void
PolyhedralEBGraph::markCoarserFilled(LevelData<BaseFab<signed char>>& a_filled,
                                     const PolyhedralEBGraph&         a_coarser,
                                     const int                        a_ghost) const
{
  CH_TIME("PolyhedralEBGraph::markCoarserFilled");

  CH_assert(a_ghost >= 0);
  CH_assert(a_coarser.isDefined());

  if (refine(a_coarser.m_domain, 2) != m_domain) {
    MayDay::Error("PolyhedralEBGraph::markCoarserFilled - this domain is not the coarser domain refined by two");
  }

  // the coarser level's filled cells, on its own layout
  LevelData<BaseFab<signed char>> coarseFilled(a_coarser.m_grids, 1, IntVect::Zero);

  const DataIterator& ditCoar  = a_coarser.m_grids.dataIterator();
  const int           nboxCoar = ditCoar.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nboxCoar; mybox++) {
    const DataIndex& din = ditCoar[mybox];

    BaseFab<signed char>& filled = coarseFilled[din];

    filled.setVal(0);

    for (BoxIterator bit(a_coarser.m_grids[din]); bit.ok(); ++bit) {
      if (PolyhedralEBGraph::isFilled(a_coarser.m_cellStates[din],
                                      a_coarser.m_refined[din],
                                      a_coarser.m_surfaceCells[din],
                                      a_coarser.m_surfaces[din],
                                      bit())) {
        filled(bit(), 0) = 1;
      }
    }
  }

  // copied onto this layout coarsened, with a ring wide enough to reach this level's ghost cells
  DisjointBoxLayout coarsened;

  coarsen(coarsened, m_grids, 2);

  const int coarseGhost = (a_ghost + 1) / 2;

  LevelData<BaseFab<signed char>> coarseFlags(coarsened, 1, coarseGhost * IntVect::Unit);

  const DataIterator& ditCoarsened  = coarsened.dataIterator();
  const int           nboxCoarsened = ditCoarsened.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nboxCoarsened; mybox++) {
    const DataIndex& din = ditCoarsened[mybox];

    coarseFlags[din].setVal(0);
  }

  const Copier copier(a_coarser.m_grids, coarsened, a_coarser.m_domain, coarseGhost * IntVect::Unit);

  coarseFilled.copyTo(Interval(0, 0), coarseFlags, Interval(0, 0), copier);

  const Box& domainBox = m_domain.domainBox();

  a_filled.define(m_grids, 1, a_ghost * IntVect::Unit);

  const DataIterator& dit  = m_grids.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    BaseFab<signed char>&       filled = a_filled[din];
    const BaseFab<signed char>& coarse = coarseFlags[din];

    filled.setVal(0);

    for (BoxIterator bit(grow(m_grids[din], a_ghost) & domainBox); bit.ok(); ++bit) {
      filled(bit(), 0) = coarse(coarsen(bit(), 2), 0);
    }
  }
}

void
PolyhedralEBGraph::markCarried(LevelData<BaseFab<signed char>>& a_carried) const
{
  CH_TIME("PolyhedralEBGraph::markCarried");

  // One in the valid cells, zero in the ghost cells, and an exchange fills the ghost cells another tile covers. A
  // ghost cell the exchange leaves at zero is carried by no tile of this level.
  a_carried.define(m_grids, 1, m_numGhost * IntVect::Unit);

  const DataIterator& dit  = m_grids.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    a_carried[din].setVal(0);
    a_carried[din].setVal(1, m_grids[din], 0);
  }

  a_carried.exchange();
}

void
PolyhedralEBGraph::markSurfaces(LevelData<BaseFab<signed char>>& a_mask) const
{
  CH_TIME("PolyhedralEBGraph::markSurfaces");

  a_mask.define(m_grids, 1, m_numGhost * IntVect::Unit);

  const DataIterator& dit  = m_grids.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box         box         = m_grids[din];
    const IntVectSet& withSurface = m_surfaceCells[din];

    BaseFab<signed char>& mask = a_mask[din];

    mask.setVal(0);

    for (IVSIterator ivsit(withSurface); ivsit.ok(); ++ivsit) {
      if (box.contains(ivsit())) {
        mask(ivsit(), 0) = 1;
      }
    }
  }

  a_mask.exchange();
}

void
PolyhedralEBGraph::promoteToCut(const DataIndex& a_dit, const IntVect& a_cell)
{
  BaseFab<signed char>&       states  = m_cellStates[a_dit];
  BaseFab<signed char>&       faces   = m_faceStates[a_dit];
  const BaseFab<signed char>& refined = m_refined[a_dit];

  CH_assert(states(a_cell, 0) != s_cut);
  CH_assert(refined(a_cell, 0) == 0);
  CH_assert(m_surfaceCells[a_dit].contains(a_cell));

  states(a_cell, 0) = s_cut;

  m_cutCells[a_dit] |= a_cell;

  // the face states are kept for the box's own cells only
  if (!m_grids[a_dit].contains(a_cell)) {
    return;
  }

  for (int dir = 0; dir < SpaceDim; dir++) {
    for (int side = 0; side < 2; side++) {
      const IntVect other = a_cell + (2 * side - 1) * BASISV(dir);

      if (m_domain.contains(other) && refined(other, 0) != 0) {
        faces(a_cell, 2 * dir + side) = s_faceFiner;
      }
    }
  }
}

void
PolyhedralEBGraph::addGhostSurfaceCells()
{
  CH_TIME("PolyhedralEBGraph::addGhostSurfaceCells");

  // A box's surface container is exchanged into from the tiles that own its ghost cells, and a region is exchanged
  // cell for cell, so a ghost cell holds a surface exactly when the tile owning it does.
  LevelData<BaseFab<signed char>> mask;

  this->markSurfaces(mask);

  const DataIterator& dit  = m_grids.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box box = m_grids[din];

    const BaseFab<signed char>& marked = mask[din];

    IntVectSet& withSurface = m_surfaceCells[din];

    for (BoxIterator bit(marked.box() & m_domain.domainBox()); bit.ok(); ++bit) {
      if (!box.contains(bit()) && marked(bit(), 0) != 0) {
        withSurface |= bit();
      }
    }
  }
}

void
PolyhedralEBGraph::markRefined()
{
  CH_TIME("PolyhedralEBGraph::markRefined");

  // The covered region is the same list on every rank, so every box marks its own cells and ghost cells from it
  // with no communication, including ghost cells no tile of this level carries.
  const DataIterator& dit  = m_grids.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    BaseFab<signed char>& refined = m_refined[din];

    refined.setVal(0);

    const Box region = refined.box() & m_domain.domainBox();

    for (int i = 0; i < m_covered.size(); i++) {
      const Box overlap = m_covered[i] & region;

      if (!overlap.isEmpty()) {
        refined.setVal(1, overlap, 0);
      }
    }
  }
}

void
PolyhedralEBGraph::defineOuterFaces(const LevelData<BaseFab<signed char>>& a_carried)
{
  CH_TIME("PolyhedralEBGraph::defineOuterFaces");

  const Box& domainBox = m_domain.domainBox();

  const DataIterator& dit  = m_grids.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box                   box    = m_grids[din];
    const BaseFab<signed char>& marker = a_carried[din];

    BaseFab<signed char>& faces = m_faceStates[din];

    for (BoxIterator bit(box); bit.ok(); ++bit) {
      const IntVect iv = bit();

      for (int dir = 0; dir < SpaceDim; dir++) {
        for (int side = 0; side < 2; side++) {
          const int face = 2 * dir + side;

          if (faces(iv, face) == s_faceClosed) {
            continue;
          }

          const IntVect neighbour = iv + (2 * side - 1) * BASISV(dir);

          if (!domainBox.contains(neighbour)) {
            faces(iv, face) = s_faceBoundary;
          }
          else if (marker(neighbour, 0) == 0) {
            faces(iv, face) = s_faceCoarser;
          }
        }
      }
    }
  }
}

void
PolyhedralEBGraph::link(PolyhedralEBGraph& a_coarse, const PolyhedralEBGraph& a_fine)
{
  CH_TIME("PolyhedralEBGraph::link");

  if (!a_coarse.isDefined() || !a_fine.isDefined()) {
    MayDay::Error("PolyhedralEBGraph::link - both graphs must be defined");
  }
  if (refine(a_coarse.m_domain, 2) != a_fine.m_domain) {
    MayDay::Error("PolyhedralEBGraph::link - the fine domain is not the coarse domain refined by two");
  }

  const Box& domainBox = a_coarse.m_domain.domainBox();

  // A marker that is one on the fine tiles, coarsened, copied onto the coarse layout and its ghost cells. Where
  // it lands, the fine level carries the coarse cell.
  DisjointBoxLayout coarsenedFine;

  coarsen(coarsenedFine, a_fine.m_grids, 2);

  LevelData<BaseFab<signed char>> fineMarker(coarsenedFine, 1, IntVect::Zero);
  LevelData<BaseFab<signed char>> coarMarker(a_coarse.m_grids, 1, 2 * IntVect::Unit);

  const DataIterator& ditCoarsenedFine  = coarsenedFine.dataIterator();
  const DataIterator& ditCoar           = a_coarse.m_grids.dataIterator();
  const int           nboxCoarsenedFine = ditCoarsenedFine.size();
  const int           nboxCoar          = ditCoar.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nboxCoarsenedFine; mybox++) {
    const DataIndex& din = ditCoarsenedFine[mybox];

    fineMarker[din].setVal(1);
  }

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nboxCoar; mybox++) {
    const DataIndex& din = ditCoar[mybox];

    coarMarker[din].setVal(0);
  }

  const Copier copier(coarsenedFine, a_coarse.m_grids, a_coarse.m_domain, 2 * IntVect::Unit);

  fineMarker.copyTo(Interval(0, 0), coarMarker, Interval(0, 0), copier);

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nboxCoar; mybox++) {
    const DataIndex& din = ditCoar[mybox];

    const Box                   box    = a_coarse.m_grids[din];
    const BaseFab<signed char>& marker = coarMarker[din];

    const BaseFab<signed char>& refined = a_coarse.m_refined[din];
    BaseFab<signed char>&       faces   = a_coarse.m_faceStates[din];

    // The coarse level was told its covered region when it was defined, from the same tiles the fine level is
    // built over, so the two must agree cell for cell -- over the box and the two ghost cells a neighbour's body on
    // a level boundary reads. A disagreement means the levels were not built from one set of tiles.
    for (BoxIterator bit(grow(box, 2) & domainBox); bit.ok(); ++bit) {
      if ((refined(bit(), 0) != 0) != (marker(bit(), 0) != 0)) {
#pragma omp critical(PolyhedralEBGraph_report)
        {
          pout() << "PolyhedralEBGraph::link - cell " << bit() << " is " << ((refined(bit(), 0) != 0) ? "" : "not ")
                 << "in the coarse level's covered region but is " << ((marker(bit(), 0) != 0) ? "" : "not ")
                 << "covered by the fine level's tiles" << endl;

          MayDay::Error("PolyhedralEBGraph::link - the coarse level's covered region disagrees with the fine tiles");
        }
      }
    }

    for (BoxIterator bit(box); bit.ok(); ++bit) {
      const IntVect iv = bit();

      if (marker(iv, 0) != 0) {
        continue;
      }

      // an open face of an unrefined cell onto a refined neighbour is described by the fine level
      for (int dir = 0; dir < SpaceDim; dir++) {
        for (int side = 0; side < 2; side++) {
          const int face = 2 * dir + side;

          if (faces(iv, face) != s_faceSameLevel) {
            continue;
          }

          const IntVect neighbour = iv + (2 * side - 1) * BASISV(dir);

          if (domainBox.contains(neighbour) && marker(neighbour, 0) != 0) {
            faces(iv, face) = s_faceFiner;
          }
        }
      }
    }
  }
}

bool
PolyhedralEBGraph::isDefined() const noexcept
{
  return m_isDefined;
}

const ProblemDomain&
PolyhedralEBGraph::getDomain() const noexcept
{
  return m_domain;
}

RealVect
PolyhedralEBGraph::getDx() const noexcept
{
  return m_dx;
}

const DisjointBoxLayout&
PolyhedralEBGraph::getGrids() const noexcept
{
  return m_grids;
}

const LayoutData<IntVectSet>&
PolyhedralEBGraph::getCutCells() const noexcept
{
  return m_cutCells;
}

const LevelData<BaseFab<signed char>>&
PolyhedralEBGraph::getCellStates() const noexcept
{
  return m_cellStates;
}

const LevelData<BaseFab<signed char>>&
PolyhedralEBGraph::getFaceStates() const noexcept
{
  return m_faceStates;
}

const LevelData<BaseFab<signed char>>&
PolyhedralEBGraph::getRefinedMask() const noexcept
{
  return m_refined;
}

const LevelData<IVSFAB<PolyhedralEB::CutCellSurface>>&
PolyhedralEBGraph::getSurfaces() const noexcept
{
  return m_surfaces;
}

LevelData<IVSFAB<PolyhedralEB::CutCellSurface>>&
PolyhedralEBGraph::getSurfaces() noexcept
{
  return m_surfaces;
}

const LayoutData<IntVectSet>&
PolyhedralEBGraph::getSurfaceCells() const noexcept
{
  return m_surfaceCells;
}

const LayoutData<PolyhedralEB::CutCellFaceOverrides>&
PolyhedralEBGraph::getFaceOverrides() const noexcept
{
  return m_faceOverrides;
}

LayoutData<PolyhedralEB::CutCellFaceOverrides>&
PolyhedralEBGraph::getFaceOverrides() noexcept
{
  return m_faceOverrides;
}

#include <CD_NamespaceFooter.H>
