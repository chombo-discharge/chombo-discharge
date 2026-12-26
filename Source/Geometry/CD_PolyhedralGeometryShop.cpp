/*
 * SPDX-FileCopyrightText: 2021-2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_PolyhedralGeometryShop.cpp
 * @brief  Implementation of CD_PolyhedralGeometryShop.H
 * @author Robert Marskar
 */

// Std includes
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iterator>
#include <iomanip>
#include <limits>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <sstream>
#include <tuple>
#include <unordered_map>
#include <vector>

#ifdef CH_USE_HDF5
#include <hdf5.h>
#endif

// Chombo includes
#include <BRMeshRefine.H>
#include <BoxIterator.H>
#include <CH_assert.H>
#ifdef CH_USE_HDF5
#include <CH_HDF5.H>
#endif
#include <EBDataFactory.H>
#include <EBGraphFactory.H>
#include <EBISBox.H>
#include <EBISLayout.H>
#include <EBIndexSpace.H>
#include <IntVectSet.H>
#include <LoHiSide.H>
#include <MayDay.H>
#include <PolyGeom.H>
#include <SPMD.H>
#include <TreeIntVectSet.H>

// Our includes
#include <CD_PolyhedralEBUtils.H>
#include <CD_PolyUtils.H>
#include <CD_PolyhedralGeometryShop.H>
#include <CD_Case.H>
#include <CD_ComputationalGeometry.H>
#include <CD_LoadBalancing.H>
#include <CD_ParallelOps.H>
#include <CD_Timer.H>
#include <CD_NamespaceHeader.H>

Real
PolyhedralGeometryShop::AbortingIF::value(const RealVect& a_point) const
{
  pout() << "AbortingIF::value - evaluated at " << a_point << endl;

  MayDay::Error("AbortingIF::value - the implicit function was evaluated where only the graph may be read");

  return 0.0;
}

BaseIF*
PolyhedralGeometryShop::AbortingIF::newImplicitFunction() const
{
  return new AbortingIF();
}

#ifdef CH_USE_HDF5
void
PolyhedralGeometryShop::writeH5Attribute(const hid_t        a_where,
                                         const std::string& a_name,
                                         const hid_t        a_type,
                                         const hsize_t      a_count,
                                         const void*        a_data)
{
  const hid_t space     = (a_count == 1) ? H5Screate(H5S_SCALAR) : H5Screate_simple(1, &a_count, nullptr);
  const hid_t attribute = H5Acreate2(a_where, a_name.c_str(), a_type, space, H5P_DEFAULT, H5P_DEFAULT);

  H5Awrite(attribute, a_type, a_data);
  H5Aclose(attribute);
  H5Sclose(space);
}

void
PolyhedralGeometryShop::writeH5Slab(const hid_t        a_where,
                                    const std::string& a_name,
                                    const hid_t        a_type,
                                    const hsize_t      a_rows,
                                    const hsize_t      a_offset,
                                    const hsize_t      a_total,
                                    const hsize_t      a_columns,
                                    const void*        a_data,
                                    const hid_t        a_transfer)
{
  if (a_total == 0) {
    return;
  }

  const hsize_t dims[2] = {a_total, a_columns};
  const hsize_t mine[2] = {a_rows, a_columns};
  const hsize_t at[2]   = {a_offset, 0};

  const int rank = (a_columns > 1) ? 2 : 1;

  const hid_t space   = H5Screate_simple(rank, dims, nullptr);
  const hid_t dataset = H5Dcreate2(a_where, a_name.c_str(), a_type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  const hid_t memory  = (a_rows > 0) ? H5Screate_simple(rank, mine, nullptr) : H5Screate(H5S_NULL);

  if (a_rows > 0) {
    H5Sselect_hyperslab(space, H5S_SELECT_SET, at, nullptr, mine, nullptr);
  }
  else {
    H5Sselect_none(space);
  }

  H5Dwrite(dataset, a_type, memory, space, a_transfer, a_data);

  H5Sclose(memory);
  H5Dclose(dataset);
  H5Sclose(space);
}
#endif

void
PolyhedralGeometryShop::appendNodes(Vector<IrregNode>& a_nodes,
                                    const EBGraph&     a_graph,
                                    const EBData&      a_data,
                                    const IntVect&     a_cell,
                                    const bool         a_withMoments,
                                    const bool         a_withCoarser,
                                    const bool         a_withFiner)
{
  const Vector<VolIndex> vofs = a_graph.getVoFs(a_cell);

  for (int v = 0; v < vofs.size(); v++) {
    IrregNode node;

    node.m_cell        = a_cell;
    node.m_cellIndex   = vofs[v].cellIndex();
    node.m_coarserNode = a_withCoarser ? a_graph.coarsen(vofs[v]).cellIndex() : -1;

    if (a_withFiner) {
      node.m_finerNodes = a_graph.refine(vofs[v]);
    }

    node.m_volFrac       = a_withMoments ? a_data.volFrac(vofs[v]) : 0.0;
    node.m_volCentroid   = a_withMoments ? a_data.centroid(vofs[v]) : RealVect::Zero;
    node.m_bndryCentroid = a_withMoments ? a_data.bndryCentroid(vofs[v]) : RealVect::Zero;

#ifdef CD_RZ
    // EBData derives the boundary area and normal from the apertures with the Cartesian divergence theorem, which
    // r-weighted apertures do not satisfy, so the node carries the stored ones
    if (a_withMoments) {
      node.m_hasBndryAreaAndNormal = true;
      node.m_bndryArea             = a_data.bndryArea(vofs[v]);
      node.m_normal                = a_data.normal(vofs[v]);
    }
#endif

    for (int dir = 0; dir < SpaceDim; dir++) {
      for (SideIterator sit; sit.ok(); ++sit) {
        const int               index = IrregNode::index(dir, sit());
        const Vector<FaceIndex> faces = a_graph.getFaces(vofs[v], dir, sit());

        node.m_arc[index].resize(0);
        node.m_areaFrac[index].resize(0);
        node.m_faceCentroid[index].resize(0);

        for (int i = 0; i < faces.size(); i++) {
          node.m_arc[index].push_back(faces[i].isBoundary() ? -1 : faces[i].getVoF(sit()).cellIndex());
          node.m_areaFrac[index].push_back(a_withMoments ? a_data.areaFrac(faces[i]) : 0.0);
          node.m_faceCentroid[index].push_back(a_withMoments ? a_data.centroid(faces[i]) : RealVect::Zero);
        }
      }
    }

    a_nodes.push_back(node);
  }
}

void
PolyhedralGeometryShop::coarsePieces(Vector<Vector<VolIndex>>& a_pieces,
                                     const EBGraph&            a_fineGraph,
                                     const IntVect&            a_coarseCell)
{
  const Box children = refine(Box(a_coarseCell, a_coarseCell), 2);

  CH_assert(a_fineGraph.getRegion().contains(children));

  std::vector<VolIndex> vofs;

  for (BoxIterator cit(children); cit.ok(); ++cit) {
    const Vector<VolIndex> cellVoFs = a_fineGraph.getVoFs(cit());

    for (int v = 0; v < cellVoFs.size(); v++) {
      vofs.push_back(cellVoFs[v]);
    }
  }

  const int numVoFs = vofs.size();

  const auto find = [&](const VolIndex& a_vof) -> int {
    for (int i = 0; i < numVoFs; i++) {
      if (vofs[i] == a_vof) {
        return i;
      }
    }

    return -1;
  };

  std::vector<int> root(numVoFs);

  for (int i = 0; i < numVoFs; i++) {
    root[i] = i;
  }

  const auto rootOf = [&root](int a_index) -> int {
    while (root[a_index] != a_index) {
      a_index = root[a_index];
    }

    return a_index;
  };

  // the faces between siblings, each seen from its low side
  for (int i = 0; i < numVoFs; i++) {
    for (int dir = 0; dir < SpaceDim; dir++) {
      if (vofs[i].gridIndex()[dir] != 2 * a_coarseCell[dir]) {
        continue;
      }

      const Vector<FaceIndex> faces = a_fineGraph.getFaces(vofs[i], dir, Side::Hi);

      for (int n = 0; n < faces.size(); n++) {
        const int j = find(faces[n].getVoF(Side::Hi));

        CH_assert(j >= 0);

        const int a = rootOf(i);
        const int b = rootOf(j);

        root[std::max(a, b)] = std::min(a, b);
      }
    }
  }

  std::vector<int> number(numVoFs, -1);

  a_pieces.resize(0);

  for (int i = 0; i < numVoFs; i++) {
    const int r = rootOf(i);

    if (number[r] < 0) {
      number[r] = a_pieces.size();

      a_pieces.push_back(Vector<VolIndex>());
    }

    a_pieces[number[r]].push_back(vofs[i]);
  }
}

void
PolyhedralGeometryShop::writeCoarserLinks(Vector<IrregNode>& a_nodes, const EBGraph& a_graph, const Box& a_box)
{
  CH_TIME("PolyhedralGeometryShop::writeCoarserLinks");

  const Box coarseBox = coarsen(a_box, 2);

  CH_assert(refine(coarseBox, 2) == a_box);

  // where each cell's nodes start
  BaseFab<int> first(a_box, 1);

  first.setVal(-1);

  for (int n = 0; n < a_nodes.size(); n++) {
    const IntVect& cell = a_nodes[n].m_cell;

    if (a_box.contains(cell) && first(cell, 0) < 0) {
      first(cell, 0) = n;
    }
  }

  Vector<Vector<VolIndex>> pieces;
  Vector<IrregNode>        regular;

  for (BoxIterator bit(coarseBox); bit.ok(); ++bit) {
    const IntVect coarseCell = bit();

    bool allRegular = true;
    bool allCovered = true;

    for (BoxIterator cit(refine(Box(coarseCell, coarseCell), 2)); cit.ok(); ++cit) {
      allRegular = allRegular && a_graph.isRegular(cit());
      allCovered = allCovered && a_graph.isCovered(cit());
    }

    // children all regular are one piece and need no links, and children all covered make no pieces
    if (allRegular || allCovered) {
      continue;
    }

    PolyhedralGeometryShop::coarsePieces(pieces, a_graph, coarseCell);

    for (int p = 0; p < pieces.size(); p++) {
      for (int v = 0; v < pieces[p].size(); v++) {
        const VolIndex& vof  = pieces[p][v];
        const IntVect&  cell = vof.gridIndex();

        if (a_graph.isIrregular(cell)) {
          CH_assert(first(cell, 0) >= 0);

          IrregNode& node = a_nodes[first(cell, 0) + vof.cellIndex()];

          CH_assert(node.m_cell == cell && node.m_cellIndex == vof.cellIndex());

          node.m_coarserNode = p;
        }
        else if (p > 0) {
          IrregNode node;

          node.m_cell        = cell;
          node.m_cellIndex   = 0;
          node.m_isRegular   = true;
          node.m_coarserNode = p;

          regular.push_back(node);
        }
      }
    }
  }

  a_nodes.append(regular);
}

void
PolyhedralGeometryShop::linkRingFromCoarser(BaseFab<int>&      a_flags,
                                            Vector<IrregNode>& a_nodes,
                                            const Box&         a_region,
                                            const Box&         a_valid)
{
  CH_TIME("PolyhedralGeometryShop::linkRingFromCoarser");

  CH_assert(a_flags.box().contains(a_region));
  CH_assert(a_region.contains(a_valid));

  // where each cell's nodes start, and how many it has
  BaseFab<int> first(a_region, 1);
  BaseFab<int> count(a_region, 1);

  first.setVal(-1);
  count.setVal(0);

  for (int n = 0; n < a_nodes.size(); n++) {
    const IntVect& cell = a_nodes[n].m_cell;

    if (a_region.contains(cell)) {
      if (first(cell, 0) < 0) {
        first(cell, 0) = n;
      }

      CH_assert(first(cell, 0) + count(cell, 0) == n);

      count(cell, 0)++;
    }
  }

  Vector<IrregNode> linked;

  for (BoxIterator bit(a_region); bit.ok(); ++bit) {
    const IntVect cell = bit();

    if (a_flags(cell, 0) != AMRPolyhedralEBGraph::s_ringFromCoarser) {
      continue;
    }

    CH_assert(!a_valid.contains(cell));

    // One VoF, open across each face a cell of the box opens onto it: a regular cell is open over the whole face, and
    // a cut cell's VoFs say themselves whether they reach across. Its faces to other ghost cells are left closed,
    // since nothing kept reads them.
    IrregNode node;

    node.m_cell      = cell;
    node.m_cellIndex = 0;

    bool open      = false;
    bool openToCut = false;

    for (int dir = 0; dir < SpaceDim; dir++) {
      for (SideIterator sit; sit.ok(); ++sit) {
        const IntVect across = cell + sign(sit()) * BASISV(dir);
        const int     index  = IrregNode::index(dir, sit());
        const int     back   = IrregNode::index(dir, flip(sit()));

        node.m_arc[index].resize(0);
        node.m_areaFrac[index].resize(0);
        node.m_faceCentroid[index].resize(0);

        if (!a_valid.contains(across)) {
          continue;
        }

        if (a_flags(across, 0) == 1) {
          node.m_arc[index].push_back(0);
          node.m_areaFrac[index].push_back(1.0);
          node.m_faceCentroid[index].push_back(RealVect::Zero);

          open = true;

          continue;
        }

        if (a_flags(across, 0) != 0) {
          continue;
        }

        for (int n = first(across, 0); n >= 0 && n < first(across, 0) + count(across, 0); n++) {
          const IrregNode& other = a_nodes[n];

          if (other.m_arc[back].size() > 0) {
            CH_assert(other.m_arc[back].size() == 1 && other.m_arc[back][0] == 0);

            node.m_arc[index].push_back(other.m_cellIndex);
            node.m_areaFrac[index].push_back(other.m_areaFrac[back][0]);
            node.m_faceCentroid[index].push_back(other.m_faceCentroid[back][0]);

            open      = true;
            openToCut = true;
          }
        }
      }
    }

    // nothing of the box reaches it, so it is covered as far as the box can tell; reached only from regular cells, it
    // is regular as far as the box can tell
    if (!open) {
      a_flags(cell, 0) = -1;
    }
    else if (!openToCut) {
      a_flags(cell, 0) = 1;
    }
    else {
      a_flags(cell, 0) = 0;

      linked.push_back(node);
    }
  }

  a_nodes.append(linked);
}

bool
PolyhedralGeometryShop::isCrossed(const PolyhedralEB::CutCellSurface& a_surface) noexcept
{
  for (int e = 0; e < PolyhedralEB::CutCellSurface::s_numEdges; e++) {
    if (a_surface.hasCrossing(e)) {
      return true;
    }
  }

  // a corner on the surface counts as a crossing
  bool anyPositive = false;
  bool anyNegative = false;

  for (int c = 0; c < PolyhedralEB::CutCellSurface::s_numCorners; c++) {
    anyPositive = anyPositive || !(a_surface.m_corner[c] < 0.0);
    anyNegative = anyNegative || !(a_surface.m_corner[c] > 0.0);
  }

  return anyPositive && anyNegative;
}

long long
PolyhedralGeometryShop::cutRegularNextToMultiValued(BaseFab<int>&        a_flags,
                                                    Vector<IrregNode>&   a_nodes,
                                                    const Box&           a_region,
                                                    const Box&           a_valid,
                                                    const ProblemDomain& a_domain)
{
  CH_TIME("PolyhedralGeometryShop::cutRegularNextToMultiValued");

  CH_assert(a_flags.box().contains(a_region));
  CH_assert(a_region.contains(a_valid));

  BaseFab<int> first(a_region, 1);
  BaseFab<int> count(a_region, 1);

  first.setVal(-1);
  count.setVal(0);

  for (int n = 0; n < a_nodes.size(); n++) {
    const IntVect& cell = a_nodes[n].m_cell;

    if (a_region.contains(cell)) {
      if (first(cell, 0) < 0) {
        first(cell, 0) = n;
      }

      CH_assert(first(cell, 0) + count(cell, 0) == n);

      count(cell, 0)++;
    }
  }

  Vector<IrregNode> madeCut;

  long long numMadeCut = 0;

  for (BoxIterator bit(a_region); bit.ok(); ++bit) {
    const IntVect cell = bit();

    if (a_flags(cell, 0) != 1) {
      continue;
    }

    bool besideMulti = false;

    for (int dir = 0; dir < SpaceDim; dir++) {
      for (SideIterator sit; sit.ok(); ++sit) {
        const IntVect other = cell + sign(sit()) * BASISV(dir);

        besideMulti = besideMulti || (a_region.contains(other) && count(other, 0) > 1);
      }
    }

    if (!besideMulti) {
      continue;
    }

    IrregNode node;

    node.m_cell          = cell;
    node.m_cellIndex     = 0;
    node.m_volFrac       = 1.0;
    node.m_volCentroid   = RealVect::Zero;
    node.m_bndryCentroid = RealVect::Zero;

    for (BoxIterator cit(refine(Box(cell, cell), 2)); cit.ok(); ++cit) {
      node.m_finerNodes.push_back(VolIndex(cit(), 0));
    }

    for (int dir = 0; dir < SpaceDim; dir++) {
      for (SideIterator sit; sit.ok(); ++sit) {
        const int     index = IrregNode::index(dir, sit());
        const IntVect other = cell + sign(sit()) * BASISV(dir);

        node.m_arc[index].resize(0);
        node.m_areaFrac[index].resize(0);
        node.m_faceCentroid[index].resize(0);

        if (!a_domain.contains(other)) {
          node.m_arc[index].push_back(-1);
          node.m_areaFrac[index].push_back(1.0);
          node.m_faceCentroid[index].push_back(RealVect::Zero);
        }
        else if (a_region.contains(other) && count(other, 0) > 0) {
          const int back = IrregNode::index(dir, flip(sit()));

          for (int q = 0; q < count(other, 0); q++) {
            const IrregNode& across = a_nodes[first(other, 0) + q];

            for (int i = 0; i < across.m_arc[back].size(); i++) {
              node.m_arc[index].push_back(across.m_cellIndex);
              node.m_areaFrac[index].push_back(across.m_areaFrac[back][i]);
              node.m_faceCentroid[index].push_back(across.m_faceCentroid[back][i]);
            }
          }
        }
        else {
          node.m_arc[index].push_back(0);
          node.m_areaFrac[index].push_back(1.0);
          node.m_faceCentroid[index].push_back(RealVect::Zero);
        }
      }
    }

    a_flags(cell, 0) = 0;

    madeCut.push_back(node);

    if (a_valid.contains(cell)) {
      numMadeCut++;
    }
  }

  a_nodes.append(madeCut);

  return numMadeCut;
}

void
PolyhedralGeometryShop::cellSignature(FArrayBox&     a_signature,
                                      const EBGraph& a_graph,
                                      const EBData&  a_data,
                                      const Box&     a_region)
{
  CH_TIME("PolyhedralGeometryShop::cellSignature");

  CH_assert(a_signature.box().contains(a_region));
  CH_assert(a_signature.nComp() >= 2 + 3 * SpaceDim);

  for (BoxIterator bit(a_region); bit.ok(); ++bit) {
    const IntVect cell = bit();

    for (int comp = 0; comp < a_signature.nComp(); comp++) {
      a_signature(cell, comp) = 0.0;
    }

    if (a_graph.isCovered(cell)) {
      continue;
    }

    if (a_graph.isRegular(cell)) {
      a_signature(cell, 0) = 1.0;
      a_signature(cell, 1) = 1.0;

      for (int comp = 2 + SpaceDim; comp < 2 + 3 * SpaceDim; comp++) {
        a_signature(cell, comp) = 1.0;
      }

      continue;
    }

    const Vector<VolIndex> vofs = a_graph.getVoFs(cell);

    a_signature(cell, 0) = vofs.size();

    // The apertures of a cell side, gathered over its VoFs. The cell across the side holds the same faces, gathered in
    // the order of its own VoFs, so they are summed in increasing order for the two sides to agree bit for bit.
    std::vector<Real> apertures[2 * SpaceDim];

    for (int v = 0; v < vofs.size(); v++) {
      const Real volume = a_data.volFrac(vofs[v]);

      a_signature(cell, 1) += volume;

      for (int dir = 0; dir < SpaceDim; dir++) {
        a_signature(cell, 2 + dir) += volume * a_data.centroid(vofs[v])[dir];
      }

      for (int dir = 0; dir < SpaceDim; dir++) {
        for (SideIterator sit; sit.ok(); ++sit) {
          const Vector<FaceIndex> faces = a_graph.getFaces(vofs[v], dir, sit());

          for (int i = 0; i < faces.size(); i++) {
            apertures[2 * dir + (sit() == Side::Hi ? 1 : 0)].push_back(a_data.areaFrac(faces[i]));
          }
        }
      }
    }

    for (int side = 0; side < 2 * SpaceDim; side++) {
      std::sort(apertures[side].begin(), apertures[side].end());

      for (const Real aperture : apertures[side]) {
        a_signature(cell, 2 + SpaceDim + side) += aperture;
      }
    }
  }
}

PolyhedralGeometryShop::PolyhedralGeometryShop(const BaseIF&        a_localGeom,
                                               const int            a_verbosity,
                                               const RealVect&      a_dx,
                                               const RealVect&      a_probLo,
                                               const ProblemDomain& a_finestDomain,
                                               const ProblemDomain& a_scanLevel,
                                               const int            a_ebGhost,
                                               const Real           a_thrshdVoF,
                                               const bool           a_strict)
  : ScanShop(a_localGeom, a_verbosity, a_dx[0], a_probLo, a_finestDomain, a_scanLevel, a_ebGhost, a_thrshdVoF)
{
  CH_assert(a_dx[a_dx.minDir(false)] > 0.0);
  CH_assert(a_thrshdVoF >= 0.0 && a_thrshdVoF <= 1.0);

  m_strict          = a_strict;
  m_finestDx        = a_dx;
  m_volumeThreshold = a_thrshdVoF;
  m_compGeom        = nullptr;
  m_phase           = phase::gas;
  m_writeSurface    = false;
  m_writeGraph      = false;
#ifndef NDEBUG
  m_sanityCheck = true;
#else
  m_sanityCheck = false;
#endif
  m_profile                 = false;
  m_testCopy                = false;
  m_verbose                 = false;
  m_maxRefinement           = 1;
  m_unresolvedAction        = UnresolvedAction::Warn;
  m_fillSplitFluid          = true;
  m_extensionLoadByCutCells = false;

  // Hidden options, as ScanShop keeps its own.
  const Options&   options = PolyhedralGeometryShop::options();
  const Case::Json block   = Case::active().block("geometry.polyhedral", options, "PolyhedralGeometryShop");

  m_writeSurface  = options.value<bool>(block, "write_surface");
  m_writeGraph    = options.value<bool>(block, "write_graph");
  m_sanityCheck   = options.value<bool>(block, "sanity_check");
  m_profile       = options.value<bool>(block, "profile");
  m_testCopy      = options.value<bool>(block, "test_copy");
  m_verbose       = options.value<int>(block, "verbosity") > 0;
  m_maxRefinement = options.value<int>(block, "split_check_refinement");

  if (m_maxRefinement < 1 || (m_maxRefinement & (m_maxRefinement - 1)) != 0) {
    MayDay::Error("PolyhedralGeometryShop::PolyhedralGeometryShop - split_check_refinement must be a power of two");
  }

  const std::string action = options.value<std::string>(block, "unresolved_cells");

  if (action == "warn") {
    m_unresolvedAction = UnresolvedAction::Warn;
  }
  else {
    MayDay::Error("PolyhedralGeometryShop::PolyhedralGeometryShop - unresolved_cells must be warn");
  }

  const std::string splitFluid = options.value<std::string>(block, "fill_split_fluid");

  if (splitFluid == "always") {
    m_fillSplitFluid = true;
  }
  else if (splitFluid == "majority") {
    m_fillSplitFluid = false;
  }
  else {
    MayDay::Error("PolyhedralGeometryShop::PolyhedralGeometryShop - fill_split_fluid must be always or majority");
  }

  m_extensionLoadByCutCells = options.value<bool>(block, "extension_cut_cell_loads");

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::PolyhedralGeometryShop()" << endl;
  }
}

void
PolyhedralGeometryShop::setGrids(const ComputationalGeometry& a_compGeom, const phase::which_phase a_phase) noexcept
{
  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::setGrids" << endl;
  }

  m_compGeom = &a_compGeom;
  m_phase    = a_phase;
}

void
PolyhedralGeometryShop::buildGraphs()
{
  CH_TIME("PolyhedralGeometryShop::buildGraphs");

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::buildGraphs" << endl;
  }

  if (m_compGeom == nullptr) {
    MayDay::Error("PolyhedralGeometryShop::buildGraphs - setGrids has not been called");
  }

  const int numLevels  = m_compGeom->getNumGridLevels();
  const int startLevel = m_compGeom->getStartLevel();

  m_graphs.resize(numLevels);

  for (int lvl = 0; lvl < numLevels; lvl++) {
    m_graphs[lvl] = RefCountedPtr<PolyhedralEBGraph>(new PolyhedralEBGraph());
  }

  const std::string phaseName = (m_phase == phase::gas) ? "gas" : "solid";

  Timer timer("PolyhedralGeometryShop::buildGraphs (" + phaseName + ")");

  // The file the graph is written to or read from, if there is one. A level read from it is the level the function
  // gave when it was written, and everything after the cells is built from it as it was then.
  HDF5Handle* const handle   = m_compGeom->getGraphHandle();
  const bool        fromFile = m_compGeom->readsGraph();

  // Each level with cut tiles on its own, from this phase's implicit function.
  for (int lvl = startLevel; lvl < numLevels; lvl++) {
    const Vector<Box>& tiles = m_compGeom->getCutTiles(lvl);

    if (tiles.size() == 0) {
      continue;
    }

    // One ghost cell: the graph's own needs end at the ring around each box, through which it reads its
    // neighbors' surfaces; a consumer wanting a wider ring of cell states fills it from the geometry's
    // classification, which is the answer outside the tiles in any case.
    timer.startEvent("Define level " + std::to_string(lvl));
    // What the level above will carry here, coarsened onto this level. Known before this level is built, since
    // the tiles are the geometry's and not the graph's, so the snap can leave alone what will be resolved above.
    Vector<Box> covered;

    if (lvl + 1 < numLevels) {
      const Vector<Box>& finer = m_compGeom->getCutTiles(lvl + 1);

      for (int i = 0; i < finer.size(); i++) {
        covered.push_back(coarsen(finer[i], 2));
      }
    }

    const PolyhedralEBGraph* coarser = (lvl > startLevel && m_graphs[lvl - 1]->isDefined()) ? &(*m_graphs[lvl - 1])
                                                                                            : nullptr;

    if (handle != nullptr) {
#ifdef CH_USE_HDF5
      const std::string group = "/" + phaseName + "_level_" + std::to_string(lvl);

      if (handle->setGroup(group) != 0) {
        MayDay::Error(("PolyhedralGeometryShop::buildGraphs - the graph file has no group '" + group + "'").c_str());
      }
#endif
    }

    if (fromFile) {
      m_graphs[lvl]->define(*handle, tiles, m_compGeom->getDomain(lvl), m_probLo, m_compGeom->getDx(lvl), 1, covered);
    }
    else {
      m_graphs[lvl]->define(*m_baseIF,
                            tiles,
                            m_compGeom->getDomain(lvl),
                            m_probLo,
                            m_compGeom->getDx(lvl),
                            1,
                            covered,
                            coarser,
                            m_fillSplitFluid,
                            handle);
    }
    timer.stopEvent("Define level " + std::to_string(lvl));
  }

  // Then the fluid no regular cell reaches, on any level, is filled: anchoring spreads through each level and across
  // each level boundary until it stops everywhere.
  timer.startEvent("Fill sealed cells");

  for (int lvl = startLevel; lvl < numLevels; lvl++) {
    if (m_graphs[lvl]->isDefined() && (lvl == startLevel || !m_graphs[lvl - 1]->isDefined())) {
      m_graphs[lvl]->anchorUncarriedCells();
    }
  }

  while (true) {
    long long numNew = 0;

    for (int lvl = startLevel; lvl < numLevels; lvl++) {
      if (m_graphs[lvl]->isDefined()) {
        numNew += m_graphs[lvl]->spreadAnchors();
      }
    }

    for (int lvl = startLevel; lvl + 1 < numLevels; lvl++) {
      if (m_graphs[lvl]->isDefined() && m_graphs[lvl + 1]->isDefined()) {
        numNew += PolyhedralEBGraph::anchorAcrossLevels(*m_graphs[lvl], *m_graphs[lvl + 1]);
      }
    }

    if (numNew == 0) {
      break;
    }
  }

  for (int lvl = startLevel; lvl < numLevels; lvl++) {
    if (m_graphs[lvl]->isDefined()) {
      m_graphs[lvl]->fillSealedCells();
    }
  }

  timer.stopEvent("Fill sealed cells");

  // Then every level to the one above it, so the coarse side of each level boundary knows the fine side.
  for (int lvl = startLevel; lvl + 1 < numLevels; lvl++) {
    if (!m_graphs[lvl]->isDefined() || !m_graphs[lvl + 1]->isDefined()) {
      continue;
    }

    timer.startEvent("Link levels " + std::to_string(lvl) + "/" + std::to_string(lvl + 1));
    PolyhedralEBGraph::link(*m_graphs[lvl], *m_graphs[lvl + 1]);
    timer.stopEvent("Link levels " + std::to_string(lvl) + "/" + std::to_string(lvl + 1));
  }

  // Then every level's seams and closed faces, from the graphs alone, once.
  timer.startEvent("Stitch levels");
  this->stitchGraphs(m_graphs);
  timer.stopEvent("Stitch levels");

  if (m_profile) {
    timer.eventReport(pout(), false);
  }

  this->reportUnresolvedRefinement();
}

void
PolyhedralGeometryShop::buildMoments()
{
  CH_TIME("PolyhedralGeometryShop::buildMoments");

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::buildMoments" << endl;
  }

  if (m_graphs.size() == 0) {
    MayDay::Error("PolyhedralGeometryShop::buildMoments - buildGraphs has not run");
  }

  CH_assert(m_compGeom != nullptr);

  // A box whose type is regular or covered is set whole together with its ghost cell, which holds no cut cell only if
  // the box was classified with at least that cell around it.
  if (m_compGeom->getMaxGhostEB() < 1) {
    MayDay::Error("PolyhedralGeometryShop::buildMoments - the geometry's boxes were classified with no EB ghost cell");
  }

  // The extension cache holds tiles cut from the geometry built here, so it starts empty with each build.
  m_extensionGrids.resize(0);
  m_extensionGraphs.resize(0);
  m_extensionData.resize(0);
  m_extensionCutTiles.resize(0);

  const std::string phaseName = (m_phase == phase::gas) ? "gas" : "solid";

  Timer timer("PolyhedralGeometryShop::buildMoments (" + phaseName + ")");

  if (m_extensionLoadByCutCells) {
    timer.startEvent("Count tile cut cells");
    this->countTileCutCells();
    timer.stopEvent("Count tile cut cells");
  }

  const int numLevels = m_compGeom->getNumGridLevels();

  // The geometry's own grids, every box of every level. As ScanShop does, the boxes holding this phase's cut cells and
  // the regular or covered ones are distributed separately, a box at a time, so that every rank gets its share of the
  // cut cells, where nearly all the work is.
  std::vector<DisjointBoxLayout> grids(numLevels);
  std::vector<ProblemDomain>     domains(numLevels);

  timer.startEvent("Balance boxes");

  for (int lvl = 0; lvl < numLevels; lvl++) {
    domains[lvl] = m_compGeom->getDomain(lvl);

    const Vector<Box>& boxes = m_compGeom->getBoxes(lvl);

    Vector<Box> cutBoxes;
    Vector<Box> wholeBoxes;

    for (int i = 0; i < boxes.size(); i++) {
      if (m_compGeom->classify(boxes[i], lvl, m_phase) == GeometryService::Irregular) {
        cutBoxes.push_back(boxes[i]);
      }
      else {
        wholeBoxes.push_back(boxes[i]);
      }
    }

    LoadBalancing::sort(cutBoxes, m_boxSorting);
    LoadBalancing::sort(wholeBoxes, m_boxSorting);

    Vector<int> cutRanks;
    Vector<int> wholeRanks;

    if (cutBoxes.size() > 0) {
      LoadBalancing::makeBalance(cutRanks, Vector<long>(cutBoxes.size(), 1L), cutBoxes);
    }

    if (wholeBoxes.size() > 0) {
      LoadBalancing::makeBalance(wholeRanks, Vector<long>(wholeBoxes.size(), 1L), wholeBoxes);
    }

    Vector<Box> allBoxes;
    Vector<int> allRanks;

    allBoxes.append(cutBoxes);
    allBoxes.append(wholeBoxes);
    allRanks.append(cutRanks);
    allRanks.append(wholeRanks);

    grids[lvl].define(allBoxes, allRanks, domains[lvl]);
  }

  timer.stopEvent("Balance boxes");

  // The boxes that read the copy: assembleLevel sets the others whole without it. A layout sorts its boxes, so they are
  // told apart in its own order.
  std::vector<std::vector<char>> cutOnly(numLevels);

  for (int lvl = 0; lvl < numLevels; lvl++) {
    const Vector<Box> boxes = grids[lvl].boxArray();

    cutOnly[lvl].resize(boxes.size());

    for (int i = 0; i < boxes.size(); i++) {
      cutOnly[lvl][i] = (m_compGeom->classify(boxes[i], lvl, m_phase) == GeometryService::Irregular) ? 1 : 0;
    }
  }

  // The graph, copied onto the cut boxes with the one ghost cell assembleLevel reads, and under test_copy onto every
  // box too, for the check of the boxes set whole.
  AMRPolyhedralEBGraph copy;
  AMRPolyhedralEBGraph everyBox;

  timer.startEvent("Copy graphs");
  this->copyGraphs(copy, grids, domains, s_ownRing, cutOnly);
  timer.stopEvent("Copy graphs");

  if (m_testCopy) {
    this->copyGraphs(everyBox, grids, domains, s_ownRing, std::vector<std::vector<char>>(numLevels));
  }

  m_ebGraphs.resize(0);
  m_ebData.resize(0);
  m_ebGraphs.resize(numLevels);
  m_ebData.resize(numLevels);

  // Finest first: a level's cells the next finer level covers come from coarsening that level, which is complete by
  // then.
  long long numInexact  = 0;
  long long numPromoted = 0;

  for (int lvl = numLevels - 1; lvl >= 0; lvl--) {
    if (grids[lvl].size() == 0) {
      continue;
    }

    LevelData<EBGraph> coarsenedGraph;
    LevelData<EBData>  coarsenedData;

    const bool haveFiner = lvl + 1 < numLevels && !m_ebGraphs[lvl + 1].isNull();

    if (haveFiner) {
      timer.startEvent("Coarsen level " + std::to_string(lvl + 1) + "/" + std::to_string(lvl));
      this->coarsenLevel(coarsenedGraph, coarsenedData, numInexact, grids, domains, lvl + 1);
      timer.stopEvent("Coarsen level " + std::to_string(lvl + 1) + "/" + std::to_string(lvl));
    }

    timer.startEvent("Assemble level " + std::to_string(lvl));
    this->assembleLevel(numPromoted,
                        copy,
                        m_testCopy ? everyBox : copy,
                        haveFiner ? &coarsenedGraph : nullptr,
                        haveFiner ? &coarsenedData : nullptr,
                        grids,
                        domains,
                        lvl);
    timer.stopEvent("Assemble level " + std::to_string(lvl));
  }

  numInexact  = ParallelOps::sum(numInexact);
  numPromoted = ParallelOps::sum(numPromoted);

  // What each stored level holds, counted over the valid cells: the boxes with cut cells, the cut cells, how many of
  // them are multi-valued, and the volumes of fluid in them.
  timer.startEvent("Count cut cells");

  for (int lvl = 0; lvl < numLevels; lvl++) {
    long long numCutBoxes = 0;
    long long numCutCells = 0;
    long long numMulti    = 0;
    long long numCutVoFs  = 0;

    if (!m_ebGraphs[lvl].isNull()) {
      const LevelData<EBGraph>& graph = *m_ebGraphs[lvl];
      const DisjointBoxLayout&  dbl   = graph.disjointBoxLayout();
      const DataIterator&       dit   = dbl.dataIterator();
      const int                 nbox  = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : numCutBoxes, numCutCells, numMulti, numCutVoFs)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];
        const Box&       box = dbl[din];
        const EBGraph&   ebg = graph[din];

        const IntVectSet irreg = ebg.getIrregCells(box);

        if (irreg.isEmpty()) {
          continue;
        }

        numCutBoxes += 1;
        numCutCells += irreg.numPts();
        numMulti += ebg.getMultiCells(box).numPts();

        for (IVSIterator ivsIt(irreg); ivsIt.ok(); ++ivsIt) {
          numCutVoFs += ebg.getVoFs(ivsIt()).size();
        }
      }
    }

    numCutBoxes = ParallelOps::sum(numCutBoxes);
    numCutCells = ParallelOps::sum(numCutCells);
    numMulti    = ParallelOps::sum(numMulti);
    numCutVoFs  = ParallelOps::sum(numCutVoFs);

    if (procID() == 0) {
      pout() << "PolyhedralGeometryShop::buildMoments (" << phaseName << ") - level " << lvl << ", domain "
             << domains[lvl].domainBox() << ": " << numCutCells << " cut cells (" << numMulti << " multi-valued, "
             << numCutVoFs << " cut VoFs) in " << numCutBoxes << " of " << grids[lvl].size() << " boxes" << endl;
    }
  }

  timer.stopEvent("Count cut cells");

  // The multi-valued cells of every stored level, on every rank, for extendLevel: a regular cell beside one is made a
  // full cut cell, so a tile beside one is cut even if no surface lies over the tile itself.
  timer.startEvent("Gather multi-valued cells");

  m_multiValuedCells.resize(numLevels);

  for (int lvl = 0; lvl < numLevels; lvl++) {
    m_multiValuedCells[lvl].makeEmpty();

    if (m_ebGraphs[lvl].isNull()) {
      continue;
    }

    const LevelData<EBGraph>& graph = *m_ebGraphs[lvl];
    const DisjointBoxLayout&  dbl   = graph.disjointBoxLayout();
    const DataIterator&       dit   = dbl.dataIterator();
    const int                 nbox  = dit.size();

    Vector<Box> mine;

#pragma omp parallel
    {
      Vector<Box> threadCells;

#pragma omp for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        const IntVectSet multi = graph[din].getMultiCells(dbl[din]);

        for (IVSIterator ivsIt(multi); ivsIt.ok(); ++ivsIt) {
          threadCells.push_back(Box(ivsIt(), ivsIt()));
        }
      }

      // the cells go into a set, so the threads may append in any order
#pragma omp critical(PolyhedralGeometryShop_multiValuedCells)
      mine.append(threadCells);
    }

    constexpr int root = 0;

    Vector<Vector<Box>> all;
    Vector<Box>         cells;

    gather(all, mine, root);

    if (procID() == root) {
      for (int r = 0; r < all.size(); r++) {
        cells.append(all[r]);
      }
    }

    broadcast(cells, root);

    for (int i = 0; i < cells.size(); i++) {
      m_multiValuedCells[lvl] |= cells[i].smallEnd();
    }
  }

  timer.stopEvent("Gather multi-valued cells");

  if (m_profile) {
    timer.eventReport(pout(), false);
  }

  if (m_testCopy && procID() == 0) {
    pout() << "PolyhedralGeometryShop::buildMoments - " << numInexact
           << " coarsened cells whose moments differ from the sums over their children, " << numPromoted
           << " regular cells beside a multi-valued one written as full cut cells" << endl;
  }

  if (m_testCopy && numInexact > 0) {
    MayDay::Error("PolyhedralGeometryShop::buildMoments - coarsening does not sum the finer moments");
  }
}

void
PolyhedralGeometryShop::extensionTiles(Vector<Box>&             a_tiles,
                                       const DisjointBoxLayout& a_grids,
                                       const ProblemDomain&     a_domain,
                                       const int                a_graphGhost) const
{
  CH_TIME("PolyhedralGeometryShop::extensionTiles");

  CH_assert(m_compGeom != nullptr);

  const int  tile       = m_compGeom->getMinBlockSize();
  const int  geom       = this->destinationLevel(a_domain);
  const bool haveStored = geom < m_ebGraphs.size() && !m_ebGraphs[geom].isNull();

  // This rank's tiles, as single cells in tile coordinates. Neighboring boxes reach into the same tiles, so the list
  // repeats them until it is made unique.
  Vector<Box> mine;

  const DisjointBoxLayout storedGrids = haveStored ? m_ebGraphs[geom]->disjointBoxLayout() : DisjointBoxLayout();
  const Vector<Box>       storedBoxes = haveStored ? storedGrids.boxArray() : Vector<Box>();

  const DataIterator& dit  = a_grids.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel
  {
    Vector<Box> threadTiles;

#pragma omp for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box region = grow(a_grids[din], a_graphGhost) & a_domain.domainBox();

      for (BoxIterator bit(coarsen(region, tile)); bit.ok(); ++bit) {
        const Box tileBox = refine(Box(bit(), bit()), tile) & a_domain.domainBox();

        long long numStored = 0;

        if (haveStored) {
          Vector<int> hits;

          storedGrids.intersecting(tileBox, hits);

          for (int h = 0; h < hits.size(); h++) {
            numStored += (storedBoxes[hits[h]] & tileBox).numPts();
          }
        }

        if (numStored == tileBox.numPts()) {
          continue;
        }

        // makeGrids builds the tiled levels from whole tiles and covers the levels coarser than the start domain with
        // boxes, so a tile is either held whole or not at all.
        if (numStored > 0) {
#pragma omp critical(PolyhedralGeometryShop_fatal)
          {
            pout() << "PolyhedralGeometryShop::extensionTiles - tile " << tileBox << " is held in part" << endl;

            MayDay::Error("PolyhedralGeometryShop::extensionTiles - a tile is held in part by the geometry's boxes");
          }
        }

        threadTiles.push_back(Box(bit(), bit()));
      }
    }

    // the list is sorted and made unique below, so the threads may append in any order
#pragma omp critical(PolyhedralGeometryShop_extensionTiles)
    mine.append(threadTiles);
  }

  const auto lessThan = [](const Box& a_a, const Box& a_b) -> bool {
    return a_a.smallEnd().lexLT(a_b.smallEnd());
  };

  const auto unique = [&lessThan](Vector<Box>& a_boxes) -> void {
    std::vector<Box>& boxes = a_boxes.stdVector();

    std::sort(boxes.begin(), boxes.end(), lessThan);

    boxes.erase(std::unique(boxes.begin(), boxes.end()), boxes.end());
  };

  unique(mine);

  // The tiles of every rank, made unique on one rank and handed to all, so that every rank balances the same list.
  constexpr int root = 0;

  Vector<Vector<Box>> all;

  gather(all, mine, root);

  Vector<Box> tiles;

  if (procID() == root) {
    for (int r = 0; r < all.size(); r++) {
      tiles.append(all[r]);
    }

    unique(tiles);
  }

  broadcast(tiles, root);

  a_tiles.resize(tiles.size());

  for (int i = 0; i < tiles.size(); i++) {
    a_tiles[i] = refine(tiles[i], tile) & a_domain.domainBox();
  }
}

void
PolyhedralGeometryShop::extensionLoads(Vector<long>& a_loads, const Vector<Box>& a_tiles, const int a_level) const
{
  CH_TIME("PolyhedralGeometryShop::extensionLoads");

  CH_assert(m_compGeom != nullptr);

  const int numTiles = a_tiles.size();
  const int numRanks = numProc();
  const int myRank   = procID();

  std::vector<long long> loads(numTiles, 0);

  // Each rank weighs every numRanks-th tile; the others contribute zero to it in the sum.
  for (int i = myRank; i < numTiles; i += numRanks) {
    std::vector<std::vector<std::pair<int, Box>>> owned;

    m_compGeom->ownedPieces(owned, a_tiles[i], a_level);

    double load = 1.0;

    for (int lvl = 0; lvl < static_cast<int>(owned.size()); lvl++) {
      if (owned[lvl].empty()) {
        continue;
      }

      const Vector<Box>& tiles = m_compGeom->getCutTiles(lvl);

      // a cut cell has about 2^(SpaceDim - 1) cut children per level it is subdivided
      const int    depth  = std::max(0, a_level - lvl);
      const double growth = std::pow(2.0, (SpaceDim - 1) * depth);

      for (const std::pair<int, Box>& piece : owned[lvl]) {
        const double share = static_cast<double>(piece.second.numPts()) /
                             static_cast<double>(tiles[piece.first].numPts());

        load += growth * share * static_cast<double>(m_tileCutCells[lvl][piece.first]);
      }
    }

    loads[i] = std::llround(load);
  }

#ifdef CH_MPI
  MPI_Allreduce(MPI_IN_PLACE, loads.data(), numTiles, MPI_LONG_LONG, MPI_SUM, Chombo_MPI::comm);
#endif

  a_loads.resize(numTiles);

  for (int i = 0; i < numTiles; i++) {
    a_loads[i] = static_cast<long>(loads[i]);
  }
}

void
PolyhedralGeometryShop::extendLevel(LevelData<EBGraph>&      a_graph,
                                    LevelData<EBData>&       a_data,
                                    const DisjointBoxLayout& a_tiles,
                                    const ProblemDomain&     a_domain,
                                    const bool               a_skipUncut) const
{
  CH_TIME("PolyhedralGeometryShop::extendLevel");

  AMRPolyhedralEBGraph copy;

  this->copyGraphs(copy,
                   std::vector<DisjointBoxLayout>{a_tiles},
                   std::vector<ProblemDomain>{a_domain},
                   s_cutRing,
                   std::vector<std::vector<char>>(1));

  EBGraphFactory graphFactory(a_domain);
  EBDataFactory  dataFactory;

  a_graph.define(a_tiles, 1, IntVect::Unit, graphFactory);
  a_data.define(a_tiles, 1, IntVect::Zero, dataFactory);

  // a level whose domain does not coarsen by two has no coarser level to link to
  const bool hasCoarser = refine(coarsen(a_domain.domainBox(), 2), 2) == a_domain.domainBox();

  long long numCollapsed = 0;
  long long numFiner     = 0;
  long long numSkipped   = 0;

  const DataIterator& dit  = a_tiles.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : numCollapsed, numFiner, numSkipped)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box box    = a_tiles[din];
    const Box region = grow(box, 1) & a_domain.domainBox();

    EBGraph& graph = a_graph[din];
    EBData&  data  = a_data[din];

    const GeometryService::InOut type = m_compGeom->classify(region, a_domain, m_phase);

    if (type != GeometryService::Irregular) {
      if (type == GeometryService::Regular) {
        graph.setToAllRegular();
      }
      else {
        graph.setToAllCovered();
      }

      data.define(graph, Vector<IrregNode>(), box, this->levelDx(graph.getDomain()));

      continue;
    }

    // A tile none of whose own cells has a surface over it is regular or covered whole, as the cells over it are, and
    // is set whole without being cut. Only its own cells are copied out of it, and they read the ghost cell only
    // where it has more than one VoF: a regular cell beside one is made a full cut cell. A cell cut from an ancestor
    // has one VoF, so the ghost cell matters only where the geometry holds it at the tile's level or finer.
    if (a_skipUncut) {
      const int tileLevel = copy.getGeometryLevel(0);
      const Box ghosted   = grow(box, 1) & a_domain.domainBox();

      bool hasSurface = false;

      for (int src = 0; src < copy.getNumSourceLevels() && !hasSurface; src++) {
        const std::vector<IntVect>& cells = copy.getSurfaceCells(0, din, src);

        if (cells.empty()) {
          continue;
        }

        // The surface cells are on their own level, which is coarser than the tile's, as fine, or finer. One over a
        // ghost cell counts only if the ghost cell is multi-valued, which only a cell stored at the tile's level can
        // be, a finer one being coarsened onto it.
        const bool coarser = src < tileLevel;
        const Box  valid   = coarser ? coarsen(box, 1 << (tileLevel - src)) : refine(box, 1 << (src - tileLevel));
        const Box  ring = coarser ? coarsen(ghosted, 1 << (tileLevel - src)) : refine(ghosted, 1 << (src - tileLevel));

        for (const IntVect& cell : cells) {
          // A cell the copy carries a surface for need not be cut: its corners can all lie on one side.
          const PolyhedralEB::CutCellSurface* surface = copy.getSourceSurface(0, din, src, cell);

          if (surface == nullptr || !PolyhedralGeometryShop::isCrossed(*surface)) {
            continue;
          }

          if (valid.contains(cell)) {
            hasSurface = true;
          }
          else if (!coarser && ring.contains(cell)) {
            const IntVect tileCell = coarsen(cell, 1 << (src - tileLevel));

            hasSurface = tileLevel < m_multiValuedCells.size() && m_multiValuedCells[tileLevel].contains(tileCell);
          }

          if (hasSurface) {
            break;
          }
        }
      }

      // A cell can be cut with no surface crossing it, beside a filled cell or beside a finer level, and closes faces
      // that its children must close too. Such a tile is cut, and so is one whose own cells are not all the same.
      int  state = PolyhedralEBGraph::s_regular;
      bool whole = !hasSurface;

      if (whole) {
        state = copy.getState(0, din, box.smallEnd());

        for (BoxIterator bit(box); bit.ok() && whole; ++bit) {
          whole = copy.getState(0, din, bit()) == state;
        }

        whole = whole && (state == PolyhedralEBGraph::s_regular || state == PolyhedralEBGraph::s_covered);
      }

      if (whole) {
        if (state == PolyhedralEBGraph::s_regular) {
          graph.setToAllRegular();
        }
        else {
          graph.setToAllCovered();
        }

        data.define(graph, Vector<IrregNode>(), box, this->levelDx(graph.getDomain()));

        numSkipped++;

        continue;
      }
    }

    BaseFab<int>      flags;
    Vector<IrregNode> nodes;

    BaseFab<bool> all(grow(copy.getGrids(0)[din], copy.getGhost()) & a_domain.domainBox(), 1);

    all.setVal(true);

    copy.fillNodes(flags, nodes, numCollapsed, numFiner, 0, din, all, true, this->levelDx(copy.getDomain(0)), m_probLo);

    Vector<IrregNode> held;

    for (int n = 0; n < nodes.size(); n++) {
      if (region.contains(nodes[n].m_cell)) {
        held.push_back(nodes[n]);
      }
    }

    PolyhedralGeometryShop::cutRegularNextToMultiValued(flags, held, region, box, a_domain);

    // Every cell is cut from an ancestor, which is one VoF: a multi-valued cell is coarsened from children that are all
    // stored, so no extension is finer than it.
    for (int n = 0; n < held.size(); n++) {
      held[n].m_coarserNode = hasCoarser ? 0 : -1;
    }

    graph.buildGraph(flags, held, region, a_domain);

    data.define(graph, held, box, this->levelDx(graph.getDomain()));
  }

  if (ParallelOps::sum(numFiner) > 0) {
    MayDay::Error("PolyhedralGeometryShop::extendLevel - a cell a finer level owns lies outside that level's boxes");
  }

  numCollapsed = ParallelOps::sum(numCollapsed);

  numSkipped = ParallelOps::sum(numSkipped);

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::extendLevel - " << numSkipped << " of " << a_tiles.size()
           << " tiles set whole without being cut, " << numCollapsed
           << " cells cut from their ancestors with fluid in more than one piece, kept as one" << endl;
  }
}

void
PolyhedralGeometryShop::countTileCutCells()
{
  CH_TIME("PolyhedralGeometryShop::countTileCutCells");

  CH_assert(m_compGeom != nullptr);

  const int numLevels = m_compGeom->getNumGridLevels();

  m_tileCutCells.resize(numLevels);

  for (int lvl = 0; lvl < numLevels; lvl++) {
    const Vector<Box>& tiles = m_compGeom->getCutTiles(lvl);

    std::vector<long long> counts(tiles.size(), 0);

    if (lvl < m_graphs.size() && !m_graphs[lvl].isNull() && m_graphs[lvl]->isDefined()) {
      const DisjointBoxLayout& layout = m_graphs[lvl]->getGrids();
      const Vector<Box>        boxes  = layout.boxArray();

      // the tiles are the layout's boxes, one for one, though not in the same order
      std::vector<int> boxTile(boxes.size(), -1);

      for (int t = 0; t < tiles.size(); t++) {
        Vector<int> hits;

        layout.intersecting(tiles[t], hits);

        for (int h = 0; h < hits.size(); h++) {
          if (boxes[hits[h]] == tiles[t]) {
            boxTile[hits[h]] = t;
          }
        }
      }

      const DataIterator& dit  = layout.dataIterator();
      const int           nbox = dit.size();

      // each box is one tile, so every box writes its own entry of counts
#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        const int t = boxTile[layout.index(din)];

        CH_assert(t >= 0);

        counts[t] = m_graphs[lvl]->getSurfaceCells()[din].numPts();
      }
    }

#ifdef CH_MPI
    MPI_Allreduce(MPI_IN_PLACE, counts.data(), counts.size(), MPI_LONG_LONG, MPI_SUM, Chombo_MPI::comm);
#endif

    m_tileCutCells[lvl] = Vector<long long>(counts);
  }
}

void
PolyhedralGeometryShop::makeCutGrids(DisjointBoxLayout&       a_cutGrids,
                                     std::vector<int>&        a_cutSlot,
                                     const DisjointBoxLayout& a_grids,
                                     const int                a_level) const
{
  CH_TIME("PolyhedralGeometryShop::makeCutGrids");

  const Vector<Box> boxes = a_grids.boxArray();
  const Vector<int> ranks = a_grids.procIDs();

  Vector<Box> cutBoxes;
  Vector<int> cutRanks;

  for (int i = 0; i < boxes.size(); i++) {
    if (m_compGeom->classify(boxes[i], a_level, m_phase) == GeometryService::Irregular) {
      cutBoxes.push_back(boxes[i]);
      cutRanks.push_back(ranks[i]);
    }
  }

  a_cutGrids.define(cutBoxes, cutRanks, a_grids.physDomain());

  // Both layouts are sorted, so the cut boxes on this rank come in the same order in both.
  const DataIterator& dit    = a_grids.dataIterator();
  const DataIterator& ditCut = a_cutGrids.dataIterator();

  a_cutSlot.assign(dit.size(), -1);

  int next = 0;

  for (int mybox = 0; mybox < dit.size(); mybox++) {
    if (next < ditCut.size() && a_cutGrids[ditCut[next]] == a_grids[dit[mybox]]) {
      a_cutSlot[mybox] = next;

      next++;
    }
  }

  if (next != ditCut.size()) {
    MayDay::Error("PolyhedralGeometryShop::makeCutGrids - the cut boxes are not in the order of the grids");
  }
}

void
PolyhedralGeometryShop::coarsenLevel(LevelData<EBGraph>&                   a_coarGraph,
                                     LevelData<EBData>&                    a_coarData,
                                     long long&                            a_numInexact,
                                     const std::vector<DisjointBoxLayout>& a_grids,
                                     const std::vector<ProblemDomain>&     a_domains,
                                     const int                             a_fineLevel) const
{
  CH_TIME("PolyhedralGeometryShop::coarsenLevel");

  const int f = a_fineLevel;
  const int k = a_fineLevel - 1;

  const Interval interv(0, 0);

  DisjointBoxLayout coarsened;

  coarsen(coarsened, a_grids[f], 2);

  EBGraphFactory fineGraphFactory(a_domains[f]);
  EBGraphFactory coarGraphFactory(a_domains[k]);
  EBDataFactory  dataFactory;

  // The finished fine level on its own boxes, with the moments of the fine cells under each coarse cell of a box and
  // its one ghost cell, and the graph one fine cell beyond those, which their faces read. Copied into fresh containers,
  // since Chombo's copy adds the VoFs it receives to those a cell already holds.
  constexpr int fineGraphGhost = 3;
  constexpr int fineDataGhost  = 2;

  // Only on the cut boxes. A regular or covered fine box coarsens whole from its own graph, and a copy of a cut cell
  // into its ghost cells would store the whole box a cell at a time.
  DisjointBoxLayout cutFine;
  std::vector<int>  cutSlot;

  this->makeCutGrids(cutFine, cutSlot, a_grids[f], f);

  LevelData<EBGraph> fineGraph(cutFine, 1, fineGraphGhost * IntVect::Unit, fineGraphFactory);
  LevelData<EBData>  fineData(cutFine, 1, fineDataGhost * IntVect::Unit, dataFactory);

  m_ebGraphs[f]->copyTo(interv, fineGraph, interv);

  const DataIterator& ditFine  = cutFine.dataIterator();
  const int           nboxFine = ditFine.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nboxFine; mybox++) {
    const DataIndex& din = ditFine[mybox];

    const Box region = grow(cutFine[din], fineDataGhost) & a_domains[f].domainBox();

    fineData[din].defineVoFData(fineGraph[din], region);
    fineData[din].defineFaceData(fineGraph[din], region);
  }

  m_ebData[f]->copyTo(interv, fineData, interv);

  a_coarGraph.define(coarsened, 1, IntVect::Unit, coarGraphFactory);
  a_coarData.define(coarsened, 1, IntVect::Zero, dataFactory);

  const Real volumeScale = 1.0 / static_cast<Real>(1 << SpaceDim);
  const Real faceScale   = 1.0 / static_cast<Real>(1 << (SpaceDim - 1));

  const RealVect coarDx = this->levelDx(a_domains[k]);
  const RealVect fineDx = this->levelDx(a_domains[f]);

  const Vector<Box> fineBoxes = a_grids[f].boxArray();

  const DataIterator& dit  = coarsened.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box box  = coarsened[din];
    const int slot = cutSlot[mybox];

    // a box that is not cut is read from the finished fine level itself, where it is all regular or all covered
    const EBGraph& graph = (slot >= 0) ? fineGraph[ditFine[slot]] : (*m_ebGraphs[f])[din];

    // A fine box all regular or all covered out to its ghost cells coarsens whole. Only the box's own cells of the
    // coarsened graph are copied on, so its ghost cells need not be told apart.
    if (graph.isAllRegular() || graph.isAllCovered()) {
      if (graph.isAllRegular()) {
        a_coarGraph[din].setToAllRegular();
      }
      else {
        a_coarGraph[din].setToAllCovered();
      }

      a_coarData[din].define(a_coarGraph[din], Vector<IrregNode>(), box);

      continue;
    }

    // The moments of the children read through an EBISBox, which answers regular cells as well as cut ones. A face
    // is read from the child's side: the cell across may lie outside the fine boxes, where the copied graph holds
    // nothing, and EBISBox would read any face beside a regular cell as fully open.
    EBISBox data;

    // A box the geometry classifies as regular or covered has no cut-box slot, and its graph must then be whole.
    if (slot < 0) {
      MayDay::Error("PolyhedralGeometryShop::coarsenLevel - a box that is not cut holds cut cells");
    }

    const DataIndex& dinFine = ditFine[slot];

    data.define(fineGraph[dinFine], fineData[dinFine], dinFine);

    const EBData& faceData = fineData[dinFine];

    // Which coarse cells around the box lie under the fine level: the fine boxes are blocked by two, so such a cell has
    // all of its children in them.
    const Box around = grow(box, 1) & a_domains[k].domainBox();

    BaseFab<int> underFiner(around, 1);

    underFiner.setVal(0);

    Vector<int> hits;

    a_grids[f].intersecting(refine(around, 2), hits);

    for (int h = 0; h < hits.size(); h++) {
      const Box overlap = coarsen(fineBoxes[hits[h]], 2) & around;

      if (!overlap.isEmpty()) {
        underFiner.setVal(1, overlap, 0);
      }
    }

    // a coarse cell's center to the center of one of its children, in coarse cells
    const auto offset = [](const IntVect& a_child, const IntVect& a_cell) -> RealVect {
      RealVect shift;

      for (int d = 0; d < SpaceDim; d++) {
        shift[d] = 0.5 * static_cast<Real>(a_child[d] - 2 * a_cell[d]) - 0.25;
      }

      return shift;
    };

    // The coarse graph is built over the box and its ghost cell, since the moments of the box's faces read the cells
    // across them. A ghost cell the level owns is written regular, the one VoF the coarsened cells' faces lead into;
    // a coarsened ghost cell keeps only its faces toward cells of the ring.
    BaseFab<int>      flags(around, 1);
    Vector<IrregNode> nodes;

    // a coarse cell's VoFs are the pieces its children fall into, numbered as coarsePieces numbers them
    Vector<Vector<VolIndex>> pieces;
    Vector<Vector<VolIndex>> acrossPieces;

    for (BoxIterator bit(around); bit.ok(); ++bit) {
      const IntVect cell = bit();

      if (underFiner(cell, 0) == 0) {
        flags(cell, 0) = 1;

        continue;
      }

      bool allRegular = true;
      bool allCovered = true;

      for (BoxIterator cit(refine(Box(cell, cell), 2)); cit.ok(); ++cit) {
        allRegular = allRegular && graph.isRegular(cit());
        allCovered = allCovered && graph.isCovered(cit());
      }

      if (allRegular) {
        flags(cell, 0) = 1;

        continue;
      }

      // children with no VoFs make no pieces
      if (allCovered) {
        flags(cell, 0) = -1;

        continue;
      }

      PolyhedralGeometryShop::coarsePieces(pieces, graph, cell);

      const int numPieces = pieces.size();

      if (numPieces == 0) {
        flags(cell, 0) = -1;

        continue;
      }

      flags(cell, 0) = 0;

      for (int p = 0; p < numPieces; p++) {
        IrregNode node;

        node.m_cell       = cell;
        node.m_cellIndex  = p;
        node.m_finerNodes = pieces[p];

        Real     volume         = 0.0;
        RealVect firstMoment    = RealVect::Zero;
        Real     boundaryArea   = 0.0;
        RealVect boundaryFirst  = RealVect::Zero;
        RealVect boundaryVector = RealVect::Zero;

        for (int i = 0; i < pieces[p].size(); i++) {
          const VolIndex& vof    = pieces[p][i];
          const RealVect  shift  = offset(vof.gridIndex(), cell);
          const Real      weight = this->childWeight(vof.gridIndex(), cell, coarDx);
          const Real      kappa  = weight * data.volFrac(vof);
          const Real      area   = weight * data.bndryArea(vof);

          // the child's centroid relative to its own center, not to its whole cell's centroid
          const RealVect centroid = data.centroid(vof) + this->centroidShift(vof.gridIndex(), fineDx);

          volume += kappa;
          firstMoment += kappa * (shift + 0.5 * centroid);
          boundaryArea += area;
          boundaryFirst += area * (shift + 0.5 * data.bndryCentroid(vof));
          boundaryVector += area * data.normal(vof);
        }

        const RealVect coarseShift = this->centroidShift(cell, coarDx);

        node.m_volFrac       = volumeScale * volume;
        node.m_volCentroid   = (volume > 0.0) ? firstMoment / volume - coarseShift : RealVect::Zero;
        node.m_bndryCentroid = (boundaryArea > 0.0) ? boundaryFirst / boundaryArea : RealVect::Zero;

#ifdef CD_RZ
        // The r-weighted area vectors of the pieces add up, in units of the finer r-face, half as tall as the coarser
        // one; EBData cannot derive them from the apertures, as it does in Cartesian coordinates.
        const Real length = boundaryVector.vectorLength();

        node.m_hasBndryAreaAndNormal = true;
        node.m_bndryArea             = faceScale * length;
        node.m_normal                = (length > 0.0) ? boundaryVector / length : RealVect::Zero;
#endif

        // Each coarse face splits by the piece across that its fine faces lead into: the piece of the coarse cell
        // across when that cell is coarsened too, its one VoF when the level owns it, and the domain boundary.
        for (int dir = 0; dir < SpaceDim; dir++) {
          for (SideIterator sit; sit.ok(); ++sit) {
            const int     index  = IrregNode::index(dir, sit());
            const IntVect across = cell + sign(sit()) * BASISV(dir);
            const int     plane  = (sit() == Side::Lo) ? 2 * cell[dir] : 2 * cell[dir] + 1;

            // a face of a ghost cell toward a cell beyond the ring is left out
            if (a_domains[k].contains(across) && !around.contains(across)) {
              node.m_arc[index].resize(0);
              node.m_areaFrac[index].resize(0);
              node.m_faceCentroid[index].resize(0);

              continue;
            }

            const bool acrossCoarsened = around.contains(across) && underFiner(across, 0) != 0;

            if (acrossCoarsened) {
              PolyhedralGeometryShop::coarsePieces(acrossPieces, graph, across);
            }

            std::vector<int>      arcs;
            std::vector<Real>     areas;
            std::vector<RealVect> moments;

            for (int i = 0; i < pieces[p].size(); i++) {
              const VolIndex& vof = pieces[p][i];

              if (vof.gridIndex()[dir] != plane) {
                continue;
              }

              const RealVect          shift = offset(vof.gridIndex(), cell);
              const Vector<FaceIndex> faces = graph.getFaces(vof, dir, sit());

              for (int n = 0; n < faces.size(); n++) {
                int arc = -1;

                if (!faces[n].isBoundary()) {
                  arc = 0;

                  if (acrossCoarsened) {
                    const VolIndex other = faces[n].getVoF(sit());

                    arc = -1;

                    for (int q = 0; q < acrossPieces.size(); q++) {
                      for (int j = 0; j < acrossPieces[q].size(); j++) {
                        if (acrossPieces[q][j] == other) {
                          arc = q;
                        }
                      }
                    }

                    CH_assert(arc >= 0);
                  }
                }

                const bool regular  = graph.isRegular(vof.gridIndex());
                const Real weight   = (dir == 0) ? 1.0 : this->childWeight(vof.gridIndex(), cell, coarDx);
                const Real aperture = weight * (regular ? 1.0 : faceData.areaFrac(faces[n]));

                // a z-face's centroid relative to the face center, as the volume centroid above
                const RealVect faceShift = (dir == 0) ? RealVect::Zero : this->centroidShift(vof.gridIndex(), fineDx);

                RealVect centroid = shift + 0.5 * faceShift +
                                    (regular ? RealVect::Zero : 0.5 * faceData.centroid(faces[n]));

                centroid[dir] = 0.0;

                std::size_t bucket = 0;

                while (bucket < arcs.size() && arcs[bucket] != arc) {
                  bucket++;
                }

                if (bucket == arcs.size()) {
                  arcs.push_back(arc);
                  areas.push_back(0.0);
                  moments.push_back(RealVect::Zero);
                }

                areas[bucket] += aperture;
                moments[bucket] += aperture * centroid;
              }
            }

            // in increasing order of the VoF across
            std::vector<std::size_t> order(arcs.size());

            for (std::size_t b = 0; b < order.size(); b++) {
              order[b] = b;
            }

            std::sort(order.begin(), order.end(), [&arcs](const std::size_t a, const std::size_t b) {
              return arcs[a] < arcs[b];
            });

            node.m_arc[index].resize(0);
            node.m_areaFrac[index].resize(0);
            node.m_faceCentroid[index].resize(0);

            for (const std::size_t b : order) {
              node.m_arc[index].push_back(arcs[b]);
              node.m_areaFrac[index].push_back(faceScale * areas[b]);
              RealVect faceCentroid = RealVect::Zero;

              if (areas[b] > 0.0) {
                faceCentroid = moments[b] / areas[b];

                if (dir != 0) {
                  faceCentroid -= coarseShift;
                }
              }

              node.m_faceCentroid[index].push_back(faceCentroid);
            }
          }
        }

        nodes.push_back(node);
      }
    }

    a_coarGraph[din].buildGraph(flags, nodes, around, a_domains[k]);
    a_coarData[din].define(a_coarGraph[din], nodes, box, this->levelDx(a_coarGraph[din].getDomain()));
  }

  // Each coarse cell against its children: its volume, its first moment and its apertures are the children's,
  // summed and scaled, whatever VoFs either side splits them into.
  if (m_testCopy) {
    const auto volume = [](const EBGraph& a_graph, const EBData& a_data, const IntVect& a_cell, RealVect& a_moment) {
      a_moment = RealVect::Zero;

      if (a_graph.isRegular(a_cell)) {
        return 1.0;
      }

      if (a_graph.isCovered(a_cell)) {
        return 0.0;
      }

      Real sum = 0.0;

      const Vector<VolIndex> vofs = a_graph.getVoFs(a_cell);

      for (int v = 0; v < vofs.size(); v++) {
        sum += a_data.volFrac(vofs[v]);
        a_moment += a_data.volFrac(vofs[v]) * a_data.centroid(vofs[v]);
      }

      return sum;
    };

    const auto aperture = [](const EBGraph&       a_graph,
                             const EBData&        a_data,
                             const IntVect&       a_cell,
                             const int            a_dir,
                             const Side::LoHiSide a_side) -> Real {
      if (a_graph.isRegular(a_cell)) {
        return 1.0;
      }

      if (a_graph.isCovered(a_cell)) {
        return 0.0;
      }

      Real sum = 0.0;

      const Vector<VolIndex> vofs = a_graph.getVoFs(a_cell);

      for (int v = 0; v < vofs.size(); v++) {
        const Vector<FaceIndex> faces = a_graph.getFaces(vofs[v], a_dir, a_side);

        for (int i = 0; i < faces.size(); i++) {
          sum += a_data.areaFrac(faces[i]);
        }
      }

      return sum;
    };

    constexpr Real tolerance = 1.0E-12;

    long long numChecked   = 0;
    long long numIrregular = 0;
    long long numMulti     = 0;
    long long numInexact   = 0;

    const DataIterator& ditCheck  = coarsened.dataIterator();
    const int           nboxCheck = ditCheck.size();

#pragma omp parallel for schedule(runtime) reduction(+ : numChecked, numIrregular, numMulti, numInexact)
    for (int mybox = 0; mybox < nboxCheck; mybox++) {
      const DataIndex& din = ditCheck[mybox];

      const int slot = cutSlot[mybox];

      const EBGraph& fineBoxGraph = (slot >= 0) ? fineGraph[ditFine[slot]] : (*m_ebGraphs[f])[din];
      const EBData&  fineBoxData  = (slot >= 0) ? fineData[ditFine[slot]] : (*m_ebData[f])[din];

      for (BoxIterator bit(coarsened[din]); bit.ok(); ++bit) {
        const IntVect cell = bit();

        RealVect coarseMoment;

        const Real coarseVolume = volume(a_coarGraph[din], a_coarData[din], cell, coarseMoment);

        // the moments relative to the cell centers rather than the whole cells' centroids
        coarseMoment += coarseVolume * this->centroidShift(cell, coarDx);

        Real     fineVolume = 0.0;
        RealVect fineMoment = RealVect::Zero;

        for (BoxIterator cit(refine(Box(cell, cell), 2)); cit.ok(); ++cit) {
          RealVect moment;

          const Real rawVolume   = volume(fineBoxGraph, fineBoxData, cit(), moment);
          const Real weight      = this->childWeight(cit(), cell, coarDx);
          const Real childVolume = weight * rawVolume;

          moment = weight * (moment + rawVolume * this->centroidShift(cit(), fineDx));

          // the child's center, a quarter of a coarse cell from the parent's
          RealVect offset;

          for (int d = 0; d < SpaceDim; d++) {
            offset[d] = 0.5 * static_cast<Real>(cit()[d] - 2 * cell[d]) - 0.25;
          }

          fineVolume += volumeScale * childVolume;
          fineMoment += volumeScale * (childVolume * offset + 0.5 * moment);
        }

        bool exact = std::abs(coarseVolume - fineVolume) <= tolerance &&
                     (coarseMoment - fineMoment).vectorLength() <= tolerance;

        for (int dir = 0; dir < SpaceDim; dir++) {
          for (SideIterator sit; sit.ok(); ++sit) {
            Box layer = refine(Box(cell, cell), 2);

            const int plane = (sit() == Side::Lo) ? layer.smallEnd(dir) : layer.bigEnd(dir);

            layer.setSmall(dir, plane);
            layer.setBig(dir, plane);

            Real fineAperture = 0.0;

            for (BoxIterator cit(layer); cit.ok(); ++cit) {
              const Real weight = (dir == 0) ? 1.0 : this->childWeight(cit(), cell, coarDx);

              fineAperture += faceScale * weight * aperture(fineBoxGraph, fineBoxData, cit(), dir, sit());
            }

            const Real coarseAperture = aperture(a_coarGraph[din], a_coarData[din], cell, dir, sit());

            exact = exact && std::abs(coarseAperture - fineAperture) <= tolerance;
          }
        }

        numInexact += exact ? 0 : 1;

        numChecked++;

        if (a_coarGraph[din].isIrregular(cell)) {
          numIrregular++;
          numMulti += (a_coarGraph[din].getVoFs(cell).size() > 1) ? 1 : 0;
        }
      }
    }

    a_numInexact += numInexact;

    numChecked   = ParallelOps::sum(numChecked);
    numIrregular = ParallelOps::sum(numIrregular);
    numMulti     = ParallelOps::sum(numMulti);

    if (procID() == 0) {
      pout() << "PolyhedralGeometryShop::coarsenLevel - level " << f << " onto " << k << ": " << numChecked
             << " cells coarsened and checked against their children, " << numIrregular << " of them cut, " << numMulti
             << " multi-valued" << endl;
    }
  }
}

void
PolyhedralGeometryShop::assembleLevel(long long&                            a_numPromoted,
                                      const AMRPolyhedralEBGraph&           a_copy,
                                      const AMRPolyhedralEBGraph&           a_everyBox,
                                      const LevelData<EBGraph>*             a_coarsenedGraph,
                                      const LevelData<EBData>*              a_coarsenedData,
                                      const std::vector<DisjointBoxLayout>& a_grids,
                                      const std::vector<ProblemDomain>&     a_domains,
                                      const int                             a_level)
{
  CH_TIME("PolyhedralGeometryShop::assembleLevel");

  CH_assert(a_grids.size() == a_domains.size());
  CH_assert(a_level >= 0 && a_level < static_cast<int>(a_grids.size()));
  CH_assert(a_level < static_cast<int>(m_ebGraphs.size()) && a_level < static_cast<int>(m_ebData.size()));
  CH_assert((a_coarsenedGraph == nullptr) == (a_coarsenedData == nullptr));
  CH_assert(a_coarsenedGraph == nullptr || a_level + 1 < static_cast<int>(a_grids.size()));

  const int            lvl    = a_level;
  const ProblemDomain& domain = a_domains[lvl];

  const Interval interv(0, 0);

  EBGraphFactory graphFactory(domain);
  EBDataFactory  dataFactory;

  m_ebGraphs[lvl] = RefCountedPtr<LevelData<EBGraph>>(
    new LevelData<EBGraph>(a_grids[lvl], 1, IntVect::Unit, graphFactory));
  m_ebData[lvl] = RefCountedPtr<LevelData<EBData>>(new LevelData<EBData>(a_grids[lvl], 1, IntVect::Zero, dataFactory));

  // The coarsened cells, brought onto this level's boxes and their one ghost cell.
  const bool haveFiner = a_coarsenedGraph != nullptr;

  // Only on the cut boxes, the ones that read it. A copy of a cut cell into the ghost cells of a regular or covered
  // box would store the whole box a cell at a time.
  DisjointBoxLayout cutGrids;
  std::vector<int>  cutSlot;

  LevelData<EBGraph> fromFiner;
  LevelData<EBData>  fromFinerData;

  if (haveFiner) {
    this->makeCutGrids(cutGrids, cutSlot, a_grids[lvl], lvl);

    // the graph one cell wider than the moments, whose faces at their edge read the cells across them
    fromFiner.define(cutGrids, 1, 2 * IntVect::Unit, graphFactory);
    fromFinerData.define(cutGrids, 1, IntVect::Unit, dataFactory);

    // A box starts out regular, and a covered box copied into one is stored a cell at a time. One whose cells out to
    // its ghost cells, clipped to the domain as the graph is, all lie in coarsened boxes of covered fine boxes starts
    // covered instead, so that each copy into it, covered into covered, does nothing.
    {
      const Vector<Box>   finerLayoutBoxes = a_grids[lvl + 1].boxArray();
      const DataIterator& ditOwn           = cutGrids.dataIterator();
      const int           nboxOwn          = ditOwn.size();

#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nboxOwn; mybox++) {
        const DataIndex& din = ditOwn[mybox];

        const Box ghosted = grow(cutGrids[din], 2) & domain;

        Vector<int> hits;

        a_grids[lvl + 1].intersecting(refine(ghosted, 2), hits);

        // the finer boxes coarsen by two to disjoint boxes, so the cells they hold of the region add up
        long long numHeld    = 0;
        bool      allCovered = true;

        for (int h = 0; h < hits.size() && allCovered; h++) {
          numHeld += (coarsen(finerLayoutBoxes[hits[h]], 2) & ghosted).numPts();

          allCovered = m_compGeom->classify(finerLayoutBoxes[hits[h]], lvl + 1, m_phase) == GeometryService::Covered;
        }

        if (allCovered && numHeld == ghosted.numPts()) {
          fromFiner[din].setToAllCovered();
        }
      }
    }

    a_coarsenedGraph->copyTo(interv, fromFiner, interv);

    const DataIterator& ditFromFiner  = cutGrids.dataIterator();
    const int           nboxFromFiner = ditFromFiner.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nboxFromFiner; mybox++) {
      const DataIndex& din = ditFromFiner[mybox];

      const Box region = grow(cutGrids[din], 1) & domain.domainBox();

      fromFinerData[din].defineVoFData(fromFiner[din], region);
      fromFinerData[din].defineFaceData(fromFiner[din], region);
    }

    a_coarsenedData->copyTo(interv, fromFinerData, interv);
  }

  // the cut boxes on this rank, in the order cutSlot counts them
  std::vector<DataIndex> cutIndex;

  if (haveFiner) {
    const DataIterator& ditCut = cutGrids.dataIterator();

    for (int i = 0; i < ditCut.size(); i++) {
      cutIndex.push_back(ditCut[i]);
    }
  }

  const Vector<Box> finerBoxes = haveFiner ? a_grids[lvl + 1].boxArray() : Vector<Box>();

  long long numCollapsed = 0;
  long long numFiner     = 0;
  long long numNotWhole  = 0;
  long long numPromoted  = 0;

  // a level whose domain does not coarsen by two has no coarser level to link to
  const bool coarsenable = refine(coarsen(domain.domainBox(), 2), 2) == domain.domainBox();

  const DataIterator& dit  = a_grids[lvl].dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : numCollapsed, numFiner, numNotWhole, numPromoted)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box box    = a_grids[lvl][din];
    const Box region = grow(box, 1) & domain.domainBox();

    // A box is one of the geometry's own, and the geometry classified it grown by its EB ghost width, so a box it calls
    // regular or covered has no cut cell in its ghost cell either: its cells are set whole. Classifying the grown
    // region instead would meet the neighboring boxes, and call the box irregular beside any cut one.
    const GeometryService::InOut type = m_compGeom->classify(box, lvl, m_phase);

    if (type != GeometryService::Irregular) {
      if (m_testCopy) {
        const int whole = (type == GeometryService::Regular) ? PolyhedralEBGraph::s_regular
                                                             : PolyhedralEBGraph::s_covered;

        std::vector<PolyhedralEB::CutCellDescription> described;

        for (BoxIterator bit(region); bit.ok(); ++bit) {
          const IntVect cell  = bit();
          const int     state = a_everyBox.getState(lvl, din, cell);

          if (state == whole || state == AMRPolyhedralEBGraph::s_unowned) {
            continue;
          }

          // A ring cell a coarser leaf cut cell owns reads that cell's state, which describes the whole coarser cell
          // and not this one, whose nodes the box's classification covered.
          if (state == PolyhedralEBGraph::s_cut && !box.contains(cell)) {
            a_everyBox.getCutCells(described, lvl, din, cell);

            if (described.size() == 1 && described.front().m_level < lvl) {
              continue;
            }
          }

          numNotWhole++;
        }
      }

      EBGraph& graph = (*m_ebGraphs[lvl])[din];

      if (type == GeometryService::Regular) {
        graph.setToAllRegular();
      }
      else {
        graph.setToAllCovered();
      }

      (*m_ebData[lvl])[din].define(graph, Vector<IrregNode>(), box, this->levelDx(graph.getDomain()));

      continue;
    }

    BaseFab<int>      flags;
    Vector<IrregNode> nodes;

    BaseFab<bool> all(grow(a_copy.getGrids(lvl)[din], 2) & a_copy.getDomain(lvl).domainBox(), 1);

    all.setVal(true);

    // Only this box's moments are kept, so the ghost cells need no moments of their own: a ghost cell cut from a
    // coarser ancestor is left for the box's own cells to settle below, rather than cut.
    a_copy.fillNodes(flags,
                     nodes,
                     numCollapsed,
                     numFiner,
                     lvl,
                     din,
                     all,
                     false,
                     this->levelDx(a_copy.getDomain(lvl)),
                     m_probLo);

    Vector<IrregNode> held;

    for (int n = 0; n < nodes.size(); n++) {
      if (region.contains(nodes[n].m_cell)) {
        held.push_back(nodes[n]);
      }
    }

    // Which cells of the box and its ghost cell the next finer level covers, where the coarsening has them: a cell with
    // a child in one of the finer boxes.
    BaseFab<int> coveredByFiner(region, 1);

    coveredByFiner.setVal(0);

    if (haveFiner) {
      Vector<int> hits;

      a_grids[lvl + 1].intersecting(refine(region, 2), hits);

      for (int h = 0; h < hits.size(); h++) {
        const Box overlap = coarsen(finerBoxes[hits[h]], 2) & region;

        if (!overlap.isEmpty()) {
          coveredByFiner.setVal(1, overlap, 0);
        }
      }
    }

    const auto underFiner = [&coveredByFiner](const IntVect& a_cell) -> bool {
      return coveredByFiner(a_cell, 0) != 0;
    };

    if (haveFiner) {
      if (cutSlot[mybox] < 0) {
        MayDay::Error("PolyhedralGeometryShop::assembleLevel - a box with finer geometry has no cut-box slot");
      }

      const DataIndex& dinCut = cutIndex[cutSlot[mybox]];

      const EBGraph& finer     = fromFiner[dinCut];
      const EBData&  finerData = fromFinerData[dinCut];

      // A coarsened cell becomes the nodes of its VoFs, as the coarsening made them.
      for (BoxIterator bit(region); bit.ok(); ++bit) {
        const IntVect cell = bit();

        if (!underFiner(cell)) {
          continue;
        }

        if (finer.isRegular(cell)) {
          flags(cell, 0) = 1;

          continue;
        }

        if (finer.isCovered(cell)) {
          flags(cell, 0) = -1;

          continue;
        }

        flags(cell, 0) = 0;

        PolyhedralGeometryShop::appendNodes(held, finer, finerData, cell, true, false, true);
      }

      // A cell of this level's own beside a coarsened one takes the faces between them from the coarsened side, which
      // knows which of its VoFs each one leads into.
      for (int n = 0; n < held.size(); n++) {
        IrregNode& node = held[n];

        if (underFiner(node.m_cell)) {
          continue;
        }

        for (int dir = 0; dir < SpaceDim; dir++) {
          for (SideIterator sit; sit.ok(); ++sit) {
            const IntVect other = node.m_cell + sign(sit()) * BASISV(dir);

            if (!region.contains(other) || !underFiner(other) || !finer.isIrregular(other)) {
              continue;
            }

            const int index = IrregNode::index(dir, sit());

            node.m_arc[index].resize(0);
            node.m_areaFrac[index].resize(0);
            node.m_faceCentroid[index].resize(0);

            const Vector<VolIndex> across = finer.getVoFs(other);

            for (int v = 0; v < across.size(); v++) {
              const Vector<FaceIndex> faces = finer.getFaces(across[v], dir, flip(sit()));

              for (int i = 0; i < faces.size(); i++) {
                node.m_arc[index].push_back(across[v].cellIndex());
                node.m_areaFrac[index].push_back(finerData.areaFrac(faces[i]));
                node.m_faceCentroid[index].push_back(finerData.centroid(faces[i]));
              }
            }
          }
        }
      }
    }

    PolyhedralGeometryShop::linkRingFromCoarser(flags, held, region, box);

    numPromoted += PolyhedralGeometryShop::cutRegularNextToMultiValued(flags, held, region, box, domain);

    EBGraph& graph = (*m_ebGraphs[lvl])[din];
    EBData&  data  = (*m_ebData[lvl])[din];

    graph.buildGraph(flags, held, region, domain);

    // The links to the next coarser level come from the pieces of this level's own graph, so they are written before
    // that level exists, and the graph is built again with them.
    if (coarsenable) {
      PolyhedralGeometryShop::writeCoarserLinks(held, graph, box);

      graph.buildGraph(flags, held, region, domain);
    }

    data.define(graph, held, box, this->levelDx(graph.getDomain()));
  }

  a_numPromoted += numPromoted;

  if (ParallelOps::sum(numFiner) > 0) {
    MayDay::Error("PolyhedralGeometryShop::assembleLevel - a cell a finer level owns lies outside that level's boxes");
  }

  numCollapsed = ParallelOps::sum(numCollapsed);

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::assembleLevel - " << numCollapsed
           << " cells cut from their ancestors with fluid in more than one piece, kept as one" << endl;
  }

  if (ParallelOps::sum(numNotWhole) > 0) {
    MayDay::Error("PolyhedralGeometryShop::assembleLevel - a box set whole holds a cell of another state");
  }
}

bool
PolyhedralGeometryShop::hasEBGraph(const int a_level) const noexcept
{
  return a_level >= 0 && a_level < m_ebGraphs.size() && !m_ebGraphs[a_level].isNull();
}

const LevelData<EBGraph>&
PolyhedralGeometryShop::getEBGraph(const int a_level) const
{
  if (a_level < 0 || a_level >= m_ebGraphs.size() || m_ebGraphs[a_level].isNull()) {
    MayDay::Error("PolyhedralGeometryShop::getEBGraph - no index-space graph on this level");
  }

  return *m_ebGraphs[a_level];
}

const LevelData<EBData>&
PolyhedralGeometryShop::getEBData(const int a_level) const
{
  if (a_level < 0 || a_level >= m_ebData.size() || m_ebData[a_level].isNull()) {
    MayDay::Error("PolyhedralGeometryShop::getEBData - no index-space moments on this level");
  }

  return *m_ebData[a_level];
}

void
PolyhedralGeometryShop::fillLayout(LevelData<EBGraph>&      a_graph,
                                   LevelData<EBData>&       a_data,
                                   const DisjointBoxLayout& a_grids,
                                   const ProblemDomain&     a_domain,
                                   const int                a_graphGhost,
                                   const int                a_dataGhost) const
{
  CH_TIME("PolyhedralGeometryShop::fillLayout");

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::fillLayout" << endl;
  }

  if (m_ebGraphs.size() == 0) {
    MayDay::Error("PolyhedralGeometryShop::fillLayout - buildMoments has not run");
  }

  if (a_dataGhost < 0 || a_graphGhost <= a_dataGhost) {
    MayDay::Error("PolyhedralGeometryShop::fillLayout - the graph needs more ghost cells than the moments");
  }

  const int  geom       = this->destinationLevel(a_domain);
  const bool haveStored = geom < m_ebGraphs.size() && !m_ebGraphs[geom].isNull();

  // The cells the stored level does not hold are cut from their ancestors on tiles of their own, which the extension
  // cache keeps once they are cut.
  Vector<Box> tiles;

  this->extensionTiles(tiles, a_grids, a_domain, a_graphGhost);

  const bool haveExtension = tiles.size() > 0;

  if (haveExtension) {
    this->cacheExtension(tiles, a_domain, geom);
  }

  // The stored level and the extension hold disjoint cells, and a copy overwrites the cells it reaches, so both are
  // copied into the fresh graph, and the moments into data defined on it.
  const Interval interv(0, 0);

  EBGraphFactory graphFactory(a_domain);
  EBDataFactory  dataFactory;

  a_graph.define(a_grids, 1, a_graphGhost * IntVect::Unit, graphFactory);
  a_data.define(a_grids, 1, a_dataGhost * IntVect::Unit, dataFactory);

  if (haveStored) {
    m_ebGraphs[geom]->copyTo(interv, a_graph, interv);
  }

  if (haveExtension) {
    m_extensionGraphs[geom]->copyTo(interv, a_graph, interv);
  }

  const DataIterator& dit  = a_grids.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box region = grow(a_grids[din], a_dataGhost) & a_domain.domainBox();

    a_data[din].defineVoFData(a_graph[din], region);
    a_data[din].defineFaceData(a_graph[din], region);
  }

  if (haveStored) {
    m_ebData[geom]->copyTo(interv, a_data, interv);
  }

  if (haveExtension) {
    m_extensionData[geom]->copyTo(interv, a_data, interv);
  }
}

void
PolyhedralGeometryShop::cacheExtension(const Vector<Box>&   a_tiles,
                                       const ProblemDomain& a_domain,
                                       const int            a_level) const
{
  CH_TIME("PolyhedralGeometryShop::cacheExtension");

  if (a_level >= m_extensionGrids.size()) {
    m_extensionGrids.resize(a_level + 1);
    m_extensionGraphs.resize(a_level + 1);
    m_extensionData.resize(a_level + 1);
    m_extensionCutTiles.resize(a_level + 1);
  }

  const bool haveCache = !m_extensionGraphs[a_level].isNull();

  // The tiles asked for that no fill has derived yet. Both lists are the same on every rank, and so is the result.
  Vector<Box> cached;
  Vector<int> cachedRanks;

  if (haveCache) {
    const DisjointBoxLayout& grids = m_extensionGrids[a_level];

    for (LayoutIterator lit = grids.layoutIterator(); lit.ok(); ++lit) {
      cached.push_back(grids[lit()]);
      cachedRanks.push_back(grids.procID(lit()));
    }
  }

  const auto lessThan = [](const Box& a_a, const Box& a_b) -> bool {
    return a_a.smallEnd().lexLT(a_b.smallEnd());
  };

  std::vector<Box> asked = a_tiles.constStdVector();
  std::vector<Box> held  = cached.constStdVector();
  std::vector<Box> missed;

  std::sort(asked.begin(), asked.end(), lessThan);
  std::sort(held.begin(), held.end(), lessThan);
  std::set_difference(asked.begin(), asked.end(), held.begin(), held.end(), std::back_inserter(missed), lessThan);

  if (missed.empty()) {
    return;
  }

  // The new tiles are balanced among themselves and derived on a layout of their own. The ones derived before keep
  // their ranks.
  Vector<Box> newTiles(missed);

  LoadBalancing::sort(newTiles, m_boxSorting);

  Vector<long> loads;

  if (m_extensionLoadByCutCells) {
    this->extensionLoads(loads, newTiles, a_level);
  }
  else {
    loads.resize(newTiles.size(), 1L);
  }

  Vector<int> newRanks;

  LoadBalancing::makeBalance(newRanks, loads, newTiles);

  const DisjointBoxLayout newGrids(newTiles, newRanks, a_domain);

  LevelData<EBGraph> newGraph;
  LevelData<EBData>  newData;

  this->extendLevel(newGraph, newData, newGrids, a_domain, true);

  // The cut tiles, those whose graph holds its cells rather than a whole regular or covered tag, hold nearly all of the
  // cache's memory. Each rank flags its own, and the flags are summed so that every rank has all of them, indexed as
  // newTiles lists the tiles.
  const int numNew = newTiles.size();

  std::vector<std::pair<IntVect, int>> newIndex(numNew);

  for (int i = 0; i < numNew; i++) {
    newIndex[i] = std::make_pair(newTiles[i].smallEnd(), i);
  }

  const auto lexLess = [](const std::pair<IntVect, int>& a_a, const std::pair<IntVect, int>& a_b) -> bool {
    return a_a.first.lexLT(a_b.first);
  };

  std::sort(newIndex.begin(), newIndex.end(), lexLess);

  std::vector<int> isCut(numNew, 0);

  const DataIterator& newDit  = newGrids.dataIterator();
  const int           numMine = newDit.size();

  // every box writes the flag of its own tile
#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < numMine; mybox++) {
    const DataIndex& din   = newDit[mybox];
    const EBGraph&   graph = newGraph[din];

    if (!graph.isAllRegular() && !graph.isAllCovered()) {
      const auto it = std::lower_bound(newIndex.begin(),
                                       newIndex.end(),
                                       std::make_pair(newGrids[din].smallEnd(), 0),
                                       lexLess);

      CH_assert(it != newIndex.end() && it->first == newGrids[din].smallEnd());

      isCut[it->second] = 1;
    }
  }

#ifdef CH_MPI
  MPI_Allreduce(MPI_IN_PLACE, isCut.data(), numNew, MPI_INT, MPI_MAX, Chombo_MPI::comm);
#endif

  // Every rank should own about as many cut tiles as the others. A cut tile stays on the rank that derived it while
  // that rank owns fewer than its share, and goes to the next rank short of it otherwise; the tiles that are not cut
  // stay where they were derived. Every rank makes the same choice, from the counts every rank keeps.
  const int numRanks = numProc();

  if (static_cast<int>(m_extensionCutTiles[a_level].size()) != numRanks) {
    m_extensionCutTiles[a_level].assign(numRanks, 0);
  }

  std::vector<long long>& owned = m_extensionCutTiles[a_level];

  long long numCut = std::accumulate(owned.begin(), owned.end(), 0LL);

  numCut += std::accumulate(isCut.begin(), isCut.end(), 0LL);

  const long long share = (numCut + numRanks - 1) / numRanks;

  Vector<int> ownerRanks = newRanks;

  int next = 0;

  for (int i = 0; i < numNew; i++) {
    if (isCut[i] == 0) {
      continue;
    }

    int owner = newRanks[i];

    if (owned[owner] >= share) {
      while (owned[next] >= share) {
        next = (next + 1) % numRanks;
      }

      owner = next;
    }

    ownerRanks[i] = owner;
    owned[owner]++;
  }

  // The cut tiles go to their owners, copied onto a layout of the cut tiles alone. The tiles that are not cut stay
  // where they were derived and go into the cache as they are: copied with the others, a whole tile that a copy reaches
  // only in part would be stored a cell at a time. The graph is copied first, the moments are defined on it, and then
  // copied as well.
  const bool moved = !(ownerRanks.stdVector() == newRanks.stdVector());

  EBGraphFactory graphFactory(a_domain);
  EBDataFactory  dataFactory;

  DisjointBoxLayout  cutGrids;
  LevelData<EBGraph> cutGraph;
  LevelData<EBData>  cutData;

  if (moved) {
    const Interval interv(0, 0);

    Vector<Box> cutTiles;
    Vector<int> cutRanks;

    for (int i = 0; i < numNew; i++) {
      if (isCut[i] != 0) {
        cutTiles.push_back(newTiles[i]);
        cutRanks.push_back(ownerRanks[i]);
      }
    }

    cutGrids.define(cutTiles, cutRanks, a_domain);

    cutGraph.define(cutGrids, 1, IntVect::Unit, graphFactory);
    cutData.define(cutGrids, 1, IntVect::Zero, dataFactory);

    newGraph.copyTo(interv, cutGraph, interv);

    const DataIterator& ditCut  = cutGrids.dataIterator();
    const int           nboxCut = ditCut.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nboxCut; mybox++) {
      const DataIndex& din = ditCut[mybox];

      cutData[din].defineVoFData(cutGraph[din], cutGrids[din]);
      cutData[din].defineFaceData(cutGraph[din], cutGrids[din]);
    }

    newData.copyTo(interv, cutData, interv);
  }

  // The cache grows by the new tiles. The graphs and moments are handles, so the tiles move into it without a copy.
  Vector<Box> allTiles = cached;
  Vector<int> allRanks = cachedRanks;

  allTiles.append(newTiles);
  allRanks.append(ownerRanks);

  const DisjointBoxLayout allGrids(allTiles, allRanks, a_domain);

  RefCountedPtr<LevelData<EBGraph>> allGraph(new LevelData<EBGraph>(allGrids, 1, IntVect::Unit, graphFactory));
  RefCountedPtr<LevelData<EBData>>  allData(new LevelData<EBData>(allGrids, 1, IntVect::Zero, dataFactory));

  // This rank's tiles of the old layout, of the new one, and of the cut tiles moved to their owners, each in the order
  // its layout keeps them, are merged into the order of the grown layout. A new tile is taken from the new layout
  // unless it is cut and the cut tiles were moved.
  constexpr int fromOld = 0;
  constexpr int fromNew = 1;
  constexpr int fromCut = 2;

  const DataIterator oldDit   = haveCache ? m_extensionGrids[a_level].dataIterator() : DataIterator();
  const DataIterator cutDit   = moved ? cutGrids.dataIterator() : DataIterator();
  const int          numOld   = haveCache ? oldDit.size() : 0;
  const int          numMoved = moved ? cutDit.size() : 0;

  std::vector<char> keepNew(numMine, 1);

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < numMine; mybox++) {
    const EBGraph& graph = newGraph[newDit[mybox]];

    keepNew[mybox] = (!moved || graph.isAllRegular() || graph.isAllCovered()) ? 1 : 0;
  }

  std::vector<std::pair<Box, std::pair<int, DataIndex>>> sources(numOld + numMoved);

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < numOld; mybox++) {
    sources[mybox] = std::make_pair(m_extensionGrids[a_level][oldDit[mybox]], std::make_pair(fromOld, oldDit[mybox]));
  }

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < numMoved; mybox++) {
    sources[numOld + mybox] = std::make_pair(cutGrids[cutDit[mybox]], std::make_pair(fromCut, cutDit[mybox]));
  }

  for (int mybox = 0; mybox < numMine; mybox++) {
    if (keepNew[mybox] != 0) {
      sources.push_back(std::make_pair(newGrids[newDit[mybox]], std::make_pair(fromNew, newDit[mybox])));
    }
  }

  std::sort(sources.begin(), sources.end(), [&lessThan](const auto& a_a, const auto& a_b) -> bool {
    return lessThan(a_a.first, a_b.first);
  });

  const DataIterator& dit  = allGrids.dataIterator();
  const int           nbox = dit.size();

  std::vector<std::pair<Box, DataIndex>> targets(nbox);

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    targets[mybox] = std::make_pair(allGrids[dit[mybox]], dit[mybox]);
  }

  std::sort(targets.begin(), targets.end(), [&lessThan](const auto& a_a, const auto& a_b) -> bool {
    return lessThan(a_a.first, a_b.first);
  });

  if (targets.size() != sources.size()) {
    MayDay::Error("PolyhedralGeometryShop::cacheExtension - the grown layout holds other tiles on this rank");
  }

  int numMismatched = 0;

  // every box writes its own tile
#pragma omp parallel for schedule(runtime) reduction(+ : numMismatched)
  for (int mybox = 0; mybox < nbox; mybox++) {
    if (targets[mybox].first != sources[mybox].first) {
      numMismatched++;

      continue;
    }

    const int        kind = sources[mybox].second.first;
    const DataIndex& from = sources[mybox].second.second;
    const DataIndex& to   = targets[mybox].second;

    if (kind == fromOld) {
      (*allGraph)[to] = (*m_extensionGraphs[a_level])[from];
      (*allData)[to]  = (*m_extensionData[a_level])[from];
    }
    else if (kind == fromNew) {
      (*allGraph)[to] = newGraph[from];
      (*allData)[to]  = newData[from];
    }
    else {
      (*allGraph)[to] = cutGraph[from];
      (*allData)[to]  = cutData[from];
    }
  }

  if (numMismatched > 0) {
    MayDay::Error("PolyhedralGeometryShop::cacheExtension - the grown layout holds other tiles on this rank");
  }

  m_extensionGrids[a_level]  = allGrids;
  m_extensionGraphs[a_level] = allGraph;
  m_extensionData[a_level]   = allData;
}

const PolyhedralEBGraph&
PolyhedralGeometryShop::getGraph(const int a_level) const noexcept
{
  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::getGraph" << endl;
  }

  if (a_level < 0 || a_level >= m_graphs.size()) {
    MayDay::Error("PolyhedralGeometryShop::getGraph - no such level, or buildGraphs has not run");
  }

  return *m_graphs[a_level];
}

void
PolyhedralGeometryShop::verifySurface() const
{
  CH_TIME("PolyhedralGeometryShop::verifySurface");

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::verifySurface" << endl;
  }

  if (m_compGeom == nullptr) {
    MayDay::Error("PolyhedralGeometryShop::verifySurface - setGrids has not been called");
  }

  if (!m_sanityCheck && !m_writeSurface && !m_writeGraph && !m_testCopy) {
    return;
  }

  const std::string phaseName = (m_phase == phase::gas) ? "gas" : "solid";

  Timer timer("PolyhedralGeometryShop::verifySurface (" + phaseName + ")");

  const int numLevels = m_compGeom->getNumGridLevels();

  if (m_sanityCheck) {
    timer.startEvent("Sanity check");
    this->sanityCheck();
    timer.stopEvent("Sanity check");
  }

  if (m_testCopy) {
    timer.startEvent("Copy test");
    this->testGraphCopy();
    timer.stopEvent("Copy test");

    timer.startEvent("Copy plan test");
    this->testCopyPlan();
    timer.stopEvent("Copy plan test");

    timer.startEvent("Copy round trip");
    this->testCopyRoundTrip();
    timer.stopEvent("Copy round trip");

    timer.startEvent("Copy bodies");
    this->testCopyBodies();
    timer.stopEvent("Copy bodies");

    if (m_ebGraphs.size() == 0) {
      MayDay::Error("PolyhedralGeometryShop::verifySurface - the tests need buildMoments to have run");
    }

    timer.startEvent("Moments");
    this->testMoments();
    timer.stopEvent("Moments");

    timer.startEvent("Fill layouts");
    this->testFill();
    timer.stopEvent("Fill layouts");

    timer.startEvent("Links");
    this->testLinks();
    timer.stopEvent("Links");
  }

  // The surface: triangles in three dimensions, the chords of the cut cells in two.
  if (m_writeSurface) {
    Vector<Vector<Real>> facets(numLevels);

    for (int lvl = 0; lvl < numLevels; lvl++) {
      timer.startEvent("Build polyhedra, level " + std::to_string(lvl));
      this->collectFacets(facets[lvl], lvl);
      timer.stopEvent("Build polyhedra, level " + std::to_string(lvl));
    }

    timer.startEvent("Write surface");
    this->writeSurface("surface_mesh_" + phaseName, facets);
    timer.stopEvent("Write surface");
  }

  if (m_writeGraph) {
    timer.startEvent("Write graph");
    this->writeGraph("graph_" + phaseName);
    timer.stopEvent("Write graph");
  }

  if (m_profile) {
    timer.eventReport(pout(), false);
  }
}

void
PolyhedralGeometryShop::collectFacets(Vector<Real>& a_facets, const int a_level) const
{
  CH_TIME("PolyhedralGeometryShop::collectFacets");

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::collectFacets" << endl;
  }

  using PolyhedralEB::CutCellBody;
  using PolyhedralEB::CutCellSurface;

  // The levels below the start level have no graph and no cut cell of their own to write: the start level covers
  // them whole.
  if (a_level >= m_graphs.size() || !m_graphs[a_level]->isDefined()) {
    return;
  }

  const PolyhedralEBGraph& graph = *m_graphs[a_level];

  const RealVect dx = graph.getDx();

  const DisjointBoxLayout&                 grids    = graph.getGrids();
  const LayoutData<IntVectSet>&            cutCells = graph.getCutCells();
  const LevelData<IVSFAB<CutCellSurface>>& surfaces = graph.getSurfaces();
  const LevelData<BaseFab<signed char>>&   refined  = graph.getRefinedMask();

  const DataIterator& dit  = grids.dataIterator();
  const int           nbox = dit.size();

  // Every cut cell of this rank's tiles that the finer level does not carry, each box's facets apart and appended in
  // the order of the boxes, so that the surface's order does not depend on the threads.
  std::vector<Vector<Real>> boxFacets(nbox);

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const Box                     box        = grids[din];
    const IntVectSet&             cut        = cutCells[din];
    const IVSFAB<CutCellSurface>& stored     = surfaces[din];
    const BaseFab<signed char>&   refinedFab = refined[din];

    // in the order a BoxIterator meets the cells, so that the surface's order does not depend on how the set
    // happens to be stored
    for (BoxIterator bit(box); bit.ok(); ++bit) {
      const IntVect iv = bit();

      if (!cut.contains(iv)) {
        continue;
      }

      // the graph builds no cut cell the finer level carries
      CH_assert(refinedFab(iv, 0) == 0);

      CutCellBody body;

      PolyhedralGeometryShop::defineBody(body, stored, graph.getFaceOverrides()[din], iv);

      body.appendInterfaceFacets(boxFacets[mybox], iv, m_probLo, dx);
    }
  }

  for (int mybox = 0; mybox < nbox; mybox++) {
    a_facets.append(boxFacets[mybox]);
  }
}

bool
PolyhedralGeometryShop::edgesRefined(bool a_edgeRefined[PolyhedralEB::CutCellSurface::s_numEdges],
                                     const BaseFab<signed char>& a_refined,
                                     const Box&                  a_domain,
                                     const IntVect&              a_cell)
{
  using PolyhedralEB::CutCellSurface;

  const Box& domain = a_domain;

  // Which of this cell's edges the finer level describes. An edge is shared by the cells that meet along it, and
  // the crossing on it has to be one point for all of them: a cell that finds it by halving its own edge and a
  // cell that finds it by halving the finer edge land on the same root only to the accuracy of the bisection,
  // which is the square root of the machine epsilon where the surface grazes the edge rather than crossing it. So
  // the question is asked of the edge and not of the cell -- if any cell meeting the edge is refined, every cell
  // meeting it reads the crossing from the finer spacing -- and the four of them then agree by construction. This
  // takes in the cell that meets the finer level along an edge alone, whose faces all lie at this level and which
  // would otherwise never look at the finer spacing at all.
  bool anyEdgeRefined = false;

  for (int e = 0; e < CutCellSurface::s_numEdges; e++) {
    const int edgeDir = PolyhedralEB::detail::edgeDirection(e);

    int offset[SpaceDim];
    PolyhedralEB::detail::edgeOrigin(e, offset);

    a_edgeRefined[e] = false;

    for (int share = 0; share < (1 << (SpaceDim - 1)); share++) {
      IntVect jv = a_cell;

      int bit = 0;

      for (int d = 0; d < SpaceDim; d++) {
        if (d == edgeDir) {
          continue;
        }

        if ((share >> bit) & 1) {
          jv[d] += (offset[d] == 0) ? -1 : 1;
        }

        bit++;
      }

      if (domain.contains(jv) && a_refined.box().contains(jv) && a_refined(jv, 0) != 0) {
        a_edgeRefined[e] = true;
      }
    }

    anyEdgeRefined = anyEdgeRefined || a_edgeRefined[e];
  }

  return anyEdgeRefined;
}

void
PolyhedralGeometryShop::takeFinerCrossings(PolyhedralEB::CutCellSurface&       a_surface,
                                           const PolyhedralEB::CutCellSurface* a_children,
                                           const bool*                         a_edgeRefined)
{
  CH_TIME("PolyhedralGeometryShop::takeFinerCrossings");

  CH_assert(a_children != nullptr);
  CH_assert(a_edgeRefined != nullptr);

  using PolyhedralEB::CutCellSurface;

  // Take the crossing on every edge the finer level describes from the half the finer level put it in, in this
  // cell's own parameterisation. An edge the finer level crosses in both halves is a feature no single chord can
  // carry; it keeps this level's crossing here and is reported where the face it belongs to is restricted.
  for (int e = 0; e < CutCellSurface::s_numEdges; e++) {
    if (!a_edgeRefined[e]) {
      continue;
    }

    const int edgeDir = PolyhedralEB::detail::edgeDirection(e);

    int offset[SpaceDim];
    PolyhedralEB::detail::edgeOrigin(e, offset);

    // A surface carries a crossing on an edge exactly when its two ends disagree, and the body is built on that.
    // The finer level can see a crossing on an edge this level's ends agree about -- the function leaves and
    // re-enters on the way between them -- and that is a pair of crossings, which no single chord carries and
    // which the tiler refines away. Taking the finer level's word for it here would write a crossing onto an
    // edge that cannot hold one and hand the body a surface it cannot close.
    int low  = -1;
    int high = -1;

    PolyhedralEB::detail::edgeCorners(e, low, high);

    if (PolyhedralEB::isFluid(a_surface.m_corner[low]) == PolyhedralEB::isFluid(a_surface.m_corner[high])) {
      a_surface.m_crossing[e] = CutCellSurface::s_noCrossing;

      continue;
    }

    Real half[2] = {CutCellSurface::s_noCrossing, CutCellSurface::s_noCrossing};

    for (int h = 0; h < 2; h++) {
      int which = 0;

      for (int d = 0; d < SpaceDim; d++) {
        which |= ((d == edgeDir) ? h : offset[d]) << d;
      }

      half[h] = a_children[which].m_crossing[e];
    }

    const bool lowCrossed  = half[0] != CutCellSurface::s_noCrossing;
    const bool highCrossed = half[1] != CutCellSurface::s_noCrossing;

    if (lowCrossed && !highCrossed) {
      a_surface.m_crossing[e] = 0.5 * half[0];
    }
    else if (highCrossed && !lowCrossed) {
      a_surface.m_crossing[e] = 0.5 * (1.0 + half[1]);
    }

    // Ends that disagree must carry a crossing; if the finer level found none, this level keeps its own.
  }
}

int
PolyhedralGeometryShop::stitchBody(PolyhedralEB::CutCellBody&          a_body,
                                   PolyhedralEB::CutCellSurface&       a_surface,
                                   PolyhedralEB::CutCellFaceOverrides* a_overrides,
                                   const PolyhedralEB::CutCellSurface* a_children,
                                   const bool*                         a_edgeRefined,
                                   const BaseFab<signed char>&         a_filled,
                                   const BaseFab<signed char>&         a_refined,
                                   const BaseFab<signed char>*         a_fineFilled,
                                   const Box&                          a_domain,
                                   const IntVect&                      a_cell)
{
  CH_assert(a_children == nullptr || a_edgeRefined != nullptr);
  CH_assert(a_domain.contains(a_cell));

  using PolyhedralEB::CutCellBody;
  using PolyhedralEB::CutCellSurface;

  const Box& domain = a_domain;

  int numClosed = 0;

  if (a_children != nullptr) {
    PolyhedralGeometryShop::takeFinerCrossings(a_surface, a_children, a_edgeRefined);
  }

  // A cell whose corners are all fluid holds the whole of itself, written as polygons so that a face of it can be
  // restricted or closed.
  if (CutCellBody::classify(a_surface) == CutCellBody::Kind::Regular) {
    a_body.defineWhole();
  }
  else if (!a_body.define(a_surface)) {
#pragma omp critical(PolyhedralGeometryShop_fatal)
    {
      pout() << "PolyhedralGeometryShop::stitchBody - cell " << a_cell << " did not close" << endl;

      MayDay::Error("PolyhedralGeometryShop::stitchBody - a cut cell's body did not close");
    }
  }

  // A face shared with a cell the finer level carries is described at the finer level's resolution.
#if CH_SPACEDIM == 3
  bool restricted = false;
#endif

  for (int dir = 0; dir < SpaceDim; dir++) {
    for (int side = 0; side < 2; side++) {
      const IntVect neighbour = a_cell + (2 * side - 1) * BASISV(dir);

      if (!domain.contains(neighbour) || a_refined(neighbour, 0) == 0) {
        continue;
      }

      // A coarse edge of this face whose ends agree, but whose two finer halves each carry a crossing, is a
      // chord this cell cannot represent: two crossings on one edge is a multi-valued coarse cell.
      for (int e = 0; e < CutCellSurface::s_numEdges; e++) {
        int low  = -1;
        int high = -1;

        PolyhedralEB::detail::edgeCorners(e, low, high);

        const bool onFace = (((low >> dir) & 1) == side) && (((high >> dir) & 1) == side);

        if (!onFace) {
          continue;
        }

        const int edgeDir = PolyhedralEB::detail::edgeDirection(e);

        int offset[SpaceDim];
        PolyhedralEB::detail::edgeOrigin(e, offset);

        // The two halves of this edge, as the children see them: which halves carry a crossing.
        bool halfCrossed[2] = {false, false};

        for (int half = 0; half < 2; half++) {
          int which = 0;

          for (int d = 0; d < SpaceDim; d++) {
            which |= ((d == edgeDir) ? half : offset[d]) << d;
          }

          halfCrossed[half] = (a_children[which].m_crossing[e] != CutCellSurface::s_noCrossing);
        }

        // A coarse edge whose ends agree must have no crossing in either half; one whose ends disagree has one
        // crossing, and the half the children put it in must be the half this cell's crossing lies in. Anything
        // else is a surface crossing the edge more than once at the finer spacing -- a feature thinner than this
        // cell, which no single chord can represent -- and it stops the run.
        bool consistent = true;

        if (a_surface.m_crossing[e] == CutCellSurface::s_noCrossing) {
          consistent = !halfCrossed[0] && !halfCrossed[1];
        }
        else {
          const int half = (a_surface.m_crossing[e] < 0.5) ? 0 : 1;

          consistent = halfCrossed[half] && !halfCrossed[1 - half];
        }

        if (!consistent) {
#pragma omp critical(PolyhedralGeometryShop_fatal)
          {
            pout() << std::setprecision(17) << "PolyhedralGeometryShop::stitchBody - cell " << a_cell << ": edge " << e
                   << " of face " << dir << "/" << side << " has crossing " << a_surface.m_crossing[e]
                   << " but its halves at the finer level have " << halfCrossed[0] << "/" << halfCrossed[1] << endl;

            MayDay::Error("PolyhedralGeometryShop::stitchBody - a coarse edge on a level boundary is crossed more "
                          "than once by the finer level");
          }
        }
      }

      // restrictFace takes the children on this face in quadrant order: quadrant q's bits fill the directions
      // other than dir, and dir takes the side.
      CutCellSurface faceChildren[1 << (SpaceDim - 1)];

      // A quadrant whose finer cell across the face was filled opens onto nothing.
      bool closedQuadrant[1 << (SpaceDim - 1)];

      for (int q = 0; q < (1 << (SpaceDim - 1)); q++) {
        int which = 0;
        int bit   = 0;

        for (int d = 0; d < SpaceDim; d++) {
          if (d == dir) {
            which |= side << d;
          }
          else {
            which |= ((q >> bit) & 1) << d;
            bit++;
          }
        }

        faceChildren[q] = a_children[which];

        IntVect across = 2 * a_cell + (2 * side - 1) * BASISV(dir);

        for (int d = 0; d < SpaceDim; d++) {
          across[d] += (which >> d) & 1;
        }

        closedQuadrant[q] = a_fineFilled != nullptr && a_fineFilled->box().contains(across) &&
                            (*a_fineFilled)(across, 0) != 0;

        numClosed += closedQuadrant[q] ? 1 : 0;
      }

#if CH_SPACEDIM == 3
      if (!a_body.restrictFace(faceChildren, closedQuadrant, dir, side)) {
#pragma omp critical(PolyhedralGeometryShop_fatal)
        {
          pout() << "PolyhedralGeometryShop::stitchBody - cell " << a_cell << " could not take face " << dir << "/"
                 << side << " from the finer level" << endl;

          MayDay::Error("PolyhedralGeometryShop::stitchBody - a face could not be restricted");
        }
      }

      if (a_overrides != nullptr) {
        a_body.recordFace(2 * dir + side, PolyhedralEB::CutCellFaceOverrides::s_finer, *a_overrides);
      }

      restricted = true;
#else
      // A face in two dimensions is a segment, and the crossings taken from the finer level above already put its
      // ends where the finer faces put theirs. What is left is a half across which the finer cell was filled.
      for (int q = 0; q < 2; q++) {
        if (!closedQuadrant[q]) {
          continue;
        }

        if (!a_body.closeHalfFace(dir, side, q)) {
#pragma omp critical(PolyhedralGeometryShop_fatal)
          {
            pout() << "PolyhedralGeometryShop::stitchBody - cell " << a_cell << " could not close half " << q
                   << " of face " << dir << "/" << side << " onto a filled finer cell" << endl;

            MayDay::Error("PolyhedralGeometryShop::stitchBody - half a face could not be closed");
          }
        }

        if (a_overrides != nullptr) {
          a_body.recordFace(2 * dir + side,
                            (q == 0) ? PolyhedralEB::CutCellFaceOverrides::s_closedLowHalf
                                     : PolyhedralEB::CutCellFaceOverrides::s_closedHighHalf,
                            *a_overrides);
        }
      }
#endif
    }
  }

#if CH_SPACEDIM == 3
  if (restricted && !a_body.closeInterface()) {
#pragma omp critical(PolyhedralGeometryShop_fatal)
    {
      pout() << "PolyhedralGeometryShop::stitchBody - cell " << a_cell
             << " did not close after its faces were restricted" << endl;

      pout() << std::setprecision(17) << "  corners:";

      for (int c = 0; c < CutCellSurface::s_numCorners; c++) {
        pout() << " " << a_surface.m_corner[c];
      }

      pout() << endl << "  crossings:";

      for (int e = 0; e < CutCellSurface::s_numEdges; e++) {
        pout() << " " << a_surface.m_crossing[e];
      }

      pout() << endl;

      for (int c = 0; c < CutCellSurface::s_numCorners; c++) {
        pout() << "  child " << c << " corners:";

        for (int k = 0; k < CutCellSurface::s_numCorners; k++) {
          pout() << " " << a_children[c].m_corner[k];
        }

        pout() << " crossings:";

        for (int e = 0; e < CutCellSurface::s_numEdges; e++) {
          pout() << " " << a_children[c].m_crossing[e];
        }

        pout() << endl;
      }

      a_body.printPolygons(pout());

      MayDay::Error("PolyhedralGeometryShop::stitchBody - a restricted cell's interface did not close");
    }
  }
#endif

  // A face onto a cell the graph filled leads nowhere. It is closed rather than left reading an aperture the
  // neighbor no longer agrees with, and what it gives up becomes interface in the plane of that face, so the
  // surface closes over the filled cell instead of ending against it.
  for (int dir = 0; dir < SpaceDim; dir++) {
    for (int side = 0; side < 2; side++) {
      const IntVect other = a_cell + (2 * side - 1) * BASISV(dir);

      if (!a_filled.box().contains(other) || a_filled(other, 0) == 0) {
        continue;
      }

      if (!a_body.snapFace(dir, side, false)) {
#pragma omp critical(PolyhedralGeometryShop_fatal)
        {
          pout() << "PolyhedralGeometryShop::stitchBody - cell " << a_cell << " could not close face " << dir << "/"
                 << side << " onto a filled cell" << endl;

          MayDay::Error("PolyhedralGeometryShop::stitchBody - a face onto a filled cell could not be closed");
        }
      }

      if (a_overrides != nullptr) {
        a_body.recordFace(2 * dir + side, PolyhedralEB::CutCellFaceOverrides::s_closed, *a_overrides);
      }
    }
  }

  return numClosed;
}

void
PolyhedralGeometryShop::defineBodyFromFunction(PolyhedralEB::CutCellBody&          a_body,
                                               const PolyhedralEB::CutCellSurface& a_surface,
                                               const PolyhedralEBGraph&            a_graph,
                                               const BaseFab<signed char>&         a_filled,
                                               const BaseFab<signed char>&         a_refined,
                                               const IntVect&                      a_cell) const
{
  CH_assert(a_graph.isDefined());
  CH_assert(a_graph.getDomain().contains(a_cell));

  using PolyhedralEB::CutCellSurface;

  const BaseIF& f = *m_baseIF;

  const RealVect dx     = a_graph.getDx();
  const Box&     domain = a_graph.getDomain().domainBox();

  CutCellSurface surface = a_surface;

  bool edgeRefined[CutCellSurface::s_numEdges];

  const bool anyEdgeRefined = PolyhedralGeometryShop::edgesRefined(edgeRefined, a_refined, domain, a_cell);

  // The children are this cell's own refinement, reconstructed from the implicit function at the finer spacing;
  // their faces on a shared plane coincide, edge for edge and root for root, with those of the finer cells across
  // it, and their edges on this cell's edges are the segments the finer level bisects.
  CutCellSurface children[CutCellSurface::s_numCorners];

  if (anyEdgeRefined) {
    // the children share their nodes and edges among themselves at the finer spacing
    const Box fineBox = refine(Box(a_cell, a_cell), 2);

    BaseFab<Real> fineNodeValues;
    BaseFab<Real> fineIntercept[SpaceDim];

    PolyhedralEB::fillNodeValues(fineNodeValues, f, fineBox, m_probLo, 0.5 * dx);
    PolyhedralEB::defineIntercepts(fineIntercept, fineBox);

    for (int c = 0; c < CutCellSurface::s_numCorners; c++) {
      IntVect child = 2 * a_cell;

      for (int d = 0; d < SpaceDim; d++) {
        child[d] += (c >> d) & 1;
      }

      PolyhedralEB::buildSurface(fineIntercept, children[c], f, fineNodeValues, child, m_probLo, 0.5 * dx);
    }
  }

  PolyhedralGeometryShop::stitchBody(a_body,
                                     surface,
                                     nullptr,
                                     anyEdgeRefined ? children : nullptr,
                                     edgeRefined,
                                     a_filled,
                                     a_refined,
                                     nullptr,
                                     domain,
                                     a_cell);
}

void
PolyhedralGeometryShop::defineBody(PolyhedralEB::CutCellBody&                  a_body,
                                   const IVSFAB<PolyhedralEB::CutCellSurface>& a_surfaces,
                                   const PolyhedralEB::CutCellFaceOverrides&   a_overrides,
                                   const IntVect&                              a_cell)
{
  CH_assert(a_surfaces.getIVS().contains(a_cell));

  if (!a_body.define(a_surfaces(a_cell, 0), a_overrides, a_cell)) {
#pragma omp critical(PolyhedralGeometryShop_fatal)
    {
      pout() << "PolyhedralGeometryShop::defineBody - cell " << a_cell
             << " did not close over its surface and stored faces" << endl;

      MayDay::Error("PolyhedralGeometryShop::defineBody - a cut cell's body did not close");
    }
  }
}

void
PolyhedralGeometryShop::readFineCells(BaseFab<Real>&                              a_nodes,
                                      BaseFab<Real>                               a_crossings[SpaceDim],
                                      BaseFab<int>&                               a_fluidJoined,
                                      const Box&                                  a_region,
                                      const BaseFab<signed char>&                 a_states,
                                      const BaseFab<signed char>&                 a_mask,
                                      const IVSFAB<PolyhedralEB::CutCellSurface>& a_surfaces)
{
  CH_TIME("PolyhedralGeometryShop::readFineCells");

  CH_assert(a_states.box().contains(a_region));
  CH_assert(a_mask.box().contains(a_region));

  using PolyhedralEB::CutCellSurface;

  Box nodeBox = a_region;
  nodeBox.surroundingNodes();

  a_nodes.define(nodeBox, 1);
  a_nodes.setVal(std::numeric_limits<Real>::quiet_NaN());

  BaseFab<signed char> known(nodeBox, 1);

  known.setVal(0);

  PolyhedralEB::defineIntercepts(a_crossings, a_region);

  a_fluidJoined.define(a_region, 1);
  a_fluidJoined.setVal(-1);

  // Every cell that holds a surface writes its corners and its crossings. The nodes and edges it shares were written
  // from the same values by every cell that built them, so a disagreement is a graph that contradicts itself.
  for (BoxIterator bit(a_region); bit.ok(); ++bit) {
    const IntVect iv = bit();

    if (a_states(iv, 0) == s_absent || a_mask(iv, 0) == 0) {
      continue;
    }

    const CutCellSurface& surface = a_surfaces(iv, 0);

    a_fluidJoined(iv, 0) = surface.m_fluidJoined;

    for (int c = 0; c < CutCellSurface::s_numCorners; c++) {
      IntVect node = iv;

      for (int d = 0; d < SpaceDim; d++) {
        node[d] += (c >> d) & 1;
      }

      if (known(node, 0) != 0 && a_nodes(node, 0) != surface.m_corner[c]) {
#pragma omp critical(PolyhedralGeometryShop_fatal)
        {
          pout() << "PolyhedralGeometryShop::readFineCells - cell " << iv << " disagrees about node " << node << endl;

          MayDay::Error("PolyhedralGeometryShop::readFineCells - two cells of the finer level disagree about a node");
        }
      }

      a_nodes(node, 0) = surface.m_corner[c];
      known(node, 0)   = 1;
    }

    for (int e = 0; e < CutCellSurface::s_numEdges; e++) {
      if (!surface.hasCrossing(e)) {
        continue;
      }

      const int dir = PolyhedralEB::detail::edgeDirection(e);

      int offset[SpaceDim];
      PolyhedralEB::detail::edgeOrigin(e, offset);

      IntVect edgeIV = iv;

      for (int d = 0; d < SpaceDim; d++) {
        edgeIV[d] += offset[d];
      }

      Real& crossing = a_crossings[dir](edgeIV, 0);

      if (crossing != CutCellSurface::s_noCrossing && crossing != surface.m_crossing[e]) {
#pragma omp critical(PolyhedralGeometryShop_fatal)
        {
          pout() << "PolyhedralGeometryShop::readFineCells - cell " << iv << " disagrees about edge " << e << endl;

          MayDay::Error("PolyhedralGeometryShop::readFineCells - two cells of the finer level disagree about an edge");
        }
      }

      crossing = surface.m_crossing[e];
    }
  }

  // A node no surface reached lies among cells whose corners agree, and the sign is all that is read of it there.
  for (BoxIterator bit(a_region); bit.ok(); ++bit) {
    const IntVect iv = bit();

    const int state = a_states(iv, 0);

    if (a_mask(iv, 0) != 0 || (state != PolyhedralEBGraph::s_regular && state != PolyhedralEBGraph::s_covered)) {
      continue;
    }

    for (int c = 0; c < CutCellSurface::s_numCorners; c++) {
      IntVect node = iv;

      for (int d = 0; d < SpaceDim; d++) {
        node[d] += (c >> d) & 1;
      }

      if (known(node, 0) == 0) {
        a_nodes(node, 0) = (state == PolyhedralEBGraph::s_regular) ? -1.0 : 1.0;
        known(node, 0)   = 1;
      }
    }
  }
}

void
PolyhedralGeometryShop::assembleSurface(PolyhedralEB::CutCellSurface& a_surface,
                                        const BaseFab<Real>&          a_nodes,
                                        const BaseFab<Real>           a_crossings[SpaceDim],
                                        const BaseFab<int>&           a_fluidJoined,
                                        const IntVect&                a_cell)
{
  using PolyhedralEB::CutCellSurface;

  a_surface = CutCellSurface();

  PolyhedralEB::fillCorners(a_surface, a_nodes, a_cell);

  // A face's decision belongs to the face, and is known from whichever cell beside it holds a surface: a child of an
  // unrefined coarse cell holds none, but the finer cell across its face may. A face neither side knows falls back on
  // the bilinear saddle of its corners.
  auto known = [&](const IntVect& a_iv) -> bool {
    return a_fluidJoined.box().contains(a_iv) && a_fluidJoined(a_iv, 0) >= 0;
  };

  a_surface.m_fluidJoined = 0;

#if CH_SPACEDIM == 3
  for (int dir = 0; dir < SpaceDim; dir++) {
    for (int side = 0; side < 2; side++) {
      int faceCorner[4];

      PolyhedralEB::detail::faceCorners(dir, side, faceCorner);

      const Real f00 = a_surface.m_corner[faceCorner[0]];
      const Real f10 = a_surface.m_corner[faceCorner[1]];
      const Real f11 = a_surface.m_corner[faceCorner[2]];
      const Real f01 = a_surface.m_corner[faceCorner[3]];

      const bool alternating = PolyhedralEB::isFluid(f00) == PolyhedralEB::isFluid(f11) &&
                               PolyhedralEB::isFluid(f10) == PolyhedralEB::isFluid(f01) &&
                               PolyhedralEB::isFluid(f00) != PolyhedralEB::isFluid(f10);

      if (!alternating) {
        continue;
      }

      const IntVect across = a_cell + (2 * side - 1) * BASISV(dir);

      bool joined = false;

      if (known(a_cell)) {
        joined = ((a_fluidJoined(a_cell, 0) >> (2 * dir + side)) & 1) != 0;
      }
      else if (known(across)) {
        joined = ((a_fluidJoined(across, 0) >> (2 * dir + 1 - side)) & 1) != 0;
      }
      else {
        const Real den = f00 + f11 - f10 - f01;

        joined = PolyhedralEB::isFluid((std::abs(den) > 0.0) ? (f00 * f11 - f10 * f01) / den : (f00 + f11));
      }

      if (joined) {
        a_surface.m_fluidJoined |= 1 << (2 * dir + side);
      }
    }
  }
#else
  if (known(a_cell)) {
    a_surface.m_fluidJoined = a_fluidJoined(a_cell, 0);
  }
#endif

  for (int e = 0; e < CutCellSurface::s_numEdges; e++) {
    const int dir = PolyhedralEB::detail::edgeDirection(e);

    int offset[SpaceDim];
    PolyhedralEB::detail::edgeOrigin(e, offset);

    IntVect edgeIV = a_cell;

    for (int d = 0; d < SpaceDim; d++) {
      edgeIV[d] += offset[d];
    }

    a_surface.m_crossing[e] = a_crossings[dir](edgeIV, 0);
  }
}

void
PolyhedralGeometryShop::copyFinerCells(LevelData<BaseFab<signed char>>&                 a_states,
                                       LevelData<BaseFab<signed char>>&                 a_mask,
                                       LayoutData<IntVectSet>&                          a_sets,
                                       LevelData<IVSFAB<PolyhedralEB::CutCellSurface>>& a_surfaces,
                                       const PolyhedralEBGraph&                         a_fine,
                                       const DisjointBoxLayout&                         a_grids,
                                       const int                                        a_ring)
{
  CH_TIME("PolyhedralGeometryShop::copyFinerCells");

  CH_assert(a_fine.isDefined());
  CH_assert(a_ring >= 0);

  using PolyhedralEB::CutCellSurface;

  DisjointBoxLayout refinedGrids;

  refine(refinedGrids, a_grids, 2);

  const IntVect fineGhost = 2 * a_ring * IntVect::Unit;

  const Copier copier(a_fine.getGrids(), refinedGrids, a_fine.getDomain(), fineGhost);

  // The mask says which cells hold a surface, which the states cannot say for a cell that is not cut.
  LevelData<BaseFab<signed char>> sourceMask;

  a_fine.markSurfaces(sourceMask);

  a_states.define(refinedGrids, 1, fineGhost);
  a_mask.define(refinedGrids, 1, fineGhost);
  a_sets.define(refinedGrids);

  const DataIterator& ditStates  = refinedGrids.dataIterator();
  const int           nboxStates = ditStates.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nboxStates; mybox++) {
    const DataIndex& din = ditStates[mybox];

    a_states[din].setVal(s_absent);
    a_mask[din].setVal(0);
  }

  a_fine.getCellStates().copyTo(Interval(0, 0), a_states, Interval(0, 0), copier);
  sourceMask.copyTo(Interval(0, 0), a_mask, Interval(0, 0), copier);

  const DataIterator& ditSets  = refinedGrids.dataIterator();
  const int           nboxSets = ditSets.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nboxSets; mybox++) {
    const DataIndex& din = ditSets[mybox];

    const BaseFab<signed char>& mask = a_mask[din];

    a_sets[din] = IntVectSet(DenseIntVectSet(mask.box(), false));

    for (BoxIterator bit(mask.box()); bit.ok(); ++bit) {
      if (mask(bit(), 0) != 0) {
        a_sets[din] |= bit();
      }
    }
  }

  a_surfaces.define(refinedGrids, 1, fineGhost, IVSFABFactory<CutCellSurface>(a_sets));

  a_fine.getSurfaces().copyTo(Interval(0, 0), a_surfaces, Interval(0, 0), copier);
}

void
PolyhedralGeometryShop::stitchLevel(PolyhedralEBGraph&       a_coarse,
                                    const PolyhedralEBGraph* a_fine,
                                    const PolyhedralEBGraph* a_coarser) const
{
  CH_TIME("PolyhedralGeometryShop::stitchLevel");

  CH_assert(a_coarse.isDefined());
  CH_assert(a_fine == nullptr || a_fine->isDefined());
  CH_assert(a_coarser == nullptr || a_coarser->isDefined());

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::stitchLevel" << endl;
  }

  using PolyhedralEB::CutCellBody;
  using PolyhedralEB::CutCellFaceOverrides;
  using PolyhedralEB::CutCellSurface;

  const DisjointBoxLayout& grids  = a_coarse.getGrids();
  const Box&               domain = a_coarse.getDomain().domainBox();

  const int numGhost = a_coarse.getCellStates().ghostVect()[0];

  // The finer level's states and surfaces over each box refined and a ring around it: the children of the box's cut
  // cells and of its ghost ring, and the finer cells around their edges.
  LevelData<BaseFab<signed char>>   fineStates;
  LevelData<BaseFab<signed char>>   fineMask;
  LayoutData<IntVectSet>            fineSets;
  LevelData<IVSFAB<CutCellSurface>> fineSurfaces;

  if (a_fine != nullptr) {
    PolyhedralGeometryShop::copyFinerCells(fineStates, fineMask, fineSets, fineSurfaces, *a_fine, grids, numGhost + 1);
  }

  LevelData<IVSFAB<CutCellSurface>>& surfaces  = a_coarse.getSurfaces();
  LayoutData<CutCellFaceOverrides>&  overrides = a_coarse.getFaceOverrides();

  const LayoutData<IntVectSet>&          cutCells = a_coarse.getCutCells();
  const LevelData<BaseFab<signed char>>& states   = a_coarse.getCellStates();
  const LevelData<BaseFab<signed char>>& refined  = a_coarse.getRefinedMask();

  // Which cells the graph filled, decided by each box for its own cells and exchanged into the ghost cells and one
  // cell beyond, so that a ghost cell at the edge of a box's ring sees a filled neighbor as the box owning it does.
  LevelData<BaseFab<signed char>> filled(grids, 1, (numGhost + 1) * IntVect::Unit);

  const DataIterator& ditFilled  = grids.dataIterator();
  const int           nboxFilled = ditFilled.size();

#pragma omp parallel for schedule(runtime)
  for (int mybox = 0; mybox < nboxFilled; mybox++) {
    const DataIndex& din = ditFilled[mybox];

    const Box box = grids[din];

    BaseFab<signed char>& filledFab = filled[din];

    filledFab.setVal(0);

    for (BoxIterator bit(box); bit.ok(); ++bit) {
      if (PolyhedralEBGraph::isFilled(states[din],
                                      refined[din],
                                      a_coarse.getSurfaceCells()[din],
                                      surfaces[din],
                                      bit())) {
        filledFab(bit(), 0) = 1;
      }
    }
  }

  filled.exchange();

  // and the cells the coarser level filled beside this level's tiles, which only the coarser level knows
  if (a_coarser != nullptr) {
    LevelData<BaseFab<signed char>> coarserFilled;

    a_coarse.markCoarserFilled(coarserFilled, *a_coarser, numGhost + 1);

    const DataIterator& ditCoarser  = grids.dataIterator();
    const int           nboxCoarser = ditCoarser.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nboxCoarser; mybox++) {
      const DataIndex& din = ditCoarser[mybox];

      BaseFab<signed char>&       filledFab = filled[din];
      const BaseFab<signed char>& coarseFab = coarserFilled[din];

      for (BoxIterator bit(filledFab.box() & domain); bit.ok(); ++bit) {
        if (coarseFab(bit(), 0) != 0) {
          filledFab(bit(), 0) = 1;
        }
      }
    }
  }

  long long numMismatched      = 0;
  long long numTwiceCrossed    = 0;
  long long numPromoted        = 0;
  long long numPierced         = 0;
  long long numClosedQuadrants = 0;
  int       numReported        = 0;

  const DataIterator& dit  = grids.dataIterator();
  const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime) \
  reduction(+ : numMismatched, numTwiceCrossed, numPromoted, numPierced, numClosedQuadrants)
  for (int mybox = 0; mybox < nbox; mybox++) {
    const DataIndex& din = dit[mybox];

    const IntVectSet&           cut         = cutCells[din];
    const IntVectSet&           withSurface = a_coarse.getSurfaceCells()[din];
    const BaseFab<signed char>& statesFab   = states[din];
    const BaseFab<signed char>& refinedFab  = refined[din];
    const BaseFab<signed char>& filledFab   = filled[din];

    IVSFAB<CutCellSurface>& stored = surfaces[din];
    CutCellFaceOverrides&   faces  = overrides[din];

    faces.clear();

    BaseFab<Real>        fineNodes;
    BaseFab<Real>        fineCrossings[SpaceDim];
    BaseFab<int>         fineJoined;
    BaseFab<signed char> fineFilled;

    // a box the finer level does not reach needs nothing from it
    bool nearFiner = false;

    for (BoxIterator bit(refinedFab.box() & domain); bit.ok() && !nearFiner; ++bit) {
      nearFiner = refinedFab(bit(), 0) != 0;
    }

    if (a_fine != nullptr && nearFiner) {
      const Box region = fineStates[din].box() & a_fine->getDomain().domainBox();

      PolyhedralGeometryShop::readFineCells(fineNodes,
                                            fineCrossings,
                                            fineJoined,
                                            region,
                                            fineStates[din],
                                            fineMask[din],
                                            fineSurfaces[din]);

      // the finer cells the graph filled: covered, with corners that disagree
      fineFilled.define(region, 1);
      fineFilled.setVal(0);

      for (BoxIterator bit(region); bit.ok(); ++bit) {
        const IntVect fiv = bit();

        if (fineStates[din](fiv, 0) == PolyhedralEBGraph::s_covered && fineMask[din](fiv, 0) != 0 &&
            CutCellBody::classify(fineSurfaces[din](fiv, 0)) == CutCellBody::Kind::Cut) {
          fineFilled(fiv, 0) = 1;
        }
      }
    }

    // The box's own cut cells and those of its ghost ring, in the order a BoxIterator meets them, which is the order
    // the overrides keep their cells in.
    for (BoxIterator bit(statesFab.box() & domain); bit.ok(); ++bit) {
      const IntVect iv = bit();

      // A regular or covered cell beside the finer level keeps its surface, and is made cut where the finer level
      // describes a face between them otherwise than the cell's corners do: a regular cell whose face the finer level
      // cuts or closes -- a solid node on the face, or a quadrant across which the finer level filled a cell -- or a
      // covered cell onto whose face it opens.
      bool promoted = false;
      bool pierced  = false;

      if (!cut.contains(iv)) {
        const int state = statesFab(iv, 0);

        // A cell this level filled is covered with corners that disagree, and stays filled. It carries crossings all
        // the same, and those on the edges the finer level describes are read from there, as the cut cells around
        // those edges read theirs, so that every cell meeting an edge holds the same crossing on it.
        if (withSurface.contains(iv) && CutCellBody::classify(stored(iv, 0)) == CutCellBody::Kind::Cut) {
          bool edgeRefined[CutCellSurface::s_numEdges];

          if (PolyhedralGeometryShop::edgesRefined(edgeRefined, refinedFab, domain, iv)) {
            if (a_fine == nullptr || !nearFiner) {
              MayDay::Error("PolyhedralGeometryShop::stitchLevel - a refined edge with no finer level");
            }

            CutCellSurface children[CutCellSurface::s_numCorners];

            for (int c = 0; c < CutCellSurface::s_numCorners; c++) {
              IntVect child = 2 * iv;

              for (int d = 0; d < SpaceDim; d++) {
                child[d] += (c >> d) & 1;
              }

              PolyhedralGeometryShop::assembleSurface(children[c], fineNodes, fineCrossings, fineJoined, child);
            }

            PolyhedralGeometryShop::takeFinerCrossings(stored(iv, 0), children, edgeRefined);
          }

          continue;
        }

        if (!withSurface.contains(iv) || refinedFab(iv, 0) != 0 || fineFilled.box().isEmpty() ||
            (state != PolyhedralEBGraph::s_regular && state != PolyhedralEBGraph::s_covered)) {
          continue;
        }

        const bool fluid = (state == PolyhedralEBGraph::s_regular);

        for (int dir = 0; dir < SpaceDim && !promoted; dir++) {
          for (int side = 0; side < 2 && !promoted; side++) {
            const IntVect other = iv + (2 * side - 1) * BASISV(dir);

            if (!domain.contains(other) || refinedFab(other, 0) == 0) {
              continue;
            }

            // the face's directions: one in two dimensions, where the face is a segment, two in three
            const int t0   = (dir + 1) % SpaceDim;
            const int t1   = (SpaceDim == 3) ? (dir + 2) % SpaceDim : -1;
            const int bMax = (SpaceDim == 3) ? 2 : 0;

            // The node at the middle of a face in three dimensions belongs to that face alone. The nodes at the middles
            // of its edges are shared with this level's cells along those edges, and one that disagrees with both ends
            // of its edge is an edge the finer level crosses twice, which no cell of this level can take on by itself;
            // it is counted and left. In two dimensions the face is an edge, and its middle node is that kind of node.
            for (int a = 0; a <= 2; a++) {
              for (int b = 0; b <= bMax; b++) {
                const bool middleOfFace = (SpaceDim == 3) && a == 1 && b == 1;
                const bool middleOfEdge = (SpaceDim == 3) ? ((a == 1) != (b == 1)) : (a == 1);

                if (!middleOfFace && !middleOfEdge) {
                  continue;
                }

                IntVect node = 2 * iv;

                node[dir] += 2 * side;
                node[t0] += a;

                if (t1 >= 0) {
                  node[t1] += b;
                }

                const Real value = fineNodes(node, 0);

                if (std::isnan(value)) {
                  MayDay::Error("PolyhedralGeometryShop::stitchLevel - a node on a seam face is unknown to the finer "
                                "level");
                }

                if (PolyhedralEB::isFluid(value) == fluid) {
                  continue;
                }

                if (middleOfFace) {
                  promoted = true;
                  pierced  = true;
                }
                else if (grids[din].contains(iv)) {
                  numTwiceCrossed++;
                }
              }
            }

            for (int q = 0; q < (1 << (SpaceDim - 1)) && fluid && !promoted; q++) {
              IntVect across = 2 * iv + (2 * side - 1) * BASISV(dir);

              across[dir] += side;
              across[t0] += q & 1;

              if (t1 >= 0) {
                across[t1] += (q >> 1) & 1;
              }

              promoted = fineFilled(across, 0) != 0;
            }
          }
        }

        if (!promoted) {
          continue;
        }

        a_coarse.promoteToCut(din, iv);

        if (grids[din].contains(iv)) {
          numPromoted++;

          // ComputationalGeometry refines a cell whose face toward the finer level is pierced at its middle, so one
          // left here is a node that read differently there, or a seam the refinement passes did not resolve
          if (pierced) {
            numPierced++;

#pragma omp critical(PolyhedralGeometryShop_report)
            pout() << "PolyhedralGeometryShop::stitchLevel - cell " << iv << " in domain " << domain
                   << " is pierced at the middle of a face toward the finer level and is made cut" << endl;
          }
        }
      }

      const CutCellSurface original = stored(iv, 0);

      CutCellSurface surface = original;

      bool edgeRefined[CutCellSurface::s_numEdges];

      const bool anyEdgeRefined = PolyhedralGeometryShop::edgesRefined(edgeRefined, refinedFab, domain, iv);

      // A cell with no refined edge and no face onto a filled cell is described by its surface alone, and has nothing
      // to stitch.
      bool ontoCovered = false;

      for (int dir = 0; dir < SpaceDim && !ontoCovered; dir++) {
        for (int side = 0; side < 2 && !ontoCovered; side++) {
          const IntVect other = iv + (2 * side - 1) * BASISV(dir);

          ontoCovered = filledFab.box().contains(other) && filledFab(other, 0) != 0;
        }
      }

      if (!anyEdgeRefined && !ontoCovered) {
        continue;
      }

      // the children, where the finer level describes any of this cell's edges, read off the finer level's cells
      CutCellSurface children[CutCellSurface::s_numCorners];

      if (anyEdgeRefined) {
        if (a_fine == nullptr || !nearFiner) {
          MayDay::Error("PolyhedralGeometryShop::stitchLevel - a refined edge with no finer level");
        }

        for (int c = 0; c < CutCellSurface::s_numCorners; c++) {
          IntVect child = 2 * iv;

          for (int d = 0; d < SpaceDim; d++) {
            child[d] += (c >> d) & 1;
          }

          PolyhedralGeometryShop::assembleSurface(children[c], fineNodes, fineCrossings, fineJoined, child);
        }
      }

      CutCellBody body;

      faces.beginCell(iv);

      const int numClosed = PolyhedralGeometryShop::stitchBody(body,
                                                               surface,
                                                               &faces,
                                                               anyEdgeRefined ? children : nullptr,
                                                               edgeRefined,
                                                               filledFab,
                                                               refinedFab,
                                                               fineFilled.box().isEmpty() ? nullptr : &fineFilled,
                                                               domain,
                                                               iv);

      faces.endCell();

      if (grids[din].contains(iv)) {
        numClosedQuadrants += numClosed;
      }

      surface.m_role = (faces.find(iv) >= 0) ? CutCellSurface::s_overridden : CutCellSurface::s_native;

      stored(iv, 0) = surface;

      // The stitched body must be the one the stored data rebuilds, and the one the implicit function gives wherever
      // the function's children can say the same: they know nothing of the finer level's fills, so a cell made cut or a
      // quadrant closed because of one has no counterpart there.
      if (m_sanityCheck) {
        CutCellBody fromFunction;
        CutCellBody fromStore;

        const bool comparable = !promoted && numClosed == 0;

        if (comparable) {
          this->defineBodyFromFunction(fromFunction, original, a_coarse, filledFab, refinedFab, iv);
        }

        PolyhedralGeometryShop::defineBody(fromStore, stored, faces, iv);

        if ((comparable && !fromFunction.identical(body)) || !fromStore.identical(body)) {
          numMismatched++;

          // the first ten the threads meet are reported
#pragma omp critical(PolyhedralGeometryShop_report)
          if (numReported < 10) {
            pout() << "PolyhedralGeometryShop::stitchLevel - cell " << iv << ": the body stitched from the finer "
                   << "level's cells "
                   << (!comparable                    ? "has no counterpart in"
                       : fromFunction.identical(body) ? "matches"
                                                      : "differs from")
                   << " the one from the implicit function, and "
                   << (fromStore.identical(body) ? "matches" : "differs from")
                   << " the one rebuilt from the stored data" << endl;

            numReported++;
          }
        }
      }
    }
  }

  const long long totalPromoted = ParallelOps::sum(numPromoted);
  const long long totalPierced  = ParallelOps::sum(numPierced);
  const long long totalClosed   = ParallelOps::sum(numClosedQuadrants);
  const long long totalTwice    = ParallelOps::sum(numTwiceCrossed);

  if (totalTwice > 0 && procID() == 0) {
    pout() << "PolyhedralGeometryShop::stitchLevel - " << totalTwice << " seam face edges of regular or covered cells "
           << "are crossed twice by the finer level and left as this level reads them" << endl;
  }

  if ((totalPromoted > 0 || totalClosed > 0) && procID() == 0) {
    pout() << "PolyhedralGeometryShop::stitchLevel - made " << totalPromoted
           << " cells beside the finer level cut, and "
           << "closed " << totalClosed << " seam face quadrants onto filled finer cells" << endl;
  }

  if (totalPierced > 0 && procID() == 0) {
    MayDay::Warning(
      "PolyhedralGeometryShop::stitchLevel - cells pierced at the middle of a face toward the finer level "
      "were made cut, and coarsening may not sum them exactly; pout lists them");
  }

  if (m_sanityCheck && ParallelOps::sum(numMismatched) > 0) {
    MayDay::Error("PolyhedralGeometryShop::stitchLevel - a stitched body differs from its reference");
  }
}

int
PolyhedralGeometryShop::destinationLevel(const ProblemDomain& a_domain) const
{
  CH_assert(m_compGeom != nullptr);

  const int level = m_compGeom->getLevel(a_domain);

  if (level >= 0) {
    return level;
  }

  const int            finest       = m_compGeom->getNumGridLevels() - 1;
  const ProblemDomain& finestDomain = m_compGeom->getDomain(finest);

  int ratio = 1;
  int lvl   = finest;

  while (ratio * finestDomain.domainBox().size(0) < a_domain.domainBox().size(0)) {
    ratio *= 2;
    lvl++;
  }

  if (refine(finestDomain, ratio) != a_domain) {
    MayDay::Error("PolyhedralGeometryShop::destinationLevel - the domain is neither stored nor a refinement by two "
                  "of the finest stored one");
  }

  return lvl;
}

void
PolyhedralGeometryShop::validRegion(IntVectSet&              a_valid,
                                    const Box&               a_box,
                                    const ProblemDomain&     a_domain,
                                    const DisjointBoxLayout* a_finer,
                                    const Vector<Box>*       a_finerBoxes,
                                    const int                a_ratio,
                                    const int                a_ghost)
{
  CH_TIME("PolyhedralGeometryShop::validRegion");

  const Box grown = grow(a_box, a_ghost) & a_domain.domainBox();

  a_valid = IntVectSet(DenseIntVectSet(grown, true));

  if (a_finer == nullptr) {
    return;
  }

  CH_assert(a_finerBoxes != nullptr);

  Vector<int> hits;

  a_finer->intersecting(refine(grown, a_ratio), hits);

  for (int i = 0; i < hits.size(); i++) {
    a_valid -= coarsen((*a_finerBoxes)[hits[i]], a_ratio);
  }
}

void
PolyhedralGeometryShop::destinationPieces(std::vector<std::vector<std::pair<int, Box>>>& a_pieces,
                                          const IntVectSet&                              a_valid,
                                          const int                                      a_level) const
{
  CH_TIME("PolyhedralGeometryShop::destinationPieces");

  CH_assert(m_compGeom != nullptr);

  std::vector<std::vector<std::pair<int, Box>>> owned;

  m_compGeom->ownedPieces(owned, a_valid.minBox(), a_level);

  a_pieces.clear();
  a_pieces.resize(owned.size());

  for (int lvl = 0; lvl < static_cast<int>(owned.size()); lvl++) {
    if (owned[lvl].empty()) {
      continue;
    }

    // The region is compared with each piece on the destination level, where it lives: the piece's footprint there
    // is the piece coarsened onto it from a finer level and refined onto it from a coarser one. Only the part of the
    // region over a piece that it does not wholly contain is mapped onto the piece's level, so no more than a piece's
    // worth of cells is ever mapped.
    const int ratio = 1 << std::abs(lvl - a_level);

    a_pieces[lvl].reserve(owned[lvl].size());

    for (const std::pair<int, Box>& piece : owned[lvl]) {
      Box footprint = piece.second;

      if (lvl > a_level) {
        footprint.coarsen(ratio);
      }
      else if (lvl < a_level) {
        footprint.refine(ratio);
      }

      if (a_valid.contains(footprint)) {
        a_pieces[lvl].push_back(piece);

        continue;
      }

      // the cells of the piece lying in the region on a finer level, or holding any of it on a coarser one
      IntVectSet kept = a_valid;

      kept &= footprint;

      if (lvl > a_level) {
        kept.refine(ratio);
      }
      else if (lvl < a_level) {
        PolyhedralGeometryShop::coarsenBoxwise(kept, ratio);
      }

      kept &= piece.second;

      const Vector<Box> boxes = kept.boxes();

      for (int i = 0; i < boxes.size(); i++) {
        a_pieces[lvl].push_back(std::make_pair(piece.first, boxes[i]));
      }
    }
  }
}

void
PolyhedralGeometryShop::planReceives(std::vector<std::vector<PolyhedralEB::GraphCopyHeader>>& a_receives,
                                     const std::vector<DisjointBoxLayout>&                    a_grids,
                                     const std::vector<ProblemDomain>&                        a_domains,
                                     const int                                                a_ghost) const
{
  CH_TIME("PolyhedralGeometryShop::planReceives");

  using PolyhedralEB::GraphCopyHeader;

  CH_assert(a_grids.size() == a_domains.size());
  CH_assert(m_compGeom != nullptr);

  const int numDest  = static_cast<int>(a_grids.size());
  const int numGeo   = static_cast<int>(m_graphs.size());
  const int numRanks = numProc();

  a_receives.assign(numRanks, std::vector<GraphCopyHeader>());

  // The destination levels on the geometry's levels, and the ratio from each to the next.
  std::vector<int> destLevel(numDest);
  std::vector<int> ratio(numDest, 1);

  for (int i = 0; i < numDest; i++) {
    destLevel[i] = this->destinationLevel(a_domains[i]);
  }

  for (int i = 0; i + 1 < numDest; i++) {
    ratio[i] = 1 << (destLevel[i + 1] - destLevel[i]);
  }

  // the destination layouts' boxes and ranks, read once: each read copies the whole list
  std::vector<Vector<Box>> destBoxes(numDest);
  std::vector<Vector<int>> destRanks(numDest);

  for (int i = 0; i < numDest; i++) {
    destBoxes[i] = a_grids[i].boxArray();
    destRanks[i] = a_grids[i].procIDs();
  }

  // Every tile of every level as a box of the level's graph layout: which box it is, and which rank holds it. The
  // tiles are the layout's boxes, one for one, though not in the same order.
  std::vector<std::vector<int>> tileBox(numGeo);
  std::vector<std::vector<int>> tileRank(numGeo);
  std::vector<std::vector<int>> boxTile(numGeo);

  for (int lvl = 0; lvl < numGeo; lvl++) {
    if (m_graphs[lvl].isNull() || !m_graphs[lvl]->isDefined()) {
      continue;
    }

    const Vector<Box>&       tiles  = m_compGeom->getCutTiles(lvl);
    const DisjointBoxLayout& layout = m_graphs[lvl]->getGrids();
    const Vector<Box>        boxes  = layout.boxArray();
    const Vector<int>        ranks  = layout.procIDs();

    tileBox[lvl].assign(tiles.size(), -1);
    tileRank[lvl].assign(tiles.size(), -1);
    boxTile[lvl].assign(boxes.size(), -1);

    for (int t = 0; t < tiles.size(); t++) {
      Vector<int> hits;

      layout.intersecting(tiles[t], hits);

      for (int h = 0; h < hits.size(); h++) {
        if (boxes[hits[h]] == tiles[t]) {
          tileBox[lvl][t]       = hits[h];
          tileRank[lvl][t]      = ranks[hits[h]];
          boxTile[lvl][hits[h]] = t;
        }
      }

      if (tileBox[lvl][t] < 0) {
        MayDay::Error("PolyhedralGeometryShop::planReceives - a cut tile is not a box of its level's graph");
      }
    }
  }

  const auto header = [&](const int a_dest, const int a_box, const int a_source, const int a_tile, const Box& a_region)
    -> GraphCopyHeader {
    GraphCopyHeader h;

    h.m_destLevel     = a_dest;
    h.m_destBox       = a_box;
    h.m_sourceLevel   = a_source;
    h.m_sourceBox     = tileBox[a_source][a_tile];
    h.m_numSurfaces   = 0;
    h.m_overrideBytes = 0;

    for (int d = 0; d < SpaceDim; d++) {
      h.m_lo[d] = a_region.smallEnd(d);
      h.m_hi[d] = a_region.bigEnd(d);
    }

    return h;
  };

  // The pieces a destination box needs, as both sides compute them.
  const auto piecesOf =
    [&](std::vector<std::vector<std::pair<int, Box>>>& a_pieces, const int a_dest, const Box& a_box) {
      IntVectSet valid;

      PolyhedralGeometryShop::validRegion(valid,
                                          a_box,
                                          a_domains[a_dest],
                                          (a_dest + 1 < numDest) ? &a_grids[a_dest + 1] : nullptr,
                                          (a_dest + 1 < numDest) ? &destBoxes[a_dest + 1] : nullptr,
                                          ratio[a_dest],
                                          a_ghost);

      a_pieces.clear();

      if (!valid.isEmpty()) {
        this->destinationPieces(a_pieces, valid, destLevel[a_dest]);
      }
    };

  // Receiving: this rank's own destination boxes. Each box lists its headers with the rank they come from, and the
  // lists are appended in the order of the boxes.
  for (int i = 0; i < numDest; i++) {
    const DataIterator& dit  = a_grids[i].dataIterator();
    const int           nbox = dit.size();

    std::vector<std::vector<std::pair<int, GraphCopyHeader>>> boxReceives(nbox);

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const int b = static_cast<int>(a_grids[i].index(din));

      std::vector<std::vector<std::pair<int, Box>>> pieces;

      piecesOf(pieces, i, a_grids[i][din]);

      for (int lvl = 0; lvl < static_cast<int>(pieces.size()); lvl++) {
        for (const std::pair<int, Box>& piece : pieces[lvl]) {
          boxReceives[mybox].emplace_back(tileRank[lvl][piece.first], header(i, b, lvl, piece.first, piece.second));
        }
      }
    }

    for (int mybox = 0; mybox < nbox; mybox++) {
      for (const std::pair<int, GraphCopyHeader>& receive : boxReceives[mybox]) {
        a_receives[receive.first].push_back(receive.second);
      }
    }
  }
}

void
PolyhedralGeometryShop::planSends(std::vector<std::vector<PolyhedralEB::GraphCopyHeader>>& a_sends,
                                  const std::vector<DisjointBoxLayout>&                    a_grids,
                                  const std::vector<ProblemDomain>&                        a_domains,
                                  const int                                                a_ghost,
                                  const std::vector<std::vector<char>>&                    a_taking) const
{
  CH_TIME("PolyhedralGeometryShop::planSends");

  using PolyhedralEB::GraphCopyHeader;

  CH_assert(a_grids.size() == a_domains.size());
  CH_assert(a_taking.size() == a_grids.size());
  CH_assert(m_compGeom != nullptr);

  const int numDest    = static_cast<int>(a_grids.size());
  const int numGeo     = static_cast<int>(m_graphs.size());
  const int numRanks   = numProc();
  const int startLevel = m_compGeom->getStartLevel();

  a_sends.assign(numRanks, std::vector<GraphCopyHeader>());

  // The destination levels on the geometry's levels, and the ratio from each to the next.
  std::vector<int> destLevel(numDest);
  std::vector<int> ratio(numDest, 1);

  for (int i = 0; i < numDest; i++) {
    destLevel[i] = this->destinationLevel(a_domains[i]);
  }

  for (int i = 0; i + 1 < numDest; i++) {
    ratio[i] = 1 << (destLevel[i + 1] - destLevel[i]);
  }

  // the destination layouts' boxes and ranks, read once: each read copies the whole list
  std::vector<Vector<Box>> destBoxes(numDest);
  std::vector<Vector<int>> destRanks(numDest);

  for (int i = 0; i < numDest; i++) {
    destBoxes[i] = a_grids[i].boxArray();
    destRanks[i] = a_grids[i].procIDs();

    CH_assert(a_taking[i].empty() || a_taking[i].size() == static_cast<std::size_t>(destBoxes[i].size()));
  }

  // whether a destination box takes the copy at all: every box of a level the caller left empty does
  const auto receiving = [&a_taking](const int a_dest, const int a_box) -> bool {
    return a_taking[a_dest].empty() || a_taking[a_dest][a_box] != 0;
  };

  // the levels whose graph boxes are cut tiles, which hold the cells a copy sends
  const auto tiled = [&](const int a_level) -> bool {
    return a_level >= startLevel && !m_graphs[a_level].isNull() && m_graphs[a_level]->isDefined();
  };

  // Each of this rank's graph boxes, which is one of its level's cut tiles: the cells its level owns of it, and the
  // destination boxes the tile reaches, found through the destination layouts' spatial index.
  std::vector<std::vector<Vector<Box>>>                      owned(numGeo);
  std::vector<std::vector<std::vector<std::pair<int, int>>>> boxHits(numGeo);

  std::vector<std::vector<char>> known(numDest);

  for (int i = 0; i < numDest; i++) {
    known[i].assign(destBoxes[i].size(), 0);
  }

  for (int lvl = 0; lvl < numGeo; lvl++) {
    if (!tiled(lvl)) {
      continue;
    }

    const DisjointBoxLayout& layout = m_graphs[lvl]->getGrids();
    const DataIterator&      dit    = layout.dataIterator();
    const int                nbox   = dit.size();

    owned[lvl].resize(nbox);
    boxHits[lvl].resize(nbox);

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din  = dit[mybox];
      const Box        tile = layout[din];

      m_compGeom->ownedPart(owned[lvl][mybox], tile, lvl);

      for (int i = 0; i < numDest; i++) {
        Box mapped = tile;

        if (destLevel[i] > lvl) {
          mapped.refine(1 << (destLevel[i] - lvl));
        }
        else if (destLevel[i] < lvl) {
          mapped.coarsen(1 << (lvl - destLevel[i]));
        }

        mapped.grow(a_ghost);
        mapped &= a_domains[i].domainBox();

        if (mapped.isEmpty()) {
          continue;
        }

        Vector<int> hits;

        a_grids[i].intersecting(mapped, hits);

        for (int k = 0; k < hits.size(); k++) {
          if (receiving(i, hits[k])) {
            boxHits[lvl][mybox].emplace_back(i, hits[k]);
          }
        }
      }
    }

    for (int mybox = 0; mybox < nbox; mybox++) {
      for (const std::pair<int, int>& hit : boxHits[lvl][mybox]) {
        known[hit.first][hit.second] = 1;
      }
    }
  }

  // The cells each of those destination boxes takes, worked out once on this rank however many of its tiles reach it.
  std::vector<std::vector<IntVectSet>> takes(numDest);
  std::vector<std::pair<int, int>>     needed;

  for (int i = 0; i < numDest; i++) {
    takes[i].resize(destBoxes[i].size());

    for (int k = 0; k < static_cast<int>(known[i].size()); k++) {
      if (known[i][k] != 0) {
        needed.emplace_back(i, k);
      }
    }
  }

  const int numNeeded = static_cast<int>(needed.size());

#pragma omp parallel for schedule(runtime)
  for (int n = 0; n < numNeeded; n++) {
    const int i = needed[n].first;
    const int k = needed[n].second;

    PolyhedralGeometryShop::validRegion(takes[i][k],
                                        destBoxes[i][k],
                                        a_domains[i],
                                        (i + 1 < numDest) ? &a_grids[i + 1] : nullptr,
                                        (i + 1 < numDest) ? &destBoxes[i + 1] : nullptr,
                                        ratio[i],
                                        a_ghost);
  }

  const auto header = [](const int  a_dest,
                         const int  a_box,
                         const int  a_source,
                         const int  a_sourceBox,
                         const Box& a_region) -> GraphCopyHeader {
    GraphCopyHeader h;

    h.m_destLevel     = a_dest;
    h.m_destBox       = a_box;
    h.m_sourceLevel   = a_source;
    h.m_sourceBox     = a_sourceBox;
    h.m_numSurfaces   = 0;
    h.m_overrideBytes = 0;

    for (int d = 0; d < SpaceDim; d++) {
      h.m_lo[d] = a_region.smallEnd(d);
      h.m_hi[d] = a_region.bigEnd(d);
    }

    return h;
  };

  // The pieces: of the cells a tile owns, those a destination box takes -- a cell at or finer than the destination's
  // level if the destination cell it lies in is taken, a cell of a coarser level if any destination cell it holds is.
  // Appended in the order of the boxes.
  for (int lvl = 0; lvl < numGeo; lvl++) {
    if (!tiled(lvl)) {
      continue;
    }

    const DisjointBoxLayout& layout = m_graphs[lvl]->getGrids();
    const DataIterator&      dit    = layout.dataIterator();
    const int                nbox   = dit.size();

    std::vector<std::vector<std::pair<int, GraphCopyHeader>>> boxSends(nbox);

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din    = dit[mybox];
      const int        source = static_cast<int>(layout.index(din));

      for (const std::pair<int, int>& hit : boxHits[lvl][mybox]) {
        const int i = hit.first;
        const int k = hit.second;

        const IntVectSet& taken = takes[i][k];

        if (taken.isEmpty()) {
          continue;
        }

        const int d = destLevel[i];
        const int r = 1 << std::abs(lvl - d);

        // The taken cells' bounding box on this level, coarsened outward onto a coarser one: an owned part is clipped
        // to it first, so that a part the destination box takes all of within it goes as one piece.
        Box reach = taken.minBox();

        if (lvl < d) {
          reach.coarsen(r);
        }
        else if (lvl > d) {
          reach.refine(r);
        }

        for (int o = 0; o < owned[lvl][mybox].size(); o++) {
          const Box part = owned[lvl][mybox][o] & reach;

          if (part.isEmpty()) {
            continue;
          }

          Box footprint = part;

          if (lvl > d) {
            footprint.coarsen(r);
          }
          else if (lvl < d) {
            footprint.refine(r);
          }

          if (taken.contains(footprint)) {
            boxSends[mybox].emplace_back(destRanks[i][k], header(i, k, lvl, source, part));

            continue;
          }

          IntVectSet kept = taken;

          kept &= footprint;

          if (kept.isEmpty()) {
            continue;
          }

          if (lvl > d) {
            kept.refine(r);
          }
          else if (lvl < d) {
            PolyhedralGeometryShop::coarsenBoxwise(kept, r);
          }

          kept &= part;

          const Vector<Box> boxes = kept.boxes();

          for (int j = 0; j < boxes.size(); j++) {
            boxSends[mybox].emplace_back(destRanks[i][k], header(i, k, lvl, source, boxes[j]));
          }
        }
      }
    }

    for (int mybox = 0; mybox < nbox; mybox++) {
      for (const std::pair<int, GraphCopyHeader>& send : boxSends[mybox]) {
        a_sends[send.first].push_back(send.second);
      }
    }
  }
}

void
PolyhedralGeometryShop::coarsenBoxwise(IntVectSet& a_cells, const int a_ratio)
{
  CH_TIME("PolyhedralGeometryShop::coarsenBoxwise");

  // A set coarsened is the union of its boxes coarsened, which costs a box at a time rather than a cell at a time.
  const Vector<Box> boxes = a_cells.boxes();

  IntVectSet coarse;

  for (int i = 0; i < boxes.size(); i++) {
    coarse |= coarsen(boxes[i], a_ratio);
  }

  a_cells = coarse;
}

long long
PolyhedralGeometryShop::checkCopyPlan(const std::vector<DisjointBoxLayout>& a_grids,
                                      const std::vector<ProblemDomain>&     a_domains,
                                      const int                             a_ghost) const
{
  CH_TIME("PolyhedralGeometryShop::checkCopyPlan");

  using PolyhedralEB::GraphCopyHeader;

  std::vector<std::vector<GraphCopyHeader>> sends;
  std::vector<std::vector<GraphCopyHeader>> receives;

  this->planSends(sends, a_grids, a_domains, a_ghost, std::vector<std::vector<char>>(a_grids.size()));
  this->planReceives(receives, a_grids, a_domains, a_ghost);

  const int numRanks = numProc();

  // What each rank was sent, per source rank.
  std::vector<std::vector<GraphCopyHeader>> arrived(numRanks);

#ifdef CH_MPI
  std::vector<int> sendCounts(numRanks);
  std::vector<int> recvCounts(numRanks);
  std::vector<int> sendDispl(numRanks, 0);
  std::vector<int> recvDispl(numRanks, 0);

  constexpr int bytes = static_cast<int>(sizeof(GraphCopyHeader));

  for (int r = 0; r < numRanks; r++) {
    sendCounts[r] = static_cast<int>(sends[r].size()) * bytes;
  }

  MPI_Alltoall(sendCounts.data(), 1, MPI_INT, recvCounts.data(), 1, MPI_INT, Chombo_MPI::comm);

  long long sendTotal = 0;
  long long recvTotal = 0;

  for (int r = 0; r < numRanks; r++) {
    sendDispl[r] = static_cast<int>(sendTotal);
    recvDispl[r] = static_cast<int>(recvTotal);

    sendTotal += sendCounts[r];
    recvTotal += recvCounts[r];
  }

  if (sendTotal > std::numeric_limits<int>::max() || recvTotal > std::numeric_limits<int>::max()) {
    MayDay::Abort("PolyhedralGeometryShop::checkCopyPlan - the headers exceed MPI's int limit");
  }

  std::vector<char> sendBuffer(sendTotal);
  std::vector<char> recvBuffer(recvTotal);

  for (int r = 0; r < numRanks; r++) {
    if (!sends[r].empty()) {
      std::memcpy(sendBuffer.data() + sendDispl[r], sends[r].data(), sendCounts[r]);
    }
  }

  MPI_Alltoallv(sendBuffer.data(),
                sendCounts.data(),
                sendDispl.data(),
                MPI_BYTE,
                recvBuffer.data(),
                recvCounts.data(),
                recvDispl.data(),
                MPI_BYTE,
                Chombo_MPI::comm);

  for (int r = 0; r < numRanks; r++) {
    arrived[r].resize(recvCounts[r] / bytes);

    if (recvCounts[r] > 0) {
      std::memcpy(arrived[r].data(), recvBuffer.data() + recvDispl[r], recvCounts[r]);
    }
  }
#else
  arrived[0] = sends[0];
#endif

  // The two sides may cut the same cells into different boxes, so what is compared is the cells: for each destination
  // box and source box, the cells that arrived and the cells expected, with no cell arriving twice.
  const auto pairOf = [](const GraphCopyHeader& a_header) -> std::array<int, 4> {
    return {a_header.m_destLevel, a_header.m_destBox, a_header.m_sourceLevel, a_header.m_sourceBox};
  };

  const auto before = [&](const GraphCopyHeader& a_first, const GraphCopyHeader& a_second) -> bool {
    return pairOf(a_first) < pairOf(a_second);
  };

  // the cells of a run of headers with the same pair, and whether any cell is in two of them
  const auto cellsOf = [&](const std::vector<GraphCopyHeader>& a_headers,
                           const std::size_t                   a_begin,
                           const std::size_t                   a_end,
                           bool&                               a_twice) -> IntVectSet {
    IntVectSet cells;
    long long  numPts = 0;

    for (std::size_t n = a_begin; n < a_end; n++) {
      cells |= a_headers[n].region();
      numPts += a_headers[n].region().numPts();
    }

    a_twice = numPts != cells.numPts();

    return cells;
  };

  long long numPieces    = 0;
  long long numDisagreed = 0;

  for (int r = 0; r < numRanks; r++) {
    std::sort(arrived[r].begin(), arrived[r].end(), before);
    std::sort(receives[r].begin(), receives[r].end(), before);

    numPieces += static_cast<long long>(arrived[r].size());

    bool        same = true;
    std::size_t a    = 0;
    std::size_t e    = 0;

    while (same && (a < arrived[r].size() || e < receives[r].size())) {
      if (a == arrived[r].size() || e == receives[r].size() || pairOf(arrived[r][a]) != pairOf(receives[r][e])) {
        same = false;

        break;
      }

      std::size_t aEnd = a;
      std::size_t eEnd = e;

      while (aEnd < arrived[r].size() && pairOf(arrived[r][aEnd]) == pairOf(arrived[r][a])) {
        aEnd++;
      }

      while (eEnd < receives[r].size() && pairOf(receives[r][eEnd]) == pairOf(receives[r][e])) {
        eEnd++;
      }

      bool arrivedTwice  = false;
      bool expectedTwice = false;

      const IntVectSet arrivedCells  = cellsOf(arrived[r], a, aEnd, arrivedTwice);
      const IntVectSet expectedCells = cellsOf(receives[r], e, eEnd, expectedTwice);

      // the cells, whatever representation each set holds them in
      IntVectSet onlyArrived  = arrivedCells;
      IntVectSet onlyExpected = expectedCells;

      onlyArrived -= expectedCells;
      onlyExpected -= arrivedCells;

      same = !arrivedTwice && !expectedTwice && onlyArrived.isEmpty() && onlyExpected.isEmpty();

      a = aEnd;
      e = eEnd;
    }

    if (!same) {
      numDisagreed++;

      pout() << "PolyhedralGeometryShop::checkCopyPlan - rank " << r << " sent " << arrived[r].size()
             << " pieces here, and " << receives[r].size() << " were expected from it, holding other cells" << endl;
    }
  }

  if (ParallelOps::sum(numDisagreed) > 0) {
    MayDay::Error("PolyhedralGeometryShop::checkCopyPlan - the pieces sent are not the ones the receivers expect");
  }

  return ParallelOps::sum(numPieces);
}

void
PolyhedralGeometryShop::testCopyPlan() const
{
  CH_TIME("PolyhedralGeometryShop::testCopyPlan");

  CH_assert(m_compGeom != nullptr);

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::testCopyPlan" << endl;
  }

  const int ghost = m_ebGhost;

  const int numLevels = m_compGeom->getNumGridLevels();

  std::vector<DisjointBoxLayout> grids;
  std::vector<ProblemDomain>     domains;

  for (int lvl = 0; lvl < numLevels; lvl++) {
    domains.push_back(m_compGeom->getDomain(lvl));
    grids.push_back(PolyhedralGeometryShop::shuffledLayout(m_compGeom->getBoxes(lvl), domains.back()));
  }

  const long long whole = this->checkCopyPlan(grids, domains, ghost);

  long long alone = 0;

  for (int lvl = 0; lvl < numLevels; lvl++) {
    alone += this->checkCopyPlan({grids[lvl]}, {domains[lvl]}, ghost);
  }

  // past the finest level: the finest boxes refined, every piece from a coarser level
  Vector<Box> finer = m_compGeom->getBoxes(numLevels - 1);

  for (int i = 0; i < finer.size(); i++) {
    finer[i].refine(2);
  }

  const ProblemDomain finerDomain = refine(domains.back(), 2);

  const long long past = this->checkCopyPlan({PolyhedralGeometryShop::shuffledLayout(finer, finerDomain)},
                                             {finerDomain},
                                             ghost);

  if (procID() == 0) {
    pout() << "PolyhedralGeometryShop::testCopyPlan - senders and receivers agree on every piece: " << whole
           << " onto the geometry's hierarchy, " << alone << " onto its levels one at a time, " << past
           << " onto a level past the finest" << endl;
  }
}

void
PolyhedralGeometryShop::exchangeBytes(const std::vector<std::vector<char>>& a_send,
                                      std::vector<char>&                    a_recv,
                                      std::vector<int>&                     a_offset,
                                      std::vector<int>&                     a_count)
{
  CH_TIME("PolyhedralGeometryShop::exchangeBytes");

  const int numRanks = numProc();
  const int myRank   = procID();

  CH_assert(static_cast<int>(a_send.size()) == numRanks);

  a_offset.assign(numRanks, 0);
  a_count.assign(numRanks, 0);

#ifdef CH_MPI
  std::vector<int> sendCounts(numRanks, 0);
  std::vector<int> sendDispl(numRanks, 0);

  long long sendTotal = 0;

  for (int r = 0; r < numRanks; r++) {
    if (r != myRank) {
      sendTotal += static_cast<long long>(a_send[r].size());
    }
  }

  if (sendTotal > std::numeric_limits<int>::max()) {
    MayDay::Abort("PolyhedralGeometryShop::exchangeBytes - outbound bytes exceed MPI's int limit");
  }

  std::vector<char> sendBuffer(sendTotal);

  long long sendAt = 0;

  for (int r = 0; r < numRanks; r++) {
    sendDispl[r] = static_cast<int>(sendAt);

    if (r != myRank && !a_send[r].empty()) {
      sendCounts[r] = static_cast<int>(a_send[r].size());

      std::memcpy(sendBuffer.data() + sendAt, a_send[r].data(), a_send[r].size());

      sendAt += static_cast<long long>(a_send[r].size());
    }
  }

  MPI_Alltoall(sendCounts.data(), 1, MPI_INT, a_count.data(), 1, MPI_INT, Chombo_MPI::comm);

  // what this rank sends itself goes straight into its place
  a_count[myRank] = static_cast<int>(a_send[myRank].size());

  long long recvTotal = 0;

  for (int r = 0; r < numRanks; r++) {
    a_offset[r] = static_cast<int>(recvTotal);

    recvTotal += a_count[r];
  }

  if (recvTotal > std::numeric_limits<int>::max()) {
    MayDay::Abort("PolyhedralGeometryShop::exchangeBytes - inbound bytes exceed MPI's int limit");
  }

  a_recv.assign(recvTotal, 0);

  std::vector<int> recvCounts = a_count;

  recvCounts[myRank] = 0;

  MPI_Alltoallv(sendBuffer.data(),
                sendCounts.data(),
                sendDispl.data(),
                MPI_BYTE,
                a_recv.data(),
                recvCounts.data(),
                a_offset.data(),
                MPI_BYTE,
                Chombo_MPI::comm);

  if (!a_send[myRank].empty()) {
    std::memcpy(a_recv.data() + a_offset[myRank], a_send[myRank].data(), a_send[myRank].size());
  }
#else
  a_recv      = a_send[myRank];
  a_count[0]  = static_cast<int>(a_recv.size());
  a_offset[0] = 0;
#endif
}

void
PolyhedralGeometryShop::copyGraphs(AMRPolyhedralEBGraph&                 a_dest,
                                   const std::vector<DisjointBoxLayout>& a_grids,
                                   const std::vector<ProblemDomain>&     a_domains,
                                   const int                             a_ghost,
                                   const std::vector<std::vector<char>>& a_taking) const
{
  CH_TIME("PolyhedralGeometryShop::copyGraphs");

  CH_assert(m_compGeom != nullptr);
  CH_assert(a_grids.size() == a_domains.size());

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::copyGraphs" << endl;
  }

  using PolyhedralEB::CutCellFaceOverrides;
  using PolyhedralEB::CutCellSurface;
  using PolyhedralEB::GraphCopyHeader;

  const int numDest  = static_cast<int>(a_grids.size());
  const int numGeo   = static_cast<int>(m_graphs.size());
  const int numRanks = numProc();

  // Only the senders plan: every piece carries its header, so a receiver needs no plan to place what arrives.
  std::vector<std::vector<GraphCopyHeader>> sends;

  this->planSends(sends, a_grids, a_domains, a_ghost, a_taking);

  std::vector<int> geometryLevels(numDest);

  for (int i = 0; i < numDest; i++) {
    geometryLevels[i] = this->destinationLevel(a_domains[i]);
  }

  const ComputationalGeometry& geometry = *m_compGeom;
  const phase::which_phase     phase    = m_phase;

  a_dest.define(a_grids,
                a_domains,
                geometryLevels,
                numGeo,
                a_ghost,
                [&geometry, phase](const Box& a_box, const ProblemDomain& a_domain) -> GeometryService::InOut {
                  return geometry.classify(a_box, a_domain, phase);
                });

  // This rank's destination boxes and graph boxes by their index in their layouts, which is how a header names them.
  std::vector<std::vector<DataIndex>> destIndex(numDest);
  std::vector<std::vector<DataIndex>> sourceIndex(numGeo);
  std::vector<std::vector<char>>      destMine(numDest);
  std::vector<std::vector<char>>      sourceMine(numGeo);

  for (int i = 0; i < numDest; i++) {
    destIndex[i].resize(a_grids[i].size());
    destMine[i].assign(a_grids[i].size(), 0);

    const DataIterator& dit  = a_grids[i].dataIterator();
    const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const int b = static_cast<int>(a_grids[i].index(din));

      destIndex[i][b] = din;
      destMine[i][b]  = 1;
    }
  }

  for (int lvl = 0; lvl < numGeo; lvl++) {
    if (m_graphs[lvl].isNull() || !m_graphs[lvl]->isDefined()) {
      continue;
    }

    const DisjointBoxLayout& layout = m_graphs[lvl]->getGrids();

    sourceIndex[lvl].resize(layout.size());
    sourceMine[lvl].assign(layout.size(), 0);

    const DataIterator& dit  = layout.dataIterator();
    const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const int s = static_cast<int>(layout.index(din));

      sourceIndex[lvl][s] = din;
      sourceMine[lvl][s]  = 1;
    }
  }

  const int surfaceSize = CutCellSurface().linearSize();

  // Pass 1: states and surfaces. Per piece, its header, then a state and a has-surface flag per cell in the order a
  // BoxIterator meets them, then the surfaces of the cells that hold one, in the same order.
  std::vector<std::vector<char>> sendBytes(numRanks);

  for (int r = 0; r < numRanks; r++) {
    std::size_t bytes = 0;

    for (GraphCopyHeader& h : sends[r]) {
      const PolyhedralEBGraph& graph = *m_graphs[h.m_sourceLevel];
      const DataIndex          din   = sourceIndex[h.m_sourceLevel][h.m_sourceBox];
      const IntVectSet&        with  = graph.getSurfaceCells()[din];

      CH_assert(sourceMine[h.m_sourceLevel][h.m_sourceBox]);

      h.m_numSurfaces = 0;

      for (BoxIterator bit(h.region()); bit.ok(); ++bit) {
        h.m_numSurfaces += with.contains(bit()) ? 1 : 0;
      }

      bytes += sizeof(GraphCopyHeader) + 2 * h.region().numPts() + h.m_numSurfaces * surfaceSize;
    }

    sendBytes[r].resize(bytes);

    char* p = sendBytes[r].data();

    for (const GraphCopyHeader& h : sends[r]) {
      const PolyhedralEBGraph&      graph    = *m_graphs[h.m_sourceLevel];
      const DataIndex               din      = sourceIndex[h.m_sourceLevel][h.m_sourceBox];
      const IntVectSet&             with     = graph.getSurfaceCells()[din];
      const BaseFab<signed char>&   states   = graph.getCellStates()[din];
      const IVSFAB<CutCellSurface>& surfaces = graph.getSurfaces()[din];

      std::memcpy(p, &h, sizeof(GraphCopyHeader));

      p += sizeof(GraphCopyHeader);

      for (BoxIterator bit(h.region()); bit.ok(); ++bit) {
        *p++ = states(bit(), 0);
        *p++ = with.contains(bit()) ? 1 : 0;
      }

      for (BoxIterator bit(h.region()); bit.ok(); ++bit) {
        if (with.contains(bit())) {
          surfaces(bit(), 0).linearOut(p);

          p += surfaceSize;
        }
      }
    }

    CH_assert(p == sendBytes[r].data() + sendBytes[r].size());
  }

  std::vector<char> recvBytes;
  std::vector<int>  recvOffset;
  std::vector<int>  recvCount;

  PolyhedralGeometryShop::exchangeBytes(sendBytes, recvBytes, recvOffset, recvCount);

  sendBytes.assign(numRanks, std::vector<char>());

  // Every piece goes into its destination box as it arrives: its states as one block, its surfaces one by one.
  std::vector<signed char> pieceStates;

  for (int r = 0; r < numRanks; r++) {
    const char* p   = recvBytes.data() + recvOffset[r];
    const char* end = p + recvCount[r];

    while (p < end) {
      GraphCopyHeader h;

      std::memcpy(&h, p, sizeof(GraphCopyHeader));

      p += sizeof(GraphCopyHeader);

      if (h.m_destLevel < 0 || h.m_destLevel >= numDest || !destMine[h.m_destLevel][h.m_destBox]) {
        MayDay::Error("PolyhedralGeometryShop::copyGraphs - a piece arrived for a box this rank does not hold");
      }

      const DataIndex din    = destIndex[h.m_destLevel][h.m_destBox];
      const Box       region = h.region();

      pieceStates.resize(region.numPts());

      std::vector<IntVect> withSurface;

      long n = 0;

      for (BoxIterator bit(region); bit.ok(); ++bit) {
        pieceStates[n++] = *p++;

        if (*p++ != 0) {
          withSurface.push_back(bit());
        }
      }

      a_dest.addPiece(h.m_destLevel, din, h.m_sourceLevel, region, pieceStates.data());

      if (static_cast<int>(withSurface.size()) != h.m_numSurfaces) {
        MayDay::Error("PolyhedralGeometryShop::copyGraphs - a piece's surfaces do not match its cells");
      }

      for (const IntVect& iv : withSurface) {
        CutCellSurface surface;

        surface.linearIn(p);

        p += surfaceSize;

        if (surface.m_role == CutCellSurface::s_invalid) {
          MayDay::Error("PolyhedralGeometryShop::copyGraphs - a cell arrived with an invalid role");
        }

        a_dest.addSurface(h.m_destLevel, din, h.m_sourceLevel, iv, surface);
      }
    }
  }

  recvBytes.clear();

  a_dest.finish();

  // Pass 2: face overrides. Per piece, its header, then the overrides of every overridden cell of it in the order a
  // BoxIterator meets them; the receiver knows which cells those are from the surfaces it now holds.
  for (int r = 0; r < numRanks; r++) {
    std::size_t bytes = 0;

    for (GraphCopyHeader& h : sends[r]) {
      const PolyhedralEBGraph&      graph     = *m_graphs[h.m_sourceLevel];
      const DataIndex               din       = sourceIndex[h.m_sourceLevel][h.m_sourceBox];
      const IntVectSet&             with      = graph.getSurfaceCells()[din];
      const IVSFAB<CutCellSurface>& surfaces  = graph.getSurfaces()[din];
      const CutCellFaceOverrides&   overrides = graph.getFaceOverrides()[din];

      // counted wide, so that a piece too large for the header's int stops the run instead of wrapping
      long long pieceBytes = 0;

      for (BoxIterator bit(h.region()); bit.ok(); ++bit) {
        if (!with.contains(bit()) || surfaces(bit(), 0).m_role != CutCellSurface::s_overridden) {
          continue;
        }

        const int entry = overrides.find(bit());

        if (entry < 0) {
          MayDay::Error("PolyhedralGeometryShop::copyGraphs - an overridden cell has no face overrides");
        }

        pieceBytes += overrides.linearSize(entry);
      }

      if (pieceBytes > std::numeric_limits<int>::max()) {
        MayDay::Abort("PolyhedralGeometryShop::copyGraphs - a piece's face overrides exceed the header's int limit");
      }

      h.m_overrideBytes = static_cast<int>(pieceBytes);

      bytes += sizeof(GraphCopyHeader) + h.m_overrideBytes;
    }

    sendBytes[r].resize(bytes);

    char* p = sendBytes[r].data();

    for (const GraphCopyHeader& h : sends[r]) {
      const PolyhedralEBGraph&      graph     = *m_graphs[h.m_sourceLevel];
      const DataIndex               din       = sourceIndex[h.m_sourceLevel][h.m_sourceBox];
      const IntVectSet&             with      = graph.getSurfaceCells()[din];
      const IVSFAB<CutCellSurface>& surfaces  = graph.getSurfaces()[din];
      const CutCellFaceOverrides&   overrides = graph.getFaceOverrides()[din];

      std::memcpy(p, &h, sizeof(GraphCopyHeader));

      p += sizeof(GraphCopyHeader);

      for (BoxIterator bit(h.region()); bit.ok(); ++bit) {
        if (!with.contains(bit()) || surfaces(bit(), 0).m_role != CutCellSurface::s_overridden) {
          continue;
        }

        const int entry = overrides.find(bit());

        overrides.linearOut(p, entry);

        p += overrides.linearSize(entry);
      }
    }

    CH_assert(p == sendBytes[r].data() + sendBytes[r].size());
  }

  PolyhedralGeometryShop::exchangeBytes(sendBytes, recvBytes, recvOffset, recvCount);

  sendBytes.clear();

  // Each box's overrides arrive a piece at a time, and are kept in cell order, so they are gathered first.
  std::vector<std::vector<std::vector<std::vector<std::pair<IntVect, const char*>>>>> slices(numDest);

  for (int i = 0; i < numDest; i++) {
    slices[i].resize(numGeo);

    for (int lvl = 0; lvl < numGeo; lvl++) {
      slices[i][lvl].resize(a_grids[i].size());
    }
  }

  for (int r = 0; r < numRanks; r++) {
    const char* p   = recvBytes.data() + recvOffset[r];
    const char* end = p + recvCount[r];

    while (p < end) {
      GraphCopyHeader h;

      std::memcpy(&h, p, sizeof(GraphCopyHeader));

      p += sizeof(GraphCopyHeader);

      const DataIndex din = destIndex[h.m_destLevel][h.m_destBox];

      const char* start = p;

      CutCellFaceOverrides reader;

      for (BoxIterator bit(h.region()); bit.ok(); ++bit) {
        const CutCellSurface* surface = a_dest.getSourceSurface(h.m_destLevel, din, h.m_sourceLevel, bit());

        if (surface == nullptr || surface->m_role != CutCellSurface::s_overridden) {
          continue;
        }

        slices[h.m_destLevel][h.m_sourceLevel][h.m_destBox].push_back(std::make_pair(bit(), p));

        // the slice's length is only known by reading it
        reader.clear();

        p += reader.linearIn(p, bit());
      }

      if (p - start != h.m_overrideBytes) {
        MayDay::Error("PolyhedralGeometryShop::copyGraphs - a piece's face overrides do not match its cells");
      }
    }
  }

  for (int i = 0; i < numDest; i++) {
    for (int lvl = 0; lvl < numGeo; lvl++) {
      const DataIterator& dit  = a_grids[i].dataIterator();
      const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        auto& list = slices[i][lvl][a_grids[i].index(din)];

        CutCellFaceOverrides& overrides = a_dest.getFaceOverrides(i, din, lvl);

        std::sort(
          list.begin(),
          list.end(),
          [](const std::pair<IntVect, const char*>& a_first, const std::pair<IntVect, const char*>& a_second) -> bool {
            return CutCellFaceOverrides::precedes(a_first.first, a_second.first);
          });

        overrides.clear();

        for (const auto& entry : list) {
          overrides.linearIn(entry.second, entry.first);
        }
      }
    }
  }
}

void
PolyhedralGeometryShop::testCopyRoundTrip() const
{
  CH_TIME("PolyhedralGeometryShop::testCopyRoundTrip");

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::testCopyRoundTrip" << endl;
  }

  using PolyhedralEB::CutCellFaceOverrides;
  using PolyhedralEB::CutCellSurface;

  const int ghost = m_ebGhost;

  long long numCompared = 0;
  long long numDiffered = 0;
  int       numReported = 0;

  for (int lvl = 0; lvl < static_cast<int>(m_graphs.size()); lvl++) {
    if (m_graphs[lvl].isNull() || !m_graphs[lvl]->isDefined()) {
      continue;
    }

    const PolyhedralEBGraph& graph = *m_graphs[lvl];
    const DisjointBoxLayout& grids = graph.getGrids();

    AMRPolyhedralEBGraph dest;

    this->copyGraphs(dest, {grids}, {graph.getDomain()}, ghost, std::vector<std::vector<char>>(1));

    const DataIterator& dit  = grids.dataIterator();
    const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : numCompared, numDiffered)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box box = grids[din];

      const BaseFab<signed char>&   states    = graph.getCellStates()[din];
      const BaseFab<signed char>&   refined   = graph.getRefinedMask()[din];
      const IntVectSet&             with      = graph.getSurfaceCells()[din];
      const IVSFAB<CutCellSurface>& surfaces  = graph.getSurfaces()[din];
      const CutCellFaceOverrides&   overrides = graph.getFaceOverrides()[din];

      const CutCellFaceOverrides& copiedOverrides = dest.getFaceOverrides(0, din, lvl);

      std::vector<char> mine;
      std::vector<char> theirs;

      for (BoxIterator bit(box); bit.ok(); ++bit) {
        const IntVect iv = bit();

        // a cell the finer level owns arrives from there
        if (refined(iv, 0) != 0) {
          continue;
        }

        numCompared++;

        bool same = dest.getSourceState(0, din, lvl, iv) == states(iv, 0);

        const bool            hasSurface = with.contains(iv);
        const CutCellSurface* copied     = dest.getSourceSurface(0, din, lvl, iv);

        same = same && ((copied != nullptr) == hasSurface);

        if (same && hasSurface) {
          const CutCellSurface& a = surfaces(iv, 0);
          const CutCellSurface& b = *copied;

          mine.resize(a.linearSize());
          theirs.resize(b.linearSize());

          a.linearOut(mine.data());
          b.linearOut(theirs.data());

          same = (mine == theirs);
        }

        const int entry       = overrides.find(iv);
        const int copiedEntry = copiedOverrides.find(iv);

        same = same && ((entry < 0) == (copiedEntry < 0));

        if (same && entry >= 0) {
          mine.resize(overrides.linearSize(entry));
          theirs.resize(copiedOverrides.linearSize(copiedEntry));

          overrides.linearOut(mine.data(), entry);
          copiedOverrides.linearOut(theirs.data(), copiedEntry);

          same = (mine == theirs);
        }

        if (!same) {
#pragma omp critical(PolyhedralGeometryShop_report)
          {
            if (numReported < 10) {
              pout() << "PolyhedralGeometryShop::testCopyRoundTrip - level " << lvl << " cell " << iv
                     << " did not arrive as the graph holds it" << endl;

              numReported++;
            }
          }

          numDiffered++;
        }
      }
    }
  }

  if (ParallelOps::sum(numDiffered) > 0) {
    MayDay::Error("PolyhedralGeometryShop::testCopyRoundTrip - a copied cell differs from the graph's");
  }

  const long long totalCompared = ParallelOps::sum(numCompared);

  if (procID() == 0) {
    pout() << "PolyhedralGeometryShop::testCopyRoundTrip - " << totalCompared
           << " owned cells arrived as the graphs hold them, face overrides included" << endl;
  }
}

bool
PolyhedralGeometryShop::sourceBody(PolyhedralEB::CutCellBody&  a_body,
                                   const AMRPolyhedralEBGraph& a_graph,
                                   const int                   a_level,
                                   const DataIndex&            a_dit,
                                   const int                   a_sourceLevel,
                                   const IntVect&              a_cell)
{
  if (a_graph.getSourceState(a_level, a_dit, a_sourceLevel, a_cell) != PolyhedralEBGraph::s_cut) {
    return false;
  }

  const PolyhedralEB::CutCellSurface* surface = a_graph.getSourceSurface(a_level, a_dit, a_sourceLevel, a_cell);

  if (surface == nullptr || !a_body.define(*surface, a_graph.getFaceOverrides(a_level, a_dit, a_sourceLevel), a_cell)) {
    MayDay::Error("PolyhedralGeometryShop::sourceBody - a cut cell's body could not be built");
  }

  return true;
}

void
PolyhedralGeometryShop::destinationBodies(std::vector<PolyhedralEB::CutCellBody>& a_bodies,
                                          long long&                              a_numSplit,
                                          const AMRPolyhedralEBGraph&             a_graph,
                                          const int                               a_level,
                                          const DataIndex&                        a_dit,
                                          const IntVect&                          a_cell)
{
  using PolyhedralEB::CutCellBody;
  using PolyhedralEB::CutCellDescription;

  a_bodies.clear();

  const int geometryLevel = a_graph.getGeometryLevel(a_level);

  // what a consumer is handed for the cell, built as a consumer builds it
  std::vector<CutCellDescription> cells;

  a_graph.getCutCells(cells, a_level, a_dit, a_cell);

  CutCellBody body;
  CutCellBody children[1 << SpaceDim];

  for (const CutCellDescription& cell : cells) {
    if (!body.define(cell.m_surface, cell.m_overrides, cell.m_cell)) {
      MayDay::Error("PolyhedralGeometryShop::destinationBodies - a cut cell's body could not be built");
    }

    // a coarser cell is cut down a level at a time, keeping the child on the way to this cell
    IntVect parent = cell.m_cell;

    for (int k = cell.m_level + 1; k <= geometryLevel; k++) {
      const IntVect child = coarsen(a_cell, 1 << (geometryLevel - k));

      int which = 0;

      for (int d = 0; d < SpaceDim; d++) {
        which |= (child[d] - 2 * parent[d]) << d;
      }

      if (!body.subdivide(children)) {
        a_numSplit++;
      }

      body   = children[which];
      parent = child;
    }

    a_bodies.push_back(body);
  }
}

void
PolyhedralGeometryShop::testCopyBodies() const
{
  CH_TIME("PolyhedralGeometryShop::testCopyBodies");

  CH_assert(m_compGeom != nullptr);

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::testCopyBodies" << endl;
  }

  using PolyhedralEB::CutCellBody;

  const int ghost = m_ebGhost;

  const auto globalSum = [](const std::uint64_t a_value) -> std::uint64_t {
    std::uint64_t sum = a_value;

#ifdef CH_MPI
    MPI_Allreduce(&a_value, &sum, 1, MPI_UINT64_T, MPI_SUM, Chombo_MPI::comm);
#endif

    return sum;
  };

  // Every cut cell every level owns, as the graph builds it: its level, the cell, and the body's hash.
  std::vector<int>           sourceLevels;
  std::vector<IntVect>       sourceCells;
  std::vector<std::uint64_t> sourceHashes;

  for (int lvl = 0; lvl < static_cast<int>(m_graphs.size()); lvl++) {
    if (m_graphs[lvl].isNull() || !m_graphs[lvl]->isDefined()) {
      continue;
    }

    const PolyhedralEBGraph& graph = *m_graphs[lvl];
    const DisjointBoxLayout& grids = graph.getGrids();

    const DataIterator& dit  = grids.dataIterator();
    const int           nbox = dit.size();

    // The cells are only ever summed over, so the boxes may append them in any order.
#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const BaseFab<signed char>& states   = graph.getCellStates()[din];
      const BaseFab<signed char>& refined  = graph.getRefinedMask()[din];
      const auto&                 surfaces = graph.getSurfaces()[din];

      std::vector<IntVect>       boxCells;
      std::vector<std::uint64_t> boxHashes;

      for (BoxIterator bit(grids[din]); bit.ok(); ++bit) {
        if (refined(bit(), 0) != 0 || states(bit(), 0) != PolyhedralEBGraph::s_cut) {
          continue;
        }

        CutCellBody body;

        PolyhedralGeometryShop::defineBody(body, surfaces, graph.getFaceOverrides()[din], bit());

        boxCells.push_back(bit());
        boxHashes.push_back(body.fingerprint());
      }

#pragma omp critical(PolyhedralGeometryShop_testCopyBodies)
      {
        sourceLevels.insert(sourceLevels.end(), boxCells.size(), lvl);
        sourceCells.insert(sourceCells.end(), boxCells.begin(), boxCells.end());
        sourceHashes.insert(sourceHashes.end(), boxHashes.begin(), boxHashes.end());
      }
    }
  }

  // What the geometry's own hierarchy fills its index space with, which the same hierarchy cut into octants must fill
  // its own with too.
  std::uint64_t hierarchyMoments = 0;

  // Every owned cell, as each destination rebuilds it, counted once.
  const auto check = [&](const std::string&                    a_what,
                         const std::vector<DisjointBoxLayout>& a_grids,
                         const std::vector<ProblemDomain>&     a_domains) {
    AMRPolyhedralEBGraph dest;

    // The copy and everything rebuilt from it are made with the shop's implicit function replaced by one that stops the
    // run when evaluated: a test-only swap, which is why it reaches past the constness of the test.
    const BaseIF* const saved = m_baseIF;
    const AbortingIF    guard;

    const_cast<PolyhedralGeometryShop*>(this)->m_baseIF = &guard;

    this->copyGraphs(dest, a_grids, a_domains, ghost, std::vector<std::vector<char>>(a_grids.size()));

    const int numDest = static_cast<int>(a_grids.size());

    std::vector<int> destLevels(numDest);

    for (int i = 0; i < numDest; i++) {
      destLevels[i] = dest.getGeometryLevel(i);
    }

    // What the destination should hold: every owned cell whose destination cell -- the one it lies in, from a finer
    // level, or the one at its low corner, from a coarser one -- is a valid cell of some destination level. A
    // destination need not cover the domain.
    std::uint64_t sourceHash  = 0;
    long long     sourceCount = 0;

    for (std::size_t n = 0; n < sourceCells.size(); n++) {
      for (int i = 0; i < numDest; i++) {
        const int lvl = sourceLevels[n];

        IntVect destCell = sourceCells[n];

        if (lvl > destLevels[i]) {
          destCell = coarsen(destCell, 1 << (lvl - destLevels[i]));
        }
        else if (lvl < destLevels[i]) {
          destCell *= (1 << (destLevels[i] - lvl));
        }

        Vector<int> hits;

        a_grids[i].intersecting(Box(destCell, destCell), hits);

        if (hits.size() == 0) {
          continue;
        }

        if (i + 1 < numDest) {
          const int ratio = 1 << (destLevels[i + 1] - destLevels[i]);

          a_grids[i + 1].intersecting(refine(Box(destCell, destCell), ratio), hits);

          if (hits.size() > 0) {
            continue;
          }
        }

        sourceHash += sourceHashes[n];
        sourceCount++;
      }
    }

    sourceHash  = globalSum(sourceHash);
    sourceCount = ParallelOps::sum(sourceCount);

    std::uint64_t hash     = 0;
    long long     count    = 0;
    long long     numSplit = 0;

    for (int i = 0; i < numDest; i++) {
      const int geometryLevel = dest.getGeometryLevel(i);
      const int ratio         = (i + 1 < numDest) ? (1 << (dest.getGeometryLevel(i + 1) - geometryLevel)) : 1;

      const Vector<Box> finerBoxes = (i + 1 < numDest) ? a_grids[i + 1].boxArray() : Vector<Box>();

      const DataIterator& dit  = a_grids[i].dataIterator();
      const int           nbox = dit.size();

#pragma omp parallel
      {
        CutCellBody              body;
        std::vector<CutCellBody> bodies;

        std::vector<PolyhedralEB::CutCellDescription> described;

#pragma omp for schedule(runtime) reduction(+ : hash, count, numSplit)
        for (int mybox = 0; mybox < nbox; mybox++) {
          const DataIndex& din = dit[mybox];

          IntVectSet valid;

          PolyhedralGeometryShop::validRegion(valid,
                                              a_grids[i][din],
                                              a_domains[i],
                                              (i + 1 < numDest) ? &a_grids[i + 1] : nullptr,
                                              (i + 1 < numDest) ? &finerBoxes : nullptr,
                                              ratio,
                                              0);

          // Walked from the cut cells each level brought, which are few, rather than from the destination cells, which
          // on a coarse destination stand over millions of finer cells. Each is counted at its destination cell: the
          // one it lies in from a finer level or its own level, the one at its low corner from a coarser one.
          std::vector<std::tuple<IntVect, int, IntVect, std::uint64_t>> toCheck;

          for (int lvl = 0; lvl < dest.getNumSourceLevels(); lvl++) {
            for (const IntVect& cell : dest.getSurfaceCells(i, din, lvl)) {
              if (dest.getSourceState(i, din, lvl, cell) != PolyhedralEBGraph::s_cut) {
                continue;
              }

              IntVect destCell = cell;

              if (lvl > geometryLevel) {
                destCell = coarsen(cell, 1 << (lvl - geometryLevel));
              }
              else if (lvl < geometryLevel) {
                destCell = cell * (1 << (geometryLevel - lvl));
              }

              if (!valid.contains(destCell)) {
                continue;
              }

              PolyhedralGeometryShop::sourceBody(body, dest, i, din, lvl, cell);

              hash += body.fingerprint();
              count++;

              // what a consumer asking the destination cell is handed must include this cell, built the same
              toCheck.emplace_back(destCell, lvl, cell, body.fingerprint());

              // A coarser cut cell is subdivided down to the destination level once, every generation whole, which is
              // where a child in more than one piece shows; destinationBodies is asked for the child at its low corner.
              if (lvl < geometryLevel) {
                std::vector<CutCellBody> generation(1, body);
                std::vector<CutCellBody> next;

                CutCellBody children[1 << SpaceDim];

                for (int k = lvl; k < geometryLevel; k++) {
                  next.clear();

                  for (const CutCellBody& parent : generation) {
                    if (!parent.subdivide(children)) {
                      numSplit++;
                    }

                    next.insert(next.end(), children, children + (1 << SpaceDim));
                  }

                  generation.swap(next);
                }

                long long ignored = 0;

                PolyhedralGeometryShop::destinationBodies(bodies, ignored, dest, i, din, destCell);

                if (bodies.empty() || !bodies.back().identical(generation[0])) {
                  MayDay::Error(
                    "PolyhedralGeometryShop::testCopyBodies - a subdivided child differs from its ancestor's");
                }
              }
            }
          }

          // Asked once per destination cell, as a consumer asks: every cell counted there must be among what the cell
          // hands out, and build the body it was counted with.
          std::sort(toCheck.begin(), toCheck.end(), [](const auto& a_first, const auto& a_second) -> bool {
            return PolyhedralEB::CutCellFaceOverrides::precedes(std::get<0>(a_first), std::get<0>(a_second));
          });

          for (std::size_t n = 0; n < toCheck.size(); n++) {
            const IntVect& destCell = std::get<0>(toCheck[n]);

            if (n == 0 || std::get<0>(toCheck[n - 1]) != destCell) {
              dest.getCutCells(described, i, din, destCell);
            }

            bool found = false;

            for (const PolyhedralEB::CutCellDescription& d : described) {
              if (d.m_level == std::get<1>(toCheck[n]) && d.m_cell == std::get<2>(toCheck[n])) {
                CutCellBody rebuilt;

                found = rebuilt.define(d.m_surface, d.m_overrides, d.m_cell) &&
                        rebuilt.fingerprint() == std::get<3>(toCheck[n]);
              }
            }

            if (!found) {
              MayDay::Error("PolyhedralGeometryShop::testCopyBodies - getCutCells does not hand out a copied cell");
            }
          }
        }
      }
    }

    hash     = globalSum(hash);
    count    = ParallelOps::sum(count);
    numSplit = ParallelOps::sum(numSplit);

    if (hash != sourceHash || count != sourceCount) {
      if (procID() == 0) {
        pout() << "PolyhedralGeometryShop::testCopyBodies - onto " << a_what << ": " << count << " bodies arrived of "
               << sourceCount << ", and their hash is " << hash << " against " << sourceHash << endl;
      }

      MayDay::Error("PolyhedralGeometryShop::testCopyBodies - the bodies changed in the copy");
    }

    // Faces between cells owned by different levels: a subdivided child beside a cell of the destination's own level
    // or a finer one, say. The two sides must read the same aperture on the face they share, up to the rounding in
    // which the subdivision and the restriction reach the same polygon by different arithmetic.
    const int numSource = dest.getNumSourceLevels();

    const auto ownerOf = [&](const int a_dest, const DataIndex& a_din, const IntVect& a_cell) -> int {
      const int destLevel = dest.getGeometryLevel(a_dest);

      constexpr int unowned = AMRPolyhedralEBGraph::s_unowned;

      for (int lvl = 0; lvl < numSource; lvl++) {
        if (dest.getPieces(a_dest, a_din, lvl).empty()) {
          continue;
        }

        if (lvl == destLevel) {
          if (dest.getSourceState(a_dest, a_din, lvl, a_cell) != unowned) {
            return lvl;
          }
        }
        else if (lvl < destLevel) {
          const IntVect ancestor = coarsen(a_cell, 1 << (destLevel - lvl));

          if (dest.getSourceState(a_dest, a_din, lvl, ancestor) != unowned) {
            return lvl;
          }
        }
        else {
          // owned by a finer level only where every cell under it is; a cell split among levels is left out
          const Box children = refine(Box(a_cell, a_cell), 1 << (lvl - destLevel));

          bool all = true;

          for (BoxIterator bit(children); bit.ok() && all; ++bit) {
            all = dest.getSourceState(a_dest, a_din, lvl, bit()) != unowned;
          }

          if (all) {
            return lvl;
          }
        }
      }

      return -1;
    };

    Real      maxSeam     = 0.0;
    long long numSeams    = 0;
    long long numCutSeams = 0;

    for (int i = 0; i < numDest; i++) {
      const int ratio = (i + 1 < numDest) ? (1 << (dest.getGeometryLevel(i + 1) - dest.getGeometryLevel(i))) : 1;

      const Vector<Box> finerBoxes = (i + 1 < numDest) ? a_grids[i + 1].boxArray() : Vector<Box>();

      const DataIterator& dit  = a_grids[i].dataIterator();
      const int           nbox = dit.size();

#pragma omp parallel
      {
        CutCellBody              body;
        std::vector<CutCellBody> bodies;

        const auto aperture = [&](const int        a_dest,
                                  const DataIndex& a_din,
                                  const IntVect&   a_cell,
                                  const int        a_owner,
                                  const int        a_dir,
                                  const int        a_side) -> Real {
          const int            destLevel = dest.getGeometryLevel(a_dest);
          const Side::LoHiSide side      = (a_side == 0) ? Side::Lo : Side::Hi;

          const auto own = [&](const IntVect& a_sourceCell) -> Real {
            const int state = dest.getSourceState(a_dest, a_din, a_owner, a_sourceCell);

            if (state == PolyhedralEBGraph::s_regular) {
              return 1.0;
            }
            if (state == PolyhedralEBGraph::s_covered) {
              return 0.0;
            }

            PolyhedralGeometryShop::sourceBody(body, dest, a_dest, a_din, a_owner, a_sourceCell);

            return body.areaFraction(a_dir, side);
          };

          if (a_owner == destLevel) {
            return own(a_cell);
          }

          if (a_owner < destLevel) {
            const IntVect ancestor = coarsen(a_cell, 1 << (destLevel - a_owner));
            const int     state    = dest.getSourceState(a_dest, a_din, a_owner, ancestor);

            if (state != PolyhedralEBGraph::s_cut) {
              return (state == PolyhedralEBGraph::s_regular) ? 1.0 : 0.0;
            }

            long long ignored = 0;

            PolyhedralGeometryShop::destinationBodies(bodies, ignored, dest, a_dest, a_din, a_cell);

            CH_assert(bodies.size() == 1);

            return bodies[0].areaFraction(a_dir, side);
          }

          // the finer cells in the face's layer, their apertures on it averaged
          const int r = 1 << (a_owner - destLevel);

          Box layer = refine(Box(a_cell, a_cell), r);

          layer.setSmall(a_dir, a_cell[a_dir] * r + ((a_side == 0) ? 0 : r - 1));
          layer.setBig(a_dir, a_cell[a_dir] * r + ((a_side == 0) ? 0 : r - 1));

          Real sum = 0.0;

          for (BoxIterator bit(layer); bit.ok(); ++bit) {
            sum += own(bit());
          }

          return sum / static_cast<Real>(layer.numPts());
        };

#pragma omp for schedule(runtime) reduction(max : maxSeam) reduction(+ : numSeams, numCutSeams)
        for (int mybox = 0; mybox < nbox; mybox++) {
          const DataIndex& din = dit[mybox];

          IntVectSet valid;

          PolyhedralGeometryShop::validRegion(valid,
                                              a_grids[i][din],
                                              a_domains[i],
                                              (i + 1 < numDest) ? &a_grids[i + 1] : nullptr,
                                              (i + 1 < numDest) ? &finerBoxes : nullptr,
                                              ratio,
                                              0);

          for (IVSIterator ivsit(valid); ivsit.ok(); ++ivsit) {
            const IntVect iv    = ivsit();
            const int     owner = ownerOf(i, din, iv);

            if (owner < 0) {
              continue;
            }

            for (int dir = 0; dir < SpaceDim; dir++) {
              const IntVect other      = iv + BASISV(dir);
              const int     otherOwner = a_domains[i].contains(other) ? ownerOf(i, din, other) : -1;

              if (otherOwner < 0 || otherOwner == owner) {
                continue;
              }

              const Real mine   = aperture(i, din, iv, owner, dir, 1);
              const Real theirs = aperture(i, din, other, otherOwner, dir, 0);

              maxSeam = std::max(maxSeam, std::abs(mine - theirs));

              numSeams++;

              // a face a cut cell bounds, on either side, rather than one both sides call open or closed
              if ((mine > 0.0 && mine < 1.0) || (theirs > 0.0 && theirs < 1.0)) {
                numCutSeams++;
              }
            }
          }
        }
      }
    }

    // The index-space data each box fills from the copy: its flags as the graph has them, each node the one its body
    // gives, and over the valid cells a hash that does not depend on how the hierarchy is cut into boxes.
    const auto hashNode = [](const int a_level, const IrregNode& a_node) -> std::uint64_t {
      std::uint64_t hash = 1469598103934665603ULL;

      const auto mix = [&hash](const void* a_data, const std::size_t a_bytes) -> void {
        const unsigned char* bytes = static_cast<const unsigned char*>(a_data);

        for (std::size_t b = 0; b < a_bytes; b++) {
          hash = (hash ^ bytes[b]) * 1099511628211ULL;
        }
      };

      mix(&a_level, sizeof(a_level));
      mix(&a_node.m_cell, sizeof(a_node.m_cell));
      mix(&a_node.m_volFrac, sizeof(a_node.m_volFrac));
      mix(&a_node.m_volCentroid, sizeof(a_node.m_volCentroid));
      mix(&a_node.m_bndryCentroid, sizeof(a_node.m_bndryCentroid));

      for (int face = 0; face < 2 * SpaceDim; face++) {
        for (int k = 0; k < a_node.m_arc[face].size(); k++) {
          mix(&a_node.m_arc[face][k], sizeof(int));
          mix(&a_node.m_areaFrac[face][k], sizeof(Real));
          mix(&a_node.m_faceCentroid[face][k], sizeof(RealVect));
        }
      }

      return hash;
    };

    const auto sameNode = [](const IrregNode& a_one, const IrregNode& a_other) -> bool {
      bool same = a_one.m_cell == a_other.m_cell && a_one.m_volFrac == a_other.m_volFrac &&
                  a_one.m_volCentroid == a_other.m_volCentroid && a_one.m_bndryCentroid == a_other.m_bndryCentroid;

      for (int face = 0; face < 2 * SpaceDim && same; face++) {
        same = a_one.m_arc[face].constStdVector() == a_other.m_arc[face].constStdVector() &&
               a_one.m_areaFrac[face].constStdVector() == a_other.m_areaFrac[face].constStdVector() &&
               a_one.m_faceCentroid[face].constStdVector() == a_other.m_faceCentroid[face].constStdVector();
      }

      return same;
    };

    std::uint64_t momentHash    = 0;
    long long     numNodes      = 0;
    long long     numCollapsed  = 0;
    long long     numFiner      = 0;
    long long     numWrongFlags = 0;
    long long     numWrongNodes = 0;

    for (int i = 0; i < numDest; i++) {
      const int ratio = (i + 1 < numDest) ? (1 << (dest.getGeometryLevel(i + 1) - dest.getGeometryLevel(i))) : 1;

      const Vector<Box> finerBoxes = (i + 1 < numDest) ? a_grids[i + 1].boxArray() : Vector<Box>();

      const DataIterator& dit  = a_grids[i].dataIterator();
      const int           nbox = dit.size();

#pragma omp parallel
      {
        std::vector<CutCellBody> bodies;
        std::vector<CutCellBody> otherBodies;

        std::vector<PolyhedralEB::CutCellDescription> described;

#pragma omp for schedule(runtime) \
  reduction(+ : momentHash, numNodes, numCollapsed, numFiner, numWrongFlags, numWrongNodes)
        for (int mybox = 0; mybox < nbox; mybox++) {
          const DataIndex& din = dit[mybox];

          BaseFab<int>      flags;
          Vector<IrregNode> nodes;

          BaseFab<bool> all(grow(dest.getGrids(i)[din], dest.getGhost()) & dest.getDomain(i).domainBox(), 1);

          all.setVal(true);

          dest.fillNodes(flags,
                         nodes,
                         numCollapsed,
                         numFiner,
                         i,
                         din,
                         all,
                         true,
                         this->levelDx(dest.getDomain(i)),
                         m_probLo);

          for (BoxIterator bit(flags.box()); bit.ok(); ++bit) {
            const int state = dest.getState(i, din, bit());

            const bool wrong = (state == PolyhedralEBGraph::s_regular && flags(bit(), 0) != 1) ||
                               (state == PolyhedralEBGraph::s_covered && flags(bit(), 0) != -1);

            numWrongFlags += wrong ? 1 : 0;
          }

          IntVectSet valid;

          PolyhedralGeometryShop::validRegion(valid,
                                              a_grids[i][din],
                                              a_domains[i],
                                              (i + 1 < numDest) ? &a_grids[i + 1] : nullptr,
                                              (i + 1 < numDest) ? &finerBoxes : nullptr,
                                              ratio,
                                              0);

          for (int n = 0; n < nodes.size(); n++) {
            const IrregNode& node = nodes[n];

            long long ignored = 0;

            PolyhedralGeometryShop::destinationBodies(bodies, ignored, dest, i, din, node.m_cell);

            IrregNode expected;

            const bool built = bodies.size() == 1;

            if (built) {
              bodies.front()
                .fillNode(expected, flags, node.m_cell, a_domains[i], this->levelDx(a_domains[i]), m_probLo);
            }

            // whether the node's cell is owned at its level, rather than cut from an ancestor
            dest.getCutCells(described, i, din, node.m_cell);

            const bool mineOwned = described.size() == 1 && described.front().m_level == dest.getGeometryLevel(i);

            // A face beside a regular cell is open over all of it. One shared with a cut cell is the owned cell's where
            // the other is cut from an ancestor, and the low cell's where both are alike.
            for (int dir = 0; dir < SpaceDim && built; dir++) {
              for (SideIterator sit; sit.ok(); ++sit) {
                const IntVect across = node.m_cell + sign(sit()) * BASISV(dir);
                const int     index  = IrregNode::index(dir, sit());

                if (!flags.box().contains(across)) {
                  continue;
                }

                if (flags(across, 0) > 0) {
                  expected.m_arc[index]          = Vector<int>(1, 0);
                  expected.m_areaFrac[index]     = Vector<Real>(1, 1.0);
                  expected.m_faceCentroid[index] = Vector<RealVect>(1, RealVect::Zero);

                  continue;
                }

                if (flags(across, 0) != 0) {
                  continue;
                }

                // a cell covered by finer geometry stands for the finer bodies it holds; the face stays the node's own
                dest.getCutCells(described, i, din, across);

                if (described.size() != 1 || described.front().m_level > dest.getGeometryLevel(i)) {
                  continue;
                }

                const bool otherOwned = described.front().m_level == dest.getGeometryLevel(i);
                const bool fromOther  = (mineOwned == otherOwned) ? (sit() == Side::Lo) : otherOwned;

                if (!fromOther) {
                  continue;
                }

                PolyhedralGeometryShop::destinationBodies(otherBodies, ignored, dest, i, din, across);

                const PolyhedralEB::CutCellBody& otherBody = otherBodies.front();
                const Side::LoHiSide             otherSide = flip(sit());

                if (otherBody.areaFraction(dir, otherSide) > 0.0) {
                  Real     aperture;
                  RealVect centroid;

                  otherBody.nodeFace(aperture, centroid, dir, otherSide, across, this->levelDx(a_domains[i]), m_probLo);

                  expected.m_arc[index]          = Vector<int>(1, 0);
                  expected.m_areaFrac[index]     = Vector<Real>(1, aperture);
                  expected.m_faceCentroid[index] = Vector<RealVect>(1, centroid);
                }
                else {
                  expected.m_arc[index].resize(0);
                  expected.m_areaFrac[index].resize(0);
                  expected.m_faceCentroid[index].resize(0);
                }
              }
            }

            if (!built || !sameNode(node, expected)) {
              numWrongNodes++;
            }

            if (valid.contains(node.m_cell)) {
              momentHash += hashNode(dest.getGeometryLevel(i), node);
              numNodes++;
            }
          }
        }
      }
    }

    momentHash    = globalSum(momentHash);
    numNodes      = ParallelOps::sum(numNodes);
    numCollapsed  = ParallelOps::sum(numCollapsed);
    numFiner      = ParallelOps::sum(numFiner);
    numWrongFlags = ParallelOps::sum(numWrongFlags);
    numWrongNodes = ParallelOps::sum(numWrongNodes);

    if (numWrongFlags > 0 || numWrongNodes > 0) {
      if (procID() == 0) {
        pout() << "PolyhedralGeometryShop::testCopyBodies - onto " << a_what << ": " << numWrongFlags
               << " cells flagged otherwise than the graph says, " << numWrongNodes
               << " nodes differing from their bodies" << endl;
      }

      MayDay::Error("PolyhedralGeometryShop::testCopyBodies - the index-space data differs from the copied graph");
    }

    if (a_what == "the geometry's hierarchy") {
      hierarchyMoments = momentHash;
    }
    else if (a_what == "the geometry's hierarchy in octants" && momentHash != hierarchyMoments) {
      MayDay::Error("PolyhedralGeometryShop::testCopyBodies - cutting the boxes into octants changed the moments");
    }

    if (procID() == 0) {
      pout() << "PolyhedralGeometryShop::testCopyBodies - onto " << a_what << ": " << numNodes
             << " nodes filled from the copy as their bodies give them, " << numCollapsed
             << " of the children in more than one piece kept as one, " << numFiner
             << " cut cells a finer level owns left for coarsening" << endl;
    }

    const_cast<PolyhedralGeometryShop*>(this)->m_baseIF = saved;

    maxSeam     = ParallelOps::max(maxSeam);
    numSeams    = ParallelOps::sum(numSeams);
    numCutSeams = ParallelOps::sum(numCutSeams);

    if (maxSeam > 1.0E-10) {
      if (procID() == 0) {
        pout() << "PolyhedralGeometryShop::testCopyBodies - onto " << a_what << ": the two sides of a face between "
               << "levels differ by " << maxSeam << endl;
      }

      MayDay::Error("PolyhedralGeometryShop::testCopyBodies - two levels disagree about a face they share");
    }

    if (procID() == 0) {
      pout() << "PolyhedralGeometryShop::testCopyBodies - onto " << a_what << ": all " << count
             << " bodies arrived bit for bit; " << numSplit << " subdivisions left a child in more than one piece; "
             << numSeams << " faces between levels, " << numCutSeams << " of them partly open, agree to " << maxSeam
             << endl;
    }
  };

  const int numLevels = m_compGeom->getNumGridLevels();

  std::vector<DisjointBoxLayout> grids;
  std::vector<ProblemDomain>     domains;

  for (int lvl = 0; lvl < numLevels; lvl++) {
    domains.push_back(m_compGeom->getDomain(lvl));
    grids.push_back(PolyhedralGeometryShop::shuffledLayout(m_compGeom->getBoxes(lvl), domains.back()));
  }

  check("the geometry's hierarchy", grids, domains);

  // the same hierarchy with every box split into octants, which must make no difference to any body
  std::vector<DisjointBoxLayout> octants;

  for (int lvl = 0; lvl < numLevels; lvl++) {
    const Vector<Box>& boxes = m_compGeom->getBoxes(lvl);

    Vector<Box> pieces;

    for (int i = 0; i < boxes.size(); i++) {
      Vector<Box> children;

      domainSplit(boxes[i], children, std::max(1, boxes[i].shortside() / 2), 1);

      pieces.append(children);
    }

    octants.push_back(PolyhedralGeometryShop::shuffledLayout(pieces, domains[lvl]));
  }

  check("the geometry's hierarchy in octants", octants, domains);

  for (int lvl = 0; lvl < numLevels; lvl++) {
    check("level " + std::to_string(lvl) + " alone", {grids[lvl]}, {domains[lvl]});
  }

  Vector<Box> finer = m_compGeom->getBoxes(numLevels - 1);

  for (int i = 0; i < finer.size(); i++) {
    finer[i].refine(2);
  }

  const ProblemDomain finerDomain = refine(domains.back(), 2);

  check("a level past the finest", {PolyhedralGeometryShop::shuffledLayout(finer, finerDomain)}, {finerDomain});
}

void
PolyhedralGeometryShop::testMoments() const
{
  CH_TIME("PolyhedralGeometryShop::testMoments");

  CH_assert(m_compGeom != nullptr);

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::testMoments" << endl;
  }

  const int numLevels = m_ebGraphs.size();

  // The graph copied again onto the same grids, where each box's flags and nodes say what its index space must hold.
  std::vector<DisjointBoxLayout> grids(numLevels);
  std::vector<ProblemDomain>     domains(numLevels);

  for (int lvl = 0; lvl < numLevels; lvl++) {
    domains[lvl] = m_compGeom->getDomain(lvl);
    grids[lvl]   = m_ebGraphs[lvl].isNull() ? DisjointBoxLayout() : m_ebGraphs[lvl]->disjointBoxLayout();
  }

  // the levels buildMoments did not build take the geometry's boxes, so that the copy sees the whole hierarchy
  for (int lvl = 0; lvl < numLevels; lvl++) {
    if (m_ebGraphs[lvl].isNull()) {
      const Vector<Box>& boxes = m_compGeom->getBoxes(lvl);

      Vector<int> ranks(boxes.size(), 0);

      grids[lvl].define(boxes, ranks, domains[lvl]);
    }
  }

  AMRPolyhedralEBGraph copy;

  this->copyGraphs(copy, grids, domains, s_cutRing, std::vector<std::vector<char>>(grids.size()));

  Real      maxFaceDeviation = 0.0;
  Real      maxAreaDeviation = 0.0;
  long long numCells         = 0;
  long long numVoFs          = 0;
  long long numWrong         = 0;
  long long numCollapsed     = 0;
  long long numFiner         = 0;

  for (int lvl = 0; lvl < numLevels; lvl++) {
    if (m_ebGraphs[lvl].isNull()) {
      continue;
    }

    // a cell under the next finer level is coarsened from it, which buildMoments checks against the sums over its
    // children; the faces of the level's own cells onto one are the coarsened side's
    const auto underFiner = [&](const IntVect& a_cell) -> bool {
      if (lvl + 1 >= numLevels || m_ebGraphs[lvl + 1].isNull()) {
        return false;
      }

      Vector<int> hits;

      grids[lvl + 1].intersecting(refine(Box(a_cell, a_cell), 2), hits);

      return hits.size() > 0;
    };

    const DataIterator& dit  = grids[lvl].dataIterator();
    const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(max : maxFaceDeviation, maxAreaDeviation) \
  reduction(+ : numCells, numVoFs, numWrong, numCollapsed, numFiner)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box box = grids[lvl][din];

      BaseFab<int>      flags;
      Vector<IrregNode> nodes;

      BaseFab<bool> all(grow(copy.getGrids(lvl)[din], copy.getGhost()) & copy.getDomain(lvl).domainBox(), 1);

      all.setVal(true);

      copy.fillNodes(flags,
                     nodes,
                     numCollapsed,
                     numFiner,
                     lvl,
                     din,
                     all,
                     true,
                     this->levelDx(copy.getDomain(lvl)),
                     m_probLo);

      const EBGraph& graph = (*m_ebGraphs[lvl])[din];
      const EBData&  data  = (*m_ebData[lvl])[din];

      for (BoxIterator bit(box); bit.ok(); ++bit) {
        if (underFiner(bit())) {
          continue;
        }

        const int flag = flags(bit(), 0);

        numCells++;

        // a regular cell beside a multi-valued coarsened one is written as a cut cell holding the whole of itself
        const bool wholeCut = graph.isIrregular(bit()) && graph.getVoFs(bit()).size() == 1 &&
                              data.volFrac(graph.getVoFs(bit())[0]) == 1.0;

        if ((flag == 1 && !graph.isRegular(bit()) && !wholeCut) || (flag == -1 && !graph.isCovered(bit())) ||
            (flag == 0 && !graph.isIrregular(bit()))) {
          numWrong++;
        }
      }

      for (int n = 0; n < nodes.size(); n++) {
        const IrregNode& node = nodes[n];

        if (!box.contains(node.m_cell)) {
          continue;
        }

        const Vector<VolIndex> vofs = graph.getVoFs(node.m_cell);

        if (vofs.size() != 1) {
          numWrong++;

          continue;
        }

        const VolIndex& vof = vofs[0];

        numVoFs++;

        bool same = data.volFrac(vof) == node.m_volFrac && data.centroid(vof) == node.m_volCentroid &&
                    data.bndryCentroid(vof) == node.m_bndryCentroid;

        for (int dir = 0; dir < SpaceDim; dir++) {
          for (SideIterator sit; sit.ok(); ++sit) {
            if (underFiner(node.m_cell + sign(sit()) * BASISV(dir))) {
              continue;
            }

            const int               index = IrregNode::index(dir, sit());
            const Vector<FaceIndex> faces = graph.getFaces(vof, dir, sit());

            if (faces.size() != node.m_arc[index].size()) {
              same = false;

              continue;
            }

            // A face two cut cells share holds one centroid, which either may have written: the two compute it from the
            // same crossings, each over its own polygon, and agree to round-off.
            for (int f = 0; f < faces.size(); f++) {
              const Real deviation = (data.centroid(faces[f]) - node.m_faceCentroid[index][f]).vectorLength();

              maxFaceDeviation = std::max(maxFaceDeviation, deviation);

              const Real areaDeviation = std::abs(data.areaFrac(faces[f]) - node.m_areaFrac[index][f]);

              maxAreaDeviation = std::max(maxAreaDeviation, areaDeviation);

              same = same && areaDeviation <= 1.0E-12 && deviation <= 1.0E-12;
            }
          }
        }

        numWrong += same ? 0 : 1;
      }
    }
  }

  numCells         = ParallelOps::sum(numCells);
  numVoFs          = ParallelOps::sum(numVoFs);
  numWrong         = ParallelOps::sum(numWrong);
  maxFaceDeviation = ParallelOps::max(maxFaceDeviation);
  maxAreaDeviation = ParallelOps::max(maxAreaDeviation);

  if (procID() == 0) {
    pout() << "PolyhedralGeometryShop::testMoments - " << numCells << " cells and " << numVoFs
           << " cut-cell VoFs read back from the index space, " << numWrong
           << " differing from the graph; apertures within " << maxAreaDeviation << ", face centroids within "
           << maxFaceDeviation << endl;
  }

  if (numWrong > 0) {
    MayDay::Error("PolyhedralGeometryShop::testMoments - the index space differs from the graph it was built from");
  }
}

void
PolyhedralGeometryShop::testFill() const
{
  CH_TIME("PolyhedralGeometryShop::testFill");

  CH_assert(m_compGeom != nullptr);

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::testFill" << endl;
  }

  const int numLevels = m_ebGraphs.size();
  const int numComps  = s_signatureComps;

  // the ghost widths EBISLevel reads a fine level with when it coarsens one, which a filled layout is tested at
  constexpr int graphGhost = 3;
  constexpr int dataGhost  = 2;

  constexpr Real tolerance = 1.0E-12;

  // marks a cell no box wrote to
  constexpr Real unwritten = -1.0E300;

  const Interval all(0, numComps - 1);

  const auto signature = [&](LevelData<FArrayBox>&     a_signature,
                             const LevelData<EBGraph>& a_graph,
                             const LevelData<EBData>&  a_data,
                             const ProblemDomain&      a_domain,
                             const int                 a_ghost) {
    a_signature.define(a_graph.disjointBoxLayout(), numComps, a_ghost * IntVect::Unit);

    const DataIterator& dit  = a_graph.disjointBoxLayout().dataIterator();
    const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      a_signature[din].setVal(unwritten);

      PolyhedralGeometryShop::cellSignature(a_signature[din],
                                            a_graph[din],
                                            a_data[din],
                                            grow(a_signature.disjointBoxLayout()[din], a_ghost) & a_domain.domainBox());
    }
  };

  // the valid cells of a signature brought onto another layout, unwritten where it holds nothing
  const auto onto =
    [&](LevelData<FArrayBox>& a_dest, const LevelData<FArrayBox>& a_source, const DisjointBoxLayout& a_grids) {
      a_dest.define(a_grids, numComps, IntVect::Zero);

      const DataIterator& dit  = a_grids.dataIterator();
      const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        a_dest[din].setVal(unwritten);
      }

      a_source.copyTo(all, a_dest, all);
    };

  // A destination is filled, and its cells must be what the geometry's own level holds where it holds them, cut from
  // the coarser cells exactly where it does not, and the same in every box that holds them as a ghost cell.
  const auto check =
    [&](const std::string& a_what, const DisjointBoxLayout& a_grids, const ProblemDomain& a_domain, const int a_level) {
      LevelData<EBGraph> graph;
      LevelData<EBData>  data;

      this->fillLayout(graph, data, a_grids, a_domain, graphGhost, dataGhost);

      LevelData<FArrayBox> filled;

      signature(filled, graph, data, a_domain, dataGhost);

      // Over the valid cells, a hash that does not depend on which rank holds which box, so that runs on different
      // numbers of ranks can be compared.
      std::uint64_t hash = 0;

      const DataIterator& dit  = a_grids.dataIterator();
      const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : hash)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        for (BoxIterator bit(a_grids[din]); bit.ok(); ++bit) {
          std::uint64_t cellHash = 14695981039346656037ULL;

          const auto mix = [&cellHash](const void* a_data, const std::size_t a_bytes) -> void {
            const unsigned char* bytes = static_cast<const unsigned char*>(a_data);

            for (std::size_t b = 0; b < a_bytes; b++) {
              cellHash = (cellHash ^ bytes[b]) * 1099511628211ULL;
            }
          };

          const IntVect cell = bit();

          mix(&cell, sizeof(cell));

          for (int comp = 0; comp < numComps; comp++) {
            const Real value = filled[din](cell, comp);

            mix(&value, sizeof(value));
          }

          hash += cellHash;
        }
      }

#ifdef CH_MPI
      std::uint64_t localHash = hash;

      MPI_Allreduce(&localHash, &hash, 1, MPI_UINT64_T, MPI_SUM, Chombo_MPI::comm);
#endif

      long long numStored   = 0;
      long long numDiffer   = 0;
      long long numGhosts   = 0;
      long long numGhostOff = 0;
      long long numFaces    = 0;
      long long numFaceOff  = 0;
      long long numParents  = 0;
      long long numInexact  = 0;

      // Every ghost cell against the box whose valid cell it is.
      LevelData<FArrayBox> exchanged(a_grids, numComps, dataGhost * IntVect::Unit);

#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        exchanged[din].setVal(unwritten);
        exchanged[din].copy(filled[din], a_grids[din]);
      }

      exchanged.exchange(all);

#pragma omp parallel for schedule(runtime) reduction(+ : numGhosts, numGhostOff, numFaces, numFaceOff)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        const Box grown = grow(a_grids[din], dataGhost) & a_domain.domainBox();

        for (BoxIterator bit(grown); bit.ok(); ++bit) {
          if (a_grids[din].contains(bit()) || exchanged[din](bit(), 0) == unwritten) {
            continue;
          }

          numGhosts++;

          for (int comp = 0; comp < numComps; comp++) {
            if (exchanged[din](bit(), comp) != filled[din](bit(), comp)) {
              numGhostOff++;

              break;
            }
          }
        }

        // each face read from the cells on its two sides
        for (BoxIterator bit(a_grids[din]); bit.ok(); ++bit) {
          for (int dir = 0; dir < SpaceDim; dir++) {
            const IntVect across = bit() + BASISV(dir);

            if (!grown.contains(across)) {
              continue;
            }

            numFaces++;

            const Real mine   = filled[din](bit(), 2 + SpaceDim + 2 * dir + 1);
            const Real theirs = filled[din](across, 2 + SpaceDim + 2 * dir);

            numFaceOff += (mine != theirs) ? 1 : 0;
          }
        }
      }

      // The cells the geometry's level holds, bit for bit.
      if (a_level < numLevels && !m_ebGraphs[a_level].isNull()) {
        LevelData<FArrayBox> stored;
        LevelData<FArrayBox> brought;

        signature(stored, *m_ebGraphs[a_level], *m_ebData[a_level], a_domain, 0);

        onto(brought, filled, stored.disjointBoxLayout());

        const DataIterator& dit  = stored.disjointBoxLayout().dataIterator();
        const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : numStored, numDiffer)
        for (int mybox = 0; mybox < nbox; mybox++) {
          const DataIndex& din = dit[mybox];

          for (BoxIterator bit(stored.disjointBoxLayout()[din]); bit.ok(); ++bit) {
            if (brought[din](bit(), 0) == unwritten) {
              continue;
            }

            numStored++;

            for (int comp = 0; comp < numComps; comp++) {
              if (brought[din](bit(), comp) != stored[din](bit(), comp)) {
                numDiffer++;

                break;
              }
            }
          }
        }
      }

      // Each coarser cell of the geometry against the sums over the cells it holds, where the destination holds all of
      // them.
      if (a_level > 0 && !m_ebGraphs[a_level - 1].isNull() && a_grids.coarsenable(2)) {
        DisjointBoxLayout coarse;

        coarsen(coarse, a_grids, 2);

        LevelData<FArrayBox> sums(coarse, numComps, IntVect::Zero);

        const Real volumeScale = 1.0 / static_cast<Real>(1 << SpaceDim);
        const Real faceScale   = 1.0 / static_cast<Real>(1 << (SpaceDim - 1));

        const RealVect coarDx = this->levelDx(m_compGeom->getDomain(a_level - 1));
        const RealVect fineDx = this->levelDx(a_domain);

        const DataIterator& dit  = coarse.dataIterator();
        const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
        for (int mybox = 0; mybox < nbox; mybox++) {
          const DataIndex& din = dit[mybox];

          sums[din].setVal(0.0);

          for (BoxIterator bit(coarse[din]); bit.ok(); ++bit) {
            const IntVect parent = bit();

            for (BoxIterator cit(refine(Box(parent, parent), 2)); cit.ok(); ++cit) {
              const IntVect child = cit();

              const Real     weight = this->childWeight(child, parent, coarDx);
              const Real     volume = weight * filled[din](child, 1);
              const RealVect shift  = this->centroidShift(child, fineDx);

              sums[din](parent, 1) += volumeScale * volume;

              for (int dir = 0; dir < SpaceDim; dir++) {
                const Real offset = 0.5 * static_cast<Real>(child[dir] - 2 * parent[dir]) - 0.25;
                const Real moment = filled[din](child, 2 + dir) + filled[din](child, 1) * shift[dir];

                sums[din](parent, 2 + dir) += volumeScale * (volume * offset + 0.5 * weight * moment);

                for (SideIterator sit; sit.ok(); ++sit) {
                  const int  side    = (sit() == Side::Hi) ? 1 : 0;
                  const bool onPlane = (child[dir] - 2 * parent[dir]) == side;

                  if (onPlane) {
                    const Real faceWeight = (dir == 0) ? 1.0 : weight;

                    sums[din](parent, 2 + SpaceDim + 2 * dir + side) += faceScale * faceWeight *
                                                                        filled[din](child,
                                                                                    2 + SpaceDim + 2 * dir + side);
                  }
                }
              }
            }

            // relative to the parent's whole-cell centroid, as the stored moments are
            const RealVect parentShift = this->centroidShift(parent, coarDx);

            for (int dir = 0; dir < SpaceDim; dir++) {
              sums[din](parent, 2 + dir) -= sums[din](parent, 1) * parentShift[dir];
            }
          }
        }

        LevelData<FArrayBox> parents;
        LevelData<FArrayBox> brought;

        signature(parents, *m_ebGraphs[a_level - 1], *m_ebData[a_level - 1], m_compGeom->getDomain(a_level - 1), 0);

        onto(brought, sums, parents.disjointBoxLayout());

        const DataIterator& parentDit      = parents.disjointBoxLayout().dataIterator();
        const int           numParentBoxes = parentDit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : numParents, numInexact)
        for (int mybox = 0; mybox < numParentBoxes; mybox++) {
          const DataIndex& din = parentDit[mybox];

          for (BoxIterator bit(parents.disjointBoxLayout()[din]); bit.ok(); ++bit) {
            if (brought[din](bit(), 1) == unwritten) {
              continue;
            }

            numParents++;

            for (int comp = 1; comp < numComps; comp++) {
              if (std::abs(brought[din](bit(), comp) - parents[din](bit(), comp)) > tolerance) {
                numInexact++;

                break;
              }
            }
          }
        }
      }

      numStored   = ParallelOps::sum(numStored);
      numDiffer   = ParallelOps::sum(numDiffer);
      numGhosts   = ParallelOps::sum(numGhosts);
      numGhostOff = ParallelOps::sum(numGhostOff);
      numFaces    = ParallelOps::sum(numFaces);
      numFaceOff  = ParallelOps::sum(numFaceOff);
      numParents  = ParallelOps::sum(numParents);
      numInexact  = ParallelOps::sum(numInexact);

      if (procID() == 0) {
        pout() << "PolyhedralGeometryShop::testFill - " << a_what << ": " << numDiffer << " of " << numStored
               << " cells the level holds differ from it, " << numGhostOff << " of " << numGhosts
               << " ghost cells differ from the box that holds them, " << numFaceOff << " of " << numFaces
               << " faces read differently from their two sides, " << numInexact << " of " << numParents
               << " coarser cells are not the sums of the cells they hold; hash " << hash << endl;
      }

      if (numDiffer > 0 || numGhostOff > 0 || numFaceOff > 0 || numInexact > 0) {
        MayDay::Error("PolyhedralGeometryShop::testFill - a filled layout differs from the geometry's index space");
      }
    };

  const auto octants = [](const Vector<Box>& a_boxes) -> Vector<Box> {
    Vector<Box> pieces;

    for (int i = 0; i < a_boxes.size(); i++) {
      Vector<Box> children;

      domainSplit(a_boxes[i], children, std::max(1, a_boxes[i].shortside() / 2), 1);

      pieces.append(children);
    }

    return pieces;
  };

  // Every level the geometry has and one past the finest: its own boxes in octants, and the boxes of the next coarser
  // level refined onto it, which reach the cells it holds no tile for.
  for (int lvl = 0; lvl <= numLevels; lvl++) {
    const ProblemDomain domain = (lvl < numLevels) ? m_compGeom->getDomain(lvl)
                                                   : refine(m_compGeom->getDomain(numLevels - 1), 2);

    const std::string level = (lvl < numLevels) ? "level " + std::to_string(lvl) : "a level past the finest";

    if (lvl < numLevels && !m_ebGraphs[lvl].isNull()) {
      const Vector<Box>& boxes = m_compGeom->getBoxes(lvl);

      check(level + "'s boxes in octants", PolyhedralGeometryShop::shuffledLayout(octants(boxes), domain), domain, lvl);
    }

    if (lvl > 0 && !m_ebGraphs[lvl - 1].isNull()) {
      Vector<Box> boxes = m_compGeom->getBoxes(lvl - 1);

      for (int i = 0; i < boxes.size(); i++) {
        boxes[i].refine(2);
      }

      check(level + " over the next coarser level's boxes refined",
            PolyhedralGeometryShop::shuffledLayout(octants(boxes), domain),
            domain,
            lvl);
    }
  }

  // The same fills through an EBIndexSpace with fillLayout as its filler, finest level first.
  bool allBuilt = numLevels > 0;

  for (int lvl = 0; lvl < numLevels; lvl++) {
    allBuilt = allBuilt && !m_ebGraphs[lvl].isNull();
  }

  if (!allBuilt) {
    return;
  }

  Vector<ProblemDomain> domains(numLevels);

  for (int lvl = 0; lvl < numLevels; lvl++) {
    domains[numLevels - 1 - lvl] = m_compGeom->getDomain(lvl);
  }

  const EBISLayout::Filler filler = [this](LevelData<EBGraph>&      a_graph,
                                           LevelData<EBData>&       a_data,
                                           const DisjointBoxLayout& a_grids,
                                           const ProblemDomain&     a_domain,
                                           const int                a_graphGhost,
                                           const int                a_dataGhost) -> void {
    this->fillLayout(a_graph, a_data, a_grids, a_domain, a_graphGhost, a_dataGhost);
  };

  EBIndexSpace ebis;

  // EBIndexSpace uses the spacing only to label its levels, which one component of it does.
  ebis.define(domains, m_probLo, m_compGeom->getDx(numLevels - 1)[0], filler);

  for (int lvl = 0; lvl < numLevels; lvl++) {
    const ProblemDomain&    domain = m_compGeom->getDomain(lvl);
    const DisjointBoxLayout grids  = PolyhedralGeometryShop::shuffledLayout(octants(m_compGeom->getBoxes(lvl)), domain);

    LevelData<EBGraph> graph;
    LevelData<EBData>  data;

    this->fillLayout(graph, data, grids, domain, dataGhost + 1, dataGhost);

    LevelData<FArrayBox> direct;

    signature(direct, graph, data, domain, dataGhost);

    const bool hasCoarser = lvl > 0;
    const bool hasFiner   = lvl + 1 < numLevels;

    long long numCells = 0;
    long long numOff   = 0;
    long long numLinks = 0;

    for (int pass = 0; pass < 2; pass++) {
      EBISLayout ebisl;

      ebis.fillEBISLayout(ebisl, grids, domain, dataGhost);

      const DataIterator& dit  = grids.dataIterator();
      const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : numCells, numOff, numLinks)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        const EBISBox& ebisBox = ebisl[din];
        const Box      region  = grow(grids[din], dataGhost) & domain.domainBox();

        FArrayBox through(region, numComps);

        through.setVal(unwritten);

        PolyhedralGeometryShop::cellSignature(through, ebisBox.getEBGraph(), ebisBox.getEBData(), region);

        for (BoxIterator bit(region); bit.ok(); ++bit) {
          numCells++;

          for (int comp = 0; comp < numComps; comp++) {
            if (through(bit(), comp) != direct[din](bit(), comp)) {
              numOff++;

              break;
            }
          }
        }

        // the links of the valid VoFs, as Chombo reads them through the EBISBox
        for (BoxIterator bit(grids[din]); bit.ok(); ++bit) {
          if (!graph[din].isIrregular(bit())) {
            continue;
          }

          const Vector<VolIndex> vofs = graph[din].getVoFs(bit());

          for (int v = 0; v < vofs.size(); v++) {
            numLinks++;

            bool same = true;

            if (hasCoarser) {
              same = same && ebisBox.coarsen(vofs[v]) == graph[din].coarsen(vofs[v]);
            }

            // only a cell coarsened from the finer level has links to it
            Vector<int> hits;

            if (hasFiner) {
              m_ebGraphs[lvl + 1]->disjointBoxLayout().intersecting(refine(Box(bit(), bit()), 2), hits);
            }

            if (hits.size() > 0) {
              same = same && ebisBox.refine(vofs[v]).constStdVector() == graph[din].refine(vofs[v]).constStdVector();
            }

            numOff += same ? 0 : 1;
          }
        }
      }
    }

    numCells = ParallelOps::sum(numCells);
    numOff   = ParallelOps::sum(numOff);
    numLinks = ParallelOps::sum(numLinks);

    if (procID() == 0) {
      pout() << "PolyhedralGeometryShop::testFill - level " << lvl << " through an EBIndexSpace, twice: " << numOff
             << " of " << numCells << " cells and " << numLinks << " linked VoFs differ from fillLayout" << endl;
    }

    if (numOff > 0) {
      MayDay::Error("PolyhedralGeometryShop::testFill - an EBIndexSpace fills a layout otherwise than fillLayout");
    }
  }
}

void
PolyhedralGeometryShop::testLinks() const
{
  CH_TIME("PolyhedralGeometryShop::testLinks");

  CH_assert(m_compGeom != nullptr);

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::testLinks" << endl;
  }

  const int numLevels = m_ebGraphs.size();

  constexpr Real tolerance = 1.0E-12;

  const Real volumeScale = 1.0 / static_cast<Real>(1 << SpaceDim);
  const Real faceScale   = 1.0 / static_cast<Real>(1 << (SpaceDim - 1));

  for (int k = 0; k + 1 < numLevels; k++) {
    if (m_ebGraphs[k].isNull() || m_ebGraphs[k + 1].isNull()) {
      continue;
    }

    const ProblemDomain& coarseDomain = m_compGeom->getDomain(k);
    const ProblemDomain& fineDomain   = m_compGeom->getDomain(k + 1);
    const RealVect       coarDx       = this->levelDx(coarseDomain);

    // the coarse level's boxes in octants, and the same boxes refined, so that each coarse box holds every child
    Vector<Box> pieces;

    const Vector<Box>& coarseBoxes = m_compGeom->getBoxes(k);

    for (int i = 0; i < coarseBoxes.size(); i++) {
      const Box&  box = coarseBoxes[i];
      Vector<Box> children;

      domainSplit(box, children, std::max(1, box.shortside() / 2), 1);

      pieces.append(children);
    }

    const DisjointBoxLayout coarseGrids = PolyhedralGeometryShop::shuffledLayout(pieces, coarseDomain);

    DisjointBoxLayout fineGrids;

    refine(fineGrids, coarseGrids, 2);

    LevelData<EBGraph> coarseGraph;
    LevelData<EBData>  coarseData;
    LevelData<EBGraph> fineGraph;
    LevelData<EBData>  fineData;

    this->fillLayout(coarseGraph, coarseData, coarseGrids, coarseDomain, 1, 0);
    this->fillLayout(fineGraph, fineData, fineGrids, fineDomain, 1, 0);

    long long numCells    = 0;
    long long numVoFs     = 0;
    long long numContract = 0;
    long long numInverse  = 0;
    long long numInexact  = 0;
    long long numMulti    = 0;

    const DataIterator& dit  = coarseGrids.dataIterator();
    const int           nbox = dit.size();

#pragma omp parallel
    {
      Vector<Vector<VolIndex>> found;

#pragma omp for schedule(runtime) reduction(+ : numCells, numVoFs, numContract, numInverse, numInexact, numMulti)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        const EBGraph& coarse = coarseGraph[din];
        const EBGraph& fine   = fineGraph[din];

        // EBISBoxes answer the regular cells too
        EBISBox coarseBox;
        EBISBox fineBox;

        coarseBox.define(coarse, coarseData[din], din);
        fineBox.define(fine, fineData[din], din);

        for (BoxIterator bit(coarseGrids[din]); bit.ok(); ++bit) {
          const IntVect cell = bit();

          numCells++;

          const Vector<VolIndex> coarseVoFs = coarse.getVoFs(cell);

          numMulti += (coarseVoFs.size() > 1) ? 1 : 0;

          // A cell the finer level's boxes lie over was coarsened from it and lists its finer VoFs. A cut cell outside
          // them is a leaf, one VoF with no links to the finer level, and the VoFs it holds are those of its children.
          Vector<int> hits;

          m_ebGraphs[k + 1]->disjointBoxLayout().intersecting(refine(Box(cell, cell), 2), hits);

          const bool coarsened = hits.size() > 0;
          const bool leaf      = !coarsened && coarse.isIrregular(cell);

          const auto finerOf = [&](const VolIndex& a_vof) -> Vector<VolIndex> {
            if (!leaf) {
              return coarse.refine(a_vof);
            }

            Vector<VolIndex> children;

            for (BoxIterator cit(refine(Box(cell, cell), 2)); cit.ok(); ++cit) {
              children.append(fine.getVoFs(cit()));
            }

            return children;
          };

          // The numbering contract: the pieces among the children of a coarsened cell are its VoFs, in order.
          if (coarsened) {
            PolyhedralGeometryShop::coarsePieces(found, fine, cell);

            bool contract = found.size() == coarseVoFs.size();

            for (int p = 0; p < coarseVoFs.size() && contract; p++) {
              contract = coarseVoFs[p].cellIndex() == p &&
                         coarse.refine(coarseVoFs[p]).constStdVector() == found[p].constStdVector();
            }

            numContract += contract ? 0 : 1;
          }
          else {
            numContract += (leaf && coarseVoFs.size() != 1) ? 1 : 0;
          }

          // Every fine VoF names a coarse VoF that lists it, and every VoF a coarse VoF lists names it back.
          for (BoxIterator cit(refine(Box(cell, cell), 2)); cit.ok(); ++cit) {
            const Vector<VolIndex> fineVoFs = fine.getVoFs(cit());

            for (int v = 0; v < fineVoFs.size(); v++) {
              const VolIndex coarserVoF = fine.coarsen(fineVoFs[v]);

              bool listed = coarserVoF.gridIndex() == cell && coarserVoF.cellIndex() >= 0 &&
                            coarserVoF.cellIndex() < coarseVoFs.size();

              if (listed) {
                const Vector<VolIndex>       finerVoFs = finerOf(coarserVoF);
                const std::vector<VolIndex>& finerList = finerVoFs.constStdVector();

                listed = std::find(finerList.begin(), finerList.end(), fineVoFs[v]) != finerList.end();
              }

              numInverse += listed ? 0 : 1;
            }
          }

          for (int c = 0; c < coarseVoFs.size(); c++) {
            const VolIndex&        vof  = coarseVoFs[c];
            const Vector<VolIndex> down = finerOf(vof);

            numVoFs++;

            for (int f = 0; f < down.size(); f++) {
              numInverse += (fine.coarsen(down[f]) == vof) ? 0 : 1;
            }

            if (!coarse.isIrregular(cell)) {
              continue;
            }

            // The coarse VoF against the sums over the fine VoFs it lists.
            Real volume = 0.0;

            for (int f = 0; f < down.size(); f++) {
              volume += volumeScale * this->childWeight(down[f].gridIndex(), cell, coarDx) * fineBox.volFrac(down[f]);
            }

            bool exact = std::abs(volume - coarseBox.volFrac(vof)) <= tolerance;

            for (int dir = 0; dir < SpaceDim; dir++) {
              for (SideIterator sit; sit.ok(); ++sit) {
                const int plane = (sit() == Side::Lo) ? 2 * cell[dir] : 2 * cell[dir] + 1;

                Real coarseAperture = 0.0;
                Real fineAperture   = 0.0;

                const Vector<FaceIndex> coarseFaces = coarseBox.getFaces(vof, dir, sit());

                for (int i = 0; i < coarseFaces.size(); i++) {
                  coarseAperture += coarseBox.areaFrac(coarseFaces[i]);
                }

                for (int f = 0; f < down.size(); f++) {
                  if (down[f].gridIndex()[dir] != plane) {
                    continue;
                  }

                  const Vector<FaceIndex> fineFaces = fineBox.getFaces(down[f], dir, sit());

                  const Real weight = (dir == 0) ? 1.0 : this->childWeight(down[f].gridIndex(), cell, coarDx);

                  for (int i = 0; i < fineFaces.size(); i++) {
                    fineAperture += faceScale * weight * fineBox.areaFrac(fineFaces[i]);
                  }
                }

                exact = exact && std::abs(coarseAperture - fineAperture) <= tolerance;
              }
            }

            numInexact += exact ? 0 : 1;
          }
        }
      }
    }

    numCells    = ParallelOps::sum(numCells);
    numVoFs     = ParallelOps::sum(numVoFs);
    numContract = ParallelOps::sum(numContract);
    numInverse  = ParallelOps::sum(numInverse);
    numInexact  = ParallelOps::sum(numInexact);
    numMulti    = ParallelOps::sum(numMulti);

    if (procID() == 0) {
      pout() << "PolyhedralGeometryShop::testLinks - level " << k + 1 << " onto " << k << ": " << numCells
             << " coarse cells, " << numMulti << " multi-valued, " << numVoFs << " VoFs; " << numContract
             << " cells whose children's pieces are not their VoFs, " << numInverse << " links not returned, "
             << numInexact << " cut VoFs not the sums of the VoFs they list" << endl;
    }

    if (numContract > 0 || numInverse > 0 || numInexact > 0) {
      MayDay::Error("PolyhedralGeometryShop::testLinks - the links between two levels do not agree");
    }
  }
}

DisjointBoxLayout
PolyhedralGeometryShop::shuffledLayout(const Vector<Box>& a_boxes, const ProblemDomain& a_domain)
{
  // The ranks walk the rank list with a stride coprime to its length, so that no rank holds what the graph put there.
  int stride = numProc() / 2 + 1;

  while (std::gcd(stride, numProc()) != 1) {
    stride++;
  }

  Vector<int> ranks(a_boxes.size());

  for (int i = 0; i < a_boxes.size(); i++) {
    ranks[i] = (numProc() > 1) ? static_cast<int>((static_cast<long>(i) * stride + 1) % numProc()) : 0;
  }

  DisjointBoxLayout layout(a_boxes, ranks, a_domain);

  layout.close();

  return layout;
}

void
PolyhedralGeometryShop::stitchGraphs(const Vector<RefCountedPtr<PolyhedralEBGraph>>& a_graphs) const
{
  CH_TIME("PolyhedralGeometryShop::stitchGraphs");

  // Coarsest first, so that each level reads the surfaces of the level above as that level built them: the cells a
  // coarser level reads lie at the edge of the finer tiles, which no level above them reaches.
  for (int lvl = 0; lvl < a_graphs.size(); lvl++) {
    if (a_graphs[lvl].isNull() || !a_graphs[lvl]->isDefined()) {
      continue;
    }

    const bool haveFiner = lvl + 1 < a_graphs.size() && !a_graphs[lvl + 1].isNull() && a_graphs[lvl + 1]->isDefined();

    const bool haveCoarser = lvl > 0 && !a_graphs[lvl - 1].isNull() && a_graphs[lvl - 1]->isDefined();

    this->stitchLevel(*a_graphs[lvl],
                      haveFiner ? &(*a_graphs[lvl + 1]) : nullptr,
                      haveCoarser ? &(*a_graphs[lvl - 1]) : nullptr);
  }
}

void
PolyhedralGeometryShop::writeGraph(const std::string& a_fileName) const
{
  CH_TIME("PolyhedralGeometryShop::writeGraph");

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::writeGraph - writing " << a_fileName << endl;
  }

#ifdef CH_USE_HDF5
  using PolyhedralEB::CutCellBody;
  using PolyhedralEB::CutCellFaceOverrides;
  using PolyhedralEB::CutCellSurface;

  const int numLevels = m_graphs.size();

  const std::string directory = (Case::hasActive() && Case::active().has("driver.output_directory"))
                                  ? Case::active().value("driver.output_directory").get<std::string>()
                                  : std::string(".");

  const std::string stem = directory + "/geo/" + a_fileName;

  hid_t access = H5Pcreate(H5P_FILE_ACCESS);

#ifdef CH_MPI
  H5Pset_fapl_mpio(access, Chombo_MPI::comm, MPI_INFO_NULL);
#endif

  const hid_t file = H5Fcreate((stem + ".h5").c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, access);

  H5Pclose(access);

  if (file < 0) {
    MayDay::Error("PolyhedralGeometryShop::writeGraph - could not open the file");
  }

  hid_t transfer = H5Pcreate(H5P_DATASET_XFER);

#ifdef CH_MPI
  H5Pset_dxpl_mpio(transfer, H5FD_MPIO_INDEPENDENT);
#endif

  std::vector<long long> totalNodes(numLevels, 0);
  std::vector<long long> totalEdges(numLevels, 0);

  for (int lvl = 0; lvl < numLevels; lvl++) {
    const std::string name  = "level" + std::to_string(lvl);
    const hid_t       group = H5Gcreate2(file, name.c_str(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

    // A node per cut cell of this rank's tiles, at the fluid's centroid, and a node per open face of one, at the
    // centroid of its open part; an edge from a cell's node to the node of each of its open faces, so that two
    // neighboring cut cells' edges meet in the face between them, and a face onto a regular cell, another level or
    // the domain boundary ends in a half. A field that belongs to the other kind of node reads s_noValue.
    std::vector<double> nodePosition;
    std::vector<int>    nodeKind;
    std::vector<double> nodeKappa;
    std::vector<int>    nodeRole;
    std::vector<int>    nodeSheets;
    std::vector<int>    nodeRank;
    std::vector<double> nodeAperture;
    std::vector<int>    nodeFace;
    std::vector<int>    nodeOverridden;

    std::vector<double> edgePosition;
    std::vector<double> edgeAperture;
    std::vector<int>    edgeFace;
    std::vector<int>    edgeOverridden;

    const auto push = [](std::vector<double>& a_into, const RealVect& a_x) -> void {
      for (int d = 0; d < SpaceDim; d++) {
        a_into.push_back(a_x[d]);
      }

      for (int d = SpaceDim; d < 3; d++) {
        a_into.push_back(0.0);
      }
    };

    if (m_graphs[lvl]->isDefined()) {
      const PolyhedralEBGraph& graph = *m_graphs[lvl];

      const RealVect dx = graph.getDx();

      const DisjointBoxLayout& grids = graph.getGrids();

      const DataIterator& dit  = grids.dataIterator();
      const int           nbox = dit.size();

      // Each box fills its own buffers, which are joined in box order so that the file does not depend on the threads.
      std::vector<std::vector<double>> boxNodePosition(nbox);
      std::vector<std::vector<int>>    boxNodeKind(nbox);
      std::vector<std::vector<double>> boxNodeKappa(nbox);
      std::vector<std::vector<int>>    boxNodeRole(nbox);
      std::vector<std::vector<int>>    boxNodeSheets(nbox);
      std::vector<std::vector<int>>    boxNodeRank(nbox);
      std::vector<std::vector<double>> boxNodeAperture(nbox);
      std::vector<std::vector<int>>    boxNodeFace(nbox);
      std::vector<std::vector<int>>    boxNodeOverridden(nbox);

      std::vector<std::vector<double>> boxEdgePosition(nbox);
      std::vector<std::vector<double>> boxEdgeAperture(nbox);
      std::vector<std::vector<int>>    boxEdgeFace(nbox);
      std::vector<std::vector<int>>    boxEdgeOverridden(nbox);

#pragma omp parallel for schedule(runtime)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        const BaseFab<signed char>&   states    = graph.getCellStates()[din];
        const BaseFab<signed char>&   faces     = graph.getFaceStates()[din];
        const BaseFab<signed char>&   refined   = graph.getRefinedMask()[din];
        const IntVectSet&             cut       = graph.getCutCells()[din];
        const IVSFAB<CutCellSurface>& stored    = graph.getSurfaces()[din];
        const CutCellFaceOverrides&   overrides = graph.getFaceOverrides()[din];

        for (BoxIterator bit(grids[din]); bit.ok(); ++bit) {
          const IntVect iv = bit();

          if (refined(iv, 0) != 0 || states(iv, 0) != PolyhedralEBGraph::s_cut) {
            continue;
          }

          RealVect centre = m_probLo;

          for (int d = 0; d < SpaceDim; d++) {
            centre[d] += dx[d] * (static_cast<Real>(iv[d]) + 0.5);
          }

          CutCellBody body;

          PolyhedralGeometryShop::defineBody(body, stored, overrides, iv);

          const RealVect node = centre + dx * body.volumeCentroid();

          push(boxNodePosition[mybox], node);

          boxNodeKind[mybox].push_back(s_cellNode);
          boxNodeKappa[mybox].push_back(body.volumeFraction());
          boxNodeRole[mybox].push_back(stored(iv, 0).m_role);
          boxNodeSheets[mybox].push_back(CutCellBody::numSheets(stored(iv, 0)));
          boxNodeRank[mybox].push_back(procID());
          boxNodeAperture[mybox].push_back(s_noValue);
          boxNodeFace[mybox].push_back(s_noValue);
          boxNodeOverridden[mybox].push_back(s_noValue);

          // the faces the stitch rewrote
          bool overridden[2 * SpaceDim] = {false};

          const int entry = overrides.find(iv);

          if (entry >= 0) {
            int begin = 0;
            int end   = 0;

            overrides.faces(entry, begin, end);

            for (int f = begin; f < end; f++) {
              overridden[overrides.face(f)] = true;
            }
          }

          for (int dir = 0; dir < SpaceDim; dir++) {
            for (int side = 0; side < 2; side++) {
              const int face = 2 * dir + side;

              const Side::LoHiSide hiLo     = (side == 0) ? Side::Lo : Side::Hi;
              const Real           aperture = body.areaFraction(dir, hiLo);

              if (faces(iv, face) == PolyhedralEBGraph::s_faceClosed || aperture <= 0.0) {
                continue;
              }

              const RealVect at = centre + dx * (static_cast<Real>(side) - 0.5) * BASISREALV(dir) +
                                  dx * body.faceCentroid(dir, hiLo);

              push(boxEdgePosition[mybox], node);
              push(boxEdgePosition[mybox], at);

              boxEdgeAperture[mybox].push_back(aperture);
              boxEdgeFace[mybox].push_back(faces(iv, face));
              boxEdgeOverridden[mybox].push_back(overridden[face] ? 1 : 0);

              // A face two cut cells of this level share is written once, by the cell on its low side; a face onto
              // anything else is written by the one cut cell it bounds.
              const IntVect across = iv + (2 * side - 1) * BASISV(dir);

              if (side == 0 && cut.contains(across)) {
                continue;
              }

              push(boxNodePosition[mybox], at);

              boxNodeKind[mybox].push_back(s_faceNode);
              boxNodeKappa[mybox].push_back(s_noValue);
              boxNodeRole[mybox].push_back(s_noValue);
              boxNodeSheets[mybox].push_back(s_noValue);
              boxNodeRank[mybox].push_back(procID());
              boxNodeAperture[mybox].push_back(aperture);
              boxNodeFace[mybox].push_back(faces(iv, face));
              boxNodeOverridden[mybox].push_back(overridden[face] ? 1 : 0);
            }
          }
        }
      }

      const auto append = [](auto& a_into, const auto& a_from) -> void {
        a_into.insert(a_into.end(), a_from.begin(), a_from.end());
      };

      for (int mybox = 0; mybox < nbox; mybox++) {
        append(nodePosition, boxNodePosition[mybox]);
        append(nodeKind, boxNodeKind[mybox]);
        append(nodeKappa, boxNodeKappa[mybox]);
        append(nodeRole, boxNodeRole[mybox]);
        append(nodeSheets, boxNodeSheets[mybox]);
        append(nodeRank, boxNodeRank[mybox]);
        append(nodeAperture, boxNodeAperture[mybox]);
        append(nodeFace, boxNodeFace[mybox]);
        append(nodeOverridden, boxNodeOverridden[mybox]);

        append(edgePosition, boxEdgePosition[mybox]);
        append(edgeAperture, boxEdgeAperture[mybox]);
        append(edgeFace, boxEdgeFace[mybox]);
        append(edgeOverridden, boxEdgeOverridden[mybox]);
      }

      double levelDx[SpaceDim];

      for (int d = 0; d < SpaceDim; d++) {
        levelDx[d] = dx[d];
      }

      PolyhedralGeometryShop::writeH5Attribute(group, "dx", H5T_NATIVE_DOUBLE, SpaceDim, levelDx);
    }

    const long long mineNodes = nodeKappa.size();
    const long long mineEdges = edgeAperture.size();

    long long nodeOffset = 0;
    long long edgeOffset = 0;

    ParallelOps::rankOffset(nodeOffset, totalNodes[lvl], mineNodes);
    ParallelOps::rankOffset(edgeOffset, totalEdges[lvl], mineEdges);

    // a node is its own element, and an edge's two vertices are written one after the other
    std::vector<long long> nodeConnectivity(mineNodes);
    std::vector<long long> edgeConnectivity(2 * mineEdges);

    std::iota(nodeConnectivity.begin(), nodeConnectivity.end(), nodeOffset);
    std::iota(edgeConnectivity.begin(), edgeConnectivity.end(), 2 * edgeOffset);

    const hsize_t myNodes   = mineNodes;
    const hsize_t myEdges   = mineEdges;
    const hsize_t nodeStart = nodeOffset;
    const hsize_t edgeStart = edgeOffset;
    const hsize_t nodeCount = totalNodes[lvl];
    const hsize_t edgeCount = totalEdges[lvl];

    PolyhedralGeometryShop::writeH5Slab(group,
                                        "nodePositions",
                                        H5T_NATIVE_DOUBLE,
                                        myNodes,
                                        nodeStart,
                                        nodeCount,
                                        3,
                                        nodePosition.data(),
                                        transfer);
    PolyhedralGeometryShop::writeH5Slab(group,
                                        "nodeConnectivity",
                                        H5T_NATIVE_LLONG,
                                        myNodes,
                                        nodeStart,
                                        nodeCount,
                                        1,
                                        nodeConnectivity.data(),
                                        transfer);
    PolyhedralGeometryShop::writeH5Slab(group,
                                        "kappa",
                                        H5T_NATIVE_DOUBLE,
                                        myNodes,
                                        nodeStart,
                                        nodeCount,
                                        1,
                                        nodeKappa.data(),
                                        transfer);
    PolyhedralGeometryShop::writeH5Slab(group,
                                        "role",
                                        H5T_NATIVE_INT,
                                        myNodes,
                                        nodeStart,
                                        nodeCount,
                                        1,
                                        nodeRole.data(),
                                        transfer);
    PolyhedralGeometryShop::writeH5Slab(group,
                                        "sheets",
                                        H5T_NATIVE_INT,
                                        myNodes,
                                        nodeStart,
                                        nodeCount,
                                        1,
                                        nodeSheets.data(),
                                        transfer);
    PolyhedralGeometryShop::writeH5Slab(group,
                                        "rank",
                                        H5T_NATIVE_INT,
                                        myNodes,
                                        nodeStart,
                                        nodeCount,
                                        1,
                                        nodeRank.data(),
                                        transfer);
    PolyhedralGeometryShop::writeH5Slab(group,
                                        "kind",
                                        H5T_NATIVE_INT,
                                        myNodes,
                                        nodeStart,
                                        nodeCount,
                                        1,
                                        nodeKind.data(),
                                        transfer);
    PolyhedralGeometryShop::writeH5Slab(group,
                                        "nodeAperture",
                                        H5T_NATIVE_DOUBLE,
                                        myNodes,
                                        nodeStart,
                                        nodeCount,
                                        1,
                                        nodeAperture.data(),
                                        transfer);
    PolyhedralGeometryShop::writeH5Slab(group,
                                        "nodeFaceState",
                                        H5T_NATIVE_INT,
                                        myNodes,
                                        nodeStart,
                                        nodeCount,
                                        1,
                                        nodeFace.data(),
                                        transfer);
    PolyhedralGeometryShop::writeH5Slab(group,
                                        "nodeOverridden",
                                        H5T_NATIVE_INT,
                                        myNodes,
                                        nodeStart,
                                        nodeCount,
                                        1,
                                        nodeOverridden.data(),
                                        transfer);

    PolyhedralGeometryShop::writeH5Slab(group,
                                        "edgePositions",
                                        H5T_NATIVE_DOUBLE,
                                        2 * myEdges,
                                        2 * edgeStart,
                                        2 * edgeCount,
                                        3,
                                        edgePosition.data(),
                                        transfer);
    PolyhedralGeometryShop::writeH5Slab(group,
                                        "edgeConnectivity",
                                        H5T_NATIVE_LLONG,
                                        myEdges,
                                        edgeStart,
                                        edgeCount,
                                        2,
                                        edgeConnectivity.data(),
                                        transfer);
    PolyhedralGeometryShop::writeH5Slab(group,
                                        "aperture",
                                        H5T_NATIVE_DOUBLE,
                                        myEdges,
                                        edgeStart,
                                        edgeCount,
                                        1,
                                        edgeAperture.data(),
                                        transfer);
    PolyhedralGeometryShop::writeH5Slab(group,
                                        "faceState",
                                        H5T_NATIVE_INT,
                                        myEdges,
                                        edgeStart,
                                        edgeCount,
                                        1,
                                        edgeFace.data(),
                                        transfer);
    PolyhedralGeometryShop::writeH5Slab(group,
                                        "overridden",
                                        H5T_NATIVE_INT,
                                        myEdges,
                                        edgeStart,
                                        edgeCount,
                                        1,
                                        edgeOverridden.data(),
                                        transfer);

    H5Gclose(group);
  }

  H5Pclose(transfer);
  H5Fclose(file);

  // Descriptions a viewer can open, one for the nodes of each level as points and one for the edges as line segments:
  // a reader such as VisIt's takes only the first grid of a file, so the two go in files of their own, both pointing
  // at the same data.
  if (procID() == 0) {
    const std::string base = a_fileName + ".h5";

    for (const std::string kind : {"nodes", "edges"}) {
      const bool nodes = (kind == "nodes");

      std::ofstream xdmf(stem + "_" + kind + ".xmf");

      const auto attribute = [&](const std::string& a_level,
                                 const std::string& a_name,
                                 const std::string& a_dataset,
                                 const long long    a_count,
                                 const std::string& a_type) -> void {
        xdmf << "        <Attribute Name=\"" << a_name << "\" AttributeType=\"Scalar\" Center=\"Cell\">\n";
        xdmf << "          <DataItem Dimensions=\"" << a_count << "\" NumberType=\"" << a_type << "\" Precision=\""
             << ((a_type == "Float") ? 8 : 4) << "\" Format=\"HDF\">" << base << ":/" << a_level << "/" << a_dataset
             << "</DataItem>\n";
        xdmf << "        </Attribute>\n";
      };

      xdmf << "<?xml version=\"1.0\" ?>\n";
      xdmf << "<Xdmf Version=\"3.0\">\n  <Domain>\n";
      xdmf << "    <Grid Name=\"" << kind << "\" GridType=\"Collection\" CollectionType=\"Spatial\">\n";

      for (int lvl = 0; lvl < numLevels; lvl++) {
        const long long count = nodes ? totalNodes[lvl] : totalEdges[lvl];

        if (count == 0) {
          continue;
        }

        const std::string name = "level" + std::to_string(lvl);

        xdmf << "      <Grid Name=\"" << name << "\" GridType=\"Uniform\">\n";
        xdmf << "        <Topology TopologyType=\"" << (nodes ? "Polyvertex" : "Polyline") << "\" NodesPerElement=\""
             << (nodes ? 1 : 2) << "\" NumberOfElements=\"" << count << "\">\n";
        xdmf << "          <DataItem Dimensions=\"" << count << (nodes ? "" : " 2")
             << "\" NumberType=\"Int\" Precision=\"8\" Format=\"HDF\">" << base << ":/" << name << "/"
             << (nodes ? "nodeConnectivity" : "edgeConnectivity") << "</DataItem>\n";
        xdmf << "        </Topology>\n";
        xdmf << "        <Geometry GeometryType=\"XYZ\">\n";
        xdmf << "          <DataItem Dimensions=\"" << (nodes ? count : 2 * count)
             << " 3\" NumberType=\"Float\" Precision=\"8\" Format=\"HDF\">" << base << ":/" << name << "/"
             << (nodes ? "nodePositions" : "edgePositions") << "</DataItem>\n";
        xdmf << "        </Geometry>\n";

        if (nodes) {
          attribute(name, "kind", "kind", count, "Int");
          attribute(name, "kappa", "kappa", count, "Float");
          attribute(name, "role", "role", count, "Int");
          attribute(name, "sheets", "sheets", count, "Int");
          attribute(name, "rank", "rank", count, "Int");
          attribute(name, "aperture", "nodeAperture", count, "Float");
          attribute(name, "faceState", "nodeFaceState", count, "Int");
          attribute(name, "overridden", "nodeOverridden", count, "Int");
        }
        else {
          attribute(name, "aperture", "aperture", count, "Float");
          attribute(name, "faceState", "faceState", count, "Int");
          attribute(name, "overridden", "overridden", count, "Int");
        }

        xdmf << "      </Grid>\n";
      }

      xdmf << "    </Grid>\n";
      xdmf << "  </Domain>\n</Xdmf>\n";
    }
  }
#else
  MayDay::Warning("PolyhedralGeometryShop::writeGraph - HDF5 is off, so the graph is not written");
#endif
}

void
PolyhedralGeometryShop::indexFacets(std::vector<Real>&  a_vertices,
                                    std::vector<int>&   a_connectivity,
                                    const Vector<Real>& a_facets,
                                    const Real          a_tolerance)
{
  CH_TIME("PolyhedralGeometryShop::indexFacets");

  CH_assert(a_tolerance > 0.0);
  CH_assert(a_facets.size() % 3 == 0);

  const int numPoints = static_cast<int>(a_facets.size() / 3);

  a_vertices.clear();
  a_connectivity.assign(numPoints, -1);

  // Two positions closer than the tolerance are one vertex. Candidates are found by the cell of a lattice of that
  // spacing that a position falls in: anything within the tolerance of it lies in that cell or in one of the
  // twenty-six around it, so those are the only cells to look in. The lattice narrows the search and nothing
  // more -- every candidate it offers is still measured against, which is what keeps two positions on either
  // side of a lattice wall from being told apart when they are a hair from one another.
  //
  // The cells are held under a mix of their three indices rather than under the indices themselves. A mix
  // collides, and collisions cost nothing here: a cell that answers for two places offers candidates from both,
  // and the distance test throws out the ones that do not belong.
  std::unordered_map<long long, std::vector<int>> buckets;

  buckets.reserve(2 * numPoints);

  const auto cellOf = [&](const Real a_x) -> long long {
    return static_cast<long long>(std::floor(a_x / a_tolerance));
  };

  const auto keyOf = [](const long long a_i, const long long a_j, const long long a_k) -> long long {
    // three odd multipliers, so that neighboring cells land far apart in the table
    return a_i * 0x9E3779B97F4A7C15LL ^ a_j * 0xC2B2AE3D27D4EB4FLL ^ a_k * 0x165667B19E3779F9LL;
  };

  for (int i = 0; i < numPoints; i++) {
    const Real x = a_facets[3 * i];
    const Real y = a_facets[3 * i + 1];
    const Real z = a_facets[3 * i + 2];

    const long long ci = cellOf(x);
    const long long cj = cellOf(y);
    const long long ck = cellOf(z);

    int found = -1;

    for (int di = -1; di <= 1 && found < 0; di++) {
      for (int dj = -1; dj <= 1 && found < 0; dj++) {
        for (int dk = -1; dk <= 1 && found < 0; dk++) {
          const auto bucket = buckets.find(keyOf(ci + di, cj + dj, ck + dk));

          if (bucket == buckets.end()) {
            continue;
          }

          for (const int candidate : bucket->second) {
            if (std::abs(x - a_vertices[3 * candidate]) <= a_tolerance &&
                std::abs(y - a_vertices[3 * candidate + 1]) <= a_tolerance &&
                std::abs(z - a_vertices[3 * candidate + 2]) <= a_tolerance) {
              found = candidate;

              break;
            }
          }
        }
      }
    }

    if (found < 0) {
      found = static_cast<int>(a_vertices.size() / 3);

      a_vertices.push_back(x);
      a_vertices.push_back(y);
      a_vertices.push_back(z);

      buckets[keyOf(ci, cj, ck)].push_back(found);
    }

    a_connectivity[i] = found;
  }
}

void
PolyhedralGeometryShop::writeSurface(const std::string& a_fileName, const Vector<Vector<Real>>& a_facets) const
{
  CH_TIME("PolyhedralGeometryShop::writeSurface");

  CH_assert(m_compGeom != nullptr);

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::writeSurface - writing " << a_fileName << endl;
  }

#ifdef CH_USE_HDF5
  const int numLevels = a_facets.size();

  const std::string directory = (Case::hasActive() && Case::active().has("driver.output_directory"))
                                  ? Case::active().value("driver.output_directory").get<std::string>()
                                  : std::string(".");

  const std::string stem = directory + "/geo/" + a_fileName;

  // Every rank writes its own share of every dataset, so the file is opened for parallel access and the writes
  // are collective. Vertices are identified within a rank and not across them: a vertex on the boundary between
  // two ranks is written by both, which costs a little size and saves the communication a global identification
  // would need. Nothing reading an indexed mesh requires otherwise.
  hid_t access = H5Pcreate(H5P_FILE_ACCESS);

#ifdef CH_MPI
  H5Pset_fapl_mpio(access, Chombo_MPI::comm, MPI_INFO_NULL);
#endif

  const hid_t file = H5Fcreate((stem + ".h5").c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, access);

  H5Pclose(access);

  if (file < 0) {
    MayDay::Error("PolyhedralGeometryShop::writeSurface - could not open the file");
  }

  hid_t transfer = H5Pcreate(H5P_DATASET_XFER);

#ifdef CH_MPI
  // Creating the datasets is collective, writing into them is not. Every rank owns a contiguous stretch of each
  // one and nothing else touches it, so there is nothing for a collective transfer to coordinate -- and asking
  // for one is harmful here: a rank whose stretch is empty makes the library decide collective access is not
  // possible for that write, which it then does independently while the others do not, and the next metadata
  // call finds them out of step and blocks.
  H5Pset_dxpl_mpio(transfer, H5FD_MPIO_INDEPENDENT);
#endif

  const auto writeAttribute = writeH5Attribute;

  const auto writeSlab = [&](const hid_t        a_where,
                             const std::string& a_name,
                             const hid_t        a_type,
                             const hsize_t      a_rows,
                             const hsize_t      a_offset,
                             const hsize_t      a_total,
                             const hsize_t      a_columns,
                             const void*        a_data) -> void {
    PolyhedralGeometryShop::writeH5Slab(a_where,
                                        a_name,
                                        a_type,
                                        a_rows,
                                        a_offset,
                                        a_total,
                                        a_columns,
                                        a_data,
                                        transfer);
  };

  const std::string phaseName = (m_phase == phase::gas) ? "gas" : "solid";

  double probLo[3] = {0.0, 0.0, 0.0};

  for (int d = 0; d < SpaceDim; d++) {
    probLo[d] = m_probLo[d];
  }

  writeAttribute(file, "probLo", H5T_NATIVE_DOUBLE, 3, probLo);
  writeAttribute(file, "numLevels", H5T_NATIVE_INT, 1, &numLevels);

  const hid_t nameType = H5Tcopy(H5T_C_S1);
  H5Tset_size(nameType, phaseName.size());
  writeAttribute(file, "phase", nameType, 1, phaseName.c_str());
  H5Tclose(nameType);

  std::vector<long long> totalElements(numLevels, 0);
  std::vector<long long> totalVertices(numLevels, 0);

  for (int lvl = 0; lvl < numLevels; lvl++) {
    const std::string name = "level" + std::to_string(lvl);

    const hid_t group = H5Gcreate2(file, name.c_str(), H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

    const RealVect levelDx   = m_compGeom->getDx(lvl);
    const double   tolerance = s_weldSpacing * levelDx[levelDx.minDir(false)];

    double dx[SpaceDim];

    for (int d = 0; d < SpaceDim; d++) {
      dx[d] = levelDx[d];
    }

    writeAttribute(group, "dx", H5T_NATIVE_DOUBLE, SpaceDim, dx);
    writeAttribute(group, "weldTolerance", H5T_NATIVE_DOUBLE, 1, &tolerance);

    std::vector<Real> vertices;
    std::vector<int>  connectivity;

    PolyhedralGeometryShop::indexFacets(vertices, connectivity, a_facets[lvl], tolerance);

    // An element two of whose vertices are the same vertex has collapsed, a triangle to a line or a segment to a
    // point, and bounds nothing.
    int collapsed = 0;

    {
      std::vector<int> kept;

      for (size_t i = 0; i + s_elementVertices <= connectivity.size(); i += s_elementVertices) {
        bool degenerate = false;

        for (int j = 0; j < s_elementVertices; j++) {
          for (int k = j + 1; k < s_elementVertices; k++) {
            degenerate = degenerate || (connectivity[i + j] == connectivity[i + k]);
          }
        }

        if (degenerate) {
          collapsed++;

          continue;
        }

        for (int j = 0; j < s_elementVertices; j++) {
          kept.push_back(connectivity[i + j]);
        }
      }

      connectivity.swap(kept);
    }

    const long long mineVertices = vertices.size() / 3;
    const long long mineElements = connectivity.size() / s_elementVertices;

    long long vertexOffset  = 0;
    long long elementOffset = 0;

    totalVertices[lvl] = mineVertices;
    totalElements[lvl] = mineElements;

#ifdef CH_MPI
    MPI_Exscan(&mineVertices, &vertexOffset, 1, MPI_LONG_LONG, MPI_SUM, Chombo_MPI::comm);
    MPI_Exscan(&mineElements, &elementOffset, 1, MPI_LONG_LONG, MPI_SUM, Chombo_MPI::comm);

    if (procID() == 0) {
      vertexOffset  = 0;
      elementOffset = 0;
    }

    MPI_Allreduce(&mineVertices, &totalVertices[lvl], 1, MPI_LONG_LONG, MPI_SUM, Chombo_MPI::comm);
    MPI_Allreduce(&mineElements, &totalElements[lvl], 1, MPI_LONG_LONG, MPI_SUM, Chombo_MPI::comm);
#endif

    // This rank's vertices sit at vertexOffset in the file, so its elements point there too.
    for (size_t i = 0; i < connectivity.size(); i++) {
      connectivity[i] += static_cast<int>(vertexOffset);
    }

    const int totalCollapsed = ParallelOps::sum(collapsed);

    writeAttribute(group, "numCollapsed", H5T_NATIVE_INT, 1, &totalCollapsed);

    writeSlab(group, "vertices", H5T_NATIVE_DOUBLE, mineVertices, vertexOffset, totalVertices[lvl], 3, vertices.data());
    writeSlab(group,
              "connectivity",
              H5T_NATIVE_INT,
              mineElements,
              elementOffset,
              totalElements[lvl],
              s_elementVertices,
              connectivity.data());

    // The boxes of the level and the boxes that split on it are the same on every rank, so the master writes them
    // and the others take part with nothing selected.
    const Vector<Box>&                    boxes      = m_compGeom->getBoxes(lvl);
    const Vector<GeometryService::InOut>& gasTypes   = m_compGeom->getTypes(phase::gas, lvl);
    const Vector<GeometryService::InOut>& solidTypes = m_compGeom->getTypes(phase::solid, lvl);

    Vector<int> reasons;

    const Vector<Box>& splitBoxes = m_compGeom->getSplitBoxes(reasons, lvl);

    std::vector<int> corners;
    std::vector<int> gasType;
    std::vector<int> solidType;
    std::vector<int> splitCorners;
    std::vector<int> splitReason;

    const auto appendBox = [](std::vector<int>& a_into, const Box& a_box) -> void {
      for (int d = 0; d < SpaceDim; d++) {
        a_into.push_back(a_box.smallEnd()[d]);
      }
      for (int d = 0; d < SpaceDim; d++) {
        a_into.push_back(a_box.bigEnd()[d]);
      }
    };

    if (procID() == 0) {
      for (int i = 0; i < boxes.size(); i++) {
        appendBox(corners, boxes[i]);

        gasType.push_back(static_cast<int>(gasTypes[i]));
        solidType.push_back(static_cast<int>(solidTypes[i]));
      }

      for (int i = 0; i < splitBoxes.size(); i++) {
        appendBox(splitCorners, splitBoxes[i]);

        splitReason.push_back(reasons[i]);
      }
    }

    const hsize_t mineBoxes  = (procID() == 0) ? boxes.size() : 0;
    const hsize_t mineSplits = (procID() == 0) ? splitBoxes.size() : 0;

    writeSlab(group, "boxes", H5T_NATIVE_INT, mineBoxes, 0, boxes.size(), 2 * SpaceDim, corners.data());
    writeSlab(group, "boxTypeGas", H5T_NATIVE_INT, mineBoxes, 0, boxes.size(), 1, gasType.data());
    writeSlab(group, "boxTypeSolid", H5T_NATIVE_INT, mineBoxes, 0, boxes.size(), 1, solidType.data());
    writeSlab(group, "splitBoxes", H5T_NATIVE_INT, mineSplits, 0, splitBoxes.size(), 2 * SpaceDim, splitCorners.data());
    writeSlab(group, "splitReason", H5T_NATIVE_INT, mineSplits, 0, splitBoxes.size(), 1, splitReason.data());

    H5Gclose(group);
  }

  H5Pclose(transfer);
  H5Fclose(file);

  // A description a viewer can open, pointing at the datasets just written.
  if (procID() == 0) {
    std::ofstream xdmf(stem + ".xmf");

    const std::string base = a_fileName + ".h5";

    xdmf << "<?xml version=\"1.0\" ?>\n";
    xdmf << "<Xdmf Version=\"3.0\">\n  <Domain>\n";
    xdmf << "    <Grid Name=\"" << phaseName << "\" GridType=\"Collection\" CollectionType=\"Spatial\">\n";

    for (int lvl = 0; lvl < numLevels; lvl++) {
      if (totalElements[lvl] == 0) {
        continue;
      }

      const std::string name = "level" + std::to_string(lvl);

      xdmf << "      <Grid Name=\"" << name << "\" GridType=\"Uniform\">\n";
      xdmf << "        <Topology TopologyType=\"" << ((SpaceDim == 3) ? "Triangle" : "Polyline")
           << "\" NodesPerElement=\"" << s_elementVertices << "\" NumberOfElements=\"" << totalElements[lvl] << "\">\n";
      xdmf << "          <DataItem Dimensions=\"" << totalElements[lvl] << " " << s_elementVertices
           << "\" NumberType=\"Int\" Format=\"HDF\">" << base << ":/" << name << "/connectivity</DataItem>\n";
      xdmf << "        </Topology>\n";
      xdmf << "        <Geometry GeometryType=\"XYZ\">\n";
      xdmf << "          <DataItem Dimensions=\"" << totalVertices[lvl]
           << " 3\" NumberType=\"Float\" Precision=\"8\" Format=\"HDF\">" << base << ":/" << name
           << "/vertices</DataItem>\n";
      xdmf << "        </Geometry>\n      </Grid>\n";
    }

    xdmf << "    </Grid>\n  </Domain>\n</Xdmf>\n";
  }
#else
  MayDay::Warning("PolyhedralGeometryShop::writeSurface - built without HDF5, nothing written");
#endif
}

void
PolyhedralGeometryShop::reportUnresolvedRefinement() const
{
  CH_TIME("PolyhedralGeometryShop::reportUnresolvedRefinement");

  using PolyhedralEB::CutCellBody;
  using PolyhedralEB::CutCellSurface;

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::reportUnresolvedRefinement" << endl;
  }

  if (m_maxRefinement < 2) {
    return;
  }

  long long numUnresolved = 0;
  long long numReported   = 0;

  for (int lvl = 0; lvl < m_graphs.size(); lvl++) {
    if (m_graphs[lvl].isNull() || !m_graphs[lvl]->isDefined()) {
      continue;
    }

    const PolyhedralEBGraph& graph = *m_graphs[lvl];

    const DisjointBoxLayout&                 grids    = graph.getGrids();
    const LayoutData<IntVectSet>&            cutCells = graph.getCutCells();
    const LevelData<IVSFAB<CutCellSurface>>& surfaces = graph.getSurfaces();
    const LevelData<BaseFab<signed char>>&   refined  = graph.getRefinedMask();

    const LayoutData<PolyhedralEB::CutCellFaceOverrides>& overrides = graph.getFaceOverrides();

    const DataIterator& dit  = grids.dataIterator();
    const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : numUnresolved)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const IntVectSet&             cut        = cutCells[din];
      const IVSFAB<CutCellSurface>& stored     = surfaces[din];
      const BaseFab<signed char>&   refinedFab = refined[din];

      for (IVSIterator ivsIt(cut); ivsIt.ok(); ++ivsIt) {
        const IntVect iv = ivsIt();

        // A cell the finer level carries is described up there, and the graph builds no cut cell for it.
        CH_assert(refinedFab(iv, 0) == 0);

        CutCellBody body;

        // The body the consumers build: on a refinement boundary its faces are the finer level's.
        PolyhedralGeometryShop::defineBody(body, stored, overrides[din], iv);

        if (!body.hasMultiValuedChildren(m_maxRefinement)) {
          continue;
        }

        numUnresolved++;

#pragma omp critical(PolyhedralGeometryShop_report)
        {
          if (numReported < 10) {
            pout() << "PolyhedralGeometryShop::reportUnresolvedRefinement - level " << lvl << " cell " << iv
                   << " (volume fraction " << body.volumeFraction() << ")" << " falls into more than one piece when "
                   << "cut for refinement " << m_maxRefinement << endl;

            numReported++;
          }
        }
      }
    }
  }

  const long long total = ParallelOps::sum(numUnresolved);

  if (total > 0 && procID() == 0) {
    pout() << "PolyhedralGeometryShop::reportUnresolvedRefinement - " << total << " cells cannot be cut for refinement "
           << m_maxRefinement
           << " without falling into more than one piece. The geometry has features these cells cannot carry; "
           << "raise the resolution the geometry is built at, or lower "
           << "geometry.polyhedral.split_check_refinement to the ratio the mesh will actually ask for." << endl;
  }
}

void
PolyhedralGeometryShop::sanityCheck() const
{
  CH_TIME("PolyhedralGeometryShop::sanityCheck");

  CH_assert(m_compGeom != nullptr);

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::sanityCheck" << endl;
  }

  this->sanityCheck(m_graphs);

  // Which level describes which cell, asked of every box this rank holds as it stands, coarsened onto the level
  // below, refined onto the level above, and refined past the finest level.
  const int numLevels = m_graphs.size();

  for (int lvl = 0; lvl < numLevels; lvl++) {
    if (m_graphs[lvl].isNull() || !m_graphs[lvl]->isDefined()) {
      continue;
    }

    const DisjointBoxLayout& grids = m_graphs[lvl]->getGrids();

    const DataIterator& dit  = grids.dataIterator();
    const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box box = grids[din];

      m_compGeom->checkOwnedPieces(box, lvl);
      m_compGeom->checkOwnedPieces(coarsen(box, 2), lvl - 1);
      m_compGeom->checkOwnedPieces(refine(box, 2), lvl + 1);
    }
  }

  if (procID() == 0) {
    pout() << "PolyhedralGeometryShop::sanityCheck - the tiles partition the cells of every box among the levels "
           << "that own them" << endl;
  }
}

void
PolyhedralGeometryShop::sanityCheck(const Vector<RefCountedPtr<PolyhedralEBGraph>>& a_graphs) const
{
  CH_TIME("PolyhedralGeometryShop::sanityCheck(graphs)");

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::sanityCheck(graphs)" << endl;
  }

  using PolyhedralEB::CutCellBody;
  using PolyhedralEB::CutCellSurface;

  long long numOpen     = 0;
  long long numOverused = 0;
  long long numTouching = 0;
  long long numOntoFill = 0;
  int       numReported = 0;

  // A regular cell and a covered one cannot share a face: the four nodes of that face belong to both, and they
  // would have to be fluid for one cell and solid for the other. The classification is corner-based, so this holds
  // by construction inside a level -- and the test is here because it is what the edge of the tiled region has to
  // honor as well, where the cells beyond the tiles are classified from their own corners rather than carried:
  // a covered cell at the edge of a tile with a regular cell across from it would need an interface between them
  // that neither cell holds. Cheap, exact and dimension-independent, so it runs on every graph.
  for (int lvl = 0; lvl < a_graphs.size(); lvl++) {
    const PolyhedralEBGraph& graph = *a_graphs[lvl];

    if (!graph.isDefined()) {
      continue;
    }

    const Box& domainBox = graph.getDomain().domainBox();

    const DisjointBoxLayout&               grids   = graph.getGrids();
    const LevelData<BaseFab<signed char>>& states  = graph.getCellStates();
    const LevelData<BaseFab<signed char>>& refined = graph.getRefinedMask();

    LevelData<BaseFab<signed char>> carried;

    graph.markCarried(carried);

    const DataIterator& dit  = grids.dataIterator();
    const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : numTouching)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const Box box = grids[din];

      const BaseFab<signed char>& state      = states[din];
      const BaseFab<signed char>& refinedFab = refined[din];
      const BaseFab<signed char>& carriedFab = carried[din];

      for (BoxIterator bit(box); bit.ok(); ++bit) {
        const IntVect iv = bit();

        for (int dir = 0; dir < SpaceDim; dir++) {
          for (int side = 0; side < 2; side++) {
            const IntVect jv = iv + (2 * side - 1) * BASISV(dir);

            if (!domainBox.contains(jv) || !state.box().contains(jv)) {
              continue;
            }

            // A cell the finer level carries is classified here from its corners alone; whether it may sit beside
            // a covered cell is the finer level's to say.
            if (refinedFab(iv, 0) != 0 || refinedFab(jv, 0) != 0) {
              continue;
            }

            // A cell no tile of this level carries is the coarser level's, classified here from its corners alone;
            // the face onto it is the coarser level's to close, which stitching does from that side.
            if (carriedFab(jv, 0) == 0) {
              continue;
            }

            const bool touching = (state(iv, 0) == PolyhedralEBGraph::s_regular &&
                                   state(jv, 0) == PolyhedralEBGraph::s_covered) ||
                                  (state(iv, 0) == PolyhedralEBGraph::s_covered &&
                                   state(jv, 0) == PolyhedralEBGraph::s_regular);

            if (touching) {
              numTouching++;

#pragma omp critical(PolyhedralGeometryShop_report)
              {
                if (numReported < 10) {
                  pout() << "PolyhedralGeometryShop::sanityCheck - level " << lvl << " cell " << iv << " is "
                         << static_cast<int>(state(iv, 0)) << " and its neighbor " << jv << " is "
                         << static_cast<int>(state(jv, 0)) << ", with no cut cell between them" << endl;

                  numReported++;
                }
              }
            }
          }
        }
      }
    }
  }

  // A face onto a cell the coarser level filled opens onto nothing, and only this level can close it: the closure check
  // below leaves faces the coarser level describes to that level, which has no fluid there to meet them with.
  for (int lvl = 1; lvl < a_graphs.size(); lvl++) {
    if (!a_graphs[lvl]->isDefined() || !a_graphs[lvl - 1]->isDefined()) {
      continue;
    }

    const PolyhedralEBGraph& graph = *a_graphs[lvl];

    LevelData<BaseFab<signed char>> coarserFilled;

    graph.markCoarserFilled(coarserFilled, *a_graphs[lvl - 1], 1);

    const DisjointBoxLayout& grids = graph.getGrids();

    const DataIterator& dit  = grids.dataIterator();
    const int           nbox = dit.size();

#pragma omp parallel for schedule(runtime) reduction(+ : numOntoFill)
    for (int mybox = 0; mybox < nbox; mybox++) {
      const DataIndex& din = dit[mybox];

      const BaseFab<signed char>& state  = graph.getCellStates()[din];
      const BaseFab<signed char>& filled = coarserFilled[din];

      for (BoxIterator bit(grids[din]); bit.ok(); ++bit) {
        const IntVect iv = bit();

        // a cell the finer level carries is described up there
        if (state(iv, 0) == PolyhedralEBGraph::s_covered || graph.getRefinedMask()[din](iv, 0) != 0) {
          continue;
        }

        CutCellBody body;

        if (state(iv, 0) == PolyhedralEBGraph::s_cut) {
          PolyhedralGeometryShop::defineBody(body, graph.getSurfaces()[din], graph.getFaceOverrides()[din], iv);
        }

        for (int dir = 0; dir < SpaceDim; dir++) {
          for (int side = 0; side < 2; side++) {
            const IntVect jv = iv + (2 * side - 1) * BASISV(dir);

            if (!filled.box().contains(jv) || filled(jv, 0) == 0) {
              continue;
            }

            const bool open = (state(iv, 0) == PolyhedralEBGraph::s_regular) ||
                              body.areaFraction(dir, (side == 0) ? Side::Lo : Side::Hi) > 0.0;

            if (open) {
              numOntoFill++;

#pragma omp critical(PolyhedralGeometryShop_report)
              {
                if (numReported < 10) {
                  pout() << "PolyhedralGeometryShop::sanityCheck - level " << lvl << " cell " << iv << " opens onto "
                         << jv << ", which the coarser level filled" << endl;

                  numReported++;
                }
              }
            }
          }
        }
      }
    }
  }

#if CH_SPACEDIM == 3
  // A triangle edge can be shared only by cells that touch, so every edge of a cell's interface must be used
  // exactly twice among the interface triangles of the cell and of the cells in its 3^D neighborhood -- on this
  // level through the ghost cells the graph holds, and across a level boundary through the finer cells behind a
  // face the finer level describes, reconstructed for the purpose. An edge in the domain boundary is used once;
  // an edge in a face the coarser level describes is checked from that side, where the finer cells are gathered.
  // Vertices are welded onto a lattice a small fraction of the finest spacing wide.
  int finest = -1;

  for (int lvl = 0; lvl < a_graphs.size(); lvl++) {
    if (a_graphs[lvl]->isDefined()) {
      finest = lvl;
    }
  }

  if (finest < 0) {
    return;
  }

  // Two vertices are the same vertex when they are closer than this. Within a level the cells compute a shared
  // vertex from the same nodes and the same edge, so they agree bit for bit; across a level boundary the finer
  // cells behind a face are rebuilt at the finer spacing and agree only to round-off, about 1e-12 of a cell.
  // The distance is what decides, not a lattice: two points on either side of a lattice wall are as close as any
  // other pair, and quantising them apart is how a check of this kind reports a hole that is not there. It is
  // the spacing of the level being checked that sets the scale, since that is the cell the round-off is a
  // fraction of; measuring every level against the finest one asks the coarse levels to agree far closer than
  // the arithmetic that built them can.
  Real tolerance = s_weldSpacing * a_graphs[finest]->getDx()[a_graphs[finest]->getDx().minDir(false)];

  using Edge = std::array<int, 2>;

  for (int lvl = 0; lvl < a_graphs.size(); lvl++) {
    const PolyhedralEBGraph& graph = *a_graphs[lvl];

    if (!graph.isDefined()) {
      continue;
    }

    const RealVect dx     = graph.getDx();
    const Box&     domain = graph.getDomain().domainBox();

    tolerance = s_weldSpacing * dx[dx.minDir(false)];

    const DisjointBoxLayout&                 grids      = graph.getGrids();
    const LayoutData<IntVectSet>&            cutCells   = graph.getCutCells();
    const LevelData<IVSFAB<CutCellSurface>>& surfaces   = graph.getSurfaces();
    const LevelData<BaseFab<signed char>>&   states     = graph.getCellStates();
    const LevelData<BaseFab<signed char>>&   refined    = graph.getRefinedMask();
    const LevelData<BaseFab<signed char>>&   faceStates = graph.getFaceStates();

    // The finer level's cells behind this level's boxes and two cells around them, and the finer cells around those,
    // which is where a fine cell's faces onto a filled cell are decided.
    LevelData<BaseFab<signed char>>   fineStates;
    LevelData<BaseFab<signed char>>   fineMask;
    LayoutData<IntVectSet>            fineSets;
    LevelData<IVSFAB<CutCellSurface>> fineSurfaces;

    Box fineDomain;

    if (lvl + 1 < a_graphs.size() && a_graphs[lvl + 1]->isDefined()) {
      PolyhedralGeometryShop::copyFinerCells(fineStates,
                                             fineMask,
                                             fineSets,
                                             fineSurfaces,
                                             *a_graphs[lvl + 1],
                                             grids,
                                             3);

      fineDomain = a_graphs[lvl + 1]->getDomain().domainBox();
    }

    // The cells under a cell the coarser level filled. This level's states classify them from their corners alone, so
    // a face onto one reads as a face onto a cut cell, although this level has closed it.
    LevelData<BaseFab<signed char>> coarserFilled;

    const bool hasCoarser = (lvl > 0) && a_graphs[lvl - 1]->isDefined();

    if (hasCoarser) {
      graph.markCoarserFilled(coarserFilled, *a_graphs[lvl - 1], 1);
    }

    bool noRefinedEdge[CutCellSurface::s_numEdges];

    for (int e = 0; e < CutCellSurface::s_numEdges; e++) {
      noRefinedEdge[e] = false;
    }

    const DataIterator& dit  = grids.dataIterator();
    const int           nbox = dit.size();

#pragma omp parallel
    {
      // The vertices of a neighborhood's triangles, merged by proximity, and the triangles as vertex numbers.
      std::vector<Real> points;
      std::vector<int>  order;
      std::vector<int>  vertexOf;
      std::vector<Real> vertexPoint;

      auto identify = [&]() -> void {
        const int numPoints = static_cast<int>(points.size() / 3);

        vertexOf.assign(numPoints, -1);

        order.resize(numPoints);

        for (int i = 0; i < numPoints; i++) {
          order[i] = i;
        }

        std::sort(order.begin(), order.end(), [&](const int a, const int b) -> bool {
          return points[3 * a] < points[3 * b];
        });

        int numVertices = 0;

        vertexPoint.clear();

        for (int k = 0; k < numPoints; k++) {
          const int i = order[k];

          // Everything within the tolerance in the first coordinate is adjacent in this order, so the scan back over
          // that window meets every candidate.
          for (int l = k - 1; l >= 0 && points[3 * i] - points[3 * order[l]] <= tolerance; l--) {
            const int j = order[l];

            bool same = true;

            for (int d = 0; d < SpaceDim; d++) {
              same = same && (std::abs(points[3 * i + d] - points[3 * j + d]) <= tolerance);
            }

            if (same) {
              vertexOf[i] = vertexOf[j];

              break;
            }
          }

          if (vertexOf[i] < 0) {
            vertexOf[i] = numVertices++;

            for (int d = 0; d < SpaceDim; d++) {
              vertexPoint.push_back(points[3 * i + d]);
            }
          }
        }
      };

      auto appendPoints = [&](const Vector<Real>& a_facets) -> void {
        for (int i = 0; i < a_facets.size(); i++) {
          points.push_back(a_facets[i]);
        }
      };

      // The triangles of one facet list, as vertex numbers, from the identification above. The facet list must be one
      // of those appendPoints was given, and a_offset its first point.
      auto edgesOf = [&](const int a_offset, const int a_numFacets, std::vector<Edge>& a_edges) -> void {
        for (int t = 0; t < a_numFacets; t++) {
          const int v[3] = {vertexOf[a_offset + 3 * t], vertexOf[a_offset + 3 * t + 1], vertexOf[a_offset + 3 * t + 2]};

          // a triangle two of whose vertices are the same vertex has collapsed to a line and bounds nothing
          if (v[0] == v[1] || v[1] == v[2] || v[2] == v[0]) {
            continue;
          }

          for (int k = 0; k < 3; k++) {
            const int p = std::min(v[k], v[(k + 1) % 3]);
            const int q = std::max(v[k], v[(k + 1) % 3]);

            a_edges.push_back({p, q});
          }
        }
      };

      // whether a vertex lies in a face plane of a cell of this level, for reading which plane an edge lies in
      auto inPlane = [&](const int a_vertex, const int a_cellCoordinate, const int a_dir, const int a_side) -> bool {
        const Real plane = m_probLo[a_dir] + dx[a_dir] * static_cast<Real>(a_cellCoordinate + a_side);

        return std::abs(vertexPoint[SpaceDim * a_vertex + a_dir] - plane) <= tolerance;
      };

#pragma omp for schedule(runtime) reduction(+ : numOpen, numOverused)
      for (int mybox = 0; mybox < nbox; mybox++) {
        const DataIndex& din = dit[mybox];

        const Box                     box        = grids[din];
        const Box                     grown      = grow(box, 1) & domain;
        const IntVectSet&             cut        = cutCells[din];
        const IVSFAB<CutCellSurface>& stored     = surfaces[din];
        const BaseFab<signed char>&   statesFab  = states[din];
        const BaseFab<signed char>&   refinedFab = refined[din];
        const BaseFab<signed char>&   faces      = faceStates[din];

        // The finer cells a coarse cell here meets lie at the edge of the finer level's tiles, which no level above
        // them reaches, so none of their edges is refined.
        BaseFab<signed char> noneRefined;
        BaseFab<signed char> fineFilledFab;

        if (!fineDomain.isEmpty()) {
          const Box fineRegion = fineStates[din].box();

          noneRefined.define(fineRegion, 1);
          noneRefined.setVal(0);

          fineFilledFab.define(fineRegion, 1);
          fineFilledFab.setVal(0);

          for (BoxIterator fit(fineRegion & fineDomain); fit.ok(); ++fit) {
            if (PolyhedralEBGraph::isFilled(fineStates[din], noneRefined, fineSets[din], fineSurfaces[din], fit())) {
              fineFilledFab(fit(), 0) = 1;
            }
          }
        }

        // The interface triangles of every cut cell of the box and its one-cell ring that this level writes, built
        // once each and reached through a cell-indexed table.
        BaseFab<int> table(grown, 1);

        table.setVal(-1);

        Vector<Vector<Real>> facets;

        for (BoxIterator cit(grown); cit.ok(); ++cit) {
          const IntVect iv = cit();

          if (!cut.contains(iv)) {
            continue;
          }

          // the graph builds no cut cell the finer level carries
          CH_assert(refinedFab(iv, 0) == 0);

          CutCellBody body;

          PolyhedralGeometryShop::defineBody(body, stored, graph.getFaceOverrides()[din], iv);

          table(iv, 0) = facets.size();

          facets.push_back(Vector<Real>());

          body.appendInterfaceFacets(facets.back(), iv, m_probLo, dx);
        }

        for (BoxIterator bit(box); bit.ok(); ++bit) {
          const IntVect iv = bit();

          if (table(iv, 0) < 0) {
            continue;
          }

          // The triangles of this cell and of everything in its neighborhood, gathered before any of them is
          // matched, since a vertex is identified against every other vertex of the neighborhood at once.
          points.clear();

          std::vector<int> ownOffsets;
          std::vector<int> ownCounts;
          std::vector<int> aroundOffsets;
          std::vector<int> aroundCounts;

          ownOffsets.push_back(0);
          ownCounts.push_back(facets[table(iv, 0)].size() / 9);

          appendPoints(facets[table(iv, 0)]);

          for (BoxIterator nit(grow(Box(iv, iv), 1) & grown); nit.ok(); ++nit) {
            if (table(nit(), 0) >= 0) {
              aroundOffsets.push_back(static_cast<int>(points.size() / 3));
              aroundCounts.push_back(facets[table(nit(), 0)].size() / 9);

              appendPoints(facets[table(nit(), 0)]);
            }
          }

          // The finer cells around this one, built from the finer level's stored cells as that level builds them, its
          // fills and the faces closed onto them included. Every neighbor the finer level
          // carries is taken, not only the six across a face: an interface edge that runs along a cell edge is
          // shared by two facets whose cells meet along that edge alone, so the cell holding the other half of it
          // can be a diagonal neighbor, and leaving those out reports an edge as open that is not.
          {
            Box neighbourhood(iv - IntVect::Unit, iv + IntVect::Unit);

            neighbourhood &= domain;

            for (BoxIterator nit2(neighbourhood); nit2.ok(); ++nit2) {
              const IntVect neighbour = nit2();

              if (neighbour == iv || !refinedFab.box().contains(neighbour) || refinedFab(neighbour, 0) == 0) {
                continue;
              }

              const Box fineBox = refine(Box(neighbour, neighbour), 2);

              const BaseFab<signed char>&   fineStatesFab   = fineStates[din];
              const IVSFAB<CutCellSurface>& fineSurfacesFab = fineSurfaces[din];

              for (BoxIterator fit(fineBox); fit.ok(); ++fit) {
                const IntVect fiv = fit();

                if (fineStatesFab(fiv, 0) != PolyhedralEBGraph::s_cut) {
                  continue;
                }

                CutCellSurface fineSurface = fineSurfacesFab(fiv, 0);
                CutCellBody    fineBody;

                PolyhedralGeometryShop::stitchBody(fineBody,
                                                   fineSurface,
                                                   nullptr,
                                                   nullptr,
                                                   noRefinedEdge,
                                                   fineFilledFab,
                                                   noneRefined,
                                                   nullptr,
                                                   fineDomain,
                                                   fiv);

                Vector<Real> fineFacets;

                fineBody.appendInterfaceFacets(fineFacets, fit(), m_probLo, 0.5 * dx);

                aroundOffsets.push_back(static_cast<int>(points.size() / 3));
                aroundCounts.push_back(fineFacets.size() / 9);

                appendPoints(fineFacets);
              }
            }
          }

          identify();

          std::vector<Edge> own;
          std::vector<Edge> around;

          for (size_t i = 0; i < ownOffsets.size(); i++) {
            edgesOf(ownOffsets[i], ownCounts[i], own);
          }

          for (size_t i = 0; i < aroundOffsets.size(); i++) {
            edgesOf(aroundOffsets[i], aroundCounts[i], around);
          }

          std::sort(around.begin(), around.end());

          for (const Edge& edge : own) {
            // an edge in a face plane of this cell that is the domain boundary, or that the coarser level
            // describes, is not this cell's to check
            bool exempt = false;

            for (int dir = 0; dir < SpaceDim && !exempt; dir++) {
              for (int side = 0; side < 2 && !exempt; side++) {
                const int state = faces(iv, 2 * dir + side);

                const IntVect other = iv + (2 * side - 1) * BASISV(dir);

                // A face onto a cell the graph filled is closed and holds nothing across it, so an edge in that
                // plane has no partner to meet and is not this cell's to check -- as for a face on the domain
                // boundary, or one the coarser level describes. That holds whether this level or the coarser one
                // filled the cell.
                const bool filledHere = statesFab.box().contains(other) &&
                                        statesFab(other, 0) == PolyhedralEBGraph::s_covered;
                const bool filledCoarser = hasCoarser && coarserFilled[din].box().contains(other) &&
                                           coarserFilled[din](other, 0) != 0;
                const bool filled = filledHere || filledCoarser;

                if (state != PolyhedralEBGraph::s_faceBoundary && state != PolyhedralEBGraph::s_faceCoarser &&
                    !filled) {
                  continue;
                }

                exempt = inPlane(edge[0], iv[dir], dir, side) && inPlane(edge[1], iv[dir], dir, side);
              }
            }

            if (exempt) {
              continue;
            }

            const auto range = std::equal_range(around.begin(), around.end(), edge);
            const auto uses  = std::distance(range.first, range.second);

            if (uses == 2) {
              continue;
            }

            if (uses < 2) {
              numOpen++;
            }
            else {
              numOverused++;
            }

#pragma omp critical(PolyhedralGeometryShop_report)
            {
              if (numReported < 10) {
                pout() << std::setprecision(17) << "PolyhedralGeometryShop::sanityCheck - level " << lvl << " cell "
                       << iv << ": edge used " << uses << " times:";

                for (int d = 0; d < SpaceDim; d++) {
                  pout() << " " << vertexPoint[SpaceDim * edge[0] + d];
                }

                pout() << " ->";

                for (int d = 0; d < SpaceDim; d++) {
                  pout() << " " << vertexPoint[SpaceDim * edge[1] + d];
                }

                pout() << endl;

                numReported++;
              }
            }
          }
        }
      }
    }
  }
#endif

  const long long totalOpen     = ParallelOps::sum(numOpen);
  const long long totalOverused = ParallelOps::sum(numOverused);
  const long long totalTouching = ParallelOps::sum(numTouching);
  const long long totalOntoFill = ParallelOps::sum(numOntoFill);

  if (procID() == 0) {
    pout() << "PolyhedralGeometryShop::sanityCheck - " << totalOpen << " interior edges open, " << totalOverused
           << " interior edges used more than twice, " << totalTouching << " regular cells against a covered one, "
           << totalOntoFill << " faces open onto a coarser filled cell" << endl;
  }

  if (totalTouching > 0) {
    MayDay::Error("PolyhedralGeometryShop::sanityCheck - a regular cell shares a face with a covered one");
  }

  if (totalOntoFill > 0) {
    MayDay::Error("PolyhedralGeometryShop::sanityCheck - a face opens onto a cell the coarser level filled");
  }

  if (totalOpen > 0 || totalOverused > 0) {
    MayDay::Error("PolyhedralGeometryShop::sanityCheck - the interface is not closed away from the domain boundary");
  }
}

void
PolyhedralGeometryShop::testGraphCopy() const
{
  CH_TIME("PolyhedralGeometryShop::testGraphCopy");

  if (m_verbose) {
    pout() << "PolyhedralGeometryShop::testGraphCopy" << endl;
  }

  // Twice: once onto the tiles split into octants, once onto the tiles as they are; the ranks are shuffled both
  // times, so the second copy moves every box between ranks without changing any box.
  for (int split = 1; split >= 0; split--) {
    const std::string what = (split == 1) ? "octants" : "same tiles";

    Timer timer("PolyhedralGeometryShop::testGraphCopy (" + what + ")");

    Vector<RefCountedPtr<PolyhedralEBGraph>> copies(m_graphs.size());

    timer.startEvent("Copy onto " + what);

    for (int lvl = 0; lvl < m_graphs.size(); lvl++) {
      copies[lvl] = RefCountedPtr<PolyhedralEBGraph>(new PolyhedralEBGraph());

      const PolyhedralEBGraph& graph = *m_graphs[lvl];

      if (!graph.isDefined()) {
        continue;
      }

      // The pieces are given ranks that walk the rank list with a stride coprime to its length, so that a tile's
      // pieces land on different ranks and no rank keeps what it had. The layout covers the same cells as the
      // graph's, which is what the copy needs.
      const DisjointBoxLayout& grids = graph.getGrids();

      Vector<Box> pieces;

      for (LayoutIterator lit = grids.layoutIterator(); lit.ok(); ++lit) {
        const Box tile = grids[lit()];

        if (split == 1) {
          Vector<Box> children;

          domainSplit(tile, children, std::max(1, tile.shortside() / 2), 1);

          pieces.append(children);
        }
        else {
          pieces.push_back(tile);
        }
      }

      int stride = numProc() / 2 + 1;

      while (std::gcd(stride, numProc()) != 1) {
        stride++;
      }

      Vector<int> ranks(pieces.size());

      for (int i = 0; i < pieces.size(); i++) {
        ranks[i] = (numProc() > 1) ? static_cast<int>((static_cast<long>(i) * stride + 1) % numProc()) : 0;
      }

      timer.startEvent("Layout, level " + std::to_string(lvl));
      DisjointBoxLayout shuffled(pieces, ranks, graph.getDomain());

      shuffled.close();
      timer.stopEvent("Layout, level " + std::to_string(lvl));

      timer.startEvent("Copy, level " + std::to_string(lvl));
      copies[lvl]->define(graph, shuffled, *m_baseIF);
      timer.stopEvent("Copy, level " + std::to_string(lvl));
    }

    timer.stopEvent("Copy onto " + what);

    // linked to one another as the originals were, which is what sets the refined masks and the seam faces, and
    // stitched from their own data
    timer.startEvent("Link the copies");

    for (int lvl = 0; lvl + 1 < copies.size(); lvl++) {
      if (copies[lvl]->isDefined() && copies[lvl + 1]->isDefined()) {
        PolyhedralEBGraph::link(*copies[lvl], *copies[lvl + 1]);
      }
    }

    this->stitchGraphs(copies);

    timer.stopEvent("Link the copies");

    // the copies must be a closed surface, and copied back they must be the originals
    timer.startEvent("Check the copies");
    this->sanityCheck(copies);
    timer.stopEvent("Check the copies");

    // back onto the original layouts, linked again, and compared level by level
    Vector<RefCountedPtr<PolyhedralEBGraph>> back(m_graphs.size());

    for (int lvl = 0; lvl < m_graphs.size(); lvl++) {
      back[lvl] = RefCountedPtr<PolyhedralEBGraph>(new PolyhedralEBGraph());

      if (!m_graphs[lvl]->isDefined()) {
        continue;
      }

      timer.startEvent("Copy back, level " + std::to_string(lvl));
      back[lvl]->define(*copies[lvl], m_graphs[lvl]->getGrids(), *m_baseIF);
      timer.stopEvent("Copy back, level " + std::to_string(lvl));
    }

    for (int lvl = 0; lvl + 1 < back.size(); lvl++) {
      if (back[lvl]->isDefined() && back[lvl + 1]->isDefined()) {
        PolyhedralEBGraph::link(*back[lvl], *back[lvl + 1]);
      }
    }

    this->stitchGraphs(back);

    for (int lvl = 0; lvl < m_graphs.size(); lvl++) {
      const PolyhedralEBGraph& graph = *m_graphs[lvl];

      if (!graph.isDefined()) {
        continue;
      }

      timer.startEvent("Compare, level " + std::to_string(lvl));
      const bool same = back[lvl]->equals(graph);
      timer.stopEvent("Compare, level " + std::to_string(lvl));

      if (!same) {
        pout() << "PolyhedralGeometryShop::testGraphCopy - level " << lvl << " differs after a copy onto " << what
               << " and back" << endl;

        MayDay::Error("PolyhedralGeometryShop::testGraphCopy - the graph did not survive a copy");
      }
    }

    if (procID() == 0) {
      pout() << "PolyhedralGeometryShop::testGraphCopy - every graph is closed on a shuffled layout of " << what
             << " and is unchanged by a copy there and back" << endl;
    }

    if (m_profile) {
      timer.eventReport(pout(), false);
    }
  }
}

const Options&
PolyhedralGeometryShop::options()
{
#ifndef NDEBUG
  const bool sanityCheck = true;
#else
  const bool sanityCheck = false;
#endif

  static const Options
    table = Options("polyhedral", "Options of the polyhedral geometry generator")
              .add<bool>("write_surface",
                         "Write the cut-cell surface of each phase to geo/ in the output directory, for inspection in "
                         "a visualization tool")
              .defaultValue(false)
              .advanced()
              .add<bool>("write_graph",
                         "Write the cut-cell graph of each phase, its cells, faces and their connections, to geo/ in "
                         "the output directory. For debugging the geometry")
              .defaultValue(false)
              .advanced()
              .add<bool>("sanity_check",
                         "Check that the cut-cell graph is closed and its moments are consistent, and stop on a "
                         "failure. On by default in builds with assertions (DEBUG=TRUE), off otherwise")
              .defaultValue(sanityCheck)
              .advanced()
              .add<bool>("profile", "Write the time spent in each step of the polyhedral geometry generation to pout")
              .defaultValue(false)
              .advanced()
              .add<bool>("test_copy",
                         "Test that the cut-cell graph survives a copy onto differently distributed grids and back "
                         "unchanged, and stop otherwise. For testing; costs extra time")
              .defaultValue(false)
              .advanced()
              .add<int>("verbosity",
                        "Above 0, write the name of every member function of the generator to pout as it runs")
              .defaultValue(-1)
              .advanced()
              .add<int>("split_check_refinement",
                        "Check that every cut cell of mesh.max_eb_depth stays one piece of fluid when refined by this "
                        "ratio, a power of two, and report the cells that do not. 1 skips the check, which costs two "
                        "to three times the geometry generation. Set it to the refinement between mesh.max_eb_depth "
                        "and mesh.max_sim_depth when the simulation refines finer than the geometry")
              .defaultValue(1)
              .minimum(1)
              .advanced()
              .add<std::string>("unresolved_cells",
                                "What is done with a cell that fails the split_check_refinement check: 'warn' lists "
                                "the cells in pout")
              .defaultValue(std::string("warn"))
              .choices({"warn"})
              .advanced()
              .add<std::string>("fill_split_fluid",
                                "What is done with a cut cell whose fluid is in more than one piece and that no finer "
                                "level describes: 'always' fills it, making it solid, and 'majority' fills it only "
                                "when most of its volume is solid")
              .defaultValue(std::string("always"))
              .choices({"always", "majority"})
              .advanced()
              .add<bool>(
                "extension_cut_cell_loads",
                "Balance the geometry of the levels finer than mesh.max_eb_depth by the number of cut cells of "
                "each tile instead of by the number of tiles")
              .defaultValue(false)
              .advanced();

  return table;
}

PolyhedralGeometryShop::~PolyhedralGeometryShop()
{}

Real
PolyhedralGeometryShop::childWeight(const IntVect&  a_child,
                                    const IntVect&  a_parent,
                                    const RealVect& a_dx) const noexcept
{
#ifdef CD_RZ
  const Real radius = m_probLo[0] / a_dx[0] + static_cast<Real>(a_parent[0]) + 0.5;
  const Real offset = 0.5 * static_cast<Real>(a_child[0] - 2 * a_parent[0]) - 0.25;

  return (radius + offset) / radius;
#else
  static_cast<void>(a_child);
  static_cast<void>(a_parent);
  static_cast<void>(a_dx);

  return 1.0;
#endif
}

RealVect
PolyhedralGeometryShop::centroidShift(const IntVect& a_cell, const RealVect& a_dx) const noexcept
{
  RealVect shift = RealVect::Zero;

#ifdef CD_RZ
  const Real radius = m_probLo[0] / a_dx[0] + static_cast<Real>(a_cell[0]) + 0.5;

  shift[0] = 1.0 / (12.0 * radius);
#else
  static_cast<void>(a_cell);
  static_cast<void>(a_dx);
#endif

  return shift;
}

RealVect
PolyhedralGeometryShop::levelDx(const ProblemDomain& a_domain) const noexcept
{
  const int finestSize = m_domains[0].domainBox().size(0);
  const int size       = a_domain.domainBox().size(0);

  RealVect dx = m_finestDx;

  if (size >= finestSize) {
    CH_assert(size % finestSize == 0);

    dx /= static_cast<Real>(size / finestSize);
  }
  else {
    CH_assert(finestSize % size == 0);

    dx *= static_cast<Real>(finestSize / size);
  }

  return dx;
}

GeometryService::InOut
PolyhedralGeometryShop::InsideOutside(const Box&           a_region,
                                      const ProblemDomain& a_domain,
                                      const RealVect&      a_probLo,
                                      const Real&          a_dx,
                                      const DataIndex&     a_dit) const
{
  CH_TIME("PolyhedralGeometryShop::InsideOutside");

  if (m_compGeom == nullptr) {
    // ScanShop reads the implicit function as a distance in units of one spacing for every direction.
    if (m_finestDx != m_finestDx[0] * RealVect::Unit) {
      MayDay::Error("PolyhedralGeometryShop::InsideOutside - the scan without grids needs the same grid spacing in "
                    "every direction");
    }

    return ScanShop::InsideOutside(a_region, a_domain, a_probLo, a_dx, a_dit);
  }

  const int numLevels = m_compGeom->getNumGridLevels();

  const bool stored = m_compGeom->getLevel(a_domain) >= 0;
  const bool finer  = numLevels > 0 &&
                     a_domain.domainBox().size(0) > m_compGeom->getDomain(numLevels - 1).domainBox().size(0);

  if (!stored && !finer) {
    return GeometryService::Irregular;
  }

  // EBISLevel builds a coarse level calling this with the boxes of the level above on the coarse domain, and with the
  // coarse boxes on the fine domain, so the region may lie one level finer or coarser than the domain says. It is
  // classified on the domain as each of the three, and is uniform only if all three agree.
  const Box& domainBox = a_domain.domainBox();

  GeometryService::InOut answer = GeometryService::Irregular;

  bool first = true;

  for (const Box& region : {a_region, coarsen(a_region, 2), refine(a_region, 2)}) {
    const Box inside = region & domainBox;

    if (inside.isEmpty()) {
      continue;
    }

    const GeometryService::InOut type = m_compGeom->classify(inside, a_domain, m_phase);

    if (type == GeometryService::Irregular || (!first && type != answer)) {
      return GeometryService::Irregular;
    }

    answer = type;
    first  = false;
  }

  return answer;
}

void
PolyhedralGeometryShop::fillGraph(BaseFab<int>&        a_regIrregCovered,
                                  Vector<IrregNode>&   a_nodes,
                                  const Box&           a_validRegion,
                                  const Box&           a_ghostRegion,
                                  const ProblemDomain& a_domain,
                                  const RealVect&      a_probLo,
                                  const Real&          a_dx,
                                  const DataIndex&     a_di) const
{
  CH_TIME("PolyhedralGeometryShop::fillGraph");

  CH_assert(a_domain.contains(a_ghostRegion));
  CH_assert(a_ghostRegion.contains(a_validRegion));
  CH_assert(a_dx > 0.0);

  // Chombo hands over one spacing, that of the first direction. The others are in the same ratio to it as on the
  // finest level, because the refinement ratios are the same in every direction.
  RealVect dx;

  for (int d = 0; d < SpaceDim; d++) {
    dx[d] = a_dx * (m_finestDx[d] / m_finestDx[0]);
  }

  a_regIrregCovered.resize(a_ghostRegion, 1);
  a_nodes.resize(0);

  BaseFab<Real> nodeValues;
  PolyhedralEB::fillNodeValues(nodeValues, *m_baseIF, a_ghostRegion, a_probLo, dx);

  // The same reading the graph takes: a cell one body cannot describe, or that is mostly a gap of fluid, is filled
  // rather than built. Decided for the whole region before any cell is classified. Nothing is
  // carried above this level -- it is the finest the index space is generated on, the coarser ones being coarsened from
  // it -- so no cell is spared for being resolved elsewhere.
  BaseFab<signed char> unresolved(a_ghostRegion, 1);

  PolyhedralEBGraph::findUnresolvedCells(unresolved,
                                         *m_baseIF,
                                         nodeValues,
                                         a_ghostRegion,
                                         Vector<Box>(),
                                         a_probLo,
                                         dx,
                                         m_fillSplitFluid);

  IntVectSet irregularCells;

  for (BoxIterator bit(a_ghostRegion); bit.ok(); ++bit) {
    const IntVect iv = bit();

    PolyhedralEB::CutCellSurface surface;
    PolyhedralEB::fillCorners(surface, nodeValues, iv);

    if (unresolved(iv, 0) != PolyhedralEBGraph::s_notFilled) {
      a_regIrregCovered(iv, 0) = -1;

      continue;
    }

    switch (PolyhedralEB::CutCellBody::classify(surface)) {
    case PolyhedralEB::CutCellBody::Kind::Covered: {
      a_regIrregCovered(iv, 0) = -1;

      break;
    }
    case PolyhedralEB::CutCellBody::Kind::Regular: {
      a_regIrregCovered(iv, 0) = 1;

      break;
    }
    default: {
      a_regIrregCovered(iv, 0) = 0;

      if (a_validRegion.contains(iv)) {
        irregularCells |= iv;
      }

      break;
    }
    }
  }

  // A node is looked up again by its cell when a neighbor of it is dropped, so the position of
  // each cell's node in a_nodes is kept per cell. Nodes are appended in three places, and each
  // registers what it appended.
  BaseFab<int> nodeIndex(a_validRegion, 1);
  nodeIndex.setVal(-1);

  auto indexNodes = [&](const int a_from) -> void {
    for (int n = a_from; n < static_cast<int>(a_nodes.size()); n++) {
      const IntVect& cell = a_nodes[n].m_cell;

      CH_assert(a_validRegion.contains(cell));
      CH_assert(nodeIndex(cell, 0) < 0);

      nodeIndex(cell, 0) = n;
    }
  };

  // a regular cell bordering a covered one is a full cell with a covered face, and the node for
  // it is the one GeometryShop builds
  for (BoxIterator bit(a_ghostRegion); bit.ok(); ++bit) {
    if (a_regIrregCovered(bit(), 0) == -1) {
      GeometryShop::fixRegularCellsNextToCovered(a_nodes, a_regIrregCovered, a_validRegion, a_domain, bit(), a_dx);
    }
  }

  indexNodes(0);

  BaseFab<Real> intercept[SpaceDim];

  PolyhedralEB::defineIntercepts(intercept, grow(a_validRegion, 1) & a_ghostRegion);

  IntVectSet droppedCells;

  for (IVSIterator ivsIt(irregularCells); ivsIt.ok(); ++ivsIt) {
    const IntVect iv = ivsIt();

    PolyhedralEB::CutCellSurface surface;
    PolyhedralEB::buildSurface(intercept, surface, *m_baseIF, nodeValues, iv, a_probLo, dx);

    PolyhedralEB::CutCellBody body;

    if (!body.define(surface)) {
      if (m_strict) {
        std::ostringstream message;

        message << "PolyhedralGeometryShop::fillGraph - could not close the body in cell " << iv
                << " (closure residual " << body.closureResidual() << ", volume fraction " << body.volumeFraction()
                << ")";

        MayDay::Error(message.str().c_str());
      }

      continue;
    }

    if (m_volumeThreshold > 0.0 && body.volumeFraction() < m_volumeThreshold) {
      droppedCells |= iv;

      a_regIrregCovered(iv, 0) = -1;

      continue;
    }

    // the mirror image: a body with next to no solid in it is a regular cell
    if (PolyhedralEB::isDust(body)) {
      a_regIrregCovered(iv, 0) = 1;

      continue;
    }

    if (m_strict && body.divergenceResidual() > s_divergenceTolerance) {
      std::ostringstream message;

      message << "PolyhedralGeometryShop::fillGraph - moments in cell " << iv
              << " do not satisfy sum(alpha_hi - alpha_lo) = a_B*n (residual " << body.divergenceResidual() << ")";

      MayDay::Error(message.str().c_str());
    }

    IrregNode node;
    body.fillNode(node, a_regIrregCovered, iv, a_domain, dx, a_probLo);

    a_nodes.push_back(node);

    indexNodes(static_cast<int>(a_nodes.size()) - 1);
  }

  // A cell dropped for carrying no fluid worth keeping has just become covered, so the faces its
  // irregular neighbors point back with no longer lead anywhere, and the regular ones among
  // them are now full cells with a covered face.
  for (IVSIterator ivsIt(droppedCells); ivsIt.ok(); ++ivsIt) {
    const IntVect iv = ivsIt();

    for (int dir = 0; dir < SpaceDim; dir++) {
      for (SideIterator sit; sit.ok(); ++sit) {
        const IntVect other = iv + sign(sit()) * BASISV(dir);

        if (!a_validRegion.contains(other) || a_regIrregCovered(other, 0) != 0) {
          continue;
        }

        const int n = nodeIndex(other, 0);

        if (n < 0) {
          MayDay::Error("PolyhedralGeometryShop::fillGraph - an irregular neighbor has no node");
        }

        const int arcIndex = a_nodes[n].index(dir, flip(sit()));

        a_nodes[n].m_arc[arcIndex].resize(0);
        a_nodes[n].m_areaFrac[arcIndex].resize(0);
        a_nodes[n].m_faceCentroid[arcIndex].resize(0);
      }
    }

    // the regular neighbors this converts get nodes of their own, which a later dropped cell
    // may need to find
    const int numNodes = static_cast<int>(a_nodes.size());

    GeometryShop::fixRegularCellsNextToCovered(a_nodes, a_regIrregCovered, a_validRegion, a_domain, iv, a_dx);

    indexNodes(numNodes);
  }

  (void)a_di;
}

#include <CD_NamespaceFooter.H>
